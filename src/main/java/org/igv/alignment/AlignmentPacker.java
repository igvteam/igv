package org.igv.alignment;

import htsjdk.samtools.SAMTag;
import org.igv.alignment.fiberseq.MolecularAnnotations;
import org.igv.logging.*;
import org.igv.feature.Range;
import org.igv.feature.Strand;
import org.igv.track.Track;
import org.igv.ui.panel.ReferenceFrame;

import java.util.*;

/**
 * Packs alignments such that there is no overlap
 *
 * @author jrobinso
 */
public class AlignmentPacker {

    private static final Logger log = LogManager.getLogger(AlignmentPacker.class);

    /**
     * Minimum gap between the end of one alignment and start of another.
     */
    public static final int MIN_ALIGNMENT_SPACING = 2;
    private static final Comparator<Alignment> lengthComparator = new Comparator<Alignment>() {
        public int compare(Alignment row1, Alignment row2) {
            return (row2.getEnd() - row2.getStart()) -
                    (row1.getEnd() - row2.getStart());

        }
    };

    private static final String NULL_GROUP_VALUE = "";
    private static final String NO_ANNOTATION_GROUP_VALUE = "none";
    public static final int tenMB = 10000000;

    /**
     * Allocates each alignment to row such that there is no overlap.
     */
    public PackedAlignments packAlignments(
            AlignmentInterval interval,
            RenderOptions renderOptions,
            ReferenceFrame referenceFrame,
            Track.DisplayMode displayMode) {

        LinkedHashMap<String, List<Row>> packedAlignments = new LinkedHashMap<>();

        List<Alignment> alList = interval.getAlignments();

        // TODO -- means to undo this
        if (renderOptions.isLinkedReads()) {
            alList = linkByTag(alList, renderOptions.getLinkByTag());
        }

        if (renderOptions.getGroupByOption() == AlignmentTrack.GroupOption.NONE) {
            int alignmentCount = alList == null ? 0 : alList.size();
            List<Row> alignmentRows = new ArrayList<>(initialRowCapacity(alignmentCount, displayMode));
            if (displayMode == Track.DisplayMode.FULL) {
                packFull(alList, renderOptions, alignmentRows, referenceFrame);
            } else {
                packDense(alList, renderOptions, alignmentRows);
            }
            packedAlignments.put("", alignmentRows);
        } else {

            // Separate alignments into groups.
            Map<Object, List<Alignment>> groupedAlignments = new HashMap<>();
            for (final Alignment alignment : alList) {
                Object groupKey = getGroupValue(alignment, renderOptions);
                if (groupKey == null) {
                    groupKey = NULL_GROUP_VALUE;
                }
                List<Alignment> groupList = groupedAlignments.computeIfAbsent(groupKey, k -> new ArrayList<>(1000));
                groupList.add(alignment);
            }


            // Now sort the groups by their name and pack each group individually
            List<Object> keys = new ArrayList<Object>(groupedAlignments.keySet());
            Comparator<Object> groupComparator = getGroupComparator(renderOptions.getGroupByOption());

            // Certain group options sort descending by default, as indicated by the "reverse" property
            if (renderOptions.getGroupByOption().reverse) {
                groupComparator = groupComparator.reversed();
            }

            if (renderOptions.isInvertGroupSorting()) {
                groupComparator = groupComparator.reversed();
            }
            keys.sort(groupComparator);

            for (Object key : keys) {
                List<Alignment> group = groupedAlignments.get(key);
                List<Row> alignmentRows = new ArrayList<>(initialRowCapacity(group.size(), displayMode));

                if (displayMode == Track.DisplayMode.FULL) {
                    packFull(group, renderOptions, alignmentRows, referenceFrame);
                } else {
                    packDense(group, renderOptions, alignmentRows);
                }
                packedAlignments.put(key.toString(), alignmentRows);
            }
        }

        List<AlignmentInterval> tmp = new ArrayList<AlignmentInterval>();
        tmp.add(interval);
        return new PackedAlignments(tmp, packedAlignments);
    }

    // Avoid preallocating 10k rows for small groups; FULL mode uses one row per alignment
    private static int initialRowCapacity(int alignmentCount, Track.DisplayMode displayMode) {
        return displayMode == Track.DisplayMode.FULL
                ? alignmentCount
                : Math.min(10000, Math.max(16, alignmentCount / 4));
    }


    private void packDense(List<Alignment> alList, RenderOptions renderOptions, List<Row> alignmentRows) {

        Map<String, PairedAlignment> pairs = null;

        boolean isPairedAlignments = renderOptions.isViewPairs();

        if (isPairedAlignments) {
            pairs = new HashMap<>(1000);
        }

        // Allocate alignemnts to buckets for each range.
        // We use priority queues to keep the buckets sorted by alignment length.  However this  is probably a needless
        // complication,  any collection type would do.

        int totalCount = 0;

        if (alList == null || alList.size() == 0) return;

        Range curRange = getAlignmentListRange(alList);

        BucketCollection bucketCollection;

        // Use dense buckets for < 10,000,000 bp windows sparse otherwise
        int bpLength = curRange.getLength();

        if (bpLength < tenMB) {
            bucketCollection = new DenseBucketCollection(bpLength, curRange);
        } else {
            bucketCollection = new SparseBucketCollection(curRange);
        }

        int curRangeStart = curRange.getStart();
        for (Alignment al : alList) {

            if (al.isMapped()) {
                Alignment alignment = al;

                // Pair alignments -- do not pair secondaryalignments
                if (isPairedAlignments && isPairable(al)) {
                    String readName = al.getReadName();
                    PairedAlignment pair = pairs.get(readName);
                    if (pair == null) {
                        pair = new PairedAlignment(al);
                        pairs.put(readName, pair);
                        alignment = pair;
                    } else {
                        // Add second alignment to pair.
                        pair.setSecondAlignment(al);
                        pairs.remove(readName);
                        continue;

                    }
                }

                // Allocate to bucket.
                // Negative "bucketNumbers" can arise with soft clips at the left edge of the chromosome. Allocate
                // these alignments to the first bucket.
                int bucketNumber = Math.max(0, al.getStart() - curRangeStart);
                if (bucketNumber < bucketCollection.getBucketCount()) {
                    PriorityQueue<Alignment> bucket = bucketCollection.get(bucketNumber);
                    if (bucket == null) {
                        bucket = new PriorityQueue<Alignment>(5, lengthComparator);
                        bucketCollection.set(bucketNumber, bucket);
                    }
                    bucket.add(alignment);
                    totalCount++;
                } else {
                    log.debug("Alignment out of bounds. name: " + alignment.getReadName() + " startPos:" + alignment.getStart());
                }
            }
        }
        bucketCollection.finishedAdding();


        // Now allocate alignments to rows.
        long t0 = System.currentTimeMillis();
        int allocatedCount = 0;
        Row currentRow = new Row();

        while (allocatedCount < totalCount) {

            curRange = bucketCollection.getRange();

            curRangeStart = curRange.getStart();
            int nextStart = curRangeStart;

            while (true) {
                int bucketNumber = nextStart - curRangeStart;
                Alignment alignment = bucketCollection.pollNext(bucketNumber);

                // Pull the next alignment out of the bucket and add to the current row
                if (alignment != null) {
                    currentRow.addAlignment(alignment);
                    allocatedCount++;

                    nextStart = alignment.getEnd() + MIN_ALIGNMENT_SPACING;
                }

                // Reached the end of this range, move to the next
                if (alignment == null || nextStart > curRange.getEnd()) {
                    break;
                }
            }


            // We've reached the end of the interval,  start a new row
            if (currentRow.alignments.size() > 0) {
                alignmentRows.add(currentRow);
            }
            currentRow = new Row();
        }
        if (log.isDebugEnabled()) {
            long dt = System.currentTimeMillis() - t0;
            log.debug("Packed alignments in " + dt);
        }

        // Add the last row
        if (currentRow != null && currentRow.alignments.size() > 0) {
            alignmentRows.add(currentRow);
        }


    }

    private void packFull(List<Alignment> alList, RenderOptions renderOptions, List<Row> alignmentRows, ReferenceFrame referenceFrame) {

        Map<String, PairedAlignment> pairs = null;

        boolean isPairedAlignments = renderOptions.isViewPairs();

        if (isPairedAlignments) {
            pairs = new HashMap<>(1000);
        }

        Range genomicRange = referenceFrame.getCurrentRange();

        for (Alignment al : alList) {

            if (al.isMapped()) {
                Alignment alignment = al;

                // Pair alignments -- do not pair secondaryalignments
                if (isPairedAlignments && isPairable(al)) {
                    String readName = al.getReadName();
                    PairedAlignment pair = pairs.get(readName);
                    if (pair == null) {
                        pair = new PairedAlignment(al);
                        pairs.put(readName, pair);
                        alignment = pair;
                    } else {
                        // Add second alignment to pair.
                        pair.setSecondAlignment(al);
                        pairs.remove(readName);
                        continue;
                    }
                }

                if (alignment.getEnd() > genomicRange.start && alignment.getStart() < genomicRange.end) {
                    Row row = new Row();
                    row.addAlignment(alignment);
                    alignmentRows.add(row);
                }
            }
        }
    }


    private boolean isPairable(Alignment al) {
        return al.isPrimary() &&
                al.isPaired() &&
                al.getMate().isMapped() &&
                al.getMate().getChr().equals(al.getChr());
    }

    private List<Alignment> linkByTag(List<Alignment> alList, String tag) {

        List<Alignment> bcList = new ArrayList<>(alList.size() / 10);
        Map<Object, LinkedAlignment> map = new HashMap<>(bcList.size() * 2);

        for (Alignment a : alList) {

            if (a.isPrimary()) {
                Object bc;
                if ("READNAME".equals(tag)) {
                    bc = a.getReadName();
                } else {
                    bc = a.getAttribute(tag);
                }

                if (bc == null) {
                    bcList.add(a);
                } else {
                    LinkedAlignment linkedAlignment = map.get(bc);
                    if (linkedAlignment == null) {
                        linkedAlignment = new LinkedAlignment(tag, bc.toString());
                        map.put(bc, linkedAlignment);
                        bcList.add(linkedAlignment);
                    }
                    linkedAlignment.addAlignment(a);
                }
            } else {
                // Don't link secondary (i.e alternative) alignments
                bcList.add(a);
            }
        }

        // Now copy list, de-linking orphaned alignments (alignments with no linked mates)
        List<Alignment> delinkedList = new ArrayList<>(alList.size());
        for (Alignment a : bcList) {
            if (a instanceof LinkedAlignment) {
                final List<Alignment> alignments = ((LinkedAlignment) a).alignments;
                if (alignments.size() == 1) {
                    delinkedList.add(alignments.get(0));
                } else {
                    a.finish();
                    delinkedList.add(a);
                }
            } else {
                delinkedList.add(a);
            }
        }

        return delinkedList;
    }


    /**
     * Gets the range over which alignmentsList spans. Asssumes all on same chr, and sorted
     *
     * @param alignmentsList
     * @return
     */
    private Range getAlignmentListRange(List<Alignment> alignmentsList) {
        if (alignmentsList == null || alignmentsList.size() == 0) return null;
        Alignment firstAlignment = alignmentsList.get(0);

        int minStart = firstAlignment.getStart();
        int maxEnd = firstAlignment.getEnd();
        for (Alignment alignment : alignmentsList) {
            maxEnd = Math.max(maxEnd, alignment.getEnd());
        }
        return new Range(firstAlignment.getChr(), minStart,
                maxEnd);
    }

    private Comparator<Object> getGroupComparator(AlignmentTrack.GroupOption groupByOption) {
        switch (groupByOption) {
            case PAIR_ORIENTATION:
                return new PairOrientationComparator();
            case MOLECULAR_ANNOTATION_AT_POS:
                return new MolecularAnnotationComparator();
            default:
                //Sort null values towards the end
                return new Comparator<Object>() {
                    @Override
                    public int compare(Object o1, Object o2) {
                        if (o1 == null && o2 == null) {
                            return 0;
                        } else if (o1 == null) {
                            return 1;
                        } else if (o2 == null) {
                            return -1;
                        } else {
                            // no nulls
                            if (o1.equals(o2)) {
                                return 0;
                            } else if (o1 instanceof String && NULL_GROUP_VALUE.equals(o1)) {
                                return 1;
                            } else if (o2 instanceof String && NULL_GROUP_VALUE.equals(o2)) {
                                return -1;
                            } else {
                                if (o1 instanceof Integer && o2 instanceof Integer) {
                                    Integer i1 = (Integer) o1, i2 = (Integer) o2;
                                    return i1.compareTo(i2);
                                } else if (o1 instanceof Float && o2 instanceof Float) {
                                    Float f1 = (Float) o1, f2 = (Float) o2;
                                    return f1.compareTo(f2);
                                } else if (o1 instanceof Double && o2 instanceof Double) {
                                    Double d1 = (Double) o1, d2 = (Double) o2;
                                    return d1.compareTo(d2);
                                } else {
                                    String s1 = o1.toString(), s2 = o2.toString();
                                    return s1.compareToIgnoreCase(s2);
                                }
                            }
                        }
                    }
                };
        }
    }

    private Object getGroupValue(Alignment al, RenderOptions renderOptions) {

        AlignmentTrack.GroupOption groupBy = renderOptions.getGroupByOption();
        String tag = renderOptions.getGroupByTag();
        Range pos = renderOptions.getGroupByPos();
        String readNameParts[], movieName, zmw;

        return switch (groupBy) {
            case CLUSTER -> al.getClusterName();
            case STRAND -> al.isNegativeStrand() ? "-" : "+";
            case SAMPLE -> al.getSample();
            case LIBRARY -> al.getLibrary();
            case READ_GROUP -> al.getReadGroup();
            case LINKED -> (al instanceof LinkedAlignment) ? "Linked" : "";
            case PHASE -> al.getAttribute("HP");
            case TAG -> {
                Object tagValue = tag == null ? null : al.getAttribute(tag);
                if (tagValue == null) {
                    yield null;
                } else if (tagValue instanceof Integer || tagValue instanceof Float || tagValue instanceof Double) {
                    yield tagValue;
                } else {
                    yield tagValue.toString();
                }
            }
            case FIRST_OF_PAIR_STRAND -> {
                Strand strand = al.getFirstOfPairStrand();
                yield strand == null || strand == Strand.NONE ? null : strand.toString();
            }
            case READ_ORDER -> {
                if (al.isPaired() && al.isFirstOfPair()) {
                    yield "FIRST";
                } else if (al.isPaired() && al.isSecondOfPair()) {
                    yield "SECOND";
                } else {
                    yield "";
                }
            }
            case PAIR_ORIENTATION -> {
                PEStats peStats = AlignmentRenderer.getPEStats(al, renderOptions);
                AlignmentTrack.OrientationType type = AlignmentRenderer.getOrientationType(al, peStats);
                if (type == null) {
                    yield AlignmentTrack.OrientationType.UNKNOWN.name();
                }
                yield type.name();
            }
            case MATE_CHROMOSOME -> {
                ReadMate mate = al.getMate();
                if (mate == null) {
                    yield null;
                }
                if (!mate.isMapped()) {
                    yield "UNMAPPED";
                } else {
                    yield mate.getChr();
                }
            }
            case NONE -> null;
            case CHIMERIC -> al.getAttribute(SAMTag.SA.name()) != null ? "CHIMERIC" : "";
            case SUPPLEMENTARY -> al.isSupplementary() ? "SUPPLEMENTARY" : "";
            case REFERENCE_CONCORDANCE -> !al.isProperPair() ||
                    al.getCigarString().toUpperCase().contains("S") ||
                    al.isSupplementary() ?
                    "DISCORDANT" : "";
            case BASE_AT_POS -> {
                // Use a string prefix to enforce grouping rules:
                //    1: alignments with a base at the position
                //    2: alignments with a gap at the position
                //    3: alignment that do not overlap the position (or are on a different chromosome)

                if (pos != null &&
                        al.getChr().equals(pos.getChr()) &&
                        al.getAlignmentStart() <= pos.getStart() &&
                        al.getAlignmentEnd() > pos.getStart()) {

                    byte[] baseAtPos = new byte[]{al.getBase(pos.getStart())};
                    if (baseAtPos[0] == 0) { // gap at position
                        yield "2:";
                    } else { // base at position
                        yield "1:" + new String(baseAtPos);
                    }
                } else { // does not overlap position
                    yield "3:";
                }
            }
            case INSERTION_AT_POS -> {
                // Use a string prefix to enforce grouping rules:
                //    1: alignments with a base at the position
                //    2: alignments with a gap at the position
                //    3: alignment that do not overlap the position (or are on a different chromosome)
                if (pos != null &&
                        al.getChr().equals(pos.getChr()) &&
                        al.getAlignmentStart() <= pos.getStart() &&
                        al.getAlignmentEnd() > pos.getStart()) {
                    int insertionBaseCount = 0;
                    AlignmentBlock leftInsertion = al.getInsertionAt(pos.getStart() + 1);
                    if (leftInsertion != null) {
                        insertionBaseCount += leftInsertion.getLength();
                    }
                    AlignmentBlock rightInsertion = al.getInsertionAt(pos.getStart());
                    if (rightInsertion != null) {
                        insertionBaseCount += rightInsertion.getLength();
                    }
                    yield insertionBaseCount;

                } else {
                    yield 0;
                }
            }
            case MOLECULAR_ANNOTATION_AT_POS -> {
                // Groups are ordered FIRE, MSP, nucleosome, reads with no annotation at the position, and finally
                // (as the null group) reads that do not overlap it
                if (pos != null &&
                        al.getChr().equals(pos.getChr()) &&
                        al.getAlignmentStart() <= pos.getStart() &&
                        al.getAlignmentEnd() > pos.getStart()) {

                    MolecularAnnotations annotations = al.getMolecularAnnotations();
                    MolecularAnnotations.Annotation annotation =
                            annotations == null ? null : annotations.annotationAt(pos.getStart());
                    yield annotation == null ? NO_ANNOTATION_GROUP_VALUE : annotation.type().label;
                } else {
                    yield null;
                }
            }
            case MOVIE -> {
                readNameParts = al.getReadName().split("/");
                if (readNameParts.length < 3) {
                    yield "";
                }
                movieName = readNameParts[0];
                yield movieName; // group PacBio reads by movie
            }
            case ZMW -> {
                readNameParts = al.getReadName().split("/");
                if (readNameParts.length < 3) {
                    yield "";
                }
                movieName = readNameParts[0];
                zmw = readNameParts[1];
                yield movieName + "/" + zmw; // group PacBio reads by ZMW
            }
            case MAPPING_QUALITY -> al.getMappingQuality();
            case DUPLICATE -> al.isDuplicate() ? "duplicate" : "non-duplicate";
            case SELECTED -> renderOptions.getSelectedReadNames().containsKey(al.getReadName()) ? "SELECTED" : "";
        };
    }

    interface BucketCollection {

        Range getRange();

        void set(int idx, PriorityQueue<Alignment> bucket);

        PriorityQueue<Alignment> get(int idx);

        Alignment pollNext(int bucketNumber);

        void finishedAdding();

        int getBucketCount();
    }

    /**
     * Dense array implementation of BucketCollection.  Assumption is all or nearly all the genome region is covered
     * with reads.
     */
    static class DenseBucketCollection implements BucketCollection {

        Range range;
        final PriorityQueue[] bucketArray;
        final BitSet occupied;

        DenseBucketCollection(int bucketCount, Range range) {
            this.bucketArray = new PriorityQueue[bucketCount];
            this.occupied = new BitSet(bucketCount);
            this.range = range;
        }

        public void set(int idx, PriorityQueue<Alignment> bucket) {
            bucketArray[idx] = bucket;
            if (bucket != null) {
                occupied.set(idx);
            } else {
                occupied.clear(idx);
            }
        }

        public PriorityQueue<Alignment> get(int idx) {
            return bucketArray[idx];
        }

        public int getBucketCount() {
            return this.bucketArray.length;
        }

        public Range getRange() {
            return range;
        }

        /**
         * Remove and return the next alignment from the first occupied bucket at or after bucketNumber.
         */
        public Alignment pollNext(int bucketNumber) {

            if (bucketNumber < 0) {
                log.warn("Negative bucket number: " + bucketNumber);
                bucketNumber = 0;
            }

            while (bucketNumber < bucketArray.length) {
                int idx = occupied.nextSetBit(bucketNumber);
                if (idx < 0 || idx >= bucketArray.length) {
                    return null;
                }
                PriorityQueue<Alignment> bucket = bucketArray[idx];
                if (bucket == null || bucket.isEmpty()) {
                    bucketArray[idx] = null;
                    occupied.clear(idx);
                    bucketNumber = idx + 1;
                    continue;
                }
                Alignment alignment = bucket.remove();
                if (bucket.isEmpty()) {
                    bucketArray[idx] = null;
                    occupied.clear(idx);
                }
                return alignment;
            }
            return null;
        }

        public void finishedAdding() {
            // nothing to do
        }
    }


    /**
     * "Sparse" implementation of an alignment BucketCollection.  Assumption is there are small clusters of alignments
     * along the genome, with mostly "white space".
     */
    static class SparseBucketCollection implements BucketCollection {

        Range range;
        boolean finished = false;
        final TreeMap<Integer, PriorityQueue<Alignment>> buckets;

        SparseBucketCollection(Range range) {
            this.range = range;
            this.buckets = new TreeMap<>();
        }

        public void set(int idx, PriorityQueue<Alignment> bucket) {
            if (finished) {
                log.error("Error: bucket added after finishAdding() called");
            }
            if (bucket != null) {
                buckets.put(idx, bucket);
            } else {
                buckets.remove(idx);
            }
        }

        public PriorityQueue<Alignment> get(int idx) {
            return buckets.get(idx);
        }

        public Range getRange() {
            return range;
        }

        /**
         * Remove and return the next alignment from the first occupied bucket at or after bucketNumber.
         *
         * @param bucketNumber -- the bucket index for the alignments, essentially the position relative to the start
         *                     of this packing interval
         * @return the next alignment at or after bucketNumber, or null if there are none.
         */
        public Alignment pollNext(int bucketNumber) {
            while (true) {
                Map.Entry<Integer, PriorityQueue<Alignment>> entry = buckets.ceilingEntry(bucketNumber);
                if (entry == null) {
                    return null;
                }
                PriorityQueue<Alignment> bucket = entry.getValue();
                if (bucket.isEmpty()) {
                    buckets.remove(entry.getKey());
                    continue;
                }
                Alignment alignment = bucket.remove();
                if (bucket.isEmpty()) {
                    buckets.remove(entry.getKey());
                }
                return alignment;
            }
        }

        public void finishedAdding() {
            finished = true;
        }

        public int getBucketCount() {
            return Integer.MAX_VALUE;
        }
    }

    /**
     * Orders molecular annotation groups by annotation type, most open chromatin first.
     */
    private static class MolecularAnnotationComparator implements Comparator<Object> {

        private static final List<String> ORDER = List.of(
                MolecularAnnotations.Type.FIRE.label,
                MolecularAnnotations.Type.MSP.label,
                MolecularAnnotations.Type.NUCLEOSOME.label,
                NO_ANNOTATION_GROUP_VALUE,
                NULL_GROUP_VALUE);

        @Override
        public int compare(Object o0, Object o1) {
            return ORDER.indexOf(o0.toString()) - ORDER.indexOf(o1.toString());
        }
    }

    private static class PairOrientationComparator implements Comparator<Object> {
        private final List<AlignmentTrack.OrientationType> orientationTypes;
        //private final Set<String> orientationNames = new HashSet<String>(AlignmentTrack.OrientationType.values().length);

        public PairOrientationComparator() {
            orientationTypes = Arrays.asList(AlignmentTrack.OrientationType.values());
//            for(AlignmentTrack.OrientationType type: orientationTypes){
//                orientationNames.add(type.name());
//            }
        }

        @Override
        public int compare(Object o0, Object o1) {
            String s0 = o0.toString();
            String s1 = o1.toString();
            if (s0 != null && s1 != null) {
                AlignmentTrack.OrientationType t0 = AlignmentTrack.OrientationType.valueOf(s0);
                AlignmentTrack.OrientationType t1 = AlignmentTrack.OrientationType.valueOf(s1);
                return orientationTypes.indexOf(t0) - orientationTypes.indexOf(t1);
            } else if (s0 == null ^ s1 == null) {
                //exactly one is null
                return s0 == null ? 1 : -1;
            } else {
                //both null
                return 0;
            }

        }
    }

}
