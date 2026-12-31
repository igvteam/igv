package org.igv.track;

import org.igv.logging.*;
import org.igv.feature.IGVFeature;
import org.igv.feature.PackedFeature;
import org.igv.feature.Strand;
import org.igv.ui.IGV;
import org.igv.ui.util.MessageUtils;
import htsjdk.tribble.Feature;

import java.util.*;

import static org.igv.feature.FeatureUtils.FEATURE_CENTER_COMPARATOR;

/**
 * Represents a table of features, packed so there is no overlap.
 * Features are packed into rows, accessible via {@link #getRows}
 *
 * @author jrobinso
 * @date Oct 7, 2010
 */
public class PackedFeatures<T extends PackedFeature> {
    protected String trackName;
    protected String chr;
    protected int start;
    protected int end;
    protected List<T> features;
    protected List<FeatureRow> rows;
    private static Logger log = LogManager.getLogger(PackedFeatures.class);
    protected int maxFeatureLength = 0;
    protected static int maxLevels = 1000000;
    private Track.DisplayMode displayMode;
    private boolean groupByStrand;

    /**
     * Cache for storing features sorted by center position.   This is used for hotkey feature jumping.
     */
    private List<T> centerSortedFeatures;


    /**
     * Create an empty PackedFeatures object.
     *
     * @param chr
     * @param start
     * @param end
     */
    PackedFeatures(String chr, int start, int end) {
        this.chr = chr;
        this.start = start;
        this.end = end;
        features = Collections.emptyList();
        rows = Collections.emptyList();
    }

    PackedFeatures(String chr, int start, int end, Iterator<T> iter, Track.DisplayMode displayMode, boolean groupByStrand) {
        this.chr = chr;
        this.start = start;
        this.end = end;
        features = new ArrayList<>(100);
        while (iter.hasNext()) {
            T feature = (T) iter.next();
            maxFeatureLength = Math.max(maxFeatureLength,
                    getFeatureEndForPacking(feature) - getFeatureStartForPacking(feature));
            features.add(feature);
        }

        pack(displayMode, groupByStrand);
    }

    public void pack(Track.DisplayMode displayMode, boolean groupByStrand) {

        // Repack if groupByStrand has changed, or if display mode has switched to/from COLLAPSED
        if (this.displayMode == null ||
                this.groupByStrand != groupByStrand ||
                (this.displayMode == Track.DisplayMode.COLLAPSED && displayMode != Track.DisplayMode.COLLAPSED) ||
                (this.displayMode != Track.DisplayMode.COLLAPSED && displayMode == Track.DisplayMode.COLLAPSED)) {

            this.displayMode = displayMode;
            this.groupByStrand = groupByStrand;

            if (groupByStrand) {
                List<T> posFeatures = new ArrayList<>();
                List<T> negFeatures = new ArrayList<>();
                for (T f : features) {
                    if (f instanceof IGVFeature && ((IGVFeature) f).getStrand() == Strand.NEGATIVE) {
                        negFeatures.add(f);
                    } else {
                        posFeatures.add(f);
                    }
                }
                if (displayMode == Track.DisplayMode.COLLAPSED) {
                    rows = Arrays.asList(new FeatureRow((List) posFeatures), new FeatureRow((List) negFeatures));
                } else {
                    rows = packFeatures(posFeatures.iterator());
                    rows.addAll(packFeatures(negFeatures.iterator()));
                }
            } else {

                if (displayMode == Track.DisplayMode.COLLAPSED) {
                    rows = Arrays.asList(new FeatureRow((List) features));
                } else {
                    rows = packFeatures(features.iterator());
                }
            }
        }

        for(int rowIndex = 0; rowIndex < rows.size(); rowIndex++) {
            for(PackedFeature f : rows.get(rowIndex).getFeatures()) {
                f.setPackedRow(rowIndex);
            }
        }
    }


    /**
     * Some types of Features (splice junctions) should be packed on the same row even if start and end overlap.
     * This can be overridden in a subclass
     *
     * @param feature
     * @return
     */
    protected int getFeatureStartForPacking(Feature feature) {
        return feature.getStart();
    }


    /**
     * Some types of Features (splice junctions) should be packed on the same row even if start and end overlap.
     * This can be overridden in a subclass
     *
     * @param feature
     * @return
     */
    protected int getFeatureEndForPacking(Feature feature) {
        return feature.getEnd();
    }

    int getRowCount() {
        return rows.size();
    }

    public boolean containsInterval(String chr, int start, int end) {
        return this.getChr().equals(chr) && start >= this.getStart() && end <= this.getEnd();
    }

    public boolean overlapsInterval(String chr, int start, int end) {
        return this.getChr().equals(chr) && start <= this.end && end >= this.start;
    }

    /**
     * Allocates each feature to the rows such that there is no overlap.
     *
     * @param iter TabixLineReader wrapping the collection of alignments. Note that this should
     *             really be an Iterator<T>, but it can't be subclassed if that's the case.
     */
    List<FeatureRow> packFeatures(Iterator iter) {

        List<FeatureRow> rows = new ArrayList(10);
        if (iter == null || !iter.hasNext()) {
            return rows;
        }

        int totalCount = 0;

        TreeMap<Integer, PriorityQueue<T>> bucketArray = new TreeMap<>();
        Comparator pqComparator = (Comparator<T>) (row1, row2) -> (row2.getEnd() - row2.getStart()) - (row1.getEnd() - row2.getStart());

        // Allocate features to buckets,  1 bucket per base position
        while (iter.hasNext()) {
            T feature = (T) iter.next();

            int bucketNumber = getFeatureStartForPacking(feature);

            PriorityQueue<T> bucket = bucketArray.get(bucketNumber);
            if (bucket == null) {
                bucket = new PriorityQueue<T>(5, pqComparator);
                bucketArray.put(bucketNumber, bucket);
            }
            bucket.add(feature);
            totalCount++;

        }

        // Allocate features to rows, pulling at most 1 per bucket for each row
        FeatureRow currentRow = new FeatureRow();
        int allocatedCount = 0;
        int nextStart = Integer.MIN_VALUE;

        int lastAllocatedCount = -1;
        while (allocatedCount < totalCount && rows.size() < maxLevels) {

            // Check to prevent infinite loops
            if (lastAllocatedCount == allocatedCount) {

                if (IGV.hasInstance()) {
                    String msg = "Infinite loop detected while packing features for track: " +
                            ".<br>Not all features will be shown." +
                            "<br>Please contact igv-team@broadinstitute.org";

                    log.error(msg);
                    MessageUtils.showMessage(msg);
                }
                break;
            }
            lastAllocatedCount = allocatedCount;

            // Next row Loop through alignments until we reach the end of the interval

            PriorityQueue<T> bucket = null;
            // Advance to nextLine occupied bucket

            Map.Entry<Integer, PriorityQueue<T>> entry = bucketArray.ceilingEntry(nextStart);
            while (entry != null) {
                Integer key = entry.getKey();
                bucket = entry.getValue();

                T feature = bucket.poll();

                if (bucket.isEmpty()) {
                    bucketArray.remove(key);
                }
                currentRow.addFeature((PackedFeature) feature);
                nextStart = currentRow.end + FeatureTrack.MINIMUM_FEATURE_SPACING;
                allocatedCount++;
                // Strictly advance past key when nextStart <= key (e.g. zero-length features with spacing 0)
                entry = nextStart <= key ? bucketArray.higherEntry(key) : bucketArray.ceilingEntry(nextStart);
            }


            // We've reached the end of the interval,  start a new row
            if (currentRow.features.size() > 0) {
                rows.add(currentRow);
                lastAllocatedCount = 0;
            }
            currentRow = new FeatureRow();
            nextStart = 0;
        }
        // Add the last row
        if (currentRow.features.size() > 0) {
            rows.add(currentRow);
        }

        return rows;
    }

    public String getChr() {
        return chr;
    }

    public int getStart() {
        return start;
    }

    public int getEnd() {
        return end;
    }

    public List<T> getFeatures() {
        return features;
    }

    public List<FeatureRow> getRows() {
        return rows;
    }

    public int getMaxFeatureLength() {
        return maxFeatureLength;
    }

    public List<T> getCenterSortedFeatures() {
        if(centerSortedFeatures == null && features != null) {
            centerSortedFeatures = new ArrayList<>(features);
            Collections.sort(centerSortedFeatures, FEATURE_CENTER_COMPARATOR);
        }
        return centerSortedFeatures;
    }

    public void setCenterSortedFeatures(List<T> centerSortedFeatures) {
        this.centerSortedFeatures = centerSortedFeatures;
    }

    /**
     * Returns the maximum packed row index among features that overlap the specified range.
     * Assumes that the features list is sorted by start position.  Uses binary search with
     * maxFeatureLength to efficiently find the starting scan position.
     *
     * @param start start of query range
     * @param end   end of query range
     * @return maximum packed row index, or -1 if no features overlap the range
     */
    public int getMaxPackedRow(int start, int end) {
        if (features == null || features.isEmpty()) {
            return -1;
        }

        // Use binary search to find the first feature that could possibly overlap.
        // A feature can overlap [start, end] only if feature.getStart() >= start - maxFeatureLength
        int searchStart = start - maxFeatureLength;
        int lo = 0, hi = features.size() - 1;
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (features.get(mid).getStart() < searchStart) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }

        int maxRow = -1;
        for (int i = lo; i < features.size(); i++) {
            T f = features.get(i);
            if (f.getStart() > end) {
                break;  // No more features can overlap since list is sorted by start
            }
            if (f.getEnd() >= start) {
                maxRow = Math.max(maxRow, ((PackedFeature) f).getPackedRow());
            }
        }
        return maxRow;
    }

    public class FeatureRow {
        int start;
        int end;
        List<PackedFeature> features;

        public FeatureRow() {
            this.features = new ArrayList(100);
        }

        public FeatureRow(List<? extends PackedFeature> features) {
            this.features = new ArrayList<>(features);
        }

        public void addFeature(PackedFeature feature) {
            if (features.isEmpty()) {
                this.start = getFeatureStartForPacking(feature);
            }
            features.add(feature);
            end = getFeatureEndForPacking(feature);
        }

        public List<PackedFeature> getFeatures() {
            return features;
        }


    }
}
