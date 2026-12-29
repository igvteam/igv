package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.igv.AbstractHeadlessTest;
import org.igv.feature.Range;
import org.igv.prefs.Constants;
import org.igv.prefs.IGVPreferences;
import org.igv.prefs.PreferencesManager;
import org.igv.track.Track;
import org.junit.Test;

import java.util.*;

import static org.junit.Assert.*;

public class AlignmentPackerTest extends AbstractHeadlessTest {

    @Test
    public void testDenseAndSparseBucketCollectionPolling() {
        Range range = new Range("chr1", 0, 20);
        verifyBucketCollection(new AlignmentPacker.DenseBucketCollection(20, range));
        verifyBucketCollection(new AlignmentPacker.SparseBucketCollection(range));
    }

    private void verifyBucketCollection(AlignmentPacker.BucketCollection collection) {
        SAMFileHeader header = createHeader(1000);
        Alignment r1 = createRead(header, "r1", 3, "10M");
        Alignment r2 = createRead(header, "r2", 3, "20M");
        Alignment r3 = createRead(header, "r3", 11, "10M");

        Comparator<Alignment> byLength = Comparator.comparingInt(a -> -(a.getEnd() - a.getStart()));
        PriorityQueue<Alignment> bucket2 = new PriorityQueue<>(byLength);
        bucket2.add(r1);
        bucket2.add(r2);
        collection.set(2, bucket2);
        // Empty bucket should be skipped and cleaned up during pollNext
        collection.set(5, new PriorityQueue<>(byLength));
        PriorityQueue<Alignment> bucket10 = new PriorityQueue<>(byLength);
        bucket10.add(r3);
        collection.set(10, bucket10);
        collection.finishedAdding();

        // Negative bucketNumber clamps cleanly to the first occupied bucket
        assertSame(r2, collection.pollNext(-3));
        assertNotNull(collection.get(2));
        assertSame(r1, collection.pollNext(0));
        assertNull(collection.get(2));

        // Advances past stale empty bucket 5 to bucket 10 and drains it
        assertSame(r3, collection.pollNext(2));
        assertNull(collection.get(5));
        assertNull(collection.get(10));

        assertNull(collection.pollNext(0));
        assertNull(collection.pollNext(100));
    }

    @Test
    public void testPackAlignmentsSparseSpanOverTenMb() {
        int farStart = AlignmentPacker.tenMB + 2_000_000;
        SAMFileHeader header = createHeader(farStart + 1000);

        List<Alignment> alignments = Arrays.asList(
                createRead(header, "near1", 101, "50M"),
                createRead(header, "near2", 121, "50M"),
                createRead(header, "near3", 201, "50M"),
                createRead(header, "far1", farStart + 1, "50M"),
                createRead(header, "far2", farStart + 11, "50M")
        );

        AlignmentInterval interval = new AlignmentInterval(
                "chr1", 0, farStart + 1000, alignments, EmptyAlignmentCounts.getInstance(), null, null, null);
        RenderOptions options = new RenderOptions(null);

        PackedAlignments packed = new AlignmentPacker().packAlignments(
                interval, options, null, Track.DisplayMode.EXPANDED);

        List<Row> rows = packed.get("");
        assertEquals(2, rows.size());
        assertEquals(3, rows.get(0).alignments.size());
        assertEquals(2, rows.get(1).alignments.size());
        assertNonOverlapping(rows);
    }

    @Test
    public void testPackAlignmentsViewAsPairs() {
        SAMFileHeader header = createHeader(1000);

        Alignment pairLeft = createPairedRead(header, "pairA", 101, 301, "50M", true);
        Alignment gapRead = createRead(header, "gap", 201, "50M");
        Alignment pairRight = createPairedRead(header, "pairA", 301, 101, "50M", false);
        Alignment trailingRead = createRead(header, "after", 353, "50M");

        List<Alignment> alignments = Arrays.asList(pairLeft, gapRead, pairRight, trailingRead);
        AlignmentInterval interval = new AlignmentInterval(
                "chr1", 0, 1000, alignments, EmptyAlignmentCounts.getInstance(), null, null, null);
        RenderOptions options = new RenderOptions(null);
        options.setViewPairs(true);

        PackedAlignments packed = new AlignmentPacker().packAlignments(
                interval, options, null, Track.DisplayMode.EXPANDED);

        List<Row> rows = packed.get("");
        assertEquals(2, rows.size());

        // Row 0 holds the paired alignment [100, 350) followed by trailingRead [352, 402)
        assertEquals(2, rows.get(0).alignments.size());
        Alignment first = rows.get(0).alignments.get(0);
        assertTrue(first instanceof PairedAlignment);
        assertEquals(100, first.getStart());
        assertEquals(350, first.getEnd());
        assertEquals("after", rows.get(0).alignments.get(1).getReadName());

        // Gap read [200, 250) overlaps the pair span and must move to row 1
        assertEquals(1, rows.get(1).alignments.size());
        assertEquals("gap", rows.get(1).alignments.get(0).getReadName());
        assertNonOverlapping(rows);
    }

    @Test
    public void testPackAlignmentsSoftClipNearCoordinateZero() {
        IGVPreferences prefs = PreferencesManager.getPreferences();
        String prev = prefs.get(Constants.SAM_SHOW_SOFT_CLIPPED);
        prefs.put(Constants.SAM_SHOW_SOFT_CLIPPED, true);
        try {
            SAMFileHeader header = createHeader(1000);
            // First read starts at 0; second read soft-clips before coordinate 0 (start = -6)
            Alignment edgeRead = createRead(header, "edge", 1, "20M");
            Alignment softClipped = createRead(header, "softclip", 5, "10S20M");
            Alignment downstream = createRead(header, "downstream", 31, "20M");

            assertTrue(softClipped.getStart() < 0);

            List<Alignment> alignments = Arrays.asList(edgeRead, softClipped, downstream);
            AlignmentInterval interval = new AlignmentInterval(
                    "chr1", 0, 1000, alignments, EmptyAlignmentCounts.getInstance(), null, null, null);
            RenderOptions options = new RenderOptions(null);

            PackedAlignments packed = new AlignmentPacker().packAlignments(
                    interval, options, null, Track.DisplayMode.EXPANDED);

            List<Row> rows = packed.get("");
            assertEquals(2, rows.size());

            Set<String> packedNames = new HashSet<>();
            for (Row row : rows) {
                for (Alignment al : row.alignments) {
                    packedNames.add(al.getReadName());
                }
            }
            assertEquals(Set.of("edge", "softclip", "downstream"), packedNames);
            assertNonOverlapping(rows);
        } finally {
            prefs.put(Constants.SAM_SHOW_SOFT_CLIPPED, prev);
        }
    }

    private static void assertNonOverlapping(List<Row> rows) {
        for (Row row : rows) {
            int prevEnd = Integer.MIN_VALUE;
            for (Alignment al : row.alignments) {
                if (prevEnd != Integer.MIN_VALUE) {
                    assertTrue(al.getStart() >= prevEnd + AlignmentPacker.MIN_ALIGNMENT_SPACING);
                }
                prevEnd = al.getEnd();
            }
        }
    }

    private static SAMFileHeader createHeader(int contigLength) {
        SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", contigLength));
        return header;
    }

    private static SAMAlignment createRead(SAMFileHeader header, String name, int start1Based, String cigar) {
        SAMRecord record = new SAMRecord(header);
        record.setReadName(name);
        record.setReferenceName("chr1");
        record.setAlignmentStart(start1Based);
        record.setCigarString(cigar);
        int readLen = record.getCigar().getReadLength();
        record.setReadString("A".repeat(readLen));
        record.setBaseQualityString("I".repeat(readLen));
        return new SAMAlignment(record);
    }

    private static SAMAlignment createPairedRead(SAMFileHeader header, String name, int start1Based,
                                                 int mateStart1Based, String cigar, boolean firstOfPair) {
        SAMRecord record = new SAMRecord(header);
        record.setReadName(name);
        record.setReferenceName("chr1");
        record.setAlignmentStart(start1Based);
        record.setCigarString(cigar);
        int readLen = record.getCigar().getReadLength();
        record.setReadString("A".repeat(readLen));
        record.setBaseQualityString("I".repeat(readLen));
        record.setReadPairedFlag(true);
        record.setProperPairFlag(true);
        record.setMateReferenceName("chr1");
        record.setMateAlignmentStart(mateStart1Based);
        record.setMateUnmappedFlag(false);
        record.setFirstOfPairFlag(firstOfPair);
        record.setSecondOfPairFlag(!firstOfPair);
        return new SAMAlignment(record);
    }
}
