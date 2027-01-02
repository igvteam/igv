package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.concurrent.atomic.AtomicReference;

import static org.junit.Assert.*;

public class InsertionManagerTest {

    private static final String CHR = "chr1";
    private SAMFileHeader header;

    @Before
    public void setUp() {
        InsertionManager.getInstance().clear();
        header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord(CHR, 1_000_000));
    }

    @After
    public void tearDown() {
        InsertionManager.getInstance().clear();
    }

    private Alignment createAlignment(String name, int start1Based, String cigar, int readLen) {
        SAMRecord record = new SAMRecord(header);
        record.setReadName(name);
        record.setReferenceName(CHR);
        record.setAlignmentStart(start1Based);
        record.setCigarString(cigar);
        record.setReadString("A".repeat(readLen));
        record.setBaseQualityString("I".repeat(readLen));
        return new SAMAlignment(record);
    }

    @Test
    public void testGetInsertionsRangeFiltering() {
        // SAM alignmentStart is 1-based; 10M followed by insertion puts insertion start at (start1Based - 1) + 10.
        List<Alignment> alignments = List.of(
                createAlignment("r1", 91, "10M5I10M", 25),   // insertion at 100, size 5 (100..105)
                createAlignment("r2", 141, "10M10I10M", 30), // insertion at 150, size 10 (150..160)
                createAlignment("r3", 191, "10M4I10M", 24)   // insertion at 200, size 4 (200..204)
        );
        InsertionManager.getInstance().processAlignments(CHR, alignments);

        // Inclusive lower boundary: position + size == start (100 + 5 == 105)
        // Inclusive upper boundary: position == end (200 == 200)
        List<InsertionMarker> allThree = InsertionManager.getInstance().getInsertions(CHR, 105, 200);
        assertNotNull(allThree);
        assertEquals(3, allThree.size());

        // Narrow window excluding r1 (100 + 5 < 106) and r3 (200 > 199)
        List<InsertionMarker> middleOnly = InsertionManager.getInstance().getInsertions(CHR, 106, 199);
        assertNotNull(middleOnly);
        assertEquals(1, middleOnly.size());
        assertEquals(new InsertionMarker(150, 10), middleOnly.get(0));

        // Window with no matching insertions returns empty list
        List<InsertionMarker> none = InsertionManager.getInstance().getInsertions(CHR, 500, 600);
        assertNotNull(none);
        assertTrue(none.isEmpty());
    }

    @Test
    public void testProcessAlignmentsTracksMaxInsertionSize() {
        List<Alignment> alignments = List.of(
                createAlignment("r1", 91, "10M5I10M", 25),
                createAlignment("r2", 91, "10M15I10M", 35),
                createAlignment("r3", 91, "10M8I10M", 28)
        );
        InsertionManager.getInstance().processAlignments(CHR, alignments);

        List<InsertionMarker> result = InsertionManager.getInstance().getInsertions(CHR, 90, 120);
        assertNotNull(result);
        assertEquals(1, result.size());
        assertEquals(100, result.get(0).position);
        assertEquals(15, result.get(0).size);
    }

    @Test
    public void testProcessAlignmentsWithoutInsertionsDoesNotCreateMap() {
        List<Alignment> alignments = List.of(
                createAlignment("r1", 100, "50M", 50),
                createAlignment("r2", 200, "50M", 50)
        );
        InsertionManager.getInstance().processAlignments(CHR, alignments);

        assertNull(InsertionManager.getInstance().getInsertions(CHR, 0, 1000));
    }

    @Test
    public void testClearRemovesInsertions() {
        InsertionManager.getInstance().processAlignments(
                CHR, Collections.singletonList(createAlignment("r1", 91, "10M5I10M", 25)));
        assertEquals(1, InsertionManager.getInstance().getInsertions(CHR, 0, 1000).size());

        InsertionManager.getInstance().clear();
        assertNull(InsertionManager.getInstance().getInsertions(CHR, 0, 1000));
    }

    @Test
    public void testConcurrentProcessAlignmentsAndGetInsertions() throws InterruptedException {
        InsertionManager mgr = InsertionManager.getInstance();
        int batches = 50;
        int perBatch = 40;
        List<List<Alignment>> allBatches = new ArrayList<>(batches);
        for (int b = 0; b < batches; b++) {
            List<Alignment> batch = new ArrayList<>(perBatch);
            for (int i = 0; i < perBatch; i++) {
                int start = 100 + (b * perBatch + i) * 50;
                batch.add(createAlignment("r_" + b + "_" + i, start, "10M5I10M", 25));
            }
            allBatches.add(batch);
        }

        // Seed one batch so getInsertions traverses a non-null map immediately.
        mgr.processAlignments(CHR, allBatches.get(0));

        AtomicReference<Throwable> failure = new AtomicReference<>();
        Thread writer = new Thread(() -> {
            try {
                for (int b = 1; b < batches; b++) {
                    mgr.processAlignments(CHR, allBatches.get(b));
                }
            } catch (Throwable t) {
                failure.compareAndSet(null, t);
            }
        });
        Thread reader = new Thread(() -> {
            try {
                for (int i = 0; i < 500; i++) {
                    List<InsertionMarker> res = mgr.getInsertions(CHR, 0, 200_000);
                    assertNotNull(res);
                }
            } catch (Throwable t) {
                failure.compareAndSet(null, t);
            }
        });

        writer.start();
        reader.start();
        writer.join();
        reader.join();

        assertNull("Unexpected concurrent error: " + failure.get(), failure.get());
        assertEquals(batches * perBatch, mgr.getInsertions(CHR, 0, 200_000).size());
    }
}
