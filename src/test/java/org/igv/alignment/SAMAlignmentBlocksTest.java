package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.igv.prefs.Constants;
import org.igv.prefs.IGVPreferences;
import org.igv.prefs.PreferencesManager;
import org.junit.Test;

import java.util.Arrays;

import static org.junit.Assert.*;

public class SAMAlignmentBlocksTest {

    private static SAMRecord createRecord(String cigar, int readLen, int alignmentStart) {
        SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", 1_000_000));
        SAMRecord record = new SAMRecord(header);
        record.setReadName("read1");
        record.setReferenceName("chr1");
        record.setAlignmentStart(alignmentStart);
        record.setCigarString(cigar);
        byte[] bases = new byte[readLen];
        byte[] quals = new byte[readLen];
        Arrays.fill(bases, (byte) 'A');
        Arrays.fill(quals, (byte) 30);
        record.setReadBases(bases);
        record.setBaseQualities(quals);
        return record;
    }

    @Test
    public void testSingleBlockMatchFastPath() {
        SAMAlignment m = new SAMAlignment(createRecord("10M", 10, 101));
        assertEquals(1, m.getAlignmentBlocks().length);
        assertEquals(100, m.getAlignmentBlocks()[0].getStart());
        assertEquals(10, m.getAlignmentBlocks()[0].getLength());
        assertEquals('M', m.getAlignmentBlocks()[0].getCigarOperator());
        assertEquals(0, m.getInsertions().length);
        assertNull(m.getGaps());
        assertEquals(100, m.getStart());
        assertEquals(110, m.getEnd());

        SAMAlignment eq = new SAMAlignment(createRecord("8=", 8, 201));
        assertEquals(1, eq.getAlignmentBlocks().length);
        assertEquals('=', eq.getAlignmentBlocks()[0].getCigarOperator());
        assertEquals(0, eq.getInsertions().length);
        assertSame(m.getInsertions(), eq.getInsertions());

        SAMAlignment mm = new SAMAlignment(createRecord("6X", 6, 301));
        assertEquals(1, mm.getAlignmentBlocks().length);
        assertEquals('X', mm.getAlignmentBlocks()[0].getCigarOperator());
        assertEquals(0, mm.getInsertions().length);
    }

    @Test
    public void testSoftClippedBlocksWithPreferenceToggle() {
        IGVPreferences prefs = PreferencesManager.getPreferences();
        String prev = prefs.get(Constants.SAM_SHOW_SOFT_CLIPPED);
        try {
            prefs.put(Constants.SAM_SHOW_SOFT_CLIPPED, false);
            SAMAlignment hidden = new SAMAlignment(createRecord("2H5S10M3S4H", 18, 101));
            assertEquals(1, hidden.getAlignmentBlocks().length);
            assertEquals(100, hidden.getStart());
            assertEquals(110, hidden.getEnd());
            assertEquals(5, hidden.getAlignmentBlocks()[0].getBasesOffset());
            assertEquals(0, hidden.getInsertions().length);

            SAMAlignment allClipHidden = new SAMAlignment(createRecord("10S", 10, 101));
            assertEquals(0, allClipHidden.getAlignmentBlocks().length);
            assertEquals(0, allClipHidden.getInsertions().length);

            prefs.put(Constants.SAM_SHOW_SOFT_CLIPPED, true);
            SAMAlignment shown = new SAMAlignment(createRecord("5S10M3S", 18, 101));
            assertEquals(3, shown.getAlignmentBlocks().length);
            assertTrue(shown.getAlignmentBlocks()[0].isSoftClip());
            assertFalse(shown.getAlignmentBlocks()[1].isSoftClip());
            assertTrue(shown.getAlignmentBlocks()[2].isSoftClip());
            assertEquals(95, shown.getStart());
            assertEquals(113, shown.getEnd());
        } finally {
            prefs.put(Constants.SAM_SHOW_SOFT_CLIPPED, prev);
        }
    }

    @Test
    public void testMergeAdjacentOperators() {
        SAMAlignment mergedMatch = new SAMAlignment(createRecord("5M5M", 10, 101));
        assertEquals(1, mergedMatch.getAlignmentBlocks().length);
        assertEquals(10, mergedMatch.getAlignmentBlocks()[0].getLength());
        assertEquals(0, mergedMatch.getInsertions().length);
    }

    @Test
    public void testIndelsAndSpliceGaps() {
        SAMAlignment ins = new SAMAlignment(createRecord("5M2I5M", 12, 101));
        assertEquals(2, ins.getAlignmentBlocks().length);
        assertEquals(1, ins.getInsertions().length);
        assertEquals(2, ins.getInsertions()[0].getLength());
        assertNull(ins.getGaps());

        SAMAlignment del = new SAMAlignment(createRecord("5M3D5M", 10, 101));
        assertEquals(2, del.getAlignmentBlocks().length);
        assertEquals(0, del.getInsertions().length);
        assertEquals(1, del.getGaps().size());
        assertEquals(3, del.getGaps().get(0).getnBases());

        SAMAlignment splice = new SAMAlignment(createRecord("5M100N6M", 11, 101));
        assertEquals(2, splice.getAlignmentBlocks().length);
        assertEquals(0, splice.getInsertions().length);
        assertEquals(1, splice.getGaps().size());
        SpliceGap gap = (SpliceGap) splice.getGaps().get(0);
        assertEquals(100, gap.getnBases());
        assertEquals(5, gap.getFlankingLeft());
        assertEquals(6, gap.getFlankingRight());
    }
}
