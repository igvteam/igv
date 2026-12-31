package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.igv.AbstractHeadlessTest;
import org.igv.alignment.reader.AlignmentReader;
import org.igv.alignment.reader.AlignmentReaderFactory;
import org.igv.util.TestUtils;
import org.junit.Test;
import java.util.Iterator;
import static org.junit.Assert.*;

/**
 * @author jacob
 * @date 2013-Oct-31
 */
public class DenseAlignmentCountsTest extends AbstractHeadlessTest {

    /**
     * Test for IGV-2047, make sure we guard against the boundaries properly
     * @throws Exception
     */
    @Test
    public void testGetMaxCount_smallInterval() throws Exception {
        int fullIntervals = 0;
        int extraLength = DenseAlignmentCounts.MAX_COUNT_INTERVAL / 4 + 2;
        tstGetMaxCount(0, fullIntervals, extraLength);
    }

    /**
     * More normal case of largish interval
     * @throws Exception
     */
    @Test
    public void testGetMaxCount_LargeInterval() throws Exception {
        int fullIntervals = 10;
        int extraLength = DenseAlignmentCounts.MAX_COUNT_INTERVAL / 4 + 2;
        tstGetMaxCount(0, fullIntervals, extraLength);
    }

    @Test
    public void testEqBase() throws Exception {
        String chr = "chr1";
        int start = 59300;
        int end = 59400;
        String path = TestUtils.DATA_DIR + "bam/squeeze.sam";
        DenseAlignmentCounts daCounts = new DenseAlignmentCounts(start, end, null);

        AlignmentReader reader = AlignmentReaderFactory.getReader(path, false);
        Iterator<Alignment> iter = reader.iterator();
        while (iter.hasNext()) {
            Alignment al = iter.next();
            daCounts.incCounts(al);
        }
        int count = daCounts.getCount(59303, (byte) '=');
        assertEquals(3, count);

    }

    @Test
    public void testStraddlingBlocksDeletionsAndNonAcgtnBases() {
        SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", 1000));

        // 0-based blocks [95, 103) and [107, 113) straddling [100, 110), deletion [103, 107)
        SAMAlignment posRead = createAlignment(header, "pos", 96, "8M4D6M", "AAAAARACGTAATT", false);
        // 0-based deletions [99, 104) and [109, 114) straddling [100, 110), block [104, 109) with lowercase IUPAC 'r'
        SAMAlignment negRead = createAlignment(header, "neg", 98, "2M5D5M5D2M", "AAcrGTNAA", true);

        DenseAlignmentCounts dense = new DenseAlignmentCounts(100, 110, null);
        dense.incCounts(posRead);
        dense.incCounts(negRead);

        // Positions outside [100, 110) are not counted
        assertEquals(0, dense.getTotalCount(99));
        assertEquals(0, dense.getDelCount(99));
        assertEquals(0, dense.getTotalCount(110));
        assertEquals(0, dense.getDelCount(110));

        // Left-straddling block (pos 100..102 = R, A, C) and right-straddling block (pos 107..109 = G, T, A)
        assertEquals(1, dense.getPosCount(100, (byte) 'R'));
        assertEquals(0, dense.getNegCount(100, (byte) 'R'));
        assertEquals(1, dense.getCount(100, (byte) 'r'));
        assertEquals(1, dense.getPosCount(101, (byte) 'A'));
        assertEquals(1, dense.getPosCount(102, (byte) 'C'));
        assertEquals(1, dense.getPosCount(107, (byte) 'G'));
        assertEquals(1, dense.getPosCount(108, (byte) 'T'));
        assertEquals(1, dense.getPosCount(109, (byte) 'A'));

        // Negative-strand lowercase IUPAC base at 105 folds to 'R'
        assertEquals(1, dense.getNegCount(105, (byte) 'R'));
        assertEquals(1, dense.getNegCount(105, (byte) 'r'));
        assertEquals(0, dense.getPosCount(105, (byte) 'R'));
        assertEquals(1, dense.getCount(105, (byte) 'R'));
        assertTrue(dense.getBases().contains((byte) 'R'));

        // Unseen non-ACGTN base returns 0 without throwing
        assertEquals(0, dense.getCount(100, (byte) 'Y'));
        assertEquals(0, dense.getPosCount(100, (byte) 'Y'));
        assertEquals(0, dense.getNegCount(100, (byte) 'Y'));

        // Deletions inside [100, 110): [100, 104) from negRead, [103, 107) from posRead, 109 from negRead
        assertEquals(1, dense.getDelCount(100));
        assertEquals(2, dense.getDelCount(103));
        assertEquals(1, dense.getDelCount(106));
        assertEquals(0, dense.getDelCount(107));
        assertEquals(1, dense.getDelCount(109));

        // SparseAlignmentCounts stays consistent across blocks and deletions at tile boundaries
        SparseAlignmentCounts sparse = new SparseAlignmentCounts(100, 110, null);
        sparse.incCounts(posRead);
        sparse.incCounts(negRead);
        assertEquals(1, sparse.getTotalCount(99));
        assertEquals(1, sparse.getDelCount(99));
        assertEquals(1, sparse.getTotalCount(110));
        assertEquals(1, sparse.getDelCount(110));
    }

    private static SAMAlignment createAlignment(SAMFileHeader header, String name, int start1Based,
                                                String cigar, String seq, boolean negStrand) {
        SAMRecord record = new SAMRecord(header);
        record.setReadName(name);
        record.setReferenceName("chr1");
        record.setAlignmentStart(start1Based);
        record.setCigarString(cigar);
        record.setReadString(seq);
        record.setBaseQualityString("I".repeat(seq.length()));
        record.setReadNegativeStrandFlag(negStrand);
        return new SAMAlignment(record);
    }

    private void tstGetMaxCount(int start, int fullIntervals, int extraLength) {
        int mci = DenseAlignmentCounts.MAX_COUNT_INTERVAL;
        int end = start + fullIntervals * mci + extraLength;
        DenseAlignmentCounts daCounts = new DenseAlignmentCounts(start, end, null);

        int[] queryStarts = {start, start + 50, start + mci, start + mci + 50, start, start, start, start + 10};
        int[] queryLengths = {50, 50, 50, 50, (int) (mci * 1.5), 2 * mci, (int) (2.5 * mci), end - start + 10};
        for (int ii = 0; ii < queryStarts.length; ii++) {
            int queryStart = queryStarts[ii];
            int queryEnd = queryStart + queryLengths[ii];
            daCounts.getMaxCount(start, queryEnd);
        }

    }
}
