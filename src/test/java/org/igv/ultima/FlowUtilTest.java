package org.igv.ultima;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import org.junit.Test;

import static org.junit.Assert.*;

public class FlowUtilTest {

    // QUAL  I D : : * D I : D :   (I=Q40, D=Q35, :=Q25, *=Q9); with mq:@ (Q31) five bases are below the cutoff
    private static final String QUALS = "IDD::*DI::";

    private static SAMRecord record(String mq, Object tp) {
        SAMFileHeader header = new SAMFileHeader();
        if (mq != null) header.setAttribute("mq", mq);
        SAMRecord r = new SAMRecord(header);
        r.setReadName("r");
        r.setReadString("ACGTACGTAC");
        r.setBaseQualityString(QUALS);
        if (tp != null) r.setAttribute("tp", tp);
        return r;
    }

    @Test
    public void testDense() {
        byte[] dense = {0, 0, 1, -1, 1, 0, 0, -1, 0, 1};
        assertArrayEquals(dense, FlowUtil.getTp(record(null, dense)));
    }

    @Test
    public void testSparse() {
        // quals below Q31 are at index 3, 4, 5, 8, 9
        assertArrayEquals(new byte[]{0, 0, 0, 1, -1, 1, 0, 0, -1, 0}, FlowUtil.getTp(record("@", "+-+-0")));
        assertArrayEquals(new byte[]{0, 0, 0, 1, -1, 1, 0, 0, -1, 0}, FlowUtil.getTp(record("@", "+-+-0")));
    }

    @Test
    public void testAbsentIsAllZeros() {
        SAMRecord r = record("@", null);
        assertTrue(FlowUtil.hasTp(r));
        assertArrayEquals(new byte[10], FlowUtil.getTp(r));
    }

    @Test
    public void testNoTpNoMq() {
        assertFalse(FlowUtil.hasTp(record(null, null)));
    }

    @Test
    public void testErrors() {
        assertNull(FlowUtil.getTp(record("@", "+-+")));       // too short
        assertNull(FlowUtil.getTp(record("@", "+-+-+-")));    // leftover
        assertNull(FlowUtil.getTp(record("@", "+-x-+")));     // bad character
        assertNull(FlowUtil.getTp(record(null, "+-+-+")));    // no mq
        assertNull(FlowUtil.getTp(record("31", "+-+-+")));    // mq not a single character
    }
}
