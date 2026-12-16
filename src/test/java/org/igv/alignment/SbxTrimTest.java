package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.junit.Test;

import static org.junit.Assert.*;

public class SbxTrimTest {

    /**
     * A read with no tails to trim is its own trimmed alignment.  Its popup text should not recurse.
     */
    @Test
    public void testPopupTextWithHiddenTails() {
        RenderOptions hideTails = new RenderOptions(null) {
            @Override
            public boolean isHideTailSbx() {
                return true;
            }
        };

        SAMAlignment noTails = alignment("I".repeat(100));
        assertSame(noTails, noTails.trimSimplexTails());
        assertTrue(noTails.getAlignmentValueString(0, -1, hideTails).contains("Cigar = 100M"));

        SAMAlignment withTail = alignment("!".repeat(20) + "I".repeat(80));
        withTail.trimSimplexTails();
        assertTrue(withTail.getAlignmentValueString(0, -1, hideTails).contains("Cigar = 80M"));
    }

    private static SAMAlignment alignment(String qualities) {
        SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", 1000000));
        SAMRecord record = new SAMRecord(header);
        record.setReadName("read");
        record.setReferenceName("chr1");
        record.setAlignmentStart(100);
        record.setCigarString("100M");
        record.setReadString("A".repeat(100));
        record.setBaseQualityString(qualities);
        return new SAMAlignment(record);
    }
}
