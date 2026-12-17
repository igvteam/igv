package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.junit.Test;

import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

public class InsertionPopupTextTest {

    /**
     * Base qualities are optional.  Long insertions are abbreviated, which should not assume there are qualities.
     */
    @Test
    public void longInsertionWithoutQualities() {
        String text = popupText("*");
        assertTrue(text.contains("Insertion (60 bases)"));
        assertFalse(text.contains("Qualities"));

        assertTrue(popupText("I".repeat(80)).contains("Qualities: 40,40"));
    }

    private static String popupText(String qualities) {
        SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", 1000000));
        SAMRecord record = new SAMRecord(header);
        record.setReadName("read");
        record.setReferenceName("chr1");
        record.setAlignmentStart(100);
        record.setCigarString("10M60I10M");
        record.setReadString("A".repeat(80));
        record.setBaseQualityString(qualities);
        SAMAlignment alignment = new SAMAlignment(record);
        alignment.getInsertions()[0].setPixelRange(5, 7);
        return alignment.getAlignmentValueString(109, 6, null);
    }
}
