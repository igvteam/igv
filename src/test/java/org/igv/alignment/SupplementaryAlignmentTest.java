package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.junit.Test;

import static org.junit.Assert.*;

public class SupplementaryAlignmentTest {

    private static final String SA = "chr1,5000,+,100M50S,60,0;chr1,9000,+,120S30M,60,0;";

    /**
     * A read tied with a supplementary alignment on leading clip length has no definite read order, so no neighbors,
     * whichever supplementary alignment it is tied with.  It still has a position in the list.
     */
    @Test
    public void testTiedLeadingClip() {
        SAMAlignment tiedWithFirst = alignment("90M60S");
        assertEquals(0, SupplementaryAlignment.getInsertionIndex(tiedWithFirst, tiedWithFirst.getSupplementaryAlignments()));
        assertNull(SupplementaryAlignment.getAdjacentSupplementaryReads(tiedWithFirst));

        SAMAlignment tiedWithLast = alignment("120S30M");
        assertEquals(1, SupplementaryAlignment.getInsertionIndex(tiedWithLast, tiedWithLast.getSupplementaryAlignments()));
        assertNull(SupplementaryAlignment.getAdjacentSupplementaryReads(tiedWithLast));
    }

    @Test
    public void testUnambiguousNeighbors() {
        SupplementaryAlignment.SupplementaryNeighbors middle = SupplementaryAlignment.getAdjacentSupplementaryReads(alignment("100S20M30S"));
        assertEquals(4999, middle.previous().getStart());
        assertEquals(8999, middle.next().getStart());

        SupplementaryAlignment.SupplementaryNeighbors last = SupplementaryAlignment.getAdjacentSupplementaryReads(alignment("130S20M"));
        assertEquals(8999, last.previous().getStart());
        assertNull(last.next());
    }

    private static SAMAlignment alignment(String cigar) {
        SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", 1000000));
        SAMRecord record = new SAMRecord(header);
        record.setReadName("read");
        record.setReferenceName("chr1");
        record.setAlignmentStart(100);
        record.setCigarString(cigar);
        record.setReadString("A".repeat(150));
        record.setBaseQualityString("I".repeat(150));
        record.setAttribute("SA", SA);
        return new SAMAlignment(record);
    }
}
