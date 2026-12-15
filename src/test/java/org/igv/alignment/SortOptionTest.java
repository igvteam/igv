package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import org.junit.Test;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Random;

import static org.junit.Assert.assertEquals;

public class SortOptionTest {

    private static final int CENTER = 1050;

    // Read lengths 100, 120, 120, 150 and clipped lengths 0, 20, 60, 0
    private static final String[] CIGARS = {"100M", "20S100M", "50H60M10S", "150M"};

    /**
     * Read length counts hard clipped bases, which are not part of the stored sequence.
     */
    @Test
    public void sortByReadLength() {
        assertEquals(List.of(150, 120, 120, 100), sortedReadLengths(SortOption.READ_LENGTH, false));
        assertEquals(List.of(100, 120, 120, 150), sortedReadLengths(SortOption.READ_LENGTH, true));
    }

    @Test
    public void sortByClippedLength() {
        assertEquals(List.of("50H60M10S", "20S100M"), sortedCigars(SortOption.CLIPPED_LENGTH, false).subList(0, 2));
        assertEquals(List.of("20S100M", "50H60M10S"), sortedCigars(SortOption.CLIPPED_LENGTH, true).subList(2, 4));
    }

    private static List<Integer> sortedReadLengths(SortOption option, boolean invert) {
        List<Integer> lengths = new ArrayList<>();
        for (String cigar : sortedCigars(option, invert)) {
            lengths.add(switch (cigar) {
                case "100M" -> 100;
                case "150M" -> 150;
                default -> 120;
            });
        }
        return lengths;
    }

    private static List<String> sortedCigars(SortOption option, boolean invert) {
        List<Row> rows = rows();
        Collections.shuffle(rows, new Random(42));
        rows.sort(option.getComparator(CENTER, (byte) 0, null, invert));

        List<String> cigars = new ArrayList<>();
        for (Row row : rows) {
            cigars.add(row.getAlignments().get(0).getCigarString());
        }
        return cigars;
    }

    private static List<Row> rows() {
        SAMFileHeader header = new SAMFileHeader();
        List<Row> rows = new ArrayList<>();
        for (String cigar : CIGARS) {
            SAMRecord record = new SAMRecord(header);
            record.setReadName(cigar);
            record.setAlignmentStart(1001);
            record.setCigarString(cigar);
            Row row = new Row();
            row.addAlignment(new SAMAlignment(record));
            rows.add(row);
        }
        return rows;
    }
}
