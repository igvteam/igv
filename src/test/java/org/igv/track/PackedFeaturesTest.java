package org.igv.track;

import htsjdk.tribble.Feature;
import org.igv.AbstractHeadlessTest;
import org.igv.feature.PackedFeature;
import org.junit.Test;

import java.util.Arrays;
import java.util.List;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

/**
 * @author jrobinso
 * @date Jun 10, 2011
 */
public class PackedFeaturesTest extends AbstractHeadlessTest {

    /**
     * Simple test of packing a list of 4 overlapping features.  The row count after packing should be 4.
     *
     * @throws Exception
     */
    @Test
    public void testGetRows() throws Exception {

        List<TestFeature> features = Arrays.asList(
                new TestFeature("chr1", 1, 100),
                new TestFeature("chr1", 2, 101),
                new TestFeature("chr1", 3, 102),
                new TestFeature("chr1", 4, 103));


        PackedFeatures<TestFeature> pf = new PackedFeatures("chr1", 0, 1000, features.iterator(), Track.DisplayMode.EXPANDED,  false );
        assertEquals(4, pf.getRowCount());

    }

    @Test
    public void testZeroLengthFeaturesAtSamePosition() {
        TestFeature z1 = new TestFeature("chr1", 100, 100);
        TestFeature z2 = new TestFeature("chr1", 100, 100);
        TestFeature z3 = new TestFeature("chr1", 100, 100);
        TestFeature after = new TestFeature("chr1", 120, 150);

        List<TestFeature> features = Arrays.asList(z1, z2, z3, after);
        PackedFeatures<TestFeature> pf = new PackedFeatures<>("chr1", 0, 1000, features.iterator(), Track.DisplayMode.EXPANDED, false);

        assertEquals(3, pf.getRowCount());
        assertEquals(2, pf.getRows().get(0).getFeatures().size());
        assertEquals(1, pf.getRows().get(1).getFeatures().size());
        assertEquals(1, pf.getRows().get(2).getFeatures().size());
        assertEquals(0, after.getPackedRow());
    }

    @Test
    public void testMultiRowNonOverlappingPacking() {
        List<TestFeature> features = Arrays.asList(
                new TestFeature("chr1", 10, 50),
                new TestFeature("chr1", 20, 40),
                new TestFeature("chr1", 50, 80),
                new TestFeature("chr1", 60, 100),
                new TestFeature("chr1", 80, 120),
                new TestFeature("chr1", 150, 180));

        PackedFeatures<TestFeature> pf = new PackedFeatures<>("chr1", 0, 1000, features.iterator(), Track.DisplayMode.EXPANDED, false);

        assertEquals(2, pf.getRowCount());
        assertEquals(4, pf.getRows().get(0).getFeatures().size());
        assertEquals(2, pf.getRows().get(1).getFeatures().size());

        for (int rowIdx = 0; rowIdx < pf.getRowCount(); rowIdx++) {
            int prevEnd = Integer.MIN_VALUE;
            for (PackedFeature f : pf.getRows().get(rowIdx).getFeatures()) {
                assertEquals(rowIdx, f.getPackedRow());
                assertTrue(f.getStart() >= prevEnd);
                prevEnd = f.getEnd();
            }
        }
    }

    static class TestFeature implements PackedFeature {
        String chr;
        int start;
        int end;
        private int row;

        TestFeature(String chr, int start, int end) {
            this.chr = chr;
            this.start = start;
            this.end = end;
        }

        public String getChr() {
            return chr;
        }

        @Override
        public String getContig() {
            return chr;
        }

        public int getStart() {
            return start;
        }

        public int getEnd() {
            return end;
        }

        @Override
        public void setPackedRow(int rowIndex) {
            this.row = rowIndex;
        }

        @Override
        public int getPackedRow() {
            return this.row;
        }
    }

}
