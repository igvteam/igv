package org.igv.track;

import htsjdk.tribble.Feature;
import org.igv.AbstractHeadlessTest;
import org.igv.Globals;
import org.igv.feature.BasicFeature;
import org.igv.ui.panel.ReferenceFrame;
import org.junit.Before;
import org.junit.Test;

import java.util.ArrayList;
import java.util.List;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;

/**
 * Jumping to a next or previous feature that is not among the packed features of the frame.
 */
public class NextFeatureTest extends AbstractHeadlessTest {

    private FeatureTrack track;
    private ReferenceFrame frame;

    @Before
    public void setUpTrack() {
        List<BasicFeature> features = new ArrayList<>();
        for (int start = 100_000; start < 1_000_000; start += 100_000) {
            features.add(new BasicFeature("chr1", start, start + 1000));
        }
        for (int start = 100_000; start <= 120_000; start += 10_000) {
            features.add(new BasicFeature("chr2", start, start + 1000));
        }
        track = new FeatureTrack("test", "test", new FeatureCollectionSource<>(features, genome));
        frame = new ReferenceFrame("test");
        frame.setBounds(0, 1000);
    }

    @Test
    public void testZoomedOutPastVisibilityWindow() throws Exception {
        track.setVisibilityWindow(10_000);
        frame.jumpTo("chr1", 50_000, 1_050_000);
        track.isReadyToPaint(frame);   // Discards the packed features, there are none to show

        assertEquals(600_000, next(true).getStart());
        assertEquals(500_000, next(false).getStart());
    }

    @Test
    public void testZoomedOutRepeatedJumps() throws Exception {
        track.setVisibilityWindow(10_000);
        frame.jumpTo("chr1", 50_000, 1_050_000);

        for (int start : new int[]{600_000, 700_000, 800_000, 900_000}) {
            Feature f = next(true);
            assertEquals(start, f.getStart());
            frame.centerOnLocation((f.getStart() + f.getEnd()) / 2.0);
        }
        assertEquals("chr2", next(true).getChr());

        for (int start : new int[]{800_000, 700_000, 600_000}) {
            Feature f = next(false);
            assertEquals(start, f.getStart());
            frame.centerOnLocation((f.getStart() + f.getEnd()) / 2.0);
        }
    }

    @Test
    public void testZoomedOutWholeChromosome() throws Exception {
        track.setVisibilityWindow(10_000);
        frame.jumpTo("chr2", 0, genome.getChromosome("chr2").getLength());

        // The frame can't scroll, so features in the view are skipped
        assertEquals("chr1", next(false).getChr());
        assertNull(next(true));
    }

    @Test
    public void testZoomedOutFeaturesCloserThanPixel() throws Exception {
        List<BasicFeature> features = new ArrayList<>();
        features.add(new BasicFeature("chr1", 50_000_000, 50_001_000));
        features.add(new BasicFeature("chr1", 50_010_000, 50_011_000));
        track = new FeatureTrack("test", "test", new FeatureCollectionSource<>(features, genome));
        track.setVisibilityWindow(10_000);
        frame.jumpTo("chr1", 40_000_500, 60_000_500);   // 20 kb per pixel, centered on the first feature

        assertEquals(50_010_000, next(true).getStart());
        frame.centerOnLocation(50_010_500);
        assertEquals(50_000_000, next(false).getStart());
    }

    @Test
    public void testPreviousFeatureBeforeLoadedInterval() throws Exception {
        track.setVisibilityWindow(100_000);
        frame.jumpTo("chr2", 200_000, 250_000);
        track.load(frame);   // Loads 175,000 - 275,000, which has no features

        assertEquals(120_000, next(false).getStart());
    }

    @Test
    public void testWholeGenome() throws Exception {
        frame.jumpTo(Globals.CHR_ALL, 0, 3_000_000);

        assertNull(next(true));
        assertNull(next(false));
    }

    private Feature next(boolean forward) throws Exception {
        return track.nextFeature(frame.getChrName(), frame.getCenter(), forward, frame);
    }
}
