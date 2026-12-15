package org.igv.renderer;

import org.igv.AbstractHeadlessTest;
import org.igv.data.BasicScore;
import org.igv.feature.LocusScore;
import org.igv.track.DataTrack;
import org.igv.track.LoadedDataInterval;
import org.igv.track.RenderContext;
import org.igv.ui.panel.ReferenceFrame;
import org.junit.Test;

import java.awt.*;
import java.awt.image.BufferedImage;
import java.util.List;

import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

public class XYPlotRendererTest extends AbstractHeadlessTest {

    private static final int SIZE = 100;

    /**
     * A bar for a positive value stands on the bottom of the track, and hangs from the top when the axis is flipped.
     */
    @Test
    public void barChartFlipAxis() {
        BufferedImage image = render(new BarChartRenderer(), false);
        assertTrue(isDrawn(image, 90));
        assertFalse(isDrawn(image, 10));

        image = render(new BarChartRenderer(), true);
        assertTrue(isDrawn(image, 10));
        assertFalse(isDrawn(image, 90));
    }

    @Test
    public void linePlotFlipAxis() {
        BufferedImage image = render(new LineplotRenderer(), false);
        assertTrue(isDrawn(image, 80));
        assertFalse(isDrawn(image, 20));

        image = render(new LineplotRenderer(), true);
        assertTrue(isDrawn(image, 20));
        assertFalse(isDrawn(image, 80));
    }

    /**
     * Render a score of 2 on a 0 - 10 axis, in a track 100 pixels high.
     */
    private BufferedImage render(XYPlotRenderer renderer, boolean flipAxis) {

        DataTrack track = new DataTrack(null, "test") {
            @Override
            public LoadedDataInterval<List<LocusScore>> getSummaryScores(String chr, int startLocation, int endLocation, int zoom) {
                return null;
            }
        };
        DataRange dataRange = new DataRange(0, 0, 10);
        dataRange.setFlipAxis(flipAxis);
        track.setDataRange(dataRange);

        ReferenceFrame frame = new ReferenceFrame("test");
        frame.setBounds(0, SIZE);
        frame.jumpTo("chr1", 1000, 1100);

        BufferedImage image = new BufferedImage(SIZE, SIZE, BufferedImage.TYPE_INT_ARGB);
        Graphics2D graphics = image.createGraphics();
        Rectangle rect = new Rectangle(0, 0, SIZE, SIZE);
        graphics.setClip(rect);
        List<LocusScore> scores = List.of(new BasicScore(1020, 1060, 2));
        renderer.renderScores(track, scores, new RenderContext(null, graphics, frame, rect, rect, rect), rect);
        return image;
    }

    private static boolean isDrawn(BufferedImage image, int y) {
        return (image.getRGB(SIZE / 2 - 10, y) >>> 24) != 0;
    }
}
