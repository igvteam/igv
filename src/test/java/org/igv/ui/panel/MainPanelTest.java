package org.igv.ui.panel;

import org.igv.renderer.Renderer;
import org.igv.track.AbstractTrack;
import org.igv.track.RenderContext;
import org.junit.Test;

import java.util.ArrayList;
import java.util.List;

import static org.junit.Assert.assertArrayEquals;

public class MainPanelTest {

    /**
     * Height is divided in proportion to the panel weights, with empty (zero weight) panels getting no space.
     */
    @Test
    public void testComputeDividerLocations() {
        // Data panel 100, alignment panel 300, empty panel, feature panel 100.  Available height 1000
        assertArrayEquals(new int[]{200, 800, 800}, MainPanel.computeDividerLocations(new int[]{100, 300, 0, 100}, 1000));

        // No tracks loaded
        assertArrayEquals(new int[]{0}, MainPanel.computeDividerLocations(new int[]{0, 0}, 1000));
    }

    /**
     * Tracks dropped where there is no room between the order values of their neighbours, or moved out of order,
     * get distinct ascending order values.  Tracks already in order, including a pinned sequence track, are untouched.
     */
    @Test
    public void testMakeOrderAscending() {
        long[] orders = {-9007199254740991L, 4, 5, 5, 5, 6, 3, 20};
        List<AbstractTrack> tracks = new ArrayList<>();
        for (long order : orders) {
            AbstractTrack track = new AbstractTrack() {
                public void render(RenderContext context) {
                }

                public Renderer getRenderer() {
                    return null;
                }
            };
            track.setOrder(order);
            tracks.add(track);
        }

        MainPanel.makeOrderAscending(tracks);

        long[] result = tracks.stream().mapToLong(AbstractTrack::getOrder).toArray();
        assertArrayEquals(new long[]{-9007199254740991L, 4, 5, 6, 7, 8, 9, 20}, result);
    }
}
