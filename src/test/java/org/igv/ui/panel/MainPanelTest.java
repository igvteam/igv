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
