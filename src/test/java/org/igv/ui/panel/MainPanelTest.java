package org.igv.ui.panel;

import org.junit.Test;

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
}
