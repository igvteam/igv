package org.igv.ui.panel;

import org.junit.Test;

import java.awt.Rectangle;

import static org.junit.Assert.assertEquals;

public class DataPanelContainerTest {

    @Test
    public void testRulerDirtyRectsOnMove() {
        Rectangle[] rects = DataPanelContainer.rulerDirtyRects(100, 140, 500);
        assertEquals(2, rects.length);
        assertEquals(new Rectangle(99, 0, DataPanelContainer.RULER_STRIP_WIDTH, 500), rects[0]);
        assertEquals(new Rectangle(139, 0, DataPanelContainer.RULER_STRIP_WIDTH, 500), rects[1]);
    }

    @Test
    public void testRulerDirtyRectsFirstMove() {
        Rectangle[] rects = DataPanelContainer.rulerDirtyRects(DataPanelContainer.NO_RULER, 40, 500);
        assertEquals(1, rects.length);
        assertEquals(new Rectangle(39, 0, DataPanelContainer.RULER_STRIP_WIDTH, 500), rects[0]);
    }

    @Test
    public void testRulerDirtyRectsSameX() {
        Rectangle[] rects = DataPanelContainer.rulerDirtyRects(100, 100, 500);
        assertEquals(1, rects.length);
        assertEquals(new Rectangle(99, 0, DataPanelContainer.RULER_STRIP_WIDTH, 500), rects[0]);
    }

    @Test
    public void testRulerDirtyRectsNegativePreviousX() {
        // Negative X can still paint a visible coordinate label at start + 10, so it must be erased on the next move
        Rectangle[] rects = DataPanelContainer.rulerDirtyRects(-5, 40, 300);
        assertEquals(2, rects.length);
        assertEquals(new Rectangle(0, 0, DataPanelContainer.RULER_STRIP_WIDTH - 6, 300), rects[0]);
        assertEquals(new Rectangle(39, 0, DataPanelContainer.RULER_STRIP_WIDTH, 300), rects[1]);
    }

    @Test
    public void testRulerDirtyRectsOffscreenNegativeSkipped() {
        Rectangle[] fromOffscreen = DataPanelContainer.rulerDirtyRects(-DataPanelContainer.RULER_STRIP_WIDTH, 40, 300);
        assertEquals(1, fromOffscreen.length);
        assertEquals(new Rectangle(39, 0, DataPanelContainer.RULER_STRIP_WIDTH, 300), fromOffscreen[0]);

        Rectangle[] toOffscreen = DataPanelContainer.rulerDirtyRects(100, -DataPanelContainer.RULER_STRIP_WIDTH - 10, 300);
        assertEquals(1, toOffscreen.length);
        assertEquals(new Rectangle(99, 0, DataPanelContainer.RULER_STRIP_WIDTH, 300), toOffscreen[0]);

        assertEquals(0, DataPanelContainer.rulerDirtyRects(
                DataPanelContainer.NO_RULER, -DataPanelContainer.RULER_STRIP_WIDTH, 300).length);
    }

    @Test
    public void testRulerDirtyRectsBoundsSafety() {
        assertEquals(0, DataPanelContainer.rulerDirtyRects(100, 140, 0).length);
        assertEquals(0, DataPanelContainer.rulerDirtyRects(DataPanelContainer.NO_RULER, 40, -5).length);

        Rectangle[] leftEdge = DataPanelContainer.rulerDirtyRects(DataPanelContainer.NO_RULER, 0, 300);
        assertEquals(1, leftEdge.length);
        assertEquals(new Rectangle(0, 0, DataPanelContainer.RULER_STRIP_WIDTH - 1, 300), leftEdge[0]);
    }
}
