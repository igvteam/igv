package org.igv.ui.panel;

import org.igv.Globals;
import org.igv.feature.genome.GenomeManager;
import org.igv.feature.genome.load.HubGenomeLoader;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.session.SessionReader;
import org.igv.track.Track;
import org.igv.ui.FontManager;
import org.igv.ui.IGV;
import org.igv.ui.UIConstants;
import org.igv.ui.MessageCollection;
import org.igv.ui.util.MessageUtils;
import org.igv.util.LongRunningTask;
import org.igv.util.ResourceLocator;

import javax.swing.*;
import java.awt.*;
import java.awt.datatransfer.DataFlavor;
import java.awt.datatransfer.Transferable;
import java.awt.dnd.*;
import java.io.File;
import java.io.IOException;
import java.util.*;
import java.util.List;

/**
 * @author jrobinso
 * @date Sep 8, 2010
 */
public class DataPanelContainer extends TrackPanelComponent implements Paintable {

    static final int default_hgap = 6;
    private static Logger log = LogManager.getLogger(DataPanelContainer.class);

    TrackPanel parent;

    public DataPanelContainer(TrackPanel trackPanel) {
        super(trackPanel);
        this.setLayout(new BoxLayout(this, BoxLayout.X_AXIS));
        this.parent = trackPanel;
        createDataPanels();
    }

    public void createDataPanels() {
        removeAll();
        int hgap = default_hgap;
        if (FrameManager.getFrames().size() > 10) {
            hgap = 1 + 20 / FrameManager.getFrames().size();
        }
        boolean first = true;
        for (ReferenceFrame f : FrameManager.getFrames()) {
            if (f.isVisible()) {
                if (!first) {
                    this.add(Box.createRigidArea(new Dimension(hgap, 0)));
                }
                DataPanel dp = new DataPanel(f, this);
                add(dp);
                first = false;
            }
        }
        invalidate();
    }

    @Override
    public void setBackground(Color color) {
        super.setBackground(color);
        for (Component c : this.getComponents()) {
            if (c instanceof DataPanel) {
                c.setBackground(color);
            }
        }
    }

    public void setCurrentTool(RegionOfInterestTool regionOfInterestTool) {
        for (Component c : this.getComponents()) {
            if (c instanceof DataPanel) {
                ((DataPanel) c).setCurrentTool(regionOfInterestTool);
            }
        }
    }

    /**
     * Paint to an offscreen graphic, e.g. a graphic for an image or svg file.
     *
     * @param g -- graphics context, translated as neccessary to datapanel origin
     * @param rect  -- Rectangle in which to draw datapanel container
     */
    public void paintOffscreen(Graphics2D g, Rectangle rect, boolean batch) {

        // Get the components of the sort by X position.
        Component[] components = getComponents();
        Arrays.sort(components, Comparator.comparingInt(Component::getX));

        for (Component c : this.getComponents()) {
            if (c instanceof DataPanel) {
                Graphics2D g2d = (Graphics2D) g.create();
                g2d.translate(c.getX(), 0);
                Rectangle panelRect = new Rectangle(0, rect.y, c.getWidth(), rect.height);
                ((DataPanel) c).paintOffscreen(g2d, panelRect, batch);
            }
        }
    }

    @Override
    public int getSnapshotHeight(boolean batch) {
        return getHeight();
    }

    // Covers the 1px ruler line plus the coordinate label at start + 10 (up to ~11 chars, ~75px)
    static final int RULER_STRIP_WIDTH = 150;
    static final int NO_RULER = Integer.MIN_VALUE;
    private int lastRulerX = NO_RULER;
    private int lastRulerY = -1;

    /**
     * Repaint only the vertical strips around the previous and current ruler positions.
     */
    public void repaintRuler() {
        PointerInfo pointer = MouseInfo.getPointerInfo();
        if (pointer == null || !isShowing()) {
            repaint();
            return;
        }
        int x = pointer.getLocation().x - getLocationOnScreen().x;
        int y = pointer.getLocation().y - getLocationOnScreen().y;
        repaintRuler(x, y);
    }

    public void repaintRuler(int x) {
        repaintRuler(x, -1);
    }

    public void repaintRuler(int x, int y) {
        for (Rectangle r : rulerDirtyRects(lastRulerX, x, getHeight())) {
            repaint(r.x, r.y, r.width, r.height);
        }
        lastRulerX = x;
        lastRulerY = y;
    }

    // Dirty strips covering the old ruler position (if any) and the new position
    static Rectangle[] rulerDirtyRects(int previousX, int x, int height) {
        Rectangle current = rulerStripRect(x, height);
        Rectangle previous = (previousX == x) ? null : rulerStripRect(previousX, height);
        if (previous != null && current != null) {
            return new Rectangle[]{previous, current};
        }
        if (current != null) {
            return new Rectangle[]{current};
        }
        if (previous != null) {
            return new Rectangle[]{previous};
        }
        return new Rectangle[0];
    }

    // Visible portion of the vertical ruler strip at pos, or null if off-screen left / unset
    private static Rectangle rulerStripRect(int pos, int height) {
        if (pos == NO_RULER || pos <= -RULER_STRIP_WIDTH || height <= 0) {
            return null;
        }
        int left = Math.max(0, pos - 1);
        int right = pos - 1 + RULER_STRIP_WIDTH;
        if (right <= left) {
            return null;
        }
        return new Rectangle(left, 0, right - left, height);
    }

    @Override
    protected void paintChildren(Graphics g) {

        super.paintChildren(g);
        if (!IGV.getInstance().isRulerEnabled()) {
            lastRulerX = NO_RULER;
            lastRulerY = -1;
            return;
        }
        if (lastRulerX == NO_RULER) {
            return;
        }

        int start = lastRulerX;
        int height = getHeight();

        g.setColor(UIConstants.getTrackPanelForeground());
        g.drawLine(start, 0, start, height);

        ReferenceFrame frame = FrameManager.getDefaultFrame();
        boolean allChrMode = frame.getChrName().equals(Globals.CHR_ALL);

        if (!FrameManager.isGeneListMode() && !allChrMode && lastRulerY >= 0 && lastRulerY <= height) {
            int pos = (int) frame.getChromosomePosition(start) + 1;

            g.setFont(FontManager.getDefaultFont());
            g.drawString(Globals.DECIMAL_FORMAT.format((double) pos), start + 10, lastRulerY + 30);
        }
    }

}
