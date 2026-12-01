package org.igv.ui.panel;


import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.prefs.Constants;
import org.igv.prefs.PreferencesManager;
import org.igv.track.Track;
import org.igv.ui.IGV;

import javax.swing.*;
import java.awt.*;
import java.awt.datatransfer.DataFlavor;
import java.awt.datatransfer.Transferable;
import java.awt.dnd.DropTarget;
import java.awt.dnd.DropTargetListener;
import java.util.Collection;
import java.util.Collections;
import java.util.List;

/**
 * @author eflakes
 */
public class TrackPanel extends IGVPanel implements Scrollable, Transferable {

    private static Logger log = LogManager.getLogger(TrackPanel.class);

    // DataFlavor for drag and drop
    static DataFlavor trackPanelDataFlavor;

    private String name = null;
    private TrackNamePanel namePanel;
    private AttributePanel attributePanel;
    private DataPanelContainer dataPanelContainer;
    private Track track;

    transient int lastHeight = 0;

    /**
     * Constructs ...
     *
     * @param name
     */
    public TrackPanel(String name, MainPanel mainPanel) {
        super(mainPanel);
        this.name = name;
        init();
    }


    private void init() {

        namePanel = new TrackNamePanel(this);
        attributePanel = new AttributePanel(this);
        dataPanelContainer = new DataPanelContainer(this);

        add(namePanel);
        add(attributePanel);
        add(dataPanelContainer);

        // Setup drag and drop. The listener is installed on TrackPanel and each of
        // its direct children (name/attribute/data panels) so that drops anywhere
        // in the track's visible area go straight to the right target — relying on
        // MainPanel's recursive DropTarget forwarder for these children proved
        // unreliable for TrackPanel reorder drops.
        this.setTransferHandler(new TrackPanelTransferHandler());
        DropTargetListener dropListener = new TrackPanelDropTargetListener(this);
        this.setDropTarget(new DropTarget(this, dropListener));
        new DropTarget(namePanel, dropListener);
        new DropTarget(attributePanel, dropListener);
        new DropTarget(dataPanelContainer, dropListener);
    }


    public void createDataPanels() {
        dataPanelContainer.createDataPanels();
    }

    @Override
    public void doLayout() {
        synchronized (getTreeLock()) {
            // Use preferred height (content height) instead of actual height
            // This ensures the panel is sized correctly for scrolling
            int h = getPreferredSize().height;
            int nw = mainPanel.getNamePanelWidth();

            // DragHandlePanel and SelectionPanel are now outside the scroll viewport
            // (in TrackPanelScrollPane's left strip), so no leftOffset needed here.
            namePanel.setBounds(mainPanel.getNamePanelX(), 0, nw, h);
            attributePanel.setBounds(mainPanel.getAttributePanelX(), 0, mainPanel.getAttributePanelWidth(), h);
            dataPanelContainer.setBounds(mainPanel.getDataPanelX(), 0, mainPanel.getDataPanelWidth() - mainPanel.getLeftOffset(), h);

            dataPanelContainer.doLayout();
        }
    }

    @Override
    public void setBackground(Color color) {
        super.setBackground(color);
        if (namePanel != null) {
            namePanel.setBackground(color);
            attributePanel.setBackground(color);
            dataPanelContainer.setBackground(color);
        }
    }


    public Track getTrack() {
        return track;

    }

    public TrackNamePanel getNamePanel() {
        return namePanel;
    }


    public AttributePanel getAttributePanel() {
        return attributePanel;
    }


    public DataPanelContainer getDataPanelContainer() {
        return dataPanelContainer;
    }


    public String getName() {
        return name;
    }

    public boolean hasTracks() {
        return track != null;
    }

    public int getVisibleTrackCount() {
        return track != null && track.isVisible() ? 1 : 0;
    }

    public boolean isHeightChanged() {
        int height = track.getContentHeight();
        boolean change = height != lastHeight;
        lastHeight = height;
        return change;
    }

    public List<Track> getTracks() {
        return Collections.singletonList(this.track);
    }

    public boolean containsTrack(Track track) {
        return track == this.track;
    }

    public void clearTracks() {
        if (track != null) {
            track.unload();
        }
        track = null;
    }


    /**
     * Add a track to this panel.  If tracks are grouped, search for correct group, or make a new one if not found.
     *
     * @param track
     */
    public void addTrack(Track track) {
        if (this.track != null) {
            throw new RuntimeException("TrackPanel can only hold a single track");
        }
        this.track = track;
    }

    public void addTracks(Collection<? extends Track> tracks) {
        for (Track t : tracks) {
            addTrack(t);
        }
    }

    public void reset() {
        clearTracks();
    }

    public void removeTracks(Collection<? extends Track> tracksToRemove) {
        for (Track t : tracksToRemove) {
            if (t == this.track) {
                clearTracks();
                break;
            }
        }
    }

    /**
     * Remove, but do not dispose of, tracks.  Used by session reader
     */
    public void removeAllTracks() {
        track = null;
    }

    public int getContentHeight() {
        return this.track.isVisible() ? this.track.getContentHeight() : 0;
    }

    @Override
    public Dimension getPreferredSize() {
        if (!isVisible()) {
            return new Dimension(0, 0);
        }
        if (PreferencesManager.getPreferences().getAsBoolean(Constants.SHOW_SINGLE_TRACK_PANE_KEY) ||
                (mainPanel != null && mainPanel.isLegacyLayout())) {
            return new Dimension(100000, Math.max(15, track.getContentHeight()));
        }
        return new Dimension(100000, Math.max(track.getHeight(), track.getContentHeight()));
    }

    @Override
    public Dimension getMaximumSize() {
        return getPreferredSize();
    }

    // Scrollable interface methods
    @Override
    public Dimension getPreferredScrollableViewportSize() {
        return getPreferredSize();
    }

    @Override
    public int getScrollableUnitIncrement(Rectangle visibleRect, int orientation, int direction) {
        return 16; // pixels per unit scroll
    }

    @Override
    public int getScrollableBlockIncrement(Rectangle visibleRect, int orientation, int direction) {
        if (orientation == SwingConstants.VERTICAL) {
            return visibleRect.height;
        }
        return visibleRect.width;
    }

    @Override
    public boolean getScrollableTracksViewportWidth() {
        // Return true to make the panel stretch to fit the viewport width
        return true;
    }

    @Override
    public boolean getScrollableTracksViewportHeight() {
        // Return false so the panel uses its preferred height and scrollbars appear when needed
        return false;
    }

    @Override
    public int getSnapshotHeight(boolean batch) {
        return getHeight();
    }

    // ---- Transferable interface implementation ----

    /**
     * Returns the DataFlavor for TrackPanel drag and drop operations.
     */
    public static DataFlavor getTrackPanelDataFlavor() throws Exception {
        if (trackPanelDataFlavor == null) {
            trackPanelDataFlavor = new DataFlavor(DataFlavor.javaJVMLocalObjectMimeType +
                    ";class=org.igv.ui.panel.TrackPanel");
        }
        return trackPanelDataFlavor;
    }

    @Override
    public Object getTransferData(DataFlavor flavor) {
        try {
            DataFlavor thisFlavor = getTrackPanelDataFlavor();
            if (thisFlavor != null && flavor.equals(thisFlavor)) {
                return this;
            }
        } catch (Exception ex) {
            System.err.println("Problem getting transfer data: " + ex.getMessage());
        }
        return null;
    }

    @Override
    public DataFlavor[] getTransferDataFlavors() {
        try {
            return new DataFlavor[]{getTrackPanelDataFlavor()};
        } catch (Exception ex) {
            System.err.println("Problem getting data flavors: " + ex.getMessage());
            return new DataFlavor[0];
        }
    }

    @Override
    public boolean isDataFlavorSupported(DataFlavor flavor) {
        try {
            DataFlavor thisFlavor = getTrackPanelDataFlavor();
            return thisFlavor != null && thisFlavor.equals(flavor);
        } catch (Exception ex) {
            return false;
        }
    }
}
