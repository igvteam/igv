package org.igv.ui.panel;

import com.jidesoft.swing.JideSplitPane;
import com.jidesoft.swing.JideSplitPaneDivider;
import org.igv.Globals;
import org.igv.alignment.CoverageTrack;
import org.igv.alignment.EWigTrack;
import org.igv.bedpe.InteractionTrack;
import org.igv.feature.basepair.BasePairTrack;
import org.igv.feature.genome.GenomeManager;
import org.igv.gwas.GWASTrack;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.prefs.PreferencesManager;
import org.igv.seg.CNFreqTrack;
import org.igv.seg.SegTrack;
import org.igv.track.AttributeManager;
import org.igv.track.Track;
import org.igv.track.DataTrack;
import org.igv.track.DataType;
import org.igv.track.MergedTracks;
import org.igv.track.FeatureTrack;
import org.igv.track.GisticTrack;
import org.igv.track.SequenceTrack;
import org.igv.track.TrackLoader;
import org.igv.ui.IGV;
import org.igv.ui.UIConstants;
import org.igv.ui.util.SnapshotUtilities;
import org.igv.ui.util.UIUtilities;
import org.igv.util.LongRunningTask;
import org.igv.util.ResourceLocator;
import org.igv.util.URLUtils;
import org.igv.variant.VariantTrack;

import javax.swing.*;
import java.awt.*;
import java.awt.datatransfer.DataFlavor;
import java.awt.datatransfer.Transferable;
import java.awt.dnd.*;
import java.awt.event.ComponentEvent;
import java.awt.event.ComponentListener;
import java.awt.event.ContainerEvent;
import java.awt.event.ContainerListener;
import java.io.File;
import java.net.MalformedURLException;
import java.net.URI;
import java.util.*;
import java.util.List;

import static org.igv.prefs.Constants.*;

/**
 * @author jrobinso
 * @date Sep 10, 2010
 */
public class MainPanel extends JPanel implements Paintable, DropTargetListener {

    private static Logger log = LogManager.getLogger(MainPanel.class);

    IGV igv;

    // private static final int DEFAULT_NAME_PANEL_WIDTH = 160;

    private int namePanelX;
    private int namePanelWidth = PreferencesManager.getPreferences().getAsInt(NAME_PANEL_WIDTH);
    private int attributePanelX;
    private int attributePanelWidth;
    private int dataPanelX;
    private int dataPanelWidth;

    public IGVPanel applicationHeaderPanel;
    public HeaderPanelContainer headerPanelContainer;
    private ScrollableTrackContainer trackPanelContainer;
    private JScrollPane trackPanelScrollPane;
    private NameHeaderPanel nameHeaderPanel;
    private AttributeHeaderPanel attributeHeaderPanel;
    private HeaderSelectAllPanel headerSelectAllPanel;

    private int hgap = 5;
    private JScrollPane headerScrollPane;

    // Optional 2.X style layout.  Tracks are grouped in named panels, each a scrollable stack of track panels,
    // held in a vertical split pane that fills the window.  See updateLayout() for switching.
    private boolean legacyLayout = isLegacyLayoutEnabled();
    private JideSplitPane centerSplitPane;
    private boolean panelHeightsStale = false;
    private static final String NEW_PANEL_PROPERTY = "igv.newPanel";
    private static final int NEW_PANEL_HEIGHT = 100;
    private Map<String, Integer> pendingPanelHeights;   // Heights to apply once the split pane has been laid out


    public MainPanel(IGV igv) {
        this.igv = igv;

        initComponents();

        // Enable drag-and-drop for files and URLs.
        // DropTarget events don't bubble from child to parent in AWT/Swing, so we
        // install MainPanel's own DropTarget first, then recursively install
        // forwarding DropTargets on all descendants that don't already have one.
        new DropTarget(this, DnDConstants.ACTION_COPY_OR_MOVE, this, true);
        installDropTargetRecursively(this);

        //Load IGV logo
//        try {
//            BufferedImage logo = ImageIO.read(getClass().getResource("resources/IGV_64.png"));
//            JLabel picLabel = new JLabel(new ImageIcon(logo));
//            picLabel.setVerticalAlignment(SwingConstants.CENTER);
//            nameHeaderPanel.add(picLabel);
//        } catch (IOException e) {
//            //pass
//        }

        addComponentListener(new ComponentListener() {

            public void componentResized(ComponentEvent componentEvent) {
                revalidateTrackPanels();
                igv.repaint();
            }

            public void componentMoved(ComponentEvent componentEvent) {
                //To change body of implemented methods use File | Settings | File Templates.
            }

            public void componentShown(ComponentEvent componentEvent) {
                //To change body of implemented methods use File | Settings | File Templates.
            }

            public void componentHidden(ComponentEvent componentEvent) {
                //To change body of implemented methods use File | Settings | File Templates.
            }
        });
    }


    public void collapseNamePanel() {
        namePanelWidth = 0;
        revalidateTrackPanels();
    }

    public void expandNamePanel() {
        namePanelWidth = PreferencesManager.getPreferences().getAsInt(NAME_PANEL_WIDTH);
        revalidateTrackPanels();
    }

    public void setNamePanelWidth(int width) {
        this.namePanelWidth = width;
        revalidateTrackPanels();
    }

    public void revalidateTrackPanels() {
        updatePanelDimensions();
        UIUtilities.invokeOnEventThread(() -> {
            this.applicationHeaderPanel.invalidate();
            for (TrackPanel tp : this.getTrackPanels()) {
                tp.invalidate();
            }
            // Dividers size themselves from preferences, so invalidate them as well
            for (ScrollableTrackContainer container : getTrackContainers()) {
                for (Component c : container.getComponents()) {
                    if (c instanceof TrackPanelDivider) {
                        c.invalidate();
                    }
                }
            }
            this.invalidate(); // this should not be neccessary, but is harmless
            this.validate();
            if (pendingPanelHeights != null) {
                setPanelHeights(pendingPanelHeights);
            } else if (panelHeightsStale) {
                resetPanelHeights();
            }
            this.repaint();  // Repaint to update divider lines (horizontal separator + track area vertical dividers)
        });
    }

    public void removeHeader() {
        remove(headerScrollPane);
        if (!legacyLayout) {
            trackPanelScrollPane.setBorder(null);
        }
        revalidate();
    }

    public void restoreHeader() {
        add(headerScrollPane, BorderLayout.NORTH);
        trackPanelScrollPane.setBorder(null);
        revalidate();
    }

    /**
     * Creates a border with a 1px top line to visually separate the header from the track area.
     */
    private static javax.swing.border.Border createHeaderSeparatorBorder() {
        Color dividerColor = Globals.isDarkMode() ? Color.GRAY : Color.LIGHT_GRAY;
        return BorderFactory.createMatteBorder(1, 0, 0, 0, dividerColor);
    }


    @Override
    public void doLayout() {
        super.doLayout();
        applicationHeaderPanel.doLayout();
        for (TrackPanel tp : getTrackPanels()) {
            tp.getScrollPane().doLayout();
        }
    }


    private void initComponents() {

        setPreferredSize(new java.awt.Dimension(1021, 510));
        setLayout(new java.awt.BorderLayout());

        nameHeaderPanel = new NameHeaderPanel();
        nameHeaderPanel.setMinimumSize(new java.awt.Dimension(0, 0));
        nameHeaderPanel.setPreferredSize(new java.awt.Dimension(0, 0));

        attributeHeaderPanel = new AttributeHeaderPanel();
        attributeHeaderPanel.setDebugGraphicsOptions(javax.swing.DebugGraphics.NONE_OPTION);
        attributeHeaderPanel.setMinimumSize(new java.awt.Dimension(0, 0));
        attributeHeaderPanel.setPreferredSize(new java.awt.Dimension(0, 0));


        headerPanelContainer = new HeaderPanelContainer();
        headerScrollPane = new JScrollPane();
        headerScrollPane.setBorder(null);
        // headerScrollPane.setForeground(new java.awt.Color(153, 153, 153));
        headerScrollPane.setHorizontalScrollBarPolicy(javax.swing.ScrollPaneConstants.HORIZONTAL_SCROLLBAR_NEVER);
        headerScrollPane.setVerticalScrollBarPolicy(javax.swing.ScrollPaneConstants.VERTICAL_SCROLLBAR_ALWAYS);
        headerScrollPane.setPreferredSize(new java.awt.Dimension(1021, 130));
        add(headerScrollPane, java.awt.BorderLayout.NORTH);

        applicationHeaderPanel = new IGVPanel(this);

        // Leftmost slot: hosts the select-all checkbox (when SHOW_SELECTION_PANEL is on)
        // and provides spacing for the drag-handle column. IGVPanel.doLayout() sizes
        // this child to the full leftOffset width (selection + drag handle).
        headerSelectAllPanel = new HeaderSelectAllPanel();
        headerSelectAllPanel.setCheckBoxVisible(
                PreferencesManager.getPreferences().getAsBoolean(SHOW_SELECTION_PANEL));
        applicationHeaderPanel.add(headerSelectAllPanel);

        applicationHeaderPanel.add(nameHeaderPanel);
        applicationHeaderPanel.add(attributeHeaderPanel);
        applicationHeaderPanel.add(headerPanelContainer);
        headerScrollPane.setViewportView(applicationHeaderPanel);


        trackPanelScrollPane = createPanelScrollPane(IGV.DATA_PANEL_NAME);
        trackPanelContainer = (ScrollableTrackContainer) trackPanelScrollPane.getViewport().getView();
        if (legacyLayout) {
            createSplitPane();
        } else {
            add(trackPanelScrollPane, BorderLayout.CENTER);
        }

        setBackground(UIConstants.getTrackPanelBackground());


    }

    /**
     * The split pane of the 2.X layout.  Paints the track area without the header, for the batch snapshot
     * "trackpanels" region.
     */
    private class PanelSplitPane extends JideSplitPane implements Paintable {

        PanelSplitPane() {
            super(JideSplitPane.VERTICAL_SPLIT);
        }

        @Override
        protected JideSplitPaneDivider createSplitPaneDivider() {
            JideSplitPaneDivider divider = super.createSplitPaneDivider();
            divider.setBackground(UIManager.getColor("Panel.background"));
            divider.setOpaque(true);
            // Same color as the vertical lines between the name, attribute and data panels
            Color lineColor = Globals.isDarkMode() ? Color.GRAY : Color.LIGHT_GRAY;
            divider.setBorder(BorderFactory.createMatteBorder(1, 0, 1, 0, lineColor));
            return divider;
        }

        @Override
        public void paintOffscreen(Graphics2D g, Rectangle rect, boolean batch) {
            paintTrackPanelsOffscreen(g, batch);
        }

        @Override
        public int getSnapshotHeight(boolean batch) {
            return getTrackPanelsSnapshotHeight(batch);
        }
    }

    /**
     * Create the split pane holding the panels of the 2.X layout, initially the data and feature panels.
     */
    private void createSplitPane() {
        centerSplitPane = new PanelSplitPane();
        centerSplitPane.setDividerSize(6);
        trackPanelScrollPane.setMinimumSize(new Dimension(0, 0));
        centerSplitPane.addPane(trackPanelScrollPane);
        centerSplitPane.addPane(createPanelScrollPane(IGV.FEATURE_PANEL_NAME));
        add(centerSplitPane, BorderLayout.CENTER);
    }

    /**
     * Apply a change in the layout preferences without a restart.  The existing track panels are moved, not
     * rebuilt, so the tracks are otherwise left as they are.  Leaving the 2.X layout flattens the panels into a
     * single stack in their on screen order.  Entering it allocates the tracks to panels by type, keeping their
     * relative order.
     */
    public void updateLayout() {
        UIUtilities.invokeOnEventThread(() -> {
            boolean legacy = isLegacyLayoutEnabled();
            List<TrackPanelScrollPane> panes = new ArrayList<>();
            for (TrackPanel tp : getTrackPanels()) {
                if (tp.getScrollPane() != null) {
                    panes.add(tp.getScrollPane());
                }
            }

            if (legacy != legacyLayout) {
                for (ScrollableTrackContainer container : getTrackContainers()) {
                    container.removeAll();
                }
                if (legacy) {
                    remove(trackPanelScrollPane);
                    legacyLayout = true;
                    createSplitPane();
                    for (TrackPanelScrollPane pane : panes) {
                        getPanelContainer(getPanelNameFor(pane.getTrackPanel().getTrack())).add(pane);
                    }
                    panelHeightsStale = true;
                } else {
                    centerSplitPane.removeAll();
                    remove(centerSplitPane);
                    centerSplitPane = null;
                    legacyLayout = false;
                    pendingPanelHeights = null;
                    panelHeightsStale = false;
                    add(trackPanelScrollPane, BorderLayout.CENTER);
                    for (int i = 0; i < panes.size(); i++) {
                        // Track order values are not comparable between panels, make them match the display
                        panes.get(i).getTrackPanel().getTrack().setOrder(i + 1);
                        trackPanelContainer.add(panes.get(i));
                    }
                }
                rebuildDividers();
            }

            // Track panel sizes, and so the need for scrollbars, depend on the layout
            for (TrackPanelScrollPane pane : panes) {
                pane.updateScrollbarPolicy();
                pane.invalidate();
            }
            revalidateTrackPanels();
        });
    }

    /**
     * Create a scrollable stack of track panels.  There is a single one, unless the 2.X panel layout is in use.
     */
    private JScrollPane createPanelScrollPane(String name) {

        // Custom panel that implements Scrollable to prevent viewport from stretching it
        final ScrollableTrackContainer container = new ScrollableTrackContainer(this);

        final JScrollPane scrollPane = new JScrollPane(container);
        scrollPane.setName(name);
        scrollPane.setHorizontalScrollBarPolicy(ScrollPaneConstants.HORIZONTAL_SCROLLBAR_NEVER);
        scrollPane.setVerticalScrollBarPolicy(ScrollPaneConstants.VERTICAL_SCROLLBAR_AS_NEEDED);
        scrollPane.setBorder(null);
        scrollPane.getVerticalScrollBar().setUnitIncrement(16);
        scrollPane.getVerticalScrollBar().addAdjustmentListener(e -> {
            if (!e.getValueIsAdjusting()) {
                Rectangle viewRect = scrollPane.getViewport().getViewRect();
                for (Component c : container.getComponents()) {
                    if (c instanceof TrackPanelScrollPane) {
                        TrackPanelScrollPane tsp = (TrackPanelScrollPane) c;
                        if (c.getBounds().intersects(viewRect)) {
                            tsp.trackPanel.getNamePanel().repaint();
                        }
                    }
                }
            }
        });
        if (legacyLayout) {
            scrollPane.setMinimumSize(new Dimension(0, 0));   // Empty panels collapse to nothing
        }
        return scrollPane;
    }

    public boolean isLegacyLayout() {
        return legacyLayout;
    }

    /**
     * Scroll the track panels, all of them with the 2.X panel layout, to the top.
     */
    public void scrollToTop() {
        for (ScrollableTrackContainer container : getTrackContainers()) {
            container.scrollRectToVisible(new Rectangle(0, 0, 1, 1));
        }
    }

    /**
     * With the 2.X panel layout tracks are displayed at their content height, so setting the track height only has
     * an effect for track types whose content height is the height setting.  Always true for the other layouts.
     */
    public static boolean isTrackHeightAdjustable(Track track) {
        if (!IGV.hasInstance() || !IGV.getInstance().getMainPanel().isLegacyLayout()) {
            return true;
        }
        return track instanceof DataTrack || track instanceof MergedTracks || track instanceof InteractionTrack ||
                track instanceof CNFreqTrack || track instanceof BasePairTrack || track instanceof GWASTrack ||
                track instanceof GisticTrack || track instanceof EWigTrack || track instanceof CoverageTrack;
    }

    /**
     * True if the preferences call for the 2.X panel layout.
     */
    public static boolean isLegacyLayoutEnabled() {
        return PreferencesManager.getPreferences().getAsBoolean(LEGACY_PANEL_LAYOUT_KEY);
    }

    /**
     * The scrollable panels in display order.  A single panel, unless the 2.X panel layout is in use.
     */
    private List<JScrollPane> getPanelScrollPanes() {
        if (!legacyLayout) {
            return Collections.singletonList(trackPanelScrollPane);
        }
        List<JScrollPane> panes = new ArrayList<>();
        for (int i = 0; i < centerSplitPane.getPaneCount(); i++) {
            panes.add((JScrollPane) centerSplitPane.getPaneAt(i));
        }
        return panes;
    }

    private static ScrollableTrackContainer getContainer(JScrollPane panelScrollPane) {
        return (ScrollableTrackContainer) panelScrollPane.getViewport().getView();
    }

    private List<ScrollableTrackContainer> getTrackContainers() {
        List<ScrollableTrackContainer> containers = new ArrayList<>();
        for (JScrollPane pane : getPanelScrollPanes()) {
            containers.add(getContainer(pane));
        }
        return containers;
    }

    private static List<TrackPanel> getTrackPanels(Container container) {
        List<TrackPanel> panels = new ArrayList<>();
        for (Component c : container.getComponents()) {
            if (c instanceof TrackPanelScrollPane) {
                panels.add(((TrackPanelScrollPane) c).getTrackPanel());
            }
        }
        return panels;
    }

    private JScrollPane getPanelScrollPane(String name) {
        for (JScrollPane pane : getPanelScrollPanes()) {
            if (name.equals(pane.getName())) {
                return pane;
            }
        }
        return null;
    }

    private static boolean isDefaultPanel(JScrollPane pane) {
        return IGV.DATA_PANEL_NAME.equals(pane.getName()) || IGV.FEATURE_PANEL_NAME.equals(pane.getName());
    }

    /**
     * Return the container for the named panel, creating the panel if needed.  As in 2.X new panels are inserted
     * just before the feature panel.  2.X panel layout only, call on the event thread.
     */
    private ScrollableTrackContainer getPanelContainer(String name) {
        JScrollPane pane = getPanelScrollPane(name);
        if (pane == null) {
            pane = createPanelScrollPane(name);
            JScrollPane featurePane = getPanelScrollPane(IGV.FEATURE_PANEL_NAME);
            int featurePaneIdx = featurePane == null ? -1 : centerSplitPane.indexOfPane(featurePane);
            if (featurePaneIdx >= 0) {
                centerSplitPane.insertPane(pane, featurePaneIdx);
            } else {
                centerSplitPane.addPane(pane);
            }
            panelHeightsStale = true;
        }
        return getContainer(pane);
    }

    /**
     * Rules for allocating tracks to panels, modelled on 2.X.  Alignments, variant tracks with genotypes,
     * multi-sample tracks (seg, mut, ...) and their CNV summary, and interaction tracks (interact, hic) get a panel of their own, shared
     * with other tracks from the same file (e.g. coverage and splice junctions).  Plain feature tracks and the
     * sequence go to the feature panel, everything else to the data panel.
     */
    private String getPanelNameFor(Track track) {
        ResourceLocator locator = track.getResourceLocator();
        String path = locator == null ? null : locator.getPath();
        if ((path != null && TrackLoader.isAlignmentTrack(locator.getFormat())) ||
                (track instanceof VariantTrack && ((VariantTrack) track).sampleCount() > 0) ||
                track instanceof SegTrack || track instanceof CNFreqTrack || track instanceof InteractionTrack) {
            for (JScrollPane pane : getPanelScrollPanes()) {
                if (isDefaultPanel(pane) || path == null) continue;
                for (TrackPanel tp : getTrackPanels(getContainer(pane))) {
                    ResourceLocator l = tp.getTrack() == null ? null : tp.getTrack().getResourceLocator();
                    if (l != null && path.equals(l.getPath())) {
                        return pane.getName();
                    }
                }
            }
            return nextPanelName();
        }
        return track.getClass() == FeatureTrack.class || track instanceof SequenceTrack ?
                IGV.FEATURE_PANEL_NAME : IGV.DATA_PANEL_NAME;
    }

    private String nextPanelName() {
        int n = 1;
        while (getPanelScrollPane("Panel" + n) != null) {
            n++;
        }
        return "Panel" + n;
    }

    /**
     * Add an empty panel for the user to drag tracks into, as "Add New Panel" in 2.X.  It is placed just above the
     * feature panel.  No-op unless the 2.X panel layout is in use.
     */
    public void addNewPanel() {
        if (!legacyLayout) return;
        UIUtilities.invokeOnEventThread(() -> {
            createNewPanel(nextPanelName());
            revalidateTrackPanels();
        });
    }

    /**
     * Create an empty panel that is kept, and given some height, until it has had a track.
     */
    private void createNewPanel(String name) {
        getPanelContainer(name);
        getPanelScrollPane(name).putClientProperty(NEW_PANEL_PROPERTY, Boolean.TRUE);
    }

    private static boolean isNewPanel(JScrollPane pane) {
        return pane.getClientProperty(NEW_PANEL_PROPERTY) != null;
    }

    /**
     * Divide a height between panels in proportion to their weights.
     *
     * @return the divider locations, one fewer than the number of panels
     */
    static int[] computeDividerLocations(int[] weights, int totalHeight) {
        double totalWeight = 0;
        for (int w : weights) {
            totalWeight += w;
        }
        int[] locations = new int[Math.max(0, weights.length - 1)];
        double y = 0;
        for (int i = 0; i < locations.length; i++) {
            if (totalWeight > 0) {
                y += (weights[i] / totalWeight) * totalHeight;
            }
            locations[i] = (int) y;
        }
        return locations;
    }

    /**
     * Divide the available height between the panels, as in 2.X.  Each panel with tracks gets a "weight" of its
     * preferred height up to a maximum of 300 pixels, empty panels get no space.  This is done when a panel is
     * created, removed, gets its first track or loses its last, otherwise the user's divider positions are kept.
     * No-op unless the 2.X panel layout is in use.
     */
    public void resetPanelHeights() {
        if (!legacyLayout) return;
        UIUtilities.invokeOnEventThread(() -> {
            if (centerSplitPane.getHeight() <= 0) {
                panelHeightsStale = true;   // Not laid out yet, try again on the next revalidation
                return;
            }
            panelHeightsStale = false;
            List<JScrollPane> panes = getPanelScrollPanes();
            int[] weights = new int[panes.size()];
            for (int i = 0; i < weights.length; i++) {
                ScrollableTrackContainer container = getContainer(panes.get(i));
                weights[i] = !getTrackPanels(container).isEmpty() ? Math.min(300, container.getPreferredSize().height) :
                        isNewPanel(panes.get(i)) ? NEW_PANEL_HEIGHT : 0;
            }
            applyPanelWeights(weights);
        });
    }

    private void applyPanelWeights(int[] weights) {
        int[] locations = computeDividerLocations(weights, centerSplitPane.getHeight());
        for (int i = 0; i < locations.length; i++) {
            centerSplitPane.setDividerLocation(i, locations[i]);
        }
        centerSplitPane.revalidate();
        centerSplitPane.repaint();
    }

    /**
     * Panel names in display order.  Empty unless the 2.X panel layout is in use.
     */
    public List<String> getPanelNames() {
        List<String> names = new ArrayList<>();
        if (legacyLayout) {
            for (JScrollPane pane : getPanelScrollPanes()) {
                names.add(pane.getName());
            }
        }
        return names;
    }

    public List<Track> getPanelTracks(String panelName) {
        List<Track> tracks = new ArrayList<>();
        JScrollPane pane = getPanelScrollPane(panelName);
        if (pane != null) {
            for (TrackPanel tp : getTrackPanels(getContainer(pane))) {
                tracks.addAll(tp.getTracks());
            }
        }
        return tracks;
    }

    public int getPanelHeight(String panelName) {
        JScrollPane pane = getPanelScrollPane(panelName);
        return pane == null ? 0 : pane.getHeight();
    }

    /**
     * Restore panel order and heights, for example from a session.  Panels are put in the iteration order of the
     * map, followed by any that are not in it.  Heights are scaled to the current window.
     */
    public void setPanelHeights(Map<String, Integer> heights) {
        if (!legacyLayout) return;
        UIUtilities.invokeOnEventThread(() -> {
            List<JScrollPane> orderedPanes = new ArrayList<>();
            for (String name : heights.keySet()) {
                if (getPanelScrollPane(name) == null) {
                    createNewPanel(name);   // An empty panel
                }
                JScrollPane pane = getPanelScrollPane(name);
                if (pane != null) {
                    orderedPanes.add(pane);
                }
            }
            for (JScrollPane pane : getPanelScrollPanes()) {
                if (!orderedPanes.contains(pane)) {
                    orderedPanes.add(pane);
                }
            }
            if (!orderedPanes.equals(getPanelScrollPanes())) {
                centerSplitPane.removeAll();
                for (JScrollPane pane : orderedPanes) {
                    centerSplitPane.addPane(pane);
                }
            }
            validate();
            if (centerSplitPane.getHeight() <= 0) {
                pendingPanelHeights = heights;   // Not laid out yet, try again on the next revalidation
                return;
            }
            pendingPanelHeights = null;
            panelHeightsStale = false;
            List<JScrollPane> panes = getPanelScrollPanes();
            int[] weights = new int[panes.size()];
            for (int i = 0; i < weights.length; i++) {
                weights[i] = heights.getOrDefault(panes.get(i).getName(), 0);
            }
            applyPanelWeights(weights);
        });
    }

    /**
     * Reorder the panels (not the tracks within them), keeping each panel's current height.  Used by
     * {@link ReorderPanelsDialog} with the 2.X panel layout.
     */
    public void reorderLegacyPanels(List<String> names) {
        List<JScrollPane> orderedPanes = new ArrayList<>();
        int[] weights = new int[names.size()];
        for (String name : names) {
            JScrollPane pane = getPanelScrollPane(name);
            if (pane != null) {
                weights[orderedPanes.size()] = pane.getHeight();
                orderedPanes.add(pane);
            }
        }
        centerSplitPane.removeAll();
        for (JScrollPane pane : orderedPanes) {
            centerSplitPane.addPane(pane);
        }
        centerSplitPane.validate();
        applyPanelWeights(Arrays.copyOf(weights, orderedPanes.size()));
    }

    /**
     * Remove panels, other than the data and feature panels, that no longer have visible tracks.  A panel added by the user
     * is kept until it has had a track.
     */
    private void removeEmptyLegacyPanels() {
        if (!legacyLayout) return;
        boolean removed = false;
        for (JScrollPane pane : getPanelScrollPanes()) {
            List<TrackPanel> trackPanels = getTrackPanels(getContainer(pane));
            if (trackPanels.stream().anyMatch(tp -> tp.getVisibleTrackCount() > 0)) {
                pane.putClientProperty(NEW_PANEL_PROPERTY, null);
            } else if (!isDefaultPanel(pane) && !isNewPanel(pane)) {
                // Hidden tracks, such as the coverage track of a bam, are removed with the panel
                for (TrackPanel tp : trackPanels) {
                    if (tp.hasTracks()) {
                        tp.getTrack().unload();
                    }
                }
                centerSplitPane.removePane(pane);
                removed = true;
            }
        }
        if (removed) {
            resetPanelHeights();
        }
    }

    /**
     * Prepare for a drag and drop reorder by moving the dropped track panel into the panel holding the target.
     * No-op if they already share a panel, which is always the case unless the 2.X panel layout is in use.
     */
    public void moveToPanelOf(TrackPanel droppedPanel, TrackPanel targetPanel) {
        TrackPanelScrollPane dropped = droppedPanel.getScrollPane();
        TrackPanelScrollPane target = targetPanel.getScrollPane();
        if (dropped != null && target != null && dropped.getParent() != target.getParent()) {
            Container source = dropped.getParent();
            source.remove(dropped);
            target.getParent().add(dropped);
            if (getTrackPanels(source).isEmpty()) {
                panelHeightsStale = true;   // Panel is now empty, give its space to the others
            }
        }
    }

    /**
     * Component holding all the track panels, used for snapshots.
     */
    public JComponent getTrackPanelView() {
        return legacyLayout ? centerSplitPane : trackPanelContainer;
    }

    /**
     * Add a track panel at the position determined by the track's order property.
     * Tracks are inserted to maintain ascending order by the order property.
     *
     * @param track the track to add
     * @return the TrackPanelScrollPane containing the track
     */
    public synchronized TrackPanelScrollPane addTrackPanel(Track track) {
        return addTrackPanel(track, null);
    }

    /**
     * Add a track panel to the named panel.  The name is only used with the 2.X panel layout, if null the panel
     * is chosen by track type.
     */
    public synchronized TrackPanelScrollPane addTrackPanel(Track track, String panelName) {

        final TrackPanel trackPanel = new TrackPanel(track.getName(), this);

        trackPanel.addTrack(track);
        final TrackPanelScrollPane sp = new TrackPanelScrollPane();
        track.setViewport(sp);

        Runnable runnable = () -> {
            sp.setViewportView(trackPanel);
            long trackOrder = track.getOrder();
            if (trackOrder == 0) {
                track.setOrder(getTrackPanels().size());
            }
            ScrollableTrackContainer container = legacyLayout ?
                    getPanelContainer(panelName != null ? panelName : getPanelNameFor(track)) : trackPanelContainer;
            int insertPosition = findInsertPosition(container, track.getOrder());
            if (legacyLayout && container.getComponentCount() == 0) {
                panelHeightsStale = true;   // First track in this panel, it needs to be given some space
            }
            container.add(sp, insertPosition);
        };

        UIUtilities.invokeAndWaitOnEventThread(runnable);

        rebuildDividers();

        return sp;
    }

    /**
     * Find the correct insertion position for a track with the given order value.
     * Returns the index where the track should be inserted to maintain ascending order.
     *
     * @param order the order value of the track to insert
     * @return the index at which to insert the track panel
     */
    private int findInsertPosition(Container container, long order) {
        Component[] components = container.getComponents();
        for (int i = 0; i < components.length; i++) {
            Component c = components[i];
            if (c instanceof TrackPanelScrollPane) {
                TrackPanelScrollPane tsp = (TrackPanelScrollPane) c;
                List<Track> tracks = tsp.getTrackPanel().getTracks();
                if (!tracks.isEmpty()) {
                    Track existingTrack = tracks.get(0);
                    if (existingTrack.getOrder() > order) {
                        return i;
                    }
                }
            }
        }
        // If no track has a higher order, insert at the end
        return components.length;
    }

    /**
     * Updates the order property of a track that was moved via drag & drop.
     * Calculates a new order value that places it between its new neighbors,
     * preserving any pinned tracks with extreme order values.
     *
     * @param movedPanel the track panel that was moved
     */
    public void updateMovedTrackOrder(TrackPanel movedPanel) {
        TrackPanelScrollPane movedPane = movedPanel.getScrollPane();
        List<TrackPanel> trackPanels = legacyLayout && movedPane != null ? getTrackPanels(movedPane.getParent()) : getTrackPanels();
        int newIndex = trackPanels.indexOf(movedPanel);
        if (newIndex < 0) return;

        Track movedTrack = movedPanel.getTrack();
        if (movedTrack == null) return;

        long prevOrder = Globals.JS_MIN_SAFE_INTEGER;
        long nextOrder = Globals.JS_MAX_SAFE_INTEGER;

        // Get the order of the previous track (if any)
        if (newIndex > 0) {
            Track prevTrack = trackPanels.get(newIndex - 1).getTrack();
            if (prevTrack != null) {
                prevOrder = prevTrack.getOrder();
            }
        }

        // Get the order of the next track (if any)
        if (newIndex < trackPanels.size() - 1) {
            Track nextTrack = trackPanels.get(newIndex + 1).getTrack();
            if (nextTrack != null) {
                nextOrder = nextTrack.getOrder();
            }
        }

        // Calculate new order as midpoint between neighbors
        long newOrder;
        if (prevOrder == Globals.JS_MIN_SAFE_INTEGER && nextOrder == Globals.JS_MAX_SAFE_INTEGER) {
            // Only track, use 0
            newOrder = 0;
        } else if (prevOrder == Globals.JS_MIN_SAFE_INTEGER) {
            // No previous track, place before next
            newOrder = nextOrder - 1;
        } else if (nextOrder == Globals.JS_MAX_SAFE_INTEGER) {
            // No next track, place after previous
            newOrder = prevOrder + 1;
        } else {
            // Between two tracks, use midpoint
            newOrder = prevOrder + (nextOrder - prevOrder) / 2;
            // If midpoint equals prevOrder (no room), just use prevOrder + 1
            if (newOrder == prevOrder) {
                newOrder = prevOrder + 1;
            }
        }

        movedTrack.setOrder(newOrder);

        // If there was no room the tracks that follow are shifted to keep order values distinct
        makeOrderAscending(getTracks(trackPanels.subList(newIndex, trackPanels.size())));
    }

    private static List<Track> getTracks(List<TrackPanel> trackPanels) {
        List<Track> tracks = new ArrayList<>();
        for (TrackPanel tp : trackPanels) {
            if (tp.getTrack() != null) {
                tracks.add(tp.getTrack());
            }
        }
        return tracks;
    }

    /**
     * Make the order values of the tracks, which are in display order, strictly ascending.  Tracks that are
     * already in order are not changed.
     */
    public static void makeOrderAscending(List<? extends Track> tracks) {
        for (int i = 1; i < tracks.size(); i++) {
            long prevOrder = tracks.get(i - 1).getOrder();
            if (tracks.get(i).getOrder() <= prevOrder) {
                tracks.get(i).setOrder(prevOrder + 1);
            }
        }
    }

    /**
     * Get the index of the track panel containing the specified track.
     *
     * @param track the track to find
     * @return the index of the track panel, or -1 if not found
     */
    public int getTrackPanelIndex(Track track) {
        Component[] components = trackPanelContainer.getComponents();
        for (int i = 0; i < components.length; i++) {
            Component c = components[i];
            if (c instanceof TrackPanelScrollPane) {
                TrackPanelScrollPane tsp = (TrackPanelScrollPane) c;
                if (tsp.getTrackPanel().containsTrack(track)) {
                    return i;
                }
            }
        }
        return -1;
    }

    public void clearTrackPanels() {
        for (JScrollPane pane : getPanelScrollPanes()) {
            getContainer(pane).removeAll();
            pane.putClientProperty(NEW_PANEL_PROPERTY, null);
        }
        removeEmptyLegacyPanels();
        rebuildDividers();
    }

    /**
     * Return an ordered list of TrackPanels.  This method is provided primarily for storing sessions, where
     * TrackPanels need to be stored in proper order
     *
     * @return
     */
    public java.util.List<TrackPanel> getTrackPanels() {
        ArrayList<TrackPanel> panels = new ArrayList<TrackPanel>();
        for (ScrollableTrackContainer container : getTrackContainers()) {
            panels.addAll(getTrackPanels(container));
        }
        return panels;
    }

    /**
     * Reorder track panels using direct scroll pane references.
     * This avoids any name-matching issues that could cause panels to be lost.
     *
     * @param orderedPanes the scroll panes in the desired order
     */
    public void reorderPanels(java.util.List<TrackPanelScrollPane> orderedPanes) {
        // Each pane stays in its current container, there is more than one with the 2.X panel layout
        Map<TrackPanelScrollPane, Container> parents = new HashMap<>();
        for (TrackPanelScrollPane pane : orderedPanes) {
            if (pane != null) {
                parents.put(pane, pane.getParent());
            }
        }
        for (ScrollableTrackContainer container : getTrackContainers()) {
            container.removeAll();
        }
        for (TrackPanelScrollPane pane : orderedPanes) {
            Container parent = pane == null ? null : parents.get(pane);
            if (parent != null) {
                parent.add(pane);
            }
        }
        removeEmptyLegacyPanels();
        rebuildDividers();
        if (panelHeightsStale) {
            resetPanelHeights();
        }
    }

    /**
     * Reorder track panels and update the track order values to match. Used by {@link ReorderPanelsDialog}.
     *
     * @param orderedPanels the track panels in the desired order
     */
    public void reorderTrackPanels(java.util.List<TrackPanel> orderedPanels) {
        java.util.List<TrackPanelScrollPane> orderedPanes = new ArrayList<>();
        for (TrackPanel tp : orderedPanels) {
            if (tp.getScrollPane() != null) {
                orderedPanes.add(tp.getScrollPane());
            }
        }
        reorderPanels(orderedPanes);
        makeOrderAscending(getTracks(getTrackPanels()));
    }

    public void removeEmptyDataPanels() {
        List<TrackPanelScrollPane> emptyPanels = new ArrayList();
        for (TrackPanel tp : getTrackPanels()) {
            if (tp.getTracks().isEmpty()) {
                emptyPanels.add(tp.getScrollPane());
            }
        }
        for (TrackPanelScrollPane panel : emptyPanels) {
            if (panel != null) {
                panel.getParent().remove(panel);
            }
        }
        if (!emptyPanels.isEmpty()) {
            removeEmptyLegacyPanels();
            rebuildDividers();
        }
    }

    public void removeDataPanel(String name) {

        for (TrackPanel tp : getTrackPanels()) {
            if (name.equals(tp.getName())) {
                removeTrackPanel(tp);
                return;
            }
        }
    }

    public void removeTrackPanel(TrackPanel trackPanel) {
        TrackPanelScrollPane sp = trackPanel.getScrollPane();
        if (sp != null) {
            Container container = sp.getParent();
            container.remove(sp);
            if (legacyLayout && getTrackPanels(container).isEmpty()) {
                panelHeightsStale = true;   // Panel is now empty, give its space to the others
            }
            removeEmptyLegacyPanels();
            rebuildDividers();
            container.revalidate();
        }
    }


    public boolean panelIsRemovable(TrackPanel trackPanel) {
        return true;
    }

    /**
     * Rebuild dividers between TrackPanelScrollPanes. Removes all existing
     * {@link TrackPanelDivider} instances from the container and inserts a new
     * divider after each TrackPanelScrollPane (including the last one, so that
     * the last track can also be resized).
     */
    private void rebuildDividers() {
        for (ScrollableTrackContainer container : getTrackContainers()) {
            // Collect the current TrackPanelScrollPanes in order
            List<TrackPanelScrollPane> panes = new ArrayList<>();
            for (Component c : container.getComponents()) {
                if (c instanceof TrackPanelScrollPane) {
                    panes.add((TrackPanelScrollPane) c);
                }
            }

            // Re-add panes, each followed by a divider
            container.removeAll();
            for (int i = 0; i < panes.size(); i++) {
                TrackPanelScrollPane above = panes.get(i);
                TrackPanelScrollPane below = (i + 1 < panes.size()) ? panes.get(i + 1) : null;
                container.add(above);
                container.add(new TrackPanelDivider(above, below));
            }

            container.revalidate();
            container.repaint();
        }
    }

    public void updatePanelDimensions() {
        Insets insets = applicationHeaderPanel.getInsets();
        namePanelX = insets.left;
        attributePanelWidth = calculateAttributeWidth();
        if (attributePanelWidth > 0) {
            attributePanelX = namePanelX + namePanelWidth + hgap;
            dataPanelX = attributePanelX + attributePanelWidth + hgap;
        } else {
            attributePanelX = namePanelX + namePanelWidth + hgap;
            dataPanelX = attributePanelX;
        }
        dataPanelWidth = applicationHeaderPanel.getWidth() - insets.right - dataPanelX;
    }

    public int calculateAttributeWidth() {

        if (!PreferencesManager.getPreferences().getAsBoolean(SHOW_ATTRIBUTE_VIEWS_KEY)) {
            return 0;
        }
        Collection<String> attributeKeys = AttributeManager.getInstance().getVisibleAttributes();
        int attributeCount = attributeKeys.size();
        if (attributeCount == 0) {
            return 0;
        }
        int packWidth = (attributeCount) * (AttributeHeaderPanel.ATTRIBUTE_COLUMN_WIDTH +
                AttributeHeaderPanel.COLUMN_BORDER_WIDTH) + AttributeHeaderPanel.COLUMN_BORDER_WIDTH;
        return packWidth;
    }

    public boolean isExpanded() {
        return namePanelWidth > 0;
    }

    public int getAttributePanelWidth() {
        return attributePanelWidth;
    }

    public int getNamePanelX() {
        return namePanelX;
    }

    public int getNamePanelWidth() {
        return namePanelWidth;
    }

    public int getAttributePanelX() {
        return attributePanelX;
    }


    public int getDataPanelX() {
        return dataPanelX;
    }


    public int getDataPanelWidth() {
        return dataPanelWidth;
    }

    /**
     * Returns the total left offset for panels, which includes the drag handle width
     * plus the selection panel width if selection panels are visible.
     */
    public int getLeftOffset() {
        int offset = DragHandlePanel.DRAG_HANDLE_WIDTH;
        if (PreferencesManager.getPreferences().getAsBoolean(SHOW_SELECTION_PANEL)) {
            offset += TrackSelectionPanel.SELECTION_PANEL_WIDTH;
        }
        return offset;
    }

    public ScrollableTrackContainer getTrackPanelContainer() {
        return trackPanelContainer;
    }

    /**
     * The outer scroll pane that scrolls the entire stack of track panels.
     * Used by {@link TrackPanelScrollPane} to hand off wheel scrolling once an
     * internally-scrollable track reaches its top or bottom limit.
     */
    public JScrollPane getTrackPanelScrollPane() {
        return trackPanelScrollPane;
    }

    /**
     * Scroll the track stack, if needed, so the given track panels are visible.  Panels that fit are brought
     * into view with the minimum scroll; panels taller than the viewport are aligned with its top.  The
     * scroll is clamped so the view never extends past the bottom of the track stack.
     */
    public void scrollToTrackPanels(List<TrackPanel> panels) {
        if (legacyLayout) {
            // Each panel scrolls independently.  Bring the topmost of the given tracks in each into view, so a
            // newly created panel starts scrolled to the top.
            centerSplitPane.validate();
            Map<Container, Rectangle> extents = new LinkedHashMap<>();
            for (TrackPanel tp : panels) {
                TrackPanelScrollPane sp = tp.getScrollPane();
                if (sp != null && sp.getParent() instanceof ScrollableTrackContainer) {
                    extents.merge(sp.getParent(), sp.getBounds(), Rectangle::union);
                }
            }
            for (Map.Entry<Container, Rectangle> entry : extents.entrySet()) {
                Rectangle r = entry.getValue();
                r.height = Math.min(r.height, entry.getKey().getParent().getHeight());   // No taller than the viewport
                ((JComponent) entry.getKey()).scrollRectToVisible(r);
            }
            return;
        }
        trackPanelScrollPane.validate();
        int top = Integer.MAX_VALUE;
        int bottom = Integer.MIN_VALUE;
        for (TrackPanel tp : panels) {
            TrackPanelScrollPane sp = tp.getScrollPane();
            if (sp != null && sp.getParent() == trackPanelContainer) {
                top = Math.min(top, sp.getY());
                bottom = Math.max(bottom, sp.getY() + sp.getHeight());
            }
        }
        if (top > bottom) return;

        JScrollBar bar = trackPanelScrollPane.getVerticalScrollBar();
        int viewHeight = trackPanelScrollPane.getViewport().getHeight();
        int value = bar.getValue();
        if (top >= value && bottom <= value + viewHeight) return;   // Already fully visible

        int newValue = top < value ? top : Math.min(top, bottom - viewHeight);
        newValue = Math.max(0, Math.min(newValue, bar.getMaximum() - bar.getVisibleAmount()));
        bar.setValue(newValue);
    }

    public HeaderSelectAllPanel getHeaderSelectAllPanel() {
        return headerSelectAllPanel;
    }

    /**
     * Show or hide the track selection checkboxes across all track panels and the header
     * select-all checkbox, and persist the state in preferences.  Shared by the "Show
     * Selection Checkboxes" View menu item and the single-click select action in the
     * track name panel.
     */
    public void setSelectionPanelsVisible(boolean show) {
        PreferencesManager.getPreferences().put(SHOW_SELECTION_PANEL, show);
        for (TrackPanel tp : getTrackPanels()) {
            TrackPanelScrollPane sp = tp.getScrollPane();
            if (sp != null) {
                sp.setSelectionPanelVisible(show);
            }
        }
        if (headerSelectAllPanel != null) {
            headerSelectAllPanel.setCheckBoxVisible(show);
        }
        revalidateTrackPanels();
    }

    public int getTrackPanelViewportHeight() {
        return trackPanelScrollPane.getViewport().getHeight();
    }

    /** Sum of preferred heights of non-track components (dividers, margins) in the track container. */
    public int getTrackContainerOverhead() {
        int overhead = 0;
        for (Component c : trackPanelContainer.getComponents()) {
            if (!(c instanceof TrackPanelScrollPane)) {
                overhead += c.getPreferredSize().height;
            }
        }
        return overhead;
    }



    public void paintOffscreen(Graphics2D g, Rectangle rect, boolean batch) {

        // Header
        int width = applicationHeaderPanel.getWidth();
        int height = applicationHeaderPanel.getHeight();

        Graphics2D headerGraphics = (Graphics2D) g.create();
        Rectangle headerRect = new Rectangle(0, 0, width, height);
        applicationHeaderPanel.paintOffscreen(headerGraphics, headerRect, batch);
        headerGraphics.dispose();

        // Now loop through track panels
        g.translate(0, height);
        paintTrackPanelsOffscreen(g, batch);
    }

    /**
     * Paint the track area, without the header.
     */
    void paintTrackPanelsOffscreen(Graphics2D g, boolean batch) {

        if (legacyLayout) {
            paintPanelsOffscreen(g, batch);
            return;
        }

        // Get the components of the center pane and sort by Y position.
        Component[] components = trackPanelContainer.getComponents();
        Arrays.sort(components, Comparator.comparingInt(Component::getY));

        int dy = components[0].getY();
        for (Component c : components) {

            Graphics2D g2d = (Graphics2D) g.create();
            g2d.translate(0, dy);

            if (c instanceof TrackPanelScrollPane) {
                TrackPanelScrollPane tsp = (TrackPanelScrollPane) c;

                int panelHeight = tsp.getSnapshotHeight(batch);

                Rectangle tspRect = new Rectangle(0, 0, tsp.getWidth(), panelHeight);

                g2d.setClip(tspRect);
                tsp.paintOffscreen(g2d, tspRect, batch);
                dy += tspRect.height;

            } else {
                g2d.setClip(new Rectangle(0, 0, c.getWidth(), c.getHeight()));
                c.paint(g2d);
                dy += c.getHeight();
            }

            g2d.dispose();

        }
    }

    /**
     * Paint the panels of the 2.X layout one below the other.  Each is painted at its snapshot height, showing the
     * part that is scrolled into view on screen unless the whole panel fits.
     */
    private void paintPanelsOffscreen(Graphics2D g, boolean batch) {
        int y = 0;
        for (JScrollPane pane : getPanelScrollPanes()) {
            int panelHeight = getPanelSnapshotHeight(pane, batch);
            if (panelHeight <= 0) continue;

            int visibleTop = panelHeight > pane.getHeight() ? 0 : pane.getViewport().getViewPosition().y;
            int visibleBottom = visibleTop + panelHeight;
            for (Component c : getContainer(pane).getComponents()) {
                int top = Math.max(c.getY(), visibleTop);
                int bottom = Math.min(c.getY() + c.getHeight(), visibleBottom);
                if (bottom <= top) continue;

                Graphics2D g2d = (Graphics2D) g.create();
                g2d.translate(0, y + top - visibleTop);
                Rectangle rect = new Rectangle(0, 0, c.getWidth(), bottom - top);
                g2d.setClip(rect);
                if (c instanceof TrackPanelScrollPane) {
                    ((TrackPanelScrollPane) c).paintOffscreen(g2d, rect, batch, top - c.getY());
                } else {
                    c.paint(g2d);
                }
                g2d.dispose();
            }
            y += panelHeight + centerSplitPane.getDividerSize();
        }
    }

    /**
     * The track rectangle for offscreen painting of a track panel component.  As on screen the track is
     * laid out at its full height, and clipped to the part to paint.  This matters when the track is scrolled.
     */
    static Rectangle getOffscreenTrackRectangle(Component c, Rectangle rect) {
        return new Rectangle(rect.x, 0, rect.width, Math.max(c.getHeight(), rect.y + rect.height));
    }

    private int getPanelSnapshotHeight(JScrollPane pane, boolean batch) {
        int maxPanelHeight = SnapshotUtilities.getMaxPanelHeight();
        if (batch && maxPanelHeight > 0) {
            return Math.min(maxPanelHeight, Math.max(pane.getHeight(), getContainer(pane).getPreferredSize().height));
        }
        return pane.getHeight();
    }

    /**
     * Return the image height required to paint this component with current options.  This is used to size bitmap
     * images for offscreen drawing.
     *
     * @return
     */
    @Override
    public int getSnapshotHeight(boolean batch) {

        if (batch && legacyLayout) {
            int height = applicationHeaderPanel.getHeight();
            for (JScrollPane pane : getPanelScrollPanes()) {
                int panelHeight = getPanelSnapshotHeight(pane, batch);
                if (panelHeight > 0) {
                    height += panelHeight + centerSplitPane.getDividerSize();
                }
            }
            return height;
        } else if (batch) {
            int height = applicationHeaderPanel.getHeight();

            for (Component c : trackPanelContainer.getComponents()) {

                if (c instanceof TrackPanelScrollPane) {

                    TrackPanelScrollPane tsp = (TrackPanelScrollPane) c;

                    //Skip if panel has no tracks
                    if (tsp.getTrackPanel().getTracks().size() == 0) {
                        continue;
                    }

                    height += tsp.getSnapshotHeight(batch);

                } else {
                    height += c.getHeight();
                }

            }
            return height;
        } else {
            return getHeight();
        }
    }

    int getTrackPanelsSnapshotHeight(boolean batch) {
        return getSnapshotHeight(batch) - applicationHeaderPanel.getHeight();
    }

    public void repaintHeaderPanels() {
        headerPanelContainer.repaint();
    }

    // DropTargetListener implementation

    @Override
    public void dragEnter(DropTargetDragEvent dtde) {
        if (isTrackPanelDrag(dtde)) {
            dtde.acceptDrag(DnDConstants.ACTION_MOVE);   // A track dropped on a panel, 2.X panel layout
        } else if (isDragAcceptable(dtde)) {
            dtde.acceptDrag(DnDConstants.ACTION_COPY);
        } else {
            dtde.rejectDrag();
        }
    }

    @Override
    public void dragOver(DropTargetDragEvent dtde) {
        // No action needed
    }

    @Override
    public void dropActionChanged(DropTargetDragEvent dtde) {
        // No action needed
    }

    @Override
    public void dragExit(DropTargetEvent dte) {
        // No action needed
    }

    @Override
    public void drop(DropTargetDropEvent dtde) {
        try {
            if (dropTrackOnPanel(dtde)) {
                return;
            }
            if (GenomeManager.getInstance().isLoadingGenome()) {
                // As with the menus, which are disabled, nothing can be loaded while a genome is loading
                dtde.rejectDrop();
                return;
            }
            dtde.acceptDrop(DnDConstants.ACTION_COPY);
            Transferable transferable = dtde.getTransferable();

            // A single resource can arrive through more than one flavor (e.g. Finder supplies both
            // javaFileListFlavor and text/uri-list), so collect into ordered sets to remove duplicates.
            Set<File> droppedFiles = new LinkedHashSet<>();
            Set<String> droppedUrls = new LinkedHashSet<>();

            // Try to get files
            if (transferable.isDataFlavorSupported(DataFlavor.javaFileListFlavor)) {
                @SuppressWarnings("unchecked")
                List<File> files = (List<File>) transferable.getTransferData(DataFlavor.javaFileListFlavor);
                droppedFiles.addAll(files);
            }

            // Try to get URLs/URIs (for URL drops, including from browsers)
            if (transferable.isDataFlavorSupported(DataFlavor.stringFlavor)) {
                String data = (String) transferable.getTransferData(DataFlavor.stringFlavor);
                if (data != null && !data.trim().isEmpty()) {
                    // Parse potential URLs (one per line)
                    String[] lines = data.split("\\r?\\n");
                    for (String line : lines) {
                        line = line.trim();
                        if (isUrl(line)) {
                            droppedUrls.add(line);
                        }
                    }
                }
            }

            // Try URI list flavor (common on Linux)
            DataFlavor uriListFlavor = new DataFlavor("text/uri-list;class=java.lang.String");
            if (transferable.isDataFlavorSupported(uriListFlavor)) {
                String data = (String) transferable.getTransferData(uriListFlavor);
                if (data != null) {
                    String[] uris = data.split("\\r?\\n");
                    for (String uriStr : uris) {
                        uriStr = uriStr.trim();
                        if (!uriStr.isEmpty() && !uriStr.startsWith("#")) {
                            try {
                                URI uri = new URI(uriStr);
                                if ("file".equals(uri.getScheme())) {
                                    droppedFiles.add(new File(uri));
                                } else if (uri.getScheme() == null) {
                                    // macOS supplies plain paths, not file:// URIs, in text/uri-list
                                    droppedFiles.add(new File(uriStr));
                                } else {
                                    droppedUrls.add(uriStr);
                                }
                            } catch (Exception e) {
                                // Ignore invalid URIs
                            }
                        }
                    }
                }
            }

            // Load dropped files and URLs as tracks or sessions
            List<ResourceLocator> locators = new ArrayList<>();

            // First check for a session
            String sessionPath = null;
            if (droppedFiles.size() == 1 && isSessionExtension(droppedFiles.iterator().next().getName())) {
                // If it's a single XML or JSON file, treat it as a session file
                sessionPath = droppedFiles.iterator().next().getAbsolutePath();
            } else if (droppedUrls.size() == 1 && isSessionUrl(droppedUrls.iterator().next())) {
                // If it's a single URL ending in .xml or .json, treat it as a session URL
                sessionPath = droppedUrls.iterator().next();
            }
            if (sessionPath != null) {
                final String sp = sessionPath;
                LongRunningTask.submit(() -> this.igv.loadSession(sp, null));
                dtde.dropComplete(true);
                return;
            }

            // Add file locators
            if (!droppedFiles.isEmpty()) {
                locators.addAll(ResourceLocator.getLocators(droppedFiles));
            }

            // Add URL locators
            for (String url : droppedUrls) {
                locators.add(new ResourceLocator(url));
            }

            if (!locators.isEmpty()) {
                igv.loadTracks(locators);
            }

            dtde.dropComplete(true);
        } catch (Exception e) {
            dtde.dropComplete(false);
        }
    }

    /**
     * With the 2.X panel layout a track dropped on a panel, but not on another track, is moved to the end of
     * that panel.
     *
     * @return true if the drop was handled
     */
    private boolean dropTrackOnPanel(DropTargetDropEvent dtde) throws Exception {
        DataFlavor trackPanelFlavor = TrackPanel.getTrackPanelDataFlavor();
        if (!legacyLayout || !dtde.getTransferable().isDataFlavorSupported(trackPanelFlavor)) {
            return false;
        }
        dtde.acceptDrop(DnDConstants.ACTION_MOVE);
        TrackPanel droppedPanel = (TrackPanel) dtde.getTransferable().getTransferData(trackPanelFlavor);
        TrackPanelScrollPane sp = droppedPanel == null ? null : droppedPanel.getScrollPane();
        Point p = SwingUtilities.convertPoint(dtde.getDropTargetContext().getComponent(), dtde.getLocation(), centerSplitPane);
        for (JScrollPane pane : getPanelScrollPanes()) {
            if (sp != null && pane.getBounds().contains(p)) {
                Container source = sp.getParent();
                boolean wasEmpty = getTrackPanels(getContainer(pane)).isEmpty();
                source.remove(sp);
                getContainer(pane).add(sp);
                removeEmptyLegacyPanels();
                rebuildDividers();
                updateMovedTrackOrder(droppedPanel);
                if (wasEmpty || getTrackPanels(source).isEmpty()) {
                    resetPanelHeights();
                }
                break;
            }
        }
        dtde.dropComplete(true);
        return true;
    }

    private boolean isTrackPanelDrag(DropTargetDragEvent dtde) {
        try {
            return legacyLayout && dtde.isDataFlavorSupported(TrackPanel.getTrackPanelDataFlavor());
        } catch (Exception e) {
            return false;
        }
    }

    private boolean isDragAcceptable(DropTargetDragEvent dtde) {
        return dtde.isDataFlavorSupported(DataFlavor.javaFileListFlavor) ||
                dtde.isDataFlavorSupported(DataFlavor.stringFlavor);
    }

    private boolean isUrl(String str) {
        if (str == null) return false;
        String lower = str.toLowerCase();
        return lower.startsWith("http://") ||
                lower.startsWith("https://") ||
                lower.startsWith("ftp://") ||
                lower.startsWith("s3://") ||
                lower.startsWith("gs://");
    }

    private static boolean isSessionExtension(String path) {
        return path.endsWith(".xml") || path.endsWith(".json");
    }

    private static boolean isSessionUrl(String url) {
        try {
            return isSessionExtension(URLUtils.getPath(url));   // Ignore query string and fragment
        } catch (MalformedURLException e) {
            return isSessionExtension(url);
        }
    }

    /**
     * Recursively install a DropTarget on the given component and all its
     * descendants so that drop events anywhere in the UI are handled.
     * <p>
     * Components that already have their own DropTarget (e.g. TrackPanel for reorder D&D,
     * HeaderPanel for frame reorder D&D) are left untouched — their listeners already
     * delegate unhandled flavors (like file drops) to {@link #drop}.
     * <p>
     * For components without a DropTarget, a forwarding listener is installed that
     * locates the nearest ancestor with a DropTarget and dispatches the event there.
     * This preserves the existing D&D behaviour (e.g. track reorder) while also making
     * file drops work everywhere.
     * <p>
     * A ContainerListener is added to every Container so that dynamically added
     * children (e.g. new track panels) are handled automatically.
     */
    private void installDropTargetRecursively(Component comp) {
        if (comp.getDropTarget() == null) {
            // Install a forwarding DropTarget that bubbles the event up to the nearest
            // ancestor that has its own DropTarget (ultimately reaching MainPanel).
            DropTargetListener forwarder = new DropTargetAdapter() {
                @Override
                public void drop(DropTargetDropEvent dtde) {
                    DropTarget ancestorDt = findAncestorDropTarget(comp);
                    if (ancestorDt != null) {
                        ancestorDt.drop(dtde);
                    }
                }
            };
            new DropTarget(comp, DnDConstants.ACTION_COPY_OR_MOVE, forwarder, true);
        }
        if (comp instanceof Container) {
            Container container = (Container) comp;
            for (Component child : container.getComponents()) {
                installDropTargetRecursively(child);
            }
            container.addContainerListener(new ContainerListener() {
                @Override
                public void componentAdded(ContainerEvent e) {
                    installDropTargetRecursively(e.getChild());
                }

                @Override
                public void componentRemoved(ContainerEvent e) {
                    // No action needed on removal
                }
            });
        }
    }

    /**
     * Walk up the component hierarchy and return the DropTarget of the first
     * ancestor that has one.  Returns {@code null} if none is found.
     */
    private static DropTarget findAncestorDropTarget(Component comp) {
        Container parent = comp.getParent();
        while (parent != null) {
            DropTarget dt = parent.getDropTarget();
            if (dt != null) {
                return dt;
            }
            parent = parent.getParent();
        }
        return null;
    }
}
