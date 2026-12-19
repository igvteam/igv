package org.igv.bedpe;

import org.igv.Globals;
import org.igv.event.IGVEvent;
import org.igv.event.IGVEventBus;
import org.igv.event.IGVEventObserver;
import org.igv.event.ViewChange;
import org.igv.feature.genome.Genome;
import org.igv.feature.genome.GenomeManager;
import org.igv.hic.ContactRecord;
import org.igv.hic.HicFile;
import org.igv.hic.Region;
import org.igv.renderer.ContinuousColorScale;
import org.igv.ui.IGV;
import org.igv.ui.panel.FrameManager;
import org.igv.ui.panel.Paintable;
import org.igv.ui.panel.ReferenceFrame;
import org.igv.ui.panel.RulerPanel;

import javax.swing.*;
import java.awt.*;
import java.awt.event.*;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.stream.Collectors;

public class ContactMapView extends JPanel implements IGVEventObserver, Paintable {

    private static final int DEFAULT_SIZE = 800;  // Initial width and height of the map, in pixels

    private InteractionTrack track;
    private HicFile hicFile;
    private String normalization;
    private Color color;
    private Color backgroundColor;  // Background color for the contact map, based on light/dark mode
    private Map<String, ContinuousColorScale> colorScaleCache = new HashMap<>();  // Key: "normalization_binSize", computed once per combination
    private ReferenceFrame frame;  // Current genomic region frame (dynamic), shared with the ruler panel
    private ReferenceFrame igvFrame;  // The IGV frame this view is synchronized with
    private int syncedState;  // State of "frame" when last set by this view
    private double syncedScale;  // Scale of "frame" when last set by this view
    private long lastDragTime;
    private Point dragStart;
    private double dragStartOrigin;
    private boolean dragging = false;
    private boolean dragVertical;
    private int binSize; // Bin size for the current genomic region (dynamic)
    private int startBin; // Start bin for the current genomic region (dynamic)
    private int nBins;  // Number of map bins for the current genomic region (dynamic)
    private RulerPanel rulerPanel;  // Reference to ruler panel for synchronized updates
    private JTextField maxField;
    private JSlider maxSlider;
    private JLabel binSizeLabel;  // Display for current bin size
    private double sliderMinValue = 0;
    private double sliderMaxValue = 100;

    // Throttle fields for slider updates: ensure color-scale updates occur at most once every 100 ms
    private final Object sliderThrottleLock = new Object();
    private volatile long lastSliderApplyTime = 0;
    private javax.swing.Timer sliderThrottleTimer = null;
    private volatile double pendingSliderValue = Double.NaN;

    // Cached data for rendering
    private volatile List<ContactRecord> cachedRecords;
    private volatile boolean isLoading = false;
    private volatile String loadingError = null;

    // Background executor for data fetching
    private final ExecutorService dataFetchExecutor = Executors.newSingleThreadExecutor();
    private Future<?> currentFetchTask;

    // Cache key to detect when data needs to be refetched
    private volatile String dataCacheKey = null;

    public ContactMapView(InteractionTrack track, HicFile hicFile, String normalization, ReferenceFrame igvFrame, Color color) {

        this.track = track;
        this.hicFile = hicFile;
        this.normalization = normalization;
        this.igvFrame = igvFrame;
        // The view has its own frame and event bus.  Navigation in this view is forwarded to the IGV frame.
        IGVEventBus eventBus = new IGVEventBus();
        eventBus.subscribe(ViewChange.class, this);
        this.frame = new ReferenceFrame(igvFrame, eventBus);
        this.color = color;
        this.backgroundColor = Globals.isDarkMode() ? Color.BLACK : Color.WHITE;
        binSize = hicFile.getBinSize(frame.getChrName(), frame.getScale());
        startBin = (int) (frame.getOrigin() / binSize);

        // Adjust frame to align with bin boundaries
        int endBin = (int) (frame.getEnd() / binSize);
        int nBins = endBin - startBin;
        this.nBins = nBins;  // Store the initial number of bins
        frame.setOrigin(startBin * binSize);
        frame.setScale(binSize);
        frame.setWidthInPixels(nBins);

        // Set initial preferred size but don't constrain min/max to allow resizing
        // The initial size is fixed, independent of the number of bins in view
        setPreferredSize(new Dimension(DEFAULT_SIZE, DEFAULT_SIZE));

        // Add component listener to handle resize events
        this.addComponentListener(new ComponentAdapter() {
            @Override
            public void componentResized(ComponentEvent e) {
                updateFrameForSize();
                if (rulerPanel != null) {
                    rulerPanel.repaint();
                }
                repaint();
            }
        });

        this.addMouseMotionListener(new MouseMotionAdapter() {
            @Override
            public void mouseMoved(MouseEvent e) {
                super.mouseMoved(e);
                // Calculate coordinates based on current scale
                double scaleFactor = (double) getWidth() / ContactMapView.this.nBins;
                int binX = (int) (e.getX() / scaleFactor) + startBin;
                int binY = (int) (e.getY() / scaleFactor) + startBin;
                int coordX = binX * binSize + binSize / 2;
                int coordY = binY * binSize + binSize / 2;
                track.setMarkerBounds(new int[]{coordX, coordY});

                // Lookup a contact record for these bins (or the transpose) and update tooltip
                // Disabled for performance reasons, revist with a better algorithm
//                if (cachedRecords != null) {
//                    final int searchBin1 = binX;
//                    final int searchBin2 = binY;
//                    ContactRecord found = cachedRecords.stream()
//                            .filter(r -> (r.bin1() == searchBin1 && r.bin2() == searchBin2) ||
//                                    (r.bin1() == searchBin2 && r.bin2() == searchBin1))
//                            .findFirst()
//                            .orElse(null);
//                    if (found != null) {
//                        setToolTipText(String.format("Counts: %d   Normalized Counts: %.2f", (int) found.counts(), found.normCounts()));
//                    } else {
//                        setToolTipText(null);
//                    }
//                } else {
//                    setToolTipText(null);
//                }

                //String tooltip = String.format("Bin1: %d (Coord: %d), Bin2: %d (Coord: %d)", binX, coordX, binY, coordY);
                //setToolTipText(tooltip);
            }

            /**
             * Pan along the diagonal.  The map shares a single axis with the IGV view, so a drag is
             * constrained to one dimension, horizontal or vertical depending on its initial direction.
             */
            @Override
            public void mouseDragged(MouseEvent e) {
                if (dragStart == null || isWholeGenomeView()) {
                    return;
                }
                // Throttle, as in the IGV pan tool
                long currentTime = System.currentTimeMillis();
                if (currentTime - lastDragTime < 50) {
                    return;
                }
                lastDragTime = currentTime;
                int dx = e.getX() - dragStart.x;
                int dy = e.getY() - dragStart.y;
                if (!dragging) {
                    if (e.getPoint().distance(dragStart) < 2) {
                        return;
                    }
                    dragging = true;
                    dragVertical = Math.abs(dy) > Math.abs(dx);
                }
                ReferenceFrame igvFrame = getIgvFrame();
                double origin = dragStartOrigin - (dragVertical ? dy : dx) * frame.getScale();
                int delta = (int) Math.round((origin - igvFrame.getOrigin()) / igvFrame.getScale());
                if (delta != 0) {
                    igvFrame.shiftOriginPixelsPanning(delta);
                }
            }
        });

        this.addMouseListener(new MouseAdapter() {
            @Override
            public void mouseExited(MouseEvent e) {
                super.mouseExited(e);
                track.setMarkerBounds(null);
            }

            @Override
            public void mousePressed(MouseEvent e) {
                if (SwingUtilities.isLeftMouseButton(e)) {
                    dragStart = e.getPoint();
                    dragStartOrigin = getIgvFrame().getOrigin();
                }
            }

            /**
             * mouseClicked is not used because it is emitted only if the mouse has not moved between press and release.
             */
            @Override
            public void mouseReleased(MouseEvent e) {
                if (dragStart == null) {
                    return;
                }
                dragStart = null;
                if (dragging) {
                    dragging = false;
                    getIgvFrame().dragStopped();
                } else if (e.isAltDown()) {
                    zoom(e, -1);
                } else if (e.getClickCount() == 2) {
                    zoom(e, 1);
                }
            }
        });

        track.setContactMapView(this);

        // Initial data fetch
        fetchDataAsync();

        IGVEventBus.getInstance().subscribe(ViewChange.class, this);
    }

    /**
     * The IGV frame this view is synchronized with.  Fall back to the default frame if it is no longer in use,
     * e.g. after leaving gene list mode.
     */
    private ReferenceFrame getIgvFrame() {
        if (!FrameManager.getFrames().contains(igvFrame)) {
            igvFrame = FrameManager.getDefaultFrame();
        }
        return igvFrame;
    }

    private boolean isWholeGenomeView() {
        return frame.getChrName().equals(Globals.CHR_ALL);
    }

    /**
     * Zoom the IGV view, this view follows.  The zoom is centered on the diagonal, at the midpoint of the x and y
     * positions clicked.  In whole genome view jump to the chromosome clicked.
     */
    private void zoom(MouseEvent e, int zoomIncrement) {
        if (isWholeGenomeView()) {
            if (zoomIncrement > 0) {
                Genome genome = GenomeManager.getInstance().getCurrentGenome();
                String chr = genome.getChromosomeCoordinate((int) frame.getChromosomePosition(e.getX())).getChr();
                getIgvFrame().changeChromosome(chr, true);
            }
        } else {
            double center = (frame.getChromosomePosition(e.getX()) + frame.getChromosomePosition(e.getY())) / 2;
            getIgvFrame().doIncrementZoom(zoomIncrement, center);
        }
    }

    /**
     * Generate a cache key based on current view parameters.
     * If this key changes, we need to refetch data.
     */
    private String generateCacheKey() {
        return String.format("%s:%d:%d:%d:%s",
                frame.getChrName(),
                (int) frame.getOrigin(),
                (int) frame.getEnd(),
                binSize,
                normalization);
    }

    /**
     * Generate a compound key for the color scale cache.
     * Combines normalization and binSize so each combination has its own cached color scale.
     */
    private String getColorScaleCacheKey() {
        return normalization + "_" + binSize;
    }

    /**
     * Fetch contact records asynchronously in a background thread.
     * When complete, triggers a repaint on the EDT.
     */
    private void fetchDataAsync() {
        String newCacheKey = generateCacheKey();

        // Check if we already have valid cached data
        if (newCacheKey.equals(dataCacheKey) && cachedRecords != null && !isLoading) {
            return; // Data is already cached
        }

        // Cancel any pending fetch task
        if (currentFetchTask != null && !currentFetchTask.isDone()) {
            currentFetchTask.cancel(true);
        }

        isLoading = true;
        loadingError = null;
        // DON'T update dataCacheKey yet - only update it when data actually arrives
        // This prevents the race condition where dataMatchesCurrentView returns true
        // but we're still using stale cachedRecords

        // Trigger repaint to show loading indicator
        repaint();

        // Capture current state for the background thread
        final String chrName = frame.getChrName();
        final int origin = (int) frame.getOrigin();
        final int end = (int) frame.getEnd();
        final int currentBinSize = binSize;
        final String fetchCacheKey = newCacheKey;

        // Threshold on contact records.
        int countThreshold;
        if (chrName.equalsIgnoreCase("all")) {
            // For "all" chromosomes, scale bin size by 1000x to reduce data volume
            countThreshold = 100;
        } else {
            countThreshold = getCountThreshold(binSize);
        }


        currentFetchTask = dataFetchExecutor.submit(() -> {
            try {
                Region region = new Region(chrName, origin, end);
                List<ContactRecord> records = hicFile.getContactRecords(
                        region,
                        region,
                        "BP",
                        currentBinSize,
                        normalization,
                        true,
                        countThreshold
                );

                // Update cache on EDT to avoid race conditions
                SwingUtilities.invokeLater(() -> {
                    // Always update - we have fresh data for this fetch
                    cachedRecords = records;
                    dataCacheKey = fetchCacheKey;  // NOW update dataCacheKey with the fresh data
                    isLoading = false;
                    loadingError = null;
                    repaint();
                });

            } catch (IOException e) {
                SwingUtilities.invokeLater(() -> {
                    dataCacheKey = fetchCacheKey;  // Update cache key even on error
                    isLoading = false;
                    loadingError = e.getMessage();
                    repaint();
                });
            } catch (Exception e) {
                SwingUtilities.invokeLater(() -> {
                    dataCacheKey = fetchCacheKey;  // Update cache key even on error
                    isLoading = false;
                    loadingError = "Unexpected error: " + e.getMessage();
                    repaint();
                });
            }
        });
    }

    /**
     * Determine count threshold based on bin size. Larger bin sizes get higher thresholds to reduce noise.
     * Linear mapping: binSize 5000 → 0, binSize 250000 → 10, everything above 250000 → 10
     *
     * @param binSize
     * @return
     */
    private static int getCountThreshold(int binSize) {
        if (binSize <= 5000) return 0;
        if (binSize >= 250000) return 10;
        // Linear interpolation: threshold = (binSize - 5000) * 10 / (250000 - 5000)
        return (int) Math.round((binSize - 5000) * 10.0 / 245000.0);
    }

    /**
     * Shutdown the executor service. Should be called when the view is disposed.
     */
    public void dispose() {
        // Cancel any pending fetch task
        if (currentFetchTask != null) {
            currentFetchTask.cancel(true);
        }

        // Gracefully shutdown the executor
        dataFetchExecutor.shutdown();
        try {
            // Wait up to 2 seconds for current task to complete
            if (!dataFetchExecutor.awaitTermination(2, java.util.concurrent.TimeUnit.SECONDS)) {
                // Force shutdown if task doesn't complete in time
                dataFetchExecutor.shutdownNow();
            }
        } catch (InterruptedException e) {
            // If interrupted while waiting, force shutdown
            dataFetchExecutor.shutdownNow();
            Thread.currentThread().interrupt();
        }
    }

    /**
     * Change the genomic position by supplying a new ReferenceFrame.
     * The frame will be adjusted to align with bin boundaries of the hicFile.
     * If the bin size changes, the frame scale is adjusted to fit the specified
     * genomic range within the existing component size (no resize).
     *
     * @param newFrame the new ReferenceFrame specifying the genomic region to display
     */
    public void setReferenceFrame(ReferenceFrame newFrame) {

        // The frame is shared with the ruler panel, update it in place
        frame.setChromosomeName(newFrame.getChrName());

        // Recalculate bin size for the new frame's scale
        binSize = hicFile.getBinSize(newFrame.getChrName(), newFrame.getScale());

        // Update bin size label display
        if (binSizeLabel != null) {
            binSizeLabel.setText(formatBinSize(binSize));
        }

        // Calculate how many bins are needed to span the requested genomic range
        int genomicSpan = (int) (newFrame.getEnd() - newFrame.getOrigin());
        nBins = (int) Math.ceil((double) genomicSpan / binSize);

        // Align to bin boundaries - startBin is the first bin we'll display
        startBin = (int) (newFrame.getOrigin() / binSize);

        // Set the frame scale and width based on the requested region, then the origin
        // The origin is set directly, setOrigin() can shift it off the bin boundary at the end of a chromosome
        frame.setScale(binSize);
        frame.setWidthInPixels(nBins);
        frame.origin = startBin * binSize;

        // Update the frame scale to fit the requested genomic span in the current component width
        // This will adjust the scale so the genomic region fits in the available pixels
        updateFrameForSize();

        // Trigger async data fetch
        fetchDataAsync();

        // Trigger repaint to show the new region
        if (rulerPanel != null) {
            rulerPanel.repaint();
        }
        repaint();
    }

    /**
     * Update the ReferenceFrame scale and widthInPixels based on the current component size.
     * This allows the view to be responsive to window resizing while maintaining the same genomic region.
     */
    private void updateFrameForSize() {
        int currentWidth = getWidth();
        if (currentWidth <= 0) return;

        // Calculate the scale factor: how many pixels per bin
        double pixelsPerBin = (double) currentWidth / nBins;

        // Update the frame's scale to reflect the new pixels-per-base-pair ratio
        // Scale is base pairs per pixel, so we need binSize / pixelsPerBin
        double newScale = binSize / pixelsPerBin;
        frame.setScale(newScale);

        // Update width in pixels to match the current component width
        frame.setWidthInPixels(currentWidth);

        syncedState = frame.stateHash();
        syncedScale = newScale;
    }

    @Override
    public Dimension getPreferredSize() {
        // Maintain square aspect ratio
        Dimension pref = super.getPreferredSize();
        int size = Math.min(pref.width, pref.height);
        return new Dimension(size, size);
    }

    @Override
    public Dimension getMinimumSize() {
        // Maintain square aspect ratio with a reasonable minimum
        int minSize = Math.max(100, nBins / 10);
        return new Dimension(minSize, minSize);
    }

    @Override
    public Dimension getMaximumSize() {
        // Maintain square aspect ratio
        Dimension max = super.getMaximumSize();
        int size = Math.min(max.width, max.height);
        return new Dimension(size, size);
    }

    @Override
    public void setBounds(int x, int y, int width, int height) {
        // Force square dimensions by using the smaller of width/height
        int size = Math.min(width, height);
        super.setBounds(x, y, size, size);
    }

    @Override
    protected void paintComponent(Graphics g) {
        super.paintComponent(g);
        Graphics2D g2D = (Graphics2D) g.create();
        try {
            if (isLoading) {
                // Show loading indicator
                drawLoadingIndicator(g2D);
            } else if (loadingError != null) {
                // Show error message
                g2D.setColor(Color.RED);
                g2D.drawString("Error: " + loadingError, 10, 20);
            } else if (cachedRecords != null) {
                // Render from cached data
                Image img = renderMapFromCache();
                if (img != null) {
                    g2D.drawImage(img, 0, 0, null);
                }
            }
        } finally {
            g2D.dispose();
        }
    }

    /**
     * Paint the ruler followed by the contact map, for image export.
     */
    @Override
    public void paintOffscreen(Graphics2D g, Rectangle rect, boolean batch) {
        int y = 0;
        if (rulerPanel != null) {
            y = rulerPanel.getHeight();
            Graphics rulerGraphics = g.create(0, 0, getWidth(), y);
            rulerPanel.paint(rulerGraphics);
            rulerGraphics.dispose();
        }
        Graphics mapGraphics = g.create(0, y, getWidth(), getHeight());
        paintComponent(mapGraphics);
        mapGraphics.dispose();
    }

    @Override
    public int getSnapshotHeight(boolean batch) {
        return getHeight() + (rulerPanel == null ? 0 : rulerPanel.getHeight());
    }

    /**
     * Draw a loading indicator while data is being fetched.
     */
    private void drawLoadingIndicator(Graphics2D g2D) {
        int width = getWidth();
        int height = getHeight();

        // Draw semi-transparent overlay if we have cached data
        if (cachedRecords != null) {
            Image img = renderMapFromCache();
            if (img != null) {
                g2D.drawImage(img, 0, 0, null);
            }
            g2D.setColor(new Color(255, 255, 255, 128));
            g2D.fillRect(0, 0, width, height);
        }

        // Draw loading text
        g2D.setColor(Color.DARK_GRAY);
        String message = "Loading...";
        FontMetrics fm = g2D.getFontMetrics();
        int textWidth = fm.stringWidth(message);
        int textHeight = fm.getHeight();
        g2D.drawString(message, (width - textWidth) / 2, (height + textHeight) / 2);
    }

    /**
     * Render the contact map from cached data.
     * This is called from paintComponent and only uses cached data.
     */
    private Image renderMapFromCache() {
        if (cachedRecords == null) {
            return null;
        }

        int width = getWidth();
        int height = getHeight();

        if (width <= 0 || height <= 0) {
            return null;
        }

        BufferedImage img = new BufferedImage(width, height, BufferedImage.TYPE_INT_ARGB);

        // Fill the entire image with the background color (lowerColor)
        Graphics2D g2d = img.createGraphics();
        g2d.setColor(backgroundColor);
        g2d.fillRect(0, 0, width, height);
        g2d.dispose();

        // Calculate scale factor for rendering
        double scaleFactor = (double) width / nBins;

        String colorScaleKey = getColorScaleCacheKey();
        ContinuousColorScale colorScale = colorScaleCache.get(colorScaleKey);

        // Create a color scale for this binSize + normalization combination if one doesn't exist.
        // Once created, it persists and is only modified by user edits through the control panel.
        if (colorScale == null) {
            // Compute initial color scale from the current data
            double upper = initializeColorScale(cachedRecords);
            colorScale = new ContinuousColorScale(0, upper, backgroundColor, color);
            colorScaleCache.put(colorScaleKey, colorScale);

            // Update text field and slider position for the new color scale
            maxField.setText(String.format("%.2f", colorScale.getMaximum()));
            updateSliderFromValue(colorScale.getMaximum());
        }


        // paint pixels directly with scaling
        for (ContactRecord record : cachedRecords) {
            int binX = record.bin1() - startBin;
            int binY = record.bin2() - startBin;

            // Scale the bin positions to pixel positions
            int x = (int) (binX * scaleFactor);
            int y = (int) (binY * scaleFactor);

            if (x >= 0 && y >= 0) {
                Color featureColor = colorScale.getColor(record.normCounts());

                // Calculate the size of each scaled bin
                int pixelSize = Math.max(1, (int) Math.ceil(scaleFactor));

                // Fill the scaled pixel area
                for (int dx = 0; dx < pixelSize && (x + dx) < width; dx++) {
                    for (int dy = 0; dy < pixelSize && (y + dy) < height; dy++) {
                        if ((x + dx) < width && (y + dy) < height) {
                            img.setRGB(x + dx, y + dy, featureColor.getRGB());
                        }
                        // Mirror for symmetry
                        if ((y + dx) < width && (x + dy) < height) {
                            img.setRGB(y + dx, x + dy, featureColor.getRGB());
                        }
                    }
                }
            }
        }

        return img;
    }

    /**
     * Open the ContactMatrixView in a simple popup JFrame. The frame is created with DISPOSE_ON_CLOSE
     * so closing it won't exit the application.
     */
    public static void showPopup(InteractionTrack track, HicFile hicFile, String normalization, ReferenceFrame frame, Color color) {

        SwingUtilities.invokeLater(() -> {
            JFrame jf = new JFrame(track.getDisplayName());
            jf.setDefaultCloseOperation(JFrame.DISPOSE_ON_CLOSE);

            // Main panel with a border layout
            JPanel mainPanel = new JPanel(new BorderLayout());

            // ContactMatrixView
            ContactMapView contactMapView = new ContactMapView(track, hicFile, normalization, frame, color);
            mainPanel.add(contactMapView, BorderLayout.CENTER);

            // Create a panel to hold both the control panel and ruler panel
            JPanel topPanel = new JPanel(new BorderLayout());

            // Control panel with color scale max adjustment
            JPanel controlPanel = contactMapView.createControlPanel();
            topPanel.add(controlPanel, BorderLayout.NORTH);

            // RulerPanel
            RulerPanel rulerPanel = new RulerPanel(contactMapView.frame);
            Dimension rulerSize = new Dimension(contactMapView.getPreferredSize().width, 50);
            rulerPanel.setPreferredSize(rulerSize);
            // The map is square, anchored at the left.  Keep the ruler at its preferred (map) width.
            JPanel rulerContainer = new JPanel(new BorderLayout());
            rulerContainer.add(rulerPanel, BorderLayout.WEST);
            topPanel.add(rulerContainer, BorderLayout.CENTER);

            mainPanel.add(topPanel, BorderLayout.NORTH);

            // Store ruler panel reference for synchronized updates
            contactMapView.rulerPanel = rulerPanel;

            // Add component listener to keep ruler panel width in sync with contact matrix view
            contactMapView.addComponentListener(new ComponentAdapter() {
                @Override
                public void componentResized(ComponentEvent e) {
                    int width = contactMapView.getWidth();
                    rulerPanel.setPreferredSize(new Dimension(width, 50));
                    rulerPanel.revalidate();
                }
            });

            // Add window listener to unsubscribe from event bus when window closes
            jf.addWindowListener(new WindowAdapter() {
                @Override
                public void windowClosing(WindowEvent e) {
                    IGVEventBus.getInstance().unsubscribe(contactMapView);
                    contactMapView.dispose();
                    track.setContactMapView(null);
                }
            });

            jf.getContentPane().add(mainPanel);
            jf.pack();

            // Keep the window within the usable area of the screen, which excludes the taskbar
            Rectangle screen = GraphicsEnvironment.getLocalGraphicsEnvironment().getMaximumWindowBounds();
            int excess = Math.max(jf.getWidth() - screen.width, jf.getHeight() - screen.height);
            if (excess > 0) {
                int size = contactMapView.getPreferredSize().width - excess;
                contactMapView.setPreferredSize(new Dimension(size, size));
                rulerPanel.setPreferredSize(new Dimension(size, 50));
                jf.pack();
            }
            jf.setLocation(screen.x + (screen.width - jf.getWidth()) / 2, screen.y + (screen.height - jf.getHeight()) / 2);
            jf.setVisible(true);
        });
    }

    /**
     * Create a control panel with input controls for adjusting visualization parameters.
     * Currently includes a max value control for the color scale with both slider and text field.
     * This panel can be extended with additional controls in the future.
     */
    private JPanel createControlPanel() {
        JPanel controlPanel = new JPanel();
        controlPanel.setLayout(new BoxLayout(controlPanel, BoxLayout.X_AXIS));
        controlPanel.setBorder(BorderFactory.createEmptyBorder(5, 5, 5, 5));

        // Label for max value
        JLabel maxLabel = new JLabel("Color Scale Max:");
        maxLabel.setAlignmentY(Component.CENTER_ALIGNMENT);
        controlPanel.add(maxLabel);

        controlPanel.add(Box.createHorizontalStrut(5));

        // Slider for max value - instance variable for this view
        // Initial range 0-100, will be updated dynamically
        this.maxSlider = new JSlider(0, 100, 50);
        this.maxSlider.setPreferredSize(new Dimension(133, 25));
        this.maxSlider.setMaximumSize(new Dimension(133, 25));
        this.maxSlider.setAlignmentY(Component.CENTER_ALIGNMENT);
        this.maxSlider.setToolTipText(String.format("Range: %.2f - %.2f", sliderMinValue, sliderMaxValue));
        this.maxSlider.addChangeListener(e -> {
            // Map slider value (0-100) to actual range (sliderMinValue to sliderMaxValue)
            double value = sliderMinValue + (sliderMaxValue - sliderMinValue) * this.maxSlider.getValue() / 100.0;
            this.maxField.setText(String.format("%.2f", value));

            // Update tooltip to show current value
            this.maxSlider.setToolTipText(String.format("Value: %.2f (Range: %.2f - %.2f)",
                    value, sliderMinValue, sliderMaxValue));

            // Throttled update of the color scale to avoid excessive updates while dragging
            applySliderValueThrottled(value);
        });
        controlPanel.add(this.maxSlider);

        controlPanel.add(Box.createHorizontalStrut(5));

        // Text field for max value - instance variable for this view
        this.maxField = new JTextField("10", 6);
        this.maxField.setMaximumSize(this.maxField.getPreferredSize());
        this.maxField.setAlignmentY(Component.CENTER_ALIGNMENT);
        this.maxField.addActionListener(e -> {
            try {
                double newMax = Double.parseDouble(this.maxField.getText().trim());
                String colorScaleKey = getColorScaleCacheKey();
                ContinuousColorScale colorScale = this.colorScaleCache.get(colorScaleKey);
                if (colorScale != null) {
                    colorScale.setPosEnd(newMax);
                    this.maxField.setText(String.format("%.2f", newMax));

                    // Update slider position based on text field value
                    updateSliderFromValue(newMax);

                    this.repaint();
                }
            } catch (NumberFormatException ex) {
                JOptionPane.showMessageDialog(controlPanel,
                        "Invalid number format. Please enter a valid number.",
                        "Input Error",
                        JOptionPane.ERROR_MESSAGE);
            }
        });
        controlPanel.add(this.maxField);

        controlPanel.add(Box.createHorizontalStrut(5));

        // Apply button
        JButton applyButton = new JButton("Apply");
        applyButton.setAlignmentY(Component.CENTER_ALIGNMENT);
        applyButton.addActionListener(e -> {
            try {
                String colorScaleKey = getColorScaleCacheKey();
                ContinuousColorScale colorScale = this.colorScaleCache.get(colorScaleKey);
                double newMax = Double.parseDouble(this.maxField.getText().trim());
                if (colorScale != null) {
                    colorScale.setPosEnd(newMax);
                    // Update the maxField value with the newMax
                    this.maxField.setText(String.format("%.2f", newMax));

                    // Update slider position based on text field value
                    updateSliderFromValue(newMax);

                    this.repaint();
                }
            } catch (NumberFormatException ex) {
                JOptionPane.showMessageDialog(controlPanel,
                        "Invalid number format. Please enter a valid number.",
                        "Input Error",
                        JOptionPane.ERROR_MESSAGE);
            }
        });
        controlPanel.add(applyButton);

        controlPanel.add(Box.createHorizontalStrut(5));

        // SVG is not offered, the map is a raster image
        JButton savePngButton = new JButton("Save Image...");
        savePngButton.setAlignmentY(Component.CENTER_ALIGNMENT);
        savePngButton.addActionListener(e -> IGV.getInstance().saveImage(this, "contact_map", "png"));
        controlPanel.add(savePngButton);

        // Add glue to push bin size label to the right
        controlPanel.add(Box.createHorizontalGlue());

        // Bin size label - right-justified
        this.binSizeLabel = new JLabel(formatBinSize(binSize));
        this.binSizeLabel.setAlignmentY(Component.CENTER_ALIGNMENT);
        controlPanel.add(this.binSizeLabel);

        return controlPanel;
    }

    /**
     * Update slider position based on a value within the current range.
     * If value exceeds sliderMaxValue, expand the range.
     */
    private void updateSliderFromValue(double value) {
        // Expand slider range if value exceeds current maximum
        if (value > sliderMaxValue) {
            sliderMaxValue = value;
        }

        if (sliderMaxValue > sliderMinValue) {
            double normalized = (value - sliderMinValue) / (sliderMaxValue - sliderMinValue);
            int sliderPos = (int) Math.round(normalized * 100);
            sliderPos = Math.max(0, Math.min(100, sliderPos)); // Clamp to 0-100
            this.maxSlider.setValue(sliderPos);

            // Update tooltip to show current value and range
            this.maxSlider.setToolTipText(String.format("Value: %.2f (Range: %.2f - %.2f)",
                    value, sliderMinValue, sliderMaxValue));
        }
    }

    /**
     * Throttled application of the slider value to the color scale.
     * Ensures updates occur at most once every 100 milliseconds.
     */
    private void applySliderValueThrottled(double value) {
        final long THROTTLE_MS = 100;
        synchronized (sliderThrottleLock) {
            long now = System.currentTimeMillis();
            long elapsed = now - lastSliderApplyTime;
            if (elapsed >= THROTTLE_MS) {
                // Apply immediately
                lastSliderApplyTime = now;
                SwingUtilities.invokeLater(() -> applySliderValue(value));
            } else {
                // Schedule the latest pending value to run after the remaining delay
                pendingSliderValue = value;
                int delay = (int) Math.max(1, (THROTTLE_MS - elapsed));
                if (sliderThrottleTimer != null && sliderThrottleTimer.isRunning()) {
                    sliderThrottleTimer.stop();
                }
                sliderThrottleTimer = new javax.swing.Timer(delay, e -> {
                    double v;
                    synchronized (sliderThrottleLock) {
                        v = pendingSliderValue;
                        pendingSliderValue = Double.NaN;
                        lastSliderApplyTime = System.currentTimeMillis();
                    }
                    applySliderValue(v);
                });
                sliderThrottleTimer.setRepeats(false);
                sliderThrottleTimer.start();
            }
        }
    }

    /**
     * Apply the slider value to the current color scale and repaint. Must be called on EDT.
     */
    private void applySliderValue(double value) {
        String colorScaleKey = getColorScaleCacheKey();
        ContinuousColorScale colorScale = this.colorScaleCache.get(colorScaleKey);
        if (colorScale != null) {
            colorScale.setPosEnd(value);
            this.repaint();
        }
    }


    /**
     * Format bin size for display (e.g., 1000 -> "1 kb", 1000000 -> "1 Mb")
     * Avoids using fractional kb values (e.g., "200 bp" instead of "0.2 kb")
     */
    private String formatBinSize(int binSize) {

        int actualBinSize = binSize;
        if (frame.getChrName().equalsIgnoreCase("all")) {
            actualBinSize *= 1000;
        }

        if (actualBinSize >= 1000000) {
            // Format Mb - remove decimal if it's a whole number
            double mb = actualBinSize / 1000000.0;
            if (mb == Math.floor(mb)) {
                return String.format("%d Mb", (int) mb);
            } else {
                return String.format("%.1f Mb", mb);
            }
        } else if (actualBinSize >= 1000) {
            // Format kb - only use kb if >= 1 kb, remove decimal if it's a whole number
            double kb = actualBinSize / 1000.0;
            if (kb == Math.floor(kb)) {
                return String.format("%d kb", (int) kb);
            } else {
                return String.format("%.1f kb", kb);
            }
        } else {
            return actualBinSize + " bp";
        }
    }

    @Override
    public void receiveEvent(IGVEvent event) {
        if (event instanceof ViewChange) {
            ViewChange vc = (ViewChange) event;
            if (vc.referenceFrame == frame) {
                // Navigation in this view (ruler panel).  Forward to IGV, this view is updated when IGV responds.
                if (vc.type == ViewChange.Type.ChromosomeChange) {
                    getIgvFrame().changeChromosome(vc.chrName, vc.recordHistory());
                } else if (frame.stateHash() != syncedState) {
                    if (frame.getScale() == syncedScale && frame.getChrName().equals(getIgvFrame().getChrName())) {
                        // Position change only, keep the extent of the IGV view
                        getIgvFrame().centerOnLocation(frame.getCenter());
                    } else {
                        getIgvFrame().jumpTo(frame.getChrName(), (int) frame.getOrigin(), (int) frame.getEnd());
                    }
                }
            } else if (vc.panning) {
                if (vc.referenceFrame == igvFrame) {
                    // Shift the cached map, data is fetched when panning stops
                    startBin = (int) (igvFrame.getOrigin() / binSize);
                    frame.origin = startBin * binSize;
                    if (rulerPanel != null) {
                        rulerPanel.repaint();
                    }
                    repaint();
                }
            } else {
                igvFrame = vc.referenceFrame;
                setReferenceFrame(vc.referenceFrame);
            }
        }
    }

    /**
     * Compute a percentile of the "counts" value in contactRecords,
     * filtering records where Math.abs(bin2 - bin1) < 5.
     * Also updates the slider range based on the min/max of filtered counts.
     * Does NOT update the slider position - caller should do that after updating the color scale.
     *
     * @return the percentile value, or -1 if contactRecords is empty
     */
    private double initializeColorScale(List<ContactRecord> contactRecords) {
        if (contactRecords == null || contactRecords.isEmpty()) {
            return 10; // no records
        }

        List<Float> counts = contactRecords.stream()
                .map(ContactRecord::normCounts)
                .sorted()
                .collect(Collectors.toList());

        double percentile;
        if (frame.getChrName().equalsIgnoreCase("all")) {
            percentile = 0.98;
        } else if (binSize < 1000) {
            percentile = 0.0;
        } else if (binSize <= 10000) {
            percentile = 0.9;
        } else {
            percentile = 0.8;
        }

        int index = (int) Math.ceil(percentile * (counts.size() - 1));
        float midCount = counts.get(index);
        float minCount = counts.get(0);
        float maxCount = 4 * midCount;

        this.sliderMinValue = minCount;
        this.sliderMaxValue = maxCount;

        return midCount;
    }

    public void setNormalization(String type) {
        if (this.normalization != null && this.normalization.equals(type)) {
            return; // No change
        }

        this.normalization = type;

        // Clear cached data since normalization affects the contact record values
        this.cachedRecords = null;
        this.dataCacheKey = null;

        // No need to clear colorScaleCache since it uses compound keys (normalization_binSize)
        // Each normalization + binSize combination maintains its own color scale

        // Trigger async data fetch with new normalization
        fetchDataAsync();
    }
}
