package org.igv.track;


import htsjdk.tribble.Feature;
import htsjdk.tribble.NamedFeature;
import org.igv.Globals;
import org.igv.prefs.Constants;
import org.igv.prefs.PreferencesManager;
import org.igv.renderer.ContinuousColorScale;
import org.igv.renderer.DataRange;
import org.igv.renderer.Renderer;
import org.igv.sample.SampleGroup;
import org.igv.ui.panel.MouseableRegion;
import org.igv.ui.panel.ReferenceFrame;
import org.igv.ui.panel.TrackPanelScrollPane;
import org.igv.util.ResourceLocator;
import org.json.JSONObject;
import org.w3c.dom.Element;

import java.awt.*;
import java.awt.event.MouseEvent;
import java.util.Collection;
import java.util.Collections;
import java.util.List;

/**
 * @author jrobinso
 */
public interface Track {


    /**
     * CUSTOM is an expanded mode with a user specified row height, entered by setting the row height explicitly.
     */
    enum DisplayMode {
        COLLAPSED, SQUISHED, EXPANDED, FULL, CUSTOM
    }

    /**
     * Return the igv.js compatible track type.  This is used for session export.
     *
     * @return
     */
    default TrackType getType() {
        return TrackType.annotation;
    }

    /**
     * Return an integer that defines the order of the track relative to other tracks.  Tracks are sorted by this value
     * in ascending order.  The default is 0, so tracks with a positive order will be below tracks with a negative order.
     * Note: Data type long is used to be compatible with igv.js, which uses MAX_SAFE_INTEGER, decidely not
     * safe for Java int.
     *
     * @return
     */
    default long getOrder() {
        return 0;
    }

    /**
     * Return true if the track has been given an order.  An order of 0 is the default, but is also a valid
     * position when read from a session.
     */
    default boolean hasOrder() {
        return getOrder() != 0;
    }

    /**
     * Set the order of the track relative to other tracks.
     *
     * @param order the order value
     */
    default void setOrder(long order) {
        // default implementation does nothing
    }

    /**
     * Return true if the track is one of the genome's annotation tracks, that is a track defined by the genome and
     * loaded with it.  A session saves these with the genome, in the "tracks" of its "reference".
     */
    default boolean isGenomeAnnotation() {
        return false;
    }

    default void setGenomeAnnotation(boolean genomeAnnotation) {
        // default implementation does nothing
    }

    void setViewport(TrackPanelScrollPane trackPanel);

    TrackPanelScrollPane getViewport();

    /**
     * Return an identifier for the track.   The identifier should be unique in the context of a session.  For
     * files that produce a single track (e.g. wig) the absolute path name for the underlying file can be
     * used.
     *
     * @return
     */
    String getId();

    default String getHeading() {
        return null;
    }

    /**
     * Supports the whole genome view.  Default to true, but some tracks and data sources do not provide
     * whole genome features or scores.
     *
     * @return
     */
    default boolean supportsWholeGenome() {
        return true;
    }

    /**
     * Return true if the track is ready to paint (has all required data loaded).
     *
     * @param frame
     * @return
     */
    default boolean isReadyToPaint(ReferenceFrame frame) {
        return true;
    }

    /**
     * Load required resources to paint the reference frame.
     *
     * @param frame
     */
    default void load(ReferenceFrame frame) {
        // do nothing
    }

    /**
     * Return true if a track can be filtered by sample annotation.
     *
     * @return
     */
    default boolean isFilterable() {
        return true;
    }


    /**
     * Render the portion of the track overlapping visitbleRect.  In many cases visibleRect cover the entire track,
     * but in the case of scrolling it may not.
     *
     * @param context the render context
     */
    void render(RenderContext context);

    /**
     * Render the name of the track.
     *
     * @param graphics
     * @param trackRectangle
     * @param visibleRect
     */
    void renderName(Graphics2D graphics, Rectangle trackRectangle, Rectangle visibleRect);

    void renderAttributes(Graphics2D graphics, Rectangle trackRectangle,
                          List<String> names, List<MouseableRegion> mouseRegions);

    void setName(String name);

    String getName();

    String getDisplayName();

    default String getTooltipText(int y) {
        return getName();
    }

    ResourceLocator getResourceLocator();

    /**
     * Return ALL ResourceLocators associated with this track.
     * For most tracks, this will just be a collection of size 1
     *
     * @return
     */
    Collection<ResourceLocator> getResourceLocators();

    void setAttributeValue(String key, String value);

    void removeAttribute(String key);

    String getAttributeValue(String attributeKey);

    // Interface needed for tracks that contain multiple sub-tracks (samples).
    default String getAttribute(String name, String key) {
        return getAttributeValue(key);
    }

    void setVisible(boolean isVisible);

    boolean isVisible();

    default boolean isNumeric() {
        return false;
    }

    void setDataType(DataType type);

    DataType getDataType();

    void setY(int top);

    int getY();

    void setColorScale(ContinuousColorScale colorScale);

    ContinuousColorScale getColorScale();

    /**
     * Set the viewport height of the track.   This is the visible height of the track, not necessarily the content height.
     *
     * @param height
     */
    void setHeight(int height);

    /**
     * Set a height chosen by the user through the "Set Track Height..." menu items or the batch setTrackHeight
     * command.  A track with an explicit height keeps it when its display mode changes.  Dragging the divider
     * does not count as setting an explicit height.
     */
    void setExplicitHeight(int height);

    /**
     * Maximum height a track with rows grows to when expanded, if its height was not set explicitly.  0 (the
     * default) means expanding does not grow the track.
     */
    default int getMaxExpandedHeight() {
        return 0;
    }

    /**
     * Fit the height of a displayed track with rows to its content after a display mode change, unless the user
     * has set the height explicitly.  Expanding grows the track to the content height, up to
     * {@link #getMaxExpandedHeight()} or the height a previous squish or collapse shrank from, and never shrinks
     * it.  Squishing or collapsing shrinks the track to the content height, and never grows it.  Called after
     * {@link #setDisplayMode(DisplayMode)}, which must repack the content first.
     */
    void adjustHeightForDisplayMode();

    /**
     * Return the visible (viewport) height of the tracks.  For some tracks this can differ from the content height,
     * in which case scrollbars will be shown.
     *
     * @return
     */
    int getHeight();

    /**
     * Return the minimum height for this track. Tracks should not be resized below this value.
     *
     * @return the minimum height in pixels
     */
    default int getMinimumHeight() {
        return Math.max(1, PreferencesManager.getPreferences().getAsInt(Constants.TRACK_HEIGHT_KEY));
    }

    /**
     * Return the content height of the track.  For tracks with variable numbers of rows this is calculated.
     *
     * @return
     */
    default int getContentHeight() {
        return 25;
    }

    /**
     * Return the height of a single row within a track. Applicable to tracks with multiple rows, including
     * alignment tracks, variant tracks, and feature tracks in "expand" mode.
     *
     * @return
     */
    int getRowHeight();

    void setRowHeight(int rowHeight);

    /**
     * Set a user specified row height.  Tracks with rows in the SQUISHED or EXPANDED mode switch to CUSTOM, so
     * that SQUISHED and EXPANDED always mean their default row heights.  COLLAPSED and FULL are kept.
     */
    default void setCustomRowHeight(int rowHeight) {
        if (hasRows() && (getDisplayMode() == DisplayMode.SQUISHED || getDisplayMode() == DisplayMode.EXPANDED)) {
            setDisplayMode(DisplayMode.CUSTOM);
        }
        setRowHeight(rowHeight);
    }

    /**
     * Return true if this track is composed of rows (feature, alignment, variant, and segmented data tracks).
     * Tracks with rows respond to the SQUISHED and EXPANDED display modes by resetting their row height to the
     * corresponding default.
     */
    default boolean hasRows() {
        return false;
    }

    /**
     * Row height applied when a track with rows is set to the SQUISHED display mode.
     */
    default int getDefaultSquishedRowHeight() {
        return 1;
    }

    /**
     * Row height applied when a track with rows is set to the EXPANDED display mode.
     */
    default int getDefaultExpandedRowHeight() {
        return PreferencesManager.getPreferences().getAsInt(Constants.TRACK_HEIGHT_KEY);
    }

    /**
     * Shrink the track to its minimum useful height. Default implementation sets row height to 1 and the
     * track height to its minimum height. Subclasses may override to use a different minimum row height,
     * or to size based on content. Only shrinks; never grows the current track height.
     */
    default void minimizeHeight() {
        setCustomRowHeight(1);
        setHeight(Math.min(getHeight(), getMinimumHeight()));
    }

    /**
     * Return the number of data rows currently displayed. Used to compute the row height
     * needed to fit all content into the viewport without scrolling.
     */
    default int getNumRows() {
        return 1;
    }

    /** Height in pixels reserved at the top of the track (not available for row content). */
    default int getReservedHeight() {
        return 0;
    }

    /**
     * Manually specify the data range.
     * {@code autoScale} must be turned off elsewhere, if applicable
     *
     * @param axisDefinition
     */
    void setDataRange(DataRange axisDefinition);

    DataRange getDataRange();

    Color getColor();

    default Color getDefaultColor() {
        return Globals.isDarkMode() ? Globals.DARK_MODE_BLUE : Color.blue.brighter();
    }

    void setColor(Color color);

    Color getAltColor();

    void setAltColor(Color color);

    void setWindowFunction(WindowFunction type);

    WindowFunction getWindowFunction();

    void setRendererClass(Class rc);

    Renderer getRenderer();

    boolean isShowDataRange();

    String getValueStringAt(String chr, double position, int mouseX, int mouseY, ReferenceFrame frame);

    default float getRegionScore(String chr, int start, int end, int zoom, RegionScoreType type, String frameName) {
        return 0;
    }

    void setFontSize(int h);

    int getFontSize();

    boolean handleDataClick(TrackClickEvent e);

    void handleNameClick(MouseEvent e);

    Collection<WindowFunction> getAvailableWindowFunctions();

    void setProperties(TrackProperties trackProperties);

    Feature getFeatureAtMousePosition(TrackClickEvent e);

    void setSampleId(String sampleId);

    float logScaleData(float dataY);

    boolean isRegionScoreType(RegionScoreType type);

    int getVisibilityWindow();

    void setVisibilityWindow(int i);

    boolean isItemRGB();

    boolean isUseScore();

    DisplayMode getDisplayMode();

    void setDisplayMode(DisplayMode mode);

    /**
     * Return a list of menu items for the track's popup menu.  Separators can be
     * included with {@code new JPopupMenu.Separator()}.
     *
     * @param te
     * @return list of menu items, or null if no custom menu items
     */
    default List<Component> getPopupMenuItems(final TrackClickEvent te) {
        return null;
    }

    boolean isDrawYLine();

    float getYLine();

    void unload();

    boolean getAutoScale();

    void setAutoScale(boolean autoScale);

    default boolean isShowFeatureNames() {
        return true;
    }

    default void setShowFeatureNames(boolean b) {
    }

    /**
     * Return the java property or attribute for the feature display name.  Default is "null", in which case the
     * feature "name" property will be used.
     *
     * @return
     */
    default String getLabelField() {
        return null;
    }

    default void setTrackLine(String trackLine) {
    }

    /**
     * Return true if the track can be searched for a feature by name.
     *
     * @return
     */
    default boolean isSearchable() {
        return false;
    }

    default List<NamedFeature> search(String token) {
        return null;
    }


    String getSample();

    void repaint();

    /**
     * Return the number of samples in this track.  For most tracks this will be 1.
     *
     * @return
     */
    default int sampleCount() {
        return 1;
    }

    default List<SampleGroup> getSampleGroups() {
        return Collections.EMPTY_LIST;
    }

    default int getSampleHeight() {
        return getHeight();
    }

    default int getSampleOffset() {
        return 0;
    }

    default void sortSamplesByValue(String chr, int start, int end, RegionScoreType type) {
        // no op, override in subclass if needed
    }

    void setFeatureInfoURL(String featureInfoURL);

    /**
     * Restore object state from an XML element
     */

    default void unmarshalXML(Element element, Integer version) {
    }

    default void marshalJSON(JSONObject trackJson) {

    }

    default void unmarshalJSON(JSONObject jsonObject) {
    }


}
