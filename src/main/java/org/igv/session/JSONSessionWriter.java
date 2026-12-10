package org.igv.session;

import org.igv.feature.RegionOfInterest;
import org.igv.feature.genome.Genome;
import org.igv.feature.genome.GenomeManager;
import org.igv.feature.genome.load.GenomeConfig;
import org.igv.lists.GeneList;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.prefs.Constants;
import org.igv.prefs.PreferencesManager;
import org.igv.track.AttributeManager;
import org.igv.track.Track;
import org.igv.ui.IGV;
import org.igv.ui.genome.GenomeListItem;
import org.igv.ui.genome.GenomeListManager;
import org.igv.ui.panel.FrameManager;
import org.igv.ui.panel.ReferenceFrame;
import org.igv.ui.panel.MainPanel;
import org.igv.util.*;
import org.json.JSONArray;
import org.json.JSONObject;
import org.w3c.dom.DOMException;
import org.w3c.dom.Document;
import org.w3c.dom.Element;

import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import java.io.*;
import java.util.*;
import java.util.stream.Collectors;

/**
 * @author jrobinso
 */
public class JSONSessionWriter {

    static Logger log = LogManager.getLogger(JSONSessionWriter.class);

    private IGV igv;
    private Session session;
    private static int CURRENT_VERSION = 8;
    private File outputFile;
    private Document document;

    public JSONSessionWriter(IGV igv) {
        this.igv = igv;
    }

    /**
     * Save the session as a JSON file
     *
     * @param session
     * @param outputFile
     * @throws IOException
     */
    public void saveSession(Session session, File outputFile) throws IOException {

        if (session == null) {
            RuntimeException e = new RuntimeException("No session found to save!");
            log.error("Session Management Error", e);
        }

        this.session = session;
        this.outputFile = outputFile;

        if (outputFile == null) {
            log.error("Session Management Error: NULL outputFile");
        }

        String json = createJsonFromSession(session);

        Writer fileWriter = null;
        try {
            fileWriter = new BufferedWriter(new OutputStreamWriter(
                    new FileOutputStream(outputFile), "UTF8"));
            fileWriter.write(json);
        } finally {
            if (fileWriter != null) {
                fileWriter.close();
            }
        }
    }

    public String createJsonFromSession(Session session) throws RuntimeException {

        this.session = session;

        JSONObject sessionObject = new JSONObject();

        // Relative paths and urls in a session written by IGV desktop are relative to the session file.  Desktop
        // always reads them that way, the flag is for igv.js which otherwise takes them as relative to the web page.
        sessionObject.put("urlsRelativeToSession", true);

        // Tracks are restored by their "order", which must be distinct to reproduce the display order.  Ties
        // arise, for example, between the tracks of an XML session and the genome annotations.  With the 2.X
        // panel layout the position is recorded by panel, see below.
        if (!IGV.getInstance().getMainPanel().isLegacyLayout()) {
            MainPanel.makeOrderAscending(IGV.getInstance().getAllTracks());
        }

        // The genome is saved as an expanded genome definition.  Its "tracks" are the genome's annotation tracks
        // that are loaded, saved as they are displayed, and its hidden tracks.  Genome annotation tracks are not
        // repeated in the session "tracks" property.
        Map<Track, JSONObject> genomeAnnotations = new HashMap<>();
        Genome currentGenome = GenomeManager.getInstance().getCurrentGenome();
        GenomeConfig genomeConfig = currentGenome.getConfig();
        GenomeListItem genomeItem = GenomeListManager.getInstance().getGenomeTableRecord(currentGenome.getId());
        if (genomeItem != null && (currentGenome.getGeneTrack() != null ||
                genomeConfig.getCytobands() != null || genomeConfig.getSequence() != null)) {
            // Legacy ".genome" and genbank files carry annotations, cytobands, or sequence within the file itself,
            // which a genome definition cannot express.  These are restored from the file path.
            String genomePath = genomeItem.getPath();
            sessionObject.put("genome", (new File(genomePath)).exists() ? relativePath(genomePath) : genomePath);
        } else {
            JSONObject genomeJson = currentGenome.getConfig().toJSON();
            JSONArray genomeTracks = genomeJson.optJSONArray("tracks");
            genomeJson.remove("tracks");
            JSONArray referenceTracks = new JSONArray();
            if (genomeTracks != null) {
                for (int i = 0; i < genomeTracks.length(); i++) {
                    if (genomeTracks.getJSONObject(i).optBoolean("hidden")) {
                        referenceTracks.put(genomeTracks.getJSONObject(i));
                    }
                }
            }
            for (Track track : IGV.getInstance().getAllTracks()) {
                if (track.isGenomeAnnotation()) {
                    // The track's entry in the genome definition, updated with its current state.  The definition
                    // has the location of a local file as its "url".  State that a track writes only when it is
                    // not the default is removed from the entry first, or a value since returned to the default
                    // would be left as it was.
                    JSONObject trackJson = track.getResourceLocator().getTrackConfig().toJSON();
                    for (String key : new String[]{"displayMode", "color", "altColor", "visibilityWindow", "visible",
                            "height", "autoscale", "autoscaleGroup", "min", "max"}) {
                        trackJson.remove(key);
                    }
                    track.marshalJSON(trackJson);
                    trackJson.remove("path");
                    trackJson.remove("indexPath");
                    referenceTracks.put(trackJson);
                    genomeAnnotations.put(track, trackJson);
                }
            }
            relativizeURLs(genomeJson);
            for (int i = 0; i < referenceTracks.length(); i++) {
                relativizeURLs(referenceTracks.getJSONObject(i));
            }
            if (referenceTracks.length() > 0) {
                genomeJson.put("tracks", referenceTracks);
            }
            sessionObject.put("reference", genomeJson);
        }

        String locus = session.getCurrentLocus();
        if (locus != null && !FrameManager.isGeneListMode()) {
            sessionObject.put(SessionAttribute.LOCUS, locus);
        }

        int nextAutoscaleGroup = session.getNextAutoscaleGroup();
        if (nextAutoscaleGroup > 1) {
            sessionObject.put(SessionAttribute.NEXT_AUTOSCALE_GROUP, nextAutoscaleGroup);
        }

        Set<ResourceLocator> sampleInfoLocators = AttributeManager.getInstance().getLoadedResources();
        if(sampleInfoLocators != null && !sampleInfoLocators.isEmpty()) {
            JSONArray sampleInfoArray = new JSONArray();
            for(ResourceLocator locator : sampleInfoLocators) {
                JSONObject sampleInfoJson = new JSONObject();
                sampleInfoJson.put("name", locator.getName());
                sampleInfoJson.put("url", relativePath(locator.getPath()));
                sampleInfoJson.put("format", "sampleInfo");
                sampleInfoArray.put(sampleInfoJson);
            }
            sessionObject.put("sampleinfo", sampleInfoArray);
        }

        Collection<RegionOfInterest> regions = session.getAllRegionsOfInterest();
        if ((regions != null) && !regions.isEmpty()) {
            JSONArray roiArray = new JSONArray();
            JSONObject roiObject = new JSONObject();
            JSONArray featuresArray = new JSONArray();

            for (RegionOfInterest region : regions) {
                JSONObject featureJson = new JSONObject();
                featureJson.put("chr", region.getChr());
                featureJson.put("start", region.getStart());
                featureJson.put("end", region.getEnd());
                if (region.getDescription() != null) {
                    featureJson.put("description", region.getDescription());
                }
                featuresArray.put(featureJson);
            }

            roiObject.put("features", featuresArray);
            roiArray.put(roiObject);
            sessionObject.put("roi", roiArray);
        }

        JSONArray tracks = new JSONArray();
        MainPanel mainPanel = IGV.getInstance().getMainPanel();
        if (mainPanel.isLegacyLayout()) {
            // 2.X panel layout, group the tracks in "panel" containers.  These are flattened when the session is
            // read without that layout.  A genome annotation track is saved with the reference, its "order" there
            // is its position in the display, counting all tracks.  See JSONSessionReader.flattenPanels.
            int order = 0;
            for (String panelName : mainPanel.getPanelNames()) {
                JSONArray panelTracks = new JSONArray();
                for (Track track : mainPanel.getPanelTracks(panelName)) {
                    JSONObject referenceTrackJson = genomeAnnotations.get(track);
                    order++;
                    if (referenceTrackJson != null) {
                        // A genome annotation track, saved with the reference.  Record its panel and position.
                        referenceTrackJson.put("panel", panelName);
                        referenceTrackJson.put("order", order);
                        continue;
                    }
                    JSONObject trackJson = new JSONObject();
                    track.marshalJSON(trackJson);
                    relativizePaths(trackJson);
                    panelTracks.put(trackJson);
                }
                JSONObject panelJson = new JSONObject();
                panelJson.put("type", "panel");
                panelJson.put("name", panelName);
                panelJson.put("height", mainPanel.getPanelHeight(panelName));
                panelJson.put("tracks", panelTracks);
                tracks.put(panelJson);
            }
        } else {
            for (Track track : IGV.getInstance().getAllTracks()) {

                if (genomeAnnotations.containsKey(track)) {
                    continue;
                }
                JSONObject trackJson = new JSONObject();
                track.marshalJSON(trackJson);
                relativizePaths(trackJson);
                tracks.put(trackJson);
            }
        }
        sessionObject.put("tracks", tracks);

        // Gene list (multi-locus view)
        if (FrameManager.isGeneListMode()) {
            GeneList geneList = session.getCurrentGeneList();
            if (geneList != null) {
                JSONObject geneListJson = new JSONObject();
                geneListJson.put("name", geneList.getName());

                JSONArray lociArray = new JSONArray();
                for (String l : geneList.getLoci()) {
                    lociArray.put(l);
                }
                geneListJson.put("loci", lociArray);

                // Store the current frame extents, which may differ from the original gene list loci
                // (e.g. due to zooming or panning)
                JSONArray framesArray = new JSONArray();
                for (ReferenceFrame frame : FrameManager.getFrames()) {
                    JSONObject frameJson = new JSONObject();
                    frameJson.put("name", frame.getName());
                    frameJson.put("chr", frame.getChrName());
                    frameJson.put("start", frame.getOrigin());
                    frameJson.put("end", frame.getEnd());
                    framesArray.put(frameJson);
                }
                geneListJson.put("frames", framesArray);

                sessionObject.put("geneList", geneListJson);
            }
        }

        // Hidden attributes
        Set<String> hiddenAttributes = session.getHiddenAttributes();
        if (hiddenAttributes != null && !hiddenAttributes.isEmpty()) {
            JSONArray hiddenArray = new JSONArray();
            for (String attr : hiddenAttributes) {
                hiddenArray.put(attr);
            }
            sessionObject.put("hiddenAttributes", hiddenArray);
        }

        return sessionObject.toString(2);

    }




    /**
     * Convert the local file paths of a track json object, and of the member tracks of a merged track, to paths
     * relative to the session file.
     */
    private void relativizePaths(JSONObject trackJson) {
        if (!isUseRelative(outputFile)) {
            return;
        }
        for (String key : new String[]{"path", "indexPath", "linkURL"}) {
            String path = trackJson.optString(key, null);
            if (path != null) {
                trackJson.put(key, relativePath(path));
            }
        }
        JSONArray memberTracks = trackJson.optJSONArray("tracks");
        if (memberTracks != null) {
            for (int i = 0; i < memberTracks.length(); i++) {
                relativizePaths(memberTracks.getJSONObject(i));
            }
        }
    }

    /**
     * Convert the local file paths in the "url" and "...URL" properties of the reference, or of one of its tracks,
     * to paths relative to the session file.
     */
    private void relativizeURLs(JSONObject json) {
        for (String key : new ArrayList<>(json.keySet())) {
            if ((key.equals("url") || key.endsWith("URL")) && json.get(key) instanceof String) {
                json.put(key, relativePath(json.getString(key)));
            }
        }
    }

    /**
     * Return the path relative to the session file if the "use relative paths" preference is set and the path is
     * an absolute local file path.  Otherwise the path is returned unchanged.
     */
    private String relativePath(String path) {
        if (isUseRelative(outputFile) && path != null && (new File(path)).isAbsolute()) {
            String relativePath = FileUtils.getPlatformIndependentPath(
                    FileUtils.getRelativePath(outputFile.getAbsolutePath(), path));
            // Keep the absolute path if the relative one does not lead back to the same file, for example when
            // the session directory is a symbolic link or the file is on another Windows share.
            try {
                String resolved = FileUtils.getAbsolutePath(relativePath, outputFile.getAbsolutePath());
                if ((new File(resolved)).getCanonicalPath().equals((new File(path)).getCanonicalPath())) {
                    return relativePath;
                }
            } catch (IOException e) {
                log.warn("Error computing relative path for " + path, e);
            }
        }
        return path;
    }

    private boolean isUseRelative(File outputFile) {
        return outputFile != null &&
                PreferencesManager.getPreferences().getAsBoolean(Constants.SESSION_RELATIVE_PATH);
    }

}

