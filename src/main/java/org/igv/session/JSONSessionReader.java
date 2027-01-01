package org.igv.session;

import org.apache.commons.io.IOUtils;
import org.igv.data.CombinedDataSource;
import org.igv.feature.Locus;
import org.igv.feature.RegionOfInterest;
import org.igv.feature.genome.Genome;
import org.igv.feature.genome.GenomeManager;
import org.igv.feature.genome.load.GenomeConfig;
import org.igv.lists.GeneList;
import org.igv.lists.GeneListManager;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.track.*;
import org.igv.ui.IGV;
import org.igv.ui.panel.FrameManager;
import org.igv.ui.panel.ReferenceFrame;
import org.igv.ui.util.MessageUtils;
import org.igv.util.FileUtils;
import org.igv.util.FilterElement;
import org.igv.util.ParsingUtils;
import org.igv.util.ResourceLocator;
import org.igv.util.URLUtils;
import org.igv.sample.SampleFilter;
import org.json.JSONArray;
import org.json.JSONObject;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.concurrent.CompletableFuture;
import java.util.concurrent.CompletionException;

public class JSONSessionReader implements SessionReader {

    private static Logger log = LogManager.getLogger(JSONSessionReader.class);

    private final IGV igv;

    /**
     * A local file path or url to the session file being loaded.  This is used to resolve relative paths in the
     * session file.
     */
    private String sessionPath;

    public JSONSessionReader(IGV igv) {
        this.igv = igv;
    }

    @Override
    public void loadSession(InputStream inputStream, Session session, String sessionPath) throws IOException {

        this.sessionPath = sessionPath;

        String jsonString = IOUtils.toString(inputStream, StandardCharsets.UTF_8);
        JSONObject jsonObject = new JSONObject(jsonString);

        // Check for errors before the current session is cleared
        if (jsonObject.has("tracks")) {
            checkAlignmentTracks(jsonObject.getJSONArray("tracks"), new HashMap<>());
        }

        if (jsonObject.has("genome")) {

            // Genome referenced by ID.  The genome's default annotation tracks are loaded, and merged below with
            // any session tracks that reference the same url.
            String genomeId = jsonObject.getString("genome");
            Genome currentGenome = GenomeManager.getInstance().getCurrentGenome();
            // A genome file path might be relative to the session file.  For a session loaded from a URL the file
            // cannot be checked cheaply, so anything that is not a known genome ID is taken to be a relative path.
            String genomePath = resolvePath(genomeId);
            if (FileUtils.isRemote(genomePath)) {
                if (!FileUtils.isRemote(genomeId) && !(new File(genomeId)).isFile() &&
                        (currentGenome == null || !genomeId.equals(currentGenome.getId())) &&
                        GenomeManager.getInstance().getGenomeTableRecord(genomeId) == null) {
                    genomeId = genomePath;
                }
            } else if ((new File(genomePath)).isFile()) {
                genomeId = genomePath;
            }
            if (currentGenome == null || !genomeId.equals(currentGenome.getId())) {
                if (!GenomeManager.getInstance().loadGenomeById(genomeId, false, false)) {
                    // Loading the session tracks against the previous genome would silently plot them on the wrong
                    // assembly.  loadGenomeById has already reported the reason.
                    throw new RuntimeException("Unable to load genome: " + genomeId);
                }
            } else if (IGV.hasInstance()) {
                // The genome is already loaded.  Reset the session and restore the genome's tracks, which loadGenome
                // would otherwise have done.
                IGV.getInstance().resetSession(null);
                GenomeManager.getInstance().restoreGenomeTracks(currentGenome);
            }

        } else if (jsonObject.has("reference")) {
            JSONObject genomeJson = jsonObject.getJSONObject("reference");
            // Paths in the reference, and in its tracks, might be relative to the session file
            resolvePaths(genomeJson);
            JSONArray genomeJsonTracks = genomeJson.optJSONArray("tracks");
            if (genomeJsonTracks != null) {
                for (int i = 0; i < genomeJsonTracks.length(); i++) {
                    resolvePaths(genomeJsonTracks.getJSONObject(i));
                }
            }
            GenomeConfig genomeConfig = GenomeConfig.getGenomeConfig(genomeJson);
            Genome newGenome = new Genome(genomeConfig);
            if (IGV.hasInstance()) {
                IGV.getInstance().resetSession(null);
            }
            GenomeManager.getInstance().setCurrentGenome(newGenome);

        } else {
            throw new RuntimeException("Session file is missing required 'genome' or 'reference' property");
        }

        // Cache genome tracks if provided.  Genome tracks will always include sequence, but may also include
        // annotation tracks.  We remove them here and re-add after loading all other tracks to maintain the specified
        // track order.
        Map<String, Track> genomeTrackMap = new HashMap<>();
        List<Track> genomeTracks = igv.getAllTracks();
        for (Track track : genomeTracks) {
            genomeTrackMap.put(getId(track), track);
        }

        // Load errors, reported to the user after all loads complete
        List<String> errors = Collections.synchronizedList(new ArrayList<>());

        // The genome's annotation tracks are saved in the "tracks" of the reference, as they were displayed.  With
        // the optional 2.X panel layout each has the name of its panel, and its position in the "order" property.
        Map<Track, String> genomeTrackPanels = new HashMap<>();
        Set<Long> genomeTrackOrders = new HashSet<>();
        JSONArray referenceTracks = jsonObject.has("reference") ? jsonObject.getJSONObject("reference").optJSONArray("tracks") : null;
        if (referenceTracks != null) {
            for (int i = 0; i < referenceTracks.length(); i++) {
                JSONObject trackJson = referenceTracks.getJSONObject(i);
                String panelName = trackJson.optString("panel", null);
                if (panelName != null) {
                    genomeTrackOrders.add(trackJson.optLong("order"));
                }
                Track track = genomeTrackMap.get(trackJson.optString("url", null));
                if (track != null) {
                    genomeTrackPanels.put(track, panelName);
                    try {
                        track.unmarshalJSON(trackJson);
                    } catch (Exception e) {
                        log.error("Error restoring genome annotation track " + trackJson.optString("url", null), e);
                        errors.add(errorMessage(trackJson.optString("url", null), e));
                    }
                }
            }
        }
        igv.clearTrackPanels();

        if (jsonObject.has(SessionAttribute.NEXT_AUTOSCALE_GROUP)) {
            session.setNextAutoscaleGroup(jsonObject.getInt(SessionAttribute.NEXT_AUTOSCALE_GROUP));
        }

        if (jsonObject.has("locus")) {
            Object locusValue = jsonObject.get("locus");
            String locusString = null;
            if (locusValue instanceof JSONArray) {
                // Array of locus values
                JSONArray locusArray = (JSONArray) locusValue;
                List<String> loci = new ArrayList<>();
                for (int i = 0; i < locusArray.length(); i++) {
                    loci.add(locusArray.getString(i));
                }
                locusString = String.join(" ", loci);
            } else {
                // Single locus string (may be space-delimited string of multiple loci)
                locusString = locusValue.toString();
            }
            session.setLocus(locusString);
            igv.goToLocus(locusString);
        }

        // Sample information -- load this first
        if (jsonObject.has("sampleinfo")) {
            JSONArray sampleInfoArray = jsonObject.getJSONArray("sampleinfo");
            for (int i = 0; i < sampleInfoArray.length(); i++) {
                JSONObject sampleInfoJson = sampleInfoArray.getJSONObject(i);
                if (sampleInfoJson.has("url")) {
                    String url = resolvePath(sampleInfoJson.getString("url"));
                    ResourceLocator locator = new ResourceLocator(url);
                    try {
                        AttributeManager.getInstance().loadSampleInfo(locator);
                    } catch (Exception e) {
                        log.error("Error loading sample info: " + url, e);
                        errors.add(errorMessage(url, e));
                    }
                }
            }
        }

        Map<String, Integer> panelHeights = new LinkedHashMap<>();
        if (jsonObject.has("tracks")) {

            // Expand "panel" entries, which group tracks for the optional 2.X panel layout
            Map<JSONObject, String> panelNames = new IdentityHashMap<>();
            JSONArray tracksArray = flattenPanels(jsonObject.getJSONArray("tracks"), panelNames, panelHeights, genomeTrackOrders);

            // Collect all individual track load futures (both top-level and merged children)
            List<CompletableFuture<List<Track>>> allTrackFutures = new ArrayList<>();

            // Map URL to future index to avoid loading the same URL multiple times
            Map<String, Integer> urlToFutureIndex = new HashMap<>();

            // Track descriptors maintain the order and structure of top-level tracks
            List<TrackDescriptor> topLevelDescriptors = new ArrayList<>();

            for (int i = 0; i < tracksArray.length(); i++) {

                JSONObject trackJson = tracksArray.getJSONObject(i);
                String type = trackJson.optString("type", null);
                String id = getId(trackJson);
                if (trackJson.has("url") || trackJson.has("path")) {
                    id = resolvePath(id);
                }
                if (id != null && genomeTrackMap.containsKey(id)) {

                    // This track is already loaded as a genome track - create descriptor for correct positioning
                    Track existingTrack = genomeTrackMap.remove(id);
                    topLevelDescriptors.add(new TrackDescriptor(trackJson, existingTrack, i));
                    continue;
                }

                if ("merged".equals(type)) {
                    // Merged track - collect child track futures
                    List<Integer> childFutureIndices = new ArrayList<>();
                    List<JSONObject> childJsons = new ArrayList<>();

                    JSONArray childTracksArray = trackJson.getJSONArray("tracks");
                    for (int j = 0; j < childTracksArray.length(); j++) {
                        JSONObject childTrackJson = childTracksArray.getJSONObject(j);
                        if (childTrackJson.has("url") || childTrackJson.has("path")) {
                            String url = resolvePath(childTrackJson.has("url") ? childTrackJson.getString("url") : childTrackJson.getString("path"));

                            int futureIndex;
                            if (urlToFutureIndex.containsKey(url)) {
                                futureIndex = urlToFutureIndex.get(url);
                            } else {
                                ResourceLocator locator = createLocator(url, childTrackJson);
                                futureIndex = allTrackFutures.size();
                                urlToFutureIndex.put(url, futureIndex);
                                allTrackFutures.add(CompletableFuture.supplyAsync(() -> igv.load(locator))
                                        .exceptionally(e -> {
                                            log.error("Error loading child track: " + url, e);
                                            errors.add(errorMessage(url, e));
                                            return Collections.emptyList();
                                        }));
                            }

                            childFutureIndices.add(futureIndex);
                            childJsons.add(childTrackJson);
                        }
                    }

                    topLevelDescriptors.add(new TrackDescriptor(trackJson, childFutureIndices, childJsons, i));

                } else if ("combined".equals(type)) {
                    // Combined track - defer creation until referenced tracks are loaded
                    topLevelDescriptors.add(new TrackDescriptor(trackJson, i, TrackDescriptor.Type.COMBINED));

                } else if ("blat".equals(type)) {
                    topLevelDescriptors.add(TrackDescriptor.createBlatDescriptor(trackJson, i));

                } else if ("sequence".equals(type)) {
                    // Sequence track - find in genomeTrackMap by type
                    Track sequenceTrack = null;
                    for (Map.Entry<String, Track> entry : genomeTrackMap.entrySet()) {
                        if (entry.getValue() instanceof SequenceTrack) {
                            sequenceTrack = entry.getValue();
                            genomeTrackMap.remove(entry.getKey());
                            break;
                        }
                    }
                    if (sequenceTrack != null) {
                        topLevelDescriptors.add(new TrackDescriptor(trackJson, sequenceTrack, i));
                    } else {
                        log.warn("Sequence track not found in genome tracks");
                    }
                } else if ("motif".equals(type)) {
                    topLevelDescriptors.add(TrackDescriptor.createMotifDescriptor(trackJson, i));

                } else if (trackJson.has("url") || trackJson.has("path")) {

                    // Non-merged top-level track
                    String path = resolvePath(trackJson.has("url") ? trackJson.getString("url") : trackJson.getString("path"));

                    int futureIndex;
                    if (urlToFutureIndex.containsKey(path)) {
                        // Reuse existing future for this URL
                        futureIndex = urlToFutureIndex.get(path);
                    } else {
                        // Create new future for this URL
                        ResourceLocator locator = createLocator(path, trackJson);
                        futureIndex = allTrackFutures.size();
                        urlToFutureIndex.put(path, futureIndex);
                        allTrackFutures.add(CompletableFuture.supplyAsync(() -> igv.load(locator))
                                .exceptionally(e -> {
                                    log.error("Error loading track: " + path, e);
                                    errors.add(errorMessage(path, e));
                                    return Collections.emptyList();
                                }));
                    }

                    topLevelDescriptors.add(new TrackDescriptor(trackJson, futureIndex, i));
                }
            }

            // Wait for all track loads to complete in parallel (use exceptionally handlers above to prevent failures)
            try {
                CompletableFuture.allOf(allTrackFutures.toArray(new CompletableFuture[0])).join();
            } catch (Exception e) {
                log.error("Error waiting for track futures to complete", e);
            }

            // Map to store id -> track for combined track creation
            Map<String, Track> trackById = new HashMap<>();

            // Genome tracks that are not in the session tracks, a combined track might refer to one
            for (Track track : genomeTrackMap.values()) {
                trackById.put(track.getId(), track);
            }

            // Identity set to track which Track objects have already been claimed by a descriptor
            Set<Track> claimedTracks = Collections.newSetFromMap(new IdentityHashMap<>());

            // Identity set of the loaded tracks that became children of a merged track
            Set<Track> mergedChildTracks = Collections.newSetFromMap(new IdentityHashMap<>());

            // Track combined descriptors for second pass (combined tracks depend on other tracks being loaded first)
            List<TrackDescriptor> combinedDescriptors = new ArrayList<>();

            // First pass: add all non-combined tracks, setting order property from descriptor
            for (TrackDescriptor descriptor : topLevelDescriptors) {
                try {
                    if (descriptor.isCombined()) {
                        // Defer combined tracks to second pass
                        combinedDescriptors.add(descriptor);

                    } else if (descriptor.isBlat()) {
                        // Blat track - create, set order, and add
                        BlatTrack blatTrack = new BlatTrack();
                        blatTrack.setOrder(descriptor.order);
                        blatTrack.unmarshalJSON(descriptor.trackJson);
                        igv.addTrack(blatTrack, panelNames.get(descriptor.trackJson));
                        trackById.put(getId(blatTrack), blatTrack);

                    } else if (descriptor.isMotif()) {
                        // Motif track - create, set order, and add
                        MotifTrack motifTrack = new MotifTrack();
                        motifTrack.setOrder(descriptor.order);
                        motifTrack.unmarshalJSON(descriptor.trackJson);
                        igv.addTrack(motifTrack, panelNames.get(descriptor.trackJson));
                        trackById.put(getId(motifTrack), motifTrack);

                    } else if (descriptor.isGenome()) {
                        // Genome track - set order, unmarshal, and add
                        Track t = descriptor.genomeTrack;
                        t.setOrder(descriptor.order);
                        t.unmarshalJSON(descriptor.trackJson);
                        igv.addTrack(t, panelNames.get(descriptor.trackJson));
                        trackById.put(t.getId(), t);

                    } else if (descriptor.isMerged()) {
                        // Assemble merged track from loaded child tracks
                        Collection<DataTrack> childTracks = new ArrayList<>();
                        for (int j = 0; j < descriptor.childFutureIndices.size(); j++) {
                            int futureIndex = descriptor.childFutureIndices.get(j);
                            JSONObject childJson = descriptor.childJsons.get(j);

                            List<Track> loadedTracks = allTrackFutures.get(futureIndex).get();
                            for (Track track : loadedTracks) {
                                if (track instanceof DataTrack) {
                                    track.unmarshalJSON(childJson);
                                    childTracks.add((DataTrack) track);
                                    mergedChildTracks.add(track);
                                } else {
                                    log.warn("Expected DataTrack but got: " + track.getClass().getName());
                                }
                            }
                        }

                        if (!childTracks.isEmpty()) {
                            String name = descriptor.trackJson.optString("name", "Merged Track");
                            MergedTracks mergedTracks = new MergedTracks(name, childTracks);
                            mergedTracks.setOrder(descriptor.order);
                            mergedTracks.unmarshalJSON(descriptor.trackJson);
                            igv.addTrack(mergedTracks, panelNames.get(descriptor.trackJson));
                            trackById.put(mergedTracks.getId(), mergedTracks);
                        } else {
                            log.warn("Merged track has no valid child tracks: " + descriptor.trackJson.optString("name", "unknown"));
                            errors.add(errorMessage(trackLabel(descriptor.trackJson), "Merged track has no valid child tracks"));
                        }

                    } else {
                        // Non-merged track(s) - match loaded tracks to trackJson using heading, name, or type.
                        // A single URL load can produce multiple tracks that share the same locator path.
                        // For alignment files (BAM) the tracks differ by type (AlignmentTrack, CoverageTrack,
                        // SpliceJunctionTrack).  For multi-column files (IGV, TDF) the tracks all share the
                        // same type but differ by name.  We therefore try several matching strategies in
                        // order from most specific to least specific.
                        int futureIndex = descriptor.singleFutureIndex;
                        List<Track> tracks = allTrackFutures.get(futureIndex).get();

                        String jsonName = descriptor.trackJson.optString("name", null);
                        String jsonHeading = descriptor.trackJson.optString("heading", null);
                        String jsonType = descriptor.trackJson.optString("type", null);
                        String jsonFormat = descriptor.trackJson.optString("format", null);

                        Track matchedTrack = null;

                        // 1) Match by heading, which identifies a track within a multi-column file (IGV/TDF) and,
                        // unlike the name, cannot be changed by the user
                        if (jsonHeading != null) {
                            for (Track t : tracks) {
                                if (!claimedTracks.contains(t) && jsonHeading.equals(t.getHeading())) {
                                    matchedTrack = t;
                                    break;
                                }
                            }
                        }

                        // 2) Match by name
                        if (matchedTrack == null && jsonHeading == null && jsonName != null) {
                            for (Track t : tracks) {
                                if (!claimedTracks.contains(t) && jsonName.equals(t.getName())) {
                                    matchedTrack = t;
                                    break;
                                }
                            }
                        }

                        // 3) Match by type (useful for alignment files where tracks differ by type)
                        if (matchedTrack == null && jsonType != null) {
                            for (Track t : tracks) {
                                if (!claimedTracks.contains(t) && jsonType.equalsIgnoreCase(t.getType().toString())) {
                                    matchedTrack = t;
                                    break;
                                }
                            }
                        }

                        // 4) Match by format
                        if (matchedTrack == null && jsonFormat != null) {
                            for (Track t : tracks) {
                                if (!claimedTracks.contains(t) && jsonFormat.equalsIgnoreCase(t.getType().toString())) {
                                    matchedTrack = t;
                                    break;
                                }
                            }
                        }

                        // 5) No type specified.  For an alignment file, which loads as several tracks, use the alignments
                        if (matchedTrack == null && jsonType == null) {
                            for (Track t : tracks) {
                                if (!claimedTracks.contains(t) && t.getType() == TrackType.alignment) {
                                    matchedTrack = t;
                                    break;
                                }
                            }
                        }

                        // 6) Last resort: if there is exactly one unclaimed track, use it
                        if (matchedTrack == null) {
                            List<Track> unclaimed = new ArrayList<>();
                            for (Track t : tracks) {
                                if (!claimedTracks.contains(t)) unclaimed.add(t);
                            }
                            if (unclaimed.size() == 1) {
                                matchedTrack = unclaimed.get(0);
                            }
                        }

                        if (matchedTrack != null) {
                            claimedTracks.add(matchedTrack);

                            // An alignment file with no type specified is loaded as it is from the menu, with its
                            // coverage and junction tracks.  Their visibility is already set from the experiment
                            // type and preferences.
                            if (jsonType == null && matchedTrack.getType() == TrackType.alignment) {
                                for (Track t : tracks) {
                                    if (t != matchedTrack) {
                                        JSONObject json = new JSONObject();
                                        if (jsonName != null) {
                                            json.put("name", t.getName().replace(matchedTrack.getName(), jsonName));
                                        }
                                        if (descriptor.trackJson.has("order")) {
                                            json.put("order", descriptor.order);
                                        }
                                        t.unmarshalJSON(json);
                                        claimedTracks.add(t);
                                        igv.addTrack(t, panelNames.get(descriptor.trackJson));
                                        trackById.put(t.getId(), t);
                                    }
                                }
                            }

                            matchedTrack.unmarshalJSON(descriptor.trackJson);
                            matchedTrack.setOrder(descriptor.order);
                            igv.addTrack(matchedTrack, panelNames.get(descriptor.trackJson));
                            trackById.put(matchedTrack.getId(), matchedTrack);
                        } else if (!tracks.isEmpty()) {
                            // An empty list is a failed load, which is already reported
                            errors.add(errorMessage(trackLabel(descriptor.trackJson), "No matching track found in file"));
                        }
                    }
                } catch (Exception e) {
                    log.error("Error processing track descriptor", e);
                    errors.add(errorMessage(trackLabel(descriptor.trackJson), e));
                }
            }

            // Second pass: create and add combined tracks
            for (TrackDescriptor descriptor : combinedDescriptors) {
                try {
                    CombinedDataTrack combinedTrack = createCombinedDataTrack(descriptor.trackJson, trackById);
                    if (combinedTrack != null) {
                        combinedTrack.setOrder(descriptor.order);
                        combinedTrack.unmarshalJSON(descriptor.trackJson);
                        igv.addTrack(combinedTrack, panelNames.get(descriptor.trackJson));
                    } else {
                        errors.add(errorMessage(trackLabel(descriptor.trackJson), "Combined track references a track that is missing or is not a data track"));
                    }
                } catch (Exception e) {
                    log.error("Error creating combined track", e);
                    errors.add(errorMessage(trackLabel(descriptor.trackJson), e));
                }
            }

            // Unload tracks that were loaded from a file but are not in the session, for example the tracks of a
            // multi-track file that were not selected, so that the resources they hold are released.
            for (CompletableFuture<List<Track>> future : allTrackFutures) {
                for (Track track : future.getNow(Collections.emptyList())) {
                    if (!claimedTracks.contains(track) && !mergedChildTracks.contains(track)) {
                        track.unload();
                    }
                }
            }

        }

        // Add any remaining tracks that are explicitly defined in the genome or reference section, but were not
        // referenced in the tracks section.
        for (Track track : genomeTrackMap.values()) {
            igv.addTrack(track, genomeTrackPanels.get(track));
        }

        if (!panelHeights.isEmpty()) {
            igv.getMainPanel().setPanelHeights(panelHeights);
        }

        if (jsonObject.has("roi")) {
            JSONArray roiArray = jsonObject.getJSONArray("roi");
            for (int i = 0; i < roiArray.length(); i++) {
                JSONObject roiObject = roiArray.getJSONObject(i);
                if (roiObject.has("features")) {
                    JSONArray featuresArray = roiObject.getJSONArray("features");
                    for (int j = 0; j < featuresArray.length(); j++) {
                        JSONObject featureJson = featuresArray.getJSONObject(j);
                        String chr = featureJson.getString("chr");
                        int start = featureJson.getInt("start");
                        int end = featureJson.getInt("end");
                        String description = featureJson.optString("description", null);
                        if (description == null) {
                            // "name" is used for description in igv.js sessions
                            description = featureJson.optString("name", null);
                        }
                        RegionOfInterest roi = new RegionOfInterest(chr, start, end, description);
                        session.addRegionOfInterest(roi);
                    }
                }
            }
        }

        // Gene list (multi-locus view)
        if (jsonObject.has("geneList")) {
            JSONObject geneListJson = jsonObject.getJSONObject("geneList");
            String geneListName = geneListJson.optString("name", "");
            JSONArray lociArray = geneListJson.getJSONArray("loci");
            List<String> loci = new ArrayList<>();
            for (int i = 0; i < lociArray.length(); i++) {
                loci.add(lociArray.getString(i));
            }
            GeneList gl = new GeneList(geneListName, loci);
            GeneListManager.getInstance().addGeneList(gl);
            session.setCurrentGeneList(gl);

            // Adjust frames if frame details are provided
            if (geneListJson.has("frames")) {
                JSONArray framesArray = geneListJson.getJSONArray("frames");
                Map<String, ReferenceFrame> frameMap = new HashMap<>();
                for (ReferenceFrame f : FrameManager.getFrames()) {
                    frameMap.put(f.getName(), f);
                }
                List<ReferenceFrame> reorderedFrames = new ArrayList<>();
                for (int i = 0; i < framesArray.length(); i++) {
                    JSONObject frameJson = framesArray.getJSONObject(i);
                    String frameName = frameJson.getString("name");
                    ReferenceFrame f = frameMap.get(frameName);
                    if (f != null) {
                        reorderedFrames.add(f);
                        String chr = frameJson.getString("chr");
                        int start = (int) frameJson.getDouble("start");
                        int end = (int) frameJson.getDouble("end");
                        Locus locus = new Locus(chr, start, end);
                        f.jumpTo(locus);
                    }
                }
                if (!reorderedFrames.isEmpty()) {
                    FrameManager.setFrames(reorderedFrames);
                }
                igv.resetFrames();
            }
        }

        // Hidden attributes
        if (jsonObject.has("hiddenAttributes")) {
            JSONArray hiddenArray = jsonObject.getJSONArray("hiddenAttributes");
            Set<String> hiddenAttributes = new HashSet<>();
            for (int i = 0; i < hiddenArray.length(); i++) {
                hiddenAttributes.add(hiddenArray.getString(i));
            }
            session.setHiddenAttributes(hiddenAttributes);
        }

        if (errors.size() > 0) {
            StringBuffer buf = new StringBuffer();
            buf.append("<html>Errors were encountered loading the session:<br>");
            for (String msg : errors) {
                buf.append(msg);
            }
            MessageUtils.showMessage(buf.toString());
        }
    }

    /**
     * An alignment file with no type specified loads all of the file's tracks, so it must be the only entry for the
     * file.
     *
     * @param tracksArray session tracks, possibly grouped in "panel" entries
     * @param typeByPath  the track type, possibly null, of the alignment files found so far
     * @throws RuntimeException if there is another entry for the file
     */
    void checkAlignmentTracks(JSONArray tracksArray, Map<String, String> typeByPath) {
        for (int i = 0; i < tracksArray.length(); i++) {
            JSONObject trackJson = tracksArray.getJSONObject(i);
            String type = trackJson.optString("type", null);
            if ("panel".equals(type) && trackJson.has("tracks")) {
                checkAlignmentTracks(trackJson.getJSONArray("tracks"), typeByPath);
            } else if (trackJson.has("url") || trackJson.has("path")) {
                String path = resolvePath(getId(trackJson));
                if (TrackLoader.isAlignmentTrack(createLocator(path, trackJson).getFormat())) {
                    if (typeByPath.containsKey(path) && (type == null || typeByPath.get(path) == null)) {
                        throw new RuntimeException("The alignment file " + path + " is listed more than once in the " +
                                "session.  Either list it once, or give each entry a different \"type\" " +
                                "(\"alignment\", \"coverage\", or \"junction\").");
                    }
                    typeByPath.put(path, type);
                }
            }
        }
    }

    private static String errorMessage(String path, Throwable e) {
        Throwable cause = e instanceof CompletionException && e.getCause() != null ? e.getCause() : e;
        return errorMessage(path, cause.toString());
    }

    private static String errorMessage(String path, String message) {
        return "<b>" + escapeHtml(path) + "</b><br>&nbsp;&nbsp;" + escapeHtml(message) + "<br>";
    }

    private static String escapeHtml(String text) {
        return String.valueOf(text).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;");
    }

    /**
     * @return a label identifying a session track in an error message -- its name, or its url if it has no name
     */
    private static String trackLabel(JSONObject trackJson) {
        String label = trackJson.optString("name", null);
        if (label == null) {
            label = trackJson.optString("url", trackJson.optString("path", "Track"));
        }
        return label;
    }

    /**
     * Convert an operator value string to the corresponding Operator enum.
     */
    private static FilterElement.Operator getOperatorFromValue(String value) {
        for (FilterElement.Operator op : FilterElement.Operator.values()) {
            if (op.getValue().equalsIgnoreCase(value)) {
                return op;
            }
        }
        return null;
    }


    /**
     * Return an identifier for a track JSON object. The "id" property is not reliable, so we check "url" and "path"
     * properties, which are commonly used.
     *
     * @param trackJson
     * @return
     */
    private static String getId(JSONObject trackJson) {
        return trackJson.has("url") ? trackJson.getString("url") :
                trackJson.has("path") ? trackJson.getString("path") :
                trackJson.optString("id", null);
    }

    /**
     * Return an identifier for a loaded Track.  We check the resource locator path first, as this is more likely
     * to be consistent with the JSON definition than the track's internal id (which may be a generated UUID).
     *
     * @param track
     * @return
     */
    private static String getId(Track track) {
        ResourceLocator locator = track.getResourceLocator();
        return locator != null && locator.getPath() != null ? locator.getPath() : track.getId();
    }

    /**
     * Create a locator for a track JSON object, with the optional format, index, and link (bigChain) properties.
     */
    private ResourceLocator createLocator(String path, JSONObject trackJson) {
        ResourceLocator locator = new ResourceLocator(path);
        String format = trackJson.optString("format", null);
        if (format != null) {
            locator.setFormat(format);
        }
        String indexPath = trackJson.optString("indexURL", trackJson.optString("indexPath", null));
        if (indexPath != null) {
            locator.setIndexPath(resolvePath(indexPath));
        }
        String linkURL = trackJson.optString("linkURL", null);
        if (linkURL != null) {
            locator.setLinkURL(resolvePath(linkURL));
        }
        return locator;
    }

    /**
     * Resolve the "url" and "...URL" properties of the reference, or of one of its tracks, in place.
     */
    private void resolvePaths(JSONObject json) {
        for (String key : new ArrayList<>(json.keySet())) {
            if ((key.equals("url") || key.endsWith("URL")) && json.get(key) instanceof String) {
                json.put(key, resolvePath(json.getString(key)));
            }
        }
    }

    /**
     * Resolve a path that might be relative to the session file.  If the path is absolute or a URL it is returned
     * unchanged.  If relative, it is resolved against the sessionPath.
     *
     * @param path a local file path or URL, possibly relative to the session file
     * @return the resolved absolute path
     */
    private String resolvePath(String path) {
        if (path.startsWith("~/")) {
            // Hand written sessions commonly use "~/" for the user home directory.
            return System.getProperty("user.home") + path.substring(1);
        }
        if (sessionPath == null || ParsingUtils.isDataURL(path) || URLUtils.isURL(path)) {
            return path;
        }
        return FileUtils.getAbsolutePath(path, sessionPath);
    }


    /**
     * Create a CombinedDataTrack from the JSON definition and the map of loaded tracks.
     *
     * @param trackJson   the JSON object containing track1, track2, and op properties
     * @param trackById   map of track id to Track object
     * @return the created CombinedDataTrack, or null if referenced tracks are not found
     */
    private CombinedDataTrack createCombinedDataTrack(JSONObject trackJson, Map<String, Track> trackById) {
        String track1Id = trackJson.getString("track1");
        String track2Id = trackJson.getString("track2");
        String opString = trackJson.getString("op");

        Track track1 = trackById.get(track1Id);
        Track track2 = trackById.get(track2Id);

        if (track1 == null) {
            log.error("Combined track references unknown track1: " + track1Id);
            return null;
        }
        if (track2 == null) {
            log.error("Combined track references unknown track2: " + track2Id);
            return null;
        }
        if (!(track1 instanceof DataTrack)) {
            log.error("Combined track track1 is not a DataTrack: " + track1.getClass().getName());
            return null;
        }
        if (!(track2 instanceof DataTrack)) {
            log.error("Combined track track2 is not a DataTrack: " + track2.getClass().getName());
            return null;
        }

        CombinedDataSource.Operation operation = CombinedDataSource.Operation.valueOf(opString);
        CombinedDataSource dataSource = new CombinedDataSource((DataTrack) track1, (DataTrack) track2, operation);

        String name = trackJson.optString("name", "Combined Track");

        return new CombinedDataTrack(dataSource, name);
    }

    /**
     * Expand entries of type "panel", written when the optional 2.X panel layout is in use, into a flat array of
     * tracks.  A panel is a container with a name, a height, and a "tracks" array.  Tracks in a panel are given an
     * explicit order matching their position in the file, so that they are displayed in that order whether or not
     * the panels are used.  Positions are counted from 1 and skip the reserved ones.
     *
     * @param panelNames     populated with the panel name for each track that is in a panel
     * @param panelHeights   populated with the height of each panel
     * @param reservedOrders positions of tracks that are in a panel but not in the array, the genome annotation
     *                       tracks.  These are skipped
     */
    static JSONArray flattenPanels(JSONArray tracksArray, Map<JSONObject, String> panelNames, Map<String, Integer> panelHeights,
                                   Set<Long> reservedOrders) {
        JSONArray flat = new JSONArray();
        long skipped = 0;
        for (int i = 0; i < tracksArray.length(); i++) {
            JSONObject trackJson = tracksArray.getJSONObject(i);
            if ("panel".equals(trackJson.optString("type", null))) {
                String panelName = trackJson.optString("name", "Panel" + i);
                panelHeights.put(panelName, trackJson.optInt("height", 0));
                JSONArray children = trackJson.optJSONArray("tracks");
                for (int j = 0; children != null && j < children.length(); j++) {
                    JSONObject childJson = children.getJSONObject(j);
                    panelNames.put(childJson, panelName);
                    flat.put(childJson);
                    while (reservedOrders.contains(flat.length() + skipped)) {
                        skipped++;
                    }
                    childJson.put("order", flat.length() + skipped);
                }
            } else {
                flat.put(trackJson);
            }
        }
        return flat;
    }

    /**
     * Descriptor for a top-level track (merged, combined, blat, genome, or non-merged) that maintains
     * references to the futures that will provide the loaded tracks.
     */
    private static class TrackDescriptor {
        enum Type {SINGLE, MERGED, COMBINED, BLAT, MOTIF, GENOME}

        final Type type;
        final JSONObject trackJson;
        final List<Integer> childFutureIndices; // For merged tracks
        final List<JSONObject> childJsons;      // For merged tracks
        final int singleFutureIndex;            // For non-merged tracks
        final Track genomeTrack;                // For genome tracks
        final int fileIndex;                    // Original index in the JSON file
        final long order;                       // Explicit order value (0 if not specified)

        // Constructor for merged track
        TrackDescriptor(JSONObject trackJson, List<Integer> childFutureIndices, List<JSONObject> childJsons, int fileIndex) {
            this.type = Type.MERGED;
            this.trackJson = trackJson;
            this.childFutureIndices = childFutureIndices;
            this.childJsons = childJsons;
            this.singleFutureIndex = -1;
            this.genomeTrack = null;
            this.fileIndex = fileIndex;
            this.order = trackJson.optLong("order", 0);
        }

        // Constructor for non-merged track
        TrackDescriptor(JSONObject trackJson, int futureIndex, int fileIndex) {
            this.type = Type.SINGLE;
            this.trackJson = trackJson;
            this.childFutureIndices = null;
            this.childJsons = null;
            this.singleFutureIndex = futureIndex;
            this.genomeTrack = null;
            this.fileIndex = fileIndex;
            this.order = trackJson.optLong("order", 0);
        }

        // Constructor for combined track (no futures, created after other tracks)
        TrackDescriptor(JSONObject trackJson, int fileIndex, Type type) {
            this.type = type;
            this.trackJson = trackJson;
            this.childFutureIndices = null;
            this.childJsons = null;
            this.singleFutureIndex = -1;
            this.genomeTrack = null;
            this.fileIndex = fileIndex;
            this.order = trackJson.optLong("order", 0);
        }

        // Constructor for blat track (created inline, no url loading needed)
        static TrackDescriptor createBlatDescriptor(JSONObject trackJson, int fileIndex) {
            return new TrackDescriptor(Type.BLAT, trackJson, fileIndex);
        }

        // Constructor for motif track (created inline, no url loading needed)
        static TrackDescriptor createMotifDescriptor(JSONObject trackJson, int fileIndex) {
            return new TrackDescriptor(Type.MOTIF, trackJson, fileIndex);
        }

        // Private constructor for special track types
        private TrackDescriptor(Type type, JSONObject trackJson, int fileIndex) {
            this.type = type;
            this.trackJson = trackJson;
            this.childFutureIndices = null;
            this.childJsons = null;
            this.singleFutureIndex = -1;
            this.genomeTrack = null;
            this.fileIndex = fileIndex;
            this.order = trackJson.optLong("order", 0);
        }

        // Constructor for genome track (already loaded, just needs positioning)
        TrackDescriptor(JSONObject trackJson, Track genomeTrack, int fileIndex) {
            this.type = Type.GENOME;
            this.trackJson = trackJson;
            this.childFutureIndices = null;
            this.childJsons = null;
            this.singleFutureIndex = -1;
            this.genomeTrack = genomeTrack;
            this.fileIndex = fileIndex;
            this.order = trackJson.optLong("order", 0);
        }

        boolean isMerged() {
            return type == Type.MERGED;
        }

        boolean isCombined() {
            return type == Type.COMBINED;
        }

        boolean isBlat() {
            return type == Type.BLAT;
        }

        boolean isMotif() {
            return type == Type.MOTIF;
        }

        boolean isGenome() {
            return type == Type.GENOME;
        }
    }
}
