/*
 * GenomeManager.java
 *
 * Created on November 9, 2007, 9:12 AM
 *
 * To change this template, choose Tools | Template Manager
 * and open the template in the editor.
 */
package org.igv.feature.genome;


import org.igv.DirectoryManager;
import org.igv.event.GenomeChangeEvent;
import org.igv.event.IGVEventBus;
import org.igv.exceptions.DataLoadException;
import org.igv.feature.genome.load.ChromAliasParser;
import org.igv.feature.genome.load.GenomeConfig;
import org.igv.feature.genome.load.GenomeLoader;
import org.igv.feature.genome.load.JsonGenomeLoader;
import org.igv.feature.genome.load.TrackConfig;
import org.igv.circview.CircularViewUtilities;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.prefs.Constants;
import org.igv.prefs.PreferencesManager;
import org.igv.track.FeatureTrack;
import org.igv.track.Track;
import org.igv.ucsc.hub.Hub;
import org.igv.ucsc.hub.HubParser;
import org.igv.ucsc.hub.HubRegistry;
import org.igv.ucsc.hub.TrackSelectionDialog;
import org.igv.ui.IGV;
import org.igv.ui.IGVMenuBar;
import org.igv.ui.WaitCursorManager;
import org.igv.ui.genome.GenomeListItem;
import org.igv.ui.genome.GenomeListManager;
import org.igv.ui.genome.GenomeUtils;
import org.igv.ui.panel.FrameManager;
import org.igv.ui.util.MessageUtils;
import org.igv.ui.util.UIUtilities;
import org.igv.util.ResourceLocator;

import java.io.File;
import java.io.IOException;
import java.net.SocketException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.Collectors;
import java.util.stream.Stream;

/**
 * @author jrobinso
 */
public class GenomeManager {

    public static final String SELECT_ANNOTATIONS_MESSAGE = "Select default annotation tracks for this genome.  " +
            "You can change these selections later using the 'Genomes > Select Default Annotations' menu.";
    private static Logger log = LogManager.getLogger(GenomeManager.class);

    private static GenomeManager theInstance;

    private static GenomeListManager genomeListManager;

    private Genome currentGenome;

    private volatile boolean loadingGenome;


    /**
     * Map from genomeID -> GenomeTableRecord
     * ID comparison will be case insensitive
     */

    public synchronized static GenomeManager getInstance() {
        if (theInstance == null) {
            theInstance = new GenomeManager();
        }
        return theInstance;
    }

    private GenomeManager() {
        genomeListManager = GenomeListManager.getInstance();
        GenomeLoader.loadSequenceMap();
    }


    public String getGenomeId() {
        return currentGenome == null ? null : currentGenome.getId();
    }

    /**
     * IGV always has exactly 1 genome loaded at a time.
     * This returns the currently loaded genome
     *
     * @return
     * @api
     */
    public Genome getCurrentGenome() {
        return currentGenome;
    }

    /**
     * Load a genome by ID, which might be a file path or URL
     *
     * @param genomeId - ID for an IGV hosted genome, or file path or url
     * @return boolean flag indicating success
     * @throws IOException
     */
    public boolean loadGenomeById(String genomeId) throws IOException {
        return loadGenomeById(genomeId, false);
    }

    public boolean loadGenomeById(String genomeId, boolean force) throws IOException {
        return loadGenomeById(genomeId, force, true);
    }

    /**
     * Load a genome without the first-load default annotation prompt: a genome json flagged to select its default
     * annotations on first load does not prompt, and the flag is left set for a later load.  For callers that
     * choose tracks themselves, such as session restore or a genome switch from a track hub load.
     *
     * @param genomeId             ID for an IGV hosted genome, or file path or url
     * @param force                reload the genome even if it is the current genome
     * @param promptForAnnotations if false the first-load default annotation prompt is not shown
     */
    public boolean loadGenomeById(String genomeId, boolean force, boolean promptForAnnotations) throws IOException {

        final Genome currentGenome = getCurrentGenome();
        if (force == false && currentGenome != null && genomeId.equals(currentGenome.getId())) {
            return false;
        }

        String genomePath;
        if (org.igv.util.ParsingUtils.fileExists(genomeId)) {
            genomePath = genomeId;
        } else {
            GenomeListItem item = getGenomeTableRecord(genomeId);
            if (item == null) {
                MessageUtils.showMessage("Could not locate genome with ID: " + genomeId);
                return false;
            } else {
                genomePath = item.getPath();
            }
        }
        return loadGenome(genomePath, promptForAnnotations) != null; // monitor[0]);
    }

    /**
     * Load the genome IGV starts with.  A hosted genome that has no local definition is given one first, as "Load
     * Genome from Host" does, so that it remains in the genome list after another genome is selected.
     * <p>
     * Temporary, until the startup sequence is redesigned.
     *
     * @param genomeId ID for an IGV hosted genome, or file path or url
     */
    public boolean loadDefaultGenome(String genomeId) throws IOException {
        final Genome currentGenome = getCurrentGenome();
        if (currentGenome != null && genomeId.equals(currentGenome.getId())) {
            return false;
        }
        if (!org.igv.util.ParsingUtils.fileExists(genomeId) &&
                GenomeListManager.getInstance().getGenomeTableRecord(genomeId) == null) {
            GenomeListItem hostedItem = HostedGenomes.getGenomeListItem(genomeId);
            if (hostedItem != null) {
                GenomeListItem localItem = null;
                try {
                    localItem = GenomeUtils.updateGenome(hostedItem);
                } catch (Exception e) {
                    // The genome is loaded from the host instead
                    log.error("Error saving a local definition for " + genomeId, e);
                }
                if (localItem != null) {
                    return loadGenome(localItem.getPath()) != null;
                }
            }
        }
        return loadGenomeById(genomeId);
    }

    /**
     * The main load method -- loads a genome from a file or url path.  Note this is a long running operation and
     * should not be done on the Swing event thread as it will block the UI.
     * <p>
     * NOTE: The member 'currentGenome' is set here as a side effect.
     *
     * @param genomePath
     * @return
     * @throws IOException
     */
    public Genome loadGenome(String genomePath) throws IOException {
        return loadGenome(genomePath, true);
    }

    /**
     * Load a genome for an XML session.  Default annotation tracks are loaded, as legacy sessions rely on them, but
     * the first-load annotation prompt is never shown during session restore.
     */
    public Genome loadSessionGenome(String genomePath) throws IOException {
        return loadGenome(genomePath, false);
    }

    /**
     * @param promptForAnnotations if false, a genome json flagged to select its default annotations on first load
     *                             does not prompt; the flag is left set for a later load.
     * @see #loadGenomeById(String, boolean, boolean)
     */
    private Genome loadGenome(String genomePath, boolean promptForAnnotations) throws IOException {

        WaitCursorManager.CursorToken cursorToken = null;
        boolean loaded = false;
        try {
            loadingGenome = true;
            log.info("Loading genome: " + genomePath);
            if (IGV.hasInstance()) {
                // Menus and the genome pulldown are disabled so a second load cannot be started during this one
                UIUtilities.invokeAndWaitOnEventThread(() -> setGenomeControlsEnabled(false));
                IGV.getInstance().setStatusBarMessage("<html><font color=blue>Loading genome</font></html>");
                cursorToken = WaitCursorManager.showWaitCursor();
                // Starts the delay; no notice is shown until the genome is known by name
                IGV.getInstance().setLoadingMessage("");
            }

            GenomeLoader loader = GenomeLoader.getLoader(genomePath);
            if (!promptForAnnotations && loader instanceof JsonGenomeLoader) {
                ((JsonGenomeLoader) loader).promptForAnnotations = false;
            }
            Genome newGenome = loader.loadGenome();
            if (IGV.hasInstance()) {
                // The genome is now known by name; its tracks are still to load
                IGV.getInstance().setStatusBarMessage("<html><font color=blue>Loading genome " + newGenome.getDisplayName() + "</font></html>");
                IGV.getInstance().setLoadingMessage("Loading genome " + newGenome.getDisplayName() + "...");
            }

            // Load user-defined chr aliases, if any.  This is done last so they have priority
            final File genomeCacheDirectory = DirectoryManager.getGenomeCacheDirectory();
            try {
                String aliasPath = (new File(genomeCacheDirectory, newGenome.getId() + "_alias.tab")).getAbsolutePath();
                if (!(new File(aliasPath)).exists()) {
                    aliasPath = (new File(genomeCacheDirectory, newGenome.getId() + "_alias.tab.txt")).getAbsolutePath();
                }
                if ((new File(aliasPath)).exists()) {
                    newGenome.addChrAliases(ChromAliasParser.loadChrAliases(aliasPath));
                }
            } catch (Exception e) {
                log.error("Failed to load user defined alias", e);
            }


            if (IGV.hasInstance()) {
                UIUtilities.invokeAndWaitOnEventThread(() -> IGV.getInstance().resetSession(null));
            }

            // Add an entry to the pulldown
            GenomeListItem genomeListItem = new GenomeListItem(newGenome.getDisplayName(), genomePath, newGenome.getId());
            GenomeListManager.getInstance().addGenomeItem(genomeListItem);

            setCurrentGenome(newGenome);
            loaded = true;

            return currentGenome;

        } catch (SocketException e) {
            throw new RuntimeException("Server connection error", e);
        } finally {
            loadingGenome = false;
            if (IGV.hasInstance()) {
                // On success menus are re-enabled by the GenomeChangeEvent.  On failure no event fires, so
                // restore them here, leaving the previous genome in place.
                final boolean genomeLoaded = loaded;
                UIUtilities.invokeAndWaitOnEventThread(() -> {
                    if (!genomeLoaded) {
                        IGVMenuBar.getInstance().setAllMenusEnabled(true);
                        IGVMenuBar.getInstance().resetSessionActions();
                    }
                    IGV.getInstance().getContentPane().getCommandBar().setGenomeComboBoxEnabled(true);
                });
                IGV.getInstance().setStatusBarMessage("");
                IGV.getInstance().setLoadingMessage(null);
                WaitCursorManager.removeWaitCursor(cursorToken);
            }
        }
    }

    /**
     * Return the current genome to its newly loaded state without loading it again.  The genome definition,
     * sequence, cytobands and hubs are kept.  The feature search database is cleared, and the genome's tracks,
     * including hidden tracks, are loaded again, as the user might have removed or changed them.
     */
    public void resetCurrentGenome() {
        boolean completed = false;
        try {
            loadingGenome = true;
            UIUtilities.invokeAndWaitOnEventThread(() -> setGenomeControlsEnabled(false));
            currentGenome.resetFeatureDB();
            setCurrentGenome(currentGenome);
            completed = true;
        } finally {
            loadingGenome = false;
            // On success menus are re-enabled by the GenomeChangeEvent
            final boolean genomeReset = completed;
            UIUtilities.invokeAndWaitOnEventThread(() -> {
                if (!genomeReset) {
                    IGVMenuBar.getInstance().setAllMenusEnabled(true);
                    IGVMenuBar.getInstance().resetSessionActions();
                }
                IGV.getInstance().getContentPane().getCommandBar().setGenomeComboBoxEnabled(true);
            });
        }
    }

    public void setCurrentGenome(Genome newGenome) {

        this.currentGenome = newGenome;

        // hasInstance() check to filters unit test
        if (IGV.hasInstance()) {
            IGV.getInstance().goToLocus(newGenome.getHomeChromosome()); //  newGenome.getDefaultPos());
            FrameManager.getDefaultFrame().setChromosomeName(newGenome.getHomeChromosome(), true);

            restoreGenomeTracks(newGenome);

            IGV.getInstance().resetFrames();
            IGV.getInstance().getSession().clearHistory();

            if (newGenome != Genome.NULL_GENOME) {
                // This should only occur on startup failure
                PreferencesManager.getPreferences().setLastGenome(newGenome.getId());
            }

            CircularViewUtilities.changeGenome(newGenome);

            // Observers update menus and toolbar controls
            UIUtilities.invokeAndWaitOnEventThread(() -> IGVEventBus.getInstance().post(new GenomeChangeEvent(newGenome)));
        }
    }

    /**
     * True while a genome and its tracks are loading.  The menus are disabled for the duration; other ways of
     * starting a load, such as a drop, check this.
     */
    public boolean isLoadingGenome() {
        return loadingGenome;
    }

    private static void setGenomeControlsEnabled(boolean enabled) {
        IGVMenuBar.getInstance().setAllMenusEnabled(enabled);
        IGV.getInstance().getContentPane().getCommandBar().setGenomeComboBoxEnabled(enabled);
    }

    /**
     * @param genome
     */
    public void restoreGenomeTracks(Genome genome) {

        IGV.getInstance().setSequenceTrack();

        // Fetch the gene track, defined by .genome files.  In this format the genome data is encoded in the .genome file
        FeatureTrack geneFeatureTrack = genome.getGeneTrack();   // Used for .genome and .gbk formats.  Otherwise null
        if (geneFeatureTrack != null) {
            IGV.getInstance().addTrack(geneFeatureTrack);
        }

        List<ResourceLocator> resources = genome.getAnnotationResources();
        List<Track> annotationTracks = new ArrayList<>();
        if (resources != null) {
            for (ResourceLocator locator : resources) {
                try {
                    if (locator != null) {
                        List<Track> tracks = IGV.getInstance().load(locator);
                        annotationTracks.addAll(tracks);
                    }
                } catch (DataLoadException e) {
                    log.error("Error loading genome annotations", e);
                }
            }
        }

        if (annotationTracks.size() > 0) {
            IGV.getInstance().addTracks(annotationTracks);
            for (Track track : annotationTracks) {
                ResourceLocator locator = track.getResourceLocator();
                if (locator != null) {
                    String fn = "";
                    if (locator != null) {
                        fn = locator.getPath();
                        int lastSlashIdx = fn.lastIndexOf("/");
                        if (lastSlashIdx < 0) {
                            lastSlashIdx = fn.lastIndexOf("\\");
                        }
                        if (lastSlashIdx > 0) {
                            fn = fn.substring(lastSlashIdx + 1);
                        }
                    }
                }
            }
        }

        IGV.getInstance().revalidateTrackPanels();
    }

    /**
     * Update the annotation tracks for the current genome.  This will prompt the user to select tracks from the
     * genomes default hub.  The selected tracks will be saved in the genome config file, and loaded.  Deselected
     * tracks will be removed.  Long running, the hubs are loaded if they have not been already;  do not call on the
     * event thread.
     *
     * @throws IOException
     */
    public void updateAnnotations() throws IOException {
        final Genome genome = currentGenome;
        if (genome != null) {
            GenomeConfig config = genome.getConfig();

            if (config != null) {

                final List<TrackConfig> trackConfigs = config.getTrackConfigs();
                List<String> currentAnnotationPaths = trackConfigs == null ? Collections.EMPTY_LIST :
                        trackConfigs.stream().map(t -> t.url).toList();

                String message = "Select default annotations for " + config.getName();
                List<TrackConfig> selectedConfigs = selectAnnotationTracks(config, message);
                if (selectedConfigs == null) {
                    return;
                }
                if (genome != currentGenome) {
                    // Possible while the hubs are loading
                    MessageUtils.showMessage("Annotations for " + config.getName() + " were not updated because the genome was changed.");
                    return;
                }

                // The genome's tracks are the selected annotations and its hidden tracks, which are not selectable
                List<TrackConfig> newTrackConfigs = new ArrayList<>(selectedConfigs);
                if (trackConfigs != null) {
                    for (TrackConfig trackConfig : trackConfigs) {
                        if (trackConfig.hidden != null && trackConfig.hidden) {
                            newTrackConfigs.add(trackConfig);
                        }
                    }
                }
                config.setTracks(newTrackConfigs);
                GenomeDownloadUtils.saveLocalGenomeTracks(config);

                // A new session restores the genome's annotations from these
                List<ResourceLocator> annotationResources = new ArrayList<>();
                for (TrackConfig trackConfig : selectedConfigs) {
                    ResourceLocator locator = ResourceLocator.fromTrackConfig(trackConfig);
                    locator.setGenomeAnnotation(true);
                    annotationResources.add(locator);
                }
                genome.setAnnotationResources(annotationResources);

                Set<String> selectedTrackPaths = selectedConfigs.stream().map(t -> t.url).collect(Collectors.toSet());

                // Unload deselected tracks
                Set<String> pathsToRemove = new HashSet<>();
                for (String p : currentAnnotationPaths) {
                    if (!selectedTrackPaths.contains(p)) {
                        pathsToRemove.add(p);
                    }
                }
                IGV.getInstance().deleteTracksByPath(pathsToRemove);

                // Selected tracks that are already loaded are now genome annotations, however they were loaded
                for (Track track : IGV.getInstance().getAllTracks()) {
                    if (track.getResourceLocator() != null && selectedTrackPaths.contains(track.getResourceLocator().getPath())) {
                        track.setGenomeAnnotation(true);
                    }
                }

                // Load selected tracks.Filter out tracks already loaded
                Set<String> loadedTrackPaths = IGV.getInstance().getAllTracks().stream()
                        .filter(t -> t.getResourceLocator() != null)
                        .map(t -> t.getResourceLocator().getPath())
                        .collect(Collectors.toSet());
                List<TrackConfig> tracksToLoad = selectedConfigs.stream()
                        .filter(trackConfig -> !loadedTrackPaths.contains(trackConfig.url))
                        .collect(Collectors.toList());

                List<ResourceLocator> locators = tracksToLoad.stream().map(t -> ResourceLocator.fromTrackConfig(t)).toList();
                locators.forEach(locator -> locator.setGenomeAnnotation(true));

                IGV.getInstance().loadTracks(locators);
            }
        }
    }

    /**
     * Prompt the user to select annotation tracks from the genome's annotation hubs.
     *
     * @param config
     * @return
     * @throws IOException
     */

    public static List<TrackConfig> selectAnnotationTracks(GenomeConfig config, String message) throws IOException {

        List<String> annotationHubs = HubRegistry.getAnnotationHubUrls(config);
        if (annotationHubs.isEmpty()) {
            throw new IOException("No annotation hub is defined for " + config.getName());
        }
        // Throws an exception if no hub is available, rather than offering an empty chooser
        Hub hub = HubParser.loadAnnotationHubs(annotationHubs, config.getUcscID());

        Set<String> currentSelections = config.getTrackConfigs() == null ? Collections.emptySet() :
                config.getTrackConfigs().stream()
                        .map(trackConfig -> trackConfig.url)
                        .collect(Collectors.toSet());

        try {
            final TrackSelectionDialog[] holder = new TrackSelectionDialog[1];
            UIUtilities.invokeAndWaitOnEventThread(() -> {
                holder[0] = TrackSelectionDialog.getTrackHubSelectionDialog(hub, config.getUcscID(),
                        GenomeListManager.getInstance().getDisplayName(config.id, config.getName()), currentSelections, true, message);
                holder[0].setVisible(true);
            });
            TrackSelectionDialog dlg = holder[0];
            if (dlg.isCanceled()) {
                return null;
            } else {
                List<TrackConfig> selectedConfigs = dlg.getSelectedConfigs();
                if (hub.getHubs().size() < annotationHubs.size() && config.getTrackConfigs() != null) {
                    // Some hubs failed to load.  Keep current annotations that were not offered, the user did not
                    // deselect them.
                    Set<String> offered = new HashSet<>();
                    hub.getGroupedTrackConfigurations(config.getUcscID()).forEach(group ->
                            group.findTracks(t -> true).forEach(t -> offered.add(t.url)));
                    config.getTrackConfigs().stream()
                            .filter(t -> !offered.contains(t.url) && !Boolean.TRUE.equals(t.hidden))
                            .forEach(selectedConfigs::add);
                }
                return selectedConfigs;
            }
        } catch (Exception e) {
            log.error("Error opening or using TrackHubSelectionDialog: " + e.getMessage(), e);
            MessageUtils.showMessage("Error selecting annotation tracks from " + String.join(", ", annotationHubs) + ": " + e.getMessage());
            return null;
        }
    }

    /**
     * Delete the specified genome files
     *
     * @param removedValuesList
     */
    public void deleteDownloadedGenomes(List<GenomeListItem> removedValuesList) throws IOException {

        for (GenomeListItem item : removedValuesList) {

            String loc = item.getPath();
            File genomeFile = new File(loc);

            if (genomeFile.exists() && DirectoryManager.isChildOf(DirectoryManager.getGenomeCacheDirectory(), genomeFile)) {

                genomeFile.delete();

                // Delete associated data files
                File dataFileDirectory = new File(DirectoryManager.getGenomeCacheDirectory(), item.getId());
                File localFasta = DotGenomeUtils.getLocalFasta(item.getId());  //  (Legacy .genome convention)

                if ((dataFileDirectory.isDirectory() || localFasta != null) &&
                        MessageUtils.confirm("Delete downloaded data files?")) {

                    if (dataFileDirectory.isDirectory()) {
                        try (Stream<Path> paths = Files.walk(dataFileDirectory.toPath())) {
                            paths.sorted(Comparator.reverseOrder())
                                    .map(Path::toFile)
                                    .forEach(File::delete);
                        }
                        dataFileDirectory.delete();
                    }

                    if (localFasta != null) {
                        // If fasta file is in the "igv/genomes" directory delete it
                        DotGenomeUtils.removeLocalFasta(item.getId());
                        if (DirectoryManager.isChildOf(DirectoryManager.getGenomeCacheDirectory(), localFasta)) {
                            if (MessageUtils.confirm("Delete fasta file: " + localFasta.getAbsolutePath() + "?")) {
                                localFasta.delete();
                                File indexFile = new File(localFasta.getAbsolutePath() + ".fai");
                                if (indexFile.exists()) {
                                    indexFile.delete();
                                }
                            }
                        }
                    }
                }
            }
        }
    }


    /**
     * Searches through currently loaded GenomeTableRecords and returns
     * that with a matching ID. If not found, searches server and
     * user defined lists
     *
     * @param genomeId
     * @return
     */
    public GenomeListItem getGenomeTableRecord(String genomeId) {

        GenomeListItem matchingItem = GenomeListManager.getInstance().getGenomeTableRecord(genomeId);
        if (matchingItem == null) {
            // If genome archive was not found, search hosted genomes
            matchingItem = HostedGenomes.getGenomeListItem(genomeId);
        }
        return matchingItem;
    }

    // Setter provided for unit tests
    public void setCurrentGenomeForTest(Genome genome) {
        this.currentGenome = genome;
    }


}
