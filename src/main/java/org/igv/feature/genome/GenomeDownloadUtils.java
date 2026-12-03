package org.igv.feature.genome;

import org.igv.DirectoryManager;
import org.igv.feature.genome.load.GenomeConfig;
import org.igv.feature.genome.load.TrackConfig;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.ui.IGV;
import org.igv.ui.util.download.Downloader;
import org.igv.util.FileUtils;
import org.igv.util.HttpUtils;
import org.json.JSONObject;

import java.io.BufferedWriter;
import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.lang.reflect.Field;
import java.net.MalformedURLException;
import java.net.URL;
import java.util.*;

/**
 * Class of static functions for managing genome downloads
 */
public class GenomeDownloadUtils {

    private static Logger log = LogManager.getLogger(GenomeDownloadUtils.class);

    public static boolean isAnnotationsDownloadable(String path) {
        return path.endsWith(".json");
    }

    public static boolean isSequenceDownloadable(String genomePath) {
        if (genomePath != null && genomePath.endsWith(".json")) {
            try {
                String jsonString = FileUtils.getContents(genomePath);
                GenomeConfig genomeConfig = GenomeConfig.fromJson(jsonString);
                String sequenceURL = genomeConfig.twoBitURL;
                if (sequenceURL == null) {
                    sequenceURL = genomeConfig.fastaURL;
                }
                return isRemoteURL(sequenceURL); // && !disallowedBuckets.stream().anyMatch(sequenceURL::contains);

            } catch (IOException e) {
                log.error("Error fetching genome json " + genomePath);
            }
        }
        return false;

    }

    public static File downloadGenome(GenomeConfig genomeConfig, boolean downloadSequence, boolean downloadAnnotations) throws IOException {

        GenomeConfig config = genomeConfig.copy();

        // The directory for the data files (sequence and annotations).  It is created only if something is to be
        // downloaded, but is always set, as files from an earlier download are looked for there.
        final File genomeDirectory = DirectoryManager.getGenomeCacheDirectory();
        File dataDirectory = new File(genomeDirectory, config.id);

        if (downloadSequence || downloadAnnotations) {
            if (dataDirectory.exists()) {
                if (!dataDirectory.isDirectory()) {
                    throw new RuntimeException("Error downloading genome. " + dataDirectory.getAbsolutePath() + " exists and is not a directory.");
                }
            } else {
                if (!dataDirectory.mkdir()) {
                    throw new RuntimeException("Error downloading genome.  Could not create directory: " + dataDirectory.getAbsolutePath());
                }
            }
        }

        String relativeDataDirectory = config.id + "/";

        if (config.twoBitURL != null) {

            URL url = new URL(config.twoBitURL);
            File localFile;
            if (downloadSequence) {
                localFile = download(url, dataDirectory);
            } else {
                localFile = constructLocalFile(url, dataDirectory);  // It might be there from previous downloads
            }
            if (localFile.exists()) {
                config.twoBitURL = (relativeDataDirectory + localFile.getName());
                // Null out urls not needed for .2bit sequences.
                config.fastaURL = (null);
                config.indexURL = (null);
                config.gziIndexURL = (null);
                config.twoBitBptURL = (null);  // Not needed for local .2bit files
            }
            downloadAndUpdateConfig(downloadSequence, new String[]{"twoBitAmbiguityURL"}, config, dataDirectory, relativeDataDirectory, true);
        } else if (config.fastaURL != null) {

            String[] fastaFields = {"fastaURL", "indexURL", "gziIndexURL", "compressedIndexURL"};
            downloadAndUpdateConfig(downloadSequence, fastaFields, config, dataDirectory, relativeDataDirectory, true);

        } else {
            throw new RuntimeException("Sequence for genome " + config.getName() + " is not downloadable.");
        }

        String[] annotationFields = {"chromAliasBbURL", "cytobandURL", "cytobandBbURL", "aliasURL", "chromSizesURL"};
        downloadAndUpdateConfig(downloadAnnotations, annotationFields, config, dataDirectory, relativeDataDirectory, false);

        List<TrackConfig> trackConfigs = config.getTrackConfigs();
        if (trackConfigs != null) {
            String[] trackFields = {"url", "indexURL", "trixURL"};
            for (TrackConfig trackConfig : trackConfigs) {
                downloadAndUpdateConfig(downloadAnnotations, trackFields, trackConfig, dataDirectory, relativeDataDirectory, false);
            }

        }

        return saveLocalGenome(config);
    }

    private static void downloadAndUpdateConfig(
            boolean downloadData,
            String[] fields,
            Object config,
            File dataDirectory,
            String relativeDataDirectory,
            boolean useLocalCache) {
        for (String f : fields) {
            try {
                Field field = config.getClass().getDeclaredField(f);
                field.setAccessible(true);
                Object urlField = field.get(config);
                if (urlField != null) {
                    File localFile = null;
                    URL url = new URL(urlField.toString());
                    if (downloadData) {
                        localFile = download(url, dataDirectory);
                    } else if (useLocalCache) {
                        localFile = constructLocalFile(url, dataDirectory);   // It might be there from previous downloads
                    }
                    if (localFile != null && localFile.exists()) {
                        field.set(config, relativeDataDirectory + localFile.getName());
                    }
                    if (downloadData && "trixURL".equals(f)) {
                        downloadTrixIndex(urlField.toString(), dataDirectory);
                    }
                }
            } catch (Exception e) {
                log.error(e);
            }
        }
    }

    /**
     * Attempt to download the secondary index ("ixx") file associated with a trix ("ix") file.  The ixx file is not
     * referenced in the genome configuration, its location is inferred by convention -- replace the "ix" extension
     * with "ixx".  Since this is a guess, failure to find the file is not an error.
     *
     * @param trixURL       URL of the trix (".ix") file
     * @param dataDirectory directory the trix file was downloaded to
     */
    private static void downloadTrixIndex(String trixURL, File dataDirectory) {
        if (!trixURL.endsWith(".ix")) {
            return;
        }
        String ixxURL = trixURL + "x";
        try {
            if (HttpUtils.getInstance().resourceAvailable(ixxURL)) {
                download(new URL(ixxURL), dataDirectory);
            }
        } catch (Exception e) {
            log.warn("Error downloading trix index " + ixxURL, e);
        }
    }

    /**
     * Save the genome definition as a json file in the genome directory.
     *
     * @param genomeConfig
     * @return
     * @throws IOException
     */
    public static File saveLocalGenome(GenomeConfig genomeConfig) throws IOException {
        File localFile = getLocalGenomeFile(genomeConfig.id);
        log.info("Saving " + localFile.getAbsolutePath());
        try (BufferedWriter writer = new BufferedWriter(new FileWriter(localFile))) {
            JSONObject jsonObject = genomeConfig.toJSON();
            writer.write(jsonObject.toString(4)); // Pretty print with 4-space indentation
        }
        return localFile;
    }

    private static File getLocalGenomeFile(String id) {
        String sanitizedId = id.replaceAll("[^a-zA-Z0-9-_]", "_");
        return new File(DirectoryManager.getGenomeCacheDirectory(), sanitizedId + ".json");
    }

    /**
     * Save the default annotation tracks of a genome.  If the genome has a definition in the genome directory that
     * definition is read, given the tracks, and written back, so nothing else in it changes.  Its hidden tracks,
     * which are not annotation tracks, are kept.  The definition in
     * memory is not written in its place, it might be a copy from another source such as a session.  If the genome
     * has no definition in the genome directory, or it cannot be read, the one in memory is saved.
     *
     * @param genomeConfig the definition in memory, with the tracks to save
     */
    public static File saveLocalGenomeTracks(GenomeConfig genomeConfig) throws IOException {
        File localFile = getLocalGenomeFile(genomeConfig.id);
        if (!localFile.exists()) {
            return saveLocalGenome(genomeConfig);
        }
        GenomeConfig localConfig;
        try {
            localConfig = GenomeConfig.fromJson(FileUtils.getContents(localFile.getAbsolutePath()));
        } catch (Exception e) {
            log.error("Error reading " + localFile.getAbsolutePath() + ".  It will be replaced.", e);
            return saveLocalGenome(genomeConfig);
        }
        List<TrackConfig> tracks = new ArrayList<>();
        if (genomeConfig.getTrackConfigs() != null) {
            for (TrackConfig trackConfig : genomeConfig.getTrackConfigs()) {
                if (trackConfig.hidden == null || !trackConfig.hidden) {
                    tracks.add(trackConfig);
                }
            }
        }
        if (localConfig.getTrackConfigs() != null) {
            for (TrackConfig trackConfig : localConfig.getTrackConfigs()) {
                if (trackConfig.hidden != null && trackConfig.hidden) {
                    tracks.add(trackConfig);
                }
            }
        }
        localConfig.setTracks(tracks);
        return saveLocalGenome(localConfig);
    }

    public static File constructLocalFile(URL url, File directory) {
        String path = url.getPath();
        int idx = path.lastIndexOf('/');
        String filename = idx < 0 ? path : path.substring(idx + 1);
        return new File(directory, filename);
    }

    private static File download(URL url, File directory) throws MalformedURLException {

        File localFile = constructLocalFile(url, directory);

        boolean success = Downloader.download(url, localFile, IGV.getInstance().getMainFrame());
        if (!success) {
            throw new RuntimeException("Download canceled");
        }
        return localFile;
    }

    private static boolean isRemoteURL(String url) {
        return url.startsWith("http://") || url.startsWith("https://");
    }

    static Set<String> disallowedBuckets = new HashSet<>(Arrays.asList(
            "igv.org.genomes",
            "igv-genepattern-org",
            "igv.broadinstitute.org"));

}
