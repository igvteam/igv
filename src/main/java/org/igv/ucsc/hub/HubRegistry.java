package org.igv.ucsc.hub;

import org.igv.DirectoryManager;
import org.igv.Globals;
import org.igv.feature.genome.HostedGenomes;
import org.igv.feature.genome.load.GenomeConfig;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.prefs.Constants;
import org.igv.prefs.PreferencesManager;
import org.igv.ui.util.MessageUtils;
import org.igv.util.HttpUtils;
import org.igv.util.ParsingUtils;

import java.io.*;
import java.net.URL;
import java.util.*;
import java.util.concurrent.CompletableFuture;
import java.util.concurrent.CompletionException;
import java.util.concurrent.TimeUnit;
import java.util.stream.Collectors;

public class HubRegistry {

    public static final String UCSC_REST_PUBLICHUBS = "https://api.genome.ucsc.edu/list/publicHubs";
    public static final String BACKUP_HUBS_URL = "https://raw.githubusercontent.com/igvteam/igv-data/refs/heads/main/genomes/hubs/publicHubs.json";


    private static Logger log = LogManager.getLogger(HubRegistry.class);


    private static List<HubDescriptor> selectedHubDescriptors = null;
    private static List<HubDescriptor> ucscPublicHubDescriptors = null;
    private static List<HubDescriptor> allHubDescriptors = null;

    private static Map<String, List<HubDescriptor>> allHubsMap = null;
    private static Map<String, List<HubDescriptor>> selectedHubsMap = null;

    // Hub urls keyed by genome ID, from the genome hub table
    private static Map<String, List<String>> genomeHubUrls = null;

    // A failure to load the table is reported to the user once
    private static boolean genomeHubTableErrorShown = false;

    // Time allowed for fetching the table
    private static final long GENOME_HUB_TABLE_BUDGET_SECONDS = 20;

    // After a failure the table is not fetched again until this time, ms since the epoch
    private static long genomeHubTableRetryTime = 0;
    private static final long GENOME_HUB_TABLE_RETRY_INTERVAL = 5 * 60 * 1000;

    private HubRegistry() {
        // Private constructor to prevent instantiation
    }

    /**
     * Load the genome hub table for a genome that is being loaded, if that has not been done.  This is the only
     * place the table is fetched.
     * <p>
     * The table only lists IGV hosted genomes, so it is fetched only for one.  The fetch is given a limited time,
     * so that an unresponsive server cannot hold up the genome.  A failure is reported to the user once, logged
     * after that, and not tried again for a while.  The table is not fetched by unit tests or headless tools, and a
     * blank url in preferences means there is no table.
     *
     * @param genomeId the ID of the genome being loaded
     */
    public static void loadGenomeHubTable(String genomeId) {
        if (Globals.isTesting() || Globals.isHeadless()) {
            return;
        }
        synchronized (HubRegistry.class) {
            if (genomeHubUrls != null || System.currentTimeMillis() < genomeHubTableRetryTime) {
                return;
            }
        }
        String path = PreferencesManager.getPreferences().get(Constants.AUXILLARY_HUBS_URL);
        if (path == null || path.isBlank()) {
            synchronized (HubRegistry.class) {
                genomeHubUrls = new HashMap<>();
            }
            return;
        }
        // If the hosted genome list cannot be read, as when offline, the genome is not known to be hosted
        if (HostedGenomes.getIGVGenomeListItem(genomeId) == null) {
            return;
        }

        // The fetch is done outside the lock, so that readers of the table are not held up by a slow server
        Map<String, List<String>> table = null;
        CompletableFuture<Map<String, List<String>>> future = CompletableFuture.supplyAsync(() -> {
            try {
                return parseGenomeHubTable(path);
            } catch (IOException e) {
                throw new CompletionException(e);
            }
        });
        try {
            table = future.get(GENOME_HUB_TABLE_BUDGET_SECONDS, TimeUnit.SECONDS);
        } catch (Exception e) {
            future.cancel(true);
            log.error("Error loading genome hub table " + path, e);
        }

        boolean showError = false;
        synchronized (HubRegistry.class) {
            if (table != null) {
                genomeHubUrls = table;
            } else {
                genomeHubTableRetryTime = System.currentTimeMillis() + GENOME_HUB_TABLE_RETRY_INTERVAL;
                if (!genomeHubTableErrorShown) {
                    genomeHubTableErrorShown = true;
                    showError = true;
                }
            }
        }
        if (showError) {
            MessageUtils.showMessage("The list of track hubs for hosted genomes could not be loaded from " + path +
                    ".  Some track hubs might be missing from the Tracks menu.  Loading will be tried again later.");
        }
    }

    /**
     * Return the hub urls listed for a genome in the genome hub table, or an empty list if there are none or the
     * table has not been loaded.  Does not fetch the table.
     *
     * @param genomeId
     * @return hub urls
     */
    public static synchronized List<String> getGenomeHubUrls(String genomeId) {
        List<String> urls = genomeId == null || genomeHubUrls == null ? null : genomeHubUrls.get(genomeId);
        return urls == null ? Collections.emptyList() : urls;
    }

    /**
     * Return the url of a genome's annotation hub, the hub its default annotation tracks are selected from, or null
     * if it has none.  This is the "annotationHub" of its definition.  A definition without one, such as a genome
     * created from a hub, follows the older convention that the first hub it declares is the annotation hub.
     */
    public static String getAnnotationHubUrl(GenomeConfig config) {
        if (config.annotationHub != null) {
            return config.annotationHub;
        }
        List<String> hubs = config.getHubs();
        return hubs == null || hubs.isEmpty() ? null : hubs.get(0);
    }

    /**
     * Return the hub urls for a genome definition: its annotation hub, those listed for its ID in the genome hub
     * table, then any others the definition declares.  A hub that appears more than once is listed once.
     */
    public static List<String> getHubUrls(GenomeConfig config) {
        List<String> hubUrls = new ArrayList<>();
        String annotationHub = getAnnotationHubUrl(config);
        if (annotationHub != null) {
            hubUrls.add(annotationHub);
        }
        for (String url : getGenomeHubUrls(config.id)) {
            if (!containsHub(hubUrls, url)) {
                hubUrls.add(url);
            }
        }
        if (config.getHubs() != null) {
            for (String url : config.getHubs()) {
                if (!containsHub(hubUrls, url)) {
                    hubUrls.add(url);
                }
            }
        }
        return hubUrls;
    }

    /**
     * Return true if the list has the hub.  Urls that differ only in "http" versus "https", or in a trailing
     * slash, are the same hub.
     */
    public static boolean containsHub(Collection<String> hubUrls, String url) {
        String key = hubKey(url);
        for (String hubUrl : hubUrls) {
            if (hubKey(hubUrl).equals(key)) {
                return true;
            }
        }
        return false;
    }

    private static String hubKey(String url) {
        String key = url.trim();
        if (key.startsWith("http://")) {
            key = "https://" + key.substring("http://".length());
        }
        return key.endsWith("/") ? key.substring(0, key.length() - 1) : key;
    }

    /**
     * Parse a genome hub table.  A genome ID is on a line of its own, followed by one hub url per line.  By
     * convention the blocks are separated by a blank line.  Lines starting with "#" are comments.
     * <p>
     * A hub line is recognised as a url or an absolute path, anything else is a genome ID.  So a blank line within
     * a block is harmless, and a genome listed twice has its hubs combined.  A line that is neither, such as an ID
     * with a space in it, is logged and skipped along with the hubs under it.
     *
     * @throws IOException if the file cannot be read, or is not a genome hub table: it starts as html, as a page
     *                     returned by a proxy would, or lists no hubs at all
     */
    static Map<String, List<String>> parseGenomeHubTable(String path) throws IOException {
        Map<String, List<String>> table = new HashMap<>();
        int hubCount = 0;
        boolean firstLine = true;
        try (BufferedReader br = ParsingUtils.openBufferedReader(path)) {
            String line;
            List<String> currentURLList = null;
            while ((line = br.readLine()) != null) {
                line = line.trim();
                if (line.length() == 0 || line.startsWith("#")) {
                    continue;
                }
                if (firstLine && line.startsWith("<")) {
                    throw new IOException("Not a genome hub table: " + path);
                }
                firstLine = false;
                if (line.contains("://") || new File(line).isAbsolute()) {
                    if (currentURLList == null) {
                        log.warn("Genome hub table: skipping hub with no genome: " + line);
                    } else if (!containsHub(currentURLList, line)) {
                        currentURLList.add(line);
                        hubCount++;
                    }
                } else if (line.contains(" ") || line.contains("\t")) {
                    log.warn("Genome hub table: skipping line, not a genome ID or a hub url: " + line);
                    currentURLList = null;
                } else {
                    currentURLList = table.computeIfAbsent(line, k -> new ArrayList<>());
                }
            }
        }
        if (hubCount == 0) {
            throw new IOException("Not a genome hub table, no hubs are listed: " + path);
        }
        return table;
    }

    /**
     * Get all user selected hubs, for all genomes.
     *
     * @return List of HubDescriptor objects
     */
    public static List<HubDescriptor> getSelectedHubs() {
        if (selectedHubDescriptors == null) {
            selectedHubDescriptors = readSelectedHubs();
        }
        return selectedHubDescriptors;
    }

    public static List<HubDescriptor> getUcscPublicHubDescriptors() {
        // An empty list means the fetch failed; it is not cached, so a later call can retry.  The derived lists are
        // reset so they are rebuilt from the new result.
        if (ucscPublicHubDescriptors == null || ucscPublicHubDescriptors.isEmpty()) {
            ucscPublicHubDescriptors = loadUCSCDescriptors();
            allHubDescriptors = null;
            allHubsMap = null;
        }
        return ucscPublicHubDescriptors;
    }

    /**
     * Get all hubs (UCSC public + user selected), for all genomes.  User selected hubs not in the UCSC list are
     * listed first.
     *
     * @return List of HubDescriptor objects
     */
    public static List<HubDescriptor> getAllHubs() {
        if (allHubDescriptors == null) {
            allHubDescriptors = new ArrayList<>(getUcscPublicHubDescriptors());

            // Add user-selected hubs not already in the list
            Set<String> existingUrls = allHubDescriptors.stream()
                    .map(HubDescriptor::getUrl)
                    .collect(Collectors.toSet());
            List<HubDescriptor> hubsToAdd = getSelectedHubs().stream()
                    .filter(hub -> !existingUrls.contains(hub.getUrl()))
                    .collect(Collectors.toList());
            allHubDescriptors.addAll(0, hubsToAdd);
        }
        return allHubDescriptors;
    }

    /**
     * Get all hubs (UCSC public + user selected) for a specific genome.
     *
     * @param ucscID  -- The UCSC genome ID, which may be different from the IGV genome ID.   For example hg38-1kg => hg38
     * @return List of HubDescriptor objects
     */
    public static List<HubDescriptor> getAllHubsForGenome(String ucscID) {
        if (allHubsMap == null) {
            // Build the map of hubs by genome
            allHubsMap = getAllHubs().stream()
                    .flatMap(hub -> Arrays.stream(hub.getDbList().split(","))
                            .map(db -> Map.entry(db.trim(), hub)))
                    .collect(Collectors.groupingBy(
                            Map.Entry::getKey,
                            Collectors.mapping(Map.Entry::getValue, Collectors.toList())
                    ));
        }

        return hubsForGenome(allHubsMap, ucscID);
    }


    /**
     * Get all user selected hubs for a specific genome.
     *
     * @param ucscID  -- The UCSC genome ID, which may be different from the IGV genome ID.   For example hg38-1kg => hg38
     * @return List of HubDescriptor objects
     */
    public static List<HubDescriptor> getSelectedHubsForGenome(String ucscID) {
        if (selectedHubsMap == null) {
            selectedHubsMap = getSelectedHubs().stream()
                    .flatMap(hub -> Arrays.stream(hub.getDbList().split(","))
                            .map(db -> Map.entry(db.trim(), hub)))
                    .collect(Collectors.groupingBy(
                            Map.Entry::getKey,
                            Collectors.mapping(Map.Entry::getValue, Collectors.toList())
                    ));
        }
        return hubsForGenome(selectedHubsMap, ucscID);
    }

    /**
     * Hubs keyed by the genome's id plus any keyed by its other name: the GenArk accession for a UCSC name, or the
     * UCSC name for an accession (a genome created from GenArk keeps the accession as its id).
     */
    private static List<HubDescriptor> hubsForGenome(Map<String, List<HubDescriptor>> map, String ucscID) {
        List<HubDescriptor> hubs = new ArrayList<>(map.getOrDefault(ucscID, Collections.emptyList()));
        String alias = Hub.getGenomeAlias(ucscID);
        if (alias == null) {
            alias = Hub.getUcscIdForAlias(ucscID);
        }
        if (alias != null) {
            for (HubDescriptor hub : map.getOrDefault(alias, Collections.emptyList())) {
                if (!hubs.contains(hub)) {
                    hubs.add(hub);
                }
            }
        }
        return hubs;
    }

    public static void addUserHub(Hub hub) {
        List<HubDescriptor> selected = getSelectedHubs();
        if (selected.stream().anyMatch(hd -> hd.getUrl().equals(hub.getUrl()))) {
            return;
        }
        selected.add(hub.getDescriptor());
        writeSelectedHubs();

        // Reset the maps so they will be rebuilt on next access
        selectedHubsMap = null;
        allHubsMap = null;
        allHubDescriptors = null;
    }


    /**
     * Replace the list of selected hubs with the provided list. This is called from the selection dialog
     *
     * @param hubDescriptors
     */
    public static void setSelectedHubs(List<HubDescriptor> hubDescriptors) {
        selectedHubDescriptors = new ArrayList<>(hubDescriptors);
        writeSelectedHubs();

        // Reset the maps so they will be rebuilt on next access
        selectedHubsMap = null;
        allHubsMap = null;
        allHubDescriptors = null;
    }

    private static void writeSelectedHubs() {
        File file = new File(DirectoryManager.getIgvDirectory(), "hubs.txt");
        try (PrintWriter writer = new PrintWriter(file)) {
            // Write header
            writer.println("hubUrl\tshortLabel\tlongLabel\tdbList\tdescriptionUrl");

            // Write each hub descriptor
            for (HubDescriptor hub : selectedHubDescriptors) {
                writer.printf("%s\t%s\t%s\t%s\t%s%n",
                        hub.getUrl(),
                        hub.getShortLabel(),
                        hub.getLongLabel(),
                        hub.getDbList(),
                        hub.getDescriptionUrl());
            }
        } catch (IOException e) {
            log.error("Error writing selected hubs to file", e);
        }
    }

    /**
     * Read the list of user selected hubs from a file.  These can include hubs selected from the UCSC list
     * as well as hubs added directly by URL.
     *
     * @return List of HubDescriptor objects
     */
    private static List<HubDescriptor> readSelectedHubs() {
        selectedHubDescriptors = new ArrayList<>();
        File file = new File(DirectoryManager.getIgvDirectory(), "hubs.txt");

        if (file.exists()) {
            try (BufferedReader reader = new BufferedReader(new InputStreamReader(new FileInputStream(file)))) {
                // Skip the header line
                String line = reader.readLine();

                // Read each line and create HubDescriptor objects
                while ((line = reader.readLine()) != null) {
                    String[] fields = line.split("\t");
                    if (fields.length == 5) {
                        String url = fields[0];
                        String shortLabel = fields[1];
                        String longLabel = fields[2];
                        String dbList = fields[3];
                        String descriptionUrl = fields[4];
                        selectedHubDescriptors.add(new HubDescriptor(url, shortLabel, longLabel, dbList, descriptionUrl));
                    }
                }
            } catch (IOException e) {
                log.error("Error reading selected hubs from file", e);
            }
        }

        return selectedHubDescriptors;
    }


    /**
     * Load UCSC hub descriptors from the UCSC API URL.
     *
     * @return List of HubDescriptor objects
     */
    public static List<HubDescriptor> loadUCSCDescriptors() {
        List<HubDescriptor> hubDescriptors = new ArrayList<>();
        org.json.JSONObject jsonResponse = fetchJsonResponse(UCSC_REST_PUBLICHUBS, BACKUP_HUBS_URL);

        if (jsonResponse != null) {
            org.json.JSONArray hubArray = jsonResponse.optJSONArray("publicHubs");
            if (hubArray != null) {
                for (int i = 0; i < hubArray.length(); i++) {
                    org.json.JSONObject hub = hubArray.getJSONObject(i);
                    hubDescriptors.add(new HubDescriptor(
                            hub.optString("hubUrl"),
                            hub.optString("shortLabel"),
                            hub.optString("longLabel"),
                            hub.optString("dbList"),
                            hub.optString("descriptionUrl")
                    ));
                }
            }
        }
        return hubDescriptors;
    }

    private static org.json.JSONObject fetchJsonResponse(String primaryUrl, String backupUrl) {
        try {
            String jsonString = HttpUtils.getInstance().getContentsAsJSON(new URL(primaryUrl));
            return new org.json.JSONObject(jsonString);
        } catch (Exception e) {
            log.error("Failed to load public hub list from " + primaryUrl, e);
            try {
                String jsonString = HttpUtils.getInstance().getContentsAsJSON(new URL(backupUrl));
                return new org.json.JSONObject(jsonString);
            } catch (IOException ex) {
                log.error("Failed to load public hub list from " + backupUrl, ex);
            }
        }
        return null;
    }

}

