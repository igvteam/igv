/*
 * Genome.java
 *
 * Created on November 9, 2007, 9:05 AM
 *
 * To change this template, choose Tools | Template Manager
 * and open the template in the editor.
 */
package org.igv.feature.genome;

import htsjdk.tribble.CloseableTribbleIterator;
import htsjdk.tribble.Feature;
import htsjdk.tribble.FeatureReader;
import htsjdk.tribble.NamedFeature;
import org.apache.commons.math3.stat.StatUtils;
import org.igv.Globals;
import org.igv.feature.*;
import org.igv.feature.genome.fasta.FastaBlockCompressedSequence;
import org.igv.feature.genome.fasta.FastaIndex;
import org.igv.feature.genome.fasta.FastaIndexedSequence;
import org.igv.feature.genome.fasta.FastaNonIndexedSequence;
import org.igv.feature.genome.load.ChromSizesParser;
import org.igv.feature.genome.load.GenomeConfig;
import org.igv.feature.genome.load.TrackConfig;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.track.FeatureTrack;
import org.igv.track.TribbleFeatureSource;
import org.igv.ucsc.bb.BBFeatureSource;
import org.igv.ucsc.bb.BBFile;
import org.igv.ucsc.hub.Hub;
import org.igv.ucsc.hub.HubDescriptor;
import org.igv.ucsc.hub.HubParser;
import org.igv.ucsc.hub.HubRegistry;
import org.igv.ucsc.hub.MergedHub;
import org.igv.ucsc.twobit.TwoBitSequence;
import org.igv.util.FileUtils;
import org.igv.util.HttpUtils;
import org.igv.util.ResourceLocator;
import org.igv.util.liftover.Liftover;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.net.URL;
import java.util.*;

/**
 * Simple model of a genome.  Keeps an ordered list of Chromosomes, an alias table, and genome position offsets
 * for each chromosome to support a whole-genome view.
 */
public class Genome {

    private static final int MAX_WHOLE_GENOME_LONG = 100;
    private static final Logger log = LogManager.getLogger(Genome.class);
    public static final Genome NULL_GENOME = new Genome("None", List.of(new Chromosome(0, "", 0)));

    // Map some common IGV genome IDs to UCSC equivalents.  Used for BLAT and for matching track hubs, which name
    // genomes by UCSC database name.
    private static final Map<String, String> ucsdIDMap = Map.of(
            "1kg_ref", "hg18",
            "1kg_v37", "hg19",
            "b37", "hg19",
            "GRCh37", "hg19",
            "GRCh38", "hg38",
            "GRCm38", "mm10",
            "GRCm39", "mm39",
            "T2T-CHM13v2.0", "hs1"
    );

    private final String id;
    private final String displayName;

    private final Map<String, Chromosome> chromosomeMap;
    private final Map<String, Long> cumulativeOffsets = new HashMap<>();
    private final Sequence sequence;
    private final List<HubDescriptor> trackHubs;
    private final List<HubDescriptor> annotationHubs = new ArrayList<>();   // The trackHubs that are annotation hubs

    // Urls of hubs declared by the genome that could not be loaded.  Tracked so they can be reported in the UI.
    private final List<String> failedTrackHubs = new ArrayList<>();

    private long nominalLength = -1;
    private List<String> chromosomeNames;
    private List<String> longChromosomeNames;
    private Map<String, String> chrAliasCache = new HashMap<>();
    private ChromAliasSource chromAliasSource;
    private FeatureTrack geneTrack;
    private String species;
    private String ucscID;
    private String blatDB;
    private List<ResourceLocator> annotationResources;
    private List<ResourceLocator> hiddenTracks;
    private boolean showWholeGenomeView = true;
    private Map<String, Liftover> liftoverMap;
    private CytobandSource cytobandSource;
    private String homeChromosome;
    private String defaultPos;
    private String nameSet;
    private MergedHub annotationHub;    // Loaded on demand
    private GenomeConfig config;
    private FeatureDB featureDB;
    private BBFeatureSource maneFeatureSource;
    private BBFeatureSource rsDBFeatureSource;
    private BBFeatureSource refseqDiffFeatureSource;

    public Genome(GenomeConfig config) throws IOException {
        this.config = config;
        id = config.id;
        displayName = config.getName();
        nameSet = config.nameSet != null ? config.nameSet : "ucsc";
        trackHubs = new ArrayList<>();
        featureDB = new FeatureDB();

        //Collections.synchronizedSortedSet(new TreeSet<>((o1, o2) -> o1.getOrder()  - o2.getOrder()));
        ucscID = config.ucscID == null ? toUCSCId(id) : config.ucscID;
        blatDB = (config.blatDB != null) ? config.blatDB : ucscID;
        defaultPos = config.defaultPos;

        // Load the sequence object.  Some configurations will specify both 2bit and fasta references.  The 2 bit
        // has preference but the fasta index might still be read for chromosome information.
        Sequence uncachedSequence;
        if (config.getSequence() != null) {
            // Genbank sequences are read directly into memory and referenced by the "sequence" object
            uncachedSequence = config.getSequence();
        } else if (config.twoBitURL != null) {
            TwoBitSequence twoBitSequence = new TwoBitSequence(config.twoBitURL, config.twoBitBptURL, config.twoBitAmbiguityURL);
            twoBitSequence.loadBundledAmbiguityTable(id);
            uncachedSequence = twoBitSequence;
        } else if (config.fastaURL != null) {
            String fastaPath = config.fastaURL;
            String indexPath = config.indexURL;
            String gziIndexPath = config.gziIndexURL;   // Synonyms
            uncachedSequence = !config.indexed ? new FastaNonIndexedSequence(fastaPath) :
                    fastaPath.endsWith(".gz") ?
                    new FastaBlockCompressedSequence(fastaPath, gziIndexPath, indexPath) :
                    new FastaIndexedSequence(fastaPath, indexPath);
        } else {
            throw new RuntimeException("Genomes require either a .2bit or fasta reference ");
        }
        sequence = new SequenceWrapper(uncachedSequence);

        // Search for chromosomes.  Chromosome names are required to support the chromosome pulldown, names and
        // lengths are required to support whole genome view.  Both can be obtained from fasta index files, but
        // for .2bit sequences a 'chromSizes" file is required.  If not supplied the chr pulldown and wg view are disabled.
        List<Chromosome> chromosomeList = null;
        if (config.chromSizesURL != null) {
            if (fileSizeIsOk(config.chromSizesURL, 10_000_000)) {
                long t0 = System.currentTimeMillis();
                chromosomeList = ChromSizesParser.parse(config.chromSizesURL);
                long dt = System.currentTimeMillis() - t0;
            }
        }

        if (chromosomeList == null) {
            if (sequence != null && sequence.hasChromosomes()) {
                chromosomeList = sequence.getChromosomes();
            } else if (config.indexURL != null) {
                try {
                    // If chromosome info is not otherwise available try to parse the fasta index, if available.  This
                    // situation can occur if a twoBitURL is defined but chromSizes is not.
                    FastaIndex index = new FastaIndex(config.indexURL);
                    chromosomeList = index.getChromosomes();
                } catch (IOException e) {
                    log.error("Error loading fasta index", e);
                }
            }
        }

        // If ordered list of chromosome names is specified, use it for the whole genome view, and to prepopulate the
        // ordered list of chromosome names.
        this.chromosomeNames = new ArrayList<>();
        Set<String> ordered = new HashSet<>();
        if (config.getChromosomeOrder() != null) {
            this.longChromosomeNames = Arrays.asList(config.getChromosomeOrder());
            this.chromosomeNames.addAll(this.longChromosomeNames);
            ordered.addAll(this.longChromosomeNames);
        }

        // If we have chromosome length information pre-populate the chromosome cache.
        this.chromosomeMap = new HashMap<>();
        if (chromosomeList != null) {
            for (Chromosome c : chromosomeList) {
                this.chromosomeMap.put(c.getName(), c);
                if (!ordered.contains(c.getName())) {
                    this.chromosomeNames.add(c.getName());
                }
            }
            // If whole genome chromosomes are not explicitly specified try to infer them.
            if (this.longChromosomeNames == null && config.wholeGenomeView) {
                this.longChromosomeNames = computeLongChromosomeNames();
            }
        } else {
            // No chromosome list.  Try to fetch chromosome names from the sequence
            if (this.chromosomeNames.isEmpty() && sequence != null) {
                this.chromosomeNames = sequence.getChromosomeNames();
            }
        }

        // Whole genome view is enabled by default if we have the chromosome information amd the
        // number of chromosomes is not too large
        showWholeGenomeView = config.wholeGenomeView &&
                chromosomeList != null &&
                chromosomeList.size() > 1 &&
                longChromosomeNames.size() <= MAX_WHOLE_GENOME_LONG;

        // Cytobands.
        if (config.getCytobands() != null) {
            cytobandSource = new CytobandMap(config.getCytobands());    // Directly supplied, from .genome file
        } else if (config.cytobandBbURL != null) {
            // The cytoband BB file can be enormous if there are many chromosomes, and is usually not informative in that case
            if (fileSizeIsOk(config.cytobandBbURL, 1_000_000)) {
                cytobandSource = new CytobandSourceBB(config.cytobandBbURL, this);
            }
        }
        if (cytobandSource == null && config.cytobandURL != null) {
            if (fileSizeIsOk(config.cytobandURL, 100_000)) {
                cytobandSource = new CytobandMap(config.cytobandURL);
            }
        }

        // Chromosome aliases
        if (config.aliasURL != null) {
            chromAliasSource = (new ChromAliasFile(config.aliasURL, chromosomeNames));
        } else if (config.chromAliasBbURL != null) {
            if (fileSizeIsOk(config.chromAliasBbURL, 1_000_000)) {
                chromAliasSource = (new ChromAliasBB(config.chromAliasBbURL, this));
                if (chromosomeNames != null && !chromosomeNames.isEmpty()) {
                    ((ChromAliasBB) chromAliasSource).preload(chromosomeNames);
                }
            }
        }

        if (chromAliasSource == null) {
            nameSet = null;
            if (chromosomeNames != null) {
                chromAliasSource = (new ChromAliasDefaults(id, chromosomeNames));
            }
        }

        if (config.getChromAliases() != null) {
            addChrAliases(config.getChromAliases());
        }

        // Set the default position.
        if (showWholeGenomeView) {
            homeChromosome = Globals.CHR_ALL;
        } else if (config.defaultPos != null) {
            int idx = config.defaultPos.indexOf(":");
            homeChromosome = idx > 0 ? config.defaultPos.substring(0, idx) : config.defaultPos;
        } else if (this.chromosomeNames != null && this.chromosomeNames.size() > 0) {
            homeChromosome = this.chromosomeNames.get(0);
        } else {
            // TODO -- no place to go
        }

        // The genome's hubs are its annotation hubs, those listed for it in the genome hub table, and any others its
        // definition declares.
        HubRegistry.loadGenomeHubTable(config.id);
        List<String> hubUrls = HubRegistry.getHubUrls(config);
        if (!hubUrls.isEmpty()) {
            // Only the descriptors, for the menus.  Hubs can be very large, they are loaded when first used.
            HubParser.HubLoadResult<HubDescriptor> hubLoadResult = HubParser.loadDescriptors(hubUrls);
            trackHubs.addAll(hubLoadResult.hubs());
            failedTrackHubs.addAll(hubLoadResult.failedUrls());
            List<String> annotationHubUrls = HubRegistry.getAnnotationHubUrls(config);
            trackHubs.stream().filter(hub -> annotationHubUrls.contains(hub.getUrl())).forEach(annotationHubs::add);
            HubParser.showFailedHubsWarning(failedTrackHubs.stream().filter(annotationHubUrls::contains).filter(HubParser.warnedUrls::add).toList());
        }

        addTracks(config);
    }


    /**
     * Alternate constructor for defining a minimal genome, usually from parsing a chrom.sizes file.  Used to
     * create mock genomes for igvtools and for testing.
     *
     * @param id
     * @param chromosomes
     */
    public Genome(String id, List<Chromosome> chromosomes) {
        this.id = id;
        this.displayName = id;
        this.chrAliasCache = new HashMap<>();
        this.sequence = null;

        chromosomeNames = new ArrayList<>(chromosomes.size());
        chromosomeMap = new LinkedHashMap<>(chromosomes.size());
        for (Chromosome chromosome : chromosomes) {
            chromosomeNames.add(chromosome.getName());
            chromosomeMap.put(chromosome.getName(), chromosome);
        }
        this.longChromosomeNames = computeLongChromosomeNames();
        this.homeChromosome = this.longChromosomeNames.size() > 1 ? Globals.CHR_ALL : chromosomeNames.get(0);
        this.chromAliasSource = (new ChromAliasDefaults(id, chromosomeNames));
        this.trackHubs = new ArrayList<>();
        this.featureDB = new FeatureDB();
    }

    private void addTracks(GenomeConfig config) {
        // Tracks and hidden tracks
        ArrayList<ResourceLocator> tracks = new ArrayList<>();
        ArrayList<ResourceLocator> hiddenTracks = new ArrayList<>();

        List<TrackConfig> trackConfigs = config.getTrackConfigs();

        if (trackConfigs != null) {

            trackConfigs.forEach((TrackConfig trackConfig) -> {
                ResourceLocator res = ResourceLocator.fromTrackConfig(trackConfig);
                Boolean hidden = trackConfig.hidden;    // Not to be confused with "visible"
                if (hidden != null && hidden) {
                    hiddenTracks.add(res);
                } else {
                    res.setGenomeAnnotation(true);
                    tracks.add(res);
                }

            });
        }

        setAnnotationResources(tracks);

        this.hiddenTracks = hiddenTracks;
        if (hiddenTracks.size() > 0) {
            addToFeatureDB(hiddenTracks, this);
        }
    }

    /**
     * Return the feature search database to its state when the genome was created: cleared, with the features of
     * the hidden tracks loaded again.  Annotation tracks add their features when they are loaded.
     */
    public void resetFeatureDB() {
        featureDB.clearFeatures();
        if (hiddenTracks != null && hiddenTracks.size() > 0) {
            addToFeatureDB(hiddenTracks, this);
        }
    }

    public boolean supportsWholeGenomeView() {
        return showWholeGenomeView;
    }

    /**
     * Return the canonical chromosome name for the (possibly) alias
     *
     * @param str chromosome or alias name
     * @return the canonical chromsoome name -if the chromosome exists.
     */
    public String getCanonicalChrName(String str) {
        if (str == null) {
            return str;
        }

        if (chrAliasCache.containsKey(str)) {
            return chrAliasCache.get(str);
        } else if (chromAliasSource != null) {
            try {
                ChromAlias aliasRecord = chromAliasSource.search(str);

                if (aliasRecord == null && !str.equals(str.toLowerCase())) {
                    aliasRecord = chromAliasSource.search(str.toLowerCase());
                }

                if (aliasRecord != null) {
                    String chr = aliasRecord.getChr();
                    for (String a : aliasRecord.values()) {
                        chrAliasCache.put(a, chr);
                    }
                    chrAliasCache.put(str, chr);  // Usually redundant, but will catch lowercase search case
                    return chr;
                }
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
        }
        return str;
    }

    public String getChromosomeDisplayName(String chr) {
        if (this.nameSet != null && this.chromAliasSource != null) {
            String nm = this.chromAliasSource.getChromosomeAlias(chr, this.nameSet);
            return nm != null ? nm : chr;
        } else {
            return chr;
        }
    }

    @Deprecated
    public boolean isKnownChr(String str) {
        return chrAliasCache.containsKey(str);
    }

    /**
     * Add user-defined chromosome aliases directly to the cache.  The input is a collection of chromosome synonym lists.
     * The directionality is determined by the "true" chromosome names, or if chromosome names are not
     * defined by the first entry in the line.  This is a bit complex since, apparently, we allowed synonym lists
     * that did not include the canonical genome.
     *
     * @param synonymsList
     */
    public void addChrAliases(List<List<String>> synonymsList) {

        if (synonymsList == null) return;

        // Convert names to a set for fast "contains" testing.
        Set<String> chrNameSet = new HashSet<>(chromosomeNames);

        for (List<String> synonyms : synonymsList) {

            // See if there is an existing chrom alias record
            ChromAlias chromAlias = null;
            if (chromAliasSource != null) {
                for (String syn : synonyms) {
                    try {
                        chromAlias = chromAliasSource.search(syn);
                    } catch (IOException e) {
                        log.error("Error searching chromosome alias", e);
                    }
                    if (chromAlias != null) break;
                }
            }

            String chr = null;
            if (chromAlias == null) {
                // Find the chromosome name as used in this genome
                for (String syn : synonyms) {
                    if (chrNameSet.contains(syn)) {
                        chr = syn;
                        break;
                    }
                }
                if (chr == null) {
                    chr = synonyms.get(0);
                }
                chromAlias = new ChromAlias(chr);
            } else {
                chr = chromAlias.getChr();
            }

            // Append the new synonyms to the chromAlias
            int idx = chromAlias.values().size() + 1;
            for (String syn : synonyms) {
                chrAliasCache.put(syn, chr);
                chromAlias.put(String.valueOf(idx++), syn);
            }
            if (chromAliasSource != null) {
                chromAliasSource.add(chromAlias);
            }
        }
    }


    /**
     * Extract the user friendly name from an NCBI accession
     * example: gi|125745044|ref|NC_002229.3|  =>  NC_002229.3
     */
    public static String getNCBIName(String name) {

        String[] tokens = name.split("\\|");
        return tokens[tokens.length - 1];
    }


    /**
     * Return the chromosome name associated with the "home" button,  usually the whole genome chromosome.
     *
     * @return
     */
    public String getHomeChromosome() {
        return homeChromosome;
    }

    public String getDefaultPos() {
        return defaultPos == null ? homeChromosome : defaultPos;
    }

    public Chromosome getChromosome(String name) {
        String chrName = getCanonicalChrName(name);
        if (chromosomeMap.containsKey(chrName)) {
            return chromosomeMap.get(chrName);
        } else if (sequence != null) {
            int length = this.sequence.getChromosomeLength(chrName);
            if (length > 0) {
                int idx = this.chromosomeMap.size();
                Chromosome chromosome = new Chromosome(idx, chrName, length);
                chromosomeMap.put(chrName, chromosome);
                return chromosome;
            }
        }
        return null;
    }


    /**
     * Return the ordered list of chromosome names.
     *
     * @return
     */
    public List<String> getChromosomeNames() {
        return chromosomeNames;
    }


    public Collection<Chromosome> getChromosomes() {
        return chromosomeMap.values();
    }

    public long getCumulativeOffset(String chr) {

        Long cumOffset = cumulativeOffsets.get(chr);
        if (cumOffset == null) {
            long offset = 0;
            for (String c : getLongChromosomeNames()) {
                if (chr.equals(c)) {
                    break;
                }
                offset += getChromosome(c).getLength();
            }
            cumOffset = offset;
            cumulativeOffsets.put(chr, cumOffset);
        }
        return cumOffset;
    }

    /**
     * Covert the chromosome coordinate in basepairs to genome coordinates in kilo-basepairs
     *
     * @param chr
     * @param locationBP
     * @return The overall genome coordinate, in kilo-bp
     */
    public int getGenomeCoordinate(String chr, int locationBP) {
        return (int) ((getCumulativeOffset(chr) + locationBP) / 1000);
    }

    /**
     * Translate a genome coordinate, in kilo-basepairs, to a chromosome & position in basepairs.
     *
     * @param genomeKBP The "genome coordinate" in kilo-basepairs.  This is the distance in kbp from the start of the
     *                  first chromosome.
     * @return the position on the corresponding chromosome
     */
    public ChromosomeCoordinate getChromosomeCoordinate(int genomeKBP) {

        long cumOffset = 0;
        List<String> wgChrNames = getLongChromosomeNames();
        for (String c : wgChrNames) {
            int chrLen = getChromosome(c).getLength();
            if ((cumOffset + chrLen) / 1000 > genomeKBP) {
                int bp = (int) (genomeKBP * 1000 - cumOffset);
                return new ChromosomeCoordinate(c, bp);
            }
            cumOffset += chrLen;
        }


        String c = wgChrNames.getLast();
        int bp = (int) (genomeKBP - cumOffset) * 1000;
        return new ChromosomeCoordinate(c, bp);
    }


    public String getId() {
        return id;
    }

    public String getBlatDB() {
        return blatDB == null ? getUCSCId() : blatDB;
    }


    public void setUcscID(String ucscID) {
        this.ucscID = ucscID;
    }

    public String getUCSCId() {
        return ucscID == null ? toUCSCId(id) : ucscID;
    }

    /**
     * The UCSC database name for an IGV genome id: GRC and 1kg names map to their UCSC equivalents (GRCh38 -> hg38),
     * anything else is returned as is.
     */
    public static String toUCSCId(String id) {
        return ucsdIDMap.getOrDefault(id, id);
    }

    public String getSpecies() {
        if (species == null) {
            species = Genome.getSpeciesForID(getUCSCId());
        }
        return species;
    }

    public String getNextChrName(String chr) {
        List<String> chrList = getChromosomeNames();
        for (int i = 0; i < chrList.size() - 1; i++) {
            if (chrList.get(i).equals(chr)) {
                return chrList.get(i + 1);
            }
        }
        return null;
    }

    public String getPrevChrName(String chr) {
        List<String> chrList = getChromosomeNames();
        for (int i = chrList.size() - 1; i > 0; i--) {
            if (chrList.get(i).equals(chr)) {
                return chrList.get(i - 1);
            }
        }
        return null;
    }

    /**
     * Return the nucleotide sequence on the + strand for the genomic interval.  This method can return null
     * if sequence is not available.
     *
     * @param chr
     * @param start start position in "zero-based" coordinates
     * @param end   end position
     * @return sequence, or null if not available
     * @api
     */

    public byte[] getSequence(String chr, int start, int end) {
        return getSequence(getCanonicalChrName(chr), start, end, true);
    }

    public byte[] getSequence(String chr, int start, int end, boolean useCache) {


        if (sequence == null) {
            return null;
        }

        Chromosome c = getChromosome(chr);
        if (c == null) {
            return null;
        }
        end = Math.min(end, c.getLength());
        if (end <= start) {
            return null;
        }
        return sequence.getSequence(chr, start, end);
    }

    public String getDisplayName() {
        return displayName;
    }

    /**
     * Return the reference base at the given position.
     * */
    public byte getReference(String chr, int pos) {
        return sequence == null ? 0 : sequence.getBase(chr, pos);
    }


    public void setCytobands(LinkedHashMap<String, List<Cytoband>> chrCytoMap) {
        this.cytobandSource = new CytobandMap(chrCytoMap);
    }

    public void setGeneTrack(FeatureTrack geneFeatureTrack) {
        this.geneTrack = geneFeatureTrack;
    }

    /**
     * Return the annotation track associated with this genome.  This is a legacy ".genome" artifact, can return null.
     *
     * @return a FeatureTrack, or null
     */
    public FeatureTrack getGeneTrack() {
        return geneTrack;
    }

    /**
     * Return names of "long" chromosomes relative to a fraction of the median length.  The intent here is to
     * remove small contigs in an otherwise well assembled genome to support a "whole genome" view.  We first sort
     * chromosomes in length order, then look for the first large break in size.
     *
     * @return
     */
    public List<String> getLongChromosomeNames() {
        return longChromosomeNames == null ? Collections.emptyList() : longChromosomeNames;
    }

    public long getWGLength() {

        if (nominalLength < 0) {
            nominalLength = 0;
            for (String chrName : getLongChromosomeNames()) {
                Chromosome chr = getChromosome(chrName);
                nominalLength += chr.getLength();
            }
        }
        return nominalLength;
    }


    // Species mapping to support old style blat servers.  This should not be needed for current IGV releases.
    private static Map<String, String> ucscSpeciesMap;

    private static synchronized String getSpeciesForID(String id) {
        if (ucscSpeciesMap == null) {
            ucscSpeciesMap = new HashMap<>();

            try (InputStream is = Genome.class.getResourceAsStream("speciesMapping.txt")) {

                BufferedReader br = new BufferedReader(new InputStreamReader(is));

                String nextLine;
                while ((nextLine = br.readLine()) != null) {
                    if (nextLine.startsWith("#")) continue;
                    String[] tokens = Globals.tabPattern.split(nextLine);
                    if (tokens.length == 2) {
                        ucscSpeciesMap.put(tokens[0].trim(), tokens[1].trim());
                    } else {
                        log.error("Unexpected number of tokens in species mapping file for line: " + nextLine);
                    }
                }
            } catch (IOException e) {
                log.error("Error reading species mapping table", e);
            }
        }

        for (Map.Entry<String, String> entry : ucscSpeciesMap.entrySet()) {
            if (id.startsWith(entry.getKey())) {
                return entry.getValue();
            }
        }
        return null;
    }

    public void setAnnotationResources(List<ResourceLocator> annotationResources) {
        this.annotationResources = annotationResources;
    }

    public List<ResourceLocator> getAnnotationResources() {
        return annotationResources;
    }

    public Map<String, Liftover> getLiftoverMap() {
        return liftoverMap;
    }

    public void setLiftoverMap(Map<String, Liftover> liftoverMap) {
        this.liftoverMap = liftoverMap;
    }

    public void setChromAliasSource(ChromAliasSource chromAliasSource) {
        this.chromAliasSource = chromAliasSource;
    }

    public ChromAlias getAliasRecord(String chr) throws IOException {
        return chromAliasSource == null ? null : chromAliasSource.search(chr);
    }

    public List<Cytoband> getCytobands(String chrName) {
        if (cytobandSource != null) {
            try {
                return cytobandSource.getCytobands(chrName);
            } catch (IOException e) {
                log.error("Error fetching cytobands for chr: " + chrName, e);
                return null;
            }
        } else {
            // Return a psuedo cytoband -- used to paint navigation widget, and maintain backward compatibility
            Chromosome chromosome = getChromosome(chrName);
            return Collections.singletonList(new Cytoband(chromosome.getName(), 0, chromosome.getLength(), "", "gneg"));
        }
    }

    private static String stripQuotes(String str) {
        if (str.startsWith("\"")) {
            return str.substring(1, str.length() - 1);  // Assume also ends with
        } else {
            return str;
        }
    }

    private static void addToFeatureDB(List<ResourceLocator> locators, Genome genome) {
        for (ResourceLocator locator : locators) {
            try {
                FeatureReader featureReader = TribbleFeatureSource.getBasicReader(locator, genome);
                CloseableTribbleIterator<Feature> iter = featureReader.iterator();
                while (iter.hasNext()) {
                    Feature f = iter.next();
                    if (f instanceof NamedFeature) {
                        genome.getFeatureDB().addFeature((NamedFeature) f);
                    }
                }
            } catch (IOException e) {
                log.error("Error loading " + locator.getPath());
            }
        }
    }

    public List<String> computeLongChromosomeNames() {

        List<String> longChromosomeNames = new ArrayList<>();
        if (chromosomeMap.size() < 100) {
            // Keep all chromosomes > 10% of the mean in length
            double[] lengths = new double[chromosomeMap.size()];
            int idx = 0;
            for (Chromosome c : chromosomeMap.values()) {
                lengths[idx++] = c.getLength();
            }
            double mean = StatUtils.mean(lengths);
            double min = 0.1 * mean;
            for (String chr : getChromosomeNames()) {
                if (chromosomeMap.get(chr).getLength() > min) {
                    longChromosomeNames.add(chr);
                }
            }
        } else {
            // Long list, likely many small contigs.  Search for a break between long (presumably assembled)
            // chromosomes and small contigs.
            List<Chromosome> allChromosomes = new ArrayList<>(chromosomeMap.values());
            allChromosomes.sort((c1, c2) -> c2.getLength() - c1.getLength());

            Chromosome lastChromosome = null;
            Set<String> tmp = new HashSet<>();
            for (Chromosome c : allChromosomes) {
                if (lastChromosome != null) {
                    double delta = lastChromosome.getLength() - c.getLength();
                    if (delta / lastChromosome.getLength() > 0.7) {
                        break;
                    }
                }
                tmp.add(c.getName());
                lastChromosome = c;
            }


            for (String chr : getChromosomeNames()) {
                if (tmp.contains(chr)) {
                    longChromosomeNames.add(chr);
                }
            }
        }

        return longChromosomeNames;

    }

    /**
     * @return descriptors of the genome's hubs, including its annotation hubs, except those that could not be loaded
     */
    public Collection<HubDescriptor> getTrackHubs() {
        return trackHubs;
    }

    /**
     * @return descriptors of the genome's annotation hubs, in priority order, except those that could not be loaded
     */
    public List<HubDescriptor> getAnnotationHubs() {
        return annotationHubs;
    }

    /**
     * @return urls of the hubs declared by this genome that could not be loaded
     */
    public Collection<String> getFailedTrackHubs() {
        return failedTrackHubs;
    }

    public GenomeConfig getConfig() {
        return config;
    }

    /**
     * Return the genome's annotation hubs merged into one, loading them if needed.  Long running, do not call on the
     * event thread.  If any of the hubs fail to load the result is not kept, so they are tried again the next time.
     */
    public synchronized Hub loadAnnotationHub() throws IOException {
        if (annotationHub != null) {
            return annotationHub;
        }
        List<String> hubUrls = HubRegistry.getAnnotationHubUrls(config);
        MergedHub hub = HubParser.loadAnnotationHubs(hubUrls, getUCSCId());
        if (hub.getHubs().size() == hubUrls.size()) {
            annotationHub = hub;
        }
        return hub;
    }

    public FeatureDB getFeatureDB() {
        return featureDB;
    }

    /**
     * Return the Mane transcript overlapping the given position, or null if none found.
     *
     * @param chr      Chromosome name (e.g., "chr1", "chrX") in which to search for the transcript.
     * @param position Genomic position (0-based coordinate) to check for overlap with a Mane transcript.
     * @return The {@link IGVFeature} representing the Mane transcript overlapping the specified position, or {@code null} if none is found.
     */
    public BasicFeature getManeTranscriptAt(String chr, int position) {
        if (maneFeatureSource == null && config.maneBbURL != null) {
            loadManeFeatureSource();
        }
        if (maneFeatureSource != null) {
            try {
                // Prefer MANE Select where a MANE Plus Clinical transcript also overlaps the position
                BasicFeature transcript = null;
                Iterator<IGVFeature> features = maneFeatureSource.getFeatures(chr, position, position + 1);
                while (features.hasNext()) {
                    IGVFeature feature = features.next();
                    if (feature.getStart() <= position && feature.getEnd() > position && feature instanceof BasicFeature) {
                        if ("MANE Select".equals(((BasicFeature) feature).getAttribute("maneStat"))) {
                            return (BasicFeature) feature;
                        } else if (transcript == null) {
                            transcript = (BasicFeature) feature;
                        }
                    }
                }
                return transcript;
            } catch (IOException e) {
                log.error("Error fetching MANE transcript", e);
            }
        }
        return null;
    }

    /**
     * Return the Mane transcript with the given name, or null if not found.  We also check the refseq historical
     * db if available for backward compatibility.  This is only available for hg38.
     * @param name
     * @return
     */
    public IGVFeature getManeTranscript(String name) {
        if (maneFeatureSource == null && config.maneBbURL != null) {
            loadManeFeatureSource();
        }
        if (maneFeatureSource != null) {
            List<IGVFeature> features = maneFeatureSource.search(name);
            if (features != null && !features.isEmpty()) {
                return preferManeSelect(name, features.get(0));
            }
        }
        if (rsDBFeatureSource == null && config.rsdbURL != null) {
            try {
                BBFile bbfile = new BBFile(config.rsdbURL, this);
                rsDBFeatureSource = new BBFeatureSource(bbfile, this);
            } catch (IOException e) {
                log.error("Error loading RS historical feature source", e);
            }
        }
        if (rsDBFeatureSource != null) {
            List<IGVFeature> features = rsDBFeatureSource.search(name);
            if (features != null && !features.isEmpty()) {
                return features.get(0);
            }
        }
        return null;
    }

    /**
     * A gene symbol can match more than one MANE transcript (MANE Select and MANE Plus Clinical).  Prefer MANE Select.
     */
    private IGVFeature preferManeSelect(String name, IGVFeature feature) {
        if (!(feature instanceof BasicFeature)) return feature;
        String gene = ((BasicFeature) feature).getAttribute("geneName2");
        String status = ((BasicFeature) feature).getAttribute("maneStat");
        if (gene == null || !gene.equalsIgnoreCase(name) || status == null || status.equals("MANE Select")) {
            return feature;
        }
        try {
            Iterator<IGVFeature> overlapping = maneFeatureSource.getFeatures(feature.getChr(), feature.getStart(), feature.getEnd());
            while (overlapping.hasNext()) {
                IGVFeature f = overlapping.next();
                if (f instanceof BasicFeature && gene.equals(((BasicFeature) f).getAttribute("geneName2")) &&
                        "MANE Select".equals(((BasicFeature) f).getAttribute("maneStat"))) {
                    return f;
                }
            }
        } catch (IOException e) {
            log.error("Error fetching MANE transcript", e);
        }
        return feature;
    }


    /**
     * Return the differences between the given RefSeq transcript and the reference genome, from the UCSC
     * "ncbiRefSeqGenomicDiff" file.  Empty if the genome does not define this file, null if it could not be read.
     *
     * @param accession  RefSeq accession, including version
     * @param transcript The transcript feature
     */
    public List<IGVFeature> getRefseqDiffs(String accession, BasicFeature transcript) {
        List<IGVFeature> diffs = new ArrayList<>();
        if (config.refseqDiffURL != null) {
            try {
                if (refseqDiffFeatureSource == null) {
                    refseqDiffFeatureSource = new BBFeatureSource(new BBFile(config.refseqDiffURL, this), this);
                }
                // Extend by 1 base to include zero length records at the transcript ends
                Iterator<IGVFeature> features = refseqDiffFeatureSource.getFeatures(transcript.getChr(),
                        Math.max(0, transcript.getStart() - 1), transcript.getEnd() + 1);
                while (features.hasNext()) {
                    IGVFeature feature = features.next();
                    // The accession can be a gene symbol or have no version, also match the transcript found for it
                    String txName = feature.getAttribute("txName");
                    if (accession.equalsIgnoreCase(txName) || (txName != null && (txName.equalsIgnoreCase(transcript.getIdentifier()) ||
                            txName.equalsIgnoreCase(transcript.getName()) || txName.equalsIgnoreCase(transcript.getAttribute("ncbiId"))))) {
                        diffs.add(feature);
                    }
                }
            } catch (IOException e) {
                log.error("Error fetching RefSeq differences", e);
                return null;
            }
        }
        return diffs;
    }

    private void loadManeFeatureSource() {
        if (config.maneBbURL != null) {
            try {
                BBFile bbfile;
                if (config.maneTrixURL != null) {
                    bbfile = new BBFile(config.maneBbURL, this, config.maneTrixURL);
                } else {
                    bbfile = new BBFile(config.maneBbURL, this);
                }
                maneFeatureSource = new BBFeatureSource(bbfile, this);
            } catch (IOException e) {
                log.error("Error loading MANE feature source", e);
            }
        }
    }

    /* check that a file is not empty or too large.
     *
     * @param path local file path or remote file URL
     * @param maxSize max size in bytes
     */
    private static boolean fileSizeIsOk(String path, long maxSize) throws IOException {
        if (FileUtils.isRemote(path)) {
            final long contentLength = HttpUtils.getInstance().getContentLength(new URL(path));
            return contentLength > 0 && contentLength <= maxSize;
        } else {
            //no need to check file size for local files
            return true;
        }
    }


}
