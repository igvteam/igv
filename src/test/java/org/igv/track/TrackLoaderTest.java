package org.igv.track;

import htsjdk.tribble.NamedFeature;
import org.igv.AbstractHeadlessTest;
import org.igv.feature.IGVFeature;
import org.igv.feature.LocusScore;
import org.igv.feature.genome.Genome;
import org.igv.seg.SegTrack;
import org.igv.tools.IgvTools;
import org.igv.tools.IgvTools;
import org.igv.tools.converters.GCTtoIGVConverter;
import org.igv.util.ResourceLocator;
import org.igv.util.TestUtils;
import org.igv.variant.VariantTrack;
import htsjdk.tribble.Feature;
import org.junit.Before;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TestRule;
import org.junit.rules.Timeout;

import java.io.File;
import java.util.*;

import static junit.framework.Assert.*;


/**
 * @author Jim Robinson
 * @date 10/3/11
 */
public class TrackLoaderTest extends AbstractHeadlessTest {

    TrackLoader trackLoader;

    @Rule
    public TestRule testTimeout = new Timeout((int) (500 * 60e3));

    @Before
    public void setUp() throws Exception {
        super.setUp();
        trackLoader = new TrackLoader();
    }

    @Test
    public void testLoadBEDIndexed() throws Exception {
        String filepath = TestUtils.DATA_DIR + "bed/intervalTest.bed";
        TestUtils.createIndex(filepath);
        tstLoadFi(filepath, 1, true);
    }

    @Test
    public void testLoadBEDtxt() throws Exception {
        String filepath = TestUtils.DATA_DIR + "bed/intervalTest.bed.txt";
        TestUtils.createIndex(filepath);
        tstLoadFi(filepath, 1, true);
    }

    @Test
    public void testLoadBEDNotIndexed() throws Exception {
        String filepath = TestUtils.DATA_DIR + "bed/intervalTest.bed";
        if (TrackLoader.isIndexed(new ResourceLocator(filepath), null)) {
            File f = new File(filepath + ".idx");
            f.delete();
        }
        tstLoadFi(filepath, 1, false);

    }


    /**
     * A track line in a bedpe file is applied to the track
     */
    @Test
    public void testBedpeTrackLine() throws Exception {
        String filepath = TestUtils.DATA_DIR + "bedpe/trackline.bedpe";
        List<Track> tracks = trackLoader.load(new ResourceLocator(filepath), genome);
        assertEquals(1, tracks.size());
        assertEquals("Loops", tracks.get(0).getName());
        assertTrue(tracks.get(0).isUseScore());

        // An explicit name takes priority over the track line name
        ResourceLocator named = new ResourceLocator(filepath);
        named.setName("MyLoops");
        assertEquals("MyLoops", trackLoader.load(named, genome).get(0).getName());
    }

    /**
     * Shading by score is on by default for peak files, turning it off survives a session round trip
     */
    @Test
    public void testUseScoreOffRoundTrip() throws Exception {
        String filepath = TestUtils.DATA_DIR + "peak/narrowPeak.bed";
        AbstractTrack track = (AbstractTrack) trackLoader.load(new ResourceLocator(filepath), genome).get(0);
        track.setUseScore(false);
        org.json.JSONObject json = new org.json.JSONObject();
        track.marshalJSON(json);

        // The loader turns shading on for files named *.narrowPeak
        AbstractTrack restored = (AbstractTrack) trackLoader.load(new ResourceLocator(filepath), genome).get(0);
        restored.setUseScore(true);
        restored.unmarshalJSON(json);
        assertFalse(restored.isUseScore());
    }

    @Test
    public void testBEDCodec1() throws Exception {
        // This file has an extra tab in the second to last line.  Should have no effect, but earlier versions
        // of IGV would split on tabs only and throw a runtime exception.
        String filepath = TestUtils.DATA_DIR + "bed/multi_tab.bed";
        tstLoadFi(filepath, null, false);
    }

    /**
     * Make sure we throw an exception when parsing a bad file
     * @throws Exception
     */
    @Test(expected = RuntimeException.class)
    public void testBEDCodec2() throws Exception {
        String filepath = TestUtils.DATA_DIR + "bed/bad_file.bed";
        tstLoadFi(filepath, null, false);
    }

    @Test
    public void testLoadSIF() throws Exception {
        String filepath = TestUtils.DATA_DIR + "sample/BRCA_sif.txt";
        List<String> expectedAttributeNames = Arrays.asList("TCGA_EXPERIMENT", "TCGA_BATCH", "TUMOR_NORMAL",
                "BIRDSEED_GENDER", "LEVEL2_NOISE", "LEVEL3_SEGMENT_COUNT", "PURITY	PLOIDY", "DELTA",
                "CANCER_DNA_FRACTION", "SUBCLONAL_GENOME_FRACTION");

        tstLoadFi(filepath, 0, false);  //Sample information file, shouldn't have tracks.

        Set<String> attrNames = new HashSet<String>(AttributeManager.getInstance().getAttributeNames());

        assertTrue(attrNames.size() >= expectedAttributeNames.size());  // Can be larger because of default attributes
        for (String name : expectedAttributeNames) {
            assertTrue(expectedAttributeNames.contains(name));
        }

    }

    @Test
    public void testLoadGFF() throws Exception {
        String filepath = TestUtils.DATA_DIR + "gff/simfeatures.gff3";
        List<Track> tracks = trackLoader.load(new ResourceLocator(filepath), genome);
        assertEquals(1, tracks.size());
        FeatureTrack track = (FeatureTrack) tracks.get(0);

        assertEquals("notmeaningful", track.getName());

        List<Feature> features = track.getFeatures("chr1", 0, Integer.MAX_VALUE);
        assertEquals(2, features.size());

        IGVFeature feat0 = (IGVFeature) features.get(0);
        IGVFeature feat1 = (IGVFeature) features.get(1);

        assertEquals(707 - 1, feat0.getStart());
        assertEquals(943, feat0.getEnd());
        assertEquals(7563 - 1, feat1.getStart());
        assertEquals(7938, feat1.getEnd());
    }

    @Test
    public void testLoadGFFAliasedChrs() throws Exception {
        String filepath = TestUtils.DATA_DIR + "gff/aliased.unsorted.gff";
        Genome genome = IgvTools.loadGenome(TestUtils.DATA_DIR + "genomes/hg18_truncated_aliased.genome");
        List<Track> tracks = trackLoader.load(new ResourceLocator(filepath), genome);
        assertEquals(1, tracks.size());
        FeatureTrack track = (FeatureTrack) tracks.get(0);

        assertEquals("aliased.unsorted.gff", track.getName());

        List<Feature> features = track.getFeatures("chr1", 0, Integer.MAX_VALUE);
        assertEquals(56, features.size());

        features = track.getFeatures("chr5", 0, Integer.MAX_VALUE);
        assertEquals(16, features.size());

        //Non-aliased
        features = track.getFeatures("NC_007072.3", 0, Integer.MAX_VALUE);
        assertEquals(30, features.size());
    }

    /**
     * Test that we properly load a vcf file, even though the
     * extension is upper-case. IGV-2012
     *
     * @throws Exception
     */
    @Test
    public void testLoadVCFUpperCase() throws Exception {
        String filepath = TestUtils.DATA_DIR + "vcf/HC_MOD_CAPS.VCF";
        ResourceLocator locator = new ResourceLocator(filepath);
        TestUtils.createIndex(filepath);

        List<Track> tracks = trackLoader.load(locator, genome);
        assertEquals(1, tracks.size());
        assertTrue("VCF file loaded incorrect track type", tracks.get(0) instanceof VariantTrack);

    }

    /**
     * Each track from a multi-track file gets its own id, and a heading identifying it within the file that
     * survives a rename.  The id is restored from a session.
     */
    @Test
    public void testMultiTrackFileIds() throws Exception {
        String filepath = TestUtils.DATA_DIR + "igv/recombRate.igv.txt.tdf";
        List<Track> tracks = trackLoader.load(new ResourceLocator(filepath), genome);
        assertTrue(tracks.size() > 1);

        Set<String> ids = new HashSet<>();
        for (Track track : tracks) {
            ids.add(track.getId());
            assertEquals(track.getName(), track.getHeading());
        }
        assertEquals(tracks.size(), ids.size());

        Track track = tracks.get(0);
        String heading = track.getHeading();
        track.setName("renamed");
        org.json.JSONObject json = new org.json.JSONObject();
        track.marshalJSON(json);
        assertEquals(heading, json.getString("heading"));
        assertEquals(track.getId(), json.getString("id"));

        Track restored = trackLoader.load(new ResourceLocator(filepath), genome).get(0);
        assertFalse(track.getId().equals(restored.getId()));
        restored.unmarshalJSON(json);
        assertEquals(track.getId(), restored.getId());
    }

    private List<Track> tstLoadFi(String filepath, Integer expected_tracks, boolean makeIndex) throws Exception {
        return tstLoadFi(filepath, expected_tracks, genome, makeIndex);
    }

    private List<Track> tstLoadFi(String filepath, Integer expected_tracks, Genome genome, boolean makeIndex) throws Exception {
        return tstLoadFi(this.trackLoader, filepath, expected_tracks, genome, makeIndex);
    }

    static List<Track> tstLoadFi(TrackLoader trackLoader, String filepath, Integer expected_tracks, Genome genome, boolean makeIndex) throws Exception {
        ResourceLocator locator = new ResourceLocator(filepath);

        //Try creating an index
        //UI would ask for confirmation
        if (makeIndex) {
            try {
                TestUtils.createIndex(filepath);
            } catch (Exception e) {

            }
        }
        List<Track> tracks = trackLoader.load(locator, genome);
        if (expected_tracks != null) {
            assertEquals(expected_tracks.intValue(), tracks.size());
            if (expected_tracks == 0) {
                return tracks;
            }
        }

        Track track = tracks.get(0);
        assertEquals(locator, track.getResourceLocator());

        return tracks;
    }

    @Test
    public void testSearchBED() throws Exception {
        tstLoadFi(TestUtils.DATA_DIR + "bed/canFam2_alias.bed", 1, false);
        String[] featureNames = new String[]{"AAAA", "BBB", "CCC"};
        for (String name : featureNames) {
            NamedFeature feat = genome.getFeatureDB().getFeature(name);
            assertNotNull(feat);
        }

    }

    static String[] filenamesNoIndex = new String[]{"cufflinks/sample_genes.fpkm_tracking", "cufflinks/sample_gene_exp.diff", "/bb/chr21.refseq.bb", "/bed/MT_test.bed", "/bed/Unigene.sample.bed",
            "/bed/test.bed", "/cn/HindForGISTIC.hg16.cn", "/folder with spaces/test.wig",
            "/gct/igv_test2.gct", "/gct/affy_human_mod.gct", "/gff/gene.unsorted.gff3", "/igv/MIP_44.cn",
            "/maf/TCGA_GBM_Level3_Somatic_Mutations_08.28.2008.maf.gz",
            "/psl/fishBlat.psl", "/seg/canFam2_hg18.seg", "/wig/test.wig"};

    private static ArrayList<String> tmp = new ArrayList<String>(filenamesNoIndex.length);
    static String[] filenamesTryIndex;

    static {
        tmp.add("/sam/test_2.sam");
        filenamesTryIndex = tmp.toArray(new String[tmp.size()]);
    }

    public void tstFilesHeadless(String[] filenames, boolean tryIndex) throws Exception {
        Genome genome = TestUtils.loadGenome();
        for (String finame : filenames) {
            tstLoadFi(TestUtils.DATA_DIR + finame, null, genome, tryIndex);
        }
    }

    @Test
    public void testFilesHeadlessTryIndex() throws Exception {
          tstFilesHeadless(filenamesTryIndex, true);
    }

    @Test
    public void testFilesHeadlessNoIndex() throws Exception {
        tstFilesHeadless(filenamesNoIndex, false);
    }

    /**
     * Multi-column files of the multi-sample data types (copy number, expression, ...) load as one SegTrack with a
     * row per sample; other data types, single-column files and coverage TDFs keep a track per column.
     */
    @Test
    public void testMultiSampleTracks() throws Exception {

        // Untyped (DataType.OTHER, bar chart) => one track per column
        List<Track> tracks = tstLoadFi(TestUtils.DATA_DIR + "igv/recombRate.igv.txt", 9, false);
        assertTrue(tracks.get(0) instanceof DataSourceTrack);
        tracks = tstLoadFi(TestUtils.DATA_DIR + "igv/recombRate.igv.txt.tdf", 9, false);
        assertTrue(tracks.get(0) instanceof DataSourceTrack);

        // Copy number => one track, both as .cn and converted to .tdf
        tracks = tstLoadFi(TestUtils.DATA_DIR + "igv/MIP_44.cn", 1, false);
        SegTrack track = (SegTrack) tracks.get(0);
        assertEquals(TrackType.igv, track.getType());
        assertEquals(44, track.getSampleNames().size());
        assertEquals("yw280-4_44", track.getSampleNames().get(0));

        new File(TestUtils.TMP_OUTPUT_DIR).mkdirs();
        String tdfFile = TestUtils.TMP_OUTPUT_DIR + "MIP_44.cn.tdf";
        new IgvTools().toTDF("cn", TestUtils.DATA_DIR + "igv/MIP_44.cn", tdfFile, null, TestUtils.defaultGenome, 1,
                Arrays.asList(WindowFunction.mean), null, IgvTools.MAX_RECORDS_IN_RAM);
        tracks = tstLoadFi(tdfFile, 1, false);
        track = (SegTrack) tracks.get(0);
        assertEquals(TrackType.igv, track.getType());
        assertEquals(44, track.getSampleNames().size());
        assertTrue(track.getAvailableWindowFunctions().contains(WindowFunction.mean));

        tracks = tstLoadFi(TestUtils.DATA_DIR + "cn/multi_snp.cn", 1, false);
        assertTrue(tracks.get(0) instanceof DataSourceTrack);

        tracks = tstLoadFi(TestUtils.DATA_DIR + "tdf/NA12878.SLX.egfr.sam.tdf", 1, false);
        assertTrue(tracks.get(0) instanceof DataSourceTrack);

        tracks = tstLoadFi(TestUtils.DATA_DIR + "seg/canFam2_hg18.seg", null, false);
        assertEquals(TrackType.seg, tracks.get(tracks.size() - 1).getType());

        // Expression matrices get their own type, also when converted to the generic .igv format (the "#type"
        // comment carries the data type through)
        tracks = tstLoadFi(TestUtils.DATA_DIR + "gct/affy_human_mod.gct", 1, false);
        assertEquals(TrackType.gct, tracks.get(0).getType());
        assertEquals(7, ((SegTrack) tracks.get(0)).getSampleNames().size());

        File igvFile = new File(TestUtils.TMP_OUTPUT_DIR, "affy_human_mod.igv");
        GCTtoIGVConverter.convert(new ResourceLocator(TestUtils.DATA_DIR + "gct/affy_human_mod.gct"), igvFile, null, 50000, null, genome);
        tracks = tstLoadFi(igvFile.getAbsolutePath(), 1, false);
        assertEquals(TrackType.gct, tracks.get(0).getType());
        assertEquals(7, ((SegTrack) tracks.get(0)).getSampleNames().size());
    }

    @Test
    public void testWigAndBigWig() throws Exception {
        String wigPath = TestUtils.DATA_DIR + "wig/test_fixedStep.wig";
        String bigWigPath = TestUtils.DATA_DIR + "wig/test_fixedStep.bigwig";
        List<Track> wigtracks = tstLoadFi(wigPath, 1, false);
        List<Track> bigWigtracks = tstLoadFi(bigWigPath, 1, false);

        String chr = "chr19";
        int start = 5930725;
        int end = 5930764;
        int zoom = 21;

        DataSourceTrack wigTrack = (DataSourceTrack) wigtracks.get(0);
        DataSourceTrack bigWigTrack = (DataSourceTrack) bigWigtracks.get(0);

        int trials = 10;

        for (int ii = 0; ii < trials; ii++) {
            int strt = start + ii;
            List<LocusScore> wigScores = wigTrack.getSummaryScores(chr, strt, end, zoom).getFeatures();
            List<LocusScore> bigWigScores = bigWigTrack.getSummaryScores(chr, strt, end, zoom).getFeatures();
            assertEquals(wigScores.size(), bigWigScores.size());
            int ind = 0;
            for (LocusScore ws : wigScores) {
                LocusScore bws = bigWigScores.get(ind);
                assertEquals(ws.getScore(), bws.getScore());
                ind++;
            }
        }

    }

    @Test
    public void testBedAndBigBed() throws Exception {
        String bedPath = TestUtils.DATA_DIR + "bed/Unigene.sample.nolong.bed";
        String bigBedPath = TestUtils.DATA_DIR + "bed/Unigene.sample.nolong.bigbed";

        File bigBedFile = new File(bigBedPath);

        //Need to index so query of bed file is accurate
        TestUtils.createIndex(bedPath);

        List<Track> bedtracks = tstLoadFi(bedPath, 1, false);
        List<Track> bigBedtracks = tstLoadFi(bigBedPath, 1, false);


        String chr = "chr2";
        int start = 178711404 - 1;
        int end = 179189619 + 1;

        FeatureTrack bedTrack = (FeatureTrack) bedtracks.get(0);
        FeatureTrack bigBedTrack = (FeatureTrack) bigBedtracks.get(0);

        //Multiple trials because we're concerned about file open/close issues
        int trials = 10;

        for (int ii = 0; ii < trials; ii++) {
            int strt = start + ii;
            List<Feature> bedFeatures = bedTrack.getFeatures(chr, strt, end);
            List<Feature> bigBedFeatures = bigBedTrack.getFeatures(chr, strt, end);
            TestUtils.assertFeatureListsEqual(bedFeatures.iterator(), bigBedFeatures.iterator());

            //NOT FOOLPROOF
            assertTrue(bigBedFile.canWrite());
        }
    }
}
