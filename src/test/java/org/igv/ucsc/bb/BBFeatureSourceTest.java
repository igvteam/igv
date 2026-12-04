package org.igv.ucsc.bb;

import htsjdk.tribble.Feature;
import org.igv.feature.IGVFeature;
import org.igv.feature.PSLRecord;
import org.igv.feature.genome.Genome;
import org.igv.util.TestUtils;
import org.junit.Test;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;

import static org.junit.Assert.*;

public class BBFeatureSourceTest {

    @Test
    public void testbed9_2() throws IOException {
        String path = TestUtils.DATA_DIR + "bb/myBigBed2.bb";
        String chr = "chr7";
        int start = 0;
        int end = Integer.MAX_VALUE;

        Genome genome = null;
        BBFile reader = new BBFile(path, genome);
        BBFeatureSource bwSource = new BBFeatureSource(reader, genome);

        Iterator<IGVFeature> iter = bwSource.getFeatures(chr, start, end);

        List<IGVFeature> features = new ArrayList<>();
        while (iter.hasNext()) {
            features.add(iter.next());
        }

        assertEquals(3339, features.size());   // Verified in iPad app

        //chr7	773975	792642	uc003sjb.2	0	+	776710	791816	0,255,0	HEATR2	Q86Y56-3
        IGVFeature f = features.get(20);
        assertEquals(f.getStart(), 773975);
        assertEquals(f.getAttribute("geneSymbol"), "HEATR2");
        assertEquals(f.getAttribute("spID"), "Q86Y56-3");
    }

    @Test
    public void testbed9_2_prelod() throws IOException {
        String path = TestUtils.DATA_DIR + "bb/myBigBed2.bb";
        String chr = "chr7";
        int start = 0;
        int end = Integer.MAX_VALUE;

        Genome genome = null;
        BBFile reader = new BBFile(path, genome);
        reader.preload();
        BBFeatureSource bwSource = new BBFeatureSource(reader, genome);

        Iterator<IGVFeature> iter = bwSource.getFeatures(chr, start, end);

        List<IGVFeature> features = new ArrayList<>();
        while (iter.hasNext()) {
            features.add(iter.next());
        }

        assertEquals(3339, features.size());   // Verified in iPad app

        //chr7	773975	792642	uc003sjb.2	0	+	776710	791816	0,255,0	HEATR2	Q86Y56-3
        IGVFeature f = features.get(20);
        assertEquals(f.getStart(), 773975);
        assertEquals(f.getAttribute("geneSymbol"), "HEATR2");
        assertEquals(f.getAttribute("spID"), "Q86Y56-3");
    }

    @Test
    public void testChromAlias() throws IOException {
        String path = TestUtils.DATA_DIR + "bb/myBigBed2.bb";
        String chr = "7";
        int start = 0;
        int end = Integer.MAX_VALUE;

        Genome genome = TestUtils.mockNCBIGenome();
        BBFile reader = new BBFile(path, genome);
        BBFeatureSource bwSource = new BBFeatureSource(reader, genome);

        Iterator<IGVFeature> iter = bwSource.getFeatures(chr, start, end);

        List<IGVFeature> features = new ArrayList<>();
        while (iter.hasNext()) {
            features.add(iter.next());
        }

        assertEquals(3339, features.size());   // Verified in iPad app

        //chr7	773975	792642	uc003sjb.2	0	+	776710	791816	0,255,0	HEATR2	Q86Y56-3
        IGVFeature f = features.get(20);
        assertEquals(f.getStart(), 773975);
        assertEquals(f.getAttribute("geneSymbol"), "HEATR2");
        assertEquals(f.getAttribute("spID"), "Q86Y56-3");
    }

    @Test
    public void testBigBed() throws IOException {

        String path = TestUtils.DATA_DIR + "bb/chr21.refseq.bb";
        BBFile bbReader = new BBFile(path, null);
        assertTrue(bbReader.getType() == BBFile.Type.BIGBED);

        BBFeatureSource bbSource = new BBFeatureSource(bbReader, null);

        String chr = "chr21";
        int start = 26490012;
        int end = 42182827;


        Iterator<IGVFeature> iter = bbSource.getFeatures(chr, start, end);
        int count = 0;
        while (iter.hasNext()) {
            IGVFeature f = iter.next();
            assertEquals(chr, f.getChr());
            assertTrue(f.getStart() <= end && f.getEnd() >= start);
            count++;
        }
        assertEquals("Feature count", 225, count);

    }

    @Test
    public void testBigBed_preload() throws IOException {

        String path = TestUtils.DATA_DIR + "bb/chr21.refseq.bb";
        BBFile bbReader = new BBFile(path, null);
        bbReader.preload();
        assertTrue(bbReader.getType() == BBFile.Type.BIGBED);

        BBFeatureSource bbSource = new BBFeatureSource(bbReader, null);

        String chr = "chr21";
        int start = 26490012;
        int end = 42182827;


        Iterator<IGVFeature> iter = bbSource.getFeatures(chr, start, end);
        int count = 0;
        while (iter.hasNext()) {
            IGVFeature f = iter.next();
            assertEquals(chr, f.getChr());
            assertTrue(f.getStart() <= end && f.getEnd() >= start);
            count++;
        }
        assertEquals("Feature count", 225, count);

    }

    /**
     * Test the 'dataCount' value, which should equal the total count of feature records in the file.
     *
     * @throws IOException
     */
    @Test
    public void testDataCount() throws IOException {

        String path = TestUtils.DATA_DIR + "bb/chr21.refseq.bb";
        BBFile bbReader = new BBFile(path, null);

        assertTrue(bbReader.getType() == BBFile.Type.BIGBED);

        BBFeatureSource bbSource = new BBFeatureSource(bbReader, null);

        int count = 0;
        Iterator<IGVFeature> iter = bbSource.getFeatures("chr21", 0, Integer.MAX_VALUE);
        while (iter.hasNext()) {
            iter.next();
            count++;
        }
        assertEquals("Feature count", bbReader.getHeader().dataCount, count);

    }


    /**
     * The test file is the chr21:26490012-42182827 slice of
     * https://hgdownload.soe.ucsc.edu/hubs/GCA/009/914/755/GCA_009914755.4/bbi/GCA_009914755.4_T2T-CHM13v2.0.catLiftOffGenesV1/catLiftOffGenesV1.bb
     * with the original header, autoSql and data blocks.
     */
    @Test
    public void testBigGenePred() throws IOException {

        String path = TestUtils.DATA_DIR + "bb/bigGenePred.bb";

        BBFile bbReader = new BBFile(path, null);
        BBFeatureSource bbSource = new BBFeatureSource(bbReader, null);

        String chr = "chr21";
        int start = 26490012;
        int end = 42182827;

        Iterator<IGVFeature> iter = bbSource.getFeatures(chr, start, end);

        int count = 0;
        while (iter.hasNext()) {
            Feature f = iter.next();
            assertEquals(chr, f.getChr());
            assertTrue(f.getStart() <= end && f.getEnd() >= start);
            count++;
        }
        assertEquals(1473, count);
    }

    /**
     * File written by an early version of bedToBigBed, definedFieldCount == 0 in the header.  See
     * https://github.com/igvteam/igv/issues/1903
     * <p>
     * The test file is the chr21 slice of
     * https://ftp.ebi.ac.uk/pub/databases/ensembl/encode/integration_data_jan2011/byDataType/openchrom/jan2011/fdrPeaks/wgEncodeDukeDnase8988T.fdr01peaks.hg19.bb
     * with the original header, autoSql and data blocks.
     */
    @Test
    public void testNoDefinedFieldCount() throws IOException {

        String path = TestUtils.DATA_DIR + "bb/noDefinedFieldCount.bb";

        BBFile bbReader = new BBFile(path, null);
        BBFeatureSource bbSource = new BBFeatureSource(bbReader, null);

        String chr = "chr21";
        Iterator<IGVFeature> iter = bbSource.getFeatures(chr, 0, Integer.MAX_VALUE);

        int count = 0;
        while (iter.hasNext()) {
            IGVFeature f = iter.next();
            assertEquals(chr, f.getChr());
            assertNotNull(f.getAttribute("signalValue"));
            count++;
        }
        assertEquals(2202, count);
    }

    /**
     * The test file is the chr21 slice of https://www.encodeproject.org/files/ENCFF154CVA/@@download/ENCFF154CVA.bigBed
     * with the original header, autoSql and data blocks.
     */
    @Test
    public void testBigNarrowpeak() throws IOException {

        String path = TestUtils.DATA_DIR + "bb/bigNarrowPeak.bb";

        BBFile bbReader = new BBFile(path, null);
        BBFeatureSource bbSource = new BBFeatureSource(bbReader, null);

        String chr = "chr21";
        int start = 26490012;
        int end = 42182827;

        Iterator<IGVFeature> iter = bbSource.getFeatures(chr, start, end);

        int count = 0;
        while (iter.hasNext()) {
            Feature f = iter.next();
            assertEquals(chr, f.getChr());
            count++;
        }
        assertEquals(457, count);
    }

    /**
     * The test file is the NW_006532014.1 slice of
     * https://hgdownload.soe.ucsc.edu/hubs/GCF/000/186/305/GCF_000186305.1/bbi/GCF_000186305.1_Python_molurus_bivittatus-5.0.2.bigPsl.bb
     * with the original header, autoSql and data blocks.
     */
    @Test
    public void testBigPsl() throws IOException {

        String path = TestUtils.DATA_DIR + "bb/bigPsl.bb";

        BBFile bbReader = new BBFile(path, null);
        BBFeatureSource bbSource = new BBFeatureSource(bbReader, null);

        String chr = "NW_006532014.1";
        Iterator<IGVFeature> iter = bbSource.getFeatures(chr, 0, Integer.MAX_VALUE);

        int count = 0;
        while (iter.hasNext()) {
            IGVFeature f = iter.next();
            assertTrue(f instanceof PSLRecord);
            PSLRecord record = (PSLRecord) f;
            assertEquals(chr, record.getChr());
            assertTrue(record.getqSize() > 0);
            assertTrue(record.getMatch() <= record.getqSize());
            count++;
        }
        assertEquals(63, count);
    }

    // NOTE:  bigInteract is not yet supported in IGV desktop, bigInteract is treated as a plain bed file.
    @Test
    public void testBigInteract() throws IOException {

        String path = TestUtils.DATA_DIR + "bb/interactExample3.inter.bb";

        BBFile bbReader = new BBFile(path, null);
        BBFeatureSource bbSource = new BBFeatureSource(bbReader, null);

        String chr = "chr3";
        int start = 63081504;
        int end = 64501215;

        Iterator<IGVFeature> iter = bbSource.getFeatures(chr, start, end);

        int count = 0;
        while (iter.hasNext()) {
            Feature f = iter.next();
            assertEquals(chr, f.getChr());
            count++;
        }
        assertTrue(count > 0);
    }


//    test("interact features", async function () {
//        const url = "test/data/bb/interactExample3.inter.bb"
//
//        const chr = "chr3"
//        const start = 63702628
//        const end = 63880091
//        const bwSource = new BWSource({url: url})
//
//        const trackType = await bwSource.trackType()
//        assert.equal(trackType, "interact")
//
//        const features = await bwSource.getFeatures({chr, start, end, bpPerPixel: 1})
//        assert.ok(features)
//        assert.equal(features.length, 18)
//
//        //chr3	63741418	63978511	.	350	6	.	0	chr3	63741418	63743120	.	.	chr3	63976338	63978511	.	.
//        const secondFeature = features[1]
//        assert.equal(secondFeature.start1, 63741418)
//        assert.equal(secondFeature.end1, 63743120)
//        assert.equal(secondFeature.start2, 63976338)
//        assert.equal(secondFeature.end2, 63978511)
//    })

    // NOTE:  bigInteract is not yet supported in IGV desktop, bigInteract is treated as a plain bed file.
    /**
     * The test file is the chr9:145481787-145482000 slice of
     * https://hgdownload.soe.ucsc.edu/hubs/GCA/009/914/755/GCA_009914755.4/bbi/GCA_009914755.4_T2T-CHM13v2.0.t2tRepeatMasker/chm13v2.0_rmsk.bb
     * with the original header, autoSql and data blocks.
     */
    @Test
    public void testBigRmsk() throws IOException {

        String path = TestUtils.DATA_DIR + "bb/bigRmsk.bb";

        BBFile bbReader = new BBFile(path, null);
        BBFeatureSource bbSource = new BBFeatureSource(bbReader, null);

        String chr = "chr9";
        int start = 145481787;
        int end = 145482000;

        Iterator<IGVFeature> iter = bbSource.getFeatures(chr, start, end);

        int count = 0;
        while (iter.hasNext()) {
            Feature f = iter.next();
            assertEquals(chr, f.getChr());
            count++;
        }
        assertEquals(1, count);
    }


}