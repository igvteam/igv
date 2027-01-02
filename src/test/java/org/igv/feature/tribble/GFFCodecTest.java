package org.igv.feature.tribble;

import htsjdk.tribble.Feature;
import org.igv.AbstractHeadlessTest;
import org.igv.feature.BasicFeature;
import org.igv.feature.gff.GFFFeatureSource;
import org.igv.track.FeatureSource;
import org.igv.track.TribbleFeatureSource;
import org.igv.util.ResourceLocator;
import org.igv.util.TestUtils;
import org.junit.Test;

import java.util.Iterator;

import static junit.framework.Assert.assertEquals;
import static junit.framework.Assert.assertNotNull;
import static junit.framework.Assert.assertNull;

/**
 * User: jacob
 * Date: 2013-Mar-21
 */
public class GFFCodecTest extends AbstractHeadlessTest {

    /**
     * Make sure we parse the attributes to get the name of this feature
     * GTF has a bunch of different ones
     *
     * @throws Exception
     */
    @Test
    public void testGetNameGTF() throws Exception {
        String path = TestUtils.DATA_DIR + "gtf/transcript_id.gtf";
        String expName = "YAL069W";

        GFFFeatureSource src = new GFFFeatureSource(TribbleFeatureSource.getFeatureSource(new ResourceLocator(path), genome), GFFCodec.Version.GTF);

        Iterator<Feature> iter = src.getFeatures("I", 0, Integer.MAX_VALUE);
        while (iter.hasNext()) {
            BasicFeature bf = (BasicFeature) iter.next();
            assertEquals(expName, bf.getName());
        }

    }

    /**
     * Insure we can parse a GFF file that includes a fasta section.
     *
     * @throws Exception
     */
    @Test
    public void testGFFWithFasta() throws Exception {

        String path = TestUtils.DATA_DIR + "gff/gffWithFasta.gff";
        final ResourceLocator locator = new ResourceLocator(path);

        TribbleFeatureSource tribbleFeatureSource = TribbleFeatureSource.getFeatureSource(locator, genome);
        FeatureSource source = new GFFFeatureSource(tribbleFeatureSource, GFFCodec.Version.GFF3);

        int featureCount = 0;
        Iterator<Feature> iter = source.getFeatures("chr7", 0, Integer.MAX_VALUE);
        while (iter.hasNext()) {
            BasicFeature bf = (BasicFeature) iter.next();
            featureCount++;
        }
        assertEquals(2, featureCount);

    }

    @Test
    public void testDecodeTabSplitEdgeCases() {
        GFFCodec codec = new GFFCodec(GFFCodec.Version.GFF3, null, null);

        // Fewer than 9 tab-separated columns should return null
        assertNull(codec.decode("chr1\tHAVANA\texon\t100\t200\t.\t+\t."));
        assertNull(codec.decode(""));

        // Trailing tab after column 9 should not leak into column 9 attributes
        BasicFeature trailingTab = codec.decode("chr1\tHAVANA\texon\t100\t200\t.\t+\t.\tID=ex1;Name=geneA\t");
        assertNotNull(trailingTab);
        assertEquals("chr1", trailingTab.getChr());
        assertEquals(99, trailingTab.getStart());
        assertEquals(200, trailingTab.getEnd());
        assertEquals("ex1", trailingTab.getIdentifier());
        assertEquals("geneA", trailingTab.getName());

        // Empty column 9 (trailing tab creating 9th column) and empty optional fields should still decode
        BasicFeature emptyAttrs = codec.decode("chr1\t\texon\t100\t200\t\t+\t.\t");
        assertNotNull(emptyAttrs);
        assertEquals("chr1", emptyAttrs.getChr());
        assertEquals("exon", emptyAttrs.getType());
        assertEquals(99, emptyAttrs.getStart());
        assertEquals(200, emptyAttrs.getEnd());
    }
}
