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
import java.util.LinkedHashMap;
import java.util.Map;

import static junit.framework.Assert.assertEquals;
import static junit.framework.Assert.assertTrue;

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
    public void testParseGFF3Attributes() {
        GFFCodec.GFF3Helper helper = new GFFCodec.GFF3Helper();
        helper.setUrlDecoding(false);

        // Standard pairs, trimming, and trailing semicolons
        Map<String, String> attrs = new LinkedHashMap<>();
        helper.parseAttributes(" ID = g1 ; Name = gene%20A ; ", attrs);
        assertEquals(Map.of("ID", "g1", "Name", "gene%20A"), attrs);

        // URL decoding enabled
        helper.setUrlDecoding(true);
        attrs.clear();
        helper.parseAttributes("ID=g1;Name=gene%20A;Note=a%3Bb", attrs);
        assertEquals(Map.of("ID", "g1", "Name", "gene A", "Note", "a;b"), attrs);
        helper.setUrlDecoding(false);

        // Empty or whitespace-only input produces a single empty entry (matching Pattern.split)
        attrs.clear();
        helper.parseAttributes("   ", attrs);
        assertEquals(Map.of("", ""), attrs);

        // Only semicolons or only '=' tokens produce no entries
        attrs.clear();
        helper.parseAttributes(";;;", attrs);
        assertTrue(attrs.isEmpty());

        attrs.clear();
        helper.parseAttributes("=;===", attrs);
        assertTrue(attrs.isEmpty());

        // Missing '=', trailing '=', multiple '=', leading '=', and interior empty tokens
        attrs.clear();
        helper.parseAttributes("bare;trail==;multi=v1=v2;doubleEq==v3;k= ;", attrs);
        assertEquals(Map.of("bare", "", "trail", "", "multi", "v1", "doubleEq", "", "k", ""), attrs);

        attrs.clear();
        helper.parseAttributes("=valOnly;;a=1;;", attrs);
        assertEquals(Map.of("", "", "a", "1"), attrs);

        attrs.clear();
        helper.parseAttributes("=valOnly;a=1", attrs);
        assertEquals(Map.of("", "valOnly", "a", "1"), attrs);
    }
}
