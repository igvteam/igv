package org.igv.feature;

import htsjdk.tribble.NamedFeature;
import org.igv.AbstractHeadlessTest;
import org.junit.Before;
import org.junit.BeforeClass;
import org.junit.Test;

import java.util.List;
import java.util.Map;

import static junit.framework.Assert.*;

/**
 * User: jacob
 * Date: 2011/12/15
 */
public class FeatureDBTest extends AbstractHeadlessTest {

    public static final int LARGE = 500;

    private static final String CHECK_STR = "ABC";
    private static boolean reload = false;

    public static void main(String[] args) {


    }

    @BeforeClass
    public static void setUpClass() throws Exception {
        AbstractHeadlessTest.setUpClass();
        reload = false;
    }

    @Before
    public void setUpTest() throws Exception {

        try {
            if (genome.getFeatureDB().size() == 0) {
                reload = true;
            }
        } catch (NullPointerException e) {
            reload = true;
        }
        if (reload) {
            setUpClass();
        }
    }

    @Test
    public void testFeaturesMap() throws Exception {
        Map<String, List<NamedFeature>> fMap = genome.getFeatureDB().getFeaturesMap(CHECK_STR);

        for (String k : fMap.keySet()) {

            assertTrue(k.startsWith(CHECK_STR));
        }

    }

    @Test
    public void testFeatureListSize() throws Exception {
        List<NamedFeature> features = genome.getFeatureDB().getFeaturesStartingWith(CHECK_STR, 3);
        assertEquals(3, features.size());

        features = genome.getFeatureDB().getFeaturesStartingWith(CHECK_STR, LARGE);
        assertTrue(features.size() < LARGE);
        int expected = 50;
        assertEquals(expected, features.size());
    }

    @Test
    public void testFeatureList() throws Exception {
        List<NamedFeature> features = genome.getFeatureDB().getFeaturesStartingWith(CHECK_STR, LARGE);
        for (NamedFeature f : features) {
            assertTrue(f.getName().startsWith(CHECK_STR));
            assertNotNull(genome.getFeatureDB().getFeature(f.getName()));
        }

    }

    @Test
    public void testMultiRetrieve() throws Exception {
        String checkstr = "EGFLAM";
        Map<String, List<NamedFeature>> fMap = genome.getFeatureDB().getFeaturesMap(checkstr);
        List<NamedFeature> data = fMap.get(checkstr);
        assertEquals(4, data.size());
    }

    @Test
    public void testMultipleEntries() throws Exception {
        String checkstr = "EG";
        Map<String, List<NamedFeature>> fMap = genome.getFeatureDB().getFeaturesMap(checkstr);
        for (String k : fMap.keySet()) {
            List<NamedFeature> data = fMap.get(k);
            //System.out.println("key " + k + " has " + data.size());
            for (int ii = 0; ii < data.size() - 1; ii++) {
                NamedFeature feat1 = data.get(ii);
                NamedFeature feat2 = data.get(ii + 1);
                int len1 = feat1.getEnd() - feat1.getStart();
                int len2 = feat2.getEnd() - feat2.getStart();
                assertTrue("Data for key " + k + " not sorted", len1 >= len2);
            }
        }
    }

    @Test
    public void testPutOrderingAndDuplicateCap() {
        FeatureDB db = new FeatureDB();
        BasicFeature randomChr = new BasicFeature("chr1_gl000191_random", 0, 500, Strand.NONE);
        BasicFeature shortFeat = new BasicFeature("chr1", 0, 100, Strand.NONE);
        BasicFeature longFeat = new BasicFeature("chr1", 0, 300, Strand.NONE);
        BasicFeature midFeat = new BasicFeature("chr1", 0, 200, Strand.NONE);

        db.put("testGene", randomChr);
        db.put("testGene", shortFeat);
        db.put("testGene", longFeat);
        db.put("testGene", midFeat);

        List<NamedFeature> list = db.getFeaturesMap("TESTGENE").get("TESTGENE");
        assertEquals(4, list.size());
        assertSame(longFeat, list.get(0));
        assertSame(midFeat, list.get(1));
        assertSame(shortFeat, list.get(2));
        assertSame(randomChr, list.get(3));
        assertSame(longFeat, db.getFeature("testgene"));

        db.put("uniqueGene", shortFeat);
        List<NamedFeature> single = db.getFeaturesMatching("uniqueGene");
        assertEquals(1, single.size());
        assertSame(shortFeat, single.get(0));

        for (int i = 0; i < 30; i++) {
            db.put("dupGene", new BasicFeature("chr1", i, i + 10 + i, Strand.NONE));
        }
        assertEquals(20, db.getFeaturesMap("DUPGENE").get("DUPGENE").size());
    }
}
