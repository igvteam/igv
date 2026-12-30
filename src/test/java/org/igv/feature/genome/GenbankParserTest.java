package org.igv.feature.genome;

import org.igv.feature.BasicFeature;
import org.igv.feature.Strand;
import org.igv.feature.genome.load.GenbankParser;
import org.igv.util.TestUtils;
import htsjdk.tribble.Feature;
import org.junit.Test;

import java.io.ByteArrayInputStream;
import java.util.List;

import static junit.framework.Assert.assertEquals;

/**
 * Created with IntelliJ IDEA.
 * User: jrobinso
 * Date: 6/19/12
 * Time: 1:13 PM
 * To change this template use File | Settings | File Templates.
 */
public class GenbankParserTest {



    @Test
    public void testReadSequence() throws Exception {

        String testFile = TestUtils.DATA_DIR + "gbk/pten_test.gbk";

        GenbankParser genbankParser = new GenbankParser(testFile);
        genbankParser.readFeatures(true);

        String expectedChr = "NT_030059";
        assertEquals(expectedChr, genbankParser.getChr());

        // The genome ID is the versioned accession.  The sequence name stays unversioned.
        assertEquals("NT_030059.13", genbankParser.getGenomeId());

        String[] expectedTypes = {"gene", "mRNA", "CDS", "gene", "variation", "variation"};
        int[] expectedStarts = {0, 0, 1032, 82042, -79, 10554};
        int[] expectedEnds = {105338, 105338, 102035, 82643, -78, 10555};

        List<Feature> features = genbankParser.getFeatures();
        for (int i=0; i<expectedTypes.length; i++) {
            BasicFeature bf = (BasicFeature) features.get(i);
            assertEquals(expectedTypes[i], bf.getType());
            assertEquals(expectedStarts[i], bf.getStart());
            assertEquals(expectedEnds[i], bf.getEnd());
        }


        //       61 ttccgaggcg cccgggctcc cggcgcggcg gcggaggggg cgggcaggcc ggcgggcggt
        String chr = genbankParser.getChr();
        int start = 60;
        int end = 70;
        String expectedSequence = "ttccgaggcg";
        byte[] seqbytes = genbankParser.getSequence(chr, start, end);
        String sequence = new String(seqbytes);
        assertEquals(expectedSequence, sequence);

        // Test end of sequence
        expectedSequence = "tcttgtca";
        end = 105338;
        start = end - expectedSequence.length();
        seqbytes = genbankParser.getSequence(chr, start, end);
        sequence = new String(seqbytes);
        assertEquals(expectedSequence, sequence);


        assertEquals(105338, genbankParser.getSequenceLenth());


    }

    private static final String ORIGIN = "ORIGIN\n        1 acgtacgtac\n//\n";

    /**
     * Parse a record with the given feature table, followed by the sequence or by another end of the record.
     */
    private static GenbankParser parseRecord(String featureTable, String end) throws Exception {
        String record = "LOCUS       TEST 6000 bp DNA linear\nACCESSION   TEST\n" +
                "FEATURES             Location/Qualifiers\n" + featureTable + end;
        GenbankParser genbankParser = new GenbankParser();
        genbankParser.readFeatures(new ByteArrayInputStream(record.getBytes()), true);
        return genbankParser;
    }

    private static final String Q = "                     ";   // Qualifiers start at column 22

    @Test
    public void testLastQualifier() throws Exception {

        List<Feature> features = parseRecord(
                "     source          1..6000\n" +
                        Q + "/organism=\"abc\"\n" +
                        "     gene            10..20\n" +
                        Q + "/locus_tag=\"abc_1\"\n" +
                        "     CDS             10..20\n" +
                        Q + "/locus_tag=\"abc_1\"\n" +
                        Q + "/product=\"first line\n" +
                        Q + "second line\"\n" +
                        "     repeat_region   complement(30..40)\n" +
                        "     gene            50..60\n" +
                        Q + "/locus_tag=\"abc_2\"\n" +
                        Q + "/gene=\"abc\"\n", ORIGIN).getFeatures();

        assertEquals(4, features.size());
        BasicFeature gene = (BasicFeature) features.get(0);
        assertEquals("abc_1", gene.getAttribute("locus_tag"));
        assertEquals("first line second line", ((BasicFeature) features.get(1)).getAttribute("product"));

        // A feature without qualifiers has its location
        BasicFeature repeat = (BasicFeature) features.get(2);
        assertEquals(29, repeat.getStart());
        assertEquals(40, repeat.getEnd());

        BasicFeature last = (BasicFeature) features.get(3);
        assertEquals(49, last.getStart());
        assertEquals("abc_2", last.getAttribute("locus_tag"));
        assertEquals("abc", last.getName());
    }

    @Test
    public void testQualifierValues() throws Exception {

        List<Feature> features = parseRecord(
                "     CDS             join(10..20,\n" +
                        Q + "30..40)\n" +
                        Q + "/note=\"a=b; c=d\"\n" +
                        Q + "/function=\"either this and\n" +
                        Q + "/or that, a \"\"quoted\"\" word and\n" +
                        Q + "/codon_start=2 in the text\"\n" +
                        Q + "/pseudo\n" +
                        Q + "/transl_except=(pos:join(10..11,\n" +
                        Q + "15..15),aa:TERM)\n" +
                        Q + "/codon_start=1\n" +
                        Q + "/translation=\"MTAII\n" +
                        Q + "KEIVS\"\n" +
                        "     gene            50..60\n" +
                        Q + "/gene=\"abc\"\n", ORIGIN).getFeatures();

        assertEquals(2, features.size());
        BasicFeature cds = (BasicFeature) features.get(0);
        assertEquals(9, cds.getStart());
        assertEquals(40, cds.getEnd());
        assertEquals(2, cds.getExons().size());
        assertEquals("a=b; c=d", cds.getAttribute("note"));
        assertEquals("either this and /or that, a \"quoted\" word and /codon_start=2 in the text", cds.getAttribute("function"));
        assertEquals("1", cds.getAttribute("codon_start"));
        assertEquals("(pos:join(10..11,15..15),aa:TERM)", cds.getAttribute("transl_except"));
        assertEquals("MTAIIKEIVS", cds.getAttribute("translation"));
        assertEquals("abc", ((BasicFeature) features.get(1)).getAttribute("gene"));
    }

    @Test
    public void testEndOfFeatureTable() throws Exception {

        String contig = "CONTIG      join(CP000001.1:1..5000,\n            CP000002.1:1..1000)\n";
        String nextRecord = "LOCUS       TEST2 6000 bp DNA linear\nACCESSION   TEST2\n" + ORIGIN;

        // The end of the record, and the sequence length expected
        String[] ends = {contig + ORIGIN, "//\n" + nextRecord, contig + "//\n" + nextRecord, ""};
        int[] expectedLengths = {10, 0, 0, 0};

        for (int i = 0; i < ends.length; i++) {
            GenbankParser genbankParser = parseRecord(
                    "     gene            50..60\n" +
                            Q + "/gene=\"abc\"\n", ends[i]);
            List<Feature> features = genbankParser.getFeatures();
            assertEquals(1, features.size());
            assertEquals(49, features.get(0).getStart());
            assertEquals("abc", ((BasicFeature) features.get(0)).getAttribute("gene"));
            assertEquals(expectedLengths[i], genbankParser.getSequenceLenth());
        }
    }

    @Test
    public void testLocationsInAnotherSequence() throws Exception {

        List<Feature> features = parseRecord(
                "     CDS             join(J00194.1:100..202,10..20,30..40)\n" +
                        Q + "/gene=\"abc\"\n" +
                        "     CDS             J00194.1:100..202\n" +
                        Q + "/gene=\"ghi\"\n" +
                        "     variation       J00194.1:100\n" +
                        "     variation       join(J00194.1:100,65)\n" +
                        Q + "/gene=\"mno\"\n" +
                        "     CDS             join(complement(J00194.1:100..202),82..84,86..88)\n" +
                        Q + "/gene=\"pqr\"\n" +
                        "     gene            70..80\n" +
                        Q + "/gene=\"jkl\"\n", ORIGIN).getFeatures();

        String[] expectedNames = {"abc", "mno", "pqr", "jkl"};
        int[] expectedStarts = {9, 64, 81, 69};
        int[] expectedEnds = {40, 65, 88, 80};
        assertEquals(expectedNames.length, features.size());
        for (int i = 0; i < expectedNames.length; i++) {
            BasicFeature bf = (BasicFeature) features.get(i);
            assertEquals(expectedNames[i], bf.getName());
            assertEquals(expectedStarts[i], bf.getStart());
            assertEquals(expectedEnds[i], bf.getEnd());
        }
        assertEquals(Strand.POSITIVE, ((BasicFeature) features.get(2)).getStrand());
    }

    @Test
    public void testSinglePositions() throws Exception {

        // A base, a base at an end that is not known, and a site between two bases
        List<Feature> features = parseRecord(
                "     variation       467\n" +
                        "     variation       complement(<345)\n" +
                        "     variation       >350\n" +
                        "     variation       123^124\n", ORIGIN).getFeatures();

        int[] expectedStarts = {466, 344, 349, 122};
        assertEquals(expectedStarts.length, features.size());
        for (int i = 0; i < expectedStarts.length; i++) {
            assertEquals(expectedStarts[i], features.get(i).getStart());
            assertEquals(expectedStarts[i] + 1, features.get(i).getEnd());
        }
    }

    /**
     *  variation       -78
     /gene="PTEN"
     /replace="a"
     /replace="g"
     /db_xref="HGMD_null"
     variation       10555
     *
     *      gene            1..105338
     /gene="PTEN"
     /note="Derived by automated computational analysis using
     gene prediction method: BestRefseq."
     /db_xref="GeneID:5728"
     /db_xref="HGNC:9588"
     /db_xref="HPRD:03431"
     /db_xref="MIM:601728"
     mRNA            join(1..1111,30588..30672,62076..62120,67609..67652,
     69576..69814,88681..88822,94416..94582,97457..97681,
     101850..105338)
     /gene="PTEN"
     /product="phosphatase and tensin homolog"
     /exception="unclassified transcription discrepancy"
     /note="Derived by automated computational analysis using
     gene prediction method: BestRefseq."
     /transcript_id="NM_000314.4"
     /db_xref="GI:110224474"
     /db_xref="GeneID:5728"
     /db_xref="HGNC:9588"
     /db_xref="HPRD:03431"
     /db_xref="MIM:601728"
     CDS             join(1033..1111,30588..30672,62076..62120,67609..67652,
     69576..69814,88681..88822,94416..94582,97457..97681,
     101850..102035)
     /gene="PTEN"
     /note="Derived by automated computational analysis using
     gene prediction method: BestRefseq."
     /codon_start=1
     /product="phosphatidylinositol-3,4,5-trisphosphate
     3-phosphatase and dual-specificity protein phosphatase
     PTEN"
     /protein_id="NP_000305.3"
     /db_xref="GI:73765544"
     /db_xref="GeneID:5728"
     /db_xref="HGNC:9588"
     /db_xref="HPRD:03431"
     /db_xref="MIM:601728"
     gene            82043..82643
     /gene="RPL11P3"
     /gene_synonym="RPL11_2_1077"
     /note="Derived by automated computational analysis using
     gene prediction method: Curated Genomic."
     /pseudo
     /db_xref="GeneID:100271271"
     /db_xref="HGNC:36342"
     */
}
