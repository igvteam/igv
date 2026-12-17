package org.igv.feature.genome;

import org.igv.AbstractHeadlessTest;
import org.igv.feature.BasicFeature;
import org.igv.feature.IGVFeature;
import org.igv.feature.tribble.UCSCGeneTableCodec;
import org.igv.ui.action.SearchCommand;
import org.igv.util.ParsingUtils;
import org.igv.util.TestUtils;
import org.junit.BeforeClass;
import org.junit.Test;

import java.io.BufferedReader;

import static junit.framework.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

/**
 * @author Jim Robinson
 * @date 10/31/11
 */
public class HGVSTest extends AbstractHeadlessTest {

    private static Genome genome;

    @BeforeClass
    public static void setUpGenome() throws Exception {
        String genomePath = TestUtils.DATA_DIR + "genomes/hg38.json";
        genome = GenomeManager.getInstance().loadGenome(genomePath);

        // The tracks aren't actually loaded, so we need to manually load the gene features
        String featureURL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeq.txt.gz";
        UCSCGeneTableCodec codec = new UCSCGeneTableCodec(UCSCGeneTableCodec.Type.GENEPRED, genome);
        try (BufferedReader reader = ParsingUtils.openBufferedReader(featureURL)) {
            String line;
            while ((line = reader.readLine()) != null) {
                IGVFeature feature = codec.decode(line);
                genome.getFeatureDB().addFeature(feature);
            }
        }
    }


    @Test
    public void testIsValidHGVS() {
        // Note: This validation is permissive - we only check if we can parse positions, not strict HGVS syntax
        assertTrue(HGVS.isValidHGVS("NC_000017.11:g.7579472C>G"));
        assertTrue(HGVS.isValidHGVS("NC_000017.11:g.7579472"));
        assertTrue(HGVS.isValidHGVS("NM_000546.5:c.215C>G"));
        assertTrue(HGVS.isValidHGVS("ENST00000380152.6:c.215C>G"));
        assertTrue(HGVS.isValidHGVS("NR_046018.2:n.100"));
        assertTrue(HGVS.isValidHGVS("NR_046018.2:n.100A>G"));
        assertFalse(HGVS.isValidHGVS("Invalid_HGVS_String"));
        assertFalse(HGVS.isValidHGVS("No_Colon_Or_Type"));
    }

    @Test
    public void testGenomeSearch() throws Exception {

        String hgvs = "NC_000017.11:g.7579472C>G";
        assertTrue(HGVS.isValidHGVS(hgvs));
        SearchCommand.SearchResult result = HGVS.search(hgvs, genome);
        assertEquals("chr17", result.getChr());
        assertEquals(7579471, result.getStart());

        // From UCSC tests
        // chr1	11850845	11867218	NC_000001.11:g.11850846_11867218dup16373	0	+
        hgvs = "NC_000001.11:g.11850846_11867218dup16373";
        assertTrue(HGVS.isValidHGVS(hgvs));
        result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        assertEquals(11850845, result.getStart());

        // chr1	16782350	17359598	NC_000001.11:g.16782351_17359598del577248	0	+
        hgvs = "NC_000001.11:g.16782351_17359598del577248";
        assertTrue(HGVS.isValidHGVS(hgvs));
        result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        assertEquals(16782350, result.getStart());

        // chr1	35570363	35656664	NC_000001.11:g.35570364_35656664dup86301	0	+
        hgvs = "NC_000001.11:g.35570364_35656664dup86301";
        assertTrue(HGVS.isValidHGVS(hgvs));
        result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        assertEquals(35570363, result.getStart());

    }

    @Test
    public void testCodingSearch() throws Exception {

        String hgvs = "NM_000546.6(TP53):c.815T>G";
        assertTrue(HGVS.isValidHGVS(hgvs));
        SearchCommand.SearchResult result = HGVS.search(hgvs, genome);
        assertEquals("chr17", result.getChr());
        assertEquals(7673804, result.getStart());

    }

    /**
     * SHANK3 transcript NM_001372044.2 has 39 coding bases, c.1528_1566, that are missing from hg38 (issue #1950).
     * Expected position is from VariantValidator.
     */
    @Test
    public void testTranscriptGap() throws Exception {

        SearchCommand.SearchResult result = HGVS.search("NM_001372044.2:c.5020C>G", genome);
        assertEquals("chr22", result.getChr());
        assertEquals(50730910, result.getStart());

        // Same codon
        result = HGVS.search("NM_001372044.2:p.Arg1674Gly", genome);
        assertEquals(50730910, result.getStart());
        assertEquals(50730913, result.getEnd());

        // Last base before the gap, first base in the gap, first base after the gap
        assertEquals(50695045, HGVS.search("NM_001372044.2:c.1527", genome).getStart());
        assertNull(HGVS.search("NM_001372044.2:c.1528", genome));
        assertEquals(50697556, HGVS.search("NM_001372044.2:c.1567", genome).getStart());

        // RYBP, the first 213 bases of the transcript (c.-183_30) do not align to the genome
        assertNull(HGVS.search("NM_012234.7:c.30", genome));
        assertEquals(72446622, HGVS.search("NM_012234.7:c.31", genome).getStart());

        // OAZ1, c.205 is skipped by a ribosomal frameshift and is not part of a codon
        assertEquals(2271443, HGVS.search("NM_004152.3:c.206", genome).getStart());
        assertEquals(2271443, HGVS.search("NM_004152.3:p.69", genome).getStart());
    }

    /**
     * UTR positions are counted along the exons.  The TP53 5' UTR is split by an intron between c.-29 and c.-28.
     */
    @Test
    public void testUTR() throws Exception {

        // First base of the 3' UTR
        assertEquals("NM_000546.6:c.*1C>G", HGVS.createHGVSAnnotation(genome, "chr17", 7669607, (byte) 'G', (byte) 'C'));
        assertEquals(7669607, HGVS.search("NM_000546.6:c.*1C>G", genome).getStart());

        // Last base of exon 1, and the adjacent intron
        assertEquals("NM_000546.6:c.-29C>G", HGVS.createHGVSAnnotation(genome, "chr17", 7687376, (byte) 'G', (byte) 'C'));
        assertEquals(7687376, HGVS.search("NM_000546.6:c.-29C>G", genome).getStart());
        assertEquals("NM_000546.6:c.-29+5C>G", HGVS.createHGVSAnnotation(genome, "chr17", 7687371, (byte) 'G', (byte) 'C'));
        assertEquals(7687371, HGVS.search("NM_000546.6:c.-29+5C>G", genome).getStart());
    }

    // Test case adapted from ClinVar entry
    @Test
    public void testClinvar() throws Exception {
        String hgvs = "NC_000010.11:g.87863411C>G";
        assertTrue(HGVS.isValidHGVS(hgvs));
        SearchCommand.SearchResult result = HGVS.search(hgvs, genome);
        assertEquals("chr10", result.getChr());
        assertEquals(87863410, result.getStart());
    }


    @Test
    public void testSearchInIntrons() throws Exception {

        // Adapted from UCSC tests
        // chr1	11256193	11256194	NM_004958.3(MTOR):c.505-2A>G	0	-
        String hgvs = "ENST00000361445.9:c.505-2A>G";
        assertTrue(HGVS.isValidHGVS(hgvs));
        SearchCommand.SearchResult result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        assertEquals(11256193, result.getStart());

        hgvs = "NM_004958.4(MTOR):c.505-2A>G";
        assertTrue(HGVS.isValidHGVS(hgvs));
        result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        assertEquals(11256193, result.getStart());


        // chr1	11966984	11966985	NM_000302.3(PLOD1):c.1651-2delA	0	+
        hgvs = "ENST00000196061.5:c.1651-2delA";
        assertTrue(HGVS.isValidHGVS(hgvs));
        result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        assertEquals(11966984, result.getStart());

        // chr1	40257002	40257003	NM_005857.4(ZMPSTE24):c.-211-1058C>G	0	+
        hgvs = "ENST00000372759.4:c.-211-1058C>G";
        assertTrue(HGVS.isValidHGVS(hgvs));
        result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        assertEquals(40257002, result.getStart());

//        chr1	40073531	40073535	NM_000310.3(PPT1):c.*526_*529delATCA	0	-
        hgvs = "ENST00000642050.2:c.*526_*529delATCA";
        assertTrue(HGVS.isValidHGVS(hgvs));
        result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        assertEquals(40073531, result.getStart());
    }

    @Test
    public void testHistoricalRefseq() throws Exception {

        // Adapted from UCSC tests
        // chr1	11256193	11256194	NM_004958.3(MTOR):c.505-2A>G	0	-
        String hgvs = "NM_004958.3(MTOR):c.505-2A>G";
        assertTrue(HGVS.isValidHGVS(hgvs));
        SearchCommand.SearchResult result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        assertEquals(11256193, result.getStart());

        // chr1	11966984	11966985	NM_000302.3(PLOD1):c.1651-2delA	0	+
        hgvs = "NM_000302.3(PLOD1):c.1651-2delA";
        assertTrue(HGVS.isValidHGVS(hgvs));
        result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        assertEquals(11966984, result.getStart());

    }

    @Test
    public void testCreateAnnotation() throws Exception {

        // - strand gene, coding exon. Validated at ClinVar, genome location 17:7673596
        String expected = "NM_000546.6:c.932A>C";
        String hgvs = HGVS.createHGVSAnnotation(genome, "chr17", 7673595, (byte) 'T', (byte) 'G');
        assertEquals(expected, hgvs);

        // Validated at ClinVar, genome location 17:7666193
        expected = "NC_000017.11:g.7666193C>T";
        hgvs = HGVS.createHGVSAnnotation(genome, "chr17", 7666192, (byte) 'C', (byte) 'T');
        assertEquals(expected, hgvs);

        // + strand gene, intronic position.  Validated at ClinVar, genome location 17:7653504
        expected = "NM_001678.5:c.241+2T>C";
        hgvs = HGVS.createHGVSAnnotation(genome, "chr17", 7653503, (byte) 'T', (byte) 'C');
        assertEquals(expected, hgvs);

        // + strand gene, promoter region. Validated at ClinVar, genome location 10:87864254
        expected = "NM_000314.8:c.-216C>T";
        hgvs = HGVS.createHGVSAnnotation(genome, "chr10", 87864253, (byte) 'C', (byte) 'T');
        assertEquals(expected, hgvs);
    }

    @Test
    public void testProteinHGVS() {
        // Example single codon substitution (hypothetical)
        String hgvs = "ENST00000361445.9:p.77"; // Should map to codon for amino acid 77 of transcript
        assertTrue(HGVS.isValidHGVS(hgvs));
        SearchCommand.SearchResult result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        // Basic sanity: genomic span length should be 3 bases for a single codon
        assertEquals(3, result.getEnd() - result.getStart());

        // Range of codons
        hgvs = "ENST00000361445.9:p.77_78";
        assertTrue(HGVS.isValidHGVS(hgvs));
        result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        // Span should be >= 6 bases (2 codons) accounting for exon boundaries
        assertTrue(result.getEnd() - result.getStart() >= 6);


        // From UCSC
//    chr1	8361232	8361235	NP_036234.3:p.Thr758Serfs	0	-
        hgvs = "ENST00000400908.7:p.Thr758Serfs";
        assertTrue(HGVS.isValidHGVS(hgvs));
        result = HGVS.search(hgvs, genome);
        assertEquals("chr1", result.getChr());
        assertEquals(3, result.getEnd() - result.getStart());
        assertEquals(8361235, result.getEnd());

        //    chr1	155240657	155240660	NP_001005741.1:p.Leu29Alafs*18	0	-
//    chr1	9262270	9262273	NP_004276.2:p.Val320=	0	+
    }


    @Test
    public void testNonCodingTranscriptNotation() {

//        This HGVS notation represents:
//
//        - **`NR_002196.3`**: RefSeq accession for a non-coding RNA transcript (NR prefix indicates non-coding)
//        - **`(H19)`**: Gene name H19
//                - **`n.`**: Non-coding transcript notation (used for non-coding RNAs like lncRNAs, not mRNA)
//        - **`-7080_-1781`**: Range from position -7080 to -1781 relative to the transcript start
//                - Negative positions indicate nucleotides upstream of the transcript start (position 1)
//        - This refers to a region in the 5' flanking sequence before the transcript begins
//                - **`del`**: Deletion variant
//
//        So this describes a **deletion spanning from 7080 bases upstream to 1781 bases upstream** of the H19
//        non-coding RNA transcript start site. The deletion is 5,300 bases long (7080 - 1781 + 1 = 5,300)
//        in the upstream regulatory region.

        String hgvs = "NR_002196.3(H19):n.-7080_-1781del";
        assertTrue(HGVS.isValidHGVS(hgvs));
        SearchCommand.SearchResult result = HGVS.search(hgvs, genome);
        assertEquals("chr11", result.getChr());
        assertEquals(1999623, result.getStart());  // HGVS is 1-based
        assertEquals(2004923, result.getEnd());


    }

    @Test
    public void testCreateHGVS() throws Exception {

        // WORK IN PROGRESS -----

        String maneTranscriptId = "ENST00000269305.9";
        IGVFeature retrievedTranscript = genome.getManeTranscriptAt("chr17", 7676401);
        assertEquals(maneTranscriptId, retrievedTranscript.getName());
        int cdPosition = ((BasicFeature) retrievedTranscript).genomeToCodingPosition(7676401 - 1) + 1;
        assertEquals(77, cdPosition);

        maneTranscriptId = "ENST00000361445.9";
        retrievedTranscript = genome.getManeTranscriptAt("chr1", 11256191);
        assertEquals(maneTranscriptId, retrievedTranscript.getName());
        cdPosition = ((BasicFeature) retrievedTranscript).genomeToCodingPosition(11256191) + 1;
        assertEquals(505, cdPosition);
    }
}
