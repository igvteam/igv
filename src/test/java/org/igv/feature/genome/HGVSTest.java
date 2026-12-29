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
import java.util.List;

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
        assertEquals("NM_000546.6:c.-29G>C", HGVS.createHGVSAnnotation(genome, "chr17", 7687376, (byte) 'C', (byte) 'G'));
        assertEquals(7687376, HGVS.search("NM_000546.6:c.-29G>C", genome).getStart());
        assertEquals("NM_000546.6:c.-29+5G>C", HGVS.createHGVSAnnotation(genome, "chr17", 7687371, (byte) 'C', (byte) 'G'));
        assertEquals(7687371, HGVS.search("NM_000546.6:c.-29+5G>C", genome).getStart());
    }

    /**
     * Single nucleotide variants with GRCh38 positions (1-based) from the ClinVar variant_summary file, covering both
     * strands for each region of the transcript.
     */
    @Test
    public void testClinvarPositions() throws Exception {

        Object[][] variants = {
                // 5' UTR, on the far side of an intron from the coding sequence
                {"NM_000059.4:c.-40G>A", "chr13", 32315667},     // BRCA2 +
                {"NM_004985.5:c.-27C>T", "chr12", 25250766},     // KRAS -
                // 5' UTR intron
                {"NM_000059.4:c.-39-2A>G", "chr13", 32316420},   // BRCA2 +
                {"NM_007294.4:c.-20+13C>T", "chr17", 43125258},  // BRCA1 -
                // 3' UTR intron
                {"NM_000455.5:c.*16+10G>A", "chr19", 1226673},   // STK11 +
                {"NM_000256.3:c.*27-44C>A", "chr11", 47331760},  // MYBPC3 -
                // Downstream of a transcript gap
                {"NM_015691.5:c.1738C>T", "chrX", 10117422},     // WWC3 +
                {"NM_152503.8:c.1076A>G", "chr20", 37155091},    // MROH8 -
                {"NM_012234.7:c.*345G>A", "chr3", 72378041},     // RYBP -
                // Non-coding transcripts
                {"NR_046473.1:n.1050-132C>A", "chr14", 100836035},  // +
                {"NR_047574.1:n.452-10G>A", "chr3", 194589845},     // +, downstream of a gap
                {"NR_001566.3:n.408C>G", "chr3", 169764653},        // TERC -
        };

        for (Object[] v : variants) {
            String hgvs = (String) v[0];
            int position = (Integer) v[2];
            SearchCommand.SearchResult result = HGVS.search(hgvs, genome);
            assertEquals(hgvs, v[1], result.getChr());
            assertEquals(hgvs, position - 1, result.getStart());
            assertEquals(hgvs, position, result.getEnd());
        }
    }

    /**
     * Each end of a range is mapped separately.  Ranges (1-based) are from the ClinVar variant_summary file.
     */
    @Test
    public void testRanges() throws Exception {

        Object[][] variants = {
                // Intron to exon
                {"NM_000548.5:c.2356-1_2356delinsTT", "chr16", 2074199, 2074200},   // TSC2 +
                {"NM_007294.4:c.5278-35_5317del", "chr17", 43051078, 43051152},     // BRCA1 -
                // 5' UTR to coding
                {"NM_000179.3:c.-1_6delinsACCT", "chr2", 47783233, 47783239},       // MSH6 +
                // Coding to 3' UTR intron
                {"NM_000477.7:c.1825_*23+1delinsAAAAT", "chr4", 73420293, 73420322}, // ALB +
                // Non-coding transcript
                {"NR_027928.2:n.3441-17_3441del", "chr22", 50571043, 50571060},
                // In a repeat, the name is of the position furthest along the transcript.  The location is left aligned
                {"NM_003073.5:c.363-14_363-3del", "chr22", 23800928, 23800939},     // SMARCB1 +
                // A deletion-insertion is not moved
                {"NM_003073.5:c.363-14_363-3delinsA", "chr22", 23800930, 23800941},
        };

        for (Object[] v : variants) {
            String hgvs = (String) v[0];
            SearchCommand.SearchResult result = HGVS.search(hgvs, genome);
            assertEquals(hgvs, v[1], result.getChr());
            assertEquals(hgvs, (Integer) v[2] - 1, result.getStart());
            assertEquals(hgvs, ((Integer) v[3]).intValue(), result.getEnd());
        }

        // An uncertain range can not be located
        assertEquals(SearchCommand.ResultType.ERROR, HGVS.search("NM_000546.6:c.96+?_97-?del", genome).getType());
        assertEquals(SearchCommand.ResultType.ERROR, HGVS.search("NC_000017.11:g.7676154_?del", genome).getType());
    }

    /**
     * A substitution whose reference base differs from the genome is an error, the location is not the one intended.
     */
    @Test
    public void testReferenceBase() throws Exception {

        // TP53 is on the - strand, the genome has G at chr17:7676154
        assertEquals(7676153, HGVS.search("NM_000546.6:c.215C>G", genome).getStart());
        SearchCommand.SearchResult result = HGVS.search("NM_000546.6:c.215G>C", genome);
        assertEquals(SearchCommand.ResultType.ERROR, result.getType());
        assertTrue(result.getMessage().contains("reference base"));

        // A gene symbol does not identify the transcript, the message does
        assertTrue(HGVS.search("TP53:c.215G>C", genome).getMessage().startsWith("TP53:c.215G>C (transcript NM_000546.6):"));

        assertEquals(SearchCommand.ResultType.ERROR, HGVS.search("NC_000017.11:g.7676154C>G", genome).getType());

        // SHANK3, the transcript has C at c.1568 where the genome has T
        assertEquals(50697557, HGVS.search("NM_001372044.2:c.1568C>G", genome).getStart());
        // The same by gene symbol, the transcript found for it has the differences
        assertEquals(50697557, HGVS.search("SHANK3:c.1568C>G", genome).getStart());
    }

    /**
     * The base after the end of a transcript is not in it, the notation is genomic.  TP53 ends at chr17:7687490.
     */
    @Test
    public void testAnnotationPastTranscriptEnd() throws Exception {
        assertTrue(HGVS.createHGVSAnnotation(genome, "chr17", 7687489, (byte) 'C', (byte) 'G').startsWith("NM_000546.6:c.-142"));
        assertTrue(HGVS.createHGVSAnnotation(genome, "chr17", 7687490, (byte) 'C', (byte) 'G').contains(":g.7687491"));
    }

    /**
     * The type of a notation is the one that follows the accession, here "c".  The inserted sequence is given as
     * a genomic position of another sequence.
     */
    @Test
    public void testNotationWithinNotation() throws Exception {
        SearchCommand.SearchResult result = HGVS.search("NM_000546.6:c.215_216delins[KY923049.1:g.1_466]", genome);
        assertEquals("chr17", result.getChr());
        assertEquals(7676152, result.getStart());
        assertEquals(7676154, result.getEnd());
    }

    /**
     * An intronic offset is counted from the last (+) or first (-) base of an exon.  Any other position is an error,
     * with a suggestion if a valid position is nearby.
     */
    @Test
    public void testIntronAnchor() throws Exception {

        // TP53, c.96 is the last base of an exon and c.97 the first base of the next
        assertEquals(7676380, HGVS.search("NM_000546.6:c.96+1", genome).getStart());
        SearchCommand.SearchResult result = HGVS.search("NM_000546.6:c.95+1", genome);
        assertEquals(SearchCommand.ResultType.ERROR, result.getType());
        assertTrue(result.getMessage().endsWith("Did you mean c.96+1?"));
        assertTrue(HGVS.search("NM_000546.6:c.98-2", genome).getMessage().endsWith("Did you mean c.97-2?"));
        assertTrue(HGVS.search("NM_000546.6:c.-30+5G>C", genome).getMessage().endsWith("Did you mean c.-29+5?"));

        // A position upstream of the transcript is not in an exon, the offset is a plain count of bases
        assertEquals(SearchCommand.ResultType.LOCUS, HGVS.search("NM_000546.6:c.-300+200", genome).getType());

        // PHF6, the coding sequence ends at the end of an exon.  ClinVar names the intron c.*1098+1
        assertEquals(134425330, HGVS.search("NM_001015877.2:c.1098+1G>T", genome).getStart());
        assertEquals(SearchCommand.ResultType.ERROR, HGVS.search("NM_001015877.2:c.*1098+1G>T", genome).getType());
    }

    /**
     * Each term of a search is located separately, and a pasted en dash is read as a minus sign.
     */
    @Test
    public void testSearchCommand() throws Exception {

        String search = "NM_000546.6:c.215C>G NM_000546.6:c.97\u20132";
        List<SearchCommand.SearchResult> results = new SearchCommand(null, search).runSearch(search);
        assertEquals(2, results.size());
        assertEquals(7676153, results.get(0).getStart());
        assertEquals(7676273, results.get(1).getStart());

        // The protein change at the end of a ClinVar name is ignored
        search = "NM_000546.6(TP53):c.215C>G (p.Pro72Arg)";
        results = new SearchCommand(null, search).runSearch(search);
        assertEquals(1, results.size());
        assertEquals(7676153, results.get(0).getStart());
    }

    /**
     * BRAF has a MANE Select and a MANE Plus Clinical transcript, a gene symbol refers to MANE Select (V600E).
     */
    @Test
    public void testGeneSymbolManeSelect() throws Exception {
        assertEquals(140753335, HGVS.search("BRAF:c.1799T>A", genome).getStart());
        assertEquals(140753335, HGVS.search("NM_001374258.1:c.1919T>A", genome).getStart());
        assertTrue(HGVS.createHGVSAnnotation(genome, "chr7", 140753335, (byte) 'A', (byte) 'T').startsWith("NM_004333.6:c.1799"));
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

        // Position confirmed with VariantValidator.  UCSC's older refSeqHistorical.bb file has the wrong coding start
        assertEquals(7676153, HGVS.search("NM_000546.5:c.215C>G", genome).getStart());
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
        // The transcript is on the - strand and ends at 1997842, n.-1 is the next base.  The deletion is
        // n.-7080 (2004922) to n.-1781 (1999623), left aligned by one base
        assertEquals(1999621, result.getStart());
        assertEquals(2004921, result.getEnd());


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
