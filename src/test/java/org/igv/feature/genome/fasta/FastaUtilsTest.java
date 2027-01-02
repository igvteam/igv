package org.igv.feature.genome.fasta;

import org.igv.AbstractHeadlessTest;
import org.igv.exceptions.DataLoadException;
import org.igv.feature.genome.Genome;
import org.igv.feature.genome.GenomeManager;
import org.igv.util.TestUtils;
import org.junit.Test;

import java.io.File;
import java.nio.file.Files;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;

import static junit.framework.Assert.assertEquals;
import static junit.framework.Assert.assertFalse;
import static junit.framework.Assert.assertNotNull;

/**
 * User: jacob
 * Date: 2013-Mar-01
 */
public class FastaUtilsTest extends AbstractHeadlessTest {

    @Test
    public void testCreateIndex_01() throws Exception {
        String inPath = TestUtils.DATA_DIR + "fasta/ecoli_out.padded2.fasta";
        String outPath = tstCreateIndex(inPath);

        FastaIndex index = new FastaIndex(outPath);
        assertEquals(1, index.getSequenceNames().size());
        String contig = "NC_000913_bb";
        assertNotNull(index.getIndexEntry(contig));
    }

    public void tstCreateIndex_02(String inPath) throws Exception {
        String outPath = tstCreateIndex(inPath);

        FastaIndex index = new FastaIndex(outPath);
        assertEquals(2, index.getSequenceNames().size());
        String tA = "my:testA";
        String tG = "my:testG";
        String[] contigs = {tA, tG};
        for (String contig : contigs) {
            assertNotNull(index.getIndexEntry(contig));
        }

        FastaIndex.FastaSequenceIndexEntry entry = index.getIndexEntry(tA);
        int tAbasesPL = 58;

        //We assume that the test file will have LF line endings
        //regardless of the platform it's on. May change this in the future.
        //git default checkouts may change line endings
        int bytesAtEnd = TestUtils.getBytesAtEnd(inPath);

        int tAbytesPL = tAbasesPL + bytesAtEnd;

        assertEquals(tAbasesPL, entry.getBasesPerLine());
        assertEquals(tAbytesPL, entry.getBytesPerLine());
        assertEquals(9 + bytesAtEnd, entry.getPosition());
        int tAsize = 7 * tAbasesPL + 29;
        assertEquals(tAsize, entry.getSize());
        assertEquals(tA, entry.getContig());

        entry = index.getIndexEntry(tG);

        int tGbasesPL = 56;
        int tGbytesPL = tGbasesPL + bytesAtEnd;
        assertEquals(tGbasesPL, entry.getBasesPerLine());
        assertEquals(tGbytesPL, entry.getBytesPerLine());
        //Starting position is from tA start + tA length + length of header line
        //Since "size" is number of bases, and "position" is bytes, this
        //may look weird
        long tGpos = tAsize + 8*bytesAtEnd + index.getIndexEntry(tA).getPosition() + 9 + bytesAtEnd;
        assertEquals(tGpos, entry.getPosition());
        int tGsize = 5 * tGbasesPL + 26;
        assertEquals(tGsize, entry.getSize());
        assertEquals(tG, entry.getContig());

        GenomeManager manager = GenomeManager.getInstance();
        Genome genome = manager.loadGenome(inPath);
        String tAseq = new String(genome.getSequence(tA, 0, tAsize));
        assertEquals(tAsize, tAseq.length());
        String remmed = tAseq.replaceAll("A", "");
        assertEquals(0, remmed.length());

        String tGseq = new String(genome.getSequence(tG, 0, tGsize));
        assertEquals(tGsize, tGseq.length());
        remmed = tGseq.replaceAll("G", "");
        assertEquals(0, remmed.length());
    }


    @Test
    public void testCreateIndexUncompressed() throws Exception {
        String inPath = TestUtils.DATA_DIR + "fasta/fasta_2contigs.fa";
        tstCreateIndex_02(inPath);
    }

    @Test(expected = DataLoadException.class)
    public void testCreateIndexUneven() throws Exception {
        String inPath = TestUtils.DATA_DIR + "fasta/fasta_uneven.fa";
        tstCreateIndex(inPath);
    }

    @Test(expected = DataLoadException.class)
    public void testCreateIndexBlankLines() throws Exception {
        String inPath = TestUtils.DATA_DIR + "fasta/blank_lines.fas";
        tstCreateIndex(inPath);
    }

    static Map<String, Integer> testFastaBlanks;

    static {
        testFastaBlanks = new HashMap<String, Integer>(3);
        testFastaBlanks.put("Chrom1", 632);
        testFastaBlanks.put("Chrom2", 284);
        testFastaBlanks.put("Chrom3", 287);
    }

    @Test
    public void testCreateIndexTrailingBlank() throws Exception {
        String inPath = TestUtils.DATA_DIR + "fasta/trailing_line.fas";
        tstCreateIndexGoodBlanks(inPath, testFastaBlanks);
    }

    @Test
    public void testCreateIndexBlankBetweenContigs() throws Exception {
        String inPath = TestUtils.DATA_DIR + "fasta/blank_lines_betweencontigs.fas";
        tstCreateIndexGoodBlanks(inPath, testFastaBlanks);
    }


    private String tstCreateIndex(String inPath) throws Exception{
        String outPath = inPath + ".fai";
        File outFile = new File(outPath);
        outFile.delete();
        outFile.deleteOnExit();

        FastaUtils.createIndexFile(inPath, outPath);
        return outPath;
    }
    public void tstCreateIndexGoodBlanks(String inPath, Map<String, Integer> expectedSizes) throws Exception {
        String outPath = tstCreateIndex(inPath);

        FastaIndex seq = new FastaIndex(outPath);
        assertEquals(expectedSizes.size(), seq.getSequenceNames().size());
        for (String chrom : expectedSizes.keySet()) {
            assertEquals((int) expectedSizes.get(chrom), seq.getSequenceSize(chrom));
        }
    }

    @Test
    public void testCreateIndexLeadingComments() throws Exception {
        // Comments of different lengths, with empty and whitespace only lines between them
        String inPath = writeFasta(";a comment\n\n;a longer comment line\n  \n;x\n" +
                ">chr1 first\nACGTACGTAC\nGGGTTTAAAC\nTT\n>chr2\nTTTTGGGG\n");
        tstCreateIndex(inPath);

        FastaIndexedSequence seq = new FastaIndexedSequence(inPath);
        assertEquals(Arrays.asList("chr1", "chr2"), seq.getChromosomeNames());
        assertEquals(22, seq.getChromosomeLength("chr1"));
        assertEquals("ACGTACGTACGGGTTTAAACTT", new String(seq.getSequence("chr1", 0, 22)));
        assertEquals("TTTTGGGG", new String(seq.getSequence("chr2", 0, 8)));
    }

    @Test(expected = DataLoadException.class)
    public void testCreateIndexCommentBetweenContigs() throws Exception {
        tstCreateIndex(writeFasta(">chr1\nACGTACGTAC\nGGGTTTAAAC\n;comment\n>chr2\nTTTT\n"));
    }

    @Test(expected = DataLoadException.class)
    public void testCreateIndexCommentAtEnd() throws Exception {
        tstCreateIndex(writeFasta(">chr1\nACGTACGTAC\nGGGTTTAAAC\n;comment\n"));
    }

    private static String writeFasta(String content) throws Exception {
        File file = File.createTempFile("comments", ".fa", new File(TestUtils.TMP_OUTPUT_DIR));
        file.deleteOnExit();
        Files.writeString(file.toPath(), content);
        return file.getPath();
    }

    @Test(expected = DataLoadException.class)
    public void testCreateIndexDuplicateContigs() throws Exception{
        String inPath = TestUtils.DATA_DIR + "fasta/dup_contigs.fas";
        String outPath = TestUtils.TMP_OUTPUT_DIR + "tmp.fai";
        File outFile = new File(outPath);
        outFile.delete();
        outFile.deleteOnExit();

        try {
            FastaUtils.createIndexFile(inPath, outPath);
        } finally {
            // A failed run leaves neither a partial index nor its temporary file
            assertFalse(outFile.exists());
            assertFalse(new File(outPath + ".tmp").exists());
        }

    }

}
