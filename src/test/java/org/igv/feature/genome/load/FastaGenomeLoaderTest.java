package org.igv.feature.genome.load;

import org.igv.Globals;
import org.igv.feature.genome.Genome;
import org.igv.util.TestUtils;
import org.junit.Before;
import org.junit.Test;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

public class FastaGenomeLoaderTest {

    // Other tests set the headless flag, which selects the igvtools behavior of always creating an index
    @Before
    public void setup() {
        Globals.setHeadless(false);
    }

    /**
     * A fasta with uneven line lengths cannot be indexed, but can be loaded without an index.
     */
    @Test
    public void testNonIndexedFasta() throws Exception {

        String path = TestUtils.DATA_DIR + "fasta/fasta_uneven.fa";

        Genome genome = new FastaGenomeLoader(path).loadGenome();

        assertFalse("Index should not be created", new File(path + ".fai").exists());
        assertEquals(2, genome.getChromosomeNames().size());
        assertEquals(406, genome.getChromosome("my:testA").getLength());
        assertEquals(306, genome.getChromosome("my:testG").getLength());

        // Spans the short line in the middle of the first contig, and the end of the last contig
        assertEquals("AAAAAAAAAA", new String(genome.getSequence("my:testA", 198, 208)));
        assertEquals("GGGGGG", new String(genome.getSequence("my:testG", 300, 306)));

        // The genome definition, as saved in a session, restores the genome without an index
        Genome restored = new Genome(GenomeConfig.getGenomeConfig(genome.getConfig().toJSON()));
        assertEquals(306, restored.getChromosome("my:testG").getLength());
    }

    /**
     * Files that are not fasta are rejected, either at the first line or at the first invalid sequence character.
     */
    @Test
    public void testValidation() throws Exception {

        File dir = new File(TestUtils.TMP_OUTPUT_DIR);
        dir.mkdirs();

        File valid = new File(dir, "valid.fa");
        // The file starts with a byte order mark
        Files.writeString(valid.toPath(), "\uFEFF; comment\n\n>seq1 description\nACGTN-acgtn\n\n>prot\nMKV.L*\n");
        Genome genome = new FastaGenomeLoader(valid.getAbsolutePath()).loadGenome();
        assertEquals("ACGTN-acgtn", new String(genome.getSequence("seq1", 0, 11)));
        assertEquals(6, genome.getChromosome("prot").getLength());

        File notFasta = new File(dir, "notFasta.fa");
        Files.writeString(notFasta.toPath(), "chr1\t100\t200\n>seq1\nACGT\n");
        IOException e = assertThrows(IOException.class, () -> new FastaGenomeLoader(notFasta.getAbsolutePath()).loadGenome());
        assertTrue(e.getMessage(), e.getMessage().startsWith("Not a fasta file"));

        File badSequence = new File(dir, "badSequence.fa");
        Files.writeString(badSequence.toPath(), ">seq1\nACGT\nAC,GT\n");
        e = assertThrows(IOException.class, () -> new FastaGenomeLoader(badSequence.getAbsolutePath()).loadGenome());
        assertTrue(e.getMessage(), e.getMessage().contains("Unexpected character ',' in sequence seq1 at line 3"));
    }
}
