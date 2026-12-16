package org.igv.feature.genome.load;

import org.igv.feature.genome.Genome;
import org.igv.track.Track;
import org.igv.util.ResourceLocator;
import org.igv.util.TestUtils;
import org.junit.Test;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.List;

import static org.junit.Assert.*;

public class JsonGenomeLoaderTest {

    @Test
    public void loadGenome() throws IOException {
        String path = TestUtils.DATA_DIR + "genomes/json/hg38.json";
        JsonGenomeLoader loader = new JsonGenomeLoader(path);
        Genome genome = loader.loadGenome();

        assertEquals("hg38", genome.getId());
        assertEquals("Human (GRCh38/hg38)", genome.getDisplayName());

        List<ResourceLocator> annotationResources = genome.getAnnotationResources();
        assertEquals(1, annotationResources.size());
        ResourceLocator loc = annotationResources.get(0);
        assertEquals("Refseq All", loc.getName());
        assertEquals("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeq.txt.gz", loc.getPath());
        assertNull(loc.getVisibilityWindow());
    }

    /**
     * Paths relative to the genome json file are made absolute, including the MANE and rsdb files.
     */
    @Test
    public void relativePaths() throws IOException {
        // Canonical, as the temporary directory is a symbolic link on macOS
        File dir = Files.createTempDirectory("genome").toFile().getCanonicalFile();
        File json = new File(dir, "test.json");
        Files.writeString(json.toPath(), "{\"id\": \"test\", \"name\": \"test\", \"twoBitURL\": \"test.2bit\", " +
                "\"compressedIndexURL\": \"test.fa.gzi\", \"maneBbURL\": \"mane.bb\", \"maneTrixURL\": \"mane.ix\", " +
                "\"rsdbURL\": \"rsdb.bb\", \"refseqDiffURL\": \"diff.bb\"}");
        try {
            GenomeConfig config = new JsonGenomeLoader(json.getAbsolutePath()).loadGenomeConfig();
            assertEquals(new File(dir, "test.2bit").getAbsolutePath(), config.twoBitURL);
            assertEquals(new File(dir, "test.fa.gzi").getAbsolutePath(), config.compressedIndexURL);
            assertEquals(new File(dir, "mane.bb").getAbsolutePath(), config.maneBbURL);
            assertEquals(new File(dir, "mane.ix").getAbsolutePath(), config.maneTrixURL);
            assertEquals(new File(dir, "rsdb.bb").getAbsolutePath(), config.rsdbURL);
            assertEquals(new File(dir, "diff.bb").getAbsolutePath(), config.refseqDiffURL);
        } finally {
            json.delete();
            dir.delete();
        }
    }

    @Test
    public void loadDescriptor() {
    }
}
