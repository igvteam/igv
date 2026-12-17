package org.broad.igv.ucsc;

import org.broad.igv.util.TestUtils;
import org.junit.Test;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;

import static org.junit.Assert.*;

public class TrixTest {
    @Test
    public void testTrix() throws IOException {
        String ixFile = TestUtils.DATA_DIR + "bb/ixIxx/GCF_000009045.1_ASM904v1.ncbiGene.ix";
        String ixxFile = TestUtils.DATA_DIR + "bb/ixIxx/GCF_000009045.1_ASM904v1.ncbiGene.ixx";
        Trix trix = new Trix(ixxFile, ixFile);
        Map<String, String[]> results = trix.search("ykoX");
        String[] exactMatches = results.get("ykox");
        assertEquals("NP_389226.1", exactMatches[0]);

        String notfound = "zzzzzz";
        results = trix.search(notfound);

    }

    /**
     * Index blocks can be larger than 64 kb, all terms in the block should be found.
     */
    @Test
    public void testLargeBlock() throws IOException {
        StringBuilder ix = new StringBuilder();
        for (int i = 0; i < 10000; i++) {
            ix.append(String.format("nm_%06d ID%d,1\n", i, i));
        }
        int nextBlock = ix.length();
        assertTrue(nextBlock > 2 * 65536);
        ix.append("zzz1 ID_LAST,1\n");

        Path ixFile = Files.createTempFile("trix", ".ix");
        Path ixxFile = Files.createTempFile("trix", ".ixx");
        try {
            Files.writeString(ixFile, ix);
            Files.writeString(ixxFile, String.format("nm_00%010X\nzzz1%010X\n", 0, nextBlock));
            Trix trix = new Trix(ixxFile.toString(), ixFile.toString());
            assertEquals("ID0", trix.search("nm_000000").get("nm_000000")[0]);
            assertEquals("ID9999", trix.search("nm_009999").get("nm_009999")[0]);
            // First term of a block
            assertEquals("ID_LAST", trix.search("zzz1").get("zzz1")[0]);
        } finally {
            Files.delete(ixFile);
            Files.delete(ixxFile);
        }
    }
}
