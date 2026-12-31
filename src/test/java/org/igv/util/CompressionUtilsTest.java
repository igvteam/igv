package org.igv.util;

import org.junit.Test;

import java.io.File;

import static org.junit.Assert.*;

/**
 * User: jrobinso
 * Date: Mar 20, 2010
 */
public class CompressionUtilsTest {

    CompressionUtils compressionUtils = new CompressionUtils();

    @Test
    public void testCompression() {
        int sz = 1000000;
        byte[] uncompressedBytes = new byte[sz];
        for (int i = 0; i < sz; i++) {
            uncompressedBytes[i] = (byte) (Math.sin(i) * 100);
        }

        byte[] compressedBytes = compressionUtils.compress(uncompressedBytes);
        byte[] result = compressionUtils.decompress(compressedBytes);

        assertEquals(uncompressedBytes.length, result.length);
        for (int i = 0; i < result.length; i++) {
            assertEquals(uncompressedBytes[i], result[i]);
        }
    }

    @Test
    public void testDecompressEmpty() {
        assertEquals(0, compressionUtils.decompress(new byte[0]).length);
        assertEquals(0, compressionUtils.decompress(null, 100).length);
    }

    @Test
    public void testDecompressExactSize() {
        int sz = 100000;
        byte[] uncompressedBytes = new byte[sz];
        for (int i = 0; i < sz; i++) {
            uncompressedBytes[i] = (byte) (Math.sin(i) * 100);
        }

        // The size estimate is exact, the stream inflates in a single pass
        byte[] compressedBytes = compressionUtils.compress(uncompressedBytes);
        assertArrayEquals(uncompressedBytes, compressionUtils.decompress(compressedBytes, sz));
    }

    @Test
    public void testCompressionChunked() {
        int sz = 1000000;
        byte[] uncompressedBytes = new byte[sz];
        for (int i = 0; i < sz; i++) {
            uncompressedBytes[i] = (byte) (Math.sin(i) * 100);
        }

        // Compress the data in 32k chunks
        int chunkSize = 32000;
        byte[] compressedBytes = compressionUtils.compress(uncompressedBytes, chunkSize);

        // Decompress.  Pass an incorrect chunk size (too small), it should still decompress correctly
        byte[] result = compressionUtils.decompress(compressedBytes, chunkSize - 1000);
        assertEquals(uncompressedBytes.length, result.length);
        for (int i = 0; i < result.length; i++) {
            assertEquals(uncompressedBytes[i], result[i]);
        }

        // Decompress.  Pass an incorrect chunk size (too large), it should still decompress correctly
        result = compressionUtils.decompress(compressedBytes, chunkSize + 1000);
        assertEquals(uncompressedBytes.length, result.length);
        for (int i = 0; i < result.length; i++) {
            assertEquals(uncompressedBytes[i], result[i]);
        }

        // Decompress.  Pass an unusable size estimate (zero or negative), it should still decompress correctly
        assertArrayEquals(uncompressedBytes, compressionUtils.decompress(compressedBytes, 0));
        assertArrayEquals(uncompressedBytes, compressionUtils.decompress(compressedBytes, -1));
    }

    @Test
    public void testUngzipFile_01() throws Exception {
        String inPath = TestUtils.DATA_DIR + "largegzdata.gz";
        int expSize = 23743;
        tstUngzipFile(inPath, expSize);
    }

    @Test
    public void testUngzipFile_02() throws Exception {
        String inPath = TestUtils.DATA_DIR + "testgzip.fasta.gz";
        int expSize = 775;
        tstUngzipFile(inPath, expSize);
    }

    private void tstUngzipFile(String inPath, int expSize) throws Exception {

        String outPath = inPath.substring(0, inPath.length() - 3);
        File outFile = new File(outPath);
        outFile.delete();
        outFile.deleteOnExit();
        assertFalse(outFile.exists());

        CompressionUtils.ungzipFile(inPath, outPath);
        assertTrue(outFile.exists());

        assertEquals(expSize, outFile.length());

    }

}
