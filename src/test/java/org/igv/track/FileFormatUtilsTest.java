package org.igv.track;

import htsjdk.samtools.seekablestream.SeekableStream;
import junit.framework.TestCase;
import org.igv.util.TestUtils;
import org.igv.util.stream.IGVSeekableStreamFactory;

public class FileFormatUtilsTest extends TestCase {

    public void testIsBAM() throws Exception {
        String path = TestUtils.DATA_DIR + "bam/NA12878.SLX.sample.bam";
        boolean b = FileFormatUtils.isBAM(path);
        assertTrue(b);

    }

    public void testDetermineFormat() throws Exception {
        String bamFIle = TestUtils.DATA_DIR + "bam/NA12878.SLX.sample.bam";
        String format = FileFormatUtils.determineFormat(bamFIle);
        assertEquals("bam", format);

        String cramFile = TestUtils.DATA_DIR + "cram/cram_with_bai_index.cram";
        format = FileFormatUtils.determineFormat(cramFile);
        assertEquals("cram", format);

        String vcfFile = TestUtils.DATA_DIR + "vcf/ex2.vcf";
        format = FileFormatUtils.determineFormat(vcfFile);
        assertEquals("vcf", format);

        String gffFile = TestUtils.DATA_DIR + "gff/gene.sorted.gff3";
        format = FileFormatUtils.determineFormat(gffFile);
        assertEquals("gff3", format);

        String tdfFile = TestUtils.DATA_DIR + "tdf/NA12878.SLX.egfr.sam.tdf";
        format = FileFormatUtils.determineFormat(tdfFile);
        assertEquals("tdf", format);

        String unknown = TestUtils.DATA_DIR + "testgzip.fasta.gz";
        format = FileFormatUtils.determineFormat(unknown);
        assertNull(format);

        String sampleInfoFile = "https://raw.githubusercontent.com/igvteam/igv-data/refs/heads/main/data/test/gbm/sampleTable.txt";
        format = FileFormatUtils.determineFormat(sampleInfoFile);
        assertEquals("sampleinfo", format);

        String wigFile = TestUtils.DATA_DIR + "wig/dm3_var_sample.wig";
        format = FileFormatUtils.determineFormat(wigFile);
        assertEquals("wig", format);
    }

    public void testBCF() throws Exception {
        String bcfFile = TestUtils.DATA_DIR + "bcf/ex2.bcf";
        assertEquals("bcf", FileFormatUtils.determineFormat(bcfFile));
    }

    /**
     * Comment lines before the track line should not prevent its type from being found (#1637)
     */
    public void testCommentBeforeTrackLine() {
        String contents = "#comment\n# another comment\ntrack type=interact name=\"test\"\nchr3\t100\t200\n";
        assertEquals("interact", FileFormatUtils.determineFormat(contents.getBytes()));
    }
}
