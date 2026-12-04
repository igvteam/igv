package org.igv.feature.genome.fasta;

import org.igv.feature.genome.InMemorySequence;
import org.igv.util.TestUtils;
import org.junit.BeforeClass;
import org.junit.Test;

import java.io.IOException;
import java.util.Map;

import static org.junit.Assert.assertEquals;

/**
 * @author Jim Robinson
 * @date 3/26/12
 */
public class FastaSequenceParserTest {

    static InMemorySequence fastaSequence;

    @BeforeClass
    public static void setup() throws IOException {
        String path = TestUtils.DATA_DIR + "fasta/ecoli_out.padded.fasta";
        Map<String, byte[]> sequenceMap = FastaSequenceParser.parseFasta(path);
        fastaSequence = new InMemorySequence(sequenceMap);
    }

    @Test
    public void testReadSequence() throws Exception {


        String chr = "NC_000913_bb";
        int start = 2000;
        int end = 2040;

        // samtools faidx ecoli_out.padded.fasta NC_000913_bb:2001-2040
        String expectedSequence = "gaacccggtcattgttgactgcacttccagccaggcagtg";


        byte[] seq = fastaSequence.getSequence(chr, start, end);
        String seqString = new String(seq);


        assertEquals(expectedSequence, seqString);
    }

    @Test
    public void testReadEnd() throws Exception {

        String chr = "NC_000913_bb";
        int chrLen = 5081;
        int start = chrLen - 10;
        int end = chrLen + 10;
        byte[] bytes = fastaSequence.getSequence(chr, start, end);
        assertEquals(10, bytes.length);

        byte[] expectedSequence = "cattctgact".getBytes();

        for (int i = 0; i < 10; i++) {
            assertEquals(expectedSequence[i], bytes[i]);
        }
    }


}


