package org.igv.feature.genome;

import org.igv.AbstractHeadlessTest;
import org.igv.feature.Chromosome;
import org.igv.feature.IGVFeature;
import org.igv.feature.genome.load.GenomeConfig;
import org.igv.feature.genome.load.JsonGenomeLoader;
import org.igv.feature.tribble.UCSCGeneTableCodec;
import org.igv.ui.action.SearchCommand;
import org.igv.util.ParsingUtils;
import org.igv.util.TestUtils;
import org.junit.BeforeClass;
import org.junit.Test;

import java.io.BufferedReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

/**
 * Searches for the HGVS names of test/data/hgvs/clinvar.tsv, which must be found at the location ClinVar gives them.
 * All data is local, see test/data/hgvs/readme.txt.
 */
public class HGVSClinvarTest extends AbstractHeadlessTest {

    private static final String DATA_DIR = TestUtils.DATA_DIR + "hgvs/";

    private static Genome genome;

    @BeforeClass
    public static void setUpGenome() throws Exception {
        GenomeConfig config = new JsonGenomeLoader(DATA_DIR + "hg38.json").loadGenomeConfig();
        config.setSequence(new RegionSequence(DATA_DIR + "hg38.fa"));
        genome = new Genome(config);

        UCSCGeneTableCodec codec = new UCSCGeneTableCodec(UCSCGeneTableCodec.Type.GENEPRED, genome);
        try (BufferedReader reader = ParsingUtils.openBufferedReader(DATA_DIR + "ncbiRefSeq.txt")) {
            String line;
            while ((line = reader.readLine()) != null) {
                IGVFeature feature = codec.decode(line);
                // The file includes copies of the transcripts on alt and fix sequences, which are not in the genome
                if (feature != null && genome.getChromosome(feature.getChr()) != null) {
                    genome.getFeatureDB().addFeature(feature);
                }
            }
        }
    }

    @Test
    public void testClinvarTable() throws Exception {

        List<String> failures = new ArrayList<>();
        int count = 0;
        try (BufferedReader reader = ParsingUtils.openBufferedReader(DATA_DIR + "clinvar.tsv")) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isEmpty() || line.startsWith("#")) continue;
                String[] tokens = line.split("\t");
                String hgvs = tokens[0];
                String expected = tokens[1] + ":" + tokens[2] + "-" + tokens[3];
                count++;

                SearchCommand.SearchResult result = HGVS.search(hgvs, genome);
                String found = result == null ? "null" :
                        result.getChr() == null ? result.getMessage() :
                                result.getChr() + ":" + (result.getStart() + 1) + "-" + result.getEnd();
                if (!expected.equals(found)) {
                    failures.add(hgvs + " expected " + expected + " found " + found);
                }
            }
        }
        assertTrue(count > 500);
        assertEquals(String.join("\n", failures), 0, failures.size());
    }

    /**
     * Sequence for parts of chromosomes, read from a fasta file with a record for each part,
     * ">chr:start-end @len=chromosome length" (1-based).  Bases outside the parts are "N".
     */
    private static class RegionSequence implements Sequence {

        private record Region(int start, byte[] bases) {
        }

        private final Map<String, List<Region>> regions = new LinkedHashMap<>();
        private final List<Chromosome> chromosomes = new ArrayList<>();
        private final Map<String, Integer> lengths = new LinkedHashMap<>();

        RegionSequence(String path) throws IOException {
            try (BufferedReader reader = ParsingUtils.openBufferedReader(path)) {
                String line;
                String chr = null;
                int start = 0;
                StringBuilder bases = new StringBuilder();
                while ((line = reader.readLine()) != null) {
                    if (line.startsWith(">")) {
                        if (chr != null) addRegion(chr, start, bases);
                        // >chr1:11106475-11107742 @len=248956422
                        String[] tokens = line.substring(1).split("[:\\-\\s]+");
                        chr = tokens[0];
                        start = Integer.parseInt(tokens[1]) - 1;
                        int length = Integer.parseInt(tokens[3].substring("@len=".length()));
                        if (!lengths.containsKey(chr)) {
                            chromosomes.add(new Chromosome(lengths.size(), chr, length));
                            lengths.put(chr, length);
                        }
                        bases = new StringBuilder();
                    } else {
                        bases.append(line.trim());
                    }
                }
                if (chr != null) addRegion(chr, start, bases);
            }
        }

        private void addRegion(String chr, int start, StringBuilder bases) {
            regions.computeIfAbsent(chr, k -> new ArrayList<>()).add(new Region(start, bases.toString().getBytes()));
        }

        @Override
        public byte[] getSequence(String chr, int start, int end) {
            List<Region> chrRegions = regions.get(chr);
            if (chrRegions == null) return null;
            byte[] sequence = new byte[end - start];
            Arrays.fill(sequence, (byte) 'N');
            for (Region region : chrRegions) {
                int from = Math.max(start, region.start);
                int to = Math.min(end, region.start + region.bases.length);
                if (from < to) {
                    System.arraycopy(region.bases, from - region.start, sequence, from - start, to - from);
                }
            }
            return sequence;
        }

        @Override
        public byte getBase(String chr, int position) {
            byte[] sequence = getSequence(chr, position, position + 1);
            return sequence == null ? 0 : sequence[0];
        }

        @Override
        public List<String> getChromosomeNames() {
            return new ArrayList<>(lengths.keySet());
        }

        @Override
        public int getChromosomeLength(String chr) {
            return lengths.getOrDefault(chr, -1);
        }

        @Override
        public List<Chromosome> getChromosomes() {
            return chromosomes;
        }
    }
}
