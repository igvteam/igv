package org.igv.feature.genome.fasta;

import org.igv.feature.Chromosome;
import org.igv.feature.genome.Sequence;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.util.ParsingUtils;

import java.io.BufferedReader;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Implementation of Sequence for a fasta file with no index.  The entire file is read into memory.
 *
 * @author jrobinso
 * @date 8/7/11
 */
public class FastaNonIndexedSequence implements Sequence {

    static Logger log = LogManager.getLogger(FastaNonIndexedSequence.class);


    private ArrayList<String> chromoNamesList;
    private Map<String, byte[]> sequenceMap;
    private Map<String, Integer> chromSizesMap;
    private List<Chromosome> chromosomes;

    public FastaNonIndexedSequence(String path) throws IOException {
        try {
            read(path);
        } catch (OutOfMemoryError e) {
            // Release the partially read sequence
            sequenceMap = null;
            throw new IOException("Not enough memory to load " + path + " without an index.");
        }
    }

    private void read(String path) throws IOException {
        try (BufferedReader reader = ParsingUtils.openBufferedReader(path)) {

            String line;
            String lastName = null;
            sequenceMap = new HashMap<>();
            chromoNamesList = new ArrayList<>();
            chromSizesMap = new HashMap<>();
            chromosomes = new ArrayList<>();
            ByteArrayOutputStream buffer = new ByteArrayOutputStream();
            int lineNumber = 0;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                if (lineNumber == 1 && line.startsWith("\uFEFF")) {
                    // Byte order mark, written by some editors
                    line = line.substring(1);
                }
                if (line.startsWith(">")) {
                    if (lastName != null) {
                        addSequence(lastName, buffer.toByteArray());
                    }
                    lastName = FastaUtils.WHITE_SPACE.split(line.substring(1).trim())[0];
                    // A new buffer, so the capacity reached for a large sequence is not retained
                    buffer = new ByteArrayOutputStream();
                } else {
                    line = line.trim();
                    // Blank lines, and comment lines of the original fasta format, are skipped
                    if (line.isEmpty() || line.startsWith(";")) {
                        continue;
                    }
                    if (lastName == null) {
                        throw new IOException("Not a fasta file, the first line that is not blank or a comment (';') does not start with '>': " + path);
                    }
                    byte[] bytes = line.getBytes();
                    for (byte b : bytes) {
                        if (!isSequenceCharacter(b)) {
                            throw new IOException("Unexpected character '" + (char) b + "' in sequence " + lastName +
                                    " at line " + lineNumber + " of " + path);
                        }
                    }
                    buffer.write(bytes, 0, bytes.length);
                }
            }
            if (lastName != null) {
                addSequence(lastName, buffer.toByteArray());
            }
            if (chromoNamesList.isEmpty()) {
                throw new IOException("No sequences found in " + path);
            }
        }
    }

    /**
     * A minimal check, as the type of sequence (dna, rna, protein) is not known.  Letters are allowed, as are the
     * gap characters '-' and '.', and '*' which marks a stop codon in a protein sequence.
     */
    private static boolean isSequenceCharacter(byte b) {
        return (b >= 'A' && b <= 'Z') || (b >= 'a' && b <= 'z') || b == '-' || b == '.' || b == '*';
    }

    private void addSequence(String name, byte[] seq) throws IOException {
        if (sequenceMap.containsKey(name)) {
            throw new IOException("Contig '" + name + "' found multiple times in file.");
        }
        sequenceMap.put(name, seq);
        chromSizesMap.put(name, seq.length);
        chromosomes.add(new Chromosome(chromoNamesList.size(), name, seq.length));
        chromoNamesList.add(name);
    }


    /**
     * Return the sequence for the query interval as a byte array.  Coordinates are "ucsc" style (0 based)
     * @param chr
     * @param qstart
     * @param qend
     * @return
     */

    public byte[] getSequence(String chr, int qstart, int qend) {

        byte [] seq = sequenceMap.get(chr);
        if (seq == null) {
            return null;
        }
        final int start = Math.max(0, qstart);
        final int end = Math.min(seq.length, qend);
        if (start >= end) {
            return null;
        }
        return java.util.Arrays.copyOfRange(seq, start, end);
    }


    @Override
    public byte getBase(String chr, int position) {
        byte[] seq = sequenceMap.get(chr);
        return (seq != null && position >= 0 && position < seq.length) ? seq[position] : 0;
    }


    @Override
    public List<String> getChromosomeNames() {
        return chromoNamesList;
    }

    @Override
    public int getChromosomeLength(String chrname) {
        Integer size = chromSizesMap.get(chrname);
        return size == null ? -1 : size;
    }

    @Override
    public List<Chromosome> getChromosomes() {
        return chromosomes;
    }
}
