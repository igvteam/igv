package org.igv.alignment;

import org.igv.feature.genome.Genome;
import org.igv.feature.genome.GenomeManager;

import java.util.*;

/**
 * Created by jrobinso on 12/22/16.
 * <p>
 * Experimental class to test strategies for drawing insertions
 */
public class InsertionManager {

    private static InsertionManager theInstance = new InsertionManager();

    private Map<String, Map<Integer, InsertionMarker>> insertionMaps;
    private Map<String, Integer> selectedInsertions;

    InsertionMarker selectedInsertion;

    public static InsertionManager getInstance() {
        return theInstance;
    }

    private InsertionManager() {
        this.insertionMaps = Collections.synchronizedMap(new HashMap<>(100));
        this.selectedInsertions = Collections.synchronizedMap(new HashMap<>(100));
    }

    public void clear() {
        this.insertionMaps.clear();
        this.selectedInsertions.clear();;
        this.selectedInsertion = null;
    }

    public List<InsertionMarker> getInsertions(String chrName, double start, double end) {

        Map<Integer, InsertionMarker> insertionMap = insertionMaps.get(chrName);
        if (insertionMap == null) return null;

        List<InsertionMarker> insertions = new ArrayList<>();
        // SynchronizedCollection.forEach acquires the map mutex for the full traversal.
        insertionMap.values().forEach(im -> {
            if (im.position + im.size >= start && im.position <= end) {
                insertions.add(im);
            }
        });
        return insertions;

    }

    public void setSelected(InsertionMarker insertionMarker) {
        this.selectedInsertion = insertionMarker;
    }

    public synchronized void processAlignments(String chr, List<Alignment> alignments) {

        Map<Integer, InsertionMarker> insertionMap = null;

        for (Alignment a : alignments) {
            AlignmentBlock[] blocks = a.getInsertions();
            if (blocks != null && blocks.length > 0) {
                if (insertionMap == null) {
                    Genome genome = GenomeManager.getInstance().getCurrentGenome();
                    String canonicalChr = genome == null ? chr : genome.getCanonicalChrName(chr);
                    insertionMap = insertionMaps.get(canonicalChr);
                    if (insertionMap == null) {
                        insertionMap = Collections.synchronizedMap(new HashMap<>());
                        insertionMaps.put(canonicalChr, insertionMap);
                    }
                }
                for (AlignmentBlock block : blocks) {
                    int start = block.getStart();
                    Integer key = start;
                    InsertionMarker insertionMarker = insertionMap.get(key);
                    if (insertionMarker == null) {
                        insertionMarker = new InsertionMarker(start, block.getLength());
                        insertionMap.put(key, insertionMarker);
                    } else {
                        insertionMarker.size = Math.max(insertionMarker.size, block.getLength());
                    }
                }
            }
        }
    }

}
