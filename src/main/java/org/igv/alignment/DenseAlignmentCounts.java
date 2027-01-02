package org.igv.alignment;

import org.igv.logging.*;

import java.util.*;

/**
 * @author jrobinso
 * @date Feb 23, 2011
 */
public class DenseAlignmentCounts extends BaseAlignmentCounts {

    private static Logger log = LogManager.getLogger(DenseAlignmentCounts.class);

    private final Set<Byte> nucleotides;
    // Indexed by unsigned byte (b & 0xFF)
    private final int[][] posCounts = new int[256][];
    private final int[][] negCounts = new int[256][];
    private final int[][] qualities = new int[256][];

    // counts
    final int nPts;
    final int[] posTotal;
    final int[] negTotal;
    final int[] del;
    final int[] ins;
    private final int[] totalQ;
    private int maxCount = 0;

    /**
     * We store the maximum number of counts over intervals
     * For autoscaling, doesn't have to be super precise
     */
    protected static final int MAX_COUNT_INTERVAL = 100;
    protected int[] maxCounts;

    public DenseAlignmentCounts(int start, int end, AlignmentTrack.BisulfiteContext bisulfiteContext) {
        super(start, end, bisulfiteContext);

        nPts = end - start;
        nucleotides = new LinkedHashSet<>(List.of((byte) 'A', (byte) 'T', (byte) 'C', (byte) 'G', (byte) 'N'));

        for (byte nt : nucleotides) {
            int idx = baseIndex(nt);
            posCounts[idx] = new int[nPts];
            negCounts[idx] = new int[nPts];
            qualities[idx] = new int[nPts];
        }
        posTotal = new int[nPts];
        negTotal = new int[nPts];

        del = new int[nPts];
        ins = new int[nPts];
        totalQ = new int[nPts];

        maxCounts = new int[(nPts / MAX_COUNT_INTERVAL) + 1];
        log.debug("nPts: " + nPts + " maxCounts.length: " + maxCounts.length);
    }

    public int getNumberOfPoints() {
        return end - start;
    }

    public Set<Byte> getBases() {
        return nucleotides;
    }

    @Override
    public int getMaxCount(int strt, int end) {

        if (maxCounts == null || maxCounts.length == 0) return 1;

        strt = Math.max(0, strt);
        end = Math.min(getEnd(), end);
        int startMCI = Math.max(0, (strt - this.start) / MAX_COUNT_INTERVAL);
        int endMCI = Math.max(0, (end - this.start) / MAX_COUNT_INTERVAL);
        endMCI = Math.min(endMCI, maxCounts.length - 1);


        int max = 1;
        for (int mci = startMCI; mci <= endMCI; mci++) {
            if (mci >= maxCounts.length) {
                log.error("startMCI index out of range: " + mci + " startMCI=" + startMCI + "  endMCI=" + endMCI);
                return max;
            }
            max = Math.max(max, maxCounts[mci]);
        }
        return max;
    }

    public void finish() {
        // Noop
    }

    public int getTotalCount(int pos) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            return posTotal[offset] + negTotal[offset];
        }
    }

    public int getTotalPositiveCount(int pos) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            return posTotal[offset];
        }
    }

    public int getTotalNegativeCount(int pos) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            return negTotal[offset];
        }
    }

    public int getTotalQuality(int pos) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            return totalQ[offset];

        }
    }

    public int getCount(int pos, byte b) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            int idx = baseIndex(b);
            int[] pCounts = posCounts[idx];
            int[] nCounts = negCounts[idx];
            if (pCounts == null || nCounts == null) {
                return 0;
            }
            return pCounts[offset] + nCounts[offset];
        }
    }

    public int getNegCount(int pos, byte b) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            int[] nCounts = negCounts[baseIndex(b)];
            return nCounts == null ? 0 : nCounts[offset];
        }
    }

    public int getPosCount(int pos, byte b) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            int[] pCounts = posCounts[baseIndex(b)];
            return pCounts == null ? 0 : pCounts[offset];
        }
    }

    public int getDelCount(int pos) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        }
        return del[offset];
    }


    public int getInsCount(int pos) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        }
        return ins[offset];
    }

    public int getQuality(int pos, byte b) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 32;
        } else {
            int idx = baseIndex(b);
            int[] q = qualities[idx];
            if (q != null) {
                return q[offset];
            } else {
                log.error("Unknown nucleotide: " + toUpperCase(b));
                return 0;
            }
        }
    }


    protected void incrementDeletion(int pos, boolean negativeStrand) {
        int offset = pos - start;
        if (offset >= 0 && offset < del.length) {
            del[offset] = del[offset] + 1;

            if (countDeletedBasesCovered) {
                if (negativeStrand) {
                    negTotal[offset] = negTotal[offset] + 1;
                } else {
                    posTotal[offset] = posTotal[offset] + 1;
                }
            }
        }
    }

    protected void incrementInsertion(AlignmentBlock insBlock) {
        int pos = insBlock.getStart();
        int offset = pos - start;
        // Insertions are between bases.  increment count at position just before insertion
        if (offset >= 0 && offset < ins.length) {
            ins[offset] = ins[offset] + 1;
        }
    }


    protected void incBlockCounts(AlignmentBlock block, boolean isNegativeStrand) {
        int blockStart = block.getStart();
        ByteSubarray bases = block.getBases();
        if (bases != null) {
            // Clamp to [start, start + nPts)
            int iStart = Math.max(0, this.start - blockStart);
            int iEnd = Math.min(bases.length, this.start + nPts - blockStart);
            for (int i = iStart; i < iEnd; i++) {
                int pos = blockStart + i;
                byte q = block.getQuality(i);
                byte n = bases.getByte(i);
                incPositionCount(pos, n, q, isNegativeStrand);
            }
        }
    }

    protected void incPositionCount(int pos, byte b, byte q, boolean isNegativeStrand) {

        int offset = pos - start;
        if (offset >= 0 && offset < nPts) {
            int idx = baseIndex(b);
            if (posCounts[idx] == null) {
                nucleotides.add(toUpperCase(b));
                posCounts[idx] = new int[nPts];
                negCounts[idx] = new int[nPts];
                qualities[idx] = new int[nPts];
            }
            if (isNegativeStrand) {
                negCounts[idx][offset]++;
                negTotal[offset]++;
            } else {
                posCounts[idx][offset]++;
                posTotal[offset]++;
            }
            qualities[idx][offset] += q;

            totalQ[offset] += q;

            int tmp = posTotal[offset] + negTotal[offset];
            int maxCountInt = offset / MAX_COUNT_INTERVAL;
            if (tmp > maxCounts[maxCountInt]) {
                maxCounts[maxCountInt] = tmp;
            }
        }
    }

    private static int baseIndex(byte b) {
        return toUpperCase(b) & 0xFF;
    }

    private static byte toUpperCase(byte b) {
        if (b >= 'a' && b <= 'z') {
            return (byte) (b - ('a' - 'A'));
        }
        return b;
    }
}


