package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.igv.AbstractHeadlessTest;
import org.igv.Globals;
import org.igv.feature.genome.Genome;
import org.igv.feature.genome.GenomeManager;
import org.igv.feature.genome.load.GenomeConfig;
import org.junit.Test;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import static org.junit.Assert.*;

public class LazyBisulfiteCountsTest extends AbstractHeadlessTest {

    @Test
    public void nonBisulfiteModesRequestNoContext() {
        assertNull(AlignmentDataManager.bisulfiteContextFor(null));
        RenderOptions ro = new RenderOptions((AlignmentTrack) null);
        assertNotNull(ro.bisulfiteContext); // defaults to CG
        assertNull(AlignmentDataManager.bisulfiteContextFor(ro));

        for (AlignmentTrack.ColorOption option : AlignmentTrack.ColorOption.values()) {
            if (option == AlignmentTrack.ColorOption.BISULFITE) continue;
            ro.setColorOption(option);
            assertNull(option.toString(), AlignmentDataManager.bisulfiteContextFor(ro));
        }

        ro.setColorOption(null);
        assertNull(AlignmentDataManager.bisulfiteContextFor(ro));
    }

    @Test
    public void bisulfiteModeRequestsCurrentContext() {
        RenderOptions ro = new RenderOptions((AlignmentTrack) null);
        ro.setColorOption(AlignmentTrack.ColorOption.BISULFITE);
        for (AlignmentTrack.BisulfiteContext ctx : AlignmentTrack.BisulfiteContext.values()) {
            ro.bisulfiteContext = ctx;
            assertSame(ctx, AlignmentDataManager.bisulfiteContextFor(ro));
        }
        ro.bisulfiteContext = null;
        assertNull(AlignmentDataManager.bisulfiteContextFor(ro));
    }

    @Test
    public void nullContextAllocatesNoBisulfiteCounts() {
        boolean wasHeadless = Globals.isHeadless();
        Globals.setHeadless(false);
        try {
            assertNull(new DenseAlignmentCounts(0, 100, null).getBisulfiteCounts());
            assertNotNull(new DenseAlignmentCounts(0, 100, AlignmentTrack.BisulfiteContext.CG).getBisulfiteCounts());
        } finally {
            Globals.setHeadless(wasHeadless);
        }
    }

    @Test
    public void lazyComputationMatchesEagerAndRecomputesOnContextSwitch() throws Exception {
        // Reference has CG at pos 4 and CHG (CAG) at pos 9
        String refSeq = "AAAACGAAACAGTAAAA";
        Path fasta = Files.createTempFile("bisulfite-test-", ".fa");
        Genome prevGenome = GenomeManager.getInstance().getCurrentGenome();
        boolean wasHeadless = Globals.isHeadless();
        try {
            Files.writeString(fasta, ">chr1\n" + refSeq + "\n");
            GenomeConfig config = new GenomeConfig();
            config.id = "bisulfite-test";
            config.fastaURL = fasta.toAbsolutePath().toString();
            config.indexed = false;
            Genome testGenome = new Genome(config);
            GenomeManager.getInstance().setCurrentGenomeForTest(testGenome);

            SAMFileHeader header = new SAMFileHeader();
            header.addSequence(new SAMSequenceRecord("chr1", refSeq.length()));
            List<Alignment> reads = List.of(
                    createRead(header, "r1", "AAAACGAAACAGTAAAA"), // methylated at pos 4 (CG) and pos 9 (CHG)
                    createRead(header, "r2", "AAAATGAAACAGTAAAA"), // unmethylated at pos 4 (CG), methylated at pos 9 (CHG)
                    createRead(header, "r3", "AAAATGAAATAGTAAAA")  // unmethylated at pos 4 (CG) and pos 9 (CHG)
            );

            // Non-bisulfite load allocates no BisulfiteCounts
            Globals.setHeadless(false);
            DenseAlignmentCounts lazyCounts = new DenseAlignmentCounts(0, refSeq.length(), null);
            DenseAlignmentCounts eagerCG = new DenseAlignmentCounts(0, refSeq.length(), AlignmentTrack.BisulfiteContext.CG);
            DenseAlignmentCounts eagerCHG = new DenseAlignmentCounts(0, refSeq.length(), AlignmentTrack.BisulfiteContext.CHG);
            for (Alignment read : reads) {
                lazyCounts.incCounts(read);
                eagerCG.incCounts(read);
                eagerCHG.incCounts(read);
            }
            assertNull(lazyCounts.getBisulfiteCounts());

            AlignmentInterval interval = new AlignmentInterval(
                    "chr1", 0, refSeq.length(), reads, lazyCounts, null, List.of(), null);

            // Entering BISULFITE (CG) computes counts lazily and matches eager load
            BisulfiteCounts cg = interval.getBisulfiteCounts(AlignmentTrack.BisulfiteContext.CG);
            assertNotNull(cg);
            assertSame(cg, interval.getBisulfiteCounts(AlignmentTrack.BisulfiteContext.CG));
            assertCountsEqual(eagerCG.getBisulfiteCounts(), cg, refSeq.length());
            assertEquals(1, cg.getCount(4).methylatedCount);
            assertEquals(2, cg.getCount(4).unmethylatedCount);
            assertEquals(0, cg.getCount(9).methylatedCount);
            assertEquals(0, cg.getCount(9).unmethylatedCount);

            // Switching context to CHG recomputes in place without reloading the interval
            BisulfiteCounts chg = interval.getBisulfiteCounts(AlignmentTrack.BisulfiteContext.CHG);
            assertNotNull(chg);
            assertNotSame(cg, chg);
            assertSame(chg, interval.getBisulfiteCounts(AlignmentTrack.BisulfiteContext.CHG));
            assertCountsEqual(eagerCHG.getBisulfiteCounts(), chg, refSeq.length());
            assertEquals(0, chg.getCount(4).methylatedCount);
            assertEquals(0, chg.getCount(4).unmethylatedCount);
            assertEquals(2, chg.getCount(9).methylatedCount);
            assertEquals(1, chg.getCount(9).unmethylatedCount);
        } finally {
            Globals.setHeadless(wasHeadless);
            GenomeManager.getInstance().setCurrentGenomeForTest(prevGenome);
            Files.deleteIfExists(fasta);
        }
    }

    private static SAMAlignment createRead(SAMFileHeader header, String name, String seq) {
        SAMRecord record = new SAMRecord(header);
        record.setReadName(name);
        record.setReferenceName("chr1");
        record.setAlignmentStart(1);
        record.setCigarString(seq.length() + "M");
        record.setReadString(seq);
        record.setBaseQualityString("I".repeat(seq.length()));
        return new SAMAlignment(record);
    }

    private static void assertCountsEqual(BisulfiteCounts expected, BisulfiteCounts actual, int length) {
        for (int pos = 0; pos < length; pos++) {
            BisulfiteCounts.Count ec = expected.getCount(pos);
            BisulfiteCounts.Count ac = actual.getCount(pos);
            if (ec == null) {
                assertNull("pos " + pos, ac);
            } else {
                assertNotNull("pos " + pos, ac);
                assertEquals("pos " + pos + " methylated", ec.methylatedCount, ac.methylatedCount);
                assertEquals("pos " + pos + " unmethylated", ec.unmethylatedCount, ac.unmethylatedCount);
            }
        }
    }
}
