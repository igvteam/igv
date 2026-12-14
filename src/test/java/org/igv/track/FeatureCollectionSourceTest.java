package org.igv.track;

import org.igv.AbstractHeadlessTest;
import org.igv.Globals;
import org.igv.feature.BasicFeature;
import org.igv.feature.LocusScore;
import org.junit.Test;

import java.util.List;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

public class FeatureCollectionSourceTest extends AbstractHeadlessTest {

    /**
     * A feature near the start of a chromosome falls in a whole genome bin that straddles the chromosome boundary.
     * The bin should be clipped so it is not drawn over the previous chromosome.
     */
    @Test
    public void testGenomeCoverageClippedToChromosome() {

        int chr5Length = genome.getChromosome("chr5").getLength();
        int chr5Start = (int) (genome.getCumulativeOffset("chr5") / 1000);
        int chr5End = (int) ((genome.getCumulativeOffset("chr5") + chr5Length) / 1000);
        int wgLength = (int) (genome.getWGLength() / 1000);

        // Start of chr5, end of chr5, and a position past the end of chr5
        List<BasicFeature> features = List.of(
                new BasicFeature("chr5", 474988, 474989),
                new BasicFeature("chr5", chr5Length - 10, chr5Length),
                new BasicFeature("chr5", chr5Length + 1000000, chr5Length + 1000001));
        FeatureCollectionSource<BasicFeature> source = new FeatureCollectionSource<>(features, genome);

        List<LocusScore> scores = source.getCoverageScores(Globals.CHR_ALL, 0, wgLength, 0);
        float total = 0;
        for (LocusScore score : scores) {
            if (score.getScore() > 0) {
                assertTrue("Bin starts before chr5: " + score.getStart(), score.getStart() >= chr5Start);
                assertTrue("Bin ends after chr5: " + score.getEnd(), score.getEnd() <= chr5End);
                total += score.getScore();
            }
        }
        assertEquals(3, total, 0);
    }
}
