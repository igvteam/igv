package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.igv.feature.SpliceJunctionFeature;
import org.igv.feature.Strand;
import org.igv.prefs.Constants;
import org.igv.prefs.IGVPreferences;
import org.igv.prefs.PreferencesManager;
import org.junit.Test;

import java.util.Arrays;
import java.util.List;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

public class SpliceJunctionHelperTest {

    private static SAMAlignment createAlignment(String cigar, int start, int readLen, boolean negativeStrand) {
        SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", 1_000_000));
        SAMRecord record = new SAMRecord(header);
        record.setReadName("read");
        record.setReferenceName("chr1");
        record.setAlignmentStart(start);
        record.setCigarString(cigar);
        byte[] bases = new byte[readLen];
        byte[] quals = new byte[readLen];
        Arrays.fill(bases, (byte) 'A');
        Arrays.fill(quals, (byte) 30);
        record.setReadBases(bases);
        record.setBaseQualities(quals);
        record.setReadNegativeStrandFlag(negativeStrand);
        return new SAMAlignment(record);
    }

    @Test
    public void testNonSplicedAlignmentsIgnored() {
        SpliceJunctionHelper helper = new SpliceJunctionHelper(0);
        helper.addAlignment(createAlignment("100M", 1001, 100, false));
        helper.addAlignment(createAlignment("50M2D50M", 1001, 100, false));
        helper.addAlignment(createAlignment("49M2I49M", 1001, 100, false));

        List<SpliceJunctionFeature> junctions =
                helper.getFilteredJunctions(SpliceJunctionTrack.StrandOption.BOTH, 1);
        assertTrue(junctions.isEmpty());
    }

    @Test
    public void testStrandResolutionFromAttributesAndFlags() {
        SpliceJunctionHelper helper = new SpliceJunctionHelper(0);

        // TS takes precedence over XS and read flag
        SAMAlignment tsNeg = createAlignment("50M200N50M", 1001, 100, false);
        tsNeg.getRecord().setAttribute("TS", '-');
        tsNeg.getRecord().setAttribute("XS", '+');
        helper.addAlignment(tsNeg);

        // XS fallback when TS is absent
        SAMAlignment xsPos = createAlignment("50M200N50M", 2001, 100, true);
        xsPos.getRecord().setAttribute("XS", '+');
        helper.addAlignment(xsPos);

        // Read strand fallback when neither TS nor XS is present
        SAMAlignment flagNeg = createAlignment("50M200N50M", 3001, 100, true);
        helper.addAlignment(flagNeg);

        List<SpliceJunctionFeature> forward =
                helper.getFilteredJunctions(SpliceJunctionTrack.StrandOption.FORWARD, 1);
        List<SpliceJunctionFeature> reverse =
                helper.getFilteredJunctions(SpliceJunctionTrack.StrandOption.REVERSE, 1);

        assertEquals(1, forward.size());
        assertEquals(2050, forward.get(0).getJunctionStart());
        assertEquals(2250, forward.get(0).getJunctionEnd());
        assertEquals(Strand.POSITIVE, forward.get(0).getStrand());

        assertEquals(2, reverse.size());
        assertEquals(1050, reverse.get(0).getJunctionStart());
        assertEquals(3050, reverse.get(1).getJunctionStart());
        assertEquals(Strand.NEGATIVE, reverse.get(0).getStrand());
        assertEquals(Strand.NEGATIVE, reverse.get(1).getStrand());
    }

    @Test
    public void testMultipleSpliceGapsInSingleRead() {
        SpliceJunctionHelper helper = new SpliceJunctionHelper(0);
        SAMAlignment multi = createAlignment("30M100N40M200N30M", 1001, 100, false);
        multi.getRecord().setAttribute("XS", '+');
        helper.addAlignment(multi);

        List<SpliceJunctionFeature> junctions =
                helper.getFilteredJunctions(SpliceJunctionTrack.StrandOption.FORWARD, 1);
        assertEquals(2, junctions.size());
        assertEquals(1030, junctions.get(0).getJunctionStart());
        assertEquals(1130, junctions.get(0).getJunctionEnd());
        assertEquals(1170, junctions.get(1).getJunctionStart());
        assertEquals(1370, junctions.get(1).getJunctionEnd());
    }

    @Test
    public void testMinFlankingWidthFiltering() {
        // Left flank is 5, right flank is 50
        SAMAlignment shortLeft = createAlignment("5M200N50M", 1001, 55, false);
        // Both flanks are 20
        SAMAlignment adequate = createAlignment("20M200N20M", 2001, 40, false);

        SpliceJunctionHelper strict = new SpliceJunctionHelper(10);
        strict.addAlignment(shortLeft);
        strict.addAlignment(adequate);

        List<SpliceJunctionFeature> strictJunctions =
                strict.getFilteredJunctions(SpliceJunctionTrack.StrandOption.BOTH, 1);
        assertEquals(1, strictJunctions.size());
        assertEquals(2020, strictJunctions.get(0).getJunctionStart());

        SpliceJunctionHelper unfiltered = new SpliceJunctionHelper(0);
        unfiltered.addAlignment(shortLeft);
        unfiltered.addAlignment(adequate);

        List<SpliceJunctionFeature> allJunctions =
                unfiltered.getFilteredJunctions(SpliceJunctionTrack.StrandOption.BOTH, 1);
        assertEquals(2, allJunctions.size());
    }

    @Test
    public void testPreferenceChangePickedUpOnNewHelper() {
        IGVPreferences rnaPrefs = PreferencesManager.getPreferences(Constants.RNA);
        String original = rnaPrefs.get(Constants.SAM_JUNCTION_MIN_FLANKING_WIDTH);
        try {
            SAMAlignment read = createAlignment("5M200N50M", 1001, 55, false);

            rnaPrefs.put(Constants.SAM_JUNCTION_MIN_FLANKING_WIDTH, "10");
            SpliceJunctionHelper strictHelper = new SpliceJunctionHelper();
            strictHelper.addAlignment(read);
            assertTrue(strictHelper.getFilteredJunctions(SpliceJunctionTrack.StrandOption.BOTH, 1).isEmpty());

            rnaPrefs.put(Constants.SAM_JUNCTION_MIN_FLANKING_WIDTH, "0");
            SpliceJunctionHelper permissiveHelper = new SpliceJunctionHelper();
            permissiveHelper.addAlignment(read);
            assertEquals(1, permissiveHelper.getFilteredJunctions(SpliceJunctionTrack.StrandOption.BOTH, 1).size());
        } finally {
            if (original != null) {
                rnaPrefs.put(Constants.SAM_JUNCTION_MIN_FLANKING_WIDTH, original);
            } else {
                rnaPrefs.remove(Constants.SAM_JUNCTION_MIN_FLANKING_WIDTH);
            }
        }
    }
}
