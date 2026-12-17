// Java
package org.broad.igv.feature.genome;

import htsjdk.tribble.NamedFeature;
import org.broad.igv.feature.BasicFeature;
import org.broad.igv.feature.Exon;
import org.broad.igv.feature.FeatureDB;
import org.broad.igv.feature.IGVFeature;
import org.broad.igv.feature.Strand;
import org.broad.igv.logging.LogManager;
import org.broad.igv.logging.Logger;
import org.broad.igv.ui.action.SearchCommand;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

public class HGVS {

    private static final Logger log = LogManager.getLogger(HGVS.class);

    public static boolean isValidHGVS(String notation) {
        if (notation == null) return false;
        // We only need to validate that we can parse the notation in the search method.
        // Check for basic structure: <accession>(<gene>)?:g.|c.|n.|p. followed by a position we can parse.
        // We don't validate the variant details.

        // Genomic: g.\d+ (with optional range and anything after)
        String genomic = "g\\.\\d+.*";
        // Coding: c. followed by optional -, *, then digits, with optional intronic offset and anything after
        String coding = "c\\.[-*]?\\d+.*";
        // Non-coding: n. followed by optional leading '-' then digits, anything after
        String nonCoding = "n\\.-?\\d+.*";
        // Protein: p. followed by optional AA letters, digits, with optional range and anything after
        String protein = "p\\.[A-Za-z*]*\\d+.*";

        // Optional gene symbol in parentheses immediately after accession
        String accessionWithOptionalGene = "^[A-Za-z0-9_.]+(?:\\([^)]+\\))?";

        return notation.matches(accessionWithOptionalGene + ":(?:" + genomic + "|" + coding + "|" + nonCoding + "|" + protein + ")$");
    }

    /**
     * Searches for the given HGVS notation in the provided genome.
     * Returns a SearchResult with the corresponding chromosome and position if found,
     * otherwise returns null.
     */
    public static SearchCommand.SearchResult search(String hgvs, Genome genome) {

        if (!isValidHGVS(hgvs)) {
            return null;
        }

        // Determine type and extract accession and position
        int idxG = hgvs.indexOf(":g.");
        int idxC = hgvs.indexOf(":c.");
        int idxN = hgvs.indexOf(":n.");
        int idxP = hgvs.indexOf(":p.");
        String type;
        int idx;
        if (idxG >= 0) {
            type = "g";
            idx = idxG;
        } else if (idxC >= 0) {
            type = "c";
            idx = idxC;
        } else if (idxN >= 0) {
            type = "n";
            idx = idxN;
        } else if (idxP >= 0) {
            type = "p";
            idx = idxP;
        } else {
            return null;
        }
        String accession = hgvs.substring(0, idx);
        // Strip optional trailing gene symbol in parentheses, e.g., "NM_000302.3(PLOD1)" -> "NM_000302.3"
        if (accession.endsWith(")")) {
            int openIdx = accession.lastIndexOf('(');
            if (openIdx > 0) {
                accession = accession.substring(0, openIdx);
            }
        }
        String positionPart = hgvs.substring(idx + 3); // skip ':g.' or ':c.' or ':n.' or ':p.'

        switch (type) {
            case "g": {
                // Handle both single positions (123) and ranges (123_456)
                Matcher matcher = Pattern.compile("^(\\d+)(?:_(\\d+))?").matcher(positionPart);
                if (!matcher.find()) return null;
                int start = Integer.parseInt(matcher.group(1));
                String endGroup = matcher.group(2);
                int end = endGroup != null ? Integer.parseInt(endGroup) : start;
                String chr = genome.getCanonicalChrName(accession);
                // UCSC style: 0-based start, half-open end. HGVS g. is 1-based inclusive.
                return new SearchCommand.SearchResult(SearchCommand.ResultType.LOCUS, chr, start - 1, end);
            }
            case "p": {
                // Protein position mapping: map codon(s) to genomic span.
                final BasicFeature transcript = getTranscript(genome, accession);
                if (transcript == null) return null;

                // Regex to capture first and optional second numeric protein positions (skip AA labels)
                Matcher pm = Pattern.compile("^[A-Za-z*]{0,3}(\\d+)(?:_[A-Za-z*]{0,3}(\\d+))?").matcher(positionPart);
                if (!pm.find()) return null;
                int p1 = Integer.parseInt(pm.group(1));
                String p2Str = pm.group(2);
                int p2 = p2Str != null ? Integer.parseInt(p2Str) : p1;

                // If the transcript has bases missing from the genome map the codons by their coding positions
                TreeMap<Integer, Integer> gaps = getTranscriptGaps(genome, accession, transcript, "p");
                if (gaps == null) return null;
                if (!gaps.isEmpty()) {
                    int g1 = transcript.codingToGenomePosition(removeGaps(3 * p1 - 2, gaps));
                    int g2 = transcript.codingToGenomePosition(removeGaps(3 * p2, gaps));
                    if (g1 <= 0 || g2 <= 0) return null;
                    return new SearchCommand.SearchResult(SearchCommand.ResultType.LOCUS, transcript.getChr(), Math.min(g1, g2), Math.max(g1, g2) + 1);
                }

                // Get codon(s)
                var codon1 = transcript.getCodon(genome, transcript.getChr(), p1);
                if (codon1 == null || !codon1.isGenomePositionsSet()) return null;
                int start1 = Integer.MAX_VALUE;
                int end1 = Integer.MIN_VALUE;
                for (int gp : codon1.getGenomePositions()) {
                    start1 = Math.min(start1, gp);
                    end1 = Math.max(end1, gp);
                }
                int regionStart = start1;
                int regionEnd = end1; // inclusive base
                if (p2 != p1) {
                    var codon2 = transcript.getCodon(genome, transcript.getChr(), p2);
                    if (codon2 == null || !codon2.isGenomePositionsSet()) return null;
                    int start2 = Integer.MAX_VALUE;
                    int end2 = Integer.MIN_VALUE;
                    for (int gp : codon2.getGenomePositions()) {
                        start2 = Math.min(start2, gp);
                        end2 = Math.max(end2, gp);
                    }
                    regionStart = Math.min(start1, start2);
                    regionEnd = Math.max(end1, end2);
                }
                // Convert inclusive end to half-open end for SearchResult (end position is 1-based exclusive)
                int halfOpenEnd = regionEnd + 1;
                return new SearchCommand.SearchResult(SearchCommand.ResultType.LOCUS, transcript.getChr(), regionStart, halfOpenEnd);
            }
            case "n": {
                // Non-coding transcript mapping: n.123 or n.-123 maps relative to transcript start
                BasicFeature transcript = getTranscript(genome, accession);
                if (transcript == null) return null;

                // Parse signed position with optional range and intronic offset (e.g., n.123, n.123_456, n.-7080_-1781, n.123+5)
                Matcher matcher = Pattern.compile("^(-?\\d+)(?:_(-?\\d+))?([+-]\\d+)?").matcher(positionPart);
                if (!matcher.find()) return null;

                int t1 = Integer.parseInt(matcher.group(1));
                String t2Str = matcher.group(2);

                // Determine transcript positions for both ends; if single, both are the same
                int t2 = (t2Str != null) ? Integer.parseInt(t2Str) : t1;

                // Adjust for transcript bases missing from the genome
                TreeMap<Integer, Integer> gaps = getTranscriptGaps(genome, accession, transcript, "n");
                if (gaps == null) return null;
                if (t1 > 0) t1 = removeGaps(t1, gaps);
                if (t2 > 0) t2 = removeGaps(t2, gaps);
                if (t1 == MISSING || t2 == MISSING) return null;

                // Map both transcript positions to genomic
                int g1 = transcriptPositionToGenomicPosition(transcript, t1);
                int g2 = transcriptPositionToGenomicPosition(transcript, t2);
                if (g1 <= 0 || g2 <= 0) return null;

                // Apply intronic offset (if any) to BOTH endpoints, strand-aware
                String offsetStr = matcher.group(3);
                if (offsetStr != null) {
                    int offset = Integer.parseInt(offsetStr);
                    if (transcript.getStrand() == Strand.NEGATIVE) offset = -offset;
                    g1 += offset;
                    g2 += offset;
                }

                // Normalize to genomic span regardless of strand
                int regionStart = Math.min(g1, g2);
                int regionEndInclusive = Math.max(g1, g2);
                int halfOpenEnd = regionEndInclusive + 1;
                return new SearchCommand.SearchResult(SearchCommand.ResultType.LOCUS, transcript.getChr(), regionStart, halfOpenEnd);
            }
            case "c": {
                // Coding / UTR mapping
                BasicFeature transcript = getTranscript(genome, accession);
                if (transcript != null) {
                    // UTR 5' c.-N with optional range and intronic offset (e.g., c.-211_-215 or c.-211-1058C>G)
                    Matcher utr5Matcher = Pattern.compile("^-(\\d+)(?:_-(\\d+))?([+-]\\d+)?").matcher(positionPart);
                    if (utr5Matcher.find()) {
                        int n1 = Integer.parseInt(utr5Matcher.group(1));
                        String n2Str = utr5Matcher.group(2);
                        Integer n2 = n2Str != null ? Integer.parseInt(n2Str) : null;
                        TreeMap<Integer, Integer> gaps = getTranscriptGaps(genome, accession, transcript, "n");
                        if (gaps == null) return null;
                        int firstCoding = firstCodingBase(genome, accession, transcript, gaps);
                        if (firstCoding != MISSING) {
                            int g1 = utrToGenomicPosition(transcript, firstCoding - n1, gaps);
                            int g2 = n2 != null ? utrToGenomicPosition(transcript, firstCoding - n2, gaps) : g1;
                            if (g1 <= 0 || g2 <= 0) return null;
                            // Apply intronic offset (single value) to both ends if present
                            String offsetStr = utr5Matcher.group(3);
                            if (offsetStr != null) {
                                int offset = Integer.parseInt(offsetStr);
                                if (transcript.getStrand() == Strand.NEGATIVE) offset = -offset;
                                g1 += offset;
                                g2 += offset;
                            }
                            int start = Math.min(g1, g2);
                            int endInclusive = Math.max(g1, g2);
                            int endExclusive = endInclusive + 1;
                            return new SearchCommand.SearchResult(SearchCommand.ResultType.LOCUS, transcript.getChr(), start, endExclusive);
                        }
                        return null;
                    }

                    // UTR 3' c.*N with optional range and intronic offset (e.g., c.*526_*529delATCA or c.*123+45)
                    Matcher utr3Matcher = Pattern.compile("^\\*(\\d+)(?:_\\*(\\d+))?([+-]\\d+)?").matcher(positionPart);
                    if (utr3Matcher.find()) {
                        int n1 = Integer.parseInt(utr3Matcher.group(1));
                        String n2Str = utr3Matcher.group(2);
                        Integer n2 = n2Str != null ? Integer.parseInt(n2Str) : null;
                        TreeMap<Integer, Integer> gaps = getTranscriptGaps(genome, accession, transcript, "n");
                        if (gaps == null) return null;
                        int lastCoding = lastCodingBase(transcript, gaps);
                        if (lastCoding != MISSING) {
                            int g1 = utrToGenomicPosition(transcript, lastCoding + n1, gaps);
                            int g2 = n2 != null ? utrToGenomicPosition(transcript, lastCoding + n2, gaps) : g1;
                            if (g1 <= 0 || g2 <= 0) return null;
                            // Apply intronic offset (single value) to both ends if present
                            String offsetStr = utr3Matcher.group(3);
                            if (offsetStr != null) {
                                int offset = Integer.parseInt(offsetStr);
                                if (transcript.getStrand() == Strand.NEGATIVE) offset = -offset;
                                g1 += offset;
                                g2 += offset;
                            }
                            int start = Math.min(g1, g2);
                            int endInclusive = Math.max(g1, g2);
                            int endExclusive = endInclusive + 1;
                            return new SearchCommand.SearchResult(SearchCommand.ResultType.LOCUS, transcript.getChr(), start, endExclusive);
                        }
                        return null;
                    }

                    // CDS position with optional range
                    // First parse endpoints c.X(_Y)? ignoring intronic offsets
                    Matcher cpos = Pattern.compile("^(\\d+)(?:_(\\d+))?").matcher(positionPart);
                    if (!cpos.find()) return null;
                    int c1 = Integer.parseInt(cpos.group(1));
                    String c2Str = cpos.group(2);
                    int c2 = c2Str != null ? Integer.parseInt(c2Str) : c1;

                    // Map both coding positions to genomic, adjusting for transcript bases missing from the genome
                    TreeMap<Integer, Integer> gaps = getTranscriptGaps(genome, accession, transcript, "c");
                    if (gaps == null) return null;
                    int g1 = transcript.codingToGenomePosition(removeGaps(c1, gaps));
                    int g2 = transcript.codingToGenomePosition(removeGaps(c2, gaps));
                    if (g1 <= 0 || g2 <= 0) return null;

                    // Now parse optional intronic offsets for each endpoint separately
                    // Patterns like: 123+5 or 123-2 at the beginning, optionally followed by _ and second with offset
                    Matcher offs = Pattern.compile("^(\\d+)([+-]\\d+)?(?:_(\\d+)([+-]\\d+)?)?").matcher(positionPart);
                    if (offs.find()) {
                        String off1Str = offs.group(2);
                        String off2Str = offs.group(4);
                        if (off1Str != null) {
                            int off1 = Integer.parseInt(off1Str);
                            if (transcript.getStrand() == Strand.NEGATIVE) off1 = -off1;
                            g1 += off1;
                        }
                        if (off2Str != null) {
                            int off2 = Integer.parseInt(off2Str);
                            if (transcript.getStrand() == Strand.NEGATIVE) off2 = -off2;
                            g2 += off2;
                        }
                    }

                    // If there is no explicit second coding position, ensure single-site locus
                    if (c2Str == null) {
                        g2 = g1;
                    }

                    int start = Math.min(g1, g2);
                    int endInclusive = Math.max(g1, g2);
                    int endExclusive = endInclusive + 1;
                    return new SearchCommand.SearchResult(SearchCommand.ResultType.LOCUS, transcript.getChr(), start, endExclusive);
                }
                return null;
            }
            default:
                return null;
        }
    }

    /**
     * Convert a transcript position (1-based, from transcription start) to genomic position
     * for non-coding transcripts. Walks through exons to find the genomic coordinate.
     */
    private static int transcriptPositionToGenomicPosition(BasicFeature transcript, int transcriptPos) {
        // Handle positions upstream of transcript start (negative n. values)
        if (transcriptPos <= 0) {
            int d = Math.abs(transcriptPos);
            return transcript.getStrand() == Strand.POSITIVE ? (transcript.getStart() - d) : (transcript.getEnd() + d);
        }

        List<Exon> exons = transcript.getExons();
        if (exons == null || exons.isEmpty()) {
            // No exons, treat as simple feature
            if (transcript.getStrand() == Strand.POSITIVE) {
                return transcript.getStart() + transcriptPos - 1;
            } else {
                return transcript.getEnd() - transcriptPos + 1;
            }
        }

        boolean positive = transcript.getStrand() == Strand.POSITIVE;
        int accumulatedLength = 0;

        // Sort exons appropriately based on strand
        List<Exon> sortedExons = new ArrayList<>(exons);
        if (!positive) {
            sortedExons.sort((e1, e2) -> Integer.compare(e2.getStart(), e1.getStart()));
        } else {
            sortedExons.sort(Comparator.comparingInt(Exon::getStart));
        }

        for (Exon exon : sortedExons) {
            int exonLength = exon.getEnd() - exon.getStart();
            if (accumulatedLength + exonLength >= transcriptPos) {
                // Position is in this exon
                int offsetInExon = transcriptPos - accumulatedLength - 1;
                if (positive) {
                    return exon.getStart() + offsetInExon;
                } else {
                    return exon.getEnd() - offsetInExon - 1;
                }
            }
            accumulatedLength += exonLength;
        }

        // Position beyond transcript end
        return -1;
    }

    // Returned for transcript positions that do not exist in the genome
    private static final int MISSING = Integer.MIN_VALUE;

    /**
     * Return the differences in length between the transcript and its genomic exons, in transcription order.  The
     * key is the number of exon bases preceding the difference, the value is the number of transcript bases missing
     * from the exons at that point (negative if the exons have extra bases).  Returns null if the differences could
     * not be read, in which case positions are unreliable.
     *
     * @param type HGVS notation type.  Coding bases only are counted for "c" and "p", all exon bases for "n".
     */
    private static TreeMap<Integer, Integer> getTranscriptGaps(Genome genome, String accession, BasicFeature transcript, String type) {

        TreeMap<Integer, Integer> gaps = new TreeMap<>();
        List<Exon> exons = transcript.getExons();
        if (exons == null) return gaps;

        List<BasicFeature> diffs = genome.getRefseqDiffs(accession, transcript);
        if (diffs == null) return null;

        boolean coding = !"n".equals(type);
        boolean positive = transcript.getStrand() == Strand.POSITIVE;
        Set<Integer> introns = new HashSet<>();
        for (BasicFeature diff : diffs) {

            // Unaligned bases at the start of the transcript, e.g. "Transcript Skip: first213del", c.-183_30del
            if (diff.getName() != null && diff.getName().startsWith("Transcript Skip: first")) {
                if (coding) {
                    Matcher matcher = Pattern.compile(":c\\.(?:.*_)?(\\d+)del").matcher(diff.getAttribute("hgvsCN"));
                    if (matcher.find()) gaps.merge(0, Integer.parseInt(matcher.group(1)), Integer::sum);
                } else {
                    gaps.merge(0, Integer.parseInt(diff.getAttribute("txEnd")), Integer::sum);
                }
                continue;
            }

            int txSkipped = Integer.parseInt(diff.getAttribute("txSkipped"));
            int gSkipped = Integer.parseInt(diff.getAttribute("gSkipped"));
            // Skip base mismatches, and the "shifted" duplicate record of gaps with ambiguous placement
            if ((txSkipped == 0 && gSkipped == 0) ||
                    !"0".equals(diff.getAttribute("shiftL")) || !"0".equals(diff.getAttribute("shiftR"))) {
                continue;
            }
            // The base skipped by a ribosomal frameshift (e.g. OAZ1) is not translated
            if ("p".equals(type) && txSkipped == 1 && gSkipped == 1) {
                continue;
            }

            int start = diff.getStart();
            int end = diff.getEnd();
            int length = txSkipped - gSkipped;

            // Gaps are often represented by an intron, which can also exclude a few aligned bases.  Count these
            // as missing.  An intron can contain more than 1 gap.
            for (int i = 1; i < exons.size(); i++) {
                int intronStart = exons.get(i - 1).getEnd();
                int intronEnd = exons.get(i).getStart();
                if ((intronStart <= start && end <= intronEnd) || (start < intronEnd && end > intronStart)) {
                    start = Math.min(start, intronStart);
                    end = Math.max(end, intronEnd);
                    if (introns.add(i)) length += intronEnd - intronStart;
                    break;
                }
            }

            int position = 0;
            for (Exon exon : exons) {
                if (coding && exon.getCodingLength() == 0) continue;
                int exonStart = coding ? exon.getCdStart() : exon.getStart();
                int exonEnd = coding ? exon.getCdEnd() : exon.getEnd();
                position += Math.max(0, positive ?
                        Math.min(exonEnd, start) - exonStart :
                        exonEnd - Math.max(exonStart, end));
            }
            // A gap before the first coding base is in the UTR and does not affect coding positions
            if (!coding || position > 0) {
                gaps.merge(position, length, Integer::sum);
            }
        }
        return gaps;
    }

    /**
     * Convert a 1-based transcript position to the equivalent position counting only bases in the genomic exons.
     * Returns MISSING if the position is in a gap.
     */
    private static int removeGaps(int position, TreeMap<Integer, Integer> gaps) {
        for (Map.Entry<Integer, Integer> gap : gaps.entrySet()) {
            // Preceding gaps have been removed from "position" at this point
            if (position <= gap.getKey()) break;
            if (position <= gap.getKey() + gap.getValue()) return MISSING;
            position -= gap.getValue();
        }
        return position;
    }

    /**
     * Inverse of removeGaps
     */
    private static int addGaps(int position, TreeMap<Integer, Integer> gaps) {
        int missing = 0;
        for (int length : gaps.headMap(position).values()) {
            missing += length;
        }
        return position + missing;
    }

    /**
     * Return the 1-based transcript position of a genomic position, which must be in an exon.
     *
     * @param gaps transcript gaps for "n" notation
     */
    private static int genomicToTranscriptPosition(BasicFeature transcript, int position, TreeMap<Integer, Integer> gaps) {
        boolean positive = transcript.getStrand() == Strand.POSITIVE;
        int count = 0;
        for (Exon exon : transcript.getExons()) {
            count += Math.max(0, positive ?
                    Math.min(exon.getEnd(), position + 1) - exon.getStart() :
                    exon.getEnd() - Math.max(exon.getStart(), position));
        }
        return addGaps(count, gaps);
    }

    /**
     * Return the transcript position of c.1, or MISSING if the transcript is not coding.
     */
    private static int firstCodingBase(Genome genome, String accession, BasicFeature transcript, TreeMap<Integer, Integer> gaps) {
        int genomePosition = transcript.codingToGenomePosition(1);
        if (genomePosition <= 0) return MISSING;
        int position = genomicToTranscriptPosition(transcript, genomePosition, gaps);
        if (gaps.containsKey(0)) {
            // The start of the transcript is not aligned, this can include coding bases
            TreeMap<Integer, Integer> codingGaps = getTranscriptGaps(genome, accession, transcript, "c");
            if (codingGaps == null) return MISSING;
            position -= codingGaps.getOrDefault(0, 0);
        }
        return position;
    }

    /**
     * Return the transcript position of the last coding base, or MISSING if the transcript is not coding.
     */
    private static int lastCodingBase(BasicFeature transcript, TreeMap<Integer, Integer> gaps) {
        int codingLen = 0;
        if (transcript.getExons() != null) {
            for (Exon exon : transcript.getExons()) {
                codingLen += exon.getCodingLength();
            }
        }
        int genomePosition = transcript.codingToGenomePosition(codingLen);
        return genomePosition <= 0 ? MISSING : genomicToTranscriptPosition(transcript, genomePosition, gaps);
    }

    /**
     * Convert a transcript position to a genomic position.  Positions beyond the ends of the transcript are
     * counted along the genome.  Returns -1 if the position is missing from the genome.
     */
    private static int utrToGenomicPosition(BasicFeature transcript, int position, TreeMap<Integer, Integer> gaps) {
        boolean positive = transcript.getStrand() == Strand.POSITIVE;
        if (position < 1) {
            return positive ? transcript.getStart() + position - 1 : transcript.getEnd() - position;
        }
        position = removeGaps(position, gaps);
        if (position == MISSING) return -1;

        int length = 0;
        for (Exon exon : transcript.getExons()) {
            length += exon.getEnd() - exon.getStart();
        }
        if (position > length) {
            int distance = position - length;
            return positive ? transcript.getEnd() + distance - 1 : transcript.getStart() - distance;
        }
        return transcriptPositionToGenomicPosition(transcript, position);
    }

    private static BasicFeature getTranscript(Genome genome, String accession) {

        NamedFeature feature = genome.getManeTranscript(accession);

        if (feature == null) {
            feature = FeatureDB.getFeature(accession);
        }

        if (feature != null && feature instanceof BasicFeature) {
            BasicFeature transcript = (BasicFeature) feature;
            return transcript;
        }

        return null;
    }

}
