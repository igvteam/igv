// Java
package org.igv.feature.genome;

import htsjdk.samtools.util.SequenceUtil;
import org.igv.feature.BasicFeature;
import org.igv.feature.Exon;
import org.igv.feature.IGVFeature;
import org.igv.feature.Strand;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.ui.action.SearchCommand;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.function.IntUnaryOperator;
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
                if (isIncomplete(positionPart, matcher)) return incompleteResult(hgvs);
                int start = Integer.parseInt(matcher.group(1));
                String endGroup = matcher.group(2);
                int end = endGroup != null ? Integer.parseInt(endGroup) : start;
                String chr = genome.getCanonicalChrName(accession);
                // UCSC style: 0-based start, half-open end. HGVS g. is 1-based inclusive.
                return createResult(hgvs, positionPart.substring(matcher.end()), genome, accession, null, chr, start - 1, end);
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

                // Each end of the range has an optional intronic offset (e.g., n.123, n.123_456, n.-7080_-1781, n.123+5_200-3)
                Matcher matcher = Pattern.compile("^(-?\\d+)([+-]\\d+)?(?:_(-?\\d+)([+-]\\d+)?)?").matcher(positionPart);
                if (!matcher.find()) return null;
                if (isIncomplete(positionPart, matcher)) return incompleteResult(hgvs);

                // Adjust for transcript bases missing from the genome
                TreeMap<Integer, Integer> gaps = getTranscriptGaps(genome, accession, transcript, "n");
                if (gaps == null) return null;

                for (int i = 1; i <= 3; i += 2) {
                    if (matcher.group(i) == null || matcher.group(i).startsWith("-")) continue;
                    SearchCommand.SearchResult error = checkIntronAnchor(hgvs, transcript, "n.",
                            Integer.parseInt(matcher.group(i)), matcher.group(i + 1),
                            n -> nonCodingToGenomicPosition(transcript, String.valueOf(n), null, gaps));
                    if (error != null) return error;
                }

                // Map both ends to genomic; if single, both are the same
                int g1 = nonCodingToGenomicPosition(transcript, matcher.group(1), matcher.group(2), gaps);
                int g2 = matcher.group(3) == null ? g1 :
                        nonCodingToGenomicPosition(transcript, matcher.group(3), matcher.group(4), gaps);
                if (g1 <= 0 || g2 <= 0) return null;

                // Normalize to genomic span regardless of strand
                return createResult(hgvs, positionPart.substring(matcher.end()), genome, accession, transcript,
                        transcript.getChr(), Math.min(g1, g2), Math.max(g1, g2) + 1);
            }
            case "c": {
                // Coding / UTR mapping
                BasicFeature transcript = getTranscript(genome, accession);
                if (transcript == null) return null;

                // Each end of the range has an optional 5' UTR (-) or 3' UTR (*) prefix and an optional intronic
                // offset (e.g., c.215, c.-211-1058, c.*526_*529, c.-5_10, c.96+1_97-1)
                Matcher matcher = Pattern.compile("^([-*]?)(\\d+)([+-]\\d+)?(?:_([-*]?)(\\d+)([+-]\\d+)?)?").matcher(positionPart);
                if (!matcher.find()) return null;
                if (isIncomplete(positionPart, matcher)) return incompleteResult(hgvs);

                for (int i = 1; i <= 4; i += 3) {
                    if (matcher.group(i + 1) == null) continue;
                    String prefix = matcher.group(i);
                    String acc = accession;
                    SearchCommand.SearchResult error = checkIntronAnchor(hgvs, transcript, "c." + prefix,
                            Integer.parseInt(matcher.group(i + 1)), matcher.group(i + 2),
                            n -> codingToGenomicPosition(genome, acc, transcript, prefix, String.valueOf(n), null));
                    if (error != null) return error;
                }

                int g1 = codingToGenomicPosition(genome, accession, transcript, matcher.group(1), matcher.group(2), matcher.group(3));
                int g2 = matcher.group(5) == null ? g1 :
                        codingToGenomicPosition(genome, accession, transcript, matcher.group(4), matcher.group(5), matcher.group(6));
                if (g1 <= 0 || g2 <= 0) return null;

                return createResult(hgvs, positionPart.substring(matcher.end()), genome, accession, transcript,
                        transcript.getChr(), Math.min(g1, g2), Math.max(g1, g2) + 1);
            }
            default:
                return null;
        }
    }

    /**
     * True if only part of the position could be parsed, for example the uncertain range "c.96+?_97-?".  The
     * location would be misleading.
     */
    private static boolean isIncomplete(String positionPart, Matcher matcher) {
        return matcher.end() < positionPart.length() && "_+-?*".indexOf(positionPart.charAt(matcher.end())) >= 0;
    }

    /**
     * For error messages.  Names the transcript used if the notation does not, e.g. "BRAF:c.1799T>A".
     */
    private static String withTranscript(String hgvs, BasicFeature transcript) {
        if (transcript == null) return hgvs;
        String id = transcript.getIdentifier() != null ? transcript.getIdentifier() : transcript.getName();
        String ncbiId = transcript.getAttribute("ncbiId");   // MANE transcripts are named by Ensembl id
        String accession = hgvs.substring(0, hgvs.indexOf(':')).replaceAll("\\(.*", "");
        if (accession.equalsIgnoreCase(id) || accession.equalsIgnoreCase(ncbiId)) return hgvs;
        return hgvs + " (transcript " + (ncbiId != null ? ncbiId : id) + ")";
    }

    private static SearchCommand.SearchResult incompleteResult(String hgvs) {
        SearchCommand.SearchResult result = new SearchCommand.SearchResult();
        result.setMessage(hgvs + ": the position is uncertain or can not be read");
        return result;
    }

    /**
     * Convert one end of a coding (c.) position to a 0-based genomic position.  Returns -1 if it can not be mapped.
     *
     * @param prefix "-" for the 5' UTR, "*" for the 3' UTR, otherwise empty
     * @param offset intronic offset, or null
     */
    private static int codingToGenomicPosition(Genome genome, String accession, BasicFeature transcript,
                                               String prefix, String number, String offset) {
        int n = Integer.parseInt(number);
        int position;
        if (prefix.isEmpty()) {
            // Adjust for transcript bases missing from the genome
            TreeMap<Integer, Integer> gaps = getTranscriptGaps(genome, accession, transcript, "c");
            if (gaps == null) return -1;
            position = transcript.codingToGenomePosition(removeGaps(n, gaps));
        } else {
            // UTR positions are counted along the exons from the first or last coding base
            boolean utr5 = "-".equals(prefix);
            TreeMap<Integer, Integer> gaps = getTranscriptGaps(genome, accession, transcript, "n");
            if (gaps == null) return -1;
            int codingBase = utr5 ? firstCodingBase(genome, accession, transcript, gaps) : lastCodingBase(transcript, gaps);
            if (codingBase == MISSING) return -1;
            position = utrToGenomicPosition(transcript, utr5 ? codingBase - n : codingBase + n, gaps);
        }
        if (position <= 0) return -1;
        return applyOffset(transcript, position, offset);
    }

    /**
     * Convert one end of a non-coding (n.) position to a 0-based genomic position.  Returns -1 if it can not be mapped.
     *
     * @param offset intronic offset, or null
     */
    private static int nonCodingToGenomicPosition(BasicFeature transcript, String number, String offset,
                                                  TreeMap<Integer, Integer> gaps) {
        int t = Integer.parseInt(number);
        if (t > 0) t = removeGaps(t, gaps);
        if (t == MISSING) return -1;
        int position = transcriptPositionToGenomicPosition(transcript, t);
        if (position <= 0) return -1;
        return applyOffset(transcript, position, offset);
    }

    /**
     * An intronic offset is counted from the last base of an exon (+) or the first base of an exon (-).  Returns an
     * error result if the position the offset is counted from is neither, the notation is not valid and the
     * location would not be the one intended.  A valid position is suggested if there is one nearby.
     *
     * @param label     notation up to the position, for example "c." or "c.*"
     * @param n         the position the offset is counted from
     * @param offset    intronic offset, or null
     * @param toGenomic converts a position to a 0-based genomic position
     * @return an error result, or null if the notation is valid
     */
    private static SearchCommand.SearchResult checkIntronAnchor(String hgvs, BasicFeature transcript, String label,
                                                                int n, String offset, IntUnaryOperator toGenomic) {
        if (offset == null || transcript.getExons() == null) return null;
        boolean last = offset.startsWith("+");
        int position = toGenomic.applyAsInt(n);
        if (position <= 0 || isExonEdge(transcript, position, last)) return null;

        // Outside the transcript there are no introns, the offset is a plain count of bases (e.g. c.-211-1058)
        int target = applyOffset(transcript, position, offset);
        if (position < transcript.getStart() || position >= transcript.getEnd() ||
                target < transcript.getStart() || target >= transcript.getEnd()) return null;

        String message = withTranscript(hgvs, transcript) + ": " + label + n + " is not the " + (last ? "last" : "first") + " base of an exon.";
        // The search is limited to a few bases, a suggestion further away is as likely to be wrong
        for (int k = 1; k <= 5 && !message.endsWith("?"); k++) {
            for (int candidate : new int[]{n - k, n + k}) {
                if (candidate > 0 && isExonEdge(transcript, toGenomic.applyAsInt(candidate), last)) {
                    message += "  Did you mean " + label + candidate + offset + "?";
                    break;
                }
            }
        }
        SearchCommand.SearchResult result = new SearchCommand.SearchResult();
        result.setMessage(message);
        return result;
    }

    /**
     * True if the 0-based genomic position is the last, or first, base of an exon in the direction of transcription.
     */
    private static boolean isExonEdge(BasicFeature transcript, int position, boolean last) {
        boolean end = last == (transcript.getStrand() == Strand.POSITIVE);
        for (Exon exon : transcript.getExons()) {
            if (position == (end ? exon.getEnd() - 1 : exon.getStart())) return true;
        }
        return false;
    }

    /**
     * Apply an intronic offset, which is in the direction of transcription.
     */
    private static int applyOffset(BasicFeature transcript, int position, String offset) {
        if (offset == null) return position;
        int o = Integer.parseInt(offset);
        return transcript.getStrand() == Strand.POSITIVE ? position + o : position - o;
    }

    /**
     * Create the search result for a location, 0-based and half-open.  If the notation is a substitution, for
     * example "c.215C>G", its reference base is compared to the genome.  A difference means the location is not the
     * one intended, the result is an error.
     *
     * @param variant    the notation following the position, e.g. "C>G"
     * @param transcript the transcript for "c" and "n" notations, otherwise null
     */
    private static SearchCommand.SearchResult createResult(String hgvs, String variant, Genome genome, String accession,
                                                           BasicFeature transcript, String chr, int start, int end) {

        Matcher matcher = Pattern.compile("^([ACGTU])>", Pattern.CASE_INSENSITIVE).matcher(variant);
        byte[] sequence = end - start == 1 && matcher.find() ? genome.getSequence(chr, start, end) : null;
        if (sequence != null && sequence.length == 1) {
            boolean negative = transcript != null && transcript.getStrand() == Strand.NEGATIVE;
            char genomeBase = Character.toUpperCase((char) (negative ? SequenceUtil.complement(sequence[0]) : sequence[0]));
            char base = Character.toUpperCase(matcher.group(1).charAt(0));
            if (base == 'U') base = 'T';
            if (base != genomeBase && !isKnownMismatch(genome, accession, transcript, start)) {
                SearchCommand.SearchResult result = new SearchCommand.SearchResult();
                result.setMessage(withTranscript(hgvs, transcript) + ": reference base " + base + " does not match the genome, which has " +
                        genomeBase + " at " + chr + ":" + end +
                        (negative ? " (reverse strand)" : ""));
                return result;
            }
        }
        // Not a deletion-insertion, which can also be written with the deleted bases ("delAGinsGC")
        if (variant.matches("(?i)^(del|dup)(?!.*ins).*")) {
            int shift = leftAlignShift(genome, chr, start, end);
            start -= shift;
            end -= shift;
        }
        return new SearchCommand.SearchResult(SearchCommand.ResultType.LOCUS, chr, start, end);
    }

    /**
     * A deletion or duplication in a repeat has the same result at more than one position.  HGVS names the position
     * furthest along the transcript, alignments and VCF files use the leftmost position on the genome.  Returns the
     * number of bases the 0-based half-open interval can be moved left with the same result.
     */
    private static int leftAlignShift(Genome genome, String chr, int start, int end) {
        final int chunk = 100;
        int shift = 0;
        while (start - shift > 0) {
            int n = Math.min(chunk, start - shift);
            byte[] left = genome.getSequence(chr, start - shift - n, start - shift);
            byte[] right = genome.getSequence(chr, end - shift - n, end - shift);
            if (left == null || right == null || left.length != n || right.length != n) break;
            int i = 0;
            while (i < n && "ACGT".indexOf(Character.toUpperCase((char) left[n - 1 - i])) >= 0 &&
                    Character.toUpperCase((char) left[n - 1 - i]) == Character.toUpperCase((char) right[n - 1 - i])) {
                i++;
            }
            shift += i;
            if (i < n) break;
        }
        return shift;
    }

    /**
     * True if the transcript is known to differ from the genome at the position.
     */
    private static boolean isKnownMismatch(Genome genome, String accession, BasicFeature transcript, int position) {
        List<IGVFeature> diffs = transcript == null ? null : genome.getRefseqDiffs(accession, transcript);
        if (diffs != null) {
            for (IGVFeature diff : diffs) {
                if (diff.getName() != null && diff.getName().startsWith("Mismatch") &&
                        diff.getStart() <= position && position < diff.getEnd()) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * Convert a transcript position (1-based, from transcription start) to genomic position
     * for non-coding transcripts. Walks through exons to find the genomic coordinate.
     */
    private static int transcriptPositionToGenomicPosition(BasicFeature transcript, int transcriptPos) {
        // Handle positions upstream of transcript start (negative n. values)
        if (transcriptPos <= 0) {
            int d = Math.abs(transcriptPos);
            return transcript.getStrand() == Strand.POSITIVE ? (transcript.getStart() - d) : (transcript.getEnd() + d - 1);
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

        List<IGVFeature> diffs = genome.getRefseqDiffs(accession, transcript);
        if (diffs == null) return null;

        boolean coding = !"n".equals(type);
        boolean positive = transcript.getStrand() == Strand.POSITIVE;
        Set<Integer> introns = new HashSet<>();
        for (IGVFeature diff : diffs) {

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

    /**
     * Return the coding (c.) position of an exon base, for example "123", "-45" (5' UTR), or "*6" (3' UTR).
     * Returns null if it can not be determined.
     */
    private static String getCodingPosition(Genome genome, String accession, BasicFeature transcript, int position) {

        for (Exon exon : transcript.getExons()) {
            if (exon.getCodingLength() > 0 && position >= exon.getCdStart() && position < exon.getCdEnd()) {
                TreeMap<Integer, Integer> gaps = getTranscriptGaps(genome, accession, transcript, "c");
                return gaps == null ? null : String.valueOf(addGaps(transcript.genomeToCodingPosition(position) + 1, gaps));
            }
        }

        TreeMap<Integer, Integer> gaps = getTranscriptGaps(genome, accession, transcript, "n");
        if (gaps == null) return null;
        int firstCoding = firstCodingBase(genome, accession, transcript, gaps);
        int lastCoding = lastCodingBase(transcript, gaps);
        if (firstCoding == MISSING || lastCoding == MISSING) return null;

        int transcriptPosition = genomicToTranscriptPosition(transcript, position, gaps);
        return transcriptPosition < firstCoding ?
                "-" + (firstCoding - transcriptPosition) :
                "*" + (transcriptPosition - lastCoding);
    }

    private static BasicFeature getTranscript(Genome genome, String accession) {

        IGVFeature feature = genome.getManeTranscript(accession);

        if (feature == null && genome.getFeatureDB() != null) {
            var nf = genome.getFeatureDB().getFeature(accession);
            if (nf instanceof IGVFeature) {
                feature = (IGVFeature) nf;
            }
        }

        if (!(feature instanceof BasicFeature)) {
            return null;
        }
        return (BasicFeature) feature;
    }

    /**
     * Returns HGVS annotation for the position, for ref and alt bases.  If a MANE transcript is available that is
     * used with coding notation (c.), otherwise genome position is used with genomic notation (g.).
     * Example: NM_000302.3:c.1234 or NM_000302.3:c.123+5 (intronic) or NC_000001.11:g.1234567
     *
     * @param genome The genome
     * @param chr The chromosome name
     * @param position The genomic position (0-based)
     * @return HGVS notation string, or null if error
     */
    public static String createHGVSAnnotation(Genome genome, String chr, int position, byte reference, byte alternate) {

        try {
            BasicFeature transcript = genome.getManeTranscriptAt(chr, position);

            if (transcript != null && transcript.getExons() != null) {

                if (transcript.getStrand() == Strand.NEGATIVE) {
                    reference = SequenceUtil.complement(reference);
                    alternate = SequenceUtil.complement(alternate);
                }

                String positionString = "";

                String transcriptName = transcript.getName();
                for (String a : transcript.getAttributes().values()) {
                    if (a.startsWith("NM_") || a.startsWith("NR_")) {
                        transcriptName = a;
                        break;
                    }
                }
                if (transcriptName != null && !transcriptName.isEmpty()) {
                    // Check if position is within an exon (coding or non-coding)
                    boolean positionIsInExon = false;
                    for (Exon exon : transcript.getExons()) {
                        if (position >= exon.getStart() && position < exon.getEnd()) {
                            positionIsInExon = true;
                            break;
                        }
                    }

                    if (positionIsInExon) {
                        String codingPosition = getCodingPosition(genome, transcriptName, transcript, position);
                        if (codingPosition != null) {
                            positionString = transcriptName + ":c." + codingPosition;
                        }
                    } else {
                        // Position is intronic - find nearest exon boundary
                        // For HGVS, we reference the nearest base in the nearest exon
                        int nearestExonEdge = -1;
                        int minDistance = Integer.MAX_VALUE;
                        boolean positive = transcript.getStrand() == Strand.POSITIVE;

                        for (Exon exon : transcript.getExons()) {
                            // Check distance to the base at the start side of the exon
                            // exon.getStart() is 0-based inclusive
                            int distToStart = Math.abs(position - exon.getStart());
                            if (distToStart > 0 && distToStart < minDistance) {
                                minDistance = distToStart;
                                nearestExonEdge = exon.getStart();
                            }

                            // Check distance to the base at the end side of the exon
                            // exon.getEnd() is 0-based exclusive, so last base is at getEnd()-1
                            int distToEnd = Math.abs(position - (exon.getEnd() - 1));
                            if (distToEnd > 0 && distToEnd < minDistance) {
                                minDistance = distToEnd;
                                nearestExonEdge = exon.getEnd() - 1;
                            }
                        }

                        String codingPosition = nearestExonEdge < 0 ? null :
                                getCodingPosition(genome, transcriptName, transcript, nearestExonEdge);
                        if (codingPosition != null) {
                            // Calculate offset: positive = downstream of exon, negative = upstream of exon
                            int offset = position - nearestExonEdge;
                            // For positive strand: + means to the right, - means to the left
                            // For negative strand: + means to the left (genomically), - means to the right
                            // But in HGVS, the sign is relative to transcript direction, so we need to flip for negative strand
                            if (!positive) {
                                offset = -offset;
                            }
                            String sign = offset >= 0 ? "+" : "";
                            positionString = transcriptName + ":c." + codingPosition + sign + offset;
                        }
                    }
                }

                if (!positionString.isEmpty()) {
                    return positionString + (char) reference + ">" + (char) alternate;
                }

                // No coding position, restore the genomic strand for the fallback
                if (transcript.getStrand() == Strand.NEGATIVE) {
                    reference = SequenceUtil.complement(reference);
                    alternate = SequenceUtil.complement(alternate);
                }
            }

            // Fallback to genomic notation
            ChromAlias aliasRecord = genome.getAliasRecord(chr);
            String accession = chr;

            if (aliasRecord != null) {
                for (String alias : aliasRecord.values()) {
                    if (alias.startsWith("NC_") || alias.startsWith("NT_") || alias.startsWith("NW_") ||
                            alias.startsWith("NG_") || alias.startsWith("NM_") || alias.startsWith("NR_") ||
                            alias.startsWith("NP_")) {
                        accession = alias;
                        break;
                    }
                }
            }


            // HGVS genomic coordinate is 1-based; position parameter is 0-based
            return accession + ":g." + (position + 1) + (char) reference + ">" + (char) alternate;
        } catch (IOException e) {
            log.error("Error getting HGVS position", e);
            return null;
        }
    }


}
