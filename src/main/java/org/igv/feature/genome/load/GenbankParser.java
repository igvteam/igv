package org.igv.feature.genome.load;

import htsjdk.tribble.Feature;
import org.igv.Globals;
import org.igv.feature.BasicFeature;
import org.igv.feature.Exon;
import org.igv.feature.FeatureUtils;
import org.igv.feature.Strand;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.util.ParsingUtils;

import java.io.*;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * Sequence defined by a Genbank (.gbk) file.  These files contain a single sequence/chromosome/contig.
 */
public class GenbankParser {

    private static Logger log = LogManager.getLogger(GenbankParser.class);

    private String path;
    private String accession;
    private String version;
    private byte[] sequence;
    private List<Feature> features;
    private String locusName;
    private String[] aliases;
    private boolean headerRead;

    private static List<String> nameFields = Arrays.asList("gene");


    /**
     * @param path
     */
    public GenbankParser(String path) throws IOException {

        this.path = path;
        readFeatures(true);
    }

    public GenbankParser() throws IOException {

    }


    public void readFeatures(boolean readSequence) throws IOException {
        BufferedReader reader = null;
        try {
            reader = ParsingUtils.openBufferedReader(path);
            readFeatures_(readSequence, reader);
        } finally {
            if (reader != null) reader.close();
        }
    }

    public void readFeatures(InputStream inputStream, boolean readSequence) throws IOException {
        BufferedReader reader = null;
        try {
            reader = new BufferedReader(new InputStreamReader(inputStream));
            readFeatures_(readSequence, reader);
        } finally {
            if (reader != null) reader.close();
        }
    }

    private void readFeatures_(boolean readSequence, BufferedReader reader) throws IOException {
        readLocus(reader);

        String line = null;
        do {
            line = reader.readLine();
            if (line.startsWith("ACCESSION")) {
                readAccession(line);
            } else if (line.startsWith("VERSION")) {
                readVersion(line);
            } else if (line.startsWith("ALIASES")) {
                readAliases(line);
            }
        }
        while (line != null && !line.startsWith("FEATURES"));
        headerRead = true;

        line = readFeatures(reader);

        // Skip any other section (e.g. CONTIG) to the sequence, or to the end of a record that has none
        while (line != null && !line.startsWith("ORIGIN") && !line.startsWith("//")) {
            line = reader.readLine();
        }
        if (readSequence && line != null && line.startsWith("ORIGIN")) readOriginSequence(reader);
    }


    public byte[] getSequence(String chr, int qstart, int qend) {

        if (sequence == null) {
            return null;
        } else {
            final int start = Math.max(0, qstart);    // qstart should never be < 0
            final int end = Math.min(sequence.length, qend);
            int len = end - start;

            byte[] bytes = new byte[len];
            Arrays.fill(bytes, (byte) 0);
            int s = Math.max(start, 0);
            System.arraycopy(sequence, s, bytes, 0, len);  // This copy is a crime
            return bytes;
        }
    }


    /**
     * Return the total sequence length.  Added primarily for unit testing.
     *
     * @return
     */
    public int getSequenceLenth() {
        return sequence == null ? 0 : sequence.length;
    }


    public String getAccession() throws IOException {
        readHeader();
        if (accession == null) {
            accession = (new File(path)).getName();   // Default to file name if no accession found
        }
        return accession;
    }

    /**
     * Return the identifier for the genome defined by this file: the versioned accession ("NC_012920.1") where the
     * file has a VERSION line, otherwise the accession.  The sequence name, see getChr, stays unversioned.
     *
     * @return the genome id
     */
    public String getGenomeId() throws IOException {
        readHeader();
        return version != null ? version : getAccession();
    }

    /**
     * Read the lines preceding the FEATURES section, if that has not been done already.
     */
    private void readHeader() throws IOException {
        if (headerRead) {
            return;
        }
        try (BufferedReader reader = ParsingUtils.openBufferedReader(path)) {
            String line;
            while ((line = reader.readLine()) != null && !line.startsWith("FEATURES")) {
                if (line.startsWith("ACCESSION")) {
                    readAccession(line);
                } else if (line.startsWith("VERSION")) {
                    readVersion(line);
                }
            }
        }
        headerRead = true;
    }

    /**
     * Read the locus line
     * LOCUS       NT_030059             105338 bp    DNA     linear   CON 28-OCT-2010
     */
    private void readLocus(BufferedReader reader) throws IOException {
        String line = reader.readLine();
        String[] tokens = Globals.whitespacePattern.split(line);
        if (!tokens[0].equalsIgnoreCase("LOCUS")) {
            // throw exception
        }
        locusName = tokens[1].trim();
    }

    /**
     * Read the acession line
     * ACCESSION   K03160
     *
     * @throws IOException
     */
    private void readAccession(String line) {

        String[] tokens = Globals.whitespacePattern.split(line);
        if (tokens.length < 2) {
            log.warn("Genbank file missing ACCESSION number.");
        } else {
            accession = tokens[1].trim();
        }
    }


    /**
     * Read the version line, that is the accession with its version suffix.
     * VERSION     NC_012920.1  GI:251831106
     *
     * @param line
     */
    private void readVersion(String line) {

        String[] tokens = Globals.whitespacePattern.split(line);
        if (tokens.length >= 2) {
            version = tokens[1].trim();
        }
    }

    /**
     * Read the sequence aliases line  -- Note: this is an IGV extension
     * ACCESSION   K03160
     *
     * @throws IOException
     */
    private void readAliases(String line) {
        String[] tokens = Globals.whitespacePattern.split(line);
        if (tokens.length < 2) {
            //log.warn("Genbank file missing ACCESSION number.");
        } else {
            aliases = Globals.commaPattern.split(tokens[1]);
        }
    }


    /**
     * Read the origin section.   Example...
     * <p/>
     * ORIGIN
     * 1 gatcctccat atacaacggt atctccacct caggtttaga tctcaacaac ggaaccattg
     * 61 ccgacatgag acagttaggt atcgtcgaga gttacaagct aaaacgagca gtagtcagct
     * 121 ctgcatctga agccgctgaa gttctactaa gggtggataa catcatccgt gcaagaccaa
     *
     * @param reader
     */
    private void readOriginSequence(BufferedReader reader) throws IOException {

        String nextLine;
        ByteArrayOutputStream buffer = new ByteArrayOutputStream(100000); // TODO -- we might know length

        while ((nextLine = reader.readLine()) != null && !nextLine.startsWith("//")) {
            nextLine = nextLine.trim();
            String[] tokens = Globals.whitespacePattern.split(nextLine);
            for (int i = 1; i < tokens.length; i++) {
                buffer.write(tokens[i].getBytes());
            }
        }
        sequence = buffer.toByteArray();
    }


    /**
     * Return a string representing the chromosome/contig/sequence.  We use the accession if it is defined, otherwise
     * the first word in the LOCUS field.
     *
     * @return
     */
    public String getChr() {
        return accession == null ? locusName : accession;
    }

    /**
     * FEATURES             Location/Qualifiers
     * source          1..105338
     * /organism="Homo sapiens"
     * /mol_type="genomic DNA"
     * /db_xref="taxon:9606"
     * /chromosome="10"
     * gene            1..105338
     * /gene="PTEN"
     * /note="Derived by automated computational analysis using
     * gene prediction method: BestRefseq."
     * /db_xref="GeneID:5728"
     * /db_xref="HGNC:9588"
     * /db_xref="HPRD:03431"
     * /db_xref="MIM:601728"
     * <p/>
     * CDS             join(1033..1111,30588..30672,62076..62120,67609..67652,
     * 69576..69814,88681..88822,94416..94582,97457..97681,
     * 101850..102035)
     * /gene="PTEN"
     *
     * @param reader
     * @throws IOException
     */
    private String readFeatures(BufferedReader reader) throws IOException {


        String chr = getChr();

        //Process features until the next section (e.g. "ORIGIN"), the end of the record, or the end of the file
        features = new ArrayList<Feature>();
        BasicFeature f = null;
        String currentLocQualifier = null;
        String nextLine = null;
        int errorCount = 0;
        do {
            nextLine = reader.readLine();

            // TODO -- first line is source (required), has total length => use to size sequence
            // TODO -- keys start at column 6,   locations and qualifiers at column 22.

            // A line starting in column 0 (ORIGIN, CONTIG, "//") ends the feature table
            if (nextLine == null || (nextLine.length() > 0 && !Character.isWhitespace(nextLine.charAt(0)))) {
                break;
            }

            if (nextLine.length() < 6) {
                if (errorCount < 10) {
                    log.error("Unexpected line in genbank file (skipping): " + nextLine);
                }
                errorCount++;
                continue;
            }

            if (nextLine.charAt(5) != ' ') {

                if (f != null) {
                    addLocQualifier(f, currentLocQualifier);
                }

                String featureType = nextLine.substring(5, 21).trim();
                f = new BasicFeature();
                f.setChr(chr);
                f.setType(featureType);
                currentLocQualifier = nextLine.substring(21);

                if (!featureType.toLowerCase().equals("source")) {
                    features.add(f);
                }


            } else if (f != null) {
                String tmp = nextLine.substring(21).trim();
                if (tmp.length() > 0) {

                    boolean openQuote = currentLocQualifier.startsWith("/") && hasOpenQuote(currentLocQualifier);

                    // A line of a quoted value can start with '/', e.g. "... and" wrapped before "/or ..."
                    if (tmp.charAt(0) == '/' && !openQuote) {
                        addLocQualifier(f, currentLocQualifier);
                        currentLocQualifier = tmp;
                    } else {
                        // Lines of a quoted value are joined with a space.  Lines of a location, or of a value
                        // that is not quoted, e.g. /transl_except=(pos:join(10..11,15..15),aa:TERM), are not.
                        currentLocQualifier = currentLocQualifier + (openQuote ? " " : "") + tmp;
                    }
                }
            }
        }
        while (true);

        if (f != null) {
            addLocQualifier(f, currentLocQualifier);
        }

        return nextLine;
    }

    /**
     * Add a complete location or qualifier, which can span several lines in the file, to a feature.  A location or
     * qualifier is complete when the next one, the next feature, or the end of the feature table is read.
     *
     * @param f
     * @param locQualifier location string, or qualifier starting with "/"
     */
    private void addLocQualifier(BasicFeature f, String locQualifier) {

        if (locQualifier.startsWith("/")) {
            String[] tokens = Globals.equalPattern.split(locQualifier, 2);
            if (tokens.length > 1) {
                String keyName = tokens[0].length() > 1 ? tokens[0].substring(1) : "";
                String value = tokens[1];
                if (value.length() > 1 && value.startsWith("\"") && value.endsWith("\"")) {
                    // A quote within a value is written as two quotes
                    value = value.substring(1, value.length() - 1).replace("\"\"", "\"");
                }
                if (keyName.equals("translation")) {
                    // A sequence, the line breaks are not word breaks
                    value = Globals.whitespacePattern.matcher(value).replaceAll("");
                }
                f.setAttribute(keyName, value);
                if (nameFields.contains(keyName)) {
                    f.setName(value);
                }
            } else {
                // TODO -- don't know how to interpret, log?
            }
        } else {
            // location string TODO -- many forms of this to support

            // A complemented span of another sequence, e.g. complement(J00194.1:100..202), says nothing of the
            // strand here.  Other spans of another sequence are left out by createExons.
            String local = locQualifier.replaceAll("complement\\([^(),]*:[^(),]*\\)", "");

            // Crude test for strand
            Strand strand = local.contains("complement") ? Strand.NEGATIVE : Strand.POSITIVE;
            f.setStrand(strand);


            // join and complement functions irrelevant
            String joinString = local.replace("join", "");
            joinString = joinString.replace("order", "");
            joinString = joinString.replace("complement", "");
            joinString = joinString.replace("(", "");
            joinString = joinString.replace(")", "");
            joinString = joinString.replace("<", "");
            joinString = joinString.replace(">", "");

            // A single position is a span of one base
            List<Exon> exons = createExons(joinString, strand);
            if (exons.isEmpty()) {
                // No location in this sequence, or one that igv cannot interpret
                features.remove(f);
                return;
            }
            FeatureUtils.sortFeatureList(exons);
            Exon firstExon = exons.get(0);
            f.setStart(firstExon.getStart());
            Exon lastExon = exons.get(exons.size() - 1);
            f.setEnd(lastExon.getEnd());
            if (exons.size() > 1) {
                for (Exon exon : exons) {
                    f.addExon(exon);
                }
            }
        }
    }

    /**
     * Return true if a qualifier has a quoted value that is not yet closed, i.e. it continues on the next line.
     * A quote within a value is written as two quotes, so a complete value has an even number of them.
     *
     * @param qualifier qualifier starting with "/", as read so far
     */
    private static boolean hasOpenQuote(String qualifier) {
        String value = qualifier.substring(qualifier.indexOf('=') + 1);
        if (!value.startsWith("\"")) {
            return false;
        }
        int count = 0;
        for (int i = 0; i < value.length(); i++) {
            if (value.charAt(i) == '"') count++;
        }
        return count % 2 == 1;
    }


    /**
     * Create a list of Exon objects from the Embl join string.  Apparently exons in embl
     * format are represented by a single CDS record.
     *
     * @param joinString
     */
    List<Exon> createExons(String joinString, Strand strand) {
        String[] lociArray = joinString.split(",");
        List<Exon> exons = new ArrayList(lociArray.length);
        boolean isNegative = joinString.contains("complement");
        for (String loci : lociArray) {
            if (loci.contains(":")) {
                continue;   // A span of another sequence, e.g. J00194.1:100..202
            }
            String[] tmp = loci.trim().split("\\.\\.");
            int idx = tmp[0].indexOf('^');
            if (tmp.length == 1 && idx > 0) {
                // A site between two adjoining bases, e.g. 123^124.  Place it at the first of them.
                tmp[0] = tmp[0].substring(0, idx);
            }
            int exonStart = 0;    // - (isNegative ? 0 : 1);
            int exonEnd;
            try {
                exonStart = Integer.parseInt(tmp[0]) - 1;
                exonEnd = exonStart + 1;
                if (tmp.length > 1) {
                    exonEnd = Integer.parseInt(tmp[1]);
                }
            } catch (NumberFormatException e) {
                continue;   // A form of location that igv does not interpret
            }

            Exon r = new Exon(accession, exonStart, exonEnd, strand);
            exons.add(r);
        }
        return exons;
    }

    public byte[] getSequence() {
        return sequence;
    }

    public List<Feature> getFeatures() {
        return features;
    }

    public String getLocusName() {
        return locusName;
    }

    public String[] getAliases() {
        return aliases;
    }
}
