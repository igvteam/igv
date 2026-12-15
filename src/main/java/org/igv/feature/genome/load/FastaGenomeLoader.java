package org.igv.feature.genome.load;

import org.igv.Globals;
import org.igv.exceptions.DataLoadException;
import org.igv.feature.genome.Genome;
import org.igv.feature.genome.fasta.FastaUtils;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.ui.IGV;
import org.igv.ui.util.MessageUtils;
import org.igv.util.FileUtils;
import org.igv.util.HttpUtils;
import org.igv.util.Utilities;

import java.io.File;
import java.io.IOException;

/**
 * Loader for a minimal genome of only reference sequence, which can be defined by a fasta or 2bit file.
 */
public class FastaGenomeLoader extends GenomeLoader {

    private static Logger log = LogManager.getLogger(FastaGenomeLoader.class);

    // A local fasta larger than this without an index prompts the user to create one
    static final long INDEX_PROMPT_SIZE = 100_000_000;
    // A local fasta larger than this without an index adds a warning to the prompt
    static final long LARGE_SIZE = 1_000_000_000;
    // Estimated ratio of sequence size to file size for a gzipped fasta
    static final int GZIP_RATIO = 4;

    private static final String LARGE_WARNING = "<br><b>Warning:</b> A non-indexed fasta file of this size will " +
            "require a large amount of memory, and IGV might become unresponsive.";

    private String genomePath;


    public FastaGenomeLoader(String genomePath) {
        this.genomePath = genomePath;
    }

    @Override
    public Genome loadGenome() throws IOException {

        GenomeConfig config = new GenomeConfig();
        String id = genomePath;
        String name;
        if (HttpUtils.isRemoteURL(genomePath)) {
            name = Utilities.getFileNameFromURL(genomePath);
        } else {
            File file = new File(genomePath);
            if (!file.exists()) {
                throw new IOException(genomePath + " does not exist, could not load genome");
            }
            name = file.getName();
        }


        config.id = (id);
        config.setName(name);

        // True if the index of a remote fasta is assumed to exist, but was not given explicitly
        boolean remoteIndex = false;
        String fastaPath = null;

        if (genomePath.endsWith(".2bit")) {
            config.twoBitURL =(genomePath);

        } else {
            String fastaIndexPath;
            if (genomePath.endsWith(".fai")) {
                fastaPath = genomePath.substring(0, genomePath.length() - 4);
                fastaIndexPath = genomePath;
            } else {
                fastaPath = genomePath;
                fastaIndexPath = genomePath + ".fai";
            }

            // An index is optional.  Without one the entire sequence is read into memory, so for a large
            // local file the user is offered the option to create an index.  A remote file is taken to be
            // indexed, and the user is warned if the index cannot be loaded.
            // A gzipped fasta requires both a .fai and a .gzi index, which IGV cannot create.
            // In batch mode there are no prompts, a fasta with no index is read into memory.
            // igvtools (headless) requires an index, and creates one for a local file that has none.
            boolean gzipped = fastaPath.endsWith(Globals.GZIP_FILE_EXTENSION);
            boolean hasIndex;
            if (FileUtils.isRemote(fastaPath)) {
                hasIndex = true;
                // If the index was given explicitly failure to load it is an error
                remoteIndex = !genomePath.endsWith(".fai");
            } else if (Globals.isHeadless()) {
                if (!indexExists(fastaPath, fastaIndexPath)) {
                    if (gzipped) {
                        throw new IOException("No .fai and .gzi index found for " + fastaPath);
                    }
                    createIndex(fastaPath, fastaIndexPath, name);
                }
                hasIndex = true;
            } else {
                hasIndex = indexExists(fastaPath, fastaIndexPath);
                if (!hasIndex && genomePath.endsWith(".fai")) {
                    // The index was given explicitly, but the .gzi index of a gzipped fasta is missing
                    throw new IOException("No .fai and .gzi index found for " + fastaPath);
                }
                if (!hasIndex && !Globals.isBatch()) {
                    long size = FileUtils.getLength(fastaPath);
                    if (gzipped) {
                        if (size * GZIP_RATIO > LARGE_SIZE && !MessageUtils.confirm("<html>No index found for " + name + sizeString(size, true) + ".<br>" +
                                "The entire file will be read into memory." + LARGE_WARNING + "<br>Continue?")) {
                            throw new IOException("No index found for " + fastaPath + ", genome was not loaded");
                        }
                    } else if (size > INDEX_PROMPT_SIZE) {
                        if (MessageUtils.confirm("<html>No index found for " + name + sizeString(size, false) + ".<br>" +
                                "Without an index the entire file will be read into memory." +
                                (size > LARGE_SIZE ? LARGE_WARNING : "") + "<br>Create an index?")) {
                            hasIndex = createIndex(fastaPath, fastaIndexPath, name);
                        }
                    }
                }
            }

            config.fastaURL = (fastaPath);
            if (hasIndex) {
                config.indexURL = (fastaIndexPath);
            } else {
                config.indexed = false;
                if (IGV.hasInstance()) {
                    IGV.getInstance().setLoadingMessage("Reading " + name + "...");
                }
            }
        }

        try {
            return new Genome(config);
        } catch (Exception e) {
            if (!remoteIndex || Globals.isHeadless()) {
                throw e;
            }
            // The index of a remote fasta could not be loaded.  With the user's consent, which is assumed in batch
            // mode, the entire file is read.
            log.error("Error loading index for " + fastaPath, e);
            boolean gzipped = fastaPath.endsWith(Globals.GZIP_FILE_EXTENSION);
            long size = FileUtils.getLength(fastaPath);
            long memSize = gzipped ? size * GZIP_RATIO : size;
            if (!Globals.isBatch() && !MessageUtils.confirm("<html>Could not load an index for " + name + sizeString(size, gzipped) + ":<br>" +
                    e.getMessage() + "<br>The entire file will be downloaded and read into memory." +
                    (memSize > LARGE_SIZE ? LARGE_WARNING : "") + "<br>Continue?")) {
                throw new IOException("Could not load an index for " + fastaPath + ", genome was not loaded", e);
            }
            config.indexURL = null;
            config.indexed = false;
            if (IGV.hasInstance()) {
                IGV.getInstance().setLoadingMessage("Reading " + name + "...");
            }
            return new Genome(config);
        }
    }

    /**
     * Create an index for a local fasta file.  If the index cannot be created, for example because the fasta
     * has uneven line lengths or the directory is not writable, the user is given the option to proceed without one.
     * In igvtools the load fails.
     *
     * @return true if the index was created, false to proceed without an index
     */
    private static boolean createIndex(String fastaPath, String fastaIndexPath, String name) throws IOException {
        if (IGV.hasInstance()) {
            IGV.getInstance().setLoadingMessage("Creating index for " + name + "...");
        }
        try {
            FastaUtils.createIndexFile(fastaPath, fastaIndexPath);
            return true;
        } catch (DataLoadException | IOException e) {
            log.error("Could not create index for " + fastaPath, e);
            if (!Globals.isHeadless() && MessageUtils.confirm("<html>Could not create an index for " + name + ":<br>" + e.getMessage() +
                    "<br>Load without an index?")) {
                return false;
            }
            throw new IOException(e.getMessage(), e);
        }
    }

    private static boolean indexExists(String fastaPath, String fastaIndexPath) {
        return FileUtils.resourceExists(fastaIndexPath) &&
                (!fastaPath.endsWith(Globals.GZIP_FILE_EXTENSION) || FileUtils.resourceExists(fastaPath + ".gzi"));
    }

    /**
     * The file size as text for a message, for example " (152 MB)".  Empty if the size is not known.
     */
    private static String sizeString(long bytes, boolean gzipped) {
        if (bytes <= 0) {
            return "";
        }
        String size = bytes >= 1_000_000_000 ? String.format("%.1f GB", bytes / 1.0e9) :
                bytes >= 1_000_000 ? (bytes / 1_000_000) + " MB" : Math.max(1, bytes / 1000) + " KB";
        return " (" + size + (gzipped ? " compressed)" : ")");
    }

}
