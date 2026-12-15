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

    private String genomePath;

    // Set to false to load the fasta without an index, reading the entire sequence into memory.
    public boolean indexed = true;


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

        if (genomePath.endsWith(".2bit")) {
            config.twoBitURL =(genomePath);

        } else {
            String fastaPath;
            String fastaIndexPath;
            if (genomePath.endsWith(".fai")) {
                fastaPath = genomePath.substring(0, genomePath.length() - 4);
                fastaIndexPath = genomePath;
            } else {
                fastaPath = genomePath;
                fastaIndexPath = genomePath + ".fai";
            }

            // An index is optional.  Without one the entire sequence is read into memory, so for a large
            // local file the user is offered the option to create an index, and for a remote file is warned.
            // A gzipped fasta requires both a .fai and a .gzi index, which IGV cannot create.
            // In batch mode there are no prompts, the fasta is taken to be indexed unless declared otherwise,
            // and an index is created for a local file that has none.
            boolean gzipped = fastaPath.endsWith(Globals.GZIP_FILE_EXTENSION);
            boolean hasIndex;
            if (!indexed) {
                hasIndex = false;
            } else if (Globals.isBatch()) {
                if (!FileUtils.isRemote(fastaPath) && !indexExists(fastaPath, fastaIndexPath)) {
                    if (gzipped) {
                        throw new IOException("No .fai and .gzi index found for " + fastaPath);
                    }
                    createIndex(fastaPath, fastaIndexPath, name);
                }
                hasIndex = true;
            } else {
                hasIndex = indexExists(fastaPath, fastaIndexPath);
                if (!hasIndex) {
                    long size = FileUtils.getLength(fastaPath);
                    // Size in memory, estimated for a gzipped file
                    long memSize = gzipped ? size * GZIP_RATIO : size;
                    String sizeString = size <= 0 ? "" : " (" + sizeString(size) + (gzipped ? " compressed)" : ")");
                    String warning = memSize > LARGE_SIZE ?
                            "<br><b>Warning:</b> A non-indexed fasta file of this size will require a large amount of " +
                                    "memory, and IGV might become unresponsive." : "";
                    if (FileUtils.isRemote(fastaPath)) {
                        if (!MessageUtils.confirm("<html>No index found for " + name + sizeString + ".<br>" +
                                "The entire file will be downloaded and read into memory." + warning + "<br>Continue?")) {
                            throw new IOException("No index found for " + fastaPath + ", genome was not loaded");
                        }
                    } else if (gzipped) {
                        if (memSize > LARGE_SIZE && !MessageUtils.confirm("<html>No index found for " + name + sizeString + ".<br>" +
                                "The entire file will be read into memory." + warning + "<br>Continue?")) {
                            throw new IOException("No index found for " + fastaPath + ", genome was not loaded");
                        }
                    } else if (memSize > INDEX_PROMPT_SIZE) {
                        if (MessageUtils.confirm("<html>No index found for " + name + sizeString + ".<br>" +
                                "Without an index the entire file will be read into memory." + warning + "<br>Create an index?")) {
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

        return new Genome(config);
    }

    /**
     * Create an index for a local fasta file.  If the index cannot be created, for example because the fasta
     * has uneven line lengths or the directory is not writable, the user is given the option to proceed without one.
     * In batch mode the load fails.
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
            if (!Globals.isBatch() && MessageUtils.confirm("<html>Could not create an index for " + name + ":<br>" + e.getMessage() +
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

    private static String sizeString(long bytes) {
        return bytes >= 1_000_000_000 ? String.format("%.1f GB", bytes / 1.0e9) :
                bytes >= 1_000_000 ? (bytes / 1_000_000) + " MB" : Math.max(1, bytes / 1000) + " KB";
    }

}
