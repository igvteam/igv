package org.igv.session.autosave;

import org.igv.DirectoryManager;
import org.igv.prefs.Constants;
import org.igv.prefs.PreferencesManager;
import org.igv.session.Session;
import org.igv.session.JSONSessionWriter;
import org.igv.ui.IGV;

import java.io.File;
import java.io.IOException;
import java.text.SimpleDateFormat;
import java.util.*;
import java.util.regex.Pattern;

/**
 * Defines several static methods for saving and retrieving session autosave files
 */
public class SessionAutosaveManager {

    /**
     * Matches the names IGV gives timed autosave files, including those written by earlier versions (no "_" before the
     * date, colon-separated time, "Z" suffix, xml extension).  Other files, such as exit autosaves, are not rotated.
     * The date is written with the digits of the default locale, which are not always 0-9.
     */
    private static final Pattern TIMED_AUTOSAVE_NAME = Pattern.compile(
            "session_autosave_?\\d{4}-\\d{2}-\\d{2}T\\d{2}[:_]\\d{2}[:_]\\d{2}\\.\\d{3}Z?\\.(json|xml)",
            Pattern.UNICODE_CHARACTER_CLASS);

    /**
     * Returns a file object for the file corresponding to the autosave-on-exit session file, or an empty optional if
     * the file does not exist
     *
     * @return Optional containing a File object for the session autosave file or empty
     */
    public static synchronized Optional<File> getExitSessionAutosaveFile() {
        File autosavedSessionFile = new File(DirectoryManager.getAutosaveDirectory(), "exit_session_autosave.json");
        if(!autosavedSessionFile.exists()) {
            return Optional.empty();
        }
        return Optional.of(autosavedSessionFile);
    }

    /**
     * Saves the specified session to a file named to indicate it is an autosave.  Creates the file if one does not yet
     * exist, or overwrites an existing session autosave created on exit
     *
     * @param session the session to save
     * @throws IOException if saving the session fails
     */
    public static synchronized void saveExitSessionAutosaveFile(Session session) throws IOException {
        // Get the file we use for saving sessions on exit
        File autosavedSessionFile = new File(DirectoryManager.getAutosaveDirectory(), "exit_session_autosave.json");
        // Save the session
        (new JSONSessionWriter(IGV.getInstance())).saveSession(session, autosavedSessionFile);
    }

    /**
     * Gets a File object for each timed autosave session file in the autosave directory and returns an array of those
     * objects
     *
     * @return Array of autosave files
     */
    public static synchronized File[] getTimedSessionAutosaveFiles() {
        File[] autosaveFiles = DirectoryManager.getAutosaveDirectory().listFiles();
        // Include only files named by the timed autosave, files over the limit are deleted
        return Arrays.stream(autosaveFiles)
                .filter(file -> isTimedAutosaveName(file.getName()))
                .toArray(File[]::new);
    }

    static boolean isTimedAutosaveName(String name) {
        return TIMED_AUTOSAVE_NAME.matcher(name).matches();
    }

    /**
     * Creates a new timed autosave session file and writes the provided session to it
     *
     * @param session The session to save
     * @throws IOException if saving the session or deleting sessions over the limit fails
     */
    public static synchronized void saveTimedSessionAutosaveFile(Session session) throws IOException {
        // Create a filename for the new autosave file that includes the current datetime
        // Note: no colons, they are not legal in Windows filenames.  "_" sorts after digits and ":" so files written
        // with the earlier format (no "_" before the date, colon-separated time) still sort as older.
        String currentDate = new SimpleDateFormat("yyyy-MM-dd'T'HH_mm_ss.SSS").format(new Date());
        String newAutosaveFilename = "session_autosave_" + currentDate + ".json";

        // Create the file
        File autosavedSessionFile = new File(DirectoryManager.getAutosaveDirectory(), newAutosaveFilename);
        autosavedSessionFile.createNewFile();

        // If this puts the number of timed autosave files over the maximum, delete the oldest (the first in
        // alphabetical order) until we are back at the maximum
        File[] autosaves = getTimedSessionAutosaveFiles();
        int excess = autosaves.length - PreferencesManager.getPreferences().getAsInt(Constants.AUTOSAVES_TO_KEEP);
        if(excess > 0) {
            Arrays.sort(autosaves);
            for(int i = 0; i < excess; i++) {
                autosaves[i].delete();
            }
        }

        // Save the session
        (new JSONSessionWriter(IGV.getInstance())).saveSession(session, autosavedSessionFile);
    }

    /**
     * Gets a File object for the most recent file in the autosave directory, or an empty optional if the directory is
     * empty
     *
     * @return Optional containing a File object for the session autosave file or empty
     */
    public static synchronized Optional<File> getMostRecentAutosaveFile() throws IOException{
        File[] autosaveFiles = DirectoryManager.getAutosaveDirectory().listFiles();
        if(autosaveFiles.length < 1) {
            return Optional.empty();
        }
        // Check the modification dates of the files so we can figure out which is the most recent.  Creation dates
        // can't be used, the exit autosave file is overwritten in place and keeps its original creation date.
        int latestIndex = 0;
        long latestCreationTime = autosaveFiles[0].lastModified();
        for(int i = 1; i < autosaveFiles.length; i++) {
            // This file is the new latest if it was modified later than the current latest
            long currentCreationTime = autosaveFiles[i].lastModified();
            if(currentCreationTime > latestCreationTime) {
                latestCreationTime = currentCreationTime;
                latestIndex = i;
            }
        }
        return Optional.of(autosaveFiles[latestIndex]);
    }
}
