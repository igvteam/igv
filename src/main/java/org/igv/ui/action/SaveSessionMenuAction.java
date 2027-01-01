package org.igv.ui.action;


import org.igv.DirectoryManager;
import org.igv.logging.*;
import org.igv.prefs.PreferencesManager;
import org.igv.ui.IGV;
import org.igv.ui.UIConstants;
import org.igv.ui.WaitCursorManager;
import org.igv.ui.util.FileDialogUtils;
import org.igv.ui.util.MessageUtils;

import javax.swing.*;
import java.awt.event.ActionEvent;
import java.io.File;

/**
 * @author jrobinso
 */
public class SaveSessionMenuAction extends MenuAction {

    static Logger log = LogManager.getLogger(SaveSessionMenuAction.class);
    IGV igv;

    /**
     *
     *
     * @param label
     * @param mnemonic
     * @param igv
     */
    public SaveSessionMenuAction(String label, int mnemonic, IGV igv) {
        super(label, null, mnemonic);
        this.igv = igv;
    }

    /**
     * Method description
     *
     * @param e
     */
    @Override
    public void actionPerformed(ActionEvent e) {


        File sessionFile = null;

        String currentSessionFilePath = igv.getSession().getPath();

        // Get the parent dir of the session file so we can check if it's in the autosave directory
        File parentDir = currentSessionFilePath == null ? null : new File(new File(currentSessionFilePath).getParent());

        // If the filepath is null or the file is in the autosave dir, use the default session file name
        String initFile = currentSessionFilePath == null || parentDir.equals(DirectoryManager.getAutosaveDirectory()) ?
                UIConstants.DEFAULT_SESSION_FILE : currentSessionFilePath;
        // Default to the directory of the current session, if any, otherwise the last directory used
        File initDir = initFile == currentSessionFilePath && parentDir.isDirectory() ? parentDir :
                PreferencesManager.getPreferences().getLastTrackDirectory();
        // The last directory used is the autosave directory if a session was opened from there.  Never default to it,
        // the files in it are managed by IGV and can be deleted
        if (DirectoryManager.getAutosaveDirectory().equals(initDir)) {
            initDir = DirectoryManager.getUserDefaultDirectory();
        }

        // IGV does not export XML sessions post release 3.0, suggest a json file name
        if (initFile.endsWith(".xml")) {
            initFile = initFile.substring(0, initFile.length() - 4) + ".json";
        }
        sessionFile = FileDialogUtils.chooseFile("Save Session",
                initDir,
                new File(initFile),
                FileDialogUtils.SAVE);


        if (sessionFile == null) {
            igv.resetStatusMessage();
            return;
        }

        if (DirectoryManager.getAutosaveDirectory().equals(sessionFile.getParentFile())) {
            MessageUtils.showMessage("Sessions cannot be saved to the autosave folder, IGV can delete files in it.  Please choose another folder.");
            igv.resetStatusMessage();
            return;
        }

        // Convert xml session paths to json. IGV does not export XML sessions post release 3.0
        String filePath = sessionFile.getAbsolutePath();
        if (filePath.endsWith(".xml")) {
            sessionFile = new File(filePath.substring(0, filePath.length() - 4) + ".json");
        } else if (!filePath.toLowerCase().endsWith(".json")) {
            sessionFile = new File(filePath + ".json");
        }

        igv.setStatusBarMessage("Saving session to " + sessionFile.getAbsolutePath());


        final File sf = sessionFile;
        WaitCursorManager.CursorToken token = WaitCursorManager.showWaitCursor();
        try {
            igv.saveSession(sf);

        } catch (Exception e2) {
            JOptionPane.showMessageDialog(igv.getMainFrame(), "There was an error writing to " + sf.getName() + "(" + e2.getMessage() + ")");
            log.error("Failed to save session <br/>" + e2.getMessage(), e2);
        } finally {
            WaitCursorManager.removeWaitCursor(token);
            igv.resetStatusMessage();


        }
    }

}
