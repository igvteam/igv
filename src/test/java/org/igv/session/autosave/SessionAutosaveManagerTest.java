package org.igv.session.autosave;

import org.junit.Test;

import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

public class SessionAutosaveManagerTest {

    /**
     * Timed autosave deletes the oldest files it recognizes, which should not include exit autosaves (#1994)
     */
    @Test
    public void testTimedAutosaveNames() {
        assertTrue(SessionAutosaveManager.isTimedAutosaveName("session_autosave_2026-12-03T15_54_08.681.json"));
        assertTrue(SessionAutosaveManager.isTimedAutosaveName("session_autosave2023-05-05T15:54:08.681Z.xml"));   // 2.X

        assertFalse(SessionAutosaveManager.isTimedAutosaveName("exit_session_autosave.json"));
        assertFalse(SessionAutosaveManager.isTimedAutosaveName("exit_session_autosave.xml"));   // 2.X
        assertFalse(SessionAutosaveManager.isTimedAutosaveName("notes.txt"));
    }
}
