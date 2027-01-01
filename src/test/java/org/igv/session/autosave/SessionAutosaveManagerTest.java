package org.igv.session.autosave;

import org.junit.Test;

import java.text.SimpleDateFormat;
import java.util.Date;
import java.util.Locale;

import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

public class SessionAutosaveManagerTest {

    /**
     * Timed autosave deletes the oldest files it recognizes, which should not include exit autosaves or other files (#1994)
     */
    @Test
    public void testTimedAutosaveNames() {

        String[] timed = {
                "session_autosave_2026-12-03T15_54_08.681.json",
                "session_autosave2026-08-05T15:54:08.681Z.json",   // 3.0 betas
                "session_autosave2023-05-05T15:54:08.681Z.xml",    // 2.X
                new SimpleDateFormat("'session_autosave_'yyyy-MM-dd'T'HH_mm_ss.SSS'.json'",
                        Locale.forLanguageTag("ar-EG")).format(new Date())   // non-ASCII digits
        };
        for (String name : timed) {
            assertTrue(name, SessionAutosaveManager.isTimedAutosaveName(name));
        }

        String[] other = {
                "exit_session_autosave.json",
                "exit_session_autosave.xml",
                "igv_session.json",
                "notes.txt",
                "session_autosave_mine.json",
                "session_autosave_2026-12-03T15_54_08.681 copy.json",
                "session_autosave_2026-12-03T15_54_08.681.json.bak",
                "my_session_autosave_2026-12-03T15_54_08.681.json"
        };
        for (String name : other) {
            assertFalse(name, SessionAutosaveManager.isTimedAutosaveName(name));
        }
    }
}
