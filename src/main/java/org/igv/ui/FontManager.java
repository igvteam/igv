
package org.igv.ui;

import org.igv.prefs.IGVPreferences;
import org.igv.prefs.PreferencesManager;

import java.awt.*;
import java.util.Hashtable;

import static org.igv.prefs.Constants.*;

/**
 * @author eflakes
 */
public class FontManager {


    public static final int DEFAULT_SIZE = 10;

    private static Font defaultFont;
    static Hashtable<String, Font> fontCache = new Hashtable();


    public static Font getDefaultFont() {
        if (defaultFont == null) {
            updateDefaultFont();
        }
        return defaultFont;
    }

    static public Font getFont(int size) {

        final IGVPreferences prefManager = PreferencesManager.getPreferences();

        String fontFamily = prefManager.get(DEFAULT_FONT_FAMILY);
        int attribute = prefManager.getAsInt(DEFAULT_FONT_ATTRIBUTE);
        String key = fontFamily + "_" + attribute + "_" + size;
        Font font = fontCache.get(key);
        if (font == null) {
            font = new Font(fontFamily, attribute, size);
            fontCache.put(key, font);
        }
        return font;
    }

    static public Font getFont(int attribute, int size) {

        final IGVPreferences prefManager = PreferencesManager.getPreferences();
        String fontFamily = prefManager.get(DEFAULT_FONT_FAMILY);
        String key = fontFamily + "_" + attribute + "_" + size;
        Font font = fontCache.get(key);
        if (font == null) {
            font = new Font(fontFamily, attribute, size);
            fontCache.put(key, font);
        }
        return font;
    }

    public static void updateDefaultFont() {
        final IGVPreferences prefManager = PreferencesManager.getPreferences();
        String fontFamily = prefManager.get(DEFAULT_FONT_FAMILY);
        int attribute = prefManager.getAsInt(DEFAULT_FONT_ATTRIBUTE);
        defaultFont = new Font(fontFamily, attribute, DEFAULT_SIZE);
    }

}
