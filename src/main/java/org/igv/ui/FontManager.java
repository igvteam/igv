
package org.igv.ui;

import org.igv.prefs.IGVPreferences;
import org.igv.prefs.PreferencesManager;

import javax.swing.*;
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

        String fontFamily = getFontFamily(prefManager);
        int attribute = prefManager.getAsInt(DEFAULT_FONT_ATTRIBUTE);
        String key = fontFamily + "_" + attribute + "_" + size;
        Font font = fontCache.get(key);
        if (font == null) {
            font = createFont(fontFamily, attribute, size);
            fontCache.put(key, font);
        }
        return font;
    }

    static public Font getFont(int attribute, int size) {

        final IGVPreferences prefManager = PreferencesManager.getPreferences();
        String fontFamily = getFontFamily(prefManager);
        String key = fontFamily + "_" + attribute + "_" + size;
        Font font = fontCache.get(key);
        if (font == null) {
            font = createFont(fontFamily, attribute, size);
            fontCache.put(key, font);
        }
        return font;
    }

    public static void updateDefaultFont() {
        final IGVPreferences prefManager = PreferencesManager.getPreferences();
        String fontFamily = getFontFamily(prefManager);
        int attribute = prefManager.getAsInt(DEFAULT_FONT_ATTRIBUTE);
        defaultFont = createFont(fontFamily, attribute, DEFAULT_SIZE);
    }

    /**
     * @return the DEFAULT_FONT_FAMILY preference if the user has set it, otherwise null => use the look and feel font
     */
    private static String getFontFamily(IGVPreferences prefManager) {
        return prefManager.hasExplicitValue(DEFAULT_FONT_FAMILY) ? prefManager.get(DEFAULT_FONT_FAMILY) : null;
    }

    private static Font createFont(String fontFamily, int attribute, int size) {
        Font uiFont = fontFamily == null ? UIManager.getFont("Label.font") : null;
        if (uiFont != null) {
            return uiFont.deriveFont(attribute, (float) size);
        }
        return new Font(fontFamily == null ? Font.SANS_SERIF : fontFamily, attribute, size);
    }

}
