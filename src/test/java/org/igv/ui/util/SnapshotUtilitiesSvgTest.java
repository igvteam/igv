package org.igv.ui.util;

import org.igv.ui.panel.Paintable;
import org.junit.Test;

import javax.swing.*;
import java.awt.*;
import java.io.File;
import java.nio.file.Files;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

/**
 * Regression test for SVG snapshots truncated when larger than Batik's default canvas (issue #1421).
 */
public class SnapshotUtilitiesSvgTest {

    static final class StubPanel extends JPanel implements Paintable {
        private final int panelWidth;
        private final int snapshotHeight;

        StubPanel(int width, int height) {
            this.panelWidth = width;
            this.snapshotHeight = height;
            setSize(width, height);
        }

        @Override
        public int getWidth() {
            return panelWidth;
        }

        @Override
        public void paintOffscreen(Graphics2D g, Rectangle rect, boolean batch) {
            g.setColor(Color.RED);
            g.fillRect(rect.width - 10, rect.height - 10, 10, 10);
        }

        @Override
        public int getSnapshotHeight(boolean batch) {
            return snapshotHeight;
        }
    }

    @Test
    public void svgExportRootMatchesSnapshotDimensions() throws Exception {
        int width = 1200;
        int height = 800;
        StubPanel panel = new StubPanel(width, height);
        File out = Files.createTempFile("igv-svg-test", ".svg").toFile();
        out.deleteOnExit();
        try {
            SnapshotUtilities.doComponentSnapshot(panel, out, ImageFileTypes.Type.SVG, false);
            String svg = Files.readString(out.toPath());
            int svgStart = svg.indexOf("<svg");
            assertTrue("SVG root element not found", svgStart >= 0);
            String rootTag = svg.substring(svgStart, svg.indexOf('>', svgStart));
            Matcher w = Pattern.compile("\\bwidth=\"([0-9.]+)\"").matcher(rootTag);
            Matcher h = Pattern.compile("\\bheight=\"([0-9.]+)\"").matcher(rootTag);
            assertTrue("SVG root width not found in " + rootTag, w.find());
            assertTrue("SVG root height not found in " + rootTag, h.find());
            assertEquals(width, (int) Double.parseDouble(w.group(1)));
            assertEquals(height, (int) Double.parseDouble(h.group(1)));
        } finally {
            out.delete();
        }
    }
}
