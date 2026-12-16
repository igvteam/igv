import org.igv.Globals;
import org.igv.track.Track;
import org.igv.track.TrackClickEvent;
import org.igv.track.TrackMenuUtils;
import org.igv.ui.IGV;
import org.igv.ui.Main;
import org.igv.ui.panel.DataPanel;
import org.igv.ui.panel.ReferenceFrame;

import javax.swing.*;
import java.awt.*;
import java.awt.event.MouseEvent;
import java.awt.image.BufferedImage;
import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

/**
 * Starts IGV with a batch script that loads a session, then for every track asks for the popup text over a grid of positions, builds the
 * popup menu, and paints each display mode.  Exceptions are reported, the first of each kind with a stack trace.
 * No menu item is invoked.  Run by smoke.py.
 * <p>
 * Arguments: snapshot written by the script when the session is loaded, followed by IGV command line arguments.
 */
public class SmokeProbe {

    // Limits on time spent getting popup text, it is slow for deep alignment tracks and some remote files
    private static final long MAX_TRACK_MILLIS = 10000;
    private static final long MAX_TOTAL_MILLIS = 120000;

    private static final Set<String> reported = new HashSet<>();
    private static int failures = 0;
    private static long popupTextMillis = 0;

    public static void main(String[] args) throws Exception {

        Main.main(Arrays.copyOfRange(args, 1, args.length));
        // The batch script loads the session then writes a snapshot, which is the signal to start
        while (!new File(args[0]).exists()) {
            Thread.sleep(200);
        }
        Thread.sleep(2000);

        Globals.setBatch(true);             // No dialogs
        Globals.setSuppressMessages(true);

        int[] trackCount = {0};
        SwingUtilities.invokeAndWait(() -> {
            List<DataPanel> panels = new ArrayList<>();
            findDataPanels(IGV.getInstance().getMainPanel(), panels);
            for (DataPanel panel : panels) {
                if (panel.getTrack() != null) {
                    trackCount[0]++;
                    probe(panel, panel.getTrack());
                }
            }
        });
        System.out.println("PROBE-DONE tracks=" + trackCount[0] + " failures=" + failures);
        System.exit(0);
    }

    private static void probe(DataPanel panel, Track track) {

        ReferenceFrame frame = panel.getFrame();
        int width = panel.getWidth();
        int height = Math.min(panel.getHeight(), 800);

        long startTime = System.currentTimeMillis();
        long stopTime = startTime + Math.min(MAX_TRACK_MILLIS, MAX_TOTAL_MILLIS - popupTextMillis);
        for (int y = 1; y < height && System.currentTimeMillis() < stopTime; y += 5) {
            for (int x = 1; x < width; x += 9) {
                try {
                    track.getValueStringAt(frame.getChrName(), frame.getChromosomePosition(x), x, y, frame);
                } catch (Throwable e) {
                    report("popup text", track, e);
                }
            }
        }
        popupTextMillis += System.currentTimeMillis() - startTime;

        for (int y : new int[]{2, height / 2}) {
            try {
                MouseEvent event = new MouseEvent(panel, MouseEvent.MOUSE_PRESSED, 0, 0, width / 2, y, 1, true, MouseEvent.BUTTON3);
                TrackMenuUtils.getPopupMenu(track, track.getName(), new TrackClickEvent(event, frame));
            } catch (Throwable e) {
                report("popup menu", track, e);
            }
        }

        Track.DisplayMode initialMode = track.getDisplayMode();
        for (Track.DisplayMode mode : new Track.DisplayMode[]{Track.DisplayMode.COLLAPSED, Track.DisplayMode.SQUISHED,
                Track.DisplayMode.EXPANDED, initialMode}) {
            try {
                track.setDisplayMode(mode);
                BufferedImage image = new BufferedImage(Math.max(1, width), Math.max(1, height), BufferedImage.TYPE_INT_ARGB);
                Graphics g = image.getGraphics();
                panel.paint(g);
                g.dispose();
            } catch (Throwable e) {
                report("display mode " + mode, track, e);
            }
        }
    }

    private static void findDataPanels(Container container, List<DataPanel> panels) {
        for (Component c : container.getComponents()) {
            if (c instanceof DataPanel) {
                panels.add((DataPanel) c);
            } else if (c instanceof Container) {
                findDataPanels((Container) c, panels);
            }
        }
    }

    private static void report(String action, Track track, Throwable e) {
        failures++;
        StackTraceElement[] trace = e.getStackTrace();
        String key = action + track.getClass() + e.getClass() + (trace.length > 0 ? trace[0] : "");
        if (reported.add(key)) {
            System.out.println("PROBE-FAIL " + action + ", " + track.getClass().getSimpleName() + " \"" + track.getName() + "\": " + e);
            for (int i = 0; i < Math.min(8, trace.length); i++) {
                System.out.println("    at " + trace[i]);
            }
        }
    }
}
