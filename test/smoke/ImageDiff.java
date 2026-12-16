import javax.imageio.ImageIO;
import java.awt.image.BufferedImage;
import java.io.BufferedReader;
import java.io.File;
import java.io.InputStreamReader;

/**
 * Prints the percentage of pixels that differ for each pair of images.  Reads tab delimited pairs of paths from
 * stdin and writes one number per line.  Pixels beyond the edge of the smaller image count as different.
 */
public class ImageDiff {

    private static final int THRESHOLD = 24;

    public static void main(String[] args) throws Exception {
        BufferedReader reader = new BufferedReader(new InputStreamReader(System.in));
        String line;
        while ((line = reader.readLine()) != null) {
            String[] paths = line.split("\t");
            System.out.println(percentDifferent(ImageIO.read(new File(paths[0])), ImageIO.read(new File(paths[1]))));
        }
    }

    private static double percentDifferent(BufferedImage a, BufferedImage b) {
        int width = Math.max(a.getWidth(), b.getWidth());
        int height = Math.max(a.getHeight(), b.getHeight());
        long count = 0;
        for (int y = 0; y < height; y++) {
            for (int x = 0; x < width; x++) {
                boolean inBoth = x < a.getWidth() && x < b.getWidth() && y < a.getHeight() && y < b.getHeight();
                if (!inBoth || differ(a.getRGB(x, y), b.getRGB(x, y))) {
                    count++;
                }
            }
        }
        return Math.round(10000.0 * count / ((long) width * height)) / 100.0;
    }

    private static boolean differ(int rgb1, int rgb2) {
        for (int shift = 0; shift <= 16; shift += 8) {
            if (Math.abs(((rgb1 >> shift) & 0xff) - ((rgb2 >> shift) & 0xff)) > THRESHOLD) {
                return true;
            }
        }
        return false;
    }
}
