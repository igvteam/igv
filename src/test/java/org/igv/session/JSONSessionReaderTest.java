package org.igv.session;

import org.igv.data.TestDataSource;
import org.igv.renderer.DataRange;
import org.igv.track.DataSourceTrack;
import org.igv.track.WindowFunction;
import org.igv.util.TestUtils;
import org.json.JSONArray;
import org.json.JSONObject;
import org.junit.Test;

import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.IdentityHashMap;
import java.util.Map;

import static org.junit.Assert.*;

public class JSONSessionReaderTest {



    @Test

    /**
     * Test unmarshalling the following wig track
     *
     * {
     *   "name": "Homo sapiens GM12878 ATF2",
     *   "url": "https://www.encodeproject.org/files/ENCFF126YRP/@@download/ENCFF126YRP.bigWig",
     *   "metadata": {
     *     "Biosample": "Homo sapiens GM12878",
     *     "AssayType": "ChIP-seq",
     *     "Target": "ATF2",
     *     "BioRep": "2",
     *     "TechRep": "2_1",
     *     "OutputType": "signal p-value",
     *     "Format": "bigWig",
     *     "Lab": "Michael Snyder, Stanford",
     *     "Accession": "ENCFF126YRP",
     *     "Experiment": "ENCSR961PPA"
     *   },
     *   "order": 6,
     *   "format": "bigwig",
     *   "type": "wig",
     *   "color": "rgb(69, 132, 1)",
     *   "logScale": true,
     *   "min": 0,
     *   "max": 100,
     *   "windowFunction": "max"
     * }
     */
    public void testUnmarshalWigTrack() throws Exception {
        String jsonFilePath = TestUtils.DATA_DIR + "sessions/json/wigTrack.json";

        byte[] bytes = Files.readAllBytes(Paths.get(jsonFilePath));
        String jsonString = new String(bytes);
        JSONObject jsonObject = new JSONObject(jsonString);
        assertNotNull(jsonObject);

        DataSourceTrack track = new DataSourceTrack();
        track.setDatasource(new TestDataSource());
        track.unmarshalJSON(jsonObject);

        assertEquals("Homo sapiens GM12878 ATF2", track.getName());
        assertEquals(WindowFunction.max, track.getWindowFunction());

        DataRange dataRange = track.getDataRange();
        assertEquals(100, dataRange.getMaximum(), 0.00000001f);
        assertTrue(dataRange.isLog());
    }

    /**
     * "panel" entries (2.X panel layout) are expanded in place.  No tracks are dropped, each is tagged with its
     * panel, and for tracks in a panel file order becomes the explicit track order.
     */
    @Test
    public void testFlattenPanels() {
        JSONArray tracks = new JSONArray(
                "[{type: 'panel', name: 'DataPanel', height: 180, tracks: [{name: 'a', order: 9}, {name: 'b'}]}," +
                        " {name: 'c'}," +
                        " {type: 'panel', name: 'FeaturePanel', height: 90, tracks: [{name: 'd', order: 1}]}]");
        Map<JSONObject, String> panelNames = new IdentityHashMap<>();
        Map<String, Integer> panelHeights = new HashMap<>();

        JSONArray flat = JSONSessionReader.flattenPanels(tracks, panelNames, panelHeights, new HashSet<>());

        assertEquals(4, flat.length());
        String[] expectedNames = {"a", "b", "c", "d"};
        String[] expectedPanels = {"DataPanel", "DataPanel", null, "FeaturePanel"};
        for (int i = 0; i < 4; i++) {
            JSONObject json = flat.getJSONObject(i);
            assertEquals(expectedNames[i], json.getString("name"));
            if (expectedPanels[i] != null) {
                assertEquals(i + 1, json.getInt("order"));
            } else {
                assertFalse(json.has("order"));
            }
            assertEquals(expectedPanels[i], panelNames.get(json));
        }
        assertEquals(180, (int) panelHeights.get("DataPanel"));
        assertEquals(90, (int) panelHeights.get("FeaturePanel"));
    }

    /**
     * Positions of genome annotation tracks, which are in a panel but saved with the reference, are left open.
     */
    @Test
    public void testFlattenPanelsReservedOrders() {
        JSONArray tracks = new JSONArray(
                "[{type: 'panel', name: 'DataPanel', tracks: [{name: 'a'}]}," +
                        " {type: 'panel', name: 'FeaturePanel', tracks: [{name: 'b'}, {name: 'c'}]}]");
        JSONArray flat = JSONSessionReader.flattenPanels(tracks, new IdentityHashMap<>(), new HashMap<>(),
                new HashSet<>(Arrays.asList(1L, 3L, 4L)));
        assertEquals(2, flat.getJSONObject(0).getInt("order"));
        assertEquals(5, flat.getJSONObject(1).getInt("order"));
        assertEquals(6, flat.getJSONObject(2).getInt("order"));
    }

    /**
     * Without panels the array, including explicit track order, is left as is.
     */
    @Test
    public void testFlattenPanelsNoPanels() {
        JSONArray tracks = new JSONArray("[{name: 'a', order: 9}, {name: 'b'}]");
        JSONArray flat = JSONSessionReader.flattenPanels(tracks, new IdentityHashMap<>(), new HashMap<>(), new HashSet<>());
        assertEquals(2, flat.length());
        assertEquals(9, flat.getJSONObject(0).getInt("order"));
        assertFalse(flat.getJSONObject(1).has("order"));
    }

    /**
     * An alignment file with no type must be the only entry for the file (#1997)
     */
    @Test
    public void testAlignmentFileListedTwice() {
        String noType = "{\"url\": \"https://foo.bar/a.bam\"}";
        String alignment = "{\"url\": \"https://foo.bar/a.bam\", \"type\": \"alignment\"}";
        String coverage = "{\"url\": \"https://foo.bar/a.bam\", \"type\": \"coverage\"}";
        String other = "{\"url\": \"https://foo.bar/b.bam\"}";

        checkAlignmentTracks(noType, other);
        checkAlignmentTracks(coverage, alignment);

        assertThrows(RuntimeException.class, () -> checkAlignmentTracks(noType, noType));
        assertThrows(RuntimeException.class, () -> checkAlignmentTracks(noType, alignment));
        assertThrows(RuntimeException.class, () -> checkAlignmentTracks(coverage, other, noType));
        assertThrows(RuntimeException.class, () -> checkAlignmentTracks(
                "{\"type\": \"panel\", \"tracks\": [" + noType + "]}", alignment));
    }

    private static void checkAlignmentTracks(String... tracks) {
        new JSONSessionReader(null).checkAlignmentTracks(new JSONArray("[" + String.join(",", tracks) + "]"), new HashMap<>());
    }
}
