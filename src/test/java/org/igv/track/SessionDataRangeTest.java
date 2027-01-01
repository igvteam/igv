package org.igv.track;

import org.igv.AbstractHeadlessTest;
import org.json.JSONObject;
import org.junit.Test;

import java.util.Arrays;

import static org.junit.Assert.*;

/**
 * A "min" and "max" in a JSON session are used unless "autoscale" is explicitly true.
 */
public class SessionDataRangeTest extends AbstractHeadlessTest {

    private static DataSourceTrack restore(String json) {
        DataSourceTrack track = new DataSourceTrack(null, "test", null);
        track.unmarshalJSON(new JSONObject(json));
        return track;
    }

    @Test
    public void testRangeDisablesAutoscaleUnlessExplicit() {
        DataSourceTrack track = restore("{\"min\": 5, \"max\": 50}");
        assertFalse(track.getAutoScale());
        assertEquals(5, track.getDataRange().getMinimum(), 0);
        assertEquals(50, track.getDataRange().getMaximum(), 0);

        assertFalse(restore("{\"min\": 5, \"max\": 50, \"autoscale\": false}").getAutoScale());
        assertTrue(restore("{\"min\": 5, \"max\": 50, \"autoscale\": true}").getAutoScale());
        assertTrue(restore("{}").getAutoScale());
    }

    @Test
    public void testMergedTrackRangeAppliesToMembers() {
        DataSourceTrack a = restore("{}");
        DataSourceTrack b = restore("{}");
        MergedTracks merged = new MergedTracks("merged", Arrays.asList(a, b));
        assertTrue(merged.getAutoScale());

        merged.unmarshalJSON(new JSONObject("{\"min\": 5, \"max\": 50}"));
        assertFalse(merged.getAutoScale());
        assertEquals(50, a.getDataRange().getMaximum(), 0);
        assertEquals(50, b.getDataRange().getMaximum(), 0);
    }
}
