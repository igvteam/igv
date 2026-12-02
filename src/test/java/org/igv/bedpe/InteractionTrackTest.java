package org.igv.bedpe;

import org.json.JSONObject;
import org.junit.Test;

import static org.junit.Assert.*;

public class InteractionTrackTest {

    @Test
    public void testJSONRoundTrip() {

        InteractionTrack track = new InteractionTrack();
        track.direction = InteractionTrack.Direction.DOWN;
        track.graphType = InteractionTrack.GraphType.PROPORTIONAL_ARC;
        track.thickness = 3;
        track.showBlocks = true;
        track.autoscale = false;
        track.maxScore = 12.5;
        track.transparency = 0.25f;

        JSONObject json = new JSONObject();
        track.marshalJSON(json);

        // Numbers and booleans are written as such, not as strings
        assertEquals(3, json.get("thickness"));
        assertEquals(true, json.get("showBlocks"));
        assertEquals(false, json.get("autoscale"));

        InteractionTrack restored = new InteractionTrack();
        restored.unmarshalJSON(new JSONObject(json.toString()));

        assertEquals(InteractionTrack.Direction.DOWN, restored.direction);
        assertEquals(InteractionTrack.GraphType.PROPORTIONAL_ARC, restored.graphType);
        assertEquals(3, restored.thickness);
        assertTrue(restored.showBlocks);
        assertFalse(restored.autoscale);
        assertEquals(12.5, restored.maxScore, 1e-6);
        assertEquals(0.25f, restored.transparency, 1e-6);
    }

    /**
     * Earlier versions wrote numbers and booleans as strings
     */
    @Test
    public void testUnmarshalStringValues() {

        JSONObject json = new JSONObject("{\"thickness\": \"2\", \"showBlocks\": \"true\", \"autoscale\": \"false\"," +
                " \"maxScore\": \"7.5\", \"transparency\": \"0.1\", \"visibilityWindow\": \"10000\"}");

        InteractionTrack restored = new InteractionTrack();
        restored.unmarshalJSON(json);

        assertEquals(2, restored.thickness);
        assertTrue(restored.showBlocks);
        assertFalse(restored.autoscale);
        assertEquals(7.5, restored.maxScore, 1e-6);
        assertEquals(0.1f, restored.transparency, 1e-6);
        assertEquals(10000, restored.getVisibilityWindow());
    }
}
