package org.igv.ucsc.hub;

import org.igv.util.TestUtils;
import org.junit.Test;

import java.io.IOException;
import java.util.List;
import java.util.Map;

import static org.junit.Assert.assertEquals;

public class HubRegistryTest {

    @Test
    public void testParseGenomeHubTable() throws IOException {
        Map<String, List<String>> table = HubRegistry.parseGenomeHubTable(TestUtils.DATA_DIR + "hubs/genomeHubs.txt");
        assertEquals(2, table.size());
        assertEquals(List.of("https://example.org/hg19/hub.txt", "https://example.org/hg19/hub_1kg.txt"), table.get("hg19"));
        assertEquals(List.of("https://example.org/hg38/hub.txt"), table.get("hg38"));
    }
}
