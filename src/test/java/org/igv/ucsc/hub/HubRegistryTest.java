package org.igv.ucsc.hub;

import org.igv.feature.genome.load.GenomeConfig;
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
        assertEquals(List.of("https://example.org/hg19/hub.txt", "https://example.org/hg19/hub_1kg.txt",
                "https://example.org/hg19/hub_tutorials.txt"), table.get("hg19"));
        assertEquals(List.of("https://example.org/hg38/hub.txt"), table.get("hg38"));
    }

    @Test(expected = IOException.class)
    public void testParseNotATable() throws IOException {
        HubRegistry.parseGenomeHubTable(TestUtils.DATA_DIR + "hubs/notAGenomeHubTable.html");
    }

    @Test(expected = IOException.class)
    public void testParseNoHubs() throws IOException {
        HubRegistry.parseGenomeHubTable(TestUtils.DATA_DIR + "hubs/genomeHubsNoHubs.txt");
    }

    @Test
    public void testGetHubUrls() {
        GenomeConfig config = new GenomeConfig();
        config.id = "noSuchGenome";
        config.annotationHubs = List.of("https://example.org/a/hub.txt", "https://example.org/c/hub.txt");
        config.setHubs(List.of("http://example.org/a/hub.txt", "https://example.org/b/hub.txt", "https://example.org/b/hub.txt/"));
        assertEquals(List.of("https://example.org/a/hub.txt", "https://example.org/c/hub.txt", "https://example.org/b/hub.txt"), HubRegistry.getHubUrls(config));
    }
}
