package org.igv.ucsc.hub;

import org.igv.feature.genome.load.TrackConfig;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.List;
import java.util.stream.Collectors;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

public class MergedHubTest {

    @Rule
    public TemporaryFolder folder = new TemporaryFolder();

    /**
     * Hub "a" has priority.  Its "shared" track has a relative url, the same track in hub "b" an absolute one.
     */
    @Test
    public void testMerge() throws IOException {

        Hub a = createHub("a",
                group("map", "Mapping A", "1"),
                track("shared", "Shared A", "shared.bb", "group map"),
                "track unsupported\ntype bigLolly\nbigDataUrl b1.bb\ngroup map\n",     // b1 is taken from hub b
                track("a1", "A1", "a1.bb", "group late"),      // group defined by hub b only
                "track comp\ncompositeTrack on\nshortLabel Comp A\ngroup map\n",
                track("a2", "A2", "a2.bb", "parent comp"),
                "track comp2\ncompositeTrack on\nshortLabel Comp2 A\ngroup map\n");

        String sharedURL = new File(folder.getRoot(), "a/shared.bb").getAbsolutePath();
        String b1URL = new File(folder.getRoot(), "a/b1.bb").getAbsolutePath();
        Hub b = createHub("b",
                group("map", "Mapping B", "9") + group("genes", "Genes", "5") + group("late", "Late", "0.5") +
                        group("comp2", "Conflicts with container in a", "3"),
                track("shared", "Shared B", sharedURL, "group genes"),
                track("b1", "B1", b1URL, "group genes"),
                "track comp\ncompositeTrack on\nshortLabel Comp B\ngroup map\n",
                track("b2", "B2", "b2.bb", "parent comp"));

        MergedHub hub = new MergedHub(List.of(a, b));
        List<TrackConfigContainer> groups = hub.getGroupedTrackConfigurations("test1");

        // Genes first, regardless of priority.  The "map" group is as defined by hub a.
        assertEquals(List.of("Genes", "Late", "Mapping A"), groups.stream().map(g -> g.label).collect(Collectors.toList()));
        assertEquals(List.of("B1"), trackNames(groups.get(0)));
        assertEquals(List.of("A1"), trackNames(groups.get(1)));
        assertEquals(List.of("Shared A", "A2", "B2"), trackNames(groups.get(2)));

        assertEquals("Comp A", groups.get(2).children.get(0).label);
        assertEquals(5, hub.getSupportedTrackCount("test1"));

        // The hubs merged are not affected
        assertEquals(List.of("Shared B", "B1"), trackNames(b.getGroupedTrackConfigurations("test1").stream()
                .filter(g -> g.name.equals("genes")).findFirst().get()));
    }

    /**
     * Hubs that cannot be loaded are skipped, whether it is the hub.txt or the trackDb.txt file that is missing
     */
    @Test
    public void testFailedHubs() throws IOException {
        Hub a = createHub("a", "", track("a1", "A1", "a1.bb", "group genes"));
        Hub b = createHub("b", "", track("b1", "B1", "b1.bb", "group genes"));
        assertTrue(new File(folder.getRoot(), "a/trackDb.txt").delete());
        String missing = new File(folder.getRoot(), "missing/hub.txt").getAbsolutePath();

        MergedHub hub = HubParser.loadAnnotationHubs(List.of(missing, a.getUrl(), b.getUrl()), "test1");
        assertEquals(List.of(b), hub.getHubs());
        List<TrackConfigContainer> groups = hub.getGroupedTrackConfigurations("test1");
        assertEquals(1, groups.size());
        assertEquals(List.of("B1"), trackNames(groups.get(0)));

        assertThrows(IOException.class, () -> HubParser.loadAnnotationHubs(List.of(missing, a.getUrl()), "test1"));
    }

    /**
     * An error in a track definition affects that track only
     */
    @Test
    public void testInvalidTracks() throws IOException {
        String comp = "track comp\ncompositeTrack on\nshortLabel Comp\ngroup map\n";
        Hub a = createHub("a", "",
                track("bad", "Bad", "bad.bb", "group map\nmaxWindowToDraw abc"),
                comp,
                track("a1", "A1", "a1.bb", "parent comp"),
                comp,
                track("a2", "A2", "a2.bb", "parent comp"));
        Hub b = createHub("b", "", track("b1", "B1", "b1.bb", "group map"));

        List<TrackConfigContainer> groups = new MergedHub(List.of(a, b)).getGroupedTrackConfigurations("test1");
        assertEquals(1, groups.size());
        assertEquals(List.of("B1", "A1", "A2"), trackNames(groups.get(0)));
    }

    /**
     * The descriptor is read from the first stanza only, here the rest of the hub is not valid
     */
    @Test
    public void testLoadDescriptor() throws IOException {
        File file = folder.newFile("hub.txt");
        Files.writeString(file.toPath(), "# comment\n\nhub test\nshortLabel Short label\nlongLabel Long label\nuseOneFile on\n\ninclude missing.txt\n");
        HubDescriptor descriptor = HubParser.loadDescriptor(file.getAbsolutePath());
        assertEquals("Short label", descriptor.getShortLabel());
        assertEquals("Long label", descriptor.getLongLabel());
    }

    private static List<String> trackNames(TrackConfigContainer container) {
        return container.findTracks(t -> true).stream().map((TrackConfig t) -> t.name).collect(Collectors.toList());
    }

    private static String group(String name, String label, String priority) {
        return "name " + name + "\nlabel " + label + "\npriority " + priority + "\n\n";
    }

    private static String track(String name, String label, String url, String property) {
        return "track " + name + "\ntype bigBed\nshortLabel " + label + "\nlongLabel " + label +
                "\nbigDataUrl " + url + "\n" + property + "\n";
    }

    private Hub createHub(String name, String groups, String... tracks) throws IOException {
        File dir = folder.newFolder(name);
        Files.writeString(new File(dir, "hub.txt").toPath(), "hub " + name + "\nshortLabel " + name + "\ngenomesFile genomes.txt\n");
        Files.writeString(new File(dir, "genomes.txt").toPath(), "genome test1\ntrackDb trackDb.txt\ngroups groups.txt\n");
        Files.writeString(new File(dir, "groups.txt").toPath(), groups);
        Files.writeString(new File(dir, "trackDb.txt").toPath(), String.join("\n", tracks));
        return HubParser.loadHub(new File(dir, "hub.txt").getAbsolutePath());
    }
}
