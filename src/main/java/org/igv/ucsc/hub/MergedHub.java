package org.igv.ucsc.hub;

import java.io.IOException;
import java.util.*;
import java.util.stream.Collectors;

/**
 * The annotation hubs of a genome, presented as a single hub.  Hubs are in priority order:  the labels are those of the
 * first hub, and where hubs define the same track (see {@link MergedTrackDbHub}) or the same "groups.txt" group the
 * definition from the first of them is used.
 */
public class MergedHub extends Hub {

    private final List<Hub> hubs;

    /**
     * @param hubs the hubs to merge, at least one, in priority order
     */
    public MergedHub(List<Hub> hubs) throws IOException {
        super(hubs.get(0).getUrl(),
                hubs.get(0).hubStanza,
                hubs.stream().flatMap(h -> h.genomeStanzas.stream()).collect(Collectors.toList()),
                null,
                mergeGroups(hubs));
        this.hubs = hubs;
    }

    private static List<Stanza> mergeGroups(List<Hub> hubs) {
        Map<String, Stanza> groups = new LinkedHashMap<>();
        for (Hub hub : hubs) {
            for (Stanza group : hub.groupStanzas) {
                groups.putIfAbsent(group.getProperty("name"), group);
            }
        }
        return new ArrayList<>(groups.values());
    }

    @Override
    public List<Hub> getHubs() {
        return hubs;
    }

    /**
     * Load and merge the trackDb of each hub that references the genome.
     */
    @Override
    TrackDbHub loadTrackDbHub(String genomeId) throws IOException {
        TrackDbHub merged = trackHubMap.get(genomeId);
        if (merged == null) {
            List<TrackDbHub> trackDbHubs = new ArrayList<>();
            for (Hub hub : hubs) {
                TrackDbHub trackDbHub = hub.loadTrackDbHub(genomeId);
                if (trackDbHub != null) {
                    trackDbHubs.add(trackDbHub);
                }
            }
            if (trackDbHubs.isEmpty()) {
                return null;
            }
            merged = new MergedTrackDbHub(trackDbHubs, groupStanzas);
            trackHubMap.put(genomeId, merged);
        }
        return merged;
    }
}
