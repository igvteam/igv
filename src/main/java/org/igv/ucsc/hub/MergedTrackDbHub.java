package org.igv.ucsc.hub;

import java.util.*;
import java.util.stream.Collectors;

/**
 * The tracks of several hubs for a single genome, in priority order.  Tracks are the same if their bigDataUrls, which
 * the parser has converted to absolute urls, are equal.  A track defined by more than one hub is taken from the first.
 * Groups and other track containers are merged by name.
 */
class MergedTrackDbHub extends TrackDbHub {

    private static final String GENES_GROUP = "genes";

    private final List<TrackDbHub> hubs = new ArrayList<>();

    MergedTrackDbHub(List<TrackDbHub> sources, List<Stanza> groupStanzas) {

        super(new ArrayList<>(), groupStanzas);

        Set<String> urls = new HashSet<>();
        for (TrackDbHub source : sources) {

            List<Stanza> stanzas = source.trackStanzas.stream()
                    .filter(s -> !urls.contains(s.getProperty("bigDataUrl")))
                    .collect(Collectors.toList());

            // Added after filtering, a url repeated within a hub is not a duplicate.  Tracks IGV cannot display do not
            // replace those of later hubs.
            stanzas.stream().filter(TrackDbHub::isSupported).map(s -> s.getProperty("bigDataUrl")).forEach(urls::add);

            // Limit groups to those this hub uses.  Group and container names share a namespace, so a group from
            // another hub could conflict with a container in this one.
            Set<String> groupNames = stanzas.stream().map(s -> s.getProperty("group")).collect(Collectors.toSet());
            List<Stanza> groups = groupStanzas.stream()
                    .filter(g -> groupNames.contains(g.getProperty("name")))
                    .collect(Collectors.toList());

            // A new object, as the track configurations it creates are modified by the merge and by the track dialog
            hubs.add(new TrackDbHub(stanzas, groups));
            trackStanzas.addAll(stanzas);
        }
    }

    @Override
    public List<TrackConfigContainer> getGroupedTrackConfigurations(String hubName) {

        if (groupTrackConfigs == null) {
            List<TrackConfigContainer> containers = new ArrayList<>();
            int unsupported = 0;
            Set<String> unsupportedTypes = new TreeSet<>();
            for (TrackDbHub hub : hubs) {
                merge(containers, hub.getGroupedTrackConfigurations(hubName));
                unsupported += hub.getUnsupportedTrackCount();
                unsupportedTypes.addAll(hub.getUnsupportedTrackTypes());
            }
            unsupportedTrackCount = unsupported;
            unsupportedTrackTypes = unsupportedTypes;

            // The genes group is always first, whatever its priority in groups.txt
            for (TrackConfigContainer container : containers) {
                if (GENES_GROUP.equalsIgnoreCase(container.name)) {
                    container.priority = Integer.MIN_VALUE;
                }
            }
            containers.sort(Comparator.comparingInt(c -> c.priority));
            groupTrackConfigs = containers;
        }
        return groupTrackConfigs;
    }

    /**
     * Merge containers into the target list, combining the contents of those with the same name.
     */
    private static void merge(List<TrackConfigContainer> target, List<TrackConfigContainer> containers) {
        for (TrackConfigContainer container : containers) {
            TrackConfigContainer match = target.stream()
                    .filter(c -> Objects.equals(c.name, container.name))
                    .findFirst().orElse(null);
            if (match == null) {
                target.add(container);
            } else {
                match.tracks.addAll(container.tracks);
                merge(match.children, container.children);
            }
        }
    }
}
