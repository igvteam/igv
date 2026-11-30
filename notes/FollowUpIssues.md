# Follow-up issues found during the 2.x panel layout work

Found November 2026 while adding the optional 2.x panel layout (branch `legacy-panel-layout`).
None of these were caused by that work, and none were fixed. Each entry says what was seen, how to
reproduce it, and where to start. Line numbers are approximate; method names are the stable reference.

Test files below are under `test/data`. The genome used was `genomes/hg18.unittest.genome`.

---

## 1. Session reload loses gene track and cytoband for a `.genome` file genome

**Seen:** Load `hg18.unittest.genome`, load any track, save a JSON session, reload it. After reload
the "RefSeq genes" track and the ideogram (cytoband) are gone. The sequence track and the loaded
tracks come back. Happens with the 2.x layout on or off.

**Reproduce (batch):**
```
genome <abs>/test/data/genomes/hg18.unittest.genome
load <abs>/test/data/bed/Unigene.sample.bed
goto chr22:24,376,000-24,376,700
saveSession /tmp/s.json
new
load /tmp/s.json
snapshot after.png
```

**Where to start:**
- `JSONSessionWriter` writes the genome as "an expanded genome definition, minus its tracks"
  (comment near the `genomeJson.remove("tracks")` call). For a `.genome` archive that definition
  apparently carries neither the cytoband nor the bundled gene annotation.
- `JSONSessionReader`: the gene track's JSON entry has no `url`/`path`, so it is only restored if
  its id matches a track in `genomeTrackMap` (tracks present after the genome loads). If the
  reloaded genome has no gene track, the entry is silently skipped.
- Check what the saved `genome`/`reference` object contains for this case, and whether hosted
  genomes (saved by id, see memory "session genome by ID") are unaffected. Not checked.

---

## 2. `NullPointerException` in `DataPanel.paintComponent` when a track is removed

**Seen:**
```
java.lang.NullPointerException: Cannot invoke "org.igv.track.Track.getVisibilityWindow()"
  because the return value of "org.igv.ui.panel.DataPanel.getTrack()" is null
    at org.igv.ui.panel.DataPanel.paintComponent(DataPanel.java:124)
    at org.igv.ui.panel.DataPanelContainer.paintChildren(DataPanelContainer.java:115)
    ...
```
Logged as an unhandled exception; the app carries on.

**Reproduce:** intermittent. Seen when removing an alignment track from a thread other than the event
thread (batch command `remove gstt1_sample.bam` issued through `CommandExecutor` while the window
was repainting).

**Cause (read from code, not proven):** `IGV.removeTracks` loops over the panels and calls
`trackPanel.removeTracks(...)`, which sets `TrackPanel.track = null`, and only afterwards calls
`removeTrackPanel(trackPanel)`. Between the two a repaint on the event thread finds a panel that is
still in the hierarchy but has no track.

**Where to start:** either remove the panel from the container before clearing its track, or do the
whole removal on the event thread, or make `DataPanel.paintComponent` return early when
`getTrack()` is null. The same null would affect `TrackNamePanel` and `AttributePanel` painting.

---

## 3. Stale duplicate jars in `build/IGV-dist/lib` break `igv.sh`

**Seen:** after `./gradlew createDist`, `build/IGV-dist/igv.sh` failed at startup:
```
java.lang.NoSuchMethodError: 'GzipCompressorInputStream$Builder
  org.apache.commons.compress.compressors.gzip.GzipCompressorInputStream.builder()'
    at htsjdk.samtools.util.IOUtil.openGzipOrBgzfStream(IOUtil.java:634)
    at org.igv.oauth.OAuthUtils.loadAsString(OAuthUtils.java:148)
    ...
    at org.igv.ui.IGVMenuBar.createGoogleMenu(IGVMenuBar.java:1115)
```
The window never finished opening and the process hung.

**Cause:** `lib` contained two versions of the same libraries, `commons-compress-1.26.0.jar` and
`-1.28.0.jar`, `htsjdk-5.0.0.jar` and `-6.0.0.jar`. The launcher uses `lib/*` as the classpath, so
which version wins is arbitrary. `createDist` is a `Copy` task (`build.gradle` ~line 194) and does
not delete jars left by earlier builds after a dependency version bump.

**Where to start:** make `createDist` a `Sync`, or have it depend on a task that deletes
`build/IGV-dist/lib` first. `./gradlew clean createDist` is the workaround. Worth checking whether
the release packaging tasks (`createMacDistZip` etc.) always start from a clean directory.

---

## 4. Startup or load stalls for minutes with the event thread stuck in the macOS Metal renderer

**Seen:** intermittently (roughly 1 run in 10) a batch run sat for about five minutes at the `genome`
command and then completed normally. Thread dump during the stall:

- Event thread: painting the header (`RulerPanel.drawTicks` → `SunGraphics2D.drawString`) and
  waiting in `sun.java2d.metal.MTLRenderQueue$QueueFlusher.flushNow`, holding the AWT tree lock.
- Batch thread: `GenomeManager.setCurrentGenome` → `IGV.goToLocus` → `IGV.resetFrames` →
  `HeaderPanelContainer.createHeaderPanels` → `Container.removeAll`, blocked on the AWT tree lock.

No stall was seen in the runs made with `-Dsun.java2d.metal=false -Dsun.java2d.opengl=true`, but
that was only a handful of runs.

**Contributing factor in our code:** `UIUtilities.invokeAndWaitOnEventThread` runs the runnable
inline, on the calling thread, when `Globals.isBatch()` is true. Batch commands therefore modify the
Swing hierarchy off the event thread while the event thread paints. That explains the lock
contention; it does not explain why the Metal flush waits so long.

**Where to start:** not known whether this happens outside batch mode or only when the IGV window
is hidden or the display is asleep (the runs were launched from a terminal in the background).
Try to reproduce with the window frontmost, then with Metal disabled, over enough runs to be
meaningful. Java 21.0.10 Temurin, macOS 26.5, Apple silicon.

---

## 5. `IGV.getTrackPanel(String)` throws "Not implemented"; two session readers still call it

**Seen (code reading, not run):** `IGV.getTrackPanel(String name)` has its body commented out and
ends with `throw new RuntimeException("Not implemented")`. Callers:

- `UCSCSessionReader` (~line 154): `igv.getTrackPanel(IGV.DATA_PANEL_NAME)`
- `IndexAwareSessionReader` (~line 175): same call

Both have the older `getPanelFor` call commented out beside it. Loading a UCSC session or an
index-aware session should fail at that point.

**Where to start:** confirm with a UCSC session file, then replace the calls with `igv.addTrack(s)`
as the JSON and XML readers do, and delete `getTrackPanel(String)`.

---

## 6. Batch `snapshot trackpanels` region needs fixing

**Background:** the batch `snapshot` command takes an optional region argument. 2.x accepted
`trackpanels` (v2.19.9 `CommandExecutor` ~line 1154) and snapshotted the centre split pane, the
track area without the header.

**Reported by code review, not run:** on main the region is still accepted, in `CommandExecutor`
`snapshot` (~line 1170) and `uisnapshot` (~line 1215), but the target component is not a
`Paintable`, and `SnapshotUtilities.doComponentSnapshot` throws "is not an instance of Paintable"
for anything else. This predates the 2.x layout work: before it the target was
`MainPanel.getTrackPanelContainer()` (a `ScrollableTrackContainer`), now it is
`MainPanel.getTrackPanelView()` (that container, or the `JideSplitPane` with the 2.x layout).

**Reproduce:** batch `snapshot trackpanels out.png` after loading any track; confirm the error first.

**Where to start:** give the region a `Paintable` target. `MainPanel.paintOffscreen` already paints
the header and then the track area (`paintPanelsOffscreen` for the 2.x layout); the track-area half
could be exposed as its own `Paintable`. Also decide whether `uisnapshot` needs it, since that one
paints live components.

---

## 7. Smaller items

- **Duplicate track `order` values after repeated drag-and-drop.** `MainPanel.updateMovedTrackOrder`
  sets the moved track's order to the midpoint of its neighbours, or `prev + 1` when there is no
  room. Dropping three tracks in turn after the same track gave all three order 5. The on-screen
  order is right, but a saved session then has ties, and `findInsertPosition` breaks ties by
  insertion order on reload.
- **"Reorder Tracks..." dialog matches by name.** `MainPanel.reorderPanelsByName` builds a map from
  track panel name to pane, so two tracks with the same name collide and one is dropped from the
  reordered list. The dialog also does not update `track.order`, so the new order may not survive
  a session save.
- **Autosave file extension.** `session/autosave/SessionAutosaveManager` writes JSON content to
  `exit_session_autosave.xml`.
- **Dead code left by the panel redesign (#1825):** `IGV.getTrackPanelAttrs()` is still computed in
  `IGV.loadTracks` and its result unused; `Session.dividerFractions` and
  `XMLSessionReader.processPanelLayout` are never used; `XMLSessionReader` fields
  `panelElementPresent` and `panelCounter`, and methods `addUnallocatedTracks` and
  `removeAllTracksFromPanels`; the unused `TrackPanel` sort and `fitTracksToPanel` stubs;
  `TrackGroup` is never constructed; `ui/panel/PanelLayoutManager.java` is entirely commented out.
- **`CLAUDE.md` panel description is out of date.** It says "MainPanel contains a DataPanel ...
  composed of TrackPanel rows"; the actual hierarchy is MainPanel → JScrollPane →
  ScrollableTrackContainer → TrackPanelScrollPane (one per track) → TrackPanel → name, attribute
  and data panels.

## 8. Open items in the 2.x layout itself

These belong to the new feature rather than to existing code.

- Loading the same alignment file twice puts both copies in one panel, because panel sharing is
  keyed on the file path.
- An empty Data or Feature panel has zero height; a divider has to be dragged open before a track
  can be dropped into it.
- Batch `scrollToTop` only scrolls the Data panel.
- igv.js flattens `"type": "panel"` entries in the session `tracks` array (igv.js branch
  `flatten-session-panels`, `js/session/flattenPanels.js`; not yet merged). Not yet tried in a
  browser with a session saved by the desktop.
- Not yet exercised by hand: dragging tracks between panels, dragging split-pane dividers, the
  Reorder Panels dialog, and the look under the dark themes.
