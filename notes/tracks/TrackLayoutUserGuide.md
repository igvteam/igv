# Track layout options

IGV 3 can arrange tracks in the main window in three ways. Choose one in
**View > Preferences > General**, in the **Layout** group at the bottom of the page. The change takes
effect when you click OK; no restart is needed.

| Option in Preferences | Short name here |
|---|---|
| Each track in its own panel, with a scrollbar if needed | Default |
| Display all tracks at full height in a single panel | Single panel |
| Group tracks in data, feature, and alignment panels (IGV 2.x layout) | 2.x layout |

## At a glance

| | Default | Single panel | 2.x layout |
|---|---|---|---|
| Scrollbars | One for the whole window, plus one per track whose content is taller than the track | One for the whole window | One per panel, none for the window |
| Track height | Set per track | Always the full content | Always the full content, except numeric and similar tracks |
| Everything fits in the window | No, tracks can scroll off screen | No | Yes, panels share the window height |
| Loading a track resizes others | Never | Never | Only when it creates a new panel |

## Default: each track in its own panel

Every track is a separate row with its own height. Rows are stacked in one list that scrolls as a
whole when it is taller than the window.

- **Height.** Each track has a height. A track whose content is taller than that, typically
  alignments, gets its own scrollbar. Alignment tracks start at 300 pixels.
- **Resize a track.** Drag the border below it, or right-click and choose *Set Track Height...*.
  Only that track changes; the tracks below move down or up.
- **Reorder tracks.** Drag a track by the handle at its left edge and drop it on another track, or
  use *View > Reorder Tracks...*.
- **Loading tracks.** New tracks are added without changing the existing ones, and the window
  scrolls to show them. With many tracks loaded, some will be off screen.

## Single panel: all tracks at full height

As Default, but every track is drawn at the full height of its content, so no track has its own
scrollbar. An alignment track with 200 rows of reads is 200 rows tall, and you use the window's
scrollbar to move through it.

- Track heights cannot be changed in this mode: *Set Track Height...* is not shown and track borders
  cannot be dragged.
- Reordering works as in Default.

This suits small data sets, and snapshots where everything should be visible.

## 2.x layout: tracks grouped in panels

This option reproduces the arrangement used by IGV 2.x. Tracks are grouped into panels, and the
panels divide the window between them. Nothing can be scrolled off screen: loading an alignment file
adds a panel and the existing panels give up some space.

### Which panel a track goes in

| Track | Panel |
|---|---|
| Alignments (BAM, CRAM, SAM), with their coverage and splice junction tracks | A panel of their own, one per file |
| VCF with genotypes (at least one sample) | A panel of its own |
| Segmented copy number, mutation and other multi-sample tracks (seg, mut, igv, gct), with the CNV summary | A panel of their own |
| Interaction tracks (interact, bedpe, hic) | A panel of their own |
| Annotation tracks (bed, gff, genes, ...) and the reference sequence | Feature panel, at the bottom |
| Everything else, including numeric tracks (wig, bigwig, tdf) and VCFs without genotypes | Data panel, at the top |

New panels are placed just above the Feature panel.

### Working with panels

- **Scrolling.** Each panel has its own scrollbar when its tracks do not fit. Inside a panel, tracks
  are drawn at full height, so a BAM's coverage and alignments scroll together. A new panel starts
  scrolled to the top.
- **Panel heights.** When a panel is created or removed, or gets its first track or loses its last,
  the window height is shared out again: each panel gets space in proportion to its content, up to
  300 pixels' worth, and empty panels get none. At other times your own divider positions are kept.
- **Resize a panel.** Drag the divider between two panels. One panel grows and its neighbour shrinks.
  Resizing the window scales all panels.
- **Track height.** *Set Track Height...* and dragging a track's border apply only to tracks whose
  content is their height: numeric tracks, alignment coverage, merged (overlaid) tracks, interaction
  tracks, the CNV summary, base-pair, GWAS, Gistic and EWig tracks. For other tracks the control is not offered.
- **Reorder tracks.** Drag a track by its handle and drop it on another track, in the same panel or
  a different one. Dropping on empty space in a panel moves the track to the end of that panel.
- **Reorder panels.** *View > Reorder Panels...* lists the panels by the tracks they contain. Drag
  entries in the list; each panel keeps its height.
- **Add a panel.** *View > Add New Panel* adds an empty panel just above the Feature panel, about
  100 pixels tall. Drag tracks into it. An empty panel is saved in a session and restored with it.
- **Removing tracks.** A panel other than Data and Feature is removed when its last track is removed
  or dragged out of it. A panel you added is kept while it is still unused. The Data and Feature
  panels always exist but take no space while empty.

### Things to know

- An empty Data or Feature panel has zero height. To drop a track into it, first drag the adjacent
  divider to open it.
- Loading the same alignment file twice puts both copies in the same panel.
- Batch snapshots enlarge each panel up to the `maxPanelHeight` setting, as in 2.x. Use
  `maxPanelHeight 0` to snapshot the panels at their on-screen size.

## Switching between layouts

Switching does not reload anything. Tracks keep their display mode, colors, data range and
selection.

- **To the 2.x layout.** Tracks are sorted into panels by the table above, keeping their relative
  order within each panel.
- **From the 2.x layout.** The panels are flattened into one list, from the top panel to the bottom.
  Panel heights are discarded, and tracks return to their own heights. The reference sequence ends
  up where the Feature panel was rather than at the top of the window; drag it if you want it
  elsewhere.
- **Between Default and Single panel.** Only track heights change.

## Sessions

- A session saved in the 2.x layout records the panels: their order, their heights, and which tracks
  are in each.
- Opening that session in the 2.x layout restores the panels, with heights scaled to the current
  window.
- Opening it in Default or Single panel ignores the panels and loads the tracks as one list, in
  the same top-to-bottom order.
- Opening a session saved in Default or Single panel while the 2.x layout is selected sorts the
  tracks into panels by type.
- igv.js has no panels. It opens a session saved in the 2.x layout as Default does: the panels are
  ignored and the tracks load as one list, in the same top-to-bottom order.
