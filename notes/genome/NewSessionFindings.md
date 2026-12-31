# New Session findings

First written December 2026 while adding non-indexed FASTA support (PR #1944, issue #1692). Updated for PR #1986,
which stopped New Session from reloading the genome and so resolved items 1 and 2 of the original list. What is
still open is at the end.

Method names are the stable reference. "Reproduced" and "code reading" below say how each item is known.

## How New Session works now

File > New Session calls `IGV.newSessionInBackground`, which disables the menus and runs `IGV.newSession` on a
background thread. The batch commands `new`, `reset`, `clear` and `load ... merge=false` call `IGV.newSession`
directly. `newSession`:

1. clears the session with `resetSession(null)`, which removes all track panels;
2. if the genome has no gene track of its own, calls `GenomeManager.resetCurrentGenome`, which keeps the loaded
   `Genome` and returns it to its newly loaded state (below);
3. otherwise reloads the genome from its source with `GenomeManager.loadGenomeById(id, true)`, as before #1986;
4. goes to the genome's home chromosome.

**`resetCurrentGenome`** does not read the genome json, sequence, cytobands, aliases or hubs again. It:

- sets `loadingGenome` and disables the menus and the genome pulldown, as a genome load does, so a second load
  cannot be started while tracks are loading;
- calls `Genome.resetFeatureDB`, which clears the feature search database and reads the genome's hidden
  (search-only) tracks into it again;
- calls `setCurrentGenome` with the same genome, which restores the sequence track and loads the annotation
  tracks again from `Genome.getAnnotationResources`, resets the frames, clears the history and posts a
  `GenomeChangeEvent`. The annotation tracks add their features back to the search database as they load.

Annotation tracks are new objects each time, so a track the user removed or changed comes back in its default
state. The annotation files themselves are read again.

**Genomes that are still reloaded.** A `.genome` archive with a gene file, and a GenBank file, carry their
annotations inside the genome file. The loader builds a track from them and stores it on the genome
(`Genome.getGeneTrack`). There is no separate file to rebuild that track or its search entries from, so these
genomes take the full reload. They are local or small, and none are hosted at UCSC. The test is
`getGeneTrack() != null`, not the file extension: a `.genome` archive with no gene file takes the reset path.

---

## Resolved by PR #1986

### 1. New Session left no tracks if the genome ID could not be looked up

After loading a JSON session whose `reference` had an ID that IGV could not look up, New Session removed every
track, including the sequence track. `loadGenomeById` returned false after the session had been cleared.

The genome is no longer looked up by ID. Checked with the batch `new` command and a session with
`"reference": {"id": "myGenome", ...}`: the reference sequence track is present afterwards.

### 2. New Session reread a non-indexed FASTA

A FASTA with no index is held in memory, but New Session read it again, with its prompts. The genome is now kept.
The special case in `CommandExecutor.newSession` for a remote non-indexed FASTA, which existed to avoid the
reload, was removed.

Of the problems recorded when an earlier attempt was withdrawn:

- **Stale search results** -- handled by `Genome.resetFeatureDB`. Checked: after `new`, a name from a file loaded
  in the previous session is not found; names from a hidden track and from an annotation track are.
- **Second load not blocked** -- handled in `resetCurrentGenome`, as described above.
- **Stale sequence** -- accepted, see below.

---

## Behavior changes from PR #1986

- **Edits on disk are not picked up.** A user who edits a genome json or a local FASTA and chooses New Session
  does not see the edit. Switching to another genome and back, or restarting, reloads it.
- **A session's embedded `reference` is kept.** After loading a JSON session with a `reference`, New Session
  restores that genome and its annotation tracks, where it used to reload the local definition with the same ID.
- **No annotation prompt.** A genome json flagged to select its default annotations on first load does not prompt
  on New Session.

---

## Still open

- **File > New Session from the menu was not exercised** for PR #1986; only the batch command was run. The menus
  are re-enabled by the `GenomeChangeEvent` that `setCurrentGenome` posts, as on a genome load (code reading).
- **Loading a session for the genome already loaded** (`JSONSessionReader`, `XMLSessionReader`) calls
  `resetSession` and `restoreGenomeTracks` without clearing the feature search database. Names from files of the
  previous session remain searchable, and the annotation tracks add their features again; `FeatureDB.put` keeps
  up to 20 entries for a name without checking for a duplicate. Code reading only.
- **`.genome` and GenBank genomes, reload path, code reading only:**
  - `new` returns "OK" when `loadGenomeById` could not locate the genome, so a script cannot tell that it has no
    tracks.
  - Annotation tracks might be added twice after a failed reload. The `IOException` path in `newSession` calls
    `setCurrentGenome` and then `restoreGenomeTracks`, but `setCurrentGenome` already calls
    `restoreGenomeTracks`.
