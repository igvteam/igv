# New Session findings

Found December 2026 while adding non-indexed FASTA support (PR #1944, issue #1692). None of this is fixed. PR #1944
leaves `IGV.newSession` and everything else under `org.igv.ui` and `org.igv.session` as it is on `main`. New Session is
well tested and working for normal use, so changes to it belong in their own PR.

Method names are the stable reference. "Reproduced" and "code reading" below say how each item is known.

## How New Session works now

File > New Session calls `IGV.newSessionInBackground`, which disables the menus and runs `IGV.newSession` on a
background thread. `newSession`:

1. clears the session with `resetSession(null)`, which removes all track panels;
2. reloads the current genome from its source with `GenomeManager.loadGenomeById(id, true)`;
3. on an `IOException`, goes back to the genome it already had;
4. if `loadGenomeById` returns false, only re-enables the menus.

The batch commands `new`, `reset`, `clear` and `load ... merge=false` also call `IGV.newSession`, except for the
case described in item 2.

---

## 1. New Session leaves no tracks if the genome ID cannot be looked up

**Seen (reproduced):** after loading a JSON session whose `reference` has an ID that IGV cannot look up, New Session
removes every track, including the sequence track, and does not put the sequence track back.

Reproduced with the batch `new` command and an indexed FASTA, so it has nothing to do with non-indexed files. The
menu item runs the same `newSession` method but was not tried. It should show "Could not locate genome with ID: ..."
first; batch mode suppresses that message, and `new` returns "OK".

**Reproduce:** create `x.fa`, `x.fa.fai`, `t.bed`, and this session, with absolute paths:

```json
{
  "reference": {
    "id": "myGenome",
    "name": "My genome",
    "fastaURL": "/path/to/x.fa",
    "indexURL": "/path/to/x.fa.fai"
  },
  "tracks": [{"url": "/path/to/t.bed", "name": "t.bed", "format": "bed"}]
}
```

```
load /path/to/session.json
new
saveSession /path/to/after.json
```

| `reference.id` | Tracks after `new` |
|---|---|
| `/path/to/x.fa` | Reference sequence |
| `myGenome` | none |

**Cause (code reading):** `JSONSessionReader` builds the genome directly with `new Genome(genomeConfig)` and does not
add it to the genome list. `loadGenomeById` accepts only a path, a URL, or an ID in the genome list. For anything else
it returns false, after the session has already been cleared, and `newSession` does not restore the genome's tracks.

**Who is affected:**
- Sessions written by hand or by another program, with a short ID.
- Probably a saved session moved to another computer along with its FASTA. IGV saves the full path of a local FASTA as
  the ID, and that path will not exist there. Not tried.
- Probably a session from someone else whose genome is not in your genome list. Not tried.
- Not affected: a FASTA session opened where it was saved, since its ID is a path or URL that can be found.

**Where to start:** when `loadGenomeById` returns false, put back the genome IGV already had, as the `IOException`
path does. Check the second point of item 3 before copying that path.

---

## 2. New Session rereads a non-indexed FASTA

**Seen:** a FASTA with no index is held entirely in memory, but New Session reads it again. The prompts appear again
too: "Create an index?" for a local file over 100 MB, and the download question for a remote file. Answering No to the
download keeps the genome already in memory. Repeated downloads were confirmed with the batch `new` command; the
prompts on New Session are from code reading.

This is the intended behavior for PR #1944, because New Session was not to be changed. It is listed here in case it
proves annoying in use.

**Batch commands:** `CommandExecutor.newSession` keeps a remote non-indexed FASTA in memory, so a script does not
download it at every `new`. It does not do so for a genome JSON that also declares `tracks`; that still downloads
again, because clearing the feature search would drop the entries of the genome's hidden tracks.

**If this is changed for the window:** an attempt to keep the genome in memory for every non-indexed FASTA was made
and withdrawn. Problems to avoid:
- **Stale sequence.** A user who edits a small local FASTA and chooses New Session expects to see the edit.
- **Stale search results.** Features from loaded files are added to the genome's `FeatureDB`. If the same `Genome` is
  kept, a search still finds features from the previous session, unless the `FeatureDB` is cleared.
- **Second load not blocked.** `GenomeManager.loadGenome` sets `loadingGenome` and disables the genome pulldown.
  Calling `setCurrentGenome` directly skips both, so another load can be started while annotation tracks are loading.

---

## 3. Smaller items, code reading only

- **`new` returns "OK" when the genome was not found** (item 1), so a script cannot tell that it has no tracks.
- **Annotation tracks might be added twice after a failed reload.** The `IOException` path in `newSession` calls
  `setCurrentGenome` and then `restoreGenomeTracks`, but `setCurrentGenome` already calls `restoreGenomeTracks`. Check
  with a genome that has annotation tracks and whose definition file has been made unavailable.
