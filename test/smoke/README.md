# IGV smoke test

Runs the real application, not headless, against the test sessions and data. Intended to be run by hand before a
release. It is not part of the unit tests or CI: it needs a display, depends on remote servers, and takes up to an hour.

    python3 test/smoke/smoke.py                                # everything
    python3 test/smoke/smoke.py --baseline v3.0.0-beta.9       # also compare with another version
    python3 test/smoke/smoke.py --only scenarios --filter wig  # one scenario

Requires Python 3, a Java 21 JDK, and for many of the tests a checkout of `igv-data` next to `igv`. Each run of IGV is a
separate process with its own igv directory and preferences, `~/igv` is not used. Results are in `build/smoke`, start
with `report.html`.

## Checks

* **sessions**: every session in `test/sessions`, `test/data`, and `igv-data/data/test` is loaded, saved, and loaded from
  the saved copy. Fails if tracks are lost, or their order changes. Sessions which refer to missing local files, or need
  a Google sign in, are skipped and listed in the report.
* **scenarios**: the batch scripts in `scenarios`. Fails if a command returns an error or a snapshot is not written.
* **probe**: loads each session, then for every track gets the popup text over a grid of positions, builds the popup
  menu, and paints each display mode. Fails on any exception. No menu item is invoked.

A difference between images is not a failure. Look through the report, which has the largest differences first.
Errors in the IGV log are also listed there, many are due to remote servers. A run that times out is tried once
more, and its threads are saved to a `_threads.txt` file.

## Adding a scenario

Add a batch script to `scenarios`. `${IGV}`, `${DATA}` and `${OUT}` are replaced with the igv directory, the igv-data test
directory, and a directory for files the script writes. These comments have a meaning:

    # layouts: both       also run with the 2.x panel layout
    # copy: <file>        copy a file to ${OUT} first, for example a fasta file without its index
    # expect-errors       commands are expected to return errors

Do not load a missing file or url in a scenario. IGV shows a dialog, even in batch mode, and the run will time out.

## Not covered

Dialogs, the action of menu items, dragging, track hub selection, the contact map and circular views, and other platforms.
