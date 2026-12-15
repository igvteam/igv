# Loading a FASTA file as a genome

Draft text for the user guide. Describes the behavior added for issue #1692.

## Summary

A FASTA file can be loaded as a reference genome with or without an index (`.fai`) file.

- With an index, IGV reads only the part of the sequence in view. This is fast and uses little memory, whatever
  the size of the file.
- Without an index, IGV reads the entire file into memory. This is convenient for small references such as
  plasmids, amplicons, viral and bacterial genomes, but is not practical for large genomes.

IGV no longer creates an index file automatically next to every FASTA file that is loaded. An index is created
only when you ask for one.

## Loading a FASTA file

Use *Genomes > Load Genome from File...* or *Genomes > Load Genome from URL...* and select the FASTA file
(`.fa`, `.fasta`, or `.fna`).

The index is expected to have the same name as the FASTA file plus `.fai`, for example `myGenome.fa.fai` for
`myGenome.fa`. If it is found the index is used. If not, what happens depends on where the file is and how large
it is.

### Recommended: declare the index explicitly

If a FASTA file has an index, we recommend declaring it explicitly rather than relying on IGV to find it. When the
index is declared, failure to load it is reported as an error. When it is not, IGV falls back to reading the entire
FASTA file, which for a large remote file can mean a long download and a large amount of memory. This matters most
in batch scripts, where there is no prompt before the download.

The index can be declared in a genome JSON file, which is then loaded in place of the FASTA file:

```json
{
  "id": "myGenome",
  "name": "My genome",
  "fastaURL": "https://example.org/myGenome.fa",
  "indexURL": "https://example.org/myGenome.fa.fai"
}
```

For a gzipped FASTA file also declare the `.gzi` index, with the property `gziIndexURL`.

Alternatively, load the genome using the URL of the index, for example `https://example.org/myGenome.fa.fai`. The
FASTA file is expected to have the same URL without the `.fai`.

### Local file with no index

| File size | What IGV does |
|---|---|
| Up to 100 MB | Loads the file into memory. No prompt, and no index file is written. |
| Over 100 MB | Asks whether to create an index. |
| Over 1 GB | Asks whether to create an index, with a warning that loading without one will use a large amount of memory and IGV might become unresponsive. |

When asked whether to create an index:

- **Yes** creates the `.fai` file next to the FASTA file and loads the genome using it. The index is found and
  reused the next time the file is loaded.
- **No** loads the entire file into memory.

If the index cannot be created, IGV reports the reason and asks whether to load the file without an index.
Common reasons are:

- *Uneven line lengths.* The FASTA index format requires all sequence lines within a contig, except the last,
  to be the same length. A file that has been edited by hand often breaks this rule. Such a file can still be
  loaded without an index.
- *The folder is not writable.* The index is written next to the FASTA file. If you do not have permission to
  write there, load the file without an index or create the index elsewhere and copy it into place.

### Remote file (URL) with no index

A remote FASTA file is assumed to have an index, and IGV tries to load it. If the index cannot be loaded, because
it does not exist or for any other reason, IGV shows the reason and warns that the entire file will be
downloaded and read into memory, and asks whether to continue. The file size is shown when the server reports
it. For a file over 1 GB the message includes the same memory warning as for a local file. Answering **No**
cancels the load and leaves the current genome in place.

The reason is worth reading before answering. If it is an access or address problem, such as a mistyped URL or
a server that requires a login, downloading the whole file will fail too.

If you load the genome by giving the URL of the `.fai` file itself, the index is required. If it cannot be loaded
the load fails, and IGV does not offer to download the FASTA file.

For a large remote reference, put the `.fai` file next to the FASTA file on the server.

## Requirements for a FASTA file loaded without an index

When a file is read into memory IGV makes a few checks, and fails with a message if they are not met.

- The first line that is not blank, and not a comment, must be a sequence name line starting with `>`.
- Sequence lines may contain only letters, the gap characters `-` and `.`, and `*`. Digits, spaces or tabs
  within a line, commas and other punctuation are rejected. IGV does not check that the letters are valid for
  a particular type of sequence.
- Sequence names, the text after `>` up to the first space, must be unique.

Blank lines are ignored, as are comment lines starting with `;`. A byte order mark at the start of the file,
which some text editors add, is ignored. Unlike an indexed file, the lines of a sequence do not have to be the
same length.

## Memory use

A genome loaded without an index needs roughly one byte of memory per base, so about as much memory as the
size of the file, with more needed temporarily while the file is read. IGV's memory limit is set when it starts
(8 GB with the standard launchers) and does not grow with the memory installed on the computer.

If there is not enough memory, the load fails with the message *"Not enough memory to load ... without an
index."* Create an index for the file and load it again.

An index can be created in IGV by answering **Yes** to the prompt, or outside IGV with
`samtools faidx myGenome.fa` or `igvtools index myGenome.fa`.

## Sessions and genome JSON files

A genome loaded without an index is saved in a session with the property `"indexed": false`:

```json
"reference": {
  "id": "https://example.org/myGenome.fa",
  "name": "myGenome.fa",
  "fastaURL": "https://example.org/myGenome.fa",
  "indexed": false
}
```

The same property can be used in a genome JSON file to declare that a FASTA file has no index. If `indexed` is
absent the FASTA is assumed to be indexed, with the index at `indexURL` if given and otherwise at the FASTA
path plus `.fai`.

## Batch commands

Batch scripts and port commands never prompt. IGV looks for an index, and if none is found reads the entire file
into memory, whatever its size. No index file is written. This applies to local, remote, and gzipped files.

```
genome /path/to/myGenome.fa
genome https://example.org/myGenome.fa
```

For a large genome create the index beforehand, for example with `samtools faidx`, and declare it explicitly as
described above, so that a problem with the index is reported as an error and the entire file is not downloaded:

```
genome /path/to/myGenome.json
genome https://example.org/myGenome.fa.fai
```

## igvtools

igvtools does not prompt and its behavior is unchanged. A FASTA file given as the genome is assumed to be
indexed. If it has no index igvtools creates one, and fails with the reason if it cannot. The genome must be a
local file, a URL is not accepted.

## Gzipped FASTA files

A gzipped FASTA file (`.fa.gz`, `.fasta.gz`) can be loaded in two ways.

- *Indexed.* The file must be block-compressed with `bgzip` and have both a `.fai` and a `.gzi` index next to
  it. `samtools faidx myGenome.fa.gz` creates both. IGV then reads only the part of the sequence in view.
- *Not indexed.* If either index is missing the entire file is decompressed and read into memory. Any gzipped
  file can be loaded this way, whether or not it was compressed with `bgzip`.

IGV cannot create the indexes for a gzipped file, so it does not offer to. Because a gzipped file expands when
read, IGV estimates the memory needed as about four times the file size:

- A local gzipped file up to about 250 MB loads without a prompt.
- For a larger local file IGV warns that a large amount of memory will be needed and asks whether to continue.
- For a remote file whose indexes cannot be loaded IGV always asks before downloading, and adds the same
  warning for a file over about 250 MB.

The size shown in these messages is the compressed size.

igvtools cannot use a gzipped FASTA unless it has both indexes.

## Error messages

| Message | Meaning |
|---|---|
| Fasta file has uneven line lengths in contig *X* | The file cannot be indexed. Load it without an index, or reformat it with even line lengths. |
| Contig '*X*' found multiple times in file | Sequence names must be unique. |
| Not a fasta file, the first line that is not blank or a comment (';') does not start with '>' | The first line that is not blank, and not a comment starting with `;`, must be a sequence name line starting with `>`. |
| Unexpected character '*c*' in sequence *X* at line *N* | Sequence lines may contain only letters, the gap characters `-` and `.`, and `*`. Digits, spaces within a line, commas and other punctuation are rejected. Applies to a file loaded without an index. |
| No sequences found in *file* | The file is empty, or has only blank and comment lines. |
| Not enough memory to load *file* without an index | The file is too large to hold in memory. Create an index. |
| Could not load an index for *URL*, genome was not loaded | You answered **No** to the warning for a remote file whose index could not be loaded. |
| No index found for *file*, genome was not loaded | You answered **No** to the warning for a large local gzipped file with no index. |
| No .fai and .gzi index found for *file* | igvtools only. A gzipped FASTA needs both indexes. |
