# HGVS search: release notes for IGV 2.19.X

These notes describe changes to searching by HGVS notation (`NM_000546.6:c.215C>G`). They were found by checking
IGV against about 460,000 ClinVar names on GRCh38 and GRCh37.

## Searches that went to the wrong place, now fixed

- **Transcripts with bases missing from the genome** (for example SHANK3 `NM_001372044.2`, SLC37A4): positions
  downstream of the missing bases were off by the size of the gap. This is fixed for accessions and for gene symbols.
- **UTR positions** (`c.-N`, `c.*N`) are counted along the exons. Positions in a UTR that spans an intron were wrong.
- **Ranges** such as `c.96+1_97-1del` or `c.-5_10del` collapsed to a single base. Each end is now located separately.
- **`n.-N` on the minus strand** was off by one base.
- **Older transcript versions** (for example `NM_000546.5`): about 3,400 superseded RefSeq versions had the wrong
  coding start in the file IGV used, giving positions up to hundreds of bases off. The file has been rebuilt from
  current UCSC data. This correction needs no upgrade, see "Data files".
- **Gene symbols** (`BRAF:c.1799T>A`) now use the MANE Select transcript. For more than 20 genes with a second, MANE Plus
  Clinical transcript, IGV was using that one, so BRAF V600E went to the wrong position.

## Searches that now work

- **Several notations in one search**, separated by spaces. Previously the search was read as a single notation.
- **Names copied from ClinVar**, including the gene and protein parts: `NM_000546.6(TP53):c.215C>G (p.Pro72Arg)`.
- **Pasted en dashes** (`c.97–2`) are read as a minus sign.
- **Transcripts found by name on hg19** without loading an annotation track.

## New: IGV refuses a notation it can not place reliably

IGV now shows a message, and does not move, in three cases. In each the message says what was found.

- **The reference base does not match the genome.** For `NM_000546.6:c.215G>C` IGV reports the base the genome
  has at the position it computed. Known differences between a RefSeq transcript and the genome are allowed for.
  A mismatch usually means a typo, the wrong transcript version, or the wrong genome build.
- **An intronic position is not anchored at an exon boundary.** `c.95+1` is refused because c.95 is not the last
  base of an exon, and IGV suggests the nearby valid form: "Did you mean c.96+1?".
- **The position is uncertain or incomplete**, such as `c.96+?_97-?del`.

When the notation names only a gene, the message includes the transcript IGV used.

A correct notation can occasionally be refused, for an older transcript version that differs from the genome at
that base. In the ClinVar check this happened 8 times, against 121 wrong locations that were stopped.

## Deletions and duplications are left-aligned

Where a deletion or duplication lies in a repeat, the same change can be written at several positions. IGV now
goes to the leftmost one, as VCF files and ClinVar do, so the location lines up with the variant in a VCF track.
HGVS itself names the rightmost position on the transcript, so the highlighted bases can be a few bases from the
ones the name counts to. The resulting sequence is identical.

## Data files

These apply to every IGV version, including releases before this one, as they are read from igv.org:

- hg38 historical RefSeq transcripts, rebuilt from the current UCSC table (102,422 versions).
- hg38 MANE, updated from version 1.0 (2022) to the current release.
- hg19 RefSeq Select, now searchable by transcript name.

Genomes saved locally keep working, the file addresses have not changed. The correction for transcripts with
bases missing from the genome needs a genome file that lists the RefSeq differences file: a genome saved locally
before December 2026 should be removed and downloaded again.

## Known limits

- IGV and ClinVar name some intronic positions differently in transcripts with bases missing from the genome.
  IGV follows the transcript sequence, and agrees with ClinVar's own exonic names for the same transcripts.
- On hg19 a transcript version that is not in the current RefSeq annotation is reported as not found.
- A transcript version is required for an exact answer. With a gene symbol IGV chooses the transcript.
