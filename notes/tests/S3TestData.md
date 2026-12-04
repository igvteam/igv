# Test data that references IGV S3 buckets

The IGV S3 buckets (`igv.broadinstitute.org`, `igv.org.genomes`, `igv.org.demo`, `igv.org.test`) are going away
eventually.  This lists the 22 files under `test/data` and `test/sessions` that reference them, as of 2026-12-04,
with the URLs each one uses and whether a unit test loads the file.

Found with:

```bash
grep -rlE 's3[a-z0-9.-]*amazonaws.com/igv|igv[a-z.-]*\.s3[a-z0-9.-]*amazonaws' test/data test/sessions
```

## Summary

- None of the 22 is loaded by an active unit test.  A 23rd, `test/data/genomes/json/hg38.json` (loaded by
  `JsonGenomeLoaderTest.loadGenome`), was replaced on 2026-12-04 with the copy from igv-data `genomes/json/hg38.json`,
  which has no S3 URLs.
- The 18 session files in `test/sessions` are not referenced by any unit test.  Presumably they are for manual
  testing, in which case they will break for whoever opens them rather than in the test run.
- Only one referenced file already has a local copy: `sacCer3_namedFeatures.bed`.
- Not in this list: `test/data/genomes/hg38.json` (used by `HGVSTest` and `GenomeTest`) has no S3 URLs; it points
  at hgdownload.soe.ucsc.edu and the igv-data repository.

## Test classes with S3 bucket URLs in the source

| Class | Use |
|---|---|
| `IGVReferenceSourceTest` | commented-out `testCompressedTiming` (hg38.fa, hg38.fa.gz).  The GenBank test now uses a local copy. |
| `HttpMappingsTest` | URLs appear to be inputs to the mapping logic, not fetched (not verified test by test) |
| `BBFeatureSourceTest.testBigInteract` | was `igv.org.demo/interactExample3.inter.bb` (already 404); now uses the local copy |

## Genome json files

### `test/data/genomes/json/hg18.unittest.json`

Only in a commented-out assertion in `GenomeDownloadUtilsTest`.

- https://s3.amazonaws.com/igv.broadinstitute.org/genomes/seq/hg18/hg18.fasta
- https://s3.amazonaws.com/igv.broadinstitute.org/genomes/seq/hg18/hg18.fasta.fai

### `test/data/genomes/json/hg38_array_order.json`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.broadinstitute.org/genomes/seq/hg38/hg38.fa
- https://s3.amazonaws.com/igv.broadinstitute.org/genomes/seq/hg38/hg38.fa.fai
- https://s3.amazonaws.com/igv.org.genomes/hg38/annotations/cytoBandIdeo.txt.gz
- https://s3.amazonaws.com/igv.org.genomes/hg38/hg38_alias.tab
- https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.sorted.txt.gz
- https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.sorted.txt.gz.tbi

### `test/data/genomes/json/hg38_compressed.json`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.broadinstitute.org/genomes/seq/hg38/hg38.fa.gz
- https://s3.amazonaws.com/igv.broadinstitute.org/genomes/seq/hg38/hg38.fa.gz.fai
- https://s3.amazonaws.com/igv.broadinstitute.org/genomes/seq/hg38/hg38.fa.gz.gzi
- https://s3.amazonaws.com/igv.org.genomes/hg38/annotations/cytoBandIdeo.txt.gz
- https://s3.amazonaws.com/igv.org.genomes/hg38/hg38_alias.tab
- https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.sorted.txt.gz
- https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.sorted.txt.gz.tbi

### `test/data/genomes/json/sacCer3.json`

Only in a commented-out assertion in `GenomeDownloadUtilsTest`.

- https://s3.amazonaws.com/igv.org.genomes/test/sacCer3_namedFeatures.bed  (local copy: `test/data/genomes/json/sacCer3_namedFeatures.bed`)
- https://s3.dualstack.us-east-1.amazonaws.com/igv.org.genomes/sacCer3/ensGene.txt.gz
- https://s3.dualstack.us-east-1.amazonaws.com/igv.org.genomes/sacCer3/sacCer3.fa
- https://s3.dualstack.us-east-1.amazonaws.com/igv.org.genomes/sacCer3/sacCer3.fa.fai

## Session files

### `test/sessions/all_tracks.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.broadinstitute.org/data/hg19/1kg/ALL.phase3_shapeit2_mvncall_integrated_v1b.20130502.genotypes.vcf.list

### `test/sessions/base_mods/HIFI_basemodifictions.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.txt.gz

### `test/sessions/base_mods/HiFI_empty_MM.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.txt.gz

### `test/sessions/base_mods/PAF26161_megladon_session.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.txt.gz
- https://s3.amazonaws.com/igv.org.test/data/mods/PAF26161.chr20.mod_mappings.bam
- https://s3.amazonaws.com/igv.org.test/data/mods/PAF26161.chr20.mod_mappings.bam_coverage
- https://s3.amazonaws.com/igv.org.test/data/mods/PAF26161.chr20.mod_mappings.bam_junctions

### `test/sessions/base_mods/primrose_session.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.test/data/mods/primrose_example/B73.v5.chr1_1mb.fasta

### `test/sessions/circview/Chia-Pet-GSM33553630.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.demo/GSM3553630_HF-3177_chiapet.cis.chiasig.sigf.itx.bedpe.gz
- https://s3.amazonaws.com/igv.org.demo/GSM3553630_HF-3177_chiapet.trans.chiasig.itx.ge2.bedpe.gz
- https://s3.amazonaws.com/igv.org.genomes/hg19/ncbiRefSeq.sorted.txt.gz

### `test/sessions/circview/jbrowse_test_3hop.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_550bp_pcrFREE_S1_L001_AND_L002_R1_001.101bp.bwamem.ill.mapped.sort.bam
- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_550bp_pcrFREE_S1_L001_AND_L002_R1_001.101bp.bwamem.ill.mapped.sort.bam.bai
- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_550bp_pcrFREE_S1_L001_AND_L002_R1_001.101bp.bwamem.ill.mapped.sort.bam_coverage
- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_550bp_pcrFREE_S1_L001_AND_L002_R1_001.101bp.bwamem.ill.mapped.sort.bam_junctions
- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_Illumina_delly.tra.pass.vcf
- https://s3.amazonaws.com/igv.org.demo/SKBR3/sniffles_tra.vcf

### `test/sessions/circview/jbrowse_test_colors.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_550bp_pcrFREE_S1_L001_AND_L002_R1_001.101bp.bwamem.ill.mapped.sort.bam
- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_550bp_pcrFREE_S1_L001_AND_L002_R1_001.101bp.bwamem.ill.mapped.sort.bam.bai
- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_550bp_pcrFREE_S1_L001_AND_L002_R1_001.101bp.bwamem.ill.mapped.sort.bam_coverage
- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_550bp_pcrFREE_S1_L001_AND_L002_R1_001.101bp.bwamem.ill.mapped.sort.bam_junctions
- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_Illumina_delly.tra.pass.vcf
- https://s3.amazonaws.com/igv.org.demo/SKBR3/sniffles_tra.vcf

### `test/sessions/circview/schatz_paired-end.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_550bp_pcrFREE_S1_L001_AND_L002_R1_001.101bp.bwamem.ill.mapped.sort.bam
- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_550bp_pcrFREE_S1_L001_AND_L002_R1_001.101bp.bwamem.ill.mapped.sort.bam.delly_noalt_filtered.vcf.gz
- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_550bp_pcrFREE_S1_L001_AND_L002_R1_001.101bp.bwamem.ill.mapped.sort.bam_coverage
- https://s3.amazonaws.com/igv.org.demo/SKBR3/SKBR3_550bp_pcrFREE_S1_L001_AND_L002_R1_001.101bp.bwamem.ill.mapped.sort.bam_junctions
- https://s3.amazonaws.com/igv.org.genomes/hg19/ncbiRefSeq.sorted.txt.gz

### `test/sessions/circview/schatz_skbr3_longreads.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.demo/SKBR3/reads_lr_skbr3.fa_ngmlr-0.2.3_mapped.bam.sniffles1kb_auto_l8_s5_noalt_filtered.vcf

### `test/sessions/gbm_subtypes.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.genomes/hg18/refGene.txt.gz

### `test/sessions/genome_tracks_moved.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.genomes/hg19/ncbiRefSeq.sorted.txt.gz

### `test/sessions/hg38_session.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.genomes/hg38/cpgIslandExt.bed.gz
- https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.sorted.txt.gz

### `test/sessions/lots_of_bams.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.broadinstitute.org/data/hg19/1kg/ALL.phase3_shapeit2_mvncall_integrated_v1b.20130502.genotypes.vcf.list

### `test/sessions/rnaSeq.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.genomes/hg19/ncbiRefSeq.sorted.txt.gz

### `test/sessions/show_default_attributes.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.genomes/hg19/ncbiRefSeq.sorted.txt.gz

### `test/sessions/special_tracks.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.genomes/hg19/ncbiRefSeq.sorted.txt.gz

### `test/sessions/zero_mq.xml`

Not referenced by any unit test.

- https://s3.amazonaws.com/igv.org.genomes/hg19/ncbiRefSeq.sorted.txt.gz

## References per bucket

| Bucket | URL references |
|---|---|
| `igv.org.genomes` | 25 |
| `igv.org.demo` | 19 |
| `igv.broadinstitute.org` | 9 |
| `igv.org.test` | 4 |
