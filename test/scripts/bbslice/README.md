# bigBed / bigWig slicing scripts

These scripts cut small slices out of large bigBed and bigWig files so unit tests can read a local file in
`test/data/bb` instead of a remote URL.  They were used to create the test files listed below.

The compressed data blocks are copied byte-for-byte from the original, along with the file header and autoSql, so
a slice keeps whatever property of the original the test depends on (an old writer version, an unusual layout,
a particular autoSql).  Whole blocks are copied, so a slice usually holds some features outside the requested
region.  The R-tree indexes are rebuilt, the total summary is recomputed, and extra (name search) indexes are
dropped.

Requirements: python3 (standard library only) and, for the remote scripts, `curl`.  The remote scripts fetch only
the byte ranges they need, so the source file can be any size.

| Script | Input | Chromosome tree | Zoom levels |
|---|---|---|---|
| `bbslice_local.py in.bb out.bb chrom` | local bigBed, one whole chromosome | kept as is | dropped |
| `bbslice_remote.py url out.bb chrom [start end]` | remote bigBed | reduced to the one chromosome, same id | dropped |
| `bbslice_zoom.py url out chrom start end` | remote bigBed or bigWig | kept as is, at its original position | kept, blocks overlapping the region |

Use `bbslice_zoom.py` when the test reads zoom data or depends on the chromosome tree or section order.  Use
`bbslice_remote.py` when the chromosome tree is large (it is the only one that reads multi-level trees).

## Commands used for the files in test/data/bb

```bash
EBI=https://ftp.ebi.ac.uk/pub/databases/ensembl/encode/integration_data_jan2011/byDataType/openchrom/jan2011/fdrPeaks
ENCODE=https://www.encodeproject.org/files
HUBS=https://hgdownload.soe.ucsc.edu/hubs
T2T=$HUBS/GCA/009/914/755/GCA_009914755.4/bbi

# noDefinedFieldCount.bb, bigNarrowPeak.bb -- download the file, then slice
curl -LO $EBI/wgEncodeDukeDnase8988T.fdr01peaks.hg19.bb
python3 bbslice_local.py wgEncodeDukeDnase8988T.fdr01peaks.hg19.bb noDefinedFieldCount.bb chr21
curl -L -o ENCFF154CVA.bigBed $ENCODE/ENCFF154CVA/@@download/ENCFF154CVA.bigBed
python3 bbslice_local.py ENCFF154CVA.bigBed bigNarrowPeak.bb chr21

python3 bbslice_remote.py $HUBS/GCF/000/186/305/GCF_000186305.1/bbi/GCF_000186305.1_Python_molurus_bivittatus-5.0.2.bigPsl.bb bigPsl.bb NW_006532014.1
python3 bbslice_remote.py $T2T/GCA_009914755.4_T2T-CHM13v2.0.catLiftOffGenesV1/catLiftOffGenesV1.bb bigGenePred.bb chr21 26490012 42182827
python3 bbslice_remote.py $T2T/GCA_009914755.4_T2T-CHM13v2.0.t2tRepeatMasker/chm13v2.0_rmsk.bb bigRmsk.bb chr9 145481787 145482000

python3 bbslice_zoom.py $ENCODE/ENCFF000ARZ/@@download/ENCFF000ARZ.bigWig ENCFF000ARZ.chr1.bw chr1 72464570 72464687
python3 bbslice_zoom.py https://hgdownload.soe.ucsc.edu/gbdb/hs1/ncbiRefSeq/ncbiRefSeqCurated.bb ncbiRefSeqCurated.hs1.bb chr21 26490012 27490012
python3 bbslice_zoom.py https://data.broadinstitute.org/igvdata/test/data/bb/chromTreeTest.bigwig chromTreeTest.bigwig II 100000 100100
```

Each script prints the number of blocks and features written.  `bbslice_remote.py` also prints the number of
features overlapping the requested region, which is useful for a test's expected count; note that some codecs
(bigRmsk) trim features after decoding, so IGV can return fewer.
