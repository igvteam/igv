Test data for HGVS search (HGVSClinvarTest).  All files are for hg38, and are the same as test/data/hgvs in igv.js.

The files are extracts of the files IGV reads for HGVS, limited to 30 genes so the test runs without a network.
The genes are chosen to include both strands, non-coding transcripts,
and transcripts with bases missing from the genome (SHANK3, RYBP, WWC3, MROH8, SLC37A4, TMEM44-AS1):

  TP53 MTOR PLOD1 ZMPSTE24 PPT1 SHANK3 RYBP BRCA2 KRAS BRCA1 STK11 MYBPC3 WWC3 MROH8 MEG3 TMEM44-AS1 TERC TSC2
  MSH6 ALB CHKB-CPT1B SMARCB1 H19 PHF6 BRAF ATP1B2 PTEN SLC37A4 CFTR CDKN2A

Files, with the source of each (downloaded 2026-12-28):

  mane.bb, mane.ix, mane.ixx
      MANE transcripts of the genes, and the trix index of their names.
      https://hgdownload.soe.ucsc.edu/gbdb/hg38/mane/mane.1.0.bb  (.ix, .ixx)

  refSeqHistorical.bb
      Superseded RefSeq transcript versions of the genes.
      https://igv.org/genomes/data/hg38/refSeqHistorical.bb

  ncbiRefSeqGenomicDiff.bb
      Differences between the RefSeq transcripts of the genes and the genome.
      https://hgdownload.soe.ucsc.edu/gbdb/hg38/ncbiRefSeq/ncbiRefSeqGenomicDiff.bb

  ncbiRefSeq.txt
      RefSeq transcripts of the genes (refgene format), including the copies on alt and fix sequences.
      https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeq.txt.gz

  hg38.fa
      Genome sequence for the exons of the MANE transcripts, and around the positions in clinvar.tsv and in the
      igv.js tests.  Each record is a region, ">chr:start-end @len=<chromosome length>".  IGV does not read this
      form of fasta file, the test has its own reader, which returns "N" outside the regions.
      https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit

  hg38_alias.tab
      Chromosome aliases, chr1-22, X and Y only.
      https://igv.org/genomes/data/hg38/hg38_alias.tab

  hg38.json
      Genome configuration naming the files above.

  clinvar.tsv
      HGVS names with the location they must be found at, see below.
      https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz

The bigBed files were made by converting the source to text (bigBedToBed), keeping the rows of the genes, and
converting back (bedToBigBed) with the autoSql of the source and, as in the source, an index on "name".


clinvar.tsv
-----------

Names from the ClinVar variant_summary file (GRCh38 rows) with the location ClinVar gives them.  The table does not
depend on IGV, it can be used to test any implementation of HGVS search.

Columns:

  hgvs      the name, without the gene symbol and protein change
  chr       chromosome
  start     first base of the location, 1-based
  end       last base of the location, 1-based
  gene      gene symbol
  strand    strand of the transcript
  category  region of the transcript and kind of change
  clinvar   ClinVar VariationID

The location is ClinVar's Start and Stop, except for a deletion or duplication.  Those can often be placed at more
than one position with the same result.  HGVS names the position furthest along the transcript, the location here
is the leftmost one on the genome, as in a VCF file: the deleted or duplicated bases following ClinVar's PositionVCF.

For an insertion the location is the two bases the sequence is inserted between.

Rows were chosen from the names that igv.js, which shares IGV's HGVS code, locates where ClinVar does, one for each gene, region and kind of
change, and three for the genes with bases missing from the genome.  Regions are "coding", "5'UTR", "3'UTR", each
optionally "intron" (a position with an offset, c.96+1), and for a range whose ends are in different regions both
are given.  Names longer than 60 characters and names in repeat notation (c.938AGG[2]) are left out.
