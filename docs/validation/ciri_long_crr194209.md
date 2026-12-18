# CIRI-long on a bounded CRR194209 bulk sample

## What this tests

This is a software interoperability check on the first 10,000 reads in archive
order against mouse chromosome 12 only. It exercises compressed FASTQ input,
call, collapse, and conversion to separate BSJ, isoform, expression, usage and
read tables. The restricted reference omits competing alignments and can
change mapping and support. Do not estimate sensitivity, expression prevalence,
genome-wide circRNA yield or single-cell performance from this run.

The [published protocol](https://doi.org/10.1038/s41596-023-00815-w) identifies
CRR194209 as the mouse brain rolling-circle RT example. The
[GSA project](https://ngdc.cncb.ac.cn/gsa/browse/CRA003317) lists
`Long_SMARTer_H-_Atail_rep2`, run `CRR194209`. This is a bulk library.
The experiment here uses untrimmed reads with a restricted GTF and no
circAtlas annotation. Reproducing the paper's complete processing and
biological results requires a different analysis.

## Inputs and integrity

The following compressed sizes and MD5 checksums were checked on 2026-12-18
against the [run directory](https://download.cncb.ac.cn/gsa/CRA003317/CRR194209/),
[GSA checksums](https://download.cncb.ac.cn/gsa/CRA003317/md5sum.txt) and
[GENCODE M25 checksums](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/MD5SUMS).

| Input | Bytes | Archive MD5 |
| --- | ---: | --- |
| CRR194209.fq.gz | 1,293,153,736 | `0d84d3835567962e364b08ee8abfb139` |
| gencode.vM25.annotation.gtf.gz | 28,542,432 | `0c38fc4ccbc731a2708fc91e7f1c2efd` |
| GRCm38.p6.genome.fa.gz | 780,639,335 | `b14cf66c063f91d5c6b7b79df3bfc247` |

For this check, we independently compared the demo FASTA sequence with
`chr12` extracted from the [GENCODE M25 assembly](https://www.gencodegenes.org/mouse/release_M25.html).
All 120,129,022 bases matched exactly after removing headers and line endings.
The case-sensitive sequence SHA-256 is
`4b50625c890b06a341299c70215bf1804ffc6dbcd25fde8824196adcf8731b23`.
This establishes compatibility for that chromosome only. The helper pins
the demo FASTA file hash, so repeating the check requires no whole-genome
download. It selects all comments and exactly the `chr12` feature rows from
M25, preserving their order.

## Reproduction

Use a fresh workspace with circyto installed, CIRI-long 1.1.0 and classic BWA
on PATH. Run from the checkout. Complete the [official demo](ciri_long_official_demo.md)
first. Before downloading any study reads, recheck the run listing and MD5
links above. If either has changed, stop and investigate the new release.
Retrieve [the FASTQ](https://download.cncb.ac.cn/gsa/CRA003317/CRR194209/CRR194209.fq.gz)
and [the GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz)
into `work/data/` under their providers' terms. Neither file is part of
circyto or its default tests.

```bash
python scripts/run_ciri_long_official_demo.py --outdir work/demo --threads 4 --execute
# After the demo passes and both local inputs are available
python scripts/prepare_ciri_long_crr194209.py \
  --demo work/demo --reads work/data/CRR194209.fq.gz \
  --gtf work/data/gencode.vM25.annotation.gtf.gz --outdir work/pilot
ref=work/demo/extracted/test_data/mm10_chr12.fa
circyto ciri-long validate-manifest --strict --manifest work/pilot/manifest.tsv
circyto ciri-long call --manifest work/pilot/manifest.tsv \
  --reference "$ref" --gtf work/pilot/chr12.gtf --outdir work/pilot --threads 4 --execute
circyto ciri-long collapse --call-manifest work/pilot/ciri_long/call/call_manifest.tsv \
  --reference "$ref" --gtf work/pilot/chr12.gtf --outdir work/pilot --threads 4 --execute
circyto ciri-long import --collapse-dir work/pilot/ciri_long/collapse --outdir work/pilot
```

The preparation helper is offline. It verifies both compressed inputs before
writing a new directory and records their SHA-256 values and the selection rule
in the manifest. It never labels the subset as a single cell.

## Verification on 2026-12-18

The full compressed FASTQ passed the archive MD5 and gzip checks. An independent
scan matched the [GSA run statistics](https://download.cncb.ac.cn/gsa/CRA003317/CRR194209/CRR194209_sta.xml)
with 898,158 reads and 1,184,865,607 bases. The scan detected no duplicate
read IDs. Two extractions of the first 10,000 records yielded identical
FASTQ bytes, with 12,120,983 bases and 64,236 feature rows in the separate
chromosome 12 annotation.

| Material | SHA-256 |
| --- | --- |
| Original compressed FASTQ | `efb978c8825d680ff6a205e73f374096de609f0cf9521dd3334c6487ffd39ed3` |
| First 10,000 records, uncompressed | `8145ce7dc9f61bf6e48c5bde01979bbec7c1f2c4cfa80518b30836133976f6f2` |
| Chromosome 12 GTF | `117a540e468ed6e969a49b4abab7c48d3f289df5e545457f7d4c87f144d0b2cc` |

### Demo variability

CIRI-long 1.1.0 with mappy 2.31 and four threads produced 149 BSJs and
149 isoforms on both demo runs. One run yielded 1,133 read assignments
and the other 1,132. The detector changed one candidate record upstream
of import. Support for `chr12:59170258-59170318` differed by one read.
The remaining 148 expression values and all isoform usage values agreed.
The two-thread comparison also yielded 1,132 assignments. This does not
establish the cause of the variation. Compare each import to its own
detector files, using feature and read identities rather than file order.

### Bulk subset result

With CIRI-long 1.1.0, mappy 2.31, BWA 0.7.19-r1273 and four threads, the
10,000-record input yielded 787 cyclic consensus reads, 53 candidate
records and 12 low-confidence records. Collapse produced four BSJs, four
isoforms and 19 read assignments. These are observations from one run
with a restricted reference, not expected counts for the full library.

All four original BSJ lines, their coordinate conversions, the four
isoform structures and lengths, the four expression and four usage
values and all 19 original read rows reconciled with the normalized
tables. For each junction, the reported support equaled both the
expression count and the number of assigned reads. Independent installs
from wheel and source each reproduced all five normalized TSVs byte for
byte from the same detector outputs.
