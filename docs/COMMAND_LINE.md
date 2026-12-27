# Command line workflow

## Configuration

```yaml
samples: samples.csv        # paths are relative to this file
outdir: results

reference:                  # miRNA: hairpins and mature sequences of ONE species
  hairpin: ath_hairpin.fa
  mature: ath_mature.fa
# reference:                # or any other small RNA sequences (not a genome)
#   fasta: rnacentral.fa

trimming:                   # optional; defaults shown
  adapter: TGGAATTCTCGGGTGCCAAGG
  min_length: 18
  max_length: 35
  quality: 20
  clip_5p: 0                # NEXTFLEX v3: 4
  clip_3p: 0                # NEXTFLEX v3: 4

alignment:                  # optional
  mismatches: 1
  max_alignments: 50

filtering:                  # optional; applied before differential expression
  min_cpm: 1.0
  min_samples: 2

de:                         # optional; needs at least 2 samples per group
  condition: treatment
  reference: control
  test: drought
  design: "~batch + treatment"   # default: ~condition column
```

`samples.csv` has one row per sample. Extra columns can be used in `de`.

```
sample,fastq,treatment,batch
c1,reads/c1.fastq.gz,control,1
c2,reads/c2.fastq.gz,control,2
d1,reads/d1.fastq.gz,drought,1
d2,reads/d2.fastq.gz,drought,2
```

Check the plan with `srnatlas run config.yaml --dry-run`. Running the same
command again continues an interrupted run and repeats only what changed.

## Output

| File | Content |
|---|---|
| `counts/counts.csv` | Reads per feature and sample |
| `counts/isomirs.csv` | Reads per isomiR (miRNA references only) |
| `de/differential_expression.csv` | DESeq2 results, test against reference |
| `de/normalized_counts.csv` | DESeq2-normalised counts |
| `de/isomir_usage.csv` | Change in each isomiR's share of its miRNA |
| `de/arm_switching.csv` | Change in the 5p share of 5p + 3p reads |
| `alignment/*_qc.json`, `trimmed/*.json` | Quality metrics per sample |
| `provenance.json` | Settings and software versions |

## How reads are counted

- Reads are aligned to the forward strand only.
- A read with several equally good hits is shared between them, so each read
  counts once in total. Hits beyond `max_alignments` are not seen.
- miRNA reads are aligned to hairpins and assigned to the mature miRNA they
  overlap, allowing the start to differ by 2 nt and the end by 4 nt.
- Mature miRNAs with identical sequences cannot be told apart and are reported
  as one feature, for example `ath-miR156a-5p/ath-miR156b-5p`.

## Not included yet

UMI deduplication, contaminant filtering, genome alignment, novel miRNA
annotation, target prediction and enrichment.
