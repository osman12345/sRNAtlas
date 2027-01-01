# Command line workflow

## Reference sets

Make the reference once per species. Human, mouse and zebrafish come with sRNAtlas as one fixed release, so this takes a few seconds and needs no internet:

```bash
srnatlas reference hsa --outdir references    # also: mmu (mouse), dre (zebrafish)
```

| File | Content | Source |
|---|---|---|
| `hairpin.fa`, `mature.fa` | miRNAs | miRBase 23.1 |
| `other_rna.fa` | rRNA, tRNA, snoRNA, snRNA, Y RNA and others | Ensembl 116, NCBI, RNAcentral 28 (GtRNAdb) |
| `pirna.fa` | piRNAs, only with `--pirna` | RNAcentral 28 (piRBase), downloaded |
| `reference.json` | Release, addresses, dates and checksums | |

- **Other species:** any miRBase code works, for example `srnatlas reference rno`.
  The set then holds miRNAs only and uses the current miRBase release.
- **Your own files:** `srnatlas reference my_name --hairpin h.fa --mature m.fa --other o.fa`.
  Name the other RNAs `type|name`, for example `tRNA|Ala-AGC-1`.
- **piRNAs:** `srnatlas reference hsa --pirna` adds them, also to a set you already have
  (human and mouse). For other species, give your own file: `--pirna pirnas.fa`. They are
  meant for ovary and testis.
- **Sets made with an earlier version:** update them on the *Databases* page of the app, or
  make them again in a new folder. Then align your samples again.
- An existing set is otherwise never changed. Keep one set for a whole project: names and
  sequences differ between miRBase releases.

## Genome

Only needed to look for new miRNAs:

```bash
srnatlas genome hsa --outdir genomes              # also: mmu, dre
srnatlas genome rno --fasta rat_genome.fa.gz      # your own genome, for any other animal
```

The genomes of human (GRCh38), mouse (GRCm39) and zebrafish (GRCz11) come from Ensembl 116.
This can take an hour or more. A download that was cut off goes on where it stopped.
Install [miRDeep2](INSTALLATION.md#mirdeep2) too.

## Demo

```bash
srnatlas demo references/hsa --outdir srnatlas_demo   # downloads about 125 MB
srnatlas run srnatlas_demo/config.yaml
```

Human MCF-7 cells in normal oxygen and after 48 hours of hypoxia, two samples
each: the first million reads of runs in
[GSE47602](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47602), published by
[Camps et al. 2014](https://doi.org/10.1186/1476-4598-13-28). miR-210-3p should be
about 4 times higher in hypoxia. In the app, *DE Analysis > Demo vs paper* compares
all published miRNAs.

## Configuration

```yaml
samples: samples.csv        # paths are relative to this file
outdir: results

reference:
  set: references/hsa       # made with `srnatlas reference`
  # pirna: true             # also look for piRNAs; the set must have them
# reference:                # or files: miRNAs, optionally with other RNAs
#   hairpin: hairpin.fa
#   mature: mature.fa
#   other: other_rna.fa
#   pirna: pirnas.fa        # optional; needs `other`
# reference:                # or a single FASTA, counted per sequence (not a genome)
#   fasta: sequences.fa

trimming:                   # optional; defaults shown
  adapter: TGGAATTCTCGGGTGCCAAGG
  min_length: 18
  max_length: 35            # 50 to keep tRNA halves
  quality: 20
  clip_5p: 0                # NEXTFLEX v3: 4
  clip_3p: 0                # NEXTFLEX v3: 4
  umi: null                 # after_adapter (QIAseq miRNA), start or before_adapter
  umi_length: 12

alignment:                  # optional
  mismatches: 1
  max_alignments: 50

filtering:                  # optional; applied before differential expression
  min_cpm: 1.0
  min_samples: 2

novel:                      # optional; look for new miRNAs. Needs miRDeep2
  genome: genomes/hsa       # made with `srnatlas genome`; hsa, mmu and dre also by the first run
  min_reads: 10             # of the mature sequence, in all samples together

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
| `counts/trna_fragments.csv` | Reads per tRNA fragment, with its tRNAs, type and position (with other RNAs) |
| `counts/trna_groups.csv` | The same per tRNA and type, for example `Gly-GCC 5'-half` |
| `counts/pirnas.csv` | Reads per annotated piRNA (with piRNAs) |
| `counts/pirna_check.csv` | Whether each sample shows signs of real piRNAs (with piRNAs) |
| `counts/rna_types.csv` | Reads per RNA type; each column adds up to all trimmed reads |
| `novel/candidates.csv` | Candidates for new miRNAs with the results of all checks (with `novel`) |
| `novel/candidate_counts.csv` | Their reads per sample |
| `novel/hairpins.txt` | The reads on every hairpin |
| `novel/genome_check.csv` | How many of the unexplained reads are in the genome |
| `novel/score_cutoffs.csv`, `summary.json` | Signal-to-noise ratio of every miRDeep2 score, and the cutoff used |
| `de/differential_expression.csv` | DESeq2 results, test against reference |
| `de/normalized_counts.csv` | DESeq2-normalised counts |
| `de/isomir_usage.csv` | Change in each isomiR's share of its miRNA |
| `de/arm_switching.csv` | Change in the 5p share of 5p + 3p reads |
| `alignment/*_qc.json`, `trimmed/*.json` | Quality metrics per sample |
| `provenance.json` | Settings and software versions |

## PCR duplicates

Without UMIs, identical reads are never removed: they are normal for miRNAs. With
`umi`, one read is kept of those with the same UMI and the same sequence, after
trimming and before alignment. Both must be identical. `trimmed/*.json` has the
duplicate rate and a warning when the UMIs are too short or look wrong.

## How reads are counted

- Reads are aligned to the forward strand only.
- A read with several equally good hits is shared between them, so each read
  counts once in total. Hits beyond `max_alignments` are not seen.
- With other RNAs in the reference, each read is matched in this order: exactly
  to a hairpin, exactly to another RNA, then the same with one mismatch. An exact
  tRNA fragment is therefore not reported as a miRNA with a mismatch.
- A read that fits a miRNA and another RNA equally well is counted as miRNA.
- miRNA reads are aligned to hairpins and assigned to the mature miRNA they
  overlap, allowing the start to differ by 2 nt and the end by 4 nt.
- Mature miRNAs with identical sequences cannot be told apart and are reported
  as one feature, for example `hsa-miR-X-5p/hsa-miR-Y-5p`.
- tRNA fragments are reads of 16 nt or more that match a mature tRNA exactly. The types
  follow MINTmap. See *tRNA fragments* in the [user guide](USER_GUIDE.md).
- piRNAs are matched last, exactly, with reads of 24 to 32 nt. Do not interpret them in
  samples where `pirna_check.csv` gives no sign of piRNAs.
- Differential expression in the workflow is for miRNAs. To compare tRNA fragments or
  piRNAs, open the job in the app and choose them under *RNAs to analyse*.

## Not included yet

Target prediction and enrichment.

## Jobs of the app

The *Batch* page uses this workflow. Every job is a folder in `jobs` with its own
`config.yaml`, so `srnatlas run jobs/<job>/config.yaml` repeats it on the command line.
The app starts a worker that runs the waiting jobs one after the other. You can also
start it yourself: `srnatlas worker jobs`.
