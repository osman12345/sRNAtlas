# sRNAtlas Quick Start

## Try the demo

The demo has four samples of human MCF-7 cells, in normal oxygen and after 48 hours of hypoxia. You can compare your result with the publication ([Camps et al. 2014](https://doi.org/10.1186/1476-4598-13-28)).

1. **Home:** click *Load demo*. The first time, this downloads about 125 MB.
2. **Trimming:** in *Settings*, click *Run Trimming*. The adapter is already selected.
3. **Alignment:** keep the human reference. In *Run Alignment*, click *Start Alignment*.
4. **Counting:** click *Count small RNAs*.
5. **DE Analysis:** in *Run Analysis*, click *Run Differential Expression Analysis*. Then open *Demo vs paper*.

In a hurry? On the **DE Analysis** page, click *Load demo counts* and start at step 5.

## Analyze your own data

You need FASTQ files and the name of the library kit or its 3' adapter.

| Step | Page | What to do |
|---|---|---|
| 1 | Project | Enter a project name. Upload your files and click *Add Files to Project*, or import a study by its accession |
| 2 | Quality Control | Click *Run QC Analysis* |
| 3 | Trimming | Choose your library kit and click *Run Trimming* |
| 4 | Alignment | Choose the species and click *Start Alignment* |
| 5 | Post-Align QC | Click *Run Post-Alignment QC* |
| 6 | Counting | Click *Count small RNAs*. Remove low counts under *Filtering* |
| 7 | DE Analysis | Upload a sample table, choose the groups and run the analysis |
| 8 | Targets, GO/Pathway | Find target genes and their functions |
| 9 | Reports | Download the report, with the methods text |

**Save your work** under *Project > Save* before you close the browser tab.

## Sample table

The DE Analysis page needs to know which group each sample belongs to. Imported studies and the demo have this table already. For your own files, upload a CSV file:

```csv
sample,condition
ctrl_1,control
ctrl_2,control
treated_1,treated
treated_2,treated
```

The sample names are the file names without the extension, for example `ctrl_1` for `ctrl_1.fastq.gz`.

## What to expect

| Check | Good sign |
|---|---|
| Trimming | Most reads have the adapter, and most are kept |
| Read length after trimming | A peak at 21 to 23 nt |
| Alignment | More than half of the reads align |
| Strand | At least 90% of reads on the sense strand |

If a check looks wrong, see *Troubleshooting* in the [User Guide](https://github.com/osman12345/sRNAtlas/blob/main/docs/USER_GUIDE.md) or on the Help page.
