# sRNAtlas User Guide

This guide is also shown in the app, on the **Help** page. To install sRNAtlas, see
[INSTALLATION.md](https://github.com/osman12345/sRNAtlas/blob/main/docs/INSTALLATION.md).

## Pages

The pages are in the order of a normal analysis. Each page finds the results of the one before it.

### Project

- **Data Upload:** add your own FASTQ files (`.fastq`, `.fq`, `.gz`), up to 2 GB per file, or import a published study.
- **Import from Public Repository:** enter an accession from GEO (`GSE`, `GSM`), SRA, ENA, DDBJ (`PRJNA`, `SRP`, `SRX`, `SRR`) or ArrayExpress (`E-MTAB`). Choose the samples, and all reads or only the first 1 or 5 million.
- **Conditions** are detected from the study metadata, or else from the sample names. Check them in the table before you import, and correct them if needed.
- **Save and Load:** a project file (`.srna`) keeps the counts, results, sample table and recorded settings. It does not hold the FASTQ and BAM files.
- **Export:** a ZIP file with the result tables, the sample table, the methods text and the project file.

Save your project before you close the browser tab. Results that are not saved are lost.

### Quality Control

Shows read length, base quality, GC content and adapter content of the raw reads. Quality is measured on the first 100,000 reads of each file, and contamination on the first 50,000. The page asks for a project name first.

The scorecard marks each sample:

| Metric | Warning | Critical |
|---|---|---|
| Mean quality | below 25 | below 20 |
| Adapter content | above 30% | above 60% |
| Aligned reads | below 50% | below 20% |

- Adapters in raw small RNA reads are normal, because the RNA is shorter than the read. Trimming removes them.
- After trimming, a good miRNA library has a peak at 21 to 23 nt.
- With several samples, the page also looks for outliers.

### Trimming

Removes adapters with Cutadapt and keeps reads of a chosen length.

1. Choose the sequencing platform and the library kit. If your kit is not listed, choose *Custom* and enter the 3' adapter.
2. Check the lengths and the quality cutoff.
3. If your kit has UMIs, you can switch on *Use UMIs to remove PCR duplicates*. See *UMIs* below.
4. Click **Run Trimming**. The *Results* tab shows how many reads had the adapter and how many were kept.

Trimmed files are temporary. Download them from the *Results* tab if you want to keep them.

#### UMIs

Unique molecular identifiers are random bases that some kits add to every RNA molecule before PCR. Reads with the same UMI and the same sequence are copies of one molecule, and only one is kept. The option is off by default, and also available on the *Batch* page.

- **QIAseq miRNA:** choose the kit. The UMI of 12 nt after the 3' adapter is then filled in. The reads must include the whole UMI, so they need at least 53 nt for a 22 nt miRNA.
- **Other kits:** choose the position and length from the manual of the kit.
- **Short UMIs:** with 8 nt or fewer, there are not enough different UMIs for frequent miRNAs, which are then counted too low. The app warns you when this happens.
- **No UMIs:** do not remove duplicates. Identical reads are normal for miRNAs.

UMIs must be identical to count as the same. Sequencing errors in UMIs therefore add a few extra molecules. This affects all miRNAs about equally, so it has little effect on comparisons between samples.

### Databases

Shows the references that reads are aligned to.

The **sRNAtlas reference** comes with the app. Human, mouse and zebrafish are ready to use without a download: choose the species on the *Alignment* or *Batch* page. All users of the same release have the same sequences, and the report names the release and its sources.

| RNA | Resource |
|---|---|
| miRNA | miRBase 23.1 |
| tRNA | GtRNAdb, through RNAcentral 28 |
| rRNA | NCBI and Ensembl 116 |
| snoRNA, snRNA, Y RNA and others | Ensembl 116 |
| piRNA (optional) | piRBase, through RNAcentral 28 |

The table on the page shows **numbers of sequences, not of genes**. Identical sequences are counted once, except for miRNAs, which miRBase lists by name. Some numbers are large because the databases include copies and pseudogenes:

- **Y RNA and 7SL RNA in human:** hundreds of sequences, nearly all from pseudogenes. Only four Y RNA genes are known to be functional.
- **snRNA in human:** mostly pseudogenes of U6 and other snRNAs.
- **tRNA in zebrafish:** the genome has [thousands of predicted tRNA genes](https://academic.oup.com/nar/article/52/17/10575/7710920). It is not clear whether all are used.
- **rRNA in zebrafish:** nearly all are variants of 5S rRNA, which has [thousands of gene copies](https://pmc.ncbi.nlm.nih.gov/articles/PMC5340908).

The copies stay in the reference because they help to recognise fragments of these RNAs. They do not take reads from miRNAs: a read that matches a miRNA hairpin exactly is always given to the miRNA. In two human demo samples, every miRNA count was the same with and without the copies. Do not use the numbers to compare species, because these are not annotated equally well.

- **piRNAs** (human and mouse): click **Add piRNAs**. Add them only if you study ovary or testis.
- **Genome:** only needed to look for new miRNAs. All other analyses work without it. Click **Get genome** on the card of your species. The genome is downloaded from Ensembl (410 to 882 MB) and indexed in the background, which can take an hour. You can leave the page or close the browser. If you click **Stop**, the download so far is kept. See *New miRNAs*.
- **Updates:** if *Update available* is shown, your copy is from an earlier version of sRNAtlas. Click **Update**, then align your samples again.
- **Your own references:** under *Add a reference*, upload hairpins and mature miRNAs, for example from MirGeneDB. Add other RNAs and piRNAs if you have them.
- **Another species of miRBase:** under *Add a reference*, enter its code, for example `rno` for rat. This reference holds miRNAs only, so fragments of tRNA or rRNA may be counted as miRNAs.

Use the same reference for a whole project, because miRNA names and sequences differ between miRBase releases.

### Alignment

Aligns reads with Bowtie 1. Choose the species in *Setup*, then click **Start Alignment** in *Run Alignment*.

Each read is given to the first of these that it matches:

1. a miRNA hairpin, without mismatches
2. another RNA, without mismatches
3. a miRNA hairpin, with mismatches
4. another RNA, with mismatches
5. a piRNA, without mismatches, if you switched on *Also look for piRNAs*

This keeps tRNA and rRNA fragments from being reported as miRNAs. The app reuses finished samples when the reads, reference and settings are the same.

### Post-Align QC

Shows mapping rate, strand, read length, first nucleotide and RNA types of the aligned reads. Reads should come from the sense strand: 90% or more passes. Bowtie 1 gives every aligned read the same mapping quality (255), so this value says nothing about the alignment.

### Counting

- **After alignment in the app:** click **Count small RNAs**. Reads are counted per mature miRNA, isomiRs included. The page also shows the reads of each RNA type, tRNA fragments and piRNAs.
- **RNAs to analyse:** miRNAs are used on the next pages. Choose tRNA fragments or piRNAs here to compare these between groups instead. This removes the DE results you have, so download them first. Targets and GO/Pathway are for miRNAs only.
- **BAM files from elsewhere:** choose how to count reads with several alignments, then click **Generate Count Matrix**.
- **Your own counts:** upload a table instead.
- **Filtering:** removes miRNAs with low counts. Nothing is removed until you click **Apply Filter**.

#### tRNA fragments

Cells cut tRNAs into fragments, which can be more frequent than miRNAs. They are counted when the reference has other RNAs. The rules follow [MINTmap](https://doi.org/10.1038/srep41184): a read must match a mature tRNA without mismatches, with CCA at its 3' end.

| Type | Part of the tRNA |
|---|---|
| 5'-half | from the 5' end to the anticodon loop |
| 3'-half | from the anticodon loop to the 3' end |
| 5'-tRF | starts at the 5' end, with another end |
| 3'-tRF | ends at the 3' end, with another start |
| i-tRF | reaches neither end |

- **Names:** many tRNAs have the same sequence, so a fragment gets the name of every tRNA that contains it, for example `Ala-AGC/Ala-CGC`.
- **Also in:** other RNA types of the reference set with the same sequence. Other places in the genome are not checked.
- **Trimming:** the default maximum of 35 nt removes most 3' halves and some 5' halves. To see them, set it to 50 nt. Your reads must be longer than that.
- **Not counted:** reads with mismatches or deletions. Chemical changes of the tRNA often cause these, and can also stop the sequencing of a fragment completely. Counts of different fragments are therefore hard to compare, while the same fragment can be compared between samples.

#### piRNAs

piRNAs are 24 to 32 nt long and are found in ovary and testis. In other tissues and in plasma, reads that match an annotated piRNA are nearly always [fragments of other RNAs](https://doi.org/10.1038/s42003-017-0001-7). The option *Also look for piRNAs* is therefore off by default.

1. On the *Databases* page, click *Add piRNAs* for your species.
2. On the *Alignment* or *Batch* page, switch on **Also look for piRNAs**.
3. After counting, look at the result for each sample:

| Result | Meaning |
|---|---|
| piRNAs present | At least 50% of the unexplained sequences of 26 to 31 nt start with U, as real piRNAs do |
| no sign of piRNAs | Fewer start with U. Do not interpret the piRNA counts |
| too few reads to tell | Fewer than 300 different sequences |

The limits of this check were set for sRNAtlas and tested on a few samples only. Annotated piRNAs that share 18 nt or more with a miRNA hairpin or another RNA are left out. Many real piRNAs are in no database, so the counts show only a part of them.

### DE Analysis

Compares groups of samples with pyDESeq2.

1. In *Setup*, check the counts and the sample table. Upload a table if you have none.
2. In *Run Analysis*, choose the factor to compare, for example `condition`, and the reference group.
3. If samples were processed in batches, choose the batch column under *Adjust for*.
4. Click **Run Differential Expression Analysis**.

Every group needs at least two samples, and three or more is better. The page has volcano and MA plots, PCA, sample correlation and a heatmap. For the demo, *Demo vs paper* compares your result with the publication.

### Unaligned Reads

Lists frequent sequences among the reads that did not align, ranked by read count. Use it to see what is missing in the reference. A frequent sequence is not evidence of a new miRNA, because the page checks neither the genome nor the hairpin of a precursor. Use *New miRNAs* for that.

### New miRNAs

Shows candidates for miRNAs that are not in miRBase. The search is optional. It takes long, so it runs as a batch job:

1. Install [miRDeep2](https://github.com/osman12345/sRNAtlas/blob/main/docs/INSTALLATION.md#mirdeep2).
2. On the *Batch* page, switch on **Also look for new miRNAs** and start the job. If you don't have the genome yet, the first job also downloads it and makes its index, which can take an hour. You can do this before with **Get genome** on the *Databases* page. The search itself takes about 15 minutes for 3 million reads.
3. When the job has finished, click **Open results** and go to *New miRNAs*.

[miRDeep2](https://doi.org/10.1093/nar/gkr688) finds hairpins in the genome that carry reads. Reads of tRNAs, rRNAs and other known RNAs are left out before. miRDeep2 reports many hairpins that are not miRNAs, so its authors [recommend further checks](https://doi.org/10.1261/rna.079098.122). A candidate passes only if it meets all of them:

| Check | Limit |
|---|---|
| miRDeep2 score | high enough for an estimated signal-to-noise ratio of 10 |
| Mature reads | at least 10 in all samples together |
| Both arms | at least one read from the other arm |
| Overhang | 3' ends 0 to 4 nt longer than the other arm. Drosha and Dicer leave 2 nt |
| Same start | at least 50% of the mature reads |
| Reads on the two arms | at least 90% of all reads on the hairpin |
| Hairpin | at least 60% of the mature sequence paired, and a loop of at least 8 nt |
| Not known | no match to a known miRNA hairpin, rRNA or tRNA |

The limits for the overhang, the start and the pairs are those of the [high confidence set of miRBase](https://doi.org/10.1093/nar/gkt1181). **Strong evidence** means at least 90% of the mature reads with the same start, 10 reads from the other arm and 16 base pairs, as is typical for miRNAs in MirGeneDB.

To test the search, we hid 60 known miRNAs in human data (MCF-7 cells, testis and plasma). The search reported 56 of them, and 49 passed all checks. None of the 25 other reported hairpins passed.

- **No candidate is the normal result for human and mouse,** where nearly all miRNAs are known.
- **A candidate that passes is still a candidate.** Look at the reads on its hairpin and at its place in a genome browser. Confirm it in other samples or by experiment.
- **Known miRNAs that pass** shows how strict the checks are for your data. Many entries of miRBase do not pass, because they are probably not miRNAs, or because they have too few reads.
- **Samples:** all samples of the job are searched together. More reads give a better estimate of the noise.
- **Not included:** candidates are not added to the miRNA counts or to the differential expression. Their reads per sample can be downloaded. For plants, use another tool.

The page also shows how many of the unexplained reads are in the genome at all. If many are not, look for another organism in the sample or for the wrong adapter.

### isomiR

- **isomiR detection:** groups the different sequences of each RNA. It is descriptive and has no statistical test. For counts per isomiR, download *isomiR counts* on the Counting page.
- **Arm Switching:** compares the ratio of the 5p and 3p forms between two groups.
- **Differential Usage** is switched off in the app. Use the command line instead.

### Targets

Predicts the genes that your miRNAs regulate.

| Method | For |
|---|---|
| TargetScan | Human, mouse and zebrafish. Published predictions, nothing to upload |
| Seed sites | Any animal. Searches 3' UTR sequences that you upload |
| miRanda | Any animal, with your own 3' UTR sequences. miRanda must be installed |
| psRNATarget | Plants. The page prepares the sequences for the psRNATarget website |

TargetScan scores are negative, and a lower score means a stronger effect. The default limit of -0.2 is a starting point. TargetScan itself recommends no single limit.

### GO/Pathway

Tests whether the target genes share functions (GO) or pathways (KEGG), with g:Profiler. Choose a few miRNAs at a time: many miRNAs together target most genes, and then nothing stands out. With TargetScan, the targets are compared with all genes that have a prediction.

The list of genes is sent to the g:Profiler website.

### Batch

Runs the whole analysis of many samples in one go: trimming, alignment, counting and differential expression.

1. **Samples:** use the FASTQ files of the project, or type the path of a folder. Check the names and conditions in the table. You can also upload a sample table.
2. **Reference and library:** choose the species and the library kit. The other settings have the same defaults as the pages.
3. **Comparison:** choose the two groups to compare. Each needs at least two samples.
4. Click **Start job** and open the *Jobs* tab.

To look for new miRNAs as well, see *New miRNAs* above.

Jobs run in the background, one after the other. They go on when you close the browser. If one fails or is cut off, for example by a restart, click **Continue**: finished steps are not repeated.

**Open results** shows a finished job on the other pages, where you can compare more groups, predict targets and make the report. It replaces the results that are open. **Download** gives the tables, settings and log as a ZIP file.

Jobs are kept in the `jobs` folder of sRNAtlas until you delete them, with trimmed reads and alignments. Everyone who uses the same app sees the same jobs.

The page can read folders inside the sRNAtlas folder, for example in `data`. To allow others, list them when you start the app:

```bash
SRNATLAS_DATA_DIRS=/data/sequencing:/mnt/archive streamlit run app/main.py
```

### Reports

- **Generate Report:** an HTML file with a summary, quality tables, alignment, differential expression, enrichment and methods. For a PDF, open the report in a browser and print it to PDF.
- **Download Data:** the result tables as CSV files.
- **Methods:** a text about every analysis you ran, with settings, commands, reference sources, software versions and literature references. It uses the settings of the run, so it stays correct when you change a setting later. A note appears when a result is based on an earlier run of a step.
- **Provenance:** the same information as a JSON file.

### Settings

Presets and default values, which can be exported and imported. At present, the pages use only the alignment settings, the minimum mapping quality and the limits of the low-count filter. Trimming, differential expression and enrichment use the values on their own pages.

## Default settings

| Step | Setting | Default |
|---|---|---|
| Trimming | Read length kept | 18 to 35 nt |
| Trimming | Quality cutoff | 20 |
| Trimming | Adapter error rate | 0.1 |
| Trimming | Remove PCR duplicates with UMIs | off |
| Alignment | Also look for piRNAs | off |
| Alignment | Mismatches (`-v`) | 1 |
| Alignment | Alignments per read (`-k`) | 50 |
| Alignment | Best alignments only (`--best --strata`) | on |
| Alignment | Sense strand only (`--norc`) | on |
| Counting | miRNA ends | start within 2 nt, end within 4 nt |
| Counting | tRNA fragments | 16 nt or longer, no mismatches |
| Counting | piRNAs | 24 to 32 nt, no mismatches |
| Counting | Reads with several alignments | shared equally |
| Filtering | Minimum CPM | 0.5 in at least 2 samples |
| DE Analysis | FDR | 0.05 |
| DE Analysis | FDR across all comparisons | on |
| Targets | TargetScan score | -0.2 or lower |
| GO/Pathway | Corrected p-value | 0.05 |

Only alignments to the sense strand are accepted.

## File formats

### Reads

FASTQ files, compressed or not: `.fastq`, `.fq`, `.fastq.gz`, `.fq.gz`. For paired-end data, use read 1 only. It contains the small RNA. Reads from SOLiD sequencers cannot be used.

### Count matrix

One row per RNA and one column per sample. Use raw counts, not normalised values.

```csv
,ctrl_1,ctrl_2,treated_1,treated_2
hsa-miR-21-5p,1500,1450,2800,2750
hsa-miR-155-5p,200,180,650,620
```

### Sample table

The first column is called `sample`, `SampleID` or `name`. The names must be the same as in the count matrix. Counts made in the app use the file name without `_trimmed` and the file extension. Add one column per factor.

```csv
sample,condition,batch
ctrl_1,control,1
ctrl_2,control,2
treated_1,treated,1
treated_2,treated,2
```

### Your own miRNA files

FASTA files with hairpins and mature sequences, named as in miRBase. Name other RNAs `type|name`, for example `tRNA|Ala-AGC-1`. tRNAs need the amino acid and the anticodon in their name, and CCA at the end of the sequence, to be used for tRNA fragments.

### Results

| Result | Format |
|---|---|
| Trimmed reads | FASTQ (`.fastq.gz`) |
| Alignments | BAM with index |
| Counts, isomiRs, tRNA fragments, piRNAs, RNA types, DE results, targets, enrichment | CSV |
| Figures | HTML, PNG, SVG, PDF |
| Report | HTML |
| Methods | Markdown |
| New miRNA candidates | CSV, and the hairpins as text |
| Project | `.srna` |

## FAQ

### How can I try sRNAtlas without my own data?

Click **Load demo** on the Home page. It downloads four human samples from a published study, about 125 MB. To see only the statistics, click **Load demo counts** on the DE Analysis page. This needs no download.

### How many samples do I need?

At least two per group, and three or more is better. With two, only large changes are found.

### How are reads with several matches counted?

A read that fits several miRNAs equally well is divided equally between them, so it counts once in total. miRNAs with the same sequence cannot be told apart and are reported together, for example `miR-1-1/miR-1-2`.

### Why Bowtie 1 and not Bowtie 2?

Small RNA reads are short. Bowtie 1 is made for short reads and lets you set the exact number of mismatches.

### Can I align to a genome?

Only to look for new miRNAs, see *New miRNAs*. For everything else, reads are aligned to known RNAs.

### Can I use another species?

Yes. On the Databases page, open *Add a reference*. Enter the miRBase code of the species or use your own files. TargetScan predictions are available for human, mouse and zebrafish only.

### How do I correct for batches?

Add a `batch` column to the sample table and choose it under *Adjust for* on the DE Analysis page. This works only when every batch contains samples of more than one group.

### Which values should I report in a paper?

Copy the text from *Reports > Methods*. It contains the settings, versions and references of your analysis. Check it before you publish.

### Are my data sent anywhere?

Reads, alignments and counts stay on the computer that runs sRNAtlas. The GO/Pathway page sends gene names to g:Profiler. Importing a study and adding piRNAs, a genome or another species download data from public databases.

### How do I cite sRNAtlas?

Osman A. sRNAtlas: A Comprehensive Platform for Small RNA-seq Analysis (2026). https://github.com/osman12345/sRNAtlas

Give the version you used, shown at the bottom of the sidebar. Cite the tools and databases too. *Reports > Methods* lists the references for your analysis.

## Troubleshooting

### Few or no reads are left after trimming

- Look at *With adapter* in the results. If it is low, the adapter is wrong: try another kit.
- If the reads were already trimmed, skip this step and choose the untrimmed files on the Alignment page.
- If many reads are too short, the library may contain mostly adapter dimers.

### Few or no reads align

- Check that the reference is the right species.
- Check that the adapters were removed.
- Look at the read lengths. A broad distribution without a peak points to degraded RNA.
- With a set that holds only miRNAs, rRNA and tRNA fragments do not align.

### Samples are missing in the DE analysis

The names in the sample table and the count matrix differ. The page lists the names that do not match.

### No significant miRNAs

Look at the PCA plot. If the groups do not separate, the differences may be small, or there may be too few samples. Check if a batch should be adjusted for.

### No significant enrichment

Choose fewer miRNAs or a stricter TargetScan score. It is also a possible result: predicted targets often have no function in common.

### The import of a study stops

The archive is sometimes slow or refuses connections. Start the import again. Samples that were finished are kept.

### bowtie, samtools or cutadapt is not found

Install the tools, and start the app from the same environment:

```bash
conda install -c conda-forge -c bioconda bowtie samtools
pip install cutadapt
```

### The computer runs out of memory or disk space

Use the *Batch* page: it keeps its files in the `jobs` folder. On the Trimming page, trimmed files are written to the temporary folder of the system, which is in memory on some Linux systems. To use another folder, start the app like this:

```bash
TMPDIR=/path/to/large/folder streamlit run app/main.py
```

### Something else

Open an issue at https://github.com/osman12345/sRNAtlas/issues with the error message, the steps that led to it and the version in the sidebar.
