# Snakemake Wrapper Scripts for sRNAtlas Pipeline

This directory contains 11 Python wrapper scripts that serve as the interface between Snakemake workflow rules and the core analysis modules. Each script is designed to be called by a Snakemake rule using the `script:` directive.

## Overview

All scripts follow a consistent pattern:
1. Set up logging to `snakemake.log[0]`
2. Import the appropriate core module functions
3. Call the function with parameters from `snakemake.params`
4. Save results to `snakemake.output` paths (JSON for metadata, CSV for tables)
5. Handle errors gracefully with logging

## Scripts

### 1. run_qc.py
**Purpose:** Quality control analysis on raw FASTQ files

**Input:** Raw FASTQ file
**Output:** JSON file with QC metrics
**Core Functions:**
- `analyze_fastq_basic()` - Basic FASTQ statistics
- `analyze_size_distribution()` - Read length analysis
- `analyze_fastq_contamination()` - Adapter/contamination detection

**Key Parameters:**
- `max_reads` - Maximum reads to analyze (default: 100000)
- `sample_name` - Sample identifier

### 2. run_trimming.py
**Purpose:** Adapter trimming using Cutadapt

**Input:** Raw FASTQ file
**Output:** 
- Trimmed FASTQ file
- Statistics JSON

**Core Function:**
- `run_cutadapt()` - Trim adapters and apply quality filters

**Key Parameters:**
- `adapter_3` - 3' adapter sequence
- `adapter_5` - 5' adapter sequence (optional)
- `min_length` - Minimum read length after trimming (default: 18)
- `max_length` - Maximum read length after trimming (default: 35)
- `quality_cutoff` - Quality threshold (default: 20)

### 3. run_alignment.py
**Purpose:** RNA sequence alignment using Bowtie

**Input:** Trimmed FASTQ file
**Output:**
- Sorted BAM file
- BAM index (.bai)
- Unaligned reads FASTQ

**Core Function:**
- `run_alignment()` - Bowtie alignment with samtools sort piping

**Key Parameters:**
- `index_prefix` - Path to Bowtie index (without .ebwt extension)
- `mismatches` - Allowed mismatches (default: 1)
- `max_alignments` - Maximum alignments to report (default: 10)

### 4. run_post_align_qc.py
**Purpose:** QC analysis on aligned BAM files

**Input:** 
- Aligned BAM file
- Optional annotation file

**Output:** JSON with BAM statistics

**Core Functions:**
- `analyze_bam_basic()` - Basic BAM statistics
- `get_flagstat()` - samtools flagstat output
- `analyze_rna_type_distribution()` - RNA type analysis

**Key Parameters:**
- `sample_name` - Sample identifier

### 5. run_counting.py
**Purpose:** Read counting and count matrix generation

**Input:** Multiple aligned BAM files
**Output:**
- Raw count matrix (CSV)
- Filtered count matrix (CSV)
- Normalized count matrix (CSV)
- Summary statistics (JSON)

**Core Functions:**
- `process_bam_files()` - Extract and merge counts from BAM files
- `filter_low_counts()` - Remove low-abundance features
- `normalize_counts()` - Apply normalization (CPM, TMM, etc.)

**Key Parameters:**
- `count_mode` - How to handle multi-mappers (default: COUNTING_MODE_ALL)
- `min_count` - Minimum count threshold (default: 10)
- `min_samples` - Minimum samples with counts (default: 2)
- `normalization` - Method: 'cpm', 'tmm', 'rle' (default: 'cpm')

### 6. run_de.py
**Purpose:** Differential expression analysis using DESeq2

**Input:**
- Count matrix (CSV)
- Metadata file (CSV)

**Output:** JSON with DE results and significant genes

**Core Functions:**
- `run_pydeseq2_analysis()` - DESeq2 analysis
- `apply_global_fdr()` - FDR correction
- `extract_significant_genes()` - Extract genes above thresholds

**Key Parameters:**
- `design_formula` - Formula for comparison (default: '~ condition')
- `fdr_threshold` - FDR cutoff (default: 0.05)
- `log2fc_threshold` - Log2 fold-change cutoff (default: 1.0)

### 7. run_enrichment.py
**Purpose:** Functional enrichment analysis using g:Profiler

**Input:** DE results JSON
**Output:** JSON with enriched biological terms

**Core Functions:**
- `run_gprofiler_enrichment()` - g:Profiler pathway/GO analysis
- `extract_target_genes()` - Extract genes from enrichment results

**Key Parameters:**
- `organism` - Organism code: 'hsapiens', 'mmusculus', etc. (default: 'hsapiens')
- `sources` - Analysis sources: GO:BP, GO:MF, GO:CC, KEGG, etc.
- `fdr_threshold` - Significance cutoff (default: 0.05)

### 8. run_targets.py
**Purpose:** miRNA target prediction

**Input:**
- DE results JSON
- mRNA FASTA file

**Output:** JSON with predicted targets

**Core Functions:**
- `predict_targets_local()` - Local target prediction
- `load_mirna_from_de_results()` - Extract miRNA sequences

**Key Parameters:**
- `algorithm` - Prediction algorithm: 'miranda', 'rnahybrid' (default: 'miranda')
- `energy_threshold` - Energy cutoff (default: -20)
- `score_threshold` - Score cutoff (default: 140)

### 9. run_isomirs.py
**Purpose:** isomiR detection and analysis

**Input:**
- Aligned BAM files
- miRNA reference file

**Output:** JSON with isomiR variants and differential analysis

**Core Functions:**
- `detect_isomirs()` - Detect isomiR variants
- `analyze_differential_isomirs()` - Differential isomiR analysis

**Key Parameters:**
- `min_count` - Minimum read count (default: 5)
- `min_samples` - Minimum samples with isomiRs (default: 1)

### 10. run_novel_mirna.py
**Purpose:** Novel miRNA discovery from unaligned reads

**Input:** Unaligned FASTQ files
**Output:** JSON with novel miRNA candidates

**Core Function:**
- `run_novel_discovery()` - Discover and predict novel miRNAs

**Key Parameters:**
- `min_read_count` - Minimum read abundance (default: 10)
- `min_cluster_size` - Minimum cluster size (default: 5)
- `similarity_threshold` - Sequence similarity cutoff (default: 0.8)

### 11. run_report.py
**Purpose:** Comprehensive report generation

**Input:**
- QC results JSON
- Trimming stats JSON
- Alignment stats JSON
- Post-align QC JSON
- Counting summary JSON
- Optional: DE, enrichment, targets, isomirs, novel_mirna JSONs

**Output:**
- HTML report
- Summary JSON

**Core Functions:**
- `generate_summary_stats()` - Aggregate statistics
- `generate_html_report()` - Generate HTML report

**Key Parameters:**
- `sample_name` - Project/run identifier

## Common Features

### Logging
All scripts configure logging to write to `snakemake.log[0]`:
```python
logging.basicConfig(
    filename=str(snakemake.log[0]),
    level=logging.INFO,
    format='%(asctime)s %(levelname)s %(message)s'
)
```

### Module Imports
Scripts import core modules from the parent directory:
```python
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from core.qc import analyze_fastq_basic
```

### Output Directory Creation
Scripts create output directories automatically:
```python
output_path.parent.mkdir(parents=True, exist_ok=True)
```

### Error Handling
All scripts include try-except blocks with detailed logging:
```python
try:
    # Do work
except Exception as e:
    logger.error(f"Failed: {e}", exc_info=True)
    raise
```

### Output Files
Scripts save results as JSON or CSV:
```python
with open(output_path, 'w') as f:
    json.dump(results, f, indent=2, default=str)

dataframe.to_csv(output_path)
```

## Usage in Snakemake

Each script is referenced in a Snakemake rule:

```python
rule my_rule:
    input:
        file="path/to/input.txt"
    output:
        result="path/to/output.json"
    params:
        param1="value1",
        sample_name="{sample}"
    log:
        "logs/{sample}.log"
    threads: 4
    script:
        "../scripts/run_script_name.py"
```

Inside the script, access Snakemake objects:
- `snakemake.input.file` - Input file path
- `snakemake.output.result` - Output file path
- `snakemake.params.param1` - Parameter value
- `snakemake.threads` - Thread count
- `snakemake.log[0]` - Log file path

## Dependencies

All scripts depend on core modules:
- `core/qc.py`
- `core/trimming.py`
- `core/alignment.py`
- `core/post_align_qc.py`
- `core/counting.py`
- `core/differential.py`
- `core/enrichment.py`
- `core/targets.py`
- `core/isomirs.py`
- `core/novel_mirna.py`
- `core/reports.py`

## External Tools Required

Some scripts require external tools to be installed:
- **run_trimming.py**: Cutadapt
- **run_alignment.py**: Bowtie, samtools
- **run_post_align_qc.py**: samtools
- **run_enrichment.py**: g:Profiler (requires internet or local installation)
- **run_targets.py**: Miranda or RNAhybrid (optional, depends on algorithm parameter)

## Error Handling

If a script fails:
1. Check the log file at `snakemake.log[0]` path
2. Log contains timestamp, log level, and full error message
3. Exception is re-raised for Snakemake to handle
4. Snakemake will mark the rule as failed

## Performance Considerations

- Most scripts are single-threaded
- `run_alignment.py` uses `snakemake.threads` for parallelization
- `run_counting.py` can use multiple threads for BAM processing
- `run_trimming.py` uses threads for Cutadapt parallelization

## Testing

To test a script individually:
```bash
snakemake -s Snakefile rule_name --use-conda --cores 4
```

To test logging:
```bash
cat logs/sample.log
```

To verify output files:
```bash
ls -lh output/path/
```

## Notes

- All scripts handle missing optional inputs gracefully
- JSON serialization uses `default=str` for non-serializable types
- Path handling is cross-platform using `pathlib.Path`
- Scripts log both to console (via logging) and to `snakemake.log`
- No interactive input/output - fully compatible with batch execution
