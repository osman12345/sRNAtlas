# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- `srnatlas` package with a command line and Snakemake workflow (`docs/COMMAND_LINE.md`)
- DE page: optional adjustment for a second factor such as batch
- Versioned reference sets for human, mouse and zebrafish (miRBase 23.1), `srnatlas reference`
- Reads are assigned to miRNA or another RNA type, with a table of RNA types per sample
- Demo: human MCF-7 cells in hypoxia (GSE47602), with a comparison against Camps et al. 2014. *Load demo* in the app, `srnatlas demo` on the command line
- Project page: import raw reads from GEO, SRA, ENA, DDBJ and ArrayExpress by accession. Conditions are detected from the study metadata or the sample names
- Counting page: miRNAs are counted from hairpin alignments, isomiRs included
- Methods in the report, on the Reports page and in the project ZIP: every analysis that was run, with the settings used, commands, reference sources, software versions and literature references
- Report: tables of read quality, trimming and alignment
- Batch page: runs the whole analysis of many samples in the background, with progress, stop and continue. The results open in the other pages
- UMIs: optional removal of PCR duplicates on the Trimming and Batch pages and in the workflow, with settings for QIAseq miRNA. Warns when the UMIs are too short or the settings look wrong
- tRNA fragments: counts per sequence and per tRNA and type (halves and tRFs, with the rules of MINTmap)
- piRNAs for human and mouse: optional, matched last, with a check whether the samples show signs of real piRNAs. `srnatlas reference hsa --pirna`
- Counting page: choose miRNAs, tRNA fragments or piRNAs for the differential expression
- New miRNAs: optional search with the genome and miRDeep2 in batch jobs and in the workflow. Every candidate is checked against the annotation criteria of miRBase and MirGeneDB. `srnatlas genome`
- Databases page: **Get genome** downloads and indexes a genome in the background, with progress and stop
- `SRNATLAS_DATA_DIRS`: more folders from which the app may read

### Changed
- Human, mouse and zebrafish references come with sRNAtlas as one fixed release, 2027.1. No download is needed, and the report names the release
- New Databases page: one overview, one card per species, and one place for your own references. The overview shows every type of RNA and explains that the numbers are sequences, not genes
- Downloads of piRNAs and genomes are compared with a known checksum
- Reference sets have names and CCA ends for mitochondrial tRNAs and the extra 5' G of tRNA-His. Update existing sets on the Databases page, then align again
- README, guides and Help page rewritten. The Help page shows the guides in `docs/`
- The Novel miRNA page is now called Unaligned Reads, because it cannot find new miRNAs. The genome upload and hairpin option, which had no effect, are gone
- The app needs Snakemake. Run `pip install -r requirements.txt` after updating
- The alignment, post-alignment QC, counting and DE pages use the `srnatlas` package
- Counts differ from 1.4.0: fractional counting is the default and only sense-strand reads are counted
- Up to 50 alignments per read are reported (was 10)
- `_trimmed` is removed from sample names in the count matrix
- With several comparisons and global FDR selected, significance uses `global_padj`
- Requires pyDESeq2 0.5

- Targets page: TargetScan predictions for human, mouse and zebrafish; miRNA sequences are found automatically
- GO/Pathway page: tests the target genes of the miRNAs against all genes with a TargetScan prediction; zebrafish added
- Annotation tab: known miRNAs are annotated automatically

### Removed
- Single FASTA references: the two tabs on the Databases page, *Single FASTA*, *Use existing index* and *Build from FASTA* on the Alignment page, and the code behind them (`utils/reference_manager.py`, `modules/reference_module.py`, `scripts/download_references.py`). Files in `data/references` are not deleted. The workflow still accepts `reference: fasta`
- psRNATarget submission: its address no longer exists. The Targets page prepares the sequences for the website
- RNAcentral download: its species and RNA type filters had no effect, so it returned unrelated sequences

### Fixed
- A genome that was stopped while it was prepared left several GB of files behind
- Report: the methods text was fixed and listed steps that were not run; the boxes for summary, QC, alignment and methods had no effect; DE results always used an FDR of 0.05
- Settings page: the methods text used the values on that page instead of the settings of the analysis
- Files in a folder whose name starts like an allowed folder could be read
- Provenance tab: nothing was ever recorded
- Project page: the ZIP export failed unless every analysis had been run, and the sample table was missing in the export and in saved projects
- Docker: saved projects and alignments were lost with the container, and the Help page had no documents
- Alignment page: after trimming again with other settings, the earlier alignments were kept
- The app showed "BETA" instead of its version
- Quality trimming ran before adapter removal and could leave one or two adapter bases on a read
- Trimming page: adapter error rate, *Trim N bases* and *Discard reads without adapter* had no effect
- GO/Pathway page: miRNA names were sent as genes, which always gave "No significant enrichment"; the P-value cutoff had no effect
- miRanda results were never read, so no target was ever found
- Local seed matching searched with the wrong end of the miRNA
- let-7 was not recognised as a miRNA
- All multi-mapper modes gave the same counts
- Strand check failed correctly stranded libraries
- Alignment resumed old results after the reference or settings changed
- New counts did not replace older annotated counts in the DE analysis
- Samples that could not be counted were dropped without a message
- Numeric annotation columns were treated as samples when filtering
- QC results were not refreshed when a file changed
- Sample correlation plot and heatmap failed with Plotly 6

## [1.4.0] - 2026-02-13

### Added
- **Performance Caching** - Streamlit `@st.cache_data` integration
  - File-based caching with hash functions for DataFrames and files
  - Cached QC analysis, alignment stats, and enrichment queries
  - New `utils/caching.py` module with hash utilities
- **Improved Error Handling** - Actionable diagnostic system
  - Error classification for BAM, alignment, DE, and tool errors
  - Diagnostic commands suggestions
  - New `utils/error_handling.py` module with `ErrorClassifier`
- **Multi-mapper Counting Modes** - Flexible read quantification
  - All alignments (default)
  - Unique only (NH=1)
  - Fractional counting (1/n weight)
  - Primary alignment only
  - UI dropdown in Counting module
- **QC Summary Scorecard** - Traffic-light quality assessment
  - Configurable thresholds for all QC metrics
  - OK/WARNING/CRITICAL status indicators
  - Size distribution pattern detection (miRNA, piRNA, tRF)
  - Plant-specific siRNA classification (21nt vs 24nt)
  - Downloadable scorecard reports
  - New `utils/qc_scorecard.py` module
- **miRanda Integration** - Animal miRNA target prediction
  - Full miRanda wrapper with score/energy thresholds
  - Automatic tool detection and installation guidance
  - Result parsing and filtering
  - New `utils/miranda.py` module
- **Provenance Tracking** - Full reproducibility support
  - Pipeline parameter recording
  - Tool version tracking
  - File checksums (MD5)
  - YAML/JSON export
  - Provenance tab in Reports module
  - New `utils/provenance.py` module
- **isomiR Enhancements** - Advanced variant analysis
  - Differential isomiR usage between conditions
  - Arm switching detection (5p/3p dominance changes)
  - Statistical testing with FDR correction
  - New tabs in isomiR module
- **Multi-sample QC Overlays** - Outlier detection
  - MAD-based outlier detection
  - Distribution overlay plots
  - PCA-based sample clustering
  - Batch effect visualization
  - Expandable section in QC results

### Changed
- Updated QC module with scorecard integration
- Enhanced target prediction with miRanda option for animals
- Reports module now includes provenance tracking tab
- isomiR module expanded with 2 new analysis tabs

---

## [1.3.0] - 2026-01-28

### Added
- **Adapter Trimming Module** - Full Cutadapt integration
  - Common adapter presets (Illumina TruSeq, NEBNext, QIAseq, Lexogen)
  - Quality and length filtering
  - Batch processing support
  - Detailed trimming statistics and visualizations
- **miRNA Target Prediction Module**
  - psRNATarget API integration for plants
  - Local seed matching algorithm for all organisms
  - Support for custom transcript databases
  - Results linked to enrichment analysis
- **Reference Database Builder Module**
  - Automatic miRBase download (mature and hairpin sequences)
  - RNAcentral integration
  - Custom database support
  - Automatic Bowtie index building
  - Database management interface
- **Batch Processing Module**
  - Full pipeline automation
  - Job queue management
  - Multi-comparison DE analysis
  - Progress tracking
- **Project Management Module**
  - Save/load analysis sessions (.srna format)
  - Project export as ZIP archive
  - Recent projects list
  - Auto-save option
  - Session data serialization

### Changed
- Reorganized navigation menu with new modules
- Updated home page with new features overview
- Removed R dependency (clusterProfiler) - now fully Python-based
- Improved g:Profiler integration with more organisms

---

## [1.2.0] - 2026-01-26

### Added
- **Hybrid Settings System** with centralized presets and per-module quick settings
  - 5 analysis presets: miRNA Strict, miRNA Relaxed, siRNA, piRNA, General Small RNA
  - Configuration export/import (JSON/YAML formats)
  - Auto-generated methods text for publications
  - Reset to defaults functionality
- **Professional color palettes** for visualizations (colorblind-friendly)

### Changed
- **Improved all visualizations** with better colors, sizing, and interactivity:
  - **PCA Plot**: Larger markers (size 12), proper color mapping, sample labels, equal axis scaling, better legend
  - **Volcano Plot**: Distinct up/down/non-sig colors, layered plotting, improved annotations
  - **MA Plot**: Direction-based coloring (up=red, down=blue), cleaner layout
  - **Heatmap**: Centered color scale, better sizing, clustering improvements
  - **Sample Correlation**: Correlation values displayed, custom color scale for high correlations
  - **Enrichment Dotplot**: Truncated long terms, Viridis-like colorscale, better sizing
- **Switched from Bowtie2 to Bowtie for small RNA alignment**
  - Bowtie is better optimized for short reads (<50 bp)
  - Provides exact mismatch control with `-v` mode
  - No gap alignment (appropriate for miRNA/siRNA)
  - Faster alignment for small RNA sequences
- Updated alignment module with Bowtie-specific settings:
  - Mismatch control (0-3 mismatches)
  - Best mode and strata mode support
  - Multi-mapper suppression option
- Updated all installation scripts (conda, linux, macos, server)
- Updated Dockerfile to use Bowtie instead of Bowtie2
- Updated documentation (INSTALL.md)

---

## [1.1.0] - 2026-01-26

### Added
- Reference Database Management system
  - Centralized reference selection UI component
  - Support for multiple species/organisms
  - Auto-detection of FASTA files in references folder
  - Reference metadata management (species, source, RNA types, etc.)
  - Integration with Project Setup and Alignment modules
- New "References" navigation menu item for managing reference databases
- `references.json` configuration file for reference metadata
- `reference_manager.py` utility class for backend reference handling
- `reference_module.py` with UI components for reference selection

### Changed
- Alignment module now uses centralized reference selector
- Project Setup page includes reference database selection

---

## [1.0.0] - 2026-01-25

### Added
- Initial release of sRNA-seq Analysis WebTool
- Differential Expression analysis using pyDESeq2
- GO/KEGG pathway enrichment via g:Profiler
- Interactive visualizations (Volcano, MA, PCA, Heatmap, Correlation)
- Demo dataset for quick testing
- Progress bars for long-running analyses
- Publication-ready figure export (HTML, PNG, SVG, PDF)
- Multi-platform installation scripts (macOS, Linux, Windows, Docker)
- Deployment guides (Streamlit Cloud, Debian Server)

### Features
- Quality Control module
- Alignment module (Bowtie)
- Read Counting module
- Differential Expression module
- Enrichment Analysis module
- Report Generation module
- Comprehensive Help & Documentation

---

## How to Update This File

When releasing a new version:

1. Update the `VERSION` file with new version number
2. Add a new section at the top of this file:

```markdown
## [X.Y.Z] - YYYY-MM-DD

### Added
- New features

### Changed
- Changes in existing functionality

### Deprecated
- Features that will be removed in future

### Removed
- Removed features

### Fixed
- Bug fixes

### Security
- Security improvements
```

## Version History

| Version | Date | Description |
|---------|------|-------------|
| 1.4.0 | 2026-02-13 | Performance caching, QC scorecard, multi-mapper modes, miRanda, provenance, isomiR enhancements, outlier detection |
| 1.3.0 | 2026-01-28 | Adapter trimming, target prediction, database builder, batch processing, project management |
| 1.2.0 | 2026-01-26 | Switched to Bowtie for small RNA alignment |
| 1.1.0 | 2026-01-26 | Reference database management system |
| 1.0.0 | 2026-01-25 | Initial release |
