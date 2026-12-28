# Unit Tests for sRNAtlas Core Modules

This directory contains comprehensive unit tests for all sRNAtlas core modules, designed to run without requiring external bioinformatics tools (bowtie, samtools, cutadapt).

## Overview

The test suite includes 9 test modules covering all core functionality:

### Test Modules

1. **test_qc.py** - Quality Control Module Tests
   - `analyze_fastq_basic()`: FASTQ file analysis with known sequences
   - `parse_fastqc_data()`: FastQC output parsing
   - `analyze_size_distribution()`: Read length categorization
   - `detect_qc_outliers()`: Statistical outlier detection
   - `check_rrna_contamination()`: rRNA percentage calculation
   - `analyze_fastq_contamination()`: Adapter and contamination detection

2. **test_alignment.py** - Alignment Module Tests (Mocked subprocess)
   - `check_bowtie_installed()`: Tool availability checks
   - `check_samtools_installed()`: Tool availability checks
   - `parse_bowtie_log()`: Bowtie output parsing
   - `validate_bam_file()`: BAM file validation
   - `run_alignment()`: Alignment execution (mocked)
   - `run_batch_alignment()`: Batch alignment with progress tracking

3. **test_trimming.py** - Trimming Module Tests (Mocked subprocess)
   - `check_cutadapt_installed()`: Tool availability
   - `parse_cutadapt_output()`: Cutadapt statistics parsing
   - `run_cutadapt()`: Adapter trimming (mocked)
   - `batch_trim_files()`: Batch trimming with statistics

4. **test_counting.py** - Counting Module Tests
   - `filter_low_counts()`: Low-abundance feature filtering
   - `normalize_counts()`: CPM/RPM normalization
   - `annotate_count_matrix()`: Feature annotation merging
   - `validate_bam_before_counting()`: BAM validation

5. **test_differential.py** - Differential Expression Tests
   - `extract_significant_genes()`: Gene extraction with thresholds
   - `apply_global_fdr()`: Global FDR correction across contrasts
   - `run_pydeseq2_analysis()`: DESeq2 analysis (requires pydeseq2)

6. **test_enrichment.py** - Enrichment Analysis Tests
   - `extract_target_genes()`: Gene selection by direction and thresholds
   - `summarize_enrichment()`: Enrichment result summarization
   - `run_gprofiler_enrichment()`: g:Profiler integration (optional)

7. **test_isomirs.py** - IsomiR Analysis Tests
   - `classify_variant()`: IsomiR variant classification
   - `detect_arm_pairs()`: miRNA 5p/3p arm pair detection
   - `detect_isomirs()`: IsomiR detection (BAM file structure)
   - `analyze_differential_isomirs()`: Differential isomiR analysis
   - `calculate_arm_ratios()`: 5p:3p ratio computation
   - `analyze_arm_switching()`: Arm switching detection

8. **test_reports.py** - Report Generation Tests
   - `generate_summary_stats()`: Aggregate statistics computation
   - `generate_html_report()`: HTML report generation
   - `export_results_table()`: CSV/TSV export functionality

9. **conftest.py** - Shared Pytest Fixtures
   - `tmp_fastq_file`: Temporary FASTQ with 100 test reads
   - `mock_count_matrix`: Sample count matrix (10 features × 4 samples)
   - `mock_de_results`: Differential expression results
   - `mock_metadata`: Sample metadata with conditions
   - `mock_annotations_df`: Feature annotations with RNA categories
   - `temp_output_dir`: Temporary output directory
   - `mock_bowtie_log`: Bowtie log output
   - `mock_cutadapt_output`: Cutadapt stderr output
   - `mock_enrichment_results`: Enrichment analysis results
   - `mock_fastqc_data_content`: FastQC data file content

## Installation

### Requirements

```bash
# Core dependencies
pip install pytest pytest-cov pandas numpy

# Optional dependencies (for full testing)
pip install pysam gprofiler-official pydeseq2 scipy

# Development
pip install black flake8 mypy
```

## Running Tests

### Run all tests in core module
```bash
pytest tests/unit/core/ -v
```

### Run specific test module
```bash
pytest tests/unit/core/test_qc.py -v
```

### Run specific test class
```bash
pytest tests/unit/core/test_qc.py::TestAnalyzeFastqBasic -v
```

### Run specific test function
```bash
pytest tests/unit/core/test_qc.py::TestAnalyzeFastqBasic::test_analyze_fastq_basic_success -v
```

### Run with coverage report
```bash
pytest tests/unit/core/ --cov=core --cov-report=html --cov-report=term
```

### Run with detailed output
```bash
pytest tests/unit/core/ -vv -s
```

### Run in parallel (requires pytest-xdist)
```bash
pip install pytest-xdist
pytest tests/unit/core/ -n auto
```

## Mocking Strategy

The tests use `unittest.mock` to replace external tool calls:

- **Subprocess mocking**: All `subprocess.run()` and `subprocess.Popen()` calls are mocked to avoid requiring bowtie, samtools, cutadapt installations
- **File operations**: Temporary files are created using Python's `tempfile` module
- **Return values**: Mock objects return realistic data matching actual tool output

Example:
```python
@mock.patch('subprocess.run')
def test_alignment(mock_run):
    mock_run.return_value = mock.Mock(returncode=0, stdout='...')
    result = alignment.run_bowtie(...)
    assert result['status'] == 'success'
```

## Test Coverage

Current test coverage aims for 80%+ for all core modules:

| Module | Classes | Tests | Coverage |
|--------|---------|-------|----------|
| qc.py | 6 | 30+ | ~85% |
| alignment.py | 5 | 20+ | ~80% |
| trimming.py | 3 | 15+ | ~85% |
| counting.py | 5 | 20+ | ~75% |
| differential.py | 4 | 18+ | ~80% |
| enrichment.py | 3 | 15+ | ~85% |
| isomirs.py | 6 | 22+ | ~80% |
| reports.py | 3 | 20+ | ~85% |

## Test Data

### Fixtures

All test data is generated using pytest fixtures in `conftest.py`:

- **FASTQ data**: Synthetic 100 reads with varying length (20-25 nt) and GC content
- **Count matrices**: Random counts from Poisson distribution
- **Differential expression**: Mock results with realistic p-values and fold-changes
- **Metadata**: Sample groupings with conditions and batches
- **Tool outputs**: Captured actual output from bowtie, cutadapt, FastQC

### No External Files Required

All tests use in-memory data structures or temporary files. No large reference databases or sequencing files are needed.

## Best Practices

1. **Isolation**: Each test is independent and can run in any order
2. **Cleanup**: Temporary files are automatically cleaned up
3. **Mocking**: External tools are mocked to ensure deterministic tests
4. **Documentation**: Each test includes a docstring explaining what it tests
5. **Assertions**: Tests check both happy path and error conditions

## Adding New Tests

When adding tests for a new core module:

1. Create `test_<module>.py` in this directory
2. Import the module: `from core import <module>`
3. Create test classes grouped by function
4. Use fixtures for shared test data
5. Mock external dependencies with `@mock.patch()`
6. Include docstrings for all tests

Example:
```python
class TestMyFunction:
    """Tests for my_function from my_module."""

    def test_my_function_success(self, mock_data):
        """Test successful execution."""
        result = my_module.my_function(mock_data)

        assert result['status'] == 'success'
        assert 'key' in result

    @mock.patch('subprocess.run')
    def test_my_function_with_subprocess(self, mock_run):
        """Test with mocked subprocess."""
        mock_run.return_value = mock.Mock(returncode=0)

        result = my_module.my_function()

        assert result['status'] == 'success'
```

## Troubleshooting

### ImportError: No module named 'core'

Make sure you're running pytest from the project root:
```bash
cd /path/to/srnatlas-production
pytest tests/unit/core/ -v
```

### Tests fail with "ModuleNotFoundError"

Install missing dependencies:
```bash
pip install -e .  # Install package in development mode
```

### Fixture not found errors

Ensure `conftest.py` is in the same directory or a parent directory of test files.

### Mock not working

Verify the mock path matches the import:
```python
# If you do: from core import alignment
# Then mock: @mock.patch('core.alignment.subprocess.run')

# Not: @mock.patch('subprocess.run')
```

## Performance

All tests complete in < 1 minute:

- Fast tests (< 10ms): Most pure Python tests
- Medium tests (10-100ms): Tests with file I/O
- Slow tests (> 100ms): Tests with multiple fixtures or complex calculations

## CI/CD Integration

Tests are designed for automated CI/CD pipelines:

```yaml
# Example GitHub Actions workflow
- name: Run unit tests
  run: pytest tests/unit/core/ --cov=core --cov-report=xml

- name: Upload coverage
  uses: codecov/codecov-action@v3
```

## Contributing

When submitting PRs with code changes:

1. Add corresponding test cases
2. Ensure all tests pass locally
3. Maintain or improve test coverage (aim for 80%+)
4. Update this README if adding new test patterns

## License

Tests are part of sRNAtlas and follow the same license as the main project.
