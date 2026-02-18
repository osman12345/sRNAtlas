"""
Shared fixtures for unit tests of sRNAtlas core modules.

Provides test data and utilities for testing core functionality without
external dependencies (bowtie, samtools, cutadapt).
"""

import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest


@pytest.fixture
def tmp_fastq_file():
    """
    Create a temporary FASTQ file with 100 test reads.

    Returns a Path object pointing to the temporary FASTQ file.
    File is automatically cleaned up after test.
    """
    with tempfile.NamedTemporaryFile(mode='w', suffix='.fastq', delete=False) as f:
        path = Path(f.name)

        # Write 100 test FASTQ records
        for i in range(100):
            # Sequence: alternating lengths between 20-25 nt with varying GC content
            seq_len = 20 + (i % 6)
            if i % 2 == 0:
                # High GC content sequence
                sequence = 'GC' * (seq_len // 2) + ('G' if seq_len % 2 else '')
            else:
                # Low GC content sequence
                sequence = 'AT' * (seq_len // 2) + ('A' if seq_len % 2 else '')

            # Quality scores: mostly good (Q30-40), some lower
            quality_scores = [chr(33 + min(40, 20 + i // 10)) for _ in range(seq_len)]
            quality = ''.join(quality_scores)

            f.write(f"@read_{i}\n")
            f.write(f"{sequence}\n")
            f.write("+\n")
            f.write(f"{quality}\n")

    yield path

    # Cleanup
    path.unlink(missing_ok=True)


@pytest.fixture
def mock_count_matrix():
    """
    Create a mock count matrix (10 features x 4 samples).

    Returns a pandas DataFrame with features as rows and samples as columns.
    Features are named miR_1 through miR_10, samples are S1 through S4.
    """
    np.random.seed(42)

    data = np.random.randint(10, 1000, size=(10, 4))
    return pd.DataFrame(
        data,
        index=[f'miR_{i}' for i in range(1, 11)],
        columns=['S1', 'S2', 'S3', 'S4']
    )


@pytest.fixture
def mock_de_results():
    """
    Create a mock differential expression results DataFrame.

    Returns a pandas DataFrame with typical DE result columns:
    baseMean, log2FoldChange, padj, etc.
    """
    np.random.seed(42)

    n_features = 50
    results_data = {
        'baseMean': np.random.uniform(10, 1000, n_features),
        'log2FoldChange': np.random.normal(0, 1.5, n_features),
        'lfcSE': np.random.uniform(0.1, 0.5, n_features),
        'stat': np.random.normal(0, 2, n_features),
        'pvalue': np.random.uniform(0, 1, n_features),
    }

    df = pd.DataFrame(results_data, index=[f'miR_{i}' for i in range(1, n_features + 1)])

    # Add padj (adjusted p-values) - some significant, some not
    df['padj'] = df['pvalue'].copy()
    df.loc[df['pvalue'] < 0.01, 'padj'] = df.loc[df['pvalue'] < 0.01, 'pvalue'] * 10
    df['padj'] = df['padj'].clip(upper=1.0)

    return df


@pytest.fixture
def mock_metadata():
    """
    Create a mock metadata DataFrame.

    Returns a pandas DataFrame with sample metadata:
    sample names as index, and condition column (control/treatment).
    """
    data = {
        'condition': ['control', 'control', 'treatment', 'treatment'],
        'batch': ['batch1', 'batch1', 'batch2', 'batch2'],
        'replicate': [1, 2, 1, 2]
    }

    return pd.DataFrame(data, index=['S1', 'S2', 'S3', 'S4'])


@pytest.fixture
def mock_annotations_df():
    """
    Create a mock annotations DataFrame.

    Returns a pandas DataFrame with feature annotations including
    RNA_category, which is used for rRNA contamination checking.
    """
    data = {
        'RNA_category': ['miRNA', 'miRNA', 'rRNA', 'miRNA', 'rRNA',
                        'miRNA', 'miRNA', 'tRNA', 'miRNA', 'miRNA'],
        'chromosome': ['chr1', 'chr1', 'chr2', 'chr3', 'chr4',
                       'chr5', 'chr6', 'chr7', 'chr8', 'chr9'],
        'start': [1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000],
        'end': [1100, 2100, 3200, 4100, 5200, 6100, 7100, 8200, 9100, 10100]
    }

    return pd.DataFrame(
        data,
        index=[f'miR_{i}' for i in range(1, 11)]
    )


@pytest.fixture
def temp_output_dir():
    """
    Create a temporary output directory for test files.

    Yields the Path object and cleans up after test.
    """
    with tempfile.TemporaryDirectory() as tmpdir:
        yield Path(tmpdir)


@pytest.fixture
def mock_bowtie_log():
    """
    Create a mock bowtie stderr log output string.

    Returns a string containing typical bowtie alignment statistics.
    """
    return """# reads processed: 100000
# reads with at least one alignment: 85000 (85.00%)
# reads that failed to align: 15000 (15.00%)
# reads with alignments suppressed due to -m: 0 (0.00%)
Reported 100000 alignments
"""


@pytest.fixture
def mock_cutadapt_output():
    """
    Create a mock cutadapt stderr output string.

    Returns a string containing typical cutadapt statistics.
    """
    return """This is cutadapt 3.7 with Python 3.9.0

Command line parameters: -a AGATCGGAAGAG -m 18 -M 35 -q 20 -j 4 -o output.fastq input.fastq

Total reads processed:               100,000
Reads with adapters:                 75,000 (75.0%)
Reads written (passing filters):     90,000 (90.0%)
Reads that were too short:            8,000 (8.0%)
Reads that were too long:             2,000 (2.0%)

Total basepairs processed:       2,000,000 bp
Total written (filtered):        1,700,000 bp (85.0%)

== First read: 1 ==
quality_trimmed_bp: 50,000 bp
adapter_trimmed_bp: 100,000 bp
"""


@pytest.fixture
def mock_enrichment_results():
    """
    Create a mock enrichment results DataFrame.

    Returns a pandas DataFrame with enrichment analysis results
    from g:Profiler, including GO terms and KEGG pathways.
    """
    data = {
        'source': ['GO:BP', 'GO:BP', 'GO:MF', 'GO:CC', 'KEGG', 'KEGG'],
        'name': [
            'response to stimulus',
            'cellular metabolic process',
            'protein binding',
            'cytoplasm',
            'MAPK signaling pathway',
            'Cell cycle'
        ],
        'p_value': [1e-10, 1e-8, 1e-5, 1e-4, 0.001, 0.01],
        'term_size': [2000, 3000, 4000, 5000, 500, 400],
        'query_size': [100, 150, 120, 80, 50, 45],
        'intersection_size': [50, 60, 40, 30, 20, 15],
        'precision': [0.5, 0.4, 0.33, 0.375, 0.4, 0.33],
        'recall': [0.025, 0.02, 0.01, 0.006, 0.04, 0.0375],
        'term_id': ['GO:0050896', 'GO:0044237', 'GO:0005515', 'GO:0005737',
                   'KEGG:hsa04010', 'KEGG:hsa04110'],
        'effective_domain_size': [20000, 20000, 20000, 20000, 10000, 10000]
    }

    return pd.DataFrame(data)


@pytest.fixture
def mock_fastqc_data_content():
    """
    Create a mock FastQC data file content string.

    Returns the string content of a fastqc_data.txt file.
    """
    return """##FastQC	0.11.9
>>Basic Statistics	pass
#Measure	Value
Filename	sample.fastq.gz
File type	Conventional FASTQ
Encoding	Sanger / Illumina 1.9
Total Sequences	100000
Total Bases	2000000
Sequences flagged as poor quality	0
Sequence length	20-25
%GC	45
>>Per base sequence quality	pass
#Base	Mean	Median	Lower Quartile	Upper Quartile	10th Percentile	90th Percentile
1	30	31	29	32	28	34
2	29	30	28	31	27	33
>>Sequence Length Distribution	pass
#Length	Count
20	10000
21	15000
22	25000
23	20000
24	20000
25	10000
>>GC distribution	pass
#GC-content	Count
30	100
35	500
40	2000
45	5000
50	10000
55	8000
>>Overrepresented sequences	pass
#Sequence	Count	Percentage	Possible Source
>>Adapter Content	pass
#Position	Illumina Universal Adapter	Illumina Small RNA	Nextera Transposase	SOLID Small RNA	polyA
1	0.0	0.1	0.0	0.0	0.0
>>END_MODULE
"""
