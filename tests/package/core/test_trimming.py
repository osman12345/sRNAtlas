"""
Unit tests for trimming module (trimming.py).

Tests cutadapt functionality with mocked subprocess calls.
"""

from pathlib import Path
from unittest import mock

import pandas as pd
import pytest

from srnatlas.core import trimming


class TestCheckCutadaptInstalled:
    """Tests for check_cutadapt_installed function."""

    @mock.patch('subprocess.run')
    def test_check_cutadapt_installed_success(self, mock_run):
        """Test successful cutadapt detection."""
        mock_run.return_value = mock.Mock(returncode=0, stdout='cutadapt 3.7\n')

        installed, version = trimming.check_cutadapt_installed()

        assert installed is True
        assert 'cutadapt' in version.lower()

    @mock.patch('subprocess.run')
    def test_check_cutadapt_installed_not_found(self, mock_run):
        """Test when cutadapt is not installed."""
        mock_run.side_effect = FileNotFoundError()

        installed, version = trimming.check_cutadapt_installed()

        assert installed is False
        assert 'installed' in version.lower()

    @mock.patch('subprocess.run')
    def test_check_cutadapt_installed_returns_tuple(self, mock_run):
        """Test that function returns a tuple."""
        mock_run.return_value = mock.Mock(returncode=0, stdout='version\n')

        result = trimming.check_cutadapt_installed()

        assert isinstance(result, tuple)
        assert len(result) == 2


class TestParseCutadaptOutput:
    """Tests for parse_cutadapt_output function."""

    def test_parse_cutadapt_output_success(self, mock_cutadapt_output):
        """Test parsing of cutadapt output."""
        result = trimming.parse_cutadapt_output(mock_cutadapt_output)

        assert result['total_reads'] == 100000
        assert result['reads_with_adapter'] == 75000
        assert result['reads_written'] == 90000
        assert result['reads_too_short'] == 8000

    def test_parse_cutadapt_output_percentages(self, mock_cutadapt_output):
        """Test calculation of adapter and pass rates."""
        result = trimming.parse_cutadapt_output(mock_cutadapt_output)

        assert 'adapter_rate' in result
        assert 'pass_rate' in result
        assert result['adapter_rate'] == 75.0
        assert result['pass_rate'] == 90.0

    def test_parse_cutadapt_output_empty(self):
        """Test handling of empty output."""
        result = trimming.parse_cutadapt_output("")

        assert result['total_reads'] == 0
        assert result['adapter_rate'] == 0.0

    def test_parse_cutadapt_output_bp_stats(self, mock_cutadapt_output):
        """Test basepair statistics parsing."""
        result = trimming.parse_cutadapt_output(mock_cutadapt_output)

        assert result['total_bp_input'] == 2000000
        assert result['total_bp_output'] == 1700000

    def test_parse_cutadapt_output_all_fields(self, mock_cutadapt_output):
        """Test that all expected fields are present."""
        result = trimming.parse_cutadapt_output(mock_cutadapt_output)

        expected_fields = [
            'total_reads', 'reads_with_adapter', 'reads_written',
            'reads_too_short', 'reads_too_long', 'adapter_rate', 'pass_rate'
        ]

        for field in expected_fields:
            assert field in result


class TestRunCutadapt:
    """Tests for run_cutadapt function."""

    def test_run_cutadapt_missing_input_file(self, temp_output_dir):
        """Test handling of missing input file."""
        result = trimming.run_cutadapt(
            temp_output_dir / 'nonexistent.fastq',
            temp_output_dir / 'output.fastq',
            adapter_3='AGATCGGAAGAG'
        )

        assert result['status'] == 'error'
        assert 'not found' in result['error'].lower()

    def test_run_cutadapt_empty_input_file(self, temp_output_dir):
        """Test handling of empty input file."""
        input_file = temp_output_dir / 'empty.fastq'
        input_file.write_bytes(b'')

        result = trimming.run_cutadapt(
            input_file,
            temp_output_dir / 'output.fastq',
            adapter_3='AGATCGGAAGAG'
        )

        assert result['status'] == 'error'
        assert 'empty' in result['error'].lower()

    def test_run_cutadapt_no_adapter(self, temp_output_dir, tmp_fastq_file):
        """Test handling of missing adapter sequence."""
        result = trimming.run_cutadapt(
            tmp_fastq_file,
            temp_output_dir / 'output.fastq',
            adapter_3=None
        )

        assert result['status'] == 'error'
        assert 'adapter' in result['error'].lower()

    def test_run_cutadapt_invalid_length_params(self, temp_output_dir, tmp_fastq_file):
        """Test handling of invalid min/max length."""
        result = trimming.run_cutadapt(
            tmp_fastq_file,
            temp_output_dir / 'output.fastq',
            adapter_3='AGATCGGAAGAG',
            min_length=40,
            max_length=30
        )

        assert result['status'] == 'error'
        assert 'exceed' in result['error'].lower()

    @mock.patch('subprocess.run')
    def test_run_cutadapt_success(self, mock_run, temp_output_dir, tmp_fastq_file, mock_cutadapt_output):
        """Test successful cutadapt execution."""
        output_file = temp_output_dir / 'output.fastq'

        mock_run.return_value = mock.Mock(
            returncode=0,
            stderr=mock_cutadapt_output,
            stdout=''
        )

        result = trimming.run_cutadapt(
            tmp_fastq_file,
            output_file,
            adapter_3='AGATCGGAAGAG'
        )

        assert result['status'] == 'success'
        assert result['total_reads'] == 100000
        assert result['reads_written'] == 90000

    @mock.patch('subprocess.run')
    def test_run_cutadapt_command_failure(self, mock_run, temp_output_dir, tmp_fastq_file):
        """Test handling of cutadapt command failure."""
        mock_run.return_value = mock.Mock(
            returncode=1,
            stderr='Error: Invalid parameter',
            stdout=''
        )

        result = trimming.run_cutadapt(
            tmp_fastq_file,
            temp_output_dir / 'output.fastq',
            adapter_3='AGATCGGAAGAG'
        )

        assert result['status'] == 'error'
        assert 'Error' in result['error']


class TestBatchTrimFiles:
    """Tests for batch_trim_files function."""

    @mock.patch('srnatlas.core.trimming.run_cutadapt')
    def test_batch_trim_files_success(self, mock_cutadapt, temp_output_dir):
        """Test successful batch trimming."""
        # Create dummy input files
        input_files = []
        for i in range(3):
            fastq = temp_output_dir / f'sample_{i}.fastq'
            fastq.write_text('@read\nACGT\n+\nIIII\n')
            input_files.append(fastq)

        # Mock cutadapt results
        mock_cutadapt.return_value = {
            'status': 'success',
            'total_reads': 1000,
            'reads_written': 900,
            'reads_with_adapter': 800,
            'adapter_rate': 80.0,
            'pass_rate': 90.0
        }

        output_files, stats_df = trimming.batch_trim_files(
            input_files,
            temp_output_dir,
            adapter_3='AGATCGGAAGAG'
        )

        assert isinstance(stats_df, pd.DataFrame)
        assert len(stats_df) == 3

    @mock.patch('srnatlas.core.trimming.run_cutadapt')
    def test_batch_trim_files_with_progress(self, mock_cutadapt, temp_output_dir):
        """Test batch trimming with progress callback."""
        fastq = temp_output_dir / 'sample.fastq'
        fastq.write_text('@read\nACGT\n+\nIIII\n')

        mock_cutadapt.return_value = {
            'status': 'success',
            'total_reads': 1000,
            'reads_written': 900
        }

        progress_calls = []

        def progress_callback(progress, message):
            progress_calls.append((progress, message))

        output_files, stats_df = trimming.batch_trim_files(
            [fastq],
            temp_output_dir,
            adapter_3='AGATCGGAAGAG',
            progress_callback=progress_callback
        )

        # Should have progress updates
        assert len(progress_calls) >= 1

    @mock.patch('srnatlas.core.trimming.run_cutadapt')
    def test_batch_trim_files_output_dir_creation(self, mock_cutadapt, temp_output_dir):
        """Test that output directory is created if missing."""
        fastq = temp_output_dir / 'sample.fastq'
        fastq.write_text('@read\nACGT\n+\nIIII\n')

        output_dir = temp_output_dir / 'output' / 'subdir'

        mock_cutadapt.return_value = {
            'status': 'success',
            'total_reads': 100,
            'reads_written': 90
        }

        output_files, stats_df = trimming.batch_trim_files(
            [fastq],
            output_dir,
            adapter_3='AGATCGGAAGAG'
        )

        assert output_dir.exists()

    @mock.patch('srnatlas.core.trimming.run_cutadapt')
    def test_batch_trim_files_stats_dataframe(self, mock_cutadapt, temp_output_dir):
        """Test that stats dataframe has expected structure."""
        fastq = temp_output_dir / 'sample.fastq'
        fastq.write_text('@read\nACGT\n+\nIIII\n')

        mock_cutadapt.return_value = {
            'status': 'success',
            'total_reads': 1000,
            'reads_written': 900,
            'reads_with_adapter': 800
        }

        output_files, stats_df = trimming.batch_trim_files(
            [fastq],
            temp_output_dir,
            adapter_3='AGATCGGAAGAG'
        )

        assert 'status' in stats_df.columns
        assert 'sample' in stats_df.columns
        assert 'total_reads' in stats_df.columns
        assert 'reads_written' in stats_df.columns
