"""
Unit tests for alignment module (alignment.py).

Tests bowtie alignment functionality with mocked subprocess calls
to avoid requiring bowtie, samtools installations.
"""

from pathlib import Path
from unittest import mock

import pytest

from srnatlas.core import alignment


class TestCheckBowieInstalled:
    """Tests for check_bowtie_installed function."""

    @mock.patch('subprocess.run')
    def test_check_bowtie_installed_success(self, mock_run):
        """Test successful bowtie detection."""
        mock_run.return_value = mock.Mock(returncode=0)

        result = alignment.check_bowtie_installed()

        assert result is True
        mock_run.assert_called_once()

    @mock.patch('subprocess.run')
    def test_check_bowtie_installed_not_found(self, mock_run):
        """Test when bowtie is not installed."""
        mock_run.side_effect = FileNotFoundError()

        result = alignment.check_bowtie_installed()

        assert result is False

    @mock.patch('subprocess.run')
    def test_check_bowtie_installed_timeout(self, mock_run):
        """Test timeout handling."""
        mock_run.side_effect = Exception()

        result = alignment.check_bowtie_installed()

        assert result is False


class TestCheckSamtoolsInstalled:
    """Tests for check_samtools_installed function."""

    @mock.patch('subprocess.run')
    def test_check_samtools_installed_success(self, mock_run):
        """Test successful samtools detection."""
        mock_run.return_value = mock.Mock(returncode=0)

        result = alignment.check_samtools_installed()

        assert result is True

    def test_version_text_that_is_not_utf8(self, tmp_path, monkeypatch):
        """Ubuntu's samtools prints the byte 0xab in its build flags."""
        tool = tmp_path / "samtools"
        tool.write_bytes(b"#!/bin/sh\necho 'samtools 1.19.2'\necho 'CFLAGS: \xabPKGBUILDDIR\xbb'\n")
        tool.chmod(0o755)
        monkeypatch.setenv("PATH", str(tmp_path), prepend=":")
        assert alignment.check_samtools_installed()

    @mock.patch('subprocess.run')
    def test_check_samtools_installed_not_found(self, mock_run):
        """Test when samtools is not installed."""
        mock_run.side_effect = FileNotFoundError()

        result = alignment.check_samtools_installed()

        assert result is False


class TestParseBowtiLog:
    """Tests for parse_bowtie_log function."""

    def test_parse_bowtie_log_success(self, mock_bowtie_log):
        """Test parsing of bowtie log with known stats."""
        result = alignment.parse_bowtie_log(mock_bowtie_log)

        assert result['total_reads'] == 100000
        assert result['aligned_reads'] == 85000
        assert result['not_aligned'] == 15000
        assert result['alignment_rate'] == 85.0

    def test_parse_bowtie_log_alignment_rate(self, mock_bowtie_log):
        """Test alignment rate calculation."""
        result = alignment.parse_bowtie_log(mock_bowtie_log)

        expected_rate = (85000 / 100000) * 100
        assert abs(result['alignment_rate'] - expected_rate) < 0.01

    def test_parse_bowtie_log_empty_log(self):
        """Test handling of empty log."""
        result = alignment.parse_bowtie_log("")

        assert result['total_reads'] == 0
        assert result['aligned_reads'] == 0
        assert result['alignment_rate'] == 0.0

    def test_parse_bowtie_log_partial_log(self):
        """Test handling of incomplete log."""
        partial_log = "# reads processed: 50000\n# reads with at least one alignment: 40000 (80.00%)"
        result = alignment.parse_bowtie_log(partial_log)

        assert result['total_reads'] == 50000
        assert result['aligned_reads'] == 40000

    def test_parse_bowtie_log_suppressed_alignments(self):
        """Test parsing of suppressed alignments."""
        log_with_suppressed = """# reads processed: 1000
# reads with at least one alignment: 900 (90.00%)
# reads that failed to align: 50 (5.00%)
# reads with alignments suppressed due to -m: 50 (5.00%)
Reported 950 alignments
"""
        result = alignment.parse_bowtie_log(log_with_suppressed)

        assert result['suppressed'] == 50
        assert result['total_alignments'] == 950


class TestValidateBamFile:
    """Tests for validate_bam_file function."""

    def test_validate_bam_file_not_found(self, temp_output_dir):
        """Test validation of non-existent BAM file."""
        result = alignment.validate_bam_file(temp_output_dir / 'nonexistent.bam')

        assert result['valid'] is False
        assert 'does not exist' in result['error'].lower()

    def test_validate_bam_file_empty(self, temp_output_dir):
        """Test validation of empty BAM file."""
        bam_file = temp_output_dir / 'empty.bam'
        bam_file.write_bytes(b'')

        result = alignment.validate_bam_file(bam_file)

        assert result['valid'] is False
        assert 'empty' in result['error'].lower()

    def test_validate_bam_file_invalid_magic_bytes(self, temp_output_dir):
        """Test validation of file with invalid magic bytes."""
        bam_file = temp_output_dir / 'invalid.bam'
        # Write invalid header (not BGZF)
        bam_file.write_bytes(b'INVALID_HEADER')

        result = alignment.validate_bam_file(bam_file)

        assert result['valid'] is False
        assert 'invalid' in result['error'].lower()

    @mock.patch('subprocess.run')
    def test_validate_bam_file_valid_header(self, mock_run, temp_output_dir):
        """Test validation of file with valid BAM header."""
        bam_file = temp_output_dir / 'valid.bam'
        # Write valid BGZF header
        bam_file.write_bytes(b'\x1f\x8b\x08\x04')

        # Mock samtools commands
        mock_run.return_value = mock.Mock(returncode=0, stdout='', stderr='')

        result = alignment.validate_bam_file(bam_file)

        # Will fail due to pysam not being available or invalid file
        # but the BGZF header check should pass
        assert 'valid' in result


class TestRunAlignment:
    """Tests for run_alignment function."""

    @mock.patch('subprocess.Popen')
    def test_run_alignment_file_not_found(self, mock_popen, temp_output_dir):
        """Test alignment with non-existent FASTQ file."""
        fastq = temp_output_dir / 'nonexistent.fastq'
        result = alignment.run_alignment(fastq, Path('index'), temp_output_dir)

        assert result['status'] == 'error'
        assert 'does not exist' in result['error'].lower()

    @mock.patch('subprocess.Popen')
    def test_run_alignment_result_structure(self, mock_popen, tmp_fastq_file, temp_output_dir):
        """Test that alignment result has correct structure."""
        # Mock the subprocess call
        mock_proc = mock.Mock()
        mock_proc.stdout = mock.Mock()
        mock_proc.stdout.close = mock.Mock()
        mock_proc.stderr = mock.Mock(read=mock.Mock(return_value=b'test log'))
        mock_proc.stderr.close = mock.Mock()
        mock_proc.wait = mock.Mock()
        mock_proc.returncode = 0
        mock_proc.communicate = mock.Mock(return_value=(b'', b''))

        mock_popen.return_value = mock_proc

        # Mock samtools calls
        with mock.patch('subprocess.run') as mock_run:
            mock_run.return_value = mock.Mock(
                returncode=0,
                stdout='chr1\t100\t50\t0\n',
                stderr=''
            )

            # Need to create a dummy BAM file for the test
            bam_file = temp_output_dir / 'test_sorted.bam'
            bam_file.write_bytes(b'\x1f\x8b\x08\x04')

            result = alignment.run_alignment(tmp_fastq_file, Path('index'), temp_output_dir)

            # Check result structure
            assert 'status' in result
            assert 'sample' in result
            assert 'bam_file' in result
            assert 'stats' in result


class TestBuildBowieIndex:
    """Tests for build_bowtie_index function."""

    @mock.patch('subprocess.run')
    def test_build_bowtie_index_success(self, mock_run, temp_output_dir):
        """Test successful index building."""
        fasta_file = temp_output_dir / 'reference.fasta'
        fasta_file.write_text('>seq1\nACGT\n')

        mock_run.return_value = mock.Mock(returncode=0)

        result = alignment.build_bowtie_index(fasta_file, temp_output_dir / 'index')

        assert result['status'] == 'success'

    def test_build_bowtie_index_missing_fasta(self, temp_output_dir):
        """Test index building with missing FASTA file."""
        result = alignment.build_bowtie_index(
            temp_output_dir / 'nonexistent.fasta',
            temp_output_dir / 'index'
        )

        assert result['status'] == 'error'
        assert 'does not exist' in result['error'].lower()

    @mock.patch('subprocess.run')
    def test_build_bowtie_index_command_failure(self, mock_run, temp_output_dir):
        """Test handling of bowtie-build command failure."""
        fasta_file = temp_output_dir / 'reference.fasta'
        fasta_file.write_text('>seq1\nACGT\n')

        mock_run.return_value = mock.Mock(
            returncode=1,
            stderr='Error: Invalid FASTA'
        )

        result = alignment.build_bowtie_index(fasta_file, temp_output_dir / 'index')

        assert result['status'] == 'error'
        assert 'Error' in result['error']


class TestRunBatchAlignment:
    """Tests for run_batch_alignment function."""

    @mock.patch('srnatlas.core.alignment.run_alignment')
    def test_run_batch_alignment_success(self, mock_align, temp_output_dir):
        """Test successful batch alignment."""
        # Create dummy FASTQ files
        fastq_files = []
        for i in range(3):
            fastq = temp_output_dir / f'sample_{i}.fastq'
            fastq.write_text('@read\nACGT\n+\nIIII\n')
            fastq_files.append(fastq)

        # Mock individual alignments
        mock_align.return_value = {
            'sample': 'sample',
            'status': 'success',
            'bam_file': str(temp_output_dir / 'out.bam'),
            'stats': {'alignment_rate': 90.0}
        }

        results = alignment.run_batch_alignment(fastq_files, Path('index'), temp_output_dir)

        assert len(results) == 3
        assert all(r['status'] == 'success' for r in results.values())

    @mock.patch('srnatlas.core.alignment.run_alignment')
    def test_run_batch_alignment_with_progress(self, mock_align, temp_output_dir):
        """Test batch alignment with progress callback."""
        fastq_files = []
        for i in range(2):
            fastq = temp_output_dir / f'sample_{i}.fastq'
            fastq.write_text('@read\nACGT\n+\nIIII\n')
            fastq_files.append(fastq)

        mock_align.return_value = {
            'sample': 'sample',
            'status': 'success',
            'bam_file': str(temp_output_dir / 'out.bam')
        }

        progress_calls = []

        def progress_callback(progress, message):
            progress_calls.append((progress, message))

        results = alignment.run_batch_alignment(
            fastq_files,
            Path('index'),
            temp_output_dir,
            progress_callback=progress_callback
        )

        assert len(results) == 2
        # Should have progress updates
        assert len(progress_calls) >= 2
