"""
Tests for the sequential multi-reference alignment engine.

Tests the pipeline config builder (_build_snakemake_config),
alignment rule structure, counting rule structure, and backward
compatibility with legacy single-reference mode.
"""

import json
import os
import sys
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
import yaml

# Add project root to path
PROJECT_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PROJECT_ROOT))

PIPELINE_DIR = PROJECT_ROOT / "pipeline"
RULES_DIR = PIPELINE_DIR / "rules"
SCRIPTS_DIR = PIPELINE_DIR / "scripts"


class TestBuildSnakemakeConfig:
    """Test _build_snakemake_config with profile-based and legacy modes."""

    def _make_mock_session(self, samples=None, references=None, profile=None, steps=None):
        """Helper to create a mock DB session."""
        session = MagicMock()
        sample_results = samples or []

        def mock_query(model):
            mock_q = MagicMock()
            model_name = model.__name__ if hasattr(model, '__name__') else str(model)

            if model_name == 'Sample':
                mock_q.filter.return_value.all.return_value = sample_results
            elif model_name == 'OrganismReferenceProfile':
                mock_q.filter.return_value.first.return_value = profile
            elif model_name == 'AlignmentStep':
                mock_q.filter.return_value.order_by.return_value.all.return_value = steps or []
            elif model_name == 'Reference':
                if references:
                    def ref_filter(condition):
                        mock_result = MagicMock()
                        mock_result.first.return_value = references[0] if references else None
                        return mock_result
                    mock_q.filter.side_effect = ref_filter
                else:
                    mock_q.filter.return_value.first.return_value = None
            return mock_q

        session.query.side_effect = mock_query
        return session

    def test_legacy_reference_mode(self):
        """Config builder should use legacy reference when no profile_id."""
        from workers.tasks.pipeline import _build_snakemake_config

        session = self._make_mock_session()
        job = MagicMock()
        job.id = "test-job-id"

        pipeline_config = {
            "reference": {
                "genome_path": "/data/ref/genome.fa",
                "index_prefix": "/data/ref/genome",
                "annotation_path": "/data/ref/annotation.gff3",
            },
            "samples": {"sample1": "/data/s1.fq"},
        }

        config = _build_snakemake_config(
            job_id="test-job-id",
            job_dir=Path("/tmp/test"),
            pipeline_config=pipeline_config,
            session=session,
            job=job,
        )

        assert "reference" in config
        assert config["reference"]["genome_path"] == "/data/ref/genome.fa"
        # Should NOT have alignment_steps since no profile or explicit steps
        assert "alignment_steps" not in config

    def test_alignment_steps_from_pipeline_config(self):
        """Config builder should pass through alignment_steps from pipeline_config."""
        from workers.tasks.pipeline import _build_snakemake_config

        session = self._make_mock_session()
        job = MagicMock()
        job.id = "test-job-id"

        test_steps = [
            {
                "step_id": "contaminant",
                "priority": 0,
                "index_prefix": "/data/ref/contaminant",
                "mode": "subtract",
                "mismatches": 0,
            },
            {
                "step_id": "mirna_mature",
                "priority": 10,
                "index_prefix": "/data/ref/mature",
                "mode": "subtract_and_count",
                "mismatches": 1,
            },
        ]

        pipeline_config = {
            "alignment_steps": test_steps,
            "samples": {"sample1": "/data/s1.fq"},
        }

        config = _build_snakemake_config(
            job_id="test-job-id",
            job_dir=Path("/tmp/test"),
            pipeline_config=pipeline_config,
            session=session,
            job=job,
        )

        assert "alignment_steps" in config
        assert len(config["alignment_steps"]) == 2
        assert config["alignment_steps"][0]["step_id"] == "contaminant"
        assert config["alignment_steps"][1]["step_id"] == "mirna_mature"

    def test_config_includes_standard_fields(self):
        """Config builder should always include required Snakemake fields."""
        from workers.tasks.pipeline import _build_snakemake_config

        session = self._make_mock_session()
        job = MagicMock()
        job.id = "test-job-id"

        pipeline_config = {
            "reference": {"genome_path": "/ref.fa", "index_prefix": "/ref"},
            "samples": {"s1": "/s1.fq"},
            "organism": "athaliana",
        }

        config = _build_snakemake_config(
            job_id="test-job",
            job_dir=Path("/tmp/test"),
            pipeline_config=pipeline_config,
            session=session,
            job=job,
        )

        assert config["job_id"] == "test-job"
        assert config["output_dir"] == "/tmp/test"
        assert config["organism"] == "athaliana"
        assert "steps" in config
        assert "settings" in config

    def test_empty_config_has_no_alignment_steps_or_reference(self):
        """Config builder handles missing reference gracefully."""
        from workers.tasks.pipeline import _build_snakemake_config

        session = self._make_mock_session()
        job = MagicMock()
        job.id = "test-job-id"

        pipeline_config = {
            "samples": {"s1": "/s1.fq"},
        }

        config = _build_snakemake_config(
            job_id="test-job",
            job_dir=Path("/tmp/test"),
            pipeline_config=pipeline_config,
            session=session,
            job=job,
        )

        # Neither should be present
        assert "alignment_steps" not in config
        assert "reference" not in config

    def test_alignment_steps_take_precedence_over_reference(self):
        """When both alignment_steps and reference are in config, steps win."""
        from workers.tasks.pipeline import _build_snakemake_config

        session = self._make_mock_session()
        job = MagicMock()
        job.id = "test-job-id"

        pipeline_config = {
            "alignment_steps": [
                {"step_id": "test", "priority": 0, "index_prefix": "/idx", "mode": "subtract"},
            ],
            "reference": {"genome_path": "/ref.fa", "index_prefix": "/ref"},
            "samples": {"s1": "/s1.fq"},
        }

        config = _build_snakemake_config(
            job_id="test-job",
            job_dir=Path("/tmp/test"),
            pipeline_config=pipeline_config,
            session=session,
            job=job,
        )

        # alignment_steps present means legacy reference is not added
        assert "alignment_steps" in config
        assert len(config["alignment_steps"]) == 1
        # reference key should NOT be present
        assert "reference" not in config


class TestSnakefileAlignmentSteps:
    """Verify the Snakefile handles ALIGNMENT_STEPS correctly."""

    def test_snakefile_references_alignment_steps(self):
        """Snakefile should load alignment_steps from config."""
        content = (PIPELINE_DIR / "Snakefile").read_text()
        assert "ALIGNMENT_STEPS" in content
        assert 'alignment_steps' in content

    def test_snakefile_has_backward_compat(self):
        """Snakefile should convert legacy REFERENCE to alignment_steps."""
        content = (PIPELINE_DIR / "Snakefile").read_text()
        assert "REFERENCE" in content
        assert "not ALIGNMENT_STEPS and REFERENCE" in content

    def test_snakefile_validates_alignment_config(self):
        """Snakefile should validate alignment config when alignment is enabled."""
        content = (PIPELINE_DIR / "Snakefile").read_text()
        assert "alignment" in content
        assert "ALIGNMENT_STEPS" in content


class TestAlignmentRuleStructure:
    """Verify the alignment rule passes alignment_steps."""

    def test_alignment_rule_passes_alignment_steps(self):
        """Alignment rule should pass ALIGNMENT_STEPS to script."""
        content = (RULES_DIR / "alignment.smk").read_text()
        assert "alignment_steps=ALIGNMENT_STEPS" in content

    def test_alignment_rule_has_unaligned_output(self):
        """Alignment rule should produce unaligned reads output."""
        content = (RULES_DIR / "alignment.smk").read_text()
        assert "unaligned" in content

    def test_alignment_script_has_sequential_loop(self):
        """run_alignment.py should iterate over alignment steps."""
        content = (SCRIPTS_DIR / "run_alignment.py").read_text()
        assert "alignment_steps" in content
        assert "step_id" in content
        assert "mode" in content

    def test_alignment_script_supports_two_pass(self):
        """run_alignment.py should support strict/loose two-pass strategy."""
        content = (SCRIPTS_DIR / "run_alignment.py").read_text()
        assert "pass_label" in content
        assert "strict" in content
        assert "require_strict_hit" in content

    def test_alignment_script_tracks_step_results(self):
        """run_alignment.py should save per-step summary JSON."""
        content = (SCRIPTS_DIR / "run_alignment.py").read_text()
        assert "step_results" in content
        assert "json.dump" in content

    def test_alignment_script_handles_modes(self):
        """run_alignment.py should handle subtract, count_only, subtract_and_count."""
        content = (SCRIPTS_DIR / "run_alignment.py").read_text()
        assert "subtract" in content
        assert "count_only" in content
        assert "subtract_and_count" in content

    def test_alignment_script_merges_bams(self):
        """run_alignment.py should merge BAMs from count-producing steps."""
        content = (SCRIPTS_DIR / "run_alignment.py").read_text()
        assert "_merge_bams" in content
        assert "count_bam_files" in content

    def test_alignment_script_creates_empty_bam(self):
        """run_alignment.py should handle case with no count-producing steps."""
        content = (SCRIPTS_DIR / "run_alignment.py").read_text()
        assert "_create_empty_bam" in content


class TestCountingRuleStructure:
    """Verify the counting rule handles multi-step counting."""

    def test_counting_rule_receives_alignment_steps(self):
        """Counting rule should receive ALIGNMENT_STEPS param."""
        content = (RULES_DIR / "counting.smk").read_text()
        assert "alignment_steps=ALIGNMENT_STEPS" in content

    def test_counting_script_supports_multi_step_mode(self):
        """run_counting.py should handle multi-step counting."""
        content = (SCRIPTS_DIR / "run_counting.py").read_text()
        assert "alignment_steps" in content
        assert "multi_step" in content

    def test_counting_script_supports_counting_strategies(self):
        """run_counting.py should support per_entry, coordinate, cluster strategies."""
        content = (SCRIPTS_DIR / "run_counting.py").read_text()
        assert "per_entry" in content
        assert "coordinate" in content
        assert "cluster" in content
        assert "counting_strategy" in content

    def test_counting_script_prefixes_feature_ids(self):
        """run_counting.py should prefix feature IDs with step_id."""
        content = (SCRIPTS_DIR / "run_counting.py").read_text()
        assert "step_id" in content
        # Check for the prefix pattern: step_id:feature_id
        assert "f\"{step_id}:{fid}\"" in content

    def test_counting_script_falls_back_to_legacy(self):
        """run_counting.py should fall back to legacy mode without alignment_steps."""
        content = (SCRIPTS_DIR / "run_counting.py").read_text()
        assert "legacy" in content.lower()
        assert "process_bam_files" in content

    def test_counting_script_saves_summary(self):
        """run_counting.py should save counting_summary.json."""
        content = (SCRIPTS_DIR / "run_counting.py").read_text()
        assert "counting_summary.json" in content
        assert "json.dump" in content

    def test_counting_script_skips_none_strategy(self):
        """run_counting.py should skip steps with counting_strategy='none'."""
        content = (SCRIPTS_DIR / "run_counting.py").read_text()
        assert "\"none\"" in content
        assert "counting_strategy" in content

    def test_counting_script_reads_step_summary(self):
        """run_counting.py should read step_summary.json for step BAMs."""
        content = (SCRIPTS_DIR / "run_counting.py").read_text()
        assert "step_summary.json" in content
        assert "produces_counts" in content


class TestExampleConfigMultiRef:
    """Verify example config documents both single-ref and multi-ref modes."""

    def test_example_config_has_legacy_reference(self):
        """Example config should still have the legacy 'reference' section."""
        with open(PIPELINE_DIR / "example_config.yaml") as f:
            config = yaml.safe_load(f)
        assert "reference" in config
        assert "genome_path" in config["reference"]

    def test_example_config_documents_alignment_steps(self):
        """Example config should document alignment_steps format in comments."""
        content = (PIPELINE_DIR / "example_config.yaml").read_text()
        assert "alignment_steps" in content
        assert "step_id" in content
        assert "contaminant" in content
        assert "mirna_mature" in content or "mirna_mature_strict" in content
