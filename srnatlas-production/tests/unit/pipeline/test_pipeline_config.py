"""
Tests for Snakemake pipeline configuration and structure.

Validates that all pipeline components are correctly structured
without needing Snakemake installed.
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
ENVS_DIR = PIPELINE_DIR / "envs"


class TestSnakefileExists:
    """Verify all pipeline files exist."""

    def test_snakefile_exists(self):
        assert (PIPELINE_DIR / "Snakefile").exists()

    def test_example_config_exists(self):
        assert (PIPELINE_DIR / "example_config.yaml").exists()

    @pytest.mark.parametrize("rule_file", [
        "qc.smk", "trimming.smk", "alignment.smk", "post_align_qc.smk",
        "counting.smk", "de.smk", "enrichment.smk", "targets.smk",
        "isomirs.smk", "novel_mirna.smk", "report.smk",
    ])
    def test_rule_files_exist(self, rule_file):
        assert (RULES_DIR / rule_file).exists(), f"Missing rule file: {rule_file}"

    @pytest.mark.parametrize("script_file", [
        "run_qc.py", "run_trimming.py", "run_alignment.py",
        "run_post_align_qc.py", "run_counting.py", "run_de.py",
        "run_enrichment.py", "run_targets.py", "run_isomirs.py",
        "run_novel_mirna.py", "run_report.py",
    ])
    def test_script_files_exist(self, script_file):
        assert (SCRIPTS_DIR / script_file).exists(), f"Missing script: {script_file}"

    @pytest.mark.parametrize("env_file", [
        "alignment.yaml", "trimming.yaml", "deseq2.yaml",
        "qc.yaml", "targets.yaml", "base.yaml",
    ])
    def test_conda_env_files_exist(self, env_file):
        assert (ENVS_DIR / env_file).exists(), f"Missing env: {env_file}"


class TestExampleConfig:
    """Verify example config is valid and complete."""

    @pytest.fixture
    def config(self):
        with open(PIPELINE_DIR / "example_config.yaml") as f:
            return yaml.safe_load(f)

    def test_has_job_id(self, config):
        assert "job_id" in config
        assert isinstance(config["job_id"], str)

    def test_has_samples(self, config):
        assert "samples" in config
        assert isinstance(config["samples"], dict)
        assert len(config["samples"]) > 0

    def test_has_reference(self, config):
        assert "reference" in config
        ref = config["reference"]
        assert "genome_path" in ref
        assert "index_prefix" in ref

    def test_has_output_dir(self, config):
        assert "output_dir" in config

    def test_has_steps(self, config):
        assert "steps" in config
        steps = config["steps"]
        assert isinstance(steps, list)
        # Must include core steps
        for step in ["qc", "alignment", "counting"]:
            assert step in steps, f"Missing required step: {step}"

    def test_has_settings(self, config):
        assert "settings" in config
        settings = config["settings"]
        assert "alignment" in settings
        assert "trimming" in settings
        assert "counting" in settings
        assert "deseq" in settings

    def test_alignment_settings(self, config):
        align = config["settings"]["alignment"]
        assert "mismatches" in align
        assert 0 <= align["mismatches"] <= 3
        assert "max_alignments" in align
        assert align["max_alignments"] >= 1

    def test_trimming_settings(self, config):
        trim = config["settings"]["trimming"]
        assert "adapter_3" in trim
        assert len(trim["adapter_3"]) > 0
        assert "min_length" in trim
        assert "max_length" in trim
        assert trim["min_length"] < trim["max_length"]


class TestRuleFileStructure:
    """Verify rule files contain required Snakemake directives."""

    @pytest.mark.parametrize("rule_file,expected_rule", [
        ("qc.smk", "rule qc:"),
        ("trimming.smk", "rule trimming:"),
        ("alignment.smk", "rule alignment:"),
        ("counting.smk", "rule counting:"),
        ("de.smk", "rule de:"),
        ("enrichment.smk", "rule enrichment:"),
        ("targets.smk", "rule targets:"),
        ("isomirs.smk", "rule isomirs:"),
        ("novel_mirna.smk", "rule novel_mirna:"),
        ("report.smk", "rule report:"),
    ])
    def test_rule_has_rule_definition(self, rule_file, expected_rule):
        content = (RULES_DIR / rule_file).read_text()
        assert expected_rule in content

    @pytest.mark.parametrize("rule_file", [
        "qc.smk", "trimming.smk", "alignment.smk", "counting.smk",
        "de.smk", "enrichment.smk", "targets.smk", "isomirs.smk",
        "novel_mirna.smk", "report.smk",
    ])
    def test_rule_has_input(self, rule_file):
        content = (RULES_DIR / rule_file).read_text()
        assert "input:" in content

    @pytest.mark.parametrize("rule_file", [
        "qc.smk", "trimming.smk", "alignment.smk", "counting.smk",
        "de.smk", "enrichment.smk", "targets.smk", "isomirs.smk",
        "novel_mirna.smk", "report.smk",
    ])
    def test_rule_has_output(self, rule_file):
        content = (RULES_DIR / rule_file).read_text()
        assert "output:" in content

    @pytest.mark.parametrize("rule_file", [
        "qc.smk", "trimming.smk", "alignment.smk", "counting.smk",
        "de.smk", "enrichment.smk", "targets.smk", "isomirs.smk",
        "novel_mirna.smk", "report.smk",
    ])
    def test_rule_has_script(self, rule_file):
        content = (RULES_DIR / rule_file).read_text()
        assert "script:" in content

    @pytest.mark.parametrize("rule_file", [
        "qc.smk", "trimming.smk", "alignment.smk", "counting.smk",
        "de.smk", "enrichment.smk", "targets.smk", "isomirs.smk",
        "novel_mirna.smk", "report.smk",
    ])
    def test_rule_has_log(self, rule_file):
        content = (RULES_DIR / rule_file).read_text()
        assert "log:" in content


class TestScriptImports:
    """Verify scripts import from the correct core modules."""

    @pytest.mark.parametrize("script,expected_import", [
        ("run_qc.py", "from core.qc import"),
        ("run_trimming.py", "from core.trimming import"),
        ("run_alignment.py", "from core.alignment import"),
        ("run_post_align_qc.py", "from core.post_align_qc import"),
        ("run_counting.py", "from core.counting import"),
        ("run_de.py", "from core.differential import"),
        ("run_enrichment.py", "from core.enrichment import"),
        ("run_targets.py", "from core.targets import"),
        ("run_isomirs.py", "from core.isomirs import"),
        ("run_novel_mirna.py", "from core.novel_mirna import"),
        ("run_report.py", "from core.reports import"),
    ])
    def test_script_imports_core_module(self, script, expected_import):
        content = (SCRIPTS_DIR / script).read_text()
        assert expected_import in content

    @pytest.mark.parametrize("script", [
        "run_qc.py", "run_trimming.py", "run_alignment.py",
        "run_post_align_qc.py", "run_counting.py", "run_de.py",
        "run_enrichment.py", "run_targets.py", "run_isomirs.py",
        "run_novel_mirna.py", "run_report.py",
    ])
    def test_script_has_logging(self, script):
        content = (SCRIPTS_DIR / script).read_text()
        assert "logging" in content
        assert "snakemake.log" in content

    @pytest.mark.parametrize("script", [
        "run_qc.py", "run_trimming.py", "run_alignment.py",
        "run_post_align_qc.py", "run_counting.py", "run_de.py",
        "run_enrichment.py", "run_targets.py", "run_isomirs.py",
        "run_novel_mirna.py", "run_report.py",
    ])
    def test_script_has_error_handling(self, script):
        content = (SCRIPTS_DIR / script).read_text()
        assert "except" in content

    @pytest.mark.parametrize("script", [
        "run_qc.py", "run_trimming.py", "run_alignment.py",
        "run_post_align_qc.py", "run_counting.py", "run_de.py",
        "run_enrichment.py", "run_targets.py", "run_isomirs.py",
        "run_novel_mirna.py", "run_report.py",
    ])
    def test_script_uses_snakemake_object(self, script):
        content = (SCRIPTS_DIR / script).read_text()
        assert "snakemake.input" in content or "snakemake.output" in content


class TestCondaEnvironments:
    """Verify conda environment files are valid YAML with required fields."""

    @pytest.mark.parametrize("env_file", [
        "alignment.yaml", "trimming.yaml", "deseq2.yaml",
        "qc.yaml", "targets.yaml", "base.yaml",
    ])
    def test_env_has_channels(self, env_file):
        with open(ENVS_DIR / env_file) as f:
            env = yaml.safe_load(f)
        assert "channels" in env
        assert isinstance(env["channels"], list)

    @pytest.mark.parametrize("env_file", [
        "alignment.yaml", "trimming.yaml", "deseq2.yaml",
        "qc.yaml", "targets.yaml", "base.yaml",
    ])
    def test_env_has_dependencies(self, env_file):
        with open(ENVS_DIR / env_file) as f:
            env = yaml.safe_load(f)
        assert "dependencies" in env
        assert isinstance(env["dependencies"], list)
        assert len(env["dependencies"]) > 0

    def test_alignment_env_has_bowtie(self):
        with open(ENVS_DIR / "alignment.yaml") as f:
            env = yaml.safe_load(f)
        deps_str = str(env["dependencies"])
        assert "bowtie" in deps_str
        assert "samtools" in deps_str

    def test_trimming_env_has_cutadapt(self):
        with open(ENVS_DIR / "trimming.yaml") as f:
            env = yaml.safe_load(f)
        deps_str = str(env["dependencies"])
        assert "cutadapt" in deps_str


class TestPipelineTaskConfig:
    """Verify the Celery pipeline task builds correct configs."""

    def test_pipeline_rules_match_rule_files(self):
        """Ensure PIPELINE_RULES in the task matches the rule files."""
        from workers.tasks.pipeline import PIPELINE_RULES

        rule_files = [f.stem for f in RULES_DIR.glob("*.smk")]
        for rule in PIPELINE_RULES:
            assert rule in rule_files, f"Rule '{rule}' in PIPELINE_RULES but no {rule}.smk"

    def test_build_snakemake_config_function_exists(self):
        from workers.tasks.pipeline import _build_snakemake_config
        assert callable(_build_snakemake_config)

    def test_register_rule_results_function_exists(self):
        from workers.tasks.pipeline import _register_rule_results
        assert callable(_register_rule_results)

    def test_snakemake_log_patterns_compile(self):
        from workers.tasks.pipeline import (
            RULE_START_PATTERN,
            RULE_FINISH_PATTERN,
            ERROR_PATTERN,
        )
        # Test patterns match expected Snakemake output
        assert RULE_START_PATTERN.search("rule alignment:")
        assert ERROR_PATTERN.search("Error in rule counting")


class TestBuildSnakemakeConfig:
    """Test _build_snakemake_config with profile-based and legacy modes."""

    def _make_mock_session(self, samples=None, references=None, profile=None, steps=None):
        """Helper to create a mock DB session."""
        from unittest.mock import MagicMock
        session = MagicMock()

        # Mock Sample query
        sample_results = samples or []
        session.query.return_value.filter.return_value.all.return_value = sample_results

        # Track query types for chained calls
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
                # For reference lookups, need to return correct ref per ID
                if references:
                    def ref_filter(condition):
                        for ref in references:
                            return MagicMock(first=MagicMock(return_value=ref))
                        return MagicMock(first=MagicMock(return_value=None))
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
        # Should NOT have alignment_steps since no profile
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
        # Should have backward compat logic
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
        assert "step_idx" in content or "step_id" in content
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
        assert "step_summary" in content or "step_results" in content
        assert "json.dump" in content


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
        assert "multi_step" in content or "multi-step" in content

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
        # Feature IDs should be prefixed to avoid cross-step collisions
        assert "step_id" in content
        assert "fid" in content or "feature" in content

    def test_counting_script_falls_back_to_legacy(self):
        """run_counting.py should fall back to legacy mode without alignment_steps."""
        content = (SCRIPTS_DIR / "run_counting.py").read_text()
        assert "legacy" in content.lower() or "LEGACY" in content
        assert "process_bam_files" in content

    def test_counting_script_saves_summary(self):
        """run_counting.py should save counting_summary.json."""
        content = (SCRIPTS_DIR / "run_counting.py").read_text()
        assert "counting_summary.json" in content
        assert "json.dump" in content
