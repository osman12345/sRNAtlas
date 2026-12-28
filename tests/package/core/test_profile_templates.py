"""
Tests for organism reference profile templates.

Validates built-in template definitions, lookup functions,
and template completeness for all supported organisms.
"""

import sys
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PROJECT_ROOT))

from srnatlas.core.profile_templates import (
    BUILTIN_PROFILES,
    get_template_names,
    get_template_by_name,
    get_templates_for_organism,
    get_supported_organisms,
    get_references_needed,
)


class TestBuiltinProfiles:
    """Test the built-in profile template definitions."""

    def test_profiles_is_a_list(self):
        assert isinstance(BUILTIN_PROFILES, list)
        assert len(BUILTIN_PROFILES) > 0

    def test_all_profiles_have_required_fields(self):
        for profile in BUILTIN_PROFILES:
            assert "name" in profile, f"Profile missing 'name'"
            assert "organism" in profile, f"Profile {profile.get('name')} missing 'organism'"
            assert "description" in profile, f"Profile {profile.get('name')} missing 'description'"
            assert "steps" in profile, f"Profile {profile.get('name')} missing 'steps'"
            assert "references_needed" in profile, f"Profile {profile.get('name')} missing 'references_needed'"

    def test_all_profiles_have_unique_names(self):
        names = [p["name"] for p in BUILTIN_PROFILES]
        assert len(names) == len(set(names)), f"Duplicate profile names: {names}"

    def test_all_steps_have_required_fields(self):
        required_step_fields = [
            "step_id", "priority", "reference_key", "mode",
            "counting_strategy", "mismatches", "max_alignments",
            "best_mode", "strata",
        ]
        for profile in BUILTIN_PROFILES:
            for step in profile["steps"]:
                for field in required_step_fields:
                    assert field in step, (
                        f"Step '{step.get('step_id')}' in profile "
                        f"'{profile['name']}' missing field '{field}'"
                    )

    def test_steps_have_ordered_priorities(self):
        """Steps within a profile should have monotonically increasing priority."""
        for profile in BUILTIN_PROFILES:
            priorities = [s["priority"] for s in profile["steps"]]
            assert priorities == sorted(priorities), (
                f"Profile '{profile['name']}' steps not ordered by priority: {priorities}"
            )

    def test_steps_have_unique_step_ids(self):
        """Each profile's steps should have unique step_ids."""
        for profile in BUILTIN_PROFILES:
            step_ids = [s["step_id"] for s in profile["steps"]]
            assert len(step_ids) == len(set(step_ids)), (
                f"Profile '{profile['name']}' has duplicate step_ids: {step_ids}"
            )

    def test_valid_modes(self):
        """All step modes should be valid AlignmentStepMode values."""
        valid_modes = {"subtract", "count_only", "subtract_and_count"}
        for profile in BUILTIN_PROFILES:
            for step in profile["steps"]:
                assert step["mode"] in valid_modes, (
                    f"Invalid mode '{step['mode']}' in profile '{profile['name']}', "
                    f"step '{step['step_id']}'"
                )

    def test_valid_counting_strategies(self):
        """All counting strategies should be valid."""
        valid_strategies = {"per_entry", "coordinate", "cluster", "none"}
        for profile in BUILTIN_PROFILES:
            for step in profile["steps"]:
                assert step["counting_strategy"] in valid_strategies, (
                    f"Invalid strategy '{step['counting_strategy']}' in "
                    f"profile '{profile['name']}', step '{step['step_id']}'"
                )

    def test_contaminant_step_is_subtract_only(self):
        """Contaminant steps should use 'subtract' mode and 'none' counting."""
        for profile in BUILTIN_PROFILES:
            for step in profile["steps"]:
                if step["step_id"] == "contaminant":
                    assert step["mode"] == "subtract"
                    assert step["counting_strategy"] == "none"

    def test_genome_step_is_last(self):
        """Genome step (if present) should have highest priority number."""
        for profile in BUILTIN_PROFILES:
            priorities = {s["step_id"]: s["priority"] for s in profile["steps"]}
            if "genome" in priorities:
                max_priority = max(priorities.values())
                assert priorities["genome"] == max_priority, (
                    f"Profile '{profile['name']}': genome priority {priorities['genome']} "
                    f"is not the highest ({max_priority})"
                )

    def test_two_pass_mirna_strategy(self):
        """All profiles should have strict (0mm) and loose (1mm) miRNA passes."""
        for profile in BUILTIN_PROFILES:
            mirna_steps = [s for s in profile["steps"] if "mirna_mature" in s["step_id"]]
            assert len(mirna_steps) >= 2, (
                f"Profile '{profile['name']}' has {len(mirna_steps)} miRNA steps, "
                f"expected at least 2 for two-pass strategy"
            )

            # Find strict and loose
            strict = [s for s in mirna_steps if s.get("pass_label") == "strict"]
            loose = [s for s in mirna_steps if s.get("pass_label") == "loose"]
            assert len(strict) == 1, f"Profile '{profile['name']}' missing strict miRNA pass"
            assert len(loose) == 1, f"Profile '{profile['name']}' missing loose miRNA pass"
            assert strict[0]["mismatches"] == 0
            assert loose[0]["mismatches"] == 1
            assert loose[0].get("require_strict_hit") is True


class TestTemplateLookupFunctions:
    """Test template lookup and query functions."""

    def test_get_template_names(self):
        names = get_template_names()
        assert isinstance(names, list)
        assert "human_standard" in names
        assert "arabidopsis_standard" in names

    def test_get_template_by_name_success(self):
        template = get_template_by_name("human_standard")
        assert template["organism"] == "hsapiens"
        assert len(template["steps"]) > 0

    def test_get_template_by_name_not_found(self):
        with pytest.raises(ValueError, match="No built-in profile"):
            get_template_by_name("nonexistent_template")

    def test_get_templates_for_organism(self):
        templates = get_templates_for_organism("hsapiens")
        assert len(templates) >= 1
        assert all(t["organism"] == "hsapiens" for t in templates)

    def test_get_templates_for_nonexistent_organism(self):
        templates = get_templates_for_organism("unicornus")
        assert templates == []

    def test_get_supported_organisms(self):
        organisms = get_supported_organisms()
        assert isinstance(organisms, list)
        assert "hsapiens" in organisms
        assert "athaliana" in organisms
        assert "mmusculus" in organisms

    def test_get_references_needed(self):
        refs = get_references_needed("human_standard")
        assert isinstance(refs, list)
        assert len(refs) > 0
        # Should need contaminant, mirna, hairpin, ncrna, genome
        ref_types = {r["type"] for r in refs}
        assert "contaminant" in ref_types
        assert "mirna_mature" in ref_types
        assert "genome" in ref_types


class TestPlantProfiles:
    """Test plant-specific profile considerations."""

    def test_arabidopsis_uses_pmiren(self):
        template = get_template_by_name("arabidopsis_standard")
        sources = {r["source"] for r in template["references_needed"]}
        assert "PmiREN" in sources

    def test_rice_uses_pmiren(self):
        template = get_template_by_name("rice_standard")
        sources = {r["source"] for r in template["references_needed"]}
        assert "PmiREN" in sources

    def test_maize_uses_pmiren(self):
        template = get_template_by_name("maize_standard")
        sources = {r["source"] for r in template["references_needed"]}
        assert "PmiREN" in sources


class TestAnimalProfiles:
    """Test animal-specific profile considerations."""

    def test_human_uses_mirbase(self):
        template = get_template_by_name("human_standard")
        sources = {r["source"] for r in template["references_needed"]}
        assert "miRBase" in sources

    def test_drosophila_has_pirna_step(self):
        template = get_template_by_name("drosophila_standard")
        step_ids = [s["step_id"] for s in template["steps"]]
        assert "pirna" in step_ids

    def test_drosophila_pirna_uses_pirbase(self):
        template = get_template_by_name("drosophila_standard")
        sources = {r["source"] for r in template["references_needed"]}
        assert "piRBase" in sources
