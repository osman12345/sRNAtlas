"""
Organism Reference Profile Templates

Ships default alignment profiles for common model organisms.
Each profile defines the ordered sequence of alignment steps for
sequential multi-reference small RNA-seq analysis.

Templates are designed around domain best practices:
  - Contaminant filtering first (rRNA, adapter dimers)
  - Strict then loose miRNA matching (miRge-style two-pass)
  - ncRNA annotation (tRNA, snoRNA, rRNA fragments)
  - Genome alignment last (catch-all for unmapped reads)

Plant profiles include 24-nt hc-siRNA considerations and use
PmiREN/sRNAanno as additional miRNA sources.

Usage:
    from srnatlas.core.profile_templates import BUILTIN_PROFILES, seed_builtin_profiles
    # Get template definitions
    templates = BUILTIN_PROFILES
    # Or seed into database
    seed_builtin_profiles(session)
"""

import logging
from typing import Dict, List

logger = logging.getLogger(__name__)


# ───────────────────────────────────────────────────────────────────
#  Template definitions
# ───────────────────────────────────────────────────────────────────
# Each template is a dict with:
#   name: unique profile name
#   organism: organism identifier (matches Reference.organism)
#   description: human-readable description
#   steps: list of alignment step definitions

BUILTIN_PROFILES: List[Dict] = [
    # ── Human (Homo sapiens) ─────────────────────────────────────
    {
        "name": "human_standard",
        "organism": "hsapiens",
        "description": (
            "Standard human small RNA-seq profile. "
            "Contaminant filter → strict miRNA (0mm) → loose miRNA (1mm) "
            "→ hairpin → ncRNA (Rfam) → genome."
        ),
        "references_needed": [
            {"step_ref": "contaminant", "type": "contaminant", "source": "SILVA", "description": "rRNA contaminant sequences"},
            {"step_ref": "mirna_mature", "type": "mirna_mature", "source": "miRBase", "description": "miRBase mature miRNAs (hsa)"},
            {"step_ref": "mirna_hairpin", "type": "mirna_hairpin", "source": "miRBase", "description": "miRBase hairpin precursors (hsa)"},
            {"step_ref": "ncrna", "type": "ncrna", "source": "Rfam", "description": "Rfam ncRNA families (tRNA, snoRNA, etc.)"},
            {"step_ref": "genome", "type": "genome", "source": "Ensembl", "description": "Human genome (GRCh38)"},
        ],
        "steps": [
            {
                "step_id": "contaminant",
                "priority": 0,
                "reference_key": "contaminant",
                "mode": "subtract",
                "counting_strategy": "none",
                "mismatches": 0,
                "max_alignments": 1,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "mirna_mature_strict",
                "priority": 10,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 0,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "strict",
            },
            {
                "step_id": "mirna_mature_loose",
                "priority": 11,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "loose",
                "require_strict_hit": True,
            },
            {
                "step_id": "mirna_hairpin",
                "priority": 20,
                "reference_key": "mirna_hairpin",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "ncrna",
                "priority": 30,
                "reference_key": "ncrna",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "genome",
                "priority": 100,
                "reference_key": "genome",
                "mode": "count_only",
                "counting_strategy": "coordinate",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
        ],
    },

    # ── Mouse (Mus musculus) ─────────────────────────────────────
    {
        "name": "mouse_standard",
        "organism": "mmusculus",
        "description": (
            "Standard mouse small RNA-seq profile. "
            "Contaminant filter → strict miRNA (0mm) → loose miRNA (1mm) "
            "→ hairpin → ncRNA (Rfam) → genome."
        ),
        "references_needed": [
            {"step_ref": "contaminant", "type": "contaminant", "source": "SILVA", "description": "rRNA contaminant sequences"},
            {"step_ref": "mirna_mature", "type": "mirna_mature", "source": "miRBase", "description": "miRBase mature miRNAs (mmu)"},
            {"step_ref": "mirna_hairpin", "type": "mirna_hairpin", "source": "miRBase", "description": "miRBase hairpin precursors (mmu)"},
            {"step_ref": "ncrna", "type": "ncrna", "source": "Rfam", "description": "Rfam ncRNA families"},
            {"step_ref": "genome", "type": "genome", "source": "Ensembl", "description": "Mouse genome (GRCm39)"},
        ],
        "steps": [
            {
                "step_id": "contaminant",
                "priority": 0,
                "reference_key": "contaminant",
                "mode": "subtract",
                "counting_strategy": "none",
                "mismatches": 0,
                "max_alignments": 1,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "mirna_mature_strict",
                "priority": 10,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 0,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "strict",
            },
            {
                "step_id": "mirna_mature_loose",
                "priority": 11,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "loose",
                "require_strict_hit": True,
            },
            {
                "step_id": "mirna_hairpin",
                "priority": 20,
                "reference_key": "mirna_hairpin",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "ncrna",
                "priority": 30,
                "reference_key": "ncrna",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "genome",
                "priority": 100,
                "reference_key": "genome",
                "mode": "count_only",
                "counting_strategy": "coordinate",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
        ],
    },

    # ── Arabidopsis thaliana (model plant) ───────────────────────
    {
        "name": "arabidopsis_standard",
        "organism": "athaliana",
        "description": (
            "Standard Arabidopsis small RNA-seq profile. "
            "Includes plant-specific references (PmiREN, sRNAanno). "
            "Contaminant → strict miRNA → loose miRNA → hairpin "
            "→ ncRNA → genome. Optimized for 21-nt miRNAs and 24-nt hc-siRNAs."
        ),
        "references_needed": [
            {"step_ref": "contaminant", "type": "contaminant", "source": "SILVA", "description": "rRNA contaminant sequences"},
            {"step_ref": "mirna_mature", "type": "mirna_mature", "source": "PmiREN", "description": "PmiREN mature miRNAs (Ath)"},
            {"step_ref": "mirna_hairpin", "type": "mirna_hairpin", "source": "PmiREN", "description": "PmiREN hairpin precursors (Ath)"},
            {"step_ref": "ncrna", "type": "ncrna", "source": "Rfam", "description": "Rfam ncRNA families"},
            {"step_ref": "genome", "type": "genome", "source": "Ensembl_Plants", "description": "Arabidopsis genome (TAIR10)"},
        ],
        "steps": [
            {
                "step_id": "contaminant",
                "priority": 0,
                "reference_key": "contaminant",
                "mode": "subtract",
                "counting_strategy": "none",
                "mismatches": 0,
                "max_alignments": 1,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "mirna_mature_strict",
                "priority": 10,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 0,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "strict",
            },
            {
                "step_id": "mirna_mature_loose",
                "priority": 11,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "loose",
                "require_strict_hit": True,
            },
            {
                "step_id": "mirna_hairpin",
                "priority": 20,
                "reference_key": "mirna_hairpin",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "ncrna",
                "priority": 30,
                "reference_key": "ncrna",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "genome",
                "priority": 100,
                "reference_key": "genome",
                "mode": "count_only",
                "counting_strategy": "coordinate",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
        ],
    },

    # ── Rice (Oryza sativa) ──────────────────────────────────────
    {
        "name": "rice_standard",
        "organism": "osativa",
        "description": (
            "Standard rice small RNA-seq profile. "
            "Uses PmiREN for plant miRNAs. "
            "Contaminant → strict miRNA → loose miRNA → hairpin "
            "→ ncRNA → genome."
        ),
        "references_needed": [
            {"step_ref": "contaminant", "type": "contaminant", "source": "SILVA", "description": "rRNA contaminant sequences"},
            {"step_ref": "mirna_mature", "type": "mirna_mature", "source": "PmiREN", "description": "PmiREN mature miRNAs (Osa)"},
            {"step_ref": "mirna_hairpin", "type": "mirna_hairpin", "source": "PmiREN", "description": "PmiREN hairpin precursors (Osa)"},
            {"step_ref": "ncrna", "type": "ncrna", "source": "Rfam", "description": "Rfam ncRNA families"},
            {"step_ref": "genome", "type": "genome", "source": "Ensembl_Plants", "description": "Rice genome (IRGSP-1.0)"},
        ],
        "steps": [
            {
                "step_id": "contaminant",
                "priority": 0,
                "reference_key": "contaminant",
                "mode": "subtract",
                "counting_strategy": "none",
                "mismatches": 0,
                "max_alignments": 1,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "mirna_mature_strict",
                "priority": 10,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 0,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "strict",
            },
            {
                "step_id": "mirna_mature_loose",
                "priority": 11,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "loose",
                "require_strict_hit": True,
            },
            {
                "step_id": "mirna_hairpin",
                "priority": 20,
                "reference_key": "mirna_hairpin",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "ncrna",
                "priority": 30,
                "reference_key": "ncrna",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "genome",
                "priority": 100,
                "reference_key": "genome",
                "mode": "count_only",
                "counting_strategy": "coordinate",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
        ],
    },

    # ── Drosophila melanogaster (fruit fly) ──────────────────────
    {
        "name": "drosophila_standard",
        "organism": "dmelanogaster",
        "description": (
            "Standard Drosophila small RNA-seq profile. "
            "Includes piRNA step for germline samples. "
            "Contaminant → strict miRNA → loose miRNA → hairpin "
            "→ piRNA → ncRNA → genome."
        ),
        "references_needed": [
            {"step_ref": "contaminant", "type": "contaminant", "source": "SILVA", "description": "rRNA contaminant sequences"},
            {"step_ref": "mirna_mature", "type": "mirna_mature", "source": "miRBase", "description": "miRBase mature miRNAs (dme)"},
            {"step_ref": "mirna_hairpin", "type": "mirna_hairpin", "source": "miRBase", "description": "miRBase hairpin precursors (dme)"},
            {"step_ref": "pirna", "type": "ncrna", "source": "piRBase", "description": "piRBase piRNAs (dme)"},
            {"step_ref": "ncrna", "type": "ncrna", "source": "Rfam", "description": "Rfam ncRNA families"},
            {"step_ref": "genome", "type": "genome", "source": "Ensembl", "description": "Drosophila genome (BDGP6)"},
        ],
        "steps": [
            {
                "step_id": "contaminant",
                "priority": 0,
                "reference_key": "contaminant",
                "mode": "subtract",
                "counting_strategy": "none",
                "mismatches": 0,
                "max_alignments": 1,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "mirna_mature_strict",
                "priority": 10,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 0,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "strict",
            },
            {
                "step_id": "mirna_mature_loose",
                "priority": 11,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "loose",
                "require_strict_hit": True,
            },
            {
                "step_id": "mirna_hairpin",
                "priority": 20,
                "reference_key": "mirna_hairpin",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "pirna",
                "priority": 25,
                "reference_key": "pirna",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "ncrna",
                "priority": 30,
                "reference_key": "ncrna",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "genome",
                "priority": 100,
                "reference_key": "genome",
                "mode": "count_only",
                "counting_strategy": "coordinate",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
        ],
    },

    # ── C. elegans ───────────────────────────────────────────────
    {
        "name": "celegans_standard",
        "organism": "celegans",
        "description": (
            "Standard C. elegans small RNA-seq profile. "
            "Contaminant → strict miRNA → loose miRNA → hairpin "
            "→ ncRNA → genome."
        ),
        "references_needed": [
            {"step_ref": "contaminant", "type": "contaminant", "source": "SILVA", "description": "rRNA contaminant sequences"},
            {"step_ref": "mirna_mature", "type": "mirna_mature", "source": "miRBase", "description": "miRBase mature miRNAs (cel)"},
            {"step_ref": "mirna_hairpin", "type": "mirna_hairpin", "source": "miRBase", "description": "miRBase hairpin precursors (cel)"},
            {"step_ref": "ncrna", "type": "ncrna", "source": "Rfam", "description": "Rfam ncRNA families"},
            {"step_ref": "genome", "type": "genome", "source": "Ensembl", "description": "C. elegans genome (WBcel235)"},
        ],
        "steps": [
            {
                "step_id": "contaminant",
                "priority": 0,
                "reference_key": "contaminant",
                "mode": "subtract",
                "counting_strategy": "none",
                "mismatches": 0,
                "max_alignments": 1,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "mirna_mature_strict",
                "priority": 10,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 0,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "strict",
            },
            {
                "step_id": "mirna_mature_loose",
                "priority": 11,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "loose",
                "require_strict_hit": True,
            },
            {
                "step_id": "mirna_hairpin",
                "priority": 20,
                "reference_key": "mirna_hairpin",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "ncrna",
                "priority": 30,
                "reference_key": "ncrna",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "genome",
                "priority": 100,
                "reference_key": "genome",
                "mode": "count_only",
                "counting_strategy": "coordinate",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
        ],
    },

    # ── Zebrafish (Danio rerio) ──────────────────────────────────
    {
        "name": "zebrafish_standard",
        "organism": "drerio",
        "description": (
            "Standard zebrafish small RNA-seq profile. "
            "Contaminant → strict miRNA → loose miRNA → hairpin "
            "→ ncRNA → genome."
        ),
        "references_needed": [
            {"step_ref": "contaminant", "type": "contaminant", "source": "SILVA", "description": "rRNA contaminant sequences"},
            {"step_ref": "mirna_mature", "type": "mirna_mature", "source": "miRBase", "description": "miRBase mature miRNAs (dre)"},
            {"step_ref": "mirna_hairpin", "type": "mirna_hairpin", "source": "miRBase", "description": "miRBase hairpin precursors (dre)"},
            {"step_ref": "ncrna", "type": "ncrna", "source": "Rfam", "description": "Rfam ncRNA families"},
            {"step_ref": "genome", "type": "genome", "source": "Ensembl", "description": "Zebrafish genome (GRCz11)"},
        ],
        "steps": [
            {
                "step_id": "contaminant",
                "priority": 0,
                "reference_key": "contaminant",
                "mode": "subtract",
                "counting_strategy": "none",
                "mismatches": 0,
                "max_alignments": 1,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "mirna_mature_strict",
                "priority": 10,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 0,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "strict",
            },
            {
                "step_id": "mirna_mature_loose",
                "priority": 11,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "loose",
                "require_strict_hit": True,
            },
            {
                "step_id": "mirna_hairpin",
                "priority": 20,
                "reference_key": "mirna_hairpin",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "ncrna",
                "priority": 30,
                "reference_key": "ncrna",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "genome",
                "priority": 100,
                "reference_key": "genome",
                "mode": "count_only",
                "counting_strategy": "coordinate",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
        ],
    },

    # ── Maize (Zea mays) ─────────────────────────────────────────
    {
        "name": "maize_standard",
        "organism": "zmays",
        "description": (
            "Standard maize small RNA-seq profile. "
            "Uses PmiREN for plant miRNAs. "
            "Contaminant → strict miRNA → loose miRNA → hairpin "
            "→ ncRNA → genome. Optimized for 24-nt hc-siRNAs."
        ),
        "references_needed": [
            {"step_ref": "contaminant", "type": "contaminant", "source": "SILVA", "description": "rRNA contaminant sequences"},
            {"step_ref": "mirna_mature", "type": "mirna_mature", "source": "PmiREN", "description": "PmiREN mature miRNAs (Zma)"},
            {"step_ref": "mirna_hairpin", "type": "mirna_hairpin", "source": "PmiREN", "description": "PmiREN hairpin precursors (Zma)"},
            {"step_ref": "ncrna", "type": "ncrna", "source": "Rfam", "description": "Rfam ncRNA families"},
            {"step_ref": "genome", "type": "genome", "source": "Ensembl_Plants", "description": "Maize genome (Zm-B73-v5)"},
        ],
        "steps": [
            {
                "step_id": "contaminant",
                "priority": 0,
                "reference_key": "contaminant",
                "mode": "subtract",
                "counting_strategy": "none",
                "mismatches": 0,
                "max_alignments": 1,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "mirna_mature_strict",
                "priority": 10,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 0,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "strict",
            },
            {
                "step_id": "mirna_mature_loose",
                "priority": 11,
                "reference_key": "mirna_mature",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
                "pass_label": "loose",
                "require_strict_hit": True,
            },
            {
                "step_id": "mirna_hairpin",
                "priority": 20,
                "reference_key": "mirna_hairpin",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "ncrna",
                "priority": 30,
                "reference_key": "ncrna",
                "mode": "subtract_and_count",
                "counting_strategy": "per_entry",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
            {
                "step_id": "genome",
                "priority": 100,
                "reference_key": "genome",
                "mode": "count_only",
                "counting_strategy": "coordinate",
                "mismatches": 1,
                "max_alignments": 10,
                "best_mode": True,
                "strata": True,
            },
        ],
    },
]


def get_template_names() -> List[str]:
    """Return the names of all built-in profile templates."""
    return [t["name"] for t in BUILTIN_PROFILES]


def get_template_by_name(name: str) -> Dict:
    """Look up a built-in template by name."""
    for t in BUILTIN_PROFILES:
        if t["name"] == name:
            return t
    raise ValueError(f"No built-in profile template named '{name}'")


def get_templates_for_organism(organism: str) -> List[Dict]:
    """Return all built-in templates matching an organism."""
    return [t for t in BUILTIN_PROFILES if t["organism"] == organism]


def get_supported_organisms() -> List[str]:
    """Return all organisms with built-in templates."""
    return sorted(set(t["organism"] for t in BUILTIN_PROFILES))


def get_references_needed(template_name: str) -> List[Dict]:
    """
    Return the list of references that need to be downloaded/provided
    before a template can be used.

    This helps the dashboard UI show the user what references they still
    need to create before they can use a particular profile template.
    """
    template = get_template_by_name(template_name)
    return template.get("references_needed", [])
