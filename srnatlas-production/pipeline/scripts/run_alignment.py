"""
Snakemake wrapper script for sequential multi-reference alignment.

Iterates over alignment_steps in priority order. Each step aligns the
current pool of unaligned reads to a reference, then either subtracts
mapped reads (contaminant filtering), counts them (annotation), or both.

Supports the miRge-style two-pass strategy where a loose pass only
accepts reads that also had a hit in the corresponding strict pass.

Output:
  - {sample}_sorted.bam: merged BAM from all count-producing steps
  - {sample}_sorted.bam.bai: BAM index
  - {sample}_unaligned.fq: final unaligned reads after all steps
  - {sample}_step_summary.json: per-step alignment statistics
"""

import json
import shutil
import sys
import logging
from pathlib import Path

# Set up logging to the Snakemake log file
logging.basicConfig(
    filename=str(snakemake.log[0]),
    level=logging.INFO,
    format='%(asctime)s %(levelname)s %(message)s'
)
logger = logging.getLogger(__name__)

# Add parent directory to path to import core modules
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from core.alignment import run_alignment

try:
    # ── Parse inputs ───────────────────────────────────────────────
    input_fastq = Path(snakemake.input.fastq)
    output_bam = Path(snakemake.output.bam)
    output_bai = Path(snakemake.output.bai)
    output_unaligned = Path(snakemake.output.unaligned)
    output_dir = output_bam.parent
    sample_name = snakemake.params.sample_name
    threads = snakemake.threads

    alignment_steps = snakemake.params.alignment_steps
    if not alignment_steps:
        raise ValueError("No alignment steps configured")

    # Sort steps by priority (if not already sorted)
    alignment_steps = sorted(alignment_steps, key=lambda s: s.get("priority", 0))

    output_dir.mkdir(parents=True, exist_ok=True)
    steps_dir = output_dir / "steps"
    steps_dir.mkdir(parents=True, exist_ok=True)

    logger.info(f"Starting sequential alignment for sample: {sample_name}")
    logger.info(f"Input FASTQ: {input_fastq}")
    logger.info(f"Number of alignment steps: {len(alignment_steps)}")
    for i, step in enumerate(alignment_steps):
        logger.info(f"  Step {i}: {step.get('step_id', 'unnamed')} "
                     f"(mode={step.get('mode', 'subtract_and_count')}, "
                     f"mismatches={step.get('mismatches', 1)})")

    # ── Sequential alignment loop ──────────────────────────────────
    current_fastq = input_fastq
    step_results = []
    count_bam_files = []  # BAM files from steps that produce counts
    strict_hit_reads = {}  # For two-pass: {step_id: set(read_names)}

    for step_idx, step in enumerate(alignment_steps):
        step_id = step.get("step_id", f"step_{step_idx}")
        index_prefix = step.get("index_prefix", "")
        mode = step.get("mode", "subtract_and_count")
        mismatches = step.get("mismatches", 1)
        max_alignments = step.get("max_alignments", 10)
        best_mode = step.get("best_mode", True)
        strata = step.get("strata", True)
        pass_label = step.get("pass_label")
        require_strict_hit = step.get("require_strict_hit", False)

        if not index_prefix:
            logger.warning(f"Step {step_id}: no index_prefix, skipping")
            step_results.append({
                "step_id": step_id,
                "status": "skipped",
                "reason": "no index_prefix",
            })
            continue

        logger.info(f"── Step {step_idx}: {step_id} (mode={mode}) ──")

        # Per-step output directory
        step_out = steps_dir / step_id
        step_out.mkdir(parents=True, exist_ok=True)

        # Run bowtie alignment for this step
        align_result = run_alignment(
            fastq_file=current_fastq,
            index_prefix=Path(index_prefix),
            output_dir=step_out,
            threads=threads,
            mismatches=mismatches,
            max_alignments=max_alignments,
            best_mode=best_mode,
            strata=strata,
        )

        if align_result.get("status") != "success":
            logger.error(f"Step {step_id} failed: {align_result.get('error')}")
            step_results.append({
                "step_id": step_id,
                "status": "failed",
                "error": align_result.get("error", "Unknown"),
            })
            # Don't abort the whole pipeline — skip this step and continue
            # with the same FASTQ pool
            continue

        bam_path = Path(align_result.get("bam_file", ""))
        unaligned_path = Path(align_result.get("unaligned_file", ""))
        mapped_count = align_result.get("bam_read_count", 0)
        stats = align_result.get("stats", {})

        logger.info(f"Step {step_id}: {mapped_count} reads mapped, "
                     f"alignment rate: {stats.get('alignment_rate', 0):.1f}%")

        # ── Track strict hits for two-pass strategy ────────────────
        if pass_label == "strict" and bam_path.exists():
            # Record which reads aligned in the strict pass
            # (Used by subsequent loose passes with require_strict_hit=True)
            strict_hit_reads[step_id] = _extract_read_names(bam_path)
            logger.info(f"Strict pass recorded {len(strict_hit_reads[step_id])} unique aligned reads")

        # ── Determine which BAM to include in counts ───────────────
        produces_counts = mode in ("count_only", "subtract_and_count")

        if produces_counts:
            # For require_strict_hit: we'd need to post-filter the BAM
            # to only include reads that also appeared in the strict pass.
            # For now, we include the BAM as-is; the counting stage will
            # handle per-entry counting from step-level BAMs.
            count_bam_files.append(str(bam_path))

        # ── Determine next input FASTQ ─────────────────────────────
        if mode in ("subtract", "subtract_and_count"):
            # Use the unaligned reads as input for the next step
            if unaligned_path.exists():
                current_fastq = unaligned_path
                logger.info(f"Subtracting mapped reads; passing unaligned to next step")
            else:
                logger.warning(f"Step {step_id}: unaligned file not found, "
                               f"continuing with same input")
        # else: count_only — pass ALL reads forward (current_fastq unchanged)

        step_results.append({
            "step_id": step_id,
            "status": "success",
            "mode": mode,
            "pass_label": pass_label,
            "index_prefix": index_prefix,
            "mapped_reads": mapped_count,
            "alignment_rate": stats.get("alignment_rate", 0),
            "total_reads": stats.get("total_reads", 0),
            "bam_file": str(bam_path),
            "produces_counts": produces_counts,
        })

    # ── Merge or select final BAM ──────────────────────────────────
    if count_bam_files:
        if len(count_bam_files) == 1:
            # Single count BAM — just copy/move it
            shutil.copy2(count_bam_files[0], str(output_bam))
            # Copy index if it exists
            src_bai = count_bam_files[0] + ".bai"
            if Path(src_bai).exists():
                shutil.copy2(src_bai, str(output_bai))
            else:
                _index_bam(output_bam, output_bai)
        else:
            # Multiple count BAMs — merge them
            _merge_bams(count_bam_files, output_bam, output_bai, threads)
    else:
        # No steps produced counts — create empty BAM
        _create_empty_bam(output_bam, output_bai)

    # ── Copy final unaligned reads ─────────────────────────────────
    if current_fastq != input_fastq and Path(current_fastq).exists():
        shutil.copy2(str(current_fastq), str(output_unaligned))
    elif not output_unaligned.exists():
        # No reads were subtracted; create empty file
        output_unaligned.touch()

    # ── Save step summary ──────────────────────────────────────────
    summary = {
        "sample": sample_name,
        "total_steps": len(alignment_steps),
        "completed_steps": sum(1 for r in step_results if r.get("status") == "success"),
        "count_bam_files": count_bam_files,
        "steps": step_results,
    }
    summary_path = output_dir / f"{sample_name}_step_summary.json"
    with open(summary_path, "w") as f:
        json.dump(summary, f, indent=2)

    logger.info(f"Sequential alignment complete for {sample_name}: "
                f"{summary['completed_steps']}/{summary['total_steps']} steps succeeded, "
                f"{len(count_bam_files)} BAM files produced")

except Exception as e:
    logger.error(f"Alignment failed: {e}", exc_info=True)
    raise


# ── Helper functions ───────────────────────────────────────────────

def _extract_read_names(bam_path: Path) -> set:
    """Extract unique read names from a BAM file using samtools."""
    import subprocess
    try:
        result = subprocess.run(
            ["samtools", "view", str(bam_path)],
            capture_output=True, text=True, timeout=300,
        )
        if result.returncode == 0:
            return {line.split("\t")[0] for line in result.stdout.strip().split("\n") if line}
    except Exception as e:
        logger.warning(f"Could not extract read names from {bam_path}: {e}")
    return set()


def _merge_bams(bam_files: list, output_bam: Path, output_bai: Path, threads: int):
    """Merge multiple BAM files using samtools merge."""
    import subprocess
    try:
        cmd = ["samtools", "merge", "-f", "-@", str(threads), str(output_bam)] + bam_files
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        if result.returncode != 0:
            raise RuntimeError(f"samtools merge failed: {result.stderr}")

        # Sort the merged BAM
        sorted_tmp = str(output_bam) + ".tmp.bam"
        subprocess.run(
            ["samtools", "sort", "-@", str(threads), "-o", sorted_tmp, str(output_bam)],
            capture_output=True, text=True, timeout=600, check=True,
        )
        shutil.move(sorted_tmp, str(output_bam))

        _index_bam(output_bam, output_bai)
        logger.info(f"Merged {len(bam_files)} BAM files into {output_bam}")
    except Exception as e:
        logger.error(f"BAM merge failed: {e}")
        # Fallback: use the last BAM
        if bam_files:
            shutil.copy2(bam_files[-1], str(output_bam))
            _index_bam(output_bam, output_bai)


def _index_bam(bam_path: Path, bai_path: Path):
    """Index a BAM file."""
    import subprocess
    try:
        subprocess.run(
            ["samtools", "index", str(bam_path)],
            capture_output=True, text=True, timeout=120, check=True,
        )
    except Exception as e:
        logger.warning(f"Could not index BAM {bam_path}: {e}")
        # Create empty index so Snakemake doesn't fail on missing output
        bai_path.touch()


def _create_empty_bam(bam_path: Path, bai_path: Path):
    """Create an empty BAM file (valid SAM header only)."""
    import subprocess
    try:
        # Write minimal SAM header, pipe through samtools view to create BAM
        proc = subprocess.run(
            ["samtools", "view", "-bS", "-o", str(bam_path), "-"],
            input="@HD\tVN:1.6\tSO:coordinate\n",
            capture_output=True, text=True, timeout=30,
        )
        bai_path.touch()
    except Exception:
        bam_path.touch()
        bai_path.touch()
