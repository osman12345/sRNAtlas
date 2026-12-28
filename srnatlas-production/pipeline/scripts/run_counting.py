"""
Snakemake wrapper script for read counting from BAM files.

Supports two modes:

1. Sequential multi-reference (new): Reads per-sample step_summary.json to
   locate per-step BAM files. Each step with produces_counts=True contributes
   its BAM file. Step-level BAMs are counted with their step's counting_strategy.

2. Legacy single-reference: Processes the merged sorted BAM file directly using
   per-entry counting (reference sequence name = feature ID).

Output:
  - count_matrix.csv: Raw feature × sample count matrix
  - normalized_counts.csv: CPM-normalized counts
  - filtered_counts.csv: Filtered + normalized counts
  - counting_summary.json: Counting statistics
"""

import sys
import json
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

from core.counting import (
    process_bam_files,
    count_reads_from_bam,
    count_reads_coordinate,
    count_reads_cluster,
    discover_read_clusters,
    export_clusters_to_bed,
    detect_isomirs,
    write_mirgff3,
    summarize_isomirs,
    filter_low_counts,
    normalize_counts,
    COUNTING_MODE_ALL,
)

try:
    # ── Parse inputs ───────────────────────────────────────────────
    bam_files = [Path(f) for f in snakemake.input.bam_files]
    output_count_matrix = Path(snakemake.output.count_matrix)
    output_normalized = Path(snakemake.output.normalized)
    output_filtered = Path(snakemake.output.filtered)
    output_dir = output_count_matrix.parent

    sample_names = snakemake.params.sample_names.split(",")
    alignment_steps = snakemake.params.alignment_steps
    annotation_file = snakemake.params.get("annotation_file", "")
    min_cpm = float(snakemake.params.get("min_cpm", 0.5))
    min_samples = int(snakemake.params.get("min_samples", 2))

    output_dir.mkdir(parents=True, exist_ok=True)

    logger.info(f"Starting read counting")
    logger.info(f"Samples: {sample_names}")
    logger.info(f"Alignment steps configured: {len(alignment_steps)}")
    logger.info(f"Merged BAM files: {len(bam_files)}")

    # ── Determine counting mode ──────────────────────────────────
    import pandas as pd

    if alignment_steps:
        # ── NEW MODE: Multi-step counting ────────────────────────
        # For each sample, load the step_summary.json to find per-step BAMs
        # that produced counts.
        logger.info("Using multi-step counting mode")

        all_sample_counts = {}

        for sample_idx, sample_bam in enumerate(bam_files):
            sample_name = sample_names[sample_idx] if sample_idx < len(sample_names) else sample_bam.stem.replace("_sorted", "")
            sample_dir = sample_bam.parent

            # Try to load step summary for per-step BAM counting
            summary_path = sample_dir / f"{sample_name}_step_summary.json"
            step_bams = []

            if summary_path.exists():
                with open(summary_path) as f:
                    step_summary = json.load(f)

                for step_result in step_summary.get("steps", []):
                    if step_result.get("status") != "success":
                        continue
                    if not step_result.get("produces_counts", False):
                        continue

                    step_bam = Path(step_result.get("bam_file", ""))
                    step_id = step_result.get("step_id", "unknown")

                    if step_bam.exists():
                        # Find the matching alignment step config for counting_strategy
                        step_config = None
                        for astep in alignment_steps:
                            if astep.get("step_id") == step_id:
                                step_config = astep
                                break

                        counting_strategy = "per_entry"
                        if step_config:
                            counting_strategy = step_config.get("counting_strategy", "per_entry")

                        # Skip steps with counting_strategy = "none"
                        if counting_strategy == "none":
                            logger.info(f"  Skipping step {step_id}: counting_strategy=none")
                            continue

                        step_bams.append({
                            "step_id": step_id,
                            "bam_file": step_bam,
                            "counting_strategy": counting_strategy,
                            "annotation_path": step_config.get("annotation_path", "") if step_config else "",
                        })
                        logger.info(
                            f"  Step {step_id}: {step_bam.name} "
                            f"(strategy={counting_strategy})"
                        )
                    else:
                        logger.warning(
                            f"  Step {step_id}: BAM not found at {step_bam}"
                        )
            else:
                logger.info(
                    f"No step_summary.json for {sample_name}; "
                    f"falling back to merged BAM"
                )

            # Count reads from step-level BAMs or fall back to merged BAM
            sample_count_dfs = []

            if step_bams:
                for step_info in step_bams:
                    strategy = step_info["counting_strategy"]
                    bam_path = step_info["bam_file"]
                    step_id = step_info["step_id"]

                    if strategy == "per_entry":
                        # Default mode: each reference entry = one feature
                        try:
                            step_counts = count_reads_from_bam(
                                bam_path,
                                annotation_file=None,
                                count_mode=COUNTING_MODE_ALL,
                            )
                            step_counts.columns = [sample_name]
                            # Prefix feature IDs with step_id to avoid
                            # collisions across steps (e.g., same seq name
                            # in mature vs hairpin)
                            step_counts.index = [
                                f"{step_id}:{fid}" for fid in step_counts.index
                            ]
                            sample_count_dfs.append(step_counts)
                            logger.info(
                                f"  {step_id}: {len(step_counts)} features counted"
                            )
                        except ValueError as e:
                            logger.warning(
                                f"  {step_id}: counting failed: {e}"
                            )

                    elif strategy == "coordinate":
                        # Coordinate-based counting using GFF3/GTF annotation
                        ann_path = step_info.get("annotation_path", "")
                        if ann_path and Path(ann_path).exists():
                            logger.info(
                                f"  {step_id}: coordinate counting with "
                                f"annotation {Path(ann_path).name}"
                            )
                            try:
                                step_counts = count_reads_coordinate(
                                    bam_path,
                                    annotation_path=Path(ann_path),
                                    count_mode=COUNTING_MODE_ALL,
                                )
                                step_counts.columns = [sample_name]
                                step_counts.index = [
                                    f"{step_id}:{fid}" for fid in step_counts.index
                                ]
                                sample_count_dfs.append(step_counts)
                                logger.info(
                                    f"  {step_id}: {len(step_counts)} features counted"
                                )
                            except ValueError as e:
                                logger.warning(f"  {step_id}: coordinate counting failed: {e}")
                        else:
                            # No annotation file — fall back to per_entry
                            logger.warning(
                                f"  {step_id}: coordinate strategy but no "
                                f"annotation file, using per_entry fallback"
                            )
                            try:
                                step_counts = count_reads_from_bam(
                                    bam_path,
                                    annotation_file=None,
                                    count_mode=COUNTING_MODE_ALL,
                                )
                                step_counts.columns = [sample_name]
                                step_counts.index = [
                                    f"{step_id}:{fid}" for fid in step_counts.index
                                ]
                                sample_count_dfs.append(step_counts)
                            except ValueError as e:
                                logger.warning(f"  {step_id}: counting failed: {e}")

                    elif strategy == "cluster":
                        # Cluster-based counting (ShortStack-style de-novo loci)
                        logger.info(
                            f"  {step_id}: cluster-based counting "
                            f"(de-novo locus discovery)"
                        )
                        try:
                            step_counts = count_reads_cluster(
                                bam_path,
                                merge_distance=50,
                                min_reads=5,
                                count_mode=COUNTING_MODE_ALL,
                            )
                            step_counts.columns = [sample_name]
                            step_counts.index = [
                                f"{step_id}:{fid}" for fid in step_counts.index
                            ]
                            sample_count_dfs.append(step_counts)
                            logger.info(
                                f"  {step_id}: {len(step_counts)} clusters counted"
                            )

                            # Also export clusters to BED for visualization
                            clusters = discover_read_clusters(
                                bam_path, merge_distance=50, min_reads=5,
                                count_mode=COUNTING_MODE_ALL,
                            )
                            bed_path = sample_dir / f"{sample_name}_{step_id}_clusters.bed"
                            export_clusters_to_bed(clusters, bed_path)

                        except ValueError as e:
                            logger.warning(f"  {step_id}: cluster counting failed: {e}")

                    else:
                        logger.warning(
                            f"  {step_id}: unknown counting_strategy "
                            f"'{strategy}', skipping"
                        )

                # Merge step counts for this sample
                if sample_count_dfs:
                    sample_merged = pd.concat(sample_count_dfs, axis=0)
                    # Aggregate in case of duplicates (shouldn't happen with
                    # step_id prefix, but be safe)
                    sample_merged = sample_merged.groupby(
                        sample_merged.index
                    ).sum()
                    all_sample_counts[sample_name] = sample_merged
                else:
                    logger.warning(
                        f"No counts produced for {sample_name} from step BAMs"
                    )

            else:
                # Fallback: use merged BAM (legacy behavior)
                try:
                    merged_counts = count_reads_from_bam(
                        sample_bam,
                        annotation_file=Path(annotation_file) if annotation_file else None,
                        count_mode=COUNTING_MODE_ALL,
                    )
                    merged_counts.columns = [sample_name]
                    all_sample_counts[sample_name] = merged_counts
                    logger.info(
                        f"  Merged BAM: {len(merged_counts)} features counted"
                    )
                except ValueError as e:
                    logger.warning(f"  Failed to count from merged BAM: {e}")

        # ── Build combined count matrix ──────────────────────────
        if all_sample_counts:
            count_matrix = pd.concat(
                all_sample_counts.values(), axis=1, sort=True
            )
            count_matrix = count_matrix.fillna(0)

            # Sort by total abundance
            count_matrix["_total"] = count_matrix.sum(axis=1)
            count_matrix = count_matrix.sort_values("_total", ascending=False)
            count_matrix = count_matrix.drop("_total", axis=1)
            count_matrix = count_matrix[sorted(count_matrix.columns)]
        else:
            raise ValueError(
                "No valid counts from any sample in multi-step mode"
            )

    else:
        # ── LEGACY MODE: Single merged BAM per sample ────────────
        logger.info("Using legacy single-reference counting mode")

        count_matrix = process_bam_files(
            bam_files=bam_files,
            annotation_file=Path(annotation_file) if annotation_file else None,
            count_mode=COUNTING_MODE_ALL,
        )

    logger.info(
        f"Count matrix: {count_matrix.shape[0]} features × "
        f"{count_matrix.shape[1]} samples"
    )

    # ── isomiR detection for miRNA steps (if multi-step mode) ────
    if alignment_steps:
        mirna_steps = [
            s for s in alignment_steps
            if "mirna_mature" in s.get("step_id", "")
            and s.get("counting_strategy", "per_entry") != "none"
        ]
        if mirna_steps:
            logger.info(f"Running isomiR detection for {len(mirna_steps)} miRNA steps")
            for sample_idx, sample_bam in enumerate(bam_files):
                sample_name = sample_names[sample_idx] if sample_idx < len(sample_names) else sample_bam.stem.replace("_sorted", "")
                sample_dir = sample_bam.parent

                summary_path = sample_dir / f"{sample_name}_step_summary.json"
                if not summary_path.exists():
                    continue

                with open(summary_path) as f:
                    step_summary = json.load(f)

                for step_result in step_summary.get("steps", []):
                    step_id = step_result.get("step_id", "")
                    if "mirna_mature" not in step_id:
                        continue
                    if step_result.get("status") != "success":
                        continue

                    step_bam = Path(step_result.get("bam_file", ""))
                    if not step_bam.exists():
                        continue

                    # Find the FASTA path for this step
                    step_config = None
                    for astep in alignment_steps:
                        if astep.get("step_id") == step_id:
                            step_config = astep
                            break

                    fasta_path = step_config.get("fasta_path", "") if step_config else ""
                    if not fasta_path or not Path(fasta_path).exists():
                        logger.warning(f"  {step_id}: no FASTA for isomiR detection")
                        continue

                    try:
                        variants, canonical = detect_isomirs(
                            step_bam,
                            mature_fasta=Path(fasta_path),
                            count_mode=COUNTING_MODE_ALL,
                        )

                        if variants:
                            # Write mirGFF3
                            mirgff3_path = output_dir / f"{sample_name}_{step_id}_isomirs.mirGFF3"
                            write_mirgff3(variants, mirgff3_path)

                            # Write isomiR summary table
                            isomir_df = summarize_isomirs(variants)
                            isomir_csv = output_dir / f"{sample_name}_{step_id}_isomir_summary.csv"
                            isomir_df.to_csv(isomir_csv)

                            logger.info(
                                f"  {sample_name}/{step_id}: {len(variants)} isomiR variants, "
                                f"mirGFF3 saved to {mirgff3_path.name}"
                            )
                    except Exception as e:
                        logger.warning(f"  {sample_name}/{step_id}: isomiR detection failed: {e}")

    # ── Save raw counts ──────────────────────────────────────────
    count_matrix.to_csv(output_count_matrix)
    logger.info(f"Saved raw count matrix to {output_count_matrix}")

    # ── Filter low counts ────────────────────────────────────────
    logger.info(f"Filtering: min_cpm={min_cpm}, min_samples={min_samples}")
    filtered_matrix = filter_low_counts(
        count_matrix,
        min_cpm=min_cpm,
        min_samples=min_samples,
    )
    logger.info(
        f"After filtering: {filtered_matrix.shape[0]} features × "
        f"{filtered_matrix.shape[1]} samples"
    )

    filtered_matrix.to_csv(output_filtered)
    logger.info(f"Saved filtered counts to {output_filtered}")

    # ── Normalize ────────────────────────────────────────────────
    normalized_matrix = normalize_counts(filtered_matrix, method="cpm")
    normalized_matrix.to_csv(output_normalized)
    logger.info(f"Saved normalized counts to {output_normalized}")

    # ── Save summary ─────────────────────────────────────────────
    summary = {
        "mode": "multi_step" if alignment_steps else "legacy",
        "raw_counts": {
            "features": int(count_matrix.shape[0]),
            "samples": int(count_matrix.shape[1]),
        },
        "filtered_counts": {
            "features": int(filtered_matrix.shape[0]),
            "samples": int(filtered_matrix.shape[1]),
            "filtering_params": {
                "min_cpm": min_cpm,
                "min_samples": min_samples,
            },
        },
        "normalized_counts": {
            "features": int(normalized_matrix.shape[0]),
            "samples": int(normalized_matrix.shape[1]),
            "normalization_method": "cpm",
        },
    }

    if alignment_steps:
        summary["alignment_steps_counted"] = [
            s.get("step_id") for s in alignment_steps
            if s.get("mode") in ("count_only", "subtract_and_count")
            and s.get("counting_strategy", "per_entry") != "none"
        ]

    summary_path = output_dir / "counting_summary.json"
    with open(summary_path, "w") as f:
        json.dump(summary, f, indent=2)
    logger.info(f"Saved counting summary to {summary_path}")

    logger.info("Read counting completed successfully")

except Exception as e:
    logger.error(f"Read counting failed: {e}", exc_info=True)
    raise
