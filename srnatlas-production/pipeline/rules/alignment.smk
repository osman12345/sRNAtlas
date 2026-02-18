"""
Sequential Multi-Reference Alignment Rule

Aligns trimmed reads through an ordered series of reference databases
(contaminant filter → miRNA mature → miRNA hairpin → ncRNA → genome).
Each step either subtracts mapped reads, counts them, or both.

Supports the miRge-style two-pass strategy: strict pass (0 mismatches)
followed by a loose pass (1 mismatch, require_strict_hit=True).

Backward-compatible: a single legacy REFERENCE config is automatically
converted to a single-step ALIGNMENT_STEPS list in the Snakefile.
"""


rule alignment:
    """
    Sequential multi-reference alignment for small RNA reads.

    Iterates over ALIGNMENT_STEPS in priority order. For each step:
      - subtract: remove aligned reads from pool
      - count_only: record hits but pass all reads forward
      - subtract_and_count: record hits AND remove aligned reads

    Final outputs:
      - {sample}_sorted.bam: BAM from the last count-producing step
        (or merged from all count-producing steps)
      - {sample}_sorted.bam.bai: BAM index
      - {sample}_unaligned.fq: reads that didn't align to any step
      - alignment/{sample}_step_summary.json: per-step alignment stats
    """
    input:
        fastq=OUTPUT_DIR + "/trimmed/{sample}_trimmed.fastq" if "trimming" in STEPS else lambda wildcards: SAMPLES[wildcards.sample]
    output:
        bam=OUTPUT_DIR + "/alignment/{sample}_sorted.bam",
        bai=OUTPUT_DIR + "/alignment/{sample}_sorted.bam.bai",
        unaligned=OUTPUT_DIR + "/alignment/{sample}_unaligned.fq"
    params:
        alignment_steps=ALIGNMENT_STEPS,
        job_id=JOB_ID,
        sample_name="{sample}"
    log:
        OUTPUT_DIR + "/logs/alignment/{sample}.log"
    threads: 8
    script:
        "../scripts/run_alignment.py"
