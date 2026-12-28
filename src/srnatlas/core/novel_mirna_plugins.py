"""
Novel miRNA Discovery Plugin Architecture

Provides a pluggable backend system for novel miRNA prediction, allowing
different discovery tools to be swapped based on organism type:

  - miRDeep2: Gold standard for animal miRNA discovery. Requires Bowtie
    genome alignment, RNAfold, and randfold. Models Dicer processing of
    hairpin precursors.

  - miRDeep-P2: Plant-specific fork optimized for plant miRNA features
    (longer precursors, more variable loop sizes, 21/24-nt size classes).

  - ShortStack: De-novo sRNA locus classification without genome annotation.
    Identifies MIRNA, hc-siRNA, and other loci by analyzing phasing, strand
    bias, complexity, and size distributions. Best for novel locus discovery
    in any organism.

  - Built-in (heuristic): Lightweight fallback when external tools are
    unavailable. Uses sequence clustering, length/GC/first-nucleotide
    heuristics, and optional RNAfold structure prediction.

Usage:
    from srnatlas.core.novel_mirna_plugins import get_discovery_backend, discover_novel_mirnas

    # Auto-select backend based on organism
    backend = get_discovery_backend(organism="hsapiens")

    # Or run directly with auto-selection
    results = discover_novel_mirnas(
        unaligned_fastq=[...],
        genome_fasta=Path("hg38.fa"),
        organism="hsapiens",
    )
"""

import abc
import json
import logging
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Any

logger = logging.getLogger(__name__)


# ═══════════════════════════════════════════════════════════════════════
# Data Models
# ═══════════════════════════════════════════════════════════════════════


@dataclass
class NovelMiRNACandidate:
    """
    A novel miRNA candidate predicted by a discovery backend.

    Standardized output regardless of which tool produced it. All backends
    must populate at least: candidate_id, mature_sequence, score, and
    read_count.
    """
    candidate_id: str                   # Unique ID (e.g., "novel_miR_1")
    mature_sequence: str                # Predicted mature miRNA sequence
    star_sequence: str = ""             # Predicted star (passenger) strand
    precursor_sequence: str = ""        # Full hairpin precursor sequence
    precursor_structure: str = ""       # Dot-bracket secondary structure
    chromosome: str = ""                # Genomic location
    start: int = 0                      # Genomic start (0-based)
    end: int = 0                        # Genomic end
    strand: str = "."                   # +/-/.
    score: float = 0.0                  # Discovery confidence score (0-1)
    read_count: int = 0                 # Supporting read count
    mfe: float = 0.0                    # Minimum free energy (kcal/mol)
    mature_length: int = 0              # Mature sequence length
    gc_content: float = 0.0            # GC content (0-100)
    first_nucleotide: str = ""         # First nucleotide (U bias indicator)
    source_tool: str = ""               # Which backend produced this
    classification: str = "novel_miRNA" # Classification label
    additional_info: Dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        if not self.mature_length:
            self.mature_length = len(self.mature_sequence)
        if not self.first_nucleotide and self.mature_sequence:
            self.first_nucleotide = self.mature_sequence[0]
        if not self.gc_content and self.mature_sequence:
            gc = sum(1 for b in self.mature_sequence.upper() if b in "GC")
            self.gc_content = round(100 * gc / len(self.mature_sequence), 1)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary for JSON serialization."""
        return {
            "candidate_id": self.candidate_id,
            "mature_sequence": self.mature_sequence,
            "star_sequence": self.star_sequence,
            "precursor_sequence": self.precursor_sequence,
            "precursor_structure": self.precursor_structure,
            "chromosome": self.chromosome,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "score": self.score,
            "read_count": self.read_count,
            "mfe": self.mfe,
            "mature_length": self.mature_length,
            "gc_content": self.gc_content,
            "first_nucleotide": self.first_nucleotide,
            "source_tool": self.source_tool,
            "classification": self.classification,
            "additional_info": self.additional_info,
        }


@dataclass
class DiscoveryResult:
    """Standardized result from any novel miRNA discovery backend."""
    status: str                         # "success", "error", "partial"
    backend_name: str                   # Which backend was used
    candidates: List[NovelMiRNACandidate] = field(default_factory=list)
    stats: Dict[str, Any] = field(default_factory=dict)
    error_message: str = ""
    output_files: Dict[str, str] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "status": self.status,
            "backend_name": self.backend_name,
            "total_candidates": len(self.candidates),
            "candidates": [c.to_dict() for c in self.candidates],
            "stats": self.stats,
            "error_message": self.error_message,
            "output_files": self.output_files,
        }


# ═══════════════════════════════════════════════════════════════════════
# Abstract Backend Interface
# ═══════════════════════════════════════════════════════════════════════


class NovelMiRNABackend(abc.ABC):
    """
    Abstract base class for novel miRNA discovery backends.

    All backends must implement:
      - name: Human-readable backend name
      - is_available(): Check if required tools are installed
      - discover(): Run the discovery pipeline
      - supported_organisms(): Which organisms this backend supports

    Backends should be stateless — all state is passed via method arguments.
    """

    @property
    @abc.abstractmethod
    def name(self) -> str:
        """Human-readable backend name."""
        ...

    @property
    @abc.abstractmethod
    def version_command(self) -> List[str]:
        """Command to check tool version (e.g., ['miRDeep2.pl', '--version'])."""
        ...

    @abc.abstractmethod
    def is_available(self) -> bool:
        """Check if the backend's required external tools are installed."""
        ...

    @abc.abstractmethod
    def supported_organisms(self) -> List[str]:
        """
        Return list of supported organism categories.

        Categories: "animal", "plant", "all"
        """
        ...

    @abc.abstractmethod
    def discover(
        self,
        unaligned_fastq: List[Path],
        genome_fasta: Path,
        genome_index: Optional[Path] = None,
        known_mirnas_fasta: Optional[Path] = None,
        output_dir: Optional[Path] = None,
        threads: int = 4,
        min_reads: int = 10,
        **kwargs,
    ) -> DiscoveryResult:
        """
        Run novel miRNA discovery.

        Args:
            unaligned_fastq: List of FASTQ files (reads not mapped to known references).
            genome_fasta: Path to reference genome FASTA (indexed).
            genome_index: Path to Bowtie index prefix (if pre-built).
            known_mirnas_fasta: Optional path to known mature miRNAs for comparison.
            output_dir: Output directory for intermediate/result files.
            threads: Number of threads to use.
            min_reads: Minimum read support for a candidate.
            **kwargs: Backend-specific parameters.

        Returns:
            DiscoveryResult with standardized candidates.
        """
        ...


# ═══════════════════════════════════════════════════════════════════════
# miRDeep2 Backend (Animals)
# ═══════════════════════════════════════════════════════════════════════


class MiRDeep2Backend(NovelMiRNABackend):
    """
    miRDeep2 novel miRNA prediction backend.

    Wraps the miRDeep2 pipeline (Friedländer et al., 2012) for animal
    miRNA discovery. Requires:
      - mapper.pl (read mapping)
      - miRDeep2.pl (core prediction)
      - bowtie (alignment)
      - RNAfold (structure prediction)

    miRDeep2 models Dicer/Drosha processing of hairpin precursors and
    scores candidates based on structural and expression features.
    """

    @property
    def name(self) -> str:
        return "miRDeep2"

    @property
    def version_command(self) -> List[str]:
        return ["miRDeep2.pl"]

    def is_available(self) -> bool:
        """Check if miRDeep2 and dependencies are installed."""
        for cmd in ["miRDeep2.pl", "mapper.pl", "bowtie", "RNAfold"]:
            if not shutil.which(cmd):
                logger.debug(f"miRDeep2 dependency not found: {cmd}")
                return False
        return True

    def supported_organisms(self) -> List[str]:
        return ["animal"]

    def discover(
        self,
        unaligned_fastq: List[Path],
        genome_fasta: Path,
        genome_index: Optional[Path] = None,
        known_mirnas_fasta: Optional[Path] = None,
        output_dir: Optional[Path] = None,
        threads: int = 4,
        min_reads: int = 10,
        **kwargs,
    ) -> DiscoveryResult:
        """
        Run miRDeep2 novel miRNA discovery pipeline.

        Pipeline steps:
        1. Collapse reads → unique sequences with counts
        2. Map to genome with mapper.pl
        3. Run miRDeep2.pl with genome, mappings, known miRNAs
        4. Parse output CSV for novel candidates
        """
        if not self.is_available():
            return DiscoveryResult(
                status="error",
                backend_name=self.name,
                error_message="miRDeep2 is not installed or not in PATH",
            )

        output_dir = output_dir or Path(tempfile.mkdtemp(prefix="mirdeep2_"))
        output_dir.mkdir(parents=True, exist_ok=True)

        try:
            # Step 1: Prepare collapsed reads
            collapsed_fa = output_dir / "reads_collapsed.fa"
            _collapse_fastq_to_fasta(unaligned_fastq, collapsed_fa, min_reads)

            if not collapsed_fa.exists() or collapsed_fa.stat().st_size == 0:
                return DiscoveryResult(
                    status="error",
                    backend_name=self.name,
                    error_message="No reads passed abundance filter for miRDeep2",
                )

            # Step 2: Map to genome with mapper.pl
            arf_file = output_dir / "reads_vs_genome.arf"
            index_prefix = str(genome_index) if genome_index else str(genome_fasta)

            mapper_cmd = [
                "mapper.pl",
                str(collapsed_fa),
                "-c",                       # Input is collapsed FASTA
                "-p", index_prefix,          # Bowtie index
                "-t", str(arf_file),         # Output ARF
                "-o", str(threads),          # Threads
            ]

            logger.info(f"Running mapper.pl: {' '.join(mapper_cmd)}")
            mapper_result = subprocess.run(
                mapper_cmd,
                capture_output=True,
                text=True, errors='replace',
                timeout=3600,
                cwd=str(output_dir),
            )

            if mapper_result.returncode != 0:
                return DiscoveryResult(
                    status="error",
                    backend_name=self.name,
                    error_message=f"mapper.pl failed: {mapper_result.stderr[:500]}",
                )

            # Step 3: Run miRDeep2.pl
            known_arg = str(known_mirnas_fasta) if known_mirnas_fasta else "none"
            mirdeep_cmd = [
                "miRDeep2.pl",
                str(collapsed_fa),          # Collapsed reads
                str(genome_fasta),           # Genome FASTA
                str(arf_file),               # Genome mappings
                known_arg,                    # Known mature miRNAs
                "none",                       # Known mature from related species
                "none",                       # Known precursors
                "-t", kwargs.get("species_code", "Animal"),
            ]

            logger.info(f"Running miRDeep2.pl: {' '.join(mirdeep_cmd)}")
            mirdeep_result = subprocess.run(
                mirdeep_cmd,
                capture_output=True,
                text=True, errors='replace',
                timeout=7200,
                cwd=str(output_dir),
            )

            if mirdeep_result.returncode != 0:
                return DiscoveryResult(
                    status="error",
                    backend_name=self.name,
                    error_message=f"miRDeep2.pl failed: {mirdeep_result.stderr[:500]}",
                )

            # Step 4: Parse miRDeep2 output
            candidates = _parse_mirdeep2_output(output_dir)

            return DiscoveryResult(
                status="success",
                backend_name=self.name,
                candidates=candidates,
                stats={
                    "total_candidates": len(candidates),
                    "with_star_strand": sum(1 for c in candidates if c.star_sequence),
                },
                output_files={
                    "collapsed_reads": str(collapsed_fa),
                    "genome_mappings": str(arf_file),
                },
            )

        except subprocess.TimeoutExpired:
            return DiscoveryResult(
                status="error",
                backend_name=self.name,
                error_message="miRDeep2 pipeline timed out",
            )
        except Exception as e:
            logger.error(f"miRDeep2 discovery failed: {e}", exc_info=True)
            return DiscoveryResult(
                status="error",
                backend_name=self.name,
                error_message=str(e),
            )


# ═══════════════════════════════════════════════════════════════════════
# miRDeep-P2 Backend (Plants)
# ═══════════════════════════════════════════════════════════════════════


class MiRDeepP2Backend(NovelMiRNABackend):
    """
    miRDeep-P2 novel miRNA prediction backend for plants.

    miRDeep-P2 (Kuang et al., 2019) extends miRDeep for plant-specific
    features: longer hairpin precursors (up to 300nt vs ~70nt animals),
    more variable loop sizes, and 21/22/24-nt size class considerations.

    Requires: miRDP2.pl, bowtie, RNAfold
    """

    @property
    def name(self) -> str:
        return "miRDeep-P2"

    @property
    def version_command(self) -> List[str]:
        return ["miRDP2.pl"]

    def is_available(self) -> bool:
        for cmd in ["miRDP2.pl", "bowtie", "RNAfold"]:
            if not shutil.which(cmd):
                logger.debug(f"miRDeep-P2 dependency not found: {cmd}")
                return False
        return True

    def supported_organisms(self) -> List[str]:
        return ["plant"]

    def discover(
        self,
        unaligned_fastq: List[Path],
        genome_fasta: Path,
        genome_index: Optional[Path] = None,
        known_mirnas_fasta: Optional[Path] = None,
        output_dir: Optional[Path] = None,
        threads: int = 4,
        min_reads: int = 10,
        **kwargs,
    ) -> DiscoveryResult:
        """
        Run miRDeep-P2 plant novel miRNA discovery.

        Similar to miRDeep2 but with plant-specific parameters:
        - Longer precursor scan window (up to 300nt)
        - Adjusted loop size thresholds
        - 21/22/24-nt size class awareness
        """
        if not self.is_available():
            return DiscoveryResult(
                status="error",
                backend_name=self.name,
                error_message="miRDeep-P2 is not installed or not in PATH",
            )

        output_dir = output_dir or Path(tempfile.mkdtemp(prefix="mirdeepp2_"))
        output_dir.mkdir(parents=True, exist_ok=True)

        try:
            collapsed_fa = output_dir / "reads_collapsed.fa"
            _collapse_fastq_to_fasta(unaligned_fastq, collapsed_fa, min_reads)

            if not collapsed_fa.exists() or collapsed_fa.stat().st_size == 0:
                return DiscoveryResult(
                    status="error",
                    backend_name=self.name,
                    error_message="No reads passed abundance filter",
                )

            index_prefix = str(genome_index) if genome_index else str(genome_fasta)

            # Run miRDP2.pl
            mirdeep_p2_cmd = [
                "miRDP2.pl",
                "-i", str(collapsed_fa),
                "-g", str(genome_fasta),
                "-x", index_prefix,
                "-o", str(output_dir),
            ]

            if known_mirnas_fasta:
                mirdeep_p2_cmd.extend(["-k", str(known_mirnas_fasta)])

            logger.info(f"Running miRDP2.pl: {' '.join(mirdeep_p2_cmd)}")
            result = subprocess.run(
                mirdeep_p2_cmd,
                capture_output=True,
                text=True, errors='replace',
                timeout=7200,
                cwd=str(output_dir),
            )

            if result.returncode != 0:
                return DiscoveryResult(
                    status="error",
                    backend_name=self.name,
                    error_message=f"miRDP2.pl failed: {result.stderr[:500]}",
                )

            candidates = _parse_mirdeep_p2_output(output_dir)

            return DiscoveryResult(
                status="success",
                backend_name=self.name,
                candidates=candidates,
                stats={
                    "total_candidates": len(candidates),
                    "size_21nt": sum(1 for c in candidates if c.mature_length == 21),
                    "size_22nt": sum(1 for c in candidates if c.mature_length == 22),
                    "size_24nt": sum(1 for c in candidates if c.mature_length == 24),
                },
            )

        except subprocess.TimeoutExpired:
            return DiscoveryResult(
                status="error",
                backend_name=self.name,
                error_message="miRDeep-P2 timed out",
            )
        except Exception as e:
            logger.error(f"miRDeep-P2 failed: {e}", exc_info=True)
            return DiscoveryResult(
                status="error",
                backend_name=self.name,
                error_message=str(e),
            )


# ═══════════════════════════════════════════════════════════════════════
# ShortStack Backend (Universal)
# ═══════════════════════════════════════════════════════════════════════


class ShortStackBackend(NovelMiRNABackend):
    """
    ShortStack novel sRNA locus discovery backend.

    ShortStack (Axtell, 2013; Johnson et al., 2016) performs de-novo
    discovery and classification of sRNA-producing loci using:
    - Read clustering and locus definition
    - Strand bias analysis (miRNAs are single-strand)
    - Phasing analysis (ta-siRNAs show 21-nt phasing)
    - Size class profiling (21-nt miRNAs, 24-nt siRNAs)
    - Hairpin structure prediction (MIRNA locus test)
    - DicerCall for dominant size class determination

    ShortStack classifies loci as: MIRNA, hc-siRNA-locus, or Other.
    It works for both plants and animals.

    Requires: ShortStack (v4+), bowtie/STAR
    """

    @property
    def name(self) -> str:
        return "ShortStack"

    @property
    def version_command(self) -> List[str]:
        return ["ShortStack", "--version"]

    def is_available(self) -> bool:
        if not shutil.which("ShortStack"):
            logger.debug("ShortStack not found in PATH")
            return False
        return True

    def supported_organisms(self) -> List[str]:
        return ["animal", "plant", "all"]

    def discover(
        self,
        unaligned_fastq: List[Path],
        genome_fasta: Path,
        genome_index: Optional[Path] = None,
        known_mirnas_fasta: Optional[Path] = None,
        output_dir: Optional[Path] = None,
        threads: int = 4,
        min_reads: int = 10,
        **kwargs,
    ) -> DiscoveryResult:
        """
        Run ShortStack de-novo locus discovery and classification.

        ShortStack v4 workflow:
        1. Align reads to genome (or use pre-aligned BAM)
        2. Define loci from read clusters
        3. Classify each locus (MIRNA, siRNA, etc.)
        4. Output results table + per-locus details
        """
        if not self.is_available():
            return DiscoveryResult(
                status="error",
                backend_name=self.name,
                error_message="ShortStack is not installed or not in PATH",
            )

        output_dir = output_dir or Path(tempfile.mkdtemp(prefix="shortstack_"))
        output_dir.mkdir(parents=True, exist_ok=True)

        try:
            # Build ShortStack command
            ss_cmd = [
                "ShortStack",
                "--genomefile", str(genome_fasta),
                "--outdir", str(output_dir / "ShortStack_results"),
                "--threads", str(threads),
                "--mincov", str(min_reads),
            ]

            # Input can be FASTQ (ShortStack will align) or BAM
            bam_input = kwargs.get("genome_bam")
            if bam_input and Path(bam_input).exists():
                ss_cmd.extend(["--bamfile", str(bam_input)])
            else:
                # Provide FASTQs for ShortStack to align
                for fq in unaligned_fastq:
                    ss_cmd.extend(["--readfile", str(fq)])

            if known_mirnas_fasta:
                ss_cmd.extend(["--known_miRNAs", str(known_mirnas_fasta)])

            # ShortStack v4 specific options
            dicercall = kwargs.get("dicercall", "")
            if dicercall:
                ss_cmd.extend(["--dicercall", dicercall])

            logger.info(f"Running ShortStack: {' '.join(ss_cmd)}")
            result = subprocess.run(
                ss_cmd,
                capture_output=True,
                text=True, errors='replace',
                timeout=14400,  # 4 hours
            )

            if result.returncode != 0:
                return DiscoveryResult(
                    status="error",
                    backend_name=self.name,
                    error_message=f"ShortStack failed: {result.stderr[:500]}",
                )

            # Parse ShortStack Results.txt
            results_dir = output_dir / "ShortStack_results"
            candidates = _parse_shortstack_output(results_dir)

            # Compute stats
            mirna_loci = [c for c in candidates if c.classification == "MIRNA"]
            sirna_loci = [c for c in candidates if "siRNA" in c.classification]

            return DiscoveryResult(
                status="success",
                backend_name=self.name,
                candidates=candidates,
                stats={
                    "total_loci": len(candidates),
                    "mirna_loci": len(mirna_loci),
                    "sirna_loci": len(sirna_loci),
                    "other_loci": len(candidates) - len(mirna_loci) - len(sirna_loci),
                },
                output_files={
                    "results_dir": str(results_dir),
                },
            )

        except subprocess.TimeoutExpired:
            return DiscoveryResult(
                status="error",
                backend_name=self.name,
                error_message="ShortStack timed out (>4 hours)",
            )
        except Exception as e:
            logger.error(f"ShortStack failed: {e}", exc_info=True)
            return DiscoveryResult(
                status="error",
                backend_name=self.name,
                error_message=str(e),
            )


# ═══════════════════════════════════════════════════════════════════════
# Built-in Heuristic Backend (Fallback)
# ═══════════════════════════════════════════════════════════════════════


class BuiltinHeuristicBackend(NovelMiRNABackend):
    """
    Built-in heuristic novel miRNA discovery (no external dependencies).

    A lightweight fallback when miRDeep2/miRDeep-P2/ShortStack are not
    installed. Uses:
    - Sequence clustering by similarity
    - Length and GC content filtering
    - First-nucleotide bias (U bias for miRNAs)
    - Read abundance scoring

    It does not examine precursors, so its output is a list of abundant
    unannotated sequences, not miRNA annotations.

    Less accurate than dedicated tools but always available.
    """

    @property
    def name(self) -> str:
        return "builtin_heuristic"

    @property
    def version_command(self) -> List[str]:
        return []

    def is_available(self) -> bool:
        return True  # Always available

    def supported_organisms(self) -> List[str]:
        return ["animal", "plant", "all"]

    def discover(
        self,
        unaligned_fastq: List[Path],
        genome_fasta: Path,
        genome_index: Optional[Path] = None,
        known_mirnas_fasta: Optional[Path] = None,
        output_dir: Optional[Path] = None,
        threads: int = 4,
        min_reads: int = 10,
        **kwargs,
    ) -> DiscoveryResult:
        """
        Run built-in heuristic novel miRNA discovery.

        Delegates to the existing core.novel_mirna.run_novel_discovery()
        function and converts results to the standardized format.
        """
        from srnatlas.core.novel_mirna import run_novel_discovery

        output_dir = output_dir or Path(tempfile.mkdtemp(prefix="builtin_"))
        output_dir.mkdir(parents=True, exist_ok=True)

        try:
            input_files = [str(fq) for fq in unaligned_fastq if fq.exists()]
            if not input_files:
                return DiscoveryResult(
                    status="error",
                    backend_name=self.name,
                    error_message="No valid input FASTQ files",
                )

            raw_result = run_novel_discovery(
                input_files=input_files,
                min_reads=min_reads,
                min_length=kwargs.get("min_length", 18),
                max_length=kwargs.get("max_length", 25),
            )

            # Convert to standardized candidates
            candidates = []
            for i, raw_candidate in enumerate(raw_result.get("candidates", [])):
                candidates.append(NovelMiRNACandidate(
                    candidate_id=f"builtin_novel_{i + 1}",
                    mature_sequence=raw_candidate.get("sequence", ""),
                    score=raw_candidate.get("score", 0.0),
                    read_count=raw_candidate.get("count", 0),
                    mfe=raw_candidate.get("mfe", 0.0),
                    precursor_structure=raw_candidate.get("structure", ""),
                    source_tool=self.name,
                    additional_info={
                        "cluster_members": raw_candidate.get("cluster_members", 0),
                        "u_bias": raw_candidate.get("u_bias", False),
                        "hairpin_score": raw_candidate.get("hairpin_score", 0.0),
                    },
                ))

            return DiscoveryResult(
                status="success",
                backend_name=self.name,
                candidates=candidates,
                stats=raw_result.get("stats", {}),
            )

        except Exception as e:
            logger.error(f"Built-in discovery failed: {e}", exc_info=True)
            return DiscoveryResult(
                status="error",
                backend_name=self.name,
                error_message=str(e),
            )


# ═══════════════════════════════════════════════════════════════════════
# Backend Registry and Selection
# ═══════════════════════════════════════════════════════════════════════


# Registry of all available backends
BACKEND_REGISTRY: Dict[str, NovelMiRNABackend] = {
    "mirdeep2": MiRDeep2Backend(),
    "mirdeep_p2": MiRDeepP2Backend(),
    "shortstack": ShortStackBackend(),
    "builtin": BuiltinHeuristicBackend(),
}

# Organism classification for auto-selection
PLANT_ORGANISMS = {
    "athaliana", "arabidopsis", "oryza", "osativa", "rice",
    "zea", "zmays", "maize", "solanum", "lycopersicum", "tomato",
    "medicago", "glycine", "soybean", "brassica", "populus",
    "vitis", "physcomitrella", "sorghum", "triticum", "wheat",
    "hordeum", "barley", "lotus", "nicotiana", "cotton",
}

ANIMAL_ORGANISMS = {
    "hsapiens", "human", "homosapiens", "mmusculus", "mouse", "musmusculus",
    "dmelanogaster", "drosophila", "celegans", "caenorhabditis",
    "drerio", "zebrafish", "danio", "rnorvegicus", "rat", "rattus",
    "ggallus", "chicken", "gallus", "btaurus", "cow", "bos",
    "sscrofa", "pig", "sus", "xlaevis", "xenopus",
}


def classify_organism(organism: str) -> str:
    """
    Classify an organism as "plant" or "animal".

    Args:
        organism: Organism identifier string.

    Returns:
        "plant", "animal", or "unknown"
    """
    org_lower = organism.lower().replace(" ", "").replace("_", "")

    for plant_id in PLANT_ORGANISMS:
        if plant_id in org_lower:
            return "plant"

    for animal_id in ANIMAL_ORGANISMS:
        if animal_id in org_lower:
            return "animal"

    return "unknown"


def get_available_backends() -> Dict[str, Dict[str, Any]]:
    """
    List all registered backends with availability status.

    Returns:
        Dict mapping backend name to info dict with keys:
        name, available, supported_organisms.
    """
    result = {}
    for key, backend in BACKEND_REGISTRY.items():
        result[key] = {
            "name": backend.name,
            "available": backend.is_available(),
            "supported_organisms": backend.supported_organisms(),
        }
    return result


def get_discovery_backend(
    organism: str = "",
    preferred_backend: str = "",
) -> NovelMiRNABackend:
    """
    Select the best available backend for novel miRNA discovery.

    Selection priority:
    1. If preferred_backend is specified and available, use it
    2. Based on organism classification:
       - Animal: miRDeep2 > ShortStack > builtin
       - Plant: miRDeep-P2 > ShortStack > builtin
       - Unknown: ShortStack > builtin
    3. Fallback: builtin (always available)

    Args:
        organism: Organism identifier for auto-selection.
        preferred_backend: Explicit backend name override.

    Returns:
        NovelMiRNABackend instance.
    """
    # Check explicit preference
    if preferred_backend:
        backend = BACKEND_REGISTRY.get(preferred_backend.lower())
        if backend and backend.is_available():
            logger.info(f"Using preferred backend: {backend.name}")
            return backend
        elif backend:
            logger.warning(
                f"Preferred backend '{preferred_backend}' is not available, "
                f"falling back to auto-selection"
            )
        else:
            logger.warning(
                f"Unknown backend '{preferred_backend}', "
                f"available: {list(BACKEND_REGISTRY.keys())}"
            )

    # Auto-select based on organism
    org_type = classify_organism(organism)

    if org_type == "animal":
        priority = ["mirdeep2", "shortstack", "builtin"]
    elif org_type == "plant":
        priority = ["mirdeep_p2", "shortstack", "builtin"]
    else:
        priority = ["shortstack", "mirdeep2", "builtin"]

    for backend_key in priority:
        backend = BACKEND_REGISTRY.get(backend_key)
        if backend and backend.is_available():
            logger.info(
                f"Auto-selected backend: {backend.name} "
                f"(organism={organism}, type={org_type})"
            )
            return backend

    # Should never reach here (builtin is always available)
    return BACKEND_REGISTRY["builtin"]


def register_backend(key: str, backend: NovelMiRNABackend) -> None:
    """
    Register a custom backend in the plugin registry.

    This allows third-party tools to be integrated without modifying
    the core codebase.

    Args:
        key: Unique registry key for the backend.
        backend: NovelMiRNABackend instance.
    """
    if not isinstance(backend, NovelMiRNABackend):
        raise TypeError(f"Backend must be a NovelMiRNABackend subclass, got {type(backend)}")
    BACKEND_REGISTRY[key] = backend
    logger.info(f"Registered custom backend: {key} ({backend.name})")


# ═══════════════════════════════════════════════════════════════════════
# High-Level Discovery API
# ═══════════════════════════════════════════════════════════════════════


def discover_novel_mirnas(
    unaligned_fastq: List[Path],
    genome_fasta: Path,
    organism: str = "",
    preferred_backend: str = "",
    genome_index: Optional[Path] = None,
    known_mirnas_fasta: Optional[Path] = None,
    output_dir: Optional[Path] = None,
    threads: int = 4,
    min_reads: int = 10,
    **kwargs,
) -> DiscoveryResult:
    """
    High-level novel miRNA discovery with automatic backend selection.

    This is the main entry point for the pipeline. It selects the best
    available backend based on organism type and tool availability, then
    runs discovery and returns standardized results.

    Args:
        unaligned_fastq: FASTQ files with reads not mapped to known references.
        genome_fasta: Reference genome FASTA.
        organism: Organism identifier for backend selection.
        preferred_backend: Force a specific backend (override auto-selection).
        genome_index: Pre-built Bowtie index prefix.
        known_mirnas_fasta: Known mature miRNAs for exclusion/comparison.
        output_dir: Output directory for results.
        threads: Number of threads.
        min_reads: Minimum read support.
        **kwargs: Backend-specific parameters.

    Returns:
        DiscoveryResult with standardized candidates and metadata.
    """
    backend = get_discovery_backend(organism, preferred_backend)

    logger.info(
        f"Running novel miRNA discovery with {backend.name} "
        f"(organism={organism}, {len(unaligned_fastq)} FASTQ files)"
    )

    result = backend.discover(
        unaligned_fastq=unaligned_fastq,
        genome_fasta=genome_fasta,
        genome_index=genome_index,
        known_mirnas_fasta=known_mirnas_fasta,
        output_dir=output_dir,
        threads=threads,
        min_reads=min_reads,
        **kwargs,
    )

    # Sort candidates by score
    result.candidates.sort(key=lambda c: c.score, reverse=True)

    logger.info(
        f"Discovery complete: {len(result.candidates)} candidates "
        f"(backend={result.backend_name}, status={result.status})"
    )

    return result


# ═══════════════════════════════════════════════════════════════════════
# Helper Functions (Output Parsing)
# ═══════════════════════════════════════════════════════════════════════


def _collapse_fastq_to_fasta(
    fastq_files: List[Path],
    output_fasta: Path,
    min_count: int = 1,
) -> int:
    """
    Collapse FASTQ reads to unique sequences with counts in FASTA format.

    Output format: >seq_N_xCOUNT\\nSEQUENCE (miRDeep2 convention).

    Args:
        fastq_files: Input FASTQ files.
        output_fasta: Output collapsed FASTA path.
        min_count: Minimum count to include a sequence.

    Returns:
        Number of unique sequences written.
    """
    import gzip
    from collections import Counter

    seq_counts: Counter = Counter()

    for fq in fastq_files:
        if not fq.exists():
            continue

        opener = gzip.open if str(fq).endswith(".gz") else open
        with opener(fq, "rt") as fh:
            line_num = 0
            for line in fh:
                line_num += 1
                if line_num % 4 == 2:
                    seq = line.strip().upper()
                    if seq and "N" not in seq:
                        seq_counts[seq] += 1

    # Write collapsed FASTA
    written = 0
    with open(output_fasta, "w") as fh:
        for i, (seq, count) in enumerate(
            seq_counts.most_common(), start=1
        ):
            if count < min_count:
                break
            fh.write(f">seq_{i}_x{count}\n{seq}\n")
            written += 1

    logger.info(f"Collapsed {sum(seq_counts.values())} reads to {written} unique sequences")
    return written


def _parse_mirdeep2_output(output_dir: Path) -> List[NovelMiRNACandidate]:
    """
    Parse miRDeep2 result CSV for novel candidates.

    miRDeep2 outputs a tab-delimited file with predicted novel miRNAs.
    The exact format varies by version; this parser handles common layouts.

    Args:
        output_dir: miRDeep2 output directory.

    Returns:
        List of NovelMiRNACandidate objects.
    """
    candidates = []

    # miRDeep2 outputs result_*.csv files
    import glob
    result_files = sorted(glob.glob(str(output_dir / "result_*.csv")))
    if not result_files:
        # Try alternative naming
        result_files = sorted(glob.glob(str(output_dir / "*.csv")))

    for result_file in result_files:
        try:
            in_novel_section = False
            with open(result_file, "r") as fh:
                for line in fh:
                    line = line.strip()

                    if "novel mirnas predicted" in line.lower():
                        in_novel_section = True
                        continue

                    if not in_novel_section:
                        continue

                    if not line or line.startswith("#"):
                        continue

                    # End of novel section
                    if line.startswith("mature miRBase miRNAs"):
                        break

                    parts = line.split("\t")
                    if len(parts) < 10:
                        continue

                    try:
                        candidate_id = parts[0].strip()
                        score = float(parts[1]) if parts[1] else 0.0
                        mature_seq = parts[4].strip() if len(parts) > 4 else ""
                        star_seq = parts[5].strip() if len(parts) > 5 else ""
                        precursor = parts[6].strip() if len(parts) > 6 else ""

                        if mature_seq:
                            candidates.append(NovelMiRNACandidate(
                                candidate_id=candidate_id or f"mirdeep2_novel_{len(candidates) + 1}",
                                mature_sequence=mature_seq,
                                star_sequence=star_seq,
                                precursor_sequence=precursor,
                                score=min(score / 10.0, 1.0),  # Normalize to 0-1
                                source_tool="miRDeep2",
                            ))
                    except (ValueError, IndexError):
                        continue

        except Exception as e:
            logger.warning(f"Error parsing miRDeep2 output {result_file}: {e}")

    return candidates


def _parse_mirdeep_p2_output(output_dir: Path) -> List[NovelMiRNACandidate]:
    """
    Parse miRDeep-P2 result files for novel candidates.

    Args:
        output_dir: miRDeep-P2 output directory.

    Returns:
        List of NovelMiRNACandidate objects.
    """
    candidates = []

    # miRDeep-P2 outputs predicted miRNAs in various formats
    for result_file in output_dir.glob("*novel*"):
        try:
            with open(result_file, "r") as fh:
                for line in fh:
                    line = line.strip()
                    if not line or line.startswith("#"):
                        continue

                    parts = line.split("\t")
                    if len(parts) < 5:
                        continue

                    try:
                        candidates.append(NovelMiRNACandidate(
                            candidate_id=parts[0] or f"mirdeepp2_novel_{len(candidates) + 1}",
                            mature_sequence=parts[1] if len(parts) > 1 else "",
                            precursor_sequence=parts[2] if len(parts) > 2 else "",
                            chromosome=parts[3] if len(parts) > 3 else "",
                            score=float(parts[4]) if len(parts) > 4 and parts[4] else 0.0,
                            source_tool="miRDeep-P2",
                        ))
                    except (ValueError, IndexError):
                        continue
        except Exception as e:
            logger.warning(f"Error parsing miRDeep-P2 output {result_file}: {e}")

    return candidates


def _parse_shortstack_output(results_dir: Path) -> List[NovelMiRNACandidate]:
    """
    Parse ShortStack Results.txt for classified loci.

    ShortStack v4 Results.txt is tab-delimited with columns:
    Locus, Name, Length, Reads, UniqueReads, FracTop, Strand,
    MajorRNA, MajorRNAReads, Complexity, DicerCall, MIRNA, known_miRNAs

    Args:
        results_dir: ShortStack output directory.

    Returns:
        List of NovelMiRNACandidate objects (MIRNA loci).
    """
    candidates = []
    results_file = results_dir / "Results.txt"

    if not results_file.exists():
        # Try alternative names
        for alt in ["Results.tsv", "results.txt"]:
            alt_path = results_dir / alt
            if alt_path.exists():
                results_file = alt_path
                break

    if not results_file.exists():
        logger.warning(f"ShortStack Results.txt not found in {results_dir}")
        return candidates

    try:
        import csv
        with open(results_file, "r") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                locus = row.get("Locus", "")
                classification = row.get("MIRNA", row.get("DicerCall", "N"))
                major_rna = row.get("MajorRNA", "")
                reads = int(row.get("Reads", 0))
                strand = row.get("Strand", ".")

                # Parse locus coordinates (chr:start-end)
                chrom, start, end = "", 0, 0
                if ":" in locus and "-" in locus:
                    chrom = locus.split(":")[0]
                    coords = locus.split(":")[1]
                    try:
                        start, end = int(coords.split("-")[0]), int(coords.split("-")[1])
                    except ValueError:
                        pass

                # Determine classification label
                if classification == "Y":
                    class_label = "MIRNA"
                elif row.get("DicerCall", "N") == "24":
                    class_label = "hc-siRNA-locus"
                elif row.get("DicerCall", "N") in ("21", "22"):
                    class_label = "possible-MIRNA"
                else:
                    class_label = "Other"

                # ShortStack score: use FracTop as a proxy for strand bias
                frac_top = float(row.get("FracTop", 0.5))
                strand_bias_score = abs(frac_top - 0.5) * 2  # 0 = no bias, 1 = full bias

                candidates.append(NovelMiRNACandidate(
                    candidate_id=row.get("Name", f"ShortStack_{len(candidates) + 1}"),
                    mature_sequence=major_rna,
                    chromosome=chrom,
                    start=start,
                    end=end,
                    strand=strand,
                    score=strand_bias_score,
                    read_count=reads,
                    source_tool="ShortStack",
                    classification=class_label,
                    additional_info={
                        "locus": locus,
                        "complexity": row.get("Complexity", ""),
                        "dicer_call": row.get("DicerCall", ""),
                        "frac_top": frac_top,
                        "unique_reads": int(row.get("UniqueReads", 0)),
                    },
                ))

    except Exception as e:
        logger.warning(f"Error parsing ShortStack output: {e}")

    return candidates
