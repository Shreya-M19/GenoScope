"""
GenoScope — Pure-Python Targeted NGS QC, Seed-and-Extend Alignment & Pileup Variant Calling Engine.
"""

__version__ = "2.0.0"

from .qc import iter_fastq_records, parse_fastq_metrics, trim_fastq_file, trim_paired_fastq_files
from .aligner import (
    COMPLEMENT,
    revcomp,
    parse_reference_fasta,
    build_kmer_index,
    try_align_orientation,
    align_paired_reads_live,
    detect_external_ngs_tools,
)
from .caller import CODON_TABLE, annotate_codon_effect, call_variants_from_pileup_live
from .exporters import sanitize_identifier, build_vcf_content, build_html_report

__all__ = [
    "__version__",
    "iter_fastq_records",
    "parse_fastq_metrics",
    "trim_fastq_file",
    "trim_paired_fastq_files",
    "COMPLEMENT",
    "revcomp",
    "parse_reference_fasta",
    "build_kmer_index",
    "try_align_orientation",
    "align_paired_reads_live",
    "detect_external_ngs_tools",
    "CODON_TABLE",
    "annotate_codon_effect",
    "call_variants_from_pileup_live",
    "sanitize_identifier",
    "build_vcf_content",
    "build_html_report",
]
