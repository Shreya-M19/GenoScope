"""
Standalone command-line runner for GenoScope:
    python -m genoscope.cli --r1 sample_data/Sample_CancerPanel_R1.fastq \\
        --r2 sample_data/Sample_CancerPanel_R2.fastq \\
        --ref sample_data/hg38_cancer_panel_ref.fasta --out-dir out_run
"""

from __future__ import annotations

import argparse
import json
import os
from .qc import parse_fastq_metrics, trim_paired_fastq_files
from .aligner import parse_reference_fasta, align_paired_reads_live
from .caller import call_variants_from_pileup_live
from .exporters import sanitize_identifier, build_vcf_content, build_html_report


def run_cli_pipeline(
    r1_path: str,
    r2_path: str,
    ref_path: str,
    out_dir: str,
    sample_name: str = "CancerPanel_CLI",
    min_q: int = 20,
    min_len: int = 35,
    kmer_size: int = 13,
    min_identity: float = 0.84,
    min_dp: int = 6,
    min_af: float = 0.15,
) -> dict:
    os.makedirs(out_dir, exist_ok=True)
    safe_sample = sanitize_identifier(sample_name)

    qc_r1 = parse_fastq_metrics(r1_path)
    qc_r2 = parse_fastq_metrics(r2_path)

    trim_r1 = os.path.join(out_dir, f"{safe_sample}_trimmed_R1.fastq")
    trim_r2 = os.path.join(out_dir, f"{safe_sample}_trimmed_R2.fastq")
    trim_stats = trim_paired_fastq_files(r1_path, r2_path, trim_r1, trim_r2, min_q=min_q, min_len=min_len)

    contigs = parse_reference_fasta(ref_path)
    sam_path = os.path.join(out_dir, f"{safe_sample}_aligned.sam")
    align_stats, _, pileup = align_paired_reads_live(
        trim_r1, trim_r2, contigs, sam_path, k=kmer_size, min_identity=min_identity
    )

    var_summary, df_vars = call_variants_from_pileup_live(contigs, pileup, min_dp=min_dp, min_af=min_af)
    vcf_str = build_vcf_content(safe_sample, df_vars)
    html_str = build_html_report(safe_sample, align_stats, df_vars)

    vcf_path = os.path.join(out_dir, f"{safe_sample}_variants.vcf")
    html_path = os.path.join(out_dir, f"{safe_sample}_report.html")
    json_path = os.path.join(out_dir, f"{safe_sample}_summary.json")

    with open(vcf_path, "w", encoding="utf-8") as vf:
        vf.write(vcf_str)
    with open(html_path, "w", encoding="utf-8") as hf:
        hf.write(html_str)

    summary = {
        "sample": safe_sample,
        "qc": {"r1": {k: v for k, v in qc_r1.items() if k not in ("positions", "mean_quals")},
               "r2": {k: v for k, v in qc_r2.items() if k not in ("positions", "mean_quals")}},
        "trimming": trim_stats,
        "alignment": align_stats,
        "variants_summary": var_summary,
        "called_variants": int(len(df_vars)),
        "artifacts": {"sam": sam_path, "vcf": vcf_path, "html": html_path},
    }
    with open(json_path, "w", encoding="utf-8") as jf:
        json.dump(summary, jf, indent=2)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="GenoScope Targeted NGS CLI Pipeline")
    parser.add_argument("--r1", required=True, help="Read 1 FASTQ (.fastq or .fastq.gz)")
    parser.add_argument("--r2", required=True, help="Read 2 FASTQ (.fastq or .fastq.gz)")
    parser.add_argument("--ref", required=True, help="Reference panel FASTA (.fasta or .fa.gz)")
    parser.add_argument("--out-dir", required=True, help="Output directory for SAM, VCF, HTML, and JSON")
    parser.add_argument("--sample", default="Sample_01", help="Sample identifier")
    parser.add_argument("--min-dp", type=int, default=6, help="Minimum pileup depth")
    parser.add_argument("--min-af", type=float, default=0.15, help="Minimum variant allele fraction")
    args = parser.parse_args()

    summary = run_cli_pipeline(
        r1_path=args.r1,
        r2_path=args.r2,
        ref_path=args.ref,
        out_dir=args.out_dir,
        sample_name=args.sample,
        min_dp=args.min_dp,
        min_af=args.min_af,
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
