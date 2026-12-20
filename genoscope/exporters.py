"""
Standards-compliant VCFv4.2 and XSS-safe standalone HTML clinical research report exporters,
plus filename sanitization for safe multi-user session file handling.
"""

from __future__ import annotations

import html
import os
import re
from datetime import datetime
from typing import Dict, Optional
import pandas as pd


def sanitize_identifier(raw_name: str, fallback: str = "Sample_01") -> str:
    """Sanitize sample names or uploaded filenames to prevent path traversal and shell/HTML injection."""
    base = os.path.basename(str(raw_name or "").strip())
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", base).strip("._")
    return cleaned[:80] if cleaned else fallback


def build_vcf_content(sample_name: str, variants_df: Optional[pd.DataFrame]) -> str:
    """Serialize called variants into a coordinate-sorted VCFv4.2 document."""
    safe_sample = sanitize_identifier(sample_name)
    lines = [
        "##fileformat=VCFv4.2",
        f"##fileDate={datetime.now().strftime('%Y%m%d')}",
        "##source=GenoScope_v2.0.0_PurePython_Pileup_Caller",
        "##reference=GRCh38/hg38",
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Aligned Read Depth (BQ filtered)">',
        '##INFO=<ID=AC_ALT,Number=1,Type=Integer,Description="Alternate Supporting Reads">',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Variant Allele Fraction">',
        '##INFO=<ID=GENE,Number=1,Type=String,Description="Target Gene Symbol">',
        '##INFO=<ID=EFFECT,Number=1,Type=String,Description="In-Frame Codon Consequence">',
        '##INFO=<ID=IMPACT,Number=1,Type=String,Description="VEP-Style Functional Impact Tier">',
        '##INFO=<ID=IN_SILICO_TIER,Number=1,Type=String,Description="Rule-Based Codon Consequence Tier (Not ClinVar)">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Inferred Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic Depths (Ref,Alt)">',
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{safe_sample}",
    ]
    if variants_df is not None and not variants_df.empty:
        sorted_df = variants_df.sort_values(["CHROM", "POS"]).reset_index(drop=True)
        for idx, row in sorted_df.iterrows():
            chrom = str(row["CHROM"])
            if not chrom.startswith("chr"):
                chrom = f"chr{chrom}"
            eff_clean = re.sub(r"[;\s=]+", "_", str(row["EFFECT"]))
            tier_clean = re.sub(r"[;\s=]+", "_", str(row.get("IN_SILICO_TIER", "Heuristic")))
            ref_dp = max(0, int(row["DP"]) - int(row["ALT_COUNT"]))
            info = (
                f"DP={row['DP']};AC_ALT={row['ALT_COUNT']};AF={row['AF']};"
                f"GENE={row['GENE']};EFFECT={eff_clean};IMPACT={row['IMPACT']};IN_SILICO_TIER={tier_clean}"
            )
            gt = "0/1" if float(row["AF"]) < 0.78 else "1/1"
            lines.append(
                f"{chrom}\t{row['POS']}\tgs_var_{idx+1}\t{row['REF']}\t{row['ALT']}\t"
                f"{row['QUAL']}\tPASS\t{info}\tGT:DP:AD\t{gt}:{row['DP']}:{ref_dp},{row['ALT_COUNT']}"
            )
    return "\n".join(lines) + "\n"


def build_html_report(sample_name: str, align_stats: Dict, variants_df: Optional[pd.DataFrame]) -> str:
    """Build an XSS-escaped standalone HTML sequence alignment and variant summary report."""
    esc_sample = html.escape(str(sample_name or "Sample"))
    rows_html = ""
    if variants_df is not None and not variants_df.empty:
        for _, r in variants_df.iterrows():
            chrom_e = html.escape(str(r["CHROM"]))
            gene_e = html.escape(str(r["GENE"]))
            ref_e = html.escape(str(r["REF"]))
            alt_e = html.escape(str(r["ALT"]))
            type_e = html.escape(str(r["TYPE"]))
            eff_e = html.escape(str(r["EFFECT"]))
            imp_e = html.escape(str(r["IMPACT"]))
            tier_e = html.escape(str(r.get("IN_SILICO_TIER", "")))
            rows_html += (
                f"<tr><td>chr{chrom_e}</td><td>{int(r['POS']):,}</td><td><b>{gene_e}</b></td>"
                f"<td>{ref_e} &rarr; {alt_e}</td><td>{type_e}</td>"
                f"<td>{eff_e}</td><td>{imp_e}</td><td>{tier_e}</td>"
                f"<td>{int(r['ALT_COUNT'])}/{int(r['DP'])} ({float(r['AF'])*100:.1f}%)</td><td>{int(r['QUAL'])}</td></tr>"
            )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>GenoScope NGS Research Report — {esc_sample}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif; margin: 36px; color: #0f172a; }}
  h1 {{ color: #1e3a8a; border-bottom: 2px solid #cbd5e1; padding-bottom: 8px; }}
  .notice {{ background: #fffbeb; border: 1px solid #fde68a; color: #92400e; padding: 10px 14px; border-radius: 8px; font-size: 13px; margin-bottom: 16px; }}
  .grid {{ display: flex; gap: 16px; margin: 20px 0; flex-wrap: wrap; }}
  .card {{ background: #f8fafc; border: 1px solid #cbd5e1; border-radius: 10px; padding: 14px 18px; flex: 1; min-width: 150px; }}
  table {{ width: 100%; border-collapse: collapse; margin-top: 16px; font-size: 13px; }}
  th, td {{ border: 1px solid #e2e8f0; padding: 8px 10px; text-align: left; }}
  th {{ background: #eff6ff; color: #1e3a8a; }}
</style>
</head>
<body>
  <h1>🧬 GenoScope Sequence Alignment &amp; Pileup Variant Report — {esc_sample}</h1>
  <p>Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')} &nbsp;|&nbsp; Engine: {html.escape(str(align_stats.get('engine', 'GenoScope v2.0')))}</p>
  <div class="notice"><b>Research &amp; Educational Use Only:</b> Functional tiers reflect deterministic in-frame codon translation heuristics, not empirical ClinVar clinical assertions.</div>
  <div class="grid">
    <div class="card"><b>Sequenced Reads</b><br>{int(align_stats.get('total_reads', 0)):,}</div>
    <div class="card"><b>Mapped Reads</b><br>{int(align_stats.get('mapped_reads', 0)):,} ({float(align_stats.get('mapping_rate', 0)):.1f}%)</div>
    <div class="card"><b>Properly Paired</b><br>{int(align_stats.get('properly_paired', 0)):,}</div>
    <div class="card"><b>Mean Read Depth</b><br>{float(align_stats.get('mean_coverage', 0)):.1f}X</div>
    <div class="card"><b>Called Variants</b><br>{0 if variants_df is None else len(variants_df)}</div>
  </div>
  <h2>Live Pileup Variant Calls</h2>
  <table>
    <thead>
      <tr><th>Chrom</th><th>GRCh38 Pos</th><th>Gene</th><th>Allele</th><th>Type</th><th>Codon Consequence</th><th>Impact</th><th>In Silico Consequence</th><th>Alt/DP (VAF)</th><th>QUAL</th></tr>
    </thead>
    <tbody>{rows_html}</tbody>
  </table>
</body>
</html>"""
