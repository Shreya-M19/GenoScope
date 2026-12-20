"""
Pileup SNP & Indel variant caller with transparent rule-based codon consequence annotation
and curated oncology hotspot annotations (explicitly separated from empirical ClinVar assertions).
"""

from __future__ import annotations

from collections import Counter
from typing import Dict, List, Tuple
import numpy as np
import pandas as pd

CODON_TABLE = {
    "TTT": "Phe", "TTC": "Phe", "TTA": "Leu", "TTG": "Leu",
    "CTT": "Leu", "CTC": "Leu", "CTA": "Leu", "CTG": "Leu",
    "ATT": "Ile", "ATC": "Ile", "ATA": "Ile", "ATG": "Met",
    "GTT": "Val", "GTC": "Val", "GTA": "Val", "GTG": "Val",
    "TCT": "Ser", "TCC": "Ser", "TCA": "Ser", "TCG": "Ser",
    "CCT": "Pro", "CCC": "Pro", "CCA": "Pro", "CCG": "Pro",
    "ACT": "Thr", "ACC": "Thr", "ACA": "Thr", "ACG": "Thr",
    "GCT": "Ala", "GCC": "Ala", "GCA": "Ala", "GCG": "Ala",
    "TAT": "Tyr", "TAC": "Tyr", "TAA": "*",   "TAG": "*",
    "CAT": "His", "CAC": "His", "CAA": "Gln", "CAG": "Gln",
    "AAT": "Asn", "AAC": "Asn", "AAA": "Lys", "AAG": "Lys",
    "GAT": "Asp", "GAC": "Asp", "GAA": "Glu", "GAG": "Glu",
    "TGT": "Cys", "TGC": "Cys", "TGA": "*",   "TGG": "Trp",
    "CGT": "Arg", "CGC": "Arg", "CGA": "Arg", "CGG": "Arg",
    "AGT": "Ser", "AGC": "Ser", "AGA": "Arg", "AGG": "Arg",
    "GGT": "Gly", "GGC": "Gly", "GGA": "Gly", "GGG": "Gly",
}

TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}

# Curated oncology panel hotspot notes (for reference context alongside heuristic codon tiers)
KNOWN_PANEL_HOTSPOTS = {
    ("KRAS", "p.Gly12Val"): "Known COSMIC/OncoKB KRAS G12V activating hotspot",
    ("KRAS", "p.Gly12Asp"): "Known COSMIC/OncoKB KRAS G12D activating hotspot",
    ("KRAS", "p.Gly12Cys"): "Known COSMIC/OncoKB KRAS G12C actionable hotspot",
    ("BRCA1", "p.Cys24Gly"): "BRCA1 RING finger Zn2+-binding cysteine substitution",
}


def annotate_codon_effect(
    contig_seq: str, pos0: int, ref_allele: str, alt_allele: str, vtype: str
) -> Tuple[str, str, str]:
    """
    Translate reference vs alternate codon in-frame (assuming CDS-aligned contig start).
    Returns (hgvs_like_effect, vep_impact_tier, in_silico_rule_tier).
    Note: in_silico_rule_tier is a deterministic codon-consequence heuristic, NOT a ClinVar assertion.
    """
    if vtype in ("INSERTION", "DELETION"):
        diff = abs(len(alt_allele) - len(ref_allele))
        aa_pos = (pos0 // 3) + 1
        if diff % 3 != 0:
            return f"frameshift_variant (codon {aa_pos})", "HIGH", "Truncating / Loss-of-Function (Heuristic)"
        return f"inframe_{vtype.lower()} (codon {aa_pos})", "MODERATE", "Protein-Altering In-Frame (Heuristic)"

    codon_start = (pos0 // 3) * 3
    if codon_start + 3 > len(contig_seq):
        return "sequence_variant", "MODIFIER", "Non-Coding / Boundary (Heuristic)"

    ref_codon = contig_seq[codon_start : codon_start + 3]
    offset_in_codon = pos0 - codon_start
    alt_codon = ref_codon[:offset_in_codon] + alt_allele + ref_codon[offset_in_codon + 1 :]
    ref_aa = CODON_TABLE.get(ref_codon, "X")
    alt_aa = CODON_TABLE.get(alt_codon, "X")
    aa_num = (pos0 // 3) + 1

    if ref_aa == alt_aa:
        return f"synonymous_variant (p.{ref_aa}{aa_num}=)", "LOW", "Silent / Synonymous (Heuristic)"
    if alt_aa == "*":
        return f"stop_gained (p.{ref_aa}{aa_num}*)", "HIGH", "Nonsense / Truncating (Heuristic)"
    if ref_aa == "*":
        return f"stop_lost (p.*{aa_num}{alt_aa})", "HIGH", "Stop-Loss Elongation (Heuristic)"
    return f"missense_variant (p.{ref_aa}{aa_num}{alt_aa})", "MODERATE", "Missense / Non-Synonymous (Heuristic)"


def _lookup_hotspot_note(gene: str, effect: str) -> str:
    for (g_key, p_key), note in KNOWN_PANEL_HOTSPOTS.items():
        if gene == g_key and p_key in effect:
            return note
    return "Verify in ClinVar / gnomAD"


def call_variants_from_pileup_live(
    contigs: List[Dict], pileup: Dict, min_dp: int = 6, min_af: float = 0.15, min_alt_reads: int = 3
) -> Tuple[Dict, pd.DataFrame]:
    """Call SNPs, Insertions, and Deletions directly from aligned read pileup with strand support."""
    called = []
    type_counts: Counter = Counter()
    ti_count = 0
    tv_count = 0

    for c in contigs:
        cid = c["id"]
        seq = c["seq"]
        p_arr = pileup[cid]

        for pos0, cell in enumerate(p_arr):
            dp = cell["dp"]
            if dp < min_dp:
                continue
            ref_base = seq[pos0]

            # 1. SNPs
            for base, cnt in cell["bases"].items():
                if base == ref_base or base not in "ACGT":
                    continue
                af = cnt / dp
                if af >= min_af and cnt >= min_alt_reads:
                    mean_bq = float(np.mean(cell["quals"][base])) if cell["quals"][base] else 30.0
                    qual = int(min(999, round(cnt * (mean_bq * 0.42) * (0.6 + af))))
                    effect, impact, rule_tier = annotate_codon_effect(seq, pos0, ref_base, base, "SNP")
                    fwd_alt = int(cell.get("fwd_bases", {}).get(base, 0))
                    rev_alt = int(cell.get("rev_bases", {}).get(base, 0))
                    if (ref_base, base) in TRANSITIONS:
                        ti_count += 1
                    else:
                        tv_count += 1
                    g_pos = c["start"] + pos0
                    called.append({
                        "CONTIG": cid,
                        "CHROM": c["chrom"],
                        "POS": g_pos,
                        "CONTIG_POS": pos0 + 1,
                        "REF": ref_base,
                        "ALT": base,
                        "TYPE": "SNP",
                        "GENE": c["gene"],
                        "EFFECT": effect,
                        "IMPACT": impact,
                        "IN_SILICO_TIER": rule_tier,
                        "HOTSPOT_NOTE": _lookup_hotspot_note(c["gene"], effect),
                        "AF": round(af, 4),
                        "ALT_COUNT": cnt,
                        "STRAND_ALT": f"{fwd_alt}+/{rev_alt}-",
                        "DP": dp,
                        "QUAL": qual,
                        "GNOMAD_LINK": f"https://gnomad.broadinstitute.org/variant/{c['chrom']}-{g_pos}-{ref_base}-{base}?dataset=gnomad_r4",
                    })
                    type_counts["SNP"] += 1

            # 2. Insertions anchored at pos0
            for alt_ins, cnt in cell["ins"].items():
                af = cnt / dp
                if af >= min_af and cnt >= min_alt_reads:
                    qual = int(min(999, round(cnt * 14.5 * (0.6 + af))))
                    effect, impact, rule_tier = annotate_codon_effect(seq, pos0, ref_base, alt_ins, "INSERTION")
                    g_pos = c["start"] + pos0
                    called.append({
                        "CONTIG": cid,
                        "CHROM": c["chrom"],
                        "POS": g_pos,
                        "CONTIG_POS": pos0 + 1,
                        "REF": ref_base,
                        "ALT": alt_ins,
                        "TYPE": "INSERTION",
                        "GENE": c["gene"],
                        "EFFECT": effect,
                        "IMPACT": impact,
                        "IN_SILICO_TIER": rule_tier,
                        "HOTSPOT_NOTE": _lookup_hotspot_note(c["gene"], effect),
                        "AF": round(af, 4),
                        "ALT_COUNT": cnt,
                        "STRAND_ALT": f"{cnt} total",
                        "DP": dp,
                        "QUAL": qual,
                        "GNOMAD_LINK": f"https://gnomad.broadinstitute.org/variant/{c['chrom']}-{g_pos}-{ref_base}-{alt_ins}?dataset=gnomad_r4",
                    })
                    type_counts["INSERTION"] += 1

            # 3. Deletions anchored at pos0
            for del_ref, cnt in cell["del"].items():
                af = cnt / dp
                if af >= min_af and cnt >= min_alt_reads:
                    qual = int(min(999, round(cnt * 14.5 * (0.6 + af))))
                    effect, impact, rule_tier = annotate_codon_effect(seq, pos0, del_ref, del_ref[0], "DELETION")
                    g_pos = c["start"] + pos0
                    called.append({
                        "CONTIG": cid,
                        "CHROM": c["chrom"],
                        "POS": g_pos,
                        "CONTIG_POS": pos0 + 1,
                        "REF": del_ref,
                        "ALT": del_ref[0],
                        "TYPE": "DELETION",
                        "GENE": c["gene"],
                        "EFFECT": effect,
                        "IMPACT": impact,
                        "IN_SILICO_TIER": rule_tier,
                        "HOTSPOT_NOTE": _lookup_hotspot_note(c["gene"], effect),
                        "AF": round(af, 4),
                        "ALT_COUNT": cnt,
                        "STRAND_ALT": f"{cnt} total",
                        "DP": dp,
                        "QUAL": qual,
                        "GNOMAD_LINK": f"https://gnomad.broadinstitute.org/variant/{c['chrom']}-{g_pos}-{del_ref}-{del_ref[0]}?dataset=gnomad_r4",
                    })
                    type_counts["DELETION"] += 1

    df_vars = pd.DataFrame(called)
    if not df_vars.empty:
        df_vars = df_vars.sort_values(["QUAL", "AF"], ascending=False).reset_index(drop=True)

    summary = dict(type_counts)
    summary["ti_tv_ratio"] = round(ti_count / tv_count, 2) if tv_count > 0 else float(ti_count)
    return summary, df_vars
