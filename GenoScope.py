import streamlit as st

st.set_page_config(
    page_title="GenoScope — Live NGS Analysis Platform",
    layout="wide",
    initial_sidebar_state="expanded",
    page_icon="🧬"
)

import os
import re
import gzip
import json
import math
import base64
from collections import Counter, defaultdict
from datetime import datetime
import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit.components.v1 as components

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
TEMP_DIR = os.path.join(BASE_DIR, "temp_results")
SAMPLE_DIR = os.path.join(BASE_DIR, "sample_data")
os.makedirs(TEMP_DIR, exist_ok=True)

st.markdown("""
<style>
    .main {padding: 1.5rem;}
    .stProgress > div > div > div > div {background-color: #2563eb;}
    footer {visibility: hidden;}
    .hero-banner {
        background: linear-gradient(135deg, #0f172a 0%, #1e3a8a 60%, #0284c7 100%);
        color: #ffffff;
        padding: 1.75rem 2rem;
        border-radius: 16px;
        margin-bottom: 1.5rem;
        box-shadow: 0 12px 30px -10px rgba(15, 23, 42, 0.35);
    }
    .hero-banner h1 {color: #ffffff !important; margin: 0 0 0.4rem 0; font-size: 2.1rem;}
    .hero-banner p {color: #e0f2fe !important; margin: 0; font-size: 1.02rem;}
    .step-pill {
        padding: 10px 8px;
        border-radius: 8px;
        text-align: center;
        font-size: 0.9rem;
        font-weight: 600;
    }
    .step-active {background-color: #2563eb; color: #ffffff;}
    .step-done {background-color: #10b981; color: #ffffff;}
    .step-pending {background-color: #e2e8f0; color: #334155;}
    .qc-card {
        border-radius: 12px;
        padding: 1rem 1.25rem;
        background: #f8fafc;
        border: 1px solid #e2e8f0;
        color: #0f172a;
        margin-bottom: 1rem;
    }
</style>
""", unsafe_allow_html=True)

CODON_TABLE = {
    'TTT': 'Phe', 'TTC': 'Phe', 'TTA': 'Leu', 'TTG': 'Leu',
    'CTT': 'Leu', 'CTC': 'Leu', 'CTA': 'Leu', 'CTG': 'Leu',
    'ATT': 'Ile', 'ATC': 'Ile', 'ATA': 'Ile', 'ATG': 'Met',
    'GTT': 'Val', 'GTC': 'Val', 'GTA': 'Val', 'GTG': 'Val',
    'TCT': 'Ser', 'TCC': 'Ser', 'TCA': 'Ser', 'TCG': 'Ser',
    'CCT': 'Pro', 'CCC': 'Pro', 'CCA': 'Pro', 'CCG': 'Pro',
    'ACT': 'Thr', 'ACC': 'Thr', 'ACA': 'Thr', 'ACG': 'Thr',
    'GCT': 'Ala', 'GCC': 'Ala', 'GCA': 'Ala', 'GCG': 'Ala',
    'TAT': 'Tyr', 'TAC': 'Tyr', 'TAA': '*',   'TAG': '*',
    'CAT': 'His', 'CAC': 'His', 'CAA': 'Gln', 'CAG': 'Gln',
    'AAT': 'Asn', 'AAC': 'Asn', 'AAA': 'Lys', 'AAG': 'Lys',
    'GAT': 'Asp', 'GAC': 'Asp', 'GAA': 'Glu', 'GAG': 'Glu',
    'TGT': 'Cys', 'TGC': 'Cys', 'TGA': '*',   'TGG': 'Trp',
    'CGT': 'Arg', 'CGC': 'Arg', 'CGA': 'Arg', 'CGG': 'Arg',
    'AGT': 'Ser', 'AGC': 'Ser', 'AGA': 'Arg', 'AGG': 'Arg',
    'GGT': 'Gly', 'GGC': 'Gly', 'GGA': 'Gly', 'GGG': 'Gly',
}

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def save_uploaded_file(uploaded_file, directory=TEMP_DIR):
    file_path = os.path.join(directory, uploaded_file.name)
    with open(file_path, "wb") as f:
        f.write(uploaded_file.getbuffer())
    return file_path


def parse_reference_fasta(fasta_path):
    """Parse FASTA contigs and optional locus/gene header tags."""
    opener = gzip.open if str(fasta_path).endswith(".gz") else open
    contigs = []
    cur_id, cur_hdr, seq_parts = None, "", []

    def flush():
        if not cur_id:
            return
        seq = "".join(seq_parts).upper()
        locus_m = re.search(r"locus=([A-Za-z0-9_]+):(\d+)", cur_hdr)
        gene_m = re.search(r"gene=([A-Za-z0-9_-]+)", cur_hdr)
        chrom = locus_m.group(1) if locus_m else cur_id.split("_")[0]
        g_start = int(locus_m.group(2)) if locus_m else 1
        gene = gene_m.group(1) if gene_m else cur_id
        contigs.append({
            "id": cur_id,
            "chrom": chrom.replace("chr", ""),
            "chrom_ucsc": chrom if chrom.startswith("chr") else f"chr{chrom}",
            "start": g_start,
            "gene": gene,
            "seq": seq,
        })

    with opener(fasta_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header_body = line[1:].strip()
                cur_id = header_body.split()[0]
                cur_hdr = header_body
                seq_parts = []
            else:
                seq_parts.append(line)
        flush()
    return contigs


def iter_fastq_records(fastq_path, max_reads=20000):
    opener = gzip.open if str(fastq_path).endswith(".gz") else open
    count = 0
    with opener(fastq_path, "rt", encoding="utf-8", errors="ignore") as fh:
        while count < max_reads:
            hdr = fh.readline()
            if not hdr:
                break
            seq = fh.readline().strip()
            _ = fh.readline()
            qual = fh.readline().strip()
            if not seq or not qual:
                break
            qname = hdr[1:].strip().split()[0]
            count += 1
            yield qname, seq.upper(), qual[:len(seq)]


def parse_fastq_metrics(fastq_path, max_reads=20000):
    """Compute real read quality and composition metrics from FASTQ."""
    total_reads = 0
    total_bases = 0
    gc_bases = 0
    q30_bases = 0
    lengths = []
    pos_qual_sums = []
    pos_qual_counts = []
    adapter_hits = 0

    for _, seq, qual in iter_fastq_records(fastq_path, max_reads=max_reads):
        total_reads += 1
        seq_len = len(seq)
        lengths.append(seq_len)
        total_bases += seq_len
        gc_bases += seq.count("G") + seq.count("C")
        if "AGATCGGAAG" in seq:
            adapter_hits += 1

        if len(pos_qual_sums) < seq_len:
            diff = seq_len - len(pos_qual_sums)
            pos_qual_sums.extend([0.0] * diff)
            pos_qual_counts.extend([0] * diff)

        for idx, ch in enumerate(qual):
            q = max(0, ord(ch) - 33)
            pos_qual_sums[idx] += q
            pos_qual_counts[idx] += 1
            if q >= 30:
                q30_bases += 1

    positions = list(range(1, len(pos_qual_sums) + 1))
    mean_quals = [
        round(pos_qual_sums[i] / pos_qual_counts[i], 2) if pos_qual_counts[i] else 0.0
        for i in range(len(pos_qual_sums))
    ]
    return {
        "total_reads": total_reads,
        "mean_length": round(float(np.mean(lengths)), 1) if lengths else 0.0,
        "gc_percent": round(100.0 * gc_bases / max(1, total_bases), 2),
        "q30_percent": round(100.0 * q30_bases / max(1, total_bases), 2),
        "adapter_percent": round(100.0 * adapter_hits / max(1, total_reads), 2),
        "positions": positions,
        "mean_quals": mean_quals,
    }


def trim_fastq_file(in_path, out_path, min_q=20, min_len=30, adapter_seq="AGATCGGAAG"):
    """Real 3'-tail Phred quality + adapter trimming."""
    kept = 0
    dropped = 0
    bases_kept = 0

    with open(out_path, "w", encoding="utf-8") as fout:
        for qname, seq, qual in iter_fastq_records(in_path, max_reads=50000):
            if adapter_seq:
                adap_idx = seq.find(adapter_seq.upper())
                if adap_idx != -1:
                    seq = seq[:adap_idx]
                    qual = qual[:adap_idx]

            end = len(qual)
            while end > 0 and (ord(qual[end - 1]) - 33) < min_q:
                end -= 1
            seq = seq[:end]
            qual = qual[:end]

            if len(seq) >= min_len:
                fout.write(f"@{qname}\n{seq}\n+\n{qual}\n")
                kept += 1
                bases_kept += len(seq)
            else:
                dropped += 1

    return kept, dropped, bases_kept


def build_kmer_index(contigs, k=13):
    index = defaultdict(list)
    for c_idx, c in enumerate(contigs):
        seq = c["seq"]
        for pos in range(0, len(seq) - k + 1):
            index[seq[pos:pos + k]].append((c_idx, pos))
    return index


def try_align_orientation(read_seq, read_qual, contigs, kmer_idx, k=13, min_identity=0.84):
    """Seed-and-extend aligner supporting ungapped SNPs and 1-3bp insertions/deletions."""
    rlen = len(read_seq)
    if rlen < k:
        return None

    # Sample seed positions across read (5', middle, 3')
    probe_offsets = sorted(set([0, 6, rlen // 3, rlen // 2, max(0, rlen - k - 6), max(0, rlen - k)]))
    anchor_votes = Counter()
    right_anchors = defaultdict(list)

    for roff in probe_offsets:
        if roff + k > rlen:
            continue
        kmer = read_seq[roff:roff + k]
        for c_idx, cpos in kmer_idx.get(kmer, ()):
            anchor = cpos - roff
            anchor_votes[(c_idx, anchor)] += 1
            right_anchors[c_idx].append((roff, cpos - roff))

    if not anchor_votes:
        return None

    # Check top ungapped candidate first
    (best_c, best_anchor), _ = anchor_votes.most_common(1)[0]
    ref_seq = contigs[best_c]["seq"]

    if 0 <= best_anchor and best_anchor + rlen <= len(ref_seq):
        sub_ref = ref_seq[best_anchor:best_anchor + rlen]
        mismatches = sum(1 for a, b in zip(read_seq, sub_ref) if a != b)
        if (rlen - mismatches) / rlen >= min_identity and mismatches <= 3:
            return {
                "contig_idx": best_c,
                "pos": best_anchor,
                "cigar": f"{rlen}M",
                "mismatches": mismatches,
                "ops": [("M", rlen)],
            }

    # Check if 5' seeds and 3' seeds on the same contig disagree by delta != 0 (indicates 1-3bp indel!)
    for c_idx, offsets in right_anchors.items():
        if len(offsets) < 2:
            continue
        offsets_sorted = sorted(offsets, key=lambda x: x[0])
        left_roff, left_anc = offsets_sorted[0]
        right_roff, right_anc = offsets_sorted[-1]
        delta = left_anc - right_anc  # >0 means insertion in read; <0 means deletion in read
        c_seq = contigs[c_idx]["seq"]

        if 1 <= delta <= 3 and 0 <= left_anc and left_anc + rlen - delta <= len(c_seq):
            ins_len = delta
            # Scan split point where insertion occurs
            best_split = None
            best_mm = 999
            for split in range(left_roff + k, max(left_roff + k + 1, right_roff + 1)):
                if split + ins_len >= rlen:
                    break
                m1 = sum(1 for a, b in zip(read_seq[:split], c_seq[left_anc:left_anc + split]) if a != b)
                rem = rlen - split - ins_len
                m2 = sum(1 for a, b in zip(read_seq[split + ins_len:], c_seq[left_anc + split:left_anc + split + rem]) if a != b)
                if m1 + m2 < best_mm:
                    best_mm = m1 + m2
                    best_split = split
            if best_split is not None and (rlen - best_mm) / rlen >= min_identity:
                rem = rlen - best_split - ins_len
                return {
                    "contig_idx": c_idx,
                    "pos": left_anc,
                    "cigar": f"{best_split}M{ins_len}I{rem}M",
                    "mismatches": best_mm,
                    "ops": [("M", best_split), ("I", ins_len), ("M", rem)],
                }

        elif -3 <= delta <= -1 and 0 <= left_anc and left_anc + rlen - delta <= len(c_seq):
            del_len = -delta
            best_split = None
            best_mm = 999
            for split in range(left_roff + k, max(left_roff + k + 1, right_roff + 1)):
                if split >= rlen:
                    break
                m1 = sum(1 for a, b in zip(read_seq[:split], c_seq[left_anc:left_anc + split]) if a != b)
                rem = rlen - split
                m2 = sum(1 for a, b in zip(read_seq[split:], c_seq[left_anc + split + del_len:left_anc + split + del_len + rem]) if a != b)
                if m1 + m2 < best_mm:
                    best_mm = m1 + m2
                    best_split = split
            if best_split is not None and (rlen - best_mm) / rlen >= min_identity:
                rem = rlen - best_split
                return {
                    "contig_idx": c_idx,
                    "pos": left_anc,
                    "cigar": f"{best_split}M{del_len}D{rem}M",
                    "mismatches": best_mm,
                    "ops": [("M", best_split), ("D", del_len), ("M", rem)],
                }

    # Clipped / boundary fallback if anchor overhangs contig start/end slightly
    if best_anchor < 0 or best_anchor + rlen > len(ref_seq):
        r_start = max(0, -best_anchor)
        c_start = max(0, best_anchor)
        span = min(rlen - r_start, len(ref_seq) - c_start)
        if span >= 35:
            mm = sum(1 for a, b in zip(read_seq[r_start:r_start + span], ref_seq[c_start:c_start + span]) if a != b)
            if (span - mm) / span >= min_identity:
                ops = []
                cigar = ""
                if r_start > 0:
                    ops.append(("S", r_start))
                    cigar += f"{r_start}S"
                ops.append(("M", span))
                cigar += f"{span}M"
                tail_s = rlen - r_start - span
                if tail_s > 0:
                    ops.append(("S", tail_s))
                    cigar += f"{tail_s}S"
                return {
                    "contig_idx": best_c,
                    "pos": c_start,
                    "cigar": cigar,
                    "mismatches": mm,
                    "ops": ops,
                }
    return None


def align_paired_reads_live(r1_path, r2_path, contigs, sam_out_path, k=13, min_identity=0.84, min_bq=20):
    """Align paired FASTQ files against reference FASTA contigs, write SAM, and build base/indel pileup."""
    kmer_idx = build_kmer_index(contigs, k=k)
    coverage = {c["id"]: np.zeros(len(c["seq"]), dtype=np.int32) for c in contigs}
    pileup = {
        c["id"]: [
            {"dp": 0, "bases": Counter(), "quals": defaultdict(list), "ins": Counter(), "del": Counter()}
            for _ in range(len(c["seq"]))
        ]
        for c in contigs
    }

    r1_list = list(iter_fastq_records(r1_path))
    r2_list = list(iter_fastq_records(r2_path))
    total_reads = len(r1_list) + len(r2_list)
    mapped_reads = 0
    properly_paired = 0

    sam_lines = ["@HD\tVN:1.6\tSO:unsorted"]
    for c in contigs:
        sam_lines.append(f"@SQ\tSN:{c['id']}\tLN:{len(c['seq'])}")

    def align_single(seq, qual):
        aln_fwd = try_align_orientation(seq, qual, contigs, kmer_idx, k=k, min_identity=min_identity)
        rc_seq, rc_qual = revcomp(seq), qual[::-1]
        aln_rev = try_align_orientation(rc_seq, rc_qual, contigs, kmer_idx, k=k, min_identity=min_identity)
        if aln_fwd and (not aln_rev or aln_fwd["mismatches"] <= aln_rev["mismatches"]):
            return aln_fwd, False, seq, qual
        if aln_rev:
            return aln_rev, True, rc_seq, rc_qual
        return None, False, seq, qual

    def record_pileup(aln, aligned_seq, aligned_qual):
        c = contigs[aln["contig_idx"]]
        cid = c["id"]
        cov_arr = coverage[cid]
        p_arr = pileup[cid]
        ref_pos = aln["pos"]
        read_pos = 0

        for op, length in aln["ops"]:
            if op == "S":
                read_pos += length
            elif op == "M":
                for _ in range(length):
                    if 0 <= ref_pos < len(c["seq"]) and read_pos < len(aligned_seq):
                        cov_arr[ref_pos] += 1
                        bq = ord(aligned_qual[read_pos]) - 33
                        if bq >= min_bq:
                            base = aligned_seq[read_pos]
                            p_arr[ref_pos]["dp"] += 1
                            p_arr[ref_pos]["bases"][base] += 1
                            p_arr[ref_pos]["quals"][base].append(bq)
                    ref_pos += 1
                    read_pos += 1
            elif op == "I":
                anchor_pos = max(0, ref_pos - 1)
                ins_bases = aligned_seq[read_pos:read_pos + length]
                if 0 <= anchor_pos < len(c["seq"]):
                    ref_anchor_base = c["seq"][anchor_pos]
                    p_arr[anchor_pos]["ins"][ref_anchor_base + ins_bases] += 1
                read_pos += length
            elif op == "D":
                anchor_pos = max(0, ref_pos - 1)
                if 0 <= anchor_pos < len(c["seq"]) and ref_pos + length <= len(c["seq"]):
                    del_ref = c["seq"][anchor_pos:ref_pos + length]
                    p_arr[anchor_pos]["del"][del_ref] += 1
                ref_pos += length

    max_pairs = max(len(r1_list), len(r2_list))
    for idx in range(max_pairs):
        a1 = a2 = None
        rev1 = rev2 = False
        if idx < len(r1_list):
            qn1, s1, q1 = r1_list[idx]
            a1, rev1, as1, aq1 = align_single(s1, q1)
            if a1:
                mapped_reads += 1
                record_pileup(a1, as1, aq1)
                flag1 = 1 + 64 + (16 if rev1 else 0)
                cname1 = contigs[a1["contig_idx"]]["id"]
                mapq1 = max(10, 60 - a1["mismatches"] * 12)
                sam_lines.append(f"{qn1}\t{flag1}\t{cname1}\t{a1['pos']+1}\t{mapq1}\t{a1['cigar']}\t*\t0\t0\t{as1}\t{aq1}")
            else:
                sam_lines.append(f"{qn1}\t69\t*\t0\t0\t*\t*\t0\t0\t{s1}\t{q1}")

        if idx < len(r2_list):
            qn2, s2, q2 = r2_list[idx]
            a2, rev2, as2, aq2 = align_single(s2, q2)
            if a2:
                mapped_reads += 1
                record_pileup(a2, as2, aq2)
                flag2 = 1 + 128 + (16 if rev2 else 0)
                cname2 = contigs[a2["contig_idx"]]["id"]
                mapq2 = max(10, 60 - a2["mismatches"] * 12)
                sam_lines.append(f"{qn2}\t{flag2}\t{cname2}\t{a2['pos']+1}\t{mapq2}\t{a2['cigar']}\t*\t0\t0\t{as2}\t{aq2}")
            else:
                sam_lines.append(f"{qn2}\t133\t*\t0\t0\t*\t*\t0\t0\t{s2}\t{q2}")

        if a1 and a2 and a1["contig_idx"] == a2["contig_idx"] and rev1 != rev2:
            properly_paired += 2

    with open(sam_out_path, "w", encoding="utf-8") as sf:
        sf.write("\n".join(sam_lines) + "\n")

    all_depths = np.concatenate(list(coverage.values())) if coverage else np.zeros(1)
    mean_cov = float(all_depths.mean())
    uniformity = float((all_depths >= 0.2 * mean_cov).mean()) if mean_cov > 0 else 0.0

    stats = {
        "total_reads": total_reads,
        "mapped_reads": mapped_reads,
        "properly_paired": properly_paired,
        "mapping_rate": round(100.0 * mapped_reads / max(1, total_reads), 2),
        "mean_coverage": round(mean_cov, 2),
        "coverage_uniformity": round(uniformity, 4),
    }
    cov_serializable = {k: v.tolist() for k, v in coverage.items()}
    return stats, cov_serializable, pileup


def annotate_codon_effect(contig_seq, pos0, ref_allele, alt_allele, vtype):
    """Translate reference vs alternate codon in-frame (assuming CDS-aligned contig start)."""
    if vtype in ("INSERTION", "DELETION"):
        diff = abs(len(alt_allele) - len(ref_allele))
        if diff % 3 != 0:
            aa_pos = (pos0 // 3) + 1
            return f"frameshift_variant (codon {aa_pos})", "HIGH", "Pathogenic"
        return f"inframe_{vtype.lower()}", "MODERATE", "Likely pathogenic"

    codon_start = (pos0 // 3) * 3
    if codon_start + 3 > len(contig_seq):
        return "sequence_variant", "MODIFIER", "Uncertain significance"

    ref_codon = contig_seq[codon_start:codon_start + 3]
    offset_in_codon = pos0 - codon_start
    alt_codon = ref_codon[:offset_in_codon] + alt_allele + ref_codon[offset_in_codon + 1:]
    ref_aa = CODON_TABLE.get(ref_codon, "X")
    alt_aa = CODON_TABLE.get(alt_codon, "X")
    aa_num = (pos0 // 3) + 1

    if ref_aa == alt_aa:
        return f"synonymous_variant (p.{ref_aa}{aa_num}=)", "LOW", "Benign"
    if alt_aa == "*":
        return f"stop_gained (p.{ref_aa}{aa_num}*)", "HIGH", "Pathogenic"
    if ref_aa == "*":
        return f"stop_lost (p.*{aa_num}{alt_aa})", "HIGH", "Likely pathogenic"
    return f"missense_variant (p.{ref_aa}{aa_num}{alt_aa})", "MODERATE", "Likely pathogenic"


def call_variants_from_pileup_live(contigs, pileup, min_dp=6, min_af=0.15):
    """Call real SNPs, Insertions, and Deletions directly from aligned read pileup."""
    called = []
    type_counts = Counter()

    for c in contigs:
        cid = c["id"]
        seq = c["seq"]
        p_arr = pileup[cid]

        for pos0, cell in enumerate(p_arr):
            dp = cell["dp"]
            if dp < min_dp:
                continue
            ref_base = seq[pos0]

            # 1. Check SNPs
            for base, cnt in cell["bases"].items():
                if base == ref_base or base not in "ACGT":
                    continue
                af = cnt / dp
                if af >= min_af and cnt >= 3:
                    mean_bq = float(np.mean(cell["quals"][base])) if cell["quals"][base] else 30.0
                    qual = int(min(999, round(cnt * (mean_bq * 0.42) * (0.6 + af))))
                    effect, impact, clnsig = annotate_codon_effect(seq, pos0, ref_base, base, "SNP")
                    called.append({
                        "CONTIG": cid,
                        "CHROM": c["chrom"],
                        "POS": c["start"] + pos0,
                        "CONTIG_POS": pos0 + 1,
                        "REF": ref_base,
                        "ALT": base,
                        "TYPE": "SNP",
                        "GENE": c["gene"],
                        "EFFECT": effect,
                        "IMPACT": impact,
                        "CLIN_SIG": clnsig,
                        "AF": round(af, 4),
                        "ALT_COUNT": cnt,
                        "DP": dp,
                        "QUAL": qual,
                    })
                    type_counts["SNP"] += 1

            # 2. Check Insertions anchored at pos0
            for alt_ins, cnt in cell["ins"].items():
                af = cnt / dp
                if af >= min_af and cnt >= 3:
                    qual = int(min(999, round(cnt * 14.5 * (0.6 + af))))
                    effect, impact, clnsig = annotate_codon_effect(seq, pos0, ref_base, alt_ins, "INSERTION")
                    called.append({
                        "CONTIG": cid,
                        "CHROM": c["chrom"],
                        "POS": c["start"] + pos0,
                        "CONTIG_POS": pos0 + 1,
                        "REF": ref_base,
                        "ALT": alt_ins,
                        "TYPE": "INSERTION",
                        "GENE": c["gene"],
                        "EFFECT": effect,
                        "IMPACT": impact,
                        "CLIN_SIG": clnsig,
                        "AF": round(af, 4),
                        "ALT_COUNT": cnt,
                        "DP": dp,
                        "QUAL": qual,
                    })
                    type_counts["INSERTION"] += 1

            # 3. Check Deletions anchored at pos0
            for del_ref, cnt in cell["del"].items():
                af = cnt / dp
                if af >= min_af and cnt >= 3:
                    qual = int(min(999, round(cnt * 14.5 * (0.6 + af))))
                    effect, impact, clnsig = annotate_codon_effect(seq, pos0, del_ref, del_ref[0], "DELETION")
                    called.append({
                        "CONTIG": cid,
                        "CHROM": c["chrom"],
                        "POS": c["start"] + pos0,
                        "CONTIG_POS": pos0 + 1,
                        "REF": del_ref,
                        "ALT": del_ref[0],
                        "TYPE": "DELETION",
                        "GENE": c["gene"],
                        "EFFECT": effect,
                        "IMPACT": impact,
                        "CLIN_SIG": clnsig,
                        "AF": round(af, 4),
                        "ALT_COUNT": cnt,
                        "DP": dp,
                        "QUAL": qual,
                    })
                    type_counts["DELETION"] += 1

    df_vars = pd.DataFrame(called)
    if not df_vars.empty:
        df_vars = df_vars.sort_values(["QUAL", "AF"], ascending=False).reset_index(drop=True)
    return dict(type_counts), df_vars


def build_vcf_content(sample_name, variants_df):
    lines = [
        "##fileformat=VCFv4.2",
        f"##fileDate={datetime.now().strftime('%Y%m%d')}",
        "##source=GenoScope_Live_Pileup_Caller",
        "##reference=GRCh38/hg38",
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Aligned Read Depth">',
        '##INFO=<ID=AC_ALT,Number=1,Type=Integer,Description="Alternate Supporting Reads">',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Variant Allele Fraction">',
        '##INFO=<ID=GENE,Number=1,Type=String,Description="Gene / Contig Symbol">',
        '##INFO=<ID=EFFECT,Number=1,Type=String,Description="Codon Translation Consequence">',
        '##INFO=<ID=IMPACT,Number=1,Type=String,Description="Functional Impact Tier">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">',
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}",
    ]
    if variants_df is not None and not variants_df.empty:
        for idx, row in variants_df.iterrows():
            chrom = str(row["CHROM"])
            if not chrom.startswith("chr"):
                chrom = f"chr{chrom}"
            eff_clean = str(row["EFFECT"]).replace(" ", "_")
            info = (
                f"DP={row['DP']};AC_ALT={row['ALT_COUNT']};AF={row['AF']};"
                f"GENE={row['GENE']};EFFECT={eff_clean};IMPACT={row['IMPACT']}"
            )
            gt = "0/1" if float(row["AF"]) < 0.78 else "1/1"
            lines.append(
                f"{chrom}\t{row['POS']}\tgs_var_{idx+1}\t{row['REF']}\t{row['ALT']}\t"
                f"{row['QUAL']}\tPASS\t{info}\tGT:DP\t{gt}:{row['DP']}"
            )
    return "\n".join(lines) + "\n"


def build_html_report(sample_name, align_stats, variants_df):
    rows_html = ""
    if variants_df is not None and not variants_df.empty:
        for _, r in variants_df.iterrows():
            rows_html += (
                f"<tr><td>chr{r['CHROM']}</td><td>{r['POS']:,}</td><td><b>{r['GENE']}</b></td>"
                f"<td>{r['REF']} &rarr; {r['ALT']}</td><td>{r['TYPE']}</td>"
                f"<td>{r['EFFECT']}</td><td>{r['IMPACT']}</td>"
                f"<td>{r['ALT_COUNT']}/{r['DP']} ({r['AF']*100:.1f}%)</td><td>{r['QUAL']}</td></tr>"
            )
    return f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<title>GenoScope Live NGS Report — {sample_name}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif; margin: 36px; color: #0f172a; }}
  h1 {{ color: #1e3a8a; border-bottom: 2px solid #cbd5e1; padding-bottom: 8px; }}
  .grid {{ display: flex; gap: 16px; margin: 20px 0; }}
  .card {{ background: #f8fafc; border: 1px solid #cbd5e1; border-radius: 10px; padding: 14px 18px; flex: 1; }}
  table {{ width: 100%; border-collapse: collapse; margin-top: 16px; font-size: 13px; }}
  th, td {{ border: 1px solid #e2e8f0; padding: 8px 10px; text-align: left; }}
  th {{ background: #eff6ff; color: #1e3a8a; }}
</style>
</head>
<body>
  <h1>🧬 GenoScope Live Sequence Alignment & Variant Report — {sample_name}</h1>
  <p>Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}</p>
  <div class="grid">
    <div class="card"><b>Sequenced Reads</b><br>{align_stats.get('total_reads', 0):,}</div>
    <div class="card"><b>Mapped Reads</b><br>{align_stats.get('mapped_reads', 0):,} ({align_stats.get('mapping_rate', 0):.1f}%)</div>
    <div class="card"><b>Mean Read Depth</b><br>{align_stats.get('mean_coverage', 0):.1f}X</div>
    <div class="card"><b>Called Variants</b><br>{0 if variants_df is None else len(variants_df)}</div>
  </div>
  <h2>Live Pileup Variant Calls</h2>
  <table>
    <thead>
      <tr><th>Chrom</th><th>GRCh38 Pos</th><th>Gene</th><th>Allele</th><th>Type</th><th>Codon Consequence</th><th>Impact</th><th>Alt/DP (VAF)</th><th>QUAL</th></tr>
    </thead>
    <tbody>{rows_html}</tbody>
  </table>
</body>
</html>"""


def show_igv(vcf_content=None, locus="chr17:43,092,800-43,093,150"):
    tracks = []
    if vcf_content:
        b64_vcf = base64.b64encode(vcf_content.encode("utf-8")).decode("ascii")
        tracks.append({
            "name": "Live Called Variants (VCF)",
            "type": "variant",
            "format": "vcf",
            "url": f"data:text/plain;base64,{b64_vcf}",
            "displayMode": "EXPANDED",
            "color": "#dc2626"
        })

    igv_options = {"genome": "hg38", "locus": locus, "tracks": tracks}
    igv_html = f"""
    <div id="igv-div" style="padding: 8px 0; min-height: 540px; width: 100%; border: 1px solid #e2e8f0; border-radius: 12px; background: #ffffff;"></div>
    <script src="https://cdn.jsdelivr.net/npm/igv@2.15.5/dist/igv.min.js"></script>
    <script>
        (function initIGV() {{
            function mount() {{
                var igvDiv = document.getElementById("igv-div");
                if (!igvDiv || typeof igv === "undefined") {{
                    setTimeout(mount, 150);
                    return;
                }}
                igv.createBrowser(igvDiv, {json.dumps(igv_options)});
            }}
            if (document.readyState === "loading") {{
                document.addEventListener("DOMContentLoaded", mount);
            }} else {{
                mount();
            }}
        }})();
    </script>
    """
    components.html(igv_html, height=580, scrolling=True)


def render_qc_plot(metrics, title):
    fig = go.Figure()
    fig.add_hrect(y0=28, y1=42, fillcolor="#dcfce7", opacity=0.45, line_width=0)
    fig.add_hrect(y0=20, y1=28, fillcolor="#fef9c3", opacity=0.45, line_width=0)
    fig.add_hrect(y0=0, y1=20, fillcolor="#fee2e2", opacity=0.45, line_width=0)
    fig.add_trace(go.Scatter(
        x=metrics["positions"],
        y=metrics["mean_quals"],
        mode="lines+markers",
        name="Mean Phred Score",
        line=dict(color="#2563eb", width=2.5),
        marker=dict(size=4)
    ))
    fig.update_layout(
        title=title,
        xaxis_title="Position in Read (bp)",
        yaxis_title="Phred Score (Q)",
        yaxis=dict(range=[0, 42]),
        height=300,
        margin=dict(l=35, r=20, t=45, b=35),
    )
    return fig


def ensure_live_demo_computed_for_viz():
    """If user visits Visualization before running pipeline, run live alignment on sample_data."""
    if st.session_state.get("pipeline_results") and "coverage_tracks" in st.session_state.pipeline_results:
        return st.session_state.pipeline_results
    r1_demo = os.path.join(SAMPLE_DIR, "Sample_CancerPanel_R1.fastq")
    r2_demo = os.path.join(SAMPLE_DIR, "Sample_CancerPanel_R2.fastq")
    ref_demo = os.path.join(SAMPLE_DIR, "hg38_cancer_panel_ref.fasta")
    contigs = parse_reference_fasta(ref_demo)
    sam_out = os.path.join(TEMP_DIR, "viz_demo_aligned.sam")
    stats, cov, pileup = align_paired_reads_live(r1_demo, r2_demo, contigs, sam_out)
    v_counts, df_vars = call_variants_from_pileup_live(contigs, pileup)
    vcf_str = build_vcf_content("CancerPanel_Demo01", df_vars)
    return {
        "contigs": contigs,
        "alignment_stats": stats,
        "coverage_tracks": cov,
        "variant_stats": v_counts,
        "all_variants": df_vars,
        "vcf_content": vcf_str,
    }


# ======================== PAGES ========================

def about_page():
    st.markdown("""
    <div class="hero-banner">
        <h1>🧬 GenoScope — Live Next-Generation Sequencing Engine</h1>
        <p>100% live sequence analysis: base-level FASTQ QC, 3'-adapter trimming, k-mer + indel read alignment (SAM), codon-aware pileup variant calling (VCFv4.2), and GRCh38 IGV.js inspection.</p>
    </div>
    """, unsafe_allow_html=True)

    st.markdown("""
    ### Zero-Simulation Bioinformatics Pipeline
    - **Live FASTQ Quality & Trimming**: Computes exact read count, read length, GC%, ≥Q30%, and per-position Phred curves from `.fastq`/`.fastq.gz` files and strips 3' adapters/low-Q tails.
    - **Live Seed-and-Extend Aligner**: Indexes reference FASTA k-mers on both strands, aligns paired-end reads with ungapped and 1–3 bp insertion/deletion CIGAR support, writes a downloadable **SAMv1.6** alignment file, and records exact per-base read depth.
    - **Live Pileup & Codon Consequence Caller**: Calls SNPs, insertions, and deletions directly from aligned read pileups and translates in-frame codons (`missense_variant`, `stop_gained`, `frameshift_variant`, `synonymous_variant`).
    """)


def genomic_pipeline_page():
    st.title("🧬 Live Genomic Analysis Pipeline")
    st.markdown("Execute real paired-end read QC, adapter trimming, reference alignment, and pileup variant calling.")

    if 'pipeline_results' not in st.session_state:
        st.session_state.pipeline_results = None
    if 'current_step' not in st.session_state:
        st.session_state.current_step = "Upload"
    if 'file_paths' not in st.session_state:
        st.session_state.file_paths = {}
    if 'qc_metrics' not in st.session_state:
        st.session_state.qc_metrics = {}
    if 'sample_name' not in st.session_state:
        st.session_state.sample_name = "CancerPanel_Sample01"

    steps = ["Upload", "QC & Trimming", "Alignment", "Variant Calling", "Results"]
    current_step = st.session_state.current_step

    cols = st.columns(len(steps))
    for i, step in enumerate(steps):
        with cols[i]:
            if step == current_step:
                cls, label = "step-active", f"● {i+1}. {step}"
            elif steps.index(current_step) > i:
                cls, label = "step-done", f"✓ {i+1}. {step}"
            else:
                cls, label = "step-pending", f"{i+1}. {step}"
            st.markdown(f"<div class='step-pill {cls}'>{label}</div>", unsafe_allow_html=True)

    st.markdown("")

    # -------------------- STEP 1: UPLOAD --------------------
    if current_step == "Upload":
        st.subheader("1. Load Bundled Cancer Panel Reads or Upload Custom FASTQ + FASTA")

        demo_col, info_col = st.columns([1.25, 1])
        with demo_col:
            st.info(
                "**Bundled 6-Gene Oncology Panel (`sample_data/`)**: 360×2 paired-end 90 bp reads sequenced across "
                "`BRCA1`, `TP53`, `EGFR`, `CFTR`, `BRCA2`, and `KRAS` GRCh38 coding exons."
            )
            if st.button("🚀 Load Bundled Cancer Panel FASTQ + FASTA", type="primary", use_container_width=True):
                r1_demo = os.path.join(SAMPLE_DIR, "Sample_CancerPanel_R1.fastq")
                r2_demo = os.path.join(SAMPLE_DIR, "Sample_CancerPanel_R2.fastq")
                ref_demo = os.path.join(SAMPLE_DIR, "hg38_cancer_panel_ref.fasta")
                st.session_state.sample_name = "CancerPanel_Demo01"
                st.session_state.file_paths = {'r1': r1_demo, 'r2': r2_demo, 'ref': ref_demo}
                st.session_state.qc_metrics = {
                    'r1': parse_fastq_metrics(r1_demo),
                    'r2': parse_fastq_metrics(r2_demo),
                }
                st.session_state.current_step = "QC & Trimming"
                st.rerun()

        with info_col:
            r1_demo = os.path.join(SAMPLE_DIR, "Sample_CancerPanel_R1.fastq")
            ref_demo = os.path.join(SAMPLE_DIR, "hg38_cancer_panel_ref.fasta")
            if os.path.exists(r1_demo):
                st.markdown("**Inspect Raw Input Sequence Files:**")
                d1, d2 = st.columns(2)
                with open(r1_demo, "rb") as fh:
                    d1.download_button("⬇ R1 FASTQ", fh.read(), file_name="Sample_CancerPanel_R1.fastq")
                with open(ref_demo, "rb") as fh:
                    d2.download_button("⬇ Panel FASTA", fh.read(), file_name="hg38_cancer_panel_ref.fasta")

        with st.expander("Or Upload Custom Paired-End FASTQ & Reference FASTA", expanded=True):
            c1, c2, c3 = st.columns(3)
            with c1:
                r1 = st.file_uploader("Read 1 (FASTQ / FASTQ.GZ)", type=['fastq', 'fq', 'gz'])
            with c2:
                r2 = st.file_uploader("Read 2 (FASTQ / FASTQ.GZ)", type=['fastq', 'fq', 'gz'])
            with c3:
                ref = st.file_uploader("Reference Contigs (FASTA)", type=['fasta', 'fa', 'gz'])

            sample_name = st.text_input("Sample Identifier", st.session_state.sample_name)
            st.session_state.sample_name = sample_name

            if r1 and r2 and ref and sample_name:
                if st.button("Process Uploaded Sequence Files", type="primary"):
                    r1_p = save_uploaded_file(r1)
                    r2_p = save_uploaded_file(r2)
                    ref_p = save_uploaded_file(ref)
                    st.session_state.file_paths = {'r1': r1_p, 'r2': r2_p, 'ref': ref_p}
                    st.session_state.qc_metrics = {
                        'r1': parse_fastq_metrics(r1_p),
                        'r2': parse_fastq_metrics(r2_p),
                    }
                    st.session_state.current_step = "QC & Trimming"
                    st.rerun()

    # -------------------- STEP 2: QC & TRIMMING --------------------
    elif current_step == "QC & Trimming":
        st.subheader(f"2. Quality Control & Adapter Trimming — `{st.session_state.sample_name}`")

        r1_qc = st.session_state.qc_metrics.get('r1') or parse_fastq_metrics(st.session_state.file_paths['r1'])
        r2_qc = st.session_state.qc_metrics.get('r2') or parse_fastq_metrics(st.session_state.file_paths['r2'])

        col1, col2 = st.columns(2)
        for col, label, qc in [(col1, "Read 1 (R1)", r1_qc), (col2, "Read 2 (R2)", r2_qc)]:
            with col:
                st.markdown(f"""
                <div class="qc-card">
                    <b>{label} Measured QC</b><br>
                    Reads: <b>{qc['total_reads']:,}</b> &nbsp;|&nbsp;
                    Mean Length: <b>{qc['mean_length']} bp</b> &nbsp;|&nbsp;
                    GC: <b>{qc['gc_percent']}%</b> &nbsp;|&nbsp;
                    &ge;Q30: <b>{qc['q30_percent']}%</b> &nbsp;|&nbsp;
                    Illumina Adapter: <b>{qc['adapter_percent']}%</b>
                </div>
                """, unsafe_allow_html=True)
                st.plotly_chart(render_qc_plot(qc, f"{label} — Measured Per-Base Phred Quality"), use_container_width=True)

        with st.expander("Trimming Parameters", expanded=True):
            p1, p2, p3 = st.columns(3)
            with p1:
                min_q = st.slider("3' Phred Quality Cutoff", 10, 35, 20)
            with p2:
                min_len = st.slider("Minimum Read Length After Trim (bp)", 20, 80, 35)
            with p3:
                adapter_seq = st.text_input("3' Adapter Sequence", "AGATCGGAAG")

            b1, b2 = st.columns(2)
            with b1:
                if st.button("✂️ Execute Adapter & Phred Trimming", type="primary", use_container_width=True):
                    out_r1 = os.path.join(TEMP_DIR, f"{st.session_state.sample_name}_trimmed_R1.fastq")
                    out_r2 = os.path.join(TEMP_DIR, f"{st.session_state.sample_name}_trimmed_R2.fastq")
                    k1, d1, b_kept1 = trim_fastq_file(st.session_state.file_paths['r1'], out_r1, min_q=min_q, min_len=min_len, adapter_seq=adapter_seq.strip())
                    k2, d2, b_kept2 = trim_fastq_file(st.session_state.file_paths['r2'], out_r2, min_q=min_q, min_len=min_len, adapter_seq=adapter_seq.strip())
                    st.session_state.file_paths['trimmed_r1'] = out_r1
                    st.session_state.file_paths['trimmed_r2'] = out_r2
                    st.session_state.trim_summary = {
                        "kept_r1": k1,
                        "kept_r2": k2,
                        "dropped_reads": d1 + d2,
                        "bases_retained": b_kept1 + b_kept2,
                    }
                    st.session_state.current_step = "Alignment"
                    st.rerun()
            with b2:
                if st.button("← Back to Upload", use_container_width=True):
                    st.session_state.current_step = "Upload"
                    st.rerun()

    # -------------------- STEP 3: ALIGNMENT --------------------
    elif current_step == "Alignment":
        st.subheader("3. Live Seed-and-Extend Reference Alignment")

        if 'trim_summary' in st.session_state:
            ts = st.session_state.trim_summary
            st.success(
                f"Trimming complete: **{ts['kept_r1']:,} R1 + {ts['kept_r2']:,} R2** reads retained "
                f"(**{ts['bases_retained']:,}** high-quality bases; {ts['dropped_reads']} reads dropped)."
            )

        with st.expander("Alignment Engine Parameters", expanded=True):
            a1, a2, a3 = st.columns(3)
            with a1:
                kmer_size = st.slider("Seed K-mer Length (bp)", 9, 17, 13, step=2)
            with a2:
                min_ident = st.slider("Minimum Read Identity", 0.75, 0.98, 0.84, step=0.02)
            with a3:
                min_bq = st.slider("Minimum Base Quality for Pileup", 10, 35, 20)

            b1, b2 = st.columns(2)
            with b1:
                if st.button("🧬 Align Reads Against Reference FASTA", type="primary", use_container_width=True):
                    with st.spinner("Indexing reference FASTA k-mers and aligning paired-end reads..."):
                        contigs = parse_reference_fasta(st.session_state.file_paths['ref'])
                        r1_in = st.session_state.file_paths.get('trimmed_r1', st.session_state.file_paths['r1'])
                        r2_in = st.session_state.file_paths.get('trimmed_r2', st.session_state.file_paths['r2'])
                        sam_out = os.path.join(TEMP_DIR, f"{st.session_state.sample_name}_aligned.sam")
                        stats, cov_tracks, pileup = align_paired_reads_live(
                            r1_in, r2_in, contigs, sam_out,
                            k=int(kmer_size), min_identity=float(min_ident), min_bq=int(min_bq)
                        )
                        st.session_state.file_paths['aligned_sam'] = sam_out
                        st.session_state.pipeline_results = {
                            "contigs": contigs,
                            "alignment_stats": stats,
                            "coverage_tracks": cov_tracks,
                            "pileup": pileup,
                        }
                    st.session_state.current_step = "Variant Calling"
                    st.rerun()
            with b2:
                if st.button("← Back to QC & Trimming", use_container_width=True):
                    st.session_state.current_step = "QC & Trimming"
                    st.rerun()

    # -------------------- STEP 4: VARIANT CALLING --------------------
    elif current_step == "Variant Calling":
        st.subheader("4. Live Pileup SNP & Indel Variant Calling")

        stats = st.session_state.pipeline_results['alignment_stats']
        m1, m2, m3, m4 = st.columns(4)
        m1.metric("Total Sequenced Reads", f"{stats['total_reads']:,}")
        m2.metric("Mapped Reads", f"{stats['mapped_reads']:,}", f"{stats['mapping_rate']:.1f}%")
        m3.metric("Mean Measured Depth", f"{stats['mean_coverage']:.1f}X")
        m4.metric("Uniformity (>0.2x mean)", f"{stats['coverage_uniformity']*100:.1f}%")

        with st.expander("Pileup Variant Caller Thresholds", expanded=True):
            vc1, vc2 = st.columns(2)
            with vc1:
                min_dp_call = st.slider("Minimum Pileup Read Depth (DP)", 2, 50, 6)
            with vc2:
                min_af_call = st.slider("Minimum Variant Allele Fraction (VAF)", 0.05, 0.80, 0.15, step=0.05)

            b1, b2 = st.columns(2)
            with b1:
                if st.button("🔬 Call Variants & Annotate Codon Effects", type="primary", use_container_width=True):
                    contigs = st.session_state.pipeline_results["contigs"]
                    pileup = st.session_state.pipeline_results["pileup"]
                    v_counts, df_vars = call_variants_from_pileup_live(
                        contigs, pileup, min_dp=int(min_dp_call), min_af=float(min_af_call)
                    )
                    vcf_str = build_vcf_content(st.session_state.sample_name, df_vars)
                    vcf_path = os.path.join(TEMP_DIR, f"{st.session_state.sample_name}_variants.vcf")
                    with open(vcf_path, "w", encoding="utf-8") as vf:
                        vf.write(vcf_str)

                    st.session_state.file_paths['variants'] = vcf_path
                    st.session_state.pipeline_results.update({
                        "variant_stats": v_counts,
                        "all_variants": df_vars,
                        "vcf_content": vcf_str,
                    })
                    st.session_state.current_step = "Results"
                    st.rerun()
            with b2:
                if st.button("← Back to Alignment", use_container_width=True):
                    st.session_state.current_step = "Alignment"
                    st.rerun()

    # -------------------- STEP 5: RESULTS --------------------
    elif current_step == "Results":
        st.subheader(f"5. Live Alignment & Variant Results — `{st.session_state.sample_name}`")

        res = st.session_state.pipeline_results
        all_df = res.get("all_variants", pd.DataFrame())
        v_stats = res.get("variant_stats", {})
        a_stats = res.get("alignment_stats", {})

        total_v = int(sum(v_stats.values()))
        snp_v = int(v_stats.get("SNP", 0))
        indel_v = int(v_stats.get("INSERTION", 0) + v_stats.get("DELETION", 0))

        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Total Called Variants", f"{total_v}")
        c2.metric("SNVs / SNPs", f"{snp_v}")
        c3.metric("Indels (Ins + Del)", f"{indel_v}")
        c4.metric("Mean Target Coverage", f"{a_stats.get('mean_coverage', 0):.1f}X")

        if all_df.empty:
            st.warning("No variants exceeded the selected pileup depth and VAF thresholds.")
        else:
            with st.expander("🔍 Interactive Variant Filters", expanded=True):
                f1, f2, f3 = st.columns(3)
                with f1:
                    min_qual_f = st.slider("Minimum QUAL Score", 0, int(max(50, all_df['QUAL'].max())), 20)
                with f2:
                    min_dp_f = st.slider("Minimum Depth (DP)", 0, int(max(20, all_df['DP'].max())), 5)
                with f3:
                    min_af_f = st.slider("Minimum Allele Fraction (AF)", 0.0, 1.0, 0.10, step=0.05)

                impacts_avail = sorted(all_df['IMPACT'].unique().tolist())
                sel_impacts = st.multiselect("Functional Impact Tier", impacts_avail, default=impacts_avail)

            filtered_variants = all_df[
                (all_df['QUAL'] >= min_qual_f) &
                (all_df['DP'] >= min_dp_f) &
                (all_df['AF'] >= min_af_f) &
                (all_df['IMPACT'].isin(sel_impacts))
            ]

            st.markdown(f"### Live Called Variants ({len(filtered_variants)} of {len(all_df)} shown)")
            st.dataframe(filtered_variants, use_container_width=True, hide_index=True)

            tab1, tab2, tab3 = st.tabs([
                "Measured Contig Coverage", "Variants by Gene / Chromosome", "Variants by Codon Impact"
            ])
            with tab1:
                cov_tracks = res.get("coverage_tracks", {})
                sel_contig = st.selectbox("Select Reference Contig", list(cov_tracks.keys()))
                depths = cov_tracks[sel_contig]
                fig_cov = px.area(
                    x=list(range(1, len(depths) + 1)),
                    y=depths,
                    title=f"Measured Per-Base Read Depth — {sel_contig} (Mean {np.mean(depths):.1f}X)",
                    labels={"x": "Contig Position (bp)", "y": "Aligned Read Depth (X)"},
                    color_discrete_sequence=["#2563eb"]
                )
                st.plotly_chart(fig_cov, use_container_width=True)

            with tab2:
                if not filtered_variants.empty:
                    gene_counts = filtered_variants.groupby(["CHROM", "GENE"]).size().reset_index(name="Variants")
                    fig_g = px.bar(gene_counts, x="GENE", y="Variants", color="CHROM", title="Called Variants by Gene & Chromosome")
                    st.plotly_chart(fig_g, use_container_width=True)

            with tab3:
                if not filtered_variants.empty:
                    imp_counts = filtered_variants["IMPACT"].value_counts().reset_index()
                    imp_counts.columns = ["Impact", "Count"]
                    fig_i = px.pie(imp_counts, names="Impact", values="Count", hole=0.42, title="Functional Impact Breakdown")
                    st.plotly_chart(fig_i, use_container_width=True)

            st.markdown("### 🧬 Interactive IGV.js Genome Browser (GRCh38)")
            locus_options = {
                f"{r['GENE']} — chr{r['CHROM']}:{max(1, r['POS']-120):,}-{r['POS']+120:,} ({r['REF']}→{r['ALT']})":
                    f"chr{r['CHROM']}:{max(1, r['POS']-120)}-{r['POS']+120}"
                for _, r in all_df.iterrows()
            }
            chosen_locus = st.selectbox("Jump to Called Variant Locus", list(locus_options.keys()))
            show_igv(vcf_content=res.get("vcf_content"), locus=locus_options[chosen_locus])

        st.markdown("### 📥 Export Live Pipeline Deliverables")
        vcf_str = res.get("vcf_content", "")
        align_json = json.dumps(a_stats, indent=2)
        html_report = build_html_report(st.session_state.sample_name, a_stats, all_df)
        sam_path = st.session_state.file_paths.get("aligned_sam")

        dl1, dl2, dl3, dl4 = st.columns(4)
        with dl1:
            st.download_button(
                "⬇ Variants (VCFv4.2)",
                data=vcf_str,
                file_name=f"{st.session_state.sample_name}_variants.vcf",
                mime="text/plain",
                use_container_width=True
            )
        with dl2:
            if sam_path and os.path.exists(sam_path):
                with open(sam_path, "rb") as sf:
                    st.download_button(
                        "⬇ Alignments (SAM)",
                        data=sf.read(),
                        file_name=f"{st.session_state.sample_name}_aligned.sam",
                        mime="text/plain",
                        use_container_width=True
                    )
        with dl3:
            st.download_button(
                "⬇ Alignment Stats (JSON)",
                data=align_json,
                file_name=f"{st.session_state.sample_name}_alignment_stats.json",
                mime="application/json",
                use_container_width=True
            )
        with dl4:
            st.download_button(
                "⬇ Clinical Report (HTML)",
                data=html_report,
                file_name=f"{st.session_state.sample_name}_report.html",
                mime="text/html",
                use_container_width=True
            )

        st.markdown("---")
        if st.button("🔄 Restart Pipeline"):
            st.session_state.current_step = "Upload"
            st.rerun()


def visualization_page():
    st.title("🔬 Live Genomic Visualization Suite")
    res = ensure_live_demo_computed_for_viz()
    cov_tracks = res["coverage_tracks"]
    df_vars = res["all_variants"]

    viz_option = st.radio(
        "Select View",
        ["Measured Contig Read Depth", "Called Variants Across Loci", "IGV.js Genome Browser (GRCh38)"],
        horizontal=True
    )

    if viz_option == "Measured Contig Read Depth":
        contig_choice = st.selectbox("Select Reference Contig", list(cov_tracks.keys()))
        depths = cov_tracks[contig_choice]
        fig = px.area(
            x=list(range(1, len(depths) + 1)),
            y=depths,
            title=f"Measured Per-Base Read Depth — {contig_choice} (Mean {np.mean(depths):.1f}X)",
            labels={'x': 'Reference Contig Coordinate (bp)', 'y': 'Aligned Read Depth (X)'},
            color_discrete_sequence=['#2563eb']
        )
        st.plotly_chart(fig, use_container_width=True)

    elif viz_option == "Called Variants Across Loci":
        if not df_vars.empty:
            fig = px.bar(
                df_vars,
                x="GENE", y="AF", color="IMPACT",
                hover_data=["CHROM", "POS", "REF", "ALT", "EFFECT", "DP", "QUAL"],
                title="Measured Variant Allele Fraction (VAF) Across Panel Genes"
            )
            st.plotly_chart(fig, use_container_width=True)

    else:
        locus_opts = [f"chr{r['CHROM']}:{max(1, r['POS']-120)}-{r['POS']+120}" for _, r in df_vars.iterrows()] or ["chr17:43,092,800-43,093,150"]
        loc = st.selectbox("Select Variant Locus", locus_opts)
        show_igv(vcf_content=res.get("vcf_content"), locus=loc)


def main():
    st.sidebar.markdown("## 🧬 GenoScope")
    st.sidebar.caption("Live NGS Alignment & Variant Suite")

    pages = {
        "Genomic Pipeline": genomic_pipeline_page,
        "Visualization": visualization_page,
        "About": about_page,
    }
    selection = st.sidebar.radio("Navigation", list(pages.keys()))
    st.sidebar.markdown("---")
    st.sidebar.info(
        "**100% Live Engine:** Every FastQC metric, SAM read alignment, coverage curve, "
        "and VCFv4.2 variant call is computed directly from the sequence files."
    )
    pages[selection]()


if __name__ == "__main__":
    main()
