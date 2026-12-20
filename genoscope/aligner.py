"""
Pure-Python seed-and-extend k-mer read aligner with SNP, 1-3bp Indel, and soft-clipping CIGAR support.
"""

from __future__ import annotations

import gzip
import re
import shutil
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Tuple
import numpy as np

from .qc import iter_fastq_records, normalize_read_id

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def detect_external_ngs_tools() -> Dict[str, bool]:
    """Check whether external binary bioinformatics CLI tools are installed in PATH."""
    tools = ["fastp", "cutadapt", "bwa", "bowtie2", "minimap2", "samtools", "bcftools"]
    return {t: shutil.which(t) is not None for t in tools}


def parse_reference_fasta(fasta_path: str) -> List[Dict]:
    """Parse FASTA contigs and optional locus=chr:pos / gene=SYMBOL header metadata."""
    opener = gzip.open if str(fasta_path).endswith(".gz") else open
    contigs: List[Dict] = []
    cur_id: Optional[str] = None
    cur_hdr = ""
    seq_parts: List[str] = []

    def flush() -> None:
        if not cur_id:
            return
        seq = "".join(seq_parts).upper()
        locus_m = re.search(r"locus=([A-Za-z0-9_]+):(\d+)", cur_hdr)
        gene_m = re.search(r"gene=([A-Za-z0-9_-]+)", cur_hdr)
        chrom = locus_m.group(1) if locus_m else cur_id.split("_")[0]
        g_start = int(locus_m.group(2)) if locus_m else 1
        gene = gene_m.group(1) if gene_m else cur_id
        clean_chrom = chrom.replace("chr", "")
        contigs.append({
            "id": cur_id,
            "chrom": clean_chrom,
            "chrom_ucsc": chrom if chrom.startswith("chr") else f"chr{clean_chrom}",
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


def build_kmer_index(contigs: List[Dict], k: int = 13) -> Dict[str, List[Tuple[int, int]]]:
    index: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    for c_idx, c in enumerate(contigs):
        seq = c["seq"]
        for pos in range(0, len(seq) - k + 1):
            index[seq[pos : pos + k]].append((c_idx, pos))
    return index


def try_align_orientation(
    read_seq: str,
    read_qual: str,
    contigs: List[Dict],
    kmer_idx: Dict[str, List[Tuple[int, int]]],
    k: int = 13,
    min_identity: float = 0.84,
) -> Optional[Dict]:
    """Seed-and-extend aligner supporting ungapped SNPs, 1-3bp indels, and boundary soft-clips."""
    rlen = len(read_seq)
    if rlen < k:
        return None

    probe_offsets = sorted(set([0, 6, rlen // 3, rlen // 2, max(0, rlen - k - 6), max(0, rlen - k)]))
    anchor_votes: Counter = Counter()
    right_anchors: Dict[int, List[Tuple[int, int]]] = defaultdict(list)

    for roff in probe_offsets:
        if roff + k > rlen:
            continue
        kmer = read_seq[roff : roff + k]
        for c_idx, cpos in kmer_idx.get(kmer, ()):
            anchor = cpos - roff
            anchor_votes[(c_idx, anchor)] += 1
            right_anchors[c_idx].append((roff, anchor))

    if not anchor_votes:
        return None

    (best_c, best_anchor), _ = anchor_votes.most_common(1)[0]
    ref_seq = contigs[best_c]["seq"]

    # 1. Ungapped match/SNP candidate
    if 0 <= best_anchor and best_anchor + rlen <= len(ref_seq):
        sub_ref = ref_seq[best_anchor : best_anchor + rlen]
        mismatches = sum(1 for a, b in zip(read_seq, sub_ref) if a != b)
        if (rlen - mismatches) / rlen >= min_identity and mismatches <= 4:
            return {
                "contig_idx": best_c,
                "pos": best_anchor,
                "ref_span": rlen,
                "cigar": f"{rlen}M",
                "mismatches": mismatches,
                "ops": [("M", rlen)],
            }

    # 2. 1-3bp Insertion / Deletion detection via 5' vs 3' anchor offset delta
    for c_idx, offsets in right_anchors.items():
        if len(offsets) < 2:
            continue
        offsets_sorted = sorted(offsets, key=lambda x: x[0])
        left_roff, left_anc = offsets_sorted[0]
        right_roff, right_anc = offsets_sorted[-1]
        delta = left_anc - right_anc  # >0 => insertion in read; <0 => deletion in read
        c_seq = contigs[c_idx]["seq"]

        if 1 <= delta <= 3 and 0 <= left_anc and left_anc + rlen - delta <= len(c_seq):
            ins_len = delta
            best_split = None
            best_mm = 999
            for split in range(left_roff + k, max(left_roff + k + 1, right_roff + 1)):
                if split + ins_len >= rlen:
                    break
                m1 = sum(1 for a, b in zip(read_seq[:split], c_seq[left_anc : left_anc + split]) if a != b)
                rem = rlen - split - ins_len
                m2 = sum(
                    1
                    for a, b in zip(
                        read_seq[split + ins_len :], c_seq[left_anc + split : left_anc + split + rem]
                    )
                    if a != b
                )
                if m1 + m2 < best_mm:
                    best_mm = m1 + m2
                    best_split = split
            if best_split is not None and (rlen - best_mm) / rlen >= min_identity:
                rem = rlen - best_split - ins_len
                return {
                    "contig_idx": c_idx,
                    "pos": left_anc,
                    "ref_span": best_split + rem,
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
                m1 = sum(1 for a, b in zip(read_seq[:split], c_seq[left_anc : left_anc + split]) if a != b)
                rem = rlen - split
                m2 = sum(
                    1
                    for a, b in zip(
                        read_seq[split:],
                        c_seq[left_anc + split + del_len : left_anc + split + del_len + rem],
                    )
                    if a != b
                )
                if m1 + m2 < best_mm:
                    best_mm = m1 + m2
                    best_split = split
            if best_split is not None and (rlen - best_mm) / rlen >= min_identity:
                rem = rlen - best_split
                return {
                    "contig_idx": c_idx,
                    "pos": left_anc,
                    "ref_span": best_split + del_len + rem,
                    "cigar": f"{best_split}M{del_len}D{rem}M",
                    "mismatches": best_mm,
                    "ops": [("M", best_split), ("D", del_len), ("M", rem)],
                }

    # 3. Contig boundary overhang soft-clipping
    if best_anchor < 0 or best_anchor + rlen > len(ref_seq):
        r_start = max(0, -best_anchor)
        c_start = max(0, best_anchor)
        span = min(rlen - r_start, len(ref_seq) - c_start)
        if span >= 35:
            mm = sum(
                1 for a, b in zip(read_seq[r_start : r_start + span], ref_seq[c_start : c_start + span]) if a != b
            )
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
                    "ref_span": span,
                    "cigar": cigar,
                    "mismatches": mm,
                    "ops": ops,
                }
    return None


def align_paired_reads_live(
    r1_path: str,
    r2_path: str,
    contigs: List[Dict],
    sam_out_path: str,
    k: int = 13,
    min_identity: float = 0.84,
    min_bq: int = 20,
) -> Tuple[Dict, Dict[str, List[int]], Dict]:
    """
    Align paired FASTQ reads (matched by canonical read ID rather than raw index) against reference contigs,
    write standards-compliant SAMv1.6 with mate RNEXT/PNEXT/TLEN, and construct strand-aware pileup.
    """
    kmer_idx = build_kmer_index(contigs, k=k)
    coverage = {c["id"]: np.zeros(len(c["seq"]), dtype=np.int32) for c in contigs}
    pileup = {
        c["id"]: [
            {
                "dp": 0,
                "bases": Counter(),
                "fwd_bases": Counter(),
                "rev_bases": Counter(),
                "quals": defaultdict(list),
                "ins": Counter(),
                "del": Counter(),
            }
            for _ in range(len(c["seq"]))
        ]
        for c in contigs
    }

    r1_records = list(iter_fastq_records(r1_path))
    r2_records = list(iter_fastq_records(r2_path))
    total_reads = len(r1_records) + len(r2_records)
    mapped_reads = 0
    properly_paired = 0
    insert_sizes: List[int] = []

    sam_lines = ["@HD\tVN:1.6\tSO:unsorted", "@PG\tID:genoscope\tPN:GenoScope\tVN:2.0.0"]
    for c in contigs:
        sam_lines.append(f"@SQ\tSN:{c['id']}\tLN:{len(c['seq'])}")

    def align_single(seq: str, qual: str):
        aln_fwd = try_align_orientation(seq, qual, contigs, kmer_idx, k=k, min_identity=min_identity)
        rc_seq, rc_qual = revcomp(seq), qual[::-1]
        aln_rev = try_align_orientation(rc_seq, rc_qual, contigs, kmer_idx, k=k, min_identity=min_identity)
        if aln_fwd and (not aln_rev or aln_fwd["mismatches"] <= aln_rev["mismatches"]):
            return aln_fwd, False, seq, qual
        if aln_rev:
            return aln_rev, True, rc_seq, rc_qual
        return None, False, seq, qual

    def record_pileup(aln: Dict, aligned_seq: str, aligned_qual: str, is_rev: bool) -> None:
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
                            if is_rev:
                                p_arr[ref_pos]["rev_bases"][base] += 1
                            else:
                                p_arr[ref_pos]["fwd_bases"][base] += 1
                            p_arr[ref_pos]["quals"][base].append(bq)
                    ref_pos += 1
                    read_pos += 1
            elif op == "I":
                anchor_pos = max(0, ref_pos - 1)
                ins_bases = aligned_seq[read_pos : read_pos + length]
                if 0 <= anchor_pos < len(c["seq"]):
                    ref_anchor_base = c["seq"][anchor_pos]
                    p_arr[anchor_pos]["ins"][ref_anchor_base + ins_bases] += 1
                read_pos += length
            elif op == "D":
                anchor_pos = max(0, ref_pos - 1)
                if 0 <= anchor_pos < len(c["seq"]) and ref_pos + length <= len(c["seq"]):
                    del_ref = c["seq"][anchor_pos : ref_pos + length]
                    p_arr[anchor_pos]["del"][del_ref] += 1
                ref_pos += length

    # Pair records by normalized read ID so mate trimming never desynchronizes pairs
    r2_by_id = {normalize_read_id(qn): (qn, s, q) for qn, s, q in r2_records}
    used_r2_ids = set()

    for qn1, s1, q1 in r1_records:
        rid = normalize_read_id(qn1)
        mate2 = r2_by_id.get(rid)
        a1, rev1, as1, aq1 = align_single(s1, q1)

        if mate2 is not None:
            used_r2_ids.add(rid)
            qn2, s2, q2 = mate2
            a2, rev2, as2, aq2 = align_single(s2, q2)
            same_contig = bool(a1 and a2 and a1["contig_idx"] == a2["contig_idx"])
            is_proper = bool(same_contig and rev1 != rev2)

            tlen1 = tlen2 = 0
            if same_contig:
                left_edge = min(a1["pos"], a2["pos"])
                right_edge = max(a1["pos"] + a1["ref_span"], a2["pos"] + a2["ref_span"])
                span = right_edge - left_edge
                tlen1 = span if a1["pos"] <= a2["pos"] else -span
                tlen2 = -tlen1
                if is_proper:
                    properly_paired += 2
                    insert_sizes.append(span)

            if a1:
                mapped_reads += 1
                record_pileup(a1, as1, aq1, rev1)
                flag1 = 1 | 64 | (2 if is_proper else 0) | (16 if rev1 else 0) | (8 if not a2 else (32 if rev2 else 0))
                cname1 = contigs[a1["contig_idx"]]["id"]
                rnext1 = "=" if same_contig else (contigs[a2["contig_idx"]]["id"] if a2 else "*")
                pnext1 = (a2["pos"] + 1) if a2 else 0
                mapq1 = max(10, 60 - a1["mismatches"] * 12)
                sam_lines.append(
                    f"{rid}\t{flag1}\t{cname1}\t{a1['pos']+1}\t{mapq1}\t{a1['cigar']}\t{rnext1}\t{pnext1}\t{tlen1}\t{as1}\t{aq1}"
                )
            else:
                flag1 = 1 | 4 | 64 | (8 if not a2 else (32 if rev2 else 0))
                sam_lines.append(f"{rid}\t{flag1}\t*\t0\t0\t*\t*\t0\t0\t{s1}\t{q1}")

            if a2:
                mapped_reads += 1
                record_pileup(a2, as2, aq2, rev2)
                flag2 = 1 | 128 | (2 if is_proper else 0) | (16 if rev2 else 0) | (8 if not a1 else (32 if rev1 else 0))
                cname2 = contigs[a2["contig_idx"]]["id"]
                rnext2 = "=" if same_contig else (contigs[a1["contig_idx"]]["id"] if a1 else "*")
                pnext2 = (a1["pos"] + 1) if a1 else 0
                mapq2 = max(10, 60 - a2["mismatches"] * 12)
                sam_lines.append(
                    f"{rid}\t{flag2}\t{cname2}\t{a2['pos']+1}\t{mapq2}\t{a2['cigar']}\t{rnext2}\t{pnext2}\t{tlen2}\t{as2}\t{aq2}"
                )
            else:
                flag2 = 1 | 4 | 128 | (8 if not a1 else (32 if rev1 else 0))
                sam_lines.append(f"{rid}\t{flag2}\t*\t0\t0\t*\t*\t0\t0\t{s2}\t{q2}")
        else:
            # Singleton R1 read
            if a1:
                mapped_reads += 1
                record_pileup(a1, as1, aq1, rev1)
                flag1 = 16 if rev1 else 0
                cname1 = contigs[a1["contig_idx"]]["id"]
                mapq1 = max(10, 60 - a1["mismatches"] * 12)
                sam_lines.append(f"{rid}\t{flag1}\t{cname1}\t{a1['pos']+1}\t{mapq1}\t{a1['cigar']}\t*\t0\t0\t{as1}\t{aq1}")
            else:
                sam_lines.append(f"{rid}\t4\t*\t0\t0\t*\t*\t0\t0\t{s1}\t{q1}")

    # Singleton R2 reads whose R1 mate was dropped during trimming
    for qn2, s2, q2 in r2_records:
        rid = normalize_read_id(qn2)
        if rid in used_r2_ids:
            continue
        a2, rev2, as2, aq2 = align_single(s2, q2)
        if a2:
            mapped_reads += 1
            record_pileup(a2, as2, aq2, rev2)
            flag2 = 16 if rev2 else 0
            cname2 = contigs[a2["contig_idx"]]["id"]
            mapq2 = max(10, 60 - a2["mismatches"] * 12)
            sam_lines.append(f"{rid}\t{flag2}\t{cname2}\t{a2['pos']+1}\t{mapq2}\t{a2['cigar']}\t*\t0\t0\t{as2}\t{aq2}")
        else:
            sam_lines.append(f"{rid}\t4\t*\t0\t0\t*\t*\t0\t0\t{s2}\t{q2}")

    with open(sam_out_path, "w", encoding="utf-8") as sf:
        sf.write("\n".join(sam_lines) + "\n")

    all_depths = np.concatenate(list(coverage.values())) if coverage else np.zeros(1)
    mean_cov = float(all_depths.mean())
    uniformity = float((all_depths >= 0.2 * mean_cov).mean()) if mean_cov > 0 else 0.0

    stats = {
        "engine": "GenoScope Pure-Python Seed-and-Extend (k-mer + indel CIGAR)",
        "total_reads": total_reads,
        "mapped_reads": mapped_reads,
        "properly_paired": properly_paired,
        "mapping_rate": round(100.0 * mapped_reads / max(1, total_reads), 2),
        "mean_coverage": round(mean_cov, 2),
        "coverage_uniformity": round(uniformity, 4),
        "mean_insert_size": round(float(np.mean(insert_sizes)), 1) if insert_sizes else 0.0,
    }
    cov_serializable = {k_id: v.tolist() for k_id, v in coverage.items()}
    return stats, cov_serializable, pileup
