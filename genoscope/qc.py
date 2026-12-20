"""
FASTQ quality profiling and single/paired-end 3' adapter + Phred quality trimming.
"""

from __future__ import annotations

import gzip
import re
from typing import Dict, Iterator, Tuple
import numpy as np


def normalize_read_id(qname: str) -> str:
    """Strip trailing mate designators (/1, /2) so paired-end mates share one canonical key."""
    return re.sub(r"/[12]$", "", qname.strip())


def iter_fastq_records(fastq_path: str, max_reads: int = 50000) -> Iterator[Tuple[str, str, str]]:
    """Yield (qname, uppercase_sequence, phred33_qual) tuples from .fastq or .fastq.gz."""
    opener = gzip.open if str(fastq_path).endswith(".gz") else open
    count = 0
    with opener(fastq_path, "rt", encoding="utf-8", errors="ignore") as fh:
        while count < max_reads:
            hdr = fh.readline()
            if not hdr:
                break
            seq = fh.readline().strip()
            plus = fh.readline()
            if not plus:
                break
            qual = fh.readline().strip()
            if not seq or not qual:
                break
            qname = hdr[1:].strip().split()[0]
            count += 1
            yield qname, seq.upper(), qual[: len(seq)]


def parse_fastq_metrics(fastq_path: str, max_reads: int = 25000, adapter_prefix: str = "AGATCGGAAG") -> Dict:
    """Compute measured read count, length distribution, GC%, >=Q30%, adapter rate, and per-base Phred scores."""
    total_reads = 0
    total_bases = 0
    gc_bases = 0
    q30_bases = 0
    q20_bases = 0
    lengths = []
    pos_qual_sums = []
    pos_qual_counts = []
    adapter_hits = 0
    adap_upper = adapter_prefix.upper() if adapter_prefix else ""

    for _, seq, qual in iter_fastq_records(fastq_path, max_reads=max_reads):
        total_reads += 1
        seq_len = len(seq)
        lengths.append(seq_len)
        total_bases += seq_len
        gc_bases += seq.count("G") + seq.count("C")
        if adap_upper and adap_upper in seq:
            adapter_hits += 1

        if len(pos_qual_sums) < seq_len:
            diff = seq_len - len(pos_qual_sums)
            pos_qual_sums.extend([0.0] * diff)
            pos_qual_counts.extend([0] * diff)

        for idx, ch in enumerate(qual):
            q = max(0, ord(ch) - 33)
            pos_qual_sums[idx] += q
            pos_qual_counts[idx] += 1
            if q >= 20:
                q20_bases += 1
            if q >= 30:
                q30_bases += 1

    positions = list(range(1, len(pos_qual_sums) + 1))
    mean_quals = [
        round(pos_qual_sums[i] / pos_qual_counts[i], 2) if pos_qual_counts[i] else 0.0
        for i in range(len(pos_qual_sums))
    ]
    return {
        "total_reads": total_reads,
        "total_bases": total_bases,
        "mean_length": round(float(np.mean(lengths)), 1) if lengths else 0.0,
        "min_length": int(min(lengths)) if lengths else 0,
        "max_length": int(max(lengths)) if lengths else 0,
        "gc_percent": round(100.0 * gc_bases / max(1, total_bases), 2),
        "q20_percent": round(100.0 * q20_bases / max(1, total_bases), 2),
        "q30_percent": round(100.0 * q30_bases / max(1, total_bases), 2),
        "adapter_percent": round(100.0 * adapter_hits / max(1, total_reads), 2),
        "positions": positions,
        "mean_quals": mean_quals,
    }


def _trim_single_record(seq: str, qual: str, min_q: int, adapter_upper: str) -> Tuple[str, str]:
    if adapter_upper:
        adap_idx = seq.find(adapter_upper)
        if adap_idx != -1:
            seq = seq[:adap_idx]
            qual = qual[:adap_idx]

    end = len(qual)
    while end > 0 and (ord(qual[end - 1]) - 33) < min_q:
        end -= 1
    return seq[:end], qual[:end]


def trim_fastq_file(
    in_path: str,
    out_path: str,
    min_q: int = 20,
    min_len: int = 30,
    adapter_seq: str = "AGATCGGAAG",
    max_reads: int = 50000,
) -> Tuple[int, int, int]:
    """Single-end 3'-tail Phred quality + adapter trimming."""
    kept = 0
    dropped = 0
    bases_kept = 0
    adap_upper = adapter_seq.strip().upper() if adapter_seq else ""

    with open(out_path, "w", encoding="utf-8") as fout:
        for qname, seq, qual in iter_fastq_records(in_path, max_reads=max_reads):
            t_seq, t_qual = _trim_single_record(seq, qual, min_q=min_q, adapter_upper=adap_upper)
            if len(t_seq) >= min_len:
                fout.write(f"@{qname}\n{t_seq}\n+\n{t_qual}\n")
                kept += 1
                bases_kept += len(t_seq)
            else:
                dropped += 1

    return kept, dropped, bases_kept


def trim_paired_fastq_files(
    r1_in: str,
    r2_in: str,
    r1_out: str,
    r2_out: str,
    min_q: int = 20,
    min_len: int = 30,
    adapter_seq: str = "AGATCGGAAG",
    require_both_mates: bool = False,
    max_reads: int = 50000,
) -> Dict[str, int]:
    """
    Trim paired-end FASTQ reads while preserving mate synchronization.
    When require_both_mates=True, a read pair is written only if both R1 and R2 >= min_len.
    When require_both_mates=False, surviving singletons are also retained (aligner pairs by read ID).
    """
    adap_upper = adapter_seq.strip().upper() if adapter_seq else ""
    r1_records = list(iter_fastq_records(r1_in, max_reads=max_reads))
    r2_map = {normalize_read_id(qn): (qn, s, q) for qn, s, q in iter_fastq_records(r2_in, max_reads=max_reads)}
    seen_ids = set()

    kept_r1 = 0
    kept_r2 = 0
    kept_pairs = 0
    dropped_reads = 0
    bases_retained = 0

    with open(r1_out, "w", encoding="utf-8") as f1, open(r2_out, "w", encoding="utf-8") as f2:
        for qn1, s1, q1 in r1_records:
            rid = normalize_read_id(qn1)
            seen_ids.add(rid)
            ts1, tq1 = _trim_single_record(s1, q1, min_q=min_q, adapter_upper=adap_upper)
            mate = r2_map.get(rid)

            if mate is not None:
                qn2, s2, q2 = mate
                ts2, tq2 = _trim_single_record(s2, q2, min_q=min_q, adapter_upper=adap_upper)
                ok1 = len(ts1) >= min_len
                ok2 = len(ts2) >= min_len

                if ok1 and ok2:
                    f1.write(f"@{qn1}\n{ts1}\n+\n{tq1}\n")
                    f2.write(f"@{qn2}\n{ts2}\n+\n{tq2}\n")
                    kept_r1 += 1
                    kept_r2 += 1
                    kept_pairs += 1
                    bases_retained += len(ts1) + len(ts2)
                elif not require_both_mates:
                    if ok1:
                        f1.write(f"@{qn1}\n{ts1}\n+\n{tq1}\n")
                        kept_r1 += 1
                        bases_retained += len(ts1)
                        dropped_reads += 1
                    elif ok2:
                        f2.write(f"@{qn2}\n{ts2}\n+\n{tq2}\n")
                        kept_r2 += 1
                        bases_retained += len(ts2)
                        dropped_reads += 1
                    else:
                        dropped_reads += 2
                else:
                    dropped_reads += 2
            else:
                if not require_both_mates and len(ts1) >= min_len:
                    f1.write(f"@{qn1}\n{ts1}\n+\n{tq1}\n")
                    kept_r1 += 1
                    bases_retained += len(ts1)
                else:
                    dropped_reads += 1

        # Process any R2 records whose ID was absent in R1
        for rid, (qn2, s2, q2) in r2_map.items():
            if rid in seen_ids:
                continue
            ts2, tq2 = _trim_single_record(s2, q2, min_q=min_q, adapter_upper=adap_upper)
            if not require_both_mates and len(ts2) >= min_len:
                f2.write(f"@{qn2}\n{ts2}\n+\n{tq2}\n")
                kept_r2 += 1
                bases_retained += len(ts2)
            else:
                dropped_reads += 1

    return {
        "kept_r1": kept_r1,
        "kept_r2": kept_r2,
        "kept_pairs": kept_pairs,
        "dropped_reads": dropped_reads,
        "bases_retained": bases_retained,
    }
