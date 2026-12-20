# 🧬 GenoScope — Pure-Python Targeted NGS Alignment & Variant Calling Platform

[![Open in Streamlit](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://share.streamlit.io/deploy?repository=Shreya-M19/GenoScope&branch=main&mainModule=GenoScope.py)
[![CI](https://github.com/Shreya-M19/GenoScope/actions/workflows/ci.yml/badge.svg)](https://github.com/Shreya-M19/GenoScope/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**GenoScope (`v2.0`)** is a modular, pure-Python targeted Next-Generation Sequencing (NGS) analysis suite with both an interactive **Streamlit + Plotly + IGV.js** web interface and a headless **CLI runner** (`python -m genoscope.cli`). It executes real sequence-level quality control, mate-synchronized paired-end adapter trimming, seed-and-extend k-mer read alignment (`SAMv1.6`), and strand-aware pileup variant calling (`VCFv4.2`) with zero external binary dependencies required.

---

## 🏗️ Modular Architecture

```mermaid
flowchart LR
    A["Paired-End FASTQ (.fastq/.gz)"] --> B["genoscope.qc\nPhred QC & Mate-Sync Trim"]
    R["Target Panel FASTA (GRCh38)"] --> C["genoscope.aligner\nK-mer Seed + Indel CIGAR"]
    B --> C
    C --> D["SAMv1.6 + Strand Pileup"]
    D --> E["genoscope.caller\nSNV/Indel + Codon Consequence"]
    E --> F["genoscope.exporters\nVCFv4.2 · Safe HTML · IGV.js"]
```

- **`genoscope/qc.py`** — Streams `.fastq` / `.fastq.gz` reads, computes read lengths, GC%, ≥Q20/Q30%, per-position Phred curves, and Illumina `AGATCGGAAG` adapter rates, and performs **mate-synchronized paired-end 3'-adapter + Phred trimming**.
- **`genoscope/aligner.py`** — Indexes reference FASTA k-mers across forward and reverse-complement strands, supports ungapped SNPs, `1–3 bp` insertions/deletions (`I`/`D`), and boundary soft-clips (`S`), pairs mates by normalized read ID (preventing mate desynchronization), and emits **SAMv1.6** with `RNEXT`, `PNEXT`, and `TLEN`.
- **`genoscope/caller.py`** — Calls SNPs, insertions, and deletions from base-quality-filtered read pileups with forward/reverse strand counts (`STRAND_ALT`), `Ti/Tv` ratio, curated oncology hotspot notes (`KRAS` G12V, `BRCA1` RING finger), and **transparent rule-based codon tiers (`IN_SILICO_TIER`)** explicitly distinguished from empirical ClinVar assertions—paired with clickable **gnomAD r4** variant links.
- **`genoscope/exporters.py`** — Generates coordinate-sorted **VCFv4.2** (`GT:DP:AD`), XSS-escaped standalone HTML reports, sanitized filenames, and isolated per-session `TemporaryDirectory` workspaces.
- **`genoscope/cli.py`** — Headless command-line pipeline for reproducible batch or CI execution.

---

## 🚀 Quickstart

### 1. Interactive Web App (Streamlit)

```bash
pip install -r requirements.txt
streamlit run GenoScope.py
```

Click **"Load Bundled Cancer Panel FASTQ + FASTA"** to run the full 5-stage pipeline on the bundled 6-gene oncology panel (`BRCA1`, `TP53`, `EGFR`, `CFTR`, `BRCA2`, `KRAS`, 360×2 paired-end reads).

### 2. Headless CLI Runner

```bash
python -m genoscope.cli \
  --r1 sample_data/Sample_CancerPanel_R1.fastq \
  --r2 sample_data/Sample_CancerPanel_R2.fastq \
  --ref sample_data/hg38_cancer_panel_ref.fasta \
  --sample CancerPanel_Demo01 \
  --out-dir results/demo_run
```

### 3. Run Unit & End-to-End Tests

```bash
python -m unittest discover -s tests -v
```

---

## ⚠️ Research & Educational Disclaimer

GenoScope is an educational and research bioinformatics platform designed for targeted amplicon panels. Its `IN_SILICO_TIER` annotations reflect deterministic in-frame codon translation rules rather than curated clinical pathogenicity assertions; clinical variant interpretation must always cross-reference empirical databases such as NCBI ClinVar, OncoKB, and ACMG/AMP guidelines.

---

## 👩‍🔬 Author & Acknowledgements

- **Developer**: Shreya Sancheti ([github.com/Shreya-M19](https://github.com/Shreya-M19))
- **Mentorship**: Dr. Kushagra Kashyap, Professor, DESPU
