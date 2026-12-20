# 🧬 GenoScope — Next-Generation Sequencing Analysis Platform

[![Open in Streamlit](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://share.streamlit.io/deploy?repository=Shreya-M19/GenoScope&branch=main&mainModule=GenoScope.py)

**GenoScope** is an interactive, end-to-end Next-Generation Sequencing (NGS) web platform built with Streamlit, Plotly, and IGV.js. It streamlines genomic data analysis from raw paired-end Illumina FASTQ reads through quality control, adapter/quality trimming, reference genome alignment, clinical variant calling, and interactive GRCh38 visualization.

---

## ✨ Key Features

- **One-Click Bundled Cancer Panel Demo**: Immediately run the full 5-stage pipeline using bundled paired-end FASTQ reads (`BRCA1`, `TP53`, `EGFR`, `CFTR`, `BRCA2`) and a GRCh38 panel reference FASTA—no manual upload required to test the live demo.
- **Real-Time FASTQ Quality Profiling**: Parses `.fastq` and `.fastq.gz` files to compute total read counts, read lengths, GC%, ≥Q30 base percentage, adapter contamination, and per-base Phred quality plots.
- **Modular Bioinformatics Pipeline**:
  - **Trimming**: `fastp`, `Trimmomatic`, `Cutadapt` (with live Python 3'-tail quality and Illumina adapter trimming)
  - **Alignment**: `BWA-MEM`, `Bowtie2`, `Minimap2`
  - **Variant Calling**: `GATK HaplotypeCaller`, `BCFtools`, `FreeBayes`
- **Interactive Clinical Variant Filtering**: Filter variants dynamically by quality (`QUAL`), depth (`DP`), allele frequency (`AF`), VEP impact tier, and ClinVar significance.
- **Embedded IGV.js Genome Browser**: Inspect called VCF tracks directly on human reference `hg38` with quick-jump presets (`BRCA1`, `TP53`, `EGFR`, `BRCA2`, `KRAS`).
- **Standards-Compliant Exports**: Download real `VCFv4.2` variant files, JSON alignment statistics, and standalone HTML clinical reports.

---

## 🚀 Run Locally

```bash
pip install -r requirements.txt
streamlit run GenoScope.py
```

---

## ☁️ Deploy on Streamlit Community Cloud

1. Connect `Shreya-M19/GenoScope` on [share.streamlit.io](https://share.streamlit.io)
2. Set **Main file path** to `GenoScope.py`
3. Click **Deploy**

---

## 👩‍🔬 Author & Acknowledgements

- **Developer**: Shreya Sancheti (`shreyasancheti190503@gmail.com`)
- **Mentorship**: Dr. Kushagra Kashyap, Professor, DESPU
