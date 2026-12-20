"""
GenoScope — Interactive Targeted NGS Alignment & Pileup Variant Calling Suite
Streamlit web frontend powered by the modular `genoscope` pure-Python bioinformatics package.
"""

import base64
import json
import os
import tempfile
import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import streamlit.components.v1 as components

from genoscope import (
    align_paired_reads_live,
    build_html_report,
    build_vcf_content,
    call_variants_from_pileup_live,
    detect_external_ngs_tools,
    parse_fastq_metrics,
    parse_reference_fasta,
    sanitize_identifier,
    trim_paired_fastq_files,
)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
SAMPLE_DIR = os.path.join(BASE_DIR, "sample_data")


def get_session_workdir() -> str:
    """Return an isolated per-session temporary workspace so concurrent users never collide."""
    if "_session_tempdir_obj" not in st.session_state:
        st.session_state["_session_tempdir_obj"] = tempfile.TemporaryDirectory(prefix="genoscope_session_")
    return st.session_state["_session_tempdir_obj"].name


def save_uploaded_file(uploaded_file) -> str:
    workdir = get_session_workdir()
    safe_name = sanitize_identifier(uploaded_file.name, fallback="uploaded_seq.fastq")
    file_path = os.path.join(workdir, safe_name)
    with open(file_path, "wb") as fh:
        fh.write(uploaded_file.getbuffer())
    return file_path


def inject_styles() -> None:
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


def show_igv(vcf_content: str | None = None, locus: str = "chr17:43,092,800-43,093,150") -> None:
    tracks = []
    if vcf_content:
        b64_vcf = base64.b64encode(vcf_content.encode("utf-8")).decode("ascii")
        tracks.append({
            "name": "Live Called Variants (VCFv4.2)",
            "type": "variant",
            "format": "vcf",
            "url": f"data:text/plain;base64,{b64_vcf}",
            "displayMode": "EXPANDED",
            "color": "#dc2626",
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


def render_qc_plot(metrics: dict, title: str) -> go.Figure:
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
        marker=dict(size=4),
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


def ensure_live_demo_computed_for_viz() -> dict:
    if st.session_state.get("pipeline_results") and "coverage_tracks" in st.session_state.pipeline_results:
        return st.session_state.pipeline_results
    workdir = get_session_workdir()
    r1_demo = os.path.join(SAMPLE_DIR, "Sample_CancerPanel_R1.fastq")
    r2_demo = os.path.join(SAMPLE_DIR, "Sample_CancerPanel_R2.fastq")
    ref_demo = os.path.join(SAMPLE_DIR, "hg38_cancer_panel_ref.fasta")
    contigs = parse_reference_fasta(ref_demo)
    sam_out = os.path.join(workdir, "viz_demo_aligned.sam")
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


def about_page() -> None:
    st.markdown("""
    <div class="hero-banner">
        <h1>🧬 GenoScope v2.0 — Targeted NGS Analysis Platform</h1>
        <p>Modular pure-Python bioinformatics engine: paired-end FASTQ QC, mate-synchronized adapter trimming, seed-and-extend k-mer + indel read alignment (SAMv1.6), strand-aware pileup calling (VCFv4.2), and GRCh38 IGV.js visualization.</p>
    </div>
    """, unsafe_allow_html=True)

    st.markdown("""
    ### Architecture & Scientific Design (`genoscope/` Package)
    - **`genoscope.qc`**: Parses `.fastq` and `.fastq.gz` streams to measure read length, GC%, ≥Q20/Q30 base fractions, and Illumina adapter rates, then executes **mate-synchronized paired-end Phred + 3'-adapter trimming**.
    - **`genoscope.aligner`**: Indexes reference FASTA k-mers on forward and reverse-complement strands, aligns reads with ungapped SNP, 1–3 bp insertion/deletion (`I`/`D`), and boundary soft-clipping (`S`) CIGAR operations, pairs mates by canonical read ID, and emits standards-compliant **SAMv1.6** (`RNEXT`, `PNEXT`, `TLEN`).
    - **`genoscope.caller`**: Performs strand-aware pileup variant calling (`FWD_ALT`/`REV_ALT`, `Ti/Tv` ratio) with transparent **deterministic codon consequence tiers (`IN_SILICO_TIER`)** explicitly separated from empirical ClinVar assertions, plus direct **gnomAD r4** variant lookup links.
    - **`genoscope.exporters` & `genoscope.cli`**: Coordinate-sorted **VCFv4.2**, XSS-escaped standalone HTML reports, per-session `TemporaryDirectory` isolation, and a headless CLI (`python -m genoscope.cli`).
    """)

    tools = detect_external_ngs_tools()
    with st.expander("🔧 Runtime Environment & Optional CLI Tooling"):
        st.write("**Primary Engine:** `genoscope` Pure-Python Seed-and-Extend Aligner & Pileup Caller (zero binary dependencies required).")
        cols = st.columns(len(tools))
        for idx, (t_name, found) in enumerate(tools.items()):
            cols[idx].metric(t_name, "Detected" if found else "Not in PATH")


def genomic_pipeline_page() -> None:
    st.title("🧬 Live Targeted NGS Analysis Pipeline")
    st.markdown("Execute mate-synchronized paired-end FASTQ QC, adapter trimming, reference alignment, and strand-aware pileup variant calling.")

    st.session_state.setdefault("pipeline_results", None)
    st.session_state.setdefault("current_step", "Upload")
    st.session_state.setdefault("file_paths", {})
    st.session_state.setdefault("qc_metrics", {})
    st.session_state.setdefault("sample_name", "CancerPanel_Sample01")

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
        st.subheader("1. Load Bundled 6-Gene Oncology Panel or Upload Custom FASTQ + FASTA")

        demo_col, info_col = st.columns([1.25, 1])
        with demo_col:
            st.info(
                "**Bundled 6-Gene Oncology Amplicon Panel (`sample_data/`)**: 360×2 paired-end 90 bp reads sequenced across "
                "`BRCA1`, `TP53`, `EGFR`, `CFTR`, `BRCA2`, and `KRAS` GRCh38 coding exons."
            )
            if st.button("🚀 Load Bundled Cancer Panel FASTQ + FASTA", type="primary", width="stretch"):
                r1_demo = os.path.join(SAMPLE_DIR, "Sample_CancerPanel_R1.fastq")
                r2_demo = os.path.join(SAMPLE_DIR, "Sample_CancerPanel_R2.fastq")
                ref_demo = os.path.join(SAMPLE_DIR, "hg38_cancer_panel_ref.fasta")
                st.session_state.sample_name = "CancerPanel_Demo01"
                st.session_state.file_paths = {"r1": r1_demo, "r2": r2_demo, "ref": ref_demo}
                st.session_state.qc_metrics = {
                    "r1": parse_fastq_metrics(r1_demo),
                    "r2": parse_fastq_metrics(r2_demo),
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
                r1 = st.file_uploader("Read 1 (FASTQ / FASTQ.GZ)", type=["fastq", "fq", "gz"])
            with c2:
                r2 = st.file_uploader("Read 2 (FASTQ / FASTQ.GZ)", type=["fastq", "fq", "gz"])
            with c3:
                ref = st.file_uploader("Reference Contigs (FASTA)", type=["fasta", "fa", "gz"])

            raw_sample = st.text_input("Sample Identifier", st.session_state.sample_name)
            st.session_state.sample_name = sanitize_identifier(raw_sample, fallback="Sample_01")

            if r1 and r2 and ref and st.session_state.sample_name:
                if st.button("Process Uploaded Sequence Files", type="primary"):
                    r1_p = save_uploaded_file(r1)
                    r2_p = save_uploaded_file(r2)
                    ref_p = save_uploaded_file(ref)
                    st.session_state.file_paths = {"r1": r1_p, "r2": r2_p, "ref": ref_p}
                    st.session_state.qc_metrics = {
                        "r1": parse_fastq_metrics(r1_p),
                        "r2": parse_fastq_metrics(r2_p),
                    }
                    st.session_state.current_step = "QC & Trimming"
                    st.rerun()

    # -------------------- STEP 2: QC & TRIMMING --------------------
    elif current_step == "QC & Trimming":
        st.subheader(f"2. Quality Control & Mate-Synchronized Trimming — `{st.session_state.sample_name}`")

        r1_qc = st.session_state.qc_metrics.get("r1") or parse_fastq_metrics(st.session_state.file_paths["r1"])
        r2_qc = st.session_state.qc_metrics.get("r2") or parse_fastq_metrics(st.session_state.file_paths["r2"])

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
                st.plotly_chart(render_qc_plot(qc, f"{label} — Measured Per-Base Phred Quality"), width="stretch")

        with st.expander("Paired-End Trimming Parameters", expanded=True):
            p1, p2, p3 = st.columns(3)
            with p1:
                min_q = st.slider("3' Phred Quality Cutoff", 10, 35, 20)
            with p2:
                min_len = st.slider("Minimum Read Length After Trim (bp)", 20, 80, 35)
            with p3:
                adapter_seq = st.text_input("3' Adapter Sequence", "AGATCGGAAG")
            strict_pairs = st.checkbox("Strict pair retention (drop both mates if either falls below min length)", value=False)

            b1, b2 = st.columns(2)
            with b1:
                if st.button("✂️ Execute Synchronized Adapter & Phred Trimming", type="primary", width="stretch"):
                    workdir = get_session_workdir()
                    safe_s = sanitize_identifier(st.session_state.sample_name)
                    out_r1 = os.path.join(workdir, f"{safe_s}_trimmed_R1.fastq")
                    out_r2 = os.path.join(workdir, f"{safe_s}_trimmed_R2.fastq")
                    trim_summary = trim_paired_fastq_files(
                        st.session_state.file_paths["r1"],
                        st.session_state.file_paths["r2"],
                        out_r1,
                        out_r2,
                        min_q=min_q,
                        min_len=min_len,
                        adapter_seq=adapter_seq.strip(),
                        require_both_mates=strict_pairs,
                    )
                    st.session_state.file_paths["trimmed_r1"] = out_r1
                    st.session_state.file_paths["trimmed_r2"] = out_r2
                    st.session_state.trim_summary = trim_summary
                    st.session_state.current_step = "Alignment"
                    st.rerun()
            with b2:
                if st.button("← Back to Upload", width="stretch"):
                    st.session_state.current_step = "Upload"
                    st.rerun()

    # -------------------- STEP 3: ALIGNMENT --------------------
    elif current_step == "Alignment":
        st.subheader("3. Seed-and-Extend Reference Alignment (Pure-Python Engine)")

        if "trim_summary" in st.session_state:
            ts = st.session_state.trim_summary
            st.success(
                f"Synchronized trimming complete: **{ts['kept_r1']:,} R1 + {ts['kept_r2']:,} R2** reads retained "
                f"({ts['kept_pairs']:,} complete pairs; **{ts['bases_retained']:,}** high-quality bases; {ts['dropped_reads']} reads dropped)."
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
                if st.button("🧬 Align Reads Against Reference FASTA", type="primary", width="stretch"):
                    with st.spinner("Indexing reference FASTA k-mers and aligning paired-end reads..."):
                        workdir = get_session_workdir()
                        safe_s = sanitize_identifier(st.session_state.sample_name)
                        contigs = parse_reference_fasta(st.session_state.file_paths["ref"])
                        r1_in = st.session_state.file_paths.get("trimmed_r1", st.session_state.file_paths["r1"])
                        r2_in = st.session_state.file_paths.get("trimmed_r2", st.session_state.file_paths["r2"])
                        sam_out = os.path.join(workdir, f"{safe_s}_aligned.sam")
                        stats, cov_tracks, pileup = align_paired_reads_live(
                            r1_in, r2_in, contigs, sam_out,
                            k=int(kmer_size), min_identity=float(min_ident), min_bq=int(min_bq)
                        )
                        st.session_state.file_paths["aligned_sam"] = sam_out
                        st.session_state.pipeline_results = {
                            "contigs": contigs,
                            "alignment_stats": stats,
                            "coverage_tracks": cov_tracks,
                            "pileup": pileup,
                        }
                    st.session_state.current_step = "Variant Calling"
                    st.rerun()
            with b2:
                if st.button("← Back to QC & Trimming", width="stretch"):
                    st.session_state.current_step = "QC & Trimming"
                    st.rerun()

    # -------------------- STEP 4: VARIANT CALLING --------------------
    elif current_step == "Variant Calling":
        st.subheader("4. Strand-Aware Pileup SNP & Indel Variant Calling")

        stats = st.session_state.pipeline_results["alignment_stats"]
        m1, m2, m3, m4, m5 = st.columns(5)
        m1.metric("Total Reads", f"{stats['total_reads']:,}")
        m2.metric("Mapped Reads", f"{stats['mapped_reads']:,}", f"{stats['mapping_rate']:.1f}%")
        m3.metric("Mean Depth", f"{stats['mean_coverage']:.1f}X")
        m4.metric("Uniformity (>0.2x)", f"{stats['coverage_uniformity']*100:.1f}%")
        m5.metric("Mean Insert Size", f"{stats.get('mean_insert_size', 0):.0f} bp")

        with st.expander("Pileup Variant Caller Thresholds", expanded=True):
            vc1, vc2, vc3 = st.columns(3)
            with vc1:
                min_dp_call = st.slider("Minimum Pileup Read Depth (DP)", 2, 50, 6)
            with vc2:
                min_af_call = st.slider("Minimum Variant Allele Fraction (VAF)", 0.05, 0.80, 0.15, step=0.05)
            with vc3:
                min_alt_call = st.slider("Minimum Alternate Supporting Reads", 2, 15, 3)

            b1, b2 = st.columns(2)
            with b1:
                if st.button("🔬 Call Variants & Annotate Codon Effects", type="primary", width="stretch"):
                    workdir = get_session_workdir()
                    safe_s = sanitize_identifier(st.session_state.sample_name)
                    contigs = st.session_state.pipeline_results["contigs"]
                    pileup = st.session_state.pipeline_results["pileup"]
                    v_counts, df_vars = call_variants_from_pileup_live(
                        contigs, pileup, min_dp=int(min_dp_call), min_af=float(min_af_call), min_alt_reads=int(min_alt_call)
                    )
                    vcf_str = build_vcf_content(safe_s, df_vars)
                    vcf_path = os.path.join(workdir, f"{safe_s}_variants.vcf")
                    with open(vcf_path, "w", encoding="utf-8") as vf:
                        vf.write(vcf_str)

                    st.session_state.file_paths["variants"] = vcf_path
                    st.session_state.pipeline_results.update({
                        "variant_stats": v_counts,
                        "all_variants": df_vars,
                        "vcf_content": vcf_str,
                    })
                    st.session_state.current_step = "Results"
                    st.rerun()
            with b2:
                if st.button("← Back to Alignment", width="stretch"):
                    st.session_state.current_step = "Alignment"
                    st.rerun()

    # -------------------- STEP 5: RESULTS --------------------
    elif current_step == "Results":
        st.subheader(f"5. Alignment & Pileup Variant Results — `{st.session_state.sample_name}`")

        res = st.session_state.pipeline_results
        all_df = res.get("all_variants", pd.DataFrame())
        v_stats = res.get("variant_stats", {})
        a_stats = res.get("alignment_stats", {})

        snp_v = int(v_stats.get("SNP", 0))
        indel_v = int(v_stats.get("INSERTION", 0) + v_stats.get("DELETION", 0))
        total_v = snp_v + indel_v
        titv = v_stats.get("ti_tv_ratio", 0.0)

        c1, c2, c3, c4, c5 = st.columns(5)
        c1.metric("Total Variants", f"{total_v}")
        c2.metric("SNVs / SNPs", f"{snp_v}")
        c3.metric("Indels (Ins + Del)", f"{indel_v}")
        c4.metric("Ti/Tv Ratio", f"{titv:.2f}")
        c5.metric("Mean Coverage", f"{a_stats.get('mean_coverage', 0):.1f}X")

        st.caption(
            "ℹ️ **Note on Consequence Annotation:** `IN_SILICO_TIER` reflects deterministic in-frame codon translation rules "
            "(not an empirical ClinVar pathogenicity assertion). Use the direct `GNOMAD_LINK` column to inspect population allele frequencies and external clinical records."
        )

        if all_df.empty:
            st.warning("No variants exceeded the selected pileup depth and VAF thresholds.")
        else:
            with st.expander("🔍 Interactive Variant Filters", expanded=True):
                f1, f2, f3 = st.columns(3)
                with f1:
                    min_qual_f = st.slider("Minimum QUAL Score", 0, int(max(50, all_df["QUAL"].max())), 20)
                with f2:
                    min_dp_f = st.slider("Minimum Depth (DP)", 0, int(max(20, all_df["DP"].max())), 5)
                with f3:
                    min_af_f = st.slider("Minimum Allele Fraction (AF)", 0.0, 1.0, 0.10, step=0.05)

                impacts_avail = sorted(all_df["IMPACT"].unique().tolist())
                sel_impacts = st.multiselect("Functional Impact Tier", impacts_avail, default=impacts_avail)

            filtered_variants = all_df[
                (all_df["QUAL"] >= min_qual_f)
                & (all_df["DP"] >= min_dp_f)
                & (all_df["AF"] >= min_af_f)
                & (all_df["IMPACT"].isin(sel_impacts))
            ]

            st.markdown(f"### Called Variants ({len(filtered_variants)} of {len(all_df)} shown)")
            st.dataframe(
                filtered_variants,
                width="stretch",
                hide_index=True,
                column_config={
                    "GNOMAD_LINK": st.column_config.LinkColumn("gnomAD r4", display_text="Open in gnomAD ↗"),
                },
            )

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
                    color_discrete_sequence=["#2563eb"],
                )
                st.plotly_chart(fig_cov, width="stretch")

            with tab2:
                if not filtered_variants.empty:
                    gene_counts = filtered_variants.groupby(["CHROM", "GENE"]).size().reset_index(name="Variants")
                    fig_g = px.bar(gene_counts, x="GENE", y="Variants", color="CHROM", title="Called Variants by Gene & Chromosome")
                    st.plotly_chart(fig_g, width="stretch")

            with tab3:
                if not filtered_variants.empty:
                    imp_counts = filtered_variants["IMPACT"].value_counts().reset_index()
                    imp_counts.columns = ["Impact", "Count"]
                    fig_i = px.pie(imp_counts, names="Impact", values="Count", hole=0.42, title="Functional Impact Breakdown")
                    st.plotly_chart(fig_i, width="stretch")

            st.markdown("### 🧬 Interactive IGV.js Genome Browser (GRCh38)")
            locus_options = {
                f"{r['GENE']} — chr{r['CHROM']}:{max(1, r['POS']-120):,}-{r['POS']+120:,} ({r['REF']}→{r['ALT']})":
                    f"chr{r['CHROM']}:{max(1, r['POS']-120)}-{r['POS']+120}"
                for _, r in all_df.iterrows()
            }
            chosen_locus = st.selectbox("Jump to Called Variant Locus", list(locus_options.keys()))
            show_igv(vcf_content=res.get("vcf_content"), locus=locus_options[chosen_locus])

        st.markdown("### 📥 Export Pipeline Deliverables")
        safe_s = sanitize_identifier(st.session_state.sample_name)
        vcf_str = res.get("vcf_content", "")
        align_json = json.dumps(a_stats, indent=2)
        html_report = build_html_report(safe_s, a_stats, all_df)
        sam_path = st.session_state.file_paths.get("aligned_sam")

        dl1, dl2, dl3, dl4 = st.columns(4)
        with dl1:
            st.download_button(
                "⬇ Variants (VCFv4.2)",
                data=vcf_str,
                file_name=f"{safe_s}_variants.vcf",
                mime="text/plain",
                width="stretch",
            )
        with dl2:
            if sam_path and os.path.exists(sam_path):
                with open(sam_path, "rb") as sf:
                    st.download_button(
                        "⬇ Alignments (SAMv1.6)",
                        data=sf.read(),
                        file_name=f"{safe_s}_aligned.sam",
                        mime="text/plain",
                        width="stretch",
                    )
        with dl3:
            st.download_button(
                "⬇ Alignment Stats (JSON)",
                data=align_json,
                file_name=f"{safe_s}_alignment_stats.json",
                mime="application/json",
                width="stretch",
            )
        with dl4:
            st.download_button(
                "⬇ Research Report (HTML)",
                data=html_report,
                file_name=f"{safe_s}_report.html",
                mime="text/html",
                width="stretch",
            )

        st.markdown("---")
        if st.button("🔄 Restart Pipeline"):
            st.session_state.current_step = "Upload"
            st.rerun()


def visualization_page() -> None:
    st.title("🔬 Genomic Visualization Suite")
    res = ensure_live_demo_computed_for_viz()
    cov_tracks = res["coverage_tracks"]
    df_vars = res["all_variants"]

    viz_option = st.radio(
        "Select View",
        ["Measured Contig Read Depth", "Called Variants Across Loci", "IGV.js Genome Browser (GRCh38)"],
        horizontal=True,
    )

    if viz_option == "Measured Contig Read Depth":
        contig_choice = st.selectbox("Select Reference Contig", list(cov_tracks.keys()))
        depths = cov_tracks[contig_choice]
        fig = px.area(
            x=list(range(1, len(depths) + 1)),
            y=depths,
            title=f"Measured Per-Base Read Depth — {contig_choice} (Mean {np.mean(depths):.1f}X)",
            labels={"x": "Reference Contig Coordinate (bp)", "y": "Aligned Read Depth (X)"},
            color_discrete_sequence=["#2563eb"],
        )
        st.plotly_chart(fig, width="stretch")

    elif viz_option == "Called Variants Across Loci":
        if not df_vars.empty:
            fig = px.bar(
                df_vars,
                x="GENE",
                y="AF",
                color="IMPACT",
                hover_data=["CHROM", "POS", "REF", "ALT", "EFFECT", "IN_SILICO_TIER", "DP", "QUAL"],
                title="Measured Variant Allele Fraction (VAF) Across Panel Genes",
            )
            st.plotly_chart(fig, width="stretch")

    else:
        locus_opts = [f"chr{r['CHROM']}:{max(1, r['POS']-120)}-{r['POS']+120}" for _, r in df_vars.iterrows()] or [
            "chr17:43,092,800-43,093,150"
        ]
        loc = st.selectbox("Select Variant Locus", locus_opts)
        show_igv(vcf_content=res.get("vcf_content"), locus=loc)


def main() -> None:
    st.set_page_config(
        page_title="GenoScope — Targeted NGS Alignment & Variant Platform",
        layout="wide",
        initial_sidebar_state="expanded",
        page_icon="🧬",
    )
    inject_styles()

    st.sidebar.markdown("## 🧬 GenoScope `v2.0`")
    st.sidebar.caption("Pure-Python Targeted NGS Suite")

    pages = {
        "Genomic Pipeline": genomic_pipeline_page,
        "Visualization": visualization_page,
        "About": about_page,
    }
    selection = st.sidebar.radio("Navigation", list(pages.keys()))
    st.sidebar.markdown("---")
    st.sidebar.info(
        "**Zero-Simulation Engine:** Every Phred QC curve, mate-synchronized trim, SAMv1.6 alignment, "
        "strand-aware pileup, and VCFv4.2 variant call is computed live from the sequence reads."
    )
    pages[selection]()


if __name__ == "__main__":
    main()
