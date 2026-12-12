"""Settings page: dataset source, local reference database, thresholds & appearance, maintenance."""
from __future__ import annotations

import random

import streamlit as st

from src import synthetic, ui
from src.config import SIMILARITY_METRICS, Params
from src.taxonomy import load_reference

from .common import apply_params, header, html, load_default_reference, load_demo

DEMO, UPLOAD = "Built-in Marine Demo Dataset", "Upload Custom FASTA/FASTQ"
SEQ_TYPES = ["fasta", "fa", "fna", "fas", "fastq", "fq", "txt"]


def _dataset_card(res) -> None:
    ss = st.session_state
    with st.container(key="card_dataset"):
        html(ui.chart_title("📁 eDNA Dataset Source"))
        source = st.radio("Select Active Dataset", [DEMO, UPLOAD], index=0 if ss.ds_kind == "demo" else 1)
        if source == DEMO:
            if ss.ds_kind != "demo":
                load_demo()
                st.rerun()
            st.info(f"Using synthetic multi-site coastal eDNA reads ({res.qc['raw']:,} reads across "
                    f"{res.reads['site'].nunique()} sites + novel lineages).")
            if st.button("🔄 Regenerate Fresh Demo Dataset"):
                seed = random.randint(1, 10_000)
                ref, reads = synthetic.build(seed)
                ss.fasta_text, ss.fasta_name = reads, f"demo_reads_seed{seed}.fasta"
                ss.ref_text, ss.ref_name, ss.taxonomy_csv = ref, "reference_db.fasta", None
                ss.metadata_csv, ss.ds_kind = None, "demo"
                ss.flash = f"Generated a fresh demo dataset (seed {seed})."
                st.rerun()
        else:
            f = st.file_uploader("Reads file (FASTA or FASTQ)", type=SEQ_TYPES, key="up_reads")
            m = st.file_uploader("Optional sample metadata CSV (read_id, site, date, depth, temperature, salinity)",
                                 type=["csv"], key="up_meta")
            if f is None:
                st.caption("The current dataset stays active until a file is uploaded.")
            else:
                sig = (f.name, f.size, m.name if m else None, m.size if m else 0)
                if ss.get("upload_sig") != sig:
                    ss.fasta_text = f.getvalue().decode("utf-8", errors="ignore")
                    ss.fasta_name = f.name
                    ss.metadata_csv = m.getvalue().decode("utf-8", errors="ignore") if m else None
                    ss.ds_kind, ss.upload_sig = "upload", sig
                    ss.flash = f"Loaded {f.name}."
                    st.rerun()


def _reference_card(res) -> None:
    ss = st.session_state
    with st.container(key="card_ref"):
        html(ui.chart_title("🧬 Local Reference Database"))
        st.caption(f"Active Reference DB: {res.n_refs} taxa across {res.n_ref_phyla} phyla ({ss.ref_name})")
        rf = st.file_uploader("Custom Reference FASTA", type=SEQ_TYPES, key="up_ref")
        tf = st.file_uploader("Custom Reference Taxonomy CSV (id, phylum, class, order, family, genus, species)",
                              type=["csv"], key="up_tax")
        a, b = st.columns(2)
        if a.button("Apply Custom Reference"):
            if rf is None:
                st.warning("Upload a reference FASTA first (taxonomy CSV is optional if headers carry lineage=…).")
            else:
                text = rf.getvalue().decode("utf-8", errors="ignore")
                tax = tf.getvalue().decode("utf-8", errors="ignore") if tf else None
                try:
                    load_reference(text, tax)
                except Exception as err:  # noqa: BLE001 - show any parsing problem to the user
                    st.error(f"Reference rejected: {err}")
                else:
                    ss.ref_text, ss.ref_name, ss.taxonomy_csv = text, rf.name, tax
                    ss.flash = f"Custom reference {rf.name} applied."
                    st.rerun()
        if b.button("Restore Default Marine DB"):
            load_default_reference()
            ss.flash = "Default marine reference restored."
            st.rerun()


def _threshold_card() -> None:
    ss = st.session_state
    p = Params.from_dict(ss.params)
    with st.container(key="card_thr"):
        html(ui.chart_title("🎚️ Pipeline Thresholds & Appearance"))
        metric = st.selectbox("Taxonomic Similarity Metric", SIMILARITY_METRICS,
                              index=SIMILARITY_METRICS.index(p.similarity_metric))
        tfidf = st.checkbox("Enable TF-IDF K-mer Weighting", p.use_tfidf)
        chim = st.checkbox("Enable Chimera-Like Screening", p.chimera_screen)
        c1, c2 = st.columns(2)
        phred = c1.number_input("Min FASTQ Phred Quality", 0.0, 60.0, float(p.min_phred), step=1.0)
        novel = c2.number_input("Novelty Threshold (%)", 10.0, 99.0, float(p.novelty_threshold), step=1.0)
        min_len = c1.number_input("Min Read Length (bp)", 20, 5000, int(p.min_length), step=10)
        max_len = c2.number_input("Max Read Length (bp)", 50, 20000, int(p.max_length), step=50)
        accent = st.color_picker("Dashboard Accent Color", ss.accent)
        if st.button("💾 Save & Re-run Pipeline", type="primary"):
            if min_len >= max_len:
                st.error("Min read length must be smaller than max read length.")
            else:
                ss.accent = accent
                apply_params(similarity_metric=metric, use_tfidf=bool(tfidf), chimera_screen=bool(chim),
                             min_phred=float(phred), novelty_threshold=float(novel),
                             min_length=int(min_len), max_length=int(max_len))


def _maintenance_card() -> None:
    ss = st.session_state
    with st.container(key="card_maint"):
        html(ui.chart_title("🧹 Cache & Session Maintenance"))
        a, b = st.columns(2)
        if a.button("Clear Compute Cache"):
            st.cache_data.clear()
            ss.flash = "Compute cache cleared."
            st.rerun()
        if b.button("Reset Full Session"):
            st.cache_data.clear()
            ss.clear()
            st.rerun()


def render(res) -> None:
    header("Pipeline & Data Settings", "Manage local datasets, reference databases, QC thresholds, and theme")
    flash = st.session_state.pop("flash", None)
    if flash:
        st.success(flash)
    left, right = st.columns(2, gap="medium")
    with left:
        _dataset_card(res)
        st.write("")
        _reference_card(res)
    with right:
        _threshold_card()
        st.write("")
        _maintenance_card()
