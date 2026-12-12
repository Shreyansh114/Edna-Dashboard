"""eDNA Biodiversity Dashboard — Offline Taxonomic Intelligence.

Run:  streamlit run app.py
"""
from __future__ import annotations

import streamlit as st

st.set_page_config(page_title="eDNA Biodiversity Dashboard", page_icon="🧬", layout="wide")

from src import charts, ui                      # noqa: E402  (after set_page_config)
from src.pipeline import run_pipeline           # noqa: E402
from views import analytics, help_page, overview, reports, settings  # noqa: E402
from views.common import html, init_state, load_demo  # noqa: E402

PAGES = {
    "📊 Overview": overview.render,
    "🔬 Analysis": analytics.render,
    "📑 Reports": reports.render,
    "⚙️ Settings": settings.render,
    "❓ Help": help_page.render,
}


@st.cache_data(show_spinner="Running eDNA pipeline (QC → clustering → taxonomy → novelty)…")
def cached_run(fasta_text, ref_text, params, name, taxonomy_csv, metadata_csv):
    return run_pipeline(fasta_text, ref_text, params, name, taxonomy_csv, metadata_csv)


def main() -> None:
    init_state()
    ss = st.session_state
    st.markdown(ui.build_css(ss.accent), unsafe_allow_html=True)
    charts.set_accent(ss.accent)

    try:
        res = cached_run(ss.fasta_text, ss.ref_text, ss.params, ss.fasta_name,
                         ss.get("taxonomy_csv"), ss.get("metadata_csv"))
    except Exception as err:  # noqa: BLE001 - surface parsing / validation problems to the user
        st.error(f"Could not run the pipeline: {err}")
        if st.button("Reset to bundled demo data"):
            load_demo()
            st.rerun()
        st.stop()

    with st.sidebar:
        html(ui.sidebar_brand())
        page = st.radio("Navigation", list(PAGES), label_visibility="collapsed", key="nav")
        html(ui.session_box(res))

    PAGES[page](res)


main()
