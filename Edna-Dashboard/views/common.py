"""Shared helpers for all pages: HTML rendering, global time-window header, session state."""
from __future__ import annotations

import streamlit as st

from src import ui
from src.config import Params
from src.metrics import WINDOWS
from src.synthetic import DATA_DIR, write as write_demo_data

CHART_CFG = {"displayModeBar": False}
DEMO_READS, DEMO_REF = DATA_DIR / "demo_reads.fasta", DATA_DIR / "reference_db.fasta"


def html(markup: str) -> None:
    ui.render(st, markup)


def header(title: str, subtitle: str) -> str:
    """Page title (left) + global time-window selector (top right). Returns the window label."""
    head, filt = st.columns([4, 1.3], vertical_alignment="top")
    with filt:
        window = st.selectbox("Time window", list(WINDOWS), index=2, label_visibility="collapsed",
                              key="window")
    with head:
        html(ui.page_header(title, subtitle))
    return window


# --------------------------------------------------------------------------- #
# Session state
# --------------------------------------------------------------------------- #
def load_demo() -> None:
    """Point the session at the bundled demo reads + reference database."""
    if not (DEMO_READS.exists() and DEMO_REF.exists()):
        write_demo_data()
    ss = st.session_state
    ss.fasta_text, ss.fasta_name = DEMO_READS.read_text(), DEMO_READS.name
    ss.metadata_csv, ss.ds_kind = None, "demo"
    load_default_reference()


def load_default_reference() -> None:
    ss = st.session_state
    ss.ref_text, ss.ref_name, ss.taxonomy_csv = DEMO_REF.read_text(), DEMO_REF.name, None


def init_state() -> None:
    ss = st.session_state
    ss.setdefault("params", Params().to_dict())
    ss.setdefault("accent", "#2563eb")
    if "fasta_text" not in ss:
        load_demo()


def apply_params(**changes) -> None:
    """Merge parameter changes into the session and re-run the pipeline."""
    ss = st.session_state
    ss.params = Params.from_dict({**ss.params, **changes}).to_dict()
    ss.flash = "Settings applied - pipeline re-run."
    st.rerun()
