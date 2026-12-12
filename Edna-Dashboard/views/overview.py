"""Overview page: KPI cards, trend + composition charts, insights, similarity range, activity."""
from __future__ import annotations

import streamlit as st

from src import charts, ui
from src.config import RANKS
from src.metrics import insights, kpis, similarity_range, window_reads

from .common import CHART_CFG, header, html


def render(res) -> None:
    window = header("Overview", "A quick summary: how many reads, which species groups, and any possible new species")
    df = window_reads(res, window)
    if df.empty:
        st.warning("No reads passed quality control, so there is nothing to show yet. "
                   "Check the thresholds on the Settings page.")
        return
    k = kpis(res, df)

    cols = st.columns(4, gap="medium")
    cards = [
        ("Total reads", "🧬", "#ede9fe", f"{k['reads']:,}", f"{k['sites']} coastal sites",
         k["delta"]["reads"], k["spark"]["reads"], "#7c3aed"),
        ("Species groups (OTUs)", "🔬", "#dbeafe", f"{k['otus']}", f"Richness S = {k['otus']}",
         k["delta"]["otus"], k["spark"]["otus"], "#2563eb"),
        ("Diversity score", "🌊", "#cffafe", f"{k['shannon']:.2f}",
         f"H' (Richness: {k['otus']})", k["delta"]["shannon"], k["spark"]["shannon"], "#0891b2"),
        ("Possible new species", "✨", "#ffedd5", f"{k['novel']}", "Need checking",
         k["delta"]["novel"], k["spark"]["novel"], "#f97316"),
    ]
    for col, card in zip(cols, cards):
        with col:
            html(ui.kpi_card(*card))

    st.write("")
    left, right = st.columns([5, 3], gap="medium")
    with left:
        with st.container(key="card_trend"):
            t, s = st.columns([3, 2], vertical_alignment="center")
            with t:
                html(ui.chart_title("Trend over time"))
            with s:
                mode = st.selectbox("Trend metric", ["Reads per day", "Diversity per day"],
                                    label_visibility="collapsed")
            st.plotly_chart(charts.trend_fig(df, mode), config=CHART_CFG)
    with right:
        with st.container(key="card_donut"):
            t, s = st.columns([2, 2], vertical_alignment="center")
            with t:
                html(ui.chart_title("What is in the water"))
            with s:
                rank = st.selectbox("Group level", RANKS, label_visibility="collapsed")
            st.plotly_chart(charts.donut_fig(res, df, rank, k["shannon"]), config=CHART_CFG)

    st.write("")
    c1, c2, c3 = st.columns(3, gap="medium")
    with c1:
        html(ui.insights_card(insights(res, df, k)))
    with c2:
        html(ui.similarity_card(similarity_range(res, df)))
    with c3:
        html(ui.activity_card(res))
