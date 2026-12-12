"""Reports page: one-click offline exports + cluster / novel / alpha-diversity tables."""
from __future__ import annotations

import streamlit as st

from src import charts, report, ui
from src.metrics import cluster_table, novel_table, site_alpha_display, window_reads

from . import panels
from .common import CHART_CFG, header, html


@st.cache_data(show_spinner=False)
def _pdf(_res, sig: str, window: str) -> bytes:
    return report.pdf_report(_res, window_reads(_res, window), window)


@st.cache_data(show_spinner=False)
def _html(_res, sig: str, window: str) -> str:
    return report.html_report(_res, window_reads(_res, window), window)


def render(res) -> None:
    window = header("Reports",
                    "Download your results as tables, a summary report, or a DNA file of possible new species")
    df = window_reads(res, window)
    sig = f"{res.dataset_name}|{res.params}|{len(df)}"

    with st.container(key="card_exports"):
        html(ui.section("📤 Download results",
                        "Everything is built on your computer. Nothing is sent over the internet."))
        c = st.columns(4)
        c[0].download_button("📊 Groups table (CSV)", report.clusters_csv(res, df), "edna_clusters.csv",
                             "text/csv", type="primary")
        c[1].download_button("📄 Summary report (PDF)", _pdf(res, sig, window), "edna_summary.pdf",
                             "application/pdf")
        c[2].download_button("🌐 Summary report (web page)", _html(res, sig, window), "edna_summary.html",
                             "text/html")
        c[3].download_button("🧬 Possible new species (DNA file)", report.novel_fasta(res, df), "novel_candidates.fasta",
                             "text/plain", disabled=not res.otus["novel"].any())

    clusters, novel, alpha = cluster_table(res, df), novel_table(res, df), site_alpha_display(res, df)
    t1, t2, t3 = st.tabs([f"Species groups ({len(clusters)})", f"Possible new species ({len(novel)})",
                          f"Diversity by site ({len(alpha)})"])
    with t1:
        ev = st.dataframe(clusters, hide_index=True, on_select="rerun", selection_mode="single-row",
                          key="rep_clusters", column_config={
            "is_novel": st.column_config.CheckboxColumn("is_novel", disabled=True),
            "similarity_pct": st.column_config.NumberColumn(format="%.2f"),
            "confidence_score": st.column_config.NumberColumn(format="%.1f"),
            "novelty_score": st.column_config.NumberColumn(format="%.2f")})
        row = panels.picked(ev, clusters)
        if row is None:
            panels.hint("👆 Click a cluster row to see its sites, reads per day, lineage and sequence.")
        else:
            panels.otu_panel(res, df, res.otus.loc[res.otus["cluster_id"] == row["cluster_id"], "otu"].iloc[0],
                             key="rep_otu")
    with t2:
        if novel.empty:
            st.success("No candidate novel OTUs in the selected window.")
        else:
            ev = st.dataframe(novel, hide_index=True, on_select="rerun", selection_mode="single-row",
                              key="rep_novel")
            row = panels.picked(ev, novel)
            if row is None:
                panels.hint("👆 Click a candidate row to inspect it.")
            else:
                panels.otu_panel(res, df, row["otu"], key="rep_novel_otu")
            st.download_button("⬇️ Possible new species (CSV)", report.novel_csv(res, df), "novel_candidates.csv",
                               "text/csv")
    with t3:
        ev = st.dataframe(alpha, hide_index=True, on_select="rerun", selection_mode="single-row",
                          key="rep_alpha")
        row = panels.picked(ev, alpha)
        if row is None:
            panels.hint("👆 Click a site row to inspect it.")
        else:
            panels.site_panel(res, df, row["site"], key="rep_site")
        st.download_button("⬇️ Diversity by site (CSV)", report.site_alpha_csv(res, df), "site_alpha_diversity.csv",
                           "text/csv")

    with st.expander("🧪 Data quality check"):
        m = st.columns(4)
        m[0].metric("Reads in file", f"{res.qc['raw']:,}")
        m[1].metric("Good-quality reads", f"{res.qc['passed']:,}")
        m[2].metric("Species groups", len(res.otus))
        m[3].metric("Possible new species", int(res.otus["novel"].sum()) if len(res.otus) else 0)
        st.plotly_chart(charts.qc_bar_fig(res.qc), config=CHART_CFG)
        st.download_button("⬇️ Every read with its group (CSV)", report.read_assignments_csv(res), "read_assignments.csv",
                           "text/csv")
