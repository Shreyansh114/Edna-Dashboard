"""Analytics page: recompute controls, sequence space, cluster explorer, hierarchy / diversity tabs."""
from __future__ import annotations

import streamlit as st

from src import biodiversity as bio
from src import charts, details, ui
from src.config import CLUSTER_METHODS, EMBEDDINGS, RANKS, Params
from src.metrics import novel_table, site_alpha_display, site_composition, window_reads

from . import panels
from .common import CHART_CFG, apply_params, header, html


def _wrap(seq: str, width: int = 70) -> str:
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def _recompute_controls(res) -> None:
    p = Params.from_dict(st.session_state.params)
    with st.expander("⚙️ Change settings and re-run"):
        with st.form("recompute_form"):
            c1, c2, c3 = st.columns(3)
            k = c1.slider("DNA word length (k)", 3, 7, p.k, help="4^k-dimensional k-mer frequency vectors.")
            tfidf = c1.checkbox("Down-weight very common words", p.use_tfidf)
            method = c2.selectbox("Grouping method", CLUSTER_METHODS,
                                  index=CLUSTER_METHODS.index(p.cluster_method))
            auto = c2.checkbox("Choose number of groups automatically", p.auto_clusters)
            n_cl = c2.number_input("Number of groups (if not automatic)", 2, 200, p.n_clusters)
            emb = c3.selectbox("Map type", EMBEDDINGS, index=EMBEDDINGS.index(p.embedding))
            eps = c3.slider("DBSCAN closeness limit", 0.05, 0.90, float(p.dbscan_eps), 0.05)
            mcs = c3.number_input("Smallest group size", 2, 50, p.min_cluster_size)
            go = st.form_submit_button("🔁 Re-run analysis", type="primary")
        info = res.cluster_info or {}
        sil = info.get("silhouette")
        st.caption(f"Last run: **{info.get('method', p.cluster_method)}** → {info.get('chosen_k', '–')} clusters"
                   f"{f', silhouette {sil:.2f}' if sil is not None else ''} · embedding **{res.embed_label}**"
                   f"{' · ' + info['note'] if info.get('note') else ''}")
        if go:
            apply_params(k=int(k), use_tfidf=bool(tfidf), cluster_method=method, auto_clusters=bool(auto),
                         n_clusters=int(n_cl), embedding=emb, dbscan_eps=float(eps),
                         min_cluster_size=int(mcs))


def _scatter_click(ev) -> None:
    """A click on a sequence-space point selects that OTU in the Cluster Explorer (once per click)."""
    ss = st.session_state
    try:
        pts = list(ev.selection.points)
    except Exception:  # noqa: BLE001
        pts = []
    if not pts:
        return
    cd = pts[0].get("customdata") or []
    sig = (pts[0].get("curve_number"), pts[0].get("point_index"))
    if cd and ss.get("space_last") != sig:
        ss["space_last"] = sig
        ss["explorer_sel"] = cd[0]


def _cluster_explorer(res, df) -> None:
    counts = df.groupby("otu").size()
    present = res.otus[res.otus["otu"].isin(counts.index)]
    names = {r.otu: f"{r.otu} — {r.best_hit if not r.novel else 'Candidate novel · ' + r.best_hit} "
                    f"({counts[r.otu]} reads)" for r in present.itertuples()}
    html(ui.chart_title("🔍 Look inside a group"))
    if st.session_state.get("explorer_sel") not in names:
        st.session_state.pop("explorer_sel", None)
    sel = st.selectbox("Pick a group (OTU)", list(names), format_func=names.get, key="explorer_sel")
    o = present[present["otu"] == sel].iloc[0]

    html(f'<div class="cm"><div><span>Reads</span><b>{counts[sel]}</b></div>'
         f'<div><span>GC%</span><b>{o.mean_gc:.1f}%</b></div>'
         f'<div><span>Match to reference</span><b>{o.similarity:.1f}%</b></div></div>')
    lineage = " › ".join(x for x in (o.Phylum, o.Class) if x not in ("Unclassified", "Unassigned")) or "–"
    taxon_badge = f'<span class="badge{" nov" if o.novel else ""}">{ui.esc(o.best_hit)}</span>'
    status = (ui.chip(f"⚠️ Novel candidate ({o.novelty_reason})", "warn") if o.novel
              else ui.chip(f"✅ Known ({o.assigned_rank})", "ok"))
    html(ui.kv("Taxon", taxon_badge) + ui.kv("Lineage", ui.esc(lineage)) +
         ui.kv("Confidence", f"{o.confidence:.1f}%") + ui.kv("Status", status))
    st.plotly_chart(charts.length_hist_fig(res, sel), config=CHART_CFG)
    html('<div class="hint" style="margin-top:2px">Representative Read Sequence (FASTA)</div>')
    st.code(f">{o.otu}|{o.best_hit}\n{_wrap(o.rep_seq)}", language="text")


def render(res) -> None:
    window = header("Analysis",
                    "Group the DNA reads, see how they relate, and measure diversity")
    df = window_reads(res, window)
    _recompute_controls(res)
    if df.empty:
        st.warning("No clustered reads in the selected window.")
        return

    # ---- sequence space + cluster explorer
    left, right = st.columns([3, 2], gap="medium")
    with left:
        with st.container(key="card_space"):
            t, d, s = st.columns([2.4, 1, 1.7], vertical_alignment="center")
            with t:
                html(ui.chart_title("Read map (similar reads sit close together)"))
            with d:
                dims = st.radio("Dimensions", ["2D", "3D"], horizontal=True, label_visibility="collapsed")
            with s:
                color_by = st.selectbox("Colour by", charts.COLOR_BY, label_visibility="collapsed")
            fig = charts.sequence_space_fig(res, df, color_by, dims)
            if dims == "2D":
                ev = st.plotly_chart(fig, config=CHART_CFG, on_select="rerun", selection_mode="points",
                                     key="space_2d")
                _scatter_click(ev)
            else:
                st.plotly_chart(fig, config=CHART_CFG)
            st.caption("Each point is one unique sequence (ASV); size = read abundance; ◆ red diamonds = "
                       "candidate novel clusters. " + ("Click a point to open its cluster in the Cluster Explorer."
                                                      if dims == "2D" else "Switch to 2D to click points."))
    with right:
        with st.container(key="card_explorer"):
            _cluster_explorer(res, df)

    st.write("")
    # ---- tabs
    t1, t2, t3, t4 = st.tabs(["🌿 Family tree", "📍 Sites and diversity",
                              "🔥 Site comparison", "📉 Enough sampling?"])
    with t1:
        style = st.radio("Chart type", ["Sunburst", "Treemap"], horizontal=True)
        st.plotly_chart(charts.hierarchy_fig(res, df, style), config=CHART_CFG)
        st.caption("Tip: click a block in the chart to zoom into that branch; click its title bar to zoom back out.")
        html(ui.section("🔎 Explore one group", "Pick a rank, then click any row to see that taxon's reads, sites, "
                                              "sub-taxa and OTU clusters."))
        rank = st.radio("Level to explore", RANKS, horizontal=True, key="hier_rank")
        tbl = details.rank_table(res, df, rank)
        ev = st.dataframe(tbl, hide_index=True, on_select="rerun", selection_mode="single-row",
                          key=f"hier_tbl_{rank}")
        row = panels.picked(ev, tbl)
        if row is None:
            panels.hint()
        else:
            panels.taxon_panel(res, df, rank, row["taxon"], key=f"hier_{rank}")
    with t2:
        a, b = st.columns([3, 2], gap="medium")
        with a:
            html(ui.chart_title("Main groups at each site (% of reads)"))
            st.plotly_chart(charts.site_composition_fig(site_composition(res, df, "Phylum")), config=CHART_CFG)
        with b:
            alpha = bio.site_alpha(df, res.novel_ids)
            m = st.selectbox("Diversity measure", ["shannon", "richness", "pielou", "gini_simpson", "chao1"])
            st.plotly_chart(charts.alpha_bar_fig(alpha, m), config=CHART_CFG)
        sites_tbl = site_alpha_display(res, df)
        ev = st.dataframe(sites_tbl, hide_index=True, on_select="rerun", selection_mode="single-row",
                          key="site_tbl")
        row = panels.picked(ev, sites_tbl)
        if row is None:
            panels.hint("👆 Click a site row to see its composition, diversity and top OTUs.")
        else:
            panels.site_panel(res, df, row["site"], key="an_site")
    with t3:
        bc = bio.bray_curtis(df)
        st.plotly_chart(charts.beta_heatmap_fig(bc), config=CHART_CFG)
        st.caption("How different two sites are (Bray-Curtis): 0 = same species mix, 1 = nothing in common.")
    with t4:
        st.plotly_chart(charts.rarefaction_fig(df), config=CHART_CFG)
        st.caption("When a curve flattens out, we have sampled enough to capture most of the diversity.")

    # ---- novel candidates
    st.write("")
    html(ui.section("🧬 Possible new species",
                    "Groups that do not match any known species well enough. "
                    "These are leads only: confirm with BLAST/GenBank before reporting."))
    nov = novel_table(res, df)
    if nov.empty:
        st.success("No candidate novel OTUs in the selected window.")
        return
    ev = st.dataframe(nov, hide_index=True, on_select="rerun", selection_mode="single-row", key="novel_tbl")
    row = panels.picked(ev, nov)
    if row is None:
        panels.hint("👆 Click a candidate row to see its distribution, lineage hint and sequence.")
    else:
        panels.otu_panel(res, df, row["otu"], key="an_novel")
