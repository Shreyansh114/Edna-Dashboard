"""Plotly figure builders for every dashboard page."""
from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from . import biodiversity as bio
from .metrics import composition, daily_reads, daily_shannon
from .pipeline import PipelineResult

ACCENT = "#2563eb"
PALETTE = ["#2563eb", "#64748b", "#14b8a6", "#ec4899", "#8b5cf6", "#f59e0b", "#10b981", "#0ea5e9",
           "#f43f5e", "#84cc16", "#a855f7", "#f97316", "#06b6d4", "#eab308", "#6366f1", "#22c55e",
           "#d946ef", "#fb7185", "#38bdf8", "#a3e635", "#94a3b8", "#c084fc", "#fbbf24", "#2dd4bf"]
NOVEL_COLOR = "#dc2626"
_BASE = dict(paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
             font=dict(size=11, color="#475569"), margin=dict(l=8, r=8, t=8, b=8))
_DAY_MS = 86_400_000


def set_accent(color: str) -> None:
    global ACCENT
    ACCENT = color


def _rgba(hex_color: str, a: float) -> str:
    h = hex_color.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    return f"rgba({r},{g},{b},{a})"


def _empty(msg: str, height: int = 260) -> go.Figure:
    fig = go.Figure()
    fig.add_annotation(text=msg, showarrow=False, font=dict(size=13, color="#94a3b8"))
    fig.update_layout(**_BASE, height=height, xaxis_visible=False, yaxis_visible=False)
    return fig


# --------------------------------------------------------------------------- #
# Overview
# --------------------------------------------------------------------------- #
def trend_fig(df: pd.DataFrame, mode: str) -> go.Figure:
    s = daily_reads(df) if mode == "Reads per day" else daily_shannon(df)
    many = len(s) > 8
    fig = go.Figure(go.Scatter(
        x=s.index, y=s.values, connectgaps=True, mode="lines" if many else "lines+markers",
        line=dict(color=ACCENT, width=2.2, shape="spline", smoothing=1.0),
        fill="tozeroy", fillcolor=_rgba(ACCENT, 0.10),
        hovertemplate=("%{x|%b %d}<br>%{y} reads<extra></extra>" if mode == "Reads per day"
                       else "%{x|%b %d}<br>%{y:.2f}<extra></extra>")))
    fig.update_layout(**_BASE, height=290, showlegend=False)
    fig.update_xaxes(showgrid=False, tickformat="%b %d", linecolor="#e2e8f0",
                     **({"dtick": 3 * _DAY_MS} if many else {}))
    fig.update_yaxes(gridcolor="#eef2f7", zeroline=False, rangemode="tozero",
                     title_text="reads / day" if mode == "Reads per day" else "Diversity score (3-day average)")
    return fig


def donut_fig(res: PipelineResult, df: pd.DataFrame, rank: str, shannon_value: float) -> go.Figure:
    comp = composition(res, df, rank)
    colors = [PALETTE[i % len(PALETTE)] for i in range(len(comp))]
    fig = go.Figure(go.Pie(
        labels=comp["taxon"], values=comp["reads"], hole=0.58, sort=False,
        marker=dict(colors=colors, line=dict(color="#fff", width=2)),
        text=[f"{p:.1f}%" if p >= 3 else "" for p in comp["pct"]], textinfo="text",
        textfont=dict(color="#fff", size=10), insidetextorientation="horizontal",
        hovertemplate="%{label}<br>%{value} reads (%{percent})<extra></extra>",
        domain=dict(x=[0, 0.64])))
    fig.update_layout(
        **{**_BASE, "margin": dict(l=0, r=0, t=4, b=4)}, height=290,
        legend=dict(x=0.68, y=0.5, font=dict(size=10, color="#334155"), itemsizing="constant"),
        annotations=[
            dict(text=f"<b>{shannon_value:.2f}</b>", x=0.32, y=0.54, showarrow=False,
                 font=dict(size=20, color="#0f172a")),
            dict(text="Shannon H'", x=0.32, y=0.44, showarrow=False, font=dict(size=10, color="#64748b"))])
    return fig


# --------------------------------------------------------------------------- #
# Analytics
# --------------------------------------------------------------------------- #
COLOR_BY = ["Assigned Taxon", "OTU Cluster", "Phylum", "Novelty Status"]


def _asv_table(res: PipelineResult, df: pd.DataFrame) -> pd.DataFrame:
    """ASV points (restricted to reads in `df`) with embedding + taxonomy columns."""
    if res.embed is None or res.asvs.empty:
        return pd.DataFrame()
    a = res.asvs[["asv_id", "size", "otu"]].copy()
    a[["x", "y", "z"]] = res.embed[["x", "y", "z"]].to_numpy()
    in_win = set(df["asv"].dropna().astype(int))
    a = a[a["asv_id"].isin(in_win) & a["otu"].notna()]
    o = res.otus[["otu", "label", "best_hit", "Phylum", "novel", "similarity"]]
    a = a.merge(o, on="otu", how="left")
    a["taxon"] = np.where(a["novel"], "Candidate novel · " + a["best_hit"].astype(str), a["best_hit"])
    a["status"] = np.where(a["novel"], "Candidate novel", "Known taxon")
    return a


def sequence_space_fig(res: PipelineResult, df: pd.DataFrame, color_by: str, dims: str) -> go.Figure:
    a = _asv_table(res, df)
    if a.empty:
        return _empty("No sequence embedding available")
    key = {"Assigned Taxon": "taxon", "OTU Cluster": "otu", "Phylum": "Phylum",
           "Novelty Status": "status"}[color_by]
    groups = sorted(a[key].unique())
    fig = go.Figure()
    for i, g in enumerate(groups):
        d = a[a[key] == g]
        novel = bool(d["novel"].all())
        color = NOVEL_COLOR if (key == "status" and g == "Candidate novel") else PALETTE[i % len(PALETTE)]
        mk = dict(color=color, size=(6 + 3 * np.sqrt(d["size"])).clip(upper=22),
                  symbol="diamond" if novel or g == "Candidate novel" else "circle",
                  opacity=0.85, line=dict(color="#fff", width=0.8))
        hover = ("<b>%{customdata[0]}</b><br>%{customdata[1]}<br>reads: %{customdata[2]}"
                 "<br>similarity: %{customdata[3]:.1f}%<extra></extra>")
        cd = np.c_[d["otu"], d["taxon"], d["size"], d["similarity"]]
        if dims == "3D":
            fig.add_trace(go.Scatter3d(x=d["x"], y=d["y"], z=d["z"], mode="markers", name=str(g),
                                       marker={**mk, "size": mk["size"] * 0.55, "line": dict(width=0)},
                                       customdata=cd, hovertemplate=hover))
        else:
            fig.add_trace(go.Scatter(x=d["x"], y=d["y"], mode="markers", name=str(g), marker=mk,
                                     customdata=cd, hovertemplate=hover))
    lab = res.embed_label
    layout = {**_BASE, "height": 430, "margin": dict(l=0, r=0, t=4, b=0),
              "legend": dict(font=dict(size=9), itemsizing="constant", x=1.01, y=1)}
    if dims == "3D":
        ax = dict(showbackground=False, gridcolor="#eef2f7", zeroline=False, showticklabels=False)
        fig.update_layout(**layout, scene=dict(xaxis={**ax, "title": f"{lab} 1"}, yaxis={**ax, "title": f"{lab} 2"},
                                               zaxis={**ax, "title": f"{lab} 3"}))
    else:
        fig.update_layout(**layout)
        fig.update_xaxes(title_text=f"{lab} 1", showgrid=False, zeroline=False, showticklabels=False)
        fig.update_yaxes(title_text=f"{lab} 2", gridcolor="#eef2f7", zeroline=False, showticklabels=False)
    return fig


def length_hist_fig(res: PipelineResult, otu: str) -> go.Figure:
    d = res.passed
    d = d[d["otu"] == otu]
    fig = go.Figure(go.Histogram(x=d["length"], nbinsx=14, marker_color=ACCENT))
    fig.update_layout(**{**_BASE, "margin": dict(l=4, r=4, t=4, b=4)}, height=150, bargap=0.05, showlegend=False)
    fig.update_xaxes(title_text="Read length (bp)", showgrid=False)
    fig.update_yaxes(title_text="Reads", gridcolor="#eef2f7", zeroline=False)
    return fig


def hierarchy_fig(res: PipelineResult, df: pd.DataFrame, style: str = "Sunburst") -> go.Figure:
    """Phylum > Class > Order > Family > Genus > Species hierarchy weighted by read counts."""
    counts = df.groupby("otu").size()
    nodes: dict[tuple, int] = {}
    for r in res.otus.itertuples():
        n = int(counts.get(r.otu, 0))
        if not n:
            continue
        path = [x for x in (r.Phylum, r.Class, r.Order, r.Family, r.Genus, r.Species)
                if x not in ("Unclassified", "Unassigned")]
        if r.novel:
            path = path[:1] + [f"Candidate novel ({r.otu})"]
        if not path:
            path = [f"Unassigned ({r.otu})"]
        for i in range(1, len(path) + 1):
            nodes[tuple(path[:i])] = nodes.get(tuple(path[:i]), 0) + n
    if not nodes:
        return _empty("No reads in the selected window")
    roots = sorted({k[0] for k in nodes})
    color_of = {r: PALETTE[i % len(PALETTE)] for i, r in enumerate(roots)}
    ids = ["/".join(k) for k in nodes]
    labels = [k[-1] for k in nodes]
    parents = ["/".join(k[:-1]) for k in nodes]
    values = list(nodes.values())
    colors = [NOVEL_COLOR if k[-1].startswith("Candidate novel") else color_of[k[0]] for k in nodes]
    common = dict(ids=ids, labels=labels, parents=parents, values=values, branchvalues="total",
                  marker=dict(colors=colors, line=dict(color="#fff", width=1)),
                  hovertemplate="<b>%{label}</b><br>%{value} reads<extra></extra>")
    fig = go.Figure(go.Treemap(**common) if style == "Treemap" else
                    go.Sunburst(**common, insidetextorientation="radial"))
    fig.update_layout(**{**_BASE, "margin": dict(l=0, r=0, t=4, b=0)}, height=520)
    return fig


def site_composition_fig(comp: pd.DataFrame) -> go.Figure:
    """comp: site x taxon read-share (%)."""
    if comp.empty:
        return _empty("No data")
    fig = go.Figure()
    for i, col in enumerate(comp.columns):
        fig.add_trace(go.Bar(x=comp.index, y=comp[col], name=str(col), marker_color=PALETTE[i % len(PALETTE)],
                             hovertemplate="%{x}<br>" + str(col) + ": %{y:.1f}%<extra></extra>"))
    fig.update_layout(**_BASE, barmode="stack", height=340, legend=dict(font=dict(size=10)))
    fig.update_yaxes(title_text="Read share (%)", gridcolor="#eef2f7", zeroline=False)
    return fig


def alpha_bar_fig(table: pd.DataFrame, metric: str = "shannon") -> go.Figure:
    t = table.sort_values(metric)
    fig = go.Figure(go.Bar(x=t[metric], y=t["site"], orientation="h", marker_color=ACCENT,
                           text=t[metric].map("{:.2f}".format), textposition="outside",
                           hovertemplate="%{y}<br>%{x:.3f}<extra></extra>"))
    fig.update_layout(**_BASE, height=300, showlegend=False)
    fig.update_xaxes(gridcolor="#eef2f7", zeroline=False, title_text=metric)
    fig.update_yaxes(showgrid=False)
    return fig


def beta_heatmap_fig(bc: pd.DataFrame) -> go.Figure:
    if bc.empty:
        return _empty("No data")
    fig = go.Figure(go.Heatmap(z=bc.values, x=list(bc.columns), y=list(bc.index), zmin=0, zmax=1,
                               colorscale="YlGnBu", text=np.round(bc.values, 2), texttemplate="%{text}",
                               colorbar=dict(title="BC", thickness=10),
                               hovertemplate="%{y} vs %{x}<br>Bray-Curtis = %{z:.3f}<extra></extra>"))
    fig.update_layout(**_BASE, height=420)
    fig.update_yaxes(autorange="reversed")
    return fig


def rarefaction_fig(df: pd.DataFrame, by_site: bool = True) -> go.Figure:
    if df.empty:
        return _empty("No data")
    fig = go.Figure()
    r = bio.rarefaction(df["otu"].to_numpy())
    fig.add_trace(go.Scatter(x=r["reads"], y=r["otus"], mode="lines", name="All sites",
                             line=dict(color="#0f172a", width=2.6, dash="dot")))
    if by_site:
        for i, (site, d) in enumerate(df.groupby("site")):
            rs = bio.rarefaction(d["otu"].to_numpy())
            fig.add_trace(go.Scatter(x=rs["reads"], y=rs["otus"], mode="lines", name=str(site),
                                     line=dict(color=PALETTE[i % len(PALETTE)], width=2)))
    fig.update_layout(**_BASE, height=380, legend=dict(font=dict(size=10)))
    fig.update_xaxes(title_text="Reads sampled", gridcolor="#eef2f7", zeroline=False)
    fig.update_yaxes(title_text="Expected OTUs", gridcolor="#eef2f7", zeroline=False)
    return fig


# --------------------------------------------------------------------------- #
# Reports
# --------------------------------------------------------------------------- #
def qc_bar_fig(qc: dict) -> go.Figure:
    failed = qc.get("failed", {})
    labels = ["Passed"] + list(failed)
    values = [qc["passed"]] + list(failed.values())
    fig = go.Figure(go.Bar(x=labels, y=values, marker_color=["#10b981"] + ["#f59e0b"] * len(failed),
                           text=values, textposition="outside"))
    fig.update_layout(**_BASE, height=260, showlegend=False)
    fig.update_yaxes(gridcolor="#eef2f7", zeroline=False)
    return fig


# --------------------------------------------------------------------------- #
# Detail panels
# --------------------------------------------------------------------------- #
def breakdown_bar_fig(series: pd.Series, xlabel: str = "reads", color: str | None = None, height: int = 230) -> go.Figure:
    """Horizontal bar chart of a labelled series (e.g. reads per site)."""
    if series.empty:
        return _empty("No data", height)
    s = series.iloc[::-1]
    fig = go.Figure(go.Bar(x=s.values, y=[str(i) for i in s.index], orientation="h",
                           marker_color=color or ACCENT, text=s.values, textposition="outside",
                           hovertemplate="%{y}: %{x}<extra></extra>"))
    fig.update_layout(**{**_BASE, "margin": dict(l=4, r=24, t=4, b=4)}, height=height, showlegend=False)
    fig.update_xaxes(gridcolor="#eef2f7", zeroline=False, title_text=xlabel)
    fig.update_yaxes(showgrid=False)
    return fig


def per_day_fig(series: pd.Series, height: int = 200) -> go.Figure:
    if series.empty:
        return _empty("No data", height)
    idx = pd.date_range(series.index.min(), series.index.max(), freq="D")
    s = series.reindex(idx, fill_value=0)
    fig = go.Figure(go.Bar(x=s.index, y=s.values, marker_color=ACCENT,
                           hovertemplate="%{x|%b %d}: %{y} reads<extra></extra>"))
    fig.update_layout(**{**_BASE, "margin": dict(l=4, r=4, t=4, b=4)}, height=height, showlegend=False)
    fig.update_xaxes(showgrid=False, tickformat="%b %d")
    fig.update_yaxes(gridcolor="#eef2f7", zeroline=False, title_text="reads / day")
    return fig
