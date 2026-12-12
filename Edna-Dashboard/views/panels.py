"""Click-to-inspect detail panels (shown when a table row / scatter point is selected)."""
from __future__ import annotations

import streamlit as st

from src import charts, details, ui
from src.config import RANKS

from .common import CHART_CFG, html

HINT = "👆 Click a row in the table above to see its details here."


def picked(event, frame):
    """Row of `frame` selected in a `st.dataframe(on_select=...)` event, or None."""
    try:
        rows = list(event.selection.rows)
    except Exception:  # noqa: BLE001 - event may be missing on older Streamlit versions
        rows = []
    return frame.iloc[rows[0]] if rows and rows[0] < len(frame) else None


def hint(text: str = HINT) -> None:
    html(f'<div class="hint" style="margin:6px 0 14px 2px">{ui.esc(text)}</div>')


def _tiles(items) -> str:
    cells = "".join(f"<div><span>{ui.esc(a)}</span><b>{ui.esc(b)}</b></div>" for a, b in items)
    return f'<div class="cm" style="grid-template-columns:repeat({len(items)},1fr)">{cells}</div>'


def taxon_panel(res, df, rank: str, taxon: str, key: str) -> None:
    d = details.taxon_details(res, df, rank, taxon)
    with st.container(key=f"card_detail_{key}"):
        html(ui.chart_title(f"🔎 {rank}: {taxon}"))
        html(_tiles([("Reads", f"{d['reads']:,}"), ("Share of reads", f"{d['share']:.1f}%"),
                     ("OTUs", d["n_otus"]), ("Novel OTUs", d["novel_otus"])]))
        html(ui.kv("Lineage", ui.esc(" › ".join(d["lineage"]))) + ui.kv("Sampling window", ui.esc(d["dates"]))
             + ui.kv("Mean reference similarity", f"{d['mean_similarity']:.1f}%")
             + ui.kv("Found at", f"{len(d['sites'])} of {df['site'].nunique()} sites"))
        a, b = st.columns(2, gap="medium")
        with a:
            html('<div class="hint">Reads per site</div>')
            st.plotly_chart(charts.breakdown_bar_fig(d["sites"]), config=CHART_CFG, key=f"{key}_sites")
        with b:
            if d["children"] is not None and len(d["children"]):
                html(f'<div class="hint">Sub-taxa ({d["children"]["rank"].iloc[0]} level)</div>')
                st.dataframe(d["children"].drop(columns="rank"), hide_index=True)
        html('<div class="hint">OTU clusters in this taxon</div>')
        st.dataframe(d["otus"].rename(columns={"best_hit": "nearest_reference", "similarity": "similarity_pct"}),
                     hide_index=True)


def otu_panel(res, df, otu: str, key: str) -> None:
    d = details.otu_details(res, df, otu)
    o = d["row"]
    with st.container(key=f"card_detail_{key}"):
        title = f"{otu} — {o['best_hit']}" if not o["novel"] else f"{otu} — candidate novel (nearest: {o['best_hit']})"
        html(ui.chart_title(f"🔎 {title}"))
        html(_tiles([("Reads", d["reads"]), ("Unique sequences", d["n_asvs"]),
                     ("Ref similarity", f"{o['similarity']:.1f}%"), ("Novelty score", f"{o['novelty_score']:.0f}/100")]))
        lineage = " › ".join(x for x in (o[r] for r in RANKS) if x not in ("Unclassified", "Unassigned")) or "–"
        status = (ui.chip(f"⚠️ Novel candidate ({o['novelty_reason']})", "warn") if o["novel"]
                  else ui.chip(f"✅ Known ({o['assigned_rank']})", "ok"))
        html(ui.kv("Status", status) + ui.kv("Lineage", ui.esc(lineage))
             + ui.kv("Read length", f"{d['len_min']}–{d['len_max']} bp (mean {d['len_mean']:.0f})")
             + ui.kv("Mean GC", f"{o['mean_gc']:.1f}%") + ui.kv("Assignment confidence", f"{o['confidence']:.1f}%")
             + ui.kv("Sampling window", ui.esc(d["dates"])))
        a, b = st.columns(2, gap="medium")
        with a:
            html('<div class="hint">Reads per site</div>')
            st.plotly_chart(charts.breakdown_bar_fig(d["sites"]), config=CHART_CFG, key=f"{key}_sites")
        with b:
            html('<div class="hint">Reads per day</div>')
            st.plotly_chart(charts.per_day_fig(d["per_day"]), config=CHART_CFG, key=f"{key}_days")
        html('<div class="hint">Representative sequence (FASTA)</div>')
        seq = o["rep_seq"]
        st.code(f">{otu}|{o['best_hit']}\n" + "\n".join(seq[i:i + 70] for i in range(0, len(seq), 70)), language="text")


def site_panel(res, df, site: str, key: str) -> None:
    d = details.site_details(res, df, site)
    a = d["alpha"]
    with st.container(key=f"card_detail_{key}"):
        html(ui.chart_title(f"🔎 Site: {site}"))
        html(_tiles([("Reads", f"{d['reads']:,}"), ("Share of reads", f"{d['share']:.1f}%"),
                     ("Richness (OTUs)", d["n_otus"]),
                     ("Shannon H'", f"{a['shannon']:.2f}" if a is not None else "–")]))
        extra = ui.kv("Sampling window", ui.esc(d["dates"]))
        if a is not None:
            extra += (ui.kv("Gini-Simpson", f"{a['gini_simpson']:.3f}") + ui.kv("Pielou evenness", f"{a['pielou']:.3f}")
                      + ui.kv("Chao1 estimate", f"{a['chao1']:.1f}"))
        extra += ui.kv("Novel OTUs present", ui.esc(", ".join(d["novel"]) or "none"))
        html(extra)
        c1, c2 = st.columns(2, gap="medium")
        with c1:
            html('<div class="hint">Phylum composition (reads)</div>')
            st.plotly_chart(charts.breakdown_bar_fig(d["phyla"]), config=CHART_CFG, key=f"{key}_phyla")
        with c2:
            html('<div class="hint">Reads per day</div>')
            st.plotly_chart(charts.per_day_fig(d["per_day"]), config=CHART_CFG, key=f"{key}_days")
        html('<div class="hint">Top OTUs at this site</div>')
        st.dataframe(d["top"].rename(columns={"label": "taxon"}), hide_index=True)
