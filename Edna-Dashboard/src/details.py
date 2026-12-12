"""Drill-down data for the click-to-inspect panels (pure pandas, no Streamlit)."""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import biodiversity as bio
from .config import RANKS
from .pipeline import PipelineResult

_OTU_COLS = ["otu", "best_hit", "similarity", "assigned_rank", "novel", "mean_gc", "label", *RANKS]


def _joined(res: PipelineResult, df: pd.DataFrame) -> pd.DataFrame:
    return df.merge(res.otus[_OTU_COLS], on="otu", how="left")


def _span(dates: pd.Series) -> str:
    if dates.empty:
        return "–"
    a, b = dates.min(), dates.max()
    return f"{a:%d %b %Y}" if a == b else f"{a:%d %b} → {b:%d %b %Y}"


# --------------------------------------------------------------------------- #
# Rank table (rows to click on)
# --------------------------------------------------------------------------- #
def rank_table(res: PipelineResult, df: pd.DataFrame, rank: str) -> pd.DataFrame:
    m = _joined(res, df)
    g = m.groupby(rank)
    t = pd.DataFrame({"reads": g.size(), "otus": g["otu"].nunique(),
                      "sites": g["site"].nunique(), "novel_otus": g.apply(
                          lambda d: d.loc[d["novel"].fillna(False).astype(bool), "otu"].nunique(),
                          include_groups=False)})
    t["share_pct"] = (t["reads"] / max(len(df), 1) * 100).round(1)
    t = t.reset_index().rename(columns={rank: "taxon"})
    return t.sort_values("reads", ascending=False).reset_index(drop=True)[
        ["taxon", "reads", "share_pct", "otus", "sites", "novel_otus"]]


# --------------------------------------------------------------------------- #
# Taxon (any rank)
# --------------------------------------------------------------------------- #
def taxon_details(res: PipelineResult, df: pd.DataFrame, rank: str, taxon: str) -> dict:
    m = _joined(res, df)
    sub = m[m[rank] == taxon]
    n = len(sub)
    first = sub.iloc[0] if n else None
    i = RANKS.index(rank)
    lineage = [first[r] for r in RANKS[: i + 1]] if n else [taxon]
    otus = (sub.groupby("otu").agg(reads=("otu", "size"), best_hit=("best_hit", "first"),
                                   similarity=("similarity", "first"),
                                   assigned_rank=("assigned_rank", "first"), novel=("novel", "first"))
            .reset_index().sort_values("reads", ascending=False))
    children = None
    if i + 1 < len(RANKS):
        nxt = RANKS[i + 1]
        children = (sub.groupby(nxt).size().rename("reads").reset_index()
                    .rename(columns={nxt: "taxon"}).sort_values("reads", ascending=False))
        children.insert(0, "rank", nxt)
        children["share_in_taxon_pct"] = (children["reads"] / max(n, 1) * 100).round(1)
    return {
        "rank": rank, "taxon": taxon, "reads": n, "share": n / max(len(df), 1) * 100,
        "n_otus": int(sub["otu"].nunique()), "lineage": [x for x in lineage if x != "Unclassified"],
        "sites": sub.groupby("site").size().sort_values(ascending=False),
        "dates": _span(sub["date"]), "otus": otus, "children": children,
        "mean_similarity": float(np.average(sub["similarity"], weights=None)) if n else 0.0,
        "novel_otus": int(otus["novel"].fillna(False).astype(bool).sum()) if n else 0,
        "mean_gc": float(sub["mean_gc"].mean()) if n else 0.0,
    }


# --------------------------------------------------------------------------- #
# OTU
# --------------------------------------------------------------------------- #
def otu_details(res: PipelineResult, df: pd.DataFrame, otu: str) -> dict:
    o = res.otus[res.otus["otu"] == otu].iloc[0]
    sub = df[df["otu"] == otu]
    return {
        "row": o, "reads": len(sub), "n_asvs": int(sub["asv"].nunique()),
        "sites": sub.groupby("site").size().sort_values(ascending=False),
        "per_day": sub.groupby("date").size(), "dates": _span(sub["date"]),
        "len_min": int(sub["length"].min()) if len(sub) else 0,
        "len_max": int(sub["length"].max()) if len(sub) else 0,
        "len_mean": float(sub["length"].mean()) if len(sub) else 0.0,
        "read_sim": float(sub["sim_to_otu"].mean()) if len(sub) else 0.0,
    }


# --------------------------------------------------------------------------- #
# Site
# --------------------------------------------------------------------------- #
def site_details(res: PipelineResult, df: pd.DataFrame, site: str) -> dict:
    sub = df[df["site"] == site]
    m = _joined(res, sub)
    counts = sub.groupby("otu").size()
    top = (m.groupby(["otu", "label"]).size().rename("reads").reset_index()
           .sort_values("reads", ascending=False))
    top["share_pct"] = (top["reads"] / max(len(sub), 1) * 100).round(1)
    alpha = bio.site_alpha(sub.assign(site=site), res.novel_ids)
    return {
        "site": site, "reads": len(sub), "share": len(sub) / max(len(df), 1) * 100,
        "alpha": alpha.iloc[0] if len(alpha) else None, "top": top.head(10),
        "phyla": m.groupby("Phylum").size().sort_values(ascending=False),
        "dates": _span(sub["date"]), "n_otus": int(counts.size),
        "novel": sorted(set(sub["otu"]) & set(res.novel_ids)),
        "per_day": sub.groupby("date").size(),
    }
