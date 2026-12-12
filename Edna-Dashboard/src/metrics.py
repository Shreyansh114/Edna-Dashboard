"""Dashboard metrics derived from a PipelineResult (pure pandas/numpy, no Streamlit)."""
from __future__ import annotations

import html as _html

import numpy as np
import pandas as pd

from . import biodiversity as bio
from .pipeline import PipelineResult

WINDOWS = {"Last 7 days": 7, "Last 14 days": 14, "Last 30 days": 30, "All time": None}


# --------------------------------------------------------------------------- #
# Window selection
# --------------------------------------------------------------------------- #
def window_reads(res: PipelineResult, label: str) -> pd.DataFrame:
    """Passed reads inside the chosen window (anchored on the newest read)."""
    df = res.passed
    days = WINDOWS.get(label)
    if df.empty or days is None:
        return df
    end = df["date"].max()
    return df[df["date"] > end - pd.Timedelta(days=days)]


def _halves(df: pd.DataFrame):
    if df.empty:
        return df, df
    lo, hi = df["date"].min(), df["date"].max()
    mid = lo + (hi - lo) / 2
    return df[df["date"] <= mid], df[df["date"] > mid]


def pct_change(new: float, old: float) -> float:
    return 0.0 if old == 0 else (new - old) / old * 100.0


# --------------------------------------------------------------------------- #
# Daily series
# --------------------------------------------------------------------------- #
def day_index(df: pd.DataFrame) -> pd.DatetimeIndex:
    if df.empty:
        return pd.DatetimeIndex([])
    return pd.date_range(df["date"].min(), df["date"].max(), freq="D")


def daily_reads(df: pd.DataFrame) -> pd.Series:
    return df.groupby("date").size().reindex(day_index(df), fill_value=0)


def daily_shannon(df: pd.DataFrame, roll: int = 3) -> pd.Series:
    out = []
    for d in day_index(df):
        sub = df[(df["date"] <= d) & (df["date"] > d - pd.Timedelta(days=roll))]
        out.append(bio.shannon(sub.groupby("otu").size()) if len(sub) else np.nan)
    return pd.Series(out, index=day_index(df))


def cumulative_otus(df: pd.DataFrame, only: set | None = None) -> pd.Series:
    seen: set = set()
    out = []
    for d in day_index(df):
        today = set(df.loc[df["date"] == d, "otu"])
        if only is not None:
            today &= only
        seen |= today
        out.append(len(seen))
    return pd.Series(out, index=day_index(df))


# --------------------------------------------------------------------------- #
# KPIs
# --------------------------------------------------------------------------- #
def kpis(res: PipelineResult, df: pd.DataFrame) -> dict:
    novel_ids = res.novel_ids
    first, second = _halves(df)

    def stats(d):
        return {"reads": len(d), "otus": d["otu"].nunique(),
                "shannon": bio.shannon(d.groupby("otu").size()),
                "novel": len(set(d["otu"]) & novel_ids)}

    now, a, b = stats(df), stats(first), stats(second)
    return {
        "reads": now["reads"], "otus": now["otus"], "shannon": now["shannon"], "novel": now["novel"],
        "sites": df["site"].nunique(),
        # reads / Shannon: second half vs first half; OTU & novel counts are cumulative, so
        # report growth of the distinct count since mid-window (never negative).
        "delta": {"reads": pct_change(b["reads"], a["reads"]),
                  "shannon": pct_change(b["shannon"], a["shannon"]),
                  "otus": pct_change(now["otus"], a["otus"]),
                  "novel": pct_change(now["novel"], a["novel"])},
        "shannon_shift": b["shannon"] - a["shannon"],
        "spark": {"reads": daily_reads(df).tolist(), "otus": cumulative_otus(df).tolist(),
                  "shannon": daily_shannon(df).ffill().bfill().tolist(),
                  "novel": cumulative_otus(df, novel_ids).tolist()},
    }


# --------------------------------------------------------------------------- #
# Tables
# --------------------------------------------------------------------------- #
def composition(res: PipelineResult, df: pd.DataFrame, rank: str) -> pd.DataFrame:
    m = df.merge(res.otus[["otu", rank]], on="otu", how="left")
    out = m.groupby(rank).size().rename("reads").reset_index().rename(columns={rank: "taxon"})
    out["pct"] = out["reads"] / max(out["reads"].sum(), 1) * 100
    return out.sort_values("reads", ascending=False).reset_index(drop=True)


def site_alpha(res: PipelineResult, df: pd.DataFrame) -> pd.DataFrame:
    return bio.site_alpha(df, res.novel_ids)


def site_composition(res: PipelineResult, df: pd.DataFrame, rank: str = "Phylum") -> pd.DataFrame:
    """Site x taxon read-share (%) matrix."""
    m = df.merge(res.otus[["otu", rank]], on="otu")
    t = m.pivot_table(index="site", columns=rank, values="read_id", aggfunc="count", fill_value=0)
    return t.div(t.sum(axis=1), axis=0) * 100


def site_alpha_display(res: PipelineResult, df: pd.DataFrame) -> pd.DataFrame:
    t = site_alpha(res, df)
    return t.rename(columns={"site": "site", "reads": "read_count", "richness": "richness_S",
                             "shannon": "shannon_H", "gini_simpson": "gini_simpson",
                             "pielou": "pielou_J", "chao1": "chao1", "novel_otus": "novel_otus"}).round(3)


def cluster_table(res: PipelineResult, df: pd.DataFrame | None = None) -> pd.DataFrame:
    """OTU table shaped like the Reports tab (optionally restricted to reads in `df`)."""
    o = res.otus.copy()
    if df is not None:
        counts = df.groupby("otu").size()
        o = o[o["otu"].isin(counts.index)].copy()
        o["reads"] = o["otu"].map(counts)
    out = o.rename(columns={"reads": "read_count", "best_hit": "assigned_taxon",
                            "similarity": "similarity_pct", "confidence": "confidence_score",
                            "novel": "is_novel"})
    # a novel cluster is NOT the species it resembles - label it as a candidate
    out["assigned_taxon"] = [f"Candidate novel (nearest: {t})" if n else t
                             for t, n in zip(out["assigned_taxon"], out["is_novel"])]
    return out[["cluster_id", "read_count", "mean_gc", "Phylum", "Class", "assigned_taxon",
                "assigned_rank", "similarity_pct", "confidence_score", "novelty_score", "is_novel"]
               ].rename(columns={"Phylum": "phylum", "Class": "class"})


def novel_table(res: PipelineResult, df: pd.DataFrame | None = None) -> pd.DataFrame:
    t = cluster_table(res, df)
    nov = res.otus.set_index("cluster_id")
    t = t[t["is_novel"]].copy()
    t.insert(1, "otu", [nov.loc[c, "otu"] for c in t["cluster_id"]])
    t["nearest_reference"] = [nov.loc[c, "best_hit"] for c in t["cluster_id"]]
    t["reason"] = [nov.loc[c, "novelty_reason"] for c in t["cluster_id"]]
    return t.drop(columns=["assigned_taxon", "is_novel", "class", "assigned_rank"])


# --------------------------------------------------------------------------- #
# Text insights / similarity card
# --------------------------------------------------------------------------- #
def insights(res: PipelineResult, df: pd.DataFrame, k: dict) -> list[tuple[str, str]]:
    """[(label, html_body)] — bodies contain escaped values and <b> tags only."""
    if df.empty:
        return [("No data", "No reads fall inside the selected window.")]
    esc = lambda x: _html.escape(str(x))
    top = composition(res, df, "Phylum").iloc[0]
    out = [("Dominant Phylum",
            f"<b>{esc(top.taxon)}</b> accounts for <b>{top.pct:.1f}%</b> ({int(top.reads)} reads) "
            f"of filtered sequences."),
           ("Diversity Dynamics",
            f"Shannon diversity shifted by <b>{k['shannon_shift']:+.2f}</b> vs the prior window.")]
    n = k["novel"]
    out.append(("Novelty Screening",
                f"Flagged <b>{n} candidate novel OTU{'s' if n != 1 else ''}</b> diverging below "
                f"reference similarity thresholds." if n
                else "No candidate novel OTUs fall below the reference similarity threshold."))
    st = site_alpha(res, df)
    if not st.empty:
        b = st.iloc[0]
        out.append(("Biodiversity Hotspot",
                    f"<b>{esc(b['site'])}</b> recorded the highest site-level Shannon index "
                    f"(H' = <b>{b['shannon']:.2f}</b>)."))
    return out


def similarity_range(res: PipelineResult, df: pd.DataFrame) -> dict:
    present = res.otus[res.otus["otu"].isin(df["otu"].unique())]
    if present.empty:
        return {"min": 0.0, "mean": 0.0, "max": 0.0, "confidence": 0.0}
    return {"min": float(present["similarity"].min()), "mean": float(present["similarity"].mean()),
            "max": float(present["similarity"].max()), "confidence": float(df["sim_to_otu"].mean())}
