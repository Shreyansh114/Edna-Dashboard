"""Ecological biodiversity assessment (pipeline stage 6).

Site-level alpha diversity, pairwise Bray-Curtis beta diversity and rarefaction curves.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform


def richness(counts) -> int:
    return int((np.asarray(counts) > 0).sum())


def shannon(counts) -> float:
    c = np.asarray(counts, dtype=float)
    c = c[c > 0]
    if c.sum() == 0:
        return 0.0
    p = c / c.sum()
    return float(-(p * np.log(p)).sum())


def gini_simpson(counts) -> float:
    c = np.asarray(counts, dtype=float)
    return float(1 - ((c / c.sum()) ** 2).sum()) if c.sum() else 0.0


def pielou(counts) -> float:
    s = richness(counts)
    return shannon(counts) / np.log(s) if s > 1 else 0.0


def chao1(counts) -> float:
    c = np.asarray(counts)
    c = c[c > 0]
    s_obs, f1, f2 = len(c), int((c == 1).sum()), int((c == 2).sum())
    if f2 > 0:
        return s_obs + f1 * f1 / (2.0 * f2)
    return s_obs + f1 * (f1 - 1) / 2.0


def alpha_row(counts) -> dict:
    return {"richness": richness(counts), "shannon": shannon(counts),
            "gini_simpson": gini_simpson(counts), "pielou": pielou(counts),
            "chao1": chao1(counts)}


def site_alpha(reads: pd.DataFrame, novel_ids: set) -> pd.DataFrame:
    rows = []
    for site, d in reads.groupby("site"):
        counts = d.groupby("otu").size()
        rows.append({"site": site, "reads": len(d), **alpha_row(counts.values),
                     "novel_otus": len(set(d["otu"]) & novel_ids)})
    cols = ["site", "reads", "richness", "shannon", "gini_simpson", "pielou", "chao1", "novel_otus"]
    out = pd.DataFrame(rows, columns=cols)
    return out.sort_values("shannon", ascending=False).reset_index(drop=True)


def site_otu_matrix(reads: pd.DataFrame) -> pd.DataFrame:
    return reads.pivot_table(index="otu", columns="site", values="read_id",
                             aggfunc="count", fill_value=0)


def bray_curtis(reads: pd.DataFrame) -> pd.DataFrame:
    """Pairwise Bray-Curtis dissimilarity between sites (0 = identical, 1 = no shared OTUs)."""
    m = site_otu_matrix(reads).T
    if len(m) < 2:
        return pd.DataFrame(np.zeros((len(m), len(m))), index=m.index, columns=m.index)
    d = squareform(pdist(m.values.astype(float), metric="braycurtis"))
    return pd.DataFrame(np.nan_to_num(d), index=m.index, columns=m.index)


def rarefaction(labels, n_perm: int = 30, seed: int = 0) -> pd.DataFrame:
    labels = np.asarray(labels)
    n = len(labels)
    if n == 0:
        return pd.DataFrame({"reads": [], "otus": []})
    rng = np.random.default_rng(seed)
    acc = np.zeros(n)
    for _ in range(n_perm):
        perm = labels[rng.permutation(n)]
        _, first = np.unique(perm, return_index=True)
        flag = np.zeros(n)
        flag[first] = 1
        acc += np.cumsum(flag)
    return pd.DataFrame({"reads": np.arange(1, n + 1), "otus": acc / n_perm})
