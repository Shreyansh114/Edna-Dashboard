"""Novelty & outlier detection (pipeline stage 5).

An OTU is a *candidate novel taxon* when
  (a) its best reference similarity is below the configured threshold (default 85 %), or
  (b) Isolation Forest **and** Local Outlier Factor both mark its k-mer profile as
      structurally anomalous *and* the best hit is borderline (< threshold + 5 points).
      (A fixed 95 % ceiling wrongly flagged well-matched known species in tests.)
The 0-100 novelty score blends reference divergence with the outlier score.
"""
from __future__ import annotations

import warnings

import numpy as np
from sklearn.ensemble import IsolationForest
from sklearn.neighbors import LocalOutlierFactor

STRUCT_MARGIN = 5.0   # structural outliers only count within this many points above the threshold


def outlier_scores(Z: np.ndarray, seed: int = 0):
    """Return (outlier_flag[bool], outlier_score[0..1]) for OTU centroid profiles Z."""
    n = len(Z)
    if n < 8:
        return np.zeros(n, dtype=bool), np.zeros(n)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        iso = IsolationForest(n_estimators=200, contamination=0.1, random_state=seed).fit(Z)
        lof = LocalOutlierFactor(n_neighbors=min(5, n - 1), contamination=0.1, metric="cosine")
        lof_pred = lof.fit_predict(Z)
    iso_pred = iso.predict(Z)
    iso_s = -iso.score_samples(Z)
    lof_s = -lof.negative_outlier_factor_

    def rank01(v):
        r = np.argsort(np.argsort(v))
        return r / max(len(v) - 1, 1)

    score = (rank01(iso_s) + rank01(lof_s)) / 2
    return (iso_pred == -1) & (lof_pred == -1), score


def screen(similarity: np.ndarray, thr: float, flag: np.ndarray, oscore: np.ndarray):
    """-> (is_novel[bool], reason[str], novelty_score[0..100])."""
    similarity = np.asarray(similarity, dtype=float)
    below = similarity < thr
    struct = flag & (similarity < thr + STRUCT_MARGIN) & ~below
    reason = np.where(below, "Below similarity threshold",
                      np.where(struct, "Structural outlier (IF + LOF)", ""))
    score = 0.7 * (100.0 - similarity) + 0.3 * (oscore * 100.0)
    return below | struct, reason, np.round(np.clip(score, 0, 100), 2)
