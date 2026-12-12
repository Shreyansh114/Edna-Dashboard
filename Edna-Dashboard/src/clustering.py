"""Unsupervised OTU clustering + sequence-space embedding (pipeline stage 3).

Methods: Agglomerative (average linkage, cosine), KMeans, DBSCAN, HDBSCAN.
The number of clusters is chosen automatically with the cosine silhouette score.
Embeddings: TruncatedSVD ("PCA") followed by UMAP, with a t-SNE fallback when
`umap-learn` is not installed.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from sklearn.cluster import DBSCAN, HDBSCAN, KMeans
from sklearn.decomposition import TruncatedSVD
from sklearn.manifold import TSNE
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import normalize

from .config import MAX_AGGLO, Params


def cosine_distance_matrix(X) -> np.ndarray:
    d = 1.0 - (X @ X.T).toarray()
    np.fill_diagonal(d, 0.0)
    return np.clip((d + d.T) / 2, 0.0, 2.0)


def reduce_dense(X, n_components: int = 50, seed: int = 0) -> np.ndarray:
    """L2-normalised SVD projection (fast dense proxy for cosine geometry)."""
    n_comp = max(1, min(n_components, X.shape[0] - 1, X.shape[1] - 1))
    Z = TruncatedSVD(n_components=n_comp, random_state=seed).fit_transform(X)
    return normalize(Z)


def _sil(D_or_Z, labels, metric, sample=2000) -> float:
    if len(set(labels)) < 2 or len(set(labels)) >= len(labels):
        return -1.0
    n = len(labels)
    return float(silhouette_score(D_or_Z, labels, metric=metric,
                                  sample_size=min(sample, n - 1) if n > sample else None,
                                  random_state=0))


def _auto_range(n: int, kmax: int) -> range:
    return range(2, max(3, min(kmax, n - 1) + 1))


def cluster_asvs(X, weights: np.ndarray, p: Params) -> tuple[np.ndarray, dict]:
    """Cluster ASV vectors. Returns (labels with -1 = noise, info dict)."""
    n = X.shape[0]
    info = {"method": p.cluster_method, "silhouette": None, "chosen_k": None, "noise": 0,
            "note": "", "candidates": []}
    if n < 3:
        return np.arange(n), {**info, "chosen_k": n, "note": "Too few sequences to cluster."}

    method = p.cluster_method
    if method != "KMeans" and n > MAX_AGGLO:
        method = "KMeans"
        info["method"] = "KMeans"
        info["note"] = f"{n:,} ASVs exceed {MAX_AGGLO:,}; switched to KMeans."

    if method == "Agglomerative":
        D = cosine_distance_matrix(X)
        Z = linkage(squareform(D, checks=False), method="average")
        ks = _auto_range(n, p.max_clusters) if p.auto_clusters else [min(p.n_clusters, n)]
        best = None
        for k in ks:
            lab = fcluster(Z, t=k, criterion="maxclust") - 1
            s = _sil(D, lab, "precomputed") if p.auto_clusters else None
            info["candidates"].append((k, s))
            if best is None or (s is not None and s > best[0]):
                best = (s if s is not None else 0.0, lab, k)
        score, labels, chosen = best
        info.update(chosen_k=int(chosen), silhouette=None if not p.auto_clusters else score)

    elif method == "KMeans":
        Zd = reduce_dense(X)
        ks = _auto_range(n, p.max_clusters) if p.auto_clusters else [min(p.n_clusters, n)]
        best = None
        for k in ks:
            km = KMeans(n_clusters=k, n_init=3, random_state=0).fit(Zd, sample_weight=weights)
            s = _sil(Zd, km.labels_, "cosine") if p.auto_clusters else None
            info["candidates"].append((k, s))
            if best is None or (s is not None and s > best[0]):
                best = (s if s is not None else 0.0, km.labels_, k)
        score, labels, chosen = best
        info.update(chosen_k=int(chosen), silhouette=None if not p.auto_clusters else score)

    elif method == "DBSCAN":
        D = cosine_distance_matrix(X)
        labels = DBSCAN(eps=p.dbscan_eps, min_samples=max(2, p.min_cluster_size),
                        metric="precomputed").fit_predict(D)
    else:  # HDBSCAN
        D = cosine_distance_matrix(X)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FutureWarning)
            labels = HDBSCAN(min_cluster_size=max(2, p.min_cluster_size),
                             metric="precomputed").fit_predict(D)

    labels = np.asarray(labels, dtype=int)
    info["noise"] = int((labels < 0).sum())
    if method in ("DBSCAN", "HDBSCAN"):
        keep = labels >= 0
        info["chosen_k"] = int(len(set(labels[keep])))
        if keep.sum() > 2 and info["chosen_k"] > 1:
            info["silhouette"] = _sil(D[np.ix_(keep, keep)], labels[keep], "precomputed")
    return labels, info


# --------------------------------------------------------------------------- #
# Embedding
# --------------------------------------------------------------------------- #
def umap_available() -> bool:
    try:
        import umap  # noqa: F401
        return True
    except Exception:
        return False


def embed_3d(X, mode: str = "PCA + UMAP", seed: int = 0, max_points: int = 3000):
    """3-component embedding of ASV vectors -> (DataFrame x,y,z, label). Rows align with X."""
    n = X.shape[0]
    cols = ["x", "y", "z"]
    if n < 4 or n > max_points:
        Z = reduce_dense(X, 3, seed) if n >= 2 else np.zeros((n, 3))
        Z = np.pad(Z, ((0, 0), (0, 3 - Z.shape[1])))
        return pd.DataFrame(Z, columns=cols), "PCA"
    Z = reduce_dense(X, 30, seed)
    if mode == "PCA only":
        return pd.DataFrame(Z[:, :3], columns=cols), "PCA"
    if umap_available():
        import umap
        E = umap.UMAP(n_components=3, metric="cosine", random_state=seed,
                      n_neighbors=min(15, n - 1)).fit_transform(Z)
        return pd.DataFrame(E, columns=cols), "PCA + UMAP"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        E = TSNE(n_components=3, perplexity=max(2.0, min(30.0, (n - 1) / 3)), init="pca",
                 metric="cosine", random_state=seed, learning_rate="auto").fit_transform(Z)
    return pd.DataFrame(E, columns=cols), "PCA + t-SNE"
