"""Shared constants and the parameter object used by every pipeline stage."""
from __future__ import annotations

from dataclasses import dataclass, asdict

RANKS = ["Phylum", "Class", "Order", "Family", "Genus", "Species"]

METRIC_COSINE = "Cosine K-mer TF-IDF Similarity"
METRIC_JACCARD = "Jaccard K-mer Similarity (Mash-adjusted)"
SIMILARITY_METRICS = [METRIC_COSINE, METRIC_JACCARD]

CLUSTER_METHODS = ["Agglomerative", "KMeans", "DBSCAN", "HDBSCAN"]
EMBEDDINGS = ["PCA + UMAP", "PCA only"]

MAX_READS = 20000      # safety cap for interactive use
MAX_AGGLO = 4000       # dense distance matrix limit for agglomerative / DBSCAN / HDBSCAN


@dataclass
class Params:
    # features
    k: int = 6                                   # k-mer size, 3..7
    use_tfidf: bool = True
    similarity_metric: str = METRIC_COSINE
    # QC
    min_phred: float = 20.0                      # FASTQ only
    min_length: int = 100
    max_length: int = 1000
    max_n_fraction: float = 0.05
    chimera_screen: bool = True
    # clustering
    cluster_method: str = "Agglomerative"
    auto_clusters: bool = True                   # choose k by cosine silhouette
    n_clusters: int = 12
    max_clusters: int = 40
    dbscan_eps: float = 0.40                     # cosine distance
    min_cluster_size: int = 2
    embedding: str = "PCA + UMAP"
    # novelty
    novelty_threshold: float = 85.0              # % similarity

    @classmethod
    def from_dict(cls, d: dict | None) -> "Params":
        d = d or {}
        base = cls()
        kw = {}
        for key, val in d.items():
            if hasattr(base, key):
                kw[key] = type(getattr(base, key))(val)
        return cls(**kw)

    def to_dict(self) -> dict:
        return asdict(self)

    @property
    def metric_code(self) -> str:
        return "jaccard" if self.similarity_metric == METRIC_JACCARD else "cosine"
