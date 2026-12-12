"""K-mer feature engineering (pipeline stage 2).

Sequences -> normalised 4^k k-mer frequency vectors (k in [3, 7]) with optional TF-IDF
weighting to accentuate taxon-diagnostic motifs.  Provides cosine and Mash-adjusted
Jaccard similarity (in percent).
"""
from __future__ import annotations

import numpy as np
from scipy import sparse
from sklearn.preprocessing import normalize

_LUT = np.full(256, -1, dtype=np.int64)
for _i, _c in enumerate("ACGT"):
    _LUT[ord(_c)] = _i
    _LUT[ord(_c.lower())] = _i


def kmer_codes(seq: str, k: int) -> np.ndarray:
    """Integer codes of all valid (ACGT-only) k-mers in `seq` (with repeats)."""
    arr = _LUT[np.frombuffer(seq.encode("ascii", "ignore"), dtype=np.uint8)]
    if len(arr) < k:
        return np.empty(0, dtype=np.int64)
    win = np.lib.stride_tricks.sliding_window_view(arr, k)
    win = win[(win >= 0).all(axis=1)]
    if win.size == 0:
        return np.empty(0, dtype=np.int64)
    return win @ (4 ** np.arange(k - 1, -1, -1, dtype=np.int64))


def count_matrix(seqs: list[str], k: int) -> sparse.csr_matrix:
    """(n_seqs x 4^k) sparse k-mer COUNT matrix."""
    indptr, idx, val = [0], [], []
    for s in seqs:
        u, c = np.unique(kmer_codes(s, k), return_counts=True)
        idx.append(u)
        val.append(c)
        indptr.append(indptr[-1] + len(u))
    cols = np.concatenate(idx) if idx else np.empty(0, dtype=np.int64)
    data = np.concatenate(val).astype(np.float32) if val else np.empty(0, dtype=np.float32)
    return sparse.csr_matrix((data, cols, np.asarray(indptr)), shape=(len(seqs), 4**k))


def idf_weights(*count_mats: sparse.csr_matrix) -> np.ndarray:
    """Smooth inverse document frequency over all supplied matrices."""
    stacked = sparse.vstack(count_mats, format="csr")
    n = stacked.shape[0]
    df = np.asarray((stacked > 0).sum(axis=0)).ravel()
    return (np.log((1 + n) / (1 + df)) + 1.0).astype(np.float32)


def vectorize(counts: sparse.csr_matrix, idf: np.ndarray | None = None) -> sparse.csr_matrix:
    """Frequency (L1) -> optional TF-IDF -> L2-normalised vectors."""
    X = normalize(counts.astype(np.float32), norm="l1")
    if idf is not None:
        X = X @ sparse.diags(idf)
    return normalize(X, norm="l2").tocsr()


def binary(counts: sparse.csr_matrix) -> sparse.csr_matrix:
    b = counts.copy()
    b.data[:] = 1.0
    return b


def cosine_percent(A: sparse.csr_matrix, B: sparse.csr_matrix) -> np.ndarray:
    return np.clip((A @ B.T).toarray(), 0.0, 1.0) * 100.0


def jaccard_percent(A_counts, B_counts, k: int) -> np.ndarray:
    """Mash-adjusted identity (%) from k-mer set Jaccard: 1 + ln(2J/(1+J))/k."""
    A, B = binary(A_counts), binary(B_counts)
    inter = (A @ B.T).toarray()
    na = np.asarray(A.sum(axis=1)).ravel()[:, None]
    nb = np.asarray(B.sum(axis=1)).ravel()[None, :]
    j = inter / np.maximum(na + nb - inter, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        ident = 1.0 + np.log(2 * j / (1 + j)) / k
    return np.clip(np.where(j > 0, ident, 0.0), 0.0, 1.0) * 100.0


def gc_content(seq: str) -> float:
    acgt = sum(seq.count(b) for b in "ACGT")
    return 100.0 * (seq.count("G") + seq.count("C")) / acgt if acgt else 0.0
