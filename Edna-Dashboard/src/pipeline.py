"""Pipeline orchestrator: QC -> features -> clustering -> taxonomy -> novelty -> biodiversity."""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import biodiversity, clustering, novelty, taxonomy
from .config import MAX_READS, RANKS, Params
from .features import (count_matrix, cosine_percent, gc_content, idf_weights,
                       jaccard_percent, vectorize)
from .preprocessing import (attach_metadata, dereplicate, detect_chimeras, parse_sequences, qc_reason,
                            reads_frame)

ID_K = 8   # k-mer size used to estimate %-identity to the reference
OTU_COLS = ["cluster_id", "otu", "reads", "n_asvs", "mean_gc", "ref_id", "best_hit", "similarity",
            "confidence", "novelty_score", "novel", "novelty_reason", "depth", "assigned_rank",
            *RANKS, "label", "rep_id", "rep_seq"]


@dataclass
class PipelineResult:
    dataset_name: str
    params: dict
    reads: pd.DataFrame            # one row per input read
    asvs: pd.DataFrame             # unique sequences (ASVs) with their OTU
    otus: pd.DataFrame             # one row per OTU
    qc: dict
    log: list = field(default_factory=list)
    n_refs: int = 0
    n_ref_phyla: int = 0
    embed: pd.DataFrame | None = None     # x,y,z per ASV (aligned with asvs)
    embed_label: str = "PCA"
    cluster_info: dict = field(default_factory=dict)

    @property
    def passed(self) -> pd.DataFrame:
        return self.reads[self.reads["otu"].notna()]

    @property
    def novel_ids(self) -> set:
        return set(self.otus.loc[self.otus["novel"], "otu"]) if len(self.otus) else set()


def run_pipeline(fasta_text: str, ref_text: str, params: dict | None = None,
                 dataset_name: str = "reads.fasta", taxonomy_csv: str | None = None,
                 metadata_csv: str | None = None) -> PipelineResult:
    p = Params.from_dict(params)
    log: list[dict] = []

    def note(title: str, desc: str, kind: str = "info"):
        log.append({"title": title, "desc": desc, "kind": kind, "time": time.strftime("%H:%M:%S")})

    # ---- 1. parse + QC ------------------------------------------------------
    records = parse_sequences(fasta_text)
    if not records:
        raise ValueError("No sequences found. Upload a FASTA (>) or FASTQ (@) file.")
    ref = taxonomy.load_reference(ref_text, taxonomy_csv)
    note("FASTA loaded", f"{dataset_name}: {len(records):,} sequences parsed")

    reads = attach_metadata(reads_frame(records), metadata_csv)
    n_raw = len(reads)
    reads["qc_fail"] = [qc_reason(s, q, p) for s, q in zip(reads["sequence"], reads["mean_q"])]
    ok = reads["qc_fail"].isna().to_numpy()

    if p.chimera_screen and ok.any():
        idx = np.flatnonzero(ok)
        chim = detect_chimeras(reads["sequence"].values[idx].tolist(), ref.seqs, ref.genus)
        reads.loc[reads.index[idx[chim]], "qc_fail"] = "Putative chimera"
        ok = reads["qc_fail"].isna().to_numpy()
    n_pass = int(ok.sum())
    note("Quality filter", f"{n_pass:,} of {n_raw:,} reads retained "
                           f"({p.min_length}-{p.max_length} bp, max N {p.max_n_fraction:.0%}"
                           f"{', chimera screen' if p.chimera_screen else ''})")

    reads["asv"] = pd.array([pd.NA] * n_raw, dtype="Int64")
    reads["otu"] = pd.Series([None] * n_raw, dtype=object)
    reads["sim_to_otu"] = np.nan
    qc = {"raw": n_raw, "passed": n_pass, "failed": reads["qc_fail"].value_counts().to_dict()}

    def finish(otus=None, asvs=None, embed=None, label="PCA", info=None):
        return PipelineResult(dataset_name, p.to_dict(), reads,
                              asvs if asvs is not None else pd.DataFrame(columns=["asv_id", "sequence", "size", "otu"]),
                              otus if otus is not None else pd.DataFrame(columns=OTU_COLS),
                              qc, log, len(ref), ref.n_phyla, embed, label, info or {})

    if n_pass == 0:
        note("Clustering skipped", "No reads passed the quality filter", "warn")
        return finish()

    idx = np.flatnonzero(ok)
    if len(idx) > MAX_READS:
        note("Read cap applied", f"Only the first {MAX_READS:,} passing reads were used", "warn")
        idx = idx[:MAX_READS]
    passed = reads.iloc[idx]

    # ---- dereplicate to ASVs ---------------------------------------------------
    asvs, asv_of_read = dereplicate(passed)
    reads.loc[reads.index[idx], "asv"] = asv_of_read
    note("Dereplication", f"{len(asvs):,} unique ASVs from {len(idx):,} reads")

    # ---- 2. k-mer features -----------------------------------------------------
    seqs = asvs["sequence"].tolist()
    C = count_matrix(seqs, p.k)
    Rc = count_matrix(ref.seqs, p.k)
    idf = idf_weights(Rc) if p.use_tfidf else None   # IDF from the reference DB: taxon-diagnostic motifs
    X = vectorize(C, idf)
    Xr = vectorize(Rc, idf)

    # ---- 3. clustering ---------------------------------------------------------
    labels, cinfo = clustering.cluster_asvs(X, asvs["size"].to_numpy(float), p)
    asvs["cluster"] = labels
    if cinfo.get("note"):
        note("Clustering", cinfo["note"], "warn")
    n_noise = int((labels < 0).sum())
    noise_reads = int(asvs.loc[labels < 0, "size"].sum())
    qc["unclustered"] = noise_reads

    cl_ids = [c for c in sorted(set(labels)) if c >= 0]
    csize = {c: int(asvs.loc[labels == c, "size"].sum()) for c in cl_ids}
    order = sorted(cl_ids, key=lambda c: (-csize[c], c))
    name = {c: f"OTU_{i:03d}" for i, c in enumerate(order)}
    if not order:
        note("Clustering", "All sequences were treated as noise", "warn")
        for r in ["Unclustered (noise)"]:
            reads.loc[reads["asv"].notna(), "qc_fail"] = r
        qc["passed"] = 0
        qc["failed"] = reads["qc_fail"].value_counts().to_dict()
        return finish(asvs=asvs, info=cinfo)
    sil = cinfo.get("silhouette")
    note("OTU clustering",
         f"{len(order)} clusters via {cinfo['method']} (k-mer size {p.k}"
         f"{', TF-IDF' if p.use_tfidf else ''}"
         f"{f', silhouette {sil:.2f}' if sil is not None else ''})")

    # cluster centroid vectors + representative (closest ASV to the centroid)
    cent_rows, rep_idx = [], []
    for c in order:
        m = np.flatnonzero(labels == c)
        w = asvs["size"].to_numpy(float)[m]
        cen = np.asarray(X[m].multiply(w[:, None]).sum(axis=0)).ravel()
        cen /= max(np.linalg.norm(cen), 1e-12)
        cent_rows.append(cen)
        sims = np.asarray(X[m] @ cen).ravel()
        rep_idx.append(int(m[int(np.argmax(sims))]))
    cent = np.vstack(cent_rows)
    from scipy import sparse
    Xc = sparse.csr_matrix(cent)

    # ---- 4. taxonomy -----------------------------------------------------------
    metric = p.metric_code
    # %-identity estimate (Mash, fixed 8-mers) is what gets reported and compared with the
    # novelty threshold; the chosen similarity metric only decides which reference is the best hit.
    rep_seqs = [asvs["sequence"].iloc[i] for i in rep_idx]
    S_id = jaccard_percent(count_matrix(rep_seqs, ID_K), count_matrix(ref.seqs, ID_K), ID_K)
    S_rank = cosine_percent(Xc, Xr) if metric == "cosine" else None
    hits = taxonomy.assign(S_id, ref, p.novelty_threshold, metric, S_rank)
    note("Taxonomy assigned", f"Best-hit search vs {len(ref)} local reference sequences "
                              f"(hits ranked by {'cosine' if metric == 'cosine' else 'Jaccard'}, identity via {ID_K}-mers)")

    # ---- 5. novelty --------------------------------------------------------------
    flag, oscore = novelty.outlier_scores(clustering.reduce_dense(Xc, 10)) if len(order) >= 8 \
        else (np.zeros(len(order), bool), np.zeros(len(order)))
    sim = np.array([h["similarity"] for h in hits])
    is_novel, reason, nscore = novelty.screen(sim, p.novelty_threshold, flag, oscore)

    rows = []
    cl_reads = pd.Series(asv_of_read)  # per passed read -> asv
    for i, c in enumerate(order):
        h = hits[i]
        names = h["lineage"]
        depth = h["depth"]
        label = (f"Candidate novel {names[0]}" if is_novel[i] and depth else
                 "Candidate novel (unassigned)" if is_novel[i] else names[max(depth - 1, 0)])
        rep = rep_idx[i]
        members = asvs.loc[labels == c]
        gc = np.average([gc_content(s) for s in members["sequence"]], weights=members["size"])
        rows.append({"cluster_id": i, "otu": name[c], "reads": csize[c], "n_asvs": len(members),
                     "mean_gc": round(float(gc), 2), "ref_id": h["ref_id"], "best_hit": h["best_hit"],
                     "similarity": round(h["similarity"], 2), "confidence": round(h["confidence"], 1),
                     "novelty_score": float(nscore[i]), "novel": bool(is_novel[i]),
                     "novelty_reason": str(reason[i]), "depth": depth,
                     "assigned_rank": h["assigned_rank"], **dict(zip(RANKS, names)),
                     "label": label, "rep_id": f"{name[c]}", "rep_seq": asvs["sequence"].iloc[rep]})
    otus = pd.DataFrame(rows, columns=OTU_COLS)
    n_nov = int(otus["novel"].sum())
    note("Novelty screening",
         f"{n_nov} candidate novel OTU{'s' if n_nov != 1 else ''} (threshold {p.novelty_threshold:.0f}%"
         f"{'; IF + LOF outlier check' if len(order) >= 8 else ''})", "novel" if n_nov else "info")

    # ---- map back to reads -----------------------------------------------------
    asvs["otu"] = [name.get(int(l)) for l in labels]
    read_otu = asvs["otu"].to_numpy(object)[asv_of_read]
    reads.loc[reads.index[idx], "otu"] = read_otu
    # read -> OTU centroid similarity (cosine, %): "assignment confidence"
    Xs = vectorize(count_matrix(passed["sequence"].tolist(), p.k), idf)
    cent_of = {name[c]: cent[i] for i, c in enumerate(order)}
    sims = np.full(len(idx), np.nan)
    for o, cvec in cent_of.items():
        m = np.flatnonzero(read_otu == o)
        if len(m):
            sims[m] = np.asarray(Xs[m] @ cvec).ravel() * 100
    reads.loc[reads.index[idx], "sim_to_otu"] = np.round(sims, 1)
    reads.loc[reads["otu"].isna() & reads["asv"].notna(), "qc_fail"] = "Unclustered (noise)"
    qc["passed"] = int(reads["otu"].notna().sum())
    qc["failed"] = reads["qc_fail"].value_counts().to_dict()

    # ---- embedding ----------------------------------------------------------------
    emb, elabel = clustering.embed_3d(X, p.embedding)
    return finish(otus, asvs, emb, elabel, cinfo)
