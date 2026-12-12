"""Local taxonomic assignment (pipeline stage 4).

Each cluster's representative profile is matched against the bundled (or user supplied)
local reference database; the deeper the similarity, the deeper the assigned rank.
"""
from __future__ import annotations

import io
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .config import RANKS
from .preprocessing import parse_sequences

# similarity cut-offs (%) for the deepest trusted rank
SPECIES_MIN, GENUS_MIN, FAMILY_MIN = 95.0, 90.0, 85.0
HINT_MIN = {"cosine": 12.0, "jaccard": 55.0}   # below this a best hit is just noise


@dataclass
class Reference:
    ids: list
    lineages: list      # list[list[6 names]]
    seqs: list

    def __len__(self):
        return len(self.ids)

    @property
    def n_phyla(self) -> int:
        return len({l[0] for l in self.lineages})

    @property
    def genus(self) -> list:
        return [l[4] for l in self.lineages]


def _pad(lin: list[str]) -> list[str]:
    lin = [str(x).replace("_", " ").strip() or "Unclassified" for x in lin]
    return (lin + ["Unclassified"] * len(RANKS))[: len(RANKS)]


def load_reference(fasta_text: str, taxonomy_csv: str | None = None) -> Reference:
    """Reference FASTA (header `lineage=Phylum;...;Species_name`) and/or taxonomy CSV.

    CSV columns: id, phylum, class, order, family, genus, species (case-insensitive).
    The CSV takes precedence over lineage= headers.
    """
    recs = parse_sequences(fasta_text)
    table = None
    if taxonomy_csv:
        table = pd.read_csv(io.StringIO(taxonomy_csv))
        table.columns = [c.strip().lower() for c in table.columns]
        if "id" not in table.columns or not set(c.lower() for c in RANKS) <= set(table.columns):
            raise ValueError("Taxonomy CSV needs columns: id, phylum, class, order, family, genus, species.")
        table = table.set_index(table["id"].astype(str))
    ids, lins, seqs = [], [], []
    for r in recs:
        if table is not None and r["id"] in table.index:
            row = table.loc[r["id"]]
            lin = [row[c.lower()] for c in RANKS]
        else:
            lin = r["meta"].get("lineage", "").split(";")
        ids.append(r["id"])
        lins.append(_pad(lin))
        seqs.append(r["seq"])
    if not ids:
        raise ValueError("The reference FASTA contains no sequences.")
    return Reference(ids, lins, seqs)


def depth_for(sim: float, thr: float, metric: str) -> int:
    """Number of ranks (from Phylum) we trust for a best-hit similarity (%)."""
    if sim < HINT_MIN[metric]:
        return 0
    if sim < thr:
        return 1                      # candidate novel: phylum-level hint only
    if sim >= max(SPECIES_MIN, thr):
        return 6
    if sim >= max(GENUS_MIN, thr):
        return 5
    if sim >= max(FAMILY_MIN, thr):
        return 4
    return 3


def assign(S: np.ndarray, ref: Reference, thr: float, metric: str = "jaccard",
           rank: np.ndarray | None = None) -> list[dict]:
    """S: (n_otus x n_refs) estimated %-identity matrix; `rank` (optional) is the matrix used to
    *pick* the best hit (e.g. cosine). The reported similarity is always the %-identity from S, so
    the novelty threshold has the same meaning whichever ranking metric is chosen."""
    out = []
    species = np.asarray([l[5] for l in ref.lineages])
    pick = S if rank is None else rank
    for row, prow in zip(S, pick):
        b = int(prow.argmax())
        best = float(row[b])
        other = row[species != species[b]]
        second = float(other.max()) if other.size else 0.0
        depth = depth_for(best, thr, "jaccard")
        lin = ref.lineages[b]
        names = [lin[i] if i < depth else "Unclassified" for i in range(len(RANKS))]
        if depth == 0:
            names[0] = "Unassigned"
        # margin over the runner-up, relative to the headroom left below 100 % identity
        conf = float(np.clip((best - second) / max(100.0 - second, 1.0) * 100, 0, 100))
        rank = RANKS[depth - 1] if depth else "None"
        out.append({"ref_id": ref.ids[b], "best_hit": lin[5], "similarity": best,
                    "second_best": second, "confidence": conf, "depth": depth,
                    "assigned_rank": rank, "lineage": names})
    return out
