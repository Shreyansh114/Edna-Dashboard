"""Quality control & dereplication (pipeline stage 1).

* parses FASTA **and** FASTQ (built-in parser, no Biopython needed)
* filters short/long artefacts, low-Phred reads, ambiguous N bases, low-complexity reads
  and putative PCR chimeras
* collapses identical reads into amplicon sequence variants (ASVs) while keeping the
  per-read site/date metadata
"""
from __future__ import annotations

from datetime import date

import numpy as np
import pandas as pd

from .config import Params
from .features import count_matrix, kmer_codes, vectorize


# --------------------------------------------------------------------------- #
# Parsing
# --------------------------------------------------------------------------- #
def _meta(parts: list[str]) -> dict:
    return dict(p.split("=", 1) for p in parts if "=" in p)


def _fasta(text: str) -> list[dict]:
    out, header, chunks = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                out.append(_rec(header, "".join(chunks), None))
            header, chunks = line[1:].strip(), []
        elif header is not None:
            chunks.append(line)
    if header is not None:
        out.append(_rec(header, "".join(chunks), None))
    return out


def _fastq(text: str) -> list[dict]:
    lines = [l.strip() for l in text.splitlines() if l.strip()]
    out = []
    for i in range(0, len(lines) - 3, 4):
        if not lines[i].startswith("@"):
            raise ValueError(f"Malformed FASTQ near line {i + 1}: record must start with '@'.")
        out.append(_rec(lines[i][1:], lines[i + 1], lines[i + 3]))
    return out


def _rec(header: str, seq: str, qual: str | None) -> dict:
    parts = header.split()
    meta = _meta(parts[1:])
    ident = parts[0] if parts else "seq"
    # optional pipe-delimited header:  read_001|Reef_East|2026-11-01
    if "|" in ident:
        bits = ident.split("|")
        ident = bits[0]
        if len(bits) > 1 and "site" not in meta:
            meta["site"] = bits[1]
        if len(bits) > 2 and "date" not in meta:
            meta["date"] = bits[2]
    mq = float(np.mean(np.frombuffer(qual.encode(), dtype=np.uint8) - 33)) if qual else np.nan
    return {"id": ident, "seq": seq.upper().replace("U", "T"), "meta": meta, "mean_q": mq}


def parse_sequences(text: str) -> list[dict]:
    """FASTA or FASTQ text -> list of {id, seq, meta, mean_q}."""
    first = next((l for l in text.splitlines() if l.strip()), "")
    if first.startswith("@"):
        return _fastq(text)
    if first.startswith(">"):
        return _fasta(text)
    return []


def reads_frame(records: list[dict]) -> pd.DataFrame:
    today = pd.Timestamp(date.today())
    df = pd.DataFrame({
        "read_id": [r["id"] for r in records],
        "site": [r["meta"].get("site", "Unassigned") for r in records],
        "date": pd.to_datetime([r["meta"].get("date") for r in records], errors="coerce"),
        "sequence": [r["seq"] for r in records],
        "mean_q": [r["mean_q"] for r in records],
    })
    df["date"] = df["date"].fillna(today).dt.normalize()
    df["length"] = df["sequence"].str.len()
    return df


def attach_metadata(reads: pd.DataFrame, csv_text: str | None) -> pd.DataFrame:
    """Merge an optional metadata CSV (read_id, site, date, depth, temperature, salinity...).

    Values in the CSV override site/date taken from the FASTA header; extra columns are kept.
    """
    if not csv_text or not csv_text.strip():
        return reads
    import io
    meta = pd.read_csv(io.StringIO(csv_text))
    meta.columns = [str(c).strip().lower() for c in meta.columns]
    if "read_id" not in meta.columns:
        raise ValueError("Metadata CSV needs a 'read_id' column (optional: site, date, depth, "
                         "temperature, salinity).")
    meta = meta.drop_duplicates("read_id").set_index("read_id")
    out = reads.copy()
    key = out["read_id"].astype(str)
    if "site" in meta.columns:
        m = key.map(meta["site"])
        out["site"] = m.where(m.notna(), out["site"]).astype(str)
    if "date" in meta.columns:
        m = pd.to_datetime(key.map(meta["date"]), errors="coerce")
        out["date"] = m.where(m.notna(), out["date"]).dt.normalize()
    for col in meta.columns:
        if col not in ("site", "date"):
            out[col] = key.map(meta[col])
    return out


# --------------------------------------------------------------------------- #
# Quality filters
# --------------------------------------------------------------------------- #
def qc_reason(seq: str, mean_q: float, p: Params) -> str | None:
    n = len(seq)
    if n < p.min_length:
        return "Too short"
    if n > p.max_length:
        return "Too long"
    if not np.isnan(mean_q) and mean_q < p.min_phred:
        return "Low Phred quality"
    if seq.count("N") / n > p.max_n_fraction:
        return "Ambiguous bases (N)"
    if len(np.unique(kmer_codes(seq, 6))) / max(n - 5, 1) < 0.5:
        return "Low complexity"
    return None


def detect_chimeras(seqs: list[str], ref_seqs: list[str], ref_genus: list[str],
                    k: int = 6, min_half_sim: float = 0.40) -> np.ndarray:
    """Putative PCR chimeras: the two halves of a read hit *different* reference genera.

    Reads that resemble no reference (novel lineages) are never flagged, because both
    halves must individually look like a known taxon.
    """
    if not seqs or not ref_seqs:
        return np.zeros(len(seqs), dtype=bool)
    R = vectorize(count_matrix(ref_seqs, k))
    half = [len(s) // 2 for s in seqs]
    L = vectorize(count_matrix([s[:h] for s, h in zip(seqs, half)], k))
    Rr = vectorize(count_matrix([s[h:] for s, h in zip(seqs, half)], k))
    sl, sr = (L @ R.T).toarray(), (Rr @ R.T).toarray()
    bl, br = sl.argmax(axis=1), sr.argmax(axis=1)
    genus = np.asarray(ref_genus)
    ok = (sl.max(axis=1) >= min_half_sim) & (sr.max(axis=1) >= min_half_sim)
    return ok & (genus[bl] != genus[br])


# --------------------------------------------------------------------------- #
# Dereplication
# --------------------------------------------------------------------------- #
def dereplicate(passed: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray]:
    """Collapse identical sequences -> (asv table, asv index for each passed read)."""
    codes, uniques = pd.factorize(passed["sequence"], sort=False)
    asvs = pd.DataFrame({"asv_id": np.arange(len(uniques)), "sequence": uniques})
    asvs["size"] = np.bincount(codes, minlength=len(uniques))
    return asvs, codes
