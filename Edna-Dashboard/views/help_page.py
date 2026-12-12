"""Help page: architecture, metric definitions (LaTeX), input formats and FAQ.

NOTE: every string containing LaTeX is a *raw* string (r"..."). In a normal Python string
"\\f" is a form-feed and "\\t" a tab, which is what turned "\\frac" / "\\text" into red error
text in the earlier version of this page.
"""
from __future__ import annotations

import streamlit as st

from src import ui

from .common import header, html

ARCH = [
    ("Quality Control &amp; Dereplication", "src/preprocessing.py",
     "Parses FASTA/FASTQ with a built-in parser, filters short/long artifacts, low-Phred reads, ambiguous "
     "<code>N</code> bases, low-complexity reads and putative PCR chimeras, then collapses identical reads into "
     "amplicon sequence variants (ASVs) while preserving per-site and per-date read counts."),
    ("K-mer Feature Engineering", "src/features.py",
     "Encodes sequences into normalized 4<sup>k</sup> k-mer frequency vectors (k ∈ [3, 7]) with optional TF-IDF "
     "weighting to accentuate taxon-diagnostic sequence motifs."),
    ("Unsupervised OTU Clustering", "src/clustering.py",
     "Groups ASVs into Operational Taxonomic Units (OTUs) via Agglomerative clustering, KMeans, DBSCAN or HDBSCAN, "
     "selecting k automatically via the cosine silhouette score and projecting embeddings with PCA + UMAP "
     "(t-SNE fallback when <code>umap-learn</code> is not installed)."),
    ("Local Taxonomic Assignment", "src/taxonomy.py",
     "Ranks reference hits for each cluster by cosine or Jaccard k-mer similarity, reports an estimated percent "
     "identity (Mash distance on 8-mers) and resolves the rank from Phylum down to Species."),
    ("Novelty &amp; Outlier Detection", "src/novelty.py",
     "Flags undocumented/novel species candidates when the best reference similarity drops below the configured "
     "threshold (default <code>85%</code>) or when Isolation Forest + Local Outlier Factor both mark a borderline "
     "cluster as structurally anomalous."),
    ("Ecological Biodiversity Assessment", "src/biodiversity.py",
     "Computes site-level alpha diversity (richness, Shannon, Gini-Simpson, Pielou, Chao1), pairwise Bray-Curtis "
     "beta diversity, and rarefaction curves."),
]

DEFINITIONS = [
    (r"**Species Richness ($S$):** total count of distinct taxonomic clusters (OTUs) observed in a sample or site."),
    (r"**Shannon Diversity Index ($H'$):** $H' = -\sum_{i=1}^{S} p_i \ln(p_i)$. Accounts for both richness and "
     r"relative-abundance evenness; higher values indicate greater diversity."),
    (r"**Gini-Simpson Index ($1-D$):** $1 - D = 1 - \sum_{i=1}^{S} p_i^2$. Probability that two randomly chosen "
     r"reads belong to different taxa (ranges from $0$ to $1$)."),
    (r"**Pielou's Evenness ($J'$):** $J' = \dfrac{H'}{\ln(S)}$. Measures how evenly reads are distributed across "
     r"observed taxa ($1.0$ = perfectly equal abundances)."),
    (r"**Chao1 Richness Estimator:** $S_{\mathrm{Chao1}} = S_{\mathrm{obs}} + \dfrac{f_1^{2}}{2 f_2}$. Estimates "
     r"true asymptotic richness from singleton ($f_1$) and doubleton ($f_2$) counts."),
    (r"**Bray-Curtis Dissimilarity ($BC_{jk}$):** "
     r"$BC_{jk} = \dfrac{\sum_i |x_{ij} - x_{ik}|}{\sum_i (x_{ij} + x_{ik})}$. Compositional dissimilarity between "
     r"two sampling sites ($0$ = identical, $1$ = no shared taxa)."),
]

FAQ = [
    ("Does this app connect to NCBI BLAST or external APIs?",
     "No. Clustering, taxonomic assignment, novelty scoring and PDF/HTML reporting all run 100% locally."),
    ("How should I choose the k-mer size?",
     r"$k = 4$ or $k = 5$ balances taxonomic specificity and speed for 150-400 bp amplicons. "
     r"Larger $k$ (6-7) increases specificity on longer reads."),
    ("Why is a cluster flagged as a novel candidate?",
     "Either its closest reference match fell below the Novelty Threshold (default 85%), or Isolation Forest and "
     "Local Outlier Factor both marked its k-mer profile as a structural outlier while it was borderline."),
    ("Are novel flags proof of a new species?",
     "No. They are computational candidates; confirm with BLAST/GenBank or Sanger sequencing."),
]


def render(res=None) -> None:
    header("Documentation & Methodology", "Pipeline workflow, mathematical definitions, and file format guide")

    items = "".join(
        f'<div class="arch"><span class="n">{i}</span><div><b>{title}</b> <code>{mod}</code> — {text}</div></div>'
        for i, (title, mod, text) in enumerate(ARCH, 1))
    html(f'<div class="card"><div class="card-title">🧭 End-to-End Offline eDNA Pipeline Architecture</div>'
         f'<div class="hint" style="margin-top:6px">This application processes raw marine and coastal environmental '
         f'DNA (eDNA) sequencing reads completely offline through six deterministic stages:</div>{items}</div>')
    st.write("")

    left, right = st.columns(2, gap="medium")
    with left:
        with st.container(key="card_defs"):
            html(ui.chart_title("📐 Biodiversity Metric Definitions"))
            for d in DEFINITIONS:
                st.markdown(d)
    with right:
        with st.container(key="card_formats"):
            html(ui.chart_title("📑 Supported Input Formats & FAQ"))
            st.markdown("**FASTA / FASTQ headers**")
            st.markdown("Standard headers work out of the box:")
            st.code(">read_001", language="text")
            st.markdown("Optional pipe-delimited or `key=value` headers populate sampling site and date automatically:")
            st.code(">read_001|Reef_East|2026-11-01\n>read_001 site=Reef_East date=2026-11-01", language="text")
            st.markdown("**Optional metadata CSV columns**")
            st.markdown("Include `read_id`, `site`, `date` (`YYYY-MM-DD`), `depth`, `temperature`, and `salinity`.")
            st.markdown("**Reference database**")
            st.markdown("FASTA headers may carry `lineage=Phylum;Class;Order;Family;Genus;Species_name`, or upload a "
                        "taxonomy CSV with columns `id, phylum, class, order, family, genus, species`.")
            st.markdown("**Frequently Asked Questions**")
            for q, a in FAQ:
                st.markdown(f"**{q}**")
                st.markdown(a)
