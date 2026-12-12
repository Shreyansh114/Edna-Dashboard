# Changelog

## 1.0.0 - 2026-12
- Offline eDNA pipeline: QC, chimera screen, dereplication, k-mer + TF-IDF features.
- Clustering (Agglomerative, KMeans, DBSCAN, HDBSCAN) with automatic cluster count by silhouette score.
- Local best-hit taxonomy (Mash-style 8-mer identity) and novelty detection (identity + IsolationForest + LOF).
- Biodiversity metrics: richness, Shannon, Gini-Simpson, Pielou, Chao1, Bray-Curtis, rarefaction.
- Five-page Streamlit dashboard with click-to-inspect panels.
- CSV, FASTA, HTML and PDF exports; unit and smoke tests; project documentation PDF.
