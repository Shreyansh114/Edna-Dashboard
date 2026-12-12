<div align="center">

# 🧬 eDNA Biodiversity Dashboard

### Offline Taxonomic Intelligence: Identifying Taxonomy and Assessing Biodiversity from eDNA Datasets

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Streamlit](https://img.shields.io/badge/Streamlit-1.50%2B-FF4B4B?logo=streamlit&logoColor=white)
![scikit-learn](https://img.shields.io/badge/scikit--learn-ML-F7931E?logo=scikitlearn&logoColor=white)
![Plotly](https://img.shields.io/badge/Plotly-Charts-3F4F75?logo=plotly&logoColor=white)
![License](https://img.shields.io/badge/License-MIT-green)
![Mode](https://img.shields.io/badge/Mode-100%25%20Offline-blue)

**Offline · Unsupervised · Explainable**

</div>

---

## 📌 Overview

Environmental DNA (eDNA) samples from marine and coastal waters contain mixed genetic material from many organisms. Sequencing returns thousands of short, **unlabeled reads**, and there is no easy automated way to group them into taxonomic clusters or to flag potentially **novel, undocumented species**.

This project is a complete, **fully offline** pipeline and interactive dashboard that:

1. **Cleans** raw FASTA/FASTQ reads (quality control, chimera screening, dereplication).
2. **Groups** reads into species-like clusters (OTUs) without any labels.
3. **Identifies** each cluster against a local reference database, with %-identity and a confidence score.
4. **Flags** clusters that match nothing well enough as *candidate novel species*.
5. **Measures** biodiversity per site and exports reports.

No internet connection, API key or external service is needed at run time.

> ⚠️ **Demo data is synthetic.** The bundled dataset is computer-generated so that the correct answer is known. It shows that the method works; it is not a real ecological finding. Novel flags are *candidates* that need confirmation (BLAST/GenBank, alignment or phylogenetics).

---

## 🖼️ Screenshots

| Overview | Analysis: read map |
|:---:|:---:|
| ![Overview](docs/screenshots/01-overview.png) | ![Read map](docs/screenshots/02-analysis-read-map.png) |

| Taxonomic family tree | Click-to-inspect panel |
|:---:|:---:|
| ![Sunburst](docs/screenshots/03-taxonomy-sunburst.png) | ![Panel](docs/screenshots/04-click-to-inspect.png) |

| Reports | Settings |
|:---:|:---:|
| ![Reports](docs/screenshots/05-reports.png) | ![Settings](docs/screenshots/06-settings.png) |

---

## ✨ Features

- **Quality control:** length, N-fraction, low-complexity, Phred (FASTQ) filters and a chimera screen.
- **Alignment-free features:** k-mer count vectors (k = 3–7, default 6 → 4,096 dimensions) with TF-IDF weighting and L2 normalisation.
- **Unsupervised clustering:** Agglomerative (average linkage, cosine), KMeans, DBSCAN and HDBSCAN, with the cluster count chosen automatically by silhouette score.
- **Local taxonomy assignment:** best-hit matching with Mash-style identity from 8-mers; Species ≥ 95 %, Genus ≥ 90 %, Family ≥ 85 %.
- **Novelty detection:** identity below the threshold (default 85 %) or an IsolationForest + Local Outlier Factor outlier signal, combined into a novelty score.
- **Biodiversity metrics:** richness, Shannon, Gini-Simpson, Pielou evenness, Chao1, Bray-Curtis and rarefaction curves.
- **Interactive dashboard:** five pages, 2D/3D read map, sunburst/treemap, time-window filter and click-to-inspect detail panels.
- **Exports:** CSV tables, novel-candidate FASTA, self-contained HTML report and PDF report.
- **Bring your own data:** upload FASTA/FASTQ (up to 20,000 reads), an optional metadata CSV, and a custom reference FASTA with an optional taxonomy CSV.

---

## 🏗️ Architecture

```mermaid
flowchart LR
    A[FASTA / FASTQ reads] --> B[Quality control<br/>+ chimera screen]
    B --> C[Dereplication<br/>ASVs]
    C --> D[k-mer vectors<br/>TF-IDF + L2]
    D --> E[Clustering<br/>OTUs]
    E --> F[Taxonomy<br/>best-hit vs local DB]
    F --> G[Novelty detection]
    E --> H[Biodiversity metrics]
    G --> I[Streamlit dashboard]
    H --> I
    I --> J[CSV · FASTA · HTML · PDF]
```

The **backend** (`src/`) is plain Python with no Streamlit dependency, so the same pipeline can be used from scripts or notebooks. The **frontend** (`app.py`, `views/`) is a multi-page Streamlit app. Pipeline results are cached, so switching pages is instant.

---

## 📁 Project Structure

```text
Edna-Dashboard/
├── app.py                  # Entry point: sidebar, routing, cached pipeline
├── requirements.txt
├── run.sh / run.bat        # One-step launchers
├── .streamlit/config.toml  # Theme and settings
├── data/
│   ├── demo_reads.fasta    # 750 synthetic reads
│   └── reference_db.fasta  # 40-taxon local reference database
├── src/                    # Backend
│   ├── config.py           # Params dataclass and constants
│   ├── preprocessing.py    # Parsing, QC, chimera screen, dereplication
│   ├── features.py         # k-mer vectors, TF-IDF, similarity
│   ├── clustering.py       # Clustering, auto-k, SVD + UMAP / t-SNE
│   ├── taxonomy.py         # Reference loading and best-hit assignment
│   ├── novelty.py          # IsolationForest, LOF, novelty score
│   ├── biodiversity.py     # Alpha / beta diversity, rarefaction
│   ├── pipeline.py         # Orchestrates all stages
│   ├── metrics.py  details.py  charts.py  report.py  ui.py
│   └── synthetic.py        # Demo-data generator
├── views/                  # Frontend pages
│   ├── overview.py  analytics.py  reports.py
│   └── settings.py  help_page.py  panels.py  common.py
├── tests/
│   ├── test_pipeline.py    # Unit and integration tests
│   └── smoke_app.py        # Whole-app smoke test
└── docs/
    ├── eDNA_Project_Documentation.pdf
    └── screenshots/
```

---

## 🚀 Getting Started

### Prerequisites
- Python 3.10 or newer
- `pip`

### Installation

```bash
git clone https://github.com/<your-username>/Edna-Dashboard.git
cd Edna-Dashboard

python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate

pip install -r requirements.txt
```

### Run the dashboard

```bash
streamlit run app.py
```

Open <http://localhost:8501>. On Windows you can also double-click `run.bat`; on Linux/macOS run `./run.sh`.

*Optional:* `pip install umap-learn` enables UMAP for the read map. Without it, t-SNE is used automatically.

---

## 🖥️ Using the Dashboard

| Page | What you can do |
|---|---|
| **📊 Overview** | KPI cards (reads, species groups, diversity score, possible new species), trend chart, taxonomic composition, key findings, time-window filter |
| **🔬 Analysis** | Change settings and re-run; 2D/3D read map; look inside a group; family tree (sunburst/treemap); site diversity; site comparison (Bray-Curtis); rarefaction; possible new species |
| **📑 Reports** | Download the groups table (CSV), summary report (PDF / web page) and possible new species (FASTA); data quality check |
| **⚙️ Settings** | Demo data or upload your own FASTA/FASTQ, custom reference database, QC and novelty thresholds, accent colour, cache reset |
| **❓ Help** | Pipeline overview, metric definitions, input formats, FAQ |

**Click-to-inspect:** select a row in any table, or click a point on the 2D read map, to open a detail panel with reads, share, sites, sub-taxa, nearest reference and sequence.

---

## 🧪 Methods in Brief

| Stage | Method |
|---|---|
| Features | k-mer counts → L1 → TF-IDF (`ln((1+n)/(1+df))+1`) → L2 |
| Clustering | Agglomerative (average linkage, cosine); k chosen by silhouette score |
| Map | TruncatedSVD → UMAP (t-SNE fallback), for visualisation only |
| Identity | Mash-style: `100·(1 + ln(2J/(1+J))/k)` with k = 8 and Jaccard J on 8-mer sets |
| Confidence | `(best − second) / max(100 − second, 1) × 100` |
| Novelty score | `0.7·(100 − similarity) + 0.3·outlier·100` |
| Diversity | Richness, Shannon, Gini-Simpson, Pielou, Chao1, Bray-Curtis, rarefaction |

Full details are in [`docs/eDNA_Project_Documentation.pdf`](docs/eDNA_Project_Documentation.pdf).

---

## 📊 Demo Dataset

| Item | Value |
|---|---|
| Reads | 750 synthetic reads, 5 coastal sites, 21 Oct – 17 Nov 2026 |
| Rejected by QC | 452 (252 too short, 120 N-rich, 60 low complexity, 20 chimeras) |
| Passed QC | 298 reads → 18 OTU clusters (15 known + 3 planted novel lineages) |
| Reference database | 40 taxa across 13 phyla |
| Reference run | Agglomerative, automatic k = 18, silhouette ≈ 0.76; all 3 novel lineages recovered |

### Input formats
- **Reads:** FASTA (`.fasta`, `.fa`, `.fna`) or FASTQ (`.fastq`, `.fq`).
- **Reference:** FASTA with headers like `>ID lineage=Phylum;Class;Order;Family;Genus;Species`, or any FASTA plus a taxonomy CSV.
- **Metadata (optional):** CSV with read ID, site and date.

---

## ✅ Testing

```bash
pip install pytest
python -m pytest -q tests          # unit and integration tests
python tests/smoke_app.py          # renders every page against a Streamlit/Plotly stand-in
```

The smoke test also checks that no HTML is rendered as a code block.

---

## 🛠️ Tech Stack

| Area | Tools |
|---|---|
| Language | Python |
| Frontend | Streamlit, Plotly, custom CSS |
| Data | pandas, NumPy, SciPy |
| Machine learning | scikit-learn (clustering, SVD, t-SNE, IsolationForest, LOF), UMAP (optional) |
| Reporting | ReportLab (PDF), self-contained HTML |
| Formats | FASTA, FASTQ, CSV |

---

## ⚠️ Limitations

- Taxonomy is only as good as the supplied reference database; the bundled 40-taxon database is a demo.
- k-mer similarity is an alignment-free approximation. Confirm candidates with alignment and phylogenetics.
- Novel candidates are statistical leads, not formal species descriptions.
- Streamlit cannot report clicks on sunburst, treemap or 3D plots, so a table or selector sits beside them.
- Agglomerative clustering is capped at 4,000 unique ASVs; use KMeans, DBSCAN or HDBSCAN for larger inputs.

## 🔭 Future Work

BLAST/vsearch integration · DADA2-style denoising · multi-marker support · abundance-weighted beta diversity · persistent projects.

---

## 👥 Team

| Member | Focus | Main files |
|---|---|---|
| **Person 1** | Data and preprocessing | `src/synthetic.py`, `src/preprocessing.py`, `src/features.py`, `src/config.py` |
| **Person 2** | Analysis and machine learning | `src/clustering.py`, `src/taxonomy.py`, `src/novelty.py`, `src/biodiversity.py`, `src/pipeline.py` |
| **Person 3** | Dashboard, reports and testing | `app.py`, `views/`, `src/ui.py`, `src/charts.py`, `src/report.py`, `tests/` |

*(Replace with your names and GitHub profiles.)*

---

## 🤝 Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md).

## 📄 License

Released under the [MIT License](LICENSE).
