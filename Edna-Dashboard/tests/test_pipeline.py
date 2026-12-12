"""Run:  python tests/test_pipeline.py   (or pytest)"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from src import biodiversity as bio, report
from src.metrics import cluster_table, kpis, novel_table, window_reads
from src.pipeline import run_pipeline

READS = (ROOT / "data/demo_reads.fasta").read_text()
REF = (ROOT / "data/reference_db.fasta").read_text()


def _run(**params):
    return run_pipeline(READS, REF, params, "demo_reads.fasta")


def test_demo_numbers():
    res = _run()
    assert res.qc["raw"] == 750 and res.qc["passed"] == 298
    assert res.qc["failed"].get("Putative chimera", 0) > 0
    assert len(res.otus) == 18 and int(res.otus["novel"].sum()) == 3
    assert res.n_refs == 40


def test_novel_are_the_diverged_lineages():
    otus = _run().otus
    assert set(otus[otus.novel]["Phylum"]) == {"Echinodermata", "Porifera", "Chlorophyta"}
    assert (otus[~otus.novel]["similarity"] >= 85).all()   # no known species flagged


def test_methods_and_metrics_run():
    for m in ("KMeans", "HDBSCAN"):
        assert len(_run(cluster_method=m).otus) >= 5
    assert len(_run(similarity_metric="Jaccard K-mer Similarity (Mash-adjusted)").otus) > 5


def test_qc_filters_everything_gracefully():
    res = _run(min_length=5000, max_length=9000)
    assert res.passed.empty and res.otus.empty


def test_exports_and_tables():
    res = _run(); df = window_reads(res, "Last 30 days")
    assert list(cluster_table(res, df).columns)[:3] == ["cluster_id", "read_count", "mean_gc"]
    assert len(novel_table(res, df)) == 3
    assert report.novel_fasta(res, df).count(">") == 3
    assert report.pdf_report(res, df, "Last 30 days")[:4] == b"%PDF"
    assert "<table" in report.html_report(res, df, "Last 30 days")
    k = kpis(res, window_reads(res, "Last 7 days")); assert 0 < k["reads"] < 298


def test_biodiversity_formulas():
    assert abs(bio.shannon([1, 1, 1, 1]) - 1.3863) < 1e-3
    assert abs(bio.pielou([5, 5]) - 1.0) < 1e-9 and abs(bio.gini_simpson([5, 5]) - 0.5) < 1e-9
    assert bio.chao1([1, 1, 2, 5]) == 6.0          # 4 + f1^2/(2 f2) = 4 + 4/2


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn(); print("ok  ", name)
