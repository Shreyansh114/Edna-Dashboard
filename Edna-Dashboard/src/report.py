"""Offline report builders: CSV, FASTA, HTML and PDF summaries (no network, no browser needed)."""
from __future__ import annotations

import html as _html
import io
from datetime import datetime

import pandas as pd

from . import biodiversity as bio
from .metrics import cluster_table, composition, novel_table, site_alpha_display
from .pipeline import PipelineResult


def _summary(res: PipelineResult, df: pd.DataFrame, window: str) -> list[tuple[str, str]]:
    n_nov = int(res.otus["novel"].sum()) if len(res.otus) else 0
    h = bio.shannon(df.groupby("otu").size()) if len(df) else 0.0
    p = res.params
    return [
        ("Dataset", res.dataset_name),
        ("Window", window),
        ("Reads submitted / retained", f"{res.qc['raw']:,} / {res.qc['passed']:,}"),
        ("OTU clusters", str(df["otu"].nunique() if len(df) else 0)),
        ("Shannon H'", f"{h:.2f}"),
        ("Candidate novel OTUs", str(n_nov)),
        ("Clustering", f"{res.cluster_info.get('method', p.get('cluster_method'))}, k-mer size {p['k']}"
                       f"{', TF-IDF' if p.get('use_tfidf') else ''}"),
        ("Novelty threshold", f"{p['novelty_threshold']:.0f}% similarity"),
        ("Reference database", f"{res.n_refs} taxa / {res.n_ref_phyla} phyla"),
    ]


# --------------------------------------------------------------------------- #
# CSV / FASTA
# --------------------------------------------------------------------------- #
def clusters_csv(res: PipelineResult, df: pd.DataFrame) -> str:
    return cluster_table(res, df).to_csv(index=False)


def novel_csv(res: PipelineResult, df: pd.DataFrame) -> str:
    return novel_table(res, df).to_csv(index=False)


def site_alpha_csv(res: PipelineResult, df: pd.DataFrame) -> str:
    return site_alpha_display(res, df).to_csv(index=False)


def read_assignments_csv(res: PipelineResult) -> str:
    cols = [c for c in ["read_id", "site", "date", "length", "otu", "sim_to_otu", "qc_fail"] if c in res.reads]
    out = res.reads[cols].copy()
    out["date"] = out["date"].dt.strftime("%Y-%m-%d")
    return out.to_csv(index=False)


def novel_fasta(res: PipelineResult, df: pd.DataFrame | None = None) -> str:
    nov = res.otus[res.otus["novel"]]
    if df is not None:
        nov = nov[nov["otu"].isin(df["otu"].unique())]
    out = []
    for r in nov.itertuples():
        out.append(f">{r.otu}|{r.best_hit.replace(' ', '_')} reads={r.reads} similarity={r.similarity} "
                   f"novelty_score={r.novelty_score}\n{r.rep_seq}")
    return "\n".join(out) + ("\n" if out else "")


# --------------------------------------------------------------------------- #
# HTML
# --------------------------------------------------------------------------- #
_HTML_CSS = """
body{font-family:Segoe UI,Arial,sans-serif;background:#f6f8fc;color:#0f172a;margin:0;padding:32px;}
.wrap{max-width:1050px;margin:auto;}h1{margin:0 0 4px 0;font-size:28px;}h2{margin-top:30px;font-size:18px;}
.sub{color:#64748b;font-size:13px;margin-bottom:20px;}
.kpis{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;}
.kpi{background:#fff;border:1px solid #e6eaf2;border-radius:12px;padding:14px 16px;}
.kpi b{display:block;font-size:26px;margin-top:4px;}.kpi span{font-size:11px;color:#64748b;text-transform:uppercase;letter-spacing:.05em;}
table{border-collapse:collapse;width:100%;background:#fff;border:1px solid #e6eaf2;font-size:12.5px;}
th{background:#0f172a;color:#fff;text-align:left;padding:7px 9px;}td{padding:6px 9px;border-top:1px solid #eef2f7;}
tr:nth-child(even) td{background:#f8fafc;}.bar{height:12px;border-radius:6px;background:#2563eb;}
.note{font-size:12px;color:#64748b;margin-top:26px;}.nov{color:#b91c1c;font-weight:600;}
"""


def _table(df: pd.DataFrame) -> str:
    return df.to_html(index=False, escape=True, border=0, na_rep="")


def html_report(res: PipelineResult, df: pd.DataFrame, window: str) -> str:
    esc = _html.escape
    comp = composition(res, df, "Phylum") if len(df) else pd.DataFrame(columns=["taxon", "reads", "pct"])
    bars = "".join(
        f"<tr><td>{esc(str(r.taxon))}</td><td>{int(r.reads)}</td><td>{r.pct:.1f}%</td>"
        f"<td style='width:45%'><div class='bar' style='width:{r.pct:.1f}%'></div></td></tr>"
        for r in comp.itertuples())
    kp = {k: v for k, v in _summary(res, df, window)}
    kpis = "".join(f"<div class='kpi'><span>{esc(k)}</span><b>{esc(kp[k])}</b></div>"
                   for k in ("OTU clusters", "Shannon H'", "Candidate novel OTUs", "Reads submitted / retained"))
    meta = "".join(f"<tr><td>{esc(k)}</td><td>{esc(v)}</td></tr>" for k, v in _summary(res, df, window))
    nov = novel_table(res, df)
    return f"""<!doctype html><html><head><meta charset="utf-8"><title>eDNA Biodiversity Report</title>
<style>{_HTML_CSS}</style></head><body><div class="wrap">
<h1>eDNA Biodiversity Report</h1>
<div class="sub">Generated {datetime.now():%Y-%m-%d %H:%M} - compiled locally, no external network calls</div>
<div class="kpis">{kpis}</div>
<h2>Run summary</h2><table>{meta}</table>
<h2>Phylum composition</h2><table><tr><th>Phylum</th><th>Reads</th><th>Share</th><th></th></tr>{bars}</table>
<h2>Taxonomic clusters</h2>{_table(cluster_table(res, df))}
<h2>Site alpha diversity</h2>{_table(site_alpha_display(res, df))}
<h2>Candidate novel / undocumented taxa</h2>
{_table(nov) if len(nov) else "<p>No candidate novel OTUs in this window.</p>"}
<p class="note">Candidates are computational flags. Confirm with BLAST/GenBank or Sanger sequencing before
reporting a new species.</p></div></body></html>"""


# --------------------------------------------------------------------------- #
# PDF (reportlab)
# --------------------------------------------------------------------------- #
def pdf_report(res: PipelineResult, df: pd.DataFrame, window: str) -> bytes:
    from reportlab.graphics.charts.barcharts import HorizontalBarChart
    from reportlab.graphics.shapes import Drawing
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4, landscape
    from reportlab.lib.styles import getSampleStyleSheet
    from reportlab.lib.units import cm
    from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

    buf = io.BytesIO()
    doc = SimpleDocTemplate(buf, pagesize=landscape(A4), leftMargin=1.4 * cm, rightMargin=1.4 * cm,
                            topMargin=1.3 * cm, bottomMargin=1.3 * cm, title="eDNA Biodiversity Report")
    ss = getSampleStyleSheet()
    small = ss["BodyText"].clone("small", fontSize=8, leading=10)
    story = [Paragraph("eDNA Biodiversity Report", ss["Title"]),
             Paragraph(f"Generated {datetime.now():%Y-%m-%d %H:%M} - compiled locally, no network calls", small),
             Spacer(1, 8)]

    def tbl(data, col_widths=None, font=7.5):
        t = Table(data, colWidths=col_widths, repeatRows=1)
        t.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")), ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
            ("FONTSIZE", (0, 0), (-1, -1), font), ("GRID", (0, 0), (-1, -1), 0.25, colors.HexColor("#cbd5e1")),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f1f5f9")]),
            ("VALIGN", (0, 0), (-1, -1), "MIDDLE")]))
        return t

    def frame_rows(frame):
        return [list(map(str, frame.columns))] + [[("Yes" if v is True else "No" if v is False else str(v))
                                                   for v in row] for row in frame.itertuples(index=False)]

    story += [Paragraph("Run summary", ss["Heading2"]),
              tbl([["Item", "Value"]] + [[k, v] for k, v in _summary(res, df, window)], [7 * cm, 12 * cm], 8.5),
              Spacer(1, 10)]

    comp = composition(res, df, "Phylum") if len(df) else pd.DataFrame()
    if len(comp):
        story.append(Paragraph("Phylum composition (% of reads)", ss["Heading2"]))
        top = comp.head(12).iloc[::-1]
        d = Drawing(560, 14 * len(top) + 30)
        bc = HorizontalBarChart()
        bc.x, bc.y, bc.width, bc.height = 120, 10, 400, 14 * len(top)
        bc.data = [list(top["pct"].round(1))]
        bc.categoryAxis.categoryNames = [str(t) for t in top["taxon"]]
        bc.categoryAxis.labels.fontSize = 7
        bc.valueAxis.valueMin = 0
        bc.valueAxis.labels.fontSize = 7
        bc.bars[0].fillColor = colors.HexColor("#2563eb")
        d.add(bc)
        story += [d, Spacer(1, 6)]

    story += [Paragraph("Taxonomic clusters", ss["Heading2"]), tbl(frame_rows(cluster_table(res, df)), font=7)]
    story += [Spacer(1, 10), Paragraph("Site alpha diversity", ss["Heading2"]),
              tbl(frame_rows(site_alpha_display(res, df)), font=8)]
    nov = novel_table(res, df)
    story += [Spacer(1, 10), Paragraph("Candidate novel / undocumented taxa", ss["Heading2"])]
    story.append(tbl(frame_rows(nov), font=7.5) if len(nov) else Paragraph("None in this window.", small))
    story += [Spacer(1, 10), Paragraph("Candidates are computational flags - confirm with BLAST/GenBank or Sanger "
                                        "sequencing before reporting a new species.", small)]
    doc.build(story)
    return buf.getvalue()
