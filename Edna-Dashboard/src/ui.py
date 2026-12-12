"""HTML / CSS building blocks for the dashboard.

IMPORTANT (the "stray </div>" bug):
Streamlit's markdown parser treats any line indented by 4+ spaces (or any HTML
block that contains a blank line) as a *code block*.  Indented, multi-line HTML
therefore showed up as raw `</div>` text inside black boxes.  Every card here is
built as HTML and passed through `flatten()` so it is always a single compact
HTML block, which the markdown parser renders as real HTML.
"""
from __future__ import annotations

import base64
import html as _html
import re

from .pipeline import PipelineResult

# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def flatten(markup: str) -> str:
    """Collapse newlines + indentation so markdown never sees a code block."""
    return re.sub(r"\s*\n\s*", " ", markup.strip())


def esc(text) -> str:
    return _html.escape(str(text), quote=True)


def render(st, markup: str) -> None:
    st.markdown(flatten(markup), unsafe_allow_html=True)


# --------------------------------------------------------------------------- #
# CSS
# --------------------------------------------------------------------------- #
_CSS = """
<style>
.stApp{background:#f6f8fc;}
/* light, translucent app bar (the old black bar covered the page title) */
[data-testid="stHeader"]{background:rgba(246,248,252,.94);border-bottom:1px solid #e6eaf2;}
[data-testid="stHeader"] *{color:#334155;}
.block-container{padding-top:4.6rem;padding-bottom:3rem;max-width:1400px;}

/* ---- sidebar ---- */
[data-testid="stSidebar"]{background:#0a1530;border-right:1px solid #16264a;}
[data-testid="stSidebar"] *{color:#cbd5e1;}
[data-testid="stSidebar"] [data-testid="stRadio"] label p{font-size:13px;}
.brand{display:flex;gap:10px;align-items:center;margin:6px 0 14px 0;}
.brand-logo{width:34px;height:34px;border-radius:9px;display:flex;align-items:center;justify-content:center;
  background:linear-gradient(135deg,#2563eb,#06b6d4);font-size:18px;}
.brand-name{font-size:13px;font-weight:700;color:#fff!important;line-height:1.15;}
.brand-sub{font-size:10px;color:#38bdf8!important;}
.side-rule{border:0;border-top:1px solid #1e2f57;margin:14px 0;}
.sess{font-size:11px;line-height:1.7;color:#cbd5e1;}
.sess b{color:#fff!important;font-weight:600;}
.sess .ttl{font-weight:700;color:#e2e8f0!important;margin-bottom:2px;}
.sess .ok{color:#34d399!important;}

/* ---- headings ---- */
.page-title{font-size:32px;font-weight:800;color:#0f172a;margin:0;line-height:1.15;letter-spacing:-.5px;}
.page-sub{font-size:13px;color:#64748b;margin:4px 0 14px 0;}
.card-title{font-size:13px;font-weight:700;color:#0f172a;display:flex;gap:6px;align-items:center;}

/* ---- cards ---- */
.card{background:#fff;border:1px solid #e6eaf2;border-radius:14px;padding:16px 18px;
  box-shadow:0 1px 2px rgba(15,23,42,.04);}
div[class*="st-key-card_"]{background:#fff;border:1px solid #e6eaf2;border-radius:14px;padding:14px 18px 6px 18px;
  box-shadow:0 1px 2px rgba(15,23,42,.04);}

/* ---- KPI ---- */
.kpi{min-height:136px;}
.kpi-top{display:flex;justify-content:space-between;align-items:center;}
.kpi-label{font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:#64748b;font-weight:600;}
.kpi-icon{width:30px;height:30px;border-radius:8px;display:flex;align-items:center;justify-content:center;font-size:15px;}
.kpi-mid{display:flex;justify-content:space-between;align-items:baseline;margin-top:10px;}
.kpi-value{font-size:30px;font-weight:800;color:#0f172a;line-height:1;}
.kpi-sub{font-size:12px;color:#64748b;}
.kpi-bot{display:flex;justify-content:space-between;align-items:center;margin-top:14px;gap:10px;}
.pill{display:inline-flex;align-items:baseline;gap:5px;padding:4px 10px;border-radius:999px;font-size:11px;font-weight:600;white-space:nowrap;}
.pill i{font-style:normal;font-weight:500;opacity:.8;}
.pill.up{background:#dcfce7;color:#15803d;}
.pill.down{background:#fee2e2;color:#b91c1c;}
.pill.flat{background:#e2e8f0;color:#475569;}
.spark{height:34px;width:100%;max-width:150px;}

/* ---- insights ---- */
.muted{font-size:12px;color:#64748b;line-height:1.45;}
.insight{border-left:3px solid #2563eb;background:#f8fafc;padding:8px 11px;margin:9px 0;font-size:12.5px;
  color:#334155;border-radius:0 8px 8px 0;line-height:1.45;}
.insight b{color:#1d4ed8;font-weight:600;}
.insight b.lab{color:#0f172a;font-weight:700;}

/* ---- similarity ---- */
.sim-stats{display:flex;justify-content:space-between;font-size:11px;font-weight:600;color:#334155;margin-top:16px;}
.sim-stats .mean{color:#2563eb;}
.sim-track{position:relative;height:8px;border-radius:99px;background:#e2e8f0;margin:10px 0 6px 0;}
.sim-fill{position:absolute;top:0;height:8px;border-radius:99px;background:#2563eb;}
.sim-handle{position:absolute;top:-4px;width:16px;height:16px;border-radius:50%;background:#fff;
  border:2px solid #2563eb;transform:translateX(-50%);box-shadow:0 1px 3px rgba(0,0,0,.25);}
.sim-axis{display:flex;justify-content:space-between;font-size:10px;color:#94a3b8;margin-top:10px;}
.sim-conf{display:flex;justify-content:space-between;align-items:center;margin-top:18px;padding:11px 12px;
  background:#f8fafc;border-radius:8px;font-size:12px;color:#475569;}
.sim-conf b{font-size:14px;color:#0f172a;}

/* ---- activity ---- */
.act{display:flex;gap:10px;align-items:flex-start;padding:9px 0;border-bottom:1px solid #eef2f7;}
.act:last-child{border-bottom:0;}
.dot{width:9px;height:9px;border-radius:50%;margin-top:5px;flex:none;}
.act-body{flex:1;min-width:0;}
.act-title{font-size:12.5px;font-weight:700;color:#0f172a;}
.act-desc{font-size:11.5px;color:#64748b;line-height:1.4;}
.act-time{font-size:10.5px;color:#94a3b8;white-space:nowrap;}
.eq{min-height:340px;}

/* ---- dark dropdowns (as in the mock-up) ---- */
div[data-baseweb="select"]>div{background:#0f172a!important;border-color:#0f172a!important;border-radius:8px!important;min-height:34px;}
div[data-baseweb="select"] *{color:#fff!important;font-size:12.5px;}
div[data-baseweb="select"] svg{fill:#fff!important;}

/* ---- misc ---- */
.pill-tag{display:inline-block;padding:2px 9px;border-radius:99px;font-size:11px;font-weight:600;}
.pill-tag.novel{background:#fef3c7;color:#b45309;}

/* ---- buttons / tabs / expanders (new pages) ---- */
[data-testid^="stBaseButton-secondary"]{background:#0f172a!important;border:0!important;border-radius:8px!important;}
[data-testid^="stBaseButton-secondary"] *{color:#fff!important;font-size:13px;}
[data-testid^="stBaseButton-primary"]{background:#2563eb!important;border:0!important;border-radius:8px!important;}
[data-testid^="stBaseButton-primary"] *{color:#fff!important;font-size:13px;}
button[data-baseweb="tab"]{font-size:13px;}
[data-testid="stExpander"]{background:#fff;border:1px solid #e6eaf2!important;border-radius:10px;}
.chip{display:inline-block;padding:3px 10px;border-radius:99px;font-size:12px;font-weight:600;}
.chip.ok{background:#dcfce7;color:#15803d;}
.chip.warn{background:#fef3c7;color:#b45309;}
.kv{display:flex;gap:8px;font-size:13px;margin:7px 0;align-items:center;}
.kv .k{color:#64748b;min-width:92px;}
.kv .v{color:#0f172a;font-weight:600;}
.sec-title{font-size:15px;font-weight:700;color:#0f172a;margin:6px 0 2px 0;}
.hint{font-size:12px;color:#64748b;margin-bottom:8px;}
.arch{display:flex;gap:12px;padding:9px 0;border-bottom:1px solid #eef2f7;font-size:13px;color:#334155;line-height:1.5;}
.arch:last-child{border-bottom:0;}
.arch .n{flex:none;width:24px;height:24px;border-radius:50%;background:#dbeafe;color:#1d4ed8;font-weight:700;
  display:flex;align-items:center;justify-content:center;font-size:12px;}
.arch code,.hint code,.def code{background:#0f172a;color:#e2e8f0;padding:1px 6px;border-radius:5px;font-size:11.5px;}
.def{font-size:13px;color:#334155;line-height:1.6;margin:8px 0;}

/* ---- full-width buttons ---- */
[data-testid="stButton"] button,[data-testid="stDownloadButton"] button{width:100%;}

/* ---- cluster explorer / analytics ---- */
.cm{display:grid;grid-template-columns:repeat(3,1fr);gap:10px;margin:10px 0 4px 0;}
.cm div{background:#f8fafc;border-radius:10px;padding:9px 12px;}
.cm span{display:block;font-size:10.5px;color:#64748b;text-transform:uppercase;letter-spacing:.05em;font-weight:600;}
.cm b{display:block;font-size:24px;color:#0f172a;margin-top:2px;}
.badge{display:inline-block;padding:2px 10px;border-radius:7px;background:#0f172a;color:#fff!important;font-size:12px;font-weight:600;}
.badge.nov{background:#dc2626;}
.novel-card{border-left:4px solid #dc2626;}
.novel-card .n-title{font-size:14px;font-weight:700;color:#0f172a;}
.stDataFrame{border-radius:10px;overflow:hidden;}
[data-testid="stFileUploaderDropzone"]{background:#0f172a;border-radius:10px;}
[data-testid="stFileUploaderDropzone"] *{color:#e2e8f0!important;}
[data-testid="stFileUploaderDropzone"] button{background:#1e293b!important;}
[data-testid="stNumberInput"] input{background:#0f172a;color:#fff;border-radius:8px;}
[data-testid="stNumberInput"] button{background:#0f172a;color:#fff;}
[data-testid="stWidgetLabel"] p{color:#334155;font-size:12.5px;}
</style>
"""


def build_css(accent: str = "#2563eb") -> str:
    """Stylesheet with the user-selected accent colour."""
    return flatten(_CSS.replace("#2563eb", accent))


# --------------------------------------------------------------------------- #
# Components (each returns ONE html string; render() flattens it)
# --------------------------------------------------------------------------- #
def sparkline(values, color: str) -> str:
    vals = [float(v) for v in values if v == v]
    w, h, pad = 120, 34, 3
    if len(vals) < 2:
        vals = (vals or [0.0]) * 2
    lo, hi = min(vals), max(vals)
    span = (hi - lo) or 1.0
    pts = [(pad + i * (w - 2 * pad) / (len(vals) - 1),
            h - pad - ((v - lo) / span) * (h - 2 * pad) if hi != lo else h / 2)
           for i, v in enumerate(vals)]
    line = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    area = f"{pad},{h} {line} {w - pad},{h}"
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">'
           f'<polygon points="{area}" fill="{color}" fill-opacity="0.12"/>'
           f'<polyline points="{line}" fill="none" stroke="{color}" stroke-width="2" '
           f'stroke-linejoin="round" stroke-linecap="round"/></svg>')
    b64 = base64.b64encode(svg.encode()).decode()
    return f'<img class="spark" src="data:image/svg+xml;base64,{b64}" alt="trend"/>'


def kpi_card(label, icon, tint, value, sub, delta, spark_vals, color) -> str:
    cls = "up" if delta > 0.05 else "down" if delta < -0.05 else "flat"
    return f"""
    <div class="card kpi">
      <div class="kpi-top">
        <span class="kpi-label">{esc(label)}</span>
        <span class="kpi-icon" style="background:{tint}">{icon}</span>
      </div>
      <div class="kpi-mid">
        <span class="kpi-value">{esc(value)}</span>
        <span class="kpi-sub">{esc(sub)}</span>
      </div>
      <div class="kpi-bot">
        <span class="pill {cls}" title="Reads / Shannon: 2nd half vs 1st half of the window. OTUs / novel: growth since mid-window."><b>{delta:+.1f}%</b><i>vs prev</i></span>
        {sparkline(spark_vals, color)}
      </div>
    </div>"""


def page_header(title: str, subtitle: str) -> str:
    return f'<div class="page-title">{esc(title)}</div><div class="page-sub">{esc(subtitle)}</div>'


def chart_title(text: str) -> str:
    return f'<div class="card-title" style="margin-top:8px">{esc(text)}</div>'


def insights_card(items) -> str:
    # bodies are built by metrics.insights() with escaped values and <b> tags only
    rows = "".join(f'<div class="insight"><b class="lab">{esc(lab)}:</b> {body}</div>' for lab, body in items)
    return f'<div class="card eq"><div class="card-title">💡 Key findings</div>{rows}</div>'


def similarity_card(sim: dict) -> str:
    lo, mean, hi = sim["min"], sim["mean"], sim["max"]
    return f"""
    <div class="card eq">
      <div class="card-title">🎯 How well reads match known species</div>
      <div class="muted" style="margin-top:8px">How closely each species group matches the local reference database.</div>
      <div class="sim-stats"><span>Min: {lo:.1f}%</span><span class="mean">Mean: {mean:.1f}%</span><span>Max: {hi:.1f}%</span></div>
      <div class="sim-track">
        <div class="sim-fill" style="left:{lo:.1f}%;width:{max(hi - lo, 0.5):.1f}%"></div>
        <div class="sim-handle" style="left:{mean:.1f}%"></div>
      </div>
      <div class="sim-axis"><span>0% (new?)</span><span>50%</span><span>100% (exact)</span></div>
      <div class="sim-conf"><span>Average confidence</span><b>{sim['confidence']:.1f}%</b></div>
    </div>"""


_KIND_COLOR = {"info": "#2563eb", "warn": "#f59e0b", "novel": "#8b5cf6", "ok": "#10b981"}


def activity_card(res: PipelineResult, limit: int = 5) -> str:
    items = []
    for ev in reversed(res.log[-limit:]):
        color = _KIND_COLOR.get(ev.get("kind", "info"), "#2563eb")
        items.append(
            f'<div class="act"><span class="dot" style="background:{color}"></span>'
            f'<div class="act-body"><div class="act-title">{esc(ev["title"])}</div>'
            f'<div class="act-desc">{esc(ev["desc"])}</div></div>'
            f'<span class="act-time">{esc(ev["time"])}</span></div>')
    return f'<div class="card eq"><div class="card-title">🕒 Latest sampling</div><div style="margin-top:6px">{"".join(items)}</div></div>'


def sidebar_brand() -> str:
    return """
    <div class="brand">
      <div class="brand-logo">🧬</div>
      <div><div class="brand-name">eDNA Biodiversity<br>Dashboard</div>
      <div class="brand-sub">Offline Taxonomic Intelligence</div></div>
    </div>"""


def session_box(res: PipelineResult) -> str:
    return f"""
    <hr class="side-rule"/>
    <div class="sess">
      <div class="ttl">Active Session</div>
      <div>Dataset: <b>{esc(res.dataset_name)}</b></div>
      <div>Reads in file: <b>{res.qc['raw']:,}</b></div>
      <div>Passed QC: <b>{res.qc['passed']:,}</b></div>
      <div>OTU Clusters: <b>{len(res.otus)}</b></div>
      <div>Mode: <b class="ok">100% Local / Offline</b></div>
    </div>"""


def chip(text: str, kind: str = "ok") -> str:
    return f'<span class="chip {kind}">{esc(text)}</span>'


def kv(key: str, value_html: str) -> str:
    """value_html must already be escaped / built from chip()."""
    return f'<div class="kv"><span class="k">{esc(key)}</span><span class="v">{value_html}</span></div>'


def section(title: str, hint: str = "") -> str:
    h = f'<div class="hint">{hint}</div>' if hint else ""
    return f'<div class="sec-title">{esc(title)}</div>{h}'
