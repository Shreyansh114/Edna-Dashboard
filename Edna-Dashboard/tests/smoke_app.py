"""Smoke test: runs app.py page-by-page against a stand-in `streamlit` + `plotly`
(handy where they are not installed) and verifies that
  * every page executes end-to-end on the demo data (all pandas / sklearn code runs for real),
  * every HTML block renders as HTML - never as a markdown code block (the stray </div> bug),
  * all <div> tags are balanced.

    python tests/smoke_app.py
"""
import runpy, sys, types
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from markdown_it import MarkdownIt

md = MarkdownIt("commonmark", {"html": True})
captured, calls = [], {}


class SS(dict):
    __getattr__ = dict.get
    def __setattr__(self, k, v): self[k] = v
    def pop(self, k, d=None): return super().pop(k, d)


def build_streamlit(page, overrides):
    st = MagicMock(name="streamlit")
    st.session_state = SS()
    def cache_data(*a, **k):
        return (lambda f: f) if not (len(a) == 1 and callable(a[0])) else a[0]
    cache_data.clear = lambda: None
    st.cache_data = cache_data
    def col():
        c = MagicMock()
        c.button.return_value = False          # real buttons return False unless clicked
        c.form_submit_button.return_value = False
        c.selectbox.side_effect = lambda label, options, index=0, **kw: list(options)[index]
        return c
    st.columns.side_effect = lambda spec, **kw: [col() for _ in range(spec if isinstance(spec, int) else len(spec))]
    st.tabs.side_effect = lambda labels: [MagicMock() for _ in labels]

    def selectbox(label, options, index=0, **kw):
        if label in overrides: return overrides[label]
        return list(options)[index]
    st.selectbox.side_effect = selectbox
    st.radio.side_effect = lambda label, options, index=0, **kw: (
        page if label == "Navigation" else overrides.get(label, list(options)[index]))
    st.slider.side_effect = lambda label, *a, **kw: a[2] if len(a) > 2 else kw.get("value")
    st.number_input.side_effect = lambda label, *a, **kw: a[2] if len(a) > 2 else kw.get("value")
    st.checkbox.side_effect = lambda label, value=False, **kw: value
    st.color_picker.side_effect = lambda label, value="#000000", **kw: value
    pick = bool(overrides.get("_select"))
    st.dataframe.side_effect = lambda *a, **k: SimpleNamespace(selection=SimpleNamespace(rows=[0] if pick else []))
    st.plotly_chart.side_effect = lambda *a, **k: SimpleNamespace(selection=SimpleNamespace(points=(
        [{"customdata": ["OTU_003", "x"], "curve_number": 0, "point_index": 1}] if pick and k.get("on_select") else [])))
    st.file_uploader.return_value = None
    st.form_submit_button.return_value = False
    st.button.return_value = False
    st.markdown.side_effect = lambda body, *a, **k: captured.append(body)
    st.stop.side_effect = SystemExit
    calls["st"] = st
    return st


def run(page, **overrides):
    captured.clear()
    sys.modules["streamlit"] = build_streamlit(page, overrides)
    plotly = types.ModuleType("plotly"); go = MagicMock(name="go")
    plotly.graph_objects = go
    sys.modules.update({"plotly": plotly, "plotly.graph_objects": go})
    for m in [m for m in sys.modules if m.split(".")[0] in ("src", "views")]:
        del sys.modules[m]
    runpy.run_path(str(ROOT / "app.py"), run_name="__main__")
    bad = 0
    for body in captured:
        if "<div" not in body and "<style" not in body:
            continue
        assert "\n" not in body.strip(), "HTML block still contains newlines"
        toks = [t.type for t in md.parse(body)]
        if "code_block" in toks or "fence" in toks:
            bad += 1
            print("CODE BLOCK in:", body[:120])
        assert body.count("<div") == body.count("</div>"), f"unbalanced div: {body[:100]}"
    n_html = sum("<div" in b for b in captured)
    label = page + (" " + str(overrides) if overrides else "")
    print(f"{label:<60} ok  ({n_html} html blocks, {bad} as code)")
    assert bad == 0
    return calls["st"]


if __name__ == "__main__":
    for p in ["📊 Overview", "🔬 Analysis", "📑 Reports", "⚙️ Settings", "❓ Help"]:
        run(p)
    # interactive branches
    run("📊 Overview", **{"Group level": "Genus", "Trend metric": "Diversity per day", "Time window": "Last 7 days"})
    run("🔬 Analysis", **{"Dimensions": "3D", "Colour by": "Phylum", "Chart type": "Treemap"})
    run("🔬 Analysis", **{"Colour by": "Novelty Status", "Time window": "All time"})
    run("⚙️ Settings", **{"Select Active Dataset": "Upload Custom FASTA/FASTQ"})
    # click-to-inspect: a row selected in every table + a clicked scatter point
    st = run("🔬 Analysis", _select=True)
    assert st.session_state["explorer_sel"] == "OTU_003", "scatter click should drive the Cluster Explorer"
    for rank in ("Phylum", "Species"):
        run("🔬 Analysis", _select=True, **{"Level to explore": rank})
    run("🔬 Analysis", _select=True, **{"Time window": "Last 7 days"})
    run("📑 Reports", _select=True)
    print("SMOKE TEST PASSED")
