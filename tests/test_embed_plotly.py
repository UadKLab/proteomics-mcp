"""HTML outputs load plotly.js from the CDN by default, or embed it with embed_plotly for offline and archival use;
titles are given in the form both plotly.js 2 (CDN) and 3 (embedded) read."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from proteomics_mcp.cli import main as cli_main
from proteomics_mcp.core.plotly_js import PLOTLY_CDN_URL, plotly_script
from proteomics_mcp.tools import workflows

ROOT = Path(__file__).resolve().parents[1]
PAYLOAD = json.loads((ROOT / "examples" / "22_hela_instanovo_top5" / "rank_2_scan_11648_EFHLNESGDPSSK_payload.json").read_text())
EMBEDDED = re.compile(r"<!-- plotly\.js \d+\.\d+\.\d+, embedded \(embed_plotly\) -->\n<script>")
STRING_TITLE = re.compile(r"\btitle:\s*['\"]")  # plotly.js 3 ignores a title given as a string


def _spectrum_views(tmp_path: Path, embed: bool) -> dict[str, str]:
    out = {}
    for name, call in {
        "comparison": lambda p: workflows.render_spectrum_comparison_tool(PAYLOAD, p, embed_plotly=embed),
        "observed": lambda p: workflows.render_observed_spectrum_tool(PAYLOAD, p, embed_plotly=embed),
        "annotated": lambda p: workflows.render_annotated_observed_spectrum_tool(PAYLOAD, p, embed_plotly=embed),
    }.items():
        path = tmp_path / f"{name}_{embed}.html"
        call(str(path))
        out[name] = path.read_text(encoding="utf-8")
    return out


def test_the_cdn_is_the_default(tmp_path):
    for name, html in _spectrum_views(tmp_path, embed=False).items():
        assert f'<script src="{PLOTLY_CDN_URL}"></script>' in html, name
        assert not EMBEDDED.search(html), name
        assert len(html) < 1_000_000, name


def test_embed_plotly_writes_the_library_into_the_page(tmp_path):
    for name, html in _spectrum_views(tmp_path, embed=True).items():
        assert EMBEDDED.search(html), name
        assert PLOTLY_CDN_URL not in html and '<script src=' not in html, name  # opens without a network request
        assert len(html) > 3_000_000, name
        assert html.count("</script>") == html.count("<script"), name  # the bundle does not end its element early


def test_titles_are_objects_so_plotly_3_draws_them(tmp_path):
    for name, html in _spectrum_views(tmp_path, embed=False).items():
        script = html.split(f'<script src="{PLOTLY_CDN_URL}"></script>', 1)[1]
        assert not STRING_TITLE.search(script), (name, STRING_TITLE.search(script).group(0))
        assert "title: {text:" in script, name


def test_reports_and_batch_take_the_option(tmp_path):
    summary = {"overview": {"total_psm_count": 1}}
    workflows.render_dashboard_html_tool(summary, str(tmp_path / "dashboard.html"), embed_plotly=True)
    assert EMBEDDED.search((tmp_path / "dashboard.html").read_text(encoding="utf-8"))
    workflows.render_prediction_accuracy_html_tool({}, str(tmp_path / "accuracy.html"), embed_plotly=True)
    assert EMBEDDED.search((tmp_path / "accuracy.html").read_text(encoding="utf-8"))
    result = workflows.render_spectra_batch_tool(items=[{"payload": PAYLOAD, "name": "fig2"}], output_dir=str(tmp_path / "batch"),
                                                 views=["comparison", "annotated"], embed_plotly=True)
    paths = sorted((tmp_path / "batch").rglob("*.html"))
    assert len(paths) == 2, result
    assert all(EMBEDDED.search(p.read_text(encoding="utf-8")) for p in paths)


def test_dashboard_dropdowns_update_the_title_text(tmp_path):
    from proteomics_mcp.core import dataset

    source = Path(dataset.__file__).read_text(encoding="utf-8")
    assert '{"title": f' not in source  # a string title in relayout is ignored by plotly.js 3
    assert source.count('{"title.text": f') == 3


def test_cli_flag(tmp_path, capsys):
    payload = tmp_path / "payload.json"
    payload.write_text(json.dumps(PAYLOAD), encoding="utf-8")
    cli_main(["render-spectrum-comparison", "--input-json", str(payload), "--output-path", str(tmp_path / "cli.html"), "--embed-plotly"])
    capsys.readouterr()
    assert EMBEDDED.search((tmp_path / "cli.html").read_text(encoding="utf-8"))


def test_plotly_script_default():
    assert plotly_script() == f'<script src="{PLOTLY_CDN_URL}"></script>'
    assert plotly_script(embed_plotly=True).startswith("<!-- plotly.js ")


@pytest.mark.parametrize("tool", ["render_spectrum_comparison", "render_observed_spectrum", "render_annotated_observed_spectrum",
                                  "render_spectra_batch", "render_dashboard_html", "build_id_dashboard", "render_dataset_report",
                                  "render_prediction_accuracy_html"])
def test_every_plotly_html_tool_offers_the_option_over_mcp(tool):
    server = pytest.importorskip("proteomics_mcp.server")
    if server.mcp is None:
        pytest.skip("the mcp package is not installed")
    schema = next(t for t in server.mcp._tool_manager.list_tools() if t.name == tool).parameters["properties"]
    assert schema["embed_plotly"].get("default") is False
