"""Every operation is on every surface: each MCP tool has a CLI command and is in the extension manifest, each CLI
command (but `serve`) is an MCP tool, and the tool count in the client docs is right (#235)."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from proteomics_mcp.cli import build_parser
from proteomics_mcp.cli import main as cli_main

ROOT = Path(__file__).resolve().parents[1]
server = pytest.importorskip("proteomics_mcp.server")
pytestmark = pytest.mark.skipif(server.mcp is None, reason="the mcp package is not installed")

MCP_TOOLS = {tool.name for tool in server.mcp._tool_manager.list_tools()} if server.mcp is not None else set()
CLI_COMMANDS = {name.replace("-", "_") for name in build_parser()._subparsers._group_actions[0].choices}
CLI_ONLY = {"serve"}


def test_every_mcp_tool_has_a_cli_command():
    assert sorted(MCP_TOOLS - CLI_COMMANDS) == []  # on main: ['summarize_score_metrics']


def test_every_cli_command_is_an_mcp_tool():
    assert sorted(CLI_COMMANDS - MCP_TOOLS) == sorted(CLI_ONLY)


def test_the_manifest_lists_every_mcp_tool():
    manifest = {tool["name"] for tool in json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))["tools"]}
    assert manifest == MCP_TOOLS


def test_the_client_docs_give_the_tool_count():
    text = (ROOT / "docs" / "clients.md").read_text(encoding="utf-8")
    stated = int(re.search(r"list the proteomics-mcp tools; it should find (\d+)", text).group(1))
    assert stated == len(MCP_TOOLS)  # was 51


def test_cli_summarize_score_metrics_equals_the_mcp_tool(tmp_path, capsys):
    from proteomics_mcp.tools.workflows import summarize_score_metrics_tool

    payload = json.loads(next((ROOT / "examples" / "22_hela_instanovo_top5").glob("*_payload.json")).read_text(encoding="utf-8"))
    score = tmp_path / "score.json"
    score.write_text(json.dumps(payload["metrics"]), encoding="utf-8")
    cli_main(["summarize-score-metrics", "--score-json", str(score)])
    assert json.loads(capsys.readouterr().out) == json.loads(json.dumps(summarize_score_metrics_tool(payload["metrics"])))
