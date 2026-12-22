"""The test instructions work in a fresh clone: every code block that runs pytest installs the dev extra first (#200).

pytest is in the `dev` extra, which a plain `uv sync` does not install, so `uv sync` + `uv run pytest` fails with
"Failed to spawn: `pytest`".
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DOCS = [ROOT / "README.md", ROOT / "docs" / "reference.md"]


def _code_blocks(text: str) -> list[str]:
    """Fenced code blocks, read line by line so that a closing fence is never taken for an opening one."""
    blocks, current = [], None
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            if current is None:
                current = []
            else:
                blocks.append("\n".join(current))
                current = None
        elif current is not None:
            current.append(line)
    return blocks


def _blocks_running_pytest(path: Path) -> list[str]:
    return [block for block in _code_blocks(path.read_text(encoding="utf-8")) if re.search(r"\buv run (?:\S+ )*pytest\b", block)]


@pytest.mark.parametrize("path", DOCS, ids=[p.name for p in DOCS])
def test_every_pytest_block_installs_the_dev_extra(path):
    blocks = _blocks_running_pytest(path)
    assert blocks, f"{path.name} has no block that runs pytest"
    for block in blocks:
        commands = [line.split("#", 1)[0].strip() for line in block.splitlines()]
        syncs = [c for c in commands if c.startswith("uv sync")]
        assert any("--extra dev" in c or "--all-extras" in c for c in syncs), f"{path.name}: no `uv sync --extra dev` before:\n{block}"
        assert all("--extra dev" in c or "--all-extras" in c for c in syncs), f"{path.name}: a plain `uv sync` in:\n{block}"
