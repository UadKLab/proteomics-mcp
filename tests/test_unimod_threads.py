"""Modified peptides predict over MCP in every call, not only in the thread that loaded Unimod (#209)."""

from __future__ import annotations

import asyncio
import threading
import time

import pytest

# A different modification per call: pyteomics caches each resolved modification, and a cached one needs no database.
MODIFIED = ["PEPTM[UNIMOD:35]IDEK", "AC[UNIMOD:4]DEFGHIK", "PEPS[UNIMOD:21]TIDEK", "[UNIMOD:1]-ALDGPEQK", "NQ[UNIMOD:7]PEPTIDEK"]


@pytest.fixture
def fresh_resolver_cache():
    from pyteomics import proforma

    cache = getattr(proforma.UnimodModification.resolver, "_cache", None)
    if cache is not None:
        cache.clear()
    yield
    if cache is not None:
        cache.clear()


def _call_tool(name: str, arguments: dict) -> tuple[bool, str]:
    """One MCP call through a new in-memory client. Each call runs in a new worker thread, as a call after an idle pause
    does in a long-running server: the thread that loaded Unimod is not the one that predicts."""
    from mcp import Client

    from proteomics_mcp.server import mcp

    async def _call():
        async with Client(mcp) as client:
            return await client.call_tool(name, arguments)

    result = asyncio.run(_call())
    return result.is_error, " ".join(getattr(block, "text", "") for block in result.content)


@pytest.mark.usefixtures("ms2pip_runtime", "fresh_resolver_cache")
def test_modified_peptides_predict_over_mcp_after_a_pause():
    outcomes = []
    for index, peptidoform in enumerate(MODIFIED):
        if index:
            time.sleep(0.5)
        is_error, text = _call_tool("predict_fragments", {"peptidoform": peptidoform, "charge": 2, "backend": "ms2pip"})
        outcomes.append((peptidoform, "error: " + text[:200] if is_error else "ok"))
    assert all(outcome == "ok" for _, outcome in outcomes), outcomes


@pytest.mark.usefixtures("fresh_resolver_cache")
def test_unimod_resolves_in_threads_other_than_the_loader():
    """The ProForma resolver MS2PIP uses: a thread that did not load Unimod can still read it (no MS2PIP needed)."""
    from pyteomics import proforma

    from proteomics_mcp.predictors import unimod_threads

    unimod_threads.install()
    masses, errors = {}, {}

    def resolve(token: str) -> None:
        try:
            masses[token] = proforma.ProForma.parse(f"PEPT{token}IDEK").mass
        except Exception as exc:  # noqa: BLE001
            errors[token] = repr(exc)

    for token in ("M[UNIMOD:35]", "C[UNIMOD:4]", "S[UNIMOD:21]"):
        thread = threading.Thread(target=resolve, args=(token,))
        thread.start()
        thread.join()
    assert not errors, errors
    assert set(masses) == {"M[UNIMOD:35]", "C[UNIMOD:4]", "S[UNIMOD:21]"}


def test_install_is_idempotent():
    from pyteomics import proforma

    from proteomics_mcp.predictors import unimod_threads

    first = unimod_threads.install()
    assert unimod_threads.install() is first
    assert proforma.UnimodModification.resolver.database is first
