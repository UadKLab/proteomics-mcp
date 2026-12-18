"""The e2e checks tell outages of outside services apart from failures of proteomics-mcp (#210).

The messages below are the ones the weekly e2e runs of 7 and 14 December 2026 failed with.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location("e2e_conftest", Path(__file__).parent / "e2e" / "conftest.py")
e2e = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(e2e)


@pytest.mark.parametrize("message", [
    "Error executing tool retrieve_usi_spectrum: HTTPError: HTTP Error 500: Internal Server Error",
    "Error executing tool describe_predictor_model: HTTPError: HTTP Error 502: Bad Gateway",
    "Error executing tool retrieve_pride_sdrf: HTTPError: HTTP Error 403: Forbidden",
    "Error executing tool retrieve_pride_sdrf: URLError: <urlopen error [Errno 61] Connection refused>",
    "Error executing tool retrieve_pride_sdrf: URLError: <urlopen error [Errno 111] Connection refused>",
    "Error executing tool retrieve_pride_sdrf: ConnectionResetError: [Errno 54] Connection reset by peer",
    "Error executing tool predict_fragments: TimeoutError: The read operation timed out",
    "Error executing tool retrieve_usi_spectrum: TimeoutError: The read operation timed out",
    "http.client.RemoteDisconnected: Remote end closed connection without response",
    # Windows (e2e run of 18 December 2026, and the PRIDE FTP download of the same run).
    ("Error executing tool retrieve_pride_sdrf: URLError: <urlopen error [WinError 10060] A connection attempt failed "
    "because the connected party did not properly respond after a period of time, or established connection failed "
    "because connected host has failed to respond>"),
    "ConnectionResetError: [WinError 10054] An existing connection was forcibly closed by the remote host",
    ("URLError: <urlopen error [WinError 10061] No connection could be made because the target machine actively "
    "refused it>"),
])
def test_outages_are_external(message):
    assert e2e.is_external_error(message)


@pytest.mark.parametrize("message", [
    "Error executing tool score_spectrum",
    "sqlite3.OperationalError: no such table: Modification",
    "Error executing tool retrieve_usi_spectrum: HTTPError: HTTP Error 404: Not Found",
    "Error executing tool predict_fragments: ValueError: unknown modification UNIMOD:999999",
    "{'spectral_angle': 0.0006631677227578736, 'cosine_similarity': 0.0009271269154753625}",
    "OSError: [WinError 1006] The volume for a file has been externally altered",
    "FileNotFoundError: [WinError 2] The system cannot find the file specified",
])
def test_our_failures_are_not_external(message):
    assert not e2e.is_external_error(message)


def test_metric_config_follows_the_payload(tmp_path_factory):
    config = e2e.metric_config.__wrapped__(tmp_path_factory)
    v2 = config({"metrics": {"metric_profile": "v2"}})
    legacy = config({"metrics": {}})
    assert v2.read_text() == '{"metric_profile": "v2"}'
    assert legacy.read_text() == '{"metric_profile": "legacy_v1"}'
