"""One OpenMP runtime per process, and no advice to install a second one (#195).

The process checks run in a fresh interpreter: the test process may already hold pyOpenMS from other tests.
"""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
MZML = Path(__file__).parent / "fixtures" / "mzml_isolation_injection.mzML"

# The OpenMP images dyld has loaded into this process (macOS).
LOADED_OPENMP = """
import ctypes, re
_libc = ctypes.CDLL(None)
_libc._dyld_get_image_name.restype = ctypes.c_char_p
def loaded_openmp():
    names = [_libc._dyld_get_image_name(i).decode() for i in range(_libc._dyld_image_count())]
    return [n for n in names if re.search(r"lib(i?omp|gomp)[^/]*\\.dylib$", n)]
"""


def _run(code: str) -> dict:
    completed = subprocess.run([sys.executable, "-c", textwrap.dedent(code)], capture_output=True, text=True, timeout=600)
    assert completed.returncode == 0, completed.stderr[-3000:]
    return json.loads(completed.stdout.strip().splitlines()[-1])


@pytest.mark.usefixtures("ms2pip_runtime")
def test_ms2pip_prediction_does_not_import_pyopenms():
    result = _run("""
        import json, sys
        from proteomics_mcp.predictors.ms2pip import predict_fragments_ms2pip, predict_fragments_ms2pip_batch
        single = predict_fragments_ms2pip("PEPTIDEK", 2)
        batch = predict_fragments_ms2pip_batch([("PEPTIDEK", 2), ("EFHLNESGDPSSK", 2)], processes=1)
        print(json.dumps({"fragments": len(single.fragments), "batch": len(batch), "pyopenms": "pyopenms" in sys.modules}))
    """)
    assert result["fragments"] > 0 and result["batch"] == 2
    assert result["pyopenms"] is False


@pytest.mark.skipif(sys.platform != "darwin", reason="counts dyld images; the duplicate-runtime abort (OMP Error #15) is a macOS problem")
@pytest.mark.usefixtures("ms2pip_runtime")
def test_conversion_then_prediction_holds_one_openmp_runtime(tmp_path):
    """A server that converts an mzML file and then predicts holds one OpenMP runtime: XGBoost's own, not Homebrew's."""
    pytest.importorskip("pyarrow")
    result = _run(LOADED_OPENMP + f"""
import json, sys
from proteomics_mcp.core.spectrum_loader import mzml_to_feather
from proteomics_mcp.predictors.ms2pip import predict_fragments_ms2pip
converted = mzml_to_feather({str(MZML)!r}, {str(tmp_path / "out.feather")!r})
predicted = predict_fragments_ms2pip("EFHLNESGDPSSK", 2)
print(json.dumps({{"spectra": converted.get("spectra") or converted.get("spectrum_count"), "fragments": len(predicted.fragments),
                   "pyopenms": "pyopenms" in sys.modules, "openmp": loaded_openmp()}}))
""")
    assert result["fragments"] > 0
    assert result["pyopenms"] is False, "conversion must not load pyOpenMS into this process on macOS"
    assert len(result["openmp"]) == 1, result["openmp"]
    assert "/xgboost/" in result["openmp"][0] and "homebrew" not in result["openmp"][0].lower(), result["openmp"]


def test_pyopenms_is_hidden_only_while_ms2pip_is_imported():
    result = _run("""
        import importlib.util, json
        from proteomics_mcp.openmp import without_pyopenms
        hidden = False
        with without_pyopenms():
            try:
                import pyopenms  # noqa: F401
            except ImportError:
                hidden = True
        installed = importlib.util.find_spec("pyopenms") is not None
        print(json.dumps({"hidden": hidden, "installed": installed}))
    """)
    assert result["hidden"] is True
    if result["installed"]:
        _run("""
            import json
            from proteomics_mcp.openmp import without_pyopenms
            with without_pyopenms():
                pass
            import pyopenms  # noqa: F401
            print(json.dumps({"imported": True}))
        """)


def test_conversion_errors_reach_the_caller_with_their_message(tmp_path):
    """On macOS the conversion runs in another process; its error must still name the file."""
    if importlib.util.find_spec("pyopenms") is None:
        pytest.skip("pyOpenMS is not installed")
    from proteomics_mcp.core.spectrum_loader import mzml_to_feather

    with pytest.raises(Exception) as error:
        mzml_to_feather(tmp_path / "missing.mzML", tmp_path / "out.feather")
    assert "missing.mzML" in str(error.value), repr(error.value)


def test_the_openmp_message_does_not_advise_a_second_runtime():
    from proteomics_mcp.predictors.ms2pip import LIBOMP_HINT

    assert "brew" not in LIBOMP_HINT and "install libomp" not in LIBOMP_HINT
    assert "Reinstall proteomics-mcp" in LIBOMP_HINT


@pytest.mark.parametrize("doc", ["README.md", "docs/clients.md", "docs/reference.md", "docs/index.md", "RELEASING.md"])
def test_docs_do_not_advise_installing_libomp(doc):
    path = REPO / doc
    if not path.is_file():
        pytest.skip(f"{doc} is only available in a source checkout")
    assert "brew install libomp" not in path.read_text(encoding="utf-8")
