"""One OpenMP runtime per process (#195).

MS2PIP predicts with XGBoost, which needs an OpenMP runtime. On macOS, proteomics-mcp requires an XGBoost release whose
wheel ships its own libomp (2.0.x; later releases expect Homebrew's), so nothing has to be installed separately.
pyOpenMS ships a libomp of its own. Two OpenMP runtimes in one process can abort it with "OMP: Error #15: Initializing
libomp.dylib, but found libomp.dylib already initialized". So:

- prediction and scoring never import pyOpenMS. psm_utils, which MS2PIP imports, would import it for its idXML reader,
  which proteomics-mcp does not use; ``without_pyopenms()`` hides pyOpenMS while those modules are imported.
- on macOS, conversion with pyOpenMS runs in a separate process (``run_conversion``), so that a server that converts a
  file and then scores PSMs still holds one OpenMP runtime.
"""

from __future__ import annotations

import contextlib
import importlib.abc
import multiprocessing
import os
import pickle
import sys
import threading
from collections.abc import Callable, Iterator
from concurrent.futures import ProcessPoolExecutor
from typing import Any, TypeVar

T = TypeVar("T")

# Conversion with pyOpenMS runs in its own process where pyOpenMS's libomp would meet XGBoost's.
ISOLATE_CONVERSION = sys.platform == "darwin"

_IMPORT_LOCK = threading.RLock()


class _HidePyOpenMS(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname: str, path: Any = None, target: Any = None) -> None:
        if fullname == "pyopenms" or fullname.startswith("pyopenms."):
            raise ImportError("pyOpenMS is not imported for prediction and scoring (one OpenMP runtime per process, #195)")
        return None


@contextlib.contextmanager
def without_pyopenms() -> Iterator[None]:
    """Import modules (MS2PIP, psm_utils) with pyOpenMS hidden, unless pyOpenMS is already loaded in this process."""
    with _IMPORT_LOCK:
        if "pyopenms" in sys.modules:
            yield
            return
        finder = _HidePyOpenMS()
        sys.meta_path.insert(0, finder)
        try:
            yield
        finally:
            sys.meta_path.remove(finder)


def import_pyopenms() -> Any:
    """Import pyOpenMS for file conversion (not while MS2PIP is being imported in another thread)."""
    with _IMPORT_LOCK:
        import pyopenms  # type: ignore

        return pyopenms


def _in_child(func: Callable[..., T], args: tuple, kwargs: dict) -> T:
    # Whatever pyOpenMS prints must not reach the parent's stdout, which is the MCP stdio channel.
    os.dup2(2, 1)
    try:
        return func(*args, **kwargs)
    except Exception as exc:
        try:
            pickle.loads(pickle.dumps(exc))
        except Exception:  # pyOpenMS's own exception types do not survive the trip back to the parent
            raise RuntimeError(f"{type(exc).__name__}: {exc}") from None
        raise


def run_conversion(func: Callable[..., T], *args: Any, **kwargs: Any) -> T:
    """Run a pyOpenMS conversion: in a separate process on macOS (see the module docstring), in this one elsewhere.

    func must be a module-level function; its arguments and result must be picklable. Its exceptions are raised here.
    """
    if not ISOLATE_CONVERSION:
        return func(*args, **kwargs)
    with ProcessPoolExecutor(max_workers=1, mp_context=multiprocessing.get_context("spawn")) as pool:
        return pool.submit(_in_child, func, args, kwargs).result()
