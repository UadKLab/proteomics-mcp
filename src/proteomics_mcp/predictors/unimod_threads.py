"""Unimod for pyteomics' ProForma resolver, readable from every thread (#209).

MS2PIP resolves UNIMOD modifications through ``pyteomics.proforma``, whose Unimod resolver loads the Unimod database
(through psims when it is installed, otherwise through ``pyteomics.mass.unimod``) into an in-memory SQLite database.
SQLAlchemy keeps one connection per thread for an in-memory SQLite database, and a new connection opens a new, empty
database. So only the thread that loaded Unimod can resolve a modification; any other thread fails with
``no such table: Modification``. The MCP server runs tool calls in worker threads and replaces a worker that has been
idle, so modified peptides failed from the first call after a pause.

``install()`` writes the database once to a file in a temporary directory of this process, and gives the resolver a
stand-in database through which every thread opens its own session on that file.
"""

from __future__ import annotations

import tempfile
import threading
from pathlib import Path
from typing import Any

_LOCK = threading.Lock()
_DIRECTORY: tempfile.TemporaryDirectory[str] | None = None
_DATABASE: ThreadLocalUnimod | None = None


def _unimod_type() -> tuple[type, Any]:
    """The Unimod class the ProForma resolver uses, and a fallback source of unimod.xml (psims ships one)."""
    from pyteomics import proforma

    if getattr(proforma, "_has_psims", False):
        from psims.controlled_vocabulary.controlled_vocabulary import _use_vendored_unimod_xml
        from psims.controlled_vocabulary.unimod import Unimod

        return Unimod, _use_vendored_unimod_xml
    from pyteomics.mass.unimod import Unimod

    return Unimod, None


class ThreadLocalUnimod:
    """Stands in for a Unimod database object: each thread reads the same SQLite file through its own session."""

    def __init__(self, url: str) -> None:
        self.url = url
        self._local = threading.local()

    def _database(self) -> Any:
        database = getattr(self._local, "database", None)
        if database is None:
            unimod, vendored_xml = _unimod_type()
            try:
                database = unimod(self.url)
            except OSError:
                # unimod.org could not be reached when the file was first written: use the copy psims ships
                if vendored_xml is None:
                    raise
                database = unimod(self.url, vendored_xml())
            self._local.database = database
        return database

    def __getattr__(self, name: str) -> Any:
        if name.startswith("__") or name in {"url", "_local"}:
            raise AttributeError(name)
        return getattr(self._database(), name)

    def __getitem__(self, key: Any) -> Any:
        return self._database()[key]

    def __bool__(self) -> bool:
        return True


def install() -> ThreadLocalUnimod:
    """Give pyteomics' ProForma Unimod resolver a database that every thread can read. Safe to call repeatedly."""
    global _DIRECTORY, _DATABASE
    if _DATABASE is not None:
        return _DATABASE
    with _LOCK:
        if _DATABASE is None:
            from pyteomics import proforma

            _DIRECTORY = tempfile.TemporaryDirectory(prefix="proteomics-mcp-unimod-", ignore_cleanup_errors=True)
            database = ThreadLocalUnimod("sqlite:///" + (Path(_DIRECTORY.name) / "unimod.db").as_posix())
            database._database()  # write the file once, here, under the lock
            # The resolver instance is shared: GenericModification's resolver holds partials bound to it.
            proforma.UnimodModification.resolver.database = database
            _DATABASE = database
    return _DATABASE
