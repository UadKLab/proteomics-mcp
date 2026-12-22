"""List the files of a PRIDE project (#201): names, categories, sizes and download URLs, without downloading them."""

from __future__ import annotations

import fnmatch
import re
from collections import Counter
from typing import Any
from urllib.error import HTTPError, URLError

from proteomics_mcp.core.sdrf import PRIDE_API_BASE, _find_download_url, _list_pride_project_files, _read_json_url

_ACCESSION = re.compile(r"^(PXD|PRD)\d{6}$")
DEFAULT_LIMIT = 200


def _category(record: dict[str, Any]) -> tuple[str | None, str | None]:
    category = record.get("fileCategory")
    if isinstance(category, dict):
        return category.get("value"), category.get("name")
    return (str(category), None) if category else (None, None)


def _https(url: str | None) -> str | None:
    """PRIDE lists FTP locations; its FTP server serves the same paths over HTTPS."""
    if url and url.startswith("ftp://ftp.pride.ebi.ac.uk/"):
        return "https://" + url[len("ftp://"):]
    return url


def _check_project_exists(accession: str, timeout_seconds: float) -> None:
    """The files endpoint answers an unknown accession with an empty list; the project endpoint with HTTP 404."""
    try:
        _read_json_url(f"{PRIDE_API_BASE}/projects/{accession}", timeout_seconds)
    except HTTPError as exc:
        if exc.code == 404:
            raise LookupError(f"PRIDE has no project {accession}. Check the accession (e.g. PXD044934).") from exc
        raise ConnectionError(f"PRIDE returned HTTP {exc.code} for project {accession}.") from exc
    except URLError as exc:
        raise ConnectionError(f"Could not reach PRIDE to look up project {accession}: {exc.reason}") from exc


def list_pride_files(
    project_accession: str,
    *,
    category: str | None = None,
    name_pattern: str | None = None,
    limit: int | None = DEFAULT_LIMIT,
    timeout_seconds: float = 20.0,
) -> dict[str, Any]:
    """The files of a PRIDE project, sorted by name.

    category: PRIDE's file category, e.g. RAW, PEAK, SEARCH, RESULT, FASTA, OTHER (case-insensitive; its long name works too).
    name_pattern: a shell-style pattern on the file name, e.g. "*.raw" or "*Sbrodae*" (case-insensitive).
    limit: the most files returned (default 200); the totals always count every file. None or 0 returns all.
    """
    accession = str(project_accession or "").strip().upper()
    if not _ACCESSION.match(accession):
        raise ValueError(f"'project_accession' must be a PRIDE accession such as PXD044934, got {project_accession!r}.")
    if limit is not None and int(limit) < 0:
        raise ValueError(f"'limit' must be 0 or more (0: no limit), got {limit!r}.")
    records = _list_pride_project_files(accession, timeout_seconds)
    if not records:
        _check_project_exists(accession, timeout_seconds)
    files = []
    for record in records:
        value, name = _category(record)
        files.append({
            "file_name": record.get("fileName"),
            "category": value,
            "category_name": name,
            "size_bytes": record.get("fileSizeBytes"),
            "download_url": _https(_find_download_url(record)),
        })
    files.sort(key=lambda f: str(f["file_name"] or ""))
    wanted = category.strip().lower() if category else None
    pattern = name_pattern.strip().lower() if name_pattern else None
    matching = [
        f for f in files
        if (wanted is None or wanted in {str(f["category"] or "").lower(), str(f["category_name"] or "").lower()})
        and (pattern is None or fnmatch.fnmatchcase(str(f["file_name"] or "").lower(), pattern))
    ]
    shown = matching if not limit else matching[: int(limit)]
    return {
        "project_accession": accession,
        "total_files": len(files),
        "categories": dict(sorted(Counter(str(f["category"]) for f in files).items())),
        "filters": {"category": category, "name_pattern": name_pattern},
        "matching_files": len(matching),
        "returned_files": len(shown),
        "truncated": len(shown) < len(matching),
        "total_size_bytes": sum(int(f["size_bytes"] or 0) for f in matching),
        "files": shown,
    }
