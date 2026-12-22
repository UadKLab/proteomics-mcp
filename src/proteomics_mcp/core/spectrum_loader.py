from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd

from proteomics_mcp.core.runs import run_from_spectrum_id, run_name, spectra_run_names
from proteomics_mcp.models.schemas import ObservedSpectrum
from proteomics_mcp.openmp import import_pyopenms, run_conversion


# Where identifiers carry a scan number, most specific first. Any other number in an identifier (a sample, cycle,
# experiment, file or merged-spectrum counter) is not a scan number, so such identifiers give None (#76).
_SCAN_PATTERNS = (
    re.compile(r"^\s*(\d+)\s*(?:-\s*\d+\s*)?$"),  # a plain number, or an MGF SCANS range "1501-1503"
    re.compile(r"\bscans?\s*[=:]\s*(\d+)", re.IGNORECASE),  # native IDs "scan=42", USIs ":scan:42", "scans: 1234"
    # Thermo-style MGF titles "<run>.<first scan>.<last scan>.<charge>", also as DTA names "<...>.dta"
    re.compile(r"\.(\d+)\.\d+\.\d+(?:\.dta)?$", re.IGNORECASE),
    re.compile(r"\bindex=(\d+)\b"),  # native IDs of spectra without scans, e.g. mzML converted from MGF
    re.compile(r":(\d+)$"),  # "<run>:<scan>", e.g. InstaNovo spectrum ids
)


def parse_scan_number(value: Any) -> int | None:
    """Scan number in an identifier, or None when it does not state one.

    SCIEX ("sample=1 period=1 cycle=812 experiment=3") and Bruker ("merged=102 frame=5 scanStart=300 scanEnd=500")
    native IDs have no single scan number.
    """
    if value is None:
        return None
    if isinstance(value, int):
        return value
    try:
        if not isinstance(value, str):
            number = float(value)
            return int(number) if math.isfinite(number) else None
    except (TypeError, ValueError):
        pass
    text = str(value)
    for pattern in _SCAN_PATTERNS:
        match = pattern.search(text)
        if match:
            return int(match.group(1))
    return None


def to_float_list(value: Any) -> list[float]:
    if value is None:
        return []
    if isinstance(value, list):
        return [float(v) for v in value]
    if hasattr(value, "tolist"):
        return [float(v) for v in value.tolist()]
    if isinstance(value, str):
        stripped = value.strip()
        if not stripped:
            return []
        try:
            parsed = json.loads(stripped)
            if isinstance(parsed, list):
                return [float(v) for v in parsed]
        except Exception:
            pass
        return [float(v) for v in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", stripped)]
    return [float(v) for v in value]


def _normalize_meta_value(value: Any) -> Any:
    if isinstance(value, bytes):
        try:
            return value.decode()
        except Exception:
            return str(value)
    if hasattr(value, "decode") and not isinstance(value, str):
        try:
            return value.decode()
        except Exception:
            pass
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    try:
        return float(value)
    except (TypeError, ValueError):
        return str(value)


def _is_missing(value: Any) -> bool:
    return value is None or pd.isna(value)


def _meta_dict(obj: Any) -> dict[str, Any]:
    keys: list[Any] = []
    try:
        obj.getKeys(keys)
    except Exception:
        return {}
    out: dict[str, Any] = {}
    for key in keys:
        try:
            name = key.decode() if isinstance(key, bytes) else str(key)
            out[name] = _normalize_meta_value(obj.getMetaValue(key))
        except Exception:
            continue
    return out


def _acquisition_meta(spectrum: Any) -> dict[str, Any]:
    """Metadata of the spectrum's <scan> elements (pyOpenMS AcquisitionInfo), e.g. the ion injection time.

    pyOpenMS keeps some scan-level cvParams under their accession ("MS:1000927"), others under their name.
    """
    out: dict[str, Any] = {}
    try:
        acquisitions = list(spectrum.getAcquisitionInfo())
    except Exception:
        return out
    for acquisition in acquisitions:
        for key, value in _meta_dict(acquisition).items():
            out.setdefault(key, value)
    return out


def _isolation_offset(precursor: Any, getter: str, precursor_meta: dict[str, Any], name: str) -> float | None:
    """Isolation window offset: pyOpenMS stores it on the Precursor, not as metadata; 0 means not given."""
    value = precursor_meta.get(name)
    if value is None and precursor is not None:
        try:
            value = float(getattr(precursor, getter)())
        except Exception:
            value = None
    return value if value else None


def _read_arrow_table(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    try:
        if path.suffix.lower() in {".ipc", ".arrow", ".feather"}:
            return pd.read_feather(path)
    except ImportError as exc:
        raise RuntimeError("Reading IPC/Feather requires pyarrow to be installed.") from exc
    except Exception:
        try:
            import pyarrow.feather as feather  # type: ignore

            return feather.read_table(path).to_pandas()
        except ImportError as exc:
            raise RuntimeError("Reading IPC/Feather requires pyarrow to be installed.") from exc
    raise ValueError(f"Unsupported spectrum table format: {path.suffix}")


def load_spectrum_table(path: str | Path) -> pd.DataFrame:
    """Read an IPC/Feather spectrum table."""
    return _read_arrow_table(path)


def _write_spectrum_frame(frame: pd.DataFrame, output_path: str | Path) -> dict[str, Any]:
    try:
        frame.to_feather(output_path)
    except ImportError as exc:
        raise RuntimeError("Writing Feather requires pyarrow to be installed.") from exc
    return {"output_path": str(output_path), "spectra_written": int(len(frame))}


def _source_stem(path_value: Any) -> str | None:
    """Run name of a source file: base name without compression or spectrum-file suffixes (#126)."""
    return run_name(path_value)


def _present(value: Any) -> bool:
    """A value that is set: not None and not NaN (missing values in Feather/Arrow tables read as NaN)."""
    if value is None:
        return False
    try:
        return not math.isnan(value)
    except TypeError:
        return True


def _same_peaks(spectra: pd.DataFrame, mz_col: str, int_col: str) -> bool:
    first = spectra.iloc[0]
    reference = (to_float_list(first[mz_col]), to_float_list(first[int_col]))
    return all((to_float_list(row[mz_col]), to_float_list(row[int_col])) == reference for _, row in spectra.iloc[1:].iterrows())


class SpectrumTableIndex:
    """A spectrum table read once, for looking up many spectra (#241, #86).

    load_spectrum_from_table read the whole table and computed the run name of every spectrum for each lookup, so a
    batch paid for the size of the run on every row. The index reads the table and computes run names once, and builds
    the per-run lookups (scan number, scan, spectrum id) the first time they are needed. lookup() applies exactly the
    rules of load_spectrum_from_table, which is now a one-shot use of this class.
    """

    def __init__(self, path: str | Path) -> None:
        self.path = path
        self.frame = load_spectrum_table(path)
        self.run_stems, self.run_column = spectra_run_names(self.frame)
        self.run_count = int(self.run_stems.nunique()) if self.run_stems is not None else 1
        self._runs: dict[str, pd.DataFrame] = {}
        self._maps: dict[tuple[str | None, str], dict[Any, list[Any]]] = {}

    def _run_frame(self, wanted_run: str) -> pd.DataFrame:
        if wanted_run not in self._runs:
            self._runs[wanted_run] = self.frame[self.run_stems == wanted_run]
        return self._runs[wanted_run]

    def _map(self, run_key: str | None, candidates: pd.DataFrame, kind: str) -> dict[Any, list[Any]]:
        """Index labels of the run's rows, in table order, by scan number (as pd.to_numeric(...) == scan), parsed scan,
        scan text or spectrum id: the rows the boolean filters of load_spectrum_from_table selected."""
        key = (run_key, kind)
        if key not in self._maps:
            if kind == "scan_number":
                keys = pd.to_numeric(candidates["scan_number"], errors="coerce")
                keys = keys.map(lambda v: int(v) if pd.notna(v) and float(v).is_integer() else None)
            elif kind == "scan":
                keys = candidates["scan"].map(parse_scan_number)
            elif kind == "scan_text":
                keys = candidates["scan"].astype(str)
            else:
                keys = candidates[kind].astype(str)
            mapping: dict[Any, list[Any]] = {}
            for label, value in zip(candidates.index, keys):
                if value is not None:
                    mapping.setdefault(value, []).append(label)
            self._maps[key] = mapping
        return self._maps[key]

    def lookup(
        self,
        *,
        scan_number: int | None = None,
        spectrum_id: str | None = None,
        experiment_name: str | None = None,
        spectrum_index: int | None = None,
    ) -> ObservedSpectrum:
        frame = self.frame
        candidates = frame
        run_key: str | None = None
        if (
            scan_number is None
            and spectrum_index is None
            and spectrum_id is not None
            and "spectrum_id" not in frame.columns
            and "scan" not in frame.columns
        ):
            id_run, id_scan = run_from_spectrum_id(spectrum_id)
            if id_scan is not None:
                scan_number = id_scan
                experiment_name = experiment_name or id_run
        run_stems, run_column, run_count = self.run_stems, self.run_column, self.run_count
        run_matched = False
        wanted_run = run_name(experiment_name)
        if wanted_run is not None and run_stems is not None:
            filtered = self._run_frame(wanted_run)
            if not filtered.empty:
                candidates = filtered
                run_key = wanted_run
                run_matched = True
            elif run_count > 1:
                examples = ", ".join(sorted(run_stems.dropna().unique())[:5])
                raise LookupError(
                    f"No run named {wanted_run!r} among the {run_count} runs in the spectrum table ({run_column}: {examples}); "
                    "pass a run name (experiment_name) that matches one of them."
                )
        if scan_number is None and spectrum_index is not None:
            # A position is only meaningful within one run, in the order of the source file.
            if not run_matched and run_count > 1:
                raise LookupError(f"Spectrum index {spectrum_index} needs a run name that matches one of the {run_count} runs in the table.")
            if not 0 <= int(spectrum_index) < len(candidates):
                raise LookupError(f"Spectrum index {spectrum_index} is outside the run's {len(candidates)} spectra.")
            candidates = candidates.iloc[[int(spectrum_index)]]
        elif scan_number is not None:
            if "scan_number" in candidates.columns:
                labels = self._map(run_key, candidates, "scan_number").get(int(scan_number), [])
            elif "scan" in candidates.columns:
                labels = self._map(run_key, candidates, "scan").get(int(scan_number), [])
            else:
                raise ValueError("Spectrum table has no scan_number or scan column.")
            candidates = candidates.loc[labels]
        elif spectrum_id is not None:
            if "spectrum_id" in candidates.columns:
                labels = self._map(run_key, candidates, "spectrum_id").get(str(spectrum_id), [])
            elif "scan" in candidates.columns:
                labels = self._map(run_key, candidates, "scan_text").get(str(spectrum_id), [])
            else:
                raise ValueError("Spectrum table has no spectrum_id or scan column.")
            candidates = candidates.loc[labels]
        else:
            raise ValueError("Either scan_number or spectrum_id must be provided.")
        if candidates.empty:
            raise LookupError("No matching spectrum found in table.")
        mz_col = "mz_array" if "mz_array" in candidates.columns else "mz"
        int_col = "intensity_array" if "intensity_array" in candidates.columns else "intensity"
        if len(candidates) > 1 and not _same_peaks(candidates, mz_col, int_col):
            # Identical copies (MGF charge-state enumeration) are harmless; different spectra are not.
            target = f"scan {scan_number}" if scan_number is not None else f"spectrum id {spectrum_id!r}"
            runs = sorted(run_stems.loc[candidates.index].dropna().unique()) if run_stems is not None else []
            raise LookupError(
                f"{len(candidates)} different spectra match {target}" + (f" in runs {', '.join(runs)}" if runs else "")
                + "; pass the run name (experiment_name) or a unique identifier."
            )
        row = candidates.iloc[0].to_dict()
        scan = row.get("scan_number") if _present(row.get("scan_number")) else parse_scan_number(row.get("scan"))
        nested_metadata = row.get("metadata")
        metadata = dict(nested_metadata) if isinstance(nested_metadata, dict) else {}
        metadata.update({k: v for k, v in row.items() if k not in {mz_col, int_col, "metadata"}})
        return ObservedSpectrum(
            mz=to_float_list(row.get(mz_col)),
            intensity=to_float_list(row.get(int_col)),
            spectrum_id=str(row.get("spectrum_id") or row.get("scan") or scan),
            scan_number=int(scan) if _present(scan) else None,
            precursor_mz=float(row["precursor_mz"]) if _present(row.get("precursor_mz")) else None,
            # Missing values read from Feather are NaN, not None: e.g. spectra without an assigned charge (#76)
            precursor_charge=int(row["precursor_charge"]) if _present(row.get("precursor_charge")) else None,
            rt_seconds=float(row["rt"]) if _present(row.get("rt")) else None,
            source=str(self.path),
            metadata=metadata,
        )


def load_spectrum_from_table(
    path: str | Path,
    *,
    scan_number: int | None = None,
    spectrum_id: str | None = None,
    experiment_name: str | None = None,
    spectrum_index: int | None = None,
) -> ObservedSpectrum:
    """Look up one spectrum by scan number, else by 0-based position within its run, else by spectrum id.

    experiment_name selects the run. The table's run is its experiment_name, source_name or source_file column, the
    first it fills (core.runs, #142). A name that matches no run of a multi-run table raises LookupError rather than
    falling back to another run; in a single-run table it refers to that run. A lookup that matches several different
    spectra raises LookupError rather than returning the first (#76). A spectrum id "<run>:<scan>" is looked up by run
    and scan when the table has no spectrum_id column.

    For many lookups in one table, build a SpectrumTableIndex once and call its lookup() (#241).
    """
    return SpectrumTableIndex(path).lookup(
        scan_number=scan_number, spectrum_id=spectrum_id, experiment_name=experiment_name, spectrum_index=spectrum_index
    )


# PROXI attributes carrying the precursor m/z, most specific first: selected ion m/z,
# isolation window target m/z, then a generic "precursor m/z" attribute.
_PROXI_PRECURSOR_MZ = (("MS:1000744", "selected ion m/z"), ("MS:1000827", "isolation window target m/z"), (None, "precursor m/z"))


def _proxi_precursor_mz(attributes: list[dict[str, Any]]) -> float | None:
    for accession, name in _PROXI_PRECURSOR_MZ:
        for attr in attributes:
            matches = (accession is not None and attr.get("accession") == accession) or name in str(attr.get("name", "")).lower()
            if matches and attr.get("value") is not None:
                try:
                    return float(attr["value"])
                except (TypeError, ValueError):
                    continue
    return None


# Units a PROXI "scan start time" (MS:1000016) attribute may carry, as seconds per unit
_PROXI_TIME_UNITS = {
    "UO:0000010": 1.0, "second": 1.0,
    "UO:0000031": 60.0, "minute": 60.0,
    "UO:0000028": 0.001, "millisecond": 0.001,
}


def _proxi_retention_time(attributes: list[dict[str, Any]]) -> tuple[float | None, str | None]:
    """Retention time in seconds from the PROXI scan start time (MS:1000016), and where it came from (#135).

    PROXI attributes may carry their unit (unitAccession / unitName). PRIDE sends none, and its values are seconds:
    scan 21989 of the PXD044934 S. brodae run has 1964.03, the 32.73 min Proteome Discoverer reports. Without a unit
    the value is therefore read as seconds; a unit this module does not know gives no retention time.
    """
    for attr in attributes:
        if attr.get("accession") != "MS:1000016" and str(attr.get("name", "")).lower() != "scan start time":
            continue
        try:
            value = float(attr["value"])
        except (KeyError, TypeError, ValueError):
            continue
        unit = next((attr[key] for key in ("unitAccession", "unit_accession", "unitName", "unit_name", "unit") if attr.get(key)), None)
        if unit is None:
            return value, "MS:1000016 scan start time (no unit given; read as seconds)"
        factor = _PROXI_TIME_UNITS.get(str(unit)) or _PROXI_TIME_UNITS.get(str(unit).lower())
        if factor is None:
            return None, f"MS:1000016 scan start time in unknown unit {unit!r}; not used"
        return value * factor, f"MS:1000016 scan start time ({unit})"
    return None, None


class _TimedPROXIBackend:
    def __init__(self, backend: Any, timeout_seconds: float) -> None:
        self._backend: Any = backend
        self._timeout_seconds: float = timeout_seconds
        self.name: str = backend.name

    def _request(self, usi: str) -> Any:
        url = self._backend.url_template.format(usi=usi, **self._backend.options)
        request = Request(url)
        with urlopen(request, timeout=self._timeout_seconds) as response:
            if response.getcode() != 200:
                raise ValueError("PROXI Service Response Code %r" % response.getcode())
            return json.loads(response.read().decode("utf-8"))

    def get(self, usi: str) -> dict[str, Any]:
        return self._backend._coerce(self._request(usi))

    def __call__(self, usi: str) -> dict[str, Any]:
        return self.get(usi)


def _proxi_ms_level(attributes: list[dict[str, Any]]) -> int | None:
    """The MS level a PROXI response states (MS:1000511 ms level), or None when it states none or an unreadable one."""
    for attr in attributes:
        if attr.get("accession") == "MS:1000511" or str(attr.get("name", "")).lower() == "ms level":
            try:
                return int(float(attr.get("value")))
            except (TypeError, ValueError):
                return None
    return None


def _proxi_with_timeout(usi: str, backend: str, timeout_seconds: float, pyteomics_usi: Any) -> Any:
    if backend == pyteomics_usi.AGGREGATOR_KEY:
        timed_backends = {
            name: _TimedPROXIBackend(factory(timeout=timeout_seconds), timeout_seconds)
            for name, factory in pyteomics_usi._proxies.items()
        }
        timed_aggregator = pyteomics_usi.PROXIAggregator(backends=timed_backends, timeout=timeout_seconds)
        return pyteomics_usi.proxi(usi, backend=timed_aggregator)

    backend_factory = pyteomics_usi._proxies.get(backend)
    if backend_factory is None:
        return pyteomics_usi.proxi(usi, backend=backend, timeout=timeout_seconds)
    timed_backend = _TimedPROXIBackend(backend_factory(timeout=timeout_seconds), timeout_seconds)
    return pyteomics_usi.proxi(usi, backend=timed_backend)


def retrieve_spectrum_from_usi(usi: str, *, backend: str = "pride", timeout_seconds: float = 15.0) -> ObservedSpectrum:
    """Retrieve and normalize a USI spectrum through pyteomics PROXI."""
    try:
        from pyteomics import usi as pyteomics_usi  # type: ignore
    except ImportError as exc:
        raise RuntimeError("USI retrieval requires pyteomics to be installed.") from exc
    response = _proxi_with_timeout(usi, backend, timeout_seconds, pyteomics_usi)
    mz = response.get("m/z array")
    if mz is None:
        mz = response.get("mz")
    if mz is None:
        mz = response.get("mzs")
    if mz is None:
        mz = []
    intensity = response.get("intensity array")
    if intensity is None:
        intensity = response.get("intensity")
    if intensity is None:
        intensity = response.get("intensities")
    if intensity is None:
        intensity = []
    attributes = response.get("attributes") or []
    # Fragment scoring needs an MS2 spectrum. A provider can return another scan for a USI (PRIDE served MS1 scans for
    # MS2 USIs of PXD044934 in December 2026, #211); refuse it rather than score it. Providers that state no level pass.
    ms_level = _proxi_ms_level(attributes if isinstance(attributes, list) else [])
    if ms_level is not None and ms_level != 2:
        raise ValueError(
            f"USI {usi}: {backend} returned an MS{ms_level} spectrum (MS:1000511 ms level = {ms_level}); "
            "an MS2 spectrum is needed. Check the scan number, or retrieve the spectrum from the raw file."
        )
    metadata = {
        "usi": usi,
        "backend": backend,
        "status": response.get("status"),
        "attributes": attributes,
    }
    precursor_mz = _proxi_precursor_mz(attributes if isinstance(attributes, list) else [])
    rt_seconds, rt_source = _proxi_retention_time(attributes if isinstance(attributes, list) else [])
    if rt_source is not None:
        metadata["rt_source"] = rt_source
    precursor_charge = None
    for attr in attributes if isinstance(attributes, list) else []:
        name = str(attr.get("name", "")).lower()
        value = attr.get("value")
        if "charge state" in name:
            precursor_charge = int(value)
    parsed_scan = parse_scan_number(usi)
    return ObservedSpectrum(
        mz=to_float_list(mz),
        intensity=to_float_list(intensity),
        spectrum_id=usi,
        scan_number=parsed_scan,
        precursor_mz=precursor_mz,
        precursor_charge=precursor_charge,
        rt_seconds=rt_seconds,
        source=f"usi:{backend}",
        metadata=metadata,
    )


def mzml_to_feather(mzml_path: str | Path, output_path: str | Path, *, ms_level: int = 2) -> dict[str, Any]:
    """Convert mzML spectra to a semi-wide Feather table via pyOpenMS (in a separate process on macOS, #195)."""
    return run_conversion(_mzml_to_feather, mzml_path, output_path, ms_level=ms_level)


def _mzml_to_feather(mzml_path: str | Path, output_path: str | Path, *, ms_level: int = 2) -> dict[str, Any]:
    try:
        pyopenms = import_pyopenms()
    except ImportError as exc:
        raise RuntimeError("mzML conversion requires pyOpenMS and pyarrow to be installed.") from exc
    spectra = []
    exp = pyopenms.MSExperiment()
    pyopenms.MzMLFile().load(str(mzml_path), exp)
    source_name = run_name(mzml_path)  # A.mzML.gz -> A (#126)
    for spec in exp.getSpectra():
        if int(spec.getMSLevel()) != int(ms_level):
            continue
        mz, intensity = spec.get_peaks()
        spectrum_meta = _meta_dict(spec)
        precursors = spec.getPrecursors()
        precursor_mz = float(precursors[0].getMZ()) if precursors else None
        precursor_charge = int(precursors[0].getCharge()) if precursors and precursors[0].getCharge() else None
        precursor_meta = _meta_dict(precursors[0]) if precursors else {}
        acquisition_meta = _acquisition_meta(spec)
        native_id = spec.getNativeID()
        # pyOpenMS keeps "isolation window target m/z" as metadata only when it differs from the selected-ion m/z,
        # which is then the precursor m/z (#77).
        isolation_target_mz = precursor_meta.get("isolation window target m/z")
        if isolation_target_mz is None and precursors:
            isolation_target_mz = precursor_mz
        ion_injection_time = next(
            (value for value in (spectrum_meta.get("ion injection time"), acquisition_meta.get("ion injection time"),
                                 acquisition_meta.get("MS:1000927")) if value is not None),
            None,
        )
        spectra.append(
            {
                "source_file": str(mzml_path),
                "source_name": source_name,
                "spectrum_id": native_id,
                "scan_number": parse_scan_number(native_id),
                "ms_level": int(spec.getMSLevel()),
                "rt": float(spec.getRT()),
                "precursor_mz": precursor_mz,
                "precursor_charge": precursor_charge,
                "spectrum_title": spectrum_meta.get("spectrum title"),
                "filter_string": spectrum_meta.get("filter string"),
                "scan_resolution": spectrum_meta.get("mass resolving power") or spectrum_meta.get("resolution"),
                "compensation_voltage": spectrum_meta.get("FAIMS compensation voltage") or spectrum_meta.get("compensation voltage"),
                "ion_injection_time": ion_injection_time,
                "preset_scan_configuration": spectrum_meta.get("preset scan configuration"),
                "base_peak_mz": spectrum_meta.get("base peak m/z"),
                "base_peak_intensity": spectrum_meta.get("base peak intensity"),
                "total_ion_current": spectrum_meta.get("total ion current"),
                "lowest_observed_mz": spectrum_meta.get("lowest observed m/z"),
                "highest_observed_mz": spectrum_meta.get("highest observed m/z"),
                "precursor_spectrum_ref": precursor_meta.get("spectrum_ref"),
                "precursor_ms_level": precursor_meta.get("ms level"),
                "isolation_target_mz": isolation_target_mz,
                "isolation_lower_offset": _isolation_offset(
                    precursors[0] if precursors else None, "getIsolationWindowLowerOffset", precursor_meta, "isolation window lower offset"
                ),
                "isolation_upper_offset": _isolation_offset(
                    precursors[0] if precursors else None, "getIsolationWindowUpperOffset", precursor_meta, "isolation window upper offset"
                ),
                "collision_energy": precursor_meta.get("collision energy"),
                "metadata": {
                    "spectrum_header": {
                        "native_id": native_id,
                        "ms_level": int(spec.getMSLevel()),
                        "rt_seconds": float(spec.getRT()),
                        "source_file": str(mzml_path),
                        "source_name": source_name,
                    },
                    "spectrum_meta": spectrum_meta,
                    "acquisition_meta": acquisition_meta,
                    "precursor_header": {
                        "precursor_mz": precursor_mz,
                        "precursor_charge": precursor_charge,
                    },
                    "precursor_meta": precursor_meta,
                },
                "mz_array": [float(v) for v in mz],
                "intensity_array": [float(v) for v in intensity],
            }
        )
    frame = pd.DataFrame(spectra)
    result = _write_spectrum_frame(frame, output_path)
    result["ms_level"] = ms_level
    result["source_format"] = "mzml"
    return result


# ThermoRawFileParser (CompOmics, Apache-2.0) is run as an external program: the package never bundles, downloads or loads
# the Thermo RawFileReader libraries it uses, which have their own licence (#172). Bioconda installs it as thermorawfileparser.
THERMO_RAW_PARSER_ENV = "PROTEOMICS_MCP_THERMORAWFILEPARSER"
_THERMO_RAW_PARSER_NAMES = ("ThermoRawFileParser", "thermorawfileparser")


def _thermo_raw_parser(executable: str | Path | None) -> str:
    """The ThermoRawFileParser to run: the one given, else $PROTEOMICS_MCP_THERMORAWFILEPARSER, else one on PATH."""
    requested = executable or os.environ.get(THERMO_RAW_PARSER_ENV)
    if requested:
        path = Path(requested).expanduser()
        if path.parent != Path("."):
            if not path.is_file():
                raise FileNotFoundError(f"ThermoRawFileParser was not found at {path}.")
            return str(path.resolve())
        found = shutil.which(str(requested))
        if found is None:
            raise FileNotFoundError(f"ThermoRawFileParser was not found: {requested} is not on PATH.")
        return found
    for name in _THERMO_RAW_PARSER_NAMES:
        found = shutil.which(name)
        if found is not None:
            return found
    raise FileNotFoundError(
        "Reading Thermo .raw files needs CompOmics ThermoRawFileParser, installed separately "
        "(https://github.com/CompOmics/ThermoRawFileParser, or `conda install -c bioconda thermorawfileparser`). "
        f"Put it on PATH or set {THERMO_RAW_PARSER_ENV} to its path; or convert the file to mzML first."
    )


def _thermo_raw_parser_version(parser: str, timeout_seconds: float) -> str | None:
    """The version ThermoRawFileParser reports, or None if it does not answer --version."""
    try:
        completed = subprocess.run([parser, "--version"], capture_output=True, text=True, check=False, timeout=min(timeout_seconds, 120.0))
    except (OSError, subprocess.SubprocessError):
        return None
    lines = (completed.stdout or completed.stderr or "").strip().splitlines()
    return lines[-1].strip() if completed.returncode == 0 and lines else None


def _process_output(stdout: str | bytes | None, stderr: str | bytes | None) -> str:
    text = "\n".join(str(part).strip() for part in (stdout, stderr) if part)
    return text[-2000:] if text else "no output"


def thermo_raw_to_mzml(
    raw_path: str | Path,
    output_path: str | Path,
    *,
    parser_executable: str | Path | None = None,
    parser_arguments: list[str] | None = None,
    timeout_seconds: float = 3600.0,
) -> dict[str, Any]:
    """Convert a Thermo .raw file to mzML with an externally installed ThermoRawFileParser."""
    raw_path = Path(raw_path).expanduser()
    output_path = Path(output_path).expanduser()
    if not raw_path.is_file():
        raise FileNotFoundError(f"Thermo .raw file not found: {raw_path}")
    if raw_path.suffix.lower() != ".raw":
        raise ValueError(f"Expected a Thermo .raw file, got {raw_path.name}.")
    if output_path.suffix.lower() != ".mzml":
        raise ValueError(f"The mzML output path must end in .mzML: {output_path.name}")
    if timeout_seconds <= 0:
        raise ValueError("timeout_seconds must be greater than 0.")
    parser = _thermo_raw_parser(parser_executable)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    # -f 1 is mzML; -b names the output file
    command = [parser, "-i", str(raw_path.resolve()), "-b", str(output_path.resolve()), "-f", "1", *(str(a) for a in parser_arguments or [])]
    try:
        completed = subprocess.run(command, capture_output=True, text=True, check=False, timeout=timeout_seconds)
    except subprocess.TimeoutExpired as exc:
        raise TimeoutError(
            f"ThermoRawFileParser did not finish converting {raw_path.name} within {timeout_seconds:g} s. "
            f"Output: {_process_output(exc.stdout, exc.stderr)}"
        ) from exc
    if completed.returncode != 0 or not output_path.is_file():
        raise ValueError(
            f"ThermoRawFileParser could not convert {raw_path.name} (exit code {completed.returncode}"
            f"{'' if output_path.is_file() else ', no mzML written'}). Output: {_process_output(completed.stdout, completed.stderr)}"
        )
    return {
        "raw_path": str(raw_path),
        "output_path": str(output_path),
        "source_format": "thermo_raw",
        "output_format": "mzml",
        "converter": {
            "name": "ThermoRawFileParser",
            "version": _thermo_raw_parser_version(parser, timeout_seconds),
            "executable": parser,
            "command": command,
        },
    }


def thermo_raw_to_feather(
    raw_path: str | Path,
    output_path: str | Path,
    *,
    mzml_output_path: str | Path | None = None,
    ms_level: int = 2,
    parser_executable: str | Path | None = None,
    parser_arguments: list[str] | None = None,
    timeout_seconds: float = 3600.0,
) -> dict[str, Any]:
    """Convert a Thermo .raw file to the Feather spectrum table: ThermoRawFileParser to mzML, then mzml_to_feather.

    The mzML is kept, next to the Feather file unless mzml_output_path is given.
    """
    output_path = Path(output_path).expanduser()
    mzml_path = Path(mzml_output_path).expanduser() if mzml_output_path else output_path.with_suffix(".mzML")
    conversion = thermo_raw_to_mzml(
        raw_path, mzml_path, parser_executable=parser_executable, parser_arguments=parser_arguments, timeout_seconds=timeout_seconds
    )
    result = mzml_to_feather(mzml_path, output_path, ms_level=ms_level)
    result.update({"source_format": "thermo_raw", "raw_path": conversion["raw_path"], "mzml_path": str(mzml_path),
                   "converter": conversion["converter"]})
    return result


def mgf_to_feather(mgf_path: str | Path, output_path: str | Path) -> dict[str, Any]:
    """Convert MGF spectra to a semi-wide Feather table via pyteomics."""
    try:
        from pyteomics import mgf as pyteomics_mgf  # type: ignore
    except ImportError as exc:
        raise RuntimeError("MGF conversion requires pyteomics and pyarrow to be installed.") from exc

    mgf_path = Path(mgf_path)
    source_name = run_name(mgf_path)  # A.mgf.gz -> A (#126)
    spectra: list[dict[str, Any]] = []
    with pyteomics_mgf.MGF(str(mgf_path), convert_arrays=1, read_charges=False, read_ions=False) as reader:
        for index, spectrum in enumerate(reader, start=1):
            params = spectrum.get("params") or {}
            title = str(params.get("title") or params.get("name") or f"{source_name}:index:{index}")
            scans = params.get("scans") or params.get("rawscans")
            scan_number = parse_scan_number(scans) or parse_scan_number(title) or index
            pepmass = params.get("pepmass")
            precursor_mz = None
            precursor_intensity = None
            if isinstance(pepmass, (list, tuple)) and pepmass:
                precursor_mz = float(pepmass[0])
                if len(pepmass) > 1 and pepmass[1] is not None:
                    precursor_intensity = float(pepmass[1])
            elif pepmass is not None:
                precursor_mz = float(pepmass)
            charge = params.get("charge")
            precursor_charge = None
            if isinstance(charge, (list, tuple)) and charge:
                precursor_charge = parse_scan_number(str(charge[0]).replace("+", ""))
            elif charge is not None:
                precursor_charge = parse_scan_number(str(charge).replace("+", ""))
            rt_seconds = params.get("rtinseconds")
            mobility = params.get("ion_mobility")
            mobility_value = None
            if isinstance(mobility, (list, tuple)) and len(mobility) >= 3:
                mobility_value = float(mobility[2])
            elif mobility is not None:
                try:
                    mobility_value = float(mobility)
                except (TypeError, ValueError):
                    mobility_value = None
            mz_array = [float(v) for v in spectrum.get("m/z array", [])]
            intensity_array = [float(v) for v in spectrum.get("intensity array", [])]
            spectra.append(
                {
                    "source_file": str(mgf_path),
                    "source_name": source_name,
                    "spectrum_id": title,
                    "scan_number": scan_number,
                    "ms_level": 2,
                    "rt": float(rt_seconds) if rt_seconds is not None else None,
                    "precursor_mz": precursor_mz,
                    "precursor_charge": precursor_charge,
                    "precursor_intensity": precursor_intensity,
                    "mobility": mobility_value,
                    "raw_scans": params.get("rawscans"),
                    "scan_label": params.get("scans"),
                    "metadata": {
                        "spectrum_header": {
                            "title": title,
                            "source_file": str(mgf_path),
                            "source_name": source_name,
                            "scan_number": scan_number,
                        },
                        "mgf_params": {str(k): _normalize_meta_value(v) for k, v in params.items()},
                    },
                    "mz_array": mz_array,
                    "intensity_array": intensity_array,
                }
            )
    result = _write_spectrum_frame(pd.DataFrame(spectra), output_path)
    result["source_format"] = "mgf"
    return result


def bruker_d_to_feather(d_path: str | Path, output_path: str | Path) -> dict[str, Any]:
    """Convert a Bruker .d directory to a semi-wide Feather table.

    Primary path: direct AlphaTims extraction from the .d directory.
    Fallback path: convert an embedded ProteinAnalysisResults.mgf when present.
    """
    d_path = Path(d_path)
    if not d_path.exists():
        raise FileNotFoundError(f"Bruker .d path not found: {d_path}")
    if not d_path.is_dir():
        raise ValueError(f"Bruker .d path must be a directory: {d_path}")

    try:
        from alphatims.bruker import TimsTOF  # type: ignore
    except ImportError:
        mgf_fallback = d_path / "ProteinAnalysisResults.mgf"
        if mgf_fallback.exists():
            result = mgf_to_feather(mgf_fallback, output_path)
            frame = pd.read_feather(output_path)
            frame["source_file"] = str(d_path)
            frame["source_name"] = run_name(d_path)
            frame["metadata"] = frame["metadata"].map(
                lambda meta: {
                    **(meta if isinstance(meta, dict) else {}),
                    "bruker_d_fallback": True,
                    "bruker_d_path": str(d_path),
                    "embedded_mgf_path": str(mgf_fallback),
                }
            )
            frame.to_feather(output_path)
            result["source_format"] = "bruker_d_embedded_mgf"
            result["fallback_used"] = "ProteinAnalysisResults.mgf"
            return result
        raise RuntimeError("Bruker .d conversion requires AlphaTims to be installed, or an embedded ProteinAnalysisResults.mgf fallback.")

    mgf_fallback = d_path / "ProteinAnalysisResults.mgf"
    try:
        raw = TimsTOF(str(d_path))
    except Exception:
        if mgf_fallback.exists():
            result = mgf_to_feather(mgf_fallback, output_path)
            frame = pd.read_feather(output_path)
            frame["source_file"] = str(d_path)
            frame["source_name"] = run_name(d_path)
            frame["metadata"] = frame["metadata"].map(
                lambda meta: {
                    **(meta if isinstance(meta, dict) else {}),
                    "bruker_d_fallback": True,
                    "bruker_d_path": str(d_path),
                    "embedded_mgf_path": str(mgf_fallback),
                }
            )
            frame.to_feather(output_path)
            result["source_format"] = "bruker_d_embedded_mgf"
            result["fallback_used"] = "ProteinAnalysisResults.mgf"
            return result
        raise
    source_name = run_name(d_path)
    spectra: list[dict[str, Any]] = []

    frames = getattr(raw, "frames", None)
    if frames is None:
        raise RuntimeError("AlphaTims reader did not expose a frames table.")
    fragment_frames = getattr(raw, "fragment_frames", None)
    precursors = getattr(raw, "precursors", None)
    frames_df = pd.DataFrame(frames).copy()
    fragment_df = pd.DataFrame(fragment_frames).copy() if fragment_frames is not None else pd.DataFrame()
    precursors_df = pd.DataFrame(precursors).copy() if precursors is not None else pd.DataFrame()

    if precursors_df.empty:
        raise RuntimeError("AlphaTims loaded the .d path but no precursors table was available.")

    if fragment_df.empty:
        if mgf_fallback.exists():
            result = mgf_to_feather(mgf_fallback, output_path)
            frame = pd.read_feather(output_path)
            frame["source_file"] = str(d_path)
            frame["source_name"] = source_name
            frame["metadata"] = frame["metadata"].map(
                lambda meta: {
                    **(meta if isinstance(meta, dict) else {}),
                    "bruker_d_fallback": True,
                    "bruker_d_path": str(d_path),
                    "embedded_mgf_path": str(mgf_fallback),
                }
            )
            frame.to_feather(output_path)
            result["source_format"] = "bruker_d_embedded_mgf"
            result["fallback_used"] = "ProteinAnalysisResults.mgf"
            return result
        raise RuntimeError("AlphaTims loaded the .d path but no fragment_frames table was available.")

    frame_id_column = next((col for col in ("Id", "frame", "Frame", "frame_id", "FrameID") if col in frames_df.columns), None)
    precursor_key = next((col for col in ("Id", "precursor", "Precursor", "precursor_id") if col in precursors_df.columns), None)
    fragment_precursor_column = next((col for col in ("Precursor", "precursor", "precursor_id", "PrecursorID") if col in fragment_df.columns), None)

    frames_by_id = frames_df.set_index(frame_id_column).to_dict(orient="index") if frame_id_column else {}
    fragment_by_precursor: dict[Any, dict[str, Any]] = {}
    if fragment_precursor_column:
        for _, fragment_row in fragment_df.iterrows():
            precursor_id = fragment_row.get(fragment_precursor_column)
            if precursor_id is None or precursor_id in fragment_by_precursor:
                continue
            fragment_by_precursor[precursor_id] = fragment_row.to_dict()

    spectrum_indptr, spectrum_tof_indices, spectrum_intensity_values = raw.index_precursors()

    precursor_rows = (
        precursors_df.sort_values(precursor_key).to_dict(orient="records")
        if precursor_key
        else precursors_df.to_dict(orient="records")
    )

    for precursor_meta in precursor_rows:
        precursor_id = precursor_meta.get(precursor_key) if precursor_key else None
        if precursor_id in (None, 0):
            continue
        mz_array, intensity_array = _extract_alphatims_precursor_peaks(
            raw,
            int(precursor_id),
            spectrum_indptr=spectrum_indptr,
            spectrum_tof_indices=spectrum_tof_indices,
            spectrum_intensity_values=spectrum_intensity_values,
        )
        if not mz_array or not intensity_array:
            continue
        frame_id = _first_present(precursor_meta, ["Parent", "parent", "Frame", "frame", "frame_id"])
        frame_meta = frames_by_id.get(frame_id, {}) if frame_id is not None else {}
        fragment_meta = fragment_by_precursor.get(precursor_id, {})
        precursor_mz = _first_present(precursor_meta, ["MonoisotopicMz", "mz", "Mz", "AverageMz", "LargestPeakMz"])
        precursor_charge = _first_present(precursor_meta, ["Charge", "charge"])
        rt_seconds = _first_present(frame_meta, ["Time", "time", "rt", "Rt"])
        # Precursors.ScanNumber is the precursor's mean position along the TIMS scan axis of its frame, not a spectrum
        # number: it repeats across frames (#95). The precursor Id identifies the MS2 spectrum; the scan position gives
        # the reduced ion mobility.
        scan_index = _first_present(precursor_meta, ["ScanNumber", "scan_number"])
        mobility = _first_present(precursor_meta, ["OneOverK0", "one_over_k0"])
        if mobility is None:
            mobility = _one_over_k0(raw, scan_index)
        spectrum_id = f"{source_name}:precursor:{int(precursor_id)}"
        spectra.append(
            {
                "source_file": str(d_path),
                "source_name": source_name,
                "spectrum_id": spectrum_id,
                "scan_number": int(precursor_id),
                "scan_index": float(scan_index) if scan_index is not None else None,
                "ms_level": 2,
                "rt": float(rt_seconds) if rt_seconds is not None else None,
                "precursor_mz": float(precursor_mz) if precursor_mz is not None else None,
                "precursor_charge": int(precursor_charge) if precursor_charge is not None else None,
                "mobility": float(mobility) if mobility is not None else None,  # 1/K0, V·s/cm²
                "frame_id": int(frame_id) if frame_id is not None else None,
                "precursor_id": int(precursor_id),
                "isolation_target_mz": _first_present(fragment_meta, ["IsolationMz", "isolation_mz"]),
                "isolation_width": _first_present(fragment_meta, ["IsolationWidth", "isolation_width"]),
                "collision_energy": _first_present(fragment_meta, ["CollisionEnergy", "collision_energy"]),
                "metadata": {
                    "spectrum_header": {
                        "source_file": str(d_path),
                        "source_name": source_name,
                        "frame_id": frame_id,
                        "precursor_id": precursor_id,
                        "scan_number": int(precursor_id),
                        "scan_index": scan_index,
                    },
                    "alphatims_frame_meta": {str(k): _normalize_meta_value(v) for k, v in frame_meta.items()},
                    "alphatims_precursor_meta": {str(k): _normalize_meta_value(v) for k, v in precursor_meta.items()},
                    "alphatims_fragment_meta": {str(k): _normalize_meta_value(v) for k, v in fragment_meta.items()},
                },
                "mz_array": mz_array,
                "intensity_array": intensity_array,
            }
        )
    result = _write_spectrum_frame(pd.DataFrame(spectra), output_path)
    result["source_format"] = "bruker_d"
    return result


def _one_over_k0(raw: Any, scan_index: Any) -> float | None:
    """Reduced ion mobility (1/K0) at a fractional TIMS scan position, from the AlphaTims calibration."""
    mobility_values = getattr(raw, "mobility_values", None)
    if mobility_values is None or scan_index is None or len(mobility_values) == 0:
        return None
    positions = np.arange(len(mobility_values), dtype=float)
    return float(np.interp(float(scan_index), positions, np.asarray(mobility_values, dtype=float)))


def _first_present(row: dict[str, Any], candidates: list[str]) -> Any:
    for column in candidates:
        if column in row and not _is_missing(row[column]):
            return row[column]
    return None


def _extract_alphatims_precursor_peaks(
    raw: Any,
    precursor_id: int,
    *,
    spectrum_indptr: Any | None = None,
    spectrum_tof_indices: Any | None = None,
    spectrum_intensity_values: Any | None = None,
) -> tuple[list[float], list[float]]:
    if spectrum_indptr is not None and spectrum_tof_indices is not None and spectrum_intensity_values is not None:
        start = int(spectrum_indptr[int(precursor_id)])
        stop = int(spectrum_indptr[int(precursor_id) + 1])
        if stop <= start:
            return [], []
        mz_values = raw.mz_values[spectrum_tof_indices[start:stop]]
        intensity_values = spectrum_intensity_values[start:stop]
        grouped = (
            pd.DataFrame({"mz": mz_values, "intensity": intensity_values})
            .groupby("mz", as_index=False)["intensity"]
            .sum()
            .sort_values("mz", kind="stable")
        )
        return (
            [float(v) for v in grouped["mz"].tolist()],
            [float(v) for v in grouped["intensity"].tolist()],
        )
    try:
        result = raw[:, :, int(precursor_id), :, "df"]
    except Exception as exc:
        raise RuntimeError(
            "AlphaTims precursor extraction failed in this environment; "
            "use the embedded MGF fallback or update the adapter."
        ) from exc
    if not isinstance(result, pd.DataFrame) or result.empty:
        return [], []
    mz_column = "mz_values" if "mz_values" in result.columns else "mz"
    intensity_column = "intensity_values" if "intensity_values" in result.columns else "intensity"
    if mz_column not in result.columns or intensity_column not in result.columns:
        return [], []
    grouped = (
        result[[mz_column, intensity_column]]
        .groupby(mz_column, as_index=False)[intensity_column]
        .sum()
        .sort_values(mz_column, kind="stable")
    )
    return (
        [float(v) for v in grouped[mz_column].tolist()],
        [float(v) for v in grouped[intensity_column].tolist()],
    )
