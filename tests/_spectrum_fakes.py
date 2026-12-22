"""Test helper: serve fake spectra to the batch tools without a spectrum file."""

from __future__ import annotations


def patch_spectrum_loader(monkeypatch, loader):
    """Serve spectra from `loader(path, **lookup)` both through load_spectrum_from_table and through the
    SpectrumTableIndex the batch tools build once per call (#241), without reading a spectrum file."""
    from proteomics_mcp.tools import workflows

    class _Index:
        def __init__(self, path):
            self.path = path

        def lookup(self, **kwargs):
            return loader(self.path, **kwargs)

    monkeypatch.setattr(workflows, "load_spectrum_from_table", loader)
    monkeypatch.setattr(workflows, "SpectrumTableIndex", _Index)
