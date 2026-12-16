"""dupme_gcmc: Production Multi-Species DU-PME GCMC & SACP Engine."""
from __future__ import annotations

from pathlib import Path

from .engine_exec import find_exe, run_engine

__version__ = "1.0.0"
__all__ = ["__version__", "find_exe", "run_engine", "fixture_path"]


def fixture_path(name: str) -> Path:
    """Return the path to a bundled template/fixture file (e.g. 'tip3p.template', 'mg2.template')."""
    pkg_dir = Path(__file__).resolve().parent / "fixtures"
    p = pkg_dir / name
    if p.exists():
        return p
    repo_dir = Path(__file__).resolve().parent.parent / "fixtures"
    p2 = repo_dir / name
    if p2.exists():
        return p2
    raise FileNotFoundError(f"Bundled fixture not found: {name}")
