"""Locate and execute the compiled dupme_gcmc C++17 binary."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any, Tuple

PKG_DIR = Path(__file__).resolve().parent
REPO_ROOT = PKG_DIR.parent


def find_exe() -> Path:
    env = os.environ.get("DUPME_EXE")
    if env:
        p = Path(env)
        if p.exists():
            return p
        raise FileNotFoundError(f"DUPME_EXE does not exist: {p}")

    exe_names = ("dupme_gcmc.exe", "dupme_gcmc") if os.name == "nt" else ("dupme_gcmc", "dupme_gcmc.exe")
    search_dirs = [
        PKG_DIR / "bin",
        REPO_ROOT / "build" / "bin",
        REPO_ROOT / "build_gcc" / "bin",
    ]
    for d in search_dirs:
        for nm in exe_names:
            c = d / nm
            if c.exists():
                return c
    if os.name != "nt":
        native = REPO_ROOT / "build_gcc" / "bin" / "dupme_gcmc_native"
        if native.exists():
            return native

    found = shutil.which("dupme_gcmc")
    if found:
        return Path(found)

    raise FileNotFoundError(
        "dupme_gcmc executable not found. Install via `pip install .` or build with CMake / build_msvc.bat / build_gcc.sh."
    )


def run_engine(subcmd: str, config_path: Path | str | None = None, timeout: int = 3600) -> Tuple[subprocess.CompletedProcess, Any]:
    exe = find_exe()
    cmd = [str(exe), subcmd]
    if config_path is not None:
        cmd.append(str(config_path))
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    data = None
    if proc.stdout.strip():
        try:
            data = json.loads(proc.stdout)
        except json.JSONDecodeError:
            data = None
    return proc, data
