"""CLI wrapper exposing the compiled dupme_gcmc C++ binary as `dupme-gcmc`."""
from __future__ import annotations

import subprocess
import sys

from .engine_exec import find_exe


def main() -> int:
    exe = find_exe()
    proc = subprocess.run([str(exe), *sys.argv[1:]])
    return int(proc.returncode)


if __name__ == "__main__":
    raise SystemExit(main())
