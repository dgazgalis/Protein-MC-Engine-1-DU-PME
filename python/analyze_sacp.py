"""Compatibility CLI/module shim for dupme_gcmc.analyze_sacp."""
from pathlib import Path
import sys

_ROOT = str(Path(__file__).resolve().parent.parent)
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from dupme_gcmc.analyze_sacp import *  # noqa: F401,F403
from dupme_gcmc.analyze_sacp import main

if __name__ == "__main__":
    main()
