"""Compatibility CLI/module shim for dupme_gcmc.prep_system."""
from pathlib import Path
import sys

_ROOT = str(Path(__file__).resolve().parent.parent)
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from dupme_gcmc.prep_system import *  # noqa: F401,F403
from dupme_gcmc.prep_system import main

if __name__ == "__main__":
    main()
