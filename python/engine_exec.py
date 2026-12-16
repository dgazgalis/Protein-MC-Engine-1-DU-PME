"""Compatibility shim for dupme_gcmc.engine_exec."""
from pathlib import Path
import sys

_ROOT = str(Path(__file__).resolve().parent.parent)
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from dupme_gcmc.engine_exec import *  # noqa: F401,F403
