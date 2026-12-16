"""Compatibility shim for dupme_gcmc.builtin_params."""
from pathlib import Path
import sys

_ROOT = str(Path(__file__).resolve().parent.parent)
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from dupme_gcmc.builtin_params import *  # noqa: F401,F403
from dupme_gcmc.builtin_params import _unit_vec  # noqa: F401
