"""GUI layer of JenTrace.

The core modules import each other as ``core.<module>``, so the folder that
contains ``core`` must be on ``sys.path``. The GUI uses the same ``core.``
prefix: importing ``JenTrace.core.opt_sfc`` as well would create a second,
incompatible copy of every surface class.
"""
import sys
from pathlib import Path

_PACKAGE_DIR = str(Path(__file__).resolve().parents[1])
if _PACKAGE_DIR not in sys.path:
    sys.path.insert(0, _PACKAGE_DIR)
