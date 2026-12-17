"""Shared configuration for the Python scripts. Import from the repository root."""
import os
import shutil
from pathlib import Path

REPO_ROOT = Path(os.environ.get("KOA_REPO_ROOT", os.getcwd())).resolve()
ROOT = Path(os.environ.get("KOA_DATA_ROOT", str(REPO_ROOT))).resolve()
FIG_ROOT = ROOT / "07_figures_SR"
VINA_BIN = os.environ.get("VINA_BIN") or shutil.which("vina") or "vina"
