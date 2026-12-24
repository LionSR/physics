"""Folders of the package."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RAW = DATA / "raw"  # downloaded shots, not part of the package
BUILD = ROOT / "code" / "cpp" / "build"
GENERATED = ROOT / "code" / "figure-reproduction" / "generated"
