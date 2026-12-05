"""Paths and constants needed for this project. Every other module imports from here"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
INTERIM = ROOT / "data" / "interim"
PROCESSED = ROOT / "data" / "processed"
FIGURES = ROOT / "results" / "figures"
TABLES = ROOT / "results" / "tables"

for d in (INTERIM, PROCESSED, FIGURES, TABLES):
    d.mkdir(parents=True, exist_ok=True)
