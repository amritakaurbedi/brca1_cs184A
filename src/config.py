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

# Inputs
FINDLAY_XLSX = RAW / "findlay_2018.xlsx"
ESM_CSV = RAW / "esm1b_brca1.csv"
STARITA_XLSX = RAW / "starita_2018_hdr.xlsx"
GENOME_FASTA = RAW / "genome" / "Homo_sapiens.GRCh37.dna.primary_assembly.fa"

#Analysis Settings
SEED = 0
TARGET_FPR = 0.05                   # threshold is picked on training folds to hit this
RNA_DEPLETED_CUTOFF = -1.0          # both replicates below this => RNA-depleted
DROP_LABELS = ("intermediate",)
BRCA1_CHROM = "17"

FINDLAY_CSV = PROCESSED / "findlay.csv"
SPLICEAI_CSV = INTERIM / "spliceai.csv"
ESM_MATCHED = INTERIM / "esm_matched.csv"
ANALYSIS_TABLE = PROCESSED / "analysis_table.csv"

FEATURE_SETS = {
    "esm_only": ["esm1b_score"],
    "spliceai_only": ["spliceai_max_delta"],
    "combined": ["esm1b_score", "spliceai_max_delta"],
}