"""Read the Findlay supplement, keep missense SNVs, validate coordinates
Writes data/interim/findlay.csv with one row per distinct DNA variant
"""

import pandas as pd
from config import FINDLAY_XLSX, INTERIM, GENOME_FASTA, BRCA1_CHROM

SHEET = 0

# left: name used everywhere downstream, right: header in the spreadsheet
COLUMN_MAP = {
    "chrom": "chromosome",
    "pos": "position (hg19)",
    "ref": "reference",
    "alt": "alt",
    "exon": "exon",
    "consequence": "consequence",
    "aa_pos": "aa_pos",
    "aa_ref": "aa_ref",
    "aa_alt": "aa_alt",
    "function_class": "func.class",
    "rna_rep1": "rna.score.1",
    "rna_rep2": "rna.score.2",
}

def load() -> pd.DataFrame:
    """Read the Findlay supplement and return the columns the pipeline uses.
    Returns a DataFrame renamed to the pipeline's internal column names.
    Raises KeyError if any expected column is absent.
    """
    df = pd.read_excel(FINDLAY_XLSX,sheet_name=SHEET)
    missing = [c for c in COLUMN_MAP.values() if c not in df.columns]
    if missing:
        raise KeyError(
            f"These columns are not in the sheet: {missing}\n"
            f"Actual columns: {list(df.columns)}"
        )
    df = df.rename(columns={v: k for k, v in COLUMN_MAP.items()})
    return df[list(COLUMN_MAP)]

def keep_missense(df:pd.DataFrame) -> pd.DataFrame:
    """Filter to missense SNVs, one row per distinct DNA variant."""
    out = df[df["consequence"].str.lower().str.contains("missense", na=False)].c
    out["chrom"] = out["chrom"].astype(str).str.removeprefix("chr")
    out = out[out["chrom"] == BRCA1_CHROM]
    # one row per distinct DNA change, even when two give the same substitution
    before = len(out)
    out = out.drop_duplicates(subset=["chrom", "pos", "ref", "alt"])
    print(f"missense rows: {before} -> {len(out)} after dropping duplicate coordinates")
    return out

def check_reference_bases(df: pd.DataFrame) -> None:
    """Fail if the coordinates do not match the FASTA assembly"""
    if not GENOME_FASTA.exists():
        print(f"SKIPPING reference check, no FASTA at {GENOME_FASTA}")
        return
    from pyfaidx import Fasta

    genome = Fasta(str(GENOME_FASTA) as_raw = True, sequence_always_upper=True)
    bad = []
    for row in df.itertuples:
        actual = genome[row.chrom][row.pos-1 : row.pos]
        if actual != row.ref:
            bad.append((row.pos, row.ref, actual))
    if bad:
        raise AssertionError(
            f"{len(bad)} variants disagree with the FASTA, e.g. {bad[:5]}. "
            "The assembly is almost certainly wrong."
        )
    print(f"reference base matches the FASTA for all {len(df)} variants")

def main() -> None:
    """Runs the module and writes data/processed/findlay.csv"""
    df = keep_missense(load())
    check_reference_bases(df)
    df["rna_depleted"] = (df["rna_rep1"] < -1.0) & (df["rna_rep2"] < -1.0)
    out = INTERIM / "findlay.csv"
    df.to_csv(out, index=False)
    print(f"wrote {out} ({len(df)} rows)")
    print(df["function_class"].value_counts())

if __name__ == "__main__":
    main()