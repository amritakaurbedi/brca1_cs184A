"""This module attaches ESM-1b scores by residue position and amino acid change.
Join key is (aa_pos, aa_ref, aa_alt). Two different DNA variants can share a key, which is intentional: they get the same ESM-b score.
The reference residue in the ESM table is checked against the FIndlay reference residue. A mismatch means the two sources use different isoform numbering, which would silently shift every score by a constant offset.
"""

import pandas as pd
from config import ESM_CSV, INTERIM

ESM_COLUMN_MAP = {
    "aa_pos": "pos",
    "aa_ref": "wt",
    "aa_alt": "mt",
    "esm1b_score": "esm_score",
}

def main()-> None:
    findlay = pd.read_csv(INTERIM/"findlay.csv")
    esm = pd.read_csv(ESM_CSV).rename(
        columns={v: k for k, v in ESM_COLUMN_MAP.items()}
    )[list(ESM_COLUMN_MAP)]

    merged = findlay.merge(esm, on=["aa_pos", "aa_ref", "aa_alt"], how="left")

    unmatched = merged["esm1b_score"].isna().sum()
    print(f"{unmatched} of {len(merged)} variants have no ESM-1b score")
    if unmatched/len(merged) > 0.05:
        raise AssertionError(
            "More than 5% unmatched. CHeck that both sources use the same BRCA1 isoform and that aa_pos is 1-indexed in both."
        )

    # A residue position should always carry the same reference residue
    conflicts = (
        merged.groupby("aa_pos")["aa_ref"].nunique().loc[lambda s:s>1]
    )
    if len(conflicts):
        raise AssertionError(f"Residue positions with two reference residues: {list(conflicts.index)}")

    out = INTERIM / "esm_matched.csv"
    merged.to_csv(out, index = False)
    print(f"wrote {out}")

    if __name__ == "__main__":
        main()