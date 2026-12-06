"""This module attaches ESM-1b scores by residue position and amino acid change.
Join key is the substitution string (eg: K70N) built identically on both sides. Two different DNA variants can share a key, which is intentional: they get the same ESM-b score.
The reference residue in the ESM table is checked against the FIndlay reference residue. A mismatch means the two sources use different isoform numbering, which would silently shift every score by a constant offset.
"""

import pandas as pd
from config import ESM_CSV, FINDLAY_CSV, ESM_MATCHED

def load_esm() -> pd.DataFrame:
    """Read the ESM-1b catalog, drop synonymous rows, keep variant and score."""
    esm = pd.read_csv(ESM_CSV).rename(columns={"score": "esm1b_score"})
    esm = esm[esm["variant"].str[0] != esm["variant"].str[-1]]              # drop the 1863 wt == mt rows
    return esm[["variant", "esm1b_score"]]

def main()-> None:
    findlay = pd.read_csv(FINDLAY_CSV)
    findlay["variant"] = (findlay["aa_ref"] + findlay["aa_pos"].astype(int).astype(str) + findlay["aa_alt"])

    merged = findlay.merge(load_esm(), on="variant", how="left")

    unmatched = int(merged["esm1b_score"].isna().sum())
    print(f"{unmatched} of {len(merged)} variants have no ESM-1b score")
    if unmatched/len(merged) > 0.05:
        raise AssertionError(
            "More than 5% unmatched. CHeck that both sources use isoform P38398 (1863 residues) and that aa_pos is 1-indexed in both."
        )

    merged.to_csv(ESM_MATCHED, index = False)
    print(f"wrote {ESM_MATCHED}")

if __name__ == "__main__":
    main()