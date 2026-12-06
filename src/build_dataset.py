"""Joins everything into one analysis table, defines the binary label
Output: data/processed/analysis_table.csv, one row per distinct DNA variant
Model features:
esm1b_score         from the ESM1-b catalog, matched by substitution
spliceai_max_delta  max of the four SpliceAI deltas, matched by coordinate
y                   1 = LOF, o = FUNC
"""

import pandas as pd
from config import ESM_MATCHED, SPLICEAI_CSV, STARITA_TSV, DROP_LABELS, FEATURE_SETS, ANALYSIS_TABLE

LABEL_TO_Y = {"FUNC": 1, "LOF": 0}

STARITA_COLUMN_MAP = {
    "aa_pos": "position",
    "aa_ref": "wt_aa",
    "aa_alt": "mut_aa",
    "starita_score": "hdr_score"
}

def load_starita() -> pd.DataFrame:
    """Read the Starita Table 37: countDepleted (0-4) per amino-acid substitutio. High = LOF"""
    if not STARITA_TSV.exists():
        print(f"no Starita file; cross-assay columns will be empty")
        return pd.DataFrame(columns=["variant", "starita_countpass", "starita_countdepleted"])
    s = pd.read_csv(STARITA_TSV, sep="\t")
    s = s[(s["mut_type"] == "missense") & s["variantID"].notna()]
    s = s.rename(columns={"variantID" : "variant",
                          "countPass" : "starita_countpass",
                          "countDepleted" : "starita_countdepleted"
                          })
    return s[["variant", "starita_countpass", "starita_countdepleted"]].drop_duplicates("variant")

def main() -> None:
    esm = pd.read_csv(ESM_MATCHED)
    splice = pd.read_csv(SPLICEAI_CSV)

    df = esm.merge(
        splice[["chrom", "pos", "ref", "alt", "spliceai_max_delta"]],
        on=["chrom", "pos", "ref", "alt"],
        how="left",
    )
    if len(df) != len(esm):
        raise AssertionError(f"join changed the row count: {len(esm)} -> {len(df)}")
    print(f"{int(df['spliceai_max_delta'].isna().sum())} variants have no SpliceAI score")

    starita = load_starita()
    if len(starita):
        df = df.merge(starita, on=["aa_pos", "aa_ref", "aa_alt"], how = "left")
        print(f"{int(df['starita_score'].notna().sum())} variants overlap the Starita assay")
    else:
        df["starita_score"] = pd.NA

    before = len(df)
    df = df[~df["function_class"].isin(DROP_LABELS)].copy()
    print(f"dropped {before - len(df)} intermediate variants; {len(df)} remain")

    df["y"] = df["function_class"].map(LABEL_TO_Y)
    if df["y"].isna().any():
        bad = sorted(df.loc[df["y"].isna(), "function_class"].unique())
        raise AssertionError(f"unmapped labels: {bad}")
    df["y"] = df["y"].astype(int)

    needed = sorted({c for cols in FEATURE_SETS.values() for c in cols})
    before = len(df)
    df = df.dropna(subset=needed)
    print(f"dropped {before - len(df)} rows missing a feature; {len(df)} remain")

    df.to_csv(ANALYSIS_TABLE, index=False)
    print(f"wrote {ANALYSIS_TABLE} ({len(df)} rows)")
    print(df.groupby("exon")["y"].agg(n="size", lof="sum").to_string())

if __name__ == "__main__":
    main()