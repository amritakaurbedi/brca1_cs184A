"""Two case studies that make mechanism visible.
Both read the cross-validated predictions rather than refitting, so the numbers here are the same ones reported in model_summary.csv.

Outputs, under results/tables/:
    conflicting_substitutions.csv       DNA variants sharing a substitution but not a label
    cross_assay_lof.csv                 overlapping LOF variants, split by the cDNA assay
"""

import pandas as pd
from config import TABLES

KEY = ["chrom", "pos", "ref", "alt"]
INFO = ["variant", "exon", "y", "esm1b_score", "spliceai_max_delta", "rna_depleted", "starita_countdepleted"]

def wide_predictions(pv: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per DNA variant, with each model's prediction as its own column.
    Pass a predictions frame to use the caller's own cross-validation output;
    omit it to load the committed loeo_predictions.csv.
    """
    if pv is None:
        pv = pd.read_csv(TABLES / "loeo_predictions.csv")
    wide = pv.pivot_table(index = KEY, columns="model", values="pred")
    wide.columns = [f"pred_{c}" for c in wide.columns]
    info = pv.drop_duplicates(KEY).set_index(KEY)[INFO]
    return wide.join(info).reset_index()


def conflicting_substitutions(df: pd.DataFrame) -> pd.DataFrame:
    """Substitutions whose DNA variants disagree on the functional label.

    ESM-1b gives every member of such a group the same score, so the protein
    model cannot separate them even in principle. Any separation has to come
    from somewhere else.
    """
    n_labels = df.groupby("variant")["y"].nunique()
    conflicted = n_labels[n_labels > 1].index
    out = df[df["variant"].isin(conflicted)].copy()
    return out.sort_values(["variant", "y"])

def cross_assay(df: pd.DataFrame) -> pd.DataFrame:
    """LOF variants that overlap Starita, split by whether they fail from cDNA.

    Starita expresses BRCA1 from cDNA, which has no introns, so splicing cannot
    affect it. A variant that is LOF in Findlay's genomic assay but NOT depleted
    from cDNA has a mechanism the protein sequence does not explain.
    """
    lof = df[(df["y"] == 1) & df["starita_countdepleted"].notna()].copy()
    lof["cdna_functional"] = lof["starita_countdepleted"] <= 1
    return lof.sort_values(["cdna_functional", "spliceai_max_delta"], ascending=[False, False])


def main() -> None:
    df = wide_predictions()
    conf = conflicting_substitutions(df)
    conf.to_csv(TABLES / "conflicting_substitutions.csv" , index=False)
    print(f"{conf['variant'].nunique()} substitutions with conflicting labels ({len(conf)} DNA variants)\n")
    cols = ["variant", "ref", "alt", "y", "esm1b_score", "spliceai_max_delta",
            "rna_depleted", "pred_esm_only", "pred_spliceai_only",
            "pred_combined", "pred_or_rule"]
    print(conf[cols].to_string(index=False))

    ca = cross_assay(df)
    ca.to_csv(TABLES / "cross_assay_lof.csv", index=False)
    print(f"\n{len(ca)} LOF variants overlap the Starita assay")
    print(ca.groupby("cdna_functional")[["spliceai_max_delta", "esm1b_score"]].agg(["size", "mean"]).round(3).to_string())
    print("\nLOF in the genomic assay, functional from cDNA:")
    cols2 = ["variant", "exon", "starita_countdepleted", "spliceai_max_delta",
             "esm1b_score", "rna_depleted", "pred_esm_only", "pred_combined",
             "pred_or_rule"]
    print(ca[ca["cdna_functional"]][cols2].to_string(index=False))

if __name__ == "__main__":
    main()