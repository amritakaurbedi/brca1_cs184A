"""Leave-one-exon-out evaluation of the three logistic regression models.
Outputs, all under results/tables/:
loeo_predictions.csv            one row per (model, held-out variant)
model_summary.csv               pooled recall / FPR / precision per model
per_exon_summary.csv            the same, per held-out exon
recall_by_rna.csv               recall among LOF variants, split by RNA depletion
recovered_by_combined.csv       LOF variants the combined model catches and ESM misses
"""

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from config import ANALYSIS_TABLE, TABLES, SEED, TARGET_FPR, FEATURE_SETS

def split(df: pd.DataFrame, exon:int)-> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (train,test) for one held-out exon.
    Training excludes the exon itself and every variant sharing a residue position with it. 
    """

    test = df[df["exon"] == exon]
    train = df[(df["exon"] != exon) & (~df["aa_pos"].isin(set(test["aa_pos"])))]
    return train, test

def fit(train: pd.DataFrame, features: list[str]):
    """Standardize then for logistic regression. Same model type for all feature sets."""
    model = make_pipeline(
        StandardScaler(),
        LogisticRegression(max_iter=1000, random_state=SEED),
    )
    model.fit(train[features], train["y"])
    return model

def threshold_at_fpr(scores: np.ndarray, y: np.ndarray, target:float) -> float:
    """Lowest threshold whose false-positive rate on these rows is <= target.
    Sorts the negatives descending and cuts just above the k-th highest, where k = floor(target * n_negatives).
    Called only on training-fold rows.
    """
    negatives = np.sort(scores[y==0])[::-1]
    if len(negatives) == 0:
        return 0.5
    k = int(np.floor(target * len(negatives)))
    if k == 0:
        return float(negatives[0]) + 1e-12
    return float(negatives[k-1]) + 1e-12

def run_loeo(df : pd.DataFrame, verbose: bool = True) -> pd.DataFrame:
    """Leave-one-exon-out for every feature set.
    Returns one row per (model, held-out variant) carrying prob, pred, and the threshold that was chosen on that fold's training data.
    """
    blocks = []
    for name, features in FEATURE_SETS.items():
        for exon in sorted(df["exon"].unique()):
            train, test = split(df, exon)
            if train["y"].nunique() < 2 or len(test) == 0:
                if verbose:
                    print(f"skipping exon {exon} for {name}: training fold has one class")
                continue

            model = fit(train, features)
            thr = threshold_at_fpr(
                model.predict_proba(train[features])[:, 1],
                train["y"].to_numpy(),
                TARGET_FPR,
            )
            block = test.copy()
            block["model"] = name
            block["threshold"] = thr
            block["prob"] = model.predict_proba(test[features])[:, 1]
            block["pred"] = (block["prob"] >= thr).astype(int)
            blocks.append(block)
    return pd.concat(blocks,ignore_index=True)

def _counts(d:pd.DataFrame) -> pd.Series:
    """Confusion counts and rates for one group of held-out predictions.
    Helper for summarize() and summarize_per_exon()
    """
    tp = int(((d["pred"] == 1) & (d["y"] == 1)).sum())
    fp = int(((d["pred"] == 1) & (d["y"] == 0)).sum())
    fn = int(((d["pred"] == 0) & (d["y"] == 1)).sum())
    tn = int(((d["pred"] == 0) & (d["y"] == 0)).sum())
    return pd.Series(
        {
            "n": len(d), "tp" : tp, "fp": fp, "fn": fn, "tn": tn,
            "recall": tp/ (tp + fn) if (tp+fn) else np.nan,
            "fpr": fp / (fp + tn) if (fp + tn) else np.nan,
            "precision" : tp / (tp + fp) if (tp + fp) else np.nan
        }
    )

def summarize(pv: pd.DataFrame) -> pd.DataFrame:
    """Pooled confusion counts and rates per model, over all held-out exons"""
    return pv.groupby("model").apply(_counts, include_groups = False).reset_index()

def summarize_per_exon(pv: pd.DataFrame) -> pd.DataFrame:
    """Same, broken-out by held-out exon. Folds are very uneven so report both"""
    return pv.groupby(["model", "exon"]).apply(_counts, include_groups = False).reset_index()

def recall_by_rna(pv:pd.DataFrame) -> pd.DataFrame:
    """Recall among LOF variants, split by RNA depletion.
    Variants with no RNA measurements are excluded rather than counted as intact.
    """
    lof = pv[(pv["y"] == 1) &pv["rna_measured"]]
    return (
        lof.groupby(["model", "rna_depleted"]).apply(lambda d: pd.Series({"n": len(d), "recall": d["pred"].mean()}),include_groups = False).reset_index()
    )

def recovered_by_combined(pv:pd.DataFrame) -> pd.DataFrame:
    """LOF variants the combined model catches that ESM-1b alone misses."""
    key = ["chrom", "pos", "ref", "alt"]
    wide = pv.pivot_table(index = key, columns="model", values="pred")
    if not {"esm_only", "combined"} <= set(wide.columns):
        return pd.DataFrame()
    info = pv.drop_duplicates(key).set_index(key)[
        ["variant", "exon", "y", "esm1b_score", "spliceai_max_delta", "rna_depleted"]
    ]
    out = wide.join(info)
    return out[(out["esm_only"] == 0) & (out["combined"] == 1) & (out["y"] == 1)].reset_index()

def main() -> None:
    df = pd.read_csv(ANALYSIS_TABLE)
    print(f"{len(df)} variants, {int(df['y'].sum())} LOF, {len(df) - int(df['y'].sum())} FUNC")

    pv = run_loeo(df)
    pv.to_csv(TABLES / "loeo_predictions.csv", index=False)

    summary = summarize(pv)
    summary.to_csv(TABLES / "model_summary.csv", index=False)
    summarize_per_exon(pv).to_csv(TABLES / "per_exon_summary.csv", index=False)
    recall_by_rna(pv).to_csv(TABLES / "recall_by_rna.csv", index=False)

    rec = recovered_by_combined(pv)
    rec.to_csv(TABLES / "recovered_by_combined.csv", index=False)

    print()
    print(summary.round(3).to_string(index=False))
    print(f"\ncombined recovers {len(rec)} true LOF variants that esm_only misses")
    print()
    print(recall_by_rna(pv).round(3).to_string(index=False))

if __name__ == "__main__":
    main()