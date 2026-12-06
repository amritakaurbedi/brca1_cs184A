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
from sklearn.tree import DecisionTreeClassifier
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

def threshold_at_fpr_low(scores: np.ndarray, y: np.ndarray, target: float) -> float:
    """Mirror of threshold_at_fpr for a feature where LOW values mean LOF.
    More negative ESM-1b score means more likely damaging.
    """
    negatives = np.sort(scores[y == 0])
    if len(negatives) == 0:
        return -np.inf
    k = int(np.floor(target * len(negatives)))
    if k == 0:
        return float(negatives[0]) - 1e-12
    return float(negatives[k-1]) - 1e-12

def fit_or_rule(train: pd.DataFrame, target_fpr: float, alphas=(0.0, 0.25, 0.5, 0.75, 1.0)) -> tuple[float, float, float]:
    """Calibrate two independent thresholds whose union holds the FPR budget.
    A variant is flaggedif ESM-1b is low enough or SpliceAI is high enough. alpha is the share of the FPR budget given to ESM-1b; the rest goes to SpliceAI.
    Because the union of two events is at most the sum of their probabilities, any split satisfies the overall budget by construction.

    alpha is chosen to maximize recall on the training fold. alpha = 1.0 gives the whole budget to ESM-1b and so reproduces esm_only; including it means
    a degenerated winner is visible rather than hidden.

    Returns (alpha, esm_threshold, spliceai_threshold)
    """

    y = train["y"].to_numpy()
    esm = train["esm1b_score"].to_numpy()
    spl = train["spliceai_max_delta"].to_numpy()

    best = None

    for a in alphas:
        t_esm = threshold_at_fpr_low(esm, y, a * target_fpr)
        t_spl = threshold_at_fpr(spl, y, (1 - a) * target_fpr)
        pred = (esm <= t_esm) | (spl >= t_spl)
        fpr = pred[y == 0].mean() if (y == 0).any() else 0.0
        recall = pred[y == 1].mean() if (y == 1).any() else 0.0
        if fpr <= target_fpr + 1e-12 and (best is None or recall > best[0]):
            best = (recall, a, t_esm, t_spl)
    return best[1], best[2], best[3]

def fit_tree(train: pd.DataFrame, features: list[str]):
    """Shallow decision tree on both scores.
    Depth and leaf size are fixed a priori rather than tuned so no hyperparameter is ever chosen using held-out data. Depth 3 over two features allows up
    to eight regions.
    No scaler: trees split on thresholds and are invariant to monotone rescaling.
    """
    model = DecisionTreeClassifier(
        max_depth=3,
        min_samples_leaf= 20,           # keeps leaves from forming around a handful of variants
        random_state=SEED,
    )
    model.fit(train[features], train["y"])
    return model

OR_RULE = "or_rule"
TREE = "tree"

def run_loeo(df : pd.DataFrame, verbose: bool = True, target_fpr: float = TARGET_FPR) -> pd.DataFrame:
    """Leave-one-exon-out for every feature set.
    Returns one row per (model, held-out variant) carrying prob, pred, and the threshold that was chosen on that fold's training data.
    """
    blocks = []
    for name in list(FEATURE_SETS) + [OR_RULE, TREE]:
        features = FEATURE_SETS.get(name, FEATURE_SETS["combined"])
        for exon in sorted(df["exon"].unique()):
            train, test = split(df, exon)
            if train["y"].nunique() < 2 or len(test) == 0:
                if verbose:
                    print(f"skipping exon {exon} for {name}: training fold has one class")
                continue

            block = test.copy()
            block["model"] = name

            if name == OR_RULE:
                alpha, t_esm, t_spl = fit_or_rule(train, target_fpr)
                block["pred"] = (
                    (test["esm1b_score"] <= t_esm)
                    | (test["spliceai_max_delta"] >= t_spl)
                ).astype(int)
                block["prob"] = np.nan        # a rule has no probability
                block["threshold"] = np.nan
                block["or_alpha"] = alpha
                block["or_t_esm"] = t_esm
                block["or_t_spliceai"] = t_spl
            else:
                model = fit_tree(train, features) if name == TREE else fit(train, features)
                thr = threshold_at_fpr(
                    model.predict_proba(train[features])[:, 1],
                    train["y"].to_numpy(),
                    target_fpr,
                )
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
    Variants with no RNA measurements are excluded rather than counted as non-depleted.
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