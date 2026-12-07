"""Secondary analyses: how sensitive are the results to the operating point, and are the between-model differences larger than sampling noise?

Outputs, under results/tables/:
    fpr_sweep.csv       recall and observed FPR for every model at every budget
    model_cis.csv       recall with exon clustered 95% CIs, overall and in the RNA-depleted subgroup
    paired_diffs.csv    each model minus esm_only, with CIs
"""

import numpy as np
import pandas as pd
from config import ANALYSIS_TABLE, TABLES, SEED, TARGET_FPR
from evaluate import run_loeo, summarize

BUDGETS = (0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30)
N_BOOT = 2000
REFERENCE = "esm_only"
RNA_CUTOFFS = (-0.5, -1.0, -1.5, -2.0)

def fpr_sweep(df:pd.DataFrame, budgets = BUDGETS) -> pd.DataFrame:
    """Re-run the whole evaluation at each false-positive budget."""
    rows = []
    for t in budgets:
        s = summarize(run_loeo(df, verbose=False, target_fpr=t)).set_index("model")
        for m in s.index:
            rows.append({"target_fpr": t, "model": m, "recall": s.loc[m, "recall"],
                         "observed_fpr": s.loc[m, "fpr"], "precision": s.loc[m, "precision"],
                         "tp": s.loc[m, "tp"], "fp": s.loc[m,"fp"], "fn": s.loc[m, "fn"]})
    return pd.DataFrame(rows)

def _recall_by_model(rows: pd.DataFrame) -> pd.Series:
    lof = rows[rows["y"] == 1]
    return lof.groupby("model")["pred"].mean()

def clustered_bootstrap(pv:pd.DataFrame, n_boot: int = N_BOOT, seed: int = SEED) -> pd.DataFrame:
    """Resample exons with replacement not variants."""
    rng = np.random.default_rng(seed)
    exons = pv["exon"].unique()
    by_exon = {e: pv[pv["exon"] == e] for e in exons}
    draws = []
    for _ in range(n_boot):
        pick = rng.choice(exons, size=len(exons), replace=True)
        draws.append(_recall_by_model(pd.concat([by_exon[e] for e in pick])))
    return pd.DataFrame(draws)

def cis(pv: pd.DataFrame, label: str) -> pd.DataFrame:
    """Point estimate and percentile CI for each model's recall."""
    point = _recall_by_model(pv)
    boot = clustered_bootstrap(pv)
    out = []
    for m in point.index:
        lo, hi = np.percentile(boot[m].dropna(), [2.5, 97.5])
        out.append({"subset": label, "model": m, "recall": point[m],
                    "ci_low": lo, "ci_high": hi})
    return pd.DataFrame(out)

def paired_diffs(pv: pd.DataFrame, label: str,
                 reference: str = REFERENCE) -> pd.DataFrame:
    """Each model's recall minus the reference model's, on the same resamples."""
    point = _recall_by_model(pv)
    boot = clustered_bootstrap(pv)
    out = []
    for m in point.index:
        if m == reference:
            continue
        d = (boot[m] - boot[reference]).dropna()
        lo, hi = np.percentile(d, [2.5, 97.5])
        out.append({"subset": label, "model": m, "reference": reference,
                    "difference": point[m] - point[reference],
                    "ci_low": lo, "ci_high": hi,
                    "excludes_zero": bool(lo > 0 or hi < 0)})
    return pd.DataFrame(out)

def rna_cutoff_sensitivity(pv: pd.DataFrame, cutoffs=RNA_CUTOFFS) -> pd.DataFrame:
    """Does the subgroup result survive a different RNA-depletion threshold?"""
    out = []
    for c in cutoffs:
        depleted = (
            (pv["rna_rep1"] < c) & (pv["rna_rep2"] < c) & pv["rna_measured"]
        )
        sub = pv[depleted & (pv["y"] == 1)]
        n_variants = sub[
            ["chrom", "pos", "ref", "alt"]
            ].drop_duplicates().shape[0]
        n_exons = sub["exon"].nunique()
        if n_variants < 5 or n_exons < 3:
            print(f"  cutoff {c}: only {n_variants} variants in {n_exons} exons, skipping")
            continue
        block = paired_diffs(sub, f"rna_cutoff_{c}")
        block["cutoff"] = c
        block["n_variants"] = n_variants
        block["n_exons"] = n_exons
        out.append(block)
    return pd.concat(out, ignore_index=True)

def paired_diffs_by_budget(df: pd.DataFrame, budgets=BUDGETS) -> pd.DataFrame:
    """Paired differences vs ESM-1b at every false-positive budget."""
    out = []
    for t in budgets:
        block = paired_diffs(run_loeo(df, verbose=False, target_fpr=t), f"fpr_{t}")
        block["target_fpr"] = t
        out.append(block)
    return pd.concat(out, ignore_index=True)

def main() -> None:
    df = pd.read_csv(ANALYSIS_TABLE)

    sweep = fpr_sweep(df)
    sweep.to_csv(TABLES / "fpr_sweep.csv", index=False)
    print("recall by target FPR")
    print(sweep.pivot(index="target_fpr", columns="model", values="recall").round(3).to_string())

    pv = run_loeo(df, verbose=False, target_fpr=TARGET_FPR)
    depleted = pv[(pv["y"] == 1) & pv["rna_measured"] & pv["rna_depleted"]]

    ci = pd.concat([cis(pv, "all"), cis(depleted, "rna_depleted")], ignore_index=True)
    ci.to_csv(TABLES / "model_cis.csv", index=False)

    pd_ = pd.concat([paired_diffs(pv, "all"),
                     paired_diffs(depleted, "rna_depleted")], ignore_index=True)
    pd_.to_csv(TABLES / "paired_diffs.csv", index=False)

    sens = rna_cutoff_sensitivity(pv)
    sens.to_csv(TABLES / "rna_cutoff_sensitivity.csv", index=False)
    print("\nRNA-depletion cutoff sensitivity")
    cols = ["cutoff", "n_variants", "model", "difference", "ci_low", "ci_high", "excludes_zero"]
    print(sens[cols].round(3).to_string(index=False))

    print(f"\nrecall with exon-clustered 95% CI (target FPR {TARGET_FPR:.0%})")
    print(ci.round(3).to_string(index=False))
    print(f"\npaired difference vs {REFERENCE}")
    print(pd_.round(3).to_string(index=False))

    by_budget = paired_diffs_by_budget(df)
    by_budget.to_csv(TABLES / "paired_diffs_by_budget.csv", index=False)
    print("\nsignificant differences by budget")
    print(by_budget[by_budget["excludes_zero"]][
        ["target_fpr", "model", "difference"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()