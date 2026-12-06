"""Tests for the two things in evaluate.py that fail silently when wrong."""

import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "src"))

from evaluate import split, threshold_at_fpr, run_loeo

def test_threshold_holds_the_target_fpr():
    """The chosen threshold must not let more than target % of negatives through."""
    rng = np.random.default_rng(0)
    scores = rng.random(1000)
    y = (rng.random(1000) < 0.3).astype(int)
    thr = threshold_at_fpr(scores, y, 0.05)

    negatives = scores[y == 0]
    assert (negatives >= thr).mean() <= 0.05 + 1e-9

def test_threshold_with_no_negatives_does_not_crash():
    scores = np.array([0.1, 0.9])
    y = np.ones(2, dtype=int)
    assert np.isfinite(threshold_at_fpr(scores, y, 0.05))

def test_threshold_with_tiny_target_admits_nothing():
    """target*n < 1 should mean zero false positives, not 'highest negative'."""
    scores = np.array([0.1, 0.2, 0.3, 0.9])
    y = np.array([0 , 0, 0, 1])
    thr = threshold_at_fpr(scores, y, 0.05)
    assert (scores[y == 0] >= thr).sum() == 0

def _fake(n=300, seed=1):
    rng = np.random.default_rng(seed)
    return pd.DataFrame(
        {
            "exon": rng.integers(1,6,n),
            "aa_pos": rng.integers(1, 40, n),
            "esm1b_score": rng.normal(size=n),
            "spliceai_max_delta": rng.random(n),
            "y": rng.integers(0, 2, n),
        }
    )

def test_training_fold_never_shares_a_residue_with_the_test_exon():
    """The whole point of split(): ESM-1b scores a reside, so a shared residue leaks."""
    df = _fake()
    for exon in sorted(df["exon"].unique()):
        train,test = split(df, exon)
        assert not (set(train["aa_pos"]) & set(test["aa_pos"])), f"leak on exon {exon}"

def test_test_exon_is_fully_held_out():
    df = _fake()
    for exon in sorted(df["exon"].unique()):
        train, test = split(df, exon)
        assert exon not in set(train["exon"])
        assert set(test["exon"]) == {exon}
        assert len(test) == int((df["exon"] == exon).sum())

def test_split_drops_rows_only_for_the_two_stated_reasons():
    """Every row is either in test, or excluded for its exon or its residue."""
    df = _fake()
    for exon in sorted(df["exon"].unique()):
        train, test = split(df, exon)
        dropped = df.drop(index=train.index).drop(index=test.index, errors="ignore")
        assert (dropped["aa_pos"].isin(set(test["aa_pos"]))).all()

def test_run_loeo_scores_every_model_and_every_variant_once():
    """Every model scores every variant once; probability stay in [0,1].
    or_rule has no probability, so the range check covers the three probabilistic models only.
    """
    rng = np.random.default_rng(2)
    n = 400
    esm = rng.normal(size=n)
    df = pd.DataFrame(
        {
            "exon": rng.integers(1, 6, n),
            "aa_pos": np.arange(n),                    # unique residues -> no fold emptied
            "esm1b_score": esm,
            "spliceai_max_delta": rng.random(n),
            "y": (esm + rng.normal(scale=0.5, size=n) > 0).astype(int),
        }
    )

    pv = run_loeo(df, verbose=False)

    assert set(pv["model"]) == {"esm_only", "spliceai_only", "combined", "or_rule", "tree"}
    for name, block in pv.groupby("model"):
        assert len(block) == n                          # each variant held out exactly once
    assert set(pv["pred"].unique()) <= {0, 1}
    probs = pv["prob"].dropna()
    assert ((probs >= 0) & (probs <= 1)).all()


def test_predictions_follow_the_fold_threshold():
    """pred must be prob >= threshold, with the threshold from the training fold.
    Skips or_rule, which is a threshold pair rather than a probability model.
    """
    rng = np.random.default_rng(3)
    n = 300
    esm = rng.normal(size=n)
    df = pd.DataFrame(
        {
            "exon": rng.integers(1, 5, n),
            "aa_pos": np.arange(n),
            "esm1b_score": esm,
            "spliceai_max_delta": rng.random(n),
            "y": (esm > 0).astype(int),
        }
    )
    pv = run_loeo(df, verbose=False)
    scored = pv[pv["threshold"].notna()]
    assert (scored["pred"] == (scored["prob"] >= scored["threshold"]).astype(int)).all()

def test_label_map_is_not_inverted():
    """LOF must be the positive class. Inverting this breaks everything silently."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from build_dataset import LABEL_TO_Y
    assert LABEL_TO_Y == {"FUNC": 0, "LOF": 1}