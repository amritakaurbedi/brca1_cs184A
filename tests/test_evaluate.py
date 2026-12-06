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



def test_label_map_is_not_inverted():
    """LOF must be the positive class. Inverting this breaks everything silently."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from build_dataset import LABEL_TO_Y
    assert LABEL_TO_Y == {"FUNC": 0, "LOF": 1}