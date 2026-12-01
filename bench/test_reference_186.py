"""Pins for the resting-state reference (specs/186 amendments 19-20)."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import benchmark_vs_mpbiopath as bm  # noqa: E402


def test_one_reference_is_used_as_it_is():
    # TP53-MDM2: the loop rests at 2.16x, a knockout reads 3.14x -> 1.45x against the resting state
    assert bm.reference_fold(0.0314, [0.0216]) == pytest.approx(3.14 / 2.16)


def test_two_references_that_agree_give_their_mean():
    assert bm.reference_fold(0.0187, [0.0216, 0.0216]) == pytest.approx(1.87 / 2.16)
    assert bm.reference_fold(0.02, [0.0100, 0.0104]) == pytest.approx(0.02 / 0.0102)


def test_two_references_that_disagree_keep_the_baseline():
    # PIP3: 1% down rails at 0.169x and 1% up at 83.5x -> a switch around the baseline, no reference
    assert bm.reference_fold(0.00169, [0.00169, 0.835]) is None
    # just outside the agreement band
    assert bm.reference_fold(0.01, [0.0100, 0.0106]) is None


def test_no_reference_or_an_empty_one_keeps_the_baseline():
    assert bm.reference_fold(0.01, []) is None
    assert bm.reference_fold(0.01, [0.0]) is None
    assert bm.reference_fold(0.01, [0.0, 0.0]) is None


def test_doses_follow_the_mode(monkeypatch):
    monkeypatch.setattr(bm, "REFERENCE", "baseline")
    assert bm.reference_doses(True) == []
    monkeypatch.setattr(bm, "REFERENCE", "nudge")
    assert bm.reference_doses(True) == [0.99] and bm.reference_doses(False) == [1.01]
    monkeypatch.setattr(bm, "REFERENCE", "resting")
    assert bm.reference_doses(True) == [0.99, 1.01] == bm.reference_doses(False)
