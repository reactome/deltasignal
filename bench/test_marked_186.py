"""Pins for bench/analysis/186/marked_186.py (accuracy with database-routed no-change cases marked)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "analysis" / "186"))
import marked_186 as m  # noqa: E402

REACH = [
    {"pathway": "P", "gene": "G", "direction": "0", "key_output": "a", "expected": "1", "db_v5": "1"},
    {"pathway": "P", "gene": "G", "direction": "2", "key_output": "a", "expected": "1", "db_v5": "1"},
    {"pathway": "P", "gene": "G", "direction": "0", "key_output": "b", "expected": "1", "db_v5": "0"},
    {"pathway": "P", "gene": "H", "direction": "0", "key_output": "a", "expected": "2", "db_v5": "1"},
]
REVIEWED = {("P", "G"): {"ko": "UP", "oe": "DOWN", "status": "proposed"}}


def _cases(preds):
    return {(r["pathway"], r["gene"], r["direction"], r["key_output"]): {"predicted": p, "expected": r["expected"]}
            for r, p in zip(REACH, preds)}


def test_only_no_change_cases_with_a_route_are_marked():
    assert m.marks(REACH) == {("P", "G", "0", "a"), ("P", "G", "2", "a")}


def test_three_scores():
    s = m.score(_cases(["2", "0", "1", "2"]), m.marks(REACH), REVIEWED)
    assert (s["raw"], s["n"]) == (2, 4)                 # the two marked cases are wrong against the raw label
    assert (s["aside"], s["aside_n"]) == (2, 2)         # and leave the set-aside figure
    assert (s["proposed"], s["proposed_moved"]) == (4, 2)   # KO -> UP, OE -> DOWN at the marked readouts
    assert (s["confirmed"], s["confirmed_moved"]) == (2, 0)  # a proposed row moves nothing until confirmed


def test_an_unmarked_readout_keeps_its_label():
    assert m.relabel(("P", "G", "0", "b"), "1", m.marks(REACH), REVIEWED, ("proposed",)) == "1"
