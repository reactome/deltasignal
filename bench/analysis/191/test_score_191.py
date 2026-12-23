"""specs/191: the broken-call split counts only right-to-wrong korkut calls, by pathway and readout kind."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from score_191 import broken_by_kind  # noqa: E402


def test_broken_by_kind():
    base = {("P1", "d", "A"): ("not", "not", 1.0), ("P1", "d", "B_pS1"): ("down", "down", 0.5),
            ("P2", "d", "A"): ("up", "not", 2.0), ("P1", "e", "A"): ("not", "not", 1.0),
            ("P1", "f", "A"): ("not", "not", 1.0)}
    arm = {("P1", "d", "A"): ("up", "not", 99.0),          # broken, total
           ("P1", "d", "B_pS1"): ("not", "down", 1.0),     # broken, phospho
           ("P2", "d", "A"): ("not", "not", 1.0),          # fixed: not counted
           ("P1", "e", "A"): ("not", "not", 1.0)}          # unchanged; ("P1","f","A") left scoring: not counted
    assert broken_by_kind(base, arm, {"A": "total", "B_pS1": "phospho"}) == {"P1 phospho": 1, "P1 total": 1}


if __name__ == "__main__":
    test_broken_by_kind()
    print("ok")
