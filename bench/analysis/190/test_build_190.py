"""specs/190: the arm predicates keep what the registration says they keep."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_190 import DROP  # noqa: E402

ROWS = [
    {"dynamics": "steady", "placement": "literature_node"},
    {"dynamics": "unknown", "placement": "modification:phosphorylation"},
    {"dynamics": "steady", "placement": "amount_kept"},
    {"dynamics": "feedback", "placement": "literature_node"},
    {"dynamics": "adaptation", "placement": "amount_kept"},
]


def kept(arm):
    return [i for i, r in enumerate(ROWS) if not DROP[arm](r)]


def test_arms_keep_what_is_registered():
    assert kept("without") == []
    assert kept("placed") == [0, 1, 2, 3, 4]
    assert kept("placed_steady") == [0, 1, 2]
    assert kept("activity_only") == [0, 1]


def test_each_arm_is_a_subset_of_the_one_before():
    order = ["placed", "placed_steady", "activity_only", "without"]
    for a, b in zip(order, order[1:]):
        assert set(kept(b)) <= set(kept(a))
