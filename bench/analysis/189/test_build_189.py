"""specs/189: the evidence rule computed from rows (no fixture pins the answer it reasons about)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_189 import clean_evidence  # noqa: E402


def row(k, p, f, v):
    return {"edge_key": k, "pmid": p, "field": f, "value": v}


def test_one_clean_paper_keeps_an_edge_and_a_drug_or_feedback_paper_does_not():
    rows = [row("a", "1", "treatment", "drug"), row("a", "1", "dynamics", "steady"),
            row("a", "2", "treatment", "unknown"), row("a", "2", "dynamics", "steady"),
            row("b", "1", "treatment", "stress"), row("b", "1", "dynamics", "steady"),
            row("c", "1", "treatment", "ligand"), row("c", "1", "dynamics", "feedback"),
            row("d", "1", "treatment", "none"), row("d", "1", "dynamics", "unknown"),
            row("e", "1", "treatment", "ligand"), row("e", "1", "treatment", "drug"), row("e", "1", "dynamics", "steady")]
    assert clean_evidence(rows) == {"a": True, "b": False, "c": False, "d": True, "e": False}


def test_stated_needs_a_clean_paper_that_says_where():
    rows = [row("a", "1", "treatment", "unknown"), row("a", "1", "dynamics", "steady"), row("a", "1", "system", "unknown"),
            row("b", "1", "treatment", "none"), row("b", "1", "dynamics", "steady"), row("b", "1", "system", "in_vitro"),
            row("c", "1", "treatment", "drug"), row("c", "1", "dynamics", "steady"), row("c", "1", "cell_line", "CVCL_0031"),
            row("c", "2", "treatment", "unknown"), row("c", "2", "dynamics", "steady"), row("c", "2", "tissue", "unknown")]
    assert clean_evidence(rows, stated=True) == {"a": False, "b": True, "c": False}
    assert clean_evidence(rows) == {"a": True, "b": True, "c": True}
