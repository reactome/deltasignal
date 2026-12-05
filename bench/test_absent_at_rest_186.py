"""Pins for the absent-at-rest table loader (specs/186 amendment 27)."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import benchmark_vs_mpbiopath as bm  # noqa: E402

HEAD = "id\tkind\tpathway\tsubject\tgene\tstatement\tevidence\torigin\tstatus\tmeasured\tadded\n"


def _table(tmp_path, rows):
    p = tmp_path / "annotations.tsv"
    p.write_text(HEAD + "".join("\t".join(r) + "\n" for r in rows))
    return str(p)


def test_usable_rows_are_grouped_by_pathway(tmp_path):
    p = _table(tmp_path, [
        ["C1", "absent_at_rest", "R-HSA-1 Some pathway", "R-HSA-9", "GENEA", "s", "PMC1", "manual-literature", "proposed", "", "d"],
        ["C2", "absent_at_rest", "R-HSA-1 Some pathway", "R-HSA-8", "GENEB", "s", "PMC2", "manual-literature", "adopted", "", "d"],
        ["C3", "absent_at_rest", "R-HSA-2 Other", "R-HSA-7", "GENEC", "s", "PMC3", "manual-literature", "no_action", "", "d"],
        ["C4", "context_dependent", "R-HSA-1 Some pathway", "R-HSA-6", "", "s", "PMC4", "manual-literature", "no_action", "", "d"],
    ])
    assert bm.load_absent_at_rest(p) == {"R-HSA-1": ["GENEA", "GENEB"]}


@pytest.mark.parametrize("bad", [
    ["C1", "absent_at_rest", "R-HSA-1 P", "R-HSA-9", "", "s", "PMC1", "m", "proposed", "", "d"],        # no gene
    ["C1", "absent_at_rest", "R-HSA-1 P", "R-HSA-9", "GENEA", "s", "", "m", "proposed", "", "d"],       # no evidence
    ["C1", "absent_at_rest", "Some pathway", "R-HSA-9", "GENEA", "s", "PMC1", "m", "proposed", "", "d"],  # no id
])
def test_a_row_without_gene_pathway_id_or_evidence_is_refused(tmp_path, bad):
    with pytest.raises(SystemExit):
        bm.load_absent_at_rest(_table(tmp_path, [bad]))


def test_the_shipped_table_loads_and_names_p14_arf_in_tp53():
    # the shipped table must always load (every usable row has a pathway id, a gene and evidence);
    # p14-ARF in the TP53 pathway is the worked example the option was built on and stays listed
    table = Path(__file__).resolve().parents[1] / "curation" / "annotations.tsv"
    loaded = bm.load_absent_at_rest(str(table))
    assert "CDKN2A" in loaded.get("R-HSA-3700989", [])
    assert all(genes == sorted(set(genes)) and genes for genes in loaded.values())
