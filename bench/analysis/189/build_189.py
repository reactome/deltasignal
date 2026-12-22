#!/usr/bin/env python3
"""specs/189: catalog builds from the literature source's context-annotated delivery (three pathways).

  all          the delivery as given;
  without      every literature row removed: the curated base;
  steady       literature rows whose edge is marked `feedback` or `adaptation` removed;
  unperturbed  as `steady`, and an edge is kept only if at least one of its evidence items (one paper) names no
               drug, stress or other treatment (treatment `none`, `unknown` or `ligand` only) and is itself
               `steady` or `unknown` in dynamics;
  stated       as `unperturbed`, and that evidence item must also state where it was seen (a cell line, cell type,
               tissue or system other than `unknown`): an edge whose only clean evidence names nothing is dropped.

Usage: build_189.py DELIVERY_NETWORKS_DIR BUILDS_ROOT ARM [ARM ...]   (refuses to overwrite a build)
       build_189.py DELIVERY_NETWORKS_DIR --count                     (rows each arm keeps; builds nothing)
"""
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "187"))
from build_187 import PATHWAYS, strip  # noqa: E402

OFF_STATE = {"feedback", "adaptation"}
PERTURBING = {"drug", "stress", "other"}


WHERE = ("cell_line", "cell_type", "tissue", "system")


def clean_evidence(context_rows, stated=False):
    """edge_key -> True when some paper's evidence for it names no perturbing treatment and no off-state dynamics
    (and, with `stated`, says where it was seen)."""
    per = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
    for r in context_rows:
        per[r["edge_key"]][r["pmid"]][r["field"]].add(r["value"])

    def ok(f):
        if (f["treatment"] & PERTURBING) or (f["dynamics"] & OFF_STATE):
            return False
        return not stated or any(f[w] - {"unknown"} for w in WHERE)
    return {k: any(ok(f) for f in papers.values()) for k, papers in per.items()}


def droppers(src):
    rows = list(csv.DictReader(open(src / "literature_context.csv")))
    clean, named = clean_evidence(rows), clean_evidence(rows, stated=True)
    steady = lambda r: r["dynamics"] in OFF_STATE                                     # noqa: E731
    return {"all": lambda r: False, "without": lambda r: True, "steady": steady,
            "unperturbed": lambda r: steady(r) or not clean.get(r["edge_key"], False),
            "stated": lambda r: steady(r) or not named.get(r["edge_key"], False)}


def main(argv):
    delivery = Path(argv[0])
    if argv[1] == "--count":
        for p in PATHWAYS:
            lit = list(csv.DictReader(open(delivery / p / "literature_origin.csv")))
            d = droppers(delivery / p)
            print(p, len(lit), {a: sum(not f(r) for r in lit) for a, f in d.items()})
        return
    builds = Path(argv[1])
    for arm in argv[2:]:
        out = builds / f"20261222-lit-033-{arm}"
        if out.exists():
            raise SystemExit(f"{out} exists; this script does not overwrite a build")
        out.mkdir()
        report = {p: strip(delivery / p, out / p, droppers(delivery / p)[arm]) for p in PATHWAYS}
        json.dump({"build_id": out.name, "status": "complete",
                   "generator_commit": "d6d026bb43f4c92d34bd51af501e2df937c58889", "reactome": {"release": 98},
                   "variant": f"arm {arm} of the literature source's context-annotated delivery (specs/189)",
                   "pathways_built": PATHWAYS, "pathways_requested": PATHWAYS, "pathways_missing": []},
                  open(out / "BUILD.json", "w"), indent=1)
        print(arm, {p: {"edges_removed": e, "nodes_removed": n} for p, (e, n) in report.items()})


if __name__ == "__main__":
    main(sys.argv[1:])
