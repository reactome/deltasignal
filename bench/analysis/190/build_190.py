#!/usr/bin/env python3
"""specs/190: catalog builds from the literature source's held-out delivery with placed edges (one pathway).

  without        every literature row removed: the curated base;
  placed         the delivery as given (activity statements already moved off starting copies by the source);
  placed_steady  as `placed`, with rows whose edge is marked `feedback` or `adaptation` removed (PRIMARY);
  activity_only  as `placed_steady`, with the amount statements kept on a starting copy (`placement` =
                 `amount_kept`) removed as well.

Usage: build_190.py DELIVERY_NETWORKS_DIR BUILDS_ROOT ARM [ARM ...]   (refuses to overwrite a build)
       build_190.py DELIVERY_NETWORKS_DIR --count                     (rows each arm keeps; builds nothing)
"""
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "187"))
from build_187 import strip  # noqa: E402

PATHWAYS = ["R-HSA-194138"]
PREFIX = "20261223-lit-035-"
OFF_STATE = {"feedback", "adaptation"}


def off_state(r):
    return r["dynamics"] in OFF_STATE


DROP = {"without": lambda r: True,
        "placed": lambda r: False,
        "placed_steady": off_state,
        "activity_only": lambda r: off_state(r) or r["placement"] == "amount_kept"}


def main(argv):
    delivery = Path(argv[0])
    if argv[1] == "--count":
        for p in PATHWAYS:
            lit = list(csv.DictReader(open(delivery / p / "literature_origin.csv")))
            print(p, len(lit), {a: sum(not f(r) for r in lit) for a, f in DROP.items()})
        return
    builds = Path(argv[1])
    for arm in argv[2:]:
        out = builds / f"{PREFIX}{arm}"
        if out.exists():
            raise SystemExit(f"{out} exists; this script does not overwrite a build")
        out.mkdir()
        report = {p: strip(delivery / p, out / p, DROP[arm]) for p in PATHWAYS}
        json.dump({"build_id": out.name, "status": "complete",
                   "generator_commit": "d6d026bb43f4c92d34bd51af501e2df937c58889", "reactome": {"release": 98},
                   "variant": f"arm {arm} of the literature source's held-out placed-edge delivery (specs/190)",
                   "pathways_built": PATHWAYS, "pathways_requested": PATHWAYS, "pathways_missing": []},
                  open(out / "BUILD.json", "w"), indent=1)
        print(arm, {p: {"edges_removed": e, "nodes_removed": n} for p, (e, n) in report.items()})


if __name__ == "__main__":
    main(sys.argv[1:])
