#!/usr/bin/env python3
"""specs/191: the specs/190 arms (`without`, `placed`, `placed_steady`, `activity_only`) built from the literature
source's placed-edge delivery of the three tuning pathways. Described arms only: nothing is gated on them.

Usage: build_191.py DELIVERY_DIR BUILDS_ROOT ARM [ARM ...]   (refuses to overwrite a build)
       build_191.py DELIVERY_DIR --count                     (rows each arm keeps; builds nothing)
"""
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[1] / "187"))
sys.path.insert(0, str(HERE.parents[1] / "190"))
from build_187 import PATHWAYS, strip  # noqa: E402
from build_190 import DROP  # noqa: E402

PREFIX = "20261223-lit-037-"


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
                   "variant": f"arm {arm} of the literature source's placed-edge delivery, tuning pathways (specs/191)",
                   "pathways_built": PATHWAYS, "pathways_requested": PATHWAYS, "pathways_missing": []},
                  open(out / "BUILD.json", "w"), indent=1)
        print(arm, {p: {"edges_removed": e, "nodes_removed": n} for p, (e, n) in report.items()})


if __name__ == "__main__":
    main(sys.argv[1:])
