#!/usr/bin/env python3
"""specs/187: catalog builds from the literature source's checked-edge delivery (three pathways).

  with        the delivery as given;
  without     the delivery with every literature row removed (edges listed in literature_origin.csv, and the nodes
              only they touch): the curated base the edges were appended to;
  direct      as `with`, keeping only literature rows of kind `direct`;
  indirect    as `with`, keeping only literature rows of kind `indirect`.

Usage: build_187.py DELIVERY_DIR BUILDS_ROOT ARM [ARM ...]     (refuses to overwrite a build)
"""
import csv
import json
import shutil
import sys
from pathlib import Path

PATHWAYS = ["R-HSA-1257604", "R-HSA-5673001", "R-HSA-177929"]
NODE_TABLES = ("nodes.csv", "stid_to_uuid_mapping.csv", "node_roles.csv")
LITERATURE_FILES = ("literature_origin.csv", "literature_evidence.csv", "literature_features.csv",
                    "literature_support.csv", "literature_drugs.csv", "literature_report.json")


def edge_id(r):
    return (r["source_id"], r["target_id"], r["edge_type"], r["pos_neg"])


def write(path, rows, cols):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def strip(src, dst, drop):
    """Copy a pathway folder, removing the literature rows `drop` (a predicate on a literature_origin row) and
    every node that then has no edge left. Returns (edges removed, nodes removed)."""
    dst.mkdir()
    for f in sorted(src.iterdir()):
        if f.is_file():
            shutil.copy(f, dst / f.name)
    lit = list(csv.DictReader(open(src / "literature_origin.csv")))
    gone = {edge_id(r) for r in lit if drop(r)}
    if not gone:
        return 0, 0          # the delivery as given, byte for byte
    edges = list(csv.DictReader(open(src / "logic_network.csv")))
    keep = [e for e in edges if edge_id(e) not in gone]
    used = {x for e in keep for x in (e["source_id"], e["target_id"])}
    used |= {x for e in csv.DictReader(open(src / "boundary_edges.csv")) for x in (e["source_id"], e["target_id"])}
    orphans = {x for r in lit if drop(r) for x in (r["source_id"], r["target_id"])} - used
    write(dst / "logic_network.csv", keep, list(edges[0].keys()))
    for name in NODE_TABLES:
        rows = list(csv.DictReader(open(src / name)))
        write(dst / name, [r for r in rows if r["uuid"] not in orphans], list(rows[0].keys()))
    kept_lit = [r for r in lit if not drop(r)]
    if kept_lit:
        write(dst / "literature_origin.csv", kept_lit, list(lit[0].keys()))
    else:
        for name in LITERATURE_FILES:
            (dst / name).unlink(missing_ok=True)
    return len(edges) - len(keep), len(orphans)


ARMS = {"with": lambda r: False, "without": lambda r: True,
        "direct": lambda r: r["kind"] != "direct", "indirect": lambda r: r["kind"] != "indirect"}


def main(delivery, builds, arms):
    delivery, builds = Path(delivery), Path(builds)
    for arm in arms:
        out = builds / f"20261217-lit-029-{arm}"
        if out.exists():
            raise SystemExit(f"{out} exists; this script does not overwrite a build")
        out.mkdir()
        report = {p: strip(delivery / p, out / p, ARMS[arm]) for p in PATHWAYS}
        json.dump({"build_id": out.name, "status": "complete",
                   "generator_commit": "d6d026bb43f4c92d34bd51af501e2df937c58889", "reactome": {"release": 98},
                   "variant": f"arm {arm} of the literature source's checked-edge delivery (specs/187)",
                   "pathways_built": PATHWAYS, "pathways_requested": PATHWAYS, "pathways_missing": []},
                  open(out / "BUILD.json", "w"), indent=1)
        print(arm, {p: {"edges_removed": e, "nodes_removed": n} for p, (e, n) in report.items()})


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
