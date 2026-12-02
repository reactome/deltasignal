"""specs/186: accuracy three ways (Adam, 2026-12-01).

  raw        every valid case against the curators' label (the headline; never replaced);
  set aside  without the cases where curators expect no change although Reactome's own reactions give the gene a
             route to the readout (db_reach.py's strict reading, db_v5): there "no change" is not explained by the
             pathway as annotated, so the label may be a statement about reach in the curators' network;
  reviewed   raw, with the perturbations in reviewed_connections.tsv re-labelled at the readouts the gene reaches
             (proposed rows are reported separately from curator-confirmed ones).

Usage: marked_186.py DB_REACH.tsv REVIEWED.tsv NAME=cases.tsv [NAME=cases.tsv ...]
"""
import csv
import sys

CLASS = {"DOWN": "0", "NORMAL": "1", "UP": "2"}


def read_reviewed(path):
    out = {}
    for r in csv.DictReader((l for l in open(path) if not l.startswith("#")), delimiter="\t"):
        out[(r["pathway"], r["gene"])] = r
    return out


def marks(reach_rows):
    """Keys of no-change cases with a route in the database (strict)."""
    return {(r["pathway"], r["gene"], r["direction"], r["key_output"])
            for r in reach_rows if r["expected"] == "1" and r["db_v5"] == "1"}


def relabel(key, expected, marked, reviewed, statuses):
    """The label under the reviewed table: only a marked case of a listed perturbation changes."""
    row = reviewed.get((key[0], key[1]))
    if row is None or key not in marked or row["status"] not in statuses:
        return expected
    return CLASS[row["ko" if key[2] == "0" else "oe"]]


def score(cases, marked, reviewed):
    n = len(cases)
    raw = sum(r["predicted"] == r["expected"] for r in cases.values())
    rest = [k for k in cases if k not in marked]
    aside = sum(cases[k]["predicted"] == cases[k]["expected"] for k in rest)
    out = {"n": n, "raw": raw, "aside_n": len(rest), "aside": aside}
    for name, st in (("proposed", ("proposed", "confirmed")), ("confirmed", ("confirmed",))):
        out[name] = sum(r["predicted"] == relabel(k, r["expected"], marked, reviewed, st) for k, r in cases.items())
        out[name + "_moved"] = sum(relabel(k, r["expected"], marked, reviewed, st) != r["expected"]
                                   for k, r in cases.items())
    return out


def main(argv):
    reach = [r for r in csv.DictReader(open(argv[1]), delimiter="\t") if r["axis"] == "curator"]
    marked, reviewed = marks(reach), read_reviewed(argv[2])
    print(f"no-change cases with a database route: {len(marked)} of {sum(r['expected'] == '1' for r in reach)}")
    for spec in argv[3:]:
        name, path = spec.split("=", 1)
        cases = {(r["pathway"], r["gene"], r["direction"], r["key_output"]): r
                 for r in csv.DictReader(open(path), delimiter="\t") if r["valid"] == "1"}
        s = score(cases, marked, reviewed)
        print(f"{name}: raw {s['raw']}/{s['n']} = {s['raw'] / s['n']:.4f} | set aside {s['aside']}/{s['aside_n']} = "
              f"{s['aside'] / s['aside_n']:.4f} | reviewed, proposed rows ({s['proposed_moved']} labels moved) "
              f"{s['proposed']}/{s['n']} = {s['proposed'] / s['n']:.4f} | confirmed rows only "
              f"({s['confirmed_moved']} moved) {s['confirmed']}/{s['n']} = {s['confirmed'] / s['n']:.4f}")


if __name__ == "__main__":
    main(sys.argv)
