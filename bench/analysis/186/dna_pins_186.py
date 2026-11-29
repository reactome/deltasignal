#!/usr/bin/env python3
"""specs/186 amendment 3: how many benchmark pins land on a DNA- or RNA-level entity rather than a protein.

A perturbation names a gene. The bench resolves the name to every PhysicalEntity whose reference entity carries
that gene name (`neo4j_gene_to_stids`), which includes the gene itself (ReferenceDNASequence) and its transcript
(ReferenceRNASequence), and pins the root nodes that are or contain one. This counts, per axis, the pinned nodes
by the level of the entity that matched the gene. Nothing is solved and no measured value is read.

Usage: DS_CATALOG_ROOT=<build> dna_pins_186.py OUT_TSV
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import benchmark_vs_mpbiopath as bm  # noqa: E402

LEVEL = {"ReferenceGeneProduct": "protein", "ReferenceIsoform": "protein", "ReferenceDNASequence": "dna",
         "ReferenceRNASequence": "rna"}


def reference_levels(stids):
    """{stId: level} for sequence entities; anything else is 'other'."""
    from py2neo import Graph
    g = Graph(bm.NEO4J_URL, auth=(bm.NEO4J_USER, bm.NEO4J_PASSWORD))
    rows = g.run("UNWIND $s AS s MATCH (e:DatabaseObject {stId: s}) OPTIONAL MATCH (e)-[:referenceEntity]->(r) "
                 "RETURN s AS s, labels(r) AS l", s=sorted(stids)).data()
    out = {}
    for r in rows:
        out[r["s"]] = next((LEVEL[x] for x in (r["l"] or []) if x in LEVEL), "other")
    return out


def node_keys(pdir):
    keys = {}
    with open(pdir / "nodes.csv") as f:
        for r in csv.DictReader(f):
            k = {m.strip() for m in (r.get("member_leaves") or "").split("|") if m.strip()}
            if (r.get("diagram_entity_id") or "").strip():
                k.add(r["diagram_entity_id"].strip())
            keys[r["uuid"]] = k
    return keys


def main():
    out = Path(sys.argv[1])
    build = bm.CATALOG_ROOT.resolve()
    pathways = [(r["pathway_id"], r["pathway_name"]) for r in
                csv.DictReader((ln for ln in open(bm.MPBIO_ROOT / "pathway_list.tsv") if not ln.startswith("#")),
                               delimiter="\t")]
    rows = []
    for axis in ("curator", "experimental"):
        for pid, name in pathways:
            pdir = bm.find_pathway_dir(pid)
            cur = bm.load_curator(name, ground_truth=axis)
            if pdir is None or cur is None:
                continue
            header, cases = cur
            perts = bm.parse_perturbation_columns(header)
            genes = sorted({g for g, _, _ in perts})
            lookup = {g: bm.GENE_NAME_CORRECTIONS.get((name, g), g) for g in genes}
            found = bm.neo4j_gene_to_stids(sorted(set(lookup.values())))
            g2s = {g: found.get(lookup[g], []) for g in genes}
            s2u = bm.load_stid_to_uuids(pdir)
            g2u = {g: [u for s in g2s[g] for u in s2u.get(s, [])] for g in genes}
            pins, _ = bm.pin_occurrences(pdir, g2u, g2s)
            keys = node_keys(pdir)
            levels = reference_levels({s for g in genes for s in g2s[g]})
            ncases = {col: sum(1 for c in cases if (c.get(col) or "").strip() != "") for _, _, col in perts}
            for g, _, col in perts:
                lv = Counter()
                for u in set(pins.get(g) or []):
                    hit = {levels.get(s, "other") for s in keys.get(u, ()) & set(g2s[g])}
                    lv["+".join(sorted(hit)) or "none"] += 1
                rows.append({"axis": axis, "pathway": name, "perturbation": col, "cases": ncases[col],
                             "pins": sum(lv.values()), "protein": lv["protein"], "dna": lv["dna"], "rna": lv["rna"],
                             "mixed": sum(v for k, v in lv.items() if "+" in k),
                             "other": lv["other"] + lv["none"]})
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"build {build.name}")
    for axis in ("curator", "experimental"):
        rs = [r for r in rows if r["axis"] == axis and r["pins"]]
        tot = defaultdict(int)
        for r in rs:
            for k in ("pins", "protein", "dna", "rna", "mixed", "other"):
                tot[k] += r[k]
        na = lambda r: r["dna"] + r["rna"]  # noqa: E731
        some = [r for r in rs if na(r)]
        only = [r for r in rs if na(r) == r["pins"]]
        print(f"{axis}: pinned perturbations {len(rs)}, pins {tot['pins']} "
              f"(protein {tot['protein']}, dna {tot['dna']}, rna {tot['rna']}, mixed {tot['mixed']}, other {tot['other']}); "
              f"perturbations with a DNA/RNA pin {len(some)} ({sum(r['cases'] for r in some)} cases), "
              f"with ONLY DNA/RNA pins {len(only)} ({sum(r['cases'] for r in only)} cases)")
        by = Counter()
        for r in some:
            by[r["pathway"]] += 1
        print("  by pathway:", ", ".join(f"{k} {v}" for k, v in by.most_common(12)))


if __name__ == "__main__":
    main()
