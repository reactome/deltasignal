"""Uncapped copy count of every reaction over the variant cap in the Release 98 build (read-only)."""
import csv, glob, json, sys, time
sys.path.insert(0, "/home/awright/gitroot/logic-network-generator")
from src import variant_keys as vk, variant_emission as ve
from src.neo4j_connector import get_graph
BUILD = sys.argv[1]; LIMIT = int(sys.argv[2])
rx_path = {}
for f in sorted(glob.glob(f"{BUILD}/R-HSA-*/nodes.csv")):
    d = f.rsplit("/", 1)[0]; p = d.rsplit("/", 1)[1]
    rx = {r["uuid"]: r["diagram_entity_id"] for r in csv.DictReader(open(f)) if r["node_kind"] == "reaction"}
    pools = {r["uuid"] for r in csv.DictReader(open(f"{d}/stid_to_uuid_mapping.csv")) if r["stable_id"].endswith("::pool")}
    plain_out = set()
    for e in csv.DictReader(open(f"{d}/logic_network.csv")):
        if e["source_id"] in pools and e["target_id"] in rx:      # a reaction reading a pool: a candidate for "over the cap"
            rx_path.setdefault(rx[e["target_id"]], set()).add(p)
g = get_graph()
parts = ve.fetch_participants(g, sorted(rx_path))
print(len(parts), "reactions", flush=True)
over = []
for rx in sorted(parts):
    found, o = ve._choices(parts[rx], 512)
    if o:
        _, _, step = ve.capped_fallback(parts[rx], 512)
        over.append((rx, step))
print(len(over), "over the cap; by step", {s: sum(1 for _, x in over if x == s) for s in (1, 2, 3)}, flush=True)
vk._lookups["max_variants"] = 0          # no complex is capped either
vk._variants_cache.clear()
out = []
for rx, step in over:
    t = time.time()
    found, o = ve._choices(parts[rx], LIMIT)
    out.append({"reaction": rx, "step": step, "copies": len(found), "over_limit": bool(o), "pathways": sorted(rx_path[rx]),
                "seconds": round(time.time() - t, 1)})
    print(out[-1], flush=True)
    json.dump(out, open(sys.argv[3], "w"), indent=1)

