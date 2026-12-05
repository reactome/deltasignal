#!/usr/bin/env python3
"""DeltaSignal vs naive-Boolean benchmark against the MP-BioPath curator set.

Runs the same protocol the logic-network-generator uses in
`bin/validate-against-mpbiopath.py`, but instead of the 3-valued Boolean
propagator we call deltasignal's /api/solve and compare the resulting
continuous node activities back to the curator's discrete {0,1,2} state.

Headline numbers we're aiming to beat:
  - MP-BioPath original tool on v86 networks:  ~75% vs experimental
  - Naive Boolean on regenerated v96 networks: 70.55% vs curator (12,895 cases)
  - Curator vs experimental:                   ~81% (their human ceiling)

Discretization for deltasignal:
  Pinned perturbation: direction=0 → activity=0,  direction=2 → activity=80
  (DS_PERTURB_UI_DOWN / DS_PERTURB_UI_UP override these, for the specs/021
  dose-response runs only).
  Read key-output's solved UI value (max over its UUIDs).
  Classify:
    < 0.5  → DOWN (0)
    [0.5, 2.0) → NORMAL (1)   (baseline UI = 1)
    >= 2.0 → UP (2)
"""

import argparse
import csv
import json
import os
import re
import sys
import time
from collections import defaultdict, Counter
from collections.abc import Mapping
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
from network_files import open_network  # specs/044

# Locations of the upstream data, overridable via env so the harness isn't
# pinned to one developer's checkout:
#   LOGIC_NETWORK_GENERATOR — the logic-network-generator repo (with output/)
#   MPBIO_PATHWAYS          — the mp-biopath-pathways ground-truth repo
GENERATOR_ROOT = Path(os.environ.get(
    "LOGIC_NETWORK_GENERATOR",
    str(Path.home() / "gitroot" / "logic-network-generator")))
MPBIO_ROOT = Path(os.environ.get(
    "MPBIO_PATHWAYS",
    str(Path.home() / "gitroot" / "mp-biopath-pathways")))
# The generator's own output/ by default, but overridable: a validation run
# needs to point at a specific catalog build, and symlinking around a
# hard-coded path is how you end up scoring the wrong networks.
CATALOG_ROOT = Path(os.environ.get("DS_CATALOG_ROOT", str(GENERATOR_ROOT / "output")))
CURATOR_DIR = MPBIO_ROOT / "reactome_curator_predictions"
EXPERIMENTAL_DIR = MPBIO_ROOT / "experimental_results"

# DeltaSignal HTTP API
DS_BASE = os.environ.get("DELTASIGNAL_BASE", "http://127.0.0.1:8080")

# Neo4j (read-only; uses the same image the generator uses)
NEO4J_URL = os.environ.get("NEO4J_URL", "bolt://localhost:7687")
NEO4J_USER = os.environ.get("NEO4J_USER", "neo4j")
NEO4J_PASSWORD = os.environ.get("NEO4J_PASSWORD", "")

DOWN, NORMAL, UP = 0, 1, 2

# Discretization thresholds on the UI 0-100 scale where 1 = baseline.
# Conservative thresholds: an unperturbed node holds at ~1.0 and is normal;
# a knockout that propagates correctly should land well below 0.5;
# an upregulation should clear 2.0.
DOWN_CUTOFF = float(os.environ.get("DS_DOWN_CUTOFF", 0.85))  # UI < cutoff → DOWN
UP_CUTOFF = float(os.environ.get("DS_UP_CUTOFF", 1.15))      # UI >= cutoff → UP

# Perturbation strength. The defaults are what every benchmark number in this
# repo was measured at. They are overridable only so a dose-response study can
# rerun the IDENTICAL pipeline at other strengths (specs/021); the curator and
# experimental ground truths are defined at full strength, so accuracy figures
# at any other value are not comparable to the published ones.
PERTURB_UI_DOWN = float(os.environ.get("DS_PERTURB_UI_DOWN", 0.0))   # direction=0: knockout
PERTURB_UI_UP = float(os.environ.get("DS_PERTURB_UI_UP", 80.0))      # direction=2: strong upregulation
if not (0.0 <= PERTURB_UI_DOWN < 1.0 < PERTURB_UI_UP <= 100.0):
    raise SystemExit(
        f"DS_PERTURB_UI_DOWN={PERTURB_UI_DOWN} and DS_PERTURB_UI_UP={PERTURB_UI_UP} must "
        "satisfy 0 <= down < 1 (baseline) < up <= 100; a 'knockdown' above baseline or an "
        "'overexpression' below it would silently invert the perturbation.")
PIN_CONFIDENCE = 1.0

# specs/124: the internal level every node rests at (the server's DS_BASELINE, default 0.01). The internal scale tops
# out at 1, so the ceiling is 1 / BASELINE fold. The two pins above are folds; a fold f is sent as UI f * BASELINE * 100
# (identical at the default), and the over-expression pin is held to 0.8 of the top where 80x does not fit. Every solve
# must report the same resting_baseline, or the run stops.
BASELINE = float(os.environ.get("DS_BASELINE", 0.01))
if not (0.0 < BASELINE <= 0.5):
    raise SystemExit(f"DS_BASELINE={BASELINE} must lie in (0, 0.5].")
CEILING = 1.0 / BASELINE
PERTURB_FOLD_UP = min(PERTURB_UI_UP, 0.8 * CEILING)

# How to collapse a key-output's multiple UUID activities into one prediction.
# "mean" since 2026-09-26 (specs/027): a readout with several node copies
# is read as the pool average. "max" hid a knockdown whenever a copy the
# perturbation does not reach sat at 1.0 (PALB2 KD read [0, 1, 1, 0] -> 1);
# measured under root pins, mean is held-out +65 (132 / 67), experimental 0.
# specs/105: "mean_entity" (default since 2026-10-26, adopted at the freeze,
# specs/111) weighs each curated entity a readout resolves to once (a proxy
# reaction copy by its output entity, a set by its member), not each variant
# copy. "mean" reproduces earlier numbers. An unknown value used to fall
# through to "max" silently.
KO_AGG = os.environ.get("DS_KO_AGG", "mean_entity")
# specs/186 amendment 19: what a readout's fold is taken against.
#   baseline (default) - the nominal resting level, every node at 1 (as every earlier measurement);
#   nudge              - the state the same pins reach at a 1% dose in the same direction. On a network
#                        whose nominal baseline is an unstable fixed point (the closed TP53-MDM2 loop rests at
#                        about 2.16x) every perturbation otherwise reads "about 2x UP" whichever way it pushes.
REFERENCE = os.environ.get("DS_REFERENCE", "baseline")
#   resting            - (amendment 20) the same pins at 1% BELOW and 1% ABOVE; a readout uses the nudged state
#                        only where the two agree within REFERENCE_AGREE (one resting state away from the
#                        nominal baseline). Where they disagree the readout is a switch around the baseline
#                        (PIP3) and the baseline stays the reference.
if REFERENCE not in ("baseline", "nudge", "resting"):
    raise SystemExit(f"DS_REFERENCE must be baseline, nudge or resting; got {REFERENCE!r}")
REFERENCE_NUDGE = 0.01
REFERENCE_AGREE = 0.05

# specs/186 amendment 27: starting entities that are not there in a pathway's reference state (p14-ARF in the
# TP53 pathway: induced by oncogenic signals, absent otherwise). DS_ABSENT_AT_REST names the curation table
# (curation/annotations.tsv); its `absent_at_rest` rows with status proposed or adopted are used. In a listed
# pathway every solve holds those genes' starting copies at 0 (a perturbation of the gene itself overrides that),
# and a readout's fold is taken against the solve that holds only them. Empty (default): nothing changes.
ABSENT_AT_REST = os.environ.get("DS_ABSENT_AT_REST", "")
if ABSENT_AT_REST and REFERENCE != "baseline":
    raise SystemExit("DS_ABSENT_AT_REST and DS_REFERENCE are two reference states; set one of them")


def load_absent_at_rest(path):
    """{pathway stable id: sorted gene symbols} from the curation table's usable `absent_at_rest` rows. A row
    without a gene, a pathway id or a citation is an error: the table's own rule is no entry without evidence."""
    out = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("kind") != "absent_at_rest" or r.get("status") not in ("proposed", "adopted"):
                continue
            pid = (r.get("pathway") or "").split(" ")[0]
            gene = (r.get("gene") or "").strip()
            if not pid.startswith("R-") or not gene or not (r.get("evidence") or "").strip():
                raise SystemExit(f"{path}: row {r.get('id')!r} needs a pathway stable id, a gene and evidence")
            out.setdefault(pid, set()).add(gene)
    return {k: sorted(v) for k, v in out.items()}


ABSENT_BY_PATHWAY = load_absent_at_rest(ABSENT_AT_REST) if ABSENT_AT_REST else {}


def reference_fold(agg, refs):
    """The fold of a readout aggregate `agg` (internal scale) given its aggregates in the reference solves.
    None means: keep the nominal baseline. One reference (nudge) is used as it is; two (resting) only when they
    agree within REFERENCE_AGREE of each other, as their mean."""
    refs = [r for r in refs if r is not None]
    if not refs or min(refs) <= 0:
        return None
    if len(refs) == 2 and abs(refs[0] - refs[1]) > REFERENCE_AGREE * max(refs):
        return None
    return agg / (sum(refs) / len(refs))


def reference_doses(direction_down):
    """The pin levels (fold) of the reference solves for a perturbation pushing down (or up)."""
    if REFERENCE == "nudge":
        return [1.0 - REFERENCE_NUDGE if direction_down else 1.0 + REFERENCE_NUDGE]
    if REFERENCE == "resting":
        return [1.0 - REFERENCE_NUDGE, 1.0 + REFERENCE_NUDGE]
    return []
KO_AGG_MODES = ("mean", "mean_entity", "min", "extreme", "max")
if KO_AGG not in KO_AGG_MODES:
    raise SystemExit(f"DS_KO_AGG must be one of {KO_AGG_MODES}; got {KO_AGG!r}")

# Diagnostic: comma-separated logic_network edge_types to drop before solving
# (e.g. "assembly,dissociation"). Empty = keep all edges.
SKIP_EDGE_TYPES = {t.strip() for t in os.environ.get("DS_SKIP_EDGE_TYPES", "").split(",") if t.strip()}
# specs/025 (Adam's rule, 2026-09-25). A regulator that names a SPECIFIC member
# of a set -- CREBBP:NS1, not the CREBBP/EP300 set -- regulates only the
# variant reactions built from that member. The generator attaches a Reactome
# reaction's regulators to every variant, so knocking CREBBP down removed
# CREBBP:NS1 from the EP300 variant too and de-repressed it 10x.
#   off (default) | member_only
# Gene names misspelled in the curator files, corrected only where the intended
# gene is unambiguous: it is in that pathway in Reactome and is the only close
# match (specs/025). Applied when RESOLVING the gene; case keys keep the name
# the file uses. CACNAD1 and IQGAP are ambiguous and are left alone (their
# cases are excluded as unresolvable instead).
GENE_NAME_CORRECTIONS = {
    ("Caspase_activation_via_Dependence_Receptors_in_the_absence_of_ligand", "CAP9"): "CASP9",
    ("DNA_Double-Strand_Break_Repair", "PRKDC1"): "PRKDC",
    ("Mitotic_G2-G2_M_phases", "FOXM"): "FOXM1",
    ("Signaling_by_NOTCH1", "FBX7"): "FBXW7",
}
# specs/029. On a catalog built with LNG_COMPOSITION_EDGES=1: keep only the
# composition edges (component -> containing complex) that do not close a
# cycle. Measured, not adopted: they route all 200 severed IFN alpha/beta
# routes but only 46 of 238 severed routes outside it (12 once filtered), and
# outside IFN they cost -111 held-out.   off | acyclic
COMPOSITION_FILTER = os.environ.get("DS_COMPOSITION_FILTER", "off")
if COMPOSITION_FILTER not in ("off", "acyclic"):
    raise SystemExit(f"DS_COMPOSITION_FILTER={COMPOSITION_FILTER!r} must be 'off' or 'acyclic'")
SIBLING_REGULATORS = os.environ.get("DS_SIBLING_REGULATORS", "off")
if SIBLING_REGULATORS not in ("off", "member_only"):
    raise SystemExit(f"DS_SIBLING_REGULATORS={SIBLING_REGULATORS!r} must be 'off' or 'member_only'")
# Diagnostic: drop inhibitor edges whose source CONTAINS one of the same
# reaction's activators. Such an inhibitor is not an independent variable --
# it is a partition of the substrate pool, and it rises because the substrate
# rose. With divide-form inhibition (H = baseline/x) the two cancel, so an
# elevated substrate produces exactly baseline flux.
#
# Traced from a real failure: ATM over-expression in Cell_Cycle_Checkpoints
# drives CDKN1A mRNA to 76.83x, and "PCBP4 modulates CDKN1A translation" has
# that mRNA as its activator (76.83x) and PCBP4:CDKN1A mRNA -- a complex
# CONTAINING the mRNA -- as its inhibitor, also 76.83x. 76.83 * (0.01/0.7683)
# = 0.9998, so the readout reads exactly baseline and 10 steps of correct
# propagation are annulled.
#
# 150 reactions catalog-wide, 22.7% of those carrying both an activator and an
# inhibitor, across 37 pathways.
SKIP_SELF_CONTAINED_INHIBITORS = os.environ.get("DS_SKIP_SELF_INH", "0") == "1"
# Which of the nodes a gene resolves to get pinned. specs/023.
#   root  (the protocol of record's base -- Adam, 2026-09-25, following the
#         MP-BioPath publication): only ROOT inputs (no incoming edge) that are
#         or contain the gene. Everything downstream is computed. A gene with no
#         root form is not perturbed, and its cases are invalid, not scored.
#   entry: where the gene ENTERS the network -- resolved nodes no other resolved
#         node reaches, so a gene with no root form gets its first occurrence.
#   all   (the protocol from 0bd4565, 2026-07-14, to 2026-09-25): every node
#         whose members include the gene, wherever it sits -- 89% of pins were
#         mid-pathway complexes, SET rather than computed. Kept only so older
#         results can be reproduced.
#   root_cycle (DEFAULT since 2026-09-25, specs/024): `root`, but a gene whose only forms sit inside a catalytic
#         cycle -- the enzyme is regenerated by its own reaction, so it is fed
#         only by its own downstream (or our derived dissociation/depletion
#         edges) -- has that recycled form pinned instead. MP-BioPath's
#         published networks had those loops cut by hand, leaving the free
#         enzyme as a ROOT (specs/024; ALKBH2, CBLB traced). Genes with a true
#         root are unchanged.
PIN_SCOPE = os.environ.get("DS_PIN_SCOPE", "root_cycle")   # default since specs/024 (Adam)
PIN_TALLY: Counter = Counter()
SOLVE_TALLY: Counter = Counter()   # specs/028: how many solves converged
if PIN_SCOPE not in ("all", "entry", "root", "root_cycle"):
    raise SystemExit(f"DS_PIN_SCOPE={PIN_SCOPE!r} must be 'root', 'root_cycle', 'entry' or 'all'")
# specs/058: in-edge types that do not stop a node being a root. Depletion is
# our derived consumption edge (MP-BioPath's networks have none), so a form fed
# only by depletion is produced by nothing. Default since 2026-10-15 (specs/061
# adoption, Adam); `none` is the specs/024 rule, for reproducing earlier numbers.
PIN_ROOT_IGNORE = os.environ.get("DS_PIN_ROOT_IGNORE", "depletion")
if PIN_ROOT_IGNORE not in ("none", "depletion"):
    raise SystemExit(f"DS_PIN_ROOT_IGNORE={PIN_ROOT_IGNORE!r} must be 'depletion' (default) or 'none'")
if PIN_ROOT_IGNORE == "none":
    PIN_ROOT_IGNORE = ""
# Diagnostic: collapse duplicate ACTIVATOR edges from the same source into the
# same reaction. An entity that is both the catalyst and a substrate of one
# reaction currently contributes TWICE to the AND product, so its fold-change
# is squared -- a 5x input yields 25x.
#
# Traced from a real failure: TP53 knockout in Cell_Cycle_Checkpoints reaches
# "MDM2 ubiquitinates phosphorylated MDM4", whose activator edges are Ub (1x)
# plus MDM2:MDM4 as BOTH input and catalyst (5x each). 5 * 5 = 25, and the
# readout reads UP where the curator expects no change.
#
# 7,013 reactions catalog-wide -- 15.8% of all reactions with 2+ activator
# edges, across 78 pathways -- and the repeated role pair is catalyst+input in
# 7,042 of 7,045 cases.
#
# NOTE: a "dedup activators" arm was recorded as negative previously, at
# p = 0.25 on the 742-case set. That is not significant, and that set has
# reversed decisions twice. This re-measures on the wide curator set.
DEDUP_ACTIVATORS = os.environ.get("DS_DEDUP_ACTIVATORS", "0") == "1"

# Key-output remap for pathways whose 2019 curator ground truth references
# entities that were deleted/replaced by a later Reactome recuration (the old
# dbId no longer resolves, so the case is unscoreable). Opt-in via DS_KO_REMAP=1.
#
# Currently handles the RHO GTPase cycle: the 2019 model had two GENERIC pooled
# readouts — RhoGTPase:GTP (dbId 194890, active) and RhoGTPase:GDP (194900,
# inactive). v97 replaced these with PER-PARALOG forms (RHOA:GTP, RAC1:GTP, …).
# We remap the generic readout to the perturbed gene's OWN active/inactive form
# when it is itself a GTPase, else to the pooled union of all such forms in the
# network (matching the original pooled semantics for GEF/GAP/GDI perturbations).
KO_REMAP = os.environ.get("DS_KO_REMAP", "0") == "1"
GENERIC_GTPASE_READOUTS = {"194890": "GTP", "194900": "GDP"}


def classify(ui_value: float) -> int:
    if ui_value < DOWN_CUTOFF:
        return DOWN
    if ui_value >= UP_CUTOFF:
        return UP
    return NORMAL


def release_skew_reason(pathway_id, pathway_name, gene, gene_uuids, gene_to_stids,
                        ko, ko_uuids, dbid_to_stid, cache) -> str:
    """Why an unscorable case cannot measure the generator or the solver
    (specs/025, Adam: leave such tests out of the stats). '' means the case
    is kept -- it fails for a reason that is ours, or Reactome's, to fix.

      gene_name_unresolved   the curator file's gene name matches no gene in
                             Reactome (an uncorrected misspelling)
      gene_not_in_pathway    the gene is not in this pathway in this release
      readout_not_in_release the readout's dbId no longer exists
      readout_not_in_pathway the readout exists but is not in this pathway
    """
    if not gene_uuids:
        if not gene_to_stids.get(gene):
            return "gene_name_unresolved"
        if not pathway_gene_names(pathway_id, cache) & {GENE_NAME_CORRECTIONS.get((pathway_name, gene), gene)}:
            return "gene_not_in_pathway"
    if not ko_uuids:
        sid = dbid_to_stid.get(str(ko))
        if sid is None and not neo4j_dbid_exists(ko, cache):
            return "readout_not_in_release"
        if sid is not None and sid not in pathway_participants(pathway_id, cache):
            return "readout_not_in_pathway"
    return ""


def _pathway_stid(pathway_id: str) -> str:
    return pathway_id if pathway_id.startswith("R-") else f"R-HSA-{pathway_id}"


_PARTICIPANT_PATH = ("[:input|output|catalystActivity|physicalEntity|regulatedBy|regulator"
                     "|hasComponent|hasMember|hasCandidate*1..6]")


def pathway_gene_names(pathway_id: str, cache: dict) -> set:
    key = ("genes", pathway_id)
    if key not in cache:
        from py2neo import Graph
        g = Graph(NEO4J_URL, auth=(NEO4J_USER, NEO4J_PASSWORD))
        rows = g.run(
            f"MATCH (:Pathway {{stId:$p}})-[:hasEvent*]->(:ReactionLikeEvent)-{_PARTICIPANT_PATH}"
            "->(:PhysicalEntity)-[:referenceEntity]->(re:ReferenceEntity) "
            "UNWIND re.geneName AS gn RETURN collect(DISTINCT gn) AS genes",
            p=_pathway_stid(pathway_id)).data()
        cache[key] = set(rows[0]["genes"]) if rows else set()
    return cache[key]


def pathway_participants(pathway_id: str, cache: dict) -> set:
    key = ("participants", pathway_id)
    if key not in cache:
        from py2neo import Graph
        g = Graph(NEO4J_URL, auth=(NEO4J_USER, NEO4J_PASSWORD))
        rows = g.run(
            f"MATCH (:Pathway {{stId:$p}})-[:hasEvent*]->(:ReactionLikeEvent)-{_PARTICIPANT_PATH}"
            "->(pe:PhysicalEntity) RETURN collect(DISTINCT pe.stId) AS s",
            p=_pathway_stid(pathway_id)).data()
        cache[key] = set(rows[0]["s"]) if rows else set()
    return cache[key]


def neo4j_dbid_exists(dbid, cache: dict) -> bool:
    key = ("dbid", str(dbid))
    if key not in cache:
        from py2neo import Graph
        g = Graph(NEO4J_URL, auth=(NEO4J_USER, NEO4J_PASSWORD))
        try:
            n = int(dbid)
        except (TypeError, ValueError):
            cache[key] = False
            return False
        cache[key] = bool(g.run("MATCH (x {dbId:$d}) RETURN count(x) AS c", d=n).data()[0]["c"])
    return cache[key]


def apply_catalog_ids(pathways: list, catalog_list: Path) -> list:
    """Take each pathway's id from bench/catalog_pathways.tsv, the list the
    catalog is built from, instead of MP-BioPath's pathway_list.tsv. They must
    agree, and did not: MP-BioPath lists Interleukin-2_family_signaling as
    447115, which is Interleukin-12 family signaling (specs/024). With the
    catalog corrected and this unchanged, the benchmark looked for 447115,
    found no network, and silently dropped all 260 IL-2 family cases."""
    if not catalog_list.exists():
        print(f"  WARNING: {catalog_list} not found; using MP-BioPath's pathway ids as given",
              flush=True)
        return pathways
    ids = {}
    for line in open(catalog_list):
        if line.startswith("#") or line.startswith("id\t") or not line.strip():
            continue
        sid, name = line.rstrip("\n").split("\t")
        ids[name] = sid.rsplit("-", 1)[-1]
    out = []
    for pid, name in pathways:
        if name not in ids:
            print(f"  WARNING: {name} is not in {catalog_list.name}; keeping id {pid}", flush=True)
        new = ids.get(name, pid)
        if new != pid:
            print(f"  [id] {name}: {pid} -> {new} (from {catalog_list.name})", flush=True)
        out.append((new, name))
    return out


def find_pathway_dir(numeric_id: str):
    """The R-HSA-suffixed dir is preferred (see generator dedupe convention)."""
    for d in sorted(CATALOG_ROOT.iterdir()):
        if d.is_dir() and d.name.endswith(f"R-HSA-{numeric_id}"):
            return d
    return None


def load_stid_to_uuids(pathway_dir: Path):
    """stable_id → list of UUIDs.

    Variant-aware: when the generator emits ``nodes.csv`` (complexes bundled as
    set_variant nodes), a plain Reactome stId no longer appears verbatim as a
    node id. We index each node by BOTH its ``diagram_entity_id`` (the stId a
    diagram renders — parent complex for a variant) AND every stId in its
    ``member_leaves``. So a gene resolves to every variant node that contains
    it, and a complex/entity readout resolves to its node(s) — no string
    parsing. Falls back to the legacy stid_to_uuid_mapping.csv when nodes.csv is
    absent (older catalogs).
    """
    out = defaultdict(list)
    nodes_csv = pathway_dir / "nodes.csv"
    if nodes_csv.exists():
        seen = set()
        with open(nodes_csv) as f:
            for row in csv.DictReader(f):
                # specs/033: a set POOL node is the set as one catalyst/regulator,
                # not a readout or a pin target. Indexed, it would capture set-
                # valued readouts (p-ERK dimers, p-AKT) and join the mean of every
                # member readout, changing what is MEASURED rather than the model
                # (review of the set-pool change). Readouts and pins stay as in
                # an unpooled build.
                if (row.get("node_kind") or "") == "set_pool":
                    continue
                uuid = str(row["uuid"])
                keys = set()
                de = (row.get("diagram_entity_id") or "").strip()
                if de:
                    keys.add(de)
                for m in (row.get("member_leaves") or "").split("|"):
                    m = m.strip()
                    if m:
                        keys.add(m)
                for k in keys:
                    if (k, uuid) not in seen:
                        seen.add((k, uuid))
                        out[k].append(uuid)
        return out
    with open(pathway_dir / "stid_to_uuid_mapping.csv") as f:
        reader = csv.DictReader(f)
        for row in reader:
            out[str(row["stable_id"])].append(str(row["uuid"]))
    return out


def load_entity_reaction_proxies(pathway_dir: Path):
    """entity stable_id → list of proxy reaction UUIDs (producing/consuming).

    Curated species (often Complexes) that were expanded into virtual variants
    during generation have no UUID of their own in the primary mapping. The
    generator's entity_reaction_proxy_mapping.csv points each such species at the
    UUIDs of the reaction that produces it, so we can read reaction flux as a
    proxy for the species' state. Absent file → no proxies (older catalogs).
    """
    out = defaultdict(list)
    f = pathway_dir / "entity_reaction_proxy_mapping.csv"
    if not f.exists():
        return out
    with open(f) as fh:
        for row in csv.DictReader(fh):
            out[str(row["entity_stable_id"])].append(str(row["proxy_uuid"]))
    return out


def load_output_entities(pathway_dir: Path) -> dict:
    """specs/105: reaction uuid -> the non-cofactor entities (``diagram_entity_id``)
    its output edges make. Empty without ``nodes.csv``."""
    nodes_csv = pathway_dir / "nodes.csv"
    if not nodes_csv.exists():
        return {}
    with open(nodes_csv) as f:
        entity = {r["uuid"]: r["diagram_entity_id"] for r in csv.DictReader(f)}
    cof = set()
    cof_csv = pathway_dir / "cofactors.csv"
    if cof_csv.exists():
        with open(cof_csv) as f:
            cof = {r["stable_id"] for r in csv.DictReader(f)}
    out = defaultdict(set)
    with open_network(pathway_dir) as f:
        for row in csv.DictReader(f):
            if row.get("edge_type") == "output":
                e = entity.get(row["target_id"], "")
                if e and e not in cof:
                    out[row["source_id"]].add(e)
    return out


def entity_mean(vals_by_uuid: Mapping, groups: list) -> float:
    """specs/105: the mean over groups of each group's mean. A group is the
    uuids of one curated entity; empty groups are skipped."""
    means = [sum(vals_by_uuid[u] for u in g) / len(g) for g in groups if g]
    return sum(means) / len(means)


def resolve_key_output(candidate_sids, stid_to_uuids, entity_reaction_proxies,
                       output_entities, set_members=None, own_uuids=None):
    """specs/141: the key-output resolution ladder, extracted verbatim from
    run_pathway so the engine's /api/readouts port can be gated against the
    very code the benchmarks run. Returns (uuids, groups, basis, members):
    `uuids` and `groups` exactly as run_pathway built them (groups filtered of
    empties); `basis` names the branch that resolved ("direct", "proxy",
    "set_members", "none"); `members` is the ordered, deduplicated member
    stable-id list the set branch consulted (empty unless it ran), so a parity
    harness can feed the engine the same Neo4j answer."""
    if set_members is None:
        set_members = neo4j_set_member_stids
    uuids = []
    # Try the resolved stId first, then the historical R-HSA-{ko} guess.
    for sid in candidate_sids:
        uuids = stid_to_uuids.get(sid, [])
        if uuids:
            break
    groups = [uuids]
    basis = "direct" if uuids else "none"
    # Fallback: a curated species expanded into virtual variants has no
    # UUID of its own — read the flux of its producing reaction instead.
    if not uuids:
        for sid in candidate_sids:
            uuids = entity_reaction_proxies.get(sid, [])
            if uuids:
                by_out = defaultdict(list)
                for u in uuids:
                    by_out["|".join(sorted(output_entities.get(u, ()))) or u].append(u)
                groups = list(by_out.values())
                basis = "proxy"
                break
    # Set-typed readout: the generator expands EntitySets to their member
    # species, so the set itself has no node. Aggregate the member
    # species that ARE present in the network.
    members_seen = []
    if not uuids:
        members = set_members(candidate_sids)
        seen_m = set()
        groups = []
        for sid in candidate_sids:
            for m in members.get(sid, []):
                if m in seen_m:
                    continue
                seen_m.add(m)
                members_seen.append(m)
                uuids = uuids + stid_to_uuids.get(m, [])
                groups.append(list(stid_to_uuids.get(m, [])))
        if uuids:
            basis = "set_members"
    if own_uuids is not None:
        uuids = [u for u in uuids if u in own_uuids]
        groups = [[u for u in g if u in own_uuids] for g in groups]
    return uuids, [g for g in groups if g], basis, members_seen


def build_adjacency(pathway_dir: Path) -> dict:
    """Forward adjacency: source → [target,...]. Used for reachability checks."""
    adj = defaultdict(list)
    with open_network(pathway_dir) as f:
        reader = csv.DictReader(f)
        for row in reader:
            adj[row["source_id"]].append(row["target_id"])
    return adj


def root_occurrences(uuids: list, indeg: Mapping) -> list:
    """The members of `uuids` with no incoming edge: root inputs that are or
    contain the gene (specs/023, the MP-BioPath protocol). Order kept,
    duplicates dropped. Empty when the gene has no root form."""
    seen = set()
    return [u for u in uuids if indeg.get(u, 0) == 0 and not (u in seen or seen.add(u))]


DERIVED_IN_EDGES = {"depletion", "dissociation"}


def recycled_root_occurrences(uuids: list, own_uuids: set, inc: Mapping, fwd: Mapping) -> list:
    """specs/024. For a gene with NO true root: the resolved nodes, with at
    least one out-edge, whose every producer is downstream of them (in their
    own strongly connected component, e.g. a catalytic cycle regenerating an
    enzyme) or reaches them only by a derived dissociation/depletion edge. The gene's own entity nodes are preferred;
    otherwise the qualifying complexes that are not downstream of another
    qualifying one (or, if they all regenerate each other, the whole cycle's
    pool). `inc[u]` is [(source, edge_type)], `fwd[u]` is [target]."""
    cache: dict = {}

    def reach(u):
        if u not in cache:
            seen, stack = set(), list(fwd.get(u, ()))
            while stack:
                n = stack.pop()
                if n in seen:
                    continue
                seen.add(n)
                stack.extend(fwd.get(n, ()))
            cache[u] = seen
        return cache[u]

    def fed_only_by_itself(u):
        # A node with no out-edges (a dissociation sink) cannot carry a
        # perturbation anywhere, so it is never a root: pinning it made the case
        # look scored while nothing moved (review of PR #73: 7 perturbations,
        # 66 cases pinned only such sinks).
        if not fwd.get(u):
            return False
        return all(et in DERIVED_IN_EDGES or s in reach(u) for s, et in inc.get(u, ()))

    uniq = list(dict.fromkeys(uuids))
    own = [u for u in uniq if u in own_uuids and fed_only_by_itself(u)]
    if own:
        return own
    cand = [u for u in uniq if fed_only_by_itself(u)]
    entry = [u for u in cand if not any(u in reach(v) for v in cand if v != u)]
    return entry or cand


def entry_occurrences(uuids: list, adj: dict) -> list:
    """The members of `uuids` that no OTHER member reaches (specs/023).

    A member reachable from another is downstream of the gene's entry into the
    network and should be computed, not pinned. If every member is reached
    (they all sit in one cycle), there is no entry point, so all are returned
    and the old protocol applies."""
    members = set(uuids)
    reached = set()
    for start in members:
        seen = {start}
        stack = list(adj.get(start, ()))
        while stack:
            n = stack.pop()
            if n in seen:
                continue
            seen.add(n)
            if n in members and n != start:
                reached.add(n)
            stack.extend(adj.get(n, ()))
    entry = [u for u in uuids if u not in reached]
    return entry or list(uuids)


def duplicate_activator_edges(edges: list) -> set:
    """Indices of activator edges that repeat a (source, target) already seen.

    Keeps the first occurrence, drops the rest, so the entity contributes once
    to the AND product instead of once per role it plays.
    """
    seen = set()
    drop = set()
    for i, e in enumerate(edges):
        if not e.get("is_positive", True):
            continue
        key = (str(e["parent_uuid"]), str(e["child_uuid"]))
        if key in seen:
            drop.add(i)
        else:
            seen.add(key)
    return drop


def node_identity_stids(pathway_dir: Path) -> dict:
    """uuid -> the stable ids that ARE this node (not the ones it contains).

    From nodes.csv this is the node's own ``diagram_entity_id``. It must not be
    derived by inverting ``load_stid_to_uuids``: that index also files every
    node under each of its ``member_leaves``, so an inverse ``{u: s}`` keeps
    whichever stid came last in set-iteration order. The flagged pairs then
    changed with PYTHONHASHSEED (PIP3: 38 or 73 targets with two or more
    flagged inhibitors, on one catalog), and so did the DS_SKIP_SELF_INH arm
    of specs/012."""
    out: dict = defaultdict(set)
    nodes_csv = pathway_dir / "nodes.csv"
    if nodes_csv.exists():
        with open(nodes_csv) as f:
            for row in csv.DictReader(f):
                de = (row.get("diagram_entity_id") or "").strip()
                if de:
                    out[str(row["uuid"])].add(de)
        return out
    with open(pathway_dir / "stid_to_uuid_mapping.csv") as f:
        for row in csv.DictReader(f):
            out[str(row["uuid"])].add(str(row["stable_id"]))
    return out


def self_contained_inhibitor_pairs(pathway_dir: Path) -> set:
    """(source, target) of inhibitor edges whose source contains an activator
    of the SAME target node. Uses the containment table the generator ships, so
    nothing is inferred here. Activators are collected per target uuid, not per
    target stid: pooling by stid would flag an inhibitor on one variant because
    it contains the activator of a sibling variant."""
    cf = pathway_dir / "containment.csv"
    if not cf.exists():
        return set()
    ident = node_identity_stids(pathway_dir)
    contains: dict = {}
    with open(cf) as f:
        for row in csv.DictReader(f):
            contains.setdefault(row["stable_id"], set()).add(row["contains_stable_id"])
    acts: dict = defaultdict(set)
    inh_rows = []
    with open_network(pathway_dir) as f:
        for row in csv.DictReader(f):
            su, tu = str(row["source_id"]), str(row["target_id"])
            if row.get("pos_neg") == "neg":
                inh_rows.append((su, tu))
            else:
                acts[tu] |= ident.get(su, set())
    pairs = set()
    for su, tu in inh_rows:
        inside = set()
        for sid in ident.get(su, ()):
            inside |= contains.get(sid, set()) - {sid}
        if inside & acts.get(tu, set()):
            pairs.add((su, tu))
    return pairs


def cycle_closing_composition_pairs(pathway_dir: Path) -> set:
    """(source, target) composition edges that would close a cycle (specs/029).

    Every non-composition edge is kept. Composition edges are added one at a
    time in sorted order, and an edge S -> T is dropped when S is already
    reachable from T through the network plus the composition edges kept so
    far. So no combination of kept edges closes a cycle either. Which of two
    edges that close a cycle only together is dropped depends on that order,
    i.e. on uuids, which are redrawn per build (80 of 1,114 on the comp build)."""
    fwd: dict = defaultdict(set)
    comp = []
    with open_network(pathway_dir) as f:
        for r in csv.DictReader(f):
            if r.get("edge_type") == "composition":
                comp.append((r["source_id"], r["target_id"]))
            else:
                fwd[r["source_id"]].add(r["target_id"])

    def reaches(a, b):
        seen, stack = {a}, [a]
        while stack:
            n = stack.pop()
            if n == b:
                return True
            for m in fwd.get(n, ()):
                if m not in seen:
                    seen.add(m)
                    stack.append(m)
        return False

    drop = set()
    for s_, t_ in sorted(set(comp)):
        if s_ == t_ or reaches(t_, s_):
            drop.add((s_, t_))
        else:
            fwd[s_].add(t_)
    return drop


def sibling_regulator_pairs(pathway_dir: Path) -> set:
    """(source, target) regulator edges that name a set member which only a
    SIBLING variant of the target reaction uses (specs/025).

    For target T (a variant of reaction R), the members that distinguish its
    siblings are the input leaves some other variant of R has and T lacks.
    The edge is dropped when the regulator's leaves hit one of those and hit
    none of T's own distinguishing leaves."""
    nodes = {}
    with open(pathway_dir / "nodes.csv", newline="") as f:
        for r in csv.DictReader(f):
            leaves = {x for x in (r.get("member_leaves") or "").split("|") if x}
            de = (r.get("diagram_entity_id") or "").strip()
            nodes[r["uuid"]] = (de, leaves | ({de} if de else set()))
    rows = list(csv.DictReader(open_network(pathway_dir)))
    in_leaves: dict = defaultdict(set)
    for r in rows:
        if r["pos_neg"] == "pos" and r.get("edge_type") in ("input", "catalyst", "assembly"):
            in_leaves[r["target_id"]] |= nodes.get(r["source_id"], ("", set()))[1]
    variants: dict = defaultdict(list)
    for u, (de, _) in nodes.items():
        if de and u in in_leaves:
            variants[de].append(u)
    drop = set()
    for r in rows:
        if r.get("edge_type") != "regulator":
            continue
        s_, t_ = r["source_id"], r["target_id"]
        de = nodes.get(t_, ("", set()))[0]
        sibs = [v for v in variants.get(de, []) if v != t_]
        if not sibs:
            continue
        mine = in_leaves[t_]
        if not mine:
            continue            # no inputs to compare against: leave it alone
        common = set.intersection(mine, *(in_leaves[v] for v in sibs))
        own_specific = mine - common
        sib_specific = set().union(*(in_leaves[v] for v in sibs)) - mine
        reg = nodes.get(s_, ("", set()))[1]
        if reg & sib_specific and not reg & own_specific:
            drop.add((s_, t_))
    return drop


def load_edge_pairs(pathway_dir: Path, edge_types: set) -> set:
    """(source_id, target_id) pairs whose edge_type is in `edge_types`."""
    pairs = set()
    with open_network(pathway_dir) as f:
        for row in csv.DictReader(f):
            if row.get("edge_type") in edge_types:
                pairs.add((str(row["source_id"]), str(row["target_id"])))
    return pairs


def reachable_from(adj, sources):
    if not sources:
        return set()
    visited = set(sources)
    frontier = list(sources)
    while frontier:
        nxt = []
        for u in frontier:
            for v in adj.get(u, ()):
                if v not in visited:
                    visited.add(v)
                    nxt.append(v)
        frontier = nxt
    return visited


def categorize_failure(predicted, expected, perturbed_uuids, keyoutput_uuids, reachable):
    """Same buckets the naive baseline uses, so failure modes are comparable."""
    if predicted == expected:
        return "pass"
    if not perturbed_uuids:
        return "gene_not_in_network"
    if not keyoutput_uuids:
        return "keyoutput_not_in_network"
    if not any(ko in reachable for ko in keyoutput_uuids):
        return "no_path"
    if expected == NORMAL and predicted != NORMAL:
        return "false_positive_change"
    return "propagator_missed"


def neo4j_gene_to_stids(genes):
    """Resolve gene names → {gene: [stable_ids]} via the local Reactome Neo4j."""
    from py2neo import Graph
    graph = Graph(NEO4J_URL, auth=(NEO4J_USER, NEO4J_PASSWORD))
    rows = graph.run(
        """
        UNWIND $names AS gene
        MATCH (re:ReferenceEntity)<-[:referenceEntity]-(pe:PhysicalEntity)
        WHERE gene IN re.geneName
        RETURN gene AS gene, COLLECT(DISTINCT pe.stId) AS stids
        """,
        names=list(genes),
    ).data()
    return {r["gene"]: r["stids"] for r in rows}


def neo4j_dbid_to_stid(dbids):
    """Resolve numeric dbIds → {dbId: stId} via the local Reactome Neo4j.

    key_output values in the ground-truth files are numeric dbIds. The stId is
    NOT always ``R-HSA-{dbId}`` — small molecules / species-agnostic entities use
    ``R-ALL-`` (e.g. PIP3 is R-ALL-179838), so a hardcoded R-HSA prefix silently
    fails to find nodes that ARE in the network. Resolve the real stId here.
    """
    from py2neo import Graph
    graph = Graph(NEO4J_URL, auth=(NEO4J_USER, NEO4J_PASSWORD))
    ints = []
    for d in dbids:
        try:
            ints.append(int(d))
        except (TypeError, ValueError):
            continue
    if not ints:
        return {}
    rows = graph.run(
        """
        UNWIND $dbids AS dbid
        MATCH (e:DatabaseObject {dbId: dbid})
        RETURN dbid AS dbid, e.stId AS stid
        """,
        dbids=ints,
    ).data()
    return {str(r["dbid"]): r["stid"] for r in rows if r["stid"]}


def neo4j_set_member_stids(stids):
    """For each EntitySet stId, its member species stIds (all levels, matching
    granularity). Used to resolve a set-typed key-output to the member nodes the
    network actually carries — sets no longer survive as nodes now that the
    generator expands them (see LNG _matching_leaves)."""
    from py2neo import Graph
    graph = Graph(NEO4J_URL, auth=(NEO4J_USER, NEO4J_PASSWORD))
    rows = graph.run(
        """
        UNWIND $stids AS s
        MATCH (e {stId: s}) WHERE e:EntitySet
        MATCH (e)-[:hasMember|hasCandidate*1..]->(m)
        RETURN s AS setid, collect(DISTINCT m.stId) AS members
        """,
        stids=list(stids),
    ).data()
    return {r["setid"]: r["members"] for r in rows if r["members"]}


def neo4j_gtpase_readout_stids(stids):
    """For network stIds, find the pure GTP-bound (active) / GDP-bound (inactive)
    GTPase forms, keyed by the GTPase gene symbol.

    Returns {"GTP": {gene: [stid, ...]}, "GDP": {gene: [stid, ...]}}. A node
    counts only if its displayName is exactly ``GENE:GTP [compartment]`` (or
    ``:GDP``) — i.e. the bare active/inactive form, not a downstream
    GTPase:effector complex — so the readout is the cycle's actual output.
    """
    from py2neo import Graph
    import re
    graph = Graph(NEO4J_URL, auth=(NEO4J_USER, NEO4J_PASSWORD))
    rows = graph.run(
        """
        UNWIND $stids AS s
        MATCH (e:DatabaseObject {stId: s})
        WHERE e.displayName CONTAINS ':GTP' OR e.displayName CONTAINS ':GDP'
        RETURN e.stId AS stid, e.displayName AS name
        """,
        stids=list(stids),
    ).data()
    out = {"GTP": {}, "GDP": {}}
    pat = re.compile(r"^([A-Z0-9]+):(GTP|GDP)(?: \[|$)")
    for r in rows:
        m = pat.match(r["name"] or "")
        if not m:
            continue
        gene, tag = m.group(1), m.group(2)
        out[tag].setdefault(gene, []).append(r["stid"])
    return out


def parse_perturbation_columns(header):
    """Curator columns like 'KRAS_0' / 'KRAS_2' → list of (gene, direction, col)."""
    out = []
    for col in header:
        if col in {"key_output", "control"}:
            continue
        m = re.match(r"^(.+)_(0|2)$", col)
        if m:
            out.append((m.group(1), int(m.group(2)), col))
    return out


def load_curator(pathway_name: str, ground_truth: str = "curator"):
    aliases = ("key_output", "key output", "key_outout", "key outout", "key_ouput")
    if ground_truth == "experimental":
        p = EXPERIMENTAL_DIR / f"{pathway_name}_experimental_results.tsv"
    else:
        p = CURATOR_DIR / f"{pathway_name}_reactome_curator_results.tsv"
    if not p.exists():
        return None
    with open(p) as f:
        # Pandas-free: tolerate variable column counts by reading raw and aligning.
        lines = [ln.rstrip("\n").split("\t") for ln in f if ln.strip()]
    if not lines:
        return None
    header = lines[0]
    key_col = None
    for alias in aliases:
        if alias in header:
            key_col = header.index(alias)
            if alias != "key_output":
                header[key_col] = "key_output"
            break
    if key_col is None:
        return None
    rows = []
    ncol = len(header)
    for line in lines[1:]:
        if len(line) < ncol:
            line = line + [""] * (ncol - len(line))
        rows.append(dict(zip(header, line)))
    return header, rows


def solve_via_ds_api(network_json: dict, observations: dict, network_id=None, edge_redirects=None):
    """Call deltasignal /api/solve.

    When ``network_id`` is given (from a prior /api/parse), send only the
    observations and let the server reuse its cached network — avoids
    re-shipping/re-parsing the whole network on every solve (critical for large
    networks). Falls back to sending the full network otherwise.
    """
    if network_id is not None:
        payload = {"network_id": network_id, "observations": observations}
    else:
        payload = {"network": network_json, "observations": observations}
    if edge_redirects:    # specs/122: edges the server redirects to block nodes it pins at 0
        payload["edge_redirects"] = [list(e) for e in sorted(edge_redirects)]
    body = json.dumps(payload).encode()
    req = Request(f"{DS_BASE}/api/solve",
                  data=body,
                  headers={"Content-Type": "application/json"},
                  method="POST")
    timeout_s = int(os.environ.get("DS_SOLVE_TIMEOUT", "600"))
    with urlopen(req, timeout=timeout_s) as r:
        return json.loads(r.read())


def carrier_loop_capacity(network: dict) -> tuple[int, int, int]:
    """(closed free forms listed, root-twin edges closed_twin should add, open free
    forms listed) for one posted network, by the rule of specs/049 amendment 5: a
    twin is a node with the free form's reactome_id (non-empty), no in-edge, and not
    itself a listed free form. The open count lets the specs/077 refusal tell a run
    with no open loop from a rule that did nothing (review 2026-10-22)."""
    table = network.get("carrier_loops") or []
    listed = {str(r["free_uuid"]) for r in table}
    closed = {str(r["free_uuid"]) for r in table if r.get("closed")}
    n_open = len(listed - closed)
    if not closed:
        return 0, 0, n_open
    # the solver strips recycle edges before closed_twin looks for roots (specs/081)
    has_in = {str(e["child_uuid"]) for e in network["edges"] if e.get("edge_type") != RECYCLE_EDGE}
    rid = {str(n["uuid"]): n.get("reactome_id") or None for n in network["nodes"]}
    roots: dict[str, int] = {}
    for u, r in rid.items():
        if r and u not in has_in and u not in listed:
            roots[r] = roots.get(r, 0) + 1
    return len(closed), sum(roots.get(rid.get(f) or "", 0) for f in closed if rid.get(f)), n_open


def parse_pathway_via_ds_api(pathway_dir_name: str) -> dict:
    body = json.dumps({"pathway_id": pathway_dir_name}).encode()
    req = Request(f"{DS_BASE}/api/parse",
                  data=body,
                  headers={"Content-Type": "application/json"},
                  method="POST")
    with urlopen(req, timeout=120) as r:
        return json.loads(r.read())


def refuse_unless_default_model(ds_result: dict, pathway_name: str):
    """Stop when a solve reports that a default rule had no table to act on (a
    build that predates it), so a run cannot score something other than the
    default model. Shared with the specs/021 drug bench."""
    if str(ds_result.get("self_inhibitor_rule", "")).startswith("inert"):
        raise SystemExit(f"{pathway_name}: the solve reports self_inhibitor_rule="
                         f"{ds_result['self_inhibitor_rule']!r} -- the network reached the solver "
                         "without its containment table, so this is not the default model.")
    if ds_result.get("drug_rule") == "inert: no drug table":
        raise SystemExit(f"{pathway_name}: DS_DRUG_MODE=inert but the network has no drugs.csv "
                         "(a build that predates it), so no drug is held (specs/032).")
    if ds_result.get("pathogen_rule") == "inert: no pathogen table":
        raise SystemExit(f"{pathway_name}: DS_PATHOGEN_MODE=inert but the network has no pathogens.csv "
                         "(a build that predates it), so nothing is held (specs/048).")
    # specs/052: fail on the first solve, not after the run: a server that does
    # not report the rule (older code) cannot show which model ran.
    if "zero_supply_rule" not in ds_result:
        raise SystemExit(f"{pathway_name}: the solver did not report zero_supply_rule; "
                         "the model that ran cannot be shown (specs/052)")
    if str(ds_result.get("zero_supply_rule", "")).startswith("hold: "):
        raise SystemExit(f"{pathway_name}: {ds_result['zero_supply_rule']} -- DS_ZERO_SUPPLY_MODE=hold "
                         "needs the network's nodes.csv")
    if str(ds_result.get("sequestration_rule", "")).endswith(": no node table"):
        raise SystemExit(f"{pathway_name}: {ds_result['sequestration_rule']} -- DS_SEQUESTRATION "
                         "needs the network's nodes.csv, so no edge was added (specs/063).")
    if str(ds_result.get("carrier_multistep_rule", "")).startswith("compartment: "):
        raise SystemExit(f"{pathway_name}: {ds_result['carrier_multistep_rule']} -- DS_CARRIER_MULTISTEP="
                         "compartment needs leaf_refs.csv with its modifications column, so no copy was "
                         "joined (specs/107 amendment 1).")
    if str(ds_result.get("carrier_loop_rule", "")).endswith(": no carrier table"):
        raise SystemExit(f"{pathway_name}: {ds_result['carrier_loop_rule']} -- the network has no "
                         "carrier_loops.csv (a build that predates it), so no loop is changed (specs/049).")
    if ds_result.get("cycle_rule") == "balance: no pool table":
        raise SystemExit(f"{pathway_name}: DS_CYCLE_MODE=balance but the network has no pools.csv "
                         "(a build that predates it), so no pool is solved (specs/039).")
    # review 2026-11-05: under DS_CONTEXT_BRIDGE_ORDER=last a bundle with bridges but no context_origin.csv cannot
    # keep the structural rules inside one pathway (specs/133 amendment 1)
    if str(ds_result.get("context_bridge_order", "")).endswith(": no origin table"):
        raise SystemExit(f"{pathway_name}: {ds_result['context_bridge_order']} -- DS_CONTEXT_BRIDGE_ORDER=last needs "
                         "the bundle's context_origin.csv, so rule edges between pathways were not dropped "
                         "(specs/133 amendment 1).")


PIN_NETWORK_ROOT = os.environ.get("DS_PIN_NETWORK_ROOT", "")   # specs/051; empty = the served catalog
# specs/170: the curated network (a literature bundle's `without` arm). A node it contains is a root exactly when it
# is a root there; literature nodes are roots by the network as served. Empty = off.
PIN_CURATED_ROOT = os.environ.get("DS_PIN_CURATED_ROOT", "")


CONTEXT_BRIDGE = "context_bridge"   # specs/056, bench/context_build.py
# specs/081: a recycle edge closes a modification cycle for the solver's pool and
# carries no value, so it never makes a node a non-root.
RECYCLE_EDGE = "recycle"


def context_label() -> str:
    """'-' for an ordinary build; for a specs/056 context build, its base and
    hub cutoff, so the log says which protocol was scored."""
    try:
        b = json.load(open(CATALOG_ROOT / "BUILD.json"))
    except (OSError, ValueError):
        return "-"
    if "context_of" not in b:
        return "-"
    return (f"{b['context_of']}+hub{b.get('context_hub')}"
            + ("" if b.get("context_feedback", True) else ",feed-in")
            + ("" if b.get("context_pruned", True) else ",unpruned"))


def context_own_uuids(pathway_dir: Path):
    """specs/056: the uuids of the pathway itself in a context build (its
    readouts are scored on these only), or None outside a context build."""
    f = Path(pathway_dir) / "context_own.csv"
    if not f.exists():
        return None
    with open(f, newline="") as fh:
        return {r["uuid"] for r in csv.DictReader(fh)}


def pin_network_dir(pathway_dir: Path) -> Path:
    if not PIN_NETWORK_ROOT:
        return pathway_dir
    d = Path(PIN_NETWORK_ROOT) / Path(pathway_dir).name
    if not (d / "logic_network.csv").exists():
        raise SystemExit(f"DS_PIN_NETWORK_ROOT={PIN_NETWORK_ROOT}: no {Path(pathway_dir).name}/logic_network.csv")
    # Another build re-mints every uuid. The served uuids would then all have
    # in-degree 0 in the pin network, every occurrence would count as a root,
    # and the run would be DS_PIN_SCOPE=all without saying so (review 2026-10-13).
    if _node_uuids(d) != _node_uuids(Path(pathway_dir)):
        raise SystemExit(f"DS_PIN_NETWORK_ROOT={PIN_NETWORK_ROOT}: {d.name}/nodes.csv does not list the served "
                         "network's nodes; the pin network must be the same build's nodes, rewired or not")
    return d


def _node_uuids(pathway_dir: Path) -> set:
    with open(pathway_dir / "nodes.csv", newline="") as f:
        return {r["uuid"] for r in csv.DictReader(f)}


def root_indegree(rows) -> Counter:
    """In-degrees that decide which nodes are roots (in-degree 0), from edge rows (dicts with source_id, target_id and
    edge_type). The one definition of a root: pin_occurrences reads it, and so does bench/context_build.py, whose
    curated bridges may only enter a root (review 2026-11-05)."""
    indeg = Counter()
    ignored_in, has_out = set(), set()
    for row in rows:
        if row.get("edge_type") == RECYCLE_EDGE:
            continue
        has_out.add(row["source_id"])
        # specs/056: a context bridge feeds a root copy from another
        # pathway's producer. Roots are read without them, so a gene is
        # pinned at the same forms with and without context, in each
        # pathway of the context.
        if row.get("edge_type") == CONTEXT_BRIDGE:
            continue
        if PIN_ROOT_IGNORE and row.get("edge_type") == PIN_ROOT_IGNORE:
            ignored_in.add(row["target_id"])
            continue   # specs/058
        indeg[row["target_id"]] += 1
    # Week review 2026-10-15: a form fed only by depletion counts as a root only
    # if it feeds something. A depletion-fed dead end would make the case valid
    # while moving nothing, and block the specs/024 fallback (which requires an
    # out-edge for the same reason).
    for u in ignored_in - has_out:
        if indeg[u] == 0:
            indeg[u] = 1
    return indeg


def _edge_key(row) -> tuple:
    return row["source_id"], row["target_id"], row.get("edge_type", ""), row.get("pos_neg", "")


def curated_pin_rows(pathway_dir: Path, rows) -> list:
    """specs/170: `rows` without the edges into a curated node that the curated network (DS_PIN_CURATED_ROOT) does not
    have, so no literature edge decides whether a curated node is pinned. Edges into literature nodes and out of
    curated ones are kept. Off (rows unchanged) when DS_PIN_CURATED_ROOT is empty."""
    rows = list(rows)
    if not PIN_CURATED_ROOT:
        return rows
    d = Path(PIN_CURATED_ROOT) / Path(pathway_dir).name
    if not (d / "logic_network.csv").exists():
        raise SystemExit(f"DS_PIN_CURATED_ROOT={PIN_CURATED_ROOT}: no {Path(pathway_dir).name}/logic_network.csv")
    curated_nodes = _node_uuids(d)
    if not curated_nodes <= _node_uuids(Path(pathway_dir)):
        raise SystemExit(f"DS_PIN_CURATED_ROOT={PIN_CURATED_ROOT}: {d.name}/nodes.csv lists nodes the served network "
                         "lacks; the curated network must be the same build's curated part")
    with open_network(d) as f:
        curated_edges = {_edge_key(r) for r in csv.DictReader(f)}
    return [r for r in rows if r["target_id"] not in curated_nodes or _edge_key(r) in curated_edges]


def pin_occurrences(pathway_dir: Path, gene_to_uuids: dict, gene_to_stids: dict):
    """The nodes to pin for each gene under DS_PIN_SCOPE, and the network's
    in-degrees. `gene_to_uuids` is every node that is or contains the gene.
    Shared by the curator bench and the specs/021 drug bench, so both pin by
    one rule.

    Under DS_PIN_NETWORK_ROOT (specs/051 rewired null) the pins are read from
    that catalog's copy of the pathway instead, so a rewired network is
    perturbed at exactly the real network's nodes. Under DS_PIN_CURATED_ROOT
    (specs/170) a curated node is pinned as the curated network pins it."""
    served_dir = pathway_dir
    pathway_dir = pin_network_dir(pathway_dir)
    with open_network(pathway_dir) as f:
        pin_rows = curated_pin_rows(served_dir, csv.DictReader(f))
    indeg = root_indegree(pin_rows)
    if PIN_SCOPE == "entry":
        pin_adj = build_adjacency(pathway_dir)
        gene_to_uuids = {g: entry_occurrences(us, pin_adj) if us else us
                         for g, us in gene_to_uuids.items()}
    elif PIN_SCOPE in ("root", "root_cycle"):
        roots = {g: root_occurrences(us, indeg) for g, us in gene_to_uuids.items()}
        if PIN_SCOPE == "root_cycle" and any(us and not roots[g] for g, us in gene_to_uuids.items()):
            inc, fwd, ident = defaultdict(list), defaultdict(list), {}
            for row in pin_rows:
                if row.get("edge_type") in (CONTEXT_BRIDGE, RECYCLE_EDGE):
                    continue
                inc[row["target_id"]].append((row["source_id"], row.get("edge_type", "")))
                fwd[row["source_id"]].append(row["target_id"])
            nodes_csv = pathway_dir / "nodes.csv"
            if nodes_csv.exists():
                with open(nodes_csv) as f:
                    ident = {r["uuid"]: r["diagram_entity_id"] for r in csv.DictReader(f)}
            for g, us in gene_to_uuids.items():
                if us and not roots[g]:
                    own_stids = set(gene_to_stids.get(g, []))
                    own = {u for u in us if ident.get(u) in own_stids}
                    roots[g] = recycled_root_occurrences(us, own, inc, fwd)
        gene_to_uuids = roots
    return gene_to_uuids, indeg


def run_pathway(pathway_id: str, pathway_name: str, gene_to_stids_cache=None,
                ground_truth: str = "curator") -> dict:
    pathway_dir = find_pathway_dir(pathway_id)
    if pathway_dir is None:
        return {"status": "no_network", "name": pathway_name, "id": pathway_id}

    curator = load_curator(pathway_name, ground_truth=ground_truth)
    if curator is None:
        return {"status": f"no_{ground_truth}_file", "name": pathway_name, "id": pathway_id}
    header, rows = curator

    stid_to_uuids = load_stid_to_uuids(pathway_dir)
    entity_reaction_proxies = load_entity_reaction_proxies(pathway_dir)
    output_entities = load_output_entities(pathway_dir) if KO_AGG == "mean_entity" else {}
    perturbations = parse_perturbation_columns(header)

    gene_names = sorted({g for g, _, _ in perturbations})

    if gene_to_stids_cache is not None and pathway_name in gene_to_stids_cache:
        gene_to_stids = gene_to_stids_cache[pathway_name]
    else:
        lookup = {g: GENE_NAME_CORRECTIONS.get((pathway_name, g), g) for g in gene_names}
        found = neo4j_gene_to_stids(sorted(set(lookup.values())))
        gene_to_stids = {g: found.get(lookup[g], []) for g in gene_names}
        if gene_to_stids_cache is not None:
            gene_to_stids_cache[pathway_name] = gene_to_stids

    gene_to_uuids = {}
    for g in gene_names:
        uuids = []
        for sid in gene_to_stids.get(g, []):
            uuids.extend(stid_to_uuids.get(sid, []))
        gene_to_uuids[g] = uuids
    gene_to_uuids, indeg = pin_occurrences(pathway_dir, gene_to_uuids, gene_to_stids)
    # Record what was actually pinned, so a run's protocol is on the record
    # rather than inferred from its flags (specs/023: 89% of pins had silently
    # become mid-pathway complexes for two months).
    # specs/032: a pin on a drug node would override its inert hold and carry
    # the perturbation through the drug, so count them (expected 0).
    drug_uuids = set()
    drugs_csv = pathway_dir / "drugs.csv"
    if drugs_csv.exists():
        with open(drugs_csv) as f:
            for r in csv.DictReader(f):
                drug_uuids.update(stid_to_uuids.get(r["stable_id"], []))
    for us in gene_to_uuids.values():
        PIN_TALLY["perturbations"] += bool(us)
        PIN_TALLY["pinned"] += len(set(us))
        PIN_TALLY["pinned_roots"] += sum(1 for u in set(us) if indeg[u] == 0)
        PIN_TALLY["pinned_drugs"] += sum(1 for u in set(us) if u in drug_uuids)

    # Resolve key_output dbIds to their REAL stIds (may be R-ALL-, R-NUL-, not
    # just R-HSA-) so species that are genuinely in the network are found.
    dbid_to_stid = neo4j_dbid_to_stid({str(r["key_output"]) for r in rows})

    own_uuids = context_own_uuids(pathway_dir)
    key_output_uuids = {}
    key_output_groups = {}   # specs/105: ko -> uuids grouped by curated entity
    for r in rows:
        ko = str(r["key_output"])
        if ko and ko not in key_output_uuids:
            # Try the resolved stId first, then the historical R-HSA-{ko} guess.
            candidate_sids = []
            resolved = dbid_to_stid.get(ko)
            if resolved:
                candidate_sids.append(resolved)
            if f"R-HSA-{ko}" not in candidate_sids:
                candidate_sids.append(f"R-HSA-{ko}")
            # The resolution ladder itself lives in resolve_key_output
            # (specs/141 extracted it so the engine port is gated against
            # exactly this code).
            uuids, groups, _basis, _members = resolve_key_output(
                candidate_sids, stid_to_uuids, entity_reaction_proxies,
                output_entities, own_uuids=own_uuids)
            key_output_uuids[ko] = uuids
            key_output_groups[ko] = groups

    # Optional key-output remap for recurated pathways (see DS_KO_REMAP). Build
    # the perturbed-gene → active/inactive-form lookup from the network's own
    # nodes, plus a pooled fallback for upstream-regulator perturbations.
    gtpase_readout = None
    if KO_REMAP and any(ko in GENERIC_GTPASE_READOUTS for ko in key_output_uuids):
        readout_stids = neo4j_gtpase_readout_stids(list(stid_to_uuids.keys()))
        per_gene = {"GTP": {}, "GDP": {}}
        pooled = {"GTP": [], "GDP": []}
        for tag in ("GTP", "GDP"):
            for g, sids in readout_stids[tag].items():
                us = [u for sid in sids for u in stid_to_uuids.get(sid, [])]
                per_gene[tag][g] = us
                pooled[tag].extend(us)
        gtpase_readout = (per_gene, pooled)
        print(f"    [KO_REMAP] {pathway_name}: mapped generic RhoGTPase readouts "
              f"to {len(per_gene['GTP'])} GTP / {len(per_gene['GDP'])} GDP paralog "
              f"forms (pooled fallback {len(pooled['GTP'])}/{len(pooled['GDP'])} uuids)",
              flush=True)

    parsed = parse_pathway_via_ds_api(pathway_dir.name)
    if parsed.get("status") != "success":
        return {"status": "parse_failed", "name": pathway_name, "error": parsed.get("message")}
    # The server resolves `pathway_id` against ITS OWN catalog mount, while
    # every uuid below comes from DS_CATALOG_ROOT. Nothing checks that those two
    # point at the same catalog build, and uuids are regenerated per build — two
    # builds of the same pathway share NONE. When they diverge, every
    # observation silently matches no node, nothing is perturbed, and every
    # readout reports baseline: a full run of 23,908 cases with a single
    # distinct predicted value, scored and reported as if it meant something.
    # Cost two benchmark runs before it was spotted. Fail loudly instead.
    server_uuids = {str(n["uuid"]) for n in parsed["nodes"]}
    local_uuids = {u for uus in stid_to_uuids.values() for u in uus}
    if local_uuids and not (server_uuids & local_uuids):
        raise SystemExit(
            f"\nCATALOG MISMATCH on {pathway_dir.name}:\n"
            f"  the API server's network has {len(server_uuids)} uuids, this "
            f"script resolved {len(local_uuids)} from\n"
            f"  DS_CATALOG_ROOT={CATALOG_ROOT}, and they share NONE.\n"
            f"  The server loads pathway_id from its own mount — set "
            f"PATHWAY_CATALOG to the same\n"
            f"  catalog and recreate the container, or every prediction will "
            f"be baseline.\n")

    edges = parsed["edges"]
    # Diagnostic A/B: drop synthetic boundary edges (assembly/dissociation) of a
    # given type at solve time, to isolate their effect without regenerating.
    skip_pairs = set()
    if SKIP_EDGE_TYPES:
        skip_pairs |= load_edge_pairs(pathway_dir, SKIP_EDGE_TYPES)
    if SKIP_SELF_CONTAINED_INHIBITORS:
        skip_pairs |= self_contained_inhibitor_pairs(pathway_dir)
    if SIBLING_REGULATORS == "member_only":
        skip_pairs |= sibling_regulator_pairs(pathway_dir)
    if COMPOSITION_FILTER == "acyclic":
        skip_pairs |= cycle_closing_composition_pairs(pathway_dir)
    if skip_pairs:
        edges = [e for e in edges
                 if (str(e["parent_uuid"]), str(e["child_uuid"])) not in skip_pairs]
    if DEDUP_ACTIVATORS:
        drop = duplicate_activator_edges(edges)
        if drop:
            edges = [e for i, e in enumerate(edges) if i not in drop]
    # containment and cofactor_stids travel with a POSTed network, or an arm that
    # drops edges would also silently switch off the self-inhibitor rule and the
    # bundle's cofactor list (the solve would report self_inhibitor_rule inert).
    network_payload = {"nodes": parsed["nodes"], "edges": edges, "pathways": parsed["pathways"],
                       "containment": parsed.get("containment"),
                       "cofactor_stids": parsed.get("cofactor_stids"),
                       # specs/032: without it an edge-drop arm under DS_DRUG_MODE=inert
                       # reached the solver with no drug table (review of the branch).
                       "drug_stids": parsed.get("drug_stids"),
                       "pathogen_stids": parsed.get("pathogen_stids"),
                       "carrier_loops": parsed.get("carrier_loops"),
                       # week review 2026-10-15: without these an edge-modifying
                       # arm solved iterated loops and was refused as "no pool table"
                       "pools": parsed.get("pools"),
                       "node_leaves": parsed.get("node_leaves")}
    # Use the server-cached network by id (fast: send only observations per
    # solve). But if SKIP_EDGE_TYPES modified the edges above, the cached
    # network is stale, so send the full modified payload instead.
    modified = (bool(SKIP_EDGE_TYPES) or SKIP_SELF_CONTAINED_INHIBITORS or DEDUP_ACTIVATORS
                or SIBLING_REGULATORS != "off" or COMPOSITION_FILTER != "off")
    solve_network_id = parsed.get("network_id") if not modified else None
    closed_listed, twins_possible, open_listed = carrier_loop_capacity(network_payload)   # per solve, below

    total = 0
    correct = 0
    valid_total = 0
    valid_correct = 0
    confusion = Counter()
    case_log = []
    failure_categories = Counter()
    adj = build_adjacency(pathway_dir)
    reachable_cache: dict = {}
    skew_cache: dict = {}

    # One solve per (gene, direction). Cache the result then read every
    # key_output for that perturbation.
    # specs/186 amendment 27: the pathway's absent-at-rest genes, held at 0 in every solve, and the rest solve
    absent_obs = {}
    rest_activities = None
    absent_genes = ABSENT_BY_PATHWAY.get(_pathway_stid(pathway_id), [])
    for g_absent in absent_genes:
        g_uuids = gene_to_uuids.get(g_absent) or []
        if not g_uuids:
            raise SystemExit(f"{pathway_name}: {g_absent} is listed absent at rest ({ABSENT_AT_REST}) but has no "
                             "starting copy this benchmark can pin; fix the table or the gene name")
        absent_obs.update({u: [0.0, PIN_CONFIDENCE] for u in g_uuids})
    if absent_obs:
        try:
            rest_result = solve_via_ds_api(network_payload, absent_obs, network_id=solve_network_id)
        except (HTTPError, URLError) as e:
            return {"status": "solve_failed", "name": pathway_name, "error": str(e)}
        if rest_result.get("status") != "success":
            return {"status": "solve_error", "name": pathway_name, "error": rest_result.get("message")}
        rest_activities = rest_result.get("node_activities") or {}
        SOLVE_TALLY["rest_solves"] += 1
        SOLVE_TALLY["rest_converged"] += bool(rest_result.get("converged"))
        SOLVE_TALLY["absent_nodes"] += len(absent_obs)

    for gene, direction, col in perturbations:
        uuids = gene_to_uuids.get(gene, [])
        ds_result = None
        if uuids:
            ui_value = (PERTURB_UI_DOWN if direction == DOWN else PERTURB_FOLD_UP) / CEILING * 100.0
            obs = dict(absent_obs)
            obs.update({u: [ui_value, PIN_CONFIDENCE] for u in uuids})
            try:
                ds_result = solve_via_ds_api(network_payload, obs, network_id=solve_network_id)
            except (HTTPError, URLError) as e:
                return {"status": "solve_failed", "name": pathway_name, "error": str(e)}
            if ds_result.get("status") != "success":
                return {"status": "solve_error", "name": pathway_name,
                        "error": ds_result.get("message")}

        if ds_result:
            refuse_unless_default_model(ds_result, pathway_name)
            served = ds_result.get("resting_baseline", 0.01)   # a server from before specs/124 rests at 0.01
            if abs(float(served) - BASELINE) > 1e-12 * BASELINE:
                raise SystemExit(f"{pathway_name}: the server rests nodes at {served}, this bench expects "
                                 f"DS_BASELINE={BASELINE}; set both (run_arm.sh --server and --bench).")
        ref_activities = []
        for dose in (reference_doses(direction == DOWN) if ds_result else []):
            ref_ui = dose / CEILING * 100.0
            try:
                ref_result = solve_via_ds_api(network_payload, {u: [ref_ui, PIN_CONFIDENCE] for u in uuids},
                                              network_id=solve_network_id)
            except (HTTPError, URLError) as e:
                return {"status": "solve_failed", "name": pathway_name, "error": str(e)}
            if ref_result.get("status") != "success":
                return {"status": "solve_error", "name": pathway_name, "error": ref_result.get("message")}
            ref_activities.append(ref_result.get("node_activities") or {})
            SOLVE_TALLY["reference_solves"] += 1
            SOLVE_TALLY["reference_converged"] += bool(ref_result.get("converged"))
        if ds_result:
            SOLVE_TALLY["solves"] += 1
            SOLVE_TALLY[f"carrier_loop_rule={ds_result.get('carrier_loop_rule', 'unknown')}"] += 1
            SOLVE_TALLY["carrier_loop_forms"] += int(ds_result.get("carrier_loop_forms") or 0)
            SOLVE_TALLY["carrier_loop_twin_edges"] += int(ds_result.get("carrier_loop_twin_edges") or 0)
            SOLVE_TALLY[f"carrier_loop_open_rule={ds_result.get('carrier_loop_open_rule', 'unknown')}"] += 1
            SOLVE_TALLY["carrier_loop_open_edges"] += int(ds_result.get("carrier_loop_open_edges") or 0)
            SOLVE_TALLY["cycle_shared_nodes"] += int(ds_result.get("cycle_shared_nodes") or 0)
            SOLVE_TALLY["converged"] += bool(ds_result.get("converged"))
            # specs/059-061, defaults since 2026-10-15 (week review): record which
            # own-product and twin rules ran, as for every other default rule.
            SOLVE_TALLY[f"depletion_own_product={ds_result.get('depletion_own_product', 'unknown')}"] += 1
            SOLVE_TALLY["own_source_depletions"] += int(ds_result.get("own_source_depletions") or 0)
            SOLVE_TALLY[f"recycled_twin_rule={ds_result.get('recycled_twin_rule', 'unknown')}"] += 1
            SOLVE_TALLY["recycled_twin_edges"] += int(ds_result.get("recycled_twin_edges") or 0)
            SOLVE_TALLY[f"rna_twin_rule={ds_result.get('rna_twin_rule', 'unknown')}"] += 1
            SOLVE_TALLY["rna_twin_edges"] += int(ds_result.get("rna_twin_edges") or 0)
            # specs/133: which order the solver's rules saw context bridges in
            SOLVE_TALLY[f"context_bridge_order={ds_result.get('context_bridge_order', 'unknown')}"] += 1
            SOLVE_TALLY["context_bridges"] += int(ds_result.get("context_bridges") or 0)
            SOLVE_TALLY["context_cross_edges"] += int(ds_result.get("context_cross_edges") or 0)
            # specs/107: metabolite pools and multi-step carriers (off by default)
            SOLVE_TALLY[f"metabolite_pools_rule={ds_result.get('metabolite_pools_rule', 'unknown')}"] += 1
            SOLVE_TALLY["metabolite_pools"] += int(ds_result.get("metabolite_pools") or 0)
            SOLVE_TALLY[f"carrier_multistep_rule={ds_result.get('carrier_multistep_rule', 'unknown')}"] += 1
            SOLVE_TALLY["carrier_multistep_rows"] += int(ds_result.get("carrier_multistep_rows") or 0)
            if not ds_result.get("converged"):
                SOLVE_TALLY["scored_unconverged"] += 1
            SOLVE_TALLY[f"drug_rule={ds_result.get('drug_rule', 'unknown')}"] += 1
            SOLVE_TALLY["drugs_held"] += int(ds_result.get("drugs_held") or 0)
            SOLVE_TALLY["drugs_listed"] += len(parsed.get("drug_stids") or [])
            SOLVE_TALLY[f"pathogen_rule={ds_result.get('pathogen_rule', 'unknown')}"] += 1
            SOLVE_TALLY["pathogens_held"] += int(ds_result.get("pathogens_held") or 0)
            SOLVE_TALLY[f"ubiquitin_rule={ds_result.get('ubiquitin_rule', 'unknown')}"] += 1
            SOLVE_TALLY["ubiquitin_held"] += int(ds_result.get("ubiquitin_held") or 0)
            # how many listed stable ids this solve's network carried: a run whose
            # pathways list none (most do) holds nothing under the default by design
            SOLVE_TALLY["pathogens_listed"] += len(parsed.get("pathogen_stids") or [])
            # specs/049: what this network's carrier table makes possible, counted here
            # independently of the solver: closed free forms, and root copies of their
            # entity. A subset of pathways with none of either legitimately changes nothing.
            SOLVE_TALLY["carrier_closed_listed"] += closed_listed
            SOLVE_TALLY["carrier_twins_possible"] += twins_possible
            SOLVE_TALLY["carrier_open_listed"] += open_listed
            SOLVE_TALLY[f"zero_supply_rule={ds_result.get('zero_supply_rule', 'unknown')}"] += 1
            SOLVE_TALLY["zero_supply_held"] += int(ds_result.get("zero_supply_held") or 0)
            SOLVE_TALLY["zero_supply_leaves"] += int(ds_result.get("zero_supply_leaves") or 0)
            SOLVE_TALLY[f"conserved_rule={ds_result.get('conserved_rule', 'unknown')}"] += 1
            SOLVE_TALLY[f"cycle_rule={ds_result.get('cycle_rule', 'unknown')}"] += 1
            SOLVE_TALLY["cycle_pools_solved"] += int(ds_result.get("cycle_pools_solved") or 0)
            SOLVE_TALLY["recycle_edges"] += int(ds_result.get("recycle_edges") or 0)   # specs/081
            SOLVE_TALLY["self_activators"] += int(ds_result.get("self_activators") or 0)   # specs/083
            SOLVE_TALLY["carrier_component_edges"] += int(ds_result.get("carrier_component_edges") or 0)   # specs/084
            SOLVE_TALLY[f"carrier_component_rule={ds_result.get('carrier_component_rule', 'unknown')}"] += 1
            SOLVE_TALLY[f"self_activator_rule={ds_result.get('self_activator_rule', 'unknown')}"] += 1
            SOLVE_TALLY["cycle_pools_multistep"] += int(ds_result.get("cycle_pools_multistep") or 0)
            SOLVE_TALLY[f"cycle_carriers={ds_result.get('cycle_carriers', 'unknown')}"] += 1
            SOLVE_TALLY["cycle_carriers_held"] += int(ds_result.get("cycle_carriers_held") or 0)
            # specs/071: which edges the pool supply test follows, and how many
            # producers it kept because the pool reaches them only by regulation.
            SOLVE_TALLY[f"pool_supply_reach={ds_result.get('pool_supply_reach', 'unknown')}"] += 1
            SOLVE_TALLY["cycle_supply_regulated_kept"] += int(ds_result.get("cycle_supply_regulated_kept") or 0)
            SOLVE_TALLY[f"pool_supply_and={ds_result.get('pool_supply_and', 'unknown')}"] += 1
            SOLVE_TALLY["cycle_supply_and_groups"] += int(ds_result.get("cycle_supply_and_groups") or 0)
            SOLVE_TALLY[f"pool_base_weight={ds_result.get('pool_base_weight', 'unknown')}"] += 1
            SOLVE_TALLY[f"carrier_loop_moves={ds_result.get('carrier_loop_moves', 'unknown')}"] += 1
            SOLVE_TALLY["cycle_bases_split"] += int(ds_result.get("cycle_bases_split") or 0)
            # specs/072: which producers count as a carrier's release steps.
            SOLVE_TALLY[f"cycle_carrier_release={ds_result.get('cycle_carrier_release', 'unknown')}"] += 1
            SOLVE_TALLY["cycle_carrier_release_added"] += int(ds_result.get("cycle_carrier_release_added") or 0)
            # specs/075: carriers the drives re-evaluate.
            SOLVE_TALLY[f"cycle_reeval_carrier_rule={ds_result.get('cycle_reeval_carrier_rule', 'unknown')}"] += 1
            SOLVE_TALLY["cycle_reeval_carriers"] += int(ds_result.get("cycle_reeval_carriers") or 0)
            # specs/013 amendment 3: sweep order, and adjacent reactions in a
            # cyclic component it could not tell apart (they keep label order).
            SOLVE_TALLY[f"scc_order={ds_result.get('scc_order', 'unknown')}"] += 1
            SOLVE_TALLY["scc_order_ties_max"] = max(SOLVE_TALLY["scc_order_ties_max"],
                                                    int(ds_result.get("scc_order_ties") or 0))
            SOLVE_TALLY["conserved_held"] += int(ds_result.get("conserved_held") or 0)
            SOLVE_TALLY[f"self_fed_rule={ds_result.get('self_fed_rule', 'unknown')}"] += 1
            SOLVE_TALLY["self_fed_edges_held"] += int(ds_result.get("self_fed_edges_held") or 0)
            SOLVE_TALLY[f"self_inhibitor_leaves={ds_result.get('self_inhibitor_leaves', 'unknown')}"] += 1
            SOLVE_TALLY["self_inhibitor_leaf_pairs"] += int(ds_result.get("self_inhibitor_leaf_pairs") or 0)
            SOLVE_TALLY[f"self_inhibitor_copies={ds_result.get('self_inhibitor_copies', 'unknown')}"] += 1
            SOLVE_TALLY["self_inhibitor_copy_pairs"] += int(ds_result.get("self_inhibitor_copy_pairs") or 0)
            # specs/066: the non-converged fallback and what it did.
            SOLVE_TALLY[f"nonconv_fallback={ds_result.get('nonconv_fallback', 'unknown')}"] += 1
            for k in ("nonconv_components", "nonconv_improved", "nonconv_rescued", "nonconv_skipped_pools"):
                SOLVE_TALLY[k] += int(ds_result.get(k) or 0)
            # specs/073: pool components re-solved jointly.
            SOLVE_TALLY[f"nonconv_pools={ds_result.get('nonconv_pools', 'unknown')}"] += 1
            for k in ("nonconv_pool_components", "nonconv_pool_improved", "nonconv_pool_rescued"):
                SOLVE_TALLY[k] += int(ds_result.get(k) or 0)
            # specs/076: restarts of the fallback.
            SOLVE_TALLY[f"nonconv_restarts_max={ds_result.get('nonconv_restarts_max', 'unknown')}"] += 1
            for k in ("nonconv_restarts", "nonconv_restart_rescued"):
                SOLVE_TALLY[k] += int(ds_result.get(k) or 0)
        activities = ds_result.get("node_activities", {}) if ds_result else {}
        # per-case convergence (week review 2026-10-15): a prediction from a solve
        # that stopped at the iteration cap is flagged in the case dump.
        solve_conv = "" if not ds_result else str(int(bool(ds_result.get("converged"))))
        solve_res = "" if not ds_result or ds_result.get("residual") is None else f"{float(ds_result['residual']):.3g}"

        for r in rows:
            ko = str(r["key_output"])
            ko_uuids = key_output_uuids.get(ko, [])
            # Remap a generic RhoGTPase readout to the perturbed gene's own
            # active/inactive form, falling back to the pooled union of all such
            # forms when the perturbed gene is an upstream regulator (no self form).
            if gtpase_readout is not None and ko in GENERIC_GTPASE_READOUTS:
                tag = GENERIC_GTPASE_READOUTS[ko]
                per_gene, pooled = gtpase_readout
                # Perturbed gene IS a GTPase → read its own active/inactive form
                # (clean, faithful). Upstream regulator (GEF/GAP/GDI) → the pooled
                # union (the original generic-readout semantics). Note: regulator
                # cases are limited not by this mapping but by a genuine coarse→fine
                # divergence — v97 encodes regulatory redundancy (multiple GEFs/GAPs
                # per GTPase, OR logic) that the pooled 2019 curator model lacked, so
                # single-regulator perturbation legitimately doesn't move the readout.
                ko_uuids = per_gene[tag].get(gene) or pooled[tag]
            try:
                expected = int(r[col])
            except (KeyError, ValueError):
                continue
            if expected == -999:
                continue
            # Predict by aggregating the key-output's UUID activities. A species
            # can map to many UUIDs (position-aware variants / multiple producing
            # reactions); how we collapse them matters. DS_KO_AGG selects:
            #   max     — any context active ⇒ present (lax for knockouts)
            #   mean    — average across contexts (default, specs/027)
            #   min     — all contexts must hold (strict; sensitive to knockouts)
            #   extreme — the value deviating most from baseline (handles UP&DOWN)
            if uuids and ko_uuids:
                def _aggregate(act):
                    vals = [act.get(u, BASELINE) for u in ko_uuids]
                    if KO_AGG == "mean_entity" and ko_uuids is key_output_uuids.get(ko):
                        return entity_mean({u: act.get(u, BASELINE) for u in ko_uuids},
                                           key_output_groups.get(ko) or [ko_uuids])
                    if KO_AGG in ("mean", "mean_entity"):
                        return sum(vals) / len(vals)
                    if KO_AGG == "min":
                        return min(vals)
                    if KO_AGG == "extreme":
                        return max(vals, key=lambda v: abs(v - BASELINE))
                    return max(vals)
                agg = _aggregate(activities)
                pred_ui = agg * CEILING   # fold over rest; CEILING is exactly 100.0 at the default
                if rest_activities is not None:
                    rest = _aggregate(rest_activities)
                    if rest > 0:
                        pred_ui = agg / rest   # fold over the pathway's resting state (absent genes held at 0)
                if ref_activities:
                    fold = reference_fold(agg, [_aggregate(a) for a in ref_activities])
                    SOLVE_TALLY["reference_readouts"] += 1
                    if fold is not None:
                        pred_ui = fold   # fold over the state a 1% dose of the same pins reaches
                        SOLVE_TALLY["reference_used"] += 1
                predicted = classify(pred_ui)
            else:
                pred_ui = 1.0  # default NORMAL
                predicted = NORMAL  # gene or key_output not in network

            total += 1
            is_valid = bool(uuids) and bool(ko_uuids)
            excl = "" if is_valid else release_skew_reason(
                pathway_id, pathway_name, gene, uuids, gene_to_stids, ko, ko_uuids, dbid_to_stid, skew_cache)
            if is_valid:
                valid_total += 1
            if predicted == expected:
                correct += 1
                if is_valid:
                    valid_correct += 1
            confusion[(predicted, expected)] += 1
            cat = "pass"
            if predicted != expected:
                if gene not in reachable_cache:
                    reachable_cache[gene] = reachable_from(adj, set(uuids))
                cat = categorize_failure(predicted, expected, uuids, ko_uuids,
                                         reachable_cache[gene])
                failure_categories[cat] += 1
            case_log.append((gene, direction, ko, predicted, expected, is_valid,
                             len(uuids), len(ko_uuids), cat, pred_ui,
                             "|".join(sorted(set(uuids))), "|".join(sorted(set(ko_uuids))), excl,
                             solve_conv, solve_res))

    return {
        "status": "ok",
        "name": pathway_name,
        "id": pathway_id,
        "total": total,
        "correct": correct,
        "accuracy": correct / total if total else 0.0,
        "valid_total": valid_total,
        "valid_correct": valid_correct,
        "valid_accuracy": valid_correct / valid_total if valid_total else 0.0,
        "confusion": dict(confusion),
        "failure_categories": dict(failure_categories),
        "n_perturbations": len(perturbations),
        "n_key_outputs": len(key_output_uuids),
        "case_log": case_log,
    }


def subset_catalog(build_json: Path, catalog_list: Path) -> bool:
    """True when the build was asked for fewer pathways than the catalog list (a variant build of a few
    pathways, specs/166). Liveness guards that need a rule to fire somewhere cannot hold on such a build,
    as on a --limit smoke run."""
    try:
        req = json.loads(Path(build_json).read_text()).get("pathways_requested")
    except (OSError, ValueError):
        return False
    n = len(req) if isinstance(req, list) else (int(req) if req is not None else None)
    if n is None:
        return False
    full = sum(1 for line in open(catalog_list) if line.startswith("R-HSA-"))
    return n < full


def network_edge_count(pathway_id: str) -> int:
    d = find_pathway_dir(pathway_id)
    if d is None:
        return -1
    f = d / "logic_network.csv"
    if not f.exists():
        return -1
    # Subtract 1 for the header row. Boundary edges count (specs/044).
    with open_network(d) as fh:
        return sum(1 for _ in fh) - 1


def summary_metrics(confusion: Mapping[tuple, int]) -> dict:
    """Per-class precision/recall/F1 and the aggregates, from a confusion map.

    `confusion` is keyed (predicted, expected) — the orientation
    `run_pathway` writes. The orientation matters and is easy to get wrong
    silently: F1 is symmetric in precision and recall, so transposing the
    matrix leaves macro-F1 and change-F1 IDENTICAL while turning balanced
    accuracy (macro-recall) into macro-precision. Only the recall-derived
    number moves, which is why it is asserted separately in the tests.

    Extracted from main() so the project's primary decision metric can be
    checked against hand-computed values instead of only ever being observed
    on live data.
    """
    def _prf(cls):
        tp = confusion.get((cls, cls), 0)
        fp = sum(confusion.get((cls, e), 0) for e in (DOWN, NORMAL, UP) if e != cls)
        fn = sum(confusion.get((p, cls), 0) for p in (DOWN, NORMAL, UP) if p != cls)
        prec = tp / (tp + fp) if (tp + fp) else 0.0
        rec = tp / (tp + fn) if (tp + fn) else 0.0
        f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0
        return prec, rec, f1

    prf = {c: _prf(c) for c in (DOWN, NORMAL, UP)}
    f1 = {c: prf[c][2] for c in (DOWN, NORMAL, UP)}
    rec = {c: prf[c][1] for c in (DOWN, NORMAL, UP)}
    return {
        "precision": {c: prf[c][0] for c in (DOWN, NORMAL, UP)},
        "recall": rec,
        "f1": f1,
        "macro_f1": sum(f1.values()) / 3,
        "change_f1": (f1[DOWN] + f1[UP]) / 2,
        "balanced_accuracy": sum(rec.values()) / 3,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pathway-list",
                    default=str(MPBIO_ROOT / "pathway_list.tsv"),
                    help="TSV with pathway_id and pathway_name columns")
    ap.add_argument("--report", default="/tmp/deltasignal_vs_mpbiopath.tsv")
    ap.add_argument("--limit", type=int, default=None,
                    help="Process only the first N pathways (smoke test)")
    ap.add_argument("--max-edges", type=int, default=100000,
                    help="Skip pathways larger than this (default 100k, as catalog.sh and run_arm.sh pass; "
                         "RAF_MAP once had 1.6M edges, which choked the HTTP path)")
    ap.add_argument("--ground-truth", choices=["curator", "experimental"],
                    default="curator",
                    help="Which ground truth to compare against. 'experimental' is the "
                         "smaller higher-quality set (only 10 pathways have it).")
    ap.add_argument("--exclude-experimental", action="store_true",
                    help="Drop the 10 pathways that have experimental ground truth "
                         "(use this for the held-out test after tuning on them).")
    ap.add_argument("--dump-cases", default=None,
                    help="Write a per-case TSV (pathway, gene, direction, key_output, "
                         "predicted, expected, valid, n_gene_uuids, n_ko_uuids, category).")
    args = ap.parse_args()

    excluded = set()
    if args.exclude_experimental:
        # Pathway names that have an experimental_results file
        for p in EXPERIMENTAL_DIR.glob("*_experimental_results.tsv"):
            name = p.name.removesuffix("_experimental_results.tsv")
            excluded.add(name)

    # Read the pathway list (same one MP-BioPath uses).
    with open(args.pathway_list) as f:
        header = f.readline().rstrip("\n").split("\t")
        idx_id = header.index("pathway_id")
        idx_name = header.index("pathway_name")
        pathways = []
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) > idx_id and len(cols) > idx_name:
                pathways.append((cols[idx_id], cols[idx_name]))
    pathways = apply_catalog_ids(pathways, Path(__file__).resolve().parent / "catalog_pathways.tsv")

    # Sort ascending by edge count; skip missing, oversized, and excluded.
    sized = []
    for pid, pname in pathways:
        if pname in excluded:
            print(f"  [skip] {pname:55s} excluded (experimental-set, held-out)", flush=True)
            continue
        n = network_edge_count(pid)
        if n < 0:
            print(f"  [skip] {pname:55s} no network", flush=True)
            continue
        if n > args.max_edges:
            print(f"  [skip] {pname:55s} {n} edges > --max-edges {args.max_edges}", flush=True)
            continue
        sized.append((pid, pname, n))
    sized.sort(key=lambda t: t[2])
    pathways = [(pid, pname) for pid, pname, _ in sized]

    if args.limit:
        pathways = pathways[: args.limit]

    subset = subset_catalog(CATALOG_ROOT / "BUILD.json", Path(__file__).resolve().parent / "catalog_pathways.tsv")
    partial = args.limit is not None or subset
    if subset:
        print("Subset catalog: fewer pathways than bench/catalog_pathways.tsv; guards that need a rule to "
              "fire in particular pathways are skipped, as under --limit", flush=True)
    print(f"Running benchmark on {len(pathways)} pathway(s) …", flush=True)
    print(f"Absent at rest: DS_ABSENT_AT_REST={ABSENT_AT_REST or '-'}"
          + (f" ({sum(map(len, ABSENT_BY_PATHWAY.values()))} genes in {len(ABSENT_BY_PATHWAY)} pathways)"
             if ABSENT_AT_REST else ""))
    print(f"Reference: DS_REFERENCE={REFERENCE}" + (f" (nudge {REFERENCE_NUDGE:g})" if REFERENCE == "nudge" else ""))
    print(f"Protocol: DS_PIN_SCOPE={PIN_SCOPE}{' DS_PIN_ROOT_IGNORE=' + PIN_ROOT_IGNORE if PIN_ROOT_IGNORE else ''} DS_PERTURB_UI_DOWN={PERTURB_UI_DOWN:g} "
          f"DS_PERTURB_UI_UP={PERTURB_UI_UP:g} DS_KO_AGG={KO_AGG} "
          f"DS_BASELINE={BASELINE:g} (ceiling {CEILING:g}x, over-expression pin {PERTURB_FOLD_UP:g}x) "
          f"DS_SKIP_EDGE_TYPES={','.join(sorted(SKIP_EDGE_TYPES)) or '-'} "
          f"DS_SIBLING_REGULATORS={SIBLING_REGULATORS} DS_COMPOSITION_FILTER={COMPOSITION_FILTER} "
          f"DS_PIN_NETWORK_ROOT={PIN_NETWORK_ROOT or '-'} DS_PIN_CURATED_ROOT={PIN_CURATED_ROOT or '-'} "
          f"context={context_label()}", flush=True)
    cache = {}
    results = []
    grand_total = 0
    grand_correct = 0
    grand_valid_total = 0
    grand_valid_correct = 0
    grand_confusion = Counter()

    for pid, pname in pathways:
        t0 = time.time()
        res = run_pathway(pid, pname, gene_to_stids_cache=cache,
                          ground_truth=args.ground_truth)
        elapsed = time.time() - t0
        if res["status"] != "ok":
            print(f"  [skip] {pname:50s} {res['status']}", flush=True)
            results.append(res)
            continue
        print(f"  {pname:50s} {res['correct']:5d}/{res['total']:5d} "
              f"({res['accuracy']:.1%}) | valid {res['valid_correct']:5d}/{res['valid_total']:5d} "
              f"({res['valid_accuracy']:.1%}) | {elapsed:.1f}s",
              flush=True)
        grand_total += res["total"]
        grand_correct += res["correct"]
        grand_valid_total += res["valid_total"]
        grand_valid_correct += res["valid_correct"]
        for k, v in res["confusion"].items():
            grand_confusion[k] += v
        results.append(res)

    # --- Imbalance-aware metrics (PRIMARY) ---------------------------------
    # Accuracy is dominated by the majority NORMAL class, so it rewards
    # predicting "no change". macro-F1 (unweighted mean of per-class F1 over
    # DOWN/NORMAL/UP) weights each class equally, so a lazy all-NORMAL
    # predictor scores F1=0 on both change classes. change-F1 (UP+DOWN only)
    # is the "are we actually detecting regulation" guard. These are the
    # numbers to optimize; accuracy is reported below for continuity.
    metrics = summary_metrics(grand_confusion)
    f1 = metrics["f1"]
    macro_f1 = metrics["macro_f1"]
    change_f1 = metrics["change_f1"]
    bal_acc = metrics["balanced_accuracy"]

    print()
    print("=" * 70)
    print(f"DeltaSignal macro-F1 (DOWN/NORM/UP):  {macro_f1:.4f}   "
          f"[PRIMARY — imbalance-aware]")
    print(f"  change-F1 (UP+DOWN only):           {change_f1:.4f}")
    print(f"  balanced accuracy (macro-recall):   {bal_acc:.4f}")
    print(f"  per-class F1: DOWN={f1[DOWN]:.3f}  NORM={f1[NORMAL]:.3f}  UP={f1[UP]:.3f}")
    print(f"DeltaSignal end-to-end accuracy:  "
          f"{grand_correct}/{grand_total} = "
          f"{grand_correct/grand_total*100 if grand_total else 0:.2f}%")
    print(f"Valid-only (gene+ko in network):  "
          f"{grand_valid_correct}/{grand_valid_total} = "
          f"{grand_valid_correct/grand_valid_total*100 if grand_valid_total else 0:.2f}%")
    print()
    print("Confusion (predicted, expected) → count:")
    for (p, e) in sorted(grand_confusion.keys()):
        print(f"  pred={p} exp={e}: {grand_confusion[(p,e)]}")

    grand_failures: Counter = Counter()
    for r in results:
        for k, v in r.get("failure_categories", {}).items():
            grand_failures[k] += v
    if grand_failures:
        print()
        print("Failure categories (where predicted != expected):")
        for k in ("gene_not_in_network", "keyoutput_not_in_network", "no_path",
                  "false_positive_change", "propagator_missed"):
            if k in grand_failures:
                print(f"  {k}: {grand_failures[k]}")

    # Per-pathway report
    with open(args.report, "w") as f:
        f.write("pathway\tid\tstatus\ttotal\tcorrect\taccuracy\tvalid_total\tvalid_correct\tvalid_accuracy\n")
        for r in results:
            if r["status"] != "ok":
                f.write(f"{r['name']}\t{r.get('id','')}\t{r['status']}\t\t\t\t\t\t\n")
                continue
            f.write(f"{r['name']}\t{r['id']}\t{r['status']}\t"
                    f"{r['total']}\t{r['correct']}\t{r['accuracy']:.6f}\t"
                    f"{r['valid_total']}\t{r['valid_correct']}\t{r['valid_accuracy']:.6f}\n")
    print(f"\nConverged: {SOLVE_TALLY['converged']} of {SOLVE_TALLY['solves']} solves")
    if ABSENT_AT_REST:
        print(f"Absent at rest: {SOLVE_TALLY['absent_nodes']} starting nodes held at 0 in {SOLVE_TALLY['rest_solves']} "
              f"pathways; rest solves converged {SOLVE_TALLY['rest_converged']} of {SOLVE_TALLY['rest_solves']}")
    if REFERENCE != "baseline":
        print(f"Reference solves converged: {SOLVE_TALLY['reference_converged']} of {SOLVE_TALLY['reference_solves']}; "
              f"readouts taken against the reference: {SOLVE_TALLY['reference_used']} of {SOLVE_TALLY['reference_readouts']}")
    drules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("depletion_own_product="))
    rnrules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("rna_twin_rule="))
    print(f"RNA twins: rule {'/'.join(rnrules) or 'unknown'}, {SOLVE_TALLY['rna_twin_edges']} edge-solves (specs/100)")
    if any(r.startswith("on: no RNA table") for r in rnrules):
        raise SystemExit("DS_RNA_TWIN=on but a network has no rnas.csv (a build that predates it); the arm is not the rule.")
    if "on" in rnrules and not partial and SOLVE_TALLY["rna_twin_edges"] == 0:
        raise SystemExit("DS_RNA_TWIN=on but no solve added an RNA supply edge; the arm is the control.")
    corders = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("context_bridge_order="))
    print(f"Context bridges: order {'/'.join(corders) or 'unknown'}, {SOLVE_TALLY['context_bridges']} edge-solves, "
          f"{SOLVE_TALLY['context_cross_edges']} cross-pathway rule edges dropped (specs/133)")
    trules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("recycled_twin_rule="))
    print(f"\nDepletion: own-product rule {'/'.join(drules) or 'unknown'}, {SOLVE_TALLY['own_source_depletions']} "
          f"gated edge-solves; recycled twins {'/'.join(trules) or 'unknown'}, {SOLVE_TALLY['recycled_twin_edges']} "
          f"edge-solves (specs/059-061)")
    if SOLVE_TALLY["solves"] and ("unknown" in drules or "unknown" in trules):
        raise SystemExit("the solver did not report its own-product or twin rule; the model that ran "
                         "cannot be shown (server older than the specs/061 adoption?)")
    orders = {k.split("=", 1)[1]: v for k, v in SOLVE_TALLY.items() if k.startswith("scc_order=")}
    print(f"Sweep order: {orders or 'unreported'}; most tied reactions in one solve: "
          f"{SOLVE_TALLY['scc_order_ties_max']}")
    rules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("drug_rule="))
    print(f"\nDrugs: rule {'/'.join(rules) or 'unknown'}, {SOLVE_TALLY['drugs_held']} node-solves held (specs/032)")
    # inert is the default since specs/055, and most pathways list no drug, so a
    # subset run that holds nothing is expected. Refuse only when networks DID
    # list drugs and none was held: the listing matched nothing.
    if "inert" in rules and SOLVE_TALLY["drugs_held"] == 0:
        if SOLVE_TALLY["drugs_listed"]:
            raise SystemExit("DS_DRUG_MODE=inert and the networks list drugs, but no solve held one; "
                             "the listing matched no node.")
        print("  (no pathway in this run lists a drug, so inert holds nothing: identical to propagate here)")
    prules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("pathogen_rule="))
    print(f"\nPathogens: rule {'/'.join(prules) or 'unknown'}, {SOLVE_TALLY['pathogens_held']} node-solves held (specs/048)")
    # inert is the default since specs/048 amendment 2, and 83 of 92 pathways list
    # no pathogen, so a subset run that holds nothing is expected. Refuse only when
    # networks DID list pathogens and none was held: the listing matched nothing.
    urules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("ubiquitin_rule="))
    print(f"Free ubiquitin: rule {'/'.join(urules) or 'unknown'}, {SOLVE_TALLY['ubiquitin_held']} node-solves held (specs/098)")
    if "inert" in urules and not partial and SOLVE_TALLY["ubiquitin_held"] == 0:
        raise SystemExit("DS_UBIQUITIN_MODE=inert but no solve held a free ubiquitin node; the arm is the control.")
    if "inert" in prules and SOLVE_TALLY["pathogens_held"] == 0:
        if SOLVE_TALLY["pathogens_listed"]:
            raise SystemExit("DS_PATHOGEN_MODE=inert and the networks list pathogens, but no solve held one; "
                             "the listing matched no node.")
        print("  (no pathway in this run lists a pathogen, so inert holds nothing: identical to propagate here)")
    lrules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("carrier_loop_rule="))
    print(f"\nCarrier loops: rule {'/'.join(lrules) or 'unknown'}, {SOLVE_TALLY['carrier_loop_forms']} "
          f"free-form-solves changed, {SOLVE_TALLY['carrier_loop_twin_edges']} root-twin edges; "
          f"shared pool nodes {SOLVE_TALLY['cycle_shared_nodes']} (specs/049)")
    # closed_twin is the default since specs/049 amendment 6, and most pathways have
    # no closed loop and no root twin, so refuse only when the networks made a
    # change possible and the solver made none (as for pathogens above).
    if (any(r in ("closed", "closed_supply", "closed_twin") for r in lrules)
            and SOLVE_TALLY["carrier_closed_listed"] and SOLVE_TALLY["carrier_loop_forms"] == 0):
        raise SystemExit("DS_CARRIER_LOOP_MODE is on and the networks list closed carrier loops, "
                         "but no solve changed a free form; the arm is the control.")
    if "all" in lrules and SOLVE_TALLY["carrier_loop_forms"] == 0:
        raise SystemExit("DS_CARRIER_LOOP_MODE=all but no solve changed a free form; the arm is the control.")
    mprules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("metabolite_pools_rule="))
    msrules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("carrier_multistep_rule="))
    print(f"Metabolite pools: rule {'/'.join(mprules) or 'unknown'}, {SOLVE_TALLY['metabolite_pools']} pool-solves; "
          f"multi-step carriers: rule {'/'.join(msrules) or 'unknown'}, "
          f"{SOLVE_TALLY['carrier_multistep_rows']} loop-row-solves added (specs/107)")
    # specs/107: rows the solver adds to the carrier table make twins this count of the
    # networks' own table cannot see, so then only the table's twins are required
    if "closed_twin" in lrules and SOLVE_TALLY["carrier_multistep_rows"] and \
            SOLVE_TALLY["carrier_loop_twin_edges"] < SOLVE_TALLY["carrier_twins_possible"]:
        raise SystemExit(f"DS_CARRIER_LOOP_MODE=closed_twin: the networks have "
                         f"{SOLVE_TALLY['carrier_twins_possible']} root twins of closed free forms, but the "
                         f"solves added only {SOLVE_TALLY['carrier_loop_twin_edges']} twin edges.")
    if "closed_twin" in lrules and not SOLVE_TALLY["carrier_multistep_rows"] and \
            SOLVE_TALLY["carrier_twins_possible"] != SOLVE_TALLY["carrier_loop_twin_edges"]:
        raise SystemExit(f"DS_CARRIER_LOOP_MODE=closed_twin: the networks have "
                         f"{SOLVE_TALLY['carrier_twins_possible']} root twins of closed free forms, but the "
                         f"solves added {SOLVE_TALLY['carrier_loop_twin_edges']} twin edges.")
    if lrules and not SOLVE_TALLY["carrier_closed_listed"]:
        print("  (no pathway in this run lists a closed carrier loop)")
    orules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("carrier_loop_open_rule="))
    print(f"Open carrier loops: rule {'/'.join(orules) or 'unknown'}, "
          f"{SOLVE_TALLY['carrier_loop_open_edges']} release edge-solves dropped (specs/077)")
    # only when the networks listed an open loop (a subset may have none); a rule the
    # loop mode leaves inert is reported as such and never matches here
    if (any(r in ("fed", "fed_single", "fed_single_ub") for r in orules)
            and SOLVE_TALLY["carrier_open_listed"] and SOLVE_TALLY["carrier_loop_open_edges"] == 0):
        raise SystemExit(f"DS_CARRIER_LOOP_OPEN={'/'.join(orules)} but no solve dropped an open-loop release; the arm is the control.")
    yrules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("cycle_rule="))
    yc = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("cycle_carriers="))
    print(f"\nCycles: rule {'/'.join(yrules) or 'unknown'}, {SOLVE_TALLY['cycle_pools_solved']} pool-solves, "
          f"{SOLVE_TALLY['cycle_pools_multistep']} multi-step, carriers {'/'.join(yc) or 'unknown'} "
          f"({SOLVE_TALLY['cycle_carriers_held']} held) (specs/039)")
    yr = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("pool_supply_reach="))
    print(f"Pool supply reach: {'/'.join(yr) or 'unknown'}, "
          f"{SOLVE_TALLY['cycle_supply_regulated_kept']} regulated producers kept (specs/071)")
    ya = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("pool_supply_and="))
    print(f"Pool supply AND groups: {'/'.join(ya) or 'unknown'}, "
          f"{SOLVE_TALLY['cycle_supply_and_groups']} state-solves with AND-joined producers (specs/090)")
    if "on" in ya and not partial and SOLVE_TALLY["cycle_supply_and_groups"] == 0:
        raise SystemExit("DS_POOL_SUPPLY_AND=on but no solve found an AND-joined pool supply; the arm is the control.")
    yb = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("pool_base_weight="))
    ym = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("carrier_loop_moves="))
    print(f"Carrier loop moves: {'/'.join(ym) or 'unknown'} (specs/093)")
    print(f"Pool base weight: {'/'.join(yb) or 'unknown'}, {SOLVE_TALLY['cycle_bases_split']} "
          f"multi-base pool-solves split (specs/091)")
    if "split" in yb and not partial and SOLVE_TALLY["cycle_bases_split"] == 0:
        raise SystemExit("DS_POOL_BASE_WEIGHT=split but no solve had a multi-base pool; the arm is the control.")
    ycr = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("cycle_carrier_release="))
    print(f"Carrier release: {'/'.join(ycr) or 'unknown'}, "
          f"{SOLVE_TALLY['cycle_carrier_release_added']} release copies added (specs/072)")
    yrc = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("cycle_reeval_carrier_rule="))
    print(f"Re-evaluated carriers: {'/'.join(yrc) or 'unknown'}, "
          f"{SOLVE_TALLY['cycle_reeval_carriers']} pool-carrier pairs (specs/075)")
    if "balance" in yrules and SOLVE_TALLY["cycle_pools_solved"] == 0:
        raise SystemExit("DS_CYCLE_MODE=balance but no solve used a pool; the arm is the control.")
    print(f"Recycle edges: {SOLVE_TALLY['recycle_edges']} edge-solves (specs/081)")
    crules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("carrier_component_rule="))
    print(f"Carrier component twins: rule {'/'.join(crules) or 'unknown'}, "
          f"{SOLVE_TALLY['carrier_component_edges']} edge-solves (specs/084)")
    # 7 canonical pathways have a component edge, so a --limit smoke run may have none
    if "on" in crules and not partial and SOLVE_TALLY["carrier_component_edges"] == 0:
        raise SystemExit("DS_CARRIER_COMPONENT_TWIN=on but no solve added a component edge; the arm is the control.")
    arules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("self_activator_rule="))
    print(f"Self-contained activators: rule {'/'.join(arules) or 'unknown'}, "
          f"{SOLVE_TALLY['self_activators']} slot-solves (specs/083)")
    if "on" in arules and SOLVE_TALLY["self_activators"] == 0:
        raise SystemExit("DS_SELF_ACTIVATOR_WEIGHT is on but no solve found a self-contained activator; the arm is the control.")
    zrules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("zero_supply_rule="))
    print(f"\nZero supply: rule {'/'.join(zrules) or 'unknown'}, {SOLVE_TALLY['zero_supply_held']} node-solves held, "
          f"{SOLVE_TALLY['zero_supply_leaves']} leaf-solves without supply (specs/052)")
    if "unknown" in zrules:
        raise SystemExit("the solver did not report zero_supply_rule; the model that ran cannot be shown (specs/052).")
    if any(r.startswith("hold: ") for r in zrules):
        raise SystemExit("DS_ZERO_SUPPLY_MODE=hold but a network has no node table; the arm is not the rule.")
    if "hold" in zrules and SOLVE_TALLY["zero_supply_held"] == 0:
        raise SystemExit("DS_ZERO_SUPPLY_MODE=hold but no solve held a node; the arm is the control.")
    crules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("conserved_rule="))
    print(f"\nConserved: rule {'/'.join(crules) or 'unknown'}, {SOLVE_TALLY['conserved_held']} node-solves held (specs/035)")
    if "inert" in crules and SOLVE_TALLY["conserved_held"] == 0:
        raise SystemExit("DS_CONSERVED_MODE=inert but no solve held a conserved node; the arm is the control.")
    srules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("self_fed_rule="))
    lrules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("self_inhibitor_leaves="))
    print(f"\nSelf-feedback: rule {'/'.join(srules) or 'unknown'}, {SOLVE_TALLY['self_fed_edges_held']} edge-solves held; "
          f"leaf inhibitors {'/'.join(lrules) or 'unknown'}, {SOLVE_TALLY['self_inhibitor_leaf_pairs']} pair-solves (specs/040)")
    if any(m in srules for m in ("entry", "catalyst_loop")) and SOLVE_TALLY["self_fed_edges_held"] == 0:
        raise SystemExit(f"DS_SELF_FED_MODE={'/'.join(srules)} but no solve held a self-fed edge; the arm is the control.")
    crs = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("self_inhibitor_copies="))
    print(f"Self-inhibitor copies: {'/'.join(crs) or 'unknown'}, "
          f"{SOLVE_TALLY['self_inhibitor_copy_pairs']} pair-solves added (specs/095)")
    if "on" in crs and not partial and SOLVE_TALLY["self_inhibitor_copy_pairs"] == 0:
        raise SystemExit("DS_SELF_INHIBITOR_COPIES=on but no solve added a copy pair; the arm is the control.")
    if "on" in lrules and SOLVE_TALLY["self_inhibitor_leaf_pairs"] == 0:
        raise SystemExit("DS_SELF_INHIBITOR_LEAVES=1 but no solve flagged a leaf-shared inhibitor; the arm is the control.")
    nrules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("nonconv_fallback="))
    print(f"\nNon-converged: fallback {'/'.join(nrules) or 'unknown'}, {SOLVE_TALLY['nonconv_components']} component-solves "
          f"above tolerance, {SOLVE_TALLY['nonconv_improved'] + SOLVE_TALLY['nonconv_pool_improved']} improved "
          f"({SOLVE_TALLY['nonconv_pool_improved']} of them jointly with pools), "
          f"{SOLVE_TALLY['nonconv_rescued'] + SOLVE_TALLY['nonconv_pool_rescued']} rescued, "
          f"{SOLVE_TALLY['nonconv_skipped_pools']} skipped (pools) (specs/066)")
    # pool components improved jointly (specs/073) count too (review 2026-10-22)
    if ("lm" in nrules and SOLVE_TALLY["nonconv_components"] > SOLVE_TALLY["nonconv_skipped_pools"]
            and SOLVE_TALLY["nonconv_improved"] + SOLVE_TALLY["nonconv_pool_improved"] == 0):
        raise SystemExit("DS_NONCONV_FALLBACK=lm but no non-converged component was improved; the arm is the control.")
    prules = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("nonconv_pools="))
    print(f"Pool components: {'/'.join(prules) or 'unknown'}, {SOLVE_TALLY['nonconv_pool_components']} re-solved jointly, "
          f"{SOLVE_TALLY['nonconv_pool_improved']} improved, {SOLVE_TALLY['nonconv_pool_rescued']} rescued (specs/073)")
    rmax = sorted(k.split("=", 1)[1] for k in SOLVE_TALLY if k.startswith("nonconv_restarts_max="))
    print(f"Restarts: up to {'/'.join(rmax) or 'unknown'} per component, {SOLVE_TALLY['nonconv_restarts']} used, "
          f"{SOLVE_TALLY['nonconv_restart_rescued']} rescued on a restart (specs/076)")
    if "joint" in prules and SOLVE_TALLY["nonconv_pool_components"] > 0 and SOLVE_TALLY["nonconv_pool_improved"] == 0:
        raise SystemExit("DS_NONCONV_POOLS=joint but no pool component was improved; the arm is the control.")
    print(f"\nPinned: {PIN_TALLY['pinned']} nodes over {PIN_TALLY['perturbations']} "
          f"perturbations, {PIN_TALLY['pinned_roots']} of them roots, "
          f"{PIN_TALLY['pinned_drugs']} drug nodes (DS_PIN_SCOPE={PIN_SCOPE})")
    print(f"\nPer-pathway report: {args.report}")

    if args.dump_cases:
        with open(args.dump_cases, "w") as f:
            f.write("pathway\tgene\tdirection\tkey_output\tpredicted\texpected\t"
                    "valid\tn_gene_uuids\tn_ko_uuids\tcategory\tpred_ui\t"
                    # The uuids actually pinned and read, so a failure can be
                    # classified on the network without re-deriving resolution
                    # (bench/analysis/case_cyclicity.py expects these).
                    "gene_uuids\toutput_uuids\texclusion\tconverged\tresidual\n")
            for r in results:
                if r["status"] != "ok":
                    continue
                for (gene, direction, ko, pred, exp, valid,
                     ng, nk, cat, pred_ui, gus, kus, excl, conv, res) in r.get("case_log", []):
                    f.write(f"{r['name']}\t{gene}\t{direction}\t{ko}\t{pred}\t{exp}\t"
                            f"{int(valid)}\t{ng}\t{nk}\t{cat}\t{pred_ui:.6f}\t{gus}\t{kus}\t{excl}\t"
                            f"{conv}\t{res}\n")
        print(f"Per-case dump: {args.dump_cases}")

    # A pathway whose parse or solve FAILED is not the same as one with no
    # network or no ground truth: its cases silently drop out of every metric
    # above, so a partial run would be filed as a complete one (catalog.sh and
    # run_arm.sh trust the exit code). Fail the run instead (code review
    # 2026-10-02; the hazard already voided a decision in specs/010).
    failed = [r for r in results if r["status"] in FATAL_STATUSES]
    if failed:
        for r in failed:
            print(f"FAILED {r['name']}: {r['status']}: {r.get('error')}", file=sys.stderr)
        sys.exit(f"{len(failed)} pathway(s) failed to parse or solve; "
                 "the metrics above are incomplete and must not be recorded.")


# Statuses that mean the pathway SHOULD have been scored but was not.
FATAL_STATUSES = frozenset({"parse_failed", "solve_failed", "solve_error"})


if __name__ == "__main__":
    main()
