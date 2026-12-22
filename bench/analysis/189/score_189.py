#!/usr/bin/env python3
"""specs/189: score the context-switched literature arms (run name lit189) against `without`.

Per arm (all, steady, unperturbed, stated) and per pathway: fixed / broken / net on each axis, the primary-pool net
(korkut with a drug set's own markers excluded, plus experimental) with its exact two-sided sign test, coverage
gained, and change calls on newly reached readouts. The gate is read on `unperturbed` only. Curator axes are
reported, never gated. Also:
  REPRO  `all` against specs/187's `with` (if its results are given): calls that differ, per pathway.
  FLIPS  korkut calls `all` turned from one change direction to the other, and what each rule makes of them.

Usage: score_189.py BUILDS_ROOT SHA OUT_JSON [SHA_187]
"""
import json
import sys
from collections import Counter
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2]))
sys.path.insert(0, str(HERE.parents[1]))
for d in ("161", "166", "168", "170", "187"):
    sys.path.insert(0, str(HERE.parents[1] / d))
import score_166 as s  # noqa: E402
import score_168 as s168  # noqa: E402
from score_187 import PATHWAY_OF, pathway_key, restrict, summary  # noqa: E402

P, RUN = "20261222-lit-033-", "lit189"
ARMS = ("all", "steady", "unperturbed", "stated")
PRIMARY_ARM = "unperturbed"


def sign_p(fixed, broken):
    """Exact two-sided sign test on fixed vs broken."""
    n, k = fixed + broken, min(fixed, broken)
    return 1.0 if n == 0 else min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)


def primary_counts(cmp_):
    f = sum(cmp_[ax]["all"]["fixed"] for ax in s.PRIMARY if ax in cmp_)
    b = sum(cmp_[ax]["all"]["broken"] for ax in s.PRIMARY if ax in cmp_)
    return f, b


def differing(a, b):
    """Per axis, the keys scored in both whose call differs."""
    return {ax: sorted(k for k in set(a[ax]) & set(b[ax]) if a[ax][k][0] != b[ax][k][0]) for ax in set(a) & set(b)}


def direction_flips(base, arm):
    """korkut keys whose call is a change in both and of opposite direction."""
    return sorted(k for k in set(base["korkut"]) & set(arm["korkut"])
                  if "not" not in (base["korkut"][k][0], arm["korkut"][k][0])
                  and base["korkut"][k][0] != arm["korkut"][k][0])


def main():
    from holdout_report import TUNING_PATHWAYS
    from engagement_161 import marker_names
    import dataset_roles
    dataset_roles.require_role("korkut2015", "fit")
    builds, sha, out_json = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    sha187 = sys.argv[4] if len(sys.argv) > 4 else None
    marks, tuning = marker_names(), set(TUNING_PATHWAYS)

    def arm(name, sha_=sha, run=RUN):
        d = builds / name / "results" / sha_ / run
        return s.load_arm(d, tuning, marks) if (d / "korkut_cases.tsv").exists() else None

    control = arm(P + "without")
    if control is None:
        raise SystemExit("the control run is missing")
    loaded = {n: arm(P + n) for n in ARMS}
    res = {"pairs": {}, "per_pathway": {}, "missing": [n for n, a in loaded.items() if a is None]}
    for name, other in loaded.items():
        if other is None:
            continue
        c = s168.compare(control, other)
        f, b = primary_counts(c)
        res["pairs"][name] = {**summary(c), "primary_fixed": f, "primary_broken": b, "primary_sign_p": sign_p(f, b)}
        res["per_pathway"][name] = {pid: summary(s168.compare(restrict(control, pid), restrict(other, pid)))
                                    for pid in PATHWAY_OF}
    if PRIMARY_ARM in res["pairs"]:
        r = res["pairs"][PRIMARY_ARM]
        res["gate"] = {"arm": PRIMARY_ARM, "net": r["primary_net"], "sign_p": r["primary_sign_p"],
                       "pass": False if r["primary_net"] <= 0 else "pending shuffles" if r["primary_sign_p"] < 0.05
                       else False,
                       "shuffles": "not run: net <= 0 (registered)" if r["primary_net"] <= 0 else "to run"}
    if loaded.get("all"):
        flips = direction_flips(control, loaded["all"])
        res["flips"] = {"n": len(flips), "by_pathway": dict(Counter(pathway_key(k) for k in flips)),
                        "from_to": dict(Counter(f"{control['korkut'][k][0]}->{loaded['all']['korkut'][k][0]}"
                                                for k in flips))}
        for name in ARMS[1:]:
            if loaded.get(name):
                res["flips"][name] = dict(Counter(
                    "restored" if loaded[name]["korkut"][k][0] == control["korkut"][k][0] else
                    "still flipped" if loaded[name]["korkut"][k][0] == loaded["all"]["korkut"][k][0] else "other"
                    for k in flips if k in loaded[name]["korkut"]))
        if sha187:
            old = arm("20261217-lit-029-with", sha187, "lit187")
            if old:
                res["repro_187"] = {pid: {ax: len(v) for ax, v in
                                          differing(restrict(old, pid), restrict(loaded["all"], pid)).items()}
                                    for pid in PATHWAY_OF}
    out_json.write_text(json.dumps(res, indent=1, default=str))
    for name, r in res["pairs"].items():
        print(f"{name:>12}: primary net {r['primary_net']:+d} ({r['primary_fixed']}/{r['primary_broken']}, "
              f"sign p {r['primary_sign_p']:.2g})  " + "  ".join(
                  f"{ax} {v['net']:+d} ({v['fixed']}/{v['broken']}; new reach {v['coverage_gained']}, "
                  f"new change calls {v['new_change_calls']})" for ax, v in r.items() if isinstance(v, dict)))
        for pid, pr in res["per_pathway"][name].items():
            print(f"              {pid}: primary net {pr['primary_net']:+d}  " + "  ".join(
                f"{ax} {v['net']:+d} ({v['fixed']}/{v['broken']})" for ax, v in pr.items() if isinstance(v, dict)))
    print("FLIPS:", res.get("flips"))
    print("REPRO vs specs/187 `with` (calls differing):", res.get("repro_187"))
    print("GATE:", res.get("gate"), " missing:", res["missing"])


if __name__ == "__main__":
    main()
