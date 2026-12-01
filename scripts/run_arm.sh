#!/bin/bash
# Run one benchmark ARM, reproducibly, and leave a record of exactly what ran.
#
#   scripts/run_arm.sh NAME [--server K=V]... [--bench K=V]... [--port N] [--limit N]
#
#   --limit N      benchmark only the first N pathways (a smoke test, not an arm)
#   --max-edges N  skip pathways larger than N edges (default 100000: under
#                  variant nodes the largest pathway, R-HSA-194315, is 46,710
#                  edges, which 40000 would skip silently; specs/046)
#   --catalog ID   run against builds/ID instead of `current` (a variant build)
#   --axis A       curator, experimental, korkut, korkut_predict, decryptm, lun_predict or hpn_stim_predict (repeatable;
#                  default curator and experimental)
#   --decryptm-cases FILE --decryptm-phospho FILE
#                  the decryptm axis's case table (decryptm_coverage.py) and Neo4j
#                  phospho export; both are required by that axis and hashed into ARM.json
#
#   --server K=V   a DS_* override for the SOLVER (set in the API container)
#   --bench  K=V   an override for the BENCHMARK script (e.g. DS_PIN_SCOPE=entry)
#
# Why this exists: arms used to run from one-off scratch scripts, so the only
# record of which overrides were live, which container served them and which
# commit they ran was the conversation that launched them. specs/023 found the
# benchmark had silently been pinning every complex containing a gene for two
# months; nobody could have seen it from the results alone.
#
# What it guarantees:
#   * the code is a DETACHED worktree at HEAD (src/ and bench/ must be
#     committed), so editing the repo mid-run cannot change the arm;
#   * the API container runs that worktree, with the dev compose file's
#     environment plus --server overrides, on the current catalog BUILD
#     (resolved once, mounted by its real path, not the moving `current` link);
#   * it aborts unless the container reports that build and each --server
#     override is visible in the container's own environment;
#   * results go to builds/<id>/results/<sha>/<NAME>/ with ARM.json recording
#     sha, build, overrides, the protocol line the benchmark printed, and exits.
#
# The control for an arm is the production scoring of the same build at a
# solver-identical commit, or an arm run with no overrides.
#
# Known limit: "read" is not "active". The check confirms the code reads a
# knob, not that it matters under the other settings -- DS_MU / DS_GAMMA are
# read only by DS_SCC_METHOD=minimize, DS_INHIBITOR_K / _BETA only by their
# inhibition modes. ARM.json records the overrides; judge them against the
# solver config.
set -u -o pipefail

die() { echo "run_arm: $*" >&2; exit 1; }

[ $# -ge 1 ] || die "usage: scripts/run_arm.sh NAME [--server K=V]... [--bench K=V]... [--port N]"
NAME=$1; shift
# A leading '-' is refused: `run_arm.sh --help` used to start a real arm named
# "--help" on the current catalog (2026-10-09).
[[ "$NAME" =~ ^[A-Za-z0-9._][A-Za-z0-9._-]*$ ]] || die "NAME must be [A-Za-z0-9._-]+ and not start with '-' (usage: scripts/run_arm.sh NAME [--server K=V]... [--bench K=V]... [--port N] [--catalog ID] [--max-edges N])"
MAX_EDGES_SET=""; SERVER=(); BENCH=(); PORT=8090; LIMIT=(); CATALOG_ID=""; MAX_EDGES=100000; AXES=(); DCASES=""; DPHOSPHO=""
while [ $# -gt 0 ]; do
  case "$1" in
    --server) [[ "${2:-}" == DS_*=* ]] || die "--server needs DS_NAME=value"; SERVER+=("$2"); shift 2 ;;
    --bench)  [[ "${2:-}" == *=* ]] || die "--bench needs NAME=value"; BENCH+=("$2"); shift 2 ;;
    --port)   PORT=$2; shift 2 ;;
    --limit)  LIMIT=(--limit "$2"); shift 2 ;;
    --max-edges) [[ "${2:-}" =~ ^[0-9]+$ ]] || die "--max-edges needs a number"; MAX_EDGES=$2; MAX_EDGES_SET=1; shift 2 ;;
    --catalog) [ -n "${2:-}" ] || die "--catalog needs a build id"; CATALOG_ID=$2; shift 2 ;;
    # specs/062: which benches to run (default curator and experimental).
    # korkut_predict never opens the korkut2015 values; korkut scores them.
    # lun_predict (specs/127) only predicts: Lun 2019 is scored once, by bench/lun_score.py.
    # hpn_stim_predict (specs/184) only predicts the HPN-DREAM ligand stimulations.
    --axis) case "${2:-}" in curator|experimental|korkut|korkut_predict|decryptm|lun_predict|hpn_stim_predict) AXES+=("$2") ;;
              *) die "--axis must be curator, experimental, korkut, korkut_predict, decryptm, lun_predict or hpn_stim_predict" ;; esac; shift 2 ;;
    --decryptm-cases) [ -f "${2:-}" ] || die "--decryptm-cases needs an existing file"; DCASES=$(readlink -f "$2"); shift 2 ;;
    --decryptm-phospho) [ -f "${2:-}" ] || die "--decryptm-phospho needs an existing file"; DPHOSPHO=$(readlink -f "$2"); shift 2 ;;
    *) die "unknown argument $1" ;;
  esac
done

for gt in "${AXES[@]}"; do
  [ "$gt" != decryptm ] || { [ -n "$DCASES" ] && [ -n "$DPHOSPHO" ]; } \
    || die "--axis decryptm needs --decryptm-cases and --decryptm-phospho"
  # the drug benches solve every network: a limit would be recorded and not applied
  case "$gt" in korkut|korkut_predict|decryptm|lun_predict|hpn_stim_predict)
    [ ${#LIMIT[@]} -eq 0 ] && [ -z "$MAX_EDGES_SET" ] || die "--limit and --max-edges apply only to the curator and experimental axes" ;;
  esac
done
# decryptm inputs are recorded only for a decryptm arm, and hashed now, before
# hours of solving, so a file replaced mid-run cannot be recorded as scored
DCASES_SHA=""; DPHOSPHO_SHA=""
if [[ " ${AXES[*]} " == *" decryptm "* ]]; then
  DCASES_SHA=$(sha256sum "$DCASES" | cut -d' ' -f1) && DPHOSPHO_SHA=$(sha256sum "$DPHOSPHO" | cut -d' ' -f1) \
    || die "cannot hash the decryptm inputs"
else
  [ -z "$DCASES$DPHOSPHO" ] || die "--decryptm-cases / --decryptm-phospho given without --axis decryptm"
fi

# Nothing may reach an arm except what the command line names. A DS_* exported
# in the caller's shell would reach the benchmark directly, and would resolve
# ${DS_X:-default} in the compose file for the solver -- silently, and without
# appearing in ARM.json (review of PR #72).
# DS_CATALOG_ROOT is exempt: this script sets it explicitly for the benchmark.
leaked=$(env | grep -oE '^DS_[A-Z0-9_]+' | grep -vx DS_CATALOG_ROOT | sort -u | tr '\n' ' ')
[ -z "$leaked" ] || die "the calling shell exports $leaked-- unset them, or pass them with --server/--bench"

REPO=$(git rev-parse --show-toplevel) || die "not in a git repo"
cd "$REPO"
dirty=$(git status --porcelain -- src bench | wc -l)
[ "$dirty" = "0" ] || die "src/ or bench/ has uncommitted changes; an arm must run a commit"
SHA=$(git rev-parse --short HEAD)
if [ -n "$CATALOG_ID" ]; then
  [[ "$CATALOG_ID" =~ ^[A-Za-z0-9._-]+$ ]] || die "--catalog takes a build id, not a path"
  BUILD="$HOME/deltasignal-catalogs/builds/$CATALOG_ID"
  [ -d "$BUILD" ] || die "no build $CATALOG_ID"
  st=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1])).get('status'))" "$BUILD/BUILD.json" 2>/dev/null)
  [ "$st" = "complete" ] || die "build $CATALOG_ID is not complete (status: ${st:-unreadable}); a partial build is never benchmarked"
else
  BUILD=$(readlink -f "$HOME/deltasignal-catalogs/current") || die "no current catalog"
fi
[ -f "$BUILD/BUILD.json" ] || die "$BUILD has no BUILD.json"
BID=$(basename "$BUILD")
OUT="$BUILD/results/$SHA/$NAME"
[ -e "$OUT" ] && die "$OUT already exists; pick a new NAME or remove it deliberately"
PY="$(cd "$HOME/gitroot/logic-network-generator" && poetry env info -p)/bin/python"
[ -x "$PY" ] || die "generator venv python not found (the benchmark needs py2neo)"

WT=$(mktemp -d "$HOME/gitroot/.arm-$NAME-XXXX")
git worktree add --detach "$WT" "$SHA" -q || { rmdir "$WT"; die "worktree failed"; }
# An override the pinned code never reads is set, verified, recorded -- and
# inert. That silently measures the control. Refuse it. The check looks for an
# actual READ -- an env accessor in src/ for a solver knob, os.environ in the
# benchmark script for a bench knob -- not the name appearing anywhere (a solver
# knob passed as --bench used to pass because some other bench script names it).
for kv in "${SERVER[@]}"; do
  n=${kv%%=*}
  grep -rqE "(_env\(|ENV, |ENV\[)\"$n\"" "$WT/src" \
    || { git worktree remove --force "$WT"; die "$n is not read by the solver (src/) at $SHA"; }
done
[ ${#AXES[@]} -gt 0 ] || AXES=(curator experimental)   # the default, set here so the checks below see it
for kv in "${BENCH[@]}"; do
  n=${kv%%=*}
  case "$n" in DS_CATALOG_ROOT|DELTASIGNAL_BASE)
    git worktree remove --force "$WT"; die "$n is set by run_arm.sh itself and cannot be overridden" ;;
  esac
  # a korkut-bench knob (specs/134 DS_TOTAL_READOUT) counts only when a korkut or Lun axis runs (the Lun bench
  # reads it through korkut_bench, specs/175)
  READERS=("$WT/bench/benchmark_vs_mpbiopath.py" "$WT/bench/drug_activity.py")
  case " ${AXES[*]} " in *" korkut"*|*" lun_predict "*) READERS+=("$WT/bench/korkut_bench.py") ;; esac
  grep -qE "environ(\.get\(|\[)\"$n\"" "${READERS[@]}" \
    || { git worktree remove --force "$WT"; die "$n is not read by ${READERS[*]#$WT/} at $SHA"; }
  # The korkut and decryptm benches use only the pinning, the perturbation
  # level, the class cutoffs, the pin-network root and the solve timeout from
  # that script; any other bench knob would be recorded and inert there.
  LUN_KNOBS="DS_PIN_SCOPE DS_PIN_ROOT_IGNORE DS_PERTURB_UI_UP DS_BASELINE DS_DOWN_CUTOFF DS_UP_CUTOFF DS_PIN_NETWORK_ROOT DS_PIN_CURATED_ROOT DS_SOLVE_TIMEOUT DS_TOTAL_READOUT"
  DRUG_KNOBS="DS_PIN_SCOPE DS_PIN_ROOT_IGNORE DS_PERTURB_UI_DOWN DS_DOWN_CUTOFF DS_UP_CUTOFF DS_PIN_NETWORK_ROOT DS_PIN_CURATED_ROOT DS_SOLVE_TIMEOUT DS_DRUG_ACTION DS_DRUG_MECHANISM_UNKNOWN DS_DRUG_MECHANISM_TABLE"
  for gt in "${AXES[@]}"; do
    case "$gt" in korkut|korkut_predict|decryptm)
      KNOBS="$DRUG_KNOBS"
      [ "$gt" = decryptm ] || KNOBS="$KNOBS DS_TOTAL_READOUT DS_REFERENCE"    # specs/134: korkut's total antibodies; specs/186 a19
      case " $KNOBS " in *" $n "*) ;;
        *) git worktree remove --force "$WT"; die "$n has no effect on the $gt bench (it reads $KNOBS)" ;;
      esac ;;
    lun_predict)
      case " $LUN_KNOBS " in *" $n "*) ;;
        *) git worktree remove --force "$WT"; die "$n has no effect on the $gt bench (it reads $LUN_KNOBS)" ;;
      esac ;;
    hpn_stim_predict)      # specs/184: the Lun knobs without the total-readout rule (phospho readouts only)
      case " ${LUN_KNOBS% DS_TOTAL_READOUT} DS_PERTURB_UI_DOWN " in *" $n "*) ;;
        *) git worktree remove --force "$WT"; die "$n has no effect on the $gt bench" ;;
      esac ;;
    *) case "$n" in DS_DRUG_ACTION|DS_DRUG_MECHANISM_*|DS_TOTAL_READOUT)
         git worktree remove --force "$WT"; die "$n applies only to the drug axes (specs/122, 123, 134), not $gt" ;;
       esac ;;
    esac
  done
done
CNAME="arm-$NAME-$$"
cleanup() { docker rm -f "$CNAME" >/dev/null 2>&1; git -C "$REPO" worktree remove --force "$WT" >/dev/null 2>&1; }
trap cleanup EXIT

# The solver environment is the dev compose file's, so an arm differs from the
# dev API only by what is named on the command line.
ENVF="$WT/.arm.env"
env -i HOME="$HOME" PATH="$PATH" docker compose -f "$WT/docker-compose.dev.yml" config --format json 2>/dev/null |
  python3 -c 'import json,sys; e=json.load(sys.stdin)["services"]["julia-api"].get("environment") or {}
[print(f"{k}={v}") for k,v in sorted(e.items()) if v is not None]' > "$ENVF" || die "could not read compose env"
EXTRA=(); for kv in "${SERVER[@]}"; do EXTRA+=(-e "$kv"); done

docker run -d --name "$CNAME" -p "$PORT:8080" --env-file "$ENVF" "${EXTRA[@]}" \
  -v "$WT/Project.toml:/app/Project.toml:ro" -v "$WT/src:/app/src:ro" -v "$WT/bench:/app/bench:ro" \
  -v "$WT/cli:/app/cli:ro" -v "$WT/examples:/app/examples:ro" -v "$WT/test:/app/test:ro" \
  -v "$BUILD:/app/pathway_catalog:ro" -v deltasignal_julia-cache:/root/.julia \
  -w /app deltasignal-julia-api julia --project=/app /app/src/api/server.jl --port=8080 --host=0.0.0.0 \
  >/dev/null || die "container failed to start"

for i in $(seq 1 120); do curl -sf "localhost:$PORT/api/health" >/dev/null && break; sleep 5; done
served=$(curl -s "localhost:$PORT/api/health" | python3 -c 'import json,sys; print(json.load(sys.stdin)["catalog"]["build_id"])') \
  || die "API on $PORT never became healthy"
[ "$served" = "$BID" ] || die "API serves $served, expected $BID"
for kv in "${SERVER[@]}"; do
  docker exec "$CNAME" env | grep -qx "$kv" || die "override $kv is NOT in the container environment"
done

mkdir -p "$OUT"
# Archive exactly what the solver ran with: the compose env, then the overrides
# (later -e wins over --env-file, and the container check above confirmed it).
{ cat "$ENVF"; for kv in "${SERVER[@]}"; do echo "$kv"; done; } > "$OUT/server.env"
STARTED=$(date -Is); status=0
[ ${#AXES[@]} -gt 0 ] || AXES=(curator experimental)
for gt in "${AXES[@]}"; do
  case "$gt" in
    korkut|korkut_predict)
      kflag=(); [ "$gt" = korkut_predict ] && kflag=(--predict-only)
      env "${BENCH[@]}" DELTASIGNAL_BASE="http://localhost:$PORT" DS_CATALOG_ROOT="$BUILD" \
        "$PY" "$WT/bench/korkut_bench.py" "${kflag[@]}" "$OUT" > "$OUT/$gt.log" 2>&1 ;;
    lun_predict)
      env "${BENCH[@]}" DELTASIGNAL_BASE="http://localhost:$PORT" DS_CATALOG_ROOT="$BUILD" \
        "$PY" "$WT/bench/lun_bench.py" "$OUT" > "$OUT/$gt.log" 2>&1 ;;
    hpn_stim_predict)
      env "${BENCH[@]}" DELTASIGNAL_BASE="http://localhost:$PORT" DS_CATALOG_ROOT="$BUILD" \
        "$PY" "$WT/bench/hpn_stim_bench.py" "$OUT" > "$OUT/$gt.log" 2>&1 ;;
    decryptm)
      env "${BENCH[@]}" DELTASIGNAL_BASE="http://localhost:$PORT" DS_CATALOG_ROOT="$BUILD" \
        "$PY" "$WT/bench/decryptm_bench.py" "$DCASES" "$DPHOSPHO" "$OUT/decryptm" > "$OUT/$gt.log" 2>&1 ;;
    *)
      env "${BENCH[@]}" DELTASIGNAL_BASE="http://localhost:$PORT" DS_CATALOG_ROOT="$BUILD" \
        "$PY" "$WT/bench/benchmark_vs_mpbiopath.py" --max-edges "$MAX_EDGES" "${LIMIT[@]}" --ground-truth "$gt" \
        --report "$OUT/${gt}_report.tsv" --dump-cases "$OUT/${gt}_cases.tsv" > "$OUT/$gt.log" 2>&1 ;;
  esac || { echo "run_arm: $gt benchmark failed; see $OUT/$gt.log" >&2; status=1; break; }
done

ARM_LIMIT="${LIMIT[1]:-}" ARM_DCASES="$DCASES" ARM_DPHOSPHO="$DPHOSPHO" ARM_DCASES_SHA="$DCASES_SHA" ARM_DPHOSPHO_SHA="$DPHOSPHO_SHA" python3 - "$OUT" "$NAME" "$SHA" "$BID" "$STARTED" "$status" "${SERVER[*]:-}" "${BENCH[*]:-}" <<'PY'
import datetime, json, os, re, sys
out, name, sha, bid, started, status, server, bench = sys.argv[1:]
rec = {"name": name, "commit": sha, "build": bid, "started": started,
       "finished": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
       "exit": int(status), "limit": os.environ.get("ARM_LIMIT") or None,
       "server_overrides": server.split() if server else [],
       "bench_overrides": bench.split() if bench else []}
for key, env in (("decryptm_cases", "ARM_DCASES"), ("decryptm_phospho", "ARM_DPHOSPHO")):
    path = os.environ.get(env)
    if path:      # hashed by the shell before the arm ran
        rec[key] = {"path": path, "sha256": os.environ[env + "_SHA"]}
for gt in ("curator", "experimental", "korkut", "korkut_predict", "decryptm", "lun_predict", "hpn_stim_predict"):
    log = os.path.join(out, f"{gt}.log")
    if os.path.exists(log):
        text = open(log).read()
        m = re.search(r"^Protocol: .*$", text, re.M); rec[f"{gt}_protocol"] = m.group(0) if m else None
        m = re.search(r"^Pinned: .*$", text, re.M); rec[f"{gt}_pinned"] = m.group(0) if m else None
        m = re.search(r"^Converged: .*$", text, re.M); rec[f"{gt}_converged"] = m.group(0) if m else None
        m = re.search(r"^Drugs: .*$", text, re.M); rec[f"{gt}_drugs"] = m.group(0) if m else None
        m = re.search(r"^Pathogens: .*$", text, re.M); rec[f"{gt}_pathogens"] = m.group(0) if m else None
        m = re.search(r"^Conserved: .*$", text, re.M); rec[f"{gt}_conserved"] = m.group(0) if m else None
        m = re.search(r"^Cycles: .*$", text, re.M); rec[f"{gt}_cycles"] = m.group(0) if m else None
        m = re.search(r"^Carrier loops: .*$", text, re.M); rec[f"{gt}_carrier_loops"] = m.group(0) if m else None
        m = re.search(r"^Depletion: .*$", text, re.M); rec[f"{gt}_depletion"] = m.group(0) if m else None
        m = re.search(r"^Non-converged: .*$", text, re.M); rec[f"{gt}_nonconv"] = m.group(0) if m else None
json.dump(rec, open(os.path.join(out, "ARM.json"), "w"), indent=2)
print(json.dumps(rec, indent=2))
PY
[ $? -eq 0 ] || die "ARM.json was not written; the results in $OUT are unrecorded"
[ "$status" = "0" ] || exit 1
echo "run_arm: done -> $OUT"
