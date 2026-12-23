#!/bin/bash
# specs/190: run the registered arms through run_arm.sh ONE AT A TIME. Usage: sched_190.sh RUN ARM...
# (ARM = a build name under ~/deltasignal-catalogs/builds). Curated-root pins come from the `without` build.
# The pathway has no MP-BioPath experimental case, so the axes are curator and korkut. `--limit 1` marks the run
# partial (one pathway, which holds no interconversion pool), so the bench's whole-catalog rule guards do not refuse it.
cd ~/gitroot/deltasignal || exit 1
B=$HOME/deltasignal-catalogs/builds
A=$HOME/deltasignal-catalogs/analysis/190
mkdir -p "$A"
RUN=$1; shift
for a in "$@"; do
  echo "start $RUN $a at $(date -Is)" >> "$A/sched.log"
  # two runs per arm: --limit applies only to the curator axis
  scripts/run_arm.sh "$RUN" --catalog "$a" --axis korkut --port 8111 \
      --bench DS_SOLVE_TIMEOUT=3600 --bench "DS_PIN_CURATED_ROOT=$B/20261223-lit-035-without" \
      > "$A/arm-$RUN-$a.log" 2>&1
  scripts/run_arm.sh "${RUN}_cur" --catalog "$a" --axis curator --port 8111 --limit 1 \
      --bench DS_SOLVE_TIMEOUT=3600 --bench "DS_PIN_CURATED_ROOT=$B/20261223-lit-035-without" \
      > "$A/arm-${RUN}_cur-$a.log" 2>&1
  echo "end $RUN $a exit $? at $(date -Is)" >> "$A/sched.log"
done
echo "all done $RUN $(date -Is)" >> "$A/sched.log"
