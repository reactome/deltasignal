#!/bin/bash
# specs/191: run the described arms through run_arm.sh ONE AT A TIME. Usage: sched_191.sh RUN ARM...
# (ARM = a build name under ~/deltasignal-catalogs/builds). Curated-root pins come from the `without` build.
cd ~/gitroot/deltasignal || exit 1
B=$HOME/deltasignal-catalogs/builds
A=$HOME/deltasignal-catalogs/analysis/191
mkdir -p "$A"
RUN=$1; shift
for a in "$@"; do
  echo "start $RUN $a at $(date -Is)" >> "$A/sched.log"
  scripts/run_arm.sh "$RUN" --catalog "$a" --axis curator --axis experimental --axis korkut --port 8111 \
      --bench DS_SOLVE_TIMEOUT=3600 --bench "DS_PIN_CURATED_ROOT=$B/20261223-lit-037-without" \
      > "$A/arm-$RUN-$a.log" 2>&1
  echo "end $RUN $a exit $? at $(date -Is)" >> "$A/sched.log"
done
echo "all done $RUN $(date -Is)" >> "$A/sched.log"
