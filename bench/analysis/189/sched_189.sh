#!/bin/bash
# specs/189: run the registered arms through run_arm.sh ONE AT A TIME (three solver servers at once ran this
# machine out of memory on 2026-12-04). Usage: sched_189.sh RUN ARM...   (RUN = lit187 or lit187b; ARM = a build
# name under ~/deltasignal-catalogs/builds). Curated-root pins come from the `without` build for the literature
# arms; the parity arm (our own files, other uuids) runs without that option, which is a no-op on a curated build.
cd ~/gitroot/deltasignal || exit 1
B=$HOME/deltasignal-catalogs/builds
A=$HOME/deltasignal-catalogs/analysis/189
mkdir -p "$A"
RUN=$1; shift
for a in "$@"; do
  echo "start $RUN $a at $(date -Is)" >> "$A/sched.log"
  case "$a" in
    20261222-lit-033-*) PIN=(--bench "DS_PIN_CURATED_ROOT=$B/20261222-lit-033-without") ;;
    *) PIN=() ;;
  esac
  scripts/run_arm.sh "$RUN" --catalog "$a" --axis curator --axis experimental --axis korkut --port 8111 \
      --bench DS_SOLVE_TIMEOUT=3600 "${PIN[@]}" > "$A/arm-$RUN-$a.log" 2>&1
  echo "end $RUN $a exit $? at $(date -Is)" >> "$A/sched.log"
done
echo "all done $RUN $(date -Is)" >> "$A/sched.log"
