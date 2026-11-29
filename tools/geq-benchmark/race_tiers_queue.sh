#!/bin/bash
# THE TIER RACE'S QUEUE: each case, once the machine is quiet.
#
#   race_tiers_queue.sh GATE LOCK [case ...]      default: vacuum skew three gf1
#
# GATE is the machine's build gate (gate.sh), LOCK the lock file it honours.
# Before each case this waits, without holding the gate, until
#   * gate.sh would open for a LOW-PRIORITY caller with ONE slot: no build,
#     test or direct run is going, no normal caller is waiting, no race lock,
#     and MemAvailable is above the gate's floor; and
#   * the 1-minute load has stayed under 2 for a minute,
# then runs `race_geq.py tiers <case> --lock LOCK`, which shuts the gate for the
# case and removes the lock on every exit. Between cases the gate opens, so
# other work proceeds and this waits again. A case that fails is logged and the
# queue goes on; at the end the cases are combined into
# runs/race-tiers/results/results.json.
#
# Environment: MEQ_RUNS_DIR, MEQ_INSTALL, MEQ_SIBLINGS and MEQ_BENCH_VENV as
# tools/meqpaths.py and race_tiers.py read them, so the harness can run from a
# worktree.
set -u
GATE=$1 LOCK=$2
shift 2
CASES=${*:-vacuum skew three gf1 aniso}
HERE=$(cd "$(dirname "$0")" && pwd)
PY=${MEQ_BENCH_VENV:-$HERE/../freegs4e-benchmark/venv/bin/python}
trap 'rm -f "$LOCK"; [ -n "${child:-}" ] && kill "$child" 2>/dev/null' EXIT

quiet() {
  local since=0
  while :; do
    if GATE_LOW_PRIORITY=1 GATE_MAX_JOBS=1 "$GATE" 600 > /dev/null; then
      load=$(cut -d' ' -f1 /proc/loadavg)
      if awk -v l="$load" 'BEGIN{exit !(l < 2.0)}'; then
        [ $since -eq 0 ] && since=$(date +%s)
        [ $(( $(date +%s) - since )) -ge 60 ] && return 0
        sleep 10
        continue
      fi
    fi
    since=0
    sleep 30
  done
}

# QUEUE_REQUIRE_FILE and QUEUE_REQUIRE_PATTERN: before any case, wait until
# that file has a line matching that pattern -- an install the race must run on.
require() {
  [ -z "${QUEUE_REQUIRE_FILE:-}" ] && return 0
  until grep -qE "$QUEUE_REQUIRE_PATTERN" "$QUEUE_REQUIRE_FILE" 2>/dev/null; do sleep 60; done
  echo "$(date '+%F %T') found: $(grep -E "$QUEUE_REQUIRE_PATTERN" "$QUEUE_REQUIRE_FILE" | tail -1)"
}

for case in $CASES; do
  echo "$(date '+%F %T') waiting for a quiet machine before $case"
  require
  quiet
  echo "$(date '+%F %T') racing $case"
  commit=
  [ -n "${QUEUE_REQUIRE_FILE:-}" ] && commit=$(grep -oE "${QUEUE_REQUIRE_PATTERN}" \
      "$QUEUE_REQUIRE_FILE" | tail -1 | grep -oE '[0-9a-f]{7,}$')
  "$PY" "$HERE/race_geq.py" tiers "$case" --lock "$LOCK" \
      ${commit:+--require-meq-commit "$commit"} &
  child=$!
  wait "$child"
  rc=$?
  child=
  rm -f "$LOCK"
  echo "$(date '+%F %T') $case rc=$rc"
done
"$PY" "$HERE/race_tiers.py" --combine
echo "$(date '+%F %T') queue done"
