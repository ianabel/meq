#!/bin/bash
# Block (bounded) until this caller may start a build or a ctest.
# The machine allows TWO builds/ctests at once (-j6), counted machine-wide (the user,
# 2026-11-25: a load of 40 was slower than queuing; three from 2026-11-21), and none
# while a timing race (race_geq.py, or scratchpad/race.lock) runs, or while
# memory is short (MemAvailable < GATE_MIN_FREE_GB, default 8). Counts top-level jobs only: a
# `cmake --build`, a `ctest`, a `ninja`, or a `make` whose parent is not itself
# make/cmake/ninja (so a build's own make children are not counted twice).
# Exit 0 when the caller may go, 1 on timeout. Usage: gate.sh [seconds]
# GATE_LOW_PRIORITY=1: wait also while any normal caller is waiting (see below).
limit=${1:-7200}
maxfile=$(dirname "$0")/gate-max-jobs
curmax() { if [ -n "$GATE_MAX_JOBS" ]; then echo "$GATE_MAX_JOBS"; elif [ -r "$maxfile" ]; then cat "$maxfile"; else echo 3; fi; }
start=$(date +%s)
self=$$
jobs_now() {
  ps -eo pid=,ppid=,args= | awk -v s="$self" '
    { pid=$1; ppid=$2; $1=""; $2=""; sub(/^  /,""); args[pid]=$0; parent[pid]=ppid }
    END {
      n=0; race=0
      for (p in args) {
        a=args[p]
        if (p==s || parent[p]==s || a ~ /gate\.sh|grep|awk/) continue
        if (a ~ /race_geq\.py/) { race=1; continue }
        top = (a ~ /^(\S*\/)?cmake --build/ || a ~ /^(\S*\/)?ctest( |$)/ || a ~ /^(\S*\/)?ninja( |$)/)
        if (!top && a ~ /^(\S*\/)?g?make( |$)/) {
          pa = args[parent[p]]
          top = !(pa ~ /(^|\/)(g?make|cmake|ninja)( |$)/ || pa ~ /cmake --build/)
        }
        # A test binary or a meq run started directly (not under ctest) is a
        # job too: ./Name or .../tests/Name, and meq or meq-* run by hand.
        if (!top && (a ~ /^(\S*\/tests\/|\.\.?\/(\.\.\/)*)[A-Z][A-Za-z0-9_]+( |$)/ || a ~ /^(\S*\/)?meq(-[A-Za-z0-9._-]+)?( |$)/)) {
          q = parent[p]; under = 0
          for (i = 0; i < 4 && q > 1; i++) { if (args[q] ~ /(^|\/)ctest( |$)/) { under = 1; break }; q = parent[q] }
          top = !under
        }
        if (top) n++
      }
      print n, race
    }'
}
WAITDIR=$(dirname "$0")/gate-waiting
trap 'rm -f "$WAITDIR/$self"' EXIT
LOCK=/tmp/claude-1000/-home-ian-projects-meq/844db1c2-5fcc-4cd9-823f-8d4edef909f8/scratchpad/mfem-refresh.lock
while true; do
  if [ -e "$LOCK" ] && [ -z "$GATE_IGNORE_LOCK" ]; then
    now=$(date +%s); [ $((now-start)) -ge $limit ] && { echo "gate: TIMEOUT (MFEM refresh in progress)"; exit 1; }
    sleep 30; continue
  fi
  read n race < <(jobs_now)
  # PRIORITY: a normal caller registers in $WAITDIR while it waits; a caller
  # with GATE_LOW_PRIORITY=1 (the user, 2026-11-25: tau_K) opens only when no
  # live normal caller is waiting, so it never takes a slot ahead of one.
  if [ -z "$GATE_LOW_PRIORITY" ]; then
    mkdir -p "$WAITDIR"; : > "$WAITDIR/$self"
  fi
  blocked=0
  if [ -n "$GATE_LOW_PRIORITY" ]; then
    for w in "$WAITDIR"/*; do
      [ -e "$w" ] || continue
      if kill -0 "$(basename "$w")" 2>/dev/null; then blocked=1; else rm -f "$w"; fi
    done
  fi
  # RACE LOCK and MEMORY (the user, 2026-11-29: 28 GB of RAM, and geq at 1025^2
  # comes close): a timing race may also hold scratchpad/race.lock, and no
  # job opens while MemAvailable is under GATE_MIN_FREE_GB (default 8).
  [ -e "$(dirname "$0")/race.lock" ] && race=1
  avail=$(awk '/^MemAvailable:/ { print int( $2/1048576 ) }' /proc/meminfo)
  lowmem=0; [ "$avail" -lt "${GATE_MIN_FREE_GB:-8}" ] && lowmem=1
  # LOAD (the user, 2026-11-30): target a load of 14 to 16 on 8 cores with SMT;
  # the user backs off their own work if that is what holds it up. A job opens
  # below GATE_MAX_LOAD (default 10, so a -j6 build or an OMP 8 run lands near
  # 16), or whenever nothing else of ours runs, so other load never starves us.
  load1=$(cut -d' ' -f1 /proc/loadavg)
  highload=0; awk -v l="$load1" -v m="${GATE_MAX_LOAD:-10}" 'BEGIN{exit !(l >= m)}' && [ "$n" -gt 0 ] && highload=1
  if [ "$race" -eq 0 ] && [ "$blocked" -eq 0 ] && [ "$lowmem" -eq 0 ] && [ "$highload" -eq 0 ] && [ "$n" -lt "$(curmax)" ]; then echo "gate: open at $(date +%T) ($n other job(s) running${GATE_LOW_PRIORITY:+, low priority})"; exit 0; fi
  now=$(date +%s)
  if [ $((now-start)) -ge $limit ]; then echo "gate: TIMEOUT ($n job(s), race=$race, load $load1)"; exit 1; fi
  sleep 20
done
