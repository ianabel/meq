#!/bin/bash
# usage: edge-run.sh <build> <log> <test> [args...]
S=/tmp/claude-1000/-home-ian-projects-meq/844db1c2-5fcc-4cd9-823f-8d4edef909f8/scratchpad
b=$1; log=$2; t=$3; shift 3
$S/gate.sh 43200 || { echo "gate timeout" > $log; exit 1; }
mkdir -p $b/output/$t; cd $b/output/$t
start=$(date +%s)
OMP_NUM_THREADS=8 MKL_NUM_THREADS=1 nice -n 19 $b/tests/$t "$@" > $log 2>&1
rc=$?
echo "exit $rc after $(( $(date +%s) - start )) s" >> $log
echo "exit $rc"
