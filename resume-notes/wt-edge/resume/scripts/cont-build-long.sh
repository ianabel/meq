#!/bin/bash
# usage: cont-build.sh <builddir> <log> [targets...]
S=/tmp/claude-1000/-home-ian-projects-meq/844db1c2-5fcc-4cd9-823f-8d4edef909f8/scratchpad
b=$1; log=$2; shift 2
$S/gate.sh 43200 || { echo "exit gate-timeout"; exit 1; }
if [ $# -gt 0 ]; then t="--target $*"; fi
nice -n 19 cmake --build $b -j6 $t > $log 2>&1
echo "exit $?"
grep -E "error|Error" $log | head -20
