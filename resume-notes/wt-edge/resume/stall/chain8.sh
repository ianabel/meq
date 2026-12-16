#!/bin/bash
# The merit scan along the step: branch step 15 and 8, base step 8 and 15.
export GATE_LOW_PRIORITY=1
S=/tmp/claude-1000/-home-ian-projects-meq/844db1c2-5fcc-4cd9-823f-8d4edef909f8/scratchpad
W=/home/ian/projects/meq/worktrees
O=$S/stall
$S/cont-build-long.sh $W/build-edge-diag $O/build-diag8.log meq > $O/b8.out
$S/cont-build-long.sh $W/build-edge-base $O/build-base8.log meq >> $O/b8.out
cat $O/b8.out >> $O/chain.out
[ $(grep -c "^exit 0" $O/b8.out) -eq 2 ] || { echo BUILDFAIL >> $O/chain.out; exit 1; }
CFG=$S/margin/mirror-edge/midplane-th10-s160/midplane-th10-s160.toml
MSH=$S/margin/mirror-edge/mirror-three-species.msh
run() { tag=$1; bin=$2; shift 2
  $S/gate.sh 43200 >/dev/null || { echo "gate timeout" >> $O/chain.out; exit 1; }
  d=$O/$tag; rm -rf $d; mkdir -p $d; cp $CFG $MSH $d/; cd $d
  s=$(date +%s)
  env OMP_NUM_THREADS=8 MKL_NUM_THREADS=1 "$@" nice -n 19 $bin --mesh-ready midplane-th10-s160.toml > log.txt 2>err.txt
  echo "$tag exit $? $(( $(date +%s) - s )) s" >> $O/chain.out
}
B=$W/build-edge-base/meq; E=$W/build-edge-diag/meq
run scan-edge15 $E MEQ_DIAG_STEP=15 MEQ_DIAG_JAC=1 MEQ_DIAG_SCAN=1
run scan-base8 $B MEQ_DIAG_STEP=8 MEQ_DIAG_JAC=1 MEQ_DIAG_SCAN=1
run scan-edge8 $E MEQ_DIAG_STEP=8 MEQ_DIAG_JAC=1 MEQ_DIAG_SCAN=1
echo SCANDONE >> $O/chain.out
