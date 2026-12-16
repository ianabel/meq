#!/bin/bash
# After the scans: rebuild with the per-call table, EdgeShareTau, the
# RotatingMirror rerun, the cost pair, the 2x2, ReconstructionTangent.
export GATE_LOW_PRIORITY=1
S=/tmp/claude-1000/-home-ian-projects-meq/844db1c2-5fcc-4cd9-823f-8d4edef909f8/scratchpad
W=/home/ian/projects/meq/worktrees
O=$S/stall; C=$S/cost; R=$S/rt
until grep -q "SCANDONE\|BUILDFAIL\|gate timeout" $O/chain.out; do sleep 30; done
$S/cont-build-long.sh $W/build-edge-diag $O/build-diag9.log meq > $O/b9.out
$S/cont-build-long.sh $W/build-edge-double $O/build-double9.log EdgeShareTau RotatingMirror ReconstructionTangent meq >> $O/b9.out
cat $O/b9.out >> $O/chain.out
[ $(grep -c "^exit 0" $O/b9.out) -eq 2 ] || { echo BUILDFAIL9 >> $O/chain.out; exit 1; }
D=$W/build-edge-double
CFG=$S/margin/mirror-edge/midplane-th10-s160/midplane-th10-s160.toml
MSH=$S/margin/mirror-edge/mirror-three-species.msh
scan() { tag=$1; bin=$2; shift 2
  $S/gate.sh 43200 >/dev/null || { echo "gate timeout" >> $O/chain.out; exit 1; }
  d=$O/$tag; rm -rf $d; mkdir -p $d; cp $CFG $MSH $d/; cd $d
  s=$(date +%s)
  env OMP_NUM_THREADS=8 MKL_NUM_THREADS=1 "$@" nice -n 19 $bin --mesh-ready midplane-th10-s160.toml > log.txt 2>err.txt
  echo "$tag exit $? $(( $(date +%s) - s )) s" >> $O/chain.out
}
scan scan-edge7 $W/build-edge-diag/meq MEQ_DIAG_STEP=7 MEQ_DIAG_JAC=1 MEQ_DIAG_SCAN=1
scan scan-base7 $W/build-edge-base/meq MEQ_DIAG_STEP=7 MEQ_DIAG_JAC=1 MEQ_DIAG_SCAN=1
echo SCAN7DONE >> $O/chain.out
$S/edge-run.sh $D $O/edgesharetau.log EdgeShareTau > /dev/null; echo "EdgeShareTau $(tail -1 $O/edgesharetau.log)" >> $O/chain.out
T="driver/theShippedMirrorSolvesThroughTheDriver,theAnisotropicMirrorThroughTheDriverIsTheLibrarys"
$S/edge-run.sh $D $S/rm/fixed.log RotatingMirror --run_test=$T >/dev/null
echo "rm-fixed $(tail -1 $S/rm/fixed.log)" >> $O/chain.out
one() { tag=$1; bin=$2; shift 2
  $S/gate.sh 43200 >/dev/null || { echo "gate timeout" >> $C/run.out; exit 1; }
  d=$C/$tag; rm -rf $d; mkdir -p $d
  cp $S/margin/mirror-edge/midplane-th10-s40/midplane-th10-s40.toml $S/margin/mirror-edge/mirror-three-species.msh $d/
  cd $d
  echo "$tag start $(date +%T) load $(cut -d' ' -f1-3 /proc/loadavg)" >> $C/run.out
  /usr/bin/time -v env OMP_NUM_THREADS=8 MKL_NUM_THREADS=1 "$@" nice -n 19 $bin --mesh-ready --profile midplane-th10-s40.toml > log.txt 2> err.txt
  echo "$tag exit $? $(date +%T) load $(cut -d' ' -f1-3 /proc/loadavg) $(grep -E 'Elapsed|Percent of CPU|DIAG' err.txt | tr '\n' ' ')" >> $C/run.out
}
B=$W/build-edge-base/meq; E=$W/build-edge-diag/meq
for r in 1 2; do one pbase-$r $B X=1; one pcall-$r $E MEQ_DIAG_TABLE=1; done
one pcall-omp1 $E MEQ_DIAG_TABLE=1 OMP_NUM_THREADS=1
echo COST9DONE >> $C/run.out
CFG=$S/margin/mirror-edge/midplane-th10-s160/midplane-th10-s160.toml
MSH=$S/margin/mirror-edge/mirror-three-species.msh
run() { tag=$1; bin=$2; extra=$3; shift 3
  $S/gate.sh 43200 >/dev/null || { echo "gate timeout" >> $O/chain.out; exit 1; }
  d=$O/$tag; rm -rf $d; mkdir -p $d; cp $CFG $MSH $d/; cd $d
  s=$(date +%s)
  env OMP_NUM_THREADS=8 MKL_NUM_THREADS=1 "$@" nice -n 19 $bin --mesh-ready $extra midplane-th10-s160.toml > log.txt 2>err.txt
  echo "$tag exit $? $(( $(date +%s) - s )) s" >> $O/chain.out
}
run base-prof $B --profile X=1
run edge-prof $E --profile X=1
run cbar-hard $E --profile MEQ_DIAG_JOIN=0
run point-join $E --profile MEQ_DIAG_POINTWISE=1
run point-hard $E --profile MEQ_DIAG_POINTWISE=1 MEQ_DIAG_JOIN=0
echo STALLDONE >> $O/chain.out
T=underAFollowingTauTheTangentIsTheReconstructionsDerivative
rt() { tag=$1; shift; env "$@" $S/edge-run.sh $D $R/$tag.log ReconstructionTangent --run_test=$T > /dev/null; echo "$tag $(tail -1 $R/$tag.log)" >> $R/chain.out; }
rt default X=1
rt cbar-hard MEQ_DIAG_JOIN=0
rt point-join MEQ_DIAG_POINTWISE=1
rt point-hard MEQ_DIAG_POINTWISE=1 MEQ_DIAG_JOIN=0
rt nomotion MEQ_DIAG_NOMOTION=1
echo RTDONE >> $R/chain.out
