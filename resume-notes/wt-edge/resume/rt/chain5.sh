#!/bin/bash
# ReconstructionTangent's q~ red: default, hard max (c-bar), hard max pointwise,
# join pointwise, motion dropped -- one change per row against default.
S=/tmp/claude-1000/-home-ian-projects-meq/844db1c2-5fcc-4cd9-823f-8d4edef909f8/scratchpad
W=/home/ian/projects/meq/worktrees; B=$W/build-edge-double; O=$S/rt
until [ -f $S/stall/b4.out ] && [ $(grep -c "^exit" $S/stall/b4.out) -ge 3 ]; do sleep 30; done
$S/cont-build-long.sh $B $O/build.log ReconstructionTangent > $O/b.out
grep -q "^exit 0" $O/b.out || { echo BUILDFAIL >> $O/chain.out; exit 1; }
T=underAFollowingTauTheTangentIsTheReconstructionsDerivative
$S/edge-run.sh $B $O/default.log ReconstructionTangent --run_test=$T > /dev/null; echo "default $(tail -1 $O/default.log)" >> $O/chain.out
MEQ_DIAG_JOIN=0 $S/edge-run.sh $B $O/cbar-hard.log ReconstructionTangent --run_test=$T > /dev/null; echo "cbar-hard $(tail -1 $O/cbar-hard.log)" >> $O/chain.out
MEQ_DIAG_POINTWISE=1 $S/edge-run.sh $B $O/point-join.log ReconstructionTangent --run_test=$T > /dev/null; echo "point-join $(tail -1 $O/point-join.log)" >> $O/chain.out
MEQ_DIAG_POINTWISE=1 MEQ_DIAG_JOIN=0 $S/edge-run.sh $B $O/point-hard.log ReconstructionTangent --run_test=$T > /dev/null; echo "point-hard $(tail -1 $O/point-hard.log)" >> $O/chain.out
MEQ_DIAG_NOMOTION=1 $S/edge-run.sh $B $O/nomotion.log ReconstructionTangent --run_test=$T > /dev/null; echo "nomotion $(tail -1 $O/nomotion.log)" >> $O/chain.out
echo RTDONE >> $O/chain.out
