#!/bin/bash
# After chain6: the theta = 1000 gauge-knot ladder, join against hard max.
export GATE_LOW_PRIORITY=1
S=/tmp/claude-1000/-home-ian-projects-meq/844db1c2-5fcc-4cd9-823f-8d4edef909f8/scratchpad
B=/home/ian/projects/meq/worktrees/build-edge-double; O=$S/gk
until grep -q "RTDONE\|BUILDFAIL" $S/rt/chain.out $S/stall/chain.out 2>/dev/null; do sleep 30; done
T="midplane/theGaugeKnotsAreInTheBorderedTangentUnderAFollowingTau"
g() { tag=$1; shift; env "$@" $S/edge-run.sh $B $O/$tag.log RotatingMirror --run_test=$T > /dev/null; echo "$tag $(tail -1 $O/$tag.log)" >> $O/chain.out; }
g join X=1
g hard MEQ_DIAG_JOIN=0
g join-pointwise MEQ_DIAG_POINTWISE=1
echo GKDONE >> $O/chain.out
