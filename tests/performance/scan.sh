#!/bin/sh
#
# The thread scan. One process per point, which is not fastidiousness: MKL fixes
# its threading at first use, so a sweep inside one process would measure the
# first setting several times and report it as a flat scaling curve.
#
# TWO AXES, SWEPT SEPARATELY, because they drive different things and sweeping
# them together produces a table that means nothing:
#
#   OMP_NUM_THREADS  drives MixedSystemHybridization's threaded element assembly.
#   MKL_NUM_THREADS  drives UMFPACK's BLAS and PARDISO's internal parallelism.
#
# Holding the other at 1 is what isolates each. Sweeping both at once was tried
# and is actively misleading -- UMFPACK's BLAS collapses under threading (see
# below) by a factor of 140, which swamps every other column in the row and
# makes the assembly speedup unreadable.
#
# MKL_THREADING_LAYER=GNU used to be set throughout, because
# /usr/lib/x86_64-linux-gnu/libblas.so.3 resolved to libmkl_rt, the dispatcher,
# which silently corrupted UMFPACK's BLAS-3 without it. meq now builds against
# its own SuiteSparse and links a threading layer directly, so there is no
# dispatcher and the variable is inert. It is dropped here for the same reason
# it is dropped from the ctests: most machines link no MKL at all. See
# tests/CMakeLists.txt.
#
# WHAT THE MKL AXIS IS ACTUALLY MEASURING, so nobody reads the collapse as a
# mistake: UMFPACK calls BLAS on the small dense frontal matrices of a sparse
# LU, thousands of times per factorisation, and a threaded call costs a fork, a
# join and a barrier that dwarf the arithmetic. PARDISO is a genuinely parallel
# sparse solver and should go the other way. The scan exists to show both.
#
# Usage:  tests/performance/scan.sh [build-dir] [repeats]
#
# Runs from any working directory. build-dir defaults to the project's
# builds/double, found from this script's own location (source/tests/performance
# under the project); a relative build-dir is taken from the working directory.
# Nothing is written: the binary reads no file and prints its tables.

HERE=$(cd "$(dirname "$0")" && pwd -P)
PROJECT=$(cd "$HERE/../../.." && pwd -P)
BUILD="${1:-$PROJECT/builds/double}"
REPEATS="${2:-3}"
BIN="$BUILD/tests/TraceSolverScaling"

[ -x "$BIN" ] || BIN="$BUILD/TraceSolverScaling"
if [ ! -x "$BIN" ]; then
	echo "scan.sh: cannot find TraceSolverScaling under $BUILD" >&2
	exit 1
fi

echo "scan.sh: $BIN, best of $REPEATS, $(nproc) cores available"

echo
echo "############################################################"
echo "# AXIS 1: assembly threads (OMP), MKL pinned to 1"
echo "############################################################"
for T in 1 2 4 8 16; do
	echo
	echo "======== OMP_NUM_THREADS=$T  MKL_NUM_THREADS=1 ========"
	OMP_NUM_THREADS="$T" MKL_NUM_THREADS=1 \
	OMP_PROC_BIND=close OMP_PLACES=cores \
	"$BIN" --repeats "$REPEATS"
done

echo
echo "############################################################"
echo "# AXIS 2: direct-solver threads (MKL), OMP pinned to 1"
echo "############################################################"
for T in 1 2 4 8 16; do
	echo
	echo "======== MKL_NUM_THREADS=$T  OMP_NUM_THREADS=1 ========"
	OMP_NUM_THREADS=1 MKL_NUM_THREADS="$T" \
	"$BIN" --repeats "$REPEATS"
done
