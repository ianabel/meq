#!/usr/bin/env bash
# Builds what CI's full job links MEQ against into one prefix: oneMKL, SUNDIALS,
# gslib, and the MFEM snapshot, all as pinned in tools/ci/dependencies.env.
#
#   tools/ci/build-dependencies.sh <prefix>
#
# The prefix ends up holding mkl/, sundials/, gslib/ and mfem/ (MEQ's MFEM_DIR)
# and nothing else, since the workflow caches it whole; sources and build trees
# go to a temporary directory that is removed. JOBS sets the build width
# (default 4).
#
# The MFEM options follow the development machine's double CPU install
# (CLAUDE_MFEM.md): double precision, EXCEPTIONS, ZLIB, LAPACK, OPENMP with
# THREAD_SAFE, MEMALLOC, SUNDIALS, SUITESPARSE, GSLIB and MKL_PARDISO, position
# independent, with BLAS, LAPACK and PARDISO all on MKL's gnu_thread layer so
# that the link line names one threading layer (MEQ's configure refuses two).
# SuiteSparse is the distribution's (7.12, as on that machine). The packages
# this needs are in the workflow's apt step.
#
# MFEM is built -ffp-contract=off, as MEQ's host C++ is (CMakeLists.txt, "NO
# FLOATING-POINT CONTRACTION"): MEQ's tests hold some of its routes to MFEM's
# to the bit (FaceQuadratureTableTests), which needs both to round every
# product. The runner's g++ defaults to x86-64-v3 and so
# would contract; the development machine's MFEM is built for baseline x86-64,
# which has no FMA, and rounds every product already.

set -euo pipefail

if [[ $# -ne 1 ]]; then
	echo "usage: $0 <prefix>" >&2
	exit 2
fi

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=dependencies.env
source "${here}/dependencies.env"

prefix="$(realpath -m "$1")"
jobs="${JOBS:-4}"
work="$(mktemp -d)"
trap 'rm -rf "${work}"' EXIT
mkdir -p "${prefix}"

fetch()   # url file sha256 (empty: unchecked)
{
	curl -fsSL --retry 3 --retry-delay 5 -o "$2" "$1"
	if [[ -n "${3:-}" ]]; then
		echo "$3  $2" | sha256sum -c -
	fi
}

# ---------------------------------------------------------------------------
# oneMKL: three .deb files unpacked, not installed, so that nothing lands in
# /opt and the result can be cached; then everything MEQ does not link is
# removed (it is about 2 GB whole).
# ---------------------------------------------------------------------------
echo "::group::oneMKL ${MKL_DEB_VERSION}"
pool="https://apt.repos.intel.com/oneapi/pool/main"
fetch "${pool}/intel-oneapi-mkl-core-${MKL_VERSION}-${MKL_DEB_VERSION}_amd64.deb" \
	"${work}/mkl-core.deb" "${MKL_CORE_SHA256}"
fetch "${pool}/intel-oneapi-mkl-core-devel-${MKL_VERSION}-${MKL_DEB_VERSION}_amd64.deb" \
	"${work}/mkl-core-devel.deb" "${MKL_CORE_DEVEL_SHA256}"
fetch "${pool}/intel-oneapi-mkl-classic-include-${MKL_VERSION}-${MKL_DEB_VERSION}_amd64.deb" \
	"${work}/mkl-include.deb" "${MKL_INCLUDE_SHA256}"
for deb in "${work}"/mkl-*.deb; do
	dpkg-deb -x "${deb}" "${work}/mkl-root"
	rm -f "${deb}"
done
rm -rf "${prefix}/mkl"
mv "${work}/mkl-root/opt/intel/oneapi/mkl/${MKL_VERSION}" "${prefix}/mkl"
rm -rf "${work}/mkl-root"
# Kept: the LP64 interface, the GNU OpenMP threading layer and the core, shared
# and static (the Python module links the static three when it finds them),
# and the per-instruction-set kernels the core loads at run time.
find "${prefix}/mkl/lib" -maxdepth 1 \( -type f -o -type l \) \
	! -name 'libmkl_core.*' ! -name 'libmkl_intel_lp64.*' ! -name 'libmkl_gnu_thread.*' \
	! -name 'libmkl_def.so*' ! -name 'libmkl_mc3.so*' ! -name 'libmkl_avx*.so*' \
	! -name 'libmkl_vml_*.so*' -delete
rm -rf "${prefix}/mkl/lib/cmake" "${prefix}/mkl/lib/pkgconfig" "${prefix}/mkl/share" \
	"${prefix}/mkl/bin" "${prefix}/mkl/env" "${prefix}/mkl/etc"
du -sh "${prefix}/mkl"
echo "::endgroup::"

mkl_lib="${prefix}/mkl/lib"
mkl_link="-L${mkl_lib};-Wl,-rpath,${mkl_lib};-lmkl_intel_lp64;-lmkl_gnu_thread;-lmkl_core;-lgomp;-lpthread;-lm;-ldl"

# ---------------------------------------------------------------------------
# SUNDIALS
# ---------------------------------------------------------------------------
echo "::group::SUNDIALS ${SUNDIALS_VERSION}"
fetch "https://github.com/LLNL/sundials/releases/download/v${SUNDIALS_VERSION}/sundials-${SUNDIALS_VERSION}.tar.gz" \
	"${work}/sundials.tar.gz"
tar -xzf "${work}/sundials.tar.gz" -C "${work}"
cmake -S "${work}/sundials-${SUNDIALS_VERSION}" -B "${work}/sundials-build" \
	-DCMAKE_BUILD_TYPE=Release \
	-DCMAKE_INSTALL_PREFIX="${prefix}/sundials" \
	-DCMAKE_POSITION_INDEPENDENT_CODE=ON \
	-DBUILD_SHARED_LIBS=ON -DBUILD_STATIC_LIBS=ON \
	-DSUNDIALS_INDEX_SIZE=64 \
	-DEXAMPLES_ENABLE_C=OFF -DEXAMPLES_ENABLE_CXX=OFF -DEXAMPLES_INSTALL=OFF
cmake --build "${work}/sundials-build" -j"${jobs}"
cmake --install "${work}/sundials-build"
rm -rf "${work}/sundials-build" "${work}/sundials-${SUNDIALS_VERSION}" "${work}/sundials.tar.gz"
echo "::endgroup::"

# ---------------------------------------------------------------------------
# gslib, serial and position independent
# ---------------------------------------------------------------------------
echo "::group::gslib ${GSLIB_VERSION}"
fetch "https://github.com/Nek5000/gslib/archive/refs/tags/v${GSLIB_VERSION}.tar.gz" \
	"${work}/gslib.tar.gz"
tar -xzf "${work}/gslib.tar.gz" -C "${work}"
make -C "${work}/gslib-${GSLIB_VERSION}" CC=gcc MPI=0 CFLAGS="-O2 -fPIC" \
	DESTDIR="${prefix}/gslib"
test -f "${prefix}/gslib/lib/libgs.a"
rm -rf "${work}/gslib-${GSLIB_VERSION}" "${work}/gslib.tar.gz"
echo "::endgroup::"

# ---------------------------------------------------------------------------
# MFEM, the pinned snapshot
# ---------------------------------------------------------------------------
echo "::group::MFEM ${MFEM_SNAPSHOT}"
fetch "https://github.com/ianabel/mfem-meq-integration/archive/${MFEM_SNAPSHOT}.tar.gz" \
	"${work}/mfem.tar.gz"
tar -xzf "${work}/mfem.tar.gz" -C "${work}"
src="${work}/mfem-meq-integration-${MFEM_SNAPSHOT}"
cmake -S "${src}" -B "${work}/mfem-build" \
	-DCMAKE_BUILD_TYPE=Release \
	-DCMAKE_CXX_FLAGS=-ffp-contract=off \
	-DCMAKE_INSTALL_PREFIX="${prefix}/mfem" \
	-DCMAKE_POSITION_INDEPENDENT_CODE=ON \
	-DMFEM_PRECISION=double \
	-DMFEM_USE_MPI=NO \
	-DMFEM_USE_EXCEPTIONS=YES \
	-DMFEM_USE_ZLIB=YES \
	-DMFEM_USE_LAPACK=YES \
	-DMFEM_USE_OPENMP=YES -DMFEM_THREAD_SAFE=YES \
	-DMFEM_USE_MEMALLOC=YES \
	-DMFEM_USE_SUNDIALS=YES -DSUNDIALS_DIR="${prefix}/sundials" \
	-DMFEM_USE_SUITESPARSE=YES \
	-DMFEM_USE_GSLIB=YES -DGSLIB_DIR="${prefix}/gslib" \
	-DMFEM_USE_MKL_PARDISO=YES \
	-DMKL_PARDISO_DIR="${prefix}/mkl" \
	-DMKL_LIBRARY_DIR="${mkl_lib}" \
	-DMKL_PARDISO_INCLUDE_DIR="${prefix}/mkl/include" \
	-DMKL_PARDISO_LIBRARY="${mkl_lib}/libmkl_core.so" \
	-DMKL_PARDISO_MKL_LP64_LIBRARY="${mkl_lib}/libmkl_intel_lp64.so" \
	-DMKL_PARDISO_MKL_SEQUENTIAL_LIBRARY="${mkl_lib}/libmkl_gnu_thread.so" \
	-DMKL_PARDISO_LIBRARIES="${mkl_lib}/libmkl_core.so;${mkl_lib}/libmkl_intel_lp64.so;${mkl_lib}/libmkl_gnu_thread.so" \
	-DBLAS_LIBRARIES="${mkl_link}" \
	-DLAPACK_LIBRARIES="${mkl_link}" \
	-DMFEM_ENABLE_TESTING=OFF -DMFEM_ENABLE_EXAMPLES=OFF \
	-DMFEM_ENABLE_MINIAPPS=OFF -DMFEM_ENABLE_BENCHMARKS=OFF
cmake --build "${work}/mfem-build" -j"${jobs}"
cmake --install "${work}/mfem-build"
cp "${src}/PROVENANCE.md" "${prefix}/mfem/PROVENANCE.md"
rm -rf "${work}/mfem-build" "${src}" "${work}/mfem.tar.gz"
grep -E '^MFEM_USE_[A-Z_]+ += YES' "${prefix}/mfem/share/mfem/config.mk"
# The installed config.mk's MFEM_CXXFLAGS is the compile line's flags
# (CMAKE_CXX_FLAGS_RELEASE and CMAKE_CXX_FLAGS), so the build requirement is
# read off it rather than trusted to the configure line above.
grep -E '^MFEM_CXXFLAGS ' "${prefix}/mfem/share/mfem/config.mk"
if ! grep -qE '^MFEM_CXXFLAGS .*-ffp-contract=off' "${prefix}/mfem/share/mfem/config.mk"; then
	echo "::error::MFEM was not built -ffp-contract=off (config.mk's MFEM_CXXFLAGS)" >&2
	exit 1
fi
echo "::endgroup::"

du -sh "${prefix}"/*
