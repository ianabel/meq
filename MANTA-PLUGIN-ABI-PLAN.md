# MEQ inside MaNTA's process: the plugin ABI

What it takes for MEQ's code to run as a physics plugin MaNTA `dlopen`s
(`MEQ-INTERFACE-BRIEF-FROM-MANTA.md` §7.2; `MANTA-EQUILIBRIUM-PLAN.md` D2).
MaNTA's `manta.pc` asks a plugin for `-std=c++23`, a concrete `-march=`
(`znver2` on this machine; **empty** in MaNTA's `build/clang19`), and
`-DEIGEN_USE_BLAS` (plus `-DEIGEN_DONT_PARALLELIZE` in its current
`manta.pc.in`; `build/release`'s older `.pc` lacks it).

The digits below are on branch `manta/plugin-abi`, g++ 15.2, nvcc 13.4, CMake
4.2, Eigen 3.4.0, Ryzen 3800X, `MKL_NUM_THREADS=1 OMP_NUM_THREADS=2`. They move
to `MEASUREMENTS.md` under an anchor when this merges.

## What the build offers (all off by default)

| CMake | effect |
|---|---|
| `MEQ_CXX_STANDARD` = 17, 20, 23 | the standard for host **and** device sources |
| `MEQ_MARCH` | `-march=` for the host compiler (and nvcc's, via `-Xcompiler`) |
| `MEQ_FP_CONTRACT_OFF` | `-ffp-contract=off`; **defaults ON whenever `MEQ_MARCH` is set** |
| `MEQ_EIGEN_USE_BLAS` | `EIGEN_USE_BLAS` on every translation unit of the build |
| `MEQ_MANTA_PC` | a `manta.pc`; its `Cflags` set the three above |
| `MEQ_SHARED_LIBRARY` | `libmeq.so`: `meq_core` whole, exporting `meq::` only (`cmake/meq-exports.map`) |

The default configure produces the same compile line for every `meq_core`
source as `builds/double` (checked token by token from `compile_commands.json`;
the one difference is the Python module's `-fno-semantic-interposition`,
absent because the comparison tree was configured `MEQ_PYTHON=OFF`).

## C++23

**MEQ needs no source change.** Every target — `meq_core`, `meq`,
`meq-convert`, every test — builds at `-std=c++23` under g++ 15 with no error
and no new warning, and the seven `*Device.cpp` files build under nvcc 13.4 at
`-std=c++23`. toml11 at C++23 warns `-Wdeprecated-literal-operator`, silenced
in MEQ because it is an `-isystem` path; MFEM's headers are silent.

**CMake 4.2 does not know nvcc's C++23** (`Compiler/NVIDIA.cmake` stops at
20; `CUDA_STANDARD 23` is "not supported"), so the build defines
`CMAKE_CUDA23_STANDARD_COMPILE_OPTION` itself after `enable_language(CUDA)`.

**C++23 alone does not move an answer**: `SolovievConvergence`,
`SurfaceFitConvergence` and `SafetyFactorSolver` print byte-identical output at
17 and at 23.

clang 19 is not verified: it parses `Config.cpp` and `SurfaceFit.cpp` at C++23,
but every MFEM translation unit stops at `omp.h`, since this machine has no
`libomp-dev` for clang 19.

## `-march`

`-march=znver2` brings FMA, and **both g++ 15 and clang 19 then contract
`a*b + c` at `-O3`, at `-std=c++17` and `-std=c++23` alike** (checked on a
one-line function). That breaks a contract MEQ has made:

| `-march=znver2` with | `DeviceRowsTests`, cuda | debug backend | `SolovievConvergence` | threaded = serial (`SolverContract`) |
|---|---|---|---|---|
| contraction (compiler default) | **6 failures** (`device …116 against host …113`) | **6 failures** | one printed digit moves (`8.816318e-10` → `…315e-10`) | holds |
| `-ffp-contract=off` | passes | passes | byte-identical | holds |

So `MEQ_FP_CONTRACT_OFF` defaults ON beside `MEQ_MARCH`. With it, what still
moves is Eigen: its packets widen from SSE2 to AVX2, which reorders its
reductions, so `SurfaceFitConvergence` and `SafetyFactorSolver` move in the
round-off digits (the ellipse fit's `minimum norm` residual `8.723840e-11` →
`8.985708e-11`; the `nstx` tail at `Ψ_N = 0.5`, `1.342630e-10` →
`1.333686e-10`; `worst |g − g_exact|/g` `3.632607e-10` → `3.639556e-10`). The
zero axis spread stays `0.000e+00`, and every case passes.

MFEM's install is baseline. Mixing is safe as far as is known: MFEM's ABI does
not depend on `-march`, and MFEM's inline header code compiled in MEQ's units
rounds as it did once contraction is off.

## `EIGEN_USE_BLAS`

MEQ needs no new library for it: MFEM's link line already carries oneAPI MKL,
`mkl_intel_lp64` (32-bit `int`, which is what Eigen passes). Four units include
Eigen: `SurfaceFit`, `RegularisedLeastSquares`, `SafetyFactor`,
`SafetyFactorSolve`.

**It makes MEQ's fit depend on `MKL_NUM_THREADS`**, which
`EIGEN_DONT_PARALLELIZE` exists to prevent (`CMakeLists.txt`, at that line):
`SurfaceFitConvergence` with `EIGEN_USE_BLAS` prints different digits at
`MKL_NUM_THREADS=1` and `4` (`minimum norm` `9.043301e-11` against
`9.011345e-11`); the default build prints the same file at both. ctest pins MKL
to one thread, so the suite cannot see this; MaNTA's process sets its own.

## The alternative: keep MEQ's Eigen hidden — recommended

The hazard the three flags address is **one Eigen symbol with two bodies in
one process**. It exists in two places, and matching flags is one way to remove
it; not sharing the symbols is the other.

* **Inside the plugin's link.** The adapter (MaNTA's flags) and `meq_core`
  instantiate the same Eigen templates under the same mangled names; the static
  linker keeps one body for both callers.
* **Across the process.** MaNTA links `-rdynamic`. `build/release`'s `MaNTA`
  exports 97 toml11 and Eigen data objects — toml11's per-rule `syntax::…
  ::cache` statics with their guard variables, and Eigen's
  `manage_caching_sizes::m_cacheSizes` — which bind any default-visibility
  copy a plugin carries. (Its functions are internalised
  by LTO; a non-LTO MaNTA would export those too.)

`MEQ_SHARED_LIBRARY` builds `libmeq.so` with a version script that exports
`meq::` (1419 symbols) and makes everything else local, so MEQ's Eigen, toml11,
Boost and MFEM are bound inside it and neither hazard can reach them. The
adapter is then the only unit that needs MaNTA's flags. `meq/Run.hpp` reaches
only the standard library (`string`, `vector`, `variant`, `optional`,
`function`, `map`, `unique_ptr`), so the C++23 adapter and a C++17 `libmeq.so`
meet on libstdc++ types under one compiler.

**Prototyped**: an adapter compiled with `build/eigen-dpar/manta.pc`'s flags
(MaNTA's `EquilibriumModel.hpp` first, then `meq/Run.hpp`), linked against
`libmeq.so`, `dlopen`ed `RTLD_NOW | RTLD_GLOBAL` by a host built like MaNTA
(the same flags, `-flto=auto -rdynamic`, its own Eigen products and a toml11
parse before the `dlopen`). It runs `examples/flux-surfaces.toml` through
`prepare`/`solve`/`fluxSurfacesAt`, and its 36 surface values (and their sum, to 17 digits) are **bit for bit**
those of the same library run by a host with no Eigen, toml11 or MKL of its own
— **provided the host's MKL and OpenMP are MEQ's** (next section).

Recommendation: **`MEQ_SHARED_LIBRARY` for the plugin, at MEQ's default flags;
`MEQ_CXX_STANDARD=23` optional (free, and removes any doubt about mixing
standards); `MEQ_MARCH` and `MEQ_EIGEN_USE_BLAS` not used.** The matched-flags
route works — every test run passes — but costs MEQ its printed digits in
every Eigen-touching output, and with `EIGEN_USE_BLAS` its independence of
`MKL_NUM_THREADS`, to solve a problem the version script removes outright.

## One MKL, one OpenMP

Measured with the prototype, reading `LD_DEBUG=bindings`:

| host's MKL | MEQ's `dgemm_` binds to | MEQ's `GOMP_parallel` binds to | surface values vs MEQ's own |
|---|---|---|---|
| none (reference) | oneAPI 2026.2, layered | `libgomp` | — |
| Debian MKL 2020 `libmkl_rt` (MaNTA `build/release`'s `-lblas`) | Debian 2020 | **`libiomp5`** | differ ~1e-13 relative |
| oneAPI 2026.2 `libmkl_rt` (MaNTA `build/mkl-cuda`), default layer | oneAPI 2026.2 rt | **`libiomp5`** | differ |
| the same, `MKL_THREADING_LAYER=GNU` | oneAPI 2026.2 rt | `libgomp` | **identical** |

The host here calls MKL **before** the `dlopen`, which is the worst case;
`MaNTA.cpp` loads plugins before it solves, and whether its `libmkl_rt` then
finds `libgomp` and takes the GNU layer on its own, as PY-6 found for the
Python route, is not measured. What follows:

* **MaNTA must be the oneAPI build** (`build/mkl-cuda`, which also links
  `sundials/cuda-install`, MEQ's SUNDIALS — one SONAME per process), as PY-6
  settled for Python.
* **The plugin should refuse a second OpenMP runtime at load**, as `meq`'s
  Python module does at import (`python/meq/__init__.py`), or carry MKL static
  and hidden as that module does. Not built.

## Also needed

* **PIC.** `meq_core` (set by `MEQ_SHARED_LIBRARY`) and MFEM; the installed
  `libmfem.a` and `gslib`'s `libgs.a` link into `libmeq.so` with
  `--no-undefined`, so both are position independent as installed.
  `../../mfem/install-single` is not, so a single-precision plugin cannot be
  built — and MaNTA is double anyway.
* **CUDA.** `libmeq.so` carries its own device link (`CUDA_RESOLVE_DEVICE_SYMBOLS`).
  The prototype ran on the host only; a plugin under `--device cuda` is not run.
* **Never `-lmanta`** in the adapter (a second registry). An adapter compiled
  with `EIGEN_USE_BLAS` should also not link a BLAS of its own: linking
  `-lblas` put Debian's MKL ahead of MEQ's in the plugin's own lookup scope.
* **toml11 crosses MaNTA's factory signature** (`toml::value const &`). Both
  pin `b32a2ff`, and toml11's inline namespace is `toml11_4_4_0`, so a version
  mismatch is a link error — but two different commits of 4.4.0 would not be.
  Keep the pins together.

* **One Eigen configuration per link, in MEQ's own build too.**
  `EIGEN_DONT_PARALLELIZE` is `PRIVATE` to `meq_core`, and
  `tests/performance/InversionScaling.cpp` includes Eigen without it, so that
  one executable links two bodies of Eigen's GEMM. A timing tool and not a
  ctest, so nothing reads its answer; `MEQ_EIGEN_USE_BLAS` is directory-wide
  for this reason.

## Open, and for the user to decide

1. **Whether the default build moves to C++23.** It costs nothing measured;
   it is not needed for the recommended route.
2. **Whether to keep `MEQ_MARCH` / `MEQ_EIGEN_USE_BLAS` / `MEQ_MANTA_PC` at
   all**, given the recommendation does not use them.
3. The adapter itself, the load-time OpenMP check, and MKL static in
   `libmeq.so`: not built.
4. Not run: clang 19 on MFEM units; the plugin under a device; the actual
   `MaNTA` binary loading a plugin; `MKL_NUM_THREADS > 1` in the joint process.
