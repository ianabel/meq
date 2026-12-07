# Installing MEQ

**MEQ needs a development build of MFEM, published as
[`ianabel/mfem-meq-integration`](https://github.com/ianabel/mfem-meq-integration) (branch `main`).** It is MFEM 4.10.1
with the HDG development branches MEQ builds against merged in, flattened to one
commit; its `PROVENANCE.md` names the branches and the integration commit it
was taken from. With it and your distribution's packages, MEQ builds from
public sources alone.

Everything else — toml11, Boost, Eigen, netCDF — is either vendored or a package
your distribution has.

## The short version

```sh
mkdir meq && cd meq                       # the project directory

# MFEM, the published integration build (see "Building MFEM" for the options)
git clone https://github.com/ianabel/mfem-meq-integration.git mfem/src
make -C mfem/src config PREFIX=$PWD/mfem/install \
     MFEM_USE_SUITESPARSE=YES SUITESPARSE_DIR=/path/to/suitesparse \
     MFEM_USE_LAPACK=YES MFEM_USE_EXCEPTIONS=YES MFEM_USE_OPENMP=YES MFEM_THREAD_SAFE=YES \
     CXXFLAGS="-O3 -ffp-contract=off"
make -C mfem/src -j4 && make -C mfem/src install
# (MFEM's own INSTALL documents SUITESPARSE_DIR and the other library paths;
#  MFEM_USE_MKL_PARDISO=YES may replace SuiteSparse. Add MFEM_USE_SUNDIALS for
#  the Picard globalisations, and -fPIC to CXXFLAGS for the Python module.
#  -ffp-contract=off is a build requirement: "Building MFEM" says why.)

# MEQ
git clone --recursive https://github.com/ianabel/meq.git source
cmake -S source -B builds/double -DMFEM_DIR=$PWD/mfem/install
cmake --build builds/double -j4
cmake --install builds/double             # -> install/double/bin/meq, meq-convert, meq-run
cd builds/double && ctest --output-on-failure
```

The checkout is `source/`, one of four directories in the project directory,
and nothing is built, tested or run inside it: `builds/<name>/` holds one CMake
build tree per configuration, `install/<name>/` what `cmake --install
builds/<name>` puts there, and `runs/` everything a run of `meq` or of `tools/`
writes. The last three are untracked and deletable. **CMake refuses a build
tree inside the source tree.** The default install prefix is
`install/<name>` for `builds/<name>`; the installed `meq-run` finds `meq` beside
itself and the mesh generator under `share/meq/tools/`, so the build tree can be
deleted once it is installed.

If you do not have the right MFEM, that still works — it just builds and tests
about half of MEQ. See [Without MFEM](#without-mfem).

> **Never run a bare `make -j` or `cmake --build -j` with no number.** Unbounded,
> the job count goes to the host's core count, which on a container or a WSL2
> virtual machine is not the same thing as the memory behind it. Use `-j4` for
> MEQ, and `-j4` for MFEM, whose translation units are large.

## Why a custom MFEM

MEQ is built on `MixedSystemForm` and the HDG integrators under `fem/mixed_system/`, and on
the curved-boundary machinery in `fem/mixed_system/extension_hdg.*`. **None of this is
in a released MFEM, and `mfem/master` will not work** — the older
`HDGBilinearForm` API that MEQ was originally written against has been removed,
and its replacement is the branch work below. **MEQ uses those branches'
`MixedSystem*` class names** (they were `Darcy*`, under `fem/darcy/`), so a
snapshot from before that rename, one with no `fem/mixed_system/`, does not
build MEQ; MEQ is built and tested against the snapshot's current commit,
`meq-integration` `c5b6412d6a`.

MEQ needs pieces from **twenty** branches. The four below are the core;
`CLAUDE_MFEM.md`'s branch table lists all twenty, in merge order, with what
each contributes and what breaks without it:

| branch | what MEQ needs from it |
|---|---|
| `gf-hdg-subdomains-dev` | `fem/mixed_system/extension_hdg.*` — the curved boundary by extension from polygonal subdomains, and `TransferredDatumCoefficient`. **The merge base.** |
| `direct-solver-symbolic-reuse` | `UMFPackSolver` and `PardisoSolver` keeping their symbolic factorisation across Newton steps |
| `gf-hdg-linearise-first` | `MixedSystemNPCOperator` / `MixedSystemNPCSolver` — the NPC method, which is MEQ's default nonlinear ordering — plus `SetAssemblyMode`, `SetGradientMode`, `SetLocalFactorMode` |
| `gf-hdg-dev` | The post-processing fix: *"the postprocessing closes on the element average, always"* |

**That last one is not optional and is the easiest to lose**, because it is
currently an *ancestor* of two of the others and so arrives without a merge of
its own. Without it, the post-processed potential `ψ*` is silently wrong on
every element where `∂F/∂ψ` vanishes — per element, so no global norm can see
it — which degrades the error estimator, the adaptive loop, and the potential
written to the `.vtu` and `.nc` outputs.
`thePostProcessedPotentialIsCorrectWhereTheJacobianVanishes` is the regression
that catches it; if that test is green, your MFEM has the fix.

### The integration branch

They are combined into a branch called `meq-integration`, which exists **only
to be built against**. It is not a development branch. The branch itself lives
in a local MFEM working tree and is never pushed: it is re-created whenever any
of its branches moves, so anything committed directly to it is lost. **What is
published is a flattened snapshot of it**, [`ianabel/mfem-meq-integration`](https://github.com/ianabel/mfem-meq-integration),
branch `main`: the whole tree as one commit, with no MFEM history, its
`PROVENANCE.md` naming the integration commit and the branches merged. That
repository is what a user clones; it is not a fork and not for upstream.

The recipe, the current merge topology and the conflict resolutions are in
**`CLAUDE_MFEM.md`**, under *`meq-integration`*. Read that before rebuilding.

Two checks from it are worth repeating here because they have both fired:

* **Verify the branches are actually contained** in your merge, rather than
  assuming — the topology belongs to the upstream tree and changes without MEQ
  doing anything.
* **Verify the *install*, not just the branch.** They are different questions,
  and a check that passed on the branch while the installed library was a day
  out of date has already cost this project a set of measurements:

  ```sh
  # from source/
  diff <( git -C ../../mfem/mfem-src show meq-integration:fem/mixed_system/mixed_system_hybridization.hpp ) \
       ../../mfem/install/include/mfem/fem/mixed_system/mixed_system_hybridization.hpp \
    && echo "install is current"
  ```

  That diff is blind to a fix in a `.cpp`, which is most of them, so check the
  library's timestamp against the branch tip too (`CLAUDE_MFEM.md` has both).

## Building MFEM

Out of tree, installed to a prefix MEQ can point at. MFEM is deliberately **not**
a submodule: its history is enormous, it needs its own configure-and-build, and
the development tree it comes from has its own active work that a submodule pin
would fight.

The options MEQ reads, and what each buys:

| option | required? | what MEQ does with it |
|---|---|---|
| `MFEM_PRECISION` | **a decision, not a tick box** | `double` or `single`, deciding `mfem::real_t` for the whole library. **MEQ has no key for it and cannot have one** — it is inherited through `MFEM_DIR`, so choosing a precision means choosing an MFEM. Both build and both pass the suite; see *Two installs, two questions* below. |
| `MFEM_USE_SUITESPARSE` | **this or PARDISO is required** | UMFPACK, one of the trace solvers. MEQ does not configure without UMFPACK or PARDISO: there is no iterative fallback, since GMRES on the trace system is unviable (`MEASUREMENTS.md` M-179), and cuDSS alone needs a device for every run. SuiteSparse ships no single-precision build, so a `single` install has none and runs PARDISO. |
| `MFEM_USE_EXCEPTIONS` | **yes, for the driver** | Makes an MFEM error a C++ exception rather than an abort. Without it a failed solve is a `SIGABRT` instead of exit code 2. |
| `MFEM_USE_SUNDIALS` | for globalisation | KINSOL, behind the Anderson–Picard and Picard-then-Newton paths. Must itself be built at the same precision — MFEM `static_assert`s it. |
| `MFEM_USE_GSLIB` | optional | `FindPointsGSLIB`. MEQ's warm start uses `meq::PointLocator`, its own, which reproduces gslib to every printed digit; gslib has no floating-point abstraction and cannot be built beside `MFEM_PRECISION = single`. |
| `MFEM_USE_LAPACK` | recommended | Also gates MFEM's cut-element quadrature |
| `MFEM_USE_MKL_PARDISO` | **this or SuiteSparse is required**; recommended | A trace solver, and MEQ's default wherever it is present |
| `MFEM_USE_CUDA`, `MFEM_USE_CUDSS` | for the device path | Three things, not one: the `cuDSS` trace solver; MFEM's batched element and face kernels, reached through `[solver] AssemblyMode`, `LocalFactorMode` and `TraceAssemblyMode`, which **are** the device route; and MEQ's own device translation units, which CMake hands to `nvcc` at the architecture it reads out of `config.mk`. Without CUDA those compile to host stubs and the build is host-only and correct. |
| `MFEM_USE_OPENMP` + `MFEM_THREAD_SAFE` | optional, **both or neither** | Threaded element assembly, which MEQ exposes as an opt-in. It *aborts* rather than falling back if only one is set. |
| `MFEM_USE_MPI` | **no** | MEQ is serial. Detected only so that a parallel MFEM fails intelligibly. |
| `-ffp-contract=off` in `CXXFLAGS` (`CMAKE_CXX_FLAGS` under CMake) | **required** | Not an MFEM option but a compiler flag, and a build requirement: MFEM must round every product, as MEQ's host C++ does (MEQ adds the flag to its own build). Some of MEQ's tests hold a MEQ route to MFEM's to the bit, and a compiler whose target has FMA — `-march=native`, or one that defaults to x86-64-v3, such as Ubuntu's amd64v3 `g++` — contracts `a*b + c` in MFEM differently from MEQ. See *Running the tests* for which tests. On a target without FMA the flag changes no bit. |

MEQ reads all of these out of MFEM's own `share/mfem/config.mk` rather than
probing, and prints what it found at configure time. It accepts either layout an
MFEM build leaves behind — an installed tree, or an in-source `make` build with
`config/config.mk`.

### Two installs, two questions

`MFEM_PRECISION` is settled when MFEM is configured, so a precision is chosen by
pointing at a different MFEM. From the project directory, with MFEM checked out
beside it:

```sh
cmake -S source -B builds/double -DMFEM_DIR=../mfem/install          # double
cmake -S source -B builds/single -DMFEM_DIR=../mfem/install-single   # single
```

Each installs to its own prefix, `install/double` and `install/single`.

**The double build is the reference and the single one is validated against
it.** MEQ's acceptance criteria are measured convergence rates, and a rate needs
a mesh sequence above the round-off floor: at `~1e-7` there is none left, so
`k+1` above `k = 1` is a double-build acceptance and no single build can carry
it. What a single build is checked against is **agreement with the double one at
the same stopping point**.

**A single install is not a double install minus a flag — it is minus six
things**, two of them structural: SuiteSparse and gslib have no
single-precision build. A red test in one build and not the other cannot say by
itself which difference it met.

**The device path does not depend on the precision.** It keys on whether an
`mfem::Device` is configured, never on `real_t`, so `--device cuda` behaves
identically in both — which is what makes a double device build the right one
on a part whose FP64 rate is about half its FP32 rate, and a single one the
answer on a part where it is a thirtieth.

`meq --version` and every output file's `meq_precision` attribute say which
build produced a given answer, which is the whole reason they carry it.

> **`make clean` after editing any MFEM header.** MFEM's makefiles have no
> header dependency tracking, and a stale object has produced heap corruption in
> unrelated functions and "unimplemented" aborts for methods that had just been
> added. MEQ's own CMake build tracks headers properly; this applies only to the
> MFEM tree.

## Building MEQ

`MFEM_DIR` is a cache variable, also reads the environment, and defaults to
`mfem/install` beside the project directory — `../../mfem/install` from
`source/` — so on a machine laid out that way the `-D` is unnecessary.

The rest of the dependencies:

| dependency | required? | notes |
|---|---|---|
| C++23 compiler (g++ 13 or later), CMake ≥ 3.20 | yes | Boost is found in `CONFIG` mode, because CMake 4 removed `FindBoost` |
| toml11 | yes | Vendored as `extern/toml11`. **A clone without `--recursive` fails at configure time**, and the error says so — `git submodule update --init --recursive` fixes it. |
| netcdf-cxx4 | optional | Found with `pkg-config`; Debian calls it `libnetcdf-c++4-dev`. Without it the gridded `.nc` output is dropped from the library and the driver cannot write it. |
| Boost | **yes** | **Boost.Math is header-only and is needed to build the LIBRARY**, not merely the tests: `src/meq/Zernike.cpp` gets its Jacobi polynomials from it, the Zernike radial polynomial being a Jacobi polynomial under a coordinate change. No link dependency is added. |
| Eigen | **yes** | **Header-only, and needed to build the LIBRARY.** `src/meq/SurfaceFit.cpp` takes its least-squares solve from Eigen's `JacobiSVD` — a column-pivoted QR followed by a one-sided Jacobi sweep — a hand-rolled one is not needed. Nothing is linked and no MEQ header mentions it, so a consumer of `meq_core` takes on nothing. Debian calls it `libeigen3-dev`. |
| Boost.Test | for the tests | `unit_test_framework`, the shared-library build |
| clang-tidy | optional | Gates the `naming` test only; skipped with a message if absent |

SuiteSparse, SUNDIALS, GSLIB, LAPACK, MKL and CUDA are all reached *through*
MFEM rather than found separately.

### Running the tests

```sh
cd builds/double && ctest --output-on-failure
```

**MFEM built without floating-point contraction is a build requirement**
(*Building MFEM*). `FaceQuadratureTableTests` holds MEQ's face quadrature
tables to MFEM's own to the bit, which needs MFEM to round every product as
MEQ's host C++ does; against an MFEM that contracts, it fails in the last bit.
An MFEM built for baseline x86-64 rounds every product already.

The tests run in their build tree and write nothing into `source/`; they read
the source tree's files through the path CMake compiles into them. Nothing needs
to be set in the environment: the test registration puts `MKL_NUM_THREADS=1` on
every test itself. Running a test binary **by hand** needs that same one
variable, and a working directory it may write into — the build tree's `tests/`
or a directory under `runs/`:

```sh
cd builds/double/tests && MKL_NUM_THREADS=1 ./SolovievConvergence
```

> **That variable is not cosmetic.** MEQ's inner loop factorises a great many
> *small* dense matrices, and on a threaded MKL each call pays for a thread fork
> and a barrier that dwarfs the arithmetic. Measured on the development machine
> the effect was dramatic and grew rapidly with polynomial degree. Where the
> threshold sits is a property of your BLAS, so measure it on yours; the safe
> setting is 1.

Expect the suite to be **red while a known defect stands** — MEQ's tests assert
the behaviour that is wanted and fail until it is there, never the reverse. A
failing test's message is the record of what is outstanding.

## Without MFEM

`find_package(MFEM)` is deliberately **not** `REQUIRED`. Without it, CMake builds
the MFEM-free half of the library — the configuration parser, the profiles, the
source terms, the boundary shapes — skips every file that includes `mfem.hpp`,
and skips every test that needs a solver, printing a status line for each thing
it left out.

```sh
cmake -S source -B builds/nomfem -DMFEM_DIR=/nonexistent
```

Continuous integration builds it this way, so that the half a user without MFEM
compiles is compiled as they compile it. CI also builds the whole of MEQ, in
double, against the published MFEM snapshot at the commit pinned in
`tools/ci/dependencies.env`, with MKL PARDISO and SuiteSparse
(`tools/ci/build-dependencies.sh` is the recipe, and a worked example of
building MFEM for MEQ from public sources). Every push and pull request runs the
fast tier, `ctest -LE long`; pushes to `main` and a nightly run take the full
suite. `tests/known-red.txt` lists the tests that are red because of a known
defect, which CI reports without blocking on, and `tests/ci-excluded.txt` the
few that read geq's regenerated answers, which a runner cannot have. Single
precision and the CUDA device arms are tested only by a local build.

## Where the MFEM build lives

**MEQ builds from public sources.** The MFEM it needs is published as
[`ianabel/mfem-meq-integration`](https://github.com/ianabel/mfem-meq-integration), branch `main`: `meq-integration`
flattened to one commit, with `PROVENANCE.md` naming the integration commit and
every branch merged into it. It is re-published when the integration branch
moves, so pull it again when MEQ's documentation or `PROVENANCE.md` says the
integration commit has changed.

Upstreaming the branches into MFEM itself remains the real fix, and is not
MEQ's to do.

---

The [documentation](https://meq.readthedocs.io) covers everything past the
build: `README.md` is the overview, and
[the install chapter](https://meq.readthedocs.io/en/latest/install.html) is the
same material as this file in a form that assumes you already have MFEM.
