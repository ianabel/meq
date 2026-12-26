# MFEM: which build, the integration branch, upstream, and MFEM's API traps

**`CLAUDE.md`'s MFEM half** — the install MEQ links and its options, turning CUDA on, `meq-integration` and how to refresh it, the receive-only rule for `../../mfem-hdg-dev` and what is open there, the old-to-new HDG API mapping, and the traps in MFEM's API and build that have cost MEQ time.

**The standing rules are `CLAUDE.md`'s.** Measurement tables live in `MEASUREMENTS.md` under stable `M-nn` anchors, which are not renumbered. The file is written in the present tense: what is, what is open and what the rule is, with no history. What was decided against is `CLAUDE_DECLINED.md`.
## Which MFEM, and why not master

**MEQ builds against two installs** — MFEM **4.10.1** on branch
**`meq-integration`**, CMake-built from sources in `../../mfem/mfem-src`:
**`../../mfem/install-nocuda`** (built in `../../mfem/build-nocuda-2d12`;
double, host only; `builds/double`) and **`../../mfem/install-single`** (built
in `../../mfem/build-single-2d12`; single, CUDA; `builds/single`), both from the
detached worktree `../../mfem/mfem-src-2d12` at `2d1226cfd2`. Each install was
built under a fresh prefix and moved into its name, with `config.mk` and
`config/_config.hpp` rewritten to it, since `cmake --install` never removes a
stale header; the installs they replaced are `install-nocuda-14230` and
`install-single-14230`, kept until the next refresh. There is no CUDA
double install. The options actually set, read out of each
`share/mfem/config.mk` — re-read it rather than remember it:

| | |
|---|---|
| `MFEM_USE_SUNDIALS` | KINSol, so `KINSolver(KIN_LINESEARCH)` is reachable. **`../../sundials/cuda-single-install` on the CUDA install**, `../../sundials/install` on `install-nocuda` — see the CUDA row |
| `MFEM_USE_GSLIB` | `FindPointsGSLIB`; gslib v1.0.9 built alongside at `../../mfem/gslib`. On `install-nocuda` only: MEQ's warm start is its own `meq::PointLocator`, so gslib is optional |
| `MFEM_USE_SUITESPARSE` | UMFPACK, the direct solver MEQ's own solver runs on. **`../../suitesparse/install`, not Debian's** — v7.12.2, the same version Debian ships, built against oneAPI MKL. Debian's carried a `NEEDED` on `libblas.so.3` -> `libmkl_rt.so`; see `CLAUDE_HDGGS.md`, *PARDISO and the MKL link line* |
| `MFEM_USE_MKL_PARDISO` | `PardisoSolver`, oneAPI MKL 2026.1, **on the threaded `mkl_gnu_thread` layer**. Resolving it to Debian's `mkl_sequential` instead is a bigger deal than it sounds — see *Rebuilding MFEM* below |
| `MFEM_USE_EXCEPTIONS` | `MFEM_ERROR_THROW` by default, which is what makes the driver's exit code 2 reachable |
| `MFEM_USE_OPENMP` + `MFEM_THREAD_SAFE` | **both, and both load bearing.** `MixedSystemHybridization::SetAssemblyMode( Threaded )` needs both and **aborts** rather than falling back without them. MEQ reaches it through `setAssemblyMode()` |
| `MFEM_USE_LAPACK`, `MFEM_USE_ZLIB`, `MFEM_USE_MEMALLOC` | and `MFEM_USE_DOUBLE` on `install-nocuda`, `MFEM_USE_SINGLE` on `install-single` |
| `MFEM_USE_MPI = NO` | MEQ is serial throughout; `../../mfem-hdg-dev-par` exists for parallel work |
| **`MFEM_USE_CUDA = YES`** on `install-single`, `CUDA_ARCH = sm_75` | CUDA 13.3. **`sm_75` because the card is compute capability 7.5**; MFEM's cache defaults to `sm_60`, which is wrong here and nothing warns you |
| **`MFEM_USE_CUDSS = YES`** on `install-single` | cuDSS 0.8.0 from Debian (`/usr/include/cudss.h`), found with `-DCUDSS_DIR=/usr`. `mfem::CuDSSSolver` agrees with UMFPACK to 3.5e-14; its **timings on this machine are not reproducible**; under a Device it is the driver's default trace solver (`CLAUDE_DEVICE.md`). See `CLAUDE_HDGGS.md`, *Threading, measured* |
| `RAJA`, `OCCA`, `CEED`, `SIMD`, `AMGX` all `NO` | |
| **`CMAKE_POSITION_INDEPENDENT_CODE = ON`** | **Load bearing for the Python module**, and not in `config.mk`, so only the build's `CMakeCache.txt` shows it. `libmfem.a` is linked into `_meq`, a shared object, and the compiler's default `-fPIE` reaches libstdc++'s data PC-relatively, which a shared object cannot: the link fails with *relocation R_X86_64_PC32 against symbol ... can not be used when making a shared object*. A refresh that reconfigures from scratch must pass it again. **And for the tests**: `meq_core_tests`, the shared library every test links, carries `libmfem.a` whole, and with it gslib's `../../mfem/gslib/build/lib/libgs.a`, which must then be position independent too (`make MPI=0 CFLAGS="-O2 -fPIC"`); against an archive that is not, configure names it and falls back to a copy of MFEM per test executable (`CLAUDE_TRAPS.md`, *Linking*). `meq_core`'s objects are position independent by `CMakeLists.txt` itself. Both installs are built with it, so both builds' tests share one `meq_core_tests`; `builds/single` is still configured `-DMEQ_PYTHON=OFF`: single precision is the solver's test, not the module's |

**Turning CUDA on is not one flag, and most of what it takes is silent.**

* **SUNDIALS must itself be a CUDA build.** `linalg/sundials.hpp` hard-errors
  with `MFEM_USE_CUDA=TRUE requires SUNDIALS to be built with CUDA support`,
  testing `SUNDIALS_NVECTOR_CUDA`. MEQ cannot drop SUNDIALS — `KINSolver` backs
  `AndersonPicard` and `PicardThenNewton` — so the answer is a second SUNDIALS.
  `../../sundials/cuda-single-install` is 7.8.0 configured `-DENABLE_CUDA=ON
  -DCMAKE_CUDA_ARCHITECTURES=75`, in single precision, and is not the CPU
  install's version (7.9.0).
* **`MFEM_ENABLE_TESTING` is ON.** A serial CUDA build generates because the
  device test loops in `examples/CMakeLists.txt` and
  `examples/sundials/CMakeLists.txt` guard the parallel branch with
  `elseif (MFEM_USE_MPI)`; without that guard they register a test against
  `sundials_ex9p` in a build that never creates it. ctest registers **131
  tests**. `MFEM_ENABLE_TESTING` does not appear in the installed `config.mk`,
  so it changes nothing MEQ's finder reads. Treat a "filed as" claim in these
  notes as needing a check, not as evidence.
* **Stale derived cache variables survive a `-DSUNDIALS_DIR=` change.**
  `SUNDIALS_INCLUDE_DIR` and friends are separate cache entries, so repointing
  the directory leaves the old include path on `TPL_INCLUDE_DIRS` *in front of
  or behind* the new one, and which wins is an ordering accident. Delete every
  `SUNDIALS_*` entry but `SUNDIALS_DIR` and reconfigure.
* **AND THE SAME CACHE SURVIVES A NEW SUNDIALS *COMPONENT*, WHICH IS WORSE
  BECAUSE THE SYMPTOM NAMES NOTHING.** `sundials-ida-integration` adds
  `mfem::IDASolver` and `IDAS` to `SUNDIALS_COMPONENTS` in MFEM's
  `CMakeLists.txt`. Without merge 10 (`cmake-find-package-component-cache`),
  a cached `SUNDIALS_LIBRARIES` STRING short-circuits `find_package(SUNDIALS)`
  on the old list and `-lsundials_idas` never reaches the link line, while
  `libmfem.a` carries `sundials.cpp.o` referencing `IDASVtolerances`,
  `IDAPrintAllStats` and eight more. **Every MEQ test binary then fails to
  link**, with an error naming IDA and nothing naming a cache. Same cure:
  delete every `SUNDIALS_*` entry but `SUNDIALS_DIR`, reconfigure, reinstall.

**MEQ's `FindMFEM.cmake` parses `-isystem` out of `MFEM_CXXFLAGS` as well as
reading `MFEM_TPLFLAGS`, and every serial build hides why.** MFEM puts the
CUDA toolkit headers on the line as `-isystem <dir>` inside `MFEM_CXXFLAGS`,
while `general/backends.hpp` includes `<cuda_runtime.h>` unconditionally once
`MFEM_USE_CUDA` is defined; a finder reading only `TPLFLAGS` fails at the first
`#include <mfem.hpp>` on a missing CUDA header — a confusing place to meet a
build-configuration problem.

**WHAT CUDA BUYS IS THREE THINGS AND `fem/mixed_system/`'s MISSING PARTIAL ASSEMBLY IS
NOT ONE OF THEM.** Partial assembly is still absent and still irrelevant — its
economic case is sum factorisation and MEQ is triangles. What the flag enables
is `BatchedLinAlg`'s `gpu_blas` backend and `CuDSSSolver`; **MFEM's batched
element and face kernels**, which are reached through `AssemblyMode`,
`LocalFactorMode` and `TraceAssemblyMode` and **are** the device route; and
**MEQ's own device translation units** — the ten `*Device.cpp` files in
`src/meq` (`CLAUDE.md`, *Layout*), which CMake hands to `nvcc` at the
architecture it reads out of `config.mk`, and which hold every `mfem::forall`
launch in `src/meq`. Without CUDA those compile to host stubs and the build is host-only and
correct, which is what CI builds. → **[M-223](MEASUREMENTS.md#m-223)**.

**AND IT IS NOT FREE — IT COSTS 7% OF THE WALL CLOCK ON THE CPU PATH, MEASURED
AGAINST AN OTHERWISE IDENTICAL INSTALL.** Measured between a CUDA double
install and `../../mfem/install-nocuda`, which differ in `MFEM_USE_CUDA` and the
`MFEM_USE_CUDSS` that must follow it and in nothing else; the two produce
**byte-identical output** on the machine case, so this is cost and not answers. **"Nothing else" includes the cached
`MKL_PARDISO_*` results**: configured fresh, the nocuda build resolves PARDISO to
`lib/intel64/libmkl_sequential.so` beside BLAS's `mkl_gnu_thread`, `meq` then
binds the sequential layer and the Python module's static MKL the threaded one,
and `PythonDriverParity` reads two different `.nc` files. MEQ's configure
refuses such an MFEM; the repair is
in *Rebuilding MFEM* below.

The mechanism is visible and only partly the obvious one: `mfem::forall` on the
host path builds an `__nv_hdl_wrapper_t`, nvcc's host-lambda wrapper, whose
`manager::do_call` shows in `perf` at 1.9–2.9% — and interposing `operator new`
at its call site counts **226.7 million allocations in a 30-second run**, of
which **55.4 million (24%) go away with CUDA off**. The other 171 million are
MFEM's ordinary per-element temporaries and are not CUDA's doing. So the flag
charges rent on the CPU path, and a CPU-only production build has a measured
reason to be a separate install.

**`../../mfem-hdg-dev` is the development tree and not what MEQ links.** A
tree somebody is working in moves — switched to a branch without
`fem/mixed_system/extension_hdg.{hpp,cpp}`, it fails MEQ's `naming` check on a tree MEQ
has not touched — and a library MEQ depends on must not move under it. Point `MFEM_DIR` at
the dev tree deliberately when testing a fix; otherwise leave it alone.

## `meq-integration`: the branch MEQ builds from, and why it is local only

**The branch is local; a flattened snapshot of it is public.** Users build
against [`ianabel/mfem-meq-integration`](https://github.com/ianabel/mfem-meq-integration),
branch `main`: the whole tree as one commit, with no MFEM history, its
`PROVENANCE.md` naming the `meq-integration` commit and the merged branches.
It is at `3baf38a`, `meq-integration` `c5b6412d6a` (the installs' `2d1226cfd2`
less the `Darcy*` alias header), and CI pins it in
`tools/ci/dependencies.env`. Re-publishing it after a refresh is
`tools/device-timing/mirror.sh`, and `INSTALL.md`
points users at it. The local branch itself is still never pushed.

MEQ needs work from **twenty branches**, all fetched from `hdgdev`. Several
are fixes branched off MFEM master rather than the HDG line, and two are merged
under their local names rather than as `hdgdev/<name>`. See the warning under the
containment loop for why no check built from this table can find a branch
missing from it:

| branch | what MEQ needs from it | |
|---|---|---|
| `gf-hdg-subdomains-dev` | `fem/mixed_system/extension_hdg.*` — stage 5's curved `Γ`, and `TransferredDatumCoefficient`. **AND IT IS THE TARGET FOR ANYTHING MEQ SENDS BACK ABOUT THE EXTENSION MACHINERY**, free boundary's transmission quadrature included: it carries `TransferPath`, `ElementExtension`, `PathTraceCoefficient` and `ExtensionRegionQuadrature`, and carries **no NPC at all**, so a patch against it does not depend on the ordering | merge base |
| `direct-solver-symbolic-reuse` | `UMFPackSolver` and `PardisoSolver` keeping their symbolic factorisation across Newton steps | merge 1 |
| `gf-hdg-linearise-first` | **`MixedSystemNPCOperator` / `MixedSystemNPCSolver`** — the NPC method, MEQ's only ordering — plus `SetAssemblyMode`, `SetGradientMode`, `SetLocalFactorMode`; see `CLAUDE_HDGGS.md`, *The NPC port* | merge 2 |
| `gf-hdg-dev` | ***"The postprocessing closes on the element average, always"*** — the reconstruction fix, without which `ψ*` is a different function wherever `∂F/∂ψ` vanishes | **merge 3, again** |
| **`pardiso-multi-rhs`** | **`PardisoSolver::ArrayMult`** — the multi-RHS trace solve. MEQ's bordered step depends on it for **1.34×**, → **[M-98](MEASUREMENTS.md#m-98)**, and **losing it does not break the build**: `Operator::ArrayMult`'s base loops `Mult()`, so a recipe that drops this branch compiles, answers identically and is silently slower | merge 4 |
| **`pardiso-device-host-sync`** | ***"PardisoSolver: synchronise the vectors, not just the matrix"*** — the other half of M-79's device chain, on the default trace solver | merge 5 |
| **`sundials-ida-integration`** | `mfem::IDASolver`, and the `IDAS` component whose stale cache fails every MEQ test binary's link — see the CUDA section's fourth bullet | merge 6 |
| **`gf-hdg-p-adaptivity`** | upstream's own §2 work; MEQ calls nothing from it, and it is in this table because it is in the merge, which is the point of the table | merge 7 |
| **`memory-manager-registration-refcount`** | **Off MFEM master, not the HDG line**, though `hdgdev` carries it, which is why a recipe built from the HDG list cannot see it. `internal::Memory` gains the reference count `internal::Alias` always had, so registering one address twice does not let the first holder's `Delete` evict the second's entry. Four routines register lazily and reach it: `MakeAlias` on an unregistered base, the device-class arms of `Read`/`Write`/`ReadWrite`, and `SetDeviceMemoryType`. Without it `Reconstruct()` aborts under `Device("debug")` | merge 9 |
| **`cmake-find-package-component-cache`** | the fix for a stale cached `SUNDIALS_LIBRARIES` keeping a new component such as `-lsundials_idas` off the link line — see the CUDA section's fourth bullet. Its absence is a link failure rather than a silent one | merge 10 |
| **`cudss-solver-configuration`** | `CuDSSSolver`'s setters, including the one that refuses `CUDSS_MTYPE_SYMMETRIC` by name rather than returning an exactly zero solution every phase reports as success. MEQ does not call cuDSS from a config file and still wants this: `TraceSolverScaling` constructs one | merge 11 |
| **`intrules-triangle-high-order`** | `c6693d5f09`, the simplex-rule ceiling. Triangle rules are tabulated to **order 25** and above that `GrundmannMollerSimplexRule()` returns partly NEGATIVE weights — correct in exact arithmetic, destructive in double, and returned with a one-time warning rather than refused. **MEQ is clear of it**: `SourceIntegrator::rule()` asks for `2k + OrderW + 4`, which is 12 at the suite's `k = 4`, and `PlasmaEdgeConvergence`'s triangle rules are `2k + 14` over `k <= 3`, so 20. `setSourceQuadratureOrder()`'s doxygen states the bound | merge 12 |
| **`gf-interp-hdg-dev`** | **CCSZ INTERPOLATORY HDG** — `fem/mixed_system/reaction_hdg.{hpp,cpp}` with `HDGInterpolatoryReactionIntegrator`, `NodalReactionFunction` and a quadrature control, plus `HDGPostprocessBlocks` in `postprocess_hdg.*` and `MixedSystemHybridization::Bg_data`. **15,024 insertions across `fem/mixed_system/`**, verified in `libmfem.a` by `nm`. MEQ does not call any of it yet; `INTERPOLATORY-HDG-PLAN.md` is the plan | merge 8 |
| **`sundials-real-t`** | **`linalg/sundials.{hpp,cpp}` in `real_t` rather than `double`**, plus a `static_assert` that `real_t` and `sunrealtype` agree and a makefile that stops refusing SUNDIALS in a single-precision build. **MEQ needs it**: without it MFEM does not compile at all in the `MFEM_PRECISION = single` + `MFEM_USE_SUNDIALS` pairing, which is `install-single`, and KINSOL is what backs `AndersonPicard` and `PicardThenNewton`. It is a branch off `origin/master` rather than one of the HDG line, merged as `hdgdev/sundials-real-t` | merge 13 |
| **`pardiso-refinement-control`** | `PardisoSolver::SetMaxRefinementSteps()`, `GetNumRefinementSteps()` and `GetNumPerturbedPivots()` — `iparm[7]` settable, `iparm[6]` and `iparm[13]` readable ([M-300](MEASUREMENTS.md#m-300)) — and `SetIparm()`, `GetIparm()` and `SetReproducible()` (`1cb3b613dc`, MKL's conditional numerical reproducibility, `iparm[33]`): `setTraceRefinementCap()`, `setTraceSolverReproducible()` and `StepProfile`'s PARDISO counts call them, so **its absence is a compile error**. The same merge carries `MixedSystemHybridization::GetNPCReduceTime()`, `GetNPCRecoverTime()` and `GetNumElementColours()`, on `gf-hdg-linearise-first` and `gf-interp-hdg-dev` | merge 14 |
| **`transformback-single-tolerance`** | `d10e8c48e7`: `TransformBack()`'s default `tol_0` is `1e-6` in single, the value `meq::inverseTransformTolerance()` passes at MEQ's own sites, so the default and MEQ's call are the same arithmetic (`CLAUDE_DEVICE.md`, *What is not a tolerance*). MEQ passes its own tolerance, so its absence moves nothing MEQ calls. Merged as `transformback-single-tolerance`, not `hdgdev/…`, so the `hdgdev/`-anchored half of the pattern below cannot see it | merge 15 |
| **`densematrixsvd-ldvt`** | `cee6a378af`: `DenseMatrixSVD` with `jobvt = 'S'` hands LAPACK an `LDVT` equal to `Vt`'s height, rather than writing past its own buffer for a wide matrix. MEQ calls nothing from it, the inverse corner being Eigen's `JacobiSVD`. Merged under its local name, like merge 15 | merge 16 |
| **`batched-linalg-persistent-pointers`** | **Off MFEM master**, as merges 9 and 15 are. Three changes to `linalg/batched/`: the GPU BLAS and MAGMA `AddMult` take a correct `lda` on a rectangular block under `Op::T` rather than `op(A)`'s shape; `NativeBatchedLinAlg::LUSolve` solves against `x`'s data rather than a `x.Write()` that, on a device, is whatever device memory held; and the GPU BLAS LU keeps its pointer and info arrays between calls. **MEQ reaches it under a Device**: the batched local factorisation is `BatchedLinAlg::LUFactor()` (`GradShafranov.hpp`, `Config.hpp`'s `LocalFactorisation`). Its absence compiles and runs. The listing below finds it; the loop cannot | merge 17 |
| **`simplex-cut-rules`** | `SimplexCutIntegrationRules` in `fem/intrules_cut.{hpp,cpp}`: Fries & Omerović on triangles, the level set as element dofs, both volume rules and the surface rule from one `GetRules()`, the Bernstein certificate as `Classify()`, and `order`, `interface_order` and `max_depth` as constructor parameters. Five of CE-0's cases fail on it in double (`SimplexCutRule`, → **[M-427](MEASUREMENTS.md#m-427)**), so `meq::CutRule` stays (EDGE-NEWTON-PLAN.md §4.5) | merge 18 |
| **`inverse-transform-stuck-point`** | Merged under its local name (`2a50e91443`). `InverseElementTransformation` no longer sticks on an element's boundary for a point outside it: an Outside result's reference-space overshoot reads exactly 0, so `meq::PointLocator`'s snap must rank its candidates by the physical miss `|pt − T(ip)|`, not by overshoot (the mfem-replies branch; mfem-hdg-dev's `INVERSE-TRANSFORM-STUCK-ON-BOUNDARY` reply) | local |

**RUN THE CONTAINMENT LOOP AND BELIEVE IT OVER THIS TABLE**, which is a claim
about someone else's branches and goes stale without MEQ doing anything:
`gf-hdg-dev`, for one, moves between being an ancestor of the other branches
and being ahead of the merge. **Read a "not contained" as *the branch has
moved*, not as *the merge failed*** — it says a re-merge is available, not that
the build is wrong; check the symbol MEQ needs in the installed header, and
re-create rather than merge into the existing branch.

`gf-hdg-dev` is in the list because dropping it gives a silently degraded `ψ*`
on any element where the Jacobian's reaction term vanishes, an adaptive loop a
full order worse, and a suite that stays green until
`thePostProcessedPotentialIsCorrectWhereTheJacobianVanishes` runs.

`meq-integration` is their merge, and it exists **only** to be built against. It
is not a development branch and must not be pushed anywhere: it will be
re-created whenever any of them moves, so anything committed directly to it is
lost. Do the work on the branch it belongs to and re-merge.

**It lives in `../../mfem/mfem-src`, which is MEQ's own clone — never in
`../../mfem-hdg-dev`.** See the rule below.

**Expect the fetch to be a forced update.** Upstream rebases these branches, so
a merge *into* the existing `meq-integration` is not the operation you want;
re-create it. Tag the old one first, as the recipe's second line does, because a
bad re-merge is otherwise unrecoverable without redoing the conflict
resolution.

Refreshing it, from `../../mfem/mfem-src`:

```sh
git fetch hdgdev                                 # every branch below, not a subset
git tag -f meq-integration-before-$(date +%F) meq-integration
git checkout -B meq-integration hdgdev/gf-hdg-subdomains-dev
git merge hdgdev/direct-solver-symbolic-reuse     # 1; 3 conflicts, see below
git merge hdgdev/gf-hdg-linearise-first           # 2; 3 conflicts, see below
git merge hdgdev/gf-hdg-dev                       # 3; 1 conflict, see below
git merge hdgdev/pardiso-multi-rhs                # 4; M-98 depends on this
git merge hdgdev/pardiso-device-host-sync         # 5
git merge hdgdev/sundials-ida-integration         # 6
git merge hdgdev/gf-hdg-p-adaptivity              # 7
git merge hdgdev/gf-interp-hdg-dev                # 8; the interpolatory half
git merge hdgdev/memory-manager-registration-refcount   # 9; off master
git merge hdgdev/cmake-find-package-component-cache     # 10; else a link failure
git merge hdgdev/cudss-solver-configuration       # 11; TraceSolverScaling
git merge hdgdev/intrules-triangle-high-order     # 12
git merge hdgdev/sundials-real-t                  # 13; single precision needs it
git merge hdgdev/pardiso-refinement-control       # 14; MEQ's setTraceRefinementCap()
git merge hdgdev/transformback-single-tolerance   # 15
git merge hdgdev/densematrixsvd-ldvt              # 16
git merge hdgdev/batched-linalg-persistent-pointers   # 17; off master
git merge hdgdev/simplex-cut-rules                # 18; the cut rule
# ALWAYS finish with this, and believe it over the table above:
for b in gf-hdg-subdomains-dev direct-solver-symbolic-reuse \
         gf-hdg-linearise-first gf-hdg-dev pardiso-multi-rhs \
         pardiso-device-host-sync sundials-ida-integration \
         gf-hdg-p-adaptivity gf-interp-hdg-dev \
         memory-manager-registration-refcount \
         cmake-find-package-component-cache cudss-solver-configuration \
         intrules-triangle-high-order sundials-real-t \
         pardiso-refinement-control transformback-single-tolerance \
         densematrixsvd-ldvt batched-linalg-persistent-pointers \
         simplex-cut-rules; do
  git merge-base --is-ancestor hdgdev/$b HEAD && echo "$b contained" \
                                              || echo "$b NOT CONTAINED"
done
```

**Run that last loop.** It is nineteen cheap commands and it is the only thing that
catches a branch having moved out from under the recipe. The twentieth,
`inverse-transform-stuck-point`, was merged under its local name and has no
`hdgdev/` ref to test: check its merge, `2a50e91443`, is an ancestor of `HEAD`.

**AND IT CANNOT CATCH A BRANCH THE RECIPE NEVER NAMED, WHICH IS THE WORSE
FAILURE.** The loop asks *is each branch I listed contained*, so it is only ever
as complete as the list, and re-creating `meq-integration` from a recipe short
of a branch deletes that branch, mostly **without a compile error**:
`Operator::ArrayMult` has a working base implementation, so losing
`pardiso-multi-rhs` loses M-98's 1.34× silently, and MEQ calls nothing in
`reaction_hdg.hpp` yet, so `gf-interp-hdg-dev`'s 15,024 lines go silently too.
The build stays green, the answers do not move, and the solver gets slower.

**Ask the tree the other question instead.** It needs no list, which is the
whole point. It finds `memory-manager-registration-refcount`, and `transformback-single-tolerance` and `densematrixsvd-ldvt` (merges 15 and
16), which are merged under their local names and which an `hdgdev/`-anchored
pattern misses. It also shows one merge of `origin/master` itself
(`463593cbb3`, master at `45799ebea8`), which is the trunk and no branch of the
table, and **the recipe needs no step for it**: it brought two files MEQ never
builds, `.github/workflows/builds-and-tests.yml` and
`miniapps/nurbs/makefile`, and that master commit is an ancestor of merges 11,
13, 14, 15 and 16, so re-creating the branch from the recipe contains it.
`git merge-base --is-ancestor 45799ebea8 meq-integration` is the check if the
recipe changes. Match every form, over the merges this branch made rather
than MFEM's whole history:

```sh
git -C ../../mfem/mfem-src log --first-parent --merges --format=%s \
    hdgdev/gf-hdg-subdomains-dev..meq-integration \
  | grep -oE "hdgdev/[a-z0-9-]+|branch '[a-z0-9/-]+'|^Merge [a-z0-9-]+( into|:)" \
  | sed -E "s/^branch '(.*)'$/\1/; s/^Merge ([a-z0-9-]+)( into|:)$/\1/; s|^hdgdev/||" \
  | sort -u
```

**The pattern is as much a list as the loop is**: an `hdgdev/`-anchored grep encodes the assumption that every
merge comes from that remote, and the first branch that does not is invisible to
it. Widen the pattern or read the merge subjects unfiltered.

**BUT THE LOOP CHECKS THE BRANCH, NOT THE INSTALL.** Every command in it runs
in `../../mfem/mfem-src` and says nothing whatever about
`../../mfem/install-nocuda` and `install-single`, which are what MEQ actually
links: it reads *all contained* over an install
that is hundreds of lines of `fem/mixed_system/` fixes behind the branch, and every
measurement taken on that install is taken against the older library.

**A REFRESH IS A CLEAN REBUILD OF BOTH TREES, AND THE REASON IS THE CLASS
LAYOUT.** Anything that moves a member behind `#ifndef MFEM_THREAD_SAFE` — which
MEQ's build defines, and MEQ constructs such objects itself — changes an object's
size without changing a signature, so an incremental link is an ODR violation
with no diagnostic. **MEQ must be fully rebuilt too**, `cmake --build ../builds/double -j6
--clean-first` and the same for every other tree under `../builds`. An
absolute timing table wants re-taking afterwards —
[M-138](MEASUREMENTS.md#m-138)'s budget is absolute; a ratio between two MEQ
binaries on one library survives.

**BOTH INSTALLS ARE CURRENT** at `meq-integration` `2d1226cfd2`, `install-nocuda` built against SUNDIALS 7.9.0 (`../../sundials/install`) and `install-single` against SUNDIALS 7.8.0 (`../../sundials/cuda-single-install`), each configured from the previous install's whole cache so that `config.mk`'s options and `MFEM_EXT_LIBS` match it token for token. **MFEM's HDG classes are `MixedSystem*`**, under `fem/mixed_system/`: `MixedSystemForm`, `MixedSystemHybridization`, `MixedSystemNPCOperator`, `MixedSystemNPCSolver` and the rest. The installs at `2d1226cfd2` carry `fem/mixed_system/darcy_compat.hpp`, `Darcy*` aliases that `meq-integration` drops at `c5b6412d6a`; **MEQ needs none of them**: it compiles in both precisions with `-DMFEM_MIXED_SYSTEM_DARCY_COMPAT` predefined, the alias header's include guard, so that an old name is a compile error. MEQ's own names (`darcyFlux`, `darcyRhs`, `SolverDarcy*`) stay. In both installs' headers:
`SimplexCutIntegrationRules`, `ReconstructElements()`,
`BuildReconstructionOperator()`, `HDGFaceColours()`,
`MixedSystemHybridization::SetCompensatedResidual()`, `SetCompensatedAssembly()`,
`CanCompensateAssembly()` and `CanCompensateElementLoop()`, and
`MixedSystemForm::Reconstruct()`'s device flux-law overload,
`MixedSystemForm::ReconstructTangent()` and `MixedSystemTangentDirection`, and
`NPCGradient()`'s overload taking `tau` and `dtau` with the per-element
`tau` gradient, and `PardisoSolver::SetIparm()`, `GetIparm()` and
`SetReproducible()`. **The containment loop reads all twenty branches
contained at that commit**, against the `hdgdev` refs as last fetched. The
install's `MFEM_GIT_STRING` names `heads/meq-integration-0-g2d1226cfd2…`; a
`backup/*` branch at the same commit can win `git describe` instead, so the
hash is the check. **MEQ's configure reads three compensated-arithmetic
probes out of `fem/mixed_system/mixed_system_hybridization.hpp`**
(`SetCompensatedResidual`, `CanCompensateElementLoop`,
`SetCompensatedAssembly`) and warns if that header is not there, since a
missing header otherwise reads as three OFFs and refused keys; all three read
ON against both installs.

**THE INSTALL'S `MFEM_GIT_STRING` IS THE CONFIGURE'S, NOT THE BUILD'S.** MFEM's
CMake runs `git describe` at configure time, so `cmake --build --clean-first`
on an existing tree rebuilds the new source under the OLD commit's string.
Reconfigure (`cmake -S ../../mfem/mfem-src -B ../../mfem/build-nocuda`) before
the clean build, and check an install by the headers it carries, not the
string alone.

**THE UPSTREAM SESSION MERGES INTO `meq-integration` ITSELF**, in
`../../mfem/mfem-src`, so the source tree can move during an MFEM build and
leave an install compiled from two states. Record `git rev-parse HEAD` before
the build and compare it after; if it moved, rebuild.

What MEQ reaches in them,
beyond the branch table:

* **The batched routes under a Device.** A batched `Reconstruct()` (both
  halves, the enriched trace written by each face's highest-numbered element,
  the serial replay kept as the exact mode); a batched `ConstructC()`, which
  MEQ takes by `SetDefaultAssemblyMode(Batched)` around
  `EnableHybridization()` because C is built inside it; the batched assembly's
  predicates answered once per mesh. MEQ asks `CanBatchConstraintAssembly()`,
  `CanBatchReconstructTotalFlux()` and `MixedSystemForm::CanBatchReconstruction()`
  and prints the answers under `--profile`
  ([M-321](MEASUREMENTS.md#m-321)).
* **Setup's threaded loops**: `MarkLevelSetSubdomain()` and `VertexConePath`
  thread on a caller's `phi_thread_safe`, effective only with no Device
  configured, and `AssembleFluxMassBdrMatricesBatched()`'s face loop threads
  on `SetIntegratorsThreadSafe()`, which reaches MEQ's level set and its
  gradient from several threads — so **a level set must stay reentrant**. The
  local blocks are zeroed and kept on the card, `Finalize()`'s backup copied
  there, and the extension's crossing search is Brent's. Not asked of upstream:
  278 MB of blocks are downloaded for host readers.
* **`ComputeH()` leaving the batched factors on the device**
  ([M-320](MEASUREMENTS.md#m-320)).
* **Weights and `R` in kernels** ([M-322](MEASUREMENTS.md#m-322)):
  `HDGStabilizationRule` describes MEQ's two stabilisations, `R` is read from a
  `GridFunctionCoefficient` of `meq::CoordinateField`, `HDGElementGeometry`
  serves the batched routes without giving the mesh nodes, and
  `HDGFaceWeightsOnDevice()` and `HDGElementMassOnDevice()` say yes on `ff3`
  and the mirror.
* **`GPUBlasBatchedLinAlg`'s persistent pointer arrays**,
  `HDGElementPointsAndWeights()` under `EnsureElementQuadratureTables()`, and
  the extension's bisection to round-off with `SetLevelSetGradient()`
  ([M-324](MEASUREMENTS.md#m-324)).
* **`MixedSystemHybridization::AddNextGradientCorrection( int el, DenseMatrix const
  &dD )`**, with `ClearNextGradientCorrections()` and
  `NumNextGradientCorrections()`: `dD` is added to element `el`'s
  potential-potential block after assembly and before the local factorisation,
  by the next `NPCGradient()` only, on the element loop and the batched route,
  on host and device. It aborts under `LocalOpType::FluxNL`, on a non-NPC
  `GetGradient()` with corrections queued, and on a size mismatch. MEQ's border
  fold (`GradShafranovSolver::setBorderFolding()`,
  [M-303](MEASUREMENTS.md#m-303)) is queued there, so it folds under a Device
  too; `PlasmaConnectivityFoldOn_debug` and `_cuda` are the ctests.
* **`MixedSystemNPCSolver::ArrayMult()` stages through views of the caller's
  columns**, about 7 ms a call, timed by `MixedSystemNPCSolver::GetStagingTime()`,
  which `--profile` prints beside the reduce and recover timers
  ([M-301](MEASUREMENTS.md#m-301), [M-304](MEASUREMENTS.md#m-304)). The two
  halves scale about alike, so if the leg matters, measure both before
  choosing one; for the reduce, what remains to try is fewer colours and fewer
  barriers.
* **`SetIntegratorsThreadSafe()`'s promise is about every integrator installed
  on the hybridization**, as its doxygen says, not about whichever loops happen
  to be threaded today. `mfem::NormalTraceJumpIntegrator` (on the trunk) and
  `mfem::HDGExtensionIntegrator` (`extension_hdg.hpp`) keep their scratch behind
  `#ifndef MFEM_THREAD_SAFE`. *A claim about somebody else's code is only as
  fresh as the last time it was checked.*
* **A `SundialsNVector` view under CUDA returns the memory-manager
  registration it takes.** Without it every KINSOL callback leaves one count
  behind, a freed vector's entry outlives its buffer, and a later, larger
  allocation at the same address inherits the smaller device buffer:
  `NewtonConvergencePaths_cuda`'s illegal address in double and "invalid
  alias" in single.

The DIII-D machine reads `psi_ax = 3.759850e-01` and a constraint of
`-6.466e-12` under `--device cuda`, and `DeviceParity` passes in both builds;
the suite's reds are `CLAUDE.md`'s, *Commands*. Every binary takes MKL through
the RUNPATH `mkl/latest/lib`, and an MKL version moves single's knife edges
([M-302](MEASUREMENTS.md#m-302), [M-303](MEASUREMENTS.md#m-303));
`LD_LIBRARY_PATH=/opt/intel/oneapi/mkl/2026.1/lib` overrides it, which is how
an MKL is ruled in or out. **So an MKL upgrade is a library refresh too.** The
single install is a **second** tree with the same obligation and its own
reason to move first: `sundials-real-t` is in the merge because MFEM does not
compile **at all** in the `MFEM_PRECISION = single` + `MFEM_USE_SUNDIALS`
pairing without it.

**A REFRESH CAN TAKE A CASE RED WITHOUT MOVING THE ANSWER IT MEASURES**
→ **[M-189](MEASUREMENTS.md#m-189)**. `ExtensionBoundaryQuadrature`'s
`fd_step` default is `ExtensionFDStep()`, `cbrt( eps )`, which is **6.06e-06
in double**. MEQ's four production sweeps pass their own step;
`FreeBoundaryCoupling`'s `theTransmissionRowIsTheBoundaryIntegralItClaims`
contracts a row against a reference the TEST builds, and reads 1.4e-16 only
when both halves take the same step — 1.27e-06 with a row at `1e-6` against a
reference at the default.

**THE LESSON IS ABOUT THE TEST AND NOT ABOUT THE LIBRARY.** A central
difference's error is a deterministic function of its step, so it is common to
two sweeps that share one and **cancels exactly** — the only way such a case
reads orders below what a difference at `1e-6` can resolve. **Where a caller
computes one quantity two ways and compares them, both sides must be given the
same step**, and `meq::extensionFdStep()` is `inline` in `GradShafranov.hpp`
so they share one expression rather than two constants kept in step by hand —
the `meq::limiterPolygonMaximum()` precedent, M-165.

**Check the install too, and it is one command:**

```sh
for i in install-nocuda install-single; do
  diff -q <( git -C ../../mfem/mfem-src show meq-integration:fem/mixed_system/mixed_system_hybridization.hpp ) \
       ../../mfem/$i/include/mfem/fem/mixed_system/mixed_system_hybridization.hpp \
    && echo "$i is current"
done
```

**AND THAT CHECK IS BLIND TO A `.cpp`-ONLY FIX, WHICH IS MOST OF THEM.** It
diffs an installed HEADER, and only headers are installed — so a library that
is a `.cpp` fix behind leaves every installed header byte-identical and reports
*current*.

**Ask the TIMESTAMPS instead, which cannot miss a translation unit:**

```sh
for i in install-nocuda install-single; do
  [ "$( date -r ../../mfem/$i/lib/libmfem.a +%s )" -ge \
    "$( git -C ../../mfem/mfem-src log -1 --format=%ct meq-integration )" ] \
    && echo "$i is newer than the branch tip" || echo "$i IS STALE"
done
```

The header diff still earns its place — it catches a *layout* change, which is
the case that silently produces an ODR violation rather than a missing fix — so
run both. They fail in different directions.

A branch that another agent re-creates is a branch that moves without MEQ doing
anything, so this belongs beside the containment loop rather than in a rebuild
checklist nobody reads.

**The second merge conflicts in three files**, and which three is a property of
the branches, not a rule — read the conflict list each time:

| file | resolution |
|---|---|
| `doc/HDG-ROADMAP.md` | **Not a disjoint pair.** Four regions, two of them large *divergent rewrites of the same prose*, so keeping both sides duplicates whole sections and produces a worse file than either. Take `--ours`, the subdomains side: it is the merge base, it is the newer of the two, and each dev branch keeps its own copy of that roadmap anyway. MEQ neither builds nor reads it |
| `miniapps/hdg/makefile` | a union: `extension` from one side, `navierstokes` from the other. Merge the `SEQ_MINIAPPS` and `PAR_MINIAPPS` lines into one, keep the `ifeq (MFEM_USE_SUNDIALS,NO)` filter, and keep both test targets |
| `tests/unit/CMakeLists.txt` | a union of a sorted source list — `test_mixed_system_extension.cpp` from subdomains, `test_mixed_system_npc.cpp` from linearise-first. **`test_mixed_system_system.cpp` appears INSIDE one hunk and again in the common region below it**, so a mechanical keep-both duplicates it and CMake then compiles it twice. Take the union and assert no entry repeats |

Only the makefile and the CMakeLists affect a build. **The `HDG-ROADMAP.md`
marker count is not scriptable**; count them each time, for the `CHANGELOG`
reason below.

**AND THE SAME UNION TRAP APPEARS AGAIN IN MERGE 3.** `gf-hdg-dev` conflicts in
`tests/unit/CMakeLists.txt` alone and by then the merged file already carries
the union, so `--ours` is right there — but verify it rather than assuming, by
checking every darcy entry from all four parents is present exactly once.

**The first merge conflicts and the resolution is always the same.** The
symbolic-reuse branch is based on a much later upstream (767 commits past where
the subdomains branch left), so `CHANGELOG`, `doc/CodeDocumentation.dox` and
`fem/nonlininteg.cpp` collide where both sides appended. In every case the two
sides are **disjoint** — `nonlininteg.cpp` gets `SumNLFIntegrator` and
`SumBlockNLFIntegrator` from one side and the Navier–Stokes PA kernels
`ConvectiveVectorConvectionNLFIntegrator` and
`SkewSymmetricVectorConvectionNLFIntegrator` from the other — so **keep both
sides** of all three. Check the function names are still disjoint before assuming
that; it is true today and is a property of the branches rather than a rule.

**And "keep both sides" is not quite enough for `nonlininteg.cpp`.** Git leaves
the file's trailing

```
}

}
```

as *common* content after the `>>>>>>>` marker — one brace closing
`SumBlockNLFIntegrator::~SumBlockNLFIntegrator`, one closing `namespace mfem`.
That is correct for whichever single side you keep, and one brace short when you
keep both: the first side's destructor is then left open and the second side's
functions sit at namespace depth 2. **Add the destructor's closing brace at the
seam.** It fails to compile rather than failing silently, but the error appears
forty lines later on the *other* side's first function, which is a misleading
place to start looking. `git show <branch>:fem/nonlininteg.cpp | tail` on both
parents shows what the ending should be, and counting braces across the three
versions finds it in seconds — both parents balance and a bad merge does not.

*A trap when resolving `CHANGELOG` programmatically*: it contains long `======`
heading underlines, so a script that strips lines *beginning* with `=======`
destroys the file. Match the conflict marker exactly, alone on its line.

Then rebuild:

```sh
cd /home/ian/projects/mfem
for t in nocuda single; do
  cmake -S mfem-src -B build-$t && cmake --build build-$t -j4 --clean-first \
    && cmake --install build-$t
done
```

## `../../mfem-hdg-dev` is receive-only

**Write MFEM development *requests* into `../../mfem-hdg-dev/doc/` and nothing
else.** No branches, no commits, no checkouts, no builds. Another agent works in
that tree and it is theirs; MEQ consumes it through `git fetch` from
`../../mfem/mfem-src` and in no other way.

Fetching from the dev tree is reading; everything else is not.

**WHAT IS OPEN WITH UPSTREAM, AND NOTHING ELSE ABOUT IT.**

| | |
|---|---|
| **A state-dependent HDG stabilization on the batched non-linear face routes** | **Built upstream, both installs carry it; MEQ takes the residual and gradient seam.** `ReactionFollowingStabilization` says `EvaluatedByCaller()`, and `meq::DeviceNPCOperator` hands `NPCResidual()`/`NPCGradient()` its `FaceTau` (DEVICE-PLAN.md §8, → **[M-540](MEASUREMENTS.md#m-540)**). The live face constraint keeps the fitted-boundary `HDGDiffusionIntegrator` on a form with no `M_p` (lf `f8bfef50cd`, in both installs: `RotatingMirror`'s following-`τ` merits read 3.42e-05, 4.75e-08, 1.98e-13). OPEN on MEQ's side: `NPCFaceStabilizationColumn()` for the border columns and `FreezeFaceStabilization()` for the reconstruction, so the driver still refuses `TauFollowsReaction` under a Device. Open upstream: with the face term live, `ComputeH()` downloads E, G and H **once per gradient**, so "no host downloads per Newton step" is not met |
| **The reconstruction's tangent under a state-dependent stabilization** | **Built upstream at `964b9394c4`, both installs carry it; MEQ takes the per-element route.** `MixedSystemForm::ReconstructTangent()`: per direction `dut = T(τ₀)[δx] + T_τ[x₀] δτ`, `A(τ₀) δy = b − A_τ(δτ) y₀`, `y₀` each element's own local solution. Per-element, `δτ` is a host `HDGStabilization` per direction swapped into every `HDGDiffusionIntegrator` of the constraint (MEQ's `ReactionTangent`, reading the state and the direction itself); batched, `δτ = (∂s/∂u) δu + (∂s/∂û) δû + extra( pt, dir )` on the device from the seam's callable. `reconstructFields()` takes the per-element route (→ **[M-575](MEASUREMENTS.md#m-575)**); the batched one waits on DEVICE-PLAN.md §8. **Open upstream, deferred by the user:** the frozen flux law's tangent (the request's section 5), refused loudly, so MEQ refuses every flux-law anisotropy in `reconstructFields()` |
| **The reconstruction on an element list, and as an element-local operator** | **Built upstream at `577555da02`, both installs carry it; OPEN on MEQ's side.** `MixedSystemForm::ReconstructElements()`, and `BuildReconstructionOperator()` giving `MixedSystemReconstructionOperator`: per element `( ψ*, q* ) = R_e x + c_e`, with device `Mult()` and `MultTranspose()`. `R_e` is the frozen-coefficient linearisation, exact where the flux law does not depend on the potential, and an element's reconstruction reads its neighbours. MEQ's use is the continuous axis's derivative, taken up in EDGE-NEWTON-PLAN.md CE-4 |
| **The simplex cut rule and the caller's element-local term** | **Built upstream, both installs carry them; OPEN on MEQ's side.** `SimplexCutIntegrationRules` (branch `simplex-cut-rules`, merge 18) fails five of CE-0's cases in double and two in single — an island beside a cut lost, an arc of more than a semicircle over its chord accepted, no a-posteriori resolution check — so `meq::CutRule` stays; `SimplexCutRule` is the adoption gate (EDGE-NEWTON-PLAN.md §4.5, → **[M-427](MEASUREMENTS.md#m-427)**); the `NPCResidual()`/`NPCGradient()` overloads taking an element list with its rows and blocks (`71e8d9f0b5`) are CE-6's device route. The batched device form of the rule (the request's item 6) is not asked for yet |
| **`EnableHybridization()` on the host, threaded** | **Built upstream at `2d1226cfd2` (`ConstructC()`'s interior face loop and `Init()`'s loops), both installs carry it; MEQ takes it under its Threaded default (→ **[M-633](MEASUREMENTS.md#m-633)**).** The same bits at every thread count. OPEN upstream: the leg reaches 3.9 cores by its median at OMP 8, not eight; about 0.012 s of it still behaves serially (the face-to-dof table, the offset prefix loops, the free-dof prolongation, the boundary faces, the allocation, by upstream's list; not yet profiled). The request is `../mfem-hdg-dev/doc/ENABLEHYBRIDIZATION-THREADING-REQUEST-FROM-MEQ.md` |
| **The anisotropy's flux law on the device** (`HDG-FLUX-LAW-DEVICE-FROM-MEQ.md`) | **Built upstream, all three items, by `c9b561fdc1`; `install-nocuda` carries them; OPEN on MEQ's side.** `HDGElementMassOnDevice()` reading a `QuadratureFunctionCoefficient` at the integrator's rule; `CanBatchFluxLaw()`, `NPCFluxLawResidual()` and `NPCFluxLawGradient()` with a device law over `HDGFluxPoint`; `Reconstruct()`/`ReconstructFluxAndPot()` with a frozen device law, batched route only. The file stays open upstream for MEQ's port; `DEVICE-PLAN.md` §10 has what each takes and refuses |
| **The condensation cache beside a live potential face constraint** | **Drafted and held in MEQ's tree, not sent: at 3–9 % of setup + solve it is not worth upstream's work. The user delivers it if `ComputeH`'s share grows**: `HDG-PARTIAL-CONDENSATION-CACHE-FROM-MEQ.md`. It asks for the cache's state-independent half (A⁻¹(∓Bᵀ), A⁻¹Cᵀ, and their products before E and G) to be kept while `c_nlfi_p` is set, with E and G applied every gradient. That is bit-identical by construction. Until it lands, every following-`τ` run prints `condensation cache NO` (→ **[M-631](MEASUREMENTS.md#m-631)**). The test of landed is a predicate in the installs that says which cache was taken |

**THE BATCHED LOCAL RESIDUAL THAT TAKES A CALLER'S INTEGRAND IS BUILT ON BOTH
SIDES** → **[M-223](MEASUREMENTS.md#m-223)**. `machine-f-diiid` under
`--device cuda` with `AssemblyMode = "batched"` reports `batched nonlinear
residual yes, gradient yes, device integrand yes, face assembly yes`, so **all
eight `CanBatch*` predicates** read yes on MEQ's production bordered
configuration, the whole NPC traversal included. Under `AssemblyMode =
"serial"` the same run prints `face assembly NO`, which is the KEY and not the
predicate. *A predicate printed under a mode nobody asked for answers about the
mode.*

**THE SHAPE OF THE SEAM IS THE TRANSFERABLE PART.** `CanBatchLinearResidual()`
refuses MEQ on two clauses — `m_nlfi_p` not being linear, and
`lop_type == LocalOpType::PotNL` — and **both refusals are correct**, so MEQ's
route is a *sibling* rather than a loosening: a batched residual for the `PotNL`
case in which the element-local nonlinearity is supplied by the caller. It is a
**header template over a callable**, instantiated in MEQ's own device
translation unit, so that upstream owns the element loop and the block layout
while MEQ owns only the integrand and neither header names the other's types —
the same seam `meq::PointLocator` uses one level down. MEQ's side is
`meq::SourceView` and its two POD companions, the `MFEM_HOST_DEVICE`
evaluators, the element-local `sourceResidualAtPoint()` /
`sourceGradientAtPoint()` pair, and four constraints that are not decoration —
`radius` unpre-divided because `F/R` is `μ₀ j_φ` and MEQ's meshes reach `R = 0`
exactly, the `psi_c` shift, the per-ELEMENT connectivity flag, and the view
being a **per-call** argument because `psi_ax`, `psi_bnd` and the current scale
move between residual evaluations inside one Newton step.

**`NPCReduce()` AND `NPCRecover()` ARE THREADED UPSTREAM**, bit for bit
→ **[M-135](MEASUREMENTS.md#m-135)**: on the DIII-D machine the leg reads
**1.315 s at 1.00 cores against 0.503 s at 3.32 cores, 2.61×**, with every
other leg flat within 2% and the **whole run 1.25×**, `psi_ax` `3.759851e-01` in
all twelve runs. **It is a 5% loss at one thread**, which a speedup table hides:
1.375 → 1.446 s on the leg and 6.983 → 7.121 s on the run at
`OMP = MKL = 1`, the OpenMP region and the colouring being paid for and
unusable.

**`EnableHybridization()` THREADS ON THE HOST ONLY UNDER A THREADED OR
BATCHED *DEFAULT* MODE** → **[M-633](MEASUREMENTS.md#m-633)**. The constraint
block C and `Init()`'s sizes, marks and zero-fills are built inside the call,
before the object exists, under the process-wide
`MixedSystemHybridization::GetDefaultAssemblyMode()`, which is Serial unless
set. So `buildForms()` sets the default to the solver's own mode, Threaded or
Batched, for that one call and puts the old one back. On the k = 2 skew
mirror the leg reads 0.025 s at 3.9 cores by its median at OMP 8 against
0.072 s at 1.00, flat at one thread, the `.nc` the same bits at OMP 1, 2 and
8 and on either install. Not near eight: about 0.012 s still behaves
serially, which the request leaves open upstream (`TODO`, *THREADING
DEFECTS OWED*).

**A SHARE IS A PROPERTY OF A PROBLEM, NOT OF A LOOP.** A bordered Newton applies
`J⁻¹` to `N + 4` columns, so the traversal is `O( elements × columns )` where
the integrator loops are `O( elements )`: two legs that are under 6% of a step
on fixed-boundary, single-right-hand-side cases are **30.6% of a threaded
step** here → **[M-126](MEASUREMENTS.md#m-126)**. And a leg factor does not
transfer between problems — 2.61× here against 4.35× on upstream's fixture —
while the run-level prediction off M-126's **share** (1.24×) lands. *A leg
speedup quoted from somebody else's problem does not transfer; a share measured
on yours does.*

**MEQ'S OWN HALF OF THE THREADING**, whose rules are `CLAUDE_HDGGS.md`'s *MEQ's
own threaded loops* — the sparse border rows, the five plasma element loops and
the critical-point sweep — is worth **`1.16×` on the whole DIII-D run at eight
threads**, against the `1.14×` predicted, and `1.03×` at one thread where only
the sparsity item has anything to give.

**THE BUDGET TO SIZE AGAINST** → **[M-138](MEASUREMENTS.md#m-138)**,
**[M-172](MEASUREMENTS.md#m-172)**. About **59% of a MEQ run threads**, and
`MixedSystemForm::Reconstruct()` is threaded upstream, worth `1.177×` on the whole
run, so the largest single-threaded item MEQ pays for is `re-assembly` at about
6%, which MEQ owns: the line search's right-hand side, linear in the exterior
coefficients, which a trial forms in place (`CLAUDE_FB.md`, FB-5,
→ **[M-317](MEASUREMENTS.md#m-317)**). **Size anything on this path against
M-172, then M-138, and not against M-126.**

Nothing else MEQ has sent is open. **A CLOSED REPORT NEEDS NO ENTRY HERE**:
what it changed is in the code with a test on it, or it is a measurement under an
`M-nn` anchor, and either way these notes are the wrong place to re-tell it. Three
operational facts are worth the space and the rest is not:

* **UPSTREAM DOES NOT TRACK INTER-PROJECT CORRESPONDENCE UNDER `doc/` AT ALL, SO
  AN ABSENT DOCUMENT MEANS NOTHING.** `46ac3d3bc7` deletes every `*-FROM-MEQ.md`
  in one commit, on the principle that working notes exchanged with a consumer
  are not the library's documentation and that what they establish belongs in
  doxygen on the thing it is about. **That is a policy and not a verdict** —
  reading an empty `doc/` as "every request closed" is the obvious inference and
  is wrong. What a request established survives in upstream's own plan documents
  and in the doxygen; the correspondence does not.
* **SO THE ONLY TEST OF "LANDED" IS THE CODE MEQ BUILDS AGAINST.** Look for the
  symbol in `../../mfem/install-nocuda/include` and `install-single/include`, not for the document.
* **Which documents exist is a question for `git`, not for `ls`** — a listing
  reports whatever branch that tree is checked out on, which is not MEQ's to
  control. **And a request MEQ
  writes will never appear in `git` at all**: that tree's `.gitignore` carries
  `doc/*-FROM-*.md`, so a report lands as an untracked working-tree file by
  design and is read there. `git status` not showing it is the policy working,
  not the write having failed — check with `ls`, which is the one question `ls`
  answers better.

**And do not file findings against unfinished work.** A branch that exists is not
a branch that is done. Measure it if it is useful to know, keep the numbers in
MEQ, and wait to be told it is ready before writing anything into that tree about
how it behaves. And read somebody else's function by extracting its body —
`awk '/ComputeHDGFaceEnergy/,/^}/'` — never by a fixed line range, which can
stop short of the line that matters: a line range is an instrument and the
function is the answer.

Rebuilding the install, after fetching whatever is wanted into `../../mfem/mfem-src`:

```sh
cd /home/ian/projects/mfem
for t in nocuda single; do
  cmake -S mfem-src -B build-$t && cmake --build build-$t -j4 --clean-first \
    && cmake --install build-$t
done
find install-{nocuda,single}/include -name '*.hpp' -exec touch {} +
```

The finder reads `share/mfem/config.mk` from an install and `config/config.mk`
from an in-source make build, so either layout works and neither needs a flag.

`mfem/master` will not do. MEQ needs `MixedSystemForm` and the HDG integrators in
`fem/mixed_system/`, and for stage 5 it needs the transfer-path machinery in
`fem/mixed_system/extension_hdg.{hpp,cpp}` — which is an implementation of exactly the
curved-boundary technique the GS papers use.

## The old HDG API, and how it maps onto `MixedSystemForm`

**The old MFEM's HDG API is gone, and that is why this is a port and not a
recompile.** `HDGBilinearForm`, `HDGDomainIntegratorGS`, `HDGFaceIntegratorGS`,
`AssembleSC` and `Reconstruct` have no counterparts; the replacement is
`MixedSystemForm` with `EnableHybridization`. The mapping, term for term:

| Weak term | Old | New |
|---|---|---|
| `(R q_h, v)` | `HDGDomainIntegratorGS` | flux mass: `VectorMassIntegrator` with an `R` coefficient |
| `(ψ_h, ∇̄·v)`, `(q_h, ∇̄w)` | `HDGDomainIntegratorGS` | flux divergence: `VectorDivergenceIntegrator` |
| `⟨ψ̂_h, v·n⟩` | `HDGFaceIntegratorGS` | the transpose of `NormalTraceJumpIntegrator` — **not** the face integrators on `B`, see below |
| `⟨τ(ψ_h − ψ̂_h), w⟩` | `HDGFaceIntegratorGS` | potential mass: `HDGDiffusionIntegrator` |
| `⟨q̂_h·n, μ⟩ = 0` | `AssembleSC` | `EnableHybridization(trace_space, new NormalTraceJumpIntegrator(), ess_list)` |
| condense / reconstruct | `AssembleSC` + `Reconstruct` | `FormLinearSystem` / `RecoverFEMSolution` |
| `φ_h` on `Γ_h` (stage 5) | — | `HDGExtensionIntegrator` on the **flux mass form**, `C = R`, sign `+1` |

`miniapps/hdg/convdiff.cpp` in that tree is the worked example to copy from;
lines 445–469 build exactly the three spaces above.

**A trap in that table, measured.** The `⟨ψ̂_h, v·n⟩` coupling does **not** come
from `TransposeIntegrator(DGNormalTraceIntegrator)` added to `B` on interior and
boundary faces, which is the natural reading. Under hybridization
`MixedSystemForm::Assemble()` builds `B` through `ComputeElementMatrix()`, which sums
**domain integrators only**, so those face integrators are never assembled —
changing the boundary one's coefficient from `−2` to `−0.7`, and deleting the
interior one outright, does not move a single digit of the answer. The coupling
comes from the transpose of `NormalTraceJumpIntegrator`, supplied to
`EnableHybridization`.

The boundary-face integrator on `B` still has to be there, but as a **marker**:
`EnableHybridization()` reads `B`'s boundary-face markers to decide where to
register the flux constraint. Remove it and the Dirichlet faces get no
constraint at all — the error goes flat at 1.5e-1. So it is load-bearing for a
reason unrelated to the integral it appears to compute, which is exactly the kind
of thing to leave a note about.

**And `MixedSystemForm::GetOffsets()` returns three entries, not four** — it never
learns about the trace space. The miniapps get the 4-entry version from
`MixedSystemOperator::ConstructOffsets()` (`miniapps/hdg/mixed_system_op.hpp`), which is not in `libmfem.a`, so
`GradShafranovSolver` builds its own.

## `MFEM_ASSERT` and `NDEBUG`

**A DEBUG BUILD OF MEQ REVIVES NO `MFEM_ASSERT`.** Routing `-O0` through
`CMAKE_BUILD_TYPE` does **not** drop `NDEBUG` in a way that changes which
`MFEM_ASSERT`s are live. Audited:

* `MFEM_ASSERT` is gated on **`MFEM_DEBUG`**, never on `NDEBUG`
  (`general/error.hpp`), and nothing anywhere in the installed tree derives one
  from the other.
* The installed MFEM has **`MFEM_DEBUG = NO`**, so **every `MFEM_ASSERT` is
  already dead in every MEQ build**, release or debug.
* MEQ's own sources contain **no `assert()` and no `<cassert>`**, so `-DNDEBUG`
  disables nothing of MEQ's either. It is inert here.

So `cmake -DCMAKE_BUILD_TYPE=Debug` on MEQ buys the debugger and nothing else.
Recovering those assertions needs a *second MFEM install* configured
`MFEM_DEBUG=YES` — a different and much larger undertaking, and none exists.

## Rebuilding MFEM: headers, mtimes and cached link lines

**And `make clean` after editing any MFEM header.** MFEM's
makefiles have no `.d` files and no header dependency tracking; skipping it
produces heap corruption in unrelated functions and "unimplemented" aborts for
methods just added. MEQ's own CMake build tracks headers properly;
this applies only to the MFEM tree.

**AND `cmake --install` PRESERVES THE SOURCE FILE'S MTIME, SO A REFRESHED MFEM
INSTALL LEAVES MEQ SILENTLY UP TO DATE ACROSS A CLASS-LAYOUT CHANGE.** The
installed header carries the mtime of the file in `../../mfem/mfem-src`, which is
when that tree was last checked out — routinely OLDER than MEQ's existing
objects. After an ordinary reinstall **every installed header can read older
than MEQ's objects**, so `cmake --build` of MEQ reports nothing to do across a
class-layout change. That links MEQ objects built
against the old layout to a `libmfem.a` built against the new one — an ODR
violation with no error anywhere, which is the failure MEQ's own header tracking
is supposed to make impossible. **Touch the installed headers after every
install** — `find ../../mfem/install-{nocuda,single}/include -name '*.hpp' -exec touch {} +` — and
check the dry run reports work (`make -n` in MEQ's build tree). This is why "MEQ must then be fully rebuilt too" appears wherever
the install is refreshed; the mechanism is the mtime, not the flags.

**AND A FRESH CONFIGURE RE-SEARCHES FOR WHAT A LONG-LIVED BUILD DIRECTORY WAS
GIVEN BY HAND, WHICH IS HOW A BASELINE STOPS BEING AN ARM.** Configuring a
second MFEM build from the `MFEM_USE_*` flags and TPL directories alone — the
list a reader would write down — resolves **PARDISO to Debian's
`libmkl_sequential`** and **BLAS/LAPACK to Debian's MKL with `libiomp5`**, where
the reference build has oneAPI and `libgomp` throughout. The first fails to
link, which is the good case; the second links two OpenMP runtimes into one
process and runs. `BLAS_LIBRARIES`, `LAPACK_LIBRARIES`, `MKL_PARDISO_LIBRARIES`
and `MKL_PARDISO_INCLUDE_DIRS` are cached **results**, not inputs, and the same
is true one level up: **MEQ's own build directory caches the link line it read
out of `config.mk`**, so repairing the library and rebuilding MEQ in place leaves
the old MKL on MEQ's `link.txt`. Copy the resolved values out of the reference
cache, wipe rather than repoint, and **diff `MFEM_EXT_LIBS` token by token
before believing any comparison between two installs**.
→ **[M-172](MEASUREMENTS.md#m-172)**.

**THE PARDISO HALF FIRES WITH oneAPI ALONE, TOO.** `MKL_PARDISO_MKL_SEQUENTIAL_LIBRARY`
is a misnomer the reference build overrides by hand to `libmkl_gnu_thread.so`;
left to MFEM's search it finds oneAPI's own `lib/intel64/libmkl_sequential.so`,
and the line then carries both layers. Nothing fails: `meq` binds the sequential
layer, which the loader meets first, the Python module links its static MKL
group and binds the threaded one, and the two write different answers.
MEQ's configure refuses a line with
two layers. The repair, on the MFEM build directory, then reinstall and
configure MEQ's tree afresh:

```sh
L=/opt/intel/oneapi/mkl/latest/lib
cmake -S mfem-src -B build-nocuda -DMKL_LIBRARY_DIR=$L \
  -DMKL_PARDISO_LIBRARIES="$L/libmkl_core.so;$L/libmkl_intel_lp64.so;$L/libmkl_gnu_thread.so" \
  -DMKL_PARDISO_LIBRARY=$L/libmkl_core.so -DMKL_PARDISO_MKL_LP64_LIBRARY=$L/libmkl_intel_lp64.so \
  -DMKL_PARDISO_MKL_SEQUENTIAL_LIBRARY=$L/libmkl_gnu_thread.so
cmake --build build-nocuda -j4 --target install
```

## Traps in MFEM's API

**`ElementTransformation::TransformBack()` CLAMPS AN OUTSIDE POINT ONTO THE
ELEMENT.** Its default solver is `NewtonElementProject`, so a point outside the
element comes back as a reference point *on* its boundary. Any test that reads
"how far outside" off the reference coordinates then reads zero, and accepts a
point outside the mesh. Use an `mfem::InverseElementTransformation` with
`SetSolverType( Newton )` wherever the reference coordinates are examined rather
than the verdict alone. Every site does: `locateFieldPoint`, the X-point's own
search, and `locatePotentialPoint` — which places the limiter contact, `ψ_bnd`'s
point and the prescribed axis, and whose test is `SolverContract`'s
outside-the-mesh refusals for `setAxisFluxPoint()`. **`meq::PointLocator` is
the one reader of the projected point, on purpose**: an Outside result writes
where the projected Newton stopped (on every exit, `Transform()`'s contract),
which is the neighbourhood its snap wants — and it ranks the snap's candidates
by the physical miss `|pt − T(ip)|` at that point, never by the reference
coordinates, which read exactly zero on every Outside element
(`PointLocatorTests`).

**A `BlockVector` size mismatch that no MEQ build catches early.**
`MixedSystemHybridization` expects a TWO-block vector (flux, potential), not three
with the trace: `GetOffsets()` stops at the potential. Pass views over
`darcy->GetOffsets()`, as the miniapps' `MixedSystemOperator::ImplicitSolve` does. The linear path
reaches nothing that checks the block count — those checks are `MFEM_ASSERT`,
dead in every MEQ build (*`MFEM_ASSERT` and `NDEBUG`*) — and the semi-linear
path stops only because `ReduceRHS` does `darcy_rhs = b_t`, whose
`BlockVector::operator=` calls `mfem_error("Number of Blocks don't match")`,
which is unconditional.

**A nonlinear potential mass and a linear one do not mix, and how it fails
depends on where the integrators sit.** With *face* integrators on the linear
form (they become `c_bfi_p`) MFEM aborts loudly: "Non-linear mass cannot work
with a linear constraint". With *domain* integrators it is silent —
`LocalNLOperator::AddMultDE` and `ConstructGrad` simply drop them. So leaving the
HDG stabilisation on `M_p` beside a nonlinear source aborts, which is the good
case; the silent one is the reason `buildForms()` documents both.

**A block integrator's `( potential, flux )` block is left out of two of its
readers** (`HDG-BLOCKED-LOCAL-SOLVE-FROM-MEQ.md`, open upstream).
`MixedSystemHybridization::MultInvBlocked()`, the element solve under
`MixedSystemNPCSolver::ArrayMult()`, takes the linear divergence where
`MultInv()` takes the Jacobian's, so a border solved through it makes the
bordered Newton linear; and `LocalNLOperator::AddGradBlock()` never asks for the
block, so the condensed operator's local Newton stalls. Both are silent. MEQ's
one such integrator is `meq::PressureIntegrator`: its borders go through
`BorderNPCSolver`, a column at a time, and `reducedOperator()` is refused
beside it.

**`MixedSystemHybridization` freezes the element-local Newton's initial guess at
`FormLinearSystem()` time, and `ComputeSolution()` will not take another**, so
seeding the vector you hand `RecoverFEMSolution()` is inert. On an ordinary
Newton path that costs iterations; on anything that **differentiates the
residual by differencing it** it costs correctness — measured, it moves
`max ψ_h` from 0.896 to 3.84 for a perturbation of 9e-6. `formSystem()` is the
fix. Full account under `CLAUDE_HDGGS.md`, *The trap that cost the most*.

**`MixedSystemForm::Reconstruct()` RETURNS A DIFFERENT FUNCTION WHERE `∂F/∂ψ` VANISHES
UNLESS THE FIX IS IN.** It fails silently and per element, so a profile with a
flat segment corrupts part of the domain and leaves the rest exact, and a
whole-domain check misses it. Full account and the transferable lesson under
`CLAUDE_HDGGS.md`, *Post-processing is back*; the part that matters here is that **the fix is on `gf-hdg-dev` and on no
other branch**, so a `meq-integration` rebuilt without it silently loses this.

**`mfem::Mesh::GetElementTransformation( int )` HANDS OUT SHARED SCRATCH, AND
THREADING IT IS A SILENT WRONG ANSWER.** MFEM's own comment: *"The returned
object is owned by the class and is shared, i.e., calling this function resets
pointers obtained from previous calls."* It is one `IsoparametricTransformation`
member of the `Mesh`. Two threads evaluating in different elements overwrite
each other's transformation — no crash, no error, a point transformed by the
wrong element. The reentrant route is the `( i, IsoparametricTransformation * )`
overload into a thread-local.

**FIND THE CALLERS OF THE SHARED OVERLOAD WITH `grep`, NOT BY EYE** — a count
by eye finds half of them. MEQ's sites in `src/meq/FluxSurfaces.cpp`
(`setBandExtension`'s face loop, `elementSize()`, `locate()`, **both** branches
of `extendField()`) and `src/meq/CriticalPoints.cpp` each take a function-local
`thread_local`, so a transformation held live across a call cannot be reset
underneath it.

**`Mesh::GetBdrFaceTransformations( int )` IS SHARED SCRATCH TOO.**
`Mesh::GetBdrFaceTransformations( int )` returns the mesh's own
`FaceElementTransformations`, with the same hazard. The caller-allocated variant
signals failure by `GetGeometryType() == Geometry::INVALID` where the pointer
version returns `nullptr`.

**A `SubMesh` KEEPS A POINTER TO ITS PARENT.**
`mfem::SubMesh::CreateFromDomain( background, ... )` stores `&background`, so a
function that builds the background as a **local** and returns the `SubMesh`
leaves it dangling — undefined behaviour that costs nothing for as long as
nothing asks a `SubMesh` where it came from. `mfem::VertexConePath` asks when
its cone is wanted: `C(x)` reads the **parent's** edges at each vertex of
`Γ_h`, so the constructor walks freed memory and dies in
`Mesh::GetVertexToVertexTable`, and **it presents as an MFEM regression while
being the caller's bug** — the backtrace names three MFEM frames and no MEQ
frame. MEQ's fixtures keep their backgrounds in a `static` pool that lives as
long as the process; `Estimator` holds its background as a member and
`src/meq/Run.cpp` takes it by reference. **Anything that returns a `SubMesh`
must return, or otherwise outlive, its parent**, whether or not anything
currently dereferences it.

**The cone is off by default (`use_cone_`), and MEQ passes it at none of its
construction sites; that is upstream's measured decision, half of it MEQ's**:
the cone restricts every vertex at every refinement, `π/2` becoming `π/8`, and
changes neither the tiling residual nor the flux rates, while it costs the far
face's quadrature. The cost is not a coverage failure but the SMOOTHNESS of
`ξ ↦ a( x( ξ ) )` along a face, and refining the RULE rather than the mesh is
what separates those two: the same cone-on sums fall to the instrument's own
floor at a 40th-order rule. *A caller who wants the cone must raise the face
rule with it.*

**A LIBRARY UPDATE CAN TURN A DORMANT CONTRACT INTO A CRASH IN MFEM'S OWN
CODE** — *the parent outlives the child*, *an integrator on a threaded loop is
reentrant* — so after a refresh, suspect a contract MEQ has never had to honour
before suspecting MFEM.

**A MESH ACQUIRES NODES WITHOUT BECOMING CURVED, SO AN AFFINE FAST PATH ASKS THE
GEOMETRY'S DEGREE, NOT `GetNodes() == nullptr`.** `meq::FieldTransfer`'s
constructor calls `Mesh::EnsureNodes()` (`WarmStart.cpp` says why it stays), and
a `GridSampler` keyed on the node pointer would take the Newton route on that
mesh for the life of the process — **159× at 129² and 83× at 513²**, with every
located node and every sampled value identical, so only a clock can see it.
`GridSampler`'s `affineGeometry()` takes an order-1 nodal field on a triangle as
the same affine map the vertices are, checked against the vertex array rather
than assumed equal to it, since MFEM lets a caller deform a mesh through its
nodes while leaving the vertices behind. Both `FieldTransfer`s in
`src/meq/Run.cpp` are built on the stored guess's mesh or on `previousMesh`, a
**copy**, so the mesh the driver samples is not the one given nodes — an
accident of how the adaptive loop is written, not a rule, and the degree check
is what makes it safe.

**AND `Mesh::GetGeometricFactors()` IS ONE OF THE THINGS THAT GIVES A MESH
NODES.** On a nodeless mesh it calls `EnsureNodes()`, so the first call
partway through a run changes the mesh under everything set up before it.
Every element and face quantity is bit-identical with and without the nodes;
`Mesh::FindPoints()` is not, by 1.8e-15, and the rotating mirror's
free-boundary solve turns that into 9.06e-10 of `psi_h` (`TODO`). **Take the
factors from a field instead**: `GeometricFactors( const GridFunction &, ...)`
reads any coordinate field and touches nothing, and `meq::CoordinateField`
is that field for MEQ (→ **[M-322](MEASUREMENTS.md#m-322)**). A breakpoint on
`Mesh::EnsureNodes` across a `--device cuda` run is the check; it should hit
only `FieldTransfer`, on the guess's mesh.

**A DECORATOR IS PASS-THROUGH ONLY FOR THE METHODS IT NAMES.** `mfem::Operator::ArrayMult()` has a base implementation that loops
`Mult()`, so it is never missing and never errors — it is merely slow. A
decorator that overrides `Mult()` and not `ArrayMult()` therefore un-blocks
whatever it wraps: `PardisoSolver`, `CuDSSSolver`, `MUMPSSolver`,
`SuperLUSolver` and `STRUMPACKSolver` all override `ArrayMult` to walk their
factors once for every column, and the base loop sends them `K` separate walks
instead, **with identical answers and identical call counts**. MEQ wraps its
trace solver in `TimedSolver` on every bordered path, which therefore overrides
`ArrayMult` as well. The rule generalises past
this one class: **when a library adds a batched entry point with a working
default, every decorator in the chain has to be revisited, and nothing will tell
you.** → **[M-98](MEASUREMENTS.md#m-98)**

**THE ONE THAT ACTUALLY BLOCKS THREADING IS `Mesh::FindPoints`, AND IT CANNOT BE
FIXED LOCALLY.** It loops over every element through that same shared
transformation *and* builds a vertex-to-element table on the way, so it is not
reentrant — an attempt to share one `ContourTracer` across threads aborts with
*"the axis is not in the mesh"*. Every entry point can reach it. No call is
**unconditional**: `traceFromAxis()` seeds the walk with
`CriticalPoint::element`, so `theTracerClosesAndTheElementWalkDoesNotFallBack`
makes none over its six surfaces and `SurfaceAverageConvergence` one over the
whole binary. What is left is the data-dependent
last resort inside `fitByAngle()` and `faceJump()`, so a shared tracer still
needs those unreachable or serialised.

**AND "THE TRACER REPORTS ZERO FALLBACKS" CANNOT SEE A SEED CALL.**
`Contour::fallbackLocations` never counts one — `sampleAt()` hands
`sampleField()` a local counter and discards it on both overloads — so a
per-surface full-mesh scan can sit under a test asserting that count is zero.
The numbers above are from a breakpoint on `mfem::Mesh::FindPoints`, which is
the only instrument that can see them.

**BUILD EVERY CACHED TABLE BEFORE THE PARALLEL REGION.**
`Mesh::ElementToElementTable()` builds and caches on first call, so building it
inside a parallel region is a data race on the cache. The same goes for
anything that mutates a shared object on first use: `setBandExtension()`
mutates the tracer and so can never run inside a region over a const one.

**`mfem::Mesh::FindPoints` is `O(elements × points)`** — a brute-force scan over
element centres. It caps sample-cloud sizes in any off-grid error measure.

**MEQ is an early user of a thinly-tested MFEM combination.** Fixed-boundary
Grad–Shafranov is a Dirichlet problem, so the trace carries an essential BC; and
Newton makes it nonlinear. That pairing —
`MixedSystemHybridization::SetEssentialBC` together with a nonlinear reduced operator —
depends on `EliminateTraceTrueDofsInRHS` handling the nonlinear case
(`fem/mixed_system/mixed_system_hybridization.cpp`, with the reasoning commented there); if it
returns early, the essential BC is silently ignored and the solver solves a
different problem. `../../mfem-hdg-dev/CLAUDE.md` records that **no regression
covers the combination**. A converged-but-wrong answer near the boundary is
looked for here first rather than in MEQ's assembly.
