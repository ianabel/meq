# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

Do not append session logs, temporary notes, or todo lists to this file

MEQ (the Maryland Equilibrium Solver) computes axisymmetric plasma equilibria by
solving the **Grad–Shafranov** equation with a hybridizable discontinuous
Galerkin (HDG) discretisation built on MFEM.

`refs/Refs.md` indexes the papers behind the numerics, with the doi to fetch each
from. The two marked ✔ there are not background reading — they *are* the method,
and `src/meq` is an implementation of them.

## This file is an index

It carries what a maintainer reads every session: the status, the commands, the
traps as a checklist, the testing stance, the layout. Everything else is in a
companion, **read when working on that subject and not before**:

| | |
|---|---|
| **`CLAUDE_HDGGS.md`** | the equation, the discretisation and its sign conventions (`MixedSystemForm` holds `−q`; the papers' `τ` carries the wrong sign), post-processing, the NPC port, Newton and the bordered Newton, the linear solves and threading, `MKL_NUM_THREADS`, the solver's own traps, and **the fixture ladder and how to assert a rate** |
| **`CLAUDE_FB.md`** | free boundary — the stage table FB-A to FB-T and XP-0 to XP-4, what each found — the inverse solve, the conductors out of the mesh (CS-0 to CS-C), and the `freegs4e` benchmark |
| **`CLAUDE_INVERSION.md`** | `ψ(R, z)` to `R(Ψ, l)` — critical points, the tracer, the averages, the disc basis, the `(Ψ, θ)` output, the `q(ψ)`-driven solve |
| **`CLAUDE_FLOW.md`** | toroidal flow, FL-0 to FL-8 — RoPP (136), the species closure, and Maschke & Perrin |
| **`CLAUDE_DRIVER.md`** | `meq` — `src/meq/Run.cpp`, the run, under `apps/meq.cpp`, its command line — and `meq-run`, the output files and the band between `Γ_h` and `Γ`, the element regions (ER-0 to ER-3), the adaptive loop and the reactive ladder through the driver, what the driver refuses, the two performance keys, the warm start, the configuration parser's traps |
| **`CLAUDE_DEVICE.md`** | running under an `mfem::Device` — every defect found, the instruments, residency, cuDSS, the threaded-assembly promise, the integrator inventory and the batched routes, and **single precision** |
| **`CLAUDE_MFEM.md`** | which MFEM MEQ links and how it is configured, `meq-integration` and how to refresh it, `../../mfem-hdg-dev` and what is open upstream, the old-to-new HDG API mapping, and MFEM's API traps |
| **`CLAUDE_TRAPS.md`** | the long form of the *Traps* checklist below — build, provenance, code hygiene, shell tooling, and reading a red test |
| **`CLAUDE_DECLINED.md`** | every route considered and not taken, one line each with its reason. **Read it before proposing a route**, since most obvious ones are in it |

**TWO RULES APPLY IN EVERY ONE OF THESE FILES.**

* **`MEASUREMENTS.md` holds the published tables** under stable anchors, and a
  `→ **[M-nn](MEASUREMENTS.md#m-nn)**` line stands wherever one is cited.
  **Do not renumber the anchors.** The argument a table supports stays in the
  companion; the digits live there. A table stays only while something current
  needs it — a test's bound or floor, a deliberate red, an open item in `TODO`
  or a plan, a figure quoted as the present state, a tool that computes against
  it — and a deleted table leaves a gap in the numbering. Reference tables —
  output formats, stages, MFEM options, the branch list, the fixture ladder —
  stay inline.
* **No history.** A file says what is, what is open and what the rule is, in
  the present tense: no "used to", no "an earlier version", no dated "now
  fixed", no superseded figure beside the current one, and no section that
  exists to say a plan was wrong. A declined route gets one line in
  `CLAUDE_DECLINED.md`; a falsified hypothesis is not recorded.

The split is by subject and not by size, so a claim touching two companions is
written in the one that owns the subject and cross-referenced from the other.
Plans live in `*-PLAN.md`; **`ROADMAP.md` is the priority order** and says which
items are MEQ's and which are requests on upstream. **`docs/` is the user-facing
account** (see *Layout* for the rule on what may go there).

**Never read `EDGE-NEWTON-PLAN.md` whole** (1,200 lines). Find the section,
stage row or anchor you need with `grep -n`, then read only those lines.

## Status

**The solver works.** MEQ solves the semi-linear Grad–Shafranov equation by
Newton at `k+1` in both `ψ` and `q`, against an exact Solov'ev equilibrium on the
linear path and HDG-GS-1's Example 5 on the non-linear one, with Newton
quadratic; `SolovievConvergence` and `NewtonConvergence` are the acceptance.
`src/meq/GradShafranov.{hpp,cpp}` is the solver — `MixedSystemForm` with
`EnableHybridization`, ordering `NonlinearOrdering::NPC`. **`ψ_ax` is an unknown
of the non-linear system**: `setSource( NormalisedSource &, double )` closes it
by a bordered Newton (`HighBetaConvergence`), and `meq::NormalisedMHDSource` is
the production source, reachable as `[source] Type = "mhd"`, `Normalised = true`.
`v0-legacy` has the pre-port tree.

**MEQ is a program.** `meq config.toml` parses, meshes, solves — adaptively if
asked — and writes the equilibrium to **one file by default, the `.nc`**, plus
an optional reduction of it; exit codes 0–4 are `docs/running.rst`'s. `meq-run config.toml` runs the
`[mesh.generate]` generator first and then execs `meq`; it is a script because
`meq` links MFEM and not gmsh, and it **does not parse the configuration** — it
asks `meq --mesh-command`, so there is one reader of the schema.

| | |
|---|---|
| `.nc` | **always.** `ψ*` and **B** on a uniform `(R, Z)` grid, with `inside` and `extrapolated` masks — **drop `extrapolated` nodes before an error norm or a diff** — and beside it the mesh as MFEM's own text and every coefficient of `ψ_h`, `q` and `ψ*`. The interchange format **and the restart** (`[initialguess] File = "<stem>.nc"`) |
| `.mesh`, `_psi.gf`, `_grad_psi.gf`, `_psistar.gf` | `--gf` / `[output] GridFunctions`. Exact, every coefficient. GLVis, and the `.gf` restart |
| `<stem>/<stem>.pvd` | `--vtk` / `[output] VTK`. VTK at the degree of the field it draws (`k+1`, since `ψ*` is that field), boundary bent onto `Γ`. ParaView |
| `_surfaces.nc` | flux surfaces and averages against `ρ = √Ψ_N`, only with `[output] FluxSurfaces`; beside a box support, a mirror's open field lines between the throats in the group `mirror` (PY-5) |

**`meq-convert <stem>.nc` makes the `--gf` and `--vtk` files from the `.nc`,
byte for byte what the run would have written** — `OutputConversion` asserts it
— except an adaptive run's per-cycle series and a split run's `_psi_total.gf`,
which only the run can make (→ **[M-297](MEASUREMENTS.md#m-297)**).

`CLAUDE_DRIVER.md` has all of it: the band and why `B` is continued with its
gradient, the curved and adaptive paths through the driver, the reactive ladder
(**never predictive** — nothing may be inferred from `F` about which solver to
run), the bordered retry rung that is MEQ's one branch control
(→ **[M-247](MEASUREMENTS.md#m-247)**), and the refusals.

**THE TWO PERFORMANCE KEYS ARE THE ONLY SOLVER KNOBS IN THE TOML, AND THE LINE
IS DRAWN ON PURPOSE.** `AssemblyMode` and `TraceSolver` cannot change the answer
where both converge. **`Globalisation` is not exposed and must not
be** (and there is no `NonlinearOrdering` to expose: NPC is the only
ordering): on an under-resolved mesh, which is exactly where an adaptive run
starts, MEQ's two NPC routes, plain and `PicardThenNewton`, reach discrete
solutions `max ψ_h` 1.0% apart (→ **[M-26](MEASUREMENTS.md#m-26)**; `CLAUDE_HDGGS.md`,
*Should `PicardThenNewton` simply be the default?*). No test prints the
comparison on the current Picard map (M-303). A key
that silently changes which equilibrium is reported is not a performance key.
**`[discretisation] CutRule` is a discretisation choice, not a solver knob**:
the exact cut rule at the plasma edge and the fixed rule are two
discretisations of one equilibrium, 6.4e-08 of `ψ_inner` apart on the
mirror at `k = 2`, PlasmaSize 0.1, where halving `PlasmaSize` moves it 1.1e-07
(→ **[M-491](MEASUREMENTS.md#m-491)**). True by default beside a box
support and beside a normalised source confined to the plasma, refused
where there is no edge to cut; under `--device` it is the cut rule's
device route for an mhd box (CE-6) and refused for a rotating one, whose
source has no device form (`CLAUDE_DRIVER.md`, *The two performance keys*).

**The device path reproduces the host.** Under `--device cuda` the production
cases match `--device cpu` to every printed digit, upstream's four
element-local groups and its `Reconstruct()` run batched on the device
(→ **[M-322](MEASUREMENTS.md#m-322)**), and **under a Device nothing should run
on one host core** — a host loop under a Device is a loop that should be a
kernel. The exceptions are host work on every arm. Meshing is one: the Device is configured after setup, and setup threads
its two hot loops, upstream's `MarkLevelSetSubdomain()` and `VertexConePath`, on
MEQ's promise that the level set is reentrant (→ **[M-321](MEASUREMENTS.md#m-321)**).
The warm start is the other: it threads under a Device where its loops cannot
reach MFEM's memory manager (`meq::setupLoopMayThread()`). **Bit-identity with the host is a test instrument, not a device
requirement**: parity is checked on printed digits. The driver's device defaults
are deliberate — cuDSS as the trace solver, `AssemblyMode = "batched"` (a test
that wants the bit-exact host loops names `"serial"`), threaded assembly refused
above one thread, `TraceSolver = "cudss"` refused without a Device. **Every
anisotropy (`setAnisotropy()`) is refused under a Device**, having no device
route (→ **[M-470](MEASUREMENTS.md#m-470)**, `DEVICE-PLAN.md` §10).
**Single precision** builds and runs at parity with double, qualified per
problem. `CLAUDE_DEVICE.md` is the record. **This machine's GPU is for
correctness, not timing** — consumer FP64 is 1/32 to 1/64 of FP32.

**Anything that only works in serial is a bug; design multi-threading in from
the beginning.**
- Every per-point, per-element, per-dof or per-column loop is threaded when it
  is written: `thread_local` or per-thread scratch, no shared mutable state, and
  reductions in a fixed order (fixed chunks summed in sequence), so the bits do
  not change with the thread count.
- Each such loop also has its device route, or a refusal under a Device.
- A design or plan states its parallel width: the unit of work, how many
  independent units there are, the cost per unit and the memory.
- A profile leg whose busy cores sit well below its thread count is a defect,
  fixed when found, never accepted as tuning. `--profile` prints busy cores per
  leg.
- Bit-reproducibility across thread counts is an option that tests switch
  on, never the default: PARDISO's own reproducible mode at a fixed `N`
  (`[solver] TraceSolverReproducible`, `meq --trace-solver-reproducible N`,
  the module's `trace_solver_reproducible`, → **[M-612](MEASUREMENTS.md#m-612)**).
  Its factorisation threads; its solve phase runs on one core, which is an
  open defect (`TODO`, *PARDISO's reproducible solve is serial*). MKL's BLAS
  elsewhere is not covered by it.
- **PARDISO's own calls run on the run's OpenMP threads**, set around each
  call alone (`[solver] TraceSolverThreads`, default `"openmp"`), so
  `MKL_NUM_THREADS=1` holds every other MKL call and not the trace solve
  (→ **[M-620](MEASUREMENTS.md#m-620)**). Threaded, PARDISO's bits move
  from run to run at a fixed count as well as with the count: **a test that
  compares two separate solves to the bit switches the reproducible mode on**.

**The warm start is MEQ's own `meq::PointLocator`**, so `MFEM_USE_GSLIB` is
optional; it carries a stored guess across meshes and each adaptive cycle into
the next, for a third of the Newton work (→ **[M-01](MEASUREMENTS.md#m-01)**).

| stage | | |
|---|---|---|
| 0 | Git reconciliation, tag `v0-legacy` | **done** |
| 1 | Tree, CMake, `Config` / `Profiles` / `Source` | **done** |
| 2 | Linear `Δ*` on `MixedSystemForm`, fitted polygonal domain | **done** |
| 3 | Local post-processing `ψ*_h` | **dropped as MEQ code** — `MixedSystemForm::Reconstruct()` supplies it, at `k+2` |
| 4 | Newton on the semi-linear source | **done** |
| 5 | Curved `Γ` by extension from subdomains | **done** |
| 6 | Adaptivity: the residual estimator and mesh update | **done** |

| campaign | | |
|---|---|---|
| toroidal flow | FL-0 to FL-8, **done** | `docs/rotation.rst`, `CLAUDE_FLOW.md` |
| solution inversion | IN-A to IN-P, **done** | `docs/flux_surfaces.rst`, `docs/surface_geometry.rst`, `CLAUDE_INVERSION.md` |
| free boundary | FB-A to FB-7 done or answered, FB-6 met, XP-0 to XP-4 done — MEQ reproduces `freegs4e`'s diverted equilibrium on the frozen support; on CE-5's live support (branch `feature/ce5-driver-no-sweeps`) the shipped diverted files reach the machine's second equilibrium, B, and seven examples exit worse than on `main` (M-703), open | `docs/free_boundary.rst`, `CLAUDE_FB.md` |
| rotating mirror | MR-0 to MR-5 and both midplane gauges done — every free-boundary mirror run reports the fraction of `∫|F|/R` its answer puts beyond `Γ` and warns above 1e-4, exactly zero on both shipped examples (M-310); MEQ solves geq's rotating mirror and agrees with it to geq's own resolution in either gauge (M-261 to M-263, M-278); `examples/mirror-rotating.toml` runs it through the driver (M-264) with the inner label `ψ_inner` at the limiting electrode, `[boundary.electrode]`, started like `ψ_bnd` at the starting state's flux at its point (so `PsiAxis` and `[source.axis]` are refused beside the box), adaptively under a judged estimator (M-279), on the card (M-280), and with no retry rung beside the box (M-277); `examples/mirror-three-species.toml` solves e, D and C⁶⁺ at `M = 6` in the midplane gauge (M-278), quadratic with `R₀` at 32 knots as border unknowns (M-283, M-284); `Gauge = "vacuum-midplane"` pins the potential on the vacuum's crossing, quadratic with an exact Jacobian (M-281), and the `.nc` carries the true-midplane densities (M-282). A box support defaults to `τ = 3/max(R, 0.1 m)` (`meq::MirrorStabilisation`, M-293): the three-species ceiling at constant `τ = 1` was the stabilisation's fold inside one element (M-291), and under the default 2e19 converges on level 0 in both midplane gauges and 5e19 in the midplane gauge, asserted; only the vacuum-midplane gauge has a fold of its own, near 4.16e19 (M-294). Under `--device` both gauges reproduce the host (M-318). A box runs on the exact cut rule at `j = 0` by default (`[discretisation] CutRule`, CE-8, M-472 to M-476, M-491), its ends meshed fitted to the field (M-490), and on the device for an mhd box (CE-6); a rotating mirror runs there with `CutRule = false`. Open: `TODO`, *The free-boundary mirror: what is still open* | `docs/rotation.rst`, `CLAUDE_FLOW.md` |
| element regions | ER-0 to ER-3 done — each element's material fractions, the material, circuit and permeability curve tables in the `.nc`, VTK cell data and the `node_material` grid mask, classified by the solver's own source predicate (M-267, M-270) | `docs/output.rst`, `CLAUDE_DRIVER.md` |
| conductors out of the mesh | CS-0 to CS-C done — `[conductors] Model` takes the coils out of the mesh as `ψ = ψ_c + ψ_p`, `ψ_c` exact, as rectangles or filaments, with the meshed coil the default and the split's cross-check (M-143 to M-145, M-147 to M-150); on a machine the filament model reproduces `freegs4e`'s point-filament DIII-D below M-111's floor (M-154); `ψ_c` and `q_c` cached at the solver's own points. Open: a shipped MAST-U filament case (`TODO`) | `docs/conductors.rst`, `CLAUDE_FB.md` |
| inverse solve | IV-0 to IV-6 done — coil currents are border unknowns, `[inverse]` runs through the driver and exits 4 on a best fit (M-250, M-252, M-253) | `INVERSE-AND-RECONSTRUCTION-PLAN.md`, `CLAUDE_FB.md` |

Each stage ends at a **measured convergence rate**, not at "it runs".

## Where things go

**THIS REPOSITORY IS `source/`, AND NOTHING WRITES INTO IT.** The project
directory holds four things, and only `source/` is tracked:

| | |
|---|---|
| `source/` | this repository — the session's working directory |
| `builds/<name>/` | one CMake build tree per configuration (`double`, `single`, `coverage`); deletable |
| `install/<name>/` | `cmake --install builds/<name>`: `bin/meq`, `bin/meq-run`, `share/meq/tools/`; what runs and tools execute |
| `runs/` | everything a run writes, a tool's under `runs/<tool>/`; deletable |

CMake **refuses** a build tree inside `source/`. Tests run in their build tree
and read the source through `MEQ_SOURCE_DIR` (`tests/SourceTree.hpp`); tools run
the installed binary and write under `runs/` through `tools/meqpaths.py`. **A
path a configuration READS is relative to the TOML file; a path the run WRITES
— `[output] Directory`, `CacheFile`, a `[mesh.generate]` mesh — is relative to
the working directory**, so a run is made from a directory under `runs/`:
`../../install/double/bin/meq ../../source/examples/x.toml`. **Untracked
output in `git status` is a bug in whatever wrote it**; `.gitignore` does not
hide run products. Sibling checkouts (`mfem`, `mfem-hdg-dev`, `freegs4e`,
`geq`) sit beside the project directory, so `../../<name>` from here.

## Commands

From the project directory, `..`:

```sh
git -C source submodule update --init --recursive     # extern/toml11
cmake -S source -B builds/double -DMFEM_DIR=$PWD/../mfem/install-nocuda \
      -DCMAKE_C_COMPILER_LAUNCHER=ccache -DCMAKE_CXX_COMPILER_LAUNCHER=ccache \
      -DCMAKE_CUDA_COMPILER_LAUNCHER=ccache       # every tree; worktrees share objects
cmake --build builds/double -j6
cmake --install builds/double                         # -> install/double
cd builds/double && OMP_NUM_THREADS=4 ctest -j4
```

**`builds/double` is CPU-only**, against `../../mfem/install-nocuda` (the CUDA
install's options and commit, less `MFEM_USE_CUDA`/`CUDSS`, PIC, SUNDIALS from
`../../sundials/install`). Its ten `*Device.cpp` files are host stubs, so its
`debug` arms run the **host fallbacks under a Device**, and the device unit
cases that assert a kernel ran skip loudly (`tests/unit/DeviceKernels.hpp`).
**`builds/single` is the CUDA build**, `-DMFEM_DIR=$PWD/../mfem/install-single
-DMEQ_PYTHON=OFF`: the one tree whose `debug` and `cuda` arms run MEQ's
kernels. A change to a device route is checked in both.

**`-j4` with `OMP_NUM_THREADS=4`** holds the product at the core count, since
every solver test already threads its assembly → **[M-14](MEASUREMENTS.md#m-14)**.
**`OMP_NUM_THREADS` is deliberately not pinned in `tests/CMakeLists.txt`**, so a
plain `ctest` exercises threaded assembly as it ships. The reds are
`PlasmaEdgeConvergence`, deliberate while the staircase `Γ_{p,h}` stands
(PE-0's `theUncutPlasmaKeepsItsOrderAtEveryVanishingOrder`) and on the exact cut
rule's `ψ*`, short of `j+2.5` at `j = 0`, with the plasma current
prescribed as without it
(`theCutRuleConvergesAtTheBestApproximationsRate`;
→ **[M-434](MEASUREMENTS.md#m-434)**, **[M-441](MEASUREMENTS.md#m-441)**,
EDGE-NEWTON-PLAN.md §0),
`AnisotropicMirror`'s
`theDeltaInPsiConvergesTowardsTheFirehoseLimitAsTheBumpDoes`, deliberate while
`Δ( Ψ )` crawls towards the firehose limit (→ **[M-351](MEASUREMENTS.md#m-351)**,
`TODO`, *Anisotropic pressure*), and `XPointBorder`'s
`theBorderedPicardReachesTheSameEquilibriumAsTheBorderedNewton`, whose
bordered Picard pre-stage, cold on the live support, takes the X-point element
alone to the machine's second equilibrium (`ψ_ax` 8.4867e-02, in 21 steps, 15
of them Picard) where the bordered Newton takes it to freegs4e's (8.2661e-02,
in 17), and `theBorderAndTheOuterLoopReachTheSameEquilibrium`, XP-2's outer
loop on the live support, following the saddle from the seed, converging in
four sweeps to a fourth equilibrium (`ψ_ax` 7.5380e-02, X ( 1.1138, −0.5362 )),
0.070 m from XP-3's X-point, its X-point element not split, its rewrite as the
control waiting on CE-7 (→ **[M-701](MEASUREMENTS.md#m-701)**,
**[M-707](MEASUREMENTS.md#m-707)**), `DriverAcceptance`'s
`theDriverSolvesADivertedTokamak` and `theDriverMeshesTheMachineItSolves`,
whose diverted files reach B on CE-5's live support (`ψ_ax` 0.026 to 0.027
from freegs4e's and the committed mesh's), and
`theDriverSolvesACoilSubtractedMachine`, rescued by the retry rung
(→ **[M-703](MEASUREMENTS.md#m-703)**), and `CutBorderJacobian`'s
`theDivertedMachineAtJZeroConvergesUnderRefinement`: the `j = 0` stage
the first refines sits 0.002 to 0.004 below a fold of its branch, and the
machine has three discrete equilibria at `j ≥ 1`
(→ **[M-443](MEASUREMENTS.md#m-443)**, **[M-449](MEASUREMENTS.md#m-449)**,
**[M-450](MEASUREMENTS.md#m-450)**, `TODO`, SECOND), in double only; a
single build adds `CutRouteParity`'s `theCutRuleSolvesAsOnTheHost` in both
device arms: the cut rule under a Device reaches the host's answer to
single's floor and not to every printed digit (the limited machine's
`ψ_bnd` in its seventh digit, the `j = 0` box at the host's field in its
Newton count on `cuda` in two runs of three and in 8 steps against 12 on
`debug`), the route carrying the cut rule's own derivative
(→ **[M-576](MEASUREMENTS.md#m-576)**), and the
diverted library fixture, on which single's host already takes another
branch than double's, ends at the relocation cap under a Device: the
residual's round-off, M-481's
(→ **[M-513](MEASUREMENTS.md#m-513)**, **[M-514](MEASUREMENTS.md#m-514)**,
`TODO`); and `DriverAcceptance`, whose
`aWarmAdaptiveCycleConvergesOnTheNewtonRung` exits 2 in single: cycle 2's
bordered Newton stalls at 7.0e-2 of its first residual on the mesh double
solves in 7 steps, and the retry rung fails, under every warm-start hand-off
tried (→ **[M-562](MEASUREMENTS.md#m-562)**, M-312's crawl); the limited
tokamak in single lands 1.7e-4 from double's cold, the flux block's residual
noise amplified (→ **[M-478](MEASUREMENTS.md#m-478)**), three q-driven cases, and
`MirrorGeometry`, whose `k ≥ 2` rates on the solved field fall short where
`B` and `dR/dV`, read from `q_h`, meet single's floor; its exact-field cases,
`k = 1` rates and `V′` gap hold at 1e-6 in both builds
(→ **[M-477](MEASUREMENTS.md#m-477)**). `q_h` recovered from a `real_t` trace has a
floor of the trace's rounding differentiated, 16× its 0.43ε at `n = 16`
(→ **[M-479](MEASUREMENTS.md#m-479)**), and the limited tokamak's gap is the
residual's evaluation round-off amplified, not its state's: double's residual
on a float-rounded state holds `psi_ax` within two ulps
(→ **[M-481](MEASUREMENTS.md#m-481)**). Under the filament split the mirrors
already meet 5e-7 in the total field (→ **[M-482](MEASUREMENTS.md#m-482)**),
the target for every final quantity in both builds, so that a run can stay
wholly in single. What reaches 5e-7 for the tokamaks is a residual evaluated
without its
round-off, requested of MFEM
(`../mfem-hdg-dev/doc/HDG-COMPENSATED-RESIDUAL-FROM-MEQ.md`); `[solver]
CompensatedResidual` is refused until it lands (`TODO`, *Single precision at
double's standard*). A restart whose inputs' fingerprint matches the file's
is exact, and any other takes its first step, so a warm resolve registers a
change of any size in single (→ **[M-484](MEASUREMENTS.md#m-484)**). A
given start whose axis row already meets the request is an answer's
neighbour and its first step is coupled wherever the line search takes it
whole, so a warm resolve converges quadratically from it in both builds; a
start from another problem's answer, or a neighbour whose coupled step
would be damped, keeps the decoupled first step
(→ **[M-542](MEASUREMENTS.md#m-542)**).
`SafetyFactorSolverDevice_cuda`'s loop (1.18e-6 against 5e-7 at the
suite's reproducible `N = 8`, where the host's `SafetyFactorSolver` reads
9.3e-8; over `N` from 1 to 16 the two arms read 8.5e-8 to 1.18e-6, each
deterministic, M-612) and `QDrivenCurvedBoundary`
(converged, `g²` 1.1e-5 against 2.4e-6) read the map's own floor (`TODO`,
*The q-driven solve in single precision*).
`QDrivenScalePin`'s three pins sample that floor, `g²` 2.3e-8 to 5.4e-6 apart
over nine `gg′` draws, 45ε at worst, and `DriverAcceptance`'s
`theDriverSolvesForTheToroidalField` reads 11ε to 21ε by the take; both pass
at the user-approved single bound of 50ε (→ **[M-413](MEASUREMENTS.md#m-413)**). `QDrivenConsistency`'s limited box
exits 2: its inner problem is two-valued, the axis a
root of the discontinuous `q_h` and two elements' roots two equilibria
(→ **[M-414](MEASUREMENTS.md#m-414)**). Located on the continuous pair
(`GradShafranovSolver::setContinuousAxis()`) it closes, but that axis is not
the default: the bordered Newton fails on it where the `q_h` root closes
(→ **[M-416](MEASUREMENTS.md#m-416)**, **[M-417](MEASUREMENTS.md#m-417)**,
`CLAUDE_HDGGS.md`, *The located axis on the continuous pair*). None of them is the
Jacobian's: the shape derivative closes the free-edge loops and the card
(→ **[M-407](MEASUREMENTS.md#m-407)**, **[M-408](MEASUREMENTS.md#m-408)**,
`TODO`, *The q-driven solve in single precision*). **A single run repeats to the digit**: MFEM's batched
face kernels sum `D` in a fixed order, and two runs print all 223 failure
messages identically (→ **[M-426](MEASUREMENTS.md#m-426)**). So its other two
single reds are defects, not draws: `theRetryRungClosesAStalledFirstAttempt`
(`machine-d-tcv-shaped` exits 2) and `theProfileScaleCrossesEachAdaptiveCycle`
(`scale-gauge-adaptive-doubled` exits 2) (`TODO`, the single-precision round). `DeviceParity`'s `q-driven` card arm
converges in 5 outer iterations in each of six single runs under batched
assembly (→ **[M-408](MEASUREMENTS.md#m-408)**);
in double it repeats its outer
count, cuDSS varying the bits run to run (→ **[M-403](MEASUREMENTS.md#m-403)**). A single
build adds `ExtractionContinuity`'s
continuity case too, at `max( 1e-11, 20ε )`: the family moves up to about
1e-5 between neighbouring states in single, `ψ̃`'s round-off at the located
axis carried into the family's label and divided by the innermost `Ψ_N`
(→ **[M-371](MEASUREMENTS.md#m-371)**). MFEM's local refinement, on by
default, takes the recovery and `Reconstruct()` to the trace's noise and
leaves that label's noise where it was, so the case reads 6.1e-7 in one take
and 8.1e-6 in another (→ **[M-387](MEASUREMENTS.md#m-387)**,
**[M-390](MEASUREMENTS.md#m-390)**, `TODO`). It adds `RunSession`'s `aChangedTableResolvesWarmToTheColdSolve` at MEQ's
1e-7, where the trace and `ψ_ax` agree to a few ε and `q_h`, recovered from the
trace, reads 9.3e-6, 19 times the trace's gap as double's reads 13 times its
own: an accuracy defect the single-parity campaign owns
(→ **[M-SX-3](MEASUREMENTS.md#m-sx-3)**). `SessionSmoothness` holds the
session's smoothness contract in the format's own units, the noise below
`C κ ε` and a jump below `C′` times that (`tests/convergence/SessionContract.hpp`),
and passes in both. `MirrorBoxCutRule` is red in single on
three cases: its assembled Jacobian and the following `τ`'s read the
residual's evaluation round-off through `J⁻¹` at the largest step the cut
rule allows (→ **[M-481](MEASUREMENTS.md#m-481)**, **[M-548](MEASUREMENTS.md#m-548)**,
**[M-563](MEASUREMENTS.md#m-563)**), and its
throat ratio reads `q_h`'s float floor (→ **[M-479](MEASUREMENTS.md#m-479)**;
`TODO`); so does `PedestalConvergence`'s `internalLayerSelfConverges` at
`k = 3`, its `q` rate 4.10 to 4.13 against 4.15 (`TODO`, the
single-precision round, item 7). **A Newton tail that lands on single's floor cannot show its
order**: the round-off stop sits at four ulps' worth of residual, about
0.04 `eps` of the first, one step under the 10 `eps` gate, and an exact
Jacobian and one ten per cent wrong both cross that in one step (the
control 7.6e-9 of its first residual at a last contraction of 1.2e-2, the
exact runs 4.6e-9 to 9.2e-9 at 3.3e-2 to 1.1e-1; compensated, the same).
`RotatingMirror`'s `quadraticTail()` refuses such a history and says so, as
it does a two-step one (M-219); the cases count steps to the floor against
double's instead, and the control counts the wrong Jacobian's against its
own exact run's (→ **[M-587](MEASUREMENTS.md#m-587)**). The anisotropic suites are qualified
in single (→ **[M-350](MEASUREMENTS.md#m-350)**). The wall is set by its
longest tests — `DriverAcceptance` and `DeviceParity` — and FB-T's forty-solve
cross (M-134) is `disabled()` in `FreeBoundaryCoupling` and run by name: its
one assertion is `theTwoBordersConvergeTogether`'s at identical configuration,
and its cells move by the take (→ **[M-354](MEASUREMENTS.md#m-354)**).
`naming` is one clang-tidy test per translation unit, `naming.<file>`,
labelled `naming` (`ctest -L naming` runs the check entire).
**A suite time is a measurement only on an idle machine**; identical code has
read 1.16× to 1.6× apart here, so read ratios.

**ctest sets `MKL_NUM_THREADS=1` on every test**; run a binary directly the same
way, from the build tree, since a test writes into its working directory —
`cd builds/double/tests && MKL_NUM_THREADS=1 ./SolovievConvergence`. Without it
the suite takes over an hour (see *Traps*).

`DeviceParity` runs three arms, `cpu`, `debug` and `cuda`, and skips loudly
where no device is configured (→ **[M-228](MEASUREMENTS.md#m-228)**).

The performance harness is not a ctest, since every number in it is a timing:

```sh
tests/performance/scan.sh build 3            # LINEAR path, one thread axis at a time
tests/performance/npc-scan.sh build 3        # NONLINEAR path, OMP = MKL = N together
tests/performance/newton-step-profile.sh build 5   # where a Newton step's time goes, by leg
```

**Periodically, and after anything touching threads, caches or pointers: the
shipped examples under valgrind's memcheck**, through the driver as a user
runs them — the suite runs harnesses, and a defect decided by allocation
order or by an unwritten MFEM output passes the suite and not memcheck. It wants
an install with debug information, `install/valgrind`:

```sh
cmake -S source -B builds/valgrind -DCMAKE_BUILD_TYPE=RelWithDebInfo \
      -DMEQ_BUILD_TESTS=OFF -DMEQ_PYTHON=OFF -DCMAKE_INSTALL_PREFIX=$PWD/install/valgrind
cmake --build builds/valgrind -j6 && cmake --install builds/valgrind
MEQ_BUILD=valgrind source/tools/memcheck/memcheck.py    # -> runs/memcheck/<stamp>/
```

Each case runs natively first (the control, and the 60 s budget that keeps
memcheck's 20–50× to about an hour at six at once), then under memcheck; it
pops on any error or an exit code that differs from the native one.

`npc-scan.sh` sweeps both axes together because under threaded assembly MKL
suppresses its own threading inside the OpenMP region (`CLAUDE_HDGGS.md`,
*Threading, measured*).

`MFEM_DIR` defaults to `../../mfem/install` (the double CUDA install) from
`source/` and reads the environment; `builds/double` and `builds/single` each
take `-DMFEM_DIR=` their own install, as above. **Configure refuses an MFEM
whose link line names two MKL threading layers**.

### Coverage and CI

```sh
cmake -S source -B builds/coverage -DMEQ_ENABLE_COVERAGE=ON
cmake --build builds/coverage -j6 && (cd builds/coverage && ctest)
cd source && gcovr --root . ../builds/coverage --filter 'src/meq/' --print-summary
```

`MEQ_ENABLE_COVERAGE` is an option and not a build type so that its
optimisation is chosen rather than inherited, and it is **`-Og`**: `-O0`'s
wall time varies about 1.7× from one GitHub runner to the next, and
`InverseBandFamilyTests` alone takes 5268 s there. **A debug build revives no assertion**: `MFEM_ASSERT` is
gated on `MFEM_DEBUG`, which the install sets `NO`, and MEQ has no `assert()`
(`CLAUDE_MFEM.md`). `gcovr` is not installed here — use a venv, with
`--merge-mode-functions=separate`, from `source/`.

**CI builds MEQ twice** (`.github/workflows/ci.yml`, whose header says what
each job runs). Without MFEM: the MFEM-free half, its unit suites, the `naming`
tests and a 90% `gcovr` line gate. Against MFEM: the snapshot at the commit
pinned in **`tools/ci/dependencies.env`** (with MKL, SUNDIALS and gslib),
built by `tools/ci/build-dependencies.sh` with `builds/double`'s options and
cached on the pins; MEQ in double on top, then **`ctest -LE long`** on every
push and PR and the whole suite on pushes to `main`, nightly and on demand.
**`long` is a measured label** (`tests/CMakeLists.txt`, ≥ 60 s in a whole
suite run). **`tests/known-red.txt` lists double's reds** (those above, and
`MirrorGeometry`'s throat rate, `TODO`), and in a labelled section the
**runner-only reds**, green here and red on GitHub's x86-64-v3 image: each is a
portability defect with a `TODO` entry. Both run in a non-blocking step; removing a name is how a fix is recorded, so a fix that
turns one green removes it in the same commit. **MEQ's host C++ is built
`-ffp-contract=off`** (`CMakeLists.txt`), and **an MFEM built
`-ffp-contract=off` is a build requirement** (`INSTALL.md`, *Building MFEM*),
so CI's is: the bit-for-bit tests need every product rounded on both sides of
a MEQ-to-MFEM comparison (`FaceQuadratureTableTests`), and the image's `g++`
targets FMA by default. `tests/ci-excluded.txt` names
the tests a runner cannot feed (geq's regenerated answers). Single precision
and the `cuda` arms are not run in CI.
**Every local tree has MFEM, so nothing local compiles that half as CI does**:
`MfemFreeIncludes` preprocesses each of its files with its own compile command
and fails on the first MFEM header reached, naming the include chain. It cannot
see a definition the half calls living in a file it does not build — `Digest`
is split out of `ConductorStore` for that reason, since CI's MFEM-free job
has no netcdf-cxx4 either — so a change to the split is checked by configuring with
`-DMFEM_DIR=/nonexistent` and `PKG_CONFIG_LIBDIR=/nonexistent` and building.

**No coverage percentage is quoted, deliberately.** `gcovr` counts comment-heavy
lines `gcov` does not (92.7% against 64% on one file, one run), so the gate's
number partly measures comment density. Branch coverage is the figure with real
headroom. What a percentage cannot show is uncalled API: `SolverContract.cpp` exists
because 22 of `GradShafranovSolver`'s 51 methods were called by nothing.

### Docs

```sh
.venv-docs/bin/sphinx-build -W -b html docs ../builds/docs/html
make -C docs/manual                       # the LaTeX manual, into ../builds/manual
```

`.venv-docs` carries exactly `docs/requirements.txt` — sphinx 7.4.7 and
sphinx-material 0.0.36 — matching Read the Docs' `fail_on_warning`. **Never use
the system `sphinx-build` (8.2.3, above the pin) and never create a second
venv**; `ls -d .venv*` before concluding a tool is absent.
`sphinx-build -W -b dummy` checks prose and cross-references without a theme.

### Dependencies, and preferring a maintained library

**toml11 is `extern/toml11`**, pinned (`b32a2ff`, v4.4.0-31, as MaNTA pins it),
because its conversion behaviour is version-dependent (see *Traps*). A configure
failing on toml11 is a clone without `--recursive`. **MFEM stays out of tree**,
found through `MFEM_DIR` (`CLAUDE_DECLINED.md`, *MFEM as a submodule*).

**PREFER A MAINTAINED LIBRARY TO A HAND-ROLLED ALGORITHM**, for maintenance
rather than speed: a performance tie is not an argument for bespoke code, and the
bar for a header-only, well-maintained library is that it breaks nothing.
**For device code the order is `mfem` abstraction > CUB > a manual kernel** —
CUB before a kernel, after MFEM, because MFEM's abstractions also dispatch to
HIP. **A contract MEQ has already made outranks the order**: where a sum is
documented bit-identical to a dense loop (`meq::CompressedRows`,
`assemblePlasmaCurrent()`), a reassociating `mfem::reduce` is the wrong
primitive; `meq::DeviceRows` is the worked example
(→ **[M-190](MEASUREMENTS.md#m-190)**). Taken on these grounds: Boost.Math for
the Zernike radials, Eigen for `SurfaceFit` — whose truncation threshold and LM
damping *are* the gauge, so after a swap the ellipse result, the `nstx` tail and
the zero axis spread must not move.

## MFEM → `CLAUDE_MFEM.md`

**MEQ links `../../mfem/install-nocuda` (`builds/double`) and
`../../mfem/install-single` (`builds/single`)**: MFEM 4.10.1 built from branch
**`meq-integration`** in `../../mfem/mfem-src`, a local merge of twenty branches
that exists only to be built against — never pushed, refreshed by merging the
upstream tips (the upstream session merges into it too), tagged before a
re-creation. `mfem/master` will not do. **Users get it as
[`ianabel/mfem-meq-integration`](https://github.com/ianabel/mfem-meq-integration), branch `main`**: `meq-integration`
flattened to one commit, its `PROVENANCE.md` naming the integration commit;
`INSTALL.md` builds MEQ from it and public packages alone.
`CLAUDE_MFEM.md` has the options, the CUDA obstacles, the branch table, the
recipe with its conflict resolutions, and the checks.

**After any refresh**: run the containment loop **and** the unfiltered
merge-subject listing (the loop only checks branches it names); check the
install's timestamp against the branch tip **and** diff an installed header
(they fail in different directions); rebuild MFEM with `make -j4` at most, touch
the installed headers, and rebuild MEQ `--clean-first`. A class-layout change
behind `MFEM_THREAD_SAFE` is otherwise a silent ODR violation.

**`../../mfem-hdg-dev` IS RECEIVE-ONLY.** Write MFEM development *requests* into
its `doc/` and nothing else — no branches, commits, checkouts or builds; another
agent works there. Upstream does not track `*-FROM-*.md` in git, so a request
appears as an untracked file by design, and an absent document means nothing.
**The only test of "landed" is the symbol in `../../mfem/install-nocuda/include` and `../../mfem/install-single/include`.** Do not
file findings against unfinished work.

## Traps

The checklist; the measurement and the story of each is in the file named.

**Environment and machine**

* **`MKL_NUM_THREADS=1`** on every run of the serial element loop: MFEM's
  element-local dense LU at `k ≥ 3` is 40× slower with MKL threading, which looks
  like a solver problem. Threaded assembly suppresses it, which is why PARDISO
  is the default trace solver (`CLAUDE_HDGGS.md`, M-59, M-78). PARDISO's own
  calls take the OpenMP budget whatever `MKL_NUM_THREADS` says
  (`[solver] TraceSolverThreads`, M-620).
* **Never a bare `make -j`.** WSL2 falls over. `-j6` for MEQ, **`make -j4` at
  most for MFEM**, and `make clean` after editing an MFEM header (no dependency
  tracking).
* **The GPU is an RTX 2070 SUPER**: correctness evidence, never a timing.

**Build and provenance** (`CLAUDE_TRAPS.md`, `CLAUDE_MFEM.md`)

* **`cmake --install` keeps source mtimes**, so MEQ looks up to date across an
  MFEM layout change: `find ../../mfem/install-{nocuda,single}/include -name '*.hpp' -exec touch {} +`.
* **A fresh configure re-searches cached results** (`BLAS_LIBRARIES`,
  `MKL_PARDISO_*`, MEQ's own copied link line): copy them from the reference
  cache and diff `MFEM_EXT_LIBS` token by token before comparing two installs.
* **Never `cmake --build` while `ctest` runs** — the result mixes binaries.
* **A test links `${MEQ_TEST_CORE}` and nothing else of MEQ's or MFEM's** —
  `meq_core_tests`, one shared library carrying `src/meq` and all of MFEM. A
  `meq_core` or `MFEM::MFEM` ahead of it is a second copy of MFEM's or meq's
  globals in the process, a silent ODR violation; `SharedTestCore` checks with
  `nm`.
* **`meq --version` and the `.nc` carry commit, precision and backends**,
  written at build time by `cmake/GitCommit.cmake`; anything read by
  `execute_process()` is read once, at configure.
* **`#ifdef MFEM_USE_SINGLE` in a translation unit with no MFEM header is
  silently false**; include `mfem/config/config.hpp`.

**Code hygiene no compiler checks** (`CLAUDE_TRAPS.md`)

* **A braceless `for`/`if`/`while` whose next code line is a bare `{` after a
  gap adopts that block** — no flag in g++ or clang warns. Grep for the shape
  after any edit to a control-flow head.
* **A `switch` over a `Config` enum with no `default` after an initialised
  variable keeps the initialiser**, and `-Wswitch` did not fire here. Find a new
  enum value's switches by hand.
* **A mechanical rename is not verified by a build and a lint.** Build a
  separate tree clean with `-Wshadow -Winit-self` and read every warning for the
  renamed name — a reason that makes one site safe is not a reason about the
  category. `python3 -m py_compile` every tracked `.py`. Fenced blocks of
  captured output are data and must not change.
* **A verification that compares printed values names which binaries it ran**,
  and a red test cannot double as a regression for something else. To separate
  *already failing* from *I broke it*: `git worktree add <dir> HEAD --detach`,
  configure with `-DMFEM_DIR=` and `-DTOML11_DIR=`, and diff the failure
  inventories.
* **Never commit a file a subagent owns on the strength of its compiling** —
  scaffolding compiles. Read the diff.
* **Never tell "is this one of the rule's points" by `&ip - &rule.IntPoint( 0 )`.**
  The subtraction is an exact division by 40 to g++, so a foreign point comes
  out as a garbage index that passes a bound about half the time, and *which*
  points are foreign is allocation order under OpenMP. Use
  `meq::indexInRule()` (`RulePoint.hpp`), which compares bytes.

**MFEM's API** (`CLAUDE_MFEM.md`)

* **`Mesh::GetElementTransformation( int )` and
  `GetBdrFaceTransformations( int )` return shared scratch**; threaded, that is a
  silent wrong answer. Use the caller-allocated overloads into a `thread_local`.
* **`Mesh::FindPoints` is not reentrant and is `O(elements × points)`.**
* **`TransformBack()` clamps an outside point onto the element** (its default
  solver is `NewtonElementProject`), so an overshoot read off the reference
  coordinates is zero. Use an unprojected `InverseElementTransformation`, or,
  as `meq::PointLocator`'s snap does, rank by the physical miss `|pt − T(ip)|`.
* **A `SubMesh` keeps a pointer to its parent**; anything returning one must
  outlive the parent.
* **A decorator that overrides `Mult()` and not `ArrayMult()` silently
  un-batches** the solver it wraps (→ **[M-98](MEASUREMENTS.md#m-98)**).
* **`EnsureNodes()` makes an affine mesh look curved** to anything keying on
  `GetNodes() == nullptr`; ask the nodal degree instead.
* **A nonlinear potential mass and a linear one do not mix**, loudly for face
  integrators and silently for domain ones. `MixedSystemHybridization` freezes the
  element-local initial guess at `FormLinearSystem()`. `Reconstruct()` is right
  where `∂F/∂ψ` vanishes only with `gf-hdg-dev`'s fix in the merge.

**The solve** (`CLAUDE_HDGGS.md`, *Traps in the solve*)

* **A target scaled to `‖r₀‖` makes a good guess fail**; `solve()` takes its
  reference from the cold iterate. `NewtonSolver` needs `iterative_mode = true`,
  or the Dirichlet data is silently discarded.
* **GS-2's §4.2–4.5 sources have a trivial branch at `ψ = 0`** and Newton finds
  it in zero iterations; `setInitialGuess()` is the way out.
* **No residual evaluation between `NPCGradient()` and the solves it
  entitles.**
* **The suite's fixtures and bounds were measured at `τ = 1`**: no constant `τ`
  is best for both `ψ_h` and `q_h`, `τ = 0.3` breaks Newton across the
  non-linear suite, and from `τ = 10` `CriticalPointFinder` finds no zero of
  `q_h`, so a user's `Tau = 10` loses the axis search. **A box support
  defaults to `τ = 3/max(R, 0.1 m)`, every other run to constant `τ = 1`**;
  beside a box a `Tau` with no `TauScaling` is refused, since it would be
  `τ₀` in m⁻¹ there and a constant in m⁻² elsewhere (M-294).
  **`TauFollowsReaction = θ` makes `τ` a function of the state**, raised only
  where the reaction would fold an element, with an exact Jacobian; beside
  the exact cut rule each face point reads `c` as the rule classifies it
  (`SourceIntegrator::cutAdmits()`, M-563). **`c` reads each table's
  continuous curvature** (`meq::ContinuousCurvature`, M-634): a Hermite
  table's own jumps at every knot, and a rotating source's `∂F/∂ψ` takes it
  as a level, so on the table's own `τ` and the residual would jump wherever
  a face point crosses a knot; `F` and its Jacobian read the table's own. **It is the HOST's default at
  `θ = 10`** wherever the file sets no `Tau`, `TauScaling` or
  `TauFloorRadius` (`Run::Impl::followingTheta()`; an empirical margin, the
  user's exception to derived defaults, M-348, M-349, M-564), and not beside
  a Solov'ev source; a `q`-driven run takes it, its tangents' `ψ*` and `q*`
  carrying `τ`'s derivative (`reconstructFields()` through MFEM's
  `ReconstructTangent()`, → **[M-575](MEASUREMENTS.md#m-575)**); **under `--device`, `cpu` included, the
  default is the fixed `τ` and the key is refused**: its residual and
  gradient take upstream's seam (M-540), but its border columns, its
  reconstruction and the reconstruction's tangent, and a rotating source's
  residual are host loops
  (DEVICE-PLAN.md §8). So host and device defaults differ, and a parity
  comparison sets `Tau` or runs every arm under `--device`.
* **`TauScaling = "diffusion"` is `τ₀/max(R, R_f)`, and `R_f ≤ 0` is
  refused**: an unbounded `τ₀/R` costs `q` half an order on any mesh touching
  `R = 0`, since the face rule makes `τ h` constant there, and gives `τ ~ 1e18`
  at the gmsh half-disc's `R ~ 1e-18` quadrature points, which stalls Newton.
  A tiny `R_f` (1e-6) still brings the half order back (M-292). In single the
  floor of a solve rises with `τ`'s size, so a single-precision bound set at
  `τ = 1` is re-measured, not assumed (M-294).

**Configuration and seams** (`CLAUDE_DRIVER.md`, `CLAUDE_FB.md`)

* **toml11's `find_or<double>` returns the default for an integer node**;
  `Config.cpp` reads numbers through its own `asFloat()`.
* **A reserved key is only reserved on the paths that call the refusal**, so a
  test asserts the refusal on every source type, not on one.
* **A bound on how wrong an estimate may be says nothing about an estimate of a
  different quantity**; `meq::limiterPolygonMaximum()` is the single
  implementation of that constraint.
* **A term added to an extrapolating evaluation must be defined wherever the
  extrapolation goes, or the evaluation must be able to refuse** — and which,
  at a seam, is decided by parity.

**Shell tooling** (`CLAUDE_TRAPS.md`)

* `cd` persists between Bash calls; shell **variables** do not, and `grep -q`
  with an empty filename reads stdin forever.
* `pgrep -f`/`pkill -f` match the invoking shell; `-x` silently matches nothing
  past 15 characters, which most test binaries are. **Wait on an artefact, with a
  bound**, match the marker the writer actually wrote, unanchored, and kill a
  run's waiters when the run is restarted. `grep -c` exits 1 on zero matches.

## Testing stance

**A test asserts the behaviour that is wanted, and fails until it is there.**
Never the reverse: a test asserting a known defect passes while the defect
stands, and **100% green must mean there is no lurking defect.** So a defect
gets a *failing* test naming it, whose message says what fixes it. The suite is
expected to be red while a known defect stands.
`thePostProcessedPotentialIsCorrectWhereTheJacobianVanishes` is the worked
example: it asserts `ψ*` is a post-processing of `ψ_h` everywhere, including
where `∂F/∂ψ` vanishes, which is what the driver's use of `ψ*` rests on.

**A wrong sign convention converges, at the right rate, to the wrong
function.** Only a closed form catches it, which is why stage 3 is pinned to
`refs/HDG-GradShafranov-Adaptive.pdf` §4.1's exact NSTX Solov'ev solution and
not to a self-convergence study. The ladder:

1. **Unit**, `tests/unit/`, Boost.Test — config parsing, splines and `dFdPsi`
   against closed forms, and the *assembled* Jacobian against a central
   difference of the assembled residual.
2. **An exact solution**, as an absolute-error regression.
3. **Convergence rates**, `tests/convergence/` — a *rate*, not a tolerance:
   `k+1` for `ψ` and `∇ψ`, `k+2` for `ψ*`, over `k = 1…4` and dyadic meshes.
   Rates flatten past `k ≈ 5` or `h/8`, which is round-off and not a bug.

The analytic fixtures (`Soloviev`, `McCarthy`, `ManufacturedNonlinear`,
`SimilarityExponential` — a ladder in `∂F/∂ψ`), the six fixed-boundary machines,
the two-tier rate assertion on unfitted meshes, asserting Newton on its best
triple, and why a rectangle cannot show `k+1` are in `CLAUDE_HDGGS.md`, *The
fixture ladder, and how to assert a rate*. **Mutation-test a suite you rely
on.**

**WHEN A CASE GOES RED** (`CLAUDE_TRAPS.md`, *Reading a red test*):

* **Suspect the fixture before the solver.** A long-red case is often a fixture
  missing something production has (coils and a prescribed current; calling
  `setPlasmaSupport()` on the wrapper). **A one-key experiment separates two
  hypotheses only if everything else is where you think it is**; a `2 × 2`
  cross is what separates them (→ **[M-134](MEASUREMENTS.md#m-134)**,
  **[M-82](MEASUREMENTS.md#m-82)**).
* **Check it is not a coin toss.** `MKL_NUM_THREADS` is a numerically neutral
  perturbation; apply it to **both** binaries before calling a red a regression
  (→ **[M-186](MEASUREMENTS.md#m-186)**). ctest's pin at 1 is one draw.
* **Relax a precondition, never a tolerance.** A case on a knife edge sweeps
  several meshes or weights, skips one that does not solve, and requires a
  majority — measured to be reachable before it is asserted.
* **A test that cannot fail is worse than none** — e.g. `checkAxis().agrees`
  under the located-axis constraint, which is 1 by construction.
* **When a plan's stages compose, the acceptance that matters is the one on the
  composition** (→ **[M-148](MEASUREMENTS.md#m-148)**).

## Layout

```
src/meq/     the library: Run (one run of meq, which every front end
             drives), Config, Profiles, Source, SourceFactory,
             GradShafranov, BoundaryShape, Estimator, Field, Sampler,
             WarmStart, Output, StoredEquilibrium (the .nc read back as
             mesh and fields: the restart and meq-convert's input),
             Materials (the element material table and
             its record, MFEM-free); CriticalPoints, FluxSurfaces, SurfaceAverage,
             SurfaceFit, Zernike (the inversion); MirrorGeometry (MFEM-free)
             and MirrorExtraction (a box mirror's field lines traced, PY-5:
             the band's cross-check, and a session's until its swap);
             InverseBand and InverseBandFamily (MFEM-free: a mirror's
             band as a field-aligned inverse equilibrium, and the open
             field lines the run serves read off it,
             INVERSE-EQUILIBRIUM-PLAN.md);
             ConductorStore (psi_c on
             disk, MFEM-free, a CACHE at the solver's own points -- CS-C);
             DeviceBasis, AxisSearch, ResidentIterate (device routes);
             Crossings, StageChecksum (device instruments, not part of the
             solve). See CLAUDE_DEVICE.md for the device files. Dual
             (forward-mode derivatives along W directions, host and device,
             and the implicit-function step for a root or a least-squares
             fit: a derivative is one Newton step in the dual type from
             the converged answer, never the iterations differentiated).
apps/        meq.cpp (the command line: argv, --help, --version,
             --mesh-command and the exit code, over meq::Run),
             meq-convert.cpp (the GLVis and ParaView files from a
             .nc), and meq-run.in -- configured twice: into the build
             directory as `meq-run`, and for install/<name>/bin, paths
             relative to itself. Not runnable from apps/.
python/      the `meq` Python package (python/meq/) and its extension
             _meq.cpp over meq::Run: PYTHON-PLAN.md. Built for the system
             python3 into builds/<name>/python, which is a PYTHONPATH entry.
             It carries its own MKL and SuiteSparse, static and hidden, and
             binds OpenMP at import: IMPORT meq BEFORE DEBIAN'S numpy, whose
             MKL brings another OpenMP runtime, which meq refuses. pip's numpy
             and JAX on the CPU bring none, and either order is fine. It needs MFEM built
             position independent (CLAUDE_MFEM.md) and a static PIC
             SuiteSparse in ../../suitesparse/install-static, or it links
             both shared and says so.
tests/       SourceTree.hpp (how a test names a source file), unit/ (Boost.Test), convergence/ (rate assertions), python/
             (pytest: PythonDriverParity, the module against meq), analytic/
             (closed forms), performance/ (timings, none a ctest:
             TraceSolverScaling, NpcThreadScaling, NewtonStepProfile,
             InversionScaling, DeviceAudit, PardisoReproducibilityProbe).
tools/       meqpaths.py (the layout, for every tool), plot_equilibrium.py (both NetCDF files; tools/README.md says which
             format goes with which reader), mesh/halfdisc.py (FB-6's gmsh
             geometry; --symmetric meshes z >= 0 and reflects it for
             [solver] UpDownSymmetry, --symmetry-check asks it of any mesh),
             and three independent-code benchmarks:
             freegs4e-benchmark/ (free boundary); desc-benchmark/ (DESC, fixed
             boundary, races examples/fixed-*.toml; profiles are labelled by
             toroidal flux, so each case is posed self-consistently UNTIMED
             and only the forward cold solve is clocked, M-157);
             chease-benchmark/ (CHEASE, same equation and free functions;
             converge.py refines each code separately, as a MATRIX, because
             only a difference that falls rules out a conversion error, M-158).
             device-timing/: the M-242 timing matrix packed for a GPU machine
             with no Claude Code (bundle.sh here; preflight, build, check,
             run and summarize there). Its README says what to bring back.
examples/    TOML run configurations.
docs/        the Sphinx manual for Read the Docs; docs/manual/ is the older
             LaTeX one.
refs/        Refs.md is tracked; the PDFs are gitignored, fetch by doi.
```

**TEN FILES IN `src/meq` ARE COMPILED BY A DEVICE COMPILER** —
`*Device.cpp`, holding every `mfem::forall` in the tree, because `mfem::forall`
`static_assert`s under `g++`. Without CUDA they are host stubs and the build is
host-only and correct, which is what CI builds.

**`src/meq` IS COMPILED ONCE, INTO TWO LIBRARIES** (`CMakeLists.txt`,
`CLAUDE_TRAPS.md`, *Linking*). `meq_core`, static with `libmfem.a` behind it,
is what `meq`, `meq-convert` and the Python module link and ship;
`meq_core_tests`, shared, carries the same objects and all of `libmfem.a`, and
is the one copy every test executable loads — which keeps a build tree with
tests near 1 GB rather than 7. It needs MFEM built position independent;
against an MFEM that is not, configure says so and each test carries its own.

**`Profiles` and `Source` are MFEM-free on purpose** — plain `double`
arguments — so they are unit-testable without the library; the
`mfem::Coefficient` adapters live with the assembly.

**WHAT MAY GO IN `docs/`: documentation reflects the state of the CODE, not a
historical record.** A page says what MEQ does and, where a choice is exposed as
an option, which way it came out and that it was measured — then tells the
reader to measure it themselves. The **numbers** stay in `MEASUREMENTS.md`,
beside the tests that produce them, because a measurement in a manual goes stale
silently. A live trap a user meets ("freegs4e's docstring says normalised flux
and is wrong") belongs in both.

**Style** follows MaNTA: **tabs**, Allman braces, C++23 (host and device, as MaNTA builds).

| | |
|---|---|
| Types — class, struct, enum, alias | `UpperCamelCase` |
| Enum values | `UpperCamelCase` |
| Functions and methods | `lowerCamelCase` |
| Variables, parameters, members | `lowerCamelCase` |
| **TOML configuration keys** | **`UpperCamelCase`** — a deliberate mismatch; do not reconcile |

**The project is MEQ in prose and `meq` in code** — `meq::`, `src/meq/`,
`meq_core`, `meq config.toml`. **External names keep their author's
capitalisation** (`cuDSS`, with a `NOLINT` saying so). Enforced by
`.clang-tidy`'s `readability-identifier-naming` through the `naming` ctests over
every file in `src/meq` — except, on a CUDA build only, the ten device files,
because clang-tidy cannot read nvcc's flags; on a host build they are checked
like everything else.

## Git

Branch **`main`**; remote **`origin` = `github:ianabel/meq.git`** (**public**;
`github` is an `~/.ssh/config` alias), so a push or a GitHub release publishes.
**Tag `v0-legacy` is the pre-modernisation tree** — reach for it before
concluding something was lost. **History is not rewritten.** Commit messages end
with the `Co-Authored-By` trailer.

**The version is set once, in `project(meq VERSION …)` in `CMakeLists.txt`**;
`meq --version`, the outputs' `meq_version` and `docs/conf.py`'s `release` all
read it. A release bumps that line, commits, and tags `vX.Y.Z` annotated, with a
GitHub release on the tag.
