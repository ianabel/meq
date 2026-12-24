# Where MEQ is, and what to do next

**The operational record is authoritative on anything technical**: `CLAUDE.md`
is the index and carries the build, the commands, the traps and the layout, and
its companions (`CLAUDE_HDGGS.md`, `CLAUDE_FB.md`, `CLAUDE_INVERSION.md` and the
rest it lists) each own a subject. `TODO` holds work that is understood but not
scheduled, and `PERFORMANCE_TODO.md` the runs owed next.

**This file is only about order** — what to do first, what waits on what, what
is deliberately not being done yet, and which items are MEQ's and which are
requests on upstream. **Item numbers are cited from `TODO`, from the plan files,
from the CLAUDE files and from source comments, so they are never renumbered**;
a closed item is a one-line marker saying where its subject lives. The file is
written in the present tense: what is, what is open and what the rule is, with
no history.

**A plan with nothing left in it is not a plan.** A finished plan becomes
documentation; a superseded one becomes a pointer. Neither stays as an entry
that reads like work.

## The plan files

| | |
|---|---|
| `EDGE-NEWTON-PLAN.md` | the plasma edge in **one bordered Newton**: the source integrated exactly over each cut element on Fries & Omerović's simplex rule, rebuilt every iterate, with the edge's domain derivative in the Jacobian, and the support's membership, the limiter contact, limited against diverted and the axis value as semismooth maxima. It makes `j = 0` solvable and deletes `[solver] PlasmaSupportSweeps` and the freeze it rests on. **First in the order.** CE-0 to CE-8, CE-8 the mirror's box at `j = 0` against geq's untapered profiles: CE-0 (`meq::CutRule`), CE-1 (the cut source on the serial route, off by default) CE-2 (the solve on the cut rule through the bordered loop and its `LinearisationPolicy` hook, `j = 0` converging quadratically, every consumer the solve reaches reading the rule) and CE-3 (the borders' edge parts, the bordered Newton quadratic at `j = 0`, the X-point element split and the diverted machine solved on the rule with no freeze; the conductor interpolant not built) are built; its upstream request is filed (its Appendix A), and upstream's rule is in both installs and fails five of CE-0's cases, so it is not adopted (§4.5). Every confined shipped example has `F( 0 ) = 0` (→ **[M-423](MEASUREMENTS.md#m-423)**), so `j = 0` is a capability and not a repair |
| `ANISOTROPY-PLAN.md` | item 13, **second in the order.** Anisotropic pressure on the rotating mirror, against geq's `PrescribedAnisotropy` and then a kinetic closure, pinned to `refs/AlphaGK.pdf` (6.18). AN-0 to AN-6b done (→ **[M-328](MEASUREMENTS.md#m-328)** to **[M-339](MEASUREMENTS.md#m-339)**), and AN-6f's keys for a prescribed `Δ( Ψ, z )`; AN-6c, GF1's working point, under way; AN-6d, AN-6e, the rest of AN-6f and AN-6g open, and AN-7, MaNTA's distribution function `f_s( ψ, E, μ )` in its invariants, after AN-6e |
| `PYTHON-PLAN.md` | item 14, **third in the order.** MEQ in-process from Python through pybind11, a third front end over `meq::Run`, and the loose coupling to MaNTA. PY-0 to PY-5 done; PY-6's one process met, its outer loop run from MaNTA's `mirror-physics`, MEQ's band-edge extension built (`meq.BandTable`, `meq.BandExtension`), for the loop to adopt |
| `DEVICE-PLAN.md` | the device-resident solve. **Not a commitment**, and §3.3's refusals stand, the cuDSS one scoped to a run that configured no device. Under a Device the NPC traversal, upstream's four element-local groups, its batched `Reconstruct()` and `ConstructC()`, the bordered borders, the axis search, the delivered integrals and the linearisation run on the card (→ **[M-322](MEASUREMENTS.md#m-322)**, **[M-386](MEASUREMENTS.md#m-386)**, **[M-409](MEASUREMENTS.md#m-409)**); `DeviceParity` is the acceptance, on printed digits. The rule is that **nothing runs on one host core under a Device**; §9 lists what is still on the host and `TODO`, *What is left on the point route under a Device*, the caller lambdas. Open on the hardware: whether FP32 pays on a resident solve |
| `INVERSE-AND-RECONSTRUCTION-PLAN.md` | Part One an inverse solve, Part Two exploratory research on reconstruction. **Part One is done**, IV-0 to IV-6: free coil currents are border unknowns of the one Newton, with circuits, isoflux and X-point targets and an equality-constrained least squares in the corner, and `[inverse]` runs through the driver and exits 4 on a best fit (→ **[M-244](MEASUREMENTS.md#m-244)**, **[M-250](MEASUREMENTS.md#m-250)**, **[M-252](MEASUREMENTS.md#m-252)**). As a basin finder it converts one of the forward cold table's reds, TCV; MEQ freezes its plasma support within a sweep, so making the inverse a basin finder is a campaign about the free-boundary support (→ **[M-253](MEASUREMENTS.md#m-253)**). Part Two ends in open questions |
| `INVERSE-RACE-PLAN.md` | a time-to-accuracy race of MEQ, NICE, `freegs4e` and freegsnke on the shaped machines where all four converge to one answer (→ **[M-254](MEASUREMENTS.md#m-254)**, **[M-255](MEASUREMENTS.md#m-255)**), cold from the vacuum stage and warm as a 1 cm shape step. **Run on F, C and D shaped** (→ **[M-343](MEASUREMENTS.md#m-343)**, **[M-344](MEASUREMENTS.md#m-344)**): every MEQ run is accepted; MEQ is the cheapest code to every self-consistent target on C and D bar NICE at 1e-2 on D; on F `freegs4e` is cheaper from 1e-4 and MEQ's exterior keeps it from 1e-5. Where MEQ's time goes on D and F shaped is measured (→ **[M-300](MEASUREMENTS.md#m-300)**, **[M-301](MEASUREMENTS.md#m-301)**, **[M-304](MEASUREMENTS.md#m-304)**). Open: E and G shaped, and F's cold rungs, which take the retry (`PERFORMANCE_TODO.md`) |
| `INTERPOLATORY-HDG-PLAN.md` | item 12.1. **Not scheduled.** MFEM has built the method and MEQ links it, so this is a wiring job plus two small asks. **Read its §0 before its stages**: the honest figure is 1.6–2.0× fewer `F` evaluations against an Amdahl ceiling of 23–28%, and IH-0 shows lowering the source rule to `extraOrder = 0` takes most of that with no new code, leaving the port 8–11% threaded beyond it (→ **[M-314](MEASUREMENTS.md#m-314)**), so its §0.3 device argument is the stronger half. Its §7.4 carries two open questions |
| `PLASMA-EDGE-PLAN.md` | the route past `EDGE-NEWTON-PLAN.md`'s cap, `min( k+1, j+2.5 )`, and that plan's later extension. **Not scheduled**: its precondition is met, and what holds it is the cost-benefit its own numbers make — `j ≥ 1` already gives `k+2` at `k ≤ j` with nothing built. PE-0 is run: the premise holds for `ψ_h`, and `ψ*` through the transfer is about an order short of `k+2`, so PE-0's acceptance is what has to move and `PlasmaEdgeConvergence` is red on it deliberately (`CLAUDE_FB.md`, *PE-0*) |
| `CONTINUOUS-AXIS-PLAN.md` | the located axis on the continuous pair. **Built behind `GradShafranovSolver::setContinuousAxis()` and not the default**: it makes the axis constraint single-valued (→ **[M-416](MEASUREMENTS.md#m-416)**) and the bordered Newton fails on it where the `q_h` root closes (→ **[M-417](MEASUREMENTS.md#m-417)**). Open: `TODO`, *The axis on the continuous pair* |
| `MANTA-COUPLING.md` | the socket MaNTA presents, written from MaNTA's side. It describes MaNTA's **tier 2** (MEQ's trace unknowns in MaNTA's DAE), which does not fit a 2-D solve as MaNTA built it; `MANTA-EQUILIBRIUM-PLAN.md` supersedes its framing. No field model is registered there yet; item 14 is the loose coupling it will be validated against |
| `MANTA-EQUILIBRIUM-PLAN.md` | item 15, **on feature branches (`manta/*`), off main.** MEQ as MaNTA's `EquilibriumModel`: converged equilibria in memory (tier 0) and MEQ's own linearised response and its transpose (tier 1) — the table derivative, the bordered solve at a retained linearisation, the shape derivative of the extraction. Its §5 holds the decisions that are the user's |
| `CONTENT-CHORD-PLAN.md` | the coupled run's largest cost, **next for the coupling**: Route A's content step (52.5% of Newton time on GF1) held across Newton steps and resolves as a chord on the border alone, with the residual and the response MaNTA reads kept exact. CC-0, a probe measuring contraction, prepares per step and MaNTA's \|F\| against the 2026-12-21 A/B, comes before anything is built |

Finished plans live where their subject does:

* driver — `docs/running.rst`, `docs/output.rst`, `docs/configuration.rst`;
* toroidal flow — `docs/rotation.rst` and `CLAUDE_FLOW.md`;
* free boundary — `docs/free_boundary.rst`, `CLAUDE_FB.md`, and `TODO`, *Free
  boundary: the questions the campaign left open*;
* inversion — `docs/flux_surfaces.rst`, `docs/surface_geometry.rst`,
  `docs/normalised_flux.rst` and `CLAUDE_INVERSION.md`;
* element regions — `docs/output.rst` and `CLAUDE_DRIVER.md`, *Element regions*;
* the mirror — `docs/rotation.rst`, *A magnetic mirror*, `CLAUDE_FLOW.md`, and
  `TODO`, *The free-boundary mirror: what is still open*;
* conductors out of the mesh — `docs/conductors.rst`, `CLAUDE_FB.md`,
  *Conductors out of the mesh: the split*, and `TODO`, *A shipped MAST-U
  filament case*;
* threading — `CLAUDE_HDGGS.md`, *MEQ's own threaded loops*, and
  `CLAUDE_DECLINED.md`, *MEQ's own threading: the routes not taken*;
* bordered globalisation and border scaling — `CLAUDE_FB.md`, *The bordered
  path has a globalisation*, and `CLAUDE_DECLINED.md`, *The bordered
  globalisation campaign, BG-0 to BG-7* and *Border scaling: a per-border
  ruler for the bordered merit*; the retry rung is MEQ's one branch control
  (→ **[M-247](MEASUREMENTS.md#m-247)**, **[M-248](MEASUREMENTS.md#m-248)**).

## So what is next

The suite's deliberate reds are `CLAUDE.md`'s, *Commands*. The order is:

**First: anisotropic pressure** — item 13, `ANISOTROPY-PLAN.md`, and **the one
campaign open**. AN-6c, the race posed on GF1's working point, is under way;
§13 has the order inside the item.

**Second: MEQ from Python** — item 14, `PYTHON-PLAN.md`. PY-6's one process
is met and its outer loop runs from MaNTA's side; §14 has what is left.

**Open inside done campaigns, and not scheduled ahead of those two**:

* **Free boundary's cold start** — item 8. Every stage is done or answered;
  what is open is the cold start, not the conductor model.
* **The q-driven solve on a confined limited machine** — item 10.

**Standing work the plan table carries, ordered inside its own file**: the
device audit, `DEVICE-PLAN.md`, and the inverse race, `INVERSE-RACE-PLAN.md`.
`INTERPOLATORY-HDG-PLAN.md` and `PLASMA-EDGE-PLAN.md` are not scheduled.

Item 0 is standing maintenance. Items 1, 2, 3, 4, 5, 9 and 11 are done and are
markers; item 4 is upstream's and is in the library MEQ links
(→ **[M-135](MEASUREMENTS.md#m-135)**). Item 6 is performance and not urgent.
Item 7 is a closed investigation kept for its answer. Item 12.1 is
`INTERPOLATORY-HDG-PLAN.md`, 12.2 is closed and 12.3 is its fallback.

## The state in one paragraph

The solver works and every claim about it is a measured convergence rate.
Stages 0 to 7 are done: MEQ is a program that solves on a curved boundary,
refines its own mesh, and restarts from its own `.nc` at the answer — the whole
iterate and every border unknown — in no Newton step on most of the shipped
examples and in one to three on most of the rest, the free-boundary machines
among them, which re-decide their support at the answer
(→ **[M-298](MEASUREMENTS.md#m-298)**, **[M-299](MEASUREMENTS.md#m-299)**,
**[M-305](MEASUREMENTS.md#m-305)**). Toroidal flow, FL-0 to FL-8, solution
inversion, IN-A to IN-P, free boundary with diverted plasmas, the inverse solve,
conductors out of the mesh, element regions and the rotating mirror are done;
the `q(ψ)`-driven solve closes on fixed boundaries and on unconfined free edges.

**The driver refuses SEVEN things, in three kinds.** About the **file**:
`[boundary] Type = "exact"`. About the **build**, checked at startup before a
mesh exists: an `AssemblyMode` the file asked for that the build cannot honour,
a `TraceSolver` naming a package this build lacks, `TraceSolver = "cudss"`
**on a run that configured no device** — `--device cuda` honours it, the
configuration file alone cannot reach it — and `AssemblyMode = "threaded"`
**paired with a device above one thread**, which is MFEM's unguarded memory
bookkeeping and would otherwise abort three frames inside the library naming
neither the key nor the device (→ **[M-188](MEASUREMENTS.md#m-188)**). About the
**answer**, the two that cost a solve, because `ψ_bnd` is an unknown of the
bordered Newton: **a `ψ_ax` that is not the flux at a magnetic axis**, and **a
source that does not vanish on the symmetry axis**, the second checked first
because a bad `ψ_ax` is its consequence. All exit 1 with an explanation rather
than approximating.

## The nonlinear question is settled

The coarse mesh is answered by `Globalisation::PicardThenNewton`, and §4.4 is
multi-valued and stays out of the driver (item 7). Nothing on this path blocks
anything else. `CLAUDE_HDGGS.md`, *Why MEQ's Newton struggles where other Newton
solvers do not*, is the account.

## Division of labour

**The MFEM tree is worked by another agent** and is receive-only: fetch from it,
write requests into its `doc/`, never branch, commit, check out or build there.
MEQ owns `src/`, `tests/` and `apps/`.

**Upstream does not track inter-project correspondence under `doc/`**, so the
absence of a document says nothing about whether what it asked for was built.
**The only test of "landed" is the code MEQ builds against**: look for the
symbol in the installed headers, not for the document. **Do not cite a section
number of any upstream file**, since they do not agree across the branch family;
name the capability. `CLAUDE_MFEM.md` has what is open upstream.

**The one unbuilt upstream capability, auxiliary globally-coupled unknowns
(`SetNumAuxiliaryUnknowns()`), is not worth asking for**:
`MixedSystemNPCSolver::ArrayMult` applies `NPCReduce()` and `NPCRecover()` to several
right-hand sides in one pass, and the bordered step queues every column and
flushes once (→ **[M-98](MEASUREMENTS.md#m-98)**).

**The BEM coupling is not wanted, and upstream's own plan says so.** A
semicircular artificial boundary makes the exterior operator exact and
diagonal, and `src/meq/ExteriorDtN.hpp` is that route. **Build nothing against
`doc/HDG-BEM-COUPLING.md`.**

---

## 0. The MFEM branches and the integration branch — standing maintenance

**`CLAUDE_MFEM.md`, *`meq-integration`*, is the entry to read before rebuilding
`../../mfem/install`**: the table of the branches MEQ needs and why, the recipe
with its conflict resolutions, and the checks a refresh must pass — the
containment loop, the unfiltered merge-subject listing, and the install's
timestamp against the branch tip. The branch topology is the other tree's to
change, so those checks are the authority and any table is a hint.

`meq-integration` lives in `../../mfem/mfem-src`, is what `../../mfem/install`
and `../../mfem/install-single` are built from, and is local only: never pushed,
re-created when a branch moves, so nothing is committed directly to it. A
refresh is a clean rebuild of MEQ too, since a member behind `MFEM_THREAD_SAFE`
changes a class layout without changing a signature.

## 1. Finish the driver — MEQ, done

`docs/running.rst`, `docs/output.rst` and `docs/configuration.rst`; `CLAUDE_DRIVER.md` has the refusals, the reactive ladder (never predictive) and the warm start.

## 2. Symbolic factorisation reuse — MEQ, done

`SetReuseSymbolic()` on the Newton and Picard paths; `CLAUDE_HDGGS.md` and `theSymbolicAnalysisIsReusedAcrossNewtonSteps`.

## 3. Hygiene — MEQ, done

`η₅` on the transferred datum is `docs/adaptivity.rst`; the rest is `CLAUDE.md` and its companions.

## 4. Element-local parallelism — MFEM, done upstream and in MEQ's install

`CLAUDE_MFEM.md` (→ **[M-126](MEASUREMENTS.md#m-126)**, **[M-135](MEASUREMENTS.md#m-135)**); the device route is `CLAUDE_DEVICE.md`.

## 5. The element-local solve's frozen seed — MFEM, moot

Under NPC there is no element-local non-linear solve to seed (`GradShafranov.hpp`, *NPC is the only ordering*).

## 6. Threaded MKL, and PARDISO's scaling — MEQ

**The recipe is `AssemblyMode::Threaded` with PARDISO, `OMP_NUM_THREADS` and
`MKL_NUM_THREADS` at the same value above one**, and threaded assembly is the
default. MKL suppresses its own threading inside an active OpenMP region, so the
element-local dense work is nested and costs nothing, while the trace solve,
outside any parallel region, takes every thread. Two configurations to avoid:
**UMFPACK with MKL threads**, whose BLAS calls are outside any parallel region;
and **threaded assembly at `OMP_NUM_THREADS=1` with MKL threads on**, where a
team of one gets no suppression — `src/meq/Run.cpp` warns about it at startup.
Serial assembly needs `MKL_NUM_THREADS=1`: threaded MKL makes `ComputeH()`'s
back-substitutions and Schur-complement `dgemm` forty times slower at `k = 3`.

The trace solver is a run-time choice, `setTraceSolver()` among `UMFPack`,
`Pardiso` and `CuDSS`, PARDISO the default wherever the build has it. Its
iterative refinement cap is 0 by default (`--trace-refinement-cap`), moving the
answer by 1e-14 (→ **[M-301](MEASUREMENTS.md#m-301)**); the MKL version and the
cap each move single precision's knife edges, so an MKL upgrade is a library
refresh (→ **[M-302](MEASUREMENTS.md#m-302)**).

A run is the same bits at every thread count under `[solver]
TraceSolverReproducible = N`, PARDISO's own reproducible mode
(→ **[M-612](MEASUREMENTS.md#m-612)**), with every PARDISO call at `N`
threads and its solves blocked (→ **[M-774](MEASUREMENTS.md#m-774)**). `CLAUDE_HDGGS.md`,
*Threading, measured*, has the tables.

## 7. §4.4, the current hole — a known answer that must stay out of the driver

Amplitude continuation reaches §4.4's solution in a test fixture, and it stays
out of the driver because a black-box `Source` has no amplitude to continue in.
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Continuation in the driver*

---

## 8. Free boundary — MEQ, and it solves a machine case

`docs/free_boundary.rst` is the design and `CLAUDE_FB.md` the record and the
stage table: FB-A to FB-7 built or answered, FB-6 met against `freegs4e`'s
limited circular tokamak, XP-0 to XP-4 met against its diverted one
(→ **[M-82](MEASUREMENTS.md#m-82)**, **[M-86](MEASUREMENTS.md#m-86)**,
**[M-87](MEASUREMENTS.md#m-87)**). It needs nothing from the other tree. MEQ
adopts no cut-element quadrature, so the assembled Jacobian is the exact
derivative of the assembled residual whatever the edge does
(`CLAUDE_DECLINED.md`, *Cut quadrature, Algoim and moment fitting*).
`EDGE-NEWTON-PLAN.md` is the design that adopts one, with the edge's domain
derivative, to make `j = 0` solvable and to take the support sweeps out.

**What is open is MEQ's cold start**, not the conductor model:

* **F shaped's cold rungs** fail the first bordered Newton and are solved by
  the retry: its source jumps at the frozen support edge
  (→ **[M-315](MEASUREMENTS.md#m-315)**). A cold start's first support sweep
  is seeded at the local maximum nearest `Ψ = 1`, which converges C shaped's
  inverse cold rungs and A, A shaped, E and E shaped on the first attempt
  (→ **[M-313](MEASUREMENTS.md#m-313)**).
* **Six forward cold failures** — B, B shaped, C, C shaped, TCV and G shaped —
  of the fourteen `freegs4e` configurations, seven machines under two
  conductor models (→ **[M-103](MEASUREMENTS.md#m-103)**,
  **[M-117](MEASUREMENTS.md#m-117)**). `TODO`, *Bordered solves that CRAWL and
  then converge*, is the same species.
* **MAST-U under `[conductors] Model = "filament"`** stalls at 7.0e-04 in 200
  Newton steps, where `examples/mastu-nke.toml`'s meshed conductors converge
  (→ **[M-122](MEASUREMENTS.md#m-122)**, **[M-123](MEASUREMENTS.md#m-123)**,
  **[M-124](MEASUREMENTS.md#m-124)**); `TODO`, *A shipped MAST-U filament case*.

**The ITER profile family is the next harder case** (`CLAUDE_FB.md`, *FB-6's
test problem*): open it at `γ = 2` or 3, not the published `γ = 1.395`, whose
vanishing order at the edge makes `∂F/∂ψ` unbounded there.

**`tools/mesh/` has one generator, `halfdisc.py`**, and every geometry is a
half-disc with rectangles, MAST-U included. A second is wanted only for a mesh
fitted to a limiter polygon or a wall, which a found limiter contact needs
(`CLAUDE_FB.md`, *FB-6 is beaten*); `[mesh.generate] Tool` takes it as a second
value.

**`PLASMA-EDGE-PLAN.md` is not on this list**, deliberately: see the plan table.

---

## 9. Toroidal flow — MEQ, done

`docs/rotation.rst` is the derivation and `CLAUDE_FLOW.md`, *Toroidal flow: FL-0 to FL-8*, the record, Maschke–Perrin and `VaryingCentrifugal` included.

## 10. The fixed-`q(ψ)` solver — MEQ, and the round trip closes

**Take `q(ψ)` as input and find `I(ψ)` from it**, rather than taking `I(ψ)`
directly as items 1 and 9 do. It is how a transport code hands an equilibrium
code its target. RoPP (142) is the relation:

```
q(ψ) = V′(ψ) I(ψ) ⟨R^{-2}⟩_ψ / 4π²
```

**It is built and consistent.** `g²` is carried at knots that follow the mesh,
`q` is matched at every one with exactly one scale pin, and a Gauss-Newton on
the linearised solve's exact tangent solves for them (`meq::SafetyFactor`,
MFEM-free and CI-gated; `meq::SafetyFactorSolve`;
`meq::SafetyFactorTangent`). The delivered `g²` converges to the closed form its
target was measured from as the mesh and the knots refine together
(→ **[M-393](MEASUREMENTS.md#m-393)**). **A damped Picard provably cannot do
it**: the relaxed derivative is `1 + ω( G′ − 1 )`, above one for every `ω > 0`
when `G′ > 1`. The Jacobian is the extraction's shape derivative, one extraction
a step, and every solve is warm-started from the last
(→ **[M-408](MEASUREMENTS.md#m-408)**). `CLAUDE_INVERSION.md` owns it.

**It reaches the solve from a file**: `[source] SafetyFactorFile` and exactly
one scale pin — `R0B0`, `ToroidalFlux` or `PlasmaCurrent`, since `p` and `q`
alone leave a one-parameter family (→ **[M-357](MEASUREMENTS.md#m-357)**).
`PlasmaCurrent` is the outer loop's pin and sets no profile-scale border: a
border inside the loop converges to a pressure nobody gave
(→ **[M-356](MEASUREMENTS.md#m-356)**). `examples/q-driven.toml` is the worked
example, `theDriverSolvesForTheToroidalField` recovers its closed-form `g`, and
`theQDrivenRunReportsTheSafetyFactorItReached` reads the round trip off the
output. On a free edge `ψ_bnd`, the X-point and the exterior modes are borders
of the tangent, and an unconfined limited and diverted box close round trips
quadratically (→ **[M-401](MEASUREMENTS.md#m-401)**, `QDrivenFreeEdge`); the
flux pin is refused there.

**Open**:

* **A confined limited machine**, where the support moves inside the loop:
  on `examples/limited-tokamak.toml` with an invented `q` every trial step's
  inner solve is refused (`TODO`, *The q-driven loop on a confined limited
  machine*).
* **`q` on a prescribed-field run** is a schema decision, not a wiring job: a
  `meq::Source` carries `gg′` and not `g`, so it needs a new `[source]` key for
  the vacuum `R₀B₀`, which if wrong yields a plausible `q` nothing contradicts
  (`TODO`, *Report q( Psi ) in the flux-surface output*).
* The q-driven entries in `TODO`: the misfit at the innermost knot, single
  precision, the loop under a Device, the scale pins, and the axis on the
  continuous pair (→ **[M-414](MEASUREMENTS.md#m-414)**).

## 11. `B` in the band — MEQ, done

`GridSampler::sampleComponentWithGradient()` and the `.nc`'s `extrapolated` mask; `CLAUDE_DRIVER.md`, and `CLAUDE_DECLINED.md`, *Pinning ∇q in the band*.

## 12. Interpolatory HDG, and two experiments beside it — MEQ, open

One question — *is there mileage in evaluating the GS right hand side at `ψ*`
rather than `ψ_h`, and could an interpolatory method save the repeated
assembly?* — and **those are not two questions.** The `ψ*` evaluation is what
makes the interpolatory method keep its superconvergence, and neither half is
worth much without the other.

### 12.1 Interpolatory HDG — assemble the source ONCE

**`INTERPOLATORY-HDG-PLAN.md` is where the work is**, and it is not scheduled.
Interpolate the nonlinearity into a finite element space instead of integrating
it: the load becomes `A F⃗` with `A` assembled once, and the Jacobian a diagonal
scaling of the same fixed matrices. Interpolating `F( ψ_h )` into `W_h`
(Cockburn, Singler & Zhang, 2019) loses `ψ*`'s `k+2`; interpolating
`F( ψ*_h )` into `P^(k+1)` (Chen, Cockburn, Singler & Zhang I, Remark 2.1)
keeps it (`refs/Refs.md`, *Interpolatory HDG*). It is a different
discretisation, so its acceptance is the rate ladder and never a bit
comparison. MFEM has built it and MEQ links it; the plan's §0 says what it is
worth.

### 12.2 Locate the plasma edge with `ψ*` — measured and not worth building

Cutting the support at the exact edge buys no order and 0.95× to 1.28× where
MEQ runs, so this is closed.
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Locating the plasma edge with `ψ*` rather than `ψ_h`*

### 12.3 Reuse the Jacobian across Newton steps — the fallback

A chord or Shamanskii iteration. `m = 3` would skip two of every three
assemblies *and* two of every three `ComputeH()` factorisations. KINSOL
implements it (`msbset`) and MEQ already links KINSOL for `AndersonPicard` and
`PicardThenNewton`. A sweep over `m = 1, 2, 3, 5` against
`ManufacturedNonlinear` and `examples/limited-tokamak.toml`, reporting wall
clock **and** iteration count, answers whether the extra iterations eat the
saving. Expect the moving support to be the trap: it makes the residual mildly
discontinuous, so a stale Jacobian may stall where a fresh one does not.

**It is the fallback because 12.1 dominates it.** Interpolatory HDG buys the
same assembly saving while keeping the Jacobian exact, so Newton stays
quadratic; this buys it by giving the convergence rate up. Reach for it if
12.1's rates do not hold.

## 13. Anisotropic pressure — MEQ, open, and first

`ANISOTROPY-PLAN.md`. Anisotropic pressure on the rotating mirror, against
geq's `PrescribedAnisotropy` and then against a kinetic closure. The equation
is pinned to `refs/AlphaGK.pdf` (6.18): the diffusion coefficient `1/R` becomes
`(1 − Δ)/R`, and at `Δ = 0` it is RoPP (136), so anisotropy composes with
rotation in one equation.

**Done**: AN-0 to AN-3, `Δ` of position, of `ψ` and of `Ψ`, on the box and the
mirror, meshed and subtracted (→ **[M-328](MEASUREMENTS.md#m-328)** to
**[M-334](MEASUREMENTS.md#m-334)**); AN-4, geq's reference at the latest geq
(→ **[M-335](MEASUREMENTS.md#m-335)**); AN-5, MEQ against it
(→ **[M-337](MEASUREMENTS.md#m-337)**); AN-6a, `Δ` reading `B`
(→ **[M-338](MEASUREMENTS.md#m-338)**); AN-6b, the firehose side, on MEQ alone
(→ **[M-339](MEASUREMENTS.md#m-339)**); and AN-6c's working point, GF1's, solved
by geq at its tip and by MEQ, agreeing to either's resolution
(→ **[M-341](MEASUREMENTS.md#m-341)**, **[M-342](MEASUREMENTS.md#m-342)**). GF1
carries its own `τ₀ = 30`, which solves every rung from the vacuum at no cost in
accuracy (→ **[M-347](MEASUREMENTS.md#m-347)**).

**The order inside it:**

1. **The rest of AN-6c**: `KineticClosure` on GF1's table, `Δ`'s range against
   AN-6a's fold, and whether `Δ` vanishes at both labels as MEQ's support needs.
   The timed GF1 race waits for an idle machine.
2. **AN-6d, geq's reference, or the finding that there is none.** Its
   feasibility question gates everything after it: whether geq's Picard
   converges with the `B` in `Δ` live and no filter. If not, the race falls back
   to a rung with `B` held, and says it is the smaller claim.
3. **AN-6e to AN-6g**: MEQ on the closure (a species' source integral and
   readers for the held tables), the driver's keys and the `.nc`'s `p_∥`, `p_⊥`,
   `Δ` and stability margins, and the race.

**Beside it, and not waiting on it**: `Δ( Ψ )` crawls towards the firehose
limit (→ **[M-351](MEASUREMENTS.md#m-351)**, `TODO`, *Anisotropic pressure*), a
defect and not a slow case; and a `τ` that follows the reaction, so that the next
case at a new pressure needs no `τ₀` sweep (`TODO`, *A stabilisation that
follows the reaction*).

**Open for the author**: whether the closure is carried on one surface or
several. One table under-states `p_⊥` on the flanks by 45 to 55% by geq's own
measurement, which does not matter for a benchmark and would for physics.

## 14. MEQ from Python — MEQ, open, and second

`PYTHON-PLAN.md`. MEQ called in-process from Python as part of a transport
workflow, through pybind11, laid out as MaNTA's `_manta` is. The interface is
general, and MaNTA is its first user: for MaNTA it is the loose coupling of
`MANTA-COUPLING.md`, an outer fixed-point loop with no derivatives, which
builds the coupling out piece by piece and is what the tight one will be
validated against.

**Done**: PY-0 to PY-5 — the run as `meq::Run` under every front end, the
extension on the system Python, species profiles as arrays on every abscissa,
repeated solves restarted exactly from the last, results in memory under the
`.nc`'s names, and a box mirror's field-line geometry between its throats in
`_surfaces.nc`, served to Python by the same code. `PYTHON-PLAN.md`, *Stages*,
has the acceptances.

**The order inside it:**

1. **PY-6, MEQ and MaNTA in one process: met** against MaNTA's
   `build/mkl-cuda` (one SUNDIALS, one MKL, checked at import). The first outer
   loop runs from MaNTA's side, `mirror-physics/tools/gf1_meq_loop.py`, and
   hands over `meq.BandTable`s on the whole plasma, `ψ_N ∈ [0, 1]`
   (`MIRROR-BAND-PLAN.md`).
   Open on MEQ's side: the configure-time library check.

## Deliberately not yet

A GPU verdict from this card, `TraceSolver = "cudss"` from a configuration file
alone, partial assembly, a fully device-resident solve, and the rest of the
physics are each deferred or declined, with the reason.
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *A GPU performance verdict from this machine*,
*`TraceSolver = "cudss"` from a configuration file alone*, *Partial assembly*,
*A fully device-resident solve as a commitment*, and *NetCDF profiles and
MaNTA coupling*

## The standing rule

Every stage ends at a **measured** number, not at "it runs". Four corollaries:

* **A property measured on the easy configuration is not a property of the
  code.** Symmetry holds to 2e-16 on a fitted rectangle and fails at 5.4e-1 on
  the geometry MEQ exists for.
* **A difficulty measured at one resolution is not a property of the problem.**
  Sources that fail Newton at `k = 1, h = 0.05` converge under `h`- or
  `p`-refinement; they are under-resolved, not stiff.
* **A measurement taken on this machine may not be a measurement about the
  code.** Threaded MKL decides a marginal Newton; a consumer GPU decides nothing
  about a production one; and a verdict on a library is re-measured when the
  library changes.
* **A derivative obtained by differencing is only as good as the thing being
  differenced is a function.** A local solve under a hybridized residual that
  stops at an iteration cap makes a differenced border look like a singular
  Jacobian; before believing a finite difference, check that whatever is solved
  under it converged.
