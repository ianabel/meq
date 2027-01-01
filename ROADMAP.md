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
| `EDGE-NEWTON-PLAN.md` | the plasma edge in **one bordered Newton**: the source integrated exactly over each cut element on Fries & Omerović's simplex rule, rebuilt every iterate, with the edge's domain derivative in the Jacobian, and the support's membership, the limiter contact, limited against diverted and the axis value as semismooth maxima. It makes `j = 0` solvable and deletes `[solver] PlasmaSupportSweeps` and the freeze it rests on. **First in the order.** CE-0 to CE-8. **On `main`**: CE-0 to CE-3, the rule, the cut source, the solve and the borders in the library, the X-point split and the conductor interpolant with them (**[M-442](MEASUREMENTS.md#m-442)**); CE-6 for an mhd box, the device route; and CE-8, the mirror's box at `j = 0`, the driver's default beside a box (**[M-491](MEASUREMENTS.md#m-491)**), short of geq's untapered GF1 race. **On branches, red or unreviewed**: CE-5, the driver with no sweeps, and CE-7's half that is MEQ's own refinement (`TODO`, SECOND). CE-4 is not started. Its upstream request is filed (its Appendix A), and upstream's rule is in both installs and fails five of CE-0's cases, so it is not adopted (§4.5). Every confined shipped example has `F( 0 ) = 0` (→ **[M-423](MEASUREMENTS.md#m-423)**), so `j = 0` is a capability and not a repair |
| `ANISOTROPY-PLAN.md` | item 13. **AN-7 is high priority, ahead of the order**: MEQ on a distribution function `f_s( ψ_N, E, μ )`, a `φ( ψ_N, z )` and an `ω` it is given, AN-7a to AN-7f. The rest is **second in the order**: anisotropic pressure on the rotating mirror, against geq's `PrescribedAnisotropy` and then a kinetic closure, pinned to `refs/AlphaGK.pdf` (6.18). AN-0 to AN-6b done (→ **[M-328](MEASUREMENTS.md#m-328)** to **[M-339](MEASUREMENTS.md#m-339)**), and AN-6f's keys for a prescribed `Δ( Ψ, z )`; AN-6c and AN-6d answered on GF1 (→ **[M-800](MEASUREMENTS.md#m-800)**), and AN-6e to AN-6h done, MEQ on the closure (→ **[M-801](MEASUREMENTS.md#m-801)**), the race (→ **[M-817](MEASUREMENTS.md#m-817)**) and mirrorfp's distribution itself (→ **[M-818](MEASUREMENTS.md#m-818)**); GFFP's half of AN-7f and what follows AN-7's first version open |
| `PYTHON-PLAN.md` | item 14, **third in the order.** MEQ in-process from Python through pybind11, a third front end over `meq::Run`, and the loose coupling to MaNTA. PY-0 to PY-5 done; PY-6's one process met, its outer loop run from MaNTA's `mirror-physics`, its profiles handed over as `meq.BandTable`s on the whole plasma |
| `DEVICE-PLAN.md` | the device-resident solve. **Not a commitment**, and §3.3's refusals stand, the cuDSS one scoped to a run that configured no device. Under a Device the NPC traversal, upstream's four element-local groups, its batched `Reconstruct()` and `ConstructC()`, the bordered borders, the axis search, the delivered integrals and the linearisation run on the card (→ **[M-322](MEASUREMENTS.md#m-322)**, **[M-386](MEASUREMENTS.md#m-386)**, **[M-409](MEASUREMENTS.md#m-409)**); `DeviceParity` is the acceptance, on printed digits. The rule is that **nothing runs on one host core under a Device**; §9 lists what is still on the host and `TODO`, *What is left on the point route under a Device*, the caller lambdas. Open on the hardware: whether FP32 pays on a resident solve |
| `INVERSE-AND-RECONSTRUCTION-PLAN.md` | Part One an inverse solve, Part Two exploratory research on reconstruction. **Part One is done**, IV-0 to IV-6: free coil currents are border unknowns of the one Newton, with circuits, isoflux and X-point targets and an equality-constrained least squares in the corner, and `[inverse]` runs through the driver and exits 4 on a best fit (→ **[M-244](MEASUREMENTS.md#m-244)**, **[M-250](MEASUREMENTS.md#m-250)**, **[M-252](MEASUREMENTS.md#m-252)**). As a basin finder it converts one of the forward cold table's reds, TCV; MEQ freezes its plasma support within a sweep, so making the inverse a basin finder is a campaign about the free-boundary support (→ **[M-253](MEASUREMENTS.md#m-253)**). Part Two ends in open questions |
| `INVERSE-RACE-PLAN.md` | a time-to-accuracy race of MEQ, NICE, `freegs4e` and freegsnke on the shaped machines where all four converge to one answer (→ **[M-254](MEASUREMENTS.md#m-254)**, **[M-255](MEASUREMENTS.md#m-255)**), cold from the vacuum stage and warm as a 1 cm shape step. **Run on F, C and D shaped** (→ **[M-343](MEASUREMENTS.md#m-343)**, **[M-344](MEASUREMENTS.md#m-344)**): every MEQ run is accepted; MEQ is the cheapest code to every self-consistent target on C and D bar NICE at 1e-2 on D; on F `freegs4e` is cheaper from 1e-4 and MEQ's exterior keeps it from 1e-5. Where MEQ's time goes on D and F shaped is measured (→ **[M-300](MEASUREMENTS.md#m-300)**, **[M-301](MEASUREMENTS.md#m-301)**, **[M-304](MEASUREMENTS.md#m-304)**). Open: E and G shaped, and F's cold rungs, which take the retry (`PERFORMANCE_TODO.md`) |
| `INTERPOLATORY-HDG-PLAN.md` | item 12.1. **Not scheduled.** MFEM has built the method and MEQ links it, so this is a wiring job plus two small asks. **Read its §0 before its stages**: the honest figure is 1.6–2.0× fewer `F` evaluations against an Amdahl ceiling of 23–28%, and IH-0 shows lowering the source rule to `extraOrder = 0` takes most of that with no new code, leaving the port 8–11% threaded beyond it (→ **[M-314](MEASUREMENTS.md#m-314)**), and its §0.3 device argument no longer holds: the source runs on the device through `meq::SourceView`. Its §7.4 carries two open questions |
| `PLASMA-EDGE-PLAN.md` | the route past `EDGE-NEWTON-PLAN.md`'s cap, `min( k+1, j+2.5 )`, and that plan's later extension. **Not scheduled**: its precondition is met, and what holds it is the cost-benefit its own numbers make — `j ≥ 1` already gives `k+2` at `k ≤ j` with nothing built. `j = 0` is solved without it, on the cut rule (→ **[M-433](MEASUREMENTS.md#m-433)**), so the order is its only motive. PE-0 is run: the premise holds for `ψ_h`, and `ψ*` through the transfer is about an order short of `k+2`, so PE-0's acceptance is what has to move (`CLAUDE_FB.md`, *PE-0*) |
| `CONTINUOUS-AXIS-PLAN.md` | the located axis on the continuous pair. **Built behind `GradShafranovSolver::setContinuousAxis()` and not the default**: it makes the axis constraint single-valued (→ **[M-416](MEASUREMENTS.md#m-416)**) and the bordered Newton fails on it where the `q_h` root closes (→ **[M-417](MEASUREMENTS.md#m-417)**). Open: `TODO`, *The axis on the continuous pair* |
| `MANTA-COUPLING.md` | the socket MaNTA presents, written from MaNTA's side. It describes MaNTA's **tier 2** (MEQ's trace unknowns in MaNTA's DAE), which does not fit a 2-D solve as MaNTA built it; `MANTA-EQUILIBRIUM-PLAN.md` supersedes its framing. MaNTA's one field model is its own theta pinch, and MEQ registers none |
| `MANTA-EQUILIBRIUM-PLAN.md` | item 15, **high priority, ahead of the order**, on `main` but for `manta/plugin-abi`. MEQ as MaNTA's `EquilibriumModel`: converged equilibria in memory (tier 0) and MEQ's own linearised response and its transpose (tier 1) — the table derivative, the bordered solve at a retained linearisation, the shape derivative, and route A, the content-driven solve — served to MaNTA by `meq.manta`. **Open**: route A's rows read off the band (decided, not built; `TODO`), the first solve's step limit, and tier 1 run from MaNTA's mirror case. Its §5 holds the decisions that are the user's |
| `CONTENT-CHORD-PLAN.md` | Route A's content step held across Newton steps and resolves as a chord on the border alone, with the residual and the response MaNTA reads kept exact. **Built**, CC-0 to CC-3, and on by default in `meq.manta`. Open: the cap on a hold's uses, and CC-3's A/B table in `MEASUREMENTS.md` |
| `CONTENT-MOMENT-ORDER-PLAN.md` | the content moments' order chosen per knot interval from what each interval's quadrature delivers. **Built**, and on by default in `meq.manta`, whose `ContentMomentOrder` is the TOP of the choice: 3, the floor, leaves nothing to choose. Open: the paired coupled run |
| `ADAPTIVE-SESSION-PLAN.md` | MEQ adapts its mesh inside a MaNTA session, by a label indicator and a target on the served lines. **Built**, AS-0 to AS-5 (`Run::adapt()`). Open: AS-4's coupled GF1 acceptance |
| `MIRROR-BAND-PLAN.md` | a mirror's band is the whole plasma, `ψ_N ∈ [0, 1]`, and `F` may jump at its labels. MB-0 and MB-3 built, MB-1 measured, MB-2 the adaptive loop's. Open: a judge for MB-2 independent of its own loop, since no graded reference reaches 1e-5 (→ **[M-682](MEASUREMENTS.md#m-682)**), and its `jump` case |
| `INVERSE-EQUILIBRIUM-PLAN.md` | the mirror's band solved again in field-aligned coordinates, every served line read off it. **Built**, IE-0 to IE-5, in the file, the session and the response. Open: σ's algebraic rate, whether elements in `ψ` are a MaNTA session's default, IE-4's transpose to the HDG state, and the same solve on a tokamak's annulus |
| `SMOOTH-LABEL-EXTENSION-PLAN.md` | a mirror's profiles continued smoothly to zero past its labels. **An option, off by default**: SL-0, SL-1 and SL-3 built, SL-2 not built and SL-4 not taken, both the user's decisions |
| `MESH-SIZING-PLAN.md` | a mirror's mesh sized before the solve from its own source on the coils' vacuum field, for `[accuracy] Target`. **An option, off by default**: `[mesh.generate] SizeFromSource`. Open: whether it becomes the default |
| `MIRROR-BRANCHES-PLAN.md` | the catalogue of where a mirror's equilibrium stops being unique, what is in force against each and what is open. A reference, not a schedule |
| `HALF-MESH-PLAN.md` | an up-down symmetric mirror solved on `z ≥ 0` with the natural condition on the midplane: about 0.6 of the one-thread cost on the thermal case, estimated from the cost an element, and less certain on the closure. **A design, not started**; its first stage, the exterior's even modes alone, stands by itself |
| `THROAT-PLAN.md` | each open field line ends at its own maximum of B. **Not started, not queued**; its first stage's purpose is met by B's fit along the line (`TODO`, *B along a served line has one well*) |
| `C1-FLUX-PLAN.md` | a flux that is C¹ for the reads that need it: B along a line, the throat, dR/dV. **Not started, not queued**: B along a line is a smooth fit without it (→ **[M-787](MEASUREMENTS.md#m-787)**) |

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

The suite's reds are `tests/known-red.txt`'s, each with its reason.

**First of all (the user, 2026-12-26): MEQ on a distribution function it is
given** — `ANISOTROPY-PLAN.md` AN-7, ahead of tier 1 on steady GF1. For mirror
transport GFFP owns `ω`, `n_s( l )` and `φ( l )`; MEQ takes them with `f_s` and
returns the geometry and the contents its answer carries. The first version is
the source, the field lines under an anisotropy and the session, on the host in
double, with no response and no device route. Route A stays for isotropic runs.

**Then, ahead of the order below (the user, 2026-12-23): tier-1 MaNTA
and MEQ runs, and performance in those runs** — item 15,
`MANTA-EQUILIBRIUM-PLAN.md` and the plans it leans on, the content chord, the
moments' order, the adaptive session, the mirror's band and the inverse
equilibrium. MEQ serves the response (`Run::applyResponse()`, `meq.manta`);
MaNTA's mirror case refuses route A at `FieldCoupling = "reduced"`, so the
coupled GF1 runs are at tier 0. What is left is that case at tier 1, the
response's cost per Jacobian build and per GMRES iteration, not yet measured
on it, and the content rows, the largest part of MEQ's time in the tier-0 run.
For GFFP, B along a served line has one well
(→ **[M-787](MEASUREMENTS.md#m-787)**); what that leaves is in `TODO`, *B along
a served line has one well*.

The order of the rest is:

**First: the plasma edge in one bordered Newton** — `EDGE-NEWTON-PLAN.md`,
the user's order, and within it the mirror before the diverted machine
(`TODO`, FIRST and SECOND). The mirror's box is built and the driver's
default; what is left of it is GF1's untapered race against geq. The diverted
machine waits on CE-5, the driver with no sweeps, whose cold start needs a
branch control the user has not chosen.

**Second: anisotropic pressure** — item 13, `ANISOTROPY-PLAN.md`. The
closure solves from a file, agrees with geq and is raced against it; §13 has what
is left inside the item.

**Third: MEQ from Python** — item 14, `PYTHON-PLAN.md`. PY-6's one process
is met and its outer loop runs from MaNTA's side; §14 has what is left.

**Open inside done campaigns, and not scheduled ahead of those**:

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

**The driver refuses by name what it cannot do right, rather than
approximating**: a key the file cannot ask for, a route this build or device
does not have, and an answer that is not an equilibrium of the request.
`CLAUDE_DRIVER.md`, *What the driver refuses rather than approximates*, has the
list, and `docs/running.rst` the exit codes.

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

**The recipe is `AssemblyMode::Threaded` with PARDISO, `OMP_NUM_THREADS` at
the thread count and `MKL_NUM_THREADS = 1`**, and threaded assembly is the
default. PARDISO's own calls run on the run's OpenMP threads whatever
`MKL_NUM_THREADS` says (`[solver] TraceSolverThreads`,
→ **[M-620](MEASUREMENTS.md#m-620)**), so the trace solve takes every thread
while every other MKL call stays on one. Threaded, PARDISO's bits move from run
to run. Two configurations to avoid:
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
**[M-87](MEASUREMENTS.md#m-87)**). It needs nothing from the other tree. A
tokamak runs on the fixed rule, no cut-element quadrature, so the assembled
Jacobian is the exact derivative of the assembled residual whatever the edge
does. `EDGE-NEWTON-PLAN.md`'s cut rule, with the edge's domain derivative, is
in the library and the driver's default beside a mirror's box; a tokamak takes
it at CE-5, which makes `j = 0` solvable there and takes the support sweeps out.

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
  `meq::Source` carries `gg′` and not `g`, so it needs the vacuum `R₀B₀`. The
  key exists for the `q`-driven solve, `[source] R0B0`, and is refused beside
  `GGPrimeFile`; read there, a wrong one yields a plausible `q` nothing
  contradicts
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

## 13. Anisotropic pressure — MEQ, open: AN-7 first of all, the rest second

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

**AN-7 comes before all of what follows and waits on none of it** (the user,
2026-12-26): its order is AN-7a, the moments of one surface; AN-7b, the
pressure and its table; AN-7c, the solver; AN-7d, the inputs and what the
answer reports; AN-7e, the field lines; AN-7f, the session and the adapter.
AN-7a to AN-7e are done, and of AN-7f MEQ's half: the loop closes on GF1 with a
stand-in for GFFP (→ **[M-799](MEASUREMENTS.md#m-799)**), and waits for GFFP's
`∂f/∂ψ_N` at fixed `( E, μ )` and an export.

**The order inside the rest:**

1. **AN-6c and AN-6d are answered** (→ **[M-800](MEASUREMENTS.md#m-800)**): geq
   converges on a held mirrorfp closure with the `B` in `Δ` live and no filter,
   at second order. At `n_e = 1e20` the whole closure is past the mirror limit,
   so the race is posed at 0.2e20 on mirrorfp's table for that point,
   `tools/geq-benchmark/reference/closure/`.
2. **AN-6e and AN-6f are done** (→ **[M-801](MEASUREMENTS.md#m-801)**,
   **[M-803](MEASUREMENTS.md#m-803)**): MEQ solves the closure, agrees with geq to
   geq's own resolution, and does so from a file. **AN-6g**, the race, is run
   (→ **[M-817](MEASUREMENTS.md#m-817)**): from four threads MEQ is first to 5e-6 and
   below, geq to 1e-4, and only MEQ is under 1e-6. On sized meshes its whole run is
   first at every rung of this case (→ **[M-831](MEASUREMENTS.md#m-831)**).
3. **AN-6h is done** (→ **[M-818](MEASUREMENTS.md#m-818)**): mirrorfp's distribution
   itself through AN-7's mode, up to the mirror limit, which `f` meets at a fifth of
   the race's density.

**Near the firehose limit** `Δ( Ψ )` is reached in small steps, each solve from
the last answer; from the vacuum MEQ converges fast to three quarters of it
(→ **[M-819](MEASUREMENTS.md#m-819)**). The next case at a new pressure needs no `τ₀`
sweep: `τ` follows the reaction by default on the host
(→ **[M-564](MEASUREMENTS.md#m-564)**).

**Open for the author**: whether the closure is carried on one surface or
several. One table under-states `p_⊥` on the flanks by 45 to 55% by geq's own
measurement, which does not matter for a benchmark and would for physics.

## 14. MEQ from Python — MEQ, open, and third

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
   Open on MEQ's side: the configure-time library check, begun on
   `manta/plugin-abi`.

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
