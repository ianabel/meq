# ADAPTIVE-SESSION-PLAN.md: MEQ adapts its mesh inside a MaNTA session

**Status: built, AS-0 to AS-5, on `main`** (`Run::adapt()`,
`meq.Session.adapt()`, the adapter's `Adapt`). **Open: AS-4's coupled GF1
acceptance.** The user chose this direction on 2026-12-07 and decided its
mesh policy and safe points (§2.1), its metric (§1), its restarts (§2.4) and
its defaults (§8). It uses an
adaptive pathway, not an a priori grading, to buy back a mirror's accuracy
at its label lines. A free-boundary solve moves those lines away from the
vacuum's as `β` changes (MIRROR-BAND-PLAN.md MB-2), so a grading fixed
before the session cannot follow them. Fitting the mesh to the lines
(r-adaptivity) is not chosen. Tokamaks are out of scope.

**It builds on** two things:
- MB-0 (MIRROR-BAND-PLAN.md). The band is
  `ψ_N ∈ [0, 1]`, F jumps at both labels, and a density is never negative.
  Only on that band does the run serve lines at the labels.
- The warm start's end-wedge rule on `main` (930224a, M-640, M-641). With
  it, the adaptive GF1 mirror runs six cycles at `k = 2` and `k = 3`.

## 0. What is known

* **The label error is the solve's own field** (MB-3a, M-636). ψ is `C¹`
  across a label where F jumps, and its second derivatives jump there. So
  `q_h` in an element the label cuts carries an `O( h_K )` error that no
  `k` removes. On GF1 at `k = 3`, ψ at the labels converges as it does
  inside. B read straight from `q_h` converges only 1.4 to 3.2 times per
  halving at `ψ_N = 0`, against 7.6 to 26 at `ψ_N = ¼`. `k = 4` at the
  same `h` does not recover it. The band adds no larger error of its own.
* **The two costs of 1e-4 are reconciled** (M-647). M-636 and MB-1 read the
  same table-driven `gf1-jump` runs (no route A content, so M-635's fix does
  not enter) against the same reference, `k3-h0.00625`. Neither the case,
  the content fix nor the reference separates them. **The B scale does, and
  dR/dV**: M-636 divides the nodal B error by the line's largest B, the
  throat field, 3.3 to 6.0 times the midplane field where the error peaks,
  and does not count dR/dV. At 10,638 elements, `k = 3`, the label lines
  read 3.3e-5 and 9.1e-5 on M-636's scale, 2.0e-4 and 3.0e-4 divided by
  their own B; `B_mid` on the outer label line reads 2.6e-4 and dR/dV 1.9e-4
  and 2.5e-4. **MB-1 holds for the served slots taken whole**: no uniform
  rung to 37,756 elements reaches 1e-4 in every slot at either `k`, and the
  last readings sit where `k = 3` and `k = 4` differ (7.1e-5 in dR/dV), so
  the uniform reference does not resolve them.
* **1e-3 does not need the labels treated** (M-647): every served slot meets
  it uniform at `k = 3` (3,295 elements, 19,984 trace dofs, worst 5.7e-4)
  and under the driver's adaptive loop as it ships at `k = 2` (2,027
  elements, 9,351 trace dofs, worst 8.0e-4). 1e-4 is where the labels bind.
* **The estimator does not see the labels** (M-641, M-647). On GF1 the
  median element on `ψ_N = 0` stays at 100 mm over five cycles while inside
  the band it falls to 27 to 50 mm, and `ψ_inner` sits at 5e-5 to 6e-5 for
  four `k = 3` cycles while η falls nine-fold. On `gf1-jump` at `k = 2`, η
  falls from 1.70e-3 to 6.29e-4 while `B_mid` on `ψ_N = 0` rises from 1.9e-4
  to 3.5e-4.
* **A remesh is a discontinuity in G as MaNTA sees it.** It is the same
  class as the order ladder, which is switched off for that reason. So no
  remesh happens inside MaNTA's Newton, its IDA step, its `IDACalcIC` or a
  Jacobian build.
* **The interface does not depend on the mesh.** MaNTA's unknowns are field
  lines at fixed `ψ_N`, and contents as Galerkin moments on `ψ_N` knots.
  `meq::MirrorDecisions` freezes the lines, their node counts and the band's
  nodes for the run. So a remesh changes MEQ's accuracy, not what a slot
  means.

## 1. The accuracy a session is held to

`[accuracy] Target` is the relative accuracy asked of every served slot:
DM4's slots and route A's outputs, on every line the session serves. The
error is measured with MB-1's metric (M-647):
- a scalar slot (`B_mid`, `R_mid`, `V′`, `L`, a throat's B and R) relative
  to its own value;
- a profile (`R_j`, `B_j`, `dR/dV`) as the line's largest error over its
  nodes, relative to the line's largest value.

**B is judged per served slot, as in MB-1** (the user's decision): each
quantity relative to its own value, and `B_mid` carries the midplane error,
which the `B_j` profile's scale divides by the mirror ratio (3.3 to 6.0,
M-647).

`[adaptivity] TargetError`, absolute in η's own norm, stays the driver's key
when it is given. With `[accuracy] Target` and no `TargetError`, the loop
stops on §3's served-slot estimate in `Target`'s units (AS-2). That makes
"a looser target runs cheaper" true of the adaptive path.

## 2. The trigger and the hand-off

### 2.1 When MEQ adapts

MEQ adapts only when MaNTA asks, at a **safe point**: a state MaNTA has
accepted, where no G evaluated before the call is still in use. The safe
points are these four (the user's decision), and **never IDA's internal
steps**:

| where | MaNTA's code | what it already does there |
|---|---|---|
| a time march's output time | `Solver.cpp`, after `IDASolve( ..., IDA_NORMAL )` returns at `tout` | writes the slice; nothing of IDA's internal history is visible |
| the end of a steady solve's continuation stage | `SteadyState.cpp`, `solveSteadyState()`'s stage loop | starts the next stage from the state reached |
| between levels of MaNTA's own mesh adaptation | `MeshAdaptation.cpp`, `runAdaptiveMesh()` | builds a fresh `SystemSolver` per level |
| **inside the first `Solve`, before it returns** | `meq.manta`'s `continue_to()` | no G exists yet, so a mesh chosen before the first answer is no discontinuity |

The third does not occur: MaNTA refuses its own mesh adaptation beside any
geometry source (`refuseAdaptationWithGeometry()`).

**The criterion.** At a safe point MEQ computes `E`, §3's served-slot
estimate, on the answer MaNTA accepted:
- **`E ≤ Target`**: it returns *unchanged*. That costs one estimate and no
  solve, and the mesh, the answer and every bit stay as they were.
- **`E > Target`**: it adapts until `E ≤ ρ Target`.
  `ρ = [adaptivity] SessionMargin`. Its default ½ is derived from the
  labels' measured rate of 1.4 to 3.2 per halving (M-636): ½ is about one
  halving of `h` on the label strip. It is a parameter and is tested off
  its default.

The gap between `Target` and `ρ Target` is the hysteresis. It keeps a state
that drifts slowly from re-adapting at every safe point, and keeps two
meshes from alternating.

**The mesh policy: rebuild from the opening mesh** (the user's decision).
Each adapt runs the adaptive loop from the session's opening mesh, warm
from the current answer, to `ρ Target`. So:
- The mesh is a function of the accepted state alone, so a reused
  session repeats a fresh one, adapts included.
- Refinement a label line leaves behind as it moves does not accumulate.
- No derefinement is needed. MEQ refines conforming triangles by bisection
  (`GeneralRefinement` with MFEM's default for simplices), which MFEM
  cannot derefine.

The rebuild takes 5 cycles at 1e-3 and 7 to 9 at 1e-4 and 5e-5 on
`gf1-jump` (M-685), with the one-shot marking (§3.3) off as by default:
on, it saves at most one of them and costs more solve time than it saves.
Dörfler on η sets the interior's count.

### 2.2 What a remesh hands MaNTA

`Run::adapt()` (`meq.Session.adapt()`) returns either *unchanged*, or a new
answer at **the same inputs** on the new mesh, in generation `g + 1`:
the snapshot carries its mesh (as the `.nc` does) and its generation.
**`resolve()` and a hold refuse a snapshot of another generation by name**,
so nothing is warm-started on another mesh's numbering, and **the input
fingerprint does not cover the generation**: within a generation a resolve
at the same inputs takes no Newton step, and a restart from an adapted
`.nc`, a fresh run's generation 0, matches its file's fingerprint and
resolves exactly (AS-4). The lines, the nodes and
the content basis are unchanged, as `MirrorDecisions` and the face knots
say. The band is re-read on the new `ψ_h` (its cache keys on the state);
the spare solver is dropped; `ψ_c` at the new points and route A's moment
points (`momentPoints()`) are rebuilt. **A failed adapt** (a solve that
does not converge, or an `E` that does not reach `ρ Target` within
`MaxIterations`) leaves the session byte for byte as it was (`SolvedState`
and `HeldMesh`) and returns *failed* with its reason, so MaNTA continues on
the old mesh.

### 2.3 What MaNTA must and must not do

These are filed as requests on MaNTA (`~/projects/manta`, a
`*-FROM-MEQ.md` beside `MANTA-MIRROR-COUPLING-REQUESTS-FROM-MEQ.md`), with
its session pinged.

**MaNTA must:**
1. **Call the model's new `Adapt( equilibrium, states, points, weights, t )`
   only at a safe point (§2.1).** It is optional on `EquilibriumModel`; a
   MaNTA that never calls it runs as it does now.
2. **On a changed answer, treat the step as a discontinuity in its
   algebraic equations**: drop `equilibriumCache` and
   `outputEquilibriumCache` (keyed on the state's bytes alone) and adopt the
   returned equilibrium at `( Y, t )`; drop every Jacobian and reduced block
   built on an older equilibrium; in a time march, recompute the consistent
   algebraic derivatives and call `IDAReInit( t, Y, dYdt )`, as its
   projected restart does (`consistentAlgebraicDerivatives()`); in a steady
   solve, start the next stage from `Y`.
3. **Record each adapt** (time, generation, `E` before and after) in its
   output, so a run's slices say which mesh served them.
4. **Have the model write MEQ's `.nc` beside each restart file it writes,
   and hand its path back on a restart** (§2.4).

**MaNTA must not:**
- call `Adapt` from a residual, a Jacobian build, `IDACalcIC` or KINSOL;
- difference G across two generations;
- hold a generation-`g` equilibrium for `applyResponse` after an adapt.
  MEQ refuses that by name, and `Session.hold()` of a pre-adapt snapshot
  likewise. That catches a MaNTA that keeps a stale Jacobian.

### 2.4 Resets and restarts

`resetForRun()` returns the session to its opening mesh, so a reused solver
repeats a fresh run to the bit, adapts included, under
`TraceSolverReproducible`. **A MaNTA restart resumes on exactly the adapted
mesh** (the user's decision): MEQ's `.nc` is saved beside MaNTA's restart
file, carrying the mesh, its generation and every coefficient, and the
session reopens from it under MEQ's exact-restart contract: on the mesh it
was solved on the restart takes the whole iterate (M-298), and at a
matching fingerprint it is exact and takes no Newton step (M-484).

## 3. An estimator that sees the label lines

### 3.1 Why η misses them

η₁ does read a cut element's residual, about `h_K |[F/R]| |K|^{1/2}` there,
but Dörfler on η does not mark the label lines at these meshes (M-641), and
η is an energy norm where the served slots are pointwise on the label
lines, where the `O( h )` gradient error is the whole error. So η falls
nine-fold while the label slots stand still (M-641) or rise (M-647). Why
the marking passes them by is not measured: M-641 measures where the
estimator refines, not why. The remedy is an indicator in the served
slots' own units, kept beside η and not added into it.

### 3.2 The candidates, measured in AS-1

| | indicator | what it reads | for | against |
|---|---|---|---|---|
| L1 | **F's jump across the cut**: `e_K = h_K |[F/R]|_K / |q|_ℓ` on each element a label cuts, `ℓ` the label line | the leading term of `q_h`'s error in a cut element where ψ is `C¹` (M-636's mechanism) | both sides of F are already evaluated on the cut rule's interface points; it is zero where F is continuous, so `gf1` and `control` mark nothing extra; it generalises to a label where only the `j`-th derivative jumps, as `h_K^{j+1} |[∂ⁿʲ F/R]|`, with the `j` the run already reports | an a priori form: its constant is measured, not derived |
| L2 | **the edge term's share**: η₁ restricted to the cut elements, `h_K ‖F/R + div q_h‖_K`, divided by `|q|_ℓ |K|^{1/2}` | the residual of the step in F that `q_h`'s polynomial divergence cannot follow | a posteriori; it is η₁'s own integrand, read on the cut rule | it reads the jump's L2 size, not `q_h`'s pointwise error; one more constant |
| L3 | **the served-slot recovery**: at each served node, `|q_h − ∇ψ*/R| / |q|_ℓ` | `q_h` against the `k + 2` reconstruction at exactly the points MaNTA reads | in the slots' own units, inside the band as well as at the labels: a candidate for `E` everywhere | at a label both fields carry the `O( h )` defect, so it may underestimate there |

Under a `τ` that reads an element-level reaction `c_K` (the cut rule's
integral of `c` over the plasma part plus the edge share `E_K`, under a `C¹`
smooth max; a prototype on `fix/tau-edge-term`, not to be merged as it is), L1 and L2 read F, not
`c`, so neither takes `c_K` itself, but both read the same per-element cut
rule pass (its plasma part, its edge and its interface points), which AS-1
shares with `τ` rather than repeats.

**The composition.**
- **Marking.** The marked set is Dörfler on η, as the loop ships, together
  with every cut element whose `e_K > ρ Target`: a maximum-type marking in
  `Target`'s units. Two norms are never summed.
- **The estimate.** `E = max( E_P, max_K e_K )`, `E_P` the root mean
  square of `η_K/‖B‖_K` over the elements wholly inside the plasma and cut
  by no label, `‖B‖_K` the field's own norm on η₂'s rule, the conductors'
  field included (`ResidualEstimator::localFieldSquares()`); beside L1's
  largest. Both are relative errors and are compared, never summed. Dörfler
  on η marks only while `E_P` is above `ρ Target`. L3 is not built: `E_P`
  is the interior's share. Measured against the served slots inside on
  `gf1-jump` k3 it sits above them on every mesh measured; η over the
  field's norm on the whole mesh, weighted by the coils' field, sat below
  them (→ **[M-685](MEASUREMENTS.md#m-685)**).
- **The fallback.** If no candidate passes AS-1's judgement, it is a
  dual-weighted residual for the label slots (`TODO`'s candidate). Its
  adjoint is a transpose back-solve on the held factorisation, one per
  functional, and the served slots on two label lines number about
  `2 × 33 × 4`.

### 3.3 One-shot marking

**Off by default, `[adaptivity] OneShot = true` to turn on** (Q7, the
user's decision): measured, it costs more solve time than it saves (M-685).
The label strip's error falls about as `h` (M-636), and L1's `e_K` is linear
in `h_K` by its form. In one shot, an element L1 marks is refined, then every element
of it that the label still cuts is refined again, before the next solve,
while `e_K ( h/h_K )^p` exceeds `ρ Target`: which elements the label cuts
is read off the solved field, the cut rule's level-set polynomial on the
original element sampled on each new element through MFEM's refinement
embeddings. Then one warm solve, and one check of `E`. `p` is
`[adaptivity] LabelRate`, default 1, the term's own form. The depth stays
within the refinements `MaxIterations` leaves. On the curved path
(`AdaptiveDomain`) the passes refine the background mesh, an origin
carried to it by `GetParentElementIDMap()`. Dörfler's set on η takes one
refinement a cycle: η's elements carry no per-element target in Target's
units.

### 3.4 How it is judged

On `gf1-jump` at `k = 2` and 3, every quantity below is read against AS-0's
reference:
1. **The label-line slots fall with the indicator.** These are `B_mid`,
   pointwise B and dR/dV on `ψ_N` 0 and 1. Over the cycles, each falls
   whenever `E_label` falls. The effectivity, true over estimated, stays
   within one band across cycles, both `k` and both jump cases. The band's
   width is measured in AS-1 and then asserted. `RotatingMirrorAdaptive`'s
   `( 5, 40 )` is the precedent for an asserted effectivity.
2. **The median element on each label line falls** whenever the label term
   marks. It stays flat at 100 mm today (M-641).
3. **Nothing extra where F is continuous.** On `gf1`, at 1e-6 of its peak,
   and on `control`, the label term adds no marked element beyond η's.
4. **It is cheaper than uniform.** The adaptive run reaches 1e-4 in every
   served slot at fewer elements and trace dofs than uniform `k = 3`, which
   does not reach it by 37,756 (M-647).

## 4. The cost at 1e-3 and 1e-4

Errors use §1's metric, and costs are elements and trace dofs. Times were
taken under load, are listed with their source, and do not rank anything.

| target | route | elements | trace dofs | per solve | status |
|---|---|---|---|---|---|
| 1e-3 | uniform, `k = 2` | between 3,295 (2.0e-3, not reached) and 10,638 (3.5e-4) | between 14,988 and 48,132 | — | M-647 |
| 1e-3 | uniform, `k = 3` | 3,295 | 19,984 | solve 4.3 s, band 119.5 s | **measured**, M-647 |
| 1e-3 | adaptive as shipped, `k = 2` | 2,027 | 9,351 | 8.2 s for the whole run's solves | **measured**, M-647 |
| 1e-4 | uniform, `k = 2`, `k = 3`, to 37,756 | not reached (dR/dV on the outer label line, 1.6e-4 and 1.5e-4) | to 227,136 | solve 72 to 423 s, band 175 to 399 s | **measured**, M-647 |
| 1e-4 | adaptive as shipped, `k = 2`, to 3,152 | not reached; its label slots do not follow η | 14,532 | — | **measured**, M-647, M-641 |
| 1e-3 | adaptive, stopping on `E`, `k = 3`, one-shot on / off | 2,318 / 2,192 (2.8e-4 / 2.7e-4) | 14,188 / 13,432 | the loop's solves 11.0 / 10.5 s, 5 / 5 cycles | **measured**, M-685 |
| 1e-4 | adaptive, stopping on `E`, `k = 3`, one-shot on / off | 9,260 / 8,602 (1.9e-5 / 2.7e-5) | 56,068 / 52,144 | the loop's solves 67.8 / 45.8 s, 7 / 8 cycles | **measured**, M-685 |

The adaptive rows meet each target three to five times over in their worst
slot: at 1e-3 on two thirds of uniform `k = 3`'s elements (2,192 against
3,295), and at 1e-4 on 8,602 where uniform does not reach it by 37,756.
They meet them against the independent 2 mm graded rung too (19.2 GB, alone
on the machine), which carries 3.5e-5 of its own at the outer label
(M-682, M-685).

**What an adapt costs inside a session.** One estimate, plus the rebuild's
warm solves, plus one band build. A resolve costs one warm solve plus one
band build. The band build is the larger leg on most rungs of M-647: from
1.0 to 399 s, against solves of 1.6 to 423 s, and it is not monotone in
elements. That cost is MB-3's to bring down and this plan's to report. Each
adapt that changes the mesh also costs MaNTA one consistent-derivative
reinitialisation, which AS-4 measures.

## 5. Parallel width

Every loop below threads when it is written: per-thread scratch, no shared
mutable state, and reductions in fixed chunks summed in order, so the bits
do not move with the thread count. Each has a device route or a refusal by
name. A session refuses an `mfem::Device` (D5), so each session leg is
host-only by that refusal. The driver's legs are listed in the last column.

| loop | unit | count | cost per unit | memory | device |
|---|---|---|---|---|---|
| L1, the jump indicator | an element a label cuts | `≈ 2L/h_L`: 10² to 10⁴ | F on both sides at the cut rule's interface points, already built: `O( k + 2 )` points | one double per element | mhd box: ported in AS-5; rotating: refused by name (that source has no device form) |
| L2, η₁ on the cut elements | as L1 | as L1 | the cut rule's inside and outside rules on that element | one double | as L1 |
| L3, the served-slot recovery | a served node | lines × nodes: 5 to 120 × 33, so 165 to 3,960 | one `PointLocator` lookup, plus `q_h` and `∇ψ*` at degree `k + 2` | one double per node | through `PointLocatorDevice` (a route exists), or refused |
| η (existing, threaded in AS-1) | an element | 10³ to 10⁵ | unchanged | per-thread scratch | unchanged |
| one-shot marking | an element | 10³ to 10⁵ | a log of a ratio | one int per element | host, `O( N )` |
| Dörfler's sort | the whole mesh | one global sort of `N ≤ 10⁵` doubles | milliseconds | `N` doubles | host; ties broken by element index, so the marked set is deterministic; a parallel sort if `--profile` shows it |
| `GeneralRefinement`, `AdaptiveDomain` | the mesh | one pass | MFEM's, serial inside MFEM; `MarkLevelSetSubdomain` threads already (M-321) | one mesh | host; an MFEM request if its leg exceeds an assembly leg |
| `FieldTransfer` (existing) | a target node | the trace and L2 dofs: 10⁴ to 10⁶ | a lookup and an evaluation | per-thread scratch | as now (M-640: four threads equal one thread to the bit) |
| `ψ_c`, route A's `momentPoints()`, the band (existing) | a point; an element; a line | as now | as now; `momentPoints()` grows as knots² per element holding a knot (M-635), and every refined label element holds knot 0 or 1 | as now | as now; AS-3 profiles their legs after an adapt |

## 6. Stages

Each stage ends at a measured acceptance. Each test a stage adds fails on
`main` before the stage lands. Every stage runs in double, on the host and
under a Device. The order is AS-0, AS-1, AS-2, AS-3, AS-4, AS-5.
AS-3's plumbing (generations, the transactional mesh swap) may start beside
AS-1, since it does not depend on the indicator.

### AS-0: a reference that knows the label lines

MB-1's uniform reference is not known to 1e-5 at the label lines (M-647), so
no 1e-4 claim there is yet a measurement.

**Build** (tools only): `halfdisc.py` grades toward given lines, a gmsh
`Distance` field from points on the reference's label lines (`_surfaces.nc`,
`psi_n` 0 and 1) and a `Threshold` to `h_L` within `w`, joined by `Min` in
`_install_size_field()`: MB-2's option A, kept as an instrument independent
of the estimator it judges. `tools/adaptive-session/slots.py` reads §1's
metric over every served slot, M-647's table its output.

**Acceptance:** graded `k = 3` and graded `k = 4` runs of `gf1-jump` agree to
1e-5 in every served slot on all five lines, pointwise B included, and
`R_mid` at both labels meets the label points (0.1 m, 0.35 m) to 1e-6
relative. No ctest: it is an instrument.

### AS-1: the label indicator, in the driver

**Build:** first, η's element loop threaded (per-thread scratch,
reductions in fixed chunks summed in order), since `adapt()` evaluates it at
every safe point; then L1, L2 and L3 in `meq::ResidualEstimator`, terms
reported apart from η; §3.2's composite marking; each term in the driver's
cycle table and VTK cell data.

**Tests (red before):**
- `MirrorBoxCutRule/theLabelJumpIndicatorReadsAClosedForm`. The two-label
  box's closed form (`TwoLabelEdge`), F jumping at both labels: the true
  error on the labels falls as `h` at `k = 1, 2, 3`, L1 bounds it in one
  effectivity band, and L1 is zero for continuous F (M-681).
- `AdaptiveLabelLines`, a new convergence test labelled `long`. GF1 with a
  jump at PlasmaSize 0.1, `k = 2` and 3, six cycles. It asserts §3.4's 1 to
  3 against AS-0's reference, and that the four-thread estimate equals the
  one-thread estimate under `memcmp`. Items 1 and 2 fail on `main` today
  (M-641, M-647).

**Acceptance:**
- the test above;
- an `MEASUREMENTS.md` entry choosing among L1, L2 and L3 by effectivity
  and cost, with the band's width measured.

If none passes, the DWR fallback (§3.2) becomes the stage, and it is
re-planned with the user.

### AS-2: the target drives the loop

**Build:** with `[accuracy] Target` and no `TargetError`, the loop stops on
`E` in `Target`'s units; `[adaptivity] SessionMargin`; the one-shot marking
under `[adaptivity] OneShot`
(§3.3), its rate parameter with a derived default.

**Tests (red before):** `AdaptiveTarget`. On `gf1-jump` at `k = 3`, the
driver's adaptive run at `Target` 1e-3 and at 1e-4 meets its target in every
served slot against AS-0's reference. The 1e-3 run uses fewer elements than
the 1e-4 run. Both are tested at a margin off its default. `ConfigTests`
covers the key's refusals and its derivation.

**Acceptance:** §4's adaptive rows measured: elements, trace dofs, wall
time and cycles for the rebuild, one-shot and Dörfler, against M-647's
uniform rows (M-685).

### AS-3: `Run::adapt()` in the session

**Build:** the session's refusal of `[adaptivity]` lifted for `adapt()`
alone (`resolve()` never remeshes); the mesh and the generation in the
snapshot; `hold()` and `applyResponse()` refusing an older generation; the
spare solver dropped on adapt; `SolvedState` swapping the mesh, so an adapt
is transactional; §2.1's rebuild policy; `meq.Session.adapt()`.

**Built.** `Run::adapt()` reads the loop's own estimate: with `Target` and
no `TargetError`, `E` against `Target`, adapting to `SessionMargin ×
Target` (the report's `target` and `aim`); with `TargetError`, η against it.

**Tests.** `RunSession` and `PythonSession` hold the plumbing on the
rotating mirror fixture under `TargetError`; `AdaptiveTarget`'s
`aSessionAdaptsAtItsTargetAndMeetsIt` holds the served stop on `gf1-jump`
at `k = 3`, Target 1e-3: unchanged at `E` 4.3e-4 and, the hysteresis, at
6.7e-4; adapted at 1.3e-3, 1,633 to 2,192 elements in 5 cycles, the fresh
run's count at those inputs, its worst slot 2.7e-4 against the judge. `jump`
is not covered: its label term never reaches its threshold (M-683). The
cases, by name:
- `anAdaptBelowTargetChangesNothingAtEveryThreadCount`: zero solves, the same generation, the
  same bits;
- `anAdaptiveSessionResolvesAdaptsAndReopens`: the next
  generation, the inputs' fingerprint kept, and a pre-adapt snapshot
  refused by name by `resolve()` and a hold, which is how a stale
  `apply_response()` would reach it: it linearises at the held state;
- `aSessionAdaptsAtItsTargetAndMeetsIt` (`AdaptiveTarget`): every served
  slot within `Target` of the judge;
- `anAdaptiveSessionResolvesAdaptsAndReopens`, again: one state reached by two
  resolve paths adapts to the same mesh, under `TraceSolverReproducible`;
- `aFailedAdaptLeavesTheSessionAsItWas`: `dataset()` byte for byte;
- `anAdaptiveSessionResolvesAdaptsAndReopens`, again: `ψ_N`, node counts and face knots are
  unchanged.

**Acceptance:** those tests, and `--profile`'s busy cores for every leg of
an adapt at OMP 8, with no leg serial unless §5 names it.

### AS-4: the hand-off to MaNTA

**Built, the restart:** on the curved adaptive path the `.nc` carries
`background_mesh` (the refined background) and `opening_mesh_digest`; a run
whose `[initialguess] File` is such a file, with the same `[mesh]`, cuts its
domain from the file's background, takes the whole iterate and, at the
file's inputs, no Newton step, in generation 0, and adapts later from its own
opening mesh. A re-solve (`RunOptions::restartFrom`) resumes so and solves
once, without refining, as a resolve; one that cannot resume so is refused.
The exact restart takes a box's labels and the midplane gauge's knots
(`midplane_gauge_crossings`) from the file, exactly.

**Built, the adapter:** `MirrorCoupling.adapt()` and the model's `Adapt`;
`continue_to()` adapting at MaNTA's state before the first answer; `reset()`
back to the opening mesh; the model's `WriteRestart( equilibrium, path )`, the `.nc` at that
equilibrium's state as `<base>.restart.meq.nc`, and `[MEQEquilibrium]
RestartFile`, set by the mirror-physics driver, opening the session from it at
MaNTA's state
(`RunOptions::opening`, `content_unknowns` in the `.nc`), the band the state
served coming back with it (`inverse_band_*`), so the lines are the file's to
the bit on the default Newton-Krylov route too. The model's spec declares
`writesRestart`, without which MaNTA never calls `WriteRestart`, and is
named `MEQ`, which MaNTA lowercases into the file's name. In `PythonMantaAdapter`:
`test_the_first_solve_adapts_before_it_returns`,
`test_an_adapt_is_the_same_inputs_on_a_new_mesh_and_a_stale_response_is_refused`,
`test_an_adapt_at_or_below_the_target_returns_its_answer`,
`test_a_restart_from_meq_s_nc_resumes_on_the_adapted_mesh_in_no_newton_step`,
`test_a_restart_on_the_default_band_route_serves_the_session_s_band`,
`test_a_reset_run_repeats_its_adapts_to_the_bit`, and
`test_manta_adapts_and_restarts_through_the_model`, the last only where
MaNTA's module is on the path (`MEQ_MANTA_PYTHONPATH`). `RunSession`'s `anAdaptiveSessionResolvesAdaptsAndReopens` and
`PythonResolve`'s `test_an_adaptive_configuration_resolves_on_its_adapted_mesh`.

**MaNTA's half is built**: MaNTA's main from `960d615` (PR #117).
`Adapt` and `WriteRestart` are optional virtuals on `EquilibriumModel`,
offered only under MaNTA's `[configuration] AdaptEquilibrium = true`, which
is refused with no equilibrium model or beside a `FieldModel`. As built:
- **Only at a safe point**: an accepted step at an output time, and the
  start of a resumed steady slice.
- **An answer returned unchanged, or `None`, moves nothing**; a changed
  one is adopted at the same state, and the output cache, tier 1's reduced
  blocks, both `PhysicsDerivatives` records and the adjoint's blocks and
  cache are dropped. The solve cache is replaced, not dropped.
- **No Jacobian needs forcing out of the way.** SUNDIALS' Newton sets up
  its linear solver at the start of every nonlinear solve, so every steady
  slice begins with a fresh Jacobian; a time march calls `IDAReInit`, and
  IDA then builds one on its next step.
- **A throw out of `Adapt` ends a time march without `finishRun()`**: no
  restart file, no diagnostics. `MirrorCoupling.adapt()` raises only on a
  configuration with no `[adaptivity]`; an adapt that fails numerically is
  `Run::adapt()`'s `Failed`, the session as it was, and returns `answer`.
- **The adapts are logged and counted, not written to MaNTA's netCDF**
  (§2.3's item 3 waits on MaNTA's output rework); `coupling.adapts` is the
  record.

**Tests (red before):** in `PythonMantaAdapter`, a driven sequence (solve,
adapt, solve, then a response on the pre-adapt answer, refused); a second
run after `reset()` repeating the first, adapts included, to the bit under
`TraceSolverReproducible`; and a restart from the `.nc` written beside a
restart file after an adapt, which reopens on the adapted mesh and resolves
at the file's inputs in no Newton step (M-484); and, in `RunSession`,
`anAdaptiveSessionResolvesAdaptsAndReopens`, to the bit: a session
reopened on the adapted mesh, which the restart is the route to.

**Acceptance, coupled.** A GF1 transient at
`Target` 1e-4, adapting at output times:
- it reaches a steady state within `Target` of the same run on its final
  mesh held fixed;
- reported: the number of adapts; IDA's steps, error-test failures and
  Jacobian builds after each `IDAReInit`, against a no-adapt run on a fixed
  fine mesh; and the equilibrium-solve counts.

What MaNTA reports of these: the adapts, as `Equilibrium mesh adapts : N`
in its run summary; the steps per mesh generation, by differencing the
cumulative `Writing output at t ( N timesteps )` lines, since each adapt
follows its output line; the equilibrium-solve counts from a Python driver
(`getEquilibriumSolves()`, `getOutputEquilibriumSolves()`,
`getEquilibriumAdapts()`), not printed. **Error-test failures are not
reported at all** (MaNTA never calls `IDAGetNumErrTestFails`), and the
Jacobian builds only as run totals: both are requests to MaNTA before this
acceptance can be read.

That report is the measurement of whether repeated remeshing perturbs
MaNTA's convergence (§7, R2).

### AS-5: device routes

**Build:** L1 and L2 for an mhd box under `--device`, through `mfem::forall`
in a `*Device.cpp`; a rotating source refuses them by name; the session
keeps its Device refusal.

- **The estimator's host reads first.** Under a Device the solve leaves
  `q_h`, `ψ_h`, `ψ̂` and `ψ*` valid on the device, and `ResidualEstimator`'s
  host loops read their host copies: `debug` aborts there, inside
  `compute()`, and `cuda` reads copies that happen to be current (its cycle
  table matches the host's). `compute()` takes `HostRead()` of each first.
- **L1 and L2 on the cut elements, one kernel.** `meq::DeviceCutRoute`
  locates the solved state (K1 to K3) and a new kernel reads each listed
  element's rule: L2's `Σ w |det J| ( F/R + div q_h )²` over the inside and
  outside points, `ψ*` (degree `k + 1`) plus `I_r ψ_c` at each, and L1's
  `max |[F]|/( R |B| )` over the surface points, `B` from `q_h` plus the
  conductors' field. The elements K3 overflows and the host-classified ones
  keep the host path (`cutRuleAt()`), counted.
- **The conductors' field at L1's points.** CS-C's cache holds `ψ_c` at the
  potential dofs and the fixed rules' points and `q_c` at the flux nodes;
  the cut rule's surface points move with the state and are none of them.
  So the filaments' field is evaluated on the device: Carlson's `R_F` and
  `R_D` (`R_F( 0, k'², 1 )`, `R_D( 0, k'², 1 )`), unit-tested against
  Boost's `ellint_rf`/`ellint_rd` over the coils' arguments, near-singular
  ones included. A rectangle out of the mesh (`Model = "subtracted"`) is
  the same kernel summed over its Gauss panels, split at the field point as
  `crossSectionGradient()` splits them, the rule's abscissae uploaded;
  meshed coils need nothing.
- **Parallel width.**

  | loop | unit | count | cost per unit | memory |
  |---|---|---|---|---|
  | L1 and L2 | a cut element, one thread | `≈ 2L/h_L`: 10² to 10⁴ | its rule's points: `O( ( k + 2 )² )` inside and outside, `O( k + 2 )` on the surface; per point `ψ*` and `q_h` by the triangle basis and `F` by the source view | two doubles per element |
  | the conductors' field | a surface point, inside its element's thread | `( k + 2 )` per cut element | one `R_F` and one `R_D` per filament (20 on the shipped mirror), per Gauss point of a rectangle's up to four panels | the coil list and the Gauss table, uploaded once per mesh |

  The element's sums run in the host's point order in one thread, so its
  L2 reads the host's to round-off and L1, a maximum, is order-free.

**Tests (red before):**
- `DeviceParity`'s `theAdaptiveLabelTermsOnTheDeviceAreTheHosts`: the
  driver's adaptive `jump`-class mhd box (the CE-6 box, two cycles) prints
  the host's cycle table to every digit under `debug` and `cuda`, and the
  driver's count says the device route read the cut elements. Before, `debug`
  aborted in the estimator (M-686).
- `CutRouteParity`'s `theEstimatorsCutTermsAreTheHostLoopsElementByElement`:
  on one solved state of the `j = 0` box under the split, L1 and L2 per cut
  element from the kernel against the host loop, to 1e-10.
- `DeviceConductorsTests`: Carlson's integrals against Boost and the
  conductors' field against `meq::ConductorField`, to the bit on the host,
  through the kernel under `debug` and `cuda`.
- `DriverAcceptance`'s
  `theDriverRefusesAnAdaptiveBoxWhoseLabelTermsHaveNoDeviceRoute`, paired
  with the same file without `[adaptivity]` and under `--device cpu`.

## 7. Risks

**R1: the `VertexConePath` tie** (`TODO`, requested upstream; MEQ adopts
the fix on landing). Each adapt builds a new `Γ_h` and its paths. At a
vertex where `Γ_h` is symmetric about the fan's mean normal, rounding picks
the third of `n_keep` hits and the path tilts about 6° one way or the
other: on a projected field the warm start's band error at `k = 3` reads
3.02e-3 on one tilt and 4.73e-3 on its mirror image, and at a pole the path
can cross the axis (M-640). The solver's own boundary data take the same paths,
so the adapted answer moves with the tie by an amount not measured on a
solve; inside a session the jump MaNTA sees at an adapt then has a
rounding-decided part, and two states a rounding apart can adapt to
different meshes. AS-3
measures the solve's sensitivity (the answer with the tied vertex moved by
one ulp); the upstream fix makes the direction continuous in the geometry.

**R2: remeshing perturbs MaNTA's convergence.** An adapt is a jump in G of
the old mesh's error, about `Target` when triggered, and IDA pays for it in
its first steps after `IDAReInit`. MaNTA's own comment at its `IDAReInit`
(`Solver.cpp`, not a MEQ measurement) records a restart without consistent
algebraic derivatives paying ten error-test failures, which is why §2.3
asks for those derivatives. The hysteresis (`ρ < 1`), at most one adapt per
safe point, and the rebuild policy (no history) bound the count. A steady
solve ends only at a `( state, mesh )` pair with `E ≤ Target`; two adapts
at one steady state that do not settle are a defect, reported and not
looped. AS-4 measures all of it.

**R3: the estimate's bits.** Threaded PARDISO moves the solve's last bits
from run to run (M-620), so an `E` at the threshold can mark differently and
give another mesh. The answers then differ by up to `Target`, not by ulps.
A run that must repeat to the bit runs `TraceSolverReproducible` (M-612),
which is the session's existing rule. Every sum in the indicators uses fixed
chunks, and the marking breaks ties by element index.

**R4: no candidate tracks the labels.** That is M-641's failure repeated
with a new term. AS-1 judges it before anything is built on it, and the DWR
fallback is costed in §3.2.

**R5: costs growing at the labels.** Route A's moment points grow as knots²
per element holding a knot (M-635), and the refined label strip is where
knots 0 and 1 sit; the band is already the larger leg (M-647). AS-3
profiles both, and reads route A's open red, the inner label's response
through the chord interface (M-635), again on the adapted mesh, where the
chord's sagitta is smaller.

**R6: the hand-off to a coarser mesh.** A rebuild from the opening mesh is
coarser than the current one wherever a label has moved away.
`FieldTransfer` takes any mesh; the new `Γ_h` lies inside the old where `Γ`
is convex, as GF1's half disc is, and elsewhere the band continuation
covers the points between `Γ_h` and `Γ` (M-640) and an uncovered point
throws. AS-3 asserts that 0 points fall outside.

**R7: the reference.** AS-0's graded rungs do not reach 1e-5: the 2 mm rung
carries 3.5e-5 in the outer midplane field (M-682), so no label-line figure
below that is a measurement on `gf1-jump`.

## 8. Open questions for the user

None is left: each is decided or moot.

- **Q5. The label term is on by default**, the user's decision, at every
  target, with `[adaptivity] SessionMargin` configurable: it adds nothing
  where F is continuous (`AdaptiveLabelLines`).
- **Q6. The fallback** was the dual-weighted residual for the label slots
  (§3.2), had AS-1's candidates failed. **Moot**: the jump indicator is built
  and on by default.
- **Q7. The one-shot marking is off by default**, the user's decision, and
  stays available as `[adaptivity] OneShot`: on `gf1-jump` it costs 1.05 to
  1.86 times the loop's solve time for no accuracy (M-685).

## 9. What each stage changes

| stage | tests | docs | `TODO` |
|---|---|---|---|
| AS-0 | none: an instrument (`halfdisc.py` grading, `tools/adaptive-session/slots.py`) | `MEASUREMENTS.md` (the graded reference) | — |
| AS-1 | `MirrorBoxCutRule` (L1's closed form), `AdaptiveLabelLines` | `CLAUDE_DRIVER.md` (*The adaptive loop*), `docs/adaptivity.rst` | *Fix adaptivity on the mirror configuration*: the label half closed, or re-scoped to the DWR fallback |
| AS-2 | `AdaptiveTarget`, `ConfigTests` | `docs/configuration.rst` (`[adaptivity]`, `[accuracy]`) | — |
| AS-3 | `RunSession`, `PythonSession`, `AdaptiveTarget` (the session case), `SessionSmoothness` within a generation | `CLAUDE_DRIVER.md` (*The session*), `docs/adaptivity.rst` | the session's `[adaptivity]` refusal, removed |
| AS-4 | `PythonMantaAdapter` | `MANTA-EQUILIBRIUM-PLAN.md` (the adapter's contract), the MaNTA request | — |
| AS-5 | `DeviceParity` | `CLAUDE_DEVICE.md` | — |
