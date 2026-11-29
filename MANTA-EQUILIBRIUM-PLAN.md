# MEQ as MaNTA's equilibrium: tiers 0 and 1, and the response MEQ owes

**The goal.** MaNTA's transport solve takes its magnetic geometry from MEQ
in-process, through MaNTA's `EquilibriumModel` interface: a converged
equilibrium for each transport state (tier 0), and its **linearised response**
(tier 1), so that MaNTA's Newton carries the coupling exactly and its adjoint
can differentiate through the field. The response — `G'(p) dp` and its
transpose — is what this plan is mostly about: four derivatives MEQ does not
have today, each on its own feature branch.

**Where it comes from.** MaNTA's brief of 2026-11-06,
`MEQ-INTERFACE-BRIEF-FROM-MANTA.md` (inbox in the project root; its final
version, read at MaNTA `9f7aa12` for the C++ interface and `feat/field-python`
at `f38dc17`, `5b7e193` for the Python one, both on MaNTA's `main`). What it establishes is restated in §1, so this file stands
without it. The four MEQ-side findings in §2 were read from MEQ at `c5a1ecd`.

**What it supersedes.** `MANTA-COUPLING.md` describes MaNTA's tier 2 — MEQ's
trace unknowns inside MaNTA's DAE — and stays as the account of that tier. **Tier
2 does not fit a 2-D Grad–Shafranov solve as MaNTA built it**: its field blocks
are dense `nField × nField` (17 GB each at MEQ's 46,000 trace DOFs), and nothing
in MaNTA's plans makes them sparse. Tiers 0 and 1 need no unknowns in MaNTA's
vector. `PYTHON-PLAN.md`'s "no derivatives" scope is the tier-0 half of this
plan; its PY-6 (one process, one MKL, one SUNDIALS) is a prerequisite.

**It lives on feature branches, never main** until the user says a piece lands.
§6 lists them.

## 1. What MaNTA asks

MaNTA solves 1-D transport on a **fixed** grid in a label `x` it does not
interpret, HDG of degree `k`, `k+1` Chebyshev nodes per cell. The model sees:

| call | in | out |
|---|---|---|
| `Solve(states, points, weights, t, warm)` | the transport state at every basis node — `u`, `q` (a solved slope, not a derivative of `u_h`), stored `sigma`, `aux` — and quadrature weights | an opaque `Equilibrium`, a **self-contained snapshot**; throw on failure |
| `Geometry(g, e, points)` | an `Equilibrium`, label points (physics nodes; the output grid and face τ **include both domain ends**) | `g`, `nGeometry × nPoints`; slot order is a contract with the transport case |
| `applyResponse(dg, e, states, dp, …)` | a direction `dp` shaped like `states` | `dg = G'(p) dp` at the physics nodes |
| `applyResponseTranspose(dp, e, states, dg, …)` | `dg` | `dp = G'(p)^T dg` |
| `setTolerances(rtol·1e-3, atol·1e-3)`, `resetForRun()` | | converge to round-off; drop every cache |

The contract that matters most for this plan (brief §3.2):

* **Memoised byte for byte** on the state: any other state is a new `Solve`.
* **`Geometry` and `applyResponse` are called on an equilibrium that is not the
  latest**: MaNTA keeps the Jacobian build's `Equilibrium` while residuals solve
  newer ones. A snapshot that is a handle onto one live solver returns the wrong
  answer silently.
* **`G` must be smooth at the step MaNTA differences it at** and
  **deterministic** given the input and the warm start; a reused MaNTA solver
  is pinned bit-for-bit to a fresh one. **Smooth is a contract per format.** A
  difference at step `h` is good to a tolerance `t` of the derivative where
  the map's noise stays below `h |G′| t`. The noise is the solve's round-off
  carried to `G`: within `C κ ε |G|`, `ε` the format's unit round-off and `κ`
  the measured amplification from the solve's trace to `G` (§4.6). MaNTA's
  differenced defaults step at a relative `1e-8`, which needs double. In a
  format with unit round-off `ε` the step that balances truncation against
  that noise is about `√(κε)` — near `1e-3` in single — and the Jacobian it
  gives is correspondingly cruder. **The analytic response,
  `applyResponse` and `applyResponseTranspose` (tier 1, §3), has no step and
  holds in either format**; it is the route being built.
* MaNTA's defaults already difference `Solve` for both the response and its
  assembled transpose. **Tier 1 runs with no MEQ derivatives at all** once tier 0
  is smooth; MEQ's own response is the speed-up: on MaNTA's native model it cuts
  a transient's equilibrium solves from 1,006–1,215 (differenced) to 221–235, and
  `FieldCoupling = "auto"` keeps steady solves reduced only for a model that
  declares `EquilibriumResponse::Model`.

### 1.1 What MaNTA evolves: RoPP's transport equations

The coupled transport case evolves **conserved** quantities, because MaNTA has no
`n_s ∂_t T_s` form on its left-hand side, and in a time-dependent equilibrium
**`V'` sits inside them**. The equations are Abel et al., *Multiscale
gyrokinetics for rotating tokamak plasmas*, Rep. Prog. Phys. 76 (2013) 116201
(RoPP), §8, in the poloidal flux `ψ` with `V' = dV/dψ` and `∂_t` at fixed `ψ`:

| RoPP | conserved variable | flux function MEQ's source needs |
|---|---|---|
| (166) particles | `Ñ_s = V' ⟨n_s⟩` | `N_s`, the Boltzmann prefactor: `N_s = ⟨n_s⟩ / ⟨exp(m_s ω² R²/2T_s − Z_s e φ₀/T_s)⟩` (172), with `φ₀` from quasineutrality (97) |
| (194) energy | `W_s = (3/2) V' ⟨n_s⟩ T_s` | `T_s = (2/3) W_s / Ñ_s` — **`V'` cancels; node-local** |
| (179) angular momentum | `L = V' J ω`, `J = Σ_s m_s ⟨n_s R²⟩` (180) | `ω = L / (V' J)` |
| (143) the field | `q(ψ)`: **fixed first**, given once per run; later evolved by (143) | `I(ψ)` from `q = V' I ⟨R⁻²⟩ / 4π²` (142) |

and `ψ(R, z)` follows **instantaneously** from the generalised Grad–Shafranov
equation (RoPP (136), MEQ's `RotatingSource`) — RoPP §7.3's closing sentence. So
the equilibrium is an instantaneous function of the transport state, which is
exactly tiers 0 and 1; nothing needs MaNTA's tier 2.

**Three consequences shape this plan.**

1. **Only `T_s` is a pointwise map of MaNTA's state.** `N_s`, `ω` and `I` are
   defined through flux-surface integrals of **MEQ's own solution** — `V'`,
   `⟨exp(…)⟩` with MEQ's `φ₀`, `⟨n_s R²⟩`, `⟨R⁻²⟩`. MEQ cannot be handed tables;
   it must find the flux functions that reproduce MaNTA's contents. That is a
   **content-driven equilibrium** (§4.8), the generalisation of MEQ's q-driven
   solve (ROADMAP item 10), which already finds `I` from `q` through `V'⟨R⁻²⟩`.
2. **The conserved contents enter only as right-hand sides.** With the flux
   functions' knots as border unknowns and "MEQ's content = MaNTA's content" as
   border rows, MaNTA's state appears in `R(x; p) = 0` linearly, in the rows'
   right-hand sides — and in `T_s`'s table. `∂R/∂p` is then trivial for the
   contents; the work moves into the rows' derivative in `ψ`, which is the
   shape derivative of §4.5 applied to content integrals.
3. **The energy equation needs the geometry's time derivative — only there.**
   The fluxes do not: in RoPP's evaluated forms (170), (196) the `n ∂_tψ` of
   (167) has cancelled against the inductive `E×B` drift. At `ω = 0` the one
   term is the compressional heating (200), in `ρ`
   `V'_ρ P_comp = −(2/3) W_s ∂_t ln V'_ρ` with `ψ_ax` held (the write-up's
   (ρ30)); with rotation, the potential-energy exchange (201)–(203) adds more. At tiers 0/1 the geometry is `G(p(t), t)`, so
   **`ġ = G'(p) ṗ + ∂_t G` — MEQ's own response along MaNTA's `ṗ`.** The response
   is therefore not only a speed-up: it is how these terms can be computed at
   all without differencing in time. MaNTA hands a model no `ṗ` and a case no
   geometry time derivative today (its time-derivative-sources spec has that
   phase unbuilt): **a request to MaNTA**, §5 D7.

## 2. What MEQ has on `main`

1. **Re-solves.** `meq.Equilibrium.solve()` (PY-3, `Equilibrium::solve` in
   `python/_meq.cpp`) writes a private restart `.nc` and builds a **new
   `meq::Run`** — config, mesh, forms, ψ_c unless `CacheFile` — then swaps it in
   on success. Transactional, but a whole setup per `Solve`: `meq::Run` runs
   each phase once. The q-driven loop (`Run::Impl::solve()` through
   `meq::SafetyFactorEquilibrium`) is the precedent for one live
   `GradShafranovSolver` swapping a profile (`setGGPrime`) and re-solving warm,
   but it is not transactional. Every solve builds its own trace solver, so the
   trace's symbolic analysis lives one solve
   (`NewtonConvergence`'s `theSymbolicAnalysisIsReusedAcrossNewtonSteps`
   asserts one analysis per solve).
2. **The linear solve.** The bordered Newton (`solveWithNormalisation()`)
   eliminates the border — ψ_ax, ψ_bnd, the X-point, the current scale, DtN
   modes, gauge knots, free coil currents — against **one** trace
   factorisation, pushing the residual and every border column through one
   blocked `DarcyNPCSolver::ArrayMult`; that trace solver is a local of the
   solve. **The retained linearisation is on `main`**: `linearise()`,
   `solveLinearised()`, `linearisedTangent()` (§4.3). There is **no transpose
   solve**; MFEM's `DarcyNPCSolver` has `Mult`/`ArrayMult` only. The field
   Jacobian and the border columns are each checked against differences
   (`NewtonConvergence`, `HighBetaConvergence`, `FreeBoundaryCoupling`,
   `RotatingMirror`), and the retained bordered tangent against two converged
   solves (`LinearisedSolve`, M-375).
3. **Profiles → source.** Tables are `SplineProfile` Hermite cubics, continued
   past their ends and tapered flat (M-360); the q-driven loop's `g g′` is an
   `EndPieceSplineProfile`, continued by its end pieces. Every abscissa map
   (`profileFromTable()`) is **linear in the knot values and slopes**.
   `RotatingSource`'s `F` is linear in the density and `GGPrime` tables at two
   species and fixed `T_s, ω`; nonlinear in `T_s` (inside the exponent and φ₀),
   in `ω` (as `ω²`), and in the densities from three species (φ₀ by root find).
   The analytic Jacobian differentiates `F` in ψ through
   `prime()`/`doublePrime()`. **`main` has no dF/d(table)**
   (§4.2, `manta/table-derivative`); the precedent is the midplane-gauge knot
   columns (`setMidplaneGaugeKnots()`), which are exactly dR/d(knot) for a
   spline table, with `NormalisedSource::crossingDerivatives()` on the source
   side.
4. **Geometry.** Extraction (`extractFluxSurfaces()`) roots the continuous
   `ψ̃` along fixed rays from the located axis (M-364, M-365), averages by a
   periodic trapezoid, and returns the family (`FluxSurfaceFamily`), an
   MFEM-free **value type**, ~55 KB at the defaults, which `GeometryCache` keys
   on the ψ vector by `memcmp`. It refuses labels outside
   `[innerCut, outerCut]`. **No shape derivative exists** (§4.5).

## 3. The map, and its derivative

With `p` MaNTA's nodal state — `Ñ_s`, `W_s`, `L`, `q` and their slopes — the
map `G` is a chain:

```
p  --Π-->  (T, C)   T: the T_s tables, (2/3) W_s/Ñ_s at the nodes        pointwise
                    C: the contents Ñ_s, L, q as row right-hand sides      linear
(T, C) -->  x       the converged bordered state: ψ fields, the labels,
                    and the knots of N_s, ω, I as border unknowns         R(x; T) = B C
x  --E-->  family  --I-->  g   (extraction, then interpolation at the label points)
```

so, with `J = ∂R/∂x` the bordered Newton matrix at the converged state (the
content rows and knot columns included),

```
G'  dp  =  I' E'  J^{-1} ( B Π_C' dp − ∂R/∂T · Π_T' dp )
G'^T dg =  Π'^T ( B^T z − (∂R/∂T)^T z ),     J^T z = E'^T I'^T dg
```

Each factor is one piece of work:

| | what | exists? | branch |
|---|---|---|---|
| `Π`, `Π'` | MaNTA rows → `T_s` knots and content right-hand sides, and its derivative | node-local; `Π_T'` a 2×2 per species per node (§4.7) | `manta/adapter` |
| content rows, knot columns | MEQ's `V'⟨n_s⟩`, `V'Jω`, `V'⟨R⁻²⟩I` against MaNTA's, with `N_s`, `ω`, `I` knots as border unknowns | **no**; the q-driven solve does `I` by an outer loop, the midplane gauge has knot columns | `manta/content-solve` (§4.8) |
| `∂R/∂T` | the residual's derivative in the table entries (values, slopes) — for `T_s`, and as the knot columns of §4.8 | **yes**, on `manta/table-derivative` (§4.2) | `manta/table-derivative` |
| `J^{-1}` | the bordered solve, caller RHS, at a **retained** linearisation | pieces only | `manta/linearised-solve` |
| `E'` | directional derivative of the extraction — of one continuous in the state (§4.5) | **no** | `manta/shape-derivative` |
| `I'` | interpolation in the label | **not linear today**: the family's monotone cubic (`meq::monotoneCubicAt()`) takes harmonic-mean slopes, nonlinear in the values and kinked where a secant changes sign, so a session extracts at MaNTA's fixed label points (`I` the identity) or interpolates linearly | `manta/shape-derivative` |
| `J^{-T}` | the transposed bordered solve | **no**, and not in MFEM | §4.4 |

`(∂R/∂T)^T`, `E'^T` and `I'^T` are sparse — each node or quadrature point
touches one element's DOFs and a few knots — so their transposes are scatters
written alongside the forward ones and checked by the dot-product test.
**`J^{-T}` is the only hard transpose**, and §4.4 defers it.

### Why the labels are in `J`

MaNTA's `x` is a label (`psi_n` or `sqrt_psi_n`), so a geometry value at fixed
`x` moves with ψ_ax and ψ_bnd as well as with the field. The border unknowns
must be in the linearisation and in `E'`: the level is
`c = ψ_ax − Ψ_N(ψ_ax − ψ_bnd)`, so `δc = (1−Ψ_N) δψ_ax + Ψ_N δψ_bnd`. The
bordered solve already carries them; the response just keeps them.

## 4. Design, piece by piece

### 4.1 `manta/session` — one live run, re-solved in memory (tier 0's cost) — built

**As built**: `int Run::resolve( ProfileTables, shared_ptr<EquilibriumSnapshot
const> warm = nullptr )` and `shared_ptr<EquilibriumSnapshot const>
Run::snapshot()`, a fourth phase of `meq::Run` and not a binding over the
solver (the PYTHON-PLAN rule: a front end, not a second driver). The tables
replace the slots they name through `buildSources()` — the factories and
refusals `configure()` uses, factored out so the two cannot drift — and the run
solves again through the whole solve phase (ladder, retry rung, support
sweeps), warm from `warm` or from its own state: the `.nc` restart's fields,
seeded in `makeSolverBody` ahead of every other start. Mesh, spaces, `ψ_c`
(adopted from the last solver) and the configuration survive.

**The answer is a function of `( tables, warm )` and of nothing the run
holds** — MaNTA's determinism contract (a reused model pinned bit-for-bit to a
fresh one) — **and as much as that allows persists.** Measured (M-SESSION-5):
a solver's construction costs nothing; what a fresh one pays is `buildForms()`
and the trace analysis, 10–20% of a solve. What a solve leaves for the next —
the located axis (which seeds the next axis search and moves the answer by
4.7e-14 when kept), the plasma fill's seed and mask, the current scale, the
X-point — is history, and is reset (`resetSolveHistory()`). So from the second
resolve on the first solver is the **spare**, the previous state's solver,
re-bound to the new sources by `replaceSource()`, reset, re-seeded, with
PARDISO's analysis kept: a fresh solver to the bit (`SolverReuse`,
`RunSession`). Two solvers, because the current one is what a failed resolve
is restored to. **Not persisted, as choices for the user**: UMFPACK's analysis
(its symbolic step reads the values, so keeping it would tie an answer to an
earlier Jacobian), and a run with an X-point unknown (no reseed for it yet).
A 0.1% `Omega` step on `rotating-normalised` resolves in 0.25–0.30 s against
PY-3's 0.44–0.48 s (→ M-SESSION-3). **Transactional** by swapping
every member the solve phase assigns aside (`SolvedState`) and back on failure.
Refused with the run untouched: `[adaptivity]`, an `R_midplane` table (a
crossing held for one solve and iterated across solves, PY-2b), the midplane
gauge (DM3), `[inverse]` (shared coil set), a Device (D5). **A box mirror
resolves** (§8.4, MC-0): its two labels are border unknowns of the one
Newton, started at the snapshot's `ψ_inner` and `ψ_bnd` exactly. The input is
`meq::SessionInput` — tables by slot, and each species' content as `f_s` plus
analytic Maxwellians (DM3), the isotropic case resolving to the same bits as
its tables and the rest refused by name until the source reads it.

**The snapshot** (`meq::EquilibriumSnapshot`, MFEM-free, a value): session
id and sequence, the tables it was solved at, `( q, ψ, ψ̂ )`, the exterior
coefficients, `ψ_ax`, `ψ_bnd` and whether it is an unknown, the located axis,
the X-point, the `I_p` scale, the free currents, the q-driven loop's `g²`
at its knots, the Newton count, the inputs' fingerprint (so a resolve at the
inputs it answers takes no step, M-480's rule), and the family at
`[output]`'s options (`snapshot()` extracts it once per state). It carries no
closed-surface extraction decisions, and none is carried from one snapshot to
the next: that geometry is a function of the tables alone (§4.5). **Beside a
box** it carries `ψ_inner` with the electrode's point, the midplane gauge's
knots where the run is in that gauge, and the open field lines at the
session's frozen `meq::MirrorDecisions` — the lines at the `ψ_N` MaNTA asks
for, the node count and the band's counts (§8.4, MC-1). §4.3 needs from it the state, the border
values and the tables, all of which are there.

**Acceptance, met** (`RunSession`, M-SESSION-3): an unchanged resolve is the
answer in zero Newton steps and the same bits; a changed table resolves warm to
the cold solve of the same tables, 1.5e-14 of the state apart in 4 steps
against 6; a resolve is the file restart of the same tables **to the bit**; a
failed resolve leaves the restart file byte for byte as it was (mutation:
dropping the solver from `SolvedState` is caught); the same tables from the
same warm start give the same bits whatever the run held between.

### 4.2 `manta/table-derivative` — `∂R/∂T`

**Built.** Three layers, each linear map tested on its own and the
composition against the assembled residual (→ **M-TABLEDERIV-1**).

* **Profiles** (MFEM-free). A table is a `SplineProfile`, told apart by
  identity, its entries laid out `2i` = knot `i`'s value, `2i + 1` its slope
  (`entries()`, `withEntries()`, `entryCount()`).
  `Profile::tableWeights(x, table, valueScale, slopeScale, out)` gives
  `d(value)/d(entry)` and `d(prime)/d(entry)` at `x`, the continuation past
  an end included. `EndPieceSplineProfile`, the q-driven loop's `g g′`, has
  its own: its end pieces past either end knot and its tangent line past the
  right limit, as it evaluates them, and its `withEntries()` returns an
  end-piece profile with the same limit. Every wrapper carries the weights
  on: `ScaledProfile`, `FluxTableProfile` (a table in
  `psi`, span factors), `CompositeProfile` (outer only), the neutralising
  density's combination. `Profile::tables()` lists what a profile reads.
  `tableEntryMap(ProfileTable)` is `profileFromTable()`'s re-knotting as a
  sparse linear map from the table's entries to the `SplineProfile`'s, with
  `apply`/`applyTranspose`: identity for `Psi`, `psi`, `R_midplane`;
  reversal and slope sign for `psi_n`; for `sqrt_psi_n` the slope over
  `−2x`, the axis slope a combination of the first interval, the
  continuation knot of the axis knot. The axis slope of a table reaching
  `x = 0` maps to nothing (the table must hold it at zero).
* **Sources** (MFEM-free). `Source::tableDerivatives(R, z, ψ, tables, out)`
  — `dF/d(entry)` for every entry of every table in the list `F` reads at the
  point, zero outside the support; `Source::profileTables()` lists them.
  `F` reads each profile's value and slope only, so a source supplies
  `dF/d(value)`, `dF/d(slope)` per profile and `appendTableDerivatives()`
  contracts them with the weights. **No `g″` slot**: `doublePrime()` enters
  `dFdPsi()` only, so it is not in `∂R/∂T`; it would be in `∂J/∂T`, which
  nothing here needs. Implemented for `MHDSource`, `NormalisedMHDSource` (so
  the q-driven solve's `gg′` table, which `setGGPrime()` replaces),
  `RotatingSource`, `NormalisedRotatingSource` and the coil wrapper.
  **`RotatingSource::profileDerivatives(R, ψ)` is forward-mode automatic
  differentiation (Eigen's `AutoDiffScalar`, 34 tangents) of the same code
  `f()` runs**: the closures and `pressureFrom()` are templates on the
  scalar, instantiated on `double` for `f()`/`dFdPsi()`; the root find stays
  in `double` and its root's tangent is implicit through (97), the root
  itself untouched. No hand-derived second expression of `F`.
* **The solver.** `applyTableDerivative(state, tables, directions, out)` —
  blocked: one state-sized `(∂R/∂T) d` per direction, the directions over
  the tables' entries end to end (`tableEntryOffsets()`), in one element
  loop; `applyTableDerivativeTranspose(state, tables, w, out)` — the same
  integrand gathered, reduced over elements in element order so the bits do
  not depend on the thread count; `evaluateResidual(state, out)` — the NPC
  residual at the source as it stands, the control. The domain loop is
  `addSourceColumns()`, which the bordered gauge's knot columns now share.
  Only the potential block is non-zero.

**At fixed labels.** `∂R/∂T` is at the source's labels and scale as they
stand (the converged ones after `solve()`). For a `psi` table read by a
normalised source the labels' own columns are the solver's; nothing new is
needed there.

**Refused**: the cut rule (`GradShafranovSolver::setCutPlasmaEdge()`,
EDGE-NEWTON-PLAN.md; the driver reaches it at CE-5): on a
cut element the residual integrates the plasma on the cut's own inside rule,
and `addSourceColumns()` refuses a consumer with no `CutReading` rather than
integrate the fixed rule's plasma beside it. Supporting it is the forward
apply's `CutReading` — `tableDerivatives()` at the inside rule's points with
the support's gate off, zero outside, and no edge term, since at a fixed state
the edge `ψ_h = ψ_bnd` does not move with a table — plus an ungated
`tableDerivatives()` on every source and the transpose's own element loop
reading the inside rule. Not built: no run through the driver, and so no
session, is on the cut rule yet. `setTauFollowsReaction()` (the face term would need
`∂(dF/dψ)/∂T`, which nothing assembles — `addReactionFaceColumns()` takes the
same integrand for the forward action, but the transpose has no gather yet),
and an `Anisotropy` beside the source (a law held apart from it that may read
the same species). `R_midplane` tables are host-only and held across solves;
`CompositeProfile` refuses a derivative in its inner map.

**The support and the table's end** (→ **M-TABLEDERIV-2**). At a fixed
state neither moves with a table, so `∂R/∂T` is exact with either. In the
state the gate is a step on every entry `F` reads at the edge, each
quadrature point crossing `Psi = 0` adding its share (12 points take an edge
slope's column 2.4× past its smooth change); on a fixed boundary at `n = 8` the
least positive `Psi` is 2.4e-4, so MaNTA's 1e-8 steps cross nothing, while a
cut support always has a point close. Past a table's end the table continues
from its end value and slope, tapering flat over a tenth of its span
(→ **[M-360](MEASUREMENTS.md#m-360)**), so the end slope's weight is
continuous across the end and the columns move smoothly through it.

**The tangent, and how it converges** (→ **[M-373](MEASUREMENTS.md#m-373)**,
**[M-374](MEASUREMENTS.md#m-374)**, **[M-360](MEASUREMENTS.md#m-360)**; the
functions below are on `main`).
`assembleSourceDerivative(state, dFdp, out)` is `∂R/∂p` for any parameter `F`
reads. `solveTangent(state, dRdp, boundaryDerivative, out)` is
`δx = −J⁻¹ ∂R/∂p` at a converged state **without a border**. It builds a fresh
NPC operator and factorisation per call, lifts the datum's derivative onto
the Dirichlet trace dofs (Newton's step is zero there), and refuses a
normalised source. The bordered, retained version is §4.3's.
`reconstructPotential(state, into)` is `ψ*` of any state. Discretise then
differentiate converges as Brezzi–Rappaz–Raviart predicts on a smooth
nonlinear closed form: `k + 1` in `ψ` and `q` and `k + 2` in `ψ*`, in L2 and
L∞, `k = 1…4`, at 0.4–1.6× `ψ`'s own error. Where `∂F/∂ψ` jumps (a table
clamped inside the domain) the solution keeps its rate and the tangent drops
to ~1.5. The taper makes `∂F/∂ψ` continuous and gives back part of that —
a third of the clamp's error at `k = 3` — and only a linear continuation all
of it, which a shipped machine case does not survive (M-360). Near a
fold the error grows as `1/σ`. So a table that ends inside the plasma is the
one thing in this list that costs the response its order; D1's tables in `ρ`
over `[0, 1]` on a fixed boundary end at the axis and at `Γ`, not inside.

Acceptance, met: every column against a central (Richardson) difference of
the assembled residual in that entry — 2.0e-08 worst over a fixed-boundary
solve with no border and four bordered ones, the q-driven `g g′`'s end pieces
among them; the transpose by
`⟨(∂R/∂T)δT, v⟩ = ⟨δT, (∂R/∂T)^T v⟩` to 2e-16.

### 4.3 `manta/linearised-solve` — `J^{-1}` at a retained linearisation

**The problem the brief makes sharp**: MaNTA asks for the response at the
Jacobian build's equilibrium while newer equilibria are being solved. MFEM's
hybridization keeps element-local factorisations as mutable state, and any
residual evaluation between `NPCGradient()` and its solves invalidates them
(CLAUDE.md, Traps). So the linearisation needs **its own** solver.

**The solver's half is on `main`** (→ **M-373** to **M-376**, **M-378**;
`tests/convergence/LinearisedSolve.cpp`, `TangentConvergence.cpp`).
`GradShafranovSolver::linearise(state)` assembles and factorises the bordered
Newton matrix at a state and keeps it; `solveLinearised(b, g)` solves
`[J C; B D][dx; ds] = [b; g]` on it by the Schur complement, refined against
the applied `J` (M-378); `linearisedTangent()` is the bordered tangent in a
parameter, a Dirichlet datum's derivative lifted, and `solveTangent()` the
unbordered one; `linearisedInverseNorm()` estimates `1/σ_min` by inverse
iteration on the same factorisation (M-376). The borders are ψ_ax (the located
axis's exact row, its position term included), ψ_bnd where it is an unknown,
the X-point and the exterior modes; `linearisedLayout()` says which `ds` is
which. Refused: a prescribed current, the free circuit currents, an inverse
solve, the bordered midplane gauge, a reaction-following `τ` and an
anisotropy. Anything that evaluates the residual or takes a gradient on that
solver bumps a generation, and `solveLinearised()` refuses a stale
linearisation rather than answering from it. The tangent converges at ψ's own
rates (M-373, M-375), and towards a fold its error grows as `1/σ` (M-374).

**What remains for this branch is the session's half, and none of it is
built:**

* the session's **linearisation solver**, on the session's mesh and spaces,
  that `linearise()` is called on and no Newton touches — the session's own
  solves would invalidate it;
* `Run::linearise(snapshot)`: the snapshot's state loaded into it and
  linearised, keyed to the snapshot's identity, so a request on another
  snapshot re-linearises (one numeric factorisation, a Newton step's cost).
  It is at the snapshot, where the Newton's last factorisation belongs to the
  second-to-last iterate;
* **batched directions**: `solveLinearised()` takes one per call, and §4.4's
  assembled transpose wants `ArrayMult` over a fixed blocking, so a column's
  bits do not depend on its batch;
* the composed acceptance: `dx` for `b = −(∂R/∂T) δT` (§4.2) against a
  central difference of two converged session solves in `δT`, to the solve's
  convergence error over the step.

The branch carries no code of its own: it is `manta/table-derivative` and
`manta/session` merged, the base those four build on.

### 4.4 `J^{-T}` — deferred, with a route that needs none

**MaNTA's default transpose assembles `G'` column by column through
`applyResponse`** and keeps it on the `Equilibrium`. With MEQ's response that
is `(3 nVars + nAux) N(k+1)` *back-solves*, not equilibrium solves — and the
columns for rows MEQ never reads (`sigma`, unused `aux`) are zero without a
solve. At 2 species × (n, T) on 32 cells at `k = 3`, 512 read columns, batched
through `ArrayMult`: seconds, once per equilibrium. **That serves steady-state
adjoints with no transpose solve.** An exact `applyResponseTranspose` needs
`J^{-T}`: transposed element-local solves and reduce/recover with the roles
swapped in `DarcyHybridization` — an upstream request to MFEM HDG dev — plus
the transposed border corner. Only gradients through transients need it.
Requested when tier 1's forward response is measured, not before.

### 4.5 `manta/shape-derivative` — an extraction continuous in the state, then `E'`

**What makes `G` jump is measured** (→ M-364, `SessionJumps` and
`SessionSmoothness`'s decision report): **a flux-surface node crossing an
element face.** The extraction roots `ψ*` along fixed rays from the axis and
weights each node by `1/(R|q*|)`; both fields are element-wise polynomials, so
when a node's root slides across a face it lands on the neighbour's polynomial,
and its position (by the `ψ*` jump over `|∇ψ|`) and its weight (by the `q*`
jump) change discontinuously. Every jump above the noise in the scans coincides
with a node of that surface changing element at that step, or is the echo of
one at the next; in no scan did the axis element, a band face or a
band mask change, and the ray Newton's stopping test, which changes iteration
counts at dozens of nodes, makes no jump above the noise. Per crossing the
jump falls with the mesh — about `h^{3.4}` at `k = 2`, the `q*` jump — while
crossings come faster as `1/h`.

**THE FIX IS SELF-CONSISTENT, NOT FROZEN.** Nothing about one equilibrium's
extraction is carried to the next: the geometry is a function of the solved
state, and so of the tables, whatever warm start reached it. Which
continuous extraction was the user's choice (§5, D9: A). The candidates, as
they were costed against M-364:

| | `G` | band, axis, `ψ_bnd` | accuracy | cost to run | cost to build | `E'` |
|---|---|---|---|---|---|---|
| **A. A continuous reconstruction**: `ψ*` and `q*` averaged into `H¹` (nodal averaging, MFEM's `ProjectDiscCoefficient`, or a mass-matrix projection), and the existing rays run on it | **continuous**; a kink where a node crosses a face (`∇ψ̃` jumps), so a straddled difference is off by the kink, bounded and ~`1/N_θ` of the gradient jump | the band's nearest-face choice still switches between faces, so the extension must be blended across neighbouring faces; the axis as the root of the continuous `q̃` | the averaging moves a value by at most the face jumps, which are the fields' own orders (`k+2`, `k+1`); every extraction output moves at the discretisation level | one projection per state, linear and `O(dofs)`; extraction unchanged | small: two `H¹` fields after `postProcess()` and `ContourTracer( ψ̃, q̃ )`, which exists; the band blend is the larger part | the old ray-root formula on `ψ̃`, `q̃`, composed with the averaging (linear) and `Reconstruct` |
| **B. The trace `ψ̂`** | **still jumps**: `ψ̂` is per face and broken at vertices, so a level-set point jumps as it passes one; and there is no single-valued flux on the skeleton but the normal `q̂·n`, so the weight comes from `q_h` again | — | the curve between face points is interpolated, losing order | — | — | — **Not a fix; recorded so it is not re-proposed** |
| **C. Per-element level-set integrals** (the coarea formula on the broken field): `V′ = Σ_e ∫_{ψ*_e = c, x∈e} 2πR dl/|∇ψ*_e|`, every element's own arc, no choice at all — `V′(c)` is then `d/dc` of the volume `∫_{ψ*>c} 2πR dA`, which is continuous in the state | **continuous**; a kink only where an arc's end passes a mesh vertex | the band integrated per nearest-face region, whose boundaries are fixed geometry, keeps it continuous but needs arcs clipped at those boundaries; the axis potential as `max ψ*`, which is continuous | `k+1` from the weight, as now; Gauss on each smooth arc piece is not floored by the DG jump the periodic trapezoid meets (IN-1's 1.2e-9) | arcs in the ~`perimeter/h` crossed elements, comparable to the rays | the largest: a new extraction (edge roots, arc parametrisation, several arcs or a tangency in one element, band regions) on triangles, where MFEM's cut rules do not go (`CLAUDE_DECLINED.md`, *Cut quadrature*); `R(θ)`, `z(θ)` for the file still from rays | per-element: interior terms plus face-end terms; its transpose a scatter |
| **D. Accept it as discretisation error** | **jumps**, by a per-crossing amount converging at about `h^{3.4}` (`k = 2`) | unchanged | unchanged | a straddled column's median error at 1e-4 needs about five more uniform levels on TCV at `k = 2` (×700 elements) or two to three at `k = 3` (×20–60), while the straddle rate doubles each level and the worst crossing is 10–60× the median | none | — |
| **E. A smooth partition of unity across faces**: each point's value a blend of the neighbouring elements' polynomials (extended) with weights smooth in the distance to their faces | **smooth**, no kinks | as A, the band blended the same way; axis as the root of the blended `q` | the blend differs from either side by the jump; its gradient carries jump/width | 2–6 element evaluations near a face or vertex | moderate; only worth it if a kink matters, which a bounded difference error says it does not | the blend's derivative, linear |

**Two measures, and they are different.** MEQ owes `G` to about 1e-6, no
better. Every jump measured is at or below that on a mesh good to 1e-6 — the
box's 1.3e-5 is on a 768-element `k = 2` mesh that is not, and TCV's are
1e-8 and below — so as an *accuracy* the jumps are already paid for. They
matter only because MaNTA's difference divides them by its 1.5e-8 step. So
each candidate is read twice:

| | `G`'s accuracy against 1e-6 | what a 1.5e-8 difference amplifies |
|---|---|---|
| now | at the field's `k+1`; the jumps sit inside it | jumps: a straddled column off by 0.07–160× its derivative (median, M-364), worst 4–6000× |
| A | unchanged in order; values move by at most the face jumps (≤ 5e-8 on TCV), inside 1e-6 | kinks only: the straddled column off by the kink in `G'`, estimated at the `q*` jump (1e-4 relative, M-308b) over `N_θ = 128`, ~1e-6 of the derivative — **an estimate, not measured** |
| B | worse (interpolated between face points) | jumps at vertex passages; not a fix |
| C | `k+1`, as now | kinks at vertex passages, of the same estimated size as A's |
| D | unchanged | jumps, falling `h^{3.4}`; on TCV at `k = 3` still a median 0.07 and a worst 3.8 of the derivative |
| E | the blend moves values by the jump and gradients by jump/width, both inside 1e-6 | nothing: `G` smooth |

A crossing's straddle rate per MaNTA column, at its 1.5e-8 step, all 24
surfaces read and `Omega` moved, is 4e-4 to 1.3e-3 per column on these meshes:
at that rate, of 512 read columns (§4.4), a third to a half of all Jacobian
builds would carry one column wrong by O(0.1)–O(1000). The same mechanism is M-308b's step in the q-driven map; a
continuous extraction removes that too.

**Candidate A holds up** (→ M-365, measured on a prototype at
`aa5adcb`). The user asked that the continuous field use the trace `ψ̂` as
well as `ψ*` and `q*`; what is built:

* **`ψ̃` ∈ H¹ of degree `k+2`, the moment interpolant.** Vertex values are the
  mean of `ψ*` over the elements there. On each interior edge the `P_k` moments
  equal `ψ̂`'s — exactly the `k+1` edge dofs a degree-`k+2` edge has beside its
  two vertices, which is why the degree is one above `ψ*`'s: `ψ̃`'s trace then
  projects onto `ψ̂`, the HDG solve's single-valued face unknown, and on no
  lower degree can every interior edge carry all of `ψ̂`. On boundary edges
  `ψ*`'s own trace (one side, so no choice; on `Γ_h` the trace unknown is a
  pinned zero, not `ψ̂`). In each cell `ψ*`'s `P_{k−1}` moments, which is the
  interior dofs' count. Unisolvent, reproduces `P_{k+2}`, and continuous by
  construction; every choice is a mean or a moment, none a side.
* **`q̃` ∈ [H¹]² of `q*`'s degree `k+1`**, the same interpolant: vertex means,
  edge `P_{k−1}` moments of the two sides' mean trace, cell `P_{k−2}` moments.
  The weight needs a continuous flux as much as the root needs a continuous
  potential; `∇ψ̃` is not one (its normal component jumps).

Measured on M-364's cases: a 1.5e-8 central difference straddling a
bisected crossing is off by 2e-6 to 2.5e-5 of the derivative, the noise floor
there, where the shipped extraction is off by 7e-3 to 690; `G` by A and by the
shipped extraction differ by less than either differs from a finer mesh, and
A's error against that mesh matches the shipped one's within 1.4×. **So A's
kink is below what a 1.5e-8 difference can see, and E's smoothness buys
nothing measurable**: A over E. `ψ̂` against the control that takes the edges
from `ψ*`'s mean trace: the same `G` to the digits that matter.

**The production form, built** (→ M-367):

1. `src/meq/ContinuousField.{hpp,cpp}`: the moment interpolant and the two
   fields. `GradShafranovSolver::continuousPotential()` and
   `continuousFlux()` build them on first use after `postProcess()` and hold
   them until the next solve or post-processing. Vertices, then edges, then
   cells, each dof written by one entity and the vertex means summed in
   element order, so the threaded build is the serial one bit for bit.
2. `Potential::Continuous` is `ContourTracer`'s default and the only pair a
   run extracts with — `_surfaces.nc`, the q-driven loop (M-308b's step is a
   face crossing, which no longer moves its map) and the session.
   `PostProcessed` and `Raw` stay as the controls `FluxSurfaceConvergence`
   pairs.
3. **The axis and level stay the solve's located axis.** `q̃`'s root, with
   `ψ̃` there, moves the labels by the axis's own error and buys no
   smoothness on the measured cases (M-366): no axis element changes
   along any scan.
4. The band's nearest-face choice is left unblended; `SessionJumps` is the
   by-hand study that would catch it switching.
5. The regression values that moved are re-measured in M-367.
   `SessionSmoothness` is green: across the bisected crossing `G` moves by
   2.4e-14 where it moved 4.65e-7.
6. `Run::familyFrom()` is gone.
7. `E'` follows: `δψ̃` is the same interpolant of `δψ*` (`Reconstruct`,
   linear) and `δψ̂` (part of the state), so the ray-root formula applies with
   `ψ̃`, `q̃` and their exact gradients.

**Differentiate the algorithm that ships, not the continuum formula** — that
stands, whichever row is chosen. The node positions come from roots of the
potential while `|∇ψ|` comes from the flux, so the continuum shape derivative is
not the derivative of what MEQ computes; `E'` is the discrete one, built after
the choice, and the ray Newton (or the arc root) runs to round-off so that its
stopping test is not in `G`.

**The ends.** Axis limits from the axis Hessian (`axisShapeFromHessian`):
`V' → 4π² R_ax / √det H`, `⟨R⁻²⟩ → R_ax⁻²`, `⟨|∇ψ|⟩ ~ √Ψ_N → 0`,
`⟨|∇ψ|²⟩ ~ Ψ_N → 0`, `⟨|∇ρ|^n⟩` to their finite ellipse limits — served at
ρ = 0 by a fixed axis node in the label interpolant. The outer end stays a
refusal past `outerCut`; a coupled case sets MaNTA's `UpperBoundary` inside it
(§5, D1).

Acceptance: `SessionSmoothness` green — no jump above the noise — on the
continuous extraction, with no decision carried between states; `E'` against a
central difference of the same extraction to the difference's truncation, with
the step kept off a kink; `E'^T` by the dot-product test; each mutation-tested.

### 4.6 The smoothness measurement — first, before any derivative

Before building `∂R/∂T`, `J^{-1}` and `E'`, measure `G` as it is: perturb a
table entry at relative steps `10^{-4} … 10^{-10}`, difference the geometry, and
plot the error of the difference against the step. A smooth `G` gives the
`h` / `h²` and round-off V; a piecewise one plateaus. That decides whether
tier 0 needs a different extraction (§4.5), and it is the test every later
branch keeps. It belongs on `manta/session`, as a convergence test over the
session.

**Measured on `manta/session`** (`SessionSmoothness`, → M-SESSION-4): `Omega`
scaled, and one density knot moved, by `±h` through `resolve()` warm from one
snapshot, on `rotating-normalised` (768 elements) and on `fixed-d-tcv`'s MXH
boundary with the same rotating source (3993 elements, curved, the band);
`V′_ρ`, `⟨|∇ρ|²⟩`, `⟨R⁻²⟩`, `⟨|∇ψ|²/R²⟩` on the innermost, middle and
outermost surfaces, and `ψ_ax`. Three findings, each deciding something:

1. **A session must converge to round-off, not to a tolerance.** At the
   shipped `NewtonRelativeTolerance = 1e-10` the same tables from two warm
   starts differ by up to 4.1e-11 (the box) — at MaNTA's 1e-8 step, 4e-3 of
   noise — and a perturbation below ~1e-9 takes no Newton step at all, so `G`
   is flat there and its difference is exactly zero. Below ten eps the solve
   stops at its round-off floor (M-306): the noise falls to ≤ 1.8e-14 and the
   difference at `h = 1e-8` is good to 4e-6 to 2.4e-5 of the derivative. The
   adapter's `setTolerances` should ask for that, whatever MaNTA passes.
2. **Away from the box's outermost surface `G` is smooth**: the central
   difference settles by `h = 1e-5` to 5e-8 – 2.4e-7 and then grows as `ε/h`
   with `ε ≈ 1e-13`.
3. **`G` does not jump where a node crosses a face, and on the box's
   outermost surface it is still not smooth.** On the shipped `ψ*` and `q*`
   each jump was a ray node crossing an element face onto the neighbour's
   polynomial (M-364); the extraction roots the continuous `ψ̃` instead
   (§4.5, M-365), and `SessionSmoothness` here asserts `G` continuous across a
   crossing it finds and bisects (M-367). **Trimmed to the box**, because
   what it needs is a crossing it is sure to see: a scan that happens to
   straddle none passes whatever the extraction does. It steps `Omega` until a
   node changes element (the per-node elements the family records), bisects
   to a 1e-9 interval and asserts `G` continuous across it, beside the noise
   from two warm starts — 15–30 s. The long sweep, on the box and on TCV's
   band and curved boundary, is `SessionJumps`' here and `SessionSmoothness`'
   on `manta/session` (M-SESSION-4): on the continuous extraction
   `⟨|∇ρ|²⟩`@0.975 still departs from a smooth function by 1.1e-8 (`Omega`)
   and 5.9e-9 (the density) of its value between tables 1e-4 apart, and
   `V′_ρ`@0.975's central difference moves 7.4e-4 between `h = 1e-5` and
   `1e-4` and settles below — a place between 1e-5 and 1e-4 of the base where
   `G` is not smooth though it is continuous. TCV departs by 2.6e-11 and
   3.2e-11, 2e3 times its noise. What makes either is open; a step that
   straddles it is wrong by the departure over the step. **Nothing is frozen
   to remove it** (decided 2026-11-07: everything is solved
   self-consistently).
4. **The contract is per format** (§1, `SessionContract.hpp`): the noise
   below `C κ ε` and a departure below `C′` times that, the same expression
   in both builds. The crossing test passes in both (M-SX-3), and an injected
   jump fails it in both. The sweep fails all four departures in double;
   single passes the box, whose `1.1e-8` is 2000 times below single's noise
   and so beyond any bound a single build can assert, and fails TCV's density
   scan at 6e-3: in single a warm resolve of a step up to 1e-4 takes no Newton
   step, so `G` is a staircase there (M-SESSION-4).
   Fixed boundary has no support change and no X-point; the boundary-flux
   point is not measured here (tables feed only `RotatingSource`, and no
   free-boundary rotating case ships).

### 4.7 `manta/adapter` — the `EquilibriumModel`

**Python first** (recommended, D2, and the route MaNTA's final brief settles
on): MaNTA's `manta.EquilibriumModel` (`PyEquilibriumModel.hpp`, on
`feat/field-python`) has `Solve`, `Geometry` and the optional `applyResponse`,
`applyResponseTranspose`, `responseStep`, `setTolerances`, `resetForRun`, and
MEQ's module already shares a process with `_manta` (PY-6). A Python adapter
over a `meq.Session` binding (`resolve`, `snapshot`, `geometry`, `response`,
`responseTranspose`) is thin on both sides and dodges the C++ plugin's hazards
(C++23 adapter units, Eigen defines in one `.so`, MFEM PIC, `-march`). The
response arrays cross numpy once per call; against a back-solve that is noise.
A C++ plugin can follow if the GIL or marshalling ever shows in a profile.

What the Python surface fixes, from MaNTA's side:

* **Shapes.** `Solve(self, states, points, weights, t, warm)` gets the whole
  `GlobalState` dict, `(nPoints, nVars)` arrays under `"Variable"`,
  `"Derivative"`, `"Flux"`, `"Aux"`; `Geometry(self, e, points)` returns
  `(nGeometry, len(points))`. `applyResponse(e, states, dp, inputPoints, weights,
  t, geometryPoints) -> dg`; `applyResponseTranspose(…, dg, …) -> dict of dp rows`;
  both only with `response = manta.EquilibriumResponse.Model`.
* **Slots by name.** A Python transport case reads `state.geom["Vprime"]` by the
  model's slot names (`geometry = [manta.GeometrySlot(name, description,
  units), …]`), and a JAX case gets `d*_dGeometry` by `jax.grad`. **The names
  MEQ publishes are part of the contract** (D4).
* **Attaching.** `runner.set_equilibrium_model(model)`, or
  `manta.registerEquilibriumModel("MEQ", factory)` with `factory(config, grid)`,
  then `EquilibriumModel = "MEQ"` in a dict or in a config file the `manta`
  command runs (it imports the module first).
* **The degree is `k = 3`** (D8): the session the adapter opens sets
  `PolynomialDegree = 3` unless `[MEQEquilibrium]` names one, so a MaNTA
  run's equilibrium and its response are at the same degree whatever MEQ's
  global default. It is the adapter's default, not a `meq` one.
* **Snapshots are kept several at a time**: the last, the Jacobian build's,
  and perturbed ones while MaNTA differences. §4.1's ~1–2 MB snapshot is
  affordable; a snapshot holding the factorisation would not be, which is one
  more reason the linearisation lives in the session (§4.3), keyed to a
  snapshot, and not in the snapshot.
* **The template** is MaNTA's `python/Tests/theta_pinch_balance.py`: its native
  C++ model rewritten in numpy as a `manta.EquilibriumModel`, matching the C++
  one to 7e-11 at tiers 0 and 1. MEQ's adapter's first test is the same shape:
  the Python adapter against a fresh `meq` run on the same tables.

`feat/field-python` is on MaNTA's `main` (`src/EquilibriumModel.hpp`,
`PyEquilibriumModel.hpp`, `runner.set_equilibrium_model`), so nothing on
MaNTA's side blocks `manta/adapter`.

`Π` lives here: the slot map from MaNTA rows to MEQ table slots is the model's
own TOML table (`[MEQEquilibrium]`), as the theta pinch's `PressureAux` is.

**`Π` is two maps** (§1.1). The temperature tables are node-local quotients,

```
T_s  = (2/3) W_s / Ñ_s,        T_s' = (2/3) ( W_s' − (3/2) T_s Ñ_s' ) / Ñ_s
```

(`V'` cancels between `W_s` and `Ñ_s`), so `Π_T'` is a 2×2 block per species per
node on `(value, slope)`, and its transpose the same blocks transposed. A node
with `Ñ_s ≤ 0` is a throw, never a clamped temperature. The contents `Ñ_s`, `L`,
`q` pass through unchanged as the right-hand sides of §4.8's rows.

### 4.8 `manta/content-solve` — the equilibrium that reproduces MaNTA's contents

**The problem.** Given MaNTA's contents on its label grid — `Ñ_s = V'⟨n_s⟩`,
`L = V'Jω`, and `q` — find `ψ` and the flux functions `N_s`, `ω`, `I` such that
the GS equation holds and MEQ's own flux-surface integrals reproduce the
contents. `T_s` is given (§4.7). This is one equilibrium problem, not a table
lookup followed by a solve.

**Two routes, and the recommendation.**

* *Outer fixed point*, as `SafetyFactorSolve` does for `q → I`: solve, extract,
  update the tables, repeat. It exists in shape, but it converges linearly
  (12 outer iterations and 43 equilibria for the q-driven example), its
  stopping test makes `G` piecewise at MaNTA's 1e-8 steps, and its response
  would need the implicit function theorem over the loop anyway. **Kept as the
  reference the monolithic solve is checked against.**
* *Monolithic, recommended*: the flux functions' knots are **border unknowns**
  and the content conditions are **border rows** of the bordered Newton — the
  midplane gauge's pattern (`R₀` at 32 knots, quadratic, M-283/M-284). Newton
  stays quadratic, `G` has no outer stopping test, and the response falls out
  of the same `J`.

**The rows.** State each content as the **amount inside a surface or a shell**,
not as a density at a node. MaNTA's own conserved unknowns are cell contents —
`∫_cell Ñ_s dx` is the number of particles of species `s` in the shell between
two faces — and MEQ computes the same number as a volume integral of `n_s(R, ψ)`
over the region between two level sets. A volume integral cut by a level set is
smoother in `ψ` than a surface average (its derivative is one surface integral,
§4.5's machinery applied once per face), and it is what is conserved. So: one
row per species per MaNTA cell for particles, one per cell for angular
momentum, and `q` at the faces for the field (fixed per run at first, D3); knots of `N_s`, `ω` on MaNTA's
faces — the knot layout MaNTA found necessary for the theta pinch (brief §7.4) —
with one slope condition per cell to close a C¹ table. **The knot count and its
closure are to be measured, not assumed** (first experiment on this branch).

**The `q` rows and the held `ψ_ax` (D1).** With `ψ_ax` held, the axis row is
one condition more than the `I` knots can carry beside a `q` row per face.
Decided 2026-11-07: `q`'s overall scale `s` floats (`q = s q_target`) and the
axis row closes it. Measured on the fitted q-driven map, that square system is
as near-singular as the free problem (M-353), where the axis row in place of
one `q` condition is well conditioned; D1 has the numbers and the question is
back with the user. Whichever closes it, measure the bordered Jacobian's
conditioning here before building on it.

**What it needs.** The knot columns are `∂R/∂(knot)` for `N_s`, `ω` and `I`
inside `RotatingSource` — `manta/table-derivative`'s work, with `ω` entering the
exponent and `φ₀` through quasineutrality. The rows' derivative in `ψ` and the
labels is the shape derivative of a cut volume integral —
`manta/shape-derivative`'s. So this branch merges both and adds the rows,
their right-hand sides and the corner.

**Cost to watch.** Each border column is one trace back-solve per Newton step;
two species and `ω` on 32 cells is ~100 knots plus `q`'s ~33, batched through
`ArrayMult`. The gauge's 32 knots are the measured precedent; this is 4× it.

## 5. Decisions for the user

* **D1. The label and the domain — decided 2026-11-06: `x = ρ = √Ψ_N`, fixed
  boundary first.** `ρ` is fixed under the solve, `∂g/∂ρ` is bounded at the axis
  where `∂g/∂Ψ_N ~ 1/√Ψ_N`, and MEQ's tables take it at third order. **Fixed
  boundary makes the normalisation a constant at the edge**: `ψ_bnd` is the
  Dirichlet value, so `ρ = 1` is `Γ` itself for all time, and the outer end is
  the boundary — no separatrix, no band. Extraction at `ρ = 1` traces `Γ`
  rather than refusing (the family's `outerCut < 1` is a free-boundary guard; a
  fixed-boundary run can lift it). **At the axis it is constant only to the
  extent `ψ_ax` is**: `ψ_ax` is an unknown of MEQ's solve (`PsiAxis` is a
  starting guess). **With `q(ρ)` and `Γ` fixed, the pressure does not set the
  scale**: in a cylinder the fixed-boundary q-driven equilibrium at the same
  `p(ψ_N)` and `q(ψ_N)` exists for a continuum of central fields (force balance
  is first order in `B_z²` with a free constant — the write-up's §7), so one
  scalar must be prescribed (Grad–Hogan). **Decided 2026-11-06: hold `ψ_ax`,
  with `q` fully fixed** (`α = 1`). The located-axis row pins `ψ` at the axis to
  the held value; `ρ`'s normalisation is then constant at both ends on a fixed
  boundary, and MaNTA's frame terms vanish by construction (D6). A floating
  scale `α` beside a held `ψ_ax` would make the bordered Jacobian singular or
  nearly so, and imply `⟨E·B⟩ ∝ α̇/α`, outside RoPP's ordering — so there is
  none. Free boundary, where `ψ_bnd` moves too, comes after.

  **The torus check (→ M-353).** The continuum
  is there in the torus too — it is VMEC's statement that `p(s)`, `ι(s)` and
  the boundary need `PHIEDGE` beside them, and with `q(Ψ_N)` fixed
  `Φ_edge = 2π (ψ_ax − ψ_bnd) ∫q dΨ_N`, so the free scalar is `ψ_ax` — and
  **MEQ's q-driven solve today, `ψ_ax` free, is pinned on it only by the
  truncation of `g²` to a polynomial.** Measured on `SafetyFactorSolver`'s
  fixture (`SafetyFactorScale`):
  * `ψ_ax` free, `G′ − I` at the answer has exactly one near-null direction,
    and it is the scale: `δψ_ax/ψ_ax = 0.53 δc₀/c₀` (`c₀ = g²` at the edge), i.e. `g ∝ ψ_ax`;
    `σ_min/σ_max` (in an orthonormal basis of the fit's space) 9.6e-5, 4.2e-5,
    1.1e-6, ~1e-6 at degrees 2 to 5.
  * Holding `ψ_ax` 10% off the reference, a q-driven fixed point exists to a
    least-squares residual that falls with the degree of `g²` — 3.5e-3, 3.8e-3,
    4.3e-4, 1.2e-4 at degrees 2 to 5 — and does **not** fall with the mesh
    (1.85e-3, 1.83e-3, 1.85e-3 at 5% on `n = 12, 24, 48`). So neither the
    torus nor the discretisation pins the scale; the representation does.
  * `examples/q-driven.toml` converges, and to the same `ψ_ax` from
    `ToroidalFieldGuess` 1.6, 2.2 and 3.0 at every degree, only because its
    target was built from an exactly quadratic `g²`: the reference is then an
    exact fixed point at every degree ≥ 2 (degrees 2 and 4 agree to 1.6e-5 in
    `ψ_ax`). Posed on `fixed-d-tcv`'s boundary with a measured `q` (not
    polynomial in `g²`), the loop **fails**: 145 map evaluations, the line
    search stopped at 0.067, outer conditioning 3.4e-8.

  **So holding `ψ_ax` is right, and it does what it is for**: held, the
  smallest singular value of the (fit + axis row) system is 0.53 against 2.4e-3
  free at degree 2 — 220× — and a floating `α` beside it is near-singular
  (`σ_min/σ_max` 4e-4 to 1e-6). With `ψ_ax` held the system has one row more
  than unknowns: the `q` rows alone are near-degenerate in exactly one
  direction (`σ_min/σ_max` 1e-3 to 3e-5 at degrees 2 to 5, the cylinder's free
  axis datum), and the axis row removes it.

  **Decided 2026-11-07: with `ψ_ax` held, `q`'s overall scale floats as one
  unknown — `q = s q_target`, its shape held — and the axis row closes it, so
  the system is square** (the stance of `92c0056`, before `e53c118` fixed `q`
  fully). **Measured, and it does not hold up** (M-353): `s` beside a held
  `ψ_ax` is a continuum again — any `q` profile has a member at every `ψ_ax`,
  so `s` is free exactly as `α` is. The square system's `σ_min` is 9.7e-3 at
  degree 2 and 1.8e-4 at degree 4 (ratio 5.8e-4 and 6.9e-6), no better than
  the free problem's 2.4e-3 and 1.2e-4, and its root moves `q` by −3% and
  +16%. **What does make it square and well conditioned is the axis row in
  place of one `q` condition**: in place of the fit's highest row, `σ_min` is
  0.513 and 0.0226 — least squares' own, to three digits, 200× the free
  problem — and in place of `y₀` it is exactly singular (`c₀` enters no solve).
  **This contradicts the decision and goes back to the user** before §4.8
  builds on either: the measured alternative is `q` imposed on all but one
  condition (for knots on MaNTA's faces, the one at the axis limit, where the
  cylinder's free datum `B_z(0)` sits), `q` fully fixed.

  **The shipped q-driven driver does not hold `ψ_ax`** (decided 2026-11-07):
  the pure q-solve, `ψ_ax` free, is to be fixed instead, by one more scalar
  input; main's `TODO` names the candidates (`fix/q-driven-band`).
* **D2. Route.** Python adapter first (§4.7); the C++ plugin kept possible by making MEQ's build ABI-compatible with MaNTA's (C++23, a concrete `-march`, `EIGEN_USE_BLAS`), investigated on `manta/plugin-abi`.
* **D3. The input map — settled by RoPP.** MaNTA evolves the conserved `V'⟨n_s⟩`,
  `(3/2)V'⟨n_s⟩T_s` and `V'Jω` (§1.1), so MEQ takes `T_s` pointwise and the rest
  as contents through §4.8's content-driven solve. **`q` is fixed first**
  (decided 2026-11-06): one `q(ρ)` per run, from the run's configuration, so
  the `I` rows are the q-driven solve's with a constant right-hand side and `q`
  is not in `p` — no `dq` column in the response, nothing for MaNTA to hand
  over. **Later**, MaNTA evolves `q` by RoPP (143); the same rows then take their
  right-hand side from `p`, and the response gains that column with no change to
  `J`. Building the rows with `q` as a right-hand side from the start keeps
  that step small.
* **D4. The slot list.** Needs a tokamak transport case on MaNTA's side;
  proposed start: `V'`, `⟨|∇ρ|²⟩`, `⟨|∇ρ|⟩`, `⟨R⁻²⟩`, `⟨|∇ψ|²/R²⟩`, `q`.
  SI, as MEQ is; units go to MaNTA's output strings.
* **D5. Precision and device.** Double and host: MaNTA is double, and
  bit-determinism is a host promise (device parity is to printed digits). The
  smoothness a differenced tier needs is not a reason for double; it is
  stated per format (§1).
* **D6. MaNTA's label and RoPP's `∂_t|_ψ`.** RoPP's equations are at fixed `ψ`;
  MaNTA's grid is fixed in `ρ`. On a fixed boundary with `ψ_ax` held (D1) the
  map `ψ ↔ ρ` is constant in time and the frame terms vanish; in general they
  are in `ψ̇_ax` and, on a free boundary, `ψ̇_bnd`. The transformation of RoPP's
  equations to `ρ` with both varying, and the route from fixed to free boundary,
  is written up separately (an artifact, 2026-11-06).
* **D7. Geometry time derivatives — a request to MaNTA.** `P_comp`, `Γ_s`'s
  flux-surface motion and `P_pot` need `V_ψ`, i.e. `∂_t` of the geometry at fixed
  label (§1.1, consequence 3). At tiers 0/1 that is `G'(p) ṗ + ∂_t G`: MaNTA would
  hand the model `ṗ` (IDA has it) and let a case read time-derivative slots.
  MEQ's side is the response it builds anyway, plus `∂_t G` (zero unless coil
  currents are programmed in time).
* **D8. The coupling's degree — decided 2026-11-07: `k = 3`.** A session the
  adapter opens solves at `PolynomialDegree = 3` unless the model's
  `[MEQEquilibrium]` table names another. The tangent converges at `ψ`'s own
  rate, `k + 1` (→ **[M-373](MEASUREMENTS.md#m-373)**), and against the 1e-6 accuracy MEQ is
  held to, `k = 3` reaches it in the response's maximum at `h = 0.025` on the
  smooth closed form (1.5e-07), where `k = 2` stops at 6e-06 on the same mesh
  and `k = 4` buys digits nobody asked for at a denser factorisation. **This
  is the coupling's default and nothing else's**: MEQ's own `PolynomialDegree`
  default, in `[discretisation]`, is unchanged, and so is every shipped
  example.
* **D9. Which continuous extraction — decided: A, built.** `G` jumped where a
  surface node crossed an element face (M-364). The user chose A — a
  continuous `H¹` reconstruction from `ψ*`, `ψ̂` and `q*` under the existing
  rays — and it is the only extraction (`_surfaces.nc`, the q-driven loop, the
  session): it removes the jump to the noise and keeps `G`'s accuracy
  (M-365, M-367), so E is not needed. The axis stays the solve's
  (M-366). `E'` follows (§4.5). **For the mirror's open lines, decided
  2026-11-22: `B` from `q̃` too**, in the session and in the file's
  extraction alike -- each line's `B`, `V′` and `B` at the nodes. `q_h`
  jumps at element faces, and `V′`, an integral of `1/B` along a line, read
  those jumps as its Gauss points crossed faces (§8.4, MC-2).

## 6. The branches

All from `main`, kept off it; each merges `main` in when it needs to (no
rebases). `manta/design` holds this plan and is where the pieces meet.

| branch | content | needs |
|---|---|---|
| `manta/design` | this plan; `MANTA-COUPLING.md` marked as tier 2's; ROADMAP item 15 | — |
| `manta/session` | `Run::resolve`, `EquilibriumSnapshot`, transactional in memory; the smoothness measurement (§4.6) | — |
| `manta/table-derivative` | `∂R/∂T` applied and transposed, differenced-column tests; the cut rule's reading owed (§8.2) | — |
| `manta/linearised-solve` | the session's half of §4.3: its linearisation solver, `Run::linearise(snapshot)`, batched directions, the composed acceptance (the solver's half is on `main`) | `session` (the snapshot), `table-derivative` (`∂R/∂T`) |
| `manta/shape-derivative` | `E'`, `E'^T`, `I'`, axis limits on the continuous extraction (§4.5; what makes `G` jump, M-364, and the continuous `ψ̃` and `q̃`, M-365 to M-367, are on `main`) | `session` |
| `manta/content-solve` | the content-driven equilibrium: `N_s`, `ω`, `I` knots as border unknowns, content rows, the fixed-point reference | `table-derivative`, `shape-derivative` |
| `manta/plugin-abi` | MEQ built C++23 with MaNTA's `-march` and `EIGEN_USE_BLAS`, so a C++ plugin can share MaNTA's process | — |
| `manta/adapter` | `meq.Session` binding, the Python `EquilibriumModel`, `Π`, the coupled acceptance runs | all |

**Order:** `session` (and its smoothness numbers) first; `table-derivative`
in parallel, since it needs nothing; then `shape-derivative` and
`linearised-solve`; then `content-solve`, which is where MaNTA's variables first
reach MEQ correctly; `adapter` last, with tier 0 runnable as soon as `session`
and the binding exist. The coupled acceptance is MaNTA's: tier 0 against
tier 1-differenced against tier 1-own on one tokamak case, the same answer to
the integration error, with the equilibrium-solve counts of brief §4.5.

## 7. Deliberately not in it

* **Tier 2** (MEQ's trace DOFs in MaNTA's DAE): dense in `nField` on MaNTA's
  side. Revisit only for a field with dynamics, or a reduced ψ.
* **The exact transposed solve `J^{-T}`** until tier 1's forward response is
  measured (§4.4).
* **Coil currents or any equilibrium parameter as an adjoint parameter**:
  MaNTA has no `dR/dparameter` hook at any tier.
* **The rotating mirror in §§1–6.** Those sections are the tokamak's; the
  mirror's case, inventory, decisions and stages are §8.
* **The anisotropic operator** (`(1−Δ)/R`, ANISOTROPY-PLAN): `Δ` reads `B`, so
  the response would have to differentiate it; first versions refuse an
  anisotropic source in a session.

## 8. The rotating mirror

Tier 1 for MaNTA's rotating-mirror case, run from that case. §§1–6 are the
tokamak's; this section says what the mirror shares with them, what it needs
of its own, and what it can defer.

### 8.1 MaNTA's mirror case, and what differs from the tokamak

Read from `~/projects/manta/mirror-physics` at `ca30221` and MaNTA's `main`
at `21235d6`.

* **The case** is `MirrorPlasma` (`mirror_plasma/mirror_plasma.py`), a Python
  and JAX `VectorizedTransportSystem` built over `manta.Runner`, not
  config-driven. It evolves one density per ion species (one for H or D, three
  for D–T–α), `AngularMomentum` `L = ω Σ_s m_s ⟨n_s R²⟩`, and `IonEnergy` and
  `ElectronEnergy`, each `(3/2) n T`: **flux-tube contents, weight `dl/B`**.
  The ions share `T_i` and `ω`; `n_e = Σ Z_s n_s`; `AmbipolarPhi` is an aux.
  **Isotropic and moments only**: the pickup distribution `f_p( E, μ )` is a
  design note (`notes/2026-11-18-pickup-kinetics-interface.md`) with no code.
* **Its own line solve** (`field_line.solve_line`) derives `ω`, the midplane
  densities and `φ( l )` from the contents and each line's `B( l )`, `R( l )`;
  it is the coupling's closure, and MEQ does no line solve of its own (DM3).
* **Its label** is the normalised volume on `[0, 1]`, its ends at fixed
  midplane radii (`Rmin`, `Rmax`; GF1's 0.10 and 0.30 m).
* **Its geometry** is a `FieldLineTable`, swapped by `set_field()`, read by
  name: `R` and `B` at the midplane, `ψ`, `dV/dψ`, `dx/dψ`, `dR/dx`, the
  throat's `B` and `R`, and per line `B`, `R` and `dl` at its quadrature
  nodes. It declares no `EquilibriumModel` (no `readsGeometry` in its
  `SystemSpec`), and refuses a moving field, so no frame or compressional
  term is in it.
* **The loose loop** (`tools/gf1_meq_loop.py`, PY-6) imports `meq` first,
  loads `examples/mirror-rotating.toml` at `k = 3` in the midplane gauge,
  sets the electron density, both temperatures and `Omega` in `psi_n`
  extended to the labels on MaNTA's side, re-solves warm, and reads
  `eq.surfaces()` in `R_midplane` and `V`. At GF1's 400 kV it finds no fixed
  point: it contracts by 0.954 an iterate, and MEQ stalls on the second
  iterate's profile with its Newton residual flat at 1.4e-3 (MaNTA's note
  `notes/2026-11-18-gf1-meq-loop-400kv.md`; not a MEQ measurement).

**What differs from §§1–6.** No axis, no `q`, `g = 0`: both labels are the
flux at hardware points, the electrode (`ψ_inner`) and the limiter (`ψ_bnd`),
border unknowns of every box solve, and the coils' field sets the scale, so
D1's `ψ_ax` hold, D3's `q` rows and the `I` knots have no counterpart. The
geometry is per open line between the throats, per-node arrays included
(PY-5), not closed-surface averages. **A box runs the exact cut rule by
default** (CE-8, → **[M-491](MEASUREMENTS.md#m-491)**), so every derivative
reads cut elements. MaNTA solves on `ψ_N ∈ [α, 1 − α]` and MEQ extends each
profile to the labels (`PYTHON-PLAN.md`, *The edge*).

### 8.2 Inventory

"Needs": **M** the rotating mirror, **T** the tokamak.

| item | state | needs | what blocks a mirror |
|---|---|---|---|
| PY-0 to PY-5 | done; PY-5 is the mirror's field-line geometry (M-444 to M-447) | both | — |
| PY-6, one process | met | both | — |
| PY-6, the loop | met, run from MaNTA's side | M | it extends the profiles on MaNTA's side |
| PY-6, MEQ's band-edge extension | **on `main`** (`meq::BandEdgeExtension`, `RunOptions::bandProfiles`, `meq.BandExtension`; → **[M-570](MEASUREMENTS.md#m-570)**, **[M-571](MEASUREMENTS.md#m-571)**) | M | applied by `resolve()`, MC-3's session half |
| PY-6, the configure-time library check | partly: `manta/plugin-abi` reads `manta.pc`; the SUNDIALS and MKL identity check is not built (the import check is) | both | off the Python route's path |
| CE-0, CE-1 | done | both | — |
| CE-2 to CE-5, CE-7 | CE-2, CE-3 measured, with reds in `PlasmaEdgeConvergence` and `CutBorderJacobian`; CE-4, CE-5, CE-7 open | T | nothing: a box has no sweeps, X-point or limiter contact, and CE-8 took of CE-5 only the driver beside a box |
| CE-6 | merged for an mhd box (→ **[M-515](MEASUREMENTS.md#m-515)**) | both | a rotating source has no device form and stays refused under `--device`. **Off the coupling's path**: MaNTA is double and host (D5), a session refuses `--device`, and `addSourceColumns()` refuses the cut rule under a Device |
| CE-8 | merged (→ **[M-472](MEASUREMENTS.md#m-472)** to **[M-476](MEASUREMENTS.md#m-476)**, **[M-490](MEASUREMENTS.md#m-490)** to **[M-495](MEASUREMENTS.md#m-495)**); open: GF1 untapered against geq | M | the race validates `j = 0` on GF1 and blocks no derivative; wanted before the coupled acceptance on GF1 |
| `manta/session` | built: `Run::resolve()` on `meq::SessionInput` (tables, band tables extended by the run's own map, MaNTA's content), `EquilibriumSnapshot`, the spare solver, `RunSession`, `SessionSmoothness`, and `meq.Session` (MC-4); **a box resolves** (MC-0, MC-1, MC-3's session half, → **[M-SESSION-6](MEASUREMENTS.md#m-session-6)**, **[M-SESSION-7](MEASUREMENTS.md#m-session-7)**): `ψ_inner` with the electrode's point and the midplane gauge's knots in the snapshot, the open lines at frozen `meq::MirrorDecisions`, each line's samples among them; MC-2 measured (→ **[M-SESSION-8](MEASUREMENTS.md#m-session-8)**) | both | `V′` reads `q_h`'s face jumps at its Gauss points and departs from smooth by 1.3e-8 to 2.8e-8 (D9 for the lines, the user's); in single the warm resolve's state is 6e-6 from the cold (`TODO`, *Single precision: a mirror session's warm resolve*) |
| `manta/table-derivative` | built: `applyTableDerivative()`, its transpose, `tableEntryOffsets()`, `Source::tableDerivatives()`, `RotatingSource::profileDerivatives()` by forward-mode AD through the root find; `solveTangent()`, `assembleSourceDerivative()` | both | `requireTableDerivative()` **refuses the cut rule**, written before `addSourceColumns()` took a `CutReading`; at fixed `ψ` a table does not move the edge, so the reading is each cut element's interior points and no edge term. Also refuses an anisotropy and a reaction-following `τ`. No case on a box |
| `manta/linearised-solve` | the solver's half on `main` (`linearise()`, `solveLinearised()`, `linearisedTangent()`, `linearisedInverseNorm()`; → **[M-373](MEASUREMENTS.md#m-373)** to **[M-376](MEASUREMENTS.md#m-376)**); the session's half (§4.3) not built | both | `linearise()` carries the midplane gauge's knots as its last borders (DM3; `manta/session`, → **[M-SESSION-12](MEASUREMENTS.md#m-session-12)**), refuses an anisotropy, and needs the exterior's transfer path; `LinearisedSolve` has no case on a box support, the cut rule or the electrode's fixed-point row: **unmeasured, not refused** |
| `manta/shape-derivative` | the continuous extraction (D9) is on `main` (M-364, M-365); `E'`, `E'^T` and the axis limits not started | T (closed surfaces) | **the open lines need their own `E'`**: of `meq::extractMirrorGeometry()` — the midplane crossing's root, the clipped ends, the fit, the per-line integrals — with its decisions frozen per session: `MirrorNodeCount`, each line's mode count (the fit's doubling ladder), the line set. `B` is read from `q_h` and jumps at element faces |
| `manta/content-solve` | built in double: `meq::ContentSource`, `meq::ContentRows` and the solver's content rows (§8.5), the content reproduced quadratically from the vacuum on both rules (→ **[M-SESSION-16](MEASUREMENTS.md#m-session-16)**) | both | `linearise()` with `N` inside, the session's wiring, the band's `σ` seam's production map, `N_s` against each line's own quadrature; single postponed |
| `manta/plugin-abi` | built: opt-in C++23, `-march`, `EIGEN_USE_BLAS`, a hidden `libmeq.so` | both | off the Python route (D2) |
| `manta/adapter` | **no code** beyond `meq.Session` (on `manta/session`): no `EquilibriumModel`, no `Π` | both | and on MaNTA's side `MirrorPlasma` takes no `EquilibriumModel` |
| anisotropy, `f_s` (`ANISOTROPY-PLAN.md` AN-7) | AN-6c under way; AN-7 after AN-6e | M, after isotropic tier 1 | MaNTA's case is isotropic; a session and `linearise()` refuse an anisotropy. Every type carrying MaNTA's state into MEQ is shaped so `f_s` fits without a signature change (DM3) |
| D7, `J^{-T}` | a request to MaNTA; deferred (§4.4) | both | the case refuses a moving field |

### 8.3 Decisions

DM1, DM2, DM3, DM5 and DM6 are the user's, decided 2026-11-21, DM3 with the
refinements below. DM4 was not put to the user; it is the default the stages
build on until the user says otherwise.

**DM1. The label and its band — decided 2026-11-21: MaNTA's `x` affine in
`ψ_N` on `[α, 1 − α]`, one `α` both codes read.** `ψ_N` is linear in `ψ`,
`ψ_inner` and `ψ_bnd`, so a slot at fixed `x` moves only through
`δc = (1 − ψ_N) δψ_inner + ψ_N δψ_bnd`, two border unknowns `J` already has
(§3). MaNTA's normalised volume would put `V( α )`, `V( 1 − α )` and `V( ψ )` —
a cut volume integral each — under every slot; `R_midplane` is a map MEQ holds
for a solve and iterates across solves (PY-2b), which a session refuses. The
band's ends sit at fixed `ψ_N`, not at fixed midplane radii, which are moving
`ψ_N`. `α` is `[output] MirrorBandEdge`, default 0.08, the value MaNTA's GF1
loop runs (`MANTA-COUPLING.md` §3), and a front end's `α + ( 1 − 2α ) x`
reaches the band's ends to `bandEdgeAbscissaTolerance`.

**DM2. What is held — decided 2026-11-21: the coil currents only; steady state
first.** `ψ_inner` at the electrode's point (the limiting electrode) and
`ψ_bnd` at the limiter's stay border unknowns, as every box solve has them:
they are hardware, and holding their flux would detach the plasma's ends from
them. There is no free scale to pin (`g = 0`; the coils set it). The cost is
D6's frame terms in `ψ̇_inner`, `ψ̇_bnd`: zero at a steady state, owed for a
transient with D7.

**DM3. The input map — decided 2026-11-21: MaNTA hands MEQ contents through
the content-driven solve. The interface accepts anisotropy (a per-surface
`f_s`) from the start, but initial testing uses the isotropic interface.
Wherever a data type or signature carries MaNTA's state into MEQ, it is shaped
so `f_s` fits without a signature change.** The user refined it the same day,
in two parts:

* **The content is `f_s` plus a sum of analytic Maxwellians, per species.**
  Each species' distribution is a numerical part `f_s` and any number of
  analytic Maxwellians, each given by its own parameters on the surfaces —
  density, temperature, and the rotation's drift where it applies. **An
  isotropic case is this interface with `f_s = 0`**, not a separate one: one
  Maxwellian per species and an empty numerical part. Only `f_s = 0` is
  tested until AN-7 (`ANISOTROPY-PLAN.md`); a numerical part, or more than
  one Maxwellian of a species, is refused by name until MEQ's source reads
  it. **Each crosses the band by MC-3's one linear map**, per component of a
  per-surface block (`MANTA-COUPLING.md` §3, *The mirror's domain*): a
  Maxwellian's density vanishing, its temperature and rotation held, `f_s`
  vanishing with the density it carries (`"species.<Name>.Distribution"`), and
  `φ` held (`"Potential"`), the slots of `meq::bandEdgeKindOfSlot()`. On
  `manta/session` the type is `meq::SessionInput` (`src/meq/SessionInput.hpp`).
* **MaNTA's line solve is the closure, and MEQ does none of its own.** It
  finds `φ( l )` along each line, `ω` and the midplane densities from the
  contents and each line's geometry; in tier 1 it sits inside MaNTA's
  residual at the current geometry, so `φ` is part of MaNTA's state and a
  legitimate input to MEQ. **MEQ evaluates its source from the contents, `φ`
  and `ω` directly**; quasineutrality is MaNTA's, asserted at convergence and
  not solved by MEQ. The response then owes `∂R/∂φ` beside `∂R/∂(contents)`;
  MaNTA carries its line solve's dependence on the geometry. How `φ( l )` is
  parametrised on MEQ's moving geometry is DM6's: `( ψ_N, s )`.

Isotropic, `Π` is `T_i = (2/3) E_i / Σ_i n_i`, `T_e = (2/3) E_e / Σ_i Z_i n_i`,
node-local quotients of contents (`V′` cancels). The loop's pointwise tables
are its line solve's outputs on the previous geometry, so with them `G` is
not a function of `p`, which §1's contract requires; with contents, `φ` and
`ω` as MaNTA's state it is, and the response is one `J`.

* **The gauge: the midplane** (`Gauge = "midplane"`; the user, 2026-11-23).
  **A fixed `R_ref` need not cut every flux surface**, so the fixed-radius
  gauge re-references a surface through a Boltzmann factor at a radius it
  never reaches. On GF1's carbon that factor spreads the re-posed density
  table over 24 to 64 decades as `R_ref` moves from 0.12 to 0.3 m, and
  Newton degrades with it: quadratic at 0.12, a floor at 6e-7 at 0.2, no
  solve at 0.3 (→ **[M-SESSION-11](MEASUREMENTS.md#m-session-11)**). Each
  line's own midplane crossing is a radius it reaches. So mirrors run in
  the midplane gauge, its knots `R_0( Ψ )` border unknowns of the one
  Newton; `linearise()` and a session carry them (MC-0). The fixed radius
  stays an explicit option, with that caveat. Midplane densities can be
  slots.
* **What remains of the content rows** (MC-7). With `φ` and `ω` given, a
  species' density along a line is its reference density times a known
  factor, `n_s = N_s( ψ ) exp( −( Z_s e φ − m_s ω² R²/2 )/T_s )` for each
  Maxwellian, so the content of a line, `∫ n_s dl/B`, is linear in `N_s`:
  **`N_s` follows explicitly per line** — content over the line's
  `∫ exp( … ) dl/B` — and the midplane densities with it, with no Newton of
  their own; **`ω` is an input and no border unknown**. Where MaNTA's
  contents are cell integrals between faces rather than per line, `N_s` on a
  cell is a few knots fixed by a small linear system per evaluation, still
  explicit in the state. Either way `N_s` depends on the geometry, so it sits
  inside the source's evaluation, and its `ψ`-derivative (the tube integrals'
  domain derivative, the cut rule's) is in the one bordered Newton's
  Jacobian; the border unknowns are `ψ_inner` and `ψ_bnd` alone.

**DM6. How `φ( l )` is parametrised on MEQ's geometry — decided 2026-11-21:
`φ( ψ_N, s )`, `s` each half's normalised arc length on `[ −1, 1 ]`** — `0` the
midplane, `±1` the throats, the coordinate of DM4's nodes. `φ` must stay a
function on MEQ's geometry while `ψ` moves, and the arc length along a line
changes with the solve. The candidates, as they were weighed:

| | the derivative | the throat |
|---|---|---|
| **`( ψ_N, B/B_mid )`** — MaNTA's natural variable for mirror-trapped particles | `B` is read from `q_h`, which jumps at element faces (MC-2), so `φ` at fixed `B/B_mid` inherits the jumps, and moving `ψ` moves the point through `δq` as well as `δψ` | **not a coordinate there on GF1**: `B`'s maximum sits a short way inside the throat plane, `B_throat/B_max` within a few 1e-4 of one (M-446), so `B/B_mid` folds near each end and names two points; each half needs its own branch, and the range `[ 1, R_m ]` moves with the mirror ratio |
| **`( ψ_N, s )`** — each half's normalised arc length, `s = 0` the midplane and `±1` the throats: the coordinate of DM4's nodes | the point at fixed `s` moves by the extraction's own fixed-`s` displacement, which MEQ already computes (`dR/dV` at fixed `s`, `MirrorExtraction.hpp`) and which MC-6's `E'` differentiates anyway | fixed domain `[ −1, 1 ]` on any end shape, plane or fitted polygon; the throats and the midplane pinned; `φ` at the CGL nodes shares DM4's slot layout |
| **`( ψ_N, z )`** | the simplest: at fixed `z` a point moves in `R` only, `δR = −δψ/∂_R ψ` | on fitted ends (GF1's, `AlignPlasma`) the end is `z = g( R )`, so each line's `z` range moves with `ψ` and adds end terms; on plane ends it is fixed |

`( ψ_N, s )`'s domain does not move on GF1's fitted ends, it is single-valued
where `B/B_mid` folds, and its derivative is one MEQ builds for MC-6
regardless; MaNTA's line solve already integrates in `s` (`dl_j = L_half w_j`,
DM4), so `φ_j` at the CGL nodes is what it has. It crosses the band as the
extension's `"Potential"` slot, held, a block of the line's nodes
(`meq::bandEdgeKindOfSlot()`).

**DM4. The slot list — the default, not put to the user: what
`FieldLineTable` carries, by name, per line at MaNTA's fixed label points**:
`psi`, `dpsi_dx`, `Vprime` (`dV/dψ`), `R_mid`, `B_mid`, `dR_mid_dx`,
`B_throat` and `R_throat` per end, `L_par` per half, and `B_j`, `R_j` at each
half's Chebyshev–Gauss–Lobatto nodes in `s`. Each half's `s` is its normalised
arc length, so `dl_j = L_half w_j` reproduces the case's `dl` exactly. A fixed
slot count needs `MirrorNodeCount` fixed for the run, never re-derived per
equilibrium. The mirror ratios and the status code are derived or bits, not
slots. SI.

**DM5. The coupled acceptance's working point — decided 2026-11-21: GF1 at a
voltage where the loose loop converges.** Separately, at MC-5, the 400 kV stall
is measured as a fold (`linearisedInverseNorm()` growing as `1/σ`,
→ **[M-374](MEASUREMENTS.md#m-374)**, **[M-376](MEASUREMENTS.md#m-376)**) or
a defect. Near a fold tier 1's response is ill-conditioned whatever is built.

### 8.4 Stages

Smallest first. Each branch merges `main` before its stage. Tier 0 is MC-0
to MC-4; MaNTA's run as a function of its state needs MC-7.

| | | acceptance |
|---|---|---|
| **MC-0** | **A session on a box** (`manta/session`): `sessionRefusal()` refuses only `R_midplane` tables beside a box; the snapshot keeps `ψ_inner` with its point; `seedFromSession()` starts it by `setAxisFluxInitial()`; the midplane gauge, DM3's, carried by the session and `linearise()` as the knots' border | §4.1's four on `examples/mirror-rotating.toml` at `k = 2, 3`, on the cut rule and off it: a resolve of unchanged tables in zero Newton steps and the same bits; a resolve against a fresh run at MEQ's 5e-7; a failed resolve leaving `dataset()` byte-identical; a warm small-change resolve's cost against `set_profile` and `solve()`, printed. A mirror case in `SessionCases.hpp`, under `RunSession` |
| **MC-1** | **The mirror family in the snapshot**, extracted at a label set fixed for the session (MaNTA's nodes and faces, both band ends), `MirrorNodeCount` fixed, each line's mode count kept while the fit's ladder still holds; geometry served from a snapshot; `I` the identity | At the family's labels the snapshot's quantities are the live run's `mirrorSurfacesAt()` to the bit; an older snapshot's geometry unchanged by newer resolves; PY-5's rates re-asserted through the snapshot in `MirrorGeometry` (M-444 to M-447). **Met** in both builds (→ **[M-SESSION-7](MEASUREMENTS.md#m-session-7)**) |
| **MC-2** | **Smoothness on the mirror** (§4.6): `SessionSmoothness`'s mirror arm | Each table kind (`n_e`, `T_e`, `T_D`, `Ω`) perturbed at relative steps `1e-4 … 1e-10`, every DM4 slot differenced, the V under the per-format contract (§1). Every plateau attributed to a decision — a node crossing an element face (`B` from `q_h`), a mode-count change, a cut element's class — and frozen or made continuous before MC-6. **Measured** (→ **[M-SESSION-8](MEASUREMENTS.md#m-session-8)**): the trace's step positions were the fitted line's departure, and each line's samples are frozen per session; `V′` read `q_h`'s face jumps, and **the lines read `B` from `q̃` (the user's D9, 2026-11-22; → **[M-SESSION-10](MEASUREMENTS.md#m-session-10)**)**. Three of the four tables meet the contract; **the `Ω` scan is red by 11×** on the continuous reconstruction's kinks — a sample whose root crosses an element face meets `ψ̃`'s and `q̃`'s gradient jump — which bound a straddling MaNTA column's error at 5e-7 to 5e-5 of its derivative |
| **MC-3** | **MEQ's band-edge extension** (`PYTHON-PLAN.md`, *The edge*), applied by `resolve()` | `PYTHON-PLAN.md`'s: the map's derivative against a central difference to round-off and its transpose by the dot-product test; `j` and the band-edge smoothness off their defaults; the edge ratios reported and the warning tested off its threshold; on an `α` sweep the profiles, PY-5's geometry on a fixed interior band, the midplane field and the delivered contents moving by a measured multiple of the edge ratios |
| **MC-4** | **`meq.Session`**: `resolve`, `snapshot`, geometry on a snapshot, the extension | The module against `meq::Run` to the bit (`PythonDriverParity`'s pattern); one loose-loop iterate replayed through `resolve` equal to `set_profile` and `solve()` at a printed cost ratio. **Tier 0 on the mirror**: MaNTA's loop can move onto it. **Met** (`PythonSession`, `manta/session`): a resolve writes the `.nc` `set_profile()` and `solve()` write, to the bit, on `rotating-normalised`; on the mirror the loop's iterate, every profile a band table, reaches the same state through either, `ψ_inner`, `ψ_bnd` and `B_Z` on the grid 0 apart, at a cost ratio of 1.45. The loop runs the midplane gauge, which a session refuses (DM3): on the session it runs the fixed radius |
| **MC-5** | **`∂R/∂T` and `J^{-1}` on the box**: `requireTableDerivative()` reads cut elements through a `CutReading` with no edge term; §4.3's session half | `TableDerivative`'s differenced columns on the mirror box at `j = 0` and `j ≥ 1` on the cut rule, the transpose to round-off; a `LinearisedSolve` box case, the retained tangent with both label rows against two converged session solves at `ψ`'s rates (M-373, M-375's pattern); `linearisedInverseNorm()` along GF1's density ramp (DM5) |
| **MC-6** | **`E'` on the open lines** (`manta/shape-derivative`): the derivative of `extractMirrorGeometry()` with MC-1's decisions frozen — the samples' roots along their frozen normals, each node's position and `B_j` through `δψ̃`, `δq̃`, the halves' lengths, `V′`, and each end's clip along its fitted polygon | `E'` against a central difference of a frozen extraction to its truncation; `E'^T` by the dot-product test; frozen equal to free where no decision changes; `G′ dp` composed with MC-5 against MC-2's differenced `G`. `ψ̃` and `q̃` are linear in `( ψ*, q*, ψ̂ )`, and `ψ*`, `q*` in the state only at fixed `τ`: under the following `τ` the reconstruction's `dτ/dψ` is owed first |
| **MC-7** | **The content-driven solve on the mirror** (`manta/content-solve`, §4.8; designed in §8.5), shrunk by DM3: MEQ's source from the contents, `φ` (DM6's parametrisation) and `ω`, each species' `N_s` explicit per line (or per cell by a small linear system) inside the source's evaluation, so the border unknowns are `ψ_inner` and `ψ_bnd` alone; the tube contents' weight `dl/B` and their `ψ`-derivative the cut rule's domain derivative (CE-1, CE-8); `∂R/∂φ` beside `∂R/∂(contents)` | the contents reproduced to Newton's tolerance, Newton quadratic; `N_s` and the midplane densities against a direct quadrature of each line; `∂R/∂φ` and `∂R/∂(contents)` against central differences; quasineutrality of MaNTA's `φ` asserted at a converged coupled state; an element two levels cut, measured as CE-8 measures its doubly cut element |
| **MC-7b** | **`N_s` per line, through the band's lines** (after MC-8's first coupled run; the user's decision): each species' `N_s` collocated at MaNTA's labels from each line's own integral, `N_s( ψ_N ) = Ñ_s/( 2π |span| ∫ e^{A_s} dl/B )`, the line's nodes, `dl` and `B` the band's, so each line holds its own content exactly; the band inside the Newton, its nodes border unknowns beside `ψ_inner`, `ψ_bnd` and the gauge's knots, which also retires §8.5.2's inner band solve | each line's delivered content (`deliveredContents`) equal to MaNTA's to Newton's tolerance, Newton quadratic, against the volume route's gap (M-SESSION-16) on the same lines; the band's border against the inner solve's answer to the band's step tolerance; the cost of a Newton step against the inner solve's |
| **MC-8** | **The adapter on `MirrorPlasma`** (`manta/adapter`): the Python `EquilibriumModel` with DM4's slots and DM3's `Π`; on MaNTA's side the case declares its slots and takes DM1's `x` (a request to its owner) | §6's coupled acceptance on DM5's point: tier 0, tier 1 differenced and tier 1 MEQ's own reach one steady state to the integration error, with the equilibrium-solve counts; the loose loop's fixed point (PY-6) the reference where it converges. **MEQ's half of tier 1 is built**: `G′ dp` on a content-driven session (`Run::applyResponse()`, `meq.Session.apply_response()`), every direction through one factorisation, each input kind against differenced resolves at MEQ's accuracy target and the module against the C++ call to the bit (→ **[M-595](MEASUREMENTS.md#m-595)**); at the held state, not yet at a snapshot (§4.3, `TODO`) |

**Deferred under the mirror focus**, being the tokamak's: CE-2 to CE-5 and
CE-7 (the limited and diverted machines, the X-point, the sweeps, the
`freegs4e` case); D1's `ψ_ax` hold and its torus check; D3's `q` rows and `I`
knots; §4.5's closed-surface `E'` and its axis limits; D4's tokamak slots.
Also deferred: CE-6's device form of the rotating source (D5); `f_s` and the
anisotropic operator, beyond the interface's shape that DM3 asks for now; D7
and `J^{-T}`.

### 8.5 MC-7's design: the content-driven source

MaNTA hands MEQ each species' content, `T_s`, `ω` and `φ( ψ_N, s )`
(DM3, DM6). MEQ finds the equilibrium whose own integrals hold the
content. With `φ` uniform along the lines there is no border unknown
beyond `ψ_inner`, `ψ_bnd` and the midplane gauge's knots. With `φ` varying
along them, `N_s` joins the border and the band is re-solved inside each
residual evaluation, both temporarily, until MC-7b (§8.5.2). Everything
below is exact in the residual and in the Jacobian, except where §8.5.6
says it is not.

#### 8.5.1 The source from the contents and `φ`

Each species is Boltzmann along its lines at MaNTA's `φ`. Its density is

    n_s( R, z ) = N_s( Ψ ) exp A_s,
    A_s = [ m_s ω²( R²/2 − W ) − Z_s e ( φ( Ψ, σ ) − φ( Ψ, 0 ) ) ]/T_s,

with:
- `W( Ψ ) = R_0²/2`, the midplane gauge's crossing through its knots;
- `σ` the point's normalised arc length along its line;
- `φ( Ψ, 0 )` the potential at the midplane.

So `A_s` vanishes at each line's midplane crossing, and `N_s` is the
midplane density.

**The source is `F = μ0 R² Σ_s ∂p_s/∂ψ |_{R, φ} + g g′`, with
`p_s = n_s T_s`.** It is force balance with no closure in it. For species
`s`, `−∇p_s − Z_s e n_s ∇φ + m_s n_s ω² R ∇R = −( ∂p_s/∂ψ |_{R,φ} ) ∇ψ`
identically, since `∂p_s/∂R = m_s n_s ω² R` and `∂p_s/∂φ = −Z_s e n_s`.
The sum over species against `j × B` is `F`.

This needs no quasineutrality. RoPP's `∂p/∂ψ |_R` equals it only where
`Σ Z_s n_s = 0`, which holds at MaNTA's converged state and not at every
iterate. So **`F` reads `φ`'s value at the point and never its
derivative**. Only the Jacobian differentiates `φ`.

Per species, with `h = R²/2 − W` and primes in `Ψ`:

    F_s = ( μ0 R²/span ) e^{A_s} Q_s,
    Q_s = N′ T + N T′( 1 − A ) + N ( 2 m ω ω′ h − m ω² W′ + Z e φ_0′ ),

where `φ_0 = φ( Ψ, 0 )`. The class is `meq::ContentSource`, an MFEM-free
`NormalisedSource`.
- Its `T_s`, `ω` and `g g′` are the session's tables in their slots.
- Its `N_s` tables are installed by the solver (§8.5.3).
- Its `W` is the gauge's, through `setMidplaneCrossing()`.
- It supplies `crossingDerivatives()`, the cut rule's inside forms and
  slopes, and `normalisationDerivatives()`. The last is `NormalisedMHDSource`'s
  algebra with `H′ = span · dF/dψ`.

#### 8.5.2 `φ( ψ_N, s )` on MEQ's lines

- **In `Ψ`.** `φ` is a Hermite cubic through MaNTA's values and
  `ψ_N`-slopes. It is re-knotted from `ψ_N` to `Ψ = 1 − ψ_N` by
  `profileFromTable()`, and extended past the band by MC-3's held map.
- **In `σ`.** Between nodes it is the barycentric polynomial of each half's
  CGL nodes (`meq::LinePotentialTable`).
- **At a quadrature point, `σ` comes through a seam,
  `meq::LineCoordinateMap`.** The seam gives `σ( R, z )` with
  `∂σ/∂R` and `∂σ/∂z`; the cut rule's slopes read those.
  - **Its production implementation is the inverse band's**,
    `meq::BandLineCoordinates`. It reads `( ψ, σ )` by
    `bandCoordinatesAt()`, where the band's `σ` is the whole line's
    normalised arc length. It converts to MaNTA's per-half
    `s = ( σ − σ_0 )/( 1 ∓ σ_0 )`, with `σ_0( ψ )` each `ψ` node's root of
    its line's `Z`. Its tangent along a `BandDataDirection` takes `σ`'s
    from `BandCoordinatesTangent` and `σ_0`'s from the band's node motion.
    Against the circle's closed form with asymmetric ends: `s` to 1.8e-7,
    its slopes to 2.6e-6, its tangent to 2.4e-10 of a Richardson
    difference (`BandLineCoordinatesTests`).
  - **Where `φ` varies along the lines, the band is re-solved inside each
    residual evaluation (`meq::ContentBand`).** This is a TEMPORARY
    exception to "one Newton", the user's decision of 2026-11-26. The fix
    is MC-7b: the band's nodes as Newton unknowns. **It is work in
    progress, stopped by the user:** `meq::Run` refuses a `φ` varying along
    lines by name, and what stands and what remains are in `TODO`.
    - Before each residual, the band is solved on the iterate's `ψ̃`. That
      is `ψ*` and `q*` reconstructed at the iterate's own frozen `τ`, then
      interpolated.
    - The labels, `N` and `W` are the ones in force. The counts are the
      session's frozen ones, and the start is warm from the last band.
    - The band's interior `F` is the content source's at each node's own
      `s` (`InverseBandProblem::sourceHalfSlope`). Each line's `σ_0` is
      found from the iterate at every evaluation, as a point inversion of its
      own `Z( σ )`. The band's Jacobian carries
      `dσ_0/dZ_l = −L_l( σ_0 )/Z_σ` exactly, so the band stays one Newton
      with no unknown beyond `X`.
    - Each plasma point's `s` is then read through `BandLineCoordinates`,
      primed once per evaluation.
    - The step carries `s`'s state dependence through the band's tangent
      (§8.5.4), so Newton stays quadratic.
    - The family the session serves is solved with the same `F`, so at
      convergence the inner band is the family's band.
  - **Beyond the band in `ψ`** (`ψ_N` within `α` of a label, where the
    plasma's points reach and the band does not), `( ψ, σ )` is the band's
    polynomial map extrapolated, inverted by Newton from the nearest edge
    node. The extrapolation reaches `α/( 1 − 2α )` of the band's width
    beyond each edge, 0.095 at `α = 0.08`. `N_s` vanishes towards each
    label. A point whose inversion does not settle is refused by name.
    This is a stated limit.
  - **Each line's `s` is kinked at `σ_0`**: it is `C^0` there, as MaNTA's
    per-half `φ` is. The band's `σ` domains split at `σ = 0`, so on a line
    with `σ_0 ≠ 0` the band loses its spectral rate at the kink. This is
    measured on the asymmetric circle (`BandLineCoordinatesTests`). The
    fix, domains split at `σ_0`, is in `TODO`.
  - **Under the following `τ`**, `ψ̃` moves with `τ`, and `τ` moves with
    `F`'s `N` and `s`. `N`'s motion is carried (§8.5.6); `s`'s is owed
    (`TODO`), and the inner band's step refuses the following `τ` by name.
  - The library carries a closed-form map for the tests.
- **A shift of `φ` by a flux function `c( Ψ )` moves no density.** It
  cancels in `A_s` exactly. It moves `F` only through the electric force on
  the net charge, `μ0 R² c′ Σ_s Z_s e n_s`, which vanishes where `φ` is
  quasineutral. So MaNTA's gauge for `φ` reaches MEQ only while MaNTA's `φ`
  and MEQ's densities disagree on quasineutrality.

#### 8.5.3 `N_s` explicit, from the contents

`N_s( Ψ ) = Σ_k N_k ℓ_k( Ψ )`. The `ℓ_k` are the Hermite basis on the content
table's knots, extended to the labels by the band map; the map vanishes
like a density.

**The content rows are Galerkin moments**, one per basis function:

    Σ_k M_jk N_k = b_j,
    M_jk = ∫_plasma ℓ_j ℓ_k e^{A_s} dV,
    b_j  = ∫ ℓ_j Ñ_s dψ_N,

where:
- `dV = 2π R dR dz`, and `∫ ℓ( Ψ ) n dV = ∫ ℓ dN` whatever the labels;
- **`Ñ_s = V′⟨n_s⟩`** is MaNTA's content, extended by the band map:
  - `V′ = dV/dψ_N`, with `dV/dψ = 2π ∫ dl/B` for `ψ` per radian;
  - `⟨·⟩` is the flux-tube average between the throats, weight `dl/B`;
  - with `g ≠ 0` the weight is `dl_p/B_p`;
  - MaNTA's `V′⟨n_s⟩` per unit `x` is this times `1 − 2α`;
- `b_j` is linear in MaNTA's state and exact on the Hermite pieces.

Why this form rather than lines or shells:
- **The weights are smooth.** The region is the plasma the residual already
  integrates, on its own rule. That rule is cut at the two labels, where
  each density vanishes by the band map, so the content rows have no edge
  term.
- **`M` is symmetric positive definite.**
- **The total content is reproduced exactly.** The value basis sums to one.

The alternatives are reply question 2's:
- a line per MaNTA label (collocation), which needs the band's lines and
  their tangent;
- a shell per MaNTA cell, which cuts the mesh at every MaNTA face and so
  makes doubly cut elements. MC-7's "element two levels cut" arises only
  there.

**`M` is read from the volume through smooth weights only.** The products
`ℓ_j ℓ_k` are kinked at every knot, and the content's knots may be finer
than the mesh's elements across the band. Element quadrature of `M_jk`
directly then errs at `O( 1 )` per element: measured on the session's lines,
`N_s` 13% to 25% off each line's own quadrature, worse as the knots double.

Since `ℓ_j` reads the point through `Ψ` alone, `M_jk = ∫ ℓ_j ℓ_k W( Ψ ) dΨ`,
with `W dΨ = ∫_shell e^{A_s} dV`. `W` is smooth: `2π |span| ∫ e^A dl/B` along
each line. The plasma gives `W`'s Legendre moments against a weight
vanishing at both labels:

    μ_m = ∫ q P_m( 2Ψ − 1 ) e^{A_s} dV = ∫ q P_m W dΨ,   q = Ψ²( 1 − Ψ )²,
    W = Σ_n c_n P_n,   Σ_n Q_mn c_n = μ_m,   Q_mn = ∫ q P_m P_n dΨ,
    M = Σ_m μ_m G^m,   G^m = Σ_n ( Q⁻¹ )_nm H^n,   H^n_jk = ∫ ℓ_j ℓ_k P_n dΨ.

So `W` is the `q`-weighted least-squares fit to its moments: no `1/q`
amplifies its error near a label. Each `G^m` is exact in 1-D by Gauss on
each knot interval, and fixed for the rows. The state reaches `M` through `m ≤ p` smooth moments a species.
`p`, `contentMomentDegreeDefault`, is a parameter, measured against each
line's own quadrature.

**The moments are read on their own rule**, of order `( p + 4 ) k + 1`,
the weights' degree (`contentMomentRuleOrder()`). It is capped at 25,
MFEM's last tabulated triangle rule. The residual's own rule, `2k`, reads
the weights short of their degree, and on a coarse mesh that made `k = 3`
worse than `k = 2`.

**The volume route is the first coupled run's, at its measured accuracy**
(the user's decision of 2026-11-26). Each line's own content is not held
exactly; it differs from MaNTA's by the rows' error
(`RunSession`'s `theDeliveredContentsConvergeToTheContentsAskedFor`,
→ M-SESSION-16):
- about 1e-2 at `k = 2` (`p = 8`) and 2e-3 at `k = 3` (`p = 12`), worst at
  the band's outer edge, `ψ_N = 1 − α`;
- the gap does not fall as `h` is refined: `W`'s fit sets it;
- it plateaus near 1e-3 as `p` rises past 16, for a cause not identified.

**High-accuracy runs need MC-7b.**
- **Each line's delivered content is returned as a diagnostic**:
  `EquilibriumSnapshot::deliveredContents`, `Snapshot.delivered_contents` in
  Python. On each of the session's lines it is
  `2π |span| ∫ n_s dl/B`, with `n_s` the source's own at the line's nodes.
- **The per-line route is MC-7b.** `N_s` is collocated at MaNTA's labels
  from each line's own integral, through the band's lines, with the band
  in the Newton.

**Explicit per evaluation.** Before every residual evaluation, at the
state, labels and gauge knots in force, the solver:
1. assembles each species' moments `μ` over the plasma's quadrature points,
   and `M = Σ μ_m G^m`;
2. solves `M N = b` by Cholesky;
3. installs `N_s` in the source.

**This is an explicit linear solve per residual evaluation, not an
iteration.** `N` is a closed-form function of the state, `M( x )⁻¹ b`, which
keeps it inside "one Newton": nothing converges inside it.

Then `dN = −M⁻¹ Σ_m ( G^m N ) δμ_m`, with each `μ_m` reading the state
through `Ψ` in its weight and in `A_s`, and through the gauge's `W`. Its rows
`∂μ_m/∂x`, with the cut rule's motion on a cut element, are the only
covectors assembled; `∂( M N )_j/∂x = Σ_m ( G^m N )_j ∂μ_m/∂x`.

#### 8.5.4 The one Newton: a rank-K correction, no new unknowns

The residual with `N` inside is `R( x, N( x ) )`. Its Jacobian is
`J + C Vᵀ`:
- `J` is the field Jacobian at fixed `N`.
- `C_k = ∂R/∂N_k` is assembled as `applyTableDerivative()`'s columns are,
  from `dF/dN_k`.
- `Vᵀ = ∂N/∂x = −M⁻¹ B`.
- `B_j = ∂( M N )_j/∂x` is the covector of the content integrand's
  `ψ`-derivative on the potential dofs, `addSourceColumns()`'s scatter.

Every back-solve the bordered step makes is then corrected by Woodbury:

    z ← z − Y S⁻¹ ( Vᵀ z ),   Y = J⁻¹ C,   S = I + Vᵀ Y.

`Y` is K back-solves, queued in the same blocked `ArrayMult` as the
residual and the border columns.

The border columns of `ψ_inner`, `ψ_bnd` and the gauge's knots gain
`C ∂N/∂p = −C M⁻¹ ∂( M N )/∂p`, since `M` reads both labels and `W`.
Algebraically this is the bordered elimination with `N` in the border and
its rows satisfied at every iterate. It costs the same K back-solves.
Nothing about it is a second loop.

`K = Σ_s 2 × knots`; three species on 17 knots is about 100. The gauge's
32 is the measured precedent (§4.8).

A trial step recomputes `N` at the trial state, and the merit reads only
the field and the existing borders.

#### 8.5.5 `∂R/∂( contents )`, `∂R/∂φ`, `∂R/∂T`, `∂R/∂ω`, at fixed state

Each has two parts: the source's direct derivative, and the chain through
`N`, `C δN`.

- **Contents.** `F` does not read `Ñ`, so there is no direct part.
  `δN = M⁻¹ δb`, and `b` is linear in `Ñ`.
- **`φ`.** The direct part reads `φ` at the point, at `σ = 0` and its slope
  there:
  `δ( e^{A} Q ) = e^{A} [ ( Q − N T′ ) δA + N Z e δφ_0′ ]`, with
  `δA = Z e ( δφ_0 − δφ )/T`.
  The chain part is `δN = −M⁻¹ δ_φ( M ) N`.
- **`T` and `ω`.** The direct part is each table's `dF/dT` through
  `tableWeights()`. The chain part goes through `M`'s exponent.

Each is checked against a central difference of the residual with `N`
explicit, in a direction of each kind. A uniform shift of `φ` along a line
must give zero.

#### 8.5.6 `N` in the border, and `s`'s chain, where `φ` varies along lines

With `φ` varying along the lines, `F` reads `s`, and `s` is the band's
(§8.5.2). The band reads `F` at its nodes, and so reads `N`. `N`'s rows
read `s` through `e^{A( s )}`. So `N` is no closed form of the state.
**`N` joins the border, TEMPORARILY, with the inner band solve**
(`setContentBordered()`, on wherever a band is set). Its rows
`M( s( x, N ) ) N − b` are residual rows: they enter the merit relative
to each species' `max |b|`, scaled to the cold merit, and the line search
moves `N` with every other border. Under MC-7b, with the band's `X` as
Newton unknowns, `N` is explicit again. Where `φ` is uniform the bordered
form can be selected, and it solves as the explicit one does.

The step solves the augmented system

    [ J + U_f D_f   E ] [ y ]   [ R   ]
    [ B + P D_f     A ] [ n ] = [ r_N ]

where:
- `D_f` is `ψ̃`'s functional at the band's flux nodes: a direction's
  `ψ*`, `q*` reconstructed at the fixed `τ`, interpolated, and read there;
- `U_f = (∂R/∂s) Ŝ_f` are the flux data's columns, `Ŝ` being `s`'s motion
  at every plasma point through the band's tangent
  (`BandLineCoordinates::PointTangent`);
- `E = C + (∂R/∂s) Ŝ_N`, `Ŝ_N` the band's response to `F`'s motion with
  each `N` entry at its source nodes;
- `A = M + (∂( M N )/∂s) Ŝ_N` and `P = (∂( M N )/∂s) Ŝ_f`.

`J⁻¹` of `U_f` and `E` comes from the same blocked solve. The small system
on `( f = D_f y, n )` is then dense, of size `n_f + K`:
- each border's column gains its `s`-column `(∂R/∂s) Ŝ d_p`, `d_p` being
  the band's levels and its source motion with `p`;
- each border's rows' right-hand side gains `(∂( M N )/∂s) Ŝ d_p`.

The band's own `σ_0` coupling is inside its tangent (§8.5.2), so no
further system is needed. The cost is `n_f + K + 2 + n_knots` extra columns
a step, and one reconstruction for each solved column's `D_f`. `linearise()`
carries the same terms with `N` eliminated: `J + U_f D_f + E V`, with
`V = −A⁻¹( B + P D_f )`.

**Under the following `τ`**, `τ` reads `c = ( 1/R ) dF/dψ`, so every
column's face term reads `d( dF/dψ )` along it, exact from the source
(`ContentSource`'s forward-mode pass through `H` and `H′`): Newton's face
slope `d²F/dψ²`, the labels' and the gauge's columns, `C`'s columns
through `N`, `N′` and `N″` against `ℓ_k`, `ℓ_k′` and `ℓ_k″`, and `φ`'s, `T`'s
and `ω`'s. Where `φ` is uniform along the lines that is all of it. Not
carried yet: `s`'s motion, in the face term and in the reconstruction `D_f`
reads (§8.5.2, `TODO`).

#### 8.5.7 Device routes

- **Assembling `M` and the rows `B`** are point loops over the source
  rule. Where the solver's device point route is open, they take it, as
  `addSourceColumns()` does: the points' `R`, `z`, `ψ` and weights from a
  kernel, and the scatter back on the device.
- **The source itself is evaluated on the host**, as the rotating
  source's is. It has no device form (CE-6, deferred under D5).
- **Under a Device, a content-driven source is refused by name**, as the
  rotating source is on the cut rule. A session refuses a Device anyway
  (D5).

#### 8.5.8 Acceptance, and what it does not cover

Double only for now; single is postponed with the single work (`TODO`).
Every tolerance is derived from `[accuracy] Target`. The numbers are in
→ **[M-SESSION-16](MEASUREMENTS.md#m-session-16)**.

1. **The contents reproduced** (`ContentDrivenMirror`). From the vacuum, to
   Newton's tolerance, quadratically: on the fixed rule, the cut rule, the
   following `τ`, and with `φ` along lines on a fixed map. The control
   without the rank-K correction is linear. **Met.**
2. **Each line's own content** (`RunSession`'s
   `theDeliveredContentsConvergeToTheContentsAskedFor`). The delivered
   content's gap from the content asked for is printed, and is checked at
   PlasmaSize 0.1 and 0.05 for two things:
   - it is under the route's measured floor at its moment degree;
   - `k = 3` is no worse than `k = 2`.

   Contents held line by line are MC-7b's.
3. **The derivatives at fixed state.** `∂R/∂( contents )` and `∂R/∂φ` within
   their ladders, and the content rows against their moments differenced.
   **Met.**
4. **`linearise()` with `N` inside**, against two content solves
   differenced. **Met**, at a fixed `τ` and under a following `τ` that binds
   (`θ = 200`; at the host's `θ = 10` this state's `τ` sits at its floor),
   the derivatives' ladders there too (→ **[M-595](MEASUREMENTS.md#m-595)**).
5. **`φ` varying along lines, the inner band** (§8.5.2, §8.5.6), work in
   progress (`TODO`); the bordered form's agreement is met:
   - the bordered form solves as the explicit one where `φ` is uniform;
   - on the cut rule, Newton is quadratic, beside the fixed map's control;
   - `linearise()` carries the `N` borders;
   - its cost per residual is printed.

   Then the same under the following `τ`, and through a session.

It does not cover:
- **Quasineutrality of MaNTA's `φ` at a coupled state.** That needs MaNTA's
  line solve: MC-8.
- **`f_s`.** That is AN-7.

#### 8.5.9 The interface with MaNTA, as agreed

This subsection carries MaNTA's proposal (*The distribution function MaNTA
hands MEQ*, 2026-11-21) and MEQ's reply to it
(`../manta/MEQ-DISTRIBUTION-INTERFACE-REPLY-FROM-MEQ.md`, 2026-11-25), with
the user's decisions on both.

**The architecture.**
- MaNTA controls the transport solve and carries everything between gffp
  and MEQ. MEQ never calls gffp, and gffp never calls MEQ.
- MaNTA evolves `V′⟨n_s⟩`, `V′^(5/3) U_s` and `Iω`.
- gffp gives, on each surface's line, the near-loss-boundary correction to
  the Maxwellians and the pickup tail.
- MEQ receives the distribution and returns the field.

**What binds MEQ.**
- **MaNTA owns the exact moments.** A thermal species is a Maxwellian plus
  a `δf_s` that carries no density, no energy and no angular momentum,
  tube-averaged. MEQ never moves a Maxwellian's parameters on `δf_s`'s
  account.
- **MaNTA owns `φ`** (DM3, DM6). MEQ reads `φ( ψ_N, s )` at its own lines' `s`
  through the band's `σ` (§8.5.2) and runs no line solve. Quasineutrality
  is MaNTA's. MEQ reports `Σ_s Z_s n_s` along each line as a diagnostic.
- **The coupling is leading order in `τ_SD/τ_E ~ G ρ*²`.** So:
  - `f` is a function of `ψ`, not of `P_φ`;
  - `f` carries no memory: each call's `f` is whatever MaNTA hands over;
  - no merged `( ψ, E, μ )` transport form is expected.

**Per species, a numerical part `f_s` plus a sum of analytic Maxwellians.**
An isotropic species is one Maxwellian and `f_s = 0`. A non-empty `f_s` and a
second Maxwellian are refused by name until AN-7.
- **A Maxwellian.** It is given by its content `V′⟨n_s⟩` (§8.5.3), with
  `T_s` and `ω`, each with its `ψ_N`-slope from MaNTA's HDG gradient
  unknowns, never differenced.
  - The content replaces MaNTA's proposed prefactor `n̂_s`, which needs the
    geometry MEQ has not produced when `Solve` is called. It is the user's
    approval of the reply's §2.1.
  - MEQ evaluates the Maxwellian in closed form along its lines, with
    `Δ_s = 0`.
  - Beyond `α`, the content is MC-3's vanishing extension of the band's
    edge.
- **`f_s`, as gffp holds it.** gffp is an HDG code, so on each surface
  `f_s( E, μ )` is a polynomial on each cell of its `( E, μ )` mesh, and
  `v_∥ = 0` is a boundary of that mesh.
  - MaNTA hands over the cells with their geometry, each cell's
    coefficients in a stated basis, and `∂f/∂ψ_N` at fixed `( E, μ )` in the
    same form, the mesh's motion included.
  - The cell count, the connectivity and the degree are fixed for the
    session. The geometry and the coefficients change per call.
  - MEQ integrates each cell exactly in `v_∥` at each point's `|B|` and `φ`,
    splitting a cell where the point's turning surface
    `E = μ|B| + Z_s e φ` crosses it. Away from the chart's reference point
    it does cross cells.
  - `meq::NumericalDistribution` has this shape.
- **Several tabulated components of one species on one mesh** arrive summed
  by MaNTA. Components on different meshes, such as a pickup's and the
  thermal `δf`, stay separate.
- **Electrons are kinetic as well**: a Maxwellian and a `δf_e`.
- **A pickup species** is a tabulated component with its own `f`.

**Derivatives.**
- MEQ owes derivatives with respect to its own inputs only. gffp's
  sensitivities and mirror-physics's `∂p/∂( state )` stay on MaNTA's side.
- At tier 1, MaNTA contracts gffp's sensitivities first, about 60 a surface.
  MEQ then receives one tangent of each input along each `δp`: `δÑ_s`,
  `δT_s`, `δω`, `δφ`, and `δf_s` with its `ψ_N`-derivative. MEQ returns
  `dg = G′ δp`, several `δp` in one blocked solve where MaNTA has them.
- No dense functional `∂R/∂f`, and no residual derivative: MEQ's residual
  is internal.
- `G′ᵀ` is deferred (§4.4).
- Nothing is finite-differenced across surfaces on either side.
- The chain from MaNTA's fixed `ψ_N` to fixed `ψ` is MEQ's, through the two
  labels as border unknowns.
- MaNTA's gffp scheme ("Mode B": gffp solved once per outer Newton step,
  `f_k + f′_k ( p − p_k )` at every residual between) is an input that
  changes smoothly with the state, which is all MEQ's Newton needs.

**Layout, units, session and call.**
- **Layout.** Every quantity is a `meq::BandProfile` block on the band's
  `ψ_N` knots, with values and `ψ_N`-slopes.
  - `φ` has width the `s` node count: DM4's CGL nodes per half, sharing
    `s = 0`.
  - A Maxwellian's quantities have width 1.
  - `f_s`'s geometry and coefficients have width a surface's mesh.
- **Units.** SI:
  - `T` in J, `φ` in V, `ω` in rad/s;
  - `E = ½ m_s |w|² + Z_s e φ( ψ_N, s ) − ½ m_s ω( ψ )² R²` in J, `w` the
    velocity in the frame rotating at `ω`;
  - `μ` in J/T;
  - `f_s` in s³ m⁻⁶, with `n = ∫ f d³v`;
  - `ψ` in Wb/rad.
- **Fixed for the session.** These are refused by name if they change:
  - the species, with their masses and charges;
  - each species' component structure;
  - whether a Maxwellian is stated by content or by density;
  - `α`, and MaNTA's labels;
  - the `s` nodes;
  - each mesh's cell count, connectivity and degree.
- **Per call.** Every value and slope, and each mesh's geometry and
  coefficients.

**What MEQ returns.**
- **At tier 0:**
  - the snapshot;
  - DM4's slots at MaNTA's labels;
  - as diagnostics: each species' `n̂_s` and midplane density per line, the
    contents MEQ's own integrals deliver, and `Σ_s Z_s n_s` at the line
    nodes.
- **At tier 1:** `dg = G′ δp` (`meq.Session.apply_response()`): DM4's
  slots per line -- `psi`, `dpsi_dx`, `R_mid`, `B_mid`, `dR_mid_dx`,
  `Vprime`, `L_par_lower`, `L_par_upper`, the throats' `R` and `B`, and
  `R_j`, `Z_j`, `B_j` at the `s` nodes -- with `ψ_inner`, `ψ_bnd` and the
  gauge's knots, for directions in `δÑ_s`, the band slots of `T_s` and `ω`,
  a uniform `δφ`, and tables by slot (`Session.response_inputs`).

**Open, with MaNTA** (the reply's §3):
1. whether `ω` is a variable of MaNTA's state, as `φ` is, or MEQ should take
   `L`;
2. in what sense MEQ holds the content: per line, per cell, or Galerkin in
   MaNTA's own weak-form basis;
3. `∂φ/∂ψ_N` at fixed `s`, exactly;
4. whether `MirrorPlasma`'s density variable is exactly `V′⟨n⟩` with
   `V′ = dV/dx`;
5. gffp's cell geometry, basis and degree;
6. whether MaNTA forms `T_s` itself;
7. whether every species is handed with `Σ_s Z_s Ñ_s = 0`.
