# Free boundary: HDG inside, an exact exterior operator outside

**`CLAUDE.md`'s free-boundary half.** `CLAUDE.md` is the maintainer's index and
is authoritative on anything not about free boundary; `CLAUDE_HDGGS.md` has the discretisation, the sign
conventions, the orderings and the Newton machinery this campaign inherits
rather than owns, and `CLAUDE_INVERSION.md` and `CLAUDE_FLOW.md` are the other
two campaigns.

**`docs/free_boundary.rst` is the formulation as MEQ implements it** — the
exterior on a semicircle, the coupled system and its borders, the axis, the
plasma support, the conductors outside `Γ` — and `docs/configuration.rst` has the
keys. This file is the maintainer's companion: what each stage delivers, the
traps, and the measurements behind both. `ROADMAP.md` item 8 is where free boundary sits in
the priority order.

**Measurement tables live in `MEASUREMENTS.md`** under stable `M-nn` anchors,
reached by the `→ **[M-nn](MEASUREMENTS.md#m-nn)**` lines below. **Do not
renumber the anchors.**

**The standing rules are `CLAUDE.md`'s.** Every stage ends at a **measured**
number rather than at "it runs". The file is written in the present tense: what
is, what is open and what the rule is, with no history.

**The stages.** The labels are cited across `src/`, `tests/`, `examples/` and
`tools/`; this table is what each names.

| label | what it built or answered | where it lives |
|---|---|---|
| **FB-A** | The axis: a vacuum solve on a mesh reaching `R = 0`. `ψ` keeps `k+1`, `q` loses about half an order, the trace conditioning grows as `O(1/h)` | `tests/convergence/AxisConvergence.cpp`, `tests/analytic/VacuumHarmonic.hpp`; *FB-1a and FB-A* below, → [M-13](MEASUREMENTS.md#m-13) |
| **FB-0** | `meq::ExteriorDtN`: the Gegenbauer basis, the DtN symbol and the mass on a semicircle, MFEM-free, checked against a current loop and against CEDRES++'s boundary form | `src/meq/ExteriorDtN.{hpp,cpp}`, `tests/unit/ExteriorDtNTests.cpp`, `tests/analytic/CurrentLoop.hpp` |
| **FB-1** | The whole coupling on a vacuum with an exact answer: the columns `P`, the transmission row, the datum on `Γ_h`. **FB-1a** solves the half-disc with the exterior datum given; **FB-1b** recovers the coefficients from the transmission condition | `GradShafranovSolver::exteriorTraceColumns()`, `exteriorTransmissionRows()`, `setExteriorDatum()`; `tests/convergence/FreeBoundaryCoupling.cpp`, `tests/analytic/ExteriorMatched.hpp` |
| **FB-2** | A prescribed current: the coil source `F = μ₀ R j_φ` and Ampère's law on the solve | `meq::Coil`, `meq::CoilSet`, `meq::CoilAugmentedSource`, `[[coils]]`; `tests/unit/CoilsTests.cpp`, `examples/coils-rectangle.toml`; *FB-2* below |
| **FB-3** | `ψ_bnd` as an unknown: `setNormalisation( ψ_ax, ψ_bnd )` and the second border row | `NormalisedSource`, `GradShafranovSolver::setBoundaryFluxPoint()`, `[boundary.limiter] R, Z`; `HighBetaConvergence`; *`ψ_bnd`: settable, an unknown* below |
| **FB-4** | The moving plasma support, with no cut rule: the order is capped by the profile's edge order `j`, `k+2` exactly when `k ≤ j`, no cut rule, and `j ≥ 1` a precondition on the fixed rule; the library's cut rule (`EDGE-NEWTON-PLAN.md`, CE-2) solves `j = 0` | `[source] ConfineToPlasma`; `tests/convergence/PlasmaEdgeConvergence.cpp`, `tests/analytic/PlasmaEdge.hpp`; *The plasma edge caps the order* and *At `j = 0`* below |
| **FB-5** | The augmented Newton as one bordered solve over the `N` exterior coefficients, `ψ_ax` and `ψ_bnd`, and adaptivity through it with `η₆` | `GradShafranovSolver::setExteriorCoupling()`, `solveWithNormalisation()`, `ResidualEstimator::setExteriorCoupling()`, `[boundary.exterior]`; *FB-5* below |
| **FB-6** | Agreement with `freegs4e`'s limited tokamak, a different algorithm on the same machine; the limiter constrained at the point asked (`ExactPoint`) and found on a meshed surface (`LocatedContact`) | `examples/limited-tokamak.toml`, `examples/limiter-halfdisc.toml`, `DriverAcceptance::theDriverSolvesALimitedTokamak`, `tests/convergence/LimiterCurve.cpp`, `tools/freegs4e-benchmark/`; *FB-6 is beaten* below, → [M-02](MEASUREMENTS.md#m-02) |
| **FB-7** | Conductors outside `Γ`, through the coupling rather than the mesh: `ψ = ψ_coil + ψ̃`, no new unknowns; and `meq::CurrentFilament` | `meq::ExteriorCoilSet`, `GradShafranovSolver::setExteriorConductors()`, `CoilSet::gradPsi`; `FreeBoundaryCoupling.cpp`; *FB-7* below |
| **FB-R** | The two discrete equilibria the initial `ψ_bnd` selects, which stay distinct under refinement | `GradShafranovSolver::setBoundaryFluxInitial()`, `tests/convergence/DivertedMachine.hpp`; → [M-132](MEASUREMENTS.md#m-132); the rest is in `TODO` |
| **FB-S** | An X-point on the plasma edge, which costs the approximation no order | `PlasmaEdgeConvergence::anXPointOnThePlasmaEdgeCostsTheApproximationNothing`; *An X-point on that edge* below, → [M-133](MEASUREMENTS.md#m-133) |
| **FB-T** | What `theTwoBordersConvergeTogether` depends on: a prescribed current moves confinement off zero without curing it, and which radii close moves by the take | `FreeBoundaryCoupling::confinementWithAPrescribedCurrentIsTheFourthCell`, `disabled()` in the suite and run by name — its one assertion is `theTwoBordersConvergeTogether`'s; → [M-134](MEASUREMENTS.md#m-134), [M-354](MEASUREMENTS.md#m-354); the rest is in `TODO` |
| **XP-0** | The X-point located as a root of `q_h` against a closed form, unseeded, at the order the flux converges at | `meq::CriticalPointFinder::sweep()`, `Soloviev::nstx()`; `tests/convergence/CriticalPointConvergence.cpp`; *XP-0* below |
| **XP-1** | The support as the connected component holding the axis: a flood fill with a watershed over the straddling band | `meq::PlasmaComponent`, `GradShafranovSolver::refreshPlasmaComponent()`, `PlasmaConnectivity::Component`; `tests/convergence/PlasmaConnectivity.cpp`, `tests/unit/PlasmaComponentTests.cpp`; *XP-1* below |
| **XP-2** | `ψ_bnd` from the located X-point as an outer fixed point, with the support frozen within each solve | `NormalisedSource::freezePlasmaEdge`, `GradShafranovSolver::setPlasmaSupportFrozen()`; `tests/convergence/XPointOuter.cpp`, `DivertedMachine.hpp`; → [M-82](MEASUREMENTS.md#m-82) |
| **XP-3** | The three-row border `(R_X, z_X, ψ_bnd)` inside the same Newton; the corner block exact, no extra backsolve | `GradShafranovSolver::setXPointBoundary()`; `tests/convergence/XPointBorder.cpp`; *XP-3* below, → [M-86](MEASUREMENTS.md#m-86) |
| **XP-4** | A diverted machine from a file against `freegs4e`, neither code told where the null is | `examples/diverted-tokamak-xpoint.toml`, `[boundary.xpoint]`, `[solver] PlasmaSupportSweeps`, `DriverAcceptance::theDriverSolvesADivertedTokamak`; *XP-4* below, → [M-87](MEASUREMENTS.md#m-87) |

## Free boundary: MEQ SOLVES A MACHINE CASE, AND IT AGREES WITH freegs4e

**`ROADMAP.md` item 8**. **MEQ solves a
free-boundary tokamak equilibrium and reproduces an independent code's answer.**

**THE CASE IS `freegs4e`'s LIMITED CIRCULAR TOKAMAK** — vertical-field coils
only, so no X-point exists in range and the boundary is set by a limiter, which
is the one configuration MEQ's pointwise plasma-support test can represent. Same
four coils, same profile shape, same prescribed `I_p = 300 kA`, same limiter
point. MEQ solves it on a **gmsh half-disc with the conductors meshed to**, with
the exterior DtN on a semicircle at `ρ_Γ = 2.4`, and with `ψ_ax`, `ψ_bnd`, the
profile scale and ten Gegenbauer coefficients all unknowns of **one** bordered
Newton.

**AGAINST THE CONVERGED 513² REFERENCE, WITH ITS OWN COIL CURRENTS AND ITS OWN
LIMITER CONTACT** — `k = 3`, **26375 elements**, ten modes, 24 Newton steps:

→ **[M-02](MEASUREMENTS.md#m-02)** — freegs4e, 513² · MEQ · apart

both flux values **inside** the 7.92e-04 the reference itself sits from its own
Richardson limit, and MEQ converged in its own mesh to **3.2e-05**. The scale is
a third quantity predicted from the reference's own metadata rather than fitted.
**And on the SHIPPED 129²-consistent fixture** — `k = 3`, **1905 elements** inside
`Γ`, twenty modes, 8 Newton steps — `ψ_ax = 9.482521e-02` against 9.483141e-02,
**6.5e-05**, and `ψ_bnd` **1.1e-04** (MEASUREMENTS.md M-767).

Free boundary by a Dirichlet-to-Neumann map against free boundary by von Hagenow
Green's functions; HDG Newton against finite-difference Picard; C++ against
Python. **They share the equation and essentially no code.**

**THE TWO CODES DO NOT MODEL THE CONDUCTORS ALIKE BY DEFAULT.** `freegs4e`'s
default `Coil` is an **exact filament** — `controlPsi` is
`Greens( self.R, self.Z, R, Z )*turns`, a point source, and its `area` attribute
only imposes a current-density limit and never enters the field. MEQ's four are
0.1 × 0.1 m **rectangles**. So the 1.3e-04 above is reached *across* a modelling
difference, and with the coils about 0.4 m from the plasma edge the leading
finite-size correction goes as `( w/d )² ≈ 1.6e-02` on the near field.

**THE 2 × 2 — FILAMENT AND SHAPED, ON EACH SIDE — IS COMPLETE.**
`tools/freegs4e-benchmark/shaped.py` rebuilds the REFERENCE with finite
conductors, every filament and solenoid a `freegs4e.shaped_coil.ShapedCoil` on
`conductors.py`'s own rectangle — the same one MEQ meshes — with `fgsref.py
--shaped` the switch; all seven diverted machines converge with it. On the
diverted DIII-D comparison it is worth **5.0× in relative `L2` and 7.2× in
`L∞`**, and **about 2× on the nodes outside the conductors as well**: the
`( w/d )²` correction does not stop at the conductor's edge. The other way
round, the conductor split (*Conductors out of the mesh: the split*, below) lets
MEQ carry the reference's OWN filaments at the reference's own positions, the
driver meshing without them — so `examples/machine-f-diiid.toml` under
`[conductors] Model = "filament"` is the same machine `F_diiid_conventional` is.
It reproduces that reference's `psi_axis` to **2.8e-05**, its magnetic axis to
**0.3 mm** and its X-point to **0.64 mm**, in two Newton steps on **1510
elements** against the meshed route's 4848. Field-wide it reads **2.031e-03
against the meshed route's 4.593e-03** — 2.26× lower on 3.2× fewer elements, and
below the floor [M-111](MEASUREMENTS.md#m-111) records as flat over a 16× range
in dofs while the models differ → **[M-154](MEASUREMENTS.md#m-154)**.

**THE COLD RACE ON THAT MATCHED MACHINE IS LOST ON TIME** →
**[M-155](MEASUREMENTS.md#m-155)**: `race.py F --filament` on a quiet machine
times `freegs4e` at **4.9 s at 129² and 12.9 s at 257²** against MEQ's converging
rungs at **80 to 256 s**, MEQ being the more accurate. Accuracy per dof says
nothing about work per unknown. M-155 is timed with the first support freeze
posed on the remainder rather than the total `ψ_bnd`, which put most of the wall
into sweep 0; re-timing the race with the freeze reading the total is open.

**THE FIRST SUPPORT FREEZE READS THE TOTAL `ψ` AT THE BOUNDING POINT** →
**[M-160](MEASUREMENTS.md#m-160)**. `src/meq/Run.cpp`'s `edgeFluxOf()` supplies
the first sweep's `psi_bnd`; under a subtracting conductor model the grid
function is `psi_p`, and every consumer pairs the value with a **total**
`psi_ax`. Read off the remainder, DIII-D's first freeze is posed with `psi_bnd`
wrong by 2.26× (`psi_c` at the X-point seed is −8.945e-02) and a support of 517
elements against the answer's 1159; the loop recovers by sweep 1, since later
sweeps read `psiAxis()` and `psiBoundary()`, so the remainder shows only as cost.
Read as the total, the filament ladder converges in single-figure Newton steps
per sweep. **A share is a property of the problem**: a profile taken on a
crawling sweep says where that sweep's time went, not where a solve's does.

**THE FROZEN SUPPORT'S OWN COLUMN DOES NOT SAY WHAT IT LOOKS LIKE IT SAYS.**
`517/517` is `plasmaComponentElements()` over `plasmaCandidateElements()` — the
connected fill keeping every element with `Psi > 0` — so it reports that the
fill removed **nothing**, not that the mesh is full: 517 of **6134** elements
carry plasma at the cold guess. Read the series across sweeps, not one ratio.

**OPEN: THE FILAMENT-MATCHED ERROR DOES NOT REFINE.** 9.533e-04 → 9.473e-04
across a 3.3× range in dofs and two degrees, with the model difference exactly
zero. More than half of it is inside the coil boxes — the off-coil column reads
4.2e-04 — and **whose error that is is not established**: `freegs4e` carries a
filament as a source on a finite-difference grid, so its `psi` near one is a
discretisation of a logarithm where MEQ's is the logarithm. The experiment that
separates them is the same run read against the **129²** reference as well.

**EVERY BORDER READS THE TOTAL, AND THE REFERENCE MAKES THAT CHECKABLE TERM BY
TERM**: it saves `psi`, `coil_psi` and `plasma_psi` separately, so the
decomposition MEQ's split is a decomposition INTO has a counterpart for each
term. [M-154a](MEASUREMENTS.md#m-154a) has the three borders this concerns and
the order they interact in: two of the three part-repaired states look like
progress.

**Three things the conversion has to get right, each of which silently
converges if got wrong.** The CIRCUIT TOPOLOGY, because the references come from
an INVERSE solve and flattening a circuit into independent coils hands it more
freedom than the machine has. The `control` flag per conductor, which says
whether that current may move at all. And the rectangles must be
`shrink_to_fit`'s, not fresh ones, or the two codes are still describing
different machines — TCV narrows two conductors and MAST-U six.

**The inverse solve then moves the currents**, up to 38% relative on DIII-D's
F3A, so the MEQ side is regenerated from the shaped `.npz` rather than reused.

**PUTTING `Γ` BETWEEN THE PLASMA AND THE COILS, WHICH WOULD MAKE THE CONDUCTOR
MODEL MOOT BY MAKING EVERY COIL EXTERIOR, IS IMPOSSIBLE ON ALL SEVEN** —
measured: the margin is negative at every centre on every machine, −0.26 m at
best.

**IT IS A REGRESSION, NOT AN ANECDOTE.**
`DriverAcceptance::theDriverSolvesALimitedTokamak` drives the whole thing from
`examples/limited-tokamak.toml` — `[[coils]]`, `[boundary.limiter]`,
`[boundary.exterior]`, `[source] PlasmaCurrent`, `ConfineToPlasma`,
`[mesh] File` and a `gridfunction` guess, all live at once — and gates `ψ_ax`,
`ψ_bnd`, the profile scale and the delivered current, plus the reported
`psi_axis` against the peak of the field the run actually **wrote**. A DRIVER
test rather than a library one because the keys describing a box a file mesh
never builds are driver-side, and a library test sees none of them. **11.0 s
wall, 17.0 s CPU**, and the fixture — the gmsh half-disc with the conductors
meshed to, the two `dp/dΨ` tables and the Green's-function guess — is 216 kB in
`examples/`.

**Cost against the reference, both serial at `MKL_NUM_THREADS=1`**: freegs4e
**24.77 s CPU** for 42 Picard steps over 16,641 grid points; MEQ **19.78 s** for
**7 Newton steps** over **137,100** unknowns (76,040 flux, 38,020 potential,
23,040 trace) with a **23,040**-dof trace system factorised seven times. Eight
times the unknowns and a larger factorisation, slightly cheaper in total, because
`O(n³)` Green's-function boundary conditions are what freegs4e pays per step. A
wall-clock ratio between the two is not a statement about either code; accuracy
per unknown is the only column with meaning.

**A PROFILE TABLE WRONG BY A FACTOR OF THE SPAN IS AN INPUT ERROR NOTHING ELSE
CATCHES.** A normalised table holds `dp/dΨ`; another code's `dp/dψ` arrays are a
factor of `ψ_ax − ψ_bnd` out. With one variable changed and everything else held
— same mesh, same degree, same guess — the mis-scaled table under the nodal
maximum gives **44 Newton steps, `ψ_ax = 2.734289e+00`, scale 9.807e+02**, every
border at machine zero and the current delivered to seven figures, and the
corrected one **8 steps, 9.676040e-02, scale 1.0222**. The three unknowns
conspire: a single dof spiking at the plasma edge, next to nodal values of 0.98,
inflates the span, `Ψ` collapses, and the current border raises the scale by 980
to keep `∫F/R` at `μ₀I_p`. The degree is not the variable. **The tell is the
profile scale**: `O(1)` when the table is right, and nothing else in the output
moves. The second, independent diagnostic is
`CriticalPointFinder::checkAxis()`, which compares the solved `ψ_ax` with the
located O-point; the driver's `checkSolvedAxis` runs it on every converged
answer whose axis is not a prescribed point, with conductors excluded.

**What is still open** is everything that decides WHICH equilibrium a
free-boundary solve reports: a guess that is not already the answer does not
reach it (a cold bump wanders for 200 iterations), and the toy fixture of *The
plasma current is a border unknown* finds a wall-hugging annulus wherever it
converges: at all four coil currents tried at limiter 0.80, and at two of the
four at limiter 0.90, where the other two fail.

The pieces underneath:

| | |
|---|---|
| **FB-A** | the axis, below. `tests/convergence/AxisConvergence.cpp` |
| **FB-0** | `src/meq/ExteriorDtN.{hpp,cpp}` — the Gegenbauer basis, the DtN symbol and the mass, **MFEM-free** so CI gates it. Checked against a current loop built from elliptic integrals sharing no code with it: **1.4e−15** in the trace, **6.9e−14** in the DtN. And against **CEDRES++'s own boundary form** — eq (3.5), a hypersingular double-layer kept in its double-difference form plus a single layer, elliptic-integral kernels throughout — which comes out **diagonal to 1.15e-10** against a scale of 2.56e-01, its diagonal matching `blockEntry( n )` to **3.20e-09**. A boundary integral against a separation of variables, sharing the equation and nothing else — the test that would falsify the whole separation (`docs/free_boundary.rst`, *The exterior on a semicircle*) |
| **FB-1** | `P`, the transmission row, `setExteriorDatum()`, and both halves measured: `ψ` at 1.99/2.99/3.99 on the half-disc with the datum given, and the exterior coefficients recovered from the transmission condition to 1.9e-04, converging at 3.30. `tests/analytic/ExteriorMatched.hpp` is the exact answer |
| **FB-2** | `src/meq/Coils.{hpp,cpp}`, MFEM-free, and the acceptance identity `∮(1/R)∂ψ/∂n dl = −μ₀I` at **3.3e−11** on the exact field, so a discrepancy on a solve is the solve. **And the coils are reachable from a TOML file** — see below |
| **FB-7** | **CONDUCTORS OUTSIDE `Γ`, THROUGH THE COUPLING RATHER THAN THE MESH.** `meq::ExteriorCoilSet` and `setExteriorConductors()`. The exterior problem is linear, so `ψ = ψ_coil + ψ̃` with `Δ*ψ_coil = 0` inside `Ω` — **the interior equation is untouched** — and the conductor enters through `Γ` alone, additively and KNOWN, on **both** halves: `ψ_coil` in the datum and `q_coil·ν` in the transmission row. No new unknowns. Rates **1.980 / 3.409 / 4.069** at `k = 1,2,3` with the datum given, against a datum-removed control **148,165×** larger; **one Newton step** on the coupled path, `\|a\|` at 4.076 and `ψ` at 4.486. And the **interior** route as a control on it, on a second geometry: **1.951 / 3.727 / 3.879** between the two routes, control 6306×. See below |

→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *A coil field, or a value-and-slope match, as FB-1's exact answer*

## `ψ_bnd` reaches every assembly inside the Jacobian window

**`setNormalisation()` IS CALLED WITH BOTH ARGUMENTS EVERYWHERE INSIDE THE
NEWTON LOOP.** `setNormalisation( double )` forwards to
`setNormalisation( psiAxis, 0.0 )`, so a one-argument call inside the window
where `GetGradient()` and every plasma-current assembly are built assembles them
against `Ψ = ψ/ψ_ax` on a support of `{ψ > 0}` instead of the iterate's own. It
is inert wherever `ψ_bnd = 0`, and on `HighBetaConvergence`'s FB-3 case too,
whose **constant** profiles keep the source term out of the Jacobian, so only a
case with `ψ_bnd ≠ 0` and `∂F/∂ψ ≠ 0` can see it: the current row is then told
to **reduce** a current that is short, no damping is a descent direction, and
the line search floors and creeps upward.

**THE MERIT CARRIES EVERY CONSTRAINT.** `augmentedNorm` — the merit the line
search and the stopping rule both use — includes `constraintL` beside both
normalisation constraints: *"BOTH constraints, or the line search is blind to the
one it is not told about"*. The plasma-current constraint is otherwise invisible
to it, and a solve delivering `∫F/R` 15.9% wrong reports a converged-looking
floor.

**`plasmaCurrent()` AND `recoverPeak()` TAKE `ψ_bnd`.** A delivered-current
assertion that evaluates the same formula the solve used checks the solve
against itself — this tree's recorded trap, met from the inside.

**THE ASSUMED ZEROS ARE ZERO**: all 66 off-diagonal corner entries the code
assumes vanish difference to an exact `0.000000e+00`. The exterior constraints
do not depend on `ψ_ax`, `ψ_bnd` or the scale; neither normalisation constraint
depends on the scale or on `a`.

**A CURRENT-CONSTRAINED SOLVE WITH NO COILS AND A FREE PROFILE SCALE DOES NOT
CONVERGE**: the scale runs away to **27.8** and `ψ_ax` to 3.8e-01, inflating the
plasma until it carries the required current in a larger, flatter channel. What
it needs is something that stops the plasma inflating, and freegs4e shows what:
its `ConstrainPaxisIp` fixes **two** quantities — the axis pressure *and* `I_p` —
against two free parameters. MEQ's border fixes one. With one constraint and one
scale the counting is right but the solution is not unique, and Newton has no
reason to prefer the physical branch.

## The plasma current is a border unknown, and it is what makes a moving support solvable

`setPlasmaCurrent( μ₀ I_p )` makes the profile **scale** an
unknown of the same bordered Newton and prescribes the current instead — the
profiles give the current's shape, the border gives its size. It is what
CEDRES++ and FreeGS both do.

**WHY IT IS NOT A CONVENIENCE.** With the amplitude fixed, a confined
equilibrium is a non-linear **eigenvalue** problem: `Λ = A/span²` must be an
eigenvalue of the linearised operator **on the plasma region**, and the region is
itself unknown. Scaling `A` changes nothing, because `span` moves with `√A` and
the reaction ratio is amplitude-independent — the same statement recorded for the
high-β source. With the amplitude fixed, the coupled solve with a moving support
fails from **everywhere** — three limiter radii, two profile exponents, warm
starts, 200 iterations.

**THE JACOBIAN PIECES ARE ANALYTIC** — `∂R/∂λ` is the source term over `λ`,
`∂G/∂x` is `∫(∂F/∂ψ)/R φ_j`, `∂G/∂λ` is `(∫F/R)/λ` — so the constraint costs one
backsolve and three element loops, not a second factorisation.

**AND THE CURRENT ROW OF THE CORNER BLOCK IS NOT DIAGONAL.** `∫F/R` depends on
`ψ_ax` and `ψ_bnd` **explicitly**, through the `Ψ` the profiles are evaluated
at. Without those two entries Newton converges **linearly**, at a clean
geometric contraction of about **0.8 a step** — the signature
`CLAUDE_HDGGS.md`'s *A wrong Jacobian is invisible to a convergence table*
describes; with them the residual at iteration 60 is **1.69e-10** against
7.06e-08. **A linear rate on a Newton method is a Jacobian statement.**

**THE ARGUMENT IS `μ₀ I_p`, NOT `I_p`, DELIBERATELY.** Everything here already
speaks in it: Ampère's law reads `∮q·ν = −μ₀I_p`, `outwardFlux()` returns the
left side, and the constraint is assembled as `∫F/R`, which **is** `μ₀I_p`.
Taking amperes would mean knowing `μ₀` here, and one that disagreed with the
source's own would scale two terms of one equation differently and converge, at
full order, to a machine nobody described — the trap recorded for why a coil block
carries no `Mu0` key.

**WHAT IT DOES NOT GIVE ON THE TOY FIXTURE IS A CORE.** The equilibrium it finds is
a wall-hugging **annulus**: `ψ` rises monotonically from 6.1e-04 at `R = 0.1` to
1.23e-01 at `R = 1.4`, so `{ψ > ψ_bnd}` is the outer shell and `ψ_ax` sits near
`Γ`. Every constraint is satisfied by it — they constrain the current and the
normalisations, and none says the plasma is a core.
`meq::CriticalPointFinder::sweep()` certifies it: exactly **one** O-point in
the whole domain, a maximum at `( 1.3768, +0.0012 )` with `|q| = 4.1e-18`.

**AND A VERTICAL FIELD DOES NOT SUPPRESS THAT BRANCH.** `μ₀I = 0 / −0.05 / −0.10 / −0.20` per coil **all four
converge** at
limiter 0.80, to 1e-11 or better, and at limiter 0.90 the pattern is
FAILED/FAILED/CONVERGED/CONVERGED — the same verdicts at `n = 32`, so these are
discrete solutions rather than mesh artefacts. And the vertical field **does not
make a core**: the O-point moves only `R = 1.377 → 1.298` over `0 → −0.20`, and
at `−0.35` the equilibrium flips past any core onto an axis-hugging branch with
`ψ < 0` across the whole midplane. The scale numbers themselves are confirmed
(`−1.48809e-02` at `R = 0.4` against `−1.14329e-01` at `R = 1.4`), and the
currents are **per coil**. The limited tokamak at the top of this file is what
a machine case with CONSISTENT inputs does instead.

**A vacuum start or a ramp of the profile amplitude is not the answer, and the
cure is not continuation at all but consistent inputs** — Shafranov's `B_v`
gives the vertical field a given `I_p` needs — or solving for the coil currents,
which is the inverse solve.
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Starting from vacuum, and amplitude continuation*

## FB-2: the coil source, Ampère's law on the solve, and what the mesh should be aligned to

`src/meq/Coils.{hpp,cpp}` — `meq::Coil` and `meq::CoilSet`, MFEM-free — and
`tests/unit/CoilsTests.cpp`; `meq::CoilAugmentedSource` is the adapter that
puts them in a solve, and `[[coils]]` the driver's table.

**THE SOURCE FACTOR IS DERIVED, NOT TRANSCRIBED.** From `(curl B)_φ =
−(1/R)Δ*ψ` in MEQ's field convention `B = (−q_z, +q_r)`, `μ₀ j_φ = (curl B)_φ`
gives `Δ*ψ = −μ₀ R j_φ`, so `F = μ₀ R j_φ` — `μ₀ R I/|Ω_c|` on a uniform
rectangle, in the units of `MHDSource`'s `μ₀ r² p′ + gg′`, so coil and plasma
terms simply add. **It is checked against its own field with the neighbouring
conventions rejected**: `Δ*` of `psi()` by differences against `−f()` at the coil
centre agrees at the difference floor, 1.0e−04, while `F/R` and `F·R` sit a
factor of two away, and the test asserts the rejection as well as the agreement.
A missing or extra `R` converges at full rate to the wrong function, which is
why the check is against the field and not against the formula.

**THE SIGN OF THE OUTWARD FLUX IS NEGATIVE AND IS ASSERTED SEPARATELY.**
`∮(1/R)∂ψ/∂n dl = −μ₀ I`, at 3.3e−11 on the exact field, so on a solve any
discrepancy is the solve. Written as a counter-clockwise circulation of `B` in
`(R, z)` the same identity is **positive**, because `φ̂ = ẑ × R̂` — two
defensible sentences about different quantities, which is how a sign error
survives review. A shrinking coil approaches its filament at clean second order,
so the finite cross-section is a smoothing of the filament rather than a
different object.

**THE CROSS-SECTION INTEGRAL IS LOG-SINGULAR INSIDE THE COIL, AND `std::comp_ellint`
FAILS THERE.** `k = 2√(aR)/d` rounds to exactly 1 within ~1e−8 of a filament,
where `std::comp_ellint_1( 1.0 )` is NaN. Carlson's forms take the complementary
modulus, formed with no cancellation; with a panel split at the field point and
cubic grading the integral is at machine precision outside and ~3e−12 inside, so
the model is not exterior-only. `tests/analytic/CurrentLoop.hpp` agrees with it
to 1.4e−12 away from the conductor and returns NaN from `ε = 1e−9` approaching
it, which it documents — a caller evaluating near a coil uses `Coils`.

**MEQ CONSERVES CURRENT EXACTLY ON THE MESH, AND EVERYTHING LOST IS THE BAND.**
`outwardFlux()` is Ampère's law on the solve. Integrated over the mesh boundary
with no extension it is round-off, 1e-14 to 6e-13, at every degree and mesh away
from the axis, and `k+1`-convergent to 5.6e-12 on the half-disc. Over the true
`Γ` through `E_h(q_h)` it floors near 1e-3 on the half-disc, flat in `h` and `k`:
the extension satisfies `div q = 0` only to its own order. **The floor is the gap
between `Γ_h` and `Γ` at the axis**: `D_h` is the union of elements entirely
inside `Γ`, so the staircase stops at the last mesh line whose outer corner
still fits, and moving `ρ_Γ` from 1.5000 to 1.5416 — just above a mesh line
rather than below, gap 0.0125 to 0.0010 — takes the band residual from
1.07e-03 to 6.41e-05, 17×, while the mesh-boundary residual and `ψ` barely move.
That bounds the transmission row, which integrates over the same contour (`TODO`,
*Free boundary: the questions the campaign left open*, the `O(h²)` gap).

**A CONDUCTOR SHOULD BE MESH-ALIGNED, AND IT IS WORTH A WHOLE ORDER.** `F` jumps
at a uniform conductor's edge, and a cut cell integrates the jump with a rule
assuming smoothness: rates 1.330 / 1.265 / 1.086 cut against 1.991 / 2.876 /
3.013 aligned at `k = 1, 2, 3`, the `k = 3` L2 falling from 1.08e-04 to
1.97e-08. **A rate that falls with `k` is the signature** — a regularity limit is
flat in `k`; only a quadrature error worsens as the scheme improves. The aligned
rate caps near 3 because a rectangle's corners carry the same `r² log R` a
domain corner does, which alignment cannot fix and rounding would. A conductor
is prescribed input and can always be meshed to, while the plasma edge moves, so
cut quadrature is never needed for the conductors — and FB-4 measures that the
plasma does not need it either.

## FB-5: the exterior coupling is an unknown of the same Newton

`setExteriorCoupling( ExteriorDtN const & )`,
and `solveWithNormalisation()` generalised from a `2x2` border to `(N + 2)`.

FB-1b already solves for the exterior coefficients, by **superposition**: one
full solve per mode, one more for the source, and a dense `N x N` assembled out
of the answers. That is exact and it is available only because the problem is
linear. **A plasma source is not**, and superposition stops meaning anything the
moment `F` depends on `psi`. The border is the same system solved as one Newton:

```
T_m( x, a ) = ( transmission integral of x )_m + blockEntry( m ) a_m = 0
```

with `psi_ax` and `psi_bnd` beside it. Measured on FB-1b's half-disc at `k = 2`
the coefficients converge at **3.32** against FB-1b's 3.30. **Two entirely different routes to
the same coefficients** — `N + 1` factorisations and a dense assembly against one
factorisation and `N + 2` backsolves — agreeing at round-off. And **one Newton
step**, which is what says the columns really are constant: the residual is
affine in `( x, a )` and an exact Jacobian must finish it in one.

**THE ADAPTIVE LOOP RUNS THROUGH THE COUPLING, AND THE INTERIOR TERMS OF `η`
CANNOT SEE THE COUPLING AT ALL.**
`theCoupledSolveSurvivesTheAdaptiveLoop` drives solve → post-process → estimate
→ mark → refine with the exterior coefficients live, `Γ` fixed at `ρ_Γ = 1.5` so
the DtN is the same object every cycle and only `Γ_h` climbs toward it. `η` falls
**2.5109e-01 → 3.2079e-02** over four cycles, `L2(ψ)` 3.58e-03 → 9.33e-04, **0
widened fans** so assumption P.1 holds on a graded `Γ_h`, and **one** Newton step
per cycle because the residual stays affine.

**Without `η₆` the exterior coefficients do not move — 1.3194e-03 at every
cycle, to five digits — and `Γ_h` keeps its 34 faces while the element count
goes 314 → 640.**
Under *uniform* refinement the same quantity converges at 3.32, so it is not a
mode-truncation floor.

**IT IS NOT A MARKING ACCIDENT.** The 34 elements touching `Γ_h` are 11% of the
mesh and carry **0.00% of `η²`**, rising to 0.07% by cycle 3 only because the
interior improves around them. No threshold would mark them.

**AND `η` IS RIGHT, WHICH IS WHY THIS IS A SCOPE STATEMENT RATHER THAN A DEFECT.**
`η` estimates the **interior** discretisation error, and `η₅` on `Γ_h` compares
`ψ*` against the datum actually imposed (*A separate `η₅` problem on the
extension path*) — so it correctly reports the boundary as
well resolved *for the interior problem*. The coefficients are a **boundary
functional**: a transmission integral over `Γ` reached by extension from `Γ_h`.
Nothing in `η` measures it. Both are true at once.

**THE STALL IS QUANTIFIED, AND `η₆` IS THE CURE.** Without it, at cycle 3 the
interior error is 9.3e-04 against a frozen 1.3e-03 in the coefficients, a factor
of 1.4 from the loop reporting a falling `η` while `ψ` stops improving.

`GradShafranovSolver::exteriorTransmissionResidual()` is the indicator and
`ResidualEstimator::setExteriorCoupling()` puts it in `η` as a **sixth term**,
zero unless asked for. What it measures is the pointwise mismatch

```
d( x ) = q_h·ν( x ) − ( 1/R ) Σ_n a_n symbol( n ) C_n( μ )
```

integrated as `h_e ∫|d|² dΓ` per element — `η₃`'s scaling for a flux jump. The
border imposes only its **projection onto the retained modes**, so at convergence
`d` is orthogonal to `C_2..C_{N+1}` and is **not zero**: what survives is the
modes past the truncation and the discretisation error, which is exactly the
quantity that froze.

**SUMMING IT INTO THE MARKING DOES NOTHING.** `η₆` is **8.58e-04** against an
`η` of **2.51e-01**, so its share of `η²` is about **1e-5**, and a Dörfler
competition at `γ = 0.6` never reaches it — `Γ_h` keeps all **34** of its faces
for four cycles with the term summed in.

**That is not a threshold to lower.** The two are different quantities in
different units — an interior discretisation error and a boundary functional — so
one sum over both is a comparison with no meaning however it is weighted. The
boundary term marks on **its own distribution** and the two sets are unioned.
`η₆` stays *in* `η` regardless, because the **stopping** rule does have to see
it: a loop halting on the interior error alone would report success with the
boundary unresolved.

**MEASURED, THE SAME LOOP RUN BOTH WAYS**, the only difference being one call:
**8.6× on the boundary functional against a control that does not move at all**,
and `η₆` falls with it.
`theBoundaryIndicatorRefinesGammaHAndMovesTheCoefficients` is that table, and the
**off column is the control**: a boundary term that did nothing would leave both
columns identical and still satisfy every assertion about the on column alone.

**A COUNT THAT LIVES IN THE CLASS IS READ FROM THE CLASS.**
`EstimatorConvergence` sizes its arrays `[ termCount ]`: a literal `[ 5 ]` beside
a loop running to `ResidualEstimator::termCount` writes off the end of a struct
when a term is added — a **memory access violation**, not a wrong number, and
only in a file that iterates the terms. That file asserts `η₆ == 0.0` rather
than a rate, which is the stronger statement — a boundary functional has nothing
to converge to on a fitted rectangle, and what this file must guard is that the
sixth term is **opt-in and inert**.

**THE DRIVER HANDS `η₅` THE EXTERIOR DATUM.**
`GradShafranovSolver::transferredDatum()`'s default `g` is the **zero function**
— correct for every fixed-boundary case, and wrong the moment
`[boundary.exterior]` is present, where `Γ` carries the Gegenbauer trace
`Σ a_n C_n` that `setExteriorDatum()` deposits as a load. **An omitted datum does
not bias `η₅`, it makes it diverge**: `η₅²` carries an `h_e⁻¹` weight, so an
`O(1)` per-face mismatch contributes one copy of its square **per face** and the
term grows as `√(faces)` — the arc-length RMS of the omitted datum over `Γ`,
**3.464e-02**, against `η₅/√faces` settling at **3.681e-02**. With the datum,
`η₅` is **1.554e-04** against 2.864e-01 without, a factor of **1844**, and `η`
falls 1.186e-01 → 7.530e-02 over three cycles where without it it rises
3.100e-01 → 5.519e-01. **The omission corrupts the marking, not only the
number** — 33 and 68 elements marked against 13 and 29, the budget spent
crowding `Γ_h` against an indicator measuring nothing, the *refines the wrong
elements* failure `Estimator.hpp` warns about — and `TargetError` can never be
met. `theDriverRefinesOverAnExteriorCoupling` is the regression, and it asserts
**monotonicity**: the omission produces a strictly increasing sequence. A driver
test of adaptivity over a coupling is the only place this can be seen; a
non-adaptive single solve cannot.

**`meq::AdaptiveDomain` REQUIRES SOME BOUNDARY TO BE GENERATED, NOT `Ω` STRICTLY
INSIDE THE BACKGROUND BOX.** The half-disc's flat side *is* the box's `R = 0`
edge, because FB-A requires the domain to reach the axis exactly. Inherited
boundary is fitted and wants no transfer, so the guard checks that there is a
`Γ_h` at all and leaves inherited attributes out of `gammaHMarker()`.

**ONE BORDER KEEPS THE SCALAR DIVISION** rather than routing it through the
dense solve, so `HighBetaConvergence`'s table under `CLAUDE_HDGGS.md`'s *The
measurement* is bit-identical whatever the border count machinery, including
the `0.00e+00` and the `−5.55e-17`: the dense route computes the same quotient
by a different sequence of roundings.

**THREE TRAPS IN RE-PREPARING.**

* **`prepare()` is re-entrant with an exterior datum** because `fluxRhs` is a
  `unique_ptr` rebuilt whole: re-adding a `VectorBoundaryFluxLFIntegrator` while
  destroying the `PathTraceCoefficient` the previous one referenced reads
  through a dangling pointer on the second `Assemble()`.
* **`MixedSystemNPCOperator` caches what it finds in the hybridization**, so it is
  rebuilt after every re-preparation; left stale, the process dies inside
  `solveWithNormalisation()` with no MEQ frame in the trace.
* **THE DATUM IS A LOAD, AND A LOAD IS ASSEMBLED IN `prepare()`.** A Newton step
  that moves `a` and does not re-assemble evaluates its next residual against
  the PREVIOUS step's datum. It does not diverge: the transmission constraints
  sit at **1e-17** — the border perfect — while `‖R‖` falls by a factor of
  **2/3 per iteration** on a problem that is affine, which looks exactly like a
  well-conditioned solve converging slowly. **A linear rate on an affine problem
  is a Jacobian statement** (`CLAUDE_HDGGS.md`, *A wrong Jacobian is invisible
  to a convergence table*), and a perfectly satisfied constraint is not evidence
  the coupling is right.

**WHAT IT COSTS**: `N + 2` backsolves against one factorisation. The datum
reaches the system through the right-hand side, and that load is **affine in
`a`**, so on the Analytic route a step or line-search trial forms it from the
exterior columns in place, `moveExteriorLoad()`, with no `prepare()` and no
operator rebuild. The base is re-assembled once per accepted step, since a combination
formed from the solve's first load costs single precision 0.4 % of `psi*` on a
cold start. The Differenced control still re-assembles every trial
(→ **[M-317](MEASUREMENTS.md#m-317)**). **Forming it in place needs neither a
`prepare()` nor a new operator**: on NPC, `FormLinearSystem()`'s `ReduceRHS()`
only copies the load into the hybridization and no flux tdof is essential, and
`mfem::MixedSystemNPCOperator` holds the load by reference and reads it at every
residual, so updating the flux block of `darcyRhs` is what it sees. The
exactness is of a trial against its step's base, not against the solve's first
load.

**THE `N + 2` ARE ONE CALL AND NOT `N + 2` CALLS.** They share a Jacobian by
construction, which is exactly `mfem::MixedSystemNPCSolver::ArrayMult()`'s case: one
pass over the mesh in `NPCReduce()`, one blocked trace solve, one pass back in
`NPCRecover()`. What is saved is the **traversal** — `GetElementFaces()`,
`GetFaceElements()`, `GetCtFaceMatrix()`, `GetFaceVDofs()` and the gathers run
once instead of once per column — plus, since PARDISO overrides `ArrayMult` and
is the default trace solver, one walk of the factors instead of `N + 2`. The
arithmetic on any one column is unchanged, so this is a traversal saving and not
a different method, and the agreement it owes is to round-off rather than
bitwise. **1.34× on the DIII-D solve leg at 14 columns**, and the decorator trap
that would have thrown half of it away silently:
→ **[M-98](MEASUREMENTS.md#m-98)**. That is the same price the
condensation path already pays for its own reasons.

**AND THAT TRAVERSAL IS THREADED, UPSTREAM.** The pass is
`O( elements × columns )` against integrator loops that are `O( elements )`;
serial, on DIII-D at 10 modes, it is **30.6% of a threaded step and the largest
leg in it** → **[M-126](MEASUREMENTS.md#m-126)**. Upstream's threaded
`NPCReduce()` and `NPCRecover()` are worth 2.61× on the leg and 1.25× on the
whole run → **[M-135](MEASUREMENTS.md#m-135)**, and on TCV at eight threads
reduce reaches **5.0×** and recover **4.6×**, with the staging around them in
`MixedSystemNPCSolver::ArrayMult()` timed apart → **[M-304](MEASUREMENTS.md#m-304)**.
It has a `StepProfile` leg of its own. `CLAUDE_HDGGS.md`, *Threading,
measured*. Assembling the load directly
would remove it and would have to be checked against the differenced column
first, since `FormLinearSystem` transforms the right-hand side the residual is
measured against.

**THE ROW SIGN IS A TRAP.** `exteriorTransmissionRows()`
is built to be contracted against `flux()`, which undoes `MixedSystemForm`'s `−q`;
the unknown carries the raw block. So contracting the row against the unknown
directly is right and negating it again is not. The wrong sign does not
diverge — it fails to converge, which is the same disguise as the stale load.

**`[[coils]]` REACHES THE SOLVE.**
`meq::makeCoilSet` is the one door from the schema to a `CoilSet`, and
`meq::CoilAugmentedSource` / `CoilAugmentedNormalisedSource` are the adapters
that put `F_coil( R, z )` beside `F_plasma( R, z, ψ )` — both MFEM-free, both in
`Coils.hpp`, because it is the coils that need adapting: `Source::f()` takes ψ
and a coil current does not depend on it. `examples/coils-rectangle.toml` is the
worked example.

**THE CONTROL IS BIT IDENTITY AND IT IS WHAT MAKES THE WRAPPER SAFE.** Carrying
coils means every run with a `[[coils]]` block gets a *different object* handed
to `setSource()`, so the question is not only whether the coil term arrives but
whether wrapping perturbs anything else. `theDriverAddsTheCoilsToF` runs the
shipped example three ways and reads **`0.000e+00`** between zero-current coils
and no coils at all — not "agrees to round-off" — against **2.232e-01** relative
in L2 for 300 kA. An empty contribution is exactly empty.

**TWO THINGS THE WIRING NEEDS THAT ARE NOT ABOUT COILS.**
`NormalisedSource::setPlasmaSupport` is **virtual**. It is consulted by
whichever object evaluates the profiles, and under a wrapper that is the *held*
source — so non-virtual, a caller holding a `NormalisedSource &` (which is what
the driver holds) would set the wrapper's flag, the wrapper's `f()` would
delegate to a plasma source still unconfined, and the moving support would
silently do nothing.
`the_plasma_support_reaches_the_source_that_evaluates_the_profiles` makes that
call **through a base reference** for exactly that reason. And
`SourceConfig::permeability()` exists so the coils can share the source's `μ₀`:
there is deliberately **no `Mu0` key on a coil block**, because a normalised-unit
run setting `[source] Mu0 = 1` while the coils kept the SI value would sum two
terms scaled a million-fold apart and converge, at full order, to a machine
nobody described.

### XP-1: the plasma support is a connected component

**THE PLASMA SUPPORT IS A CONNECTED SET.** `NormalisedSource::insidePlasma()` is a pointwise
test on the value, `(ψ − ψ_bnd)·span > 0`, with no connectivity. Across an
X-point the level `ψ = ψ_X` cuts a neighbourhood into four sectors and **two
opposite ones carry `Ψ > 0`** — the plasma, and the **private flux region** under
the divertor — so a diverted run describes a machine with a second current
channel nobody asked for.

**IT IS LIVE ON A LIMITER CASE.** `theTwoBordersConvergeTogether`'s configuration
at limiter `R = 1.20`, reproduced to every published digit, has `{ψ > ψ_bnd}` in
**705 of 1333 elements and more than one piece** — midplane
`[0.35, 0.92] ∪ [1.25, 1.45]`; other rows of the toy fixture's sweep read four and five
components. **No X-point is needed to make a level set disconnected.**

`meq::PlasmaComponent` is the fill — MFEM-free, a CSR graph of ints in and a mask
out, so CI gates it — driven by `GradShafranovSolver::refreshPlasmaComponent()`,
which takes its adjacency from `Mesh::ElementToElementTable()` and refreshes
**before every residual and every Jacobian**, so both are taken at the same
support. `[source] PlasmaConnectivity` selects it, `"component"` is the default,
`"pointwise"` is the control, and it is **refused** under `CondenseThenLinearise`
rather than silently downgraded.

**VERTEX-TOUCHING LOBES ARE SEPARATED BY THE ELEMENT GRAPH, AND THE BAND JOINS
THEM.** The element graph carries what `freegs4e`'s grid destroys, so no explicit
X-point blocking is needed to separate lobes meeting at a vertex. **But the lobes
are joined through the BAND of elements straddling the separatrix**, every one
of which carries `Ψ > 0` at some vertex, so an inclusive candidate rule connects
them all along the divertor legs rather than at a point: on `iterExample2` at
36,864 elements a one-rule fill leaves **2,275 elements below the X-point,
exactly what the pointwise test leaves**. Blocking the saddle's element is
**resolution-dependent**: 161 of 2304 still leak at the coarsest of three
meshes.

**What ships needs no X-point finder and no parameter**: the fill traverses only
strictly interior elements and shares the straddling band out by a **watershed**,
reaching the blocked fill's mask to every printed digit. The band has to come
back: the interior rule alone drops
179 / 360 / 720 elements over two fourfold refinements, the `1/h` of a
one-element band, which would put an `O(h^{1+j})` perturbation under FB-4's
`k ≤ j` result.

**ON THE CUT RULE'S ANCHORED X-POINT PATCH THE FILL DECIDES NOTHING.** There
the cut and the private side's split are taken from the located X-point
(`CutPlasmaEdge::xPointAnchor`, EDGE-NEWTON-PLAN.md §1.6), so the polar rule
already says what of each element is plasma; the fill neither walks the patch
nor shares it out, and the patch joins the fill's component whole where the
fill touches it (`PlasmaComponent::fill()` with a decided set). The nodal test
there switched the X-point element between a full step and a damped one and
left its core sector out of the answer at every level of a refinement study
(→ **[M-460](MEASUREMENTS.md#m-460)**).

**THE FILL IS NOT A JUMP, SO IT LIVES INSIDE THE NEWTON LOOP.** A lobe leaving
whole is `O(1)` however smooth the profile is, which would be FB-4's `j = 0`
discontinuity; it does not happen. Measured FB-4's way — slide `ψ_bnd`, refine the sampling, watch
the largest step — both the pointwise and the connected support fall like `h²`
(3.99, 4.00 against **3.94, 3.96**), so **the fill stays inside the Newton loop**.
The watershed never hands over a lobe, only a *straddling* element where `Ψ ≈ 0`
and at `j ≥ 1` the profile with it. **A fixed ring depth does jump** on the
same experiment — 1.68 then 1.20, floored — which is what says the property
belongs to the rule. It also helps: **24 Newton steps against 47** on a confined
rectangle, because at intermediate iterates the level really does fragment.

**`setPlasmaSupport()` ONLY REACHES THE FILL IF IT IS CALLED ON THE WRAPPER.** `plasmaComponentWanted()` asks
`normalisedSource->plasmaSupport()`, and `normalisedSource` is whatever the
solver was handed — on a free-boundary machine that is
`meq::CoilAugmentedNormalisedSource`, whose constructor does **not** adopt the
flag from the source it wraps. So `plasma->setPlasmaSupport( true )` followed by
wrapping leaves the wrapper saying **false**, `plasmaComponentWanted()` is false,
and **the fill never runs** — while `F` stays confined, because the inner
source's pointwise test is live. Nothing fails loudly and nothing is logged; the
only tell is `plasmaComponentElements()` reading `0 of 0 over 0 components`,
which is what *no fill is live* prints and not what *an empty plasma* prints.

`src/meq/Run.cpp` calls it on the wrapper. A fixture that calls it on the
wrapped source runs **without XP-1** — on `XPointOuter`'s diverted case, 333
elements of private flux region, 44% of the candidates, carrying a current
channel nobody asked for → **[M-82](MEASUREMENTS.md#m-82)**. The class also
documents the trap in the other direction, a caller setting only the wrapper's
flag and leaving the wrapped source unconfined. **The transferable part**: a
virtual forwarder runs one way, and the object a *third* party interrogates may
be neither the one you set nor the one that acts.

**THE MOVING SUPPORT IS `[source] ConfineToPlasma`** — `F = 0` wherever
`Ψ ≤ 0`, refused unless `Normalised = true` because the test is on `Ψ`. **The
coil term is OUTSIDE that support and the order the sum is taken in is what
puts it there**: a coil sits in the vacuum region by construction, so confining
it to the plasma would switch off every coil in the machine. **Its precondition
is `p′( 0 ) = 0`**, `j ≥ 1`, or the assembled residual is discontinuous in the
unknowns (*At `j = 0` the question does not arise*, below);
`examples/mhd-ggprime.dat`, 1.35 at `ψ = 0`, does not meet it.

**A `[[coils]]` COIL THE MESH DOES NOT REACH CONTRIBUTES NOTHING, AND THE DRIVER
WARNS.** A conductor outside `Γ` takes FB-7's route instead (`docs/free_boundary.rst`,
*Conductors*): the exterior stays linear, so `ψ = ψ_coil + ψ̃` with
`Δ*ψ_coil = 0` inside `Ω`, the interior equation is untouched, and the conductor
enters as a **known** additive term on both halves of the transmission
condition, with no new unknowns.

**THE EXTERIOR ROUTE BUYS DOMAIN REDUCTION AND NOT ACCURACY.** A closed-form
conductor field is not better than one assembled on the mesh: a real coil has
finite extent and finite current density, and near the plasma that matters to
the solution, so exactness of *evaluation* is not adequacy of the *model*. And
`meq::Coil` is not a filament — it is a rectangular cross-section carrying a uniform current density,
and `coilPsi()` integrates the Green's function over that footprint at machine
precision outside it. The exterior route inherits that fidelity; what it removes
is the need to mesh out to the conductor.

`F` is assembled by quadrature over the elements, so a coil outside the `[mesh]`
box is never sampled — the run converges, writes its files, and describes a
machine with that conductor switched off, while `coil_current` in the `.nc`
reports the current whether or not it did any work. A **warning** rather than a
refusal, because the configuration is not wrong in principle — coils outside
`Ω`, entering through the exterior coupling, are FB-7. The warning fires on a
coil in the `[[coils]]` block, which is the SOURCE, and FB-7's conductors do not
go there. The two routes are different objects on purpose — see below.

## FB-7: a conductor outside `Γ`, and the type that carries it has no `f()`

**A MIRROR'S COILS CANNOT USE THIS ROUTE, AND THE REASON IS GEOMETRIC.** Its
coils are long solenoids that straddle every radius a plasma-sized semicircle
could take — geq's packs span `ρ = 1.27` to `2.18` around a plasma reaching
`ρ ≈ 1.51` — so `clearance()` refuses any `Γ` that keeps the plasma inside.
They are meshed inside `Γ = 3.0` instead, and the exterior series then
represents the copper's field: mode `n` on `Γ` decays as `( ρ_copper/ρ_Γ )^n`
whatever the Mach number, while the plasma region plateaus long before `D_h`
does, since truncation at `Γ` decays inward like a harmonic field.
`ExteriorDtN::coefficients()` scales its Gauss rule with the mode count,
`max( 30, 2 × lastMode )` points, so it sizes `N` at any count; nothing in the
solve calls it.
`VacuumMirror` is the acceptance → **[M-260](MEASUREMENTS.md#m-260)**.

`meq::ExteriorCoilSet` in
`src/meq/Coils.{hpp,cpp}` — MFEM-free, so CI gates it — and
`GradShafranovSolver::setExteriorConductors()`.

**THE DECOMPOSITION IS THE WHOLE OF IT.** Write `ψ = ψ_coil + ψ̃`. The conductor
is outside `Γ ⊇ ∂Ω`, so `Δ*ψ_coil = 0` **inside `Ω`** and the interior equation
is untouched — there is no coil term in the source at all; and `ψ̃` is
`Δ*`-harmonic in the whole exterior and decays, its singular support having been
subtracted, so the Gegenbauer expansion is valid for it. The conductor therefore
enters **only through `Γ`**, additively and known, on both halves:
`ψ|_Γ = Σ a_n C_n + ψ_coil|_Γ` and `q·ν|_Γ = (modal) + q_coil·ν|_Γ`. **No new
unknowns and no change to the border's size.**

**BOTH HALVES LAND TOGETHER OR NOT AT ALL**, which is why it is one call. Adding
`ψ_coil` to the datum while leaving the transmission row alone is an inconsistent
pair that **converges to something** — the disguise of a stale load (*FB-5*),
where the border sits at 1e-17 while the answer is wrong.

**THE TYPE HAS NO `f()`, AND THAT ABSENCE IS THE DESIGN.** An exterior conductor
contributes nothing to the interior equation, so there is no interior current
density to return — not merely one nobody wrote down. And **a filament has none
at all**: infinite current density on a set of measure zero is not a function, so
`CoilSet::f()` could not be honest about one however the set were arranged.
Having no method neither member kind can answer is what lets a rectangle and a
filament share a set. **Handing the solver a `meq::CoilSet` is a compile
error**; accepted, it would compile and converge having silently dropped that
conductor's current from the source.

**THERE IS DELIBERATELY NO CONVERSION FROM `CoilSet`.** The one error the type
exists to prevent is a conductor appearing in **both** — once in the source and
once through the coupling, double-counted while every residual and every border
converges. Making that conversion one line would make the mistake one line.

**WHAT IS MEASURED** is `tests/convergence/FreeBoundaryCoupling.cpp`, and the
stage table's FB-7 row has the numbers.

**THE INTERIOR ROUTE IS A CONTROL ON THE EXTERIOR ONE.** A conductor is at a fixed position, so it is inside `Ω`
or outside `Γ` and never both — the comparison needs a **second geometry**, and
it is a **fitted rectangle** `[ 0, 2.6 ] × [ −1.8, 1.8 ]` containing both the
conductor and the whole half-disc. There the conductor is a **source term**
assembled by quadrature (`meq::CoilAugmentedSource`, the `[[coils]]` route) with
`ψ_coil` as the datum; on the half-disc it is outside `Γ` **and outside the
background box**, reaching the solve through the live coupling. They are compared
at 240 fixed points inside `ρ = 1.2`. **A rectangle on purpose**: no SubMesh, no
level set, no transfer path, no extension, no exterior expansion, no border — so
the two runs share the equation, the element loops and essentially nothing else,
and run B carries no modal truncation to floor the comparison with. The control
is run B with its coil term removed and the datum kept, which converges perfectly
well to a different function.

**THE MESH IS ALIGNED TO THE CONDUCTOR AND THE CASE ASSERTS IT PER MESH**, *FB-2*
having measured a cut conductor costing more than a degree. **The `r² log R` at
the corners of a top-hat source caps a whole-box rate near 3, and it is
local**: run B's L2 over its **whole box** reads
**2.741 / 3.052** at `k = 2,3` — *FB-2*'s aligned 2.88 / 3.01 reproduced on a
different mesh family — while the **overlap** column reads 3.879 at `k = 3`,
because the corner term is local and the comparison region is half a metre away.
Both are right and both are printed. **And the interior route is the BETTER of
the two there**, three to five times closer to `ψ_coil` at `k ≥ 2`, so the
difference tracks the *exterior* route and the extension path's own `O( h )`
geometry cost on `Γ_h`.

**THE GEOMETRY IS WRITTEN OUT TWICE, WHICH IS THE PRICE OF THE TYPE SPLIT**, and
the case asserts `CoilSet::psi` against `ExteriorCoilSet::psi` at twenty points
before comparing solves: a typo in one copy is how this would become a comparison
of two different machines while still converging. **34 s wall.**

**THE FILAMENT ROW IS THE CROSS-CHECK.** The
datum-given pair differs only in Dirichlet data; the coupled pair differs in that
**and** in `q_coil·ν` through the transmission row, and solves for `a` besides.
Same physical quantity two ways, and **a Neumann half inconsistent with its own
Dirichlet twin would separate them while every border still converged.**

**WHY A FILAMENT AT ALL, AND IT IS NOT THAT IT IS BETTER.** `../../freegs4e`'s
default `Coil` **is** an exact filament — `controlPsi` returns
`Greens( R, Z, · )*turns`, its `area` only imposing a current-density limit and
never entering the field — and so is FreeGS's. `meq::Coil` is a rectangle with
uniform current density. The limited tokamak's 1.3e-04 agreement is reached **across** that
mismatch rather than with it removed, and `meq::CurrentFilament` is what lets the
two be matched. A real conductor has finite extent and near the plasma that
matters; the filament is for measuring the difference, not for being right.

**THE PRECONDITION IS ENFORCED, IN BOTH ORDERS.**
`ExteriorCoilSet::clearance( centreZ, ρ_Γ )` measures the distance from `Γ`'s
centre to the **nearest point** of each member — the closest edge of a rectangle,
the ring itself for a filament — so a coil whose *centre* clears `Γ` while its
inboard edge does not is caught, which a `hypot()` at the call site is not. Both
`setExteriorConductors()` and `setExteriorCoupling()` refuse on it, whichever
arrives second. A conductor inside `Γ` is not a
small error: `ψ_coil` is then not `Δ*`-harmonic where the expansion assumes it
is, and the run converges to a machine nobody described.

**A conductor outside `Γ` costs no mesh**, which is what lets the two-border
fixture carry a vertical field (*The two-border fixture was the defect*).

→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *`a = 0` exactly for a conductor outside `Γ`, and comparing two meshes by projection*

## FB-6 is beaten: the limiter is constrained where it is asked

`LimiterConstraint::ExactPoint` is the default and `NearestDof` is the control.
The outcome is in *MEQ against freegs4e* below.

**A LIMITER CONTACT SNAPPED TO THE NEAREST POTENTIAL DOF IS NOT "THE SAME
CHOICE `ψ_ax` MAKES".** A nodal maximum is wrong by `O( h^{k+1} )`, because a polynomial's peak over a
closed element is within one interpolation error of its largest nodal value. A
limiter contact is a **prescribed point**, the nearest dof is up to half a dof
spacing from it, and `ψ` there is out by `dist × |∇ψ|` — **`O( h )` at every
degree**, so `p`-refinement makes it worse per dof rather than better.

**THE CONTROL IS A STAIRCASE IN THE POINT ASKED FOR.** Sweeping
`[boundary.limiter] R` on `examples/limited-tokamak.toml`, one key changed,
under `NearestDof` the **whole solve is bit-identical over
`R ∈ [ 1.3250, 1.3500 ]`** — a plateau **0.025 m** wide, 7% of the minor radius,
same 11 Newton steps, same `ψ_ax` to the last bit — and steps by **5%** in
`ψ_ax` and **11%** in `ψ_bnd` at each end. Under `ExactPoint` the same sweep is
smooth: `ψ_bnd` 2.685e-02 → 2.847e-02 monotonically over the same range.

**AND THE CONTROL CAN CONVERGE BEAUTIFULLY TO THE WRONG NUMBER.** Under uniform
refinement of the shipped mesh, 1601 / 6527 / 26375 elements, it converges at
order 2.89, because this fixture's limiter happens to sit within 1e-4 of a dof, so snapping
is nearly exact *at that point on that mesh* and refinement never disturbs it.
Move the contact 0.6 m round the same limiter circle — to where the 513²
reference puts it — and the same ladder **scatters by 1.7%** instead of
converging, while `ExactPoint` converges to 3.2e-05. **A clean convergence table
is not evidence that the boundary condition is right**, which is this tree's
oldest lesson — `CLAUDE_HDGGS.md`'s *A wrong Jacobian is invisible to a
convergence table* — arriving on a boundary condition rather than on a
Jacobian.

**THE ROW IS SIMPLER THAN THE AXIS ROW IT COPIES.** `ψ_bnd = ψ_h( R, z )` inside
the containing element, the row that element's potential shape functions there,
the corner still exactly 1. `AxisConstraint::LocatedAxis` needs the **envelope
theorem** to be exact because its point moves with the solution; a prescribed
limiter contact does not move, so there is no position term to argue away.
`theLimiterConstraintIsEvaluatedWhereItIsAsked` sweeps both choices and gates on
the control **repeating a value over four consecutive samples** while the repair
repeats none, with the two **6.3%** apart in `ψ_bnd`.

**AND `TransformBack` IS SAFE HERE WHERE THE AXIS FORBIDS IT.** A zero of a
discontinuous `q_h` can lie outside its own element and the inverse map does not
converge there — measured, a residual of 5.1e-02 on an element of 5e-02. A
limiter contact is a point of `Ω` somebody asked for, so it is inside an element
by construction, and on straight-sided triangles the inverse is affine and
`Inside` is exact rather than probable.

**THE LIMITER IS A CURVE, IN THE RESTRICTED FORM WHERE IT IS A POLYGON THE MESH
IS FITTED TO.**
`setLimiterSurface( attribute )` and `LimiterConstraint::LocatedContact`: the
limiter is the boundary of an element-attribute region, so it **is** a union of
mesh faces, `ψ_bnd = max ψ_h` over it, and the contact is an output of the solve
rather than an input to it. `tests/convergence/LimiterCurve.cpp` is the
acceptance, about 20 s under `ctest -j4` on a quiet machine.

**THE ROW IS AGAIN THE SHAPE FUNCTIONS, AND NEWTON'S ORDER IS THE ONLY THING
THAT CAN CHECK IT.** The envelope argument has to cover two cases and does:
on the interior of an edge the tangential derivative vanishes at a maximum of
the restriction while the contact moves *tangentially*, and at a vertex the
contact does not move at all — so no sensitivity of the search enters the
Jacobian either way. Nothing in an error norm can see whether that is right —
`CLAUDE_HDGGS.md`, *A wrong Jacobian is invisible to a convergence table* — so the assertion is the
**observed order, and it reads 2.000 at `n = 24` and `n = 48`**.

**THE FIXTURE KNOWS ITS OWN ANSWER, WHICH IS WHAT MAKES THIS SHARP RATHER THAN
SELF-CONSISTENT.** Domain, source and boundary condition are all symmetric in
`z`, so the exact contact on the outboard edge is `z = 0` exactly, while
`MakeCartesian2D`'s diagonal split is **not** symmetric — so the discrete
contact converges to the midplane rather than sitting on it, at **2.217 and
2.127**. That is `O( h² )`, which is what a root of a *differentiated* quantity
gives; the axis gets `k+1` from rooting the **solved** `q` instead, and the same
trade is available here and not taken.

**AND THE CONTROL IS A WRONG POINT ON THE SAME POLYGON, WHICH MUST NOT
CONVERGE**: 7.072e-02 → 7.051e-02 → **7.049e-02**, flat, against the located
contact's 2.149e-04 → **2.382e-06** — **29,600× apart** at `n = 48`. A contact
prescribed in the wrong place is wrong by `dist × |∇ψ|` however fine the mesh,
which is the snapped contact's error in miniature.

**PAINTING A REGION IS NOT FITTING A MESH TO A CURVE, AND THE DIFFERENCE IS AN
ORDER.** Painting by centroid gives a closed polygon whose perimeter converges
to the **wrong number** — 2.828, 2.368, 2.611 against a circle's 1.885 — the
staircase, so `max ψ` over it converges at `O( h )`. `halfdisc.py --limiter`
fragments the circle into the geometry instead, which puts the polygon's
**vertices on the true circle to 3.3e-16** and inscribes at `O( h² )`. Verified
through the solver on a gmsh mesh: 19 faces recovered from the attribute
interface, 7 Newton steps, contact **0.345370** from the limiter centre against
a radius of 0.350 — the chord sag of a 19-segment inscribed polygon,
`a( 1 − cos( π/19 ) ) = 0.0048`, to the digit.

**WHAT IS STILL RESTRICTED** is that the limiter is a polygon: a smooth limiter
is reached only through the mesh, at whatever inscription order the mesher
gives. No element is cut and none needs to be — the same trade *FB-2* made for the
conductors, and for the same reason, a limiter being prescribed input that does
not move.

**AND IT REACHES THE SOLVE FROM A FILE**, as `[boundary.limiter]
SurfaceAttribute`, which is an **alternative** to `R`/`Z` and is refused beside
them — both constraints converge, to equilibria differing by the `O( h )` the
point costs, so a precedence rule would decide which equilibrium is reported on
the strength of key order. Driven end to end on a `halfdisc.py --limiter` mesh
the driver reproduces the library to every digit: `ψ_ax = 7.459870e-01`,
`ψ_bnd = 6.698128e-01`, contact `( 1.038429, 0.343225 )`, 7 Newton steps, tail
order 1.999. The `.nc` carries `limiter_r`, `limiter_z` and
`limiter_contact_located` — **the contact that produced `ψ_bnd`, not the
configuration echoed back**, which on this route are different things and only
one of them is any use to a reader differencing two runs.

**`buildSubdomain()` RESTORES THE MATERIAL ATTRIBUTES ACROSS ITS CUT.** It
selects `Ω_h` by overwriting **every element attribute** with 1 or 2 and cutting
a `SubMesh`; that marking is scratch — `meq::AdaptiveDomain` uses 1/2/3 for the
same purpose and says so — and a `.msh`'s own regions are not: `halfdisc.py`
writes conductors as `10 + i` and the limiter's interior as `20`, and without
the restore `SurfaceAttribute` refuses a mesh that plainly carries attribute 20.
Both meshes are restored. `LimiterCurve` builds a plain mesh and paints its own
regions, so no cut stands between the attribute and the solver there. **Between
a file mesh and the solver there is always a cut, and only a driver test has
one.** `theDriverFindsTheLimiterContact` is the
regression, on `examples/limiter-halfdisc.toml`, and it asserts the contact
lands **on the polygon**: 0.345370 from the limiter centre in the 4.8e-03 band
between the polygon's inradius and its circle. **Its control is a fixed point**
— prescribing the contact the search found must reproduce the solve, since the
maximum is attained there — and the two agree to **5.5e-12**.

**ON THE MACHINE CASE, FINDING THE CONTACT IS 11.7× CLOSER TO THE CONVERGED
REFERENCE, AND IT COSTS BRANCH SENSITIVITY.** On a rebuild of
`limited-tokamak`'s geometry with the limiter meshed in — 1607 elements against
the shipped 1601 — the prescribed 129² contact gives `ψ_ax = 9.490127e-02`,
1.95e-02 from the 513² reference, and the found one 9.293175e-02, **1.67e-03**.
The found contact lands on the **inboard shoulder** at `( 0.7739, 0.2571 )`,
which is where that file's own comment says the true circle's maximum is on both
grids. **The shipped example keeps its prescribed point and should**: it
reproduces `freegs4e`'s own 129² artefact, which is what makes the comparison
against that grid well posed. **From the shipped guess the found-contact run reaches a
different equilibrium** — 38 Newton steps, scale 13.6, `ψ_ax` at **1.48×** the
peak of the field it wrote, which the existing gate catches — and from a
converged nearby equilibrium it takes 8. **Refinement does not cure it**: the
same cold run at 5225 elements does not converge at all, 200 iterations with the
residual floored at 6.84e-04 and the driver exiting 2, where the prescribed-point
run on that mesh takes 7. The branch is chosen by the guess, not by the mesh.
Prescribing a point at the found contact reaches a *third*, whose own maximum
over the polygon agrees with what it was given to 0.2%, so these are genuinely
distinct fixed points and not a broken search.

**A WRONG SURFACE ATTRIBUTE IS REFUSED AT THE SETTER, NOT AT THE SOLVE**, which
matters because the failure is otherwise silent: `max` over an empty polygon is
minus infinity and its border row is all zeroes, so the bordered solve does not
diverge — it converges, to a `ψ_bnd` pinned by nothing. The commonest way to
reach it is a mesh built without `--limiter`. The polygon is collected again per
solve regardless, because an adaptive cycle refines the mesh under a solver that
keeps its settings and stale face indices do not throw, they name other faces.

**A HALF-DISC WITH A TABULATED `p′ = 0.6Ψ`, NO CONFINEMENT, NO PRESCRIBED
CURRENT AND NO COILS IS A FIXTURE FAILURE, NOT A CONSTRAINT FAILURE.** With the
found contact it creeps for 60 iterations without converging, and with a
*prescribed* contact it fails at least as badly — the amplitude-fixed
eigenvalue problem and the three ingredients *The two-border fixture was the
defect* names. One variable changed is the control.

**THE LOCATED AXIS MAKES THE SPIKE BRANCH UNREACHABLE, NOT MERELY REPORTABLE.**
**A single spiking dof is not a zero of `q_h`.** At `PolynomialDegree = 2` on
the shipped mesh, everything else held, the limited tokamak takes **8 Newton steps
to `ψ_ax = 9.467126e-02`**, the physical branch, 1.7e-03 from the reference; under the nodal maximum the same run reports
`ψ_ax = 2.73e+00`, a single spiking nodal value. The degree is not load
bearing.

**AND `AxisConstraint::LocatedAxis` CAN LOCK ONTO A CONDUCTOR'S OWN O-POINT.** On the coarse mesh with the 513² currents the solve
**converges** — 199 Newton steps, every border satisfied, the current delivered —
to `ψ_ax = −1.232718e-01` at **( 1.7516, 0.9000 )**, the P1U coil centre, with a
profile scale of **−1.03**. The coil current is negative so its own field has a
minimum there, the span came out negative, and the constraint went looking for a
minimum and found the coil's. **It reports `normalised flux 1.0000`**, because
`Ψ` at the located axis is 1 by construction under that constraint — the
tautology recorded under *IN-A* meeting a case it cannot see. Refinement cures
it; the tells are the axis POSITION and the negative scale.

**THE DRIVER WARNS ON IT.** `src/meq/Run.cpp` tests the located axis
against every `[[coils]]` conductor's own rectangle and says so, because that is
the one thing here that is **not circular**: every test phrased in terms of the
plasma is satisfied at the coil, `Ψ` being 1 there by construction. A warning
rather than a refusal, on the same precedent as the several-O-points one — which
branch is the core is the guess's choice, and refinement cures this one. Verified
firing on the case above: *"the located magnetic axis ( 1.7516, 0.9000 ) is
INSIDE conductor 0, which spans R [ 1.7000, 1.8000 ] z [ 0.8500, 0.9500 ]"*.

→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *FB-6's smaller falsifications: an additive softening, a monotone `ψ_bnd`, regenerating the tables*

## The plasma edge caps the order, and it is the PROFILE that sets the cap

**FB-4.** `tests/convergence/PlasmaEdgeConvergence.cpp` and
`tests/analytic/PlasmaEdge.hpp`. The question is whether `ψ*` keeps `k+2` across
a plasma edge that cuts through elements and moves while Newton runs; CEDRES++
stops going above first order there.

**IT IS NOT A QUADRATURE PROBLEM.** Let `j` be the order to which the profiles
vanish at the edge — `p' ~ Ψ^j`, which is a **modelling** choice a user makes
and not a numerical one; FreeGS's `(1 − Ψ_n^α)^β` gives `j = β` and defaults to
`β = 1`. Then the exact `ψ` carries `|d|^{j+2}` across the edge, and:

→ **[M-09](MEASUREMENTS.md#m-09)** — best approximation, ANY method · MEQ, plain Gauss rule

**So `ψ*` keeps `k+2` exactly when `k ≤ j`**, and that threshold is the same for
an exact cut rule as for a blind one, because `k+2 ≤ j+2.5` and `k+2 ≤ j+2`
differ only off the integers. Measured on four rungs, with MEQ's ordinary
quadrature and no cut rule anywhere:

→ **[M-10](MEASUREMENTS.md#m-10)** — `j` · `k = 1` · `k = 2` · `k = 3` · `k = 4`

The bold entries are `k+2` reached; every one of them has `k ≤ j` and no entry
with `k > j` reaches it. **`j = 3, k = 3` reads 4.989 against a target of 5**,
which is the sharpest single statement here: `k+2` survives a plasma edge
outright, at third order, with nothing built.

**THE UPPER BOUND IS MEASURED WITHOUT A SOLVER, WHICH IS WHY IT IS DECISIVE.**
`theCutCapsTheOrderBeforeAnyMethodIsChosen` takes the L2 **best approximation**
of the exact solution by `P_k` and `P_{k+1}` — the two spaces `ψ_h` and `ψ*`
live in — with a composite rule on the cut elements so that what is measured is
the approximation and not the quadrature. A discrete solution cannot beat its
own space, so `min(k+2, j+2.5)` bounds **any** method however the cut is
integrated. The mechanism is that the best polynomial approximation of `|d|^m`
on an element of size `h` is `O(h^m)` at every degree — the *constant* falls
with `k`, the order does not — over `O(1/h)` elements of area `O(h²)`.

**AND AWAY FROM THE BAND `k+2` IS ALWAYS THERE**: the uncut elements read 2.96,
3.95, 4.99 at `j = 0`, where the total is 1.9. The loss is a set of measure
`O(h)` and nothing else, which is worth knowing for a consumer who cares about
the core.

**THE DISCRIMINATOR THAT SAYS THE QUADRATURE IS BLIND AND NOT COARSE**: sweep
the rule at fixed geometry. Over `extra = 4, 8, 12, 16, 20` at `j = 1, k = 2`,
`ψ_h`'s rate reads **2.582, 2.577, 2.578, 2.577, 2.576** and `q_h`'s 2.400,
2.404, 2.405, 2.404, 2.404 — pinned to three figures. A Gauss rule cannot see a
kink between its points however many it has. `ψ*` **does** move, 2.87 → 3.57
against its bound of 3.5, so the half order the shipped default costs is
recoverable with the rule MEQ already has. `setSourceQuadratureOrder()` is that
knob and it exists for this measurement.

**SO NO CUT QUADRATURE IS BUILT *FOR THE ORDER*, AND THAT IS A DECISION RATHER
THAN AN OMISSION**; what a cut rule WOULD buy is solvability at `j = 0` (*At
`j = 0` the question does not arise* below).
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Cut quadrature, Algoim and moment fitting*

**MFEM'S TRIANGLE RULES GO BAD ABOVE ORDER 25 AND NOTHING WARNS YOU.** Measured
while sweeping `setSourceQuadratureOrder()`: exact and positive-weighted to
order 25, and from **26** a construction with a least weight of **−3.6e+01**,
reaching **−1.9e+07** by order 64, with the integral of a monomial degrading
from 1e-16 to 2.7e-05. A solve at `2k + 30` returns errors of order **1e+3**.
So that knob is only meaningful while `2k + extra ≤ 25`, which at `k = 3` is
`extra ≤ 19`. `theLossIsTheRulesBlindnessAndNotItsResolution` pins the boundary
so the next caller meets it as an assertion.

## An X-point on that edge costs the approximation NOTHING — measured

→ **[M-133](MEASUREMENTS.md#m-133)**. At a null `Ψ` vanishes
**quadratically**, so a source `F ~ Ψ^j` vanishes to order `2j` there and the
crossing is *smoother* than the branches. The question is the plasma's
**support**, which acquires a corner at the null, and a corner is measured to
cost MEQ's extension an order.

**IT DOES NOT COST THE APPROXIMATION ONE.** Best approximation in `P_k` over
`n = 8, 16, 32, 64`, a crossed edge (`φ = dz² − dr²`, two lines through a null)
against a smooth one (`φ = a² − dr² − dz²`), with the cut as the only thing that
differs: the **worst rate drop over nine `( j, k )` pairs is 0.055 of an
order**, against the 0.25 a moving cut is allowed, and the crossed arm is
*faster* in seven of the nine.

**SO THE CAP ABOVE IS THE DIVERTED CAP TOO.** `min( k+1, j+1.5 )` for `ψ_h` and
the `k ≤ j` threshold for `ψ*` are properties of the profile's exponent, and a
null on the edge does not add a term to either. The solved half is XP-3's.

**TWO LIMITS, BOTH IN THE MEASUREMENT RATHER THAN AROUND IT.** Only the *rates*
compare — the two arms are not normalised to a common magnitude and their
constants stand up to 2000× apart, which is why the assertion is a difference of
rates. And it is best approximation, so it bounds what any method on these
spaces can do and says nothing about whether MEQ's solve attains it on a
diverted machine, where the fill, the moving support and the X-point border all
still apply.

## At `j = 0` the question does not arise: Newton cannot solve it at all

**THE SHARPEST FB-4 FINDING, AND IT IS ABOUT THE JACOBIAN RATHER THAN THE
ORDER.** With the support read off the solution — `Ω_p = { ψ_h > 0 }`, nothing
telling the solver where the edge is — a source with `p'(0) ≠ 0` **does not
converge**: not at `k = 1, 2, 3`, not at `n = 8, 16, 32, 64`, **not started from
the exact solution**, and **not under `PicardThenNewton`**, which cures every
other hard case in this tree.

Starting from the exact solution and failing is what rules out the comfortable
explanation. This is not a basin.

**WITH A FIXED RULE THE RESIDUAL IS DISCONTINUOUS IN THE UNKNOWNS**, which is
worse than Lipschitz but not differentiable. A quadrature point sits at a fixed reference
position; as the coefficients move, `ψ_h` at that point crosses `ψ_bnd` and `F`
there jumps from zero to its edge value, so the element integral jumps by
`w_q·|jump|`. Measured on one cut element, sliding the level set across it and
sampling the integral at ever finer intervals — the largest step between
neighbouring samples, as the interval is quartered:

**The plain rule's step does not shrink**, which is what distinguishes a jump
from a steep slope; the composite's does. At 3.4% of the integral's own scale
that is not a small perturbation, and Newton is chasing a root of a
discontinuous function — which is why an exact starting point and
`PicardThenNewton` are equally useless. At `j = 1` and `j = 2` the two rules
agree to the last figure, because `F → 0` continuously as a point crosses.

**SO A CUT RULE *WOULD* FIX `j = 0`, AND NOT BY IMPROVING THE ORDER.** With the
integration domain following the level set, the integral is a continuous — and
differentiable — function of the coefficients, and its derivative carries
exactly the surface term `∮ F φ/|∇ψ|`, which the cut
*surface* rule supplies alongside the volume one. **That is the one thing worth
building a cut rule for**, and the prize is solvability at about second order
rather than `k+2`, since the approximation cap of `j + 2.5 = 2.5` stands
regardless. Every confined shipped example has `F( 0 ) = 0`
(→ **[M-423](MEASUREMENTS.md#m-423)**), so what it buys is a capability — a
pedestal table — and not a repair.

**THAT ROUTE IS `EDGE-NEWTON-PLAN.md`; ITS RULE, ITS SERIAL SOURCE AND ITS
SOLVE ARE BUILT, AND THE DRIVER DOES NOT REACH THEM.** `meq::CutRule` (CE-0),
the cut source with its edge Jacobian on `SourceIntegrator`
(`GradShafranovSolver::setCutPlasmaEdge()`, CE-1, off by default), and the
solve (CE-2) are in the library. The Jacobian is checked against a central
difference at `j = 0` (→ **[M-425](MEASUREMENTS.md#m-425)**,
**[M-429](MEASUREMENTS.md#m-429)**), in single to a floor that includes the
difference's own truncation at single's step
(→ **[M-431](MEASUREMENTS.md#m-431)**). A solve on the cut rule runs the
bordered loop whatever its borders, with its linearisation chosen per step by
a `meq::LinearisationPolicy`, and **at `j = 0` it converges** on
`MovingPlasmaEdge` cold, from the exact solution and under the bordered
Picard, in 3 to 5 full steps at `k = 1, 2, 3` and `n = 8` to 64, quadratically
at `j = 0` and `j = 1` (→ **[M-433](MEASUREMENTS.md#m-433)**). `ψ_h`
converges at `min( k+1, j+1.5 )`, where the fixed rule has it: exact
integration on a fixed mesh does not move it, and the best approximation's
`j+2.5` is `PLASMA-EDGE-PLAN.md`'s. `q_h` reaches its bound and `ψ*`
`min( k+2, j+2.5 )` except at `j = 0`, `k ≥ 2`
(→ **[M-434](MEASUREMENTS.md#m-434)**), with the plasma current prescribed
as without it (→ **[M-441](MEASUREMENTS.md#m-441)**).
**The borders read the cut rule too** (CE-3): `ψ_ax`'s and `ψ_b`'s columns,
the prescribed current's column, row and corner, and a delivered `Ω_p`
integral's row carry the edge's domain derivative beside their interior
part, each the bordered residual's derivative at `j = 0` to the
difference's truncation (→ **[M-438](MEASUREMENTS.md#m-438)**), and with
them the bordered Newton is quadratic at `j = 0` where without them it is
linear (→ **[M-439](MEASUREMENTS.md#m-439)**). The X-point element is
split along the line through `x_X` that cuts off the private flux region,
and the diverted machine solves on the cut rule with no freeze, quadratic in
every component (→ **[M-440](MEASUREMENTS.md#m-440)**); at `j = 0`, a
pedestal on its profiles, it solves by continuation in the pedestal,
superlinearly (→ **[M-443](MEASUREMENTS.md#m-443)**), at a stage 0.002 to
0.004 below a fold of its branch (→ **[M-450](MEASUREMENTS.md#m-450)**). On
the cut rule the machine has three discrete equilibria at `j ≥ 1`, within
3 cm of one another and each converging with `h`; which one a cold solve
reaches, if any, depends on the mesh, the seed and where `ψ_b` starts
(→ **[M-449](MEASUREMENTS.md#m-449)**). Under the conductor
split the cut rule's level set is `ψ_p,h + I_r ψ_c`, the conductor flux's
degree-`k` interpolant, and the split solves on it at the unsplit answer
(→ **[M-442](MEASUREMENTS.md#m-442)**). A prescribed current the plasma
term cannot tell from zero, which leaves the scale undecided, is refused at
the start (`setPlasmaCurrentDeterminacy()`,
→ **[M-441](MEASUREMENTS.md#m-441)**). The driver is CE-4 and CE-5. The source
integrated exactly over each cut element on Fries & Omerović's simplex rule,
rebuilt every iterate, with the edge's domain derivative in the Jacobian and
its border columns, and the support's membership, the limiter contact,
limited against diverted and the axis value taken as semismooth maxima: one
bordered Newton, with no support sweep and no freeze. Its second gain is
at `j ≥ 1`. The freeze manufactures a jump at the frozen edge
(→ **[M-315](MEASUREMENTS.md#m-315)**). A fixed rule's Jacobian jumps as
points cross the edge, which is the 1.7–1.8 below. An exact rule removes
both.

**AND THE ROUTE TO `k+2` AT `j = 0` IS DESIGNED AND NOT BUILT.**
`PLASMA-EDGE-PLAN.md` is the plasma edge as an interior interface coupled at a
distance — two HDG subdomains meeting across an `O(h)` band, with the interface
trace as a modal border, which is FB-1's structure with the exterior DtN
replaced by a second interior solve. It reuses stage 5, `TransferPath`,
`ElementExtension`, `ExtensionBoundaryQuadrature` and the bordered Newton; its
PE-0 is run (*PE-0* below), and it covers limiter plasmas only — the transfer
families give out at an X-point.

`∂F/∂ψ` also acquires the surface term `F·δ(Ψ)` that `meq::Source` structurally
cannot carry, so on the fixed rule `j ≥ 1` is a **precondition** of MEQ's
free-boundary path rather than a convention; on the cut rule the surface term
is the edge term `J^Γ`, which the driver carries beside a box, at both labels
(CE-8, its default there), and elsewhere from CE-5.

At `j ≥ 1` the residual is `C¹` and Newton is ordinary — 3 to 4 iterations at
every mesh and degree, `2.71e-01 → 9.22e-04 → 8.88e-07 → 4.20e-12` at `j = 1`,
and `2.71e-01 → 3.20e-06 → 5.20e-13` at `j = 3`. The observed order is
**superlinear rather than quadratic** at `j = 1`, about 1.7–1.8, which is what a
`C¹`-but-not-`C²` residual gives: `∂F/∂ψ` itself jumps at the edge, so the
Jacobian is not Lipschitz.

**THE DRIVER HAS NO CUT-RULE DERIVATIVE GAP, BECAUSE IT USES NO CUT RULE.** With a
fixed Gauss rule the quadrature points do not move, so the assembled Jacobian is
the **exact** derivative of the assembled residual whatever the edge is doing.
A cut rule creates the sensitivity-to-the-level-set gap, and the edge term of
`setCutPlasmaEdge()` is what closes it: switched off, the element check misses
by `O( 1 )` at `j = 0` (→ **[M-425](MEASUREMENTS.md#m-425)**). And on the
cut rule the Jacobian is Lipschitz at `j = 1` too: one step from a perturbed
answer reads `e₁/e₀²` constant over three decades, where the fixed rule's
wanders by up to 13× (→ **[M-433](MEASUREMENTS.md#m-433)**).

**THE MOVING EDGE COSTS THE RATE NOTHING.** `MovingPlasmaEdge` against
`PlasmaEdge` at the same `j` and `k`, on the same meshes: 2.000/1.995/3.012
against 2.000/1.998/3.010 at `j = 1, k = 1`, and 2.435/2.461 against
2.431/2.455 at `k = 3`. The order is a property of where the edge **converges
to**, not of its having moved to get there. So the two fixtures are a matched
pair and the fixed one is where a rate study belongs.

**THE FIXTURE PAIR, AND WHY THERE ARE TWO.** `PlasmaEdge` puts a
`Δ*`-harmonic vacuum field outside a prescribed circular edge, so `F` is
supported in the plasma **and nowhere else** — the free-boundary structure — at
the price of a cut that does not move. `MovingPlasmaEdge` makes the plasma
exactly `{ψ > 0}` of its own solution, at the price of a smooth background
source outside it. **The price is not laziness and cannot be avoided**: `Δ*`
has no zeroth-order term, so it obeys a maximum principle and `{w > w₀}` can
never be compactly contained for a `Δ*`-harmonic `w` — a real equilibrium
confines its plasma with **coils**, and a manufactured fixed-boundary problem
has to put something there instead.

**The transmission row** `∫_Γ E_h(q_h)·ν C_m dΓ` is the Neumann half of the
coupling, and its MFEM half is upstream's `mfem::ExtensionBoundaryQuadrature`.
**Its weights are signed**: an unsigned weight integrates a folded sweep with
multiplicity. MEQ's own disc does not fold.

**THE TRANSMISSION ROW IS MEASURED AGAINST A CLOSED FORM.**
`exteriorTransmissionRows()` sweeps `Γ` with that routine, evaluates `E_h(q_h)`
at each foot through `mfem::ElementExtension`, and contracts against each mode.
**The integral carries no `1/R` and that is not an omission**: the exterior block
is diagonal in the weight `dΓ/R`, and MEQ's `q` *is* `(1/R)∇̄ψ`, so `q·ν` tested
in the plain measure already carries the radius the exterior side carries in its
weight. Writing `dΓ/R` would divide by it twice. The flux is the asset again.

`theTransmissionRowIsTheBoundaryIntegralItClaims` feeds it fields the space
represents exactly — constants `(1,0)` and `(0,1)`, then the linear `(z,R)` —
so the integral collapses to a quadrature of pure geometry and the check is
against a closed form rather than a re-implementation. **7.8e-16 to 1.4e-13**
over three modes. The constants pin the vdof ordering, the sign against
`MixedSystemForm`'s `−q` and the measure; **the linear rung is the one that exercises
the extension**, because a constant is what an element's polynomial gives at any
point whether or not `TransformBack` found the right reference coordinates, so a
clamped inverse map — the failure `ElementExtension` exists to prevent — is
invisible to it.

**A TILING RESIDUAL THAT CONVERGES IS NOT NECESSARILY GEOMETRY: TWO THINGS
CONVERGE.** `ExtensionBoundaryQuadrature`'s acceptance is that the boundary
weights sum to `|Γ|`. A residual falling at about `O(h²)` can be lost coverage,
or a curve the *rule* under-resolves, which straightens as `h` falls. Refining
the **rule** at fixed `h` separates them, because no quadrature recovers
coverage that is not there. On MEQ's circle coverage is exact with the cone and
without it; what a vertex cone costs is the *smoothness* of `ξ ↦ a(x(ξ))` — it
drives the two interpolated vertex directions apart, the foot map roughens and
backtracks, and a fixed-order Gauss rule under-resolves it. **The repair is
never relaxing the gate**: a column that keeps moving is measuring the
instrument, and the way to tell is to refine the instrument at fixed geometry.

**`transmissionQuadratureOrder` IS 40**, because the transmission row is the
same rule over the same foot map. `theTransmissionRowIsTheBoundaryIntegralItClaims`
cannot check that: it builds its reference with the *same* rule the row uses,
so the quadrature error is common to both sides and cancels **exactly** — which
is what isolates the ordering, the sign and the measure, and is why it reads
1e-16 while being blind to resolution. It pins both to 80, because **same** and
**high** are separate requirements: same isolates the contraction, high stops a
coarse pin hiding an inadequate shipped default.

**`VertexConePath`'s four-argument constructor builds no cone**, upstream's
default (a `use_cone` flag), so a case whose subject is the cone passes
`use_cone = true` explicitly: `theConeCostsRuleOrderAndNotCoverage`, and
`theBoundarySweepTilesGammaAndTheRegionSweepTilesTheGap`, where signing matters
only where the foot map backtracks and the cone is what makes it backtrack. A
default that changes under a test whose subject IS that default is the shape to
expect.

**WITH THE ENDPOINT DIFFERENTIATED EXACTLY, BOTH SWEEPS TILE TO ROUND-OFF.**
Every path MEQ builds carries its level set's gradient (`meq::LevelSet`), so
the weights take `da/dξ` in closed form and nothing is differenced. The boundary
sum reads 5.3e-16 to 2.8e-15 in double and the region sum 5.3e-16 to 1.9e-13,
both a couple of `eps` in single, and both are asserted at the round-off floor.
The cone still costs rule order — at `n = 12`, q8 2.4e-10, q12 3.0e-13, q20
8.8e-16 — and nothing else, so
`theConeCostsRuleOrderAndNotCoverage` asserts coverage at the finest rule with
the cone and without it. Which of two round-off columns is smaller is not
asserted (→ **[M-324](MEASUREMENTS.md#m-324)**).

**`gammaHIsStarShapedAboutTheCentreAndStaysSoUnderRefinement` asserts
`margin ≥ 0`, not `> 0`.** The margin reads **exactly `0.000000000e+00`** at
every mesh, and an exact zero repeated across three meshes is not geometry. `Γ_h` is a union of background
element faces, so it carries axis-aligned ones, and a **horizontal** face with an
endpoint on `z = centreZ` has `(x − c)` purely radial against a purely vertical
`n` — exactly zero, and `MakeCartesian2D`'s diagonal split is not symmetric about
that line, so such a face survives at every mesh. A ray through that corner is
**tangent**, not a ray meeting `Γ_h` twice, and the margin is never negative; the
strict inequality is false for every staircase. The control — a centre outside the disc,
reading `−1` — is what keeps the `≥` from being vacuous.

## FB-1a and FB-A: the half-disc, and what the axis costs

**FB-1a: THE CORNER WHERE `Γ` MEETS THE AXIS IS BENIGN.**
`theSolverReachesTheExteriorDatumOnTheHalfDisc` **solves** on a semicircle
centred on the axis, with the exterior datum *given* rather than solved — FB-1
minus the border. Rates in `ψ`: **1.99, 2.99, 3.99** at `k = 1, 2, 3`; in `q`:
1.94, 2.67, 3.93. So the corner where the lifting weight `C = R` vanishes is
**benign**. `q` at `k = 2` sitting short is FB-A's half-order axis loss
appearing in a real curved-boundary solve.

**A NON-ZERO DATUM ON `Γ` IS A LOAD ON THE FLUX EQUATION, NOT ESSENTIAL TRACE
DOFS.** `setBoundaryData()` is projected against `fittedMarker`, and
`HDGExtensionIntegrator` supplies only the *solution-dependent* half of the
transferred datum, which is the whole of it exactly when `g` is homogeneous.
Setting `Γ_h`'s trace dofs and letting `FormLinearSystem` eliminate them changes
**not one digit**: the flux divergence form's boundary face integrator carries
`fittedMarker`, `EnableHybridization` registers a boundary flux constraint only
on the attributes it finds marked there, and **`Γ_h` is not among them**, so its
trace dofs are essential in name while nothing couples to them.
`setExteriorDatum()` imposes the datum as `miniapps/hdg/extension.cpp` does — as
a **load term on the flux equation**,
`fform->AddBdrFaceIntegrator( new VectorBoundaryFluxLFIntegrator( datum ),
bdr_gamma_h )` with `datum` a `PathTraceCoefficient`, which is `⟨ψ̂, v·n⟩` of
(8a) where a non-homogeneous `g` belongs — and **negates**, as the miniapp does
(`pNatural = -pExact`, *"the datum as the flux equation takes it"*): MEQ's flux
block holds `−q` for the same reason Darcy's does, so the conventions coincide.
The miniapp exercises a non-zero datum on all three of its problems, so there
is no MFEM defect here.

**And the coupled domain must reach `R = 0`**, because the exterior expansion is
only valid on a semicircle centred on the axis. So FB-A is FB-1's prerequisite
rather than its warm-up, and the `O(1/h)` conditioning below is what FB-1
inherits.

FB-A is the one stage that needs no free boundary at all: a vacuum solve on a
mesh whose inner edge is `R = 0`, where the flux mass `(R q, v)` degenerates and
the operator's `1/R` is not integrable.

**IT IS MEASURED AGAINST A CLOSED FORM**, which is stronger than a bounded
trace condition number: there are polynomial `Δ*`-harmonic functions vanishing
on the axis, `r²`, `r² z` and `r⁴ − 4r²z²`, in `tests/analytic/VacuumHarmonic.hpp`.
The fixture recomputes `Δ*` by central differences rather than trusting the
algebra — `r²(r² − 4z²)z`, which looks like a fourth, has `Δ* = −16r²z` — and
`r⁴/8 → r²` is kept as the control that says the operator
being differentiated is MEQ's.

→ **[M-13](MEASUREMENTS.md#m-13)** — `k` · `ψ`, axis / control · `q`, axis / control · conditioning ratio grows by

**`ψ` is unharmed by the axis and `q` is short by about half an order**, and the
conditioning penalty is **`O(1/h)`** — the on-axis column doubles with every
halving of `h` while the control settles. Over an eightfold refinement that is
7.2 to 7.6 against the 8 a clean `1/h` gives and the 64 a `1/h²` would.

**One mechanism, and it is the weight rather than the singularity.** `(R q, v)`
gives the element touching the axis a weight of order `h`: its diagonal is the
smallest in the system, which is the `1/h`; and it is the element the method
controls least while an unweighted `L2` counts it in full, which is the half
order. `q` is *bounded* and the mass matrix *positive definite* — both measured
— and neither is what gives way.

**It does not block FB-1.** MEQ's trace solve is direct, and a direct solver is
nearly insensitive to conditioning at 2D serial sizes; `ψ`, which is what the
coupling transmits, keeps full order. `1/h²` would have stopped it.

**`k = 3` escaping is a property of the fixture, not of the method** — its `q`
is a quadratic, so `P_3` has room to spare. A higher-degree flux should show the
deficit there too (`TODO`, *Free boundary: the questions the campaign left
open*).

**Two traps, both recorded in `CLAUDE_HDGGS.md`.** The conditioning
had to be measured on the **linear** path, because under NPC `reducedOperator()`
is a `MixedSystemNPCOperator` with no entries — `theTwoPathsAgreeOnTheVacuumField`
pins the two paths at 1e-16 so the conditioning is a statement about the system
the rates were measured on. And the affine-source check had to assert the
**residual drop** rather than `newtonIterations() <= 1`, which fails at the
finest mesh (`CLAUDE_HDGGS.md`, *One more test moved from the stopping rule to
the property*).

## XP-0: MEQ locates an X-point at the order its flux converges at, unseeded

**The cheapest diverted stage, and the one everything above XP-1 assumes.** `Soloviev::nstx()`'s X-point is fixed by the twelve
Cerfon–Freidberg constraints at `( 0.699700, −1.716000 )`, so it can be measured
against a closed form with no free boundary, no normalisation and no coupling —
the same shape as FB-A.

**NOTHING IS SEEDED, AND THAT IS THE PART WORTH KNOWING.** `findAxis()` and
`tryFindAxisFrom()` cannot reach a saddle by construction — both filter on
`AxisSense` — so what reaches the X-point is `sweep()`, which roots every element
from its own centre and its own quietest flux node. On a box holding exactly one
saddle it returns exactly one, at every `k` and every `n` tried, so the located
point carries no prior at all. The coarsest row is the proof: at `k = 1, n = 4` it
lands 3.5e-3 away. `overshoot` is exactly zero at every point, so
`setContainment()` never arbitrates here.

**THE ROOT FINDER ADDS NOTHING, AND HERE THAT CAN BE SAID TWO-SIDEDLY.**
`q_h( x_h ) = 0` and `q( x* ) = 0` give `x_h − x* = −J⁻¹( q_h − q )( x* )` with
`J = dq/dx = Hess( ψ )/R`, which is **symmetric** — a Hessian being so — with
eigenvalues `+0.899099` and `−0.578731` at this saddle. So the position error is
trapped between **1.112** and **1.728** times the pointwise flux error, and over
all fifteen points the measured ratio is **1.11 to 1.73**, touching both ends. The
axis study can only state the upper half: there the window is 0.77 to 3.27 and the
measurement never reaches either end. The test computes the window from the
fixture's own Hessian rather than quoting it.

**THE REFERENCE HAS TO BE CHECKED FIRST AND ONE FIXTURE FAILS THAT CHECK.**
`nstxAsPublished()`'s prescribed X-point carries `|∇ψ| = 2.97e-02` and its saddle
is **9.10e-02** away, at `( 0.695811, −1.806937 )` — exactly what `Soloviev.hpp`
records. A rate study against that point would converge at a clean rate to a place
the finder is right not to be, which is this tree's standing hazard. It ships as
the control in `theClosedFormXPointIsASaddleOfTheClosedForm`, so that "`nstx()` is
the right fixture" is a measurement rather than a preference.

**A FOUR-LEVEL SEQUENCE IS NOT ENOUGH AT `k = 1`, AND THAT IS THE SEQUENCE AND NOT
THE FINDER.** On the axis study's `{ 4, 8, 16, 32 }` the position rate is
**1.685**, under `k+1` less 0.25 of slack; five levels give **1.814** and `n = 128`
gives 1.916 from `n = 4` and 2.017 from `n = 8`. The pointwise error of `q` at the
same point does the same thing in the same places — 1.696 then 1.862 — while
`L2( q )` sits at 1.971 throughout. A pointwise error carries a constant that is
wherever in its element the point falls, so a short sequence measures the ratio of
two of those constants as much as it measures an order. **And there is no sequence
comfortable at all three orders at once**: `n = 128` lifts `k = 1` to 1.916 and
drops `k = 2` to 2.884, because at `n = 64` the X-point happens to fall where `q_h`
is unusually good. So the shipped case asserts the rate **and** asserts that it
agrees with the pointwise flux error's own rate to 0.3 — measured 0.048, 0.022,
0.057 — which is the assertion that separates *the finder is wrong* from *the field
is coarse here*.

**AND `audit.consistent()` CANNOT HOLD OVER A BOX ENCLOSING BOTH, WHICH IS
ARITHMETIC RATHER THAN A DISCRETISATION FAILURE.** Poincaré–Hopf says an
outward-transverse `q` gives sum-of-indices `= χ = 1`; the interior indices are
`+1` at the axis and `−1` at the X-point and sum to 0; so `q` is not
outward-transverse on any such box, at any mesh, and the degree is entitled to
disagree with χ. Measured at three orders: degree 0, χ 1, `transversality 0.00`.
The half of the theorem that needs no hypothesis — degree equals the sum of the
indices inside — holds at every order, and it is the half a diverted
free-boundary solve would use: *the sweep has found everything the boundary says
is in there*.

**THE SEEDED SADDLE SEARCH.** `sweep()` costs one Newton per element;
`tryFindCriticalPointFrom( R, z, AxisSense::Saddle, found )` is the seeded route
— `tryFindAxisFrom()`'s own seed-and-rings contract, one piece of code, with the
axis-named forward refusing `Saddle` so that *axis* keeps meaning axis. It is
measured in `theSeededSaddleSearchCostsLessThanASweep`: the same X-point to
round-off for a **thirtieth to a two-hundredth** of the Newton solves, the ratio
widening with refinement because rings are an absolute element count and a sweep
is the whole mesh.

**XP-3 DOES NOT NEED IT.** Its border does not relocate the X-point at all: the
two rows `q_r = q_z = 0` ARE the root find, so Newton moves the point and all the
border needs per iterate is a **point location** — which element holds
`( R_X, z_X )` — and not a search. What the seeded search is for is XP-2, which uses it every
sweep, and XP-3's own acceptance, which checks the border's answer against an
independent root find on the same field.

## XP-3: the X-point is two more unknowns of the same Newton

**The last rung before a diverted machine case.** `meq::GradShafranovSolver::setXPointBoundary` is the whole interface, and
what it adds to the bordered system of FB-5 is

```
q_r( R_X, z_X )             = 0
q_z( R_X, z_X )             = 0
psi_bnd - psi_h( R_X, z_X ) = 0
```

with `( R_X, z_X )` unknowns beside `ψ_ax`, `ψ_bnd`, the profile scale and the
exterior coefficients. `tests/convergence/XPointBorder.cpp` is the acceptance and
it shares XP-2's fixture through `tests/convergence/DivertedMachine.hpp` — the
same machine and not a copy of it, because the headline assertion is agreement
between the two.

→ **[M-86](MEASUREMENTS.md#m-86)** — the sweeps · where it closed · against XP-2 · the cost · the `ψ_ax` first step

**THE TWO NEW UNKNOWNS COST NO BACKSOLVE, AND THAT IS NOT OBVIOUS.** The bordered
elimination pays one backsolve per border COLUMN, `c_j = ∂R/∂p_j`, and the field
residual does not contain `( R_X, z_X )`: they reach it only through `ψ_bnd`,
which has a column already. So both columns are **exactly zero**, `z_j = J⁻¹0 = 0`,
and the system grows from `( N + 2 )` to `( N + 4 )` in the dense corner alone.
An X-point costs two rows of a 4×4 and nothing else.

**THE CORNER BLOCK IS EXACT.** `∂( q_r, q_z )/∂( R_X, z_X )` is not an
approximation of the **continuous** Hessian, which has no solved variable
behind it — differentiating an L2 field of degree `k` leaves `k−1`, the wall the
band continuation of `B` meets. Newton needs the derivative of the **discrete**
residual with respect to the discrete unknowns, and `q_h` is a polynomial on
its element, so `∂q_h/∂x` there is exact arithmetic, not an approximation of
anything. Nothing on this path is differenced, and the same goes for `∂ψ_h/∂( R_X, z_X )` in the `ψ_bnd` row. *Approximating a
continuous object and differentiating a discrete one are different questions, and
the second is the one a Jacobian asks.*

**THE `ψ_bnd` ROW'S TWO NEW ENTRIES ARE NOT `R q`.** `ψ_h` and `q_h` are separate
solved fields whose identity `∇̄ψ = R q` is only weak, so the row takes the
potential's own derivative from the same element. Both entries vanish at a
converged X-point either way, which is exactly why writing them costs nothing and
leaving them out would be invisible until the order was measured.

**WHAT IS GENUINELY NOT SMOOTH IS THE ELEMENT CHANGING.** `q_h` is discontinuous
across a face, so carrying the point over a mesh line changes the polynomial the
rows evaluate, by `O( h^{k+1} )`. The element is therefore frozen within a
Jacobian and re-decided at each accepted step — the discipline the axis row and
the limiter contact already keep — and a point a hair outside its own element is
evaluated **in** it rather than refused, so a step across a face is a jump in the
residual rather than a failure to have one. `locateFieldPoint()` is that, and it
uses MFEM's **unprojected** inverse map: the default `NewtonElementProject`
clamps, and a clamped point reports an overshoot of zero however far outside it
really is, which is the clamped-inverse-map failure `CLAUDE.md` already records.

**IT IS NOT CHEAPER IN NEWTON STEPS THAN XP-2 AND THE WIN IS STRUCTURAL** — 21
steps against 18 on the same fixture in the same process, M-86. What it buys is
that the X-point stops being an **outer state**: XP-2's fixed point has two, which critical point bounds the plasma and which elements carry current,
and XP-3 removes the first by making the position differentiable, which it is. It
does not touch the second, which is not, so this case still freezes the support
and still re-decides it between solves.

**THE OBSERVED ORDER IS THE FIXTURE'S CEILING AND NOT THE BORDER'S, AND ONLY THE
CONTROL COULD SAY SO.** XP-3's bootstrap tail reads 1.664 and XP-2's — the same
bordered system less exactly these two rows — reads 1.667. Neither is quadratic,
and what caps them is not known: the candidates are the axis argmax hopping
elements, an `O( h^{k+1} )` kink, and the element-granular plasma support. The
acceptance is therefore a **comparison** rather than an absolute bound, which is
the only honest reading. A clean quadratic run on a bordered free-boundary solve
is `LimiterCurve`'s, on a fixture with none of that.

**THE FIRST NEWTON STEP OF EVERY BORDERED SOLVE IS TAKEN WITH THE `ψ_ax` BORDER
DECOUPLED, DELIBERATELY.** `constraintLocated` is last written by the `peakAt()`
that computes the convergence target, which runs on the **cold** state where no
axis exists, so iteration 0 builds the empty row and every iteration after it
builds the real one. The decoupled step is `ψ_ax ← max ψ_h`, which is
conservative, and on the diverted machine it is what keeps the iteration in the
physical branch's basin. Coupling it from step 0 takes XP-3 from 14 steps to 10
with the same answer in every digit, and takes XP-2 from 7 steps to 3 onto a
different branch, `ψ_ax` 8.052272e-02 against 8.266004e-02 with the X-point
1.26e-02 m away (M-86). It is a branch-selection question rather than a Jacobian
one: the flag beside the code says not to "repair" it without measuring the
second row.

## XP-4: the diverted machine from a file, and against `freegs4e`

**TWO KEYS, AND THE SECOND IS THE ONE THAT IS NOT OBVIOUS.**
`[boundary.xpoint] R, Z` seeds `setXPointBoundary()` — and it is a SEED, which is
the whole difference from `[boundary.limiter]`: the driver carries it forward
across adaptive cycles as it carries `psiAxisGuess`, echoes nothing of it back
into the `.nc`, and reports how far the solve moved it.
`[solver] PlasmaSupportSweeps` is the other half, and it is the outer loop XP-3
deliberately left standing: freeze the support, solve, refreeze at the answer,
solve again, stop when a sweep changes nothing.

**THE LOOP'S FIRST SWEEP NEEDS A `ψ_bnd` THE SOLVER CANNOT YET SUPPLY.**
`psiBoundary()` is the CONVERGED value and there is none before the first solve,
so the driver reads `ψ` of the initial iterate at whichever bounding point the
file named — the X-point seed, the limiter contact, or the maximum over the
meshed limiter surface. Getting the iterate is `prepare()`: `setInitialGuess()`
only records the guess, and what puts it into `potential()` is the projection
`prepare()` does, which `solve()` would do a moment later anyway. That costs one
assembly per cycle and is the only route that works for the ramp and the bump,
which arrive as `Coefficient`s and have no field to read.

**AND THE FREEZE IS LEFT IN FORCE AFTERWARDS, DELIBERATELY.** The answer is the
solution of the problem the LAST sweep posed — that support, that threshold — and
everything downstream reads the source: the post-processing, the estimator, the
flux surfaces, the axis check. Thawing would evaluate `F` on a support the
residual was never driven to zero on, which on a settled loop is the same support
to round-off and on an unsettled one is a different problem wearing the answer's
numbers. So the fixed-point question is ANSWERED — `plasma_support_settled` in
the `.nc` — rather than smoothed over by a last refresh nobody solved with.

**THE DRIVER REPRODUCES `XPointBorder`'s IN-PROCESS ANSWER TO EVERY PRINTED
DIGIT**, per-sweep iteration counts included, which is the check that says the
TOML route and the API route are one computation.

**AGAINST `freegs4e`, AND THIS COMPARISON IS SHARPER THAN THE LIMITED ONE.**
`theDriverSolvesALimitedTokamak` hands BOTH codes the same limiter point, because
freegs4e's own contact is a maximum over grid CELLS that moves 0.6 m between
129² and 513²; that case deliberately takes the contact-finding out of the
comparison. Here nothing is handed over — MEQ solves for the null as three rows
of its Newton, from a seed 7.07e-02 m away, and freegs4e finds it by a
critical-point search — so the agreement in its POSITION is a result.

→ **[M-87](MEASUREMENTS.md#m-87)** — the field by region; on the shipped mesh now X-point 7.8e-04 m · `ψ_ax` 1.6e-03 · `ψ_bnd` 2.2e-03, and MEQ's refined answer is 1.7e-03 from freegs4e's ([M-767](MEASUREMENTS.md#m-767))

**THE FIELD COMPARISON'S WORST NODES ARE THE CONDUCTOR MODEL AND NOTHING ELSE.** Over every
comparable node the relative `L∞` is **2.973e-01**, which read alone would be a
failure; **all of it is inside two coils**. `P2L` and `P2U` are freegs4e
FILAMENTS — a point source with a logarithmic singularity — and MEQ meshes them
as 0.1 × 0.1 m rectangles carrying a uniform current density, so a node inside
one compares two conductor models rather than two solvers, and no refinement of
either closes it. Excluded with a 5 cm collar, 5478 nodes agree at **5.3e-04**
relative `L2` and **1.8e-03** `L∞`, worst on the outboard midplane near the
plasma edge rather than anywhere near a conductor. `P1L` and `P1U` are
`ShapedCoil`s and agree by construction — and contribute no nodes at all, sitting
outside the reference's own box.

**`compare.py --exclude-box` REPORTS THE EXCLUDED REGION AS A ROW OF ITS OWN
rather than dropping it**, which is the point: a comparison that quietly threw
away the nodes where it disagrees would be the instrument choosing the answer.
`--free-boundary` is the other flag and says there is no gauge shift and no
`-meta.json` — both codes solve `ψ → 0` at infinity, MEQ through
`meq::ExteriorDtN` on `Γ` and freegs4e through von Hagenow, so `ψ_ax` and
`ψ_bnd` are directly comparable numbers rather than differences, and the MXH fit
that floors the fixed-boundary rehearsal at 2–4e-04 m is absent entirely.

**~7e-04 IS THE FLOOR THIS COMPARISON CAN MEAN AND THE BOUNDS SAY SO.**
`fgsref.py` fits a `UnivariateSpline` to its own analytic profile shape before
solving and the fit MOVES it — **1.707e-02** of the amplitude in `ff'` — while
the TOML's tables are the analytic shape. The two codes are therefore solving
sources that differ at the per-cent level, and an agreement much tighter than
what is measured would be evidence of a shared mistake rather than of two right
answers.

## The diverted machine's support: the seed, and `ψ_bnd`'s starting value

**TWO SUPPORT TRAPS ON A MACHINE WITH COILS EACH CONVERGE TO A SPURIOUS
BRANCH** — on the diverted machine the upper null, 1.79 m from `freegs4e`'s, at
residual 2.8e-12, with the physics, the mesh, the tables and the guess all fine.
**The fill is switched on through the wrapper**: `plasmaSupport()` is not
virtual, so a flag set on the plasma source and not on the
`meq::CoilAugmentedNormalisedSource` wrapping it leaves `plasmaComponentWanted()`
reading `false` and XP-1 inert while the pointwise support works, which hides it
(*XP-1* above). **And the fill's seed excludes the conductors**: the argmax of
`Ψ` excluding only axis-touching elements is won by a coil's O-point exactly as
the axis competition is — inside P1L, then alternating with P2L. The exclusion
is tiered: off the axis and off the conductors, then off the axis alone, then
anywhere.

**THE SEED BELONGS TO THE LOCATED AXIS, BECAUSE THE FAILURE IS A NEAR TIE.**
`Component` is documented as a fill seeded at the element holding `psi_ax`, and
seeding at the argmax of `Ψ` agrees only while `ψ_ax` is the field's maximum,
which a conductor breaks. On `examples/diverted-tokamak.toml` an argmax seed
alternates for about thirty evaluations between the axis element at
`Ψ = 9.9847e-01` and the element beside P1L at `9.9878e-01` — three parts in ten
thousand, deciding the support, each flip moving it by two elements, so the
residual is discontinuous in the unknowns. A tie at 3e-04 cannot be broken by a
cleverer argmax; the axis is a located point, not a competition.

**`ψ_bnd`'s STARTING VALUE IS A LEVER WITH NO SAFE SETTING**, which is why it is
not initialised from its own border row and is not a key
(→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Initialising ψ_bnd from its own
border row*). From `ψ_bnd = 0` the first fill of the diverted machine calls 2274
of 2642 elements plasma; from `ψ_h` at the bounding point it calls 800. But the
limited machine started near its answer stalls from step 17 and drifts for the
rest of 200, where from 0 it converges in 11: near the answer the edge sits on
the limiter from step 0, on the boundary of flipping, while far from it a large
plasma shrinks monotonically and lands. And on the diverted machine the two
starts reach **two discrete equilibria**, each satisfying its own border row to
5e-12, that refinement does not merge — FB-R → **[M-132](MEASUREMENTS.md#m-132)**.
From 0 the solve reaches the right topology in 26 steps, `ψ_bnd` 0.33% from the
reference, and settles with the axis reported 6.9e-02 m out and `ψ_ax` 2.6%
high; from the guess's own value it reaches that same second solution in 17.
That axis position is checked against the coil list before it is quoted, since
the instrument also finds a coil's O-point on a machine with meshed conductors
(*`findAxis()` returns a COIL's O-point* below).
`GradShafranovSolver::setBoundaryFluxInitial()` exists for that measurement and
stays a library setter: a file key moving `ψ_bnd`'s start by 3e-02 would move the
reported `ψ_bnd` by a factor of six. What is left of FB-R is in `TODO`, *Free
boundary: the questions the campaign left open*.

## IV-3 to IV-5: coil currents are border unknowns of the same Newton

`GradShafranovSolver::setFreeCurrents()` makes a circuit's current one more
border unknown. The targets are rows:
* `addIsofluxTarget()`: `psi_h( P1 ) − psi_h( P2 ) = 0`;
* `addXPointTarget()`: the tracked saddle at a point;
* `addCriticalPointTarget()`: `q_h( P ) = 0`.

From a file, `Free` and `[inverse]` reach it through `meq::poseInverse()`, the
one translation the driver and the tests share.
`INVERSE-AND-RECONSTRUCTION-PLAN.md` is the design, and
[M-250](MEASUREMENTS.md#m-250) and [M-252](MEASUREMENTS.md#m-252) are the
measurements.

**THE COLUMN IS CONSTANT AND THE CORNER AGAINST IT IS ZERO, SO A FREE CURRENT
COSTS ONE BACKSOLVE A STEP.** On the meshed route a coil enters the residual
only as `mu0 R I/area` on its rectangle through `meq::SourceIntegrator`. That
is affine in `I` and independent of `psi`, the support and every border
unknown, so one forward difference of the residual per circuit per solve IS
the column. **No border row reads a current**: the plasma-current row
integrates `scaledF()`, the plasma term alone, and the transmission rows'
conductor moments are zero without an analytic conductor field. **The Newton
count is the test of the column**: the residual is exact whatever the column
says, so a column 10% wrong still recovers the currents, in seven steps.

**THE CORNER IS A CONSTRAINED LEAST SQUARES, AND THE CONSTRAINT IS THE WHOLE
POINT.** The border rows are the equilibrium's own equations and hold exactly;
only the targets are fitted, by `meq::solveConstrainedLeastSquares()` in the
null space of the border rows. **One least squares over every row is wrong in a
way reachable targets cannot show**: it trades the equilibrium's equations
against a target it cannot meet, and the first sweep of any inverse run is such
a case, its support frozen at a guess rather than at the equilibrium the targets
describe. It stalls with every border row at 1e-08 to 3e-07, on a state that is
not an equilibrium. The current columns are
scaled by their seeds, because a column per ampere sits five orders below one
per weber, and the target rows carry their merit weights.

**THE RANK AND SINGULAR VALUES REPORTED ARE THE TARGETS' OVER THAT NULL
SPACE**, which is the honest answer to how many current directions the targets
determine, and how well:
* all eighteen DIII-D coils against 21 isoflux rows is rank 18 at a condition
  of 1.04e+08, determined in exact arithmetic and in nothing a magnetics
  measurement supplies;
* with five rows the nullity is 13, the targets are met to 5e-17, and the
  currents are up to 2.7% from the machine's.

That second case is Lackner's §2.3 on one machine, asserted. **The rank alone
reports the first case healthy**, which is why the singular values go to
stdout and the `.nc`.

**ROW FOUR IS THE DISPLACEMENT `x_X − x_target`, LINEAR IN XP-3's UNKNOWNS.**
It is weighted into the merit by `xScale sqrt| det grad q_h |`, frozen at the
first iterate with a field, so it speaks XP-3's units. **It is not
`H ( x_X − x_target )` with the iterate's `H`**, whose derivative drops
`dH/dx ( x_X − x_target )`, which vanishes only at a met target, so on a best fit
the merit creeps uphill for 400 steps. *A
Gauss-Newton term "zero at the answer" is zero only at an answer that
exists.*

**A TARGET SET THE CURRENTS CANNOT MEET IS A BEST FIT, NOT A FAILURE**, plan
§4.5, and two things make it reachable:
1. **The inverse line search judges an exact-penalty merit**,
   `F²/2 + mu C`: `F` is the targets' share and `C` the equilibrium's, not
   squared, with `mu` raised to keep the step a descent direction. The
   augmented norm weighs the two alike, and with one free current every full
   step is refused at the bottom of the ladder.
2. **The solve stops at stationarity**: everything but the targets at the
   tolerance, and the corner's linearisation unable to remove more than the
   tolerance's worth of target misfit. `inverseTargetsMet()` is then false,
   and the driver writes everything, says so, and exits 4.

**THE TWO X-POINT ROWS ARE DIFFERENT QUESTIONS.**
* `addXPointTarget()` pins the saddle XP-3 is tracking, and is refused
  without it.
* `addCriticalPointTarget()` is freegs4e's form, and any critical point
  satisfies it.

On DIII-D they agree to 5.7e-11 because the tracked saddle is the one that
arrives. Negating a row together with its value is an equivalent mutant
(`−G = 0`). The control that matters is a coil that cannot reach the target,
which ends at a best fit with the null 1.2 cm short.

**THE CURRENTS LIVE IN THE `meq::CoilSet` THE SOURCE CARRIES**, written through
`CoilSet::setCurrent()` at every trial point, and the solver refuses any other
set by address. **The driver treats that set as shared state**:
* every solver it builds starts from the currents its attempt started from,
  so a retry is the same problem;
* a converged cycle carries its answer to the next;
* the no-axis fallback puts the first answer's currents back with its solver.

**REFUSED, EACH ONE A CONVERGED WRONG ANSWER OTHERWISE**:
* an analytic conductor field, where a current also enters the datum and the
  moments;
* a configured Device, whose integrand uploads a snapshot of the coil
  densities;
* `setBorderRegularisation()`, which damps a square corner;
* targets without free currents, free currents without targets, and
  `[inverse]` off the normalised path. The configuration refuses each of
  these before a mesh exists.

**AS A BASIN FINDER IT CONVERTS ONE CONFIGURATION, AND THE REASON IS THE
SUPPORT** → [M-253](MEASUREMENTS.md#m-253). IV-6 poses the fourteen cold
configurations inverse, with `freegs4e`'s targets and every supply free, and
releases them:
* from zero currents, none lands on the reference's basin;
* from a vacuum stage, six are green and only TCV of the five forward reds is
  converted.

`freegs4e` finds 13 of 14 the same way because it re-decides its core every
Picard step. MEQ freezes its support within a sweep, so a zero-current guess
floods the first sweep, and a free current can shift the flux level and empty
a frozen support. Neither the targets nor any border row sees a uniform
offset. **An inverse trial that leaves no plasma current is rejected** for
that reason, as one carrying the X-point out of the mesh is. *Converged with
every target met is not evidence of the basin*: five machines do exactly that
from zero currents with the axis at a vacuum O-point.

**A REJECTED TRIAL SAYS WHY.** `reportBorderSteps()` lists every step's thrown
trials and the last reason, and the exit message names the trial's throw rather
than defaulting to *"psi_ax through zero"*, which would report a step whose
every trial carried the X-point out of the mesh as one fatal step.

## PE-0: the premise is true, and the transfer costs the order

**`PLASMA-EDGE-PLAN.md` §6's first stage splits the plasma edge's order loss
into two halves.**
`tests/convergence/PlasmaEdgeConvergence.cpp` solves `PlasmaEdge` on `Ω_{p,h}` —
the elements lying entirely inside the disc — with `λ` given, which is stage 5's
curved-boundary machinery pointed at an interior circle. **The premise is true.**
On a fitted rectangle strictly inside the plasma the same equilibrium reads `k+1`
and `k+2` to two decimal places at `j = 0`, `1` and `2` alike, and on `Ω_{p,h}`
itself `ψ_h` climbs from the cut mesh's cap of `min( k+1, j+1.5 )` — **1.5 at
`j = 0` whatever `k` is** — to **2.00 / 3.04 / 4.01**. `j` leaves the rates:
`ψ*`'s spread over the three rungs falls from 1.11 / 2.04 / 2.18 on the cut mesh
to **0.07 / 0.18 / 0.29** on the uncut one.

**THE TRANSFER IS WHAT COSTS `ψ*` ITS ORDER.** Each row is run twice — with `λ` on `Γ_{p,h}`, where it is
the exact trace and the problem is consistent, and with `λ` on `Γ_p`, transferred,
which is what PE-3 must do because there `λ` is the interface unknown and lives
nowhere else. `ψ*` reaches **`k+2` on the first and never on the second**: 2.88 /
3.94 / 4.93 against 2.23 / 3.16 / 4.00 at `j = 0`. The two differ only in the
transfer, so **the missing order is the transfer's and not the plasma edge's** —
the same shortfall `ExtensionConvergence` records on the OUTER boundary, where it
asserts `k+1.5` rather than `k+2` for exactly this reason. **PE-0's acceptance as
`PLASMA-EDGE-PLAN.md` §6 writes it is therefore not reachable, and it is the
acceptance that has to move.** The case is red on that assertion and stays red,
per *Testing stance*.

**THE MESH-DEPENDENT FRAGILITY OF §9.4 IS THE TRANSFER'S, NOT THE CORNER'S.**
PE-0 meets a transferred solve failing on particular meshes on a **smooth
circle**: at `k = 3`
the transferred `L2(ψ)` is 3.39e-07 at `n = 16` and **5.89e-07 at `n = 24`**, with
`VertexConePath::NumWidened()` zero at every mesh, `dist( Γ_{p,h}, Γ_p )/h` in
[1.02, 1.33] so assumption P.1 holds, and a path quadrature raised to order 24
changing the sixth figure. **The corner sharpens the fragility rather than causing
it.** A per-pair rate is not assertable on the transferred route, which is why
PE-0's pairwise tier asserts that the error FALLS.

**AND THE `j = 2, k = 3` ANOMALY IS THE STAIRCASE.**
`theCutCapsTheOrderBeforeAnyMethodIsChosen`'s uncut column falls, 4.67 then 4.50
(`PLASMA-EDGE-PLAN.md` §7). On the solve `Ω_{p,h}`'s per-pair `ψ*` reads 4.70,
**4.50**, 4.74 — scatter, and rising rather than falling — while the fitted
rectangle reads 4.94 on the same equilibrium at the same `j`. Raising the source
rule from `2k+4` to `2k+16` moves the column in **no digit**, so it is not the
quadrature. What is left is `Γ_{p,h}`'s re-entrant corners — 225° and 270° on a
simplicial background, **[M-84](MEASUREMENTS.md#m-84)** —
where HDG's duality argument for `k+1` and `k+2` wants an `H²`-regular adjoint
and does not get one. The lever this tree already has is `meq::AdaptiveDomain`,
GS-2 §3.3's companion mesh.

## `ψ_bnd`: settable, an unknown, and reachable from a file

**This is FB-3.** It lives beside `ψ_ax`'s border, which it generalises, and
that border is described in `CLAUDE_HDGGS.md` under *Newton, and the obligation
it creates* — worth reading first, because `ψ_ax` is an unknown for a
*fixed*-boundary run with normalised profiles and everything below is what
makes `ψ_bnd` one too.

`ψ_bnd` **is settable AND is an unknown.** `setNormalisation( ψ_ax, ψ_bnd )` is
the interface and the profiles take `Ψ = (ψ − ψ_bnd)/(ψ_ax − ψ_bnd)` — on MEQ's
fixed-boundary problem `ψ = 0` on `Γ`, so `ψ_bnd = 0` there.

**The validation is on the SPAN.** With a boundary flux in hand `ψ_ax = 0` is perfectly
admissible; `ψ_ax = ψ_bnd` is not. The one-argument form is kept as a non-virtual
convenience passing zero, so every fixed-boundary caller is untouched.

**Asserted bit for bit rather than to a tolerance.** `Ψ` depends on `ψ` and
`ψ_bnd` only through their difference, so `F( ψ ; ψ_ax, ψ_bnd )` and
`F( ψ − ψ_bnd ; ψ_ax − ψ_bnd, 0 )` are the *same arithmetic* —
`the_boundary_flux_enters_only_through_the_span` requires `0.0`, which is what
catches a `ψ_ax` left where the span belongs. A tolerance would let that through
wherever `ψ_bnd` happened to be small. It carries a control, since a class
ignoring `ψ_bnd` outright would pass the translation check, and `dFdPsi` is
checked separately because it carries **two** factors of the span and a missed
one costs only the convergence, not the answer.

**The analytic fixtures REFUSE a non-zero `ψ_bnd` rather than ignoring it.**
Every equilibrium behind `ConvergenceHarness` is written for `Ψ = ψ/ψ_ax`, and
silently dropping a boundary flux would converge beautifully to the wrong
equilibrium.

**THE SECOND BORDER.** `setBoundaryFluxPoint( R, z )` makes `ψ_bnd` an unknown
pinned by `ψ_h` at the limiter contact (`LimiterConstraint::ExactPoint`, *FB-6
is beaten* above), and `solveWithNormalisation()` does a general `( N + 2 )`
elimination of which this is the `2×2` case. The row is the potential's shape
functions at the contact and the corner exactly 1, neither differenced.
`HighBetaConvergence` drives it and reads `ψ_ax`'s constraint at **1.88e-16** and
**0.00e+00** on two meshes. **NPC only, and refused otherwise** — under the
condensation `ψ` is a function of the trace through every element's source, so
both the row and the corner would have to be differenced.

**MEQ SOLVES FREE BOUNDARY FROM A CONFIGURATION FILE.** `[boundary.limiter]`
gives `setBoundaryFluxPoint()` its point and `[boundary.exterior]` gives
`setExteriorCoupling()` its DtN. `examples/free-boundary-halfdisc.toml`
converges in **7 Newton steps**, `ψ_ax = 9.758655e-02`, with four Gegenbauer
coefficients solved for beside it, and `theDriverReachesTheExteriorCoupling`
pins the driver against the library at **7.0e-17 over 7998 dofs**.

**AND ITS CONTROL IS WHAT MAKES THAT MEAN ANYTHING**: the same problem with the
coupling removed — a zero datum on `Γ_h`, which converges perfectly well — moves
`ψ` by **76.6%** in L2. A coupling that had silently done nothing would have
passed a driver-against-library check, because both sides would have done
nothing.

**`[boundary.exterior]` DEFINES `Γ` ITSELF, WHICH `[boundary.shape]` CANNOT.**
`meq::BoundaryShape` refuses a surface reaching `R ≤ 0` — rightly, a closed
plasma surface through the axis carries a non-integrable `1/R` — and this `Γ` is
a **semicircle whose flat side IS the axis**. So the two blocks are alternatives
and naming both is refused. The driver refuses `[mesh] RMin ≠ 0` at startup, with
no tolerance, for the reason `halfdisc.py` does: a domain stopping at `R = 0.05`
is not a slightly worse semicircle, the Gegenbauer modes do not span its
exterior at all.

**BESIDE `[mesh] File`, `[boundary.exterior]`'S PRECONDITIONS READ THE MESH,
NOT THE `[mesh]` BOX** — which is FB-6's own configuration, a gmsh half-disc
with the conductors meshed to plus the exterior coupling. The axis test
(`R = 0` exactly) and the radius test (`Γ` against the mesh's extent) use
`mfem::Mesh::GetBoundingBox`, and the transfer path's search length is the
largest element diameter, as on the adaptive path. Read from `[mesh] RMin` …
`ZMax`, which a file mesh leaves at their default of zero, the axis test passes
vacuously on a mesh nobody has looked at, the radius test refuses every file
with a message about a box the run does not have, and `mfem::VertexConePath`
aborts on a zero search length several frames deep in MFEM. **The transferable
part**: a curved-path quantity derived from `[mesh] RMin .. ZMax` describes a
box a file-mesh run never builds — expect it wherever a driver computes a
length.

**`buildSubdomain()` TAKES `AdaptiveDomain`'s RULE**, for the same geometry —
some boundary must be **generated** rather than none inherited. The half-disc's
flat side is the box's `R = 0` edge, which is fitted boundary wanting no
transfer.

**A `bump` INITIAL GUESS IS NOT A CONVENIENCE.** A ramp is
antisymmetric in `z` and describes no plasma; it exists to keep `ψ = 0` off the
trivial branch. Once the boundary is free the guess **chooses which equilibrium
is reported**, so it is part of the problem statement — the same multiplicity the
freegs4e rehearsal measures at 9.4% across three solve routes. Measured here: a
ramp does not converge on this problem at all, and the bump does in 7 steps.

**A NORMALISED PROFILE TABLE HOLDS `dp/dΨ`, NOT `dp/dψ`, AND WITH A PRESCRIBED
CURRENT THE DIFFERENCE IS INVISIBLE.** `meq::NormalisedMHDSource::f` evaluates
`F = scale·( μ₀r²p′( Ψ ) + gg′( Ψ ) )/span`, so the file is differentiated with
respect to `Ψ` and converting another code's `dp/dψ` arrays means MULTIPLYING by
`ψ_ax − ψ_bnd`. That is `examples/rotating-density.dat`'s trap, and
`[source] PlasmaCurrent` **hides it completely**: both profiles carry the same
wrong factor, the scale is an unknown, and the border absorbs it. Measured on the
limited-tokamak case with the tables a factor of `span` too small, the run
converged to the right equilibrium in every digit and the only tell was a scale
of **6.713e-02 against a span of 6.689e-02** where it should be `O(1)`. **So
read the reported profile scale**: on a correctly converted table it is 0.9989.
With the amplitude fixed instead there is nothing to absorb it and the run is a
plasma fifteen times too weak, which is not a failure of the amplitude-fixed
formulation.

**AND A TABULATED NORMALISED PROFILE MUST COVER THE RANGE THE ITERATE VISITS.**
`meq::SplineProfile` **continues** past its knots from the end value and slope
and **flattens within a tenth of the span** — not linearly all the way, since a
linear extrapolation of a steep edge profile turns an overshoot into a runaway,
measured to cost a shipped machine case its convergence
(→ **[M-360](MEASUREMENTS.md#m-360)**). But a table that STOPS
at `Ψ = 0` does not describe the same source as one that continues: past the
end it reads MEQ's taper, not the profile, and the driver warns when a solution
does. A clamp past the knots switches `F` off outside the plasma while leaving
`∂F/∂ψ` discontinuous there, a moving support imposed by the *table* rather than
by the solver. Three spellings of one configuration all parse, and one of them
reaches a **different branch** — four times the axis flux on the same profiles —
not a better answer.

**THE TWO BORDERS CONVERGE TOGETHER**, at four limiter positions:

→ **[M-33](MEASUREMENTS.md#m-33)** — limiter `R` · Newton · final residual · `ψ_ax` · `ψ_bnd`

Machine zero at every one, `ψ_ax`'s own constraint at 1e-17, and `ψ_ax > ψ_bnd`
throughout — so it is a basin rather than a lucky point.
`theTwoBordersConvergeTogether` guards it; what its columns are not is a machine
(*The two-border fixture was the defect*).

**A FAILURE MEASURED UNDER A DEFECT IS NOT A PROPERTY OF THE METHOD**: re-measure
a claim, failure or success alike, after the thing it was measured against
changes.

The shipped example leaves `ψ_bnd` at zero, because an example should
demonstrate one thing; `[boundary.limiter]` beside it is a two-line addition and
the case above is where the numbers live.

`Globalisation` other than `None` is refused on this path, loudly: the KINSOL
paths drive a residual of their own and the Picard ones build no Jacobian to
border. NPC is the only ordering, and under it `ψ` is an unknown, so **a border
row is the potential's own shape functions and the corner is exactly `1`**,
neither of them differenced. See `CLAUDE_HDGGS.md`, *The NPC port*.

## `ψ_ax` was the weak point of the whole free-boundary path

**`ψ_ax` IS THE FLUX AT THE LOCATED MAGNETIC AXIS.** `setAxisConstraint()`,
default `AxisConstraint::LocatedAxis`, constrains `ψ_ax` at a zero of `q_h`;
`AxisConstraint::NodalMaximum` is the **control**. `CLAUDE_INVERSION.md`,
*`CriticalPointFinder`'s axis and `GradShafranovSolver::psiAxis()` are THE SAME
POINT*, has the two definitions, what separates them and the search that finds
one of them; `docs/normalised_flux.rst` and `docs/running.rst`'s refusals are
the user's half.

**NOTHING IN *THE LARGEST NODAL VALUE OF `ψ_h`* SAYS THAT VALUE IS A MAGNETIC
AXIS**, and `G = ψ_ax − max ψ_h = 0` is satisfied at machine zero by a spurious
nodal spike exactly as it is by an axis. Under the nodal maximum:

* **A machine case converges to a spike.** Every border at machine zero, the
  prescribed current delivered to seven figures, and `ψ_ax` **twenty-nine times
  too large** from a single dof of one element — with `ψ*` on the output grid
  peaking thirty times lower. The runaway is self-consistent: a spurious `ψ_ax`
  inflates the span, `Ψ` collapses over the real plasma, and the current border
  raises the profile scale by 980 to hold `∫F/R` at `μ₀I_p`. What reaches it is
  a profile table wrong by a factor of the span (*Free boundary: MEQ SOLVES A
  MACHINE CASE* above).
* **`theTwoBordersConvergeTogether`'s `ψ_ax` is the `R = 0` LAYER.** At limiter
  `R = 1.20` it is attained on a flat layer along the **whole** axis — 168 dofs
  at `R = 0` whose largest ten agree to **3.5e-05** of 1.09e-01, the argmax
  landing on a corner by 2e-05 — reading **1.0916e-01** against **4.4472e-02**
  as the largest `ψ_h` anywhere off the axis, a factor of **2.5**. It does not
  fall with `h` (1.0916e-01, 1.0982e-01, 1.0953e-01 at `n = 24, 32, 48`),
  against a datum of zero imposed on that very boundary.
* **The toy fixture's sweep** reads `ψ_ax` at 8.12e-02 against a field maximum
  of 2.50e-02 — ratio 0.31 — and 0.36 and ≈ 0 on two others.

**UNDER THE LOCATED AXIS THE DEFINITION IS RIGHT AND THE LAYER IS STILL THERE.**
The two-border case reads `ψ_ax = 1.2595e-01` at the located axis while the
`R = 0` layer sits at **3.08e-01**: the definition is right and the FIELD is
not, which is why the two guards are separate.
`theTwoBorderSolveReportsATrueMagneticAxis` asserts the field's half.

**IT IS FREE IN THE JACOBIAN AND THAT IS THE ENVELOPE THEOREM** — `∇ψ_h( x* ) = 0`
at a zero of `q_h`, so the position term vanishes and the row is the potential
shape functions of `x*`'s element, exact and undifferenced. **The warm start is
what makes the SEARCH free**: `CriticalPointFinder::tryFindAxisFrom()` seeds from
the previous iterate's axis, roots **one element** when the seed is still on the
answer and 19 of 2048 when it is an element away, so the cost is bounded by a
ring count rather than by the mesh and the ratio against a sweep *improves* with
refinement — `rotating-normalised` takes **2.25 s** against 5.51 s with a sweep.
**NPC only, refused under the condensation.**

**TWO TRAPS, BOTH CAUGHT BY A TEST.** Re-inverting the map with `TransformBack`
is wrong *and* unnecessary — a zero of a discontinuous `q_h` can lie outside its
own element, where the inverse does not converge (measured, a residual of
**5.1e-02 on an element of 5e-02**), and the finder has the reference coordinates
exactly. And **stopping at the first root found puts the row on the WRONG
element's dofs** — the same physical point across a face is a different element,
harmless for a position and fatal for a row of shape functions.

**THE TWO DEFINITIONS DIFFER BY THE `O( h² )` GAP BETWEEN THEM** —
`limited-tokamak` 9.466087e-02 located against 9.455354e-02 nodal,
`rotating-normalised` 1.039297e-01 against 1.039163e-01 — and every bordered
`ψ_ax` reads a normalised flux of **1.0000** at the located axis. An axis on a
mesh line, as `rotating-normalised`'s is on `z = 0`, needs both of its twins
named the same way by the warm and the cold search
(→ **[M-299](MEASUREMENTS.md#m-299)**).

**`checkAxis()` IS DELIBERATELY WEAK UNDER THE LOCATED AXIS.** `Ψ` there is
nearly 1 by construction, so that guard is close to checking a solve against the
formula it used; it still catches a run with **no** O-point, and one where the
largest-`Ψ` O-point is not the one the constraint followed. **The guard that
carries the weight is `checkAxisSource()`** — is the toroidal current density
bounded on the axis. The split is the right one: the pole is about the FIELD,
the nodal maximum about the DEFINITION, and neither guard can be satisfied by
repairing the other.

**ON THE TWO-BORDER FIXTURE `checkAxis()` REFUSES.** `Ψ` at the located O-point
reads **0.56 / 0.51 / 0.35 / 0.52** at the fixture's four limiter radii where 1
is required, at `n = 24, 32, 48` and `k = 2, 3` alike. **The reason is
structural**: `ψ_ax` is attained at `R = 0` **exactly**, on the domain
boundary, where an interior extremum cannot be, and every maximum `sweep()` finds
sits at `R ≥ 0.76`. The located O-point at `R = 1.20` reads 4.420624e-02 at
`( 1.411, −0.001 )` against the 4.4472e-02 the nodal argmax finds off the axis —
a root of `q_h` and an argmax reaching one feature by two routes. The check is
one-sided and largest-`Ψ`-wins by design, so it misses rather than
false-alarms.

**THE CAUSE IS A `1/R` POLE IN THE LOAD, AND `F/R` IS `μ₀ j_φ`.**
`meq::SourceIntegrator` assembles `−( F/R, w )`, and
`j_φ = R p′( Ψ ) + gg′( Ψ )/( μ₀ R )` — so a finite current density on the
symmetry axis **requires `F( 0, z ) = 0`**, and `F = μ₀r²p′ + gg′` leaves only
`gg′` there. `p′` is protected by its own `r²`; `gg′` is not.

**WHICH `Ψ` THE AXIS SITS AT IS THE WHOLE OF IT.** `ψ( 0, z ) = 0` exactly, the
flux through a circle of vanishing area, so `Ψ_axis = −ψ_bnd/span`. **On a fixed
boundary `ψ_bnd = 0` and the axis sits at `Ψ = 0`, where every profile in this
tree vanishes.** **FB-3's limiter border makes `ψ_bnd` an unknown, it comes out
positive, and the axis is then at negative `Ψ`: in the VACUUM**, where the
physics is `g = const` so `gg′ = 0`, and where an unconfined profile
extrapolates and returns `0.05·Ψ_axis` instead.

**A 2×2 FACTORIAL ON THAT FIXTURE SEPARATES THE LIMITER FROM `gg′`** (`k = 2`,
1333 elements, limiter `R = 1.15`, where both limiter rows keep their axis in
the vacuum). The row with the limiter and `gg′ = 0` reads `Ψ_axis = −0.22`, deep
in the vacuum, and clean, because `F( 0, z )` is machine zero. It is neither the
limiter alone nor `gg′` alone; it is `F( 0, z ) ≠ 0`.

**AND THE DISCRETE HALF IS WHY IT IS A DEFECT RATHER THAN AN UGLINESS.** The
*continuous* problem is well posed: the energy `∫( 1/R )|∇̄ψ|²` forces its members
to vanish faster than `R` — the physical `ψ ~ r²` — and against such test
functions `∫( gg′/R ) w` converges. **The discrete space is `L2` polynomials,
free to be nonzero at `R = 0`, and against those the load functional is
UNBOUNDED**; the quadrature is the only thing making it finite. Sweeping
`setSourceQuadratureOrder()` at fixed `h` is what proves it: with `gg′ = 0` the
answer is **bit-identical at `extra` = 4, 8, 16, 20** — 1.034602461e-05 on the
axis, 1.175887576e-01 off it, ten digits, `F/R` being a polynomial then — and
with `gg′ = 0.05` nothing settles (1.09e-01, 1.15e-01, 9.18e-02, 8.76e-02), nor
does it fall with `h`.

**THREE CONTROLS SAY IT IS NOT THE GEOMETRY, THE CORNER, OR THE AXIS.** FB-A's
fixtures are `Δ*`-harmonic, `F ≡ 0`, no load at all. **FB-1a runs on the same
mesh, extension and corner** and converges at 1.99/2.99/3.99, because
`ExteriorMatched`'s `F` is built on `ExteriorDtN::basis`, which carries
`( 1 − μ )( 1 + μ )` explicitly *"so the axis is exactly zero"* — `F ~ r²`. And
`examples/free-boundary-halfdisc.toml`, with the **same `gg′` table** and the
**same `RMin = 0`**, is healthy at `Ψ = 1.0036`, because it has no limiter and so
keeps `ψ_bnd = 0`.

**SO THE REPAIR IS PHYSICAL: `[source] ConfineToPlasma`**, which sets `F = 0`
wherever `Ψ ≤ 0` — the statement that the vacuum carries no current.
`examples/limited-tokamak.toml` has every ingredient (a limiter, a free `ψ_bnd`,
a gmsh mesh reaching `R = 0`), sets it, and reads `Ψ = 1.0016`. **For a domain
reaching the axis with `ψ_bnd` free it is a PRECONDITION, not an option**, in the
same sense as `j ≥ 1` at the plasma edge.

**SO `ψ_ax` IS TWO DEFECTS WEARING ONE SYMPTOM**, which is the thing to carry
forward: on the two-border fixture the **field** is wrong on a boundary layer and
the argmax merely reports it, while on the limited tokamak the field is sound and
only the argmax is not. Redefining `ψ_ax` addresses the second and would
**hide** the first.

## The two-border fixture was the defect, and what a red case there means

**A RED `theTwoBorderSolveReportsATrueMagneticAxis` IS THE INTENDED SIGNAL WHILE
THE PROPERTY IS ABSENT** — it asserts what is WANTED and fails until it is there,
which is `CLAUDE.md`'s *Testing stance*. **What it turns on is the fixture,
rather than `ψ_ax`'s
definition**: a fixture can ask for an equilibrium that does not exist, and the
repair is to give it the physics it is missing rather than to relax anything.

**IT NEEDS THREE THINGS, AND ALL THREE ARE NECESSARY**, measured one at a time
on the same fixture: `ConfineToPlasma`, a prescribed current and a vertical
field (`FreeBoundaryCoupling.cpp`, the header of `theTwoBordersConvergeTogether`).

**AND THE COIL CURRENT IS DERIVED RATHER THAN TUNED** — consistent inputs
rather than continuation, applied: Shafranov's `B_v = μ₀I_p/(4πR)·[ln(8R/a) + β_p + l_i/2 − 3/2]` says what
field a given `I_p` needs, and the current delivering it is measured **from the
coils themselves** through `ExteriorCoilSet::gradPsi` — `B_z = (1/R)∂_rψ` at
`( R₀, 0 )`, which is *not* on the symmetry axis, so the textbook on-axis loop
formula does not apply and was not used.

**AND THE FIELD IS DERIVED PER RADIUS, WHICH IS WHAT MAKES THE SWEEP
CONTIGUOUS.** With one `a = 0.30` for the whole sweep exactly one row —
`R = R₀ + a = 1.05` — is on design while the rest are the same coils holding a
plasma of a different size, and half the swept radii land on a spurious branch
with `ψ_bnd` NEGATIVE and the "axis" at `( 0.071, 1.488 )`, which is on `Γ`.
Shafranov's formula takes `a`, so it is given `a = R_limiter − R₀`. `k = 2`,
1333 elements, four exterior modes.

**FIVE HEALTHY RADII**, `ψ_ax` attained at `R = 0.78`–`0.85`, the
prescribed current delivered to every digit, and both `ψ_ax` and `ψ_bnd`
**monotone and smooth in the limiter radius** — which is itself a reading of the
limiter constraint at the point asked, since a dof-snapped one is a staircase in exactly
that variable. The coil-free control converges at three of the five and does not
converge at 1.15 or 1.18.

**THE COIL-FREE ROW IS THE CONTROL AND IT IS SHARPER THAN A FAILURE WOULD BE.**
It converges, `|F|` on the axis is exactly zero, and `Ψ` at its O-point reads
**1.0000** — *every health check in the case passes on it*. It is simply a
different equilibrium, and the only thing separating them is **where the axis
is**, so the control asserts on the position.

**WHERE IT GIVES OUT IS THE GEOMETRY AND IS RECORDED RATHER THAN HIDDEN.** From
about `R = 1.20` — 0.8 of `ρ_Γ` — this fixture does not reach a tokamak: `ψ_bnd`
comes out **negative**, the O-point lands on `Γ` at `( 0.071, 1.488 )` carrying
`Ψ ≈ 1.1–1.2`, and `|F|` on `R = 0` is back. It converges, in 8 to 12 steps.
**A different branch, not a worse answer** — the honest fix is a larger `Γ`, so
the sweep stops at 1.18. And `R = 1.05` does not converge, the one thing the
per-radius field costs: at `a = 0.30` the plasma fills the whole guess bump.

**THE CONDUCTORS COST THE FIXTURE NO MESH**: `meq::ExteriorCoilSet` is what
can hold them, and meshing them in would have
meant the gmsh half-disc and a different discretisation from the one that case is
about.

**`theTwoBordersConvergeTogether` IS A STATEMENT ABOUT CLOSING.** Both borders
reach a common root, and closing on an unphysical equilibrium is still closing.
What its `ψ_ax` and `ψ_bnd` columns are **not** is a machine. **Anything quoting
its numbers as an equilibrium is quoting the `R = 0` layer.**

**A RED TEST NAMES A DEFECT, NOT WHERE IT IS**: the thing needing repair can be
the fixture rather than the solver.

**AND THE FILL DOES REACH THE AXIS — ON INTERMEDIATE ITERATES OF THAT VERY
FIXTURE, AND ON NO CONVERGED ANSWER THE GUARD LETS THROUGH.**
`refreshPlasmaComponent()` refuses to *seed* an axis-touching element and does
not refuse to *reach* one, so an iterate lifting `ψ_h` above `ψ_bnd` there puts
the `1/R` pole back with `ConfineToPlasma` on. Measured on the machine above
at limiter 1.15, `k = 2`, 1333 elements: `ψ_bnd` is **negative** for the first
three Newton steps, all **84** axis-touching elements are in the plasma's
component, and the assembly puts `|F|` of 3.7e-03 / 1.6e-03 / 5.0e-03 on `R = 0`.
It clears by step 2 to 4 and the converged answer has **0** of the 84 as even a
candidate, with `|F|` on the axis exactly `0.0`. Same shape at 314 and 573
elements.

**THE FILL IS NOT THE DEFECT, AND NEITHER CHANGING IT NOR BLOCKING AXIS-TOUCHING
ELEMENTS IS THE REPAIR.**
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Changing the fill, or blocking axis-touching elements, to keep the axis out of the support*

**WHAT MAKES IT SAFE IS A COUPLING BETWEEN TWO READINGS, AND IT IS ASSERTED
RATHER THAN OBSERVED.** `ψ( 0, z ) = 0` exactly, so the axis is inside the plasma
precisely when `Ψ_axis = −ψ_bnd/span > 0`, which is
`checkAxisSource().axisInsidePlasma` and which the driver refuses on. At a
converged answer `ψ_h( 0, z ) → 0`, so the fill can reach the axis only when that
reading is positive too — measured on both branches, none of 84 at limiter 1.15
with the guard clean, all 84 at 1.20 where `ψ_bnd` goes negative and the guard
refuses on both counts. **So the guard does catch the converged case**, and
`theFillReachesTheAxisOnlyWhereTheAxisGuardRefuses` asserts the *implication*
rather than either column.

**THE GAP THE GUARD CANNOT SEE IS THE DISCRETE LAYER, AND THE MARGIN WIDENS
UNDER REFINEMENT.** `checkAxisSource()` asks at `ψ = 0` deliberately, so it
cannot see a `ψ_h( 0, z )` exceeding a *positive* `ψ_bnd`. That state exists —
an unconfined solve grows a layer reaching `Ψ = 2.7` at `R = 0` while the guard
reads `Ψ_axis = −2.6e-01` — and it is **not reachable from a confined solve**,
because the layer is what the pole builds and the pole is what confinement
removes. Where the layer does exist the **fill** is what separates it, as its own
component: 84 candidates, **0 reached**, `|F|` on the axis exactly `0.0`, which
`theLimiterCaseAlreadyHasMoreThanOneLobe` asserts — and with `elementInPlasma()`
ignored the same state assembles **`|F| = 1.376`** there, so the fill is the
whole of the difference between a bounded load and `μ₀ j_φ` diverging like `1/R`
along the entire axis, not a trim at the edge. Sliding `ψ_bnd` by hand is the
only way found to merge the layer with the plasma, and it takes
`ψ_bnd = 1e-08` against the 7e-04 a real solve carries. `max ψ_h` on `R = 0` runs
5.34e-06 → 2.25e-06 → 6.68e-07 over 314/573/1333 elements, i.e. 7.8e-03 → 9.5e-04
of `ψ_bnd`, **falling at 2.92 against `k+1 = 3`** while `ψ_bnd` does not move. The
two readings separate faster as the mesh is refined, so the coupling is a limit
and not a number.

**A LEVEL-SET FLOOD FILL LEAKS THROUGH AN X-POINT, SO READ A REFERENCE'S
COMPONENTS WITH THE THRESHOLD ERODED.** A `scipy.ndimage` fill on `{ Ψ_N > 0 }`
joins regions that meet at a saddle — the failure MEQ's own fill is built to
avoid, and the one that reads machine A's core at 1.13 m² against its true
0.784. A level set touches its own saddle, so two regions meeting at a point are
one component at `ε = 0` and two at any `ε > 0`; regions that genuinely overlap
survive the erosion. On `C_mast_spherical`:

| `ε` | components | axis component reaches | area |
|---|---|---|---|
| 0 | 1 | **R = 0.1000** | 3.196 m² |
| 1e-04 | 2 | **R = 0.3078** | 1.632 m² |
| 1e-02 | 2 | R = 0.3227 | 1.546 m² |

and the reference's own `core_mask` reaches **R = 0.308**. `G_mastu_simple`
behaves identically — R = 0.1000 at `ε = 0`, **0.2781** at 1e-04, against a
`core_mask` reaching 0.278.

**THE ONE-DIMENSIONAL CHECK NEEDS NO FILL AT ALL AND IS THE ONE TO REACH FOR.**
Walk the midplane from the magnetic axis inboard and ask whether `ψ` dips below
`ψ_bnd` on the way. On MAST it falls to **−3.0876e-02 at R = 0.1594**, below
`ψ_bnd` = −2.3596e-02, before rising to −1.3990e-02 at `R = 0.100`. So the
near-axis lobe is a SEPARATE component, connected to the core only through a
saddle, and **connectivity alone separates it — no vessel mask is required.**
`setting psi_bnd IS the confinement`, and the level set plus the component is the
whole of it. **`freegs4e` uses no wall there either**: `C_mast_spherical.npz`
carries **zero** wall points, so `mask_inside_limiter` is `None`, and
connectivity is the whole of what keeps the reference off the axis.

**BOTH AXIS GUARDS ASK THE SUPPORT.** The assembled source is what has or has
not got a pole, and the component is what decides that, so `AxisSourceCheck`
carries `supportReachesAxis`, `worstOnAxisInSupport` and `boundedInSupport`
beside the level-set readings, and the driver refuses on those. **Both matter**:
`bounded` reads `worstOnAxis`, which is `f()` evaluated pointwise and knows
nothing about elements. On MAST's shipped configuration the level set reaches
the axis and the component does not, so the run exits 0 and lands **1.737e-02**
from its reference. The level-set reading `axisInsidePlasma` is REPORTED as a
warning, because a run where the two disagree is one where the fill is the only
thing between the load and a `1/R` pole. Machine C is the converse case of
`theFillReachesTheAxisOnlyWhereTheAxisGuardRefuses`'s one-way implication.

**A THREADING NOTE.** That case sits on the knife edge `CLAUDE.md` documents: at
`MKL_NUM_THREADS=1` it fails in the bordered Newton with no finite damped step,
and at `OMP = MKL = 16` it converges in 3 — so a change to it is verified at
both, or a fix verified at 1 reads as no change at all.

**THE EXCEPTION THE FILL CANNOT SEE**: several O-points separated by saddles. Then the
axis-containing component is the right answer only if the OTHER O-points'
components are genuinely disconnected from it, and at the discrete level they
touch at the saddle exactly as the near-axis lobe does. The erosion above is a
diagnostic and not a rule -- it works because these lobes meet at a point, and
`PlasmaConnectivity` would need its own saddle-aware cut to be sure. `freegs4e`
carries `geom_inside_mask`, a half-plane through the active X-point, for exactly
this.

**`[source] ExcludeAttributes` COVERS THAT EXCEPTION.**
`[source] ExcludeAttributes` names mesh ELEMENT attributes that can never be
plasma; `meq::PlasmaComponent::holds()` tests them ahead of its own
constant-true shortcut, so the source is off out there with or without
`ConfineToPlasma`, and `refreshPlasmaComponent()` treats such an element as
neither a candidate nor a seed nor traversable — which is what stops it BRIDGING
two lobes that are otherwise separate, since the straddling band is shared out
by a watershed over the candidates.

**AN ATTRIBUTE AND NOT A POLYGON, AND THAT IS THE ECONOMY**: the support is
re-decided on every residual evaluation and a vessel does not move, so a
point-in-polygon per element per evaluation would be paying repeatedly for an
answer that cannot change. `tools/mesh/halfdisc.py --vessel` fragments a closed
polygon into the geometry and tags everything outside it — and not a conductor —
as attribute **30**, by the same centroid-AND-AREA test `--limiter` already
needs, since the outer region's centroid can land inside a convex vessel.
`[mesh.generate] Vessel` is the key, and `meq --mesh-command` emits it at full
precision beside the conductors.

**INERT WHERE IT SHOULD BE.** On
machine A with its real vessel, 1373 of 2105 elements are excluded and `psi_ax`
comes out **identical to every printed digit** to the same run with the
exclusion removed. It buys the fill work rather than answers, until the
configuration is one connectivity cannot settle. An attribute the mesh does not
carry is **refused**, exit 1, listing what the mesh does have: a
silently-empty exclusion is the worst outcome available, since the run would
converge, report nothing unusual, and describe a machine with a current channel
behind its own wall.

**AND FRAGMENTING A VESSEL PERTURBS THE MESH.** On machine A the
vessel-fragmented mesh fails in the bordered Newton from the shipped `PsiAxis`
— **and so does the same mesh with the exclusion removed**, which is what says
it is the mesh and not the feature; regenerating without the vessel converges.
From `PsiAxis` = 5.0e-02, in the same basin, the vessel mesh converges at
1.917e-03 against the committed mesh's 2.762e-03. That machine sits near a fold
with two roots, and a three per cent change in the mesh is what such a case is
fragile to.

**The candidate box is the other restriction**:
`[mesh.generate] PlasmaRMin/RMax/ZMin/ZMax` refines a box and the support
reports candidates against it — 815 of **2148** on machine A. MAST's
configuration sets `PlasmaRMin = 0.0000`, so the axis is a candidate at all,
against machine A's 0.5925; a vessel bounds it independently of the guard.

### `findAxis()` returns a COIL's O-point on a machine with meshed conductors

**A coil's O-point is a genuine critical point of `ψ`, so a general
critical-point finder is right to return it.** `meq::CriticalPointFinder` has no
conductor exclusion and cannot have one — it is handed a field, not a machine.
`GradShafranovSolver::refreshPlasmaComponentMask()` carries a tiered exclusion on the plasma fill's seed for
exactly this reason (*The diverted machine's support* above), and **nothing carries one on
`findAxis()`**.

Measured on `examples/diverted-tokamak.toml`'s mesh through the library fixture:
`findAxis()` with no argument **refuses**, reporting *"no unique interior
extremum … 3 maxima, 2 minima and 2 saddles"*, which is the honest answer.
Forcing it with `AxisSense::Maximum` returns `( 1.006240, -1.099327 )` — inside
coil P1L, `R ∈ [ 0.95, 1.05 ]`, `z ∈ [ -1.15, -1.05 ]` — on every solve of two
different equilibria at two resolutions. It is stable, reproducible and is not
the magnetic axis.

**So an axis position obtained that way on a machine with `[[coils]]` in the
mesh is about a conductor until something says otherwise**, and a displacement
quoted in metres from such a call needs checking against the coil list before it
is believed. → **[M-132](MEASUREMENTS.md#m-132)**. The refusal is the feature;
the forcing argument is what removes it.

### A cold start's first fill is seeded at the extremum nearest Psi = 1, not the largest

**Before the first solve no axis has been located, so the fill picks its own
seed, and excluding the conductors does not keep a coil's O-point out.** On a
cold guess built on a coarser mesh a coil's peak can sit outside its
rectangle: C shaped's has local maxima at Psi = 1.34 just outside P2U and P2L
and the plasma's at 1.0007. A largest-Psi rule takes P2U's, so the first sweep
solves round a coil with no plasma below the midplane, on a symmetric mesh and
state — the shape of the race's C failures, E's excursion and A's annulus.
`refreshPlasmaComponentMask()` therefore seeds at the local maximum (over vertex
neighbours, conductors included in the comparison) nearest Psi = 1, where the normalisation puts the axis, and falls
back to the argmax only where none qualifies.

**The tell is a one-sided support on a symmetric problem**, or a seed whose
Psi is far from 1. → **[M-313](MEASUREMENTS.md#m-313)**.

### The cold failures are three different things, and the merit's balance is machine-dependent

**NOT ONE OF THE SIX COLD `exit 2` CASES HAS A NON-FINITE DIRECTION, AND THEY
ARE THREE DISTINCT FAILURES** → **[M-117](MEASUREMENTS.md#m-117)**: neither
`PicardSweeps`, a merit weight transferred
between machines, nor step-length management repairs them, and E's defect is
root selection.
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Globalisation, and a transferable merit weight, as the repair for the cold failures*; *PicardSweeps and BorderedPicardThenNewton*

**WHAT AN `exit 2` CAN BE, AND THREE CAUSES WANT THREE REPAIRS.** The bordered
Newton exits 2 when twelve halvings of the Armijo backtrack leave every trial
non-finite. The saved state's own merit was finite, so as `α → 0` a trial tends
to a finite state, and only three things make one non-finite at `α = 2⁻¹¹`:

| cause | what it is | does a globalisation help? |
|---|---|---|
| **a non-finite direction** | the trace solve's `y` or `z` carries `NaN`/`Inf`; most likely the elimination `M_ij = D_ij − b_i·z_j` going singular as the X-point rows and the `ψ_bnd` row collapse onto each other | **No.** The Jacobian or its elimination is the defect |
| **a throwing constraint** | `refreshXPoint()` carrying the point out of the mesh, the axis search failing, or `setNormalisation()` refusing a `ψ_ax` through zero, each caught as `trialNorm = ∞` | **Only if** the step caused the throw |
| **a genuine excursion** | a finite direction, constraints that evaluate, and a residual that overflows | **Yes.** This is the case a globalisation is for |

M-117 puts none of the six in the first row; `BorderedPicardThenNewton` reaches
it by measurement on one case, below.

**AND A RUN THAT LOCATES NO AXIS CONVERGES ON A DEGENERATE SYSTEM, WHICH NO
GLOBALISATION TOUCHES.** When `locateAxisPoint()` fails, `peakAt()` falls back
to the nodal maximum and the axis row is built empty, so the step is
`ψ_ax ← max ψ_h`, a Picard update — the same row *XP-3* records on iteration 0.
On a run with no interior extremum of `ψ_h` it holds at every iteration, and a
wall-hugging annulus and an `R = 0` boundary layer both satisfy it. Three of
M-103's fourteen rows are that: converged, with no O-point. The repair is a
refusal or a different constraint, not a path.

### The bordered path has a globalisation, and it is Picard in the field alone

`Globalisation::BorderedPicardThenNewton` is the second rung of the driver's
reactive ladder on a free-boundary run, and the only one there: every other
globalisation MEQ has either drives a residual of its own
(the KINSOL ones) or puts the potential block on the **linear** form and builds
no Jacobian for a border to be eliminated against (`AndersonPicard`,
`PicardOnly`, and `PicardThenNewton` which is those two in sequence).

**IT CHANGES ONE BLOCK AND NOTHING ELSE.** The border, its elimination, the
Armijo loop and the augmented norm are untouched; `meq::FieldLinearisation`
chooses only what the semi-linear term contributes to the **derivative**:

```
Newton   field block = A_lin - ( 1/R )( dF/dpsi ) M
Picard   field block = A_lin
```

**And that is why there is a Jacobian in a method that is not supposed to have
one.** Undamped, from the current iterate, `A_lin d = -( A_lin u^k - b( u^k ) )`
gives `u^{k+1} = A_lin^-1 b( u^k )` — the classical Picard map written as a
defect correction. The increment form is what lets the bordered machinery be
reused verbatim, and under hybridization applying `A_lin^-1` is a `ComputeH`
plus a trace solve either way, so it costs nothing extra.

**THE RESIDUAL IS NEVER FROZEN, AND THAT IS THE WHOLE OF THE DESIGN.** At the
iterate `F( R, z, psi_h )` and `F( R, z, psi^k )` are the same numbers, so
freezing the residual changes no step. It changes only what is evaluated AWAY
from the iterate, and both places it reaches are places it does harm: the Armijo
trials, where a frozen `F` makes the field part of the merit affine in the field
so the line search stops seeing the excursion it exists to catch; and the
differenced border columns, which would then be derivatives of a source the
residual is not using. Handing the analytic `ψ_ax` column the frozen state
would cure that, and is not needed because the inconsistency does not arise. `AssembleElementVector` is untouched
and the change is an early `return` in `AssembleElementGrad`.

**IT CANNOT CHANGE WHICH EQUILIBRIUM IS REPORTED, AND THAT IS ASSERTED RATHER
THAN ARGUED.** The fixed points of `Phi( x ) = x - alpha M( x )^-1 G( x )` are
the zeros of `G` whatever non-singular `M` is, and only the field block of `M`
moves — but `by construction` is exactly the class of claim this project does
not accept on its own, and M-26 has three solve routes reaching discrete
solutions 9.4% apart. `theBorderedPicardReachesTheSameEquilibriumAsTheBordered
Newton` measures it on the diverted machine: **`psi_ax` 8.26600363e-02 and
`psi_bnd` 3.23793176e-02 from both routes, every printed digit**, 14 Newton
iterations against 15 of which 8 ran under Picard. The case also asserts that
`borderedPicardIterations()` is non-zero, because an implementation that wired
the enum through and quietly assembled the Newton Jacobian anyway would pass
every agreement assertion perfectly.

What changes is the iteration matrix, `I - M^-1 J = M^-1 diag( K, 0 )` with `K`
the reaction, so convergence is linear at a rate set by the reaction against the
elliptic operator. That makes it **a robustness route, not a faster one.**

**IT CLOSES NONE OF [M-117](MEASUREMENTS.md#m-117)'s SIX COLD FAILURES.** B and
B-shaped are made *worse*, and both arms there plateau at about half the initial residual and
wander — which is neither a fatal step nor anything a linearisation reaches.
Four of six reach a worse minimum than plain Newton, E's residual growing 6.7×
where Newton's merely stalls, because a Picard direction is longer and less well
aimed and so walks the null further on exactly the excursion cases.

**AND THE ONE ROW THAT PAYS, PAYS AS AN INSTRUMENT RATHER THAN AS A REPAIR.**
`c-mast-shaped` goes from 163 iterations diverging to 3.0e+06 down to 3.19e-01
in 35, and then throws *"the bordered Jacobian is singular in
( psi_ax, psi_bnd, a )"* — a guard the Newton arm never reaches. With the field block replaced by something that cannot be singular,
what is left singular is **the border's Schur complement**. So the rung's real
use is as a way of ASKING whether a failure is the field's, and on five of six
the answer is no. That is the first row of the table above — the elimination,
not the field — reached by measurement, and it points at the degenerate axis
row and at M-115 rather than at any globalisation.

**The handoff tolerance is also measured useless here.** It is 1e-3 relative and
no case gets below 2.5e-01, so on all six the phase change is the budget or the
line-search rescue and never the tolerance. A tolerance is the right control for
a case that is merely slow; none of these is.

Two choices that look arbitrary and are not. The rung is its own enum value
rather than `Globalisation::PicardOnly`, because `PicardOnly` makes
`usesNonlinearForms()` false and so moves the potential block onto the linear
form, a route ruled out four ways (→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**,
*The bordered globalisation campaign, BG-0 to BG-7*). And both phases are
iterations of **one** loop inside `solveWithNormalisation()` rather than two
calls to `solve()`, because
a second call re-enters `prepare()`, which under NPC seeds the potential and the
trace and leaves the **flux** block at zero. One loop also keeps `gamma` frozen
at the first iterate across both phases, so the printed history is one merit end
to end.

**A GLOBALISATION IS NEVER SWITCHED INSIDE `solveWithNormalisation()`.**
`setGlobalisation()` resets `built`, and `buildForms()` replaces the `MixedSystemForm`
outright — the form the live `mfem::MixedSystemNPCOperator`, the trace vectors and
the bound trace solver all refer to. On the unbordered path the switch falls
between two `solve()` calls; inside the bordered loop it leaves every one of
those dangling, and `reprepare()`'s comment records that a stale hybridization
handle alone kills the process with nothing in the trace. The Picard-to-Newton
handoff changes only what the field block's derivative carries, and rebuilds
nothing.

### The axis row's envelope term is written, correct, and off by default

The row drops `grad psi_h( x* ) . d( x* )/du` by the envelope theorem, which is
exact only if `grad psi_h( x* ) = 0`. That holds for the CONTINUOUS fields and
not for the discrete ones — `R q_h - grad_bar psi_h` is the local lifting of the
trace jump — as `cornerEntry()`'s XP-3 arm says about the same identity. → **[M-120](MEASUREMENTS.md#m-120)** measures the dropped term at 0.03 to
0.16 per cent of the row.

`AxisRow::WithEnvelope` assembles it, and → **[M-121](MEASUREMENTS.md#m-121)**
is why `PositionDropped` is the default. It is correctly signed — XP-3's answer
does not move to any printed digit while its sweeps go 4 to 3 and its final
residual 1.702e-13 to 5.551e-16 — and it costs `FreeBoundaryCoupling`'s physical
fixture one of its five limiter radii. The endgame improves and the approach
gets worse, which is the shape of a sharper derivative of a function that is not
differentiable: M-120's other finding is that `C_Ax` JUMPS when the axis crosses
a face. **Make the constraint continuous first**, and then the term is either
unnecessary (define `x*` as a critical point of `psi*` and the envelope theorem
is exact by construction) or safe.

**The border fold does not change this, and cannot.** The fold applies only
with `psi_ax` the one border, so it never engages on M-121's free-boundary
cases; where it does engage it is exact algebra, and the envelope row folded
and unfolded give the same counts and histories to round-off. Measured on the
round-off stop in both formats: the term still costs `FreeBoundaryCoupling`
its `R = 1.18` limiter radius and reddens `XPointBorder`, and still wins on the
single-border fixed-boundary located axis — `HighBetaConvergence`'s `nu = 4`
rows from 10, 9, 8 Newton steps to 6, 7, 7 in double, `PrescribedAxisPoint`'s
located `n = 8` from 12 to 6.

## The geometry: meshing a half-disc that reaches the axis

Free boundary is the one campaign here whose geometry
`mfem::Mesh::MakeCartesian2D` cannot build, so it is the one that needs a mesher.
Both sections below are `tools/mesh/halfdisc.py`: what it produces and the
traps in producing it, then why gmsh and why it is not linked into
`meq_core`.

## Meshing the half-disc, and the boundary tag nothing would have reported

**`tools/mesh/halfdisc.py` is the generator free boundary needs**, and MFEM's
built-in mesher cannot make what it makes: a **semicircle centred on the axis,
reaching `R = 0` exactly**, with the coil rectangles fragmented in as their own
subdomains, coarse over the vacuum and refined where the plasma is. gmsh 4.14 is
Debian-packaged here and MFEM reads its format natively, so the coupling is a
**file** and nothing else.

**`R = 0` IS THE REQUIREMENT AND IT IS EXACT.** Measured through `mfem::Mesh`
rather than through gmsh — `R ∈ [0, 1.5]`, **21 vertices at exactly `R == 0.0`**,
20 boundary faces on the axis at `|R| = 0.000e+00`, and Γ's vertices on the true
circle to **4.441e-16**. At geometric order 2 the mid-edge nodes land on the arc
to the same 4.441e-16 and the axis nodes stay at exactly `0.0`, which is why the
geometry is a **disc minus a half-plane** rather than an arc plus two lines: OCC
owns the curvature, so gmsh has the real circle to place them on. `--check`
asserts `R == 0.0` **without a tolerance**, because a domain stopping at
`R = 0.05` is not a slightly worse semicircle — the Gegenbauer basis
(`docs/free_boundary.rst`, *The exterior on a semicircle*) does not span its exterior, and nothing downstream
would say so.

**Γ IS `getBoundary( surfaces, combined = True )`.** After `occ.fragment` the
model also holds **each conductor's own outline**, and **MFEM's reader turns
1-D elements into BOUNDARY elements whether or not they are topologically on
the boundary**, so selecting Γ by asking each 1-D entity where its centre of
mass sits tags the coil edges as Γ — 12 of 64 boundary faces on this geometry —
and imposes Γ's Dirichlet datum on edges buried inside the conductors,
converging at full order to the wrong equilibrium. Combined over every surface,
shared edges cancel and the outer boundary survives: 32 + 20 + **0 stray**.

**`gmsh.model.mesh.getNodes()` RETURNS COORDINATES IN ITS TAG LIST'S ORDER**,
grouped by owning entity and neither sorted nor contiguous, so indexing
`coords[3*(tag-1)]` reads a *different node* — a `--check` doing so reports the
axis group at `R = 1.4928` and a coil spanning most of the disc, which looks like
catastrophic meshing and is the checker.

**COARSE DISC, REFINED PLASMA, AND THE SAVING GROWS WITH `ρ`.** Γ must sit far
enough out for the exterior expansion to converge and the plasma occupies little
of what that encloses, so a uniform mesh at the plasma's resolution spends most
of its elements on sourceless vacuum. Against a uniform mesh at `h = 0.035`:
`ρ = 1.5` reads 2,965 against 7,672 (**2.6×**) and `ρ = 3.0` reads 3,368 against
30,392 (**9.0×**) — moving Γ out costs the graded mesh 14% more elements and the
uniform one four times as many. That is the direction the coupling pushes.

**`[mesh] File` TAKES ITS OUTPUT GRID FROM THE MESH'S OWN BOUNDING BOX.**
`RMin`…`ZMax` describe a box that was not built, from which the extent is empty
and `meq::GridSampler` refuses after solving. **Not a corner case**: the
half-disc cannot come from `MakeCartesian2D`, so a free-boundary run *always*
reads its mesh from a file. `theDriverTakesItsGridFromAMeshItDidNotBuild` pins
it.

**WHY PYTHON, AND WHY GMSH IS NOT LINKED INTO `meq_core`.** gmsh ships a C++ API
and a Python module, and **the Python module is `ctypes` over the same
`libgmsh.so`**, generated from the same `api/gen.py`: identical function set,
identical meshes, the same code doing the work. Linking would buy no capability
— MFEM reads the `.msh` natively, so the file is the whole interface — and would
cost `libgmsh-dev` as a build dependency of a tree whose CI cannot build the
solver at all. The one thing that would change the answer is re-meshing *during*
a solve; MEQ's adaptive loop **refines** through `meq::AdaptiveDomain` instead,
so that is not wanted, and the script transliterates if it arrives.

## Meshing beyond `MakeCartesian2D`: gmsh

**FB-6 needs a geometry `mfem::Mesh::MakeCartesian2D` cannot make** — a
semicircle centred on the axis, because the exterior expansion is valid only
there; reaching `R = 0` exactly, because FB-A says so; with the coil rectangles
as their own subdomains.

**The answer is gmsh**: MFEM reads its format natively (`Mesh::ReadGmshMesh`, no
converter), and **gmsh 4.14 is installed on this machine** with its Python API. `tools/mesh/halfdisc.py` is the
generator, and the round trip is verified rather than assumed:

```
  elements 781  vertices 424        domain attributes: 1 10 11
  attr 10:   12 elements   r [0.9000, 1.1500]  z [-0.8600, -0.7400]
  attr 11:   12 elements   r [0.9000, 1.1500]  z [ 0.7400,  0.8600]
  boundary attributes: 1 (arc) 2 (axis)
  minimum r over the mesh: 0.000e+00
```

**Its physical groups arrive as MFEM attributes**, which is the whole reason it
is the right tool: one attribute per coil so a source can be restricted to it,
and *separate* boundary attributes for the arc and the axis — which are not
interchangeable, `Γ` carrying the transferred exterior datum and the axis a
plain `ψ = 0`. They are told apart by geometry rather than by tag order, which
OCC does not promise.

**AND THE COILS ARE MESHED TO RATHER THAN CUT**, which is *FB-2*'s finding applied
rather than a convenience: a conductor's geometry is **prescribed input** and
does not move with the solution, so it can always be aligned to — and aligning
it took the measured rates from 1.33/1.27/1.09 to **1.99/2.88/3.01**. Only the
plasma support genuinely moves, and FB-4 measures what that costs.
`occ.fragment` is what makes the coil edges mesh edges.

Triangle, CGAL's `Mesh_2` and MMG are declined; gmsh reads a
`.geo` script, drives from Python or C++, and is what MFEM's own examples
assume.
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Triangle, CGAL Mesh_2 and MMG as the mesh generator*

## FB-6's test problem: no reproducible ITER case, and the profile that is

**CEDRES++'s ITER case cannot be reproduced**: no coil currents, no wall, and a
reference that is their own fine mesh printed as a figure. Serino et al.'s 15 MA
ITER baseline is an *inverse* solve seeded from a proprietary discharge
(ABT4ZL). Nothing else in `refs/` carries a free-boundary case with data.

**But CEDRES++'s profile model (2.11) and `freegs4e`'s `ConstrainBetapIp` are
the same family term for term** — `α`↔`alpha_m`, `γ`↔`alpha_n`, `β`↔`beta0`,
`r₀`↔`Raxis`, `λ`↔`L` — so the published ITER profile is runnable against an
independent code. ITER: `α = 2`, `γ = 1.395`, `β = 0.5978`, `r₀ = 6.2 m`,
`I_p = 15.10 MA`.

**`α = 2` AND NOT THE `0.5978` CEDRES++ PRINTS.** Their §4.1 prints `β`'s value
twice; Serino et al., citing the same ITER coefficients, give the peakage
exponent as 2 under the name `δ` — their `α` being CEDRES++'s scaling `λ`, a
symbol clash rather than a disagreement. Both readings taken off **rendered
pages**, which is the standing rule for this pair.

**AND THE PUBLISHED ITER PROFILE IS A `k = 1` CASE.** The vanishing order at the
plasma edge is `j = γ` exactly, so `γ = 1.395` caps `ψ*` at `j + 2.5 = 3.895` and
`k+2` survives only at `k = 1`. Worse, `γ < 2` makes `∂F/∂ψ ~ (1−Ψ)^{γ−2}`
**unbounded** at the edge, where FB-4's `j = 1` fixture merely jumps. **FB-6 is met without it**, on
`examples/limited-tokamak.toml` against `freegs4e` (*FB-6 is beaten* above), so
this family is the next *harder* case rather than FB-6's. **Open it at `γ = 2`
or 3** — one number in the same family — and bring `γ = 1.395` in afterwards as
the published case, expecting `k ≥ 2` not to hold `k+2` on it.

**`freegs4e` has no ITER**: `TestTokamak`, `DIIID`, `MAST`, `MAST_sym`, `TCV`,
`MASTU_simple`, `MASTU`. Any serves, and the fixed-boundary rehearsal already
drives seven configurations across them.

## MEQ against freegs4e, and root selection is the whole difficulty

### STANDING RULE: COMPARE IN THE SAME MODE MEQ SOLVES IN

**Every comparison against `freegs4e` is to be run with `freegs4e` in the SAME
mode as MEQ — forward against forward — and the benchmark as it stands does
not do this.**

`fgsref.py` drives every one of the seven references through
`SyncConstrain( xpoints = ..., isoflux = ... )`, which is `freegs4e`'s
**INVERSE** solve: the coil currents are re-solved on every Picard pass to hit
X-point and isoflux targets. **The currents are an OUTPUT of the reference and
an INPUT to MEQ**, which solves FORWARD from them. So the two codes are not
being asked the same question, and the difference between them is not a
measurement of either solver.

**WHY THE RULE.** An inverse solve is pinned to its targets, so it reports very
nearly the same equilibrium however its conductors are modelled; a forward
solve is not, so every difference in conductor model, Green's function or
discretisation moves the answer. On machine A the filament and `ShapedCoil`
references differ in conductor model and agree to **8e-06** in `psi_axis`,
because the inverse solve re-tunes the currents to the same targets. A
comparison built on an inverse solve's currents measures the forward
sensitivity of the equilibrium to a current set — a real quantity, and not what
the benchmark claims to report. **On machine A the mode is worth less than
1e-04**, so it is not what MEQ's disagreement there is; the rule is method,
whatever the size.

**HOW TO RUN IT FORWARD.** `tools/freegs4e-benchmark/forward.py` runs
`freegs4e` forward — no `constrain` — from the reference's own converged
currents, to difference against MEQ. On machine A it reproduces the inverse
reference to **6.3e-08**, and refining the forward solve from 129² to 257² moves
`psi_axis` by 1.1e-04.

**BOTH CODES CAN BE RUN INVERSE** → **[M-254](MEASUREMENTS.md#m-254)**. With the
supplies the targets determine free and the rest held at the reference's
values, MAST-U closes from an X-point 0.80 m away to 0.02 mm and currents within
8e-03 — the forward sensitivity, as the rule says. DIII-D shaped closes to
**3.0e-04** in the currents, `freegs4e`'s own grid sensitivity, once the
reference also solves the analytic profile (`fgsref.py
--interpolating-profiles`; its default spline moves ff' by 1.3e-02). **TCV and
MAST close with the REFERENCES corrected** → **[M-255](MEASUREMENTS.md#m-255)**:
`freegs4e`'s `ShapedCoil` ignores `turns` in its field while the export
multiplies by them, and its 12-point rule is 18–30 per cent off a uniform
rectangle on a tall conductor. Corrected, MEQ, NICE and `freegs4e` agree on the
shaped currents to about 1e-03, and C plain's 6.3e-02 is `freegs4e`'s
filament-stack solenoid, NICE agreeing with MEQ to 5.5e-04. *A reference that
disagrees with two independent codes that agree with each other is the thing
to read first.*

**ON MACHINE A, `[source] PsiAxis` SELECTS THE ROOT.** `PsiAxis` is a STARTING
VALUE. From the SHIPPED value — the cold guess's peak — machine A lands
**2.76e-03** from its reference; started at the reference's own `psi_axis`, with
the byte-identical seed file and everything else the same, it lands **2.46e-02**
away. The bad root's basin is the window ( 7.2e-02, 8.6e-02 ) and the true
answer 8.271751e-02 is INSIDE it, so starting at the truth is a factor of nine
worse than starting 25 per cent away. What follows is the branch reached from
there.

**ON THAT BRANCH THE DISAGREEMENT IS THE PRESCRIBED-CURRENT ROW, AT A TANGENCY,
AND DROPPING THE ROW CLOSES IT SEVENTEENFOLD.** `[source] PlasmaCurrent` makes
the profile amplitude an unknown and prescribes the current instead. Without it
the amplitude is fixed at one, which is exactly the amplitude the tables were
built at, and MEQ lands **1.49e-03** from the reference in `psi_ax` at `k = 3`,
3.9e-04 in `psi_bnd` and **3.6e-04 m** in the X-point, improving from `k = 2` to
`k = 3` where the constrained arm does not improve at all.

**THE MECHANISM IS A FOLD AND IT IS PHYSICS.** `I_p( λ )` on this machine PEAKS
at 2.0013e+05 A near λ = 0.967, because raising the profile amplitude raises the
current density and SHRINKS the plasma — core area falls 0.784 → 0.655 m² from
λ = 0.967 to 1.10 — and past the peak the second effect wins. That is the
equilibrium current limit. The prescribed 2.0000000e+05 sits **0.065 per cent
below that maximum**, so the row `I_p( λ ) = I_target` is a near TANGENCY: two
roots nearly on top of each other and `∂I_p/∂λ ≈ 0` between them. The one
amplitude in the sweep that fails to converge outright is 0.97, at the top of
the curve.

**AND THE REFERENCE'S OWN OPERATING POINT IS NOT A ROOT.** `freegs4e` reports
`Ip_logic` L = 1.000000 — λ = 1 carrying exactly 2.0e5 — where MEQ at λ = 1
carries 1.997272e+05 at `k = 2` and 1.998794e+05 at `k = 3`. **That deficit is
MEQ's own discretisation of the current integral and it halves under
refinement**, but while it stands the target is unreachable on the branch the
reference is on and the constrained Newton leaves for the tangency. Ask for
1.99e+05 instead and MEQ comes back to **2.42e-03**; ask for 1.98e+05 and
**1.17e-03**, with the scale flipping from 0.963 to 1.013 as the solver crosses
the peak.

**THE PROFILE SCALE IS A DIAGNOSTIC MEQ PRINTS.** On
a case whose profiles came from a converged reference, λ far from one says the
current row is working hard; here it says the row is at a tangency. The control
is DIII-D, seeded identically from its own reference: **λ = 0.9993353**, and its
constrained answer is 3.48e-04 from its reference. **MEQ reports
`d I_p/d scale` and its elasticity** after a current-constrained solve —
`GradShafranovSolver::plasmaCurrentSensitivity()`, which the bordered Newton
assembles anyway — and says so when the elasticity is small or non-positive,
past the current limit, where a second equilibrium carries the same current.

**THE SCREEN WORKS ACROSS THE SET.** With every machine seeded from its own
reference at `n = 128` and run on both arms, **six of fourteen close at 3.5e-02
or better** — and
the amplitude separates the answers with nothing in between: every row with
∣λ − 1∣ < 0.007 lands between **3.4e-06 and 3.5e-02**, and both B rows at 1.2302
and both E rows at 0.4142 are **2.2e-01 to 6.9e-01** out. The axis guard
independently refuses both B rows, so two screens that share no reasoning agree.

**THE COLD START IS THE LARGER HALF OF M-103's FAILURES.** Seven of its rows exit 2 with no
finite damped step; most of those converge once the seed is the reference's own
reconstruction, with nothing in the solver changed. **And the seed's RESOLUTION
is a variable**: `mkexactguess.py` defaults to `n = 32`, measured on
`examples/limited-tokamak.toml`, and at `n = 32` machine A fails on BOTH arms
where the identical construction at `n = 128` converges on both. A sweep built on
the default measures the seed.

**DROPPING THE CURRENT ROW IS NOT A GENERAL CURE, AND MACHINE A'S FOLD IS A'S
ALONE.** It is the whole answer on **C shaped** — prescribed has no finite damped
step, fixed reaches 8.335e-04 — and the opposite on A, F and G, where the fixed
arm is worse or stops converging: F shaped goes from 3.4e-06 to 2.5e-03.

**THE UNPINNED FORWARD REFERENCE IS VERTICALLY UNSTABLE, TEXTBOOK.** Seeded at
its own converged equilibrium with the currents frozen and no constraint, the
DIII-D forward solve holds for forty passes and then grows by a factor of ten
every twenty: `Zaxis` −1.55e-04 → −0.555 while `Raxis` moves 1.4e-05 m, with
`rel` growing in LOCKSTEP at 1.122 per iteration. One unstable eigenvalue, and
it is a rigid vertical displacement. Machine A, run identically, reports a
`Zaxis` span of **0.000000**.

**AND ONE SCALAR OF FEEDBACK COSTING LESS THAN A MILLIAMP FIXES IT**, which is
what gives the standing rule a forward reference to compare against at all. One
antisymmetric current combination driven by the axis's own height — no flux
targeted anywhere, nothing re-optimised — converges DIII-D in 12 passes to
**9.8e-08** of the inverse reference at a current increment of **8.1e-04 A**
against coil currents of 1.75e+05 A. Eight of twelve cases close that way. Read
`max |dI|` before the agreement: it is what says the pinned equilibrium IS the
unpinned one. The four that do not close are over-driven rather than unpinnable,
so the harness calibrates the gain from the machine's own response by default.

**WHAT THIS DOES NOT SETTLE**: whether MEQ's own mode sits between forward and
inverse. MEQ pins `psi_bnd` at a LOCATED X-point, and locating a saddle is a
determination rather than a constraint — `freegs4e` does the same thing through
`find_critical` — so the two look equivalent, and nothing here has tested it.

**Two of `forward.py`'s rows are its own defect and must not be read**: TCV and
MAST-U rebuild 24 and 26 conductors against 20 and 14 circuits, because
solenoids expand into windings in the `.npz` and a per-row rebuild is not
`freegs4e`'s `Solenoid`. Their flux is wrong before any iteration — 50× the
field range on TCV — and those are the solenoid-carrying machines.

**`tools/freegs4e-benchmark/`** checks MEQ against a code that shares the
equation and essentially no code — `../../freegs4e`, a FreeGS
derivative: free boundary by von Hagenow Green's functions, 2nd/4th-order finite
differences on a uniform `(R,Z)` grid, Picard with adaptive blending, in Python.
`docs/validation.rst` is the user-facing account; this is the maintainer's half.

**WHY IT IS WORTH MORE THAN A FINER MESH.** Everything else in this file checks
MEQ against closed forms, manufactured solutions or its own refinement, and all
of those share MEQ's conventions. A convention misread the same way by the code
and by the fixture checking it — the Solov'ev coefficients, `τ` in eq (8e),
`MixedSystemForm`'s `−q` are this tree's examples — is a class of error a
self-consistent tree cannot find at all.

**Seven configurations, each seeded from its own reference**, over ~11,000 nodes per case, aspect ratios 1.4–3.4, elongations 1.3–2.1, one
case with `gg' < 0` throughout.

**THE COMPARISON IS ONE-DIRECTIONAL AND HAS TO BE.** MEQ solves fixed boundary
and freegs4e solves free, so MEQ is handed freegs4e's own **interior flux
surface** as a boundary and its own **profiles** as a source, and has to
reproduce the field inside.

**ROOT SELECTION IS THE FINDING, NOT THE AGREEMENT.** The fixed-boundary problem
with `p'` and `gg'` given as functions of `ψ` has **more than one solution**. On
case A, three. The physical one lies **between** the two a ramp reaches, and no
amplitude in the sweep finds it — the sweep steps from the lower root to the upper between 0.1 and 0.2. That
is the unstable middle branch of an S-curve, which Newton slides off from either
side. Seeded, MEQ takes **two Newton iterations** — 4.5e-03 → 2.7e-09 →
7.1e-15 — and then agrees best of all seven.

**A SECOND SOLUTION IS TOLD FROM AN ERROR BY REFINING.** The upper root reads
**+15.39% → +15.41% across refinement levels 2→4 and degrees 2→3**, converged to
six digits. A discretisation error falls; a different solution does not.

This is the same multiplicity recorded under `CLAUDE_HDGGS.md`'s
*Should `PicardThenNewton` simply be the default?*, where three solve routes reach discrete solutions 9.4% apart,
met from outside the codebase.

**`[source] Normalised = true` REMOVES THE UPPER ROOT** → **[M-147](MEASUREMENTS.md#m-147)**. The upper
root is an artefact of the COORDINATE: against `ψ` in Wb/rad the profile table
necessarily stops at the axis, `freegs4e`'s profiles living on `ψ_n ∈ [0, 1]`,
and `meq::SplineProfile` extends a table by a **constant** past its end knots —
so above the axis flux the source is a plateau, and the plateau carries a
solution. `[source] Normalised = true` confines `Ψ` to `[0, 1]` by the
constraint `ψ_ax = max ψ`, the profile is never evaluated off its own table, and
the region that root lived in does not exist. `examples/fixed-*.toml` are six
machines on exactly this footing — `ψ_n = 0.95`, a `257²` reference, twenty
harmonics — agreeing with `freegs4e` to **1.1e-04 worst case**, and each converging from its own ramp with no seed at all.

**ROOT SELECTION IS NOT MONOTONE IN THE RAMP'S AMPLITUDE.** At `ψ_n = 0.95` a ramp at **12×** the reference's axis height reaches the
physical root, having passed through the upper one at 4× to 8×. So the middle
branch is reachable and the selection is **not monotone in the amplitude** —
which is worse than unreachable for anything shipped, because it looks like a
tunable parameter and is not one.

**FOUR CONVERSIONS, EACH OF WHICH CONVERGES TO A WRONG ANSWER.**

* **freegs4e's `pprime` is `dp/dψ`, and its own docstring says `dp/dψ_n`.** The
  docstring is **wrong** — established four ways, decisively by rebuilding
  `Jtor` from the saved arrays and matching the solver's own to **4e-16**.
  Dividing by `ψ_bnd − ψ_ax` on its word costs a factor that for a tokamak is
  `O(1)` and does not look wrong. This tree records the identical trap from the
  other side in `examples/rotating-density.dat`.
* **Not the separatrix.** Every case is diverted, so the LCFS has an X-point
  **corner** and MXH is a truncated Fourier series that cannot turn one: 2.6e-03
  to 1.3e-02 m where the fitter does **1.9e-05** on a smooth shape.
  `ExtensionConvergence` avoids the separatrix for exactly this reason. An
  interior surface fits to 2–4e-04 m and **stops improving past 10 harmonics**,
  which is what identifies that floor as the extracted contour's rather than the
  fitter's.
* **`ψ = 0` must land on the surface actually handed over.** Mapping with
  `ψ = 0` at `ψ_n = 1` while giving MEQ the `ψ_n = 0.9` surface puts the
  boundary where the source has died — `p'` of 2.7 instead of 3.1e5 — and the
  solve converges in three Newton steps to a field **23× too small**.
* **The guess picks the branch**, above.

**THE SOURCE CONVERSION IS RULED OUT DIRECTLY RATHER THAN ARGUED**: MEQ's tables
evaluated on the reference's own `ψ` reproduce freegs4e's `μ₀ R J_φ` to
**2.3e-05**. Both codes solve the same equation.

**THE HARNESS SELF-TESTS.** `mxh.py` recovers a known shape to 1.9e-05 m: its
`tR` branch switches at the midplane, not at the **R extrema** (true only for an
up-down symmetric surface, worth 25×), and its distance measure must sample
finer than the fit's error, or it reads its own sampling — pinned at 1.6e-03
while the fit improves 25-fold. `convert.py` checks its derivative column
against a closed form at 1.7e-07 and carries a control that drops the chain rule
and reads 0.52.

**AN INSTRUMENT IS EASILY MISTAKEN FOR A RESULT**: the cone tiling, the MXH
distance, the transmission row's shared quadrature rule and the FB-1b
single-mesh check are this tree's cases. The tell is always the same: a number
that does not move when something that should move it changes.

**AND IT IS `ψ*` THAT IS COMPARED, NOT `ψ_h`.** `src/meq/Run.cpp` samples
`postProcessedPotential()` into the `.nc` — its own comment says *"THE POTENTIAL
SAMPLED HERE IS psi*, NOT psi_h"* — and `compare.py` reads the `.nc`, so every
benchmark number is the post-processed field. That is the right thing to compare,
since the `.nc` is what a consumer receives, but `ψ*` converges at **k+2**, so
the accuracy-per-dof result below must not be read as a statement about `k+1`.
`FreeBoundaryCoupling`'s rates use `solver.potential()` and ARE `ψ_h`'s; the two
are different measurements on purpose. Comparing `ψ_h` would need the `.gf`
route, which is a second reason to want pyMFEM.

**AGAINST THE 513² REFERENCE THE BINDING CONSTRAINT IS MEQ'S OWN
DISCRETISATION.** At 513² the fit is limited by **the fitter** rather than the
contour (at 129² ten harmonics reach the contour's own limit); raising the
harmonics buys a 4.7× better boundary and **`L2` does not move at all**.
Controls: `k=3 R=3` moves it 0.7%, and a sixteenfold denser comparison
grid moves it 0.03%.

**`L∞` behaves differently and confirms it**: it DID follow the boundary fit,
2.900e-04 → 1.347e-04 for the harmonics, while `L2` sat still. A shape error
shows up worst near the boundary, which a maximum norm sees and an `L2` over the
core does not.

**SO THE ANSWER TO "DO THEY AGREE TO ROUND-OFF" IS NO, AND CANNOT BE YES HERE.**
They agree to **8.8e-06**, and what is left is the boundary fit at 2.2e-05 m
against a minor radius of 0.42 m. Round-off is unreachable *through this
comparison* by construction, because the comparison contains a fit. **FB-6
removes it.**

**AT THE SHIPPED HARMONICS MEQ'S ERROR TRACKS THE SHAPE FIT**, measured on case
A by refining the reference grid and rerunning MEQ unchanged. The LCFS handed to MEQ is a fit to a
contour extracted from the reference's grid; the contour improves like `h`, and
the answer improves with it. Extrapolated, 2049² would reach about **8e-06** —
an order of magnitude, **not round-off**. Grid refinement alone cannot get
there, because the fit is linear in `h` and is in the budget at all *only
because this is the fixed-boundary rehearsal*. **FB-6 removes it entirely**: a
free-boundary MEQ takes the same coils and profiles and never sees an LCFS.

**THE CEILING IS 1025², AND MEMORY IS WHAT SETS IT.** The reference at 1025²
needs about **6.0 GB**, which this machine has; the cached boundary matrix there
would need **35 GB**, which it has not, so that rung falls back to the shipped
loop and is slow rather than impossible. 2049² is out on both counts. **513² is
the rung that is both exact and fast** — 72.75 s with the matrix cached — and is
the one stored.

**WHAT TO KNOW ABOUT `freegs4e`.**

* **IT DOES NOT PARALLELISE, AND THAT IS NOT WHY IT IS SLOW.** Three files carry `numba.njit`, **none** with `prange` or
  `parallel=True`, and there is **no `multiprocessing`, `joblib`, `concurrent`
  or `threading` anywhere in the package**. It is serial by construction apart
  from whatever BLAS numpy pulls in — and the hot loop calls no BLAS.
* **THE REAL COST IS THAT IT RECOMPUTES A GEOMETRY-ONLY MATRIX EVERY PICARD
  STEP, AND CACHING IT IS WORTH 163x.** `boundary.freeBoundary` loops over the
  `4n` boundary points and calls `Greens( R, Z, R[x,y], Z[x,y] )` over the whole
  grid for each — elliptic integrals, `O(n²)` of them, `4n` times. **`Greens`
  depends only on the geometry**, and `romb` is linear, so the whole boundary
  condition is one fixed matrix `M` applied to `Jtor`: `psi_bndry = M Jtor`.
  `M` is the same at every iteration and is rebuilt at every iteration.

  Measured at `n = 129`, against freegs4e's own loop:

  | | |
  |---|---|
  | the loop, per Picard step | **518.93 ms** |
  | building `M` once | 496.82 ms, **66 MiB** |
  | `M @ Jtor`, per Picard step | **3.19 ms** |
  | agreement | **4.6e-16** relative — the same arithmetic, reassociated |

  **163x per step**, and over a whole run — 23 to 103 Picard steps are what this
  benchmark sees — **20.9x to 64.8x**. The matrix is 0.51 GB at `n = 257` and
  **4.02 GB at `n = 513`, measured**, so caching is comfortable at both; 1025²
  would need 35 GB and is out, where `CACHE_BOUNDARY_MAX_GB` falls back to the
  loop. **A refinement not
  measured**: `Jtor` is zero outside the plasma, so only its support's columns
  are needed, which should cut the matrix by about an order of magnitude — at
  the cost of tracking a support that moves as Picard runs.

  **`../../freegs4e` IS NOT EDITED — IT IS CACHED FROM `fgsref.py`, AS
  WORKAROUND 6.** `M` is built once and kept on the Equilibrium; the Romberg
  weights come from `romb( I )` rather than a reimplementation, so the rule
  cannot drift from the shipped loop's. Measured: the boundary values agree to
  **5.5e-16**, the per-step cost goes 651.5 ms → **8.07 ms** at 129² and
  4271 ms → **24.0 ms** at 257² (81× and 178×), and the whole run goes
  **29.2 s → 4.9 s** at 129² and **175.1 s → 13.3 s** at 257². Memory is the
  constraint — 0.54 GB at 257², **4.3 GB at 513²**, 35 GB at 1025² — so
  `CACHE_BOUNDARY_MAX_GB` falls back to the loop rather than risking an OOM.
  **This is what makes an exact 513² reference affordable**, which is what von
  Hagenow was wanted for: the direct form is the same arithmetic reassociated,
  exact, and cacheable; freegs4e's `freeBoundaryHagenow` is a different method,
  consistent and `O(n²)` per step, whose matrix is not cached.

  **THE CACHED AND SHIPPED CONVERGED ANSWERS DIFFER BY 4.5e-08, `freegs4e`'s
  OWN FLOOR.** The boundary condition on the real converged `Jtor` agrees to
  **6.8e-16**, so the arithmetic is exact; tightening the Picard tolerance
  1e-9 → 1e-11 → 1e-13, which takes 41 → 60 → 401 iterations, leaves the gap at
  4.511e-08 **to four digits**; and perturbing `M` by 1e-12, 1e-10 and 1e-8
  moves the field by 3.39e-08, 6.50e-08 and 7.71e-08 — **four orders in, a
  factor of 2.3 out**, a floor rather than a gain. And each variant is **bit-reproducible against
  itself**, `0.000e+00`, which is the control that says the difference is real.
  So this reference is determinate to about **5e-08 whatever the arithmetic
  does** — five orders below its own grid error, so irrelevant to use and
  material to what may be claimed.

  **`--seed-from` IS WORTH 1.21×.** `fgsref.py` keeps freegs4e's `2^n + 1` grid
  convention **specifically** so that 129, 257, 513 and 1025 nest point for
  point, and `--seed-from=auto` lifts the converged coarse
  `plasma_psi` onto the fine grid with a cubic `RectBivariateSpline` and starts
  Picard there. Measured on `H_limited_circular`, 129² → 257²: **39 Picard steps
  and 152.7 s cold against 31 and 126.1 s seeded**.

  **THE COST OF A PICARD RUN IS SET BY HOW FAR IT HAS TO GO AND BY A
  CONTRACTION THE SEED DOES NOT CHANGE**, not by where it starts: here about
  **0.60 a step**, and a *converged* coarse answer is still **1.6% wrong** on the
  fine grid — that being the reference's own discretisation error, the quantity
  the refinement exists to measure. So the seed starts a factor of ~62 closer and
  buys `log(62)/log(1/0.60) ≈ 8` steps **at the top of the run and nothing
  after**. A fixed number of steps, so proportionally less the longer the run.

  **The answers are NOT bit-identical — 3.1e-08 relative in `ψ_ax`** — which is
  four orders below the 1.6% being measured, so it does not move the benchmark.
  Picard converges to the fine grid's own solution whatever it starts from; what
  differs at the eighth digit is where `rtol = 1e-9` happened to bite. The
  nesting is **asserted**: a coarse grid that does not divide, a seed finer than
  the run, and a coarse file with different extents are all refused, while a
  *missing* seed warns and runs cold — seeding is an optimisation, so its absence
  costs time and never correctness.

  **THE SPARSE LU IS NOT A PER-STEP COST**: `multigrid.MGDirect.__init__` calls
  `factorized( A )` **once** at construction and `__call__` only backsolves, so
  `VCYCLE_LEVELS` is a lever on the wrong term and leaving the multigrid off
  costs almost nothing.
* **Its cost is the boundary condition, not the solve.**
  `Equilibrium.__init__` takes `boundary=freeBoundary`, whose own docstring
  calls it *"an integral over the area of the domain for each point"* — it loops
  the `4n` boundary points and evaluates `Greens` over the whole `n²` grid for
  each, so it is **`O(n³)` per Picard step**. Measured 85 s at 129² against
  **656 s** at 257², which is `2³` and not `2²`.
  `boundary.freeBoundaryHagenow` is in the same file, is `O(n²)`, evaluates the
  single layer on the boundary, needs `N = 4m + 1` grids, and is not the
  default. Its offset form, `freeBoundaryHagenowOffset`, ran 29 / 71 / 230 s at
  129² / 257² / 513².
* **The multigrid is built and switched off.** `createVcycle( …, nlevels=1, … )`
  — at one level a V-cycle is a direct sparse solve on the full grid.
* **`setSolverVcycle()` hard-codes the SECOND-order generator** and ignores
  `Equilibrium.order`, so calling it on a 4th-order equilibrium silently solves a
  different problem. A V-cycle built correctly on the 4th-order generator does
  not converge at all — `ValueError: No opoints found!`.
* **`freeBoundaryHagenow` IS CONSISTENT; `freeBoundaryHagenowOffset` IS NOT —
  ONE CONSTANT.** `boundary.freeBoundaryHagenow` evaluates the von Hagenow
  single layer on the boundary: it splits the Green's function as
  `A ln ρ + B` and integrates the log with product weights, one row per
  boundary node, on `N = 4m + 1` grids. On GF1 its `ψ_ax` is 9.7e-08 from the
  direct integral at 129² and 8.3e-09 at 257², self-convergence about third
  order. `boundary.freeBoundaryHagenowOffset( eq, Jtor, psi, eps = 1e-2 )`
  displaces its observation point off the boundary by a fixed **`eps = 1e-2`
  METRES**, *"to avoid the singularity in `G(R,R')` when `R'=R`"* — a fixed
  **physical** distance, so the `O( eps·∂ψ/∂n )` error does not shrink with the
  grid and the offset form converges to a different answer: on GF1 its `ψ_ax`
  sits a flat +1.46e-04 from direct, on the skew case +3.5e-06. **A gap that
  does not shrink between two discretisations of one problem means one of them
  is not a discretisation of it.**

  The offset form's measurements, on one fixed `Jtor` with no solve in the way —
  the direct Green's integral is ground truth, so what is printed is the offset
  form's own error — the observed order in `h` at `n = 65, 129, 257` is
  **0.63, 0.21, 0.07** at `eps = 1e-2` and **0.90, 1.00, 0.99** at
  `eps = 0.2 h`. On the real solve, `H_limited_circular` against the direct
  integral, the relative `L2` gap goes 1.008e-02 → 1.032e-02 at fixed `eps`
  (**rate −0.04**) and 2.139e-03 → **1.093e-03** scaled (**rate 0.97**).

  **THE OFFSET'S OPTIMUM IS NOT "AS SMALL AS POSSIBLE"**: swept at a fixed 129²
  grid the gap reads 7.6e-03, **3.3e-03**, 8.9e-03, 1.6e-02, 2.3e-02 at `eps` =
  1e-2, 3e-3, 1e-3, 3e-4, 1e-4 — below about `0.2 h` the log spike is narrower
  than the cell and the Romberg rule misses it.

  **FIRST ORDER IS THE OFFSET'S CEILING AND THE RESIDUAL IS THE QUADRATURE, NOT
  THE DISPLACEMENT.** `∮G σ dl` is a single-layer potential, continuous across
  the boundary with its normal derivative jumping, so averaging `+eps` and
  `−eps` ought to cancel the `O(eps)` term. Measured, it does not — same rate,
  slightly worse — which locates the error in the near-singular quadrature.
  Past first order the log is subtracted and integrated in closed form, which
  is what `freeBoundaryHagenow` does.

  **`fgsref.py` installs the forms by flag**: `--hagenow` is `freeBoundaryHagenow`;
  `--hagenow-eps=<x>` is WORKAROUND 5, the offset form with `eps = x h`, a
  transcription with the one constant lifted out; `--hagenow-eps=shipped` is
  `freeBoundaryHagenowOffset`. `freegs4e` is not edited.

**COST, AND THE ONLY COLUMN THAT MEANS ANYTHING IS ACCURACY PER UNKNOWN.** A
wall-clock ratio is not a statement about either code: freegs4e converges a
FREE-boundary equilibrium — coil Green's functions, X-point finding, a control
system, 23–103 Picard steps — while MEQ solves the FIXED-boundary problem inside
a surface it is handed, in C++ against Python. Case A, `MKL=1`, `OMP=1`, against
freegs4e's own 84.7 s at 129² = 16,641 grid points.

**High order is worth about 5x in unknowns**: `k = 3` on 397 elements reaches
1.7e-04 with 11,910 dofs in 3.0 s, where `k = 1` needs 7,185 elements, 64,665
dofs and 13.6 s for the same thing.

**AGAINST THE 129² REFERENCE MEQ SATURATES THE BENCHMARK.** Errors stop at
1.44e-04 on case A, and at 5e-03 / 2.4e-03 on MAST and DIII-D, because that is
the REFERENCE's accuracy — the MXH fit and the contour off its 129² grid.

Timings are the whole driver; the `.nc` sampling is ≤0.5 s of it, measured by
rerunning at a 17² output grid. Read them as an order of magnitude.

**`k = 2, refine = 1` DOES NOT CONVERGE on MAST or DIII-D while `k = 3` does on
the same mesh** — Newton fails, `PicardThenNewton` fails, and the driver's advice
to raise the degree is what works. That is `p`-refinement reaching a case neither
`h` nor a globalisation does, which is the pedestal finding from a new direction.

**Deliberately not established**: nothing about free boundary, since this
comparison hands MEQ the fixed-boundary problem inside a surface (the
free-boundary comparison is FB-6's, below); nothing about the flux-surface
machinery, since only `ψ` on a grid is differenced and freegs4e computes no
averages; and nothing about a real
reconstruction, since both codes are given analytic profile shapes.

**THE LIMITED CASE IS `fgsref.py`'s `H_limited_circular`**: vertical-field
coils only, so no X-point exists in range and the boundary is the flux surface
through the limiter. Every other case in that table is **diverted**, and a
limited plasma is the one topology a pointwise support test on `Ψ` gets right —
see *XP-1* above for the connected fill a diverted one needs.
Its coil currents were **solved for** by freegs4e's own control system rather
than guessed, which is what makes them consistent input for both codes.

**IT IS NOT CONVERGED AT 129², AND THE DIVERTED CASES ARE.**

Successive differences fall by **4.98** each time — order ≈ 2.3 — and Richardson
gives `ψ_ax ≈ 9.3014e-02`, `ψ_bnd ≈ 2.6158e-02`, against which **129² is 2.0%
and 6.3% out**. A **limited** boundary is a maximum over the limiter ring, a
pointwise operation on a discrete set, where a diverted one is a saddle located
by interpolation — so it converges more slowly in the grid. Use the 513² run.

**THE 513² RUN IS A STORED REFERENCE**, produced
with the exact boundary condition cached — `tools/freegs4e-benchmark/ref-n513/`,
with `baseline.json` the machine-readable record and `baseline.py` the
regenerator. The whole nested ladder, each rung seeded from the one below:

**72.75 s, of which 37.4 s is building the 4.02 GB matrix once** — against
*hours* for the shipped loop and 230 s for the offset von Hagenow form, so the
cache is **3× faster than that approximate method and exact**, so FB-6 does not
need von Hagenow.

**THE NUMBER FB-6 HAS TO BEAT IS 7.92e-04**, which is how far 513² sits from its
own Richardson limit. A MEQ result closer to the 513² values than that is
measuring the REFERENCE's grid error rather than MEQ. Beneath it sits freegs4e's
~5e-08 indeterminacy, four orders lower and so never binding.

**Re-check `free` rather than trusting a memory ceiling in this file**: the WSL2
allocation can be raised, so a ceiling is a property of the machine on the day.

**THE SEQUENCE DECREASES TOWARD ITS LIMIT, SO THE RICHARDSON EXTRAPOLATE IS
BELOW THE FINEST RUNG**; adding the correction rather than subtracting it gives
0.093161 against the 9.3014e-02 above.

**FB-6 IS BEATEN: MEQ REPRODUCES THE CONVERGED REFERENCE TO 1.5e-04**, with the
limiter constrained where it is asked (*FB-6 is beaten* above):

→ **[M-67](MEASUREMENTS.md#m-67)** — freegs4e, 513² · MEQ, `k = 3`, 26375 el · apart

both **inside** the 7.92e-04 above, so what is being measured is the reference's
grid error rather than MEQ; MEQ's own remaining discretisation error is
**3.2e-05** from its last two rungs. **Two inputs had to be taken from the same
run being compared against**, and neither is obvious: freegs4e's coil currents
are an OUTPUT of its control system and move **14%** on P2 between 129² and 513²,
and its limiter contact is the maximum over a ring of grid CELLS, which at 129²
sits on the outboard midplane and at 513² on the **inboard shoulder, 0.6 m
away** — the true circle's maximum is on the inboard shoulder at both, so the
129² contact is on the wrong side of the machine.

**pyMFEM would improve this and is not used.** `mkguess.py` hand-writes MFEM's
ASCII mesh and GridFunction format to seed the restart, and `compare.py` reads
the **lossy** `.nc` rather than `_psi.gf`. Reading the exact `P_k` coefficients
would take the grid sampling, the band mask and the interpolation out of the
error budget — which matters with the residual at 1e-04.

## MEQ solves MAST-U from a configuration file alone

**THE GUESS IS MEQ'S WORK AND NOT THE USER'S.** `[initialguess] Type =
"conductors"` reads only what is already in the file; a `.gf` reconstructed by
summing Green's functions over the source (`mkexactguess.py`) is the solver
asking the user to do its convergence work.

**IT IS IN TWO PARTS AND THE SECOND IS WHAT SELECTS THE BRANCH.**

* **The conductors' own vacuum field**, summed over `[[coils]]` by
  `meq::coilPsi`. It is Δ*-harmonic off the conductors at measured rate 2.00,
  so it is an exact solution of the vacuum problem rather than an approximation
  of one, and it carries the machine's scale and topology.
* **`I_p` over an ELLIPTICAL COLUMN** about a guessed magnetic axis, by
  `meq::ellipsePsi`. `[source] PlasmaCurrent` is already in the file, so this
  costs the user ONE number — where the plasma is.

**The vacuum field alone converges to a branch that is not one, a filament
column is singular where the axis must be found, and a rectangle carries corner
artefacts**, which is why the column is an ellipse.
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Cold-start guesses: the vacuum field alone, a filament column, a rectangular column*

→ **[M-124](MEASUREMENTS.md#m-124)** — the three guesses against the reference ·
the approach to the axis · `ellipsePsi`'s two quadrature rules and what one rule
alone does

**ITS QUADRATURE IS `meq::guessCoilQuadratureOrder = 6`, NOT THE REFERENCE
ORDER.** The guess evaluates every conductor at every nodal point of the
potential space AND the trace space; at `defaultCoilQuadratureOrder = 32` that is
1392 us a point for MAST-U's 23 conductors, **93.6% of that machine's whole
run**. Order 6 is wrong by a thousandth of the `psi_ax` it is guessing, and
`prepare()` caches the seed so the driver's prepare and `solve()`'s do the
projection once between them: **21 s against 275 s, every printed digit of the
answer unchanged.** The guess is not the problem statement, which is what makes
its accuracy a free choice.

→ **[M-128](MEASUREMENTS.md#m-128)** — the profile that found it · the order
against accuracy and cost · what did not move

**IT NEEDS `BorderRegularisation` AS WELL** (M-123). The two are necessary
together and neither is sufficient: without the damping MAST-U fails whatever
the guess, and without the guess it converges to the wrong branch.

**THE SHAPE OF THE COLUMN DOES NOT MATTER AND THAT IS WHAT MAKES IT USABLE.** A
column tuned to MAST-U's own plasma and a round one at the default `0.5*CentreR`
reach the same `psi_ax`, `psi_bnd` and X-point to every printed digit in the
same 12 Newton iterations.

### `UpDownSymmetry` is sound, and it needs a mesh made for it

**A DOUBLE NULL SHOULD NOT NEED TO BE TOLD WHICH SADDLE TO FOLLOW**, and
`[boundary.xpoint]` makes it: XP-3's border follows ONE saddle, chosen by its
seed. `[solver] UpDownSymmetry` is the alternative — project the iterate onto
the subspace of fields even in `z`, and the two saddles are exactly degenerate
when the search looks for them.

**IT IS A DOF-FOR-DOF AVERAGE, SO IT NEEDS A MIRROR-SYMMETRIC MESH, AND AN
ORDINARY ONE IS NOT.** `setUpDownSymmetry()` REFUSES such a mesh by name rather
than projecting onto something that is not a reflection. On MAST-U's committed
mesh 3890 of 5065 vertices have no mirror partner within 1e-9 m — and **the machine is not the
problem**: its 23 conductors are mirror-paired to the last digit, one pair
excepted whose currents are equal and opposite at 8e-11 of the total. **gmsh's
triangulation of a symmetric geometry is not symmetric**; it picks a diagonal
and picks freely.

**SO THE MESHER MAKES THE MESH INSTEAD OF GMSH CHOOSING IT.**
`[mesh.generate] Symmetric = true` reaches `halfdisc.py --symmetric`, which
meshes `z >= 0` and reflects it — 0 unpaired nodes and 0 involution failures on
MAST-U's own geometry, at a worst pairing discrepancy of **0.000e+00 m** rather
than a small one, because the image coordinate is the written decimal with its
sign flipped. It REFUSES a geometry that is not itself mirror-symmetric rather
than reflecting a machine into a different machine.

**AND `[solver] UpDownSymmetry` ON A GENERATED MESH WITHOUT IT IS A PARSE
ERROR**, because `buildMirrorMaps()` runs inside the bordered Newton driver and
not in `prepare()`: the refusal otherwise arrives after the mesh, the spaces,
the assembly and the guess — measured, past 150 s on MAST-U at `k = 2`. Where
the file also says how the mesh is made, MEQ knows the answer at parse time.

**AND `MakeCartesian2D`'s TRIANGLES ARE NOT A SYMMETRIC MESH EITHER**: it splits
every cell along one diagonal, so a box symmetric in `z` has a triangulation
that is not. `LimiterCurve.cpp` records the same fact from the other side. The
QUADRILATERAL variant has no diagonal to choose and is what
`tests/convergence/UpDownSymmetry.cpp` solves on.

## The limiter border reads the total on every route to the contact

**`limiterTotal()` COVERS FOUR ROUTES, AND THE DEFAULT IS ONE OF THEM.**
`GradShafranovSolver::solve()` splits the limiter contact into `limiterValue()`,
the border row as a linear functional, and `limiterTotal()`, the physical flux —
M-148's lesson, in the code. The default route is a PRESCRIBED point,
`[boundary.limiter] R` and `Z`, under `LimiterConstraint::ExactPoint` with no
X-point unknown, where nothing sets `limiterContactLocatedValue` and
`xPointIsUnknown` is false; it is reached only by three features at once, which
is what the free-boundary DESC race poses.

→ **[M-161](MEASUREMENTS.md#m-161)** — the four routes · `psi_c` at the contact
against the span · the remainder-reading run's own numbers · the cold start

**READ AS THE REMAINDER IT DOES NOT PERTURB THE ANSWER, IT CHOOSES A DIFFERENT
ONE.** `psi_c` at the contact is **0.50** of the span on the 513² reference and
**1.18** on the 129² one, so such a run converges — 27 Newton steps, every border at machine zero, `I_p`
to seven figures — onto a branch with `psi_bnd > psi_ax`, a negative profile
scale, no O-point and `R = 0` inside the plasma. The source-on-the-axis
refusal fires on the consequence.

**THE `profile scale` COLUMN IS THE DIAGNOSTIC AND IT IS FREE.** It is the
unknown `[source] PlasmaCurrent` closes, so it lands on **1** exactly when the
profile tables carry the amplitudes the reference converged to. It reads
0.9999423 reading the total and −2.1e-04 reading the remainder. It is the one
printed number that separates *converged* from *converged to the right thing*,
and it is worth reading on every coil-subtracted run.

**A COLD DESIGN GUESS CONVERGES ON THIS CASE**: **18** Newton iterations over 4
sweeps, against **127** for the exact guess built from the reference's own
`Jtor` — the same answer to every digit, and the warm start is seven times the
work.

## DESC on a free boundary: only a limited case reaches it, and the solve then does not converge

**DESC's `BoundaryError` CONSTRAINS THE LCFS, AND THE LCFS IS A
`FourierRZToroidalSurface` — A TRUNCATED FOURIER SERIES.** Every free-boundary
machine in `examples/` but one is DIVERTED, so its LCFS is a separatrix through
an X-point and has a **corner**, which no truncation turns. That is the same
fact `CLAUDE.md` records from the other side as the reason the
`examples/fixed-*.toml` ladder is posed at `psi_n = 0.95`. A LIMITED plasma's
edge is the smooth flux surface tangent to the limiter and is representable, so
`examples/limited-tokamak-filament.toml` is the case the free-boundary
comparison exists on and `tools/desc-benchmark/descfreeb.py` is its runner.

**AND THE DESC ARM OF IT DOES NOT CONVERGE.** With `result["success"]` checked,
**3 of 13 runs converge** and none of the three is within 1e-02. A boundary
seeded from the reference's own LCFS starts at a stationary point, so a run that
stops there reports the reference back with a tiny error **because it did not
move** — `descfreeb.py` reads the success flag for that reason. What stands is
the conversion's own audits,
which are checked against the reference by routes that do not use the optimiser.
**The DESC comparison that is built on is the FIXED ladder.**

→ **[M-162](MEASUREMENTS.md#m-162)** — the verified tally ·
the four harness defects · the conversion's self-audits · the toroidal field

**THE COMPARISON IS NOT ONE PROBLEM.** `freegs4e` takes `psi_bndry` to be the maximum of
`psi` over the innermost ring of grid NODES inside its wall, so the reference's
boundary flux is the value at one node `0.86 h` inside the limiter and its
plasma never touches its own limiter anywhere.
`examples/limited-tokamak-filament.toml` prescribes that node, which is what
makes MEQ's agreement on this case well posed and also means **MEQ is handed
the number it is then scored on**. NICE finds its contact on the true circle
and TSC is given a different point, so the accuracy column compares solutions
of at least two problems and is reported per posture rather than as one column.
**MEQ TAKES NICE's POSTURE TOO, AND `examples/limited-tokamak-filament-curve
.toml` IS IT** — the same machine with the contact FOUND on a meshed limiter
circle, 3 support sweeps and 3.817 s to a `psi_ax` of 9.273894e-02 with the
contact at `( 0.81699, 0.297389 )`. That is **0.38% from the point posture's
`psi_ax`**, which is the 1.31% in `psi_bnd` above propagating, so the two files
are one machine under two boundary conditions rather than one problem solved
twice. **The column stays two columns anyway**: three codes, three postures,
and each is scoreable only against the reference its own posture was taken
from.

→ **[M-164](MEASUREMENTS.md#m-164)** — NICE and TSC timed · which codes can
take eight threads and what it buys them · the staircase ring reproduced to
every digit · §4, and M-165

## The driver's first support freeze reads the limiter's own functional

**UNDER `SurfaceAttribute` IT IS THE MAXIMUM OVER THE FACES BOUNDING THE
LIMITER, NOT OVER THE REGION IT ENCLOSES.** `src/meq/Run.cpp`'s `edgeFluxOf()`
supplies `psi_bnd` of the iterate the first sweep starts from — the one number
the freeze needs and the one `psiBoundary()` cannot give before a solve.
`setLimiterSurface()` constrains `psi_bnd` to the maximum over the faces
**bounding** the limiter; **the region it encloses contains the magnetic
axis**, so a maximum over that is `psi_ax` — a span of **−1.63e-05 where the
true one is +4.76e-02**, of the wrong sign, so the support inverts and the
plasma becomes everything the plasma is not.

**ONE IMPLEMENTATION, NOT TWO.** `meq::collectLimiterPolygon()` and
`meq::limiterPolygonMaximum()` are free functions; the border calls them and so
does the driver, on its own field at `offset = 0`. A free function
because the driver needs the constraint **before any solver exists** — the
Picard pre-stage's home solver is built unbordered and never hears of the
limiter at all — so no method on `GradShafranovSolver` could serve all three
call sites without an ordering rule.

**THE BOUND ON THE ESTIMATE IS THE TRANSFERABLE PART** (*Two traps at the
free-boundary seams*, below): the loop recovers any estimate of `psi_bnd` in
the neighbourhood, and an estimate of a different quantity converges — from two
starting points a whole equilibrium apart — to one wall-hugging annulus in
every printed digit.

→ **[M-165](MEASUREMENTS.md#m-165)** — both readings of one guess · the
faces' maximum against the region's · the regression's own control, where
the region maximum reproduces `psi_ax` on a fixture that knows nothing about
the machine

**THE CONDUCTOR MODEL IS EXACT ON ALL THREE ARMS, WHICH NO OTHER CASE CAN SAY.**
`freegs4e`'s `H_limited_circular` is point filaments, MEQ's `Model = "filament"`
is point filaments, and DESC's `FourierPlanarCoil` with one `r_n` is a circular
loop — checked against the closed form on the loop's own axis to **nine
figures**. `examples/limited-tokamak.toml` carries 0.1 × 0.1 m rectangles
against the same filament reference, a `( w/d )^2` term of about 1.6e-02 on the
near field, so its agreement is reached despite a modelling difference rather
than because the models agree.

**THE EXTERNAL FIELD IS NOT THE `[[coils]]` BLOCKS, AND THIS IS THE ITEM MOST
LIKELY TO BE REDISCOVERED.** `BoundaryError`'s second residual is
`B_out² − B_in² − 2 mu0 p = 0`, and `B_in` carries `B_phi = g/R` while poloidal
field coils produce none. A tokamak's toroidal field comes from a TF coil that
**no Grad–Shafranov input names**, because GS sees `g` only through `g dg/dpsi`
and MEQ's answer does not depend on the constant. With the PF coils alone the
pressure residual starts at **0.90 normalised** — `B_phi²` entire — the
optimiser trades the good normal-field residual against the impossible one, and
the boundary walks **0.81 m on a plasma of minor radius 0.34**. It does not
fail; it converges to a different machine. `g_at_gamma` supplies it, and that is
the same scalar the conversion already needs for the total toroidal flux.

**AND THE TWO CODES ARE NOT GIVEN THE SAME STATEMENT.** MEQ is given the
currents, `p'`, `g g'`, a target `I_p` and **a limiter contact**; DESC is given
the currents, `p( rho )`, `I( rho )` and **the total toroidal flux**, with no
wall and no limiter in the formulation at all. The plasma's size is pinned by
the contact in one and by `Psi` in the other. Both are complete statements of
one equilibrium and a disagreement can live in that difference as well as in
either discretisation.

**DESC'S FREE-BOUNDARY PROBLEM HAS A SECOND BRANCH ITS OWN OBJECTIVE PREFERS.**
From a circle of the machine's design size rather than the reference's LCFS it
converges to a boundary **0.19 m** away with `psi_ax` 15% out — at a residual
**lower** than the reference boundary's. Not under-converged: a better minimum,
at a different equilibrium. M-26 in DESC's coordinates, and the reason the
matched posing hands both codes the branch rather than letting either search.

## Two traps at the free-boundary seams

**A BOUND ON HOW WRONG AN ESTIMATE MAY BE IS A BOUND ON AN ESTIMATE OF THAT
QUANTITY, AND SAYS NOTHING ABOUT AN ESTIMATE OF A DIFFERENT ONE.** The driver's
plasma-support loop is a fixed point over the support, so `src/meq/Run.cpp`'s own
comment is right that *"a bad estimate costs sweeps rather than correctness"* —
the next sweep re-decides from the answer just reached. That licence does not
cover a second, informal reading of the constraint that computes something
else — `max psi` over the region a limiter ENCLOSES rather than over the faces
BOUNDING it, which is `psi_ax` — and the loop then **converges**, from two
starting points a whole equilibrium apart, to one wall-hugging annulus.
`meq::limiterPolygonMaximum()` is the single implementation both call
(→ **[M-165](MEASUREMENTS.md#m-165)**, *The driver's first support freeze reads
the limiter's own functional*).

**A SENTENCE NAMING WHAT NOTHING TESTS IS A FINDING, NOT A CAVEAT.** A comment
saying *"THIS BRANCH IS EXERCISED BY NO SHIPPED FIXTURE"* is a reason to build
the fixture — the same shape as the reserved-key pairing, where a refusal only
one of two source types reached reads as accepted on both.

**AN ELEMENT-LOCAL NEWTON EVALUATES ITS POLYNOMIAL OUTSIDE ITS ELEMENT ON
PURPOSE, AND ANYTHING ADDED TO THAT POLYNOMIAL HAS TO SURVIVE IT.**
`CriticalPointFinder::rootInElement()` lets the iterate leave the reference
element by up to 2 — that is how a root near a face is found — which is
harmless while the field being rooted is a polynomial, defined everywhere. Under the conductor split the field is
`q_p + q_c`, and `q_c` is a function on the OPEN half-plane: NaN on `R = 0`, and
`meq::coilGradPsi` REFUSES `R < 0`. On a half-disc machine, whose elements reach
`R = 0` exactly, the iterate leaves the half-plane and the run dies with
*"the field point radius must not be negative"* — three frames down, naming a
radius and nothing else. **A point off the half-plane is not a point of the
machine**, so the seam returns a bool and every caller abandons rather than
carrying on with `q_p` alone, which would root a different function. The
transferable form: **a term added to an extrapolating evaluation must be defined
wherever the extrapolation goes, or the evaluation has to be able to refuse.**

**AT A SECOND SEAM THE FIRST BRANCH OF THAT RULE IS THE RIGHT ONE — THE TERM
*IS* DEFINED THERE, AND THE PARITY IS WHAT DECIDES WHICH SEAM GETS WHICH
ANSWER.** The exterior datum is assembled at
transfer-path TARGETS on `Γ`, and on a half-disc machine `Γ` is a semicircle
whose two endpoints lie exactly ON `R = 0` — so a target near an endpoint lands
either side of the axis by an amount that belongs to the path map and not to
whether the mesh is valid. Measured, `( R, z ) = ( −1.0984e-03, 3.4 )`, about 1%
of `h`. **`psi = R A_φ` is EVEN in `R`**, both factors changing sign together, so
`meq::ConductorField::psi` reflects and the point is answered exactly rather than
refused or clamped. `gradPsi`, `flux` and `poloidalField` still refuse, because
`∂_r psi` is **odd** where `psi` is even and the continuation therefore differs
in sign **between the two entries of one vector** — which is why
`CriticalPointFinder::totalFlux` above keeps its bool and `totalPotential`, the
scalar sibling, needs no guard at all. **The two seams differ by the parity of
what they evaluate, not by how carefully each was written.**

## Conductors out of the mesh: the split

`psi = psi_c + psi_p`: the conductors' own field evaluated exactly, and the
remainder solved for. `docs/conductors.rst` is the account of what MEQ does —
the derivation, what the split is exact for, the readers of the total, the
exterior coupling's two halves and their signs, filaments and the stack, the
cache — and `docs/configuration.rst`, `[conductors]`, has the keys. This section
is the maintainer's half: the stages, and the traps.

### The stages, CS-0 to CS-C

| | |
|---|---|
| **CS-0** | `tools/freegs4e-benchmark/conductor_model.py` sums freegs4e's point filaments and MEQ's uniform rectangles on DIII-D's eighteen currents, with no solver. Filament against rectangle is **6.081e-03** everywhere — **1.05×** M-111's flat 5.785e-03 — so the global irreducible error of the `freegs4e` comparison IS the conductor model. Off the conductors it is 2.315e-04, a third of that row's floor, so both rows have to be read |
| **CS-0b** | the references regenerated with `freegs4e.shaped_coil.ShapedCoil`, the same model on both sides (`race.py --shaped`): the floor falls 7.5× and still does not refine → **[M-139](MEASUREMENTS.md#m-139)** |
| **CS-1** | `meq::ConductorField` (`src/meq/ConductorField.{hpp,cpp}`), filaments first: `psi`, `gradPsi`, `flux`, `poloidalField`, `totalCurrent`, and `coincides()`/`indexAt()` for the mesh-point refusal. MFEM-free, so CI runs `tests/unit/ConductorFieldTests.cpp` |
| **CS-1b** | rectangles in the same class, `add( Coil const & )` beside `add( CurrentFilament const & )`, summed through `meq::CoilSet` with its quadrature order forwarded. `coincides()` stays filament-only, a contract: a rectangle is finite everywhere |
| **CS-2** | `GradShafranovSolver::setConductorField()` on a fixed boundary: the datum becomes `g − psi_c` (`RemainderDatumCoefficient`), the source and its Jacobian take the total through `SourceIntegrator::setConductorField()`, and the mesh-point refusal is walked at setup. Acceptance an identity, `tests/convergence/ConductorSubtraction.cpp` |
| **CS-3** | the split under the exterior DtN: `prepare()` transfers `g − psi_c`, `transmissionConstraint()` adds the subtracted conductors' moment, the estimator's `η₆` adds `q_c`, and `ConductorField::containment()` refuses a conductor not strictly inside `Γ`. `theSplitReachesTheExteriorCoupling` → **[M-143](MEASUREMENTS.md#m-143)** |
| **CS-4** | every consumer of `psi` reads the total: `meq::PotentialView`/`FluxVectorView` (`src/meq/FieldViews.hpp`), the critical-point finder, the support fill, `peakAt`, the limiter and X-point borders, the plasma-current border, the `.nc` grid, and `meq::ContourTracer` through its one seam, **[M-154](MEASUREMENTS.md#m-154)** |
| **CS-5** | the conductor quadrature against MEQ's own expensive reference, not `freegs4e`: `theConductorQuadratureIsBoundedByAnExpensiveReference` and `theSolvedSplitIsInsensitiveToTheConductorQuadrature` → **[M-149](MEASUREMENTS.md#m-149)** |
| **CS-6** | the `.nc` as the self-describing restart: every coefficient, the spaces, `content`, the conductor table and `mu0` beside the rasterization; `<stem>_psi_total.gf` under a split. `theRestartFileSaysWhatItHoldsAndWhatItIsARemainderFrom` → **[M-150](MEASUREMENTS.md#m-150)** |
| **CS-T** | `[conductors] Model` — `"meshed"` (default), `"subtracted"`, `"filament"` — and `QuadratureOrder`; the driver drops its `meq::CoilSet` under a split. `ConfigTests`' `the_conductor_model_decides_how_the_coils_enter`, and `DriverAcceptance`'s `theDriverTakesTheConductorsOutOfTheMesh` for the double count → **[M-144](MEASUREMENTS.md#m-144)**, **[M-145](MEASUREMENTS.md#m-145)** |
| **CS-M** | the mesh gets smaller: `meq --mesh-command` emits no `--coil` under a subtracting model, and `[mesh.generate] CoilSize` is refused beside one (`coil_size_is_refused_beside_a_subtracting_conductor_model`) → **[M-148](MEASUREMENTS.md#m-148)** |
| **CS-C** | `psi_c` and `q_c` on disk, `src/meq/ConductorStore.hpp`, as the `psi_coil` group of the `.nc` and `[conductors] CacheFile`; `[conductors] InterpolatedFlux` for the warm critical-point search. `ConductorStoreTests`, `theConductorCacheSurvivesAFileBitForBit`, **[M-171](MEASUREMENTS.md#m-171)** |

`[conductors] FilamentSize`, `[[coils]] FilamentsR`/`FilamentsZ` and
`[initialguess] Content` belong to CS-T and carry no label of their own
→ **[M-166](MEASUREMENTS.md#m-166)**.

### The meshed route is the split's instrument, and it stays first class

**A STANDING REQUIREMENT, AND IT OUTRANKS EVERY STAGE: MEQ MUST ALWAYS BE ABLE
TO SOLVE FINITE-SIZED COILS MESHED, AND THE SPLIT IS AN OPTION.** It is said
rather than assumed because a campaign whose whole content is "take the
conductors out of the mesh" drifts towards making the other route second class —
unexercised, then unmeasured, then broken, and nobody notices until a case
needs it. Concretely:

* `meq::CoilSet::f()` and `meq::CoilAugmentedSource` stay, stay tested, and stay
  the default for a rectangle. The split must be asked for.
* **No stage may make the meshed route pay.** `setConductorField()` is off by
  default and every shift in the tree is guarded on a null pointer, so a run
  that does not ask is bit-identical; `ConductorSubtraction`'s
  `theConductorPsiIsZeroWithoutASplit` and `theViewIsFreeWithoutConductorsAndExactWithThem`
  assert it.
* The output says which model a run used, in `conductor_model`.

**The comparison that matters is meshed against subtracted on one machine**,
because it is the only check that the split changed the representation and not
the answer: `theMeshedCoilConvergesToTheSubtractedOne` on a fixed boundary, and
`theSplitAndTheMeshedRouteAgreeUnderAnExteriorCoupling` with a plasma under the
DtN, converging to each other at 3.78.
A filament can only be subtracted, so it can never be that cross-check.

### What the split is for, and what it is not

**THE OBJECTIVE IS ACCELERATION, NOT A CHANGE OF ANSWER.** Abel: *"the objective
of the coil subtraction is to accelerate, not to give up solving for the exact
psi including the plasma effect"*. So `psi_c` is MEQ's own conductor model
evaluated exactly, not `freegs4e`'s; the agreement with `freegs4e` under
`Model = "filament"` (M-154, which reads below M-111's floor on DIII-D) follows
from both codes then resolving their own conductors exactly. The motivation,
also Abel's, is speed at `1e-3` and `1e-4` rather than only at very high
accuracy: high order should not need many elements, and graded conductor
meshes spend them.

**AND THE ROUTE ONLY HAS TO WIN ON FILAMENTS.** Abel: *"subtraction only has to
win on filaments (we will later design a better pathway algorithm. e.g. run with
coarse mesh and filaments, use that to get so close that we only need one or two
big newton iterations using meshed coils)"*. So the rectangle route's speed is
not a requirement: a rectangle's flux costs 1.88 ms per node for MAST-U's 23 at
the default `32²` rule against 2.38 µs for filaments, a factor of 694
(→ **[M-148](MEASUREMENTS.md#m-148)**), and an adaptive quadrature order worth
15× on the kernel (M-149) is recorded and not taken. CS-C's cache is what makes
a rectangle machine usable warm.

**What it does not fix is the plasma edge.** `ConstrainPaxisIp` at
`alpha_n = 1.2` makes the edge a fractional power and caps the order at
`k ≤ 1.2` whatever the conductors do, so MAST-U cannot demonstrate the split's
high-order benefit; *The plasma edge caps the order* above is the cap. Nor does
it touch the border's constraint discontinuities or the cold failures.

**Shrinking `Γ` once the conductors are out is declined** →
`CLAUDE_DECLINED.md`, *Shrinking `Γ` once the conductors are out of the mesh*.
What the split saves is the conductor elements and their grading inside `Γ`.

### Every consumer must read the total, and the views make forgetting hard

**THE REAL COST OF THE SPLIT: THE SOLVED FIELD STOPS BEING THE PHYSICAL FIELD,
AND EVERY CONSUMER THAT FORGETS IS A SILENT WRONG ANSWER.** About 68 sites
read `psi` — `src/meq/Run.cpp` 19, `GradShafranov.cpp` 40, `FluxSurfaces.cpp`
4, `Estimator.cpp` 4, `CriticalPoints.cpp` 1. A change made correctly 68 times
will not be, so one setter per consumer is the wrong shape
(→ `CLAUDE_DECLINED.md`, *A total `GridFunction` `psi_p + psi_c` for consumers to
read*, for the other wrong shape).

**`src/meq/FieldViews.hpp` IS THE ANSWER, AND WHAT MAKES FORGETTING HARD IS THE
NAMED CONSTRUCTOR.** No default constructor and no implicit conversion from a
`GridFunction`: a call site writes `PotentialView::physical( solved, conductors )`
or `PotentialView::remainder( solved )`, and the choice is made in a word where
it is made. `remainder()` is spelled out because some consumers want it (the
estimator) and so a reviewer can grep for it. **It is free when the split is
off, asserted at `0.000e+00`** against the bare `GridFunction`, so a call site
moves to a view without moving an answer. The views also absorb `GetElementTransformation( int )`'s shared
scratch once — a caller-supplied transformation where one is in hand, a
function-local `thread_local` where not.

**A RAW DOF COEFFICIENT IS NOT AN EVALUATION.** `CriticalPointFinder`'s
screening passes read dof coefficients, and a coefficient of `psi_p` plus
`psi_c` at that node is the total's only because MEQ's spaces are nodal
`GaussLobatto` — `CriticalPointFinder::nodeShift()` says so at the site. A
filament has no coefficient of the total at all. Any new raw-dof read is a
screen or a value, and the two need different arguments.

**The tracer has one seam, and the conductors come in through the
constructor.** `ContourTracer::sampleField()` is the only place `psi` and `q` are
read at a physical point, so the shift is one addition there and the four
public entry points inherit it. `ContourTracer( solver )` reads
`solver.conductorField()` itself, so `src/meq/Run.cpp` needs no edit; the
bare-field constructor cannot know, which is the only reason the tracer's
`setConductorField()` is public. Three details:

* `q_c` comes through `poloidalField()`, not `flux()`, which is NaN on `R = 0`
  by design: a half-disc machine's contour can reach the axis.
* `faceJump()` reads the remainder: `psi_c` cancels across a face exactly.
* the band datum is physical and the lift is of the remainder:
  `psi_c( x ) − psi_c( xbar )` **is** the line integral of `R q_c` along the
  path, exactly.
* and the corrector's absolute target scales by `| psi_p | + conductorScale()`
  (`max | psi_c |` over vertices), since a vacuum remainder can sit six orders
  below the physical flux and a target scaled to it stalls every point.

A conductor-blind tracer returns closed, plausible curves along which the
physical flux varies by half the level.

**THREE MORE CONSUMERS IN `GradShafranov.cpp` READ THE TOTAL:**

* **XP-3's X-point border**, `refreshXPoint()`, closing `q( x_X ) = 0` on the
  total, shifted exactly, with the Jacobian by a central difference of `q_c`, because
  `meq::ConductorField` has no second derivative.
* **the conductor filter**, `filterConductors()`, the one site the axis
  constraint's and the support seed's "not inside copper" checks go through. It
  cannot rely on `meq::Source::conductors()`, which is empty under a split
  because the driver releases its `CoilSet`, and it ignores filaments (no
  interior; excluding one's neighbourhood would need a clearance rule).
* **the plasma-current border at five sites**, `assemblePlasmaCurrent()` and its
  four derivative assemblies, adding `psi_c` from `SourceIntegrator`'s
  per-quadrature-point cache — the same points, since `sourceRule()` exists so
  the derivatives share the assembly's rule.

**CS-3's acceptance has no plasma and CS-4's driver acceptance has no X-point
border or exterior coupling**, so neither sees these borders; the cell where
they meet is the ordinary configuration. `CLAUDE.md`'s rule on composed stages is this finding
(→ **[M-148](MEASUREMENTS.md#m-148)**).

**A QUANTITY APPLIED BOTH TO A STATE AND TO A DIRECTION CANNOT CARRY A
CONSTANT.** `limiterValue()` builds the `psi_bnd` row
and `rowDot()` applies it to the back-solved directions too; adding `psi_c` to it
puts a constant into a directional derivative, so the row's residual and its
Jacobian describe different functions and Newton moves every other border while
that one stands still. Hence `limiterValue()`, the functional, and
`limiterTotal()`, the physical value (*The limiter border reads the total on
every route to the contact*, above). A residual corrected alone converges to a
wrong equilibrium, and one corrected with a broken Jacobian converges nowhere —
**two of the three part-repaired states look like progress** (M-154a).

**THE SOURCE AND ITS JACOBIAN ARE EVALUATED AT THE TOTAL FLUX**, not at
`psi_p` — `d( psi_c + psi_p )/d( psi_p ) = 1` is true of the factor and
irrelevant to the argument. **CS-2's vacuum acceptance cannot see either**, its
source being `f ≡ 0`, which returns the same number whatever flux it is handed.
Writing down what each accessor returns under the split is how such a defect
shows. `theSourceIsEvaluatedAtTheTotalFluxAndNotTheRemainder` compares
the split against a control that shifts **in the caller** — a source wrapper and
a shifted datum, no conductor field — so the control runs none of the new code,
with the control's own scale asserted non-trivial.

### The acceptances are identities, and a rate would be wrong

**CS-2: `max |psi_p| = 0.000e+00`.** A filament inside `Ω`, no plasma, its own
field as the physical datum: the remainder is identically zero and the total is
the filament's field exactly, everywhere. **It discriminates**: with
`setConductorField()` not called the same configuration converges to the
harmonic extension of `psi_c|_Γ`, 45% of the datum's scale, smooth and
plausible (`withoutTheSubtractionTheRemainderIsLargeAndPlausible`). Without that
control the identity would also be met by a solver that ignored the datum.

**CS-3 is FB-7's case turned inside out.** FB-7's conductor outside `Γ` has
continuous answer `a = 0`; CS-3's inside has `psi_p ≡ 0` and `a` equal to
`psi_c`'s own Gegenbauer trace. **It is flat in `h`, and that is the right
shape**: the remainder equation has nothing to converge, and what is left is the
twelve-mode truncation plus round-off. A rate assertion would fail on correct
code and pass on code converging from somewhere large. **The conductor's
distance from `Γ` is the experiment's precision** — the series cannot represent
what falls like `( reach/rho_Γ )^n`, so the fixture puts the conductors at 0.40
of `Γ`; at 0.73 the residual would be 15% and `psi_p` would carry the series.
**Both broken halves converge in one Newton step to a smooth field**, which is
why the gate is a comparison against the closed form → **[M-143](MEASUREMENTS.md#m-143)**.

**CS-5's reference is MEQ's own quadrature** at an order far beyond a solve's,
because the claim is about representation and the two arms must reach the same
equilibrium by construction → `CLAUDE_DECLINED.md`, *CS-5's acceptance against
`freegs4e`*.

**A cross-route fixture's worst disagreement sits a centimetre outside a
coil**, where the SUBTRACTED value is the exact one and the meshed arm resolves
a top hat cut by element interiors, so that band is excluded with the reason
written out. Print WHERE, not only HOW MUCH. And the machine-scale disagreement
on `diverted-tokamak-generated` is branch selection — the meshed arm restarted
from its own answer goes to a third equilibrium (M-132) — so a control that
fails the same way as the treatment is not evidence about it.

### The mesh-point refusal is a per-point predicate, because the class is MFEM-free

`meq::ConductorField` sits beside `meq::Coils` in the half of `src/meq` CI
builds, so it cannot take a mesh: `coincides()`/`indexAt()` are per-point and
`requireNoConductorOnAMeshPoint()` in `GradShafranov.cpp` walks every vertex and,
on a curved mesh, every node — different sets, and the nodes are where the datum
and the grid are evaluated. `aFilamentOnAMeshVertexIsRefusedAndOneNearItIsNot`
asserts it; `coincides()` itself has no caller in `src`; a point the walk cannot
see still meets `meq::filamentPsi()`'s own throw. The tolerance is about
coincidence and not conditioning: `filamentPsi()` agrees with an independent
transcription to 1.4e-12 and walking in to `k'² = 1e-300` it sits a constant
0.0397 above `−½ ln eps`, where `CurrentLoop` is NaN from `eps = 1e-9`. The
alternatives are in `CLAUDE_DECLINED.md`, *A clearance rule, a perturbed node or
a finite part for a filament on a mesh point*.

`ConductorField::flux()` divides the summed gradient once rather than summing
quotients — one division, and NaN once on the axis rather than per filament.
Commented at the site, because a later tidy would undo it.

### `[conductors] Model`, and the double count

**LEAVING `meq::CoilAugmentedSource` BESIDE `psi_c` IS THE FAILURE WITH NO
SYMPTOM.** The same amperes enter twice; the run converges, closes every border
and reports the file's own `coil_current` while carrying double. `coils.reset()`
in the driver stops it, and the control is `psi_p + 2 psi_c` rather than a
tolerance → **[M-144](MEASUREMENTS.md#m-144)**.

**Three diagnostics are about where the copper is, not how it enters `F`** — the
axis screen, `checkAxis()`'s exclusion and the axis-inside-copper warning — so
they read the machine's conductors rather than the driver's `CoilSet`, which the
split empties. `psi_c` has its own O-point in each rectangle exactly as the
meshed source does.

**`examples/coils-rectangle.toml` is the worst case for a filament model**: fixed
boundary on a mesh that is the plasma, so the output grid has nodes millimetres
from each filament (→ **[M-145](MEASUREMENTS.md#m-145)**). **And the split buys
exactly 1.00× there**: that box was never graded to its coils, so there is
nothing to remove. M-142's saving lives on a mesh built around its conductors.

**CS-M is one conditional.** `tools/mesh/halfdisc.py` takes `--coil` as
`action="append"`, so emitting none is the coil-free mesh, and the `.meq-mesh`
stamp holds the command, so flipping `Model` re-meshes. `CoilSize` beside a
subtracting model is refused rather than ignored: it grades around a `--coil`
never emitted, and it is the key a user would most easily misread. The
half-plane throw posing that first machine met is *Two traps at the
free-boundary seams*, above.

### The `.gf` cannot say it holds a remainder, so the `.nc` is the restart

`mfem::GridFunction::Save()` writes the space header and the raw coefficients,
and the loader reads the space and then the vector, so an extra line is consumed
as data: **there is no slot for "this is a difference"**. And a flag would not
be enough, because `psi_c` is recoverable from neither the mesh, the space nor
the coefficients. **A file holding a difference has to carry what it is a
difference from** — the conductor set, which is input, so an output that carries
its input carries it by construction. So the `.nc` carries both
representations, the `.gf` is a viewing artefact, and a split also writes
`<stem>_psi_total.gf`. Under a split the lossy interchange format
carries the exact physical field and the exact format a remainder, which
`tools/README.md` states because it is the opposite of what the names suggest.

**Refusing a `.gf` warm start under a split is declined** → `CLAUDE_DECLINED.md`, *Refusing a `.gf` warm start under a subtracting model*.
`src/meq/Run.cpp` warns instead, and `[initialguess] Content = "total"` lets a
warm start cross the split — without it a guess written by a meshed run arrives
one whole conductor field from where the solver believes it is.

**What the output does not carry** — the resolved configuration, and the
profile tables the configuration names — is `TODO`, *The output regenerates its
input: the resolved configuration and the profile tables*.

### `psi_c` and `q_c` on disk, and why it is a cache rather than an mgrid

The decision and the three guards are `docs/conductors.rst`, *The conductor flux
is cached at MEQ's own points*; the arguments behind them are here, and the
alternative is `CLAUDE_DECLINED.md`, *An mgrid-style interpolated grid for
`psi_c`*.

**THE CACHE HOLDS `q_c` AS WELL AS `psi_c`.** `CriticalPointFinder` tabulates
`q_c` at every flux-space node, and with `psi_c` alone cached 61% of a warm run
is `filamentGradKernel`, `ellint_rd` and `coilGradPsi` — 52 s against the
filament arm's 3 s. **A gradient is a different quantity and no `psi_c` cache
covers it.** The table is held on the
solver and handed to every finder built after the first, including the driver's
post-solve one. *A cache named after a
quantity gets tested against that quantity; profile the arm that is supposed to
be fast.*

**`q_c` AT AN ITERATE IS A SEPARATE PROBLEM WITH A SEPARATE ANSWER.** The
nodal table is a dof vector of MEQ's own flux space, so a grid function built
from it is an index map (`theConductorInterpolantIsExactAtTheNodes`,
`0.000e+00`), and rooting it takes the constraint-location leg from 9.5 s to
0.4 s. It cannot be the default: on a cold normalised solve it changes which
candidate roots are accepted, and a normalised solve selects among discrete
equilibria → **[M-171](MEASUREMENTS.md#m-171)**, and `CLAUDE_DECLINED.md`,
*`InterpolatedFlux` as the default*. *A claim about the DATA — "the cache is a dof
vector" — was silent about the CONSUMER.*

**Why the guards are three and separate**: the signature catches an edited
machine or a re-mesh, ordered so the conductors are named first; the offsets
catch a raised quadrature order, invisible to every field of the signature; and
the signature again at `prepare()` catches an adaptive cycle, which refines
without rebuilding the solver. **A stale `psi_c` is not a slow run** — it is a
plausible field of another machine added to a solve that converges at the right
rate. `CacheFile` is refused under `"meshed"`, accepted-and-ignored being the
failure this schema refuses everywhere.

**The output grid is not cached and cannot be** — the grid is not the mesh — and
at 129² it is the difference between an 8.4× and a 5.3× saving.

### `FilamentSize`, and why the default is one filament per block

One filament at MAST-U's solenoid's centre (0.012 m by 3.18 m, beside the
plasma) is a factor of 5.3 from the rectangle at the plasma, and a MAST-U
filament arm does not converge in 200 Newton steps where the meshed one takes
two.
`meq::filamentStack()` is the midpoint rule for the integral `meq::coilPsi()`
evaluates, asserted as order 2.000 over four refinements in
`theFilamentStackMovesTowardsTheRectangleItDivides` → **[M-166](MEASUREMENTS.md#m-166)**.
The acceptance is that rate because every near miss (corners, a density for a
share, a transposed index) gives a small error and none gives 2. A **length**,
not a count: MAST-U's blocks run from aspect 265 to 1. **The default stays
undivided** → `CLAUDE_DECLINED.md`, *Subdivided filaments as the default*.

**What is open is a shipped MAST-U filament case** → `TODO`, *A shipped MAST-U
filament case*.
