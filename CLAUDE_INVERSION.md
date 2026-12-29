# Solution inversion: `ψ(R, z)` to `R(Ψ, l)`, `z(Ψ, l)`

**`CLAUDE.md`'s flux-surface half.** `CLAUDE.md` is the maintainer's index;
`CLAUDE_HDGGS.md` has the discretisation and the solve this work post-processes,
and `CLAUDE_FB.md` has free boundary, which IN-5's open surfaces need.
`CLAUDE_FLOW.md` is the third campaign.

**The stage names (IN-A, IN-0 … IN-P) are the table below.**
`docs/flux_surfaces.rst`, `docs/surface_geometry.rst` and
`docs/normalised_flux.rst` are the user-facing account, derivations included;
this file is what a maintainer needs beside them. `MANTA-COUPLING.md` is the
consumer this exists for, written from MaNTA's side. `ROADMAP.md` item 10 is
where it sits.

**Measurement tables live in `MEASUREMENTS.md`** under stable `M-nn` anchors.
**Do not renumber the anchors.**

**Nothing here changes the solve.** This is post-processing, in the same way
toroidal flow — `CLAUDE_FLOW.md` — is a change to `F` alone: a new consumer of
`ψ_h` and `q_h`.

## The stages

Every one is done, and each ends at a measured number; the sections below are
what a maintainer needs about each.

| stage | what it built or answered | where it lives |
|---|---|---|
| **IN-A** | the magnetic axis and any X-point as roots of `q_h`, by Newton inside one element, audited by the winding number of `q` on the boundary | `meq::CriticalPointFinder`, `src/meq/CriticalPoints.{hpp,cpp}`; `CriticalPointConvergence` |
| **IN-0** | the predictor–corrector tracer: curvature-controlled step, cubic Hermite from `q`, `Potential::Continuous` by default (`ψ̃`, `q̃` interpolated from `ψ*`, `ψ̂`, `q*`), and the band crossed by `BandExtension::TransferLift` | `meq::ContourTracer`, `src/meq/FluxSurfaces.{hpp,cpp}`, `src/meq/ContinuousField.{hpp,cpp}`; `FluxSurfaceConvergence`, `ContinuousFieldConvergence`, `ExtractionContinuity` |
| **IN-1** | a closed contour by poloidal angle, with the metric pointwise from `q` and the differenced metric kept as the live control | `ContourTracer::fitByAngle()`, `meq::AngleParametrisation`; `FluxSurfaceConvergence` |
| **IN-2** | flux-surface averages as one primitive over a callable integrand — `V′`, `⟨R⁻²⟩`, the safety factor — against a converged reference on the exact field | `meq::surfaceAverages()`, `src/meq/SurfaceAverage.{hpp,cpp}`; `SurfaceAverageConvergence`, `tests/analytic/FluxSurfaceReference.hpp` |
| **IN-3** | `R` and `z` as Zernike expansions on `ρ = √Ψ_N`, fitted to traced points, with the axis-shape relabelling | `meq::SurfaceFit`, `meq::relabelByAxisShape()`, `src/meq/{SurfaceFit,Zernike}.{hpp,cpp}`; `SurfaceFitConvergence`, `ZernikeTests` |
| **IN-4** | the gauge-free fit: each disc node lands on its surface and the angle is solved for, with no element in `ψ` | `meq::gaugeFreeFit()`, `meq::SurfaceGauge`; `SurfaceFitConvergence` |
| **IN-5** | open surfaces: traced both ways from a seed and fitted as Chebyshev series in normalised arc length | `ContourTracer::traceOpen()`, `meq::fitOpenSurface()`; `OpenSurfaces`. The traced extraction of a mirror's field lines is built on them (`ContourTracer::setAxialWindow()`, `meq::extractMirrorGeometry()`; `PYTHON-PLAN.md`, PY-5, `MirrorGeometry`), the cross-check of the band the run serves (`INVERSE-EQUILIBRIUM-PLAN.md`) |
| **IN-6** | the `(Ψ, θ)` file `<stem>_surfaces.nc` and the per-`ψ` cache | `meq::FluxSurfaceFamily`, `meq::GeometryCache`, `meq::extractFluxSurfaces()`, `meq::FluxGridWriter`, `[output] FluxSurfaces`; `FluxFamilyTests`, `FluxGridConvergence`, `DriverAcceptance::theDriverWritesTheFluxSurfaceGrid` |
| **IN-P** | the chain timed, stage by stage; not a ctest | `tests/performance/InversionScaling.cpp`, `inversion-scan.sh` |

## Solution inversion

**The inversion takes `ψ(R, z)` to `R(Ψ, l)`, `z(Ψ, l)`**, which is what
`MANTA-COUPLING.md` needs, what the driver's `(Ψ, θ)` grid is, and what
`ROADMAP.md` item 10 is. This section is only what a reader of the code needs.

**`q` IS THE ASSET.** The band continuation of `ψ` uses it, the band
continuation of `B` uses it, and so does the inversion: a
critical point is a root of `q_h = 0`, which is a **solved** field converging at
the potential's own order, not a derivative of one converging an order down.
Compare CEDRES++, which records as an open problem that in P1 continuous
Galerkin the axis and the X-point are confined to mesh vertices, and TokaMaker,
which notes for Lagrange order ≥ 2 that saddles "can exist anywhere within the
mesh". MEQ resolves both sub-element by root finding.

**Two holes in the literature that this fills.** No paper treats iso-contouring a field whose gradient is an
independently solved unknown at the same order — the nearest is the
gradient-augmented level set (Nave, Rosales & Seibold,
`10.1016/j.jcp.2010.01.029`), where the gradient is advected rather than
co-solved, so the Hermite-from-`q` is well founded by analogy and is not
something MEQ can cite as done. And nobody extracts flux surfaces from a `P_k`
finite-element `ψ` and demonstrates that `q(ψ)` and the averages converge at
`k+1`: CHEASE bisects its element cubic and keeps the element order in the
quadrature, ECOM is fully spectral and cannot take an X-point, and this is
between them.

The headers of `src/meq/CriticalPoints.hpp` (IN-A), `src/meq/Zernike.hpp` (the
basis IN-3 fits in) and the stages' other files carry the long-form reasoning;
what is below is what a maintainer needs to not misread them.

### IN-A: the axis as a root of `q`, and a degree is never a count

**Measured against the analytic Solov'ev axis**, `CriticalPointConvergence.cpp`,
`k = 1, 2, 3` over `n = 4, 8, 16, 32`, the located axis converges against design
orders of 2, 3 and 4 — clearing `k+1` itself rather than `k+1`
less slack. **The per-pair rate is not a rate here** and the test says so: the
error is *pointwise*, so it oscillates as the axis moves within its element —
4.17 / 1.54 / 1.31 at `k = 1` — and the two-tier assertion pattern
`ExtensionConvergence` needs for the same reason is what this uses.

**The sharpest assertion in the stage**: the ratio of the
position error to `|q_h − q|` evaluated at the *exact* axis is **0.77 to 3.37**,
against **0.77 to 3.27** predicted by linearising `q` about its root. That is a
direct statement that the root finder adds nothing to the error of the field it
is rooting — the same shape as `CLAUDE_HDGGS.md`'s *A wrong Jacobian is
invisible to a convergence table*, from the other side.

**A DEGREE IS A SUM OF INDICES AND NEVER A COUNT, and the suite demonstrates it
rather than asserting it.** `audit()` walks the mesh boundary and accumulates
the turning of `q`, which by the Poincaré index theorem is the sum of the
indices of the interior zeros — `+1` for either extremum, `−1` for a saddle. A
box drawn round `iterExample2`'s axis *and* its X-point therefore reads
**winding 0 with two critical points inside**, the saddle located to **4.5e-6**
of the published X-point. Anything that reads a zero degree as "there is nothing
here" is wrong, and `theWindingNumberIsASumOfIndicesAndNotACount` is the live
demonstration.

**The Poincaré–Hopf hypothesis is transversality of `q·n`, NOT that the boundary
is a level set**, and the two boxes in the suite are the two cases. On the
standard benchmark rectangle — which is a level set of nothing — `q·n` keeps one
sign the whole way round at `min |q·n|/|q| = 0.15`, so `winding == χ == 1` **is**
a theorem there. On a box reaching past the X-point it reads **0.00** with a
sign change, and the degree is 0 against `χ = 1` with no contradiction whatever.
`IndexAudit::transverse` records which situation the caller is in, so the
comparison is not read as a theorem where it is a coincidence.

**AND A DISCONTINUOUS `q_h` CAN CARRY BOUNDARY DEGREE 1 WITH NO ZERO IN ANY
ELEMENT.** At `h = 0.4, k = 1` the audit reads 1 and an element-by-element
search finds nothing: each element's polynomial puts its zero just inside a
neighbour's territory, and with a face jump of `O(h^{k+1})` against an element of
size `h` there is a window where the zero belongs to neither. **Poincaré–Hopf is
a theorem about continuous fields**, and this is the DG jump meeting it head on.
The window closes with refinement, so it is a property of `h` rather than a
defect — and the test pins it to that one coarse mesh, so a *finer* mesh losing
the axis fails rather than passing quietly. The practical rule: where the audit
and the search disagree, **believe the audit**.

**`CriticalPoint::overshoot` is the same phenomenon at the level of one root**,
and refusing it outright does not work: at `k = 1, n = 4`, where the axis sits
beside the mesh line `z = 0`, the two candidates are 6.6e-4 and 8.9e-2 outside
their own elements and **with no allowance at all the axis is not found**.
`setContainment()` is in *reference*-element units on purpose, so the allowance
shrinks with the mesh exactly as the ambiguity it covers does. **It is not a
tuning parameter**: swept over 0.001, 0.01, 0.05, 0.10 and
0.20 across the whole `k × n` benchmark the located axis is identical to every
digit printed.

### `CriticalPointFinder`'s axis and `GradShafranovSolver::psiAxis()` are THE SAME POINT

`AxisConstraint::LocatedAxis` makes them one quantity: `ψ_ax` is constrained at
a zero of `q_h`, which is what this class finds. A solve and a search may still
land on the two sides of a face and differ by the `O(h^{k+1})` jump in `q_h`
across it, so expect agreement at the field's own order rather than the last bit.
Under `GradShafranovSolver::setContinuousAxis()` the solve's axis is a root of
`q̃_h + q_c` instead, and `meq::solvedAxis()` and the driver's `checkAxis()`
root `continuousAxisFlux()` so that they read the same point; the value the
check prints stays `ψ_h`'s there, which differs from `ψ_ax = ψ̃_h( x* )` at
`O(h^{k+1})`. The reasoning and the measurements are `CLAUDE_HDGGS.md`, *The
located axis on the continuous pair*.

**The family's `ψ_ax` is the same point; its value is the solve's where the
solve has one, and the rooted field's otherwise** (`meq::labelledAxis()`).
Where `ψ_ax` is an unknown of the solve — a normalised source — the family is
labelled by it, so that `Ψ_N` *is* the source's `Ψ`: the q-driven loop's fixed
point is its answer only then (`SafetyFactorSolver`'s
`theReferenceIsAFixedPointOfItsOwnTarget` and
`theOuterResidualsConditioningAtTheAnswer` fail by 1.5e-7 and 1.8e-6 on any
other label), and a profile read against the source's `Ψ` pairs with the
averages at the same label. With no such unknown the label is the tracer's
own potential at the finder's point — `ψ̃` by default — because the levels
are in that potential; `∇ψ` vanishes there, so where on the point the value
is read costs second order. Two measurements decided the second half
(→ **[M-371](MEASUREMENTS.md#m-371)**). **Accuracy**: the finder's `ψ_h`
there carries the discretisation's error at the axis (`ψ̃ − ψ_h` is 2.2e-5 to
1.4e-6 of the span, `k = 2`, `n` = 12 to 32), which enters every inner
surface's `Ψ_N` divided by `Ψ_N`; against a fine reference the family on
`ψ̃`'s label is the closer at every mesh and degree tried, 6× at `n = 8` and
32. **In single precision**, with the element-local recovery refined, MEQ's
default (CLAUDE_DEVICE.md, *The element-local recovery and `Reconstruct()` are
refined*), `ψ_h` is at the trace's round-off level: between neighbouring states
the finder's family moves 4.4e-6 – 9.6e-6 and `ψ̃`'s at the axis 8.4e-6 –
4.3e-5, `ψ̃` being the noisier potential at the axis
(→ **[M-387](MEASUREMENTS.md#m-387)**). The label stays `ψ̃`'s, on
the accuracy half, which single does not change.

**Under `AxisConstraint::NodalMaximum` — the control — they are different and
must not be reconciled.** `ψ_ax` is then *the largest nodal value*, which makes
the border row exactly `−e_j`; IN-A's axis is *the point where `q_h` vanishes*.
They differ by `O(h)` in position and `O(h²)` in value, **both independent of
`k`**, so on a refined high-order mesh the two readings *separate* rather than
converge: measured on the finest Solov'ev mesh the gap is **202×** `ψ_h`'s own L2
error at `k = 2` and **4204×** at `k = 3`.

**NOTHING IN *THE LARGEST NODAL VALUE OF `ψ_h`* SAYS THAT VALUE IS A MAGNETIC
AXIS**, which matters most on the free-boundary path (`CLAUDE_FB.md`, *`ψ_ax`
was the weak point of the whole free-boundary path*), so a check exists.
`meq::CriticalPointFinder::checkAxis()` sweeps for
zeros of `q_h`, picks the O-point of the sense **the sign of the span dictates**
— which is `NormalisedSource::insidePlasma()`'s own test, and is how it avoids
`AxisSense::Either`'s refusal without guessing — and reports the **normalised
flux `Ψ` at the located axis**, which must be 1 by definition. The driver runs it
after every converged normalised solve, prints one line, and **warns** on
disagreement; `axis_normalised_flux`, `axis_r` and `axis_z` go into the `.nc`
beside `psi_axis`, because that is the interchange format and a consumer reading
`psi_axis` has nothing else to judge it by.

**Three design decisions in it are worth not undoing.** It uses `sweep()` and not
`tryFindAxis()`, because the latter seeds from the extreme nodal value — the
quantity under suspicion — and refuses outright where more than one extremum is
reachable, which the axis ridge guarantees. The test is **one-sided**: a
polynomial's peak over a closed element is ≥ its largest nodal value, so a
healthy field reads 1 **from above** and only the low side can indicate a defect.
And **the largest `Ψ` among the extrema wins**, so a spurious O-point costs a
missed detection and never a false alarm — which is the safe direction for a
warning and is the honest answer to the axis ridge, where the flux mass
`(R q, v)` degenerates and `sweep()` returns dozens of degenerate criticals.

Through the driver, `rotating-normalised.toml` reads **1.0003** at 768 elements
and **1.0000** at 12,288 — the `O(h²)`-in-value gap of the paragraph above,
measured. It costs 0.041 s and 0.214 s against solves of 1.0 s and 36 s.

**`findAxis()` seeds from BOTH nodal extremes, because the axis's sense
follows the sign of `F`.** MEQ's `ψ` is not sign-normalised across sources:
the Solov'ev fixtures have `F` single-signed **negative**, so `ψ` is a
*subsolution*, its maximum is on `Γ`, and **the magnetic axis is an interior
MINIMUM** (Hessian determinant +0.693, trace +2.121 on `nstx`). With `F` positive
— the high-beta source — it is a maximum. So "seed from the largest nodal value"
is right for one sign of `F` and finds **a corner of the benchmark rectangle**
for the other. `AxisSense` is there for a caller who knows which they want, and
`findAxis()` refuses rather than guesses when both are present.

**Two rings of face neighbours, not one, and that is a measurement.** Where the
critical point sits on a mesh line the extreme nodal value is the shared vertex,
and which element is credited with it is decided by an L2 jump of 1e-8: on
`iterExample2` at `k = 2, n = 24` the minimum nodal value is in element 694 and
the root is in element **696**, which is not a face neighbour of it. The seeded
path is a fast path only — where it does not produce exactly one interior
extremum the search spends a full `sweep()`, so **the answer is not allowed to
depend on the seed**.

**Handing it the raw flux block instead of `flux()` is the failure to watch
for.** The raw block holds `−q`; in even dimension `index(−v) = index(v)`, so
every winding number is unchanged and **every Maximum silently becomes a
Minimum**. The audit still passes. `sweep()` is seeded Newton and is **not
exhaustive** — the certified subdivision, a barycentric Bernstein basis with
Reuter et al.'s convex-hull test, is deliberately not built, because IN-A's acceptance needs the axis and the audit
and neither needs exhaustiveness.

### Driving by `q( ψ )`: the knots, the rows and the Gauss-Newton that solves them

**`ROADMAP.md` item 10.** Every source in this tree takes the toroidal field as
input and reports `q` as an output; a transport code hands an equilibrium code
the other way round. `src/meq/SafetyFactor.{hpp,cpp}` holds the representation
and the rows and `src/meq/SafetyFactorSolve.{hpp,cpp}` the least squares —
**both MFEM-free, so CI gates them** — and `src/meq/SafetyFactorTangent.{hpp,cpp}`
the equilibrium solved at a spline and its exact tangent.

**THE ALGEBRA IS A DIVISION AND THE DIFFICULTY IS ALL GEOMETRY.**
`q = V′ g ⟨R⁻²⟩/4π²`, so `g = 4π² q/( V′ ⟨R⁻²⟩ )` — one division per surface at
fixed geometry. What makes it a solver is that `V′` and `⟨R⁻²⟩` are functionals
of the solution. **The round trip closes**: from a `g` 40% too large everywhere,
5 Gauss-Newton iterations and 6 equilibria recover the closed form at the knots
to 1.2e-14 in double (`SafetyFactorSolver`).

**THE TWO NORMALISED FLUXES RUN IN OPPOSITE DIRECTIONS**, and this is the trap
the whole file is arranged around. `FluxSurfaceFamily`'s `Ψ_N` is **zero** on the
axis; `NormalisedSource`'s `Ψ` is **one** there. So `Ψ = 1 − Ψ_N` and
`d/dΨ = −d/dΨ_N`, and a `gg′` differentiated against the family's label and
handed to the source without the sign **does not fail** — it converges, at full
order, to an equilibrium with its **shear reversed**, which is a configuration a
real machine can have. Pinned on exactly linear data, where it is an equality.

**A DAMPED PICARD CANNOT DO THIS AND THAT IS A THEOREM RATHER THAN A
MEASUREMENT.** The relaxed iteration has derivative `1 + ω( G′ − 1 )` at the
fixed point, which for `G′ > 1` exceeds one for **every** `ω > 0`:
under-relaxation stabilises a map that oscillates and can do nothing for one
that runs away. Measured, the damped loop walks the error 0.362 → **0.019** and
straight back up to 0.50, **the step never shrinking — including where the error
passes through zero**. It does not stall at the fixed point, it crosses it.

**`g²` IS CARRIED AT KNOTS THAT FOLLOW THE MESH, AND THE DELIVERED `q`
CONVERGES TO THE REQUESTED ONE.** `meq::ToroidalFieldSpline` holds `g²`'s
values at the knots — about two flux surfaces per element across the minor
radius (`meq::toroidalKnotCount()`), uniform in `ρ`, the innermost and
outermost one knot spacing from the axis and the edge (`meq::toroidalKnotCut()`)
— as a not-a-knot cubic in the source's `Ψ`. **In `Ψ`, not `ρ`**: a spline in
`ρ` makes `gg′` carry `1/ρ` on the axis. Outside the knots `g²` is the end
cubic continued and the request is not imposed, a layer one knot spacing wide
that shrinks with `h`. Along the diagonal — `h` halved, the knots following —
the delivered `g²` converges to the closed form its target was measured from at
`k + 1`; a fixed-degree fit meets it only to the fit's floor, flat in `h`
(→ **[M-393](MEASUREMENTS.md#m-393)**, **[M-361](MEASUREMENTS.md#m-361)**,
`QDrivenConsistency`). The rule is measured at `k = 2` and 3; above, the cubic's
`Δ⁴` would cap the rate, so the count grows faster there, unmeasured.

**THE SYSTEM IS `q` AT EVERY KNOT AND ONE PIN, AND NO CONDITION GIVES WAY**
(`meq::SafetyFactorSystem`). `r_i = q_i/q*_i − 1`, `q_i = (V′⟨R⁻²⟩/4π²)_i
√u_i`, plus the pin's row: `m + 1` rows in `m` unknowns. The `q` rows alone are
nearly singular along the scale family — the near-null vector moves `ψ_ax` by
0.49 of `g²`, the continuum's ½ — and each pin's row closes it
(→ **[M-396](MEASUREMENTS.md#m-396)**, `SafetyFactorScale`).
`meq::solveLeastSquares` meets the pin **exactly** and the `q` rows in least
squares within each level of the scale's coordinate `Σ ln u_j`, so every pin
picks from one curve of answers and the pins compose (`QDrivenScalePin`).
**Weighted into the least squares instead, a pin trades against the misfit,
differently for each** — answers 1.5e-6 of `ψ` apart on an inconsistent
target — and **a square system with one more value at the edge, held by the
pin, is ill-conditioned**: the edge layer, which `q` does not see, takes the
scale family's place, a 1.3e-3 `q` residual moves `g²` 5.5%, and Newton crawls
(→ **[M-392](MEASUREMENTS.md#m-392)**).

**THE JACOBIAN IS THE LINEARISED SOLVE'S EXACT TANGENT, NOT A DIFFERENCE OF
SOLVES** (`meq::SafetyFactorEquilibrium`, `SafetyFactorTangent.hpp`). Knot
`j`'s column: `dR/du_j` along the knot's cardinal `gg′`
(`NormalisedMHDSource::ggPrimeDerivative()`), one back-solve at the retained,
bordered linearisation, then `ψ*`, `q*` and `ψ̂` of the tangent
(`reconstructFields()`), and their continuous pair `( δψ̃, δq̃ )` — `ψ̃`
being linear in the state, the solver's kept interpolant
(`continuousInterpolant()`) applied once per tangent.

**THE EXTRACTION IS DIFFERENTIATED, NOT DIFFERENCED** (`SafetyFactorShape.cpp`).
The quadrature as implemented is `(1/N) Σ_j a_j/(|u_j·Q| R_j²)` over the rays
about the located axis. Each node's change comes from its ray root
`ψ̃(O + a u) = c`, which the label (`ψ_ax`, `ψ_bnd`), `δψ̃` and the origin
move, and from the metric `u·Q` at the moved node (`δq̃`, `∇q̃`). The ray
origin moves by the axis root's own derivative, `−(dq_h/dx)⁻¹ δq_h` in its
element. Each interior node's values are gathered from its element's
polynomial by `meq::LinearBlocks`, on the device under one, and a band node's
are sampled and differenced. It is the central difference of the extraction
to 2e-10 to 6e-9 of its size at the difference's best step, and that
difference at its default step, 1e-5, is 1.2e-7 to 7e-7 away. So the shape
derivative is the more accurate, and costs one extraction in place of `2m`
(→ **[M-408](MEASUREMENTS.md#m-408)**). `Options::differenced` keeps the
differenced extraction as its test. In single it carries no differencing
noise, and its gap from double's is `ε/Ψ_N` of the innermost surface times 2 to 9: the
label's cancellation near the axis. Held fixed, the origin misses the
extraction's dependence on where its rays start, 1e-5 to 4e-5 of the Jacobian
and a contraction of 1e-3 a step; re-located on each perturbed field, it can
take the other element's root where the axis sits on a face and difference the
jump, a contraction of 0.1 a step on `examples/q-driven.toml`. Moved, the
columns are re-solved differences to 1.2e-7 and the loop is quadratic
(→ **[M-391](MEASUREMENTS.md#m-391)**, `SafetyFactorSolver`). The pin rows
are linearised as the quadratures they are read with — the current through
the bordered current solve's own row and corner, the flux through
`assembleSourceDerivative()` — to 2e-8 and 8e-8 of re-solved differences.

**GAUSS-NEWTON BY QR WITH AN ARMIJO SEARCH, NOT KINSOL**
(`SafetyFactorSolve.hpp`). The system is overdetermined, so KINSOL's square
Newton does not apply. The step is a column-pivoting Householder QR —
**never the normal equations**, which would square a conditioning that is
already the problem's weakest number. A trial is accepted on a sufficient
decrease of the merit relative to the linear model's prediction. **The merit
is the part of the residual the step can remove**: the rows projected on
`range( J Z )` at the iterate, plus the weighted pin row. It is not `‖r‖²`.
Against `‖r‖²` the search would ask for what only a zero misfit gives. And
since the answer is least squares within a level set of `Σ ln g²`, not the
minimum of `‖r‖²` on the pin's surface, a right step near it can raise `‖r‖²`
to first order. On `QDrivenConsistency`'s limited box that stalled the loop at
a removable 1e-7 to 3e-6 for three of four `gg′` perturbed by 1e-14 to 1e-13
(→ **[M-407](MEASUREMENTS.md#m-407)**). **A refused trial is a rejected step**: a solve that does not
converge, a family that cannot be traced, or a spline with `g² ≤ 0` anywhere on
[0, 1] — which is refused without a solve — has no value to compare. Nothing
in the loop throws for a reason it can meet; a throw from a callback ends the
loop and is reported.

**CONVERGED MEANS THE REMOVABLE RESIDUAL REACHED max( TOLERANCE, FLOOR ),
ROW BY ROW.** In least squares the residual does not go to zero; what a step
can remove, `J dx`, does. Each row's floor is the solve's accuracy carried
through the averages — `8 ε_solve` on a `q` row, `4 ε_solve` on a flux or
current pin, nothing on R0B0's — plus `‖J_i‖ ε ‖x‖`; the tolerance is 1e-9.
**Not lower**: on an inconsistent target the removable residual stalls near
it — 3e-10 to 9e-10 on `QDrivenScalePin`'s, whose misfit is 3.6e-4 — because
the Jacobian's own error, projected through a conditioning near 1e-5, moves
`J dx` by that much; the floor model does not carry that term.
**And the floor is measured where it governs** (→
**[M-363](MEASUREMENTS.md#m-363)**): the first time the removable residual
comes within ten floors, and at a stall above them, the point is evaluated
again from two other warm starts and four standard deviations of each row's
spread become its floor if larger.

**EVERY SOLVE IS WARM-STARTED EXPLICITLY.**
`GradShafranovSolver::solve()` re-seeds from the stored initial guess, not the
last answer: on `examples/q-driven.toml` re-seeding costs the loop 4 inner
iterations on every one of its 27 solves, differencing columns 1e-4 away
included, 110 in all; handed the last state by `setInitialState()`, 88
(→ **[M-395](MEASUREMENTS.md#m-395)**). `meq::SafetyFactorEquilibrium` does
that on every evaluation.

**ON `ψ̃` AND `q̃`, BECAUSE THE MAP MUST BE SMOOTH IN THE FIELD.** `ψ*` and
`q*` jump across every element face, so a family traced on them jumps as a
node changes element (→ **[M-308b](MEASUREMENTS.md#m-308b)**,
**[M-364](MEASUREMENTS.md#m-364)**); the loop, `_surfaces.nc` and the session
(`Run::resolve()`, `manta/*`) extract on the continuous pair
(`src/meq/ContinuousField.hpp`), which is linear in the state,
so a tangent's fields are the tangent's own
(→ **[M-365](MEASUREMENTS.md#m-365)**, **[M-367](MEASUREMENTS.md#m-367)**).

**AND IT REACHES THE SOLVE FROM A FILE**, as `[source] SafetyFactorFile` with
one scale pin beside it; `SafetyFactorDegree` is refused by name.
`examples/q-driven.toml` is the worked example, its target
`examples/q-driven-q.dat` the `q` of the closed form `g = 2.20 + 0.55Ψ` on that
box and mesh **at the example's own knots** and three labels between each pair
(`QRefiningStudy`'s `writeTheExampleTarget`), so the closed form meets every
row and `DriverAcceptance::theDriverSolvesForTheToroidalField` recovers it to
1e-7. A target measured at other labels is met only to its own interpolation
error, which a round trip would then read. **The table must be rewritten when
the example's mesh or degree changes**, since the knots follow them; tests
measure their targets at the knots `meq::Run::safetyFactorKnots()` reports
(`tests/convergence/QDrivenTarget.hpp`).

**AND THE SOLVER IS LEFT HOLDING THE ANSWER.** The loop's last evaluation may
be a rejected trial or a noise measurement's, and every output reads the
solver, so the driver evaluates the answer once more before writing.

**THE `.nc` CARRIES THE ANSWER**, as `toroidal_field_driven`,
`g_squared_knots`, `g_squared`, `toroidal_loop_misfit` and
`safety_factor_target`; a restart opens the loop at that `g²` read at its own
knots. On this route `g` is what the run **found**, so there is no
`GGPrimeFile` beside the output for a consumer to look it up in.

**AND THE SCALE IS NOT DETERMINED BY q, p AND THE BOUNDARY, SO A RUN NAMES
EXACTLY ONE SCALAR THAT IS.** Fixed-boundary equilibria with the same `p(Ψ_N)`
and `q(Ψ_N)` form a one-parameter family in the torus as in the cylinder —
VMEC's `PHIEDGE` is the same fact (→ **[M-353](MEASUREMENTS.md#m-353)**). So
`[source]` takes **exactly one** of `R0B0` (`g²` continued to the boundary),
`ToroidalFlux` (the delivered `∫g/R dA`) and `PlasmaCurrent` (`μ₀ I_p`), and
refuses none or two (`meq::ScalePin`). `ToroidalFieldGuess` and `PsiAxis` stay
starting values. **The flux pin holds the delivered flux**, the equilibrium's
own `∫_plasma g/R dA` and not `2π(ψ_ax − ψ_bnd)∫q dΨ` of the target, which
differ by 3.5% on `fixed-d-tcv` (→ **[M-362](MEASUREMENTS.md#m-362)**); **the
current pin is a row too and the profile scale stays one**: a current border
rescales `p′` and `gg′` together and returns a pressure nobody gave
(→ **[M-356](MEASUREMENTS.md#m-356)**). Of the three, the current closes the
scale weakest and the flux strongest, within a factor of ten either way
(M-396).

**A CURVED BOUNDARY'S FAMILY IS TRACED THROUGH THE BAND, AND THE LOOP'S HAS TO
BE TOO**, perturbed families included: `Ω_h` is inscribed in `Γ`, so the outer
surfaces lie partly outside the mesh, and traced without the transfer lift
every evaluation is refused (M-353). `QDrivenCurvedBoundary` is the round trip
on a Miller boundary.

**WHAT IS OPEN.** The inner bordered Newton stalls on a sharp `gg′` near the
axis that continuation reaches (`InnerSolveStall`, red, `TODO`); the misfit at
the knots does not fall monotonically on the box, the innermost knot sitting
on a surface about one element across at every level (`TODO`).

**ON A FREE EDGE `ψ_bnd` IS A BORDER OF THE TANGENT, AND THE LABEL MOVES WITH
IT.** `linearise()` carries `ψ_bnd` (limiter point, contact or X-point), the
X-point's `(R_X, z_X)` and the exterior modes as the bordered Newton's own
blocks, factorised by the Schur complement; the extraction is labelled
`ψ_bnd + s δψ_bnd` and reads the total field where conductors are subtracted.
On an unconfined limited and diverted box the borders are re-solved
differences to 1e-13 and the q columns to 1e-7 where the re-solved reference is
differentiable — it is not within 2e-5 of an axis-element switch
(→ **[M-401](MEASUREMENTS.md#m-401)**, `QDrivenFreeEdge`). The flux pin is
refused there, its integrand `g(0) ≠ 0` jumping at an edge that moves; a
confined limited machine is not driven (`TODO`, *The q-driven loop on a
confined limited machine*).

### IN-5: an open surface is not a loop, and a periodic basis cannot fit one

**`ContourTracer::traceOpen()` and `meq::fitOpenSurface()`.** Every surface
IN-0 to IN-6 handles is a loop — the tracer closes it, the disc chart labels it
by an angle about the axis, the averages integrate round it. **A level outside
`ψ_bnd` is none of those.** It runs to the wall and stops, so it has two genuine
endpoints, no period, and no enclosed area.

A fixed-boundary problem has no level outside its own boundary, so open
surfaces are a free-boundary output.

**THE TRACE IS BOTH DIRECTIONS FROM THE SEED, JOINED.** `trace()` follows one
and comes back with HALF the curve wearing the label `LeftMesh`. The second half is the same march with the tangent
negated, which is **exact** rather than approximate: the tangent is
`( −q_z, q_r )/|q|`, so one sign reverses the whole march and leaves the curve
identical. Not a second tracer over `−q`, which does the same thing at the cost
of a copy of the field and a second set of settings to keep in step.
`ContourStatus::Open` is a **success**; a level that loops comes back `TooLong`,
the closure gate being suppressed, and the caller is told to use `trace()`.

**THREE THINGS IN THE JOIN THAT ARE SILENT IF WRONG.** The reversed half's
tangents must be negated too, or the Hermite interpolation folds back at the
seam while every point sits exactly on the level set. The arc length is
re-accumulated from one endpoint rather than patched, since each half measured
its own from the shared seed and the seam would otherwise carry two origins. And
`turning` is left at **zero** rather than summed: it is the winding of a closed
curve, and on an open arc the two halves measure it from opposite orientations,
so a sum is a number with no meaning that a reader would take for one.

**THE BASIS IS CHEBYSHEV IN NORMALISED ARC LENGTH**, `t = 2s/L − 1`, and the
measurement is on an analytic fixture the tracer is pointed at directly —
`ψ = z − a( R − r₀ )²` in an H1 space of degree 2, which represents that
quadratic **exactly**, so nothing below is the discretisation:

| modes | 4 | 12 | 20 | 28 | 32 |
|---|---|---|---|---|---|
| **Chebyshev**, off-sample | 3.31e-02 | 3.01e-04 | 6.97e-06 | 1.28e-07 | **6.24e-08** |
| **periodic control** | 2.41e-01 | 3.02e-01 | 3.07e-01 | 3.11e-01 | **3.12e-01** |

**5.3e+05 against 0.77**, and the control gets *worse*. Measured at 401 points
the fit never saw, against the closed form — a residual at its own samples is
what a least squares minimises and would flatter both columns.

**THE RATIO IS WHAT SAYS GEOMETRIC, NOT THE TOTAL.** The steps are equal and
**additive**, so a geometric `C q^m` holds its ratio while an algebraic `C m^-p`
gives `(16/12)^p`, `(20/16)^p`, `(24/20)^p` — falling, because the multiplier
falls. Measured, flat at **6.37 to 6.43**. It floors at 6e-08, which is the
traced points' own 1.6e-10 through a least squares of 32 columns, and the
assertion stops before it.

**AND THE CONTROL FAILING IS THE POINT RATHER THAN THE CHEBYSHEV SUCCEEDING.** A
periodic basis forces `R( −1 ) = R( +1 )` on a curve whose ends are 0.8 m apart,
so it is **inadmissible** rather than merely worse; given more modes it fits the
samples better while the periodicity pushes the curve further from the truth
between them. Same mode count, same decomposition, same distance measure — the
two differ in their basis and in nothing else.

There are no averages over an open surface and the tracer is not X-point
aware, both deliberately:
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Open-surface averages and an X-point-aware tracer*

### The disc basis, and why `ρ = √Ψ_N` rather than `Ψ_N`

`src/meq/Zernike.{hpp,cpp}` is the basis `IN-3` fits in. It is **MFEM-free** —
plain doubles, like `Profiles` and `Source` — so CI can build and test it
without the MFEM branch it cannot obtain.

**The index constraint is the entire point.** `l − |m|` even and `l ≥ |m|` is
exactly what excludes `ρ² cos θ` and friends, which are not smooth at the
origin; what survives is that **every admissible mode is a bivariate polynomial
in `(x, y)`**, so the centre of the disc — the magnetic axis — is an ordinary
interior point and needs no special case. That is a better argument for the
basis than "DESC does it".

**GETTING THE RADIAL COORDINATE WRONG IS SILENT.** `ψ` has a quadratic maximum
at the axis, so `Ψ_N` behaves like (distance)² there and the geometry is smooth
in the *distance*: parametrise by `Ψ_N` directly and every basis converges
algebraically against a square-root branch point, worst near the axis, **with
nothing in a convergence table to say why**. Same species as `CLAUDE_HDGGS.md`'s
*A wrong Jacobian is invisible to a convergence table*. `radiusFromNormalisedFlux()` and
`fluxDerivativeFromRadial()` exist so the `1/(2ρ)` chain factor is not written
by hand at each call site, because that factor is the thing that gets dropped.

**The radial polynomial is a Jacobi polynomial under a change of variable**, so
`Zernike.cpp` calls `boost::math::jacobi()` rather than carrying a recurrence,
and **the explicit factorial sum every reference prints is not used at all**:
its terms are binomial-sized while its answer is `O(1)` — the largest is about
1e10 at `l = 30` — so it costs about `log₁₀(largest term)` digits to
cancellation. Measured at `ρ = 0.83` it disagrees with the Jacobi route by
**4.5e-8 at `l = 30` and 1.3e-4 at `l = 40`**, and it is kept in the tests as a
*control* rather than as an implementation. A flux-surface fit wanting twenty or
thirty modes would be reading noise. `find_package(Boost CONFIG REQUIRED)` and
`Boost::headers` are dependencies of `meq_core`; the include is confined to
the `.cpp`, so a consumer of the basis takes on nothing.

**A DERIVATIVE CHECKED AGAINST A CENTRAL DIFFERENCE IS FLOORED BY THE
INSTRUMENT, NOT BY THE DERIVATIVE.** It is tempting to expect the tolerance
to tighten once the derivative is exact. It does not: a central
difference carries its own `O(h²)` truncation, so the comparison sits at
**1.3e-07** however exact the derivative is. Richardson extrapolation,
`(4D(h/2) − D(h))/3`, reaches **1.4e-11**. **That applies wherever this suite
checks a derivative against a difference**, which is several places.

### IN-0: the tracer, and the pairing that decides whether `q`'s tangent is worth anything

`src/meq/FluxSurfaces.{hpp,cpp}` is the predictor–corrector tracer and the
poloidal-angle parametrisation; `FluxSurfaceConvergence.cpp` is the acceptance.
**Fitted path only** — the band between `Γ_h` and `Γ` is deliberately not in it,
and `sampleField()` is the single seam it will be added at.

**THE DEFAULT IS `Potential::Continuous`, A PAIR BUILT FROM THE POST-PROCESSED
ONE.** The continuous pair is `ψ̃` ∈ H¹ of degree `k+2` and `q̃` ∈ [H¹]²,
interpolated by moments from `ψ*`, `ψ̂` and `q*` (`src/meq/ContinuousField.hpp`):
`ψ*` and `q*` are broken across every face, so a family node crossing one makes
the geometry jump by the face jump (→ **[M-364](MEASUREMENTS.md#m-364)**),
which a caller differencing the geometry divides by its step; on `ψ̃`, `q̃` it
does not (`ExtractionContinuity`, with `ψ*`, `q*` as its control), and the
family stays inside `ψ*`'s own error
(→ **[M-365](MEASUREMENTS.md#m-365)**). `ψ̃` keeps `ψ*`'s `k+2` and `q̃`
keeps `q*`'s `k+1` (`ContinuousFieldConvergence`). Everything below about the
post-processed pair is why the continuous one is built from it. The construction, the kept map, the derivative and every
reader are in *The continuous pair*, below.

MEQ has two solved candidate pairs: `ψ_h` with `q_h`, both `k+1`; and
`ψ*` with `q*` from `MixedSystemForm::Reconstruct()`, where `ψ*` is `k+2`. Rooting
`ψ*` puts the traced curve `k+2` from the true one instead of `k+1` — measured
**60×, 54× and 83×** closer at `k = 1, 2, 3` on the same mesh, at *fewer*
corrector iterations per point.

**The pairing matters most for the Hermite.**
The interpolant is built on tangents from the **flux** and measured against the
level set of the **potential**, and those are the same curve only so far as the
two fields agree. `∇ψ_h/R` agrees with `q_h` only to `O(h^k)` — differentiating
an L2 potential of degree `k` loses an order while `q_h` keeps `k+1`. So down a
`Δs` sweep the `ψ_h`/`q_h` pair is fourth order **until the tangent tilt takes
over and second order afterwards**: 3.809 → 1.400 → 1.569, tilt 3.5e-5 to
7.3e-5. The `ψ*`/`q*` pair has a tilt a full order smaller, 3.1e-7 to 5.9e-7,
and holds 3.960 / 3.996 / 3.812 across the whole sweep.

**So the post-processed pairing is what makes the cubic-Hermite-from-`q` claim
true at all on this discretisation**, rather than merely making it more
accurate. The control that identifies the tilt as the cause is a third column
built on `∇ψ_h`, the *exact* tangent of the curve being measured against, which
stays fourth order in both pairings — the right tangent for the representation
error and the wrong one for the field error, which is why all three are printed.

**`∇ψ*` AND `R q*` ARE DIFFERENT OBJECTS.** The local post-processing is not
built so `∇ψ*` matches `R q*`. MFEM's own documentation is explicit: the constraint equation projects the **total** flux onto the face
restriction of an `RT_k` space, and *that* field is the source term of
Stenberg's local problem — so `∇ψ*` and `R q*` are different objects. What is
true, and measured, is that they agree an order better than the raw pair does.
A reader who expects exactness will take the measured tilt for a defect.

**THE FAILURE MODE THAT ENDS A TRACE, AND IT GETS COMMONER AS `Δs` FALLS.**
`{ψ_h = c}` is a union of per-element arcs offset by the face jump, so a point
landing within `jump/|∇ψ|` of a face is on **neither**: the Newton step computed
in element A pushes it into B, B's pushes it back, and the residual alternates
without ever meeting a tolerance tighter than the jump. The band is about 2e-5
wide on a contour of length 1.7 — rare, and *more* likely the finer the spacing,
simply because more points are placed. Left alone it ends the trace. The corrector keeps its best iterate,
accepts after four non-improving steps, refuses to travel more than one
predictor step, and reports `stalledCorrections` against `correctorTarget`.
**One endpoint accepted at the jump level poisons that segment's interpolation
error by a factor of a hundred on a coarse mesh**, so the (c) measurement
excludes those segments as well as the face-crossing ones.

**ON THE DEFAULT PAIR THE TRACED CURVE HAS KINKS, AND THEY ARE INSIDE WHAT
MEQ OWES.** `ψ̃` is continuous across faces but its gradient is not, so
`{ψ̃ = c}` is one connected curve that bends at every face it crosses, and a
`Contour`'s cubic Hermite — smooth by construction — misses the bend. At fixed
`Δs = 0.004`, `k = 2`, the representation error is 3.6e-7, 9.6e-8, 9.7e-9 at
`n` = 12, 24, 48, where on `ψ*` and `q*` it is flat at 5.4e-9 (face-crossing
segments excluded) (→ **[M-367](MEASUREMENTS.md#m-367)**). It converges
with `h` and sits inside the 1e-6 MEQ owes, so nothing is done about it; the
family's averages are taken on the ray nodes, which root `ψ̃` directly, and
the `Contour` only seeds and brackets them.

**Closure is not "machine precision", and the correct statement is geometric.**
Both the returning point and the start sit on the level set to 1e-13, but they
are separated *along* the curve by the final step's tangential offset `g_t`, and
an arc departs from its own tangent line by `κ g_t²/2`. Measured **3.573e-10
against a bound of 7.2e-10** — which is the discriminating assertion, because a
drifting tracer's normal error would grow with path length and have nothing to
do with `g_t`. The **residual** is what is flat with path length: 1.559e-13,
1.632e-13, 1.632e-13 over 1, 5 and 10 circuits. Do not compare the closure error
at 1 circuit against 10 — the step controller starts cold, so those two numbers
differ by 36× through their final steps rather than through their lengths.

**The rest, briefly.** `(c)` at fixed `Δs` is flat over a 16× change in dofs —
5.436e-09, 5.441e-09, 5.332e-09 — which is what says (b) and (c) are separated.
`(a)` against the exact contour converges at `k+1` on `Potential::Raw`. The
face-crossing jump converges at `k+2`. And the element walk —
`TransformBack`, then a breadth-first widening over face neighbours — reads
**zero** fallbacks on every trace, which matters because the fallback,
`elementAt()`, scans the whole mesh and a corrector calls for a location once
per iteration.

### The continuous pair: the moment interpolant, its kept map, its derivative and its readers

`src/meq/ContinuousField.{hpp,cpp,Device.cpp}`; the user-facing account is
`docs/continuous_pair.rst`. Read the code for the arithmetic; this section is
what the code does not say in one place.

**WHAT IT IS.** `ψ̃` ∈ H¹ of degree `k+2` and `q̃` ∈ [H¹]² of degree `k+1` on
the solve's mesh (triangles and quadrilaterals only, two dimensions, VALUE-mapped
inputs), from `ψ*` (L², degree `k+1`), `q*` (vdim 2, MEQ's sign) and `ψ̂` (the
trace). Every dof is written by one entity, in the order vertex, edge, cell,
each stage reading only what the stage before it wrote:

* **vertices** the mean over the elements meeting there of the input's corner
  value, summed serially in element order;
* **edges** the interior dofs from the `P_(p−2)` Legendre moments of a face
  value on the edge's arc parameter, the vertex dofs subtracted as known — **only
  the vertex dofs**, since the neighbouring edges' shapes vanish on this edge
  only to round-off and are being written by other threads, which made the
  answer depend on the order the edges were done in. The face value is `ψ̂` on an
  interior edge of `ψ̃` (degree `k+2` is the lowest at which an edge's `p − 1`
  free dofs carry all of `ψ̂`'s `k+1` moments, so `ψ̃`'s trace projects onto `ψ̂`
  on every interior edge), `ψ*`'s own trace on a boundary edge (and on `Γ_h`,
  where the trace unknown is a pinned zero), and the mean of the two sides'
  `q*` on an interior edge of each component of `q̃`;
* **cells** the interior dofs from the input's moments against monomials of total
  degree `p − 3` (triangles) or degree `p − 2` in each variable (quadrilaterals),
  every boundary dof known.

**WHAT KIND OF THING IT IS.** An averaging (Oswald-type) quasi-interpolant with moment dofs, not a reconstruction by local solve (that is Stenberg's post-processing, which makes `ψ*`); citations in `docs/continuous_pair.rst`.

Quadrature is Gauss of order `2p + 2` per entity, the measure the isoparametric
Jacobian's (not `R`-weighted), each moment system solved in double. The map is
unisolvent and reproduces polynomials of its degree (`theInterpolantReproducesItsDegree`),
`ψ̃`, `q̃` are continuous to round-off and `ψ̃` takes `ψ̂`'s moments
(`theFieldsAreContinuousAndTakePsihatsMoments`), `ψ̃` converges at `ψ*`'s `k+2`
and `q̃` at `q*`'s `k+1` (`theContinuousFieldsKeepTheirSourcesOrder`). `ψ*` is a
quantity of the remainder `ψ_p` under the conductor split, so `ψ̃` is too: the
readers add `ψ_c`.

**THE MAP IS KEPT.** Its coefficients belong to the spaces and the mesh, so
`ContinuousInterpolant` does the quadratures and moment solves once and stores
three stages of `LinearBlocks` (vertex, edge, cell) for `ψ̃` and for each
component of `q̃`: one block per entity, a dense row-major matrix times a
gathered column (inputs first, then outputs an earlier stage wrote), no two
blocks writing one entry. `apply()` is three gathered products per field,
`builtFor()` compares spaces, their sequences, the mesh sequence and the sizes,
and the solver rebuilds it (`continuousInterpolant()`) only when one moves.
`continuousPotential()` and `continuousFlux()` apply it to the post-processed
fields and the trace on first use and are reset by `postProcess()` and by every
solve. `buildContinuousFields()` is a one-off interpolant for a caller with no
solver. The output spaces are shared with every result, so applying again builds
no space (`spaces` is declared first and outlives the fields).

**ROUTES.** Host: `applyLinearBlocks()`, threaded; the threaded build is the
serial one to the bit (`theThreadedBuildIsTheSerialOne`), because one entity
writes each dof and the vertex means are serial. Device: `applyLinearBlocksOnDevice()`,
one thread per block, compiled without FMA contraction so that it is the host's
loop operation for operation and `debug` reproduces the host to the bit
(`theDeviceRouteIsTheHostRoute`); `Route::Automatic` takes it under any Device
that allows one and hands the result back to the host, whose raw readers (the
tracer) need it. Zeroing is through the host pointer: `out = 0.0` is
device-aware and a `GridFunction` is born `UseDevice( true )`, so under a Device
every raw host write then lands in a page MFEM believes stale
(→ **[M-382](MEASUREMENTS.md#m-382)**; → **[M-385](MEASUREMENTS.md#m-385)** for
the kept map on the device).

**THE SOLVE'S OWN PAIR.** `StateInterpolant` is the same construction on the
solve's unknown `( flux | potential | trace )`: `ψ̃_h` of degree `k+1` from
`ψ_h` and `ψ̂`, `q̃_h` of degree `k` from `q_h` = minus the flux block, every
input an index of the unknown and the sign in the columns, so it reads an
iterate where it lies. It also carries the element-wise copy of `−q̃_h` into the
solve's flux space (exact, both spanning one polynomial space per element; the
spaces are Gauss–Lobatto so a coefficient is the nodal value), the potential
block's copy into the search vector, `pointValues()` (`ψ̃`, its two partials,
`q̃`'s two components and their four partials at a point), `pointFunctional()` and
`pullBack()`, the transpose taken stage by stage in reverse over the
functional's support with ordered maps so that the row is a function of the
functional alone. It exists for `setContinuousAxis()` (`CLAUDE_HDGGS.md`, *The
located axis on the continuous pair*): the extraction's own pair is 80 to 160
times the cost per axis evaluation and its transpose would need one
reconstruction per row entry (→ **[M-419](MEASUREMENTS.md#m-419)**).

**ITS DERIVATIVE IS THE PAIR OF THE DERIVATIVE.** The map is linear and its
coefficients do not depend on the state, so a state direction `δx` gives
`( δψ*, δq*, δψ̂ ) = reconstructFields( δx )` (linear, including `τ`'s derivative
under the following `τ`) and `δψ̃`, `δq̃` are the kept interpolant applied to
them, once per direction on the same spaces; nothing is differentiated. A
direction on the unknown itself goes through `StateInterpolant::apply()`
without the reconstruction. `SafetyFactorTangent.cpp` applies it to the base and
to every knot's tangent, `SafetyFactorShape.cpp` to every direction of the shape
derivative (→ **[M-365](MEASUREMENTS.md#m-365)**, **[M-408](MEASUREMENTS.md#m-408)**).

**WHAT READS WHICH, TODAY.**

| reader | reads |
|---|---|
| the tracer and `extractFamily()`, every run's `_surfaces.nc` | `Potential::Continuous` by default: roots of `ψ̃ − c`, `q̃` for the tangent, the weight `1/(R\|q̃\|)` and the metric; `Raw` is `ψ_h` with `q_h` and `PostProcessed` is `ψ*` with `q*`; an anisotropy is refused, but for `Run::extractedMirrorGeometry()`, which traces by `q̃`'s direction and takes `B` from the samples |
| the label | the solve's `ψ_ax` with a normalised source, otherwise `ψ̃` at the located axis (`meq::labelledAxis()`) |
| the located axis | the root of the solved `q_h` by default; of `q̃_h + q_c` under `setContinuousAxis()`, off by default |
| the q-driven tangents | `continuousInterpolant().apply()` of the base and of each tangent |
| the inverse band's boundary data | `ψ̃ + ψ_c` and its exact gradient, evaluated in double from the dofs at the point (`inverseBandFlux()`, points located once by `PointLocator`) (→ **[M-589](MEASUREMENTS.md#m-589)**); under `[conductors] UpDownSymmetric` the even part of it, of `F` and of the ends about `z = 0` (`meq::upDownSymmetricProblem()`), and the band is solved on its upper half, `Z = 0` and `R_σ = 0` at `σ = 0`, its answer kept over the whole of `σ` with the lower half the upper's image to the bit (→ **[M-788](MEASUREMENTS.md#m-788)**) |
| the band's `B`, throat ratios, status and `dR/dV`'s normal part | **a Chebyshev fit along the line to `\|q̃\|`**, `ψ_c`'s field added back, read at 128 Gauss points a line (`FitRule`, `InverseBandFamily.cpp`; `options.field` in `Run::Impl::bandFamily()`), at one degree for the family, derived from the first state's noise and frozen with the session's decisions; even off a band solved on its upper half; on each half of the line, meeting at the midplane, under a closure's tables (`BandFamilyOptions::midplaneCorner`, → **[M-804](MEASUREMENTS.md#m-804)**). `q̃` point by point is C⁰ and makes wells no deeper than the mesh's error, which GFFP's bounce average refuses (→ **[M-787](MEASUREMENTS.md#m-787)**). Not the band's map, whose `ψ`-derivatives amplify the data's round-off by about `N²` (→ **[M-585](MEASUREMENTS.md#m-585)**, **[M-591](MEASUREMENTS.md#m-591)**) |
| the band's derivatives across lines -- `dR_mid/dψ`, the nodes' `dR/dψ`, `dZ/dψ` and the lengths' | **the band's map**, its own `ψ`-derivatives, so each is the served value's derivative: `R_mid` and `dR_mid/dψ` are the `s = 0` node's to the bit (→ **[M-605](MEASUREMENTS.md#m-605)**, **[M-611](MEASUREMENTS.md#m-611)**); `dB_j/dψ` is the fit's to `∇|q̃|` along that motion |
| the band's `V″` | **the band's equation**, whose flux divergence has `(RD)_ψ` in it: `F`, `1 − Δ` and its slopes at the band's nodes, and `X`'s first `ψ`-derivatives. The map's own `X_ψψ` is undetermined on the two label lines, whose rows hold the flux and the arc length and not the equation. `Δ` on a label is the plasma's limit there, not the zero it is outside, and in the `B` its line reads (→ **[M-826](MEASUREMENTS.md#m-826)**) |
| the `.nc` grid | `ψ*` and its continued gradient, not the pair |

### IN-1: a spectral rule fed a second-order Jacobian is a second-order scheme

The metric trap, made into a measurement. Arc
length of one contour, three ways, rates in the number of angles:

**The rule is identical in the first two rows.** What differs is that `ρ′` comes
from `q` pointwise in one and from a central difference of neighbouring radii in
the other — and they converge to the **same limit**, so nothing in the second's
own output says it is orders worse. `ρ′ = ρ (u·t)/(u′·t)`, derived from
`ψ(a + ρ(θ)u(θ)) = c` and checked before use.

**Star-shapedness is a hypothesis, is measured, and is refused when it fails** —
`min|u × t|`, the same denominator, reading 0.844 / 0.823 / 0.805 on the
benchmarks. This is `IndexAudit::transversality` again, one stage later.

> **"SPECTRAL IN `N`" IS NOT ATTAINABLE ON A DISCRETE CONTOUR AND THAT IS NOT A
> DEFECT.** `ψ_h` jumps across faces, so `ρ(θ)` is piecewise analytic with jumps
> and no quadrature is geometric on it. The column plunges — 7.24, then 14.8 —
> and floors at about 1.2e-9, which is where the DG jump of `ψ*` converts to a
> distance (6.80e-10). **The control that says the floor is the field and not
> the rule** is the identical rule on the *analytic* contour, reaching
> 3.775e-15.

**`tests/analytic/FluxSurfaceReference.hpp` is the same statement from the other
side**, and it exists because IN-2 needs something to compare against.
Flux-surface averages on an *exact* equilibrium by rays plus the periodic
trapezoid: it reaches 3.11e-15 on the analytic contour, agreeing with the
tracer's own control, and it reproduces the trap at 1.37e-01 → 6.84e-04 for the
differenced metric while the pointwise one is at round-off by 256 angles.

**There are no closed-form Solov'ev flux-surface averages** — `ψ` is elementary,
but `V′`, `⟨R^{-2}⟩` and the safety factor are integrals over a *contour* of it,
and the Cerfon–Freidberg contours have no elementary arc length. What that file
supplies is a converged **reference value**, and the distinction should be said
wherever the number is printed.

**And it carries an identity that needs no reference value at all**: the
flux-surface average of the Grad–Shafranov equation,
`(1/V′) d/dψ ( V′ ⟨|∇ψ|²/R²⟩ ) = −⟨F/R²⟩`. **Quote it with its step or not at
all**: the residual is a property of the differencing step as much as of the
averages, running 9.6e-08 at 5% of `|ψ_ax|` down to 2.3e-11 at 0.6% on the exact
field, and on a *discrete* field it is not even monotone in the step — 2% reads
1.5e-08 where 1% reads 3.4e-07, because the difference divides the surfaces' own
DG-jump noise by the step.
Write the right-hand side with the `F` the solver is fed and **not** as
`−μ₀p′ − g g′⟨R^{-2}⟩`: the second is Solov'ev-specific and is re-derived by
hand, so it is not independent of the hand that derived it. **The `d/dψ` must be
Richardson-extrapolated** — a plain central difference floors the agreement at
8.1e-07 where `(4D(h/2) − D(h))/3` reaches 2.7e-13, which is `Zernike`'s
derivative finding for the third time in this file.

### The band, and the transfer lift

`ContourTracer::setBandExtension()`. **`BandExtension::None` is the default**, so
the fitted path is bit-unchanged; the curved path is an explicit opt-in.

**THE DECIDING TEST TRACES `Γ` ITSELF**, which lies entirely in the band at every
mesh — `ψ_h` is strictly negative inside `Ω_h`, so every point of `{ψ = 0}` is
answered by the extension, and the exact answer is the curve `D_h` was cut from.
Worst distance from the exact `Γ` over `n = 16/32/64`:

**The flux Taylor step is second order at every `k` and that is structural**: its
remainder is `O(h²)` over a band of width `O(h)` however good `q` is, so it
cannot improve with the polynomial degree, and it does not — 2.138 at `k = 2`
and at `k = 3` alike. The transfer lift is the error of `q` **integrated along a
path of length `O(h)`**, which is `k+2`. `BandExtension::FluxTaylor` is kept as
the **control**, not as a fallback, and the tests say so in their failure
messages.

**AND THE PRIMITIVE ITS NAME SUGGESTS CANNOT DO IT.** `mfem::PathLiftCoefficient`
`dynamic_cast`s its `ElementTransformation` to `FaceElementTransformations` and
lifts from *that face's own* integration point — it answers "what is `φ_h` on
`Γ_h`", which is `η₅`'s question and not this one. The usable primitive is one
level down and public: **`mfem::PathIntegral( Cu, x, xbar, line_ir )` takes
arbitrary endpoints**, with `mfem::ElementExtension` supplying `E_h(q_h)`.
MFEM's own comment is the licence — fed the exact flux it must return
`p(x) − p(a(x))` *"whatever the path"*.

**THREE TRAPS IN MEASURING IT.**

* **A contour at fixed `Ψ_N` cannot measure the extension's order.** As `h`
  falls, `Γ_h` climbs toward `Γ`, so a contour a fixed distance inside has its
  band excursion shrink *faster* than `h` — `deep/h` goes 0.92 → 0.66 → 0.26 and
  the band population 136 points → 9. Both columns then converge faster than the
  extension beneath them, the Taylor step reading 3.75 at `k = 3` against its
  true 2.1. Tracing `Γ` is what fixes it.
* **The nearest face of `Γ_h` is not the face you are outside of.** A staircase
  `D_h` cut from a diagonally split Cartesian mesh **pinches** — two triangles
  meeting at one vertex — so both lobes' faces are equidistant from a point just
  outside and the tie goes to loop order. Half the time that picks the lobe
  whose outward normal points the other way and a genuine band point is refused,
  which stops a trace part-way. **The outward test must be a filter
  applied first**, with the nearest taken among the survivors.
* **`ψ_h` is not strictly negative inside `Ω_h` to machine precision**, so a
  handful of `{ψ = 0}` points land back inside — one of 322 at `k = 1, n = 64`.
  That is the discretisation creeping above its own imposed datum near `Γ_h`,
  and the acceptance asserts ≥ 98% band rather than 100%.

**The flag is per point and every mask is asserted against `FindPoints`**, in
both directions, because a *count* cannot say which point is extended. `ContourPoint::extended` and
`bandDepth`, `Contour::extendedPoints` / `deepestBandPoint` / `bandExtension`,
and `AngleParametrisation::extended` per node, so a consumer can report
band-crossing surfaces separately.

**The third candidate is an anchor, not a field.** `ψ = 0` exactly on `Γ`, and
`Γ` is known from `BoundaryShape`, so the outermost contour is known for free —
and the lift starts its line integral there. **Blending an extrapolated value
toward that datum does not rescue a bad extension**:
`(1−t)·v` scales a value and never changes its sign (`docs/output.rst`, *The
band between Γ_h and Γ*). Fix the evaluation; use the boundary as an anchor and never as a
correction.

**With the lift the band is not the worst region**, so it is no argument for
elements in `ψ`: a global fit's accuracy is set by its worst region, and the
band converges at `k+2` where the interior population of the same contour reads
`k+1` to `k+2`.

### IN-2: the averages, and `ψ*` does NOT buy an order here

`src/meq/SurfaceAverage.{hpp,cpp}`. **One primitive with two builders** — an
integrand in `(R, z, ψ, q)` over either the angle parametrisation or the traced
contour with Gauss points — and every named quantity a one-line wrapper. That
shape is deliberate: `MANTA-COUPLING.md` says the slot list "is negotiated with
the transport physics case", so a list that is still moving must not be a list
of functions. Conventions, which are part of the definitions:
`V′ = ∮2πR dl/|∇ψ|` and `⟨X⟩ = (1/V′)∮2πR X dl/|∇ψ|`. **The safety factor is
`safetyFactor(g)` and never `q`**, `q` being the flux.

**`ψ*` DOES NOT BUY `k+2` IN AN AVERAGE AND THE REASON IS STRUCTURAL.** Both
pairings converge at **`k+1`** — `V′` at 2.230 / 3.185 / 4.296 raw against
1.957 / 2.827 / 4.265 post-processed. The weight is `2πR dl/|∇ψ|` and
**`|∇ψ| = R|q|`**: the reconstruction buys its extra order in the *potential*,
and there is no `k+2` flux to divide by. The level set improves, the weight does
not, and the average inherits the worse. What `ψ*` buys is a **constant** —
×1.29, ×1.46, ×1.73 in `V′`.

**That is the same shape as the band continuation of `B`**: a quantity limited
by the one factor with no solved variable behind it. Throughout this item the
answer turns on *which field the error divides by* rather than on which field
is rooted.

**AN AVERAGE DOES NOT ESCAPE THE METRIC TRAP.** A ratio looks as though it should cancel a bad metric, the same
weight appearing above and below. It cancels a **constant** — about 40× — and
**nothing in the order**: from `q` pointwise the sequence rates are 6.77 for `V′`
and 7.38 for `⟨R^{-2}⟩`; with the metric differenced, 1.92 and 1.80, a separation
of 1.9e+06 by 128 angles.

**THE IDENTITY'S CONTROL IS FLAT.** At `k = 2` over a *sixteenfold* refinement the plain central
difference reads 5.8e-05, 7.9e-06, 8.7e-06, 8.9e-06 — **it stops moving at three
figures** — while Richardson goes 8.9e-05 → 1.5e-08 at rate 4.185. A column that
does not converge under mesh refinement is measuring the instrument.

**And the step is not monotone on a discrete field.** At `k = 2, n = 96` a step
of 2% of `|ψ_ax|` reads 1.5e-08 where **1% reads 3.4e-07** — the smaller step 20×
worse, because the difference divides the surfaces' own DG-jump noise by the
step. There is an optimum; find it rather than assuming smaller is better.

**Two extractions agree to about their own error and CANNOT do better.** The
angle fit and the Hermite contour disagree by an amount converging at the
field's own order — 2.96/3.09 at `k = 2`, 4.14/4.48 at `k = 3` — because
`{ψ_h = c}` is a union of per-element arcs offset by the jump and two routes
placing nodes differently sample different arcs. **So the assertion is on the
rate**, not on the gap being small. A missing `2πR`, a metric about the wrong
point, or a gradient on the wrong side of the division would each break the
rate, and no single-route table could see any of them.

**The fixture needs its own box, and one surface is not measurable at all.**
`standardBox()` cannot hold these surfaces — `Ψ_N = 0.25` on `nstx()` already
spans `R ∈ [0.99, 1.57]` against a box ending at 1.4 — so the study runs on
`[0.60, 1.90] × [-1.10, 1.10]`. `Ψ_N = 0.75` leaves under one cell of margin at
the coarsest mesh of a dyadic sweep, so an `h`-study there measures the
contour's distance to the mesh boundary; its reference value is asserted
instead. **That is the fixture's elongation, and it is one more reason the
curved path is where this item actually lives.**

### IN-3: the fit, and the angle is not free

`src/meq/SurfaceFit.{hpp,cpp}` fits `R` and `z` as truncated Zernike expansions
to a point cloud of traced surfaces. **MFEM-free**, like `Zernike`, `Profiles`
and `Source` — plain doubles in, coefficients out — so CI can build and test it;
a caller writes a two-line loop to turn an `AngleParametrisation` into samples,
and `CMakeLists.txt` records that reason beside the source list.

**THE GEOMETRIC POLOIDAL ANGLE IS INADMISSIBLE, AND EVERYTHING ELSE IN THE STAGE
IS DOWNSTREAM OF IT.** Labelling surfaces by the geometric angle about the axis
— the obvious choice, and what `AngleParametrisation` produces — **makes the
disc map non-smooth at the axis for any non-circular surface**, so no basis that
is smooth there can converge against it.

The argument is exact, and it takes one line to check. A function smooth at the
origin has precisely **one** angular harmonic multiplying `ρ¹`. Take nested
ellipses of semi-axes `a`, `b` labelled by geometric angle; with `u = ρ cos θ`
and `v = ρ sin θ`,

```
x( u, v ) = a b · u · √(u² + v²) / √(b² u² + a² v²)
```

whose trailing factor is **homogeneous of degree zero** — a function of
direction alone, with no limit at the origin unless `a = b`. The `ρ¹`
coefficient therefore carries `cos θ, cos 3θ, cos 5θ, …`, and every harmonic
past the first is one the Zernike index constraint **excludes**, precisely
because it is not smooth there. The parametrisation puts content exactly where
the basis refuses to look. Measured on nested ellipses, where the answer is
known exactly, that column decays like `L^{-1.2}` and **never converges**:
1.53e-01 at `L = 2`, still 1.07e-02 at `L = 20`, against 1.8e-14 relabelled.

**The repair needs no field.** Near the axis every equilibrium's surfaces are
ellipses, so a three-parameter fit of a quadratic form to the *innermost traced
surface* recovers tilt and flattening, and the relabelling is an exact
reparametrisation of the circle. `meq::relabelByAxisShape`, worth **45× to
660×**. On `nstx()` it recovers short/long = 0.4943 from samples against 0.4845
from the Hessian — two independent routes to the same shape.

**`ρ = √Ψ_N` IS MEASURED, AGAINST `Ψ_N` AS THE CONTROL.** Worst fit error **3.44e-05 against 7.01e-03** for the same points
parametrised by `Ψ_N`, a factor of 204; the envelope over `l = 10 → 20` falls by
32.6 against the control's 4.5. **Conditioning is untouched by the choice**
(1.87e3 against 1.44e1), so it is not a conditioning artefact — it is the
square-root branch point at the axis, exactly as `Zernike.hpp` claims.

**The parity control fits the sample cloud eight times better and is useless**:
condition number **9.15e+16**, axis error 1.23e-04 against 3.56e-07, and an axis
that moves by 4.8e-03 depending which `θ` you approach along. A better residual
on the data you fitted and nothing anywhere else.

**The axis comes out `θ`-independent for free and exactly** — spread
`0.000e+00` at every degree, on analytic and discrete data alike, because every
mode with `m ≠ 0` carries `ρ^|m|` and above. Asserted as an exact zero, not a
tolerance. **A caveat for anyone rebuilding that control**: a tensor product
that keeps `l ≥ |m|` *also* gives an exactly `θ`-independent axis, because those
modes vanish at `ρ = 0` too. Only admitting modes with **no radial factor**
breaks it, and a control built the obvious way demonstrates nothing.

**THE LEVER ON CONDITIONING IS THE HOLE, NOT THE SAMPLE LAYOUT.** A sample set
has a hole in the middle — no surface is traced at `Ψ_N = 0` — and the
orthogonality argument needs nodes spanning the whole disc. Condition number
against the inner limit: 7.78 at `Ψ_min = 0.02`, 3.19e+02 at 0.10, **7.30e+04 at
0.25**. Four orders. The three layouts — equispaced in `Ψ_N`, equispaced in `ρ`,
Gauss in `Ψ_N` — agree to within **25%** at every hole size, and Gauss is
sometimes the worst. The test asserts that the layout does not matter, at
`layout spread < 2×`.

**And rescaling the disc edge is a change of BASIS, not of model.** A Zernike
expansion of degree `L` spans the polynomials of degree `L` in `(x, y)` and that
space is closed under scaling, so the two extents fit the *same function* —
measured, identical worst errors to better than 1e-6 relative at every inner
limit. The choice is purely conditioning and is worth up to **11,500×**. The
default stays `1.0` so that a change of coordinate is never silent, and
`majorRadiusExpansion()` refuses unless basis, coordinate and edge are all the
plain ones.

**Here the Richardson finding needs a step sweep to appear at all.** At the natural step it is worth **1.6×**, not the 10²–10⁴
seen elsewhere in this tree, because here the *fit's own* derivative error is the
binding constraint rather than the instrument. Swept, it separates properly —
70.5× at a step of 0.16 — and the diagnostic is that **the plain column falls by
50.8 across an eightfold refinement while the extrapolated one moves 11%**: the
converging column is the instrument, the flat one is the answer.

**The number a coupling reads.** `∂(geometry)/∂Ψ_N` grows exactly as the
coordinate demands: the product with `2√Ψ_N` settles at **1.148** as the inner
limit falls to 0.005, so an innermost node at `Ψ₁` carries a geometry derivative
of about **0.574 / √Ψ₁**. The assertion is that the product is bounded and
settling, which is the statement that the growth belongs to the coordinate and
not to the fit. `MANTA-COUPLING.md`'s consumer can keep its nodes off `Ψ = 0`,
so this is a conditioning number for a coupling to read rather than a defect.

**`∂R/∂Ψ` IS UNBOUNDED AT THE AXIS IN EVERY EQUILIBRIUM, AND THAT IS A FACT
ABOUT THE PROBLEM.** For a surface `R = R₀ + a cos θ` the `m = 1` coefficient of
`R` *is* the minor radius `a`, which grows like `√Ψ`, so `∂R/∂Ψ ∝ 1/(2√Ψ_N)`.
It is not the Shafranov shift — a rigid shift is the `m = 0` coefficient and is
well behaved — and averages are unaffected, `V′` tending to a constant; what
diverges is the derivative of a surface's *position*. **The MaNTA author's
answer** has two halves, and the first is the real one: MaNTA enforces that its
fluxes vanish on axis, which is a physical boundary condition (there is no area
for a flux to cross there), so a metric derivative going like `Ψ^{-1/2}` times
a flux that vanishes is finite — the singularity is removable in the *coupled*
system, which is where it has to be. And MaNTA can guarantee no node sits at
`Ψ = 0` exactly. What is left is conditioning: the geometry block of MaNTA's
Jacobian scales like `Ψ₁^{-1/2}`, which depends on where MaNTA puts its first
node. **Measure it once the coupling exists; do not design around it now.**
`fluxDerivativeFromRadial()` carries the `1/(2ρ)` and `radialDerivative()` stays
finite; prefer the second wherever a caller can work in `ρ`. This is written
here and not into `MANTA-COUPLING.md`, which is a received document.

**`fitByAngle()` accepts its best iterate** where the tolerance is
unattainable, with `AngleParametrisation::stalledRays` beside `worstResidual`,
and keeps the throw for a ray that never brackets. The acceptance asserts against
the **measured face jump** rather than a chosen tolerance: 11 of 1536 rays
accepted at their best, worst residual 6.97e-04 against a DG jump of 1.63e-03 —
a ratio of 0.43, i.e. as close as the field allows. `AngleParametrisation` also
keeps the `q` it computes, and `sampleAt()` has an overload
reporting `extended`.

### IN-4: the gauge-free fit, and no element in `ψ`

**MEQ has no element in `ψ`.** One global expansion accepting the tail,
elements in `ψ` each with its own relabelling, and MXH's per-surface shape
expanded in `ρ` are three ways to buy a `ρ`-dependent poloidal angle; **solving
for the angle directly is cheaper than all of them**, and it is what DESC does.

`meq::gaugeFreeFit()` requires each disc node only to **land on the right
surface** rather than to sit at a prescribed angle — a geometric Gauss–Newton on
`Ψ_N( x(ρ,θ) ) − Ψ`, warm-started from IN-3's linear fit, with `∇Ψ_N` from the
**solved flux**, `∇ψ = R q`. No force balance and no second solver: MEQ already
has `ψ`. Rows are scaled by `1/|∇Ψ_N|`, so the residual is a **distance in
metres** and the error measure is itself gauge invariant. `SurfaceFit` stays
**MFEM-free** — the field arrives as one callable returning value, gradient and
a refusal.

**On nested ellipses, where the answer is known exactly**, started from the bad
fit: **1.718e-01 → 6.80e-16** at `L = 2`, and 1.623e-02 → 1.86e-09 at `L = 16`.
**That is the theoretically right answer and not a lucky one**: for nested
similar ellipses `x = a u`, `z = b v` in the disc's own Cartesian coordinates, so
the family **is a degree-1 map** under the correct angle, and the solve finds it
in four iterations at round-off. The prescribed-angle fit decays at `L^{-1.2}`
and never converges.

**The gauge-free fit has no algebraic tail, down to `Ψ_N = 0.005`** — linear
1.67e-02 → 3.78e-04 against gauge-free 1.78e-03 → **4.16e-09** over
`L = 4 → 16`, the difference concentrated in the last leg (1.69× against 52×).
**No inner limit tried costs it more than a factor of 1.5.** That is the number
`MANTA-COUPLING.md` needs.

**Of the four constraints that would want elements, one is live.** Axis regularity is given free by one global Zernike expansion in `ρ`;
`C¹` in `Ψ`, for `dGeometry_dpsi`, is given free by a global expansion being
`C^∞`; localising the band's damage is removed by the transfer lift (*The band*,
above). What is left is **an element boundary at the separatrix**: a global
expansion assumes smoothness all the way out, the surface develops a corner at
the X-point, and no polynomial basis in `Ψ` converges against the logarithm
that follows. IN-5 does not solve that and does not claim to — it delivers the
geometry of a surface *outside* the separatrix — and a level *at* the
separatrix stalls at the saddle, which is the honest answer for a set that is
not a 1-manifold.

**The DESC papers make the three candidates one basis.** The regularity
condition IN-3 derived, `a_m(ρ) = ρ^m (a_{m,0} + a_{m,2}ρ² + …)`, is Lewis &
Bellan, *J. Math. Phys.* **31**, 2592 (1990), which Dudt §III.B cites for the
purpose; MXH's per-surface shape does not escape it, it relocates it onto the
shape coefficients. With regularity imposed the candidates are the same basis
and the only real variable is the angle. Dudt records DESC's own version of
IN-3's finding — more modes needed in the core, more error near the axis — and
Panici shows the fix: a general computational angle that the solve is free to
move. That is the difference between fitting and solving.

**Panici's Figure 5 reproduced on a fit, with no penalty at all**: spectral width
`M(2,2)` falls 1.607 → 1.366 under minimum-norm damping alone, and 1.481 → 1.265
on the discrete field. A solve slides the angle to what its basis represents
best without being asked.

**THE EXPLICIT SPECTRAL-WIDTH PENALTY LOSES ON ITS OWN METRIC.** `M(p,q)` is a
**ratio** of two weighted sums of the same coefficients, so a quadratic penalty
is not a surrogate for minimising it: twelve decades of `λ` move `M` by 1.6% *in
the wrong direction* and cost **44×** in surface error. Hirshman & Breslau
minimise `M` itself, which is not a quadratic problem. Kept as the losing column.

**THE GAUGE IS A SOFT TAIL WITH NO GAP, NOT A NULL SUBSPACE.** Measured, the
ellipse family has **exactly 3** null directions at every degree from 2 to 16 —
of 6 to 306 columns — and **`nstx` has none at all**. What both have is a smooth
tail running to 8e-08 of the largest singular value, with 58 of 306 directions
below `1e-4 σ_max` on the ellipses and 97 on `nstx`. So there is nothing to
project out, and **the floor is a threshold that has to be chosen rather than
read off a gap**. The no-gauge control fires on both fields — first step
`8.6e+10 ×` the coefficient norm, Jacobian `−2.2e+13`, i.e. **folded** — but the
mechanism and the magnitude differ by six orders between them, so a control
measured on one field reports whichever it happens to meet.

**AND THE TRUST REGION IS ITSELF A GAUGE, WHICH THE CONTROL HAS TO KNOW.** The
undamped pseudo-inverse reaches round-off at `L ≤ 12` and **fails at `L = 16` and
20**; what makes it robust is adaptive Levenberg–Marquardt damping, which is a
Tikhonov term in disguise. `SurfaceGauge::None` therefore disables the damping as
well as the floor — **a "no gauge" control that kept the trust region would pass
while testing nothing.**

**THE MAP IS CHECKED FOR FOLDING.** Minimum Jacobian **+5.2e-02 to +6.3e-02**
with the gauge on, negative on **every** ungauged run. A surface residual alone
admits a beautiful number over a folded map, which is exactly the class of quiet
wrong answer this file exists to catalogue.

**ONCE THE ANGLE IS FREE, ANY ACCEPTANCE WRITTEN AGAINST A PRESCRIBED ANGLE
MEASURES THE GAUGE RATHER THAN THE FIT.** IN-3's derivative and metric checks
compare the fit's position *at a given `θ`* against a surface traced at that `θ`
— precisely the freedom being granted — so they are **not** re-asserted for the
gauge-free fit. They are replaced by gauge-invariant properties: distance to the
surface, fitted perimeter against exact (3.5e-07 relative), and the sign of the
map Jacobian. **This costs the consumer nothing**, and that is the point:
`MANTA-COUPLING.md` reads flux-surface *averages*, and an average does not know
how its surface was parametrised. The deliverable is gauge-invariant.

The conversion product is unmoved at 1.156 against 1.148, the axis spread stays
an exact `0.000e+00` at every degree on both fields, and on the discrete field
the fit sits **5.71e-07** from the exact surfaces — the post-processed pairing's
own `O(h^{k+2})`, so what remains is the discretisation and not the
representation.

### IN-P: what the inversion costs

`tests/performance/InversionScaling.cpp` and `inversion-scan.sh`. **Not a
ctest**, per the standing rule that every number in `tests/performance/` is a
timing and a threaded timing on this machine is a measurement about the machine;
it exits non-zero only for the correctness properties that make its timings mean
anything. Note that **`naming` does not cover `tests/performance`** — it runs
over `MEQ_CORE_SOURCES_PRESENT`, which is `src/meq` alone.

**85% OF THE CHAIN IS `gaugeFreeFit`**, not the tracer's per-point corrector.
Measured at `k = 2`, `n = 48`, 12
surfaces × 48 angles, `L = 10`, serial: `trace` 11.2%, `fitByAngle` 1.8%,
`surfaceAverages` 1.8%, the linear `SurfaceFit` 0.6%, `findAxis` 0.01%, and
`gaugeFreeFit` **84.6%**. For scale the solve itself is 0.37 s and
`postProcess()` 0.62 s.

**And inside `gaugeFreeFit`, 82.5% is field evaluation** — 21,888 `sampleAt`
calls — so **about 70% of the whole chain is `ContourTracer::sampleAt`** and the
linear algebra is nowhere near the cost. The quadrature is 1.8%.

**The corrector is cheap.** 97.3% of accepted points take
**exactly two** iterations, mean 1.994, worst 3, with `stalledCorrections` and
`fallbackLocations` both zero on every trace.

**Extraction cost is independent of `k`** — 0.140, 0.141, 0.140 s at `k = 1, 2,
3` — and grows like `1/h`, because the step ceiling is a fraction of the element
size. **In the angle count it is not monotone: more points can be cheaper**,
0.048 s at 24 angles against 0.023 s at 192, because closer spacing makes the
element walk hit instead of missing.

### The largest lever is one integer, and it is free

**The element walk's depth, `setWalkDepth()`, defaults to 12.** At a depth of
four rings of *face* neighbours — about four triangles in a straight line and
fewer diagonally, while consecutive ray nodes are one to two cells apart —
`sampleAt` is 26% walk, 0.9% evaluation and 73% the last-resort search of the
whole mesh, taken on 184 of 576 points. Twelve is worth **2.0× on
`fitByAngle`, 2.1× on `surfaceAverages`, 1.8× on `gaugeFreeFit`**, and about
**1.57× on the whole chain**, with the answers **bit-identical at every depth**:
the walk decides how a point is *found*, not where it is, so the harness asserts
`0.000e+00` across the sweep.

### Threading: one tracer, many threads

The parallelism over surfaces and over rays is there and is exact:

**Every count reproduces serial at `0.000e+00`** — contour points, ray radii,
quadrature weights and `V′` — which is available exactly because independent
surfaces and independent rays reassociate nothing. Surfaces cap at about 3.3×
because there are only twelve of them and the outer ones are longer; rays scale
properly: **the tracer's steps are sequential and the rays are not.** The tracer is the robust route for
*establishing* a surface, assuming no star-shapedness; the rays are the
parallel route for *populating* it once `min|u × t|` is healthy.

**One tracer is shared.** Its last resort, `elementAt()`, is
`Mesh::FindPoints`' own search on the calling thread's scratch, which that one
is not (`CLAUDE_MFEM.md`, *Traps in MFEM's API*). `extractMirrorGeometry()`
traces its lines so, to the bits of one thread.

**OpenMP OVER INDEPENDENT WORK, NEVER THREADED BLAS.** 70% of the chain is
`ContourTracer::sampleAt`, which calls no BLAS at all, and the chain has no
active OpenMP region to nest MKL's element-local work in the way
`AssemblyMode::Threaded` does. So extraction wants `MKL_NUM_THREADS=1` and gains
nothing from relaxing it, and a harness that appears to gain from raising MKL
threads is measuring something else.

**AND NOT AUTOMATIC.** A parallel region per surface is right for a `(Ψ, θ)` grid
built once and wrong for one surface asked for repeatedly, which is MaNTA's
pointwise call pattern; the cure for that is `meq::GeometryCache`, which serves a
repeated point from one extraction rather than parallelising it. Threading here
is an informed opt-in, like `setAssemblyMode()`.

**THE BIT-EXACTNESS ASSERTION IS AT `0.000e+00`, NOT A TOLERANCE.** Independent
surfaces and independent rays reassociate nothing, so exactness is available,
and a tolerance would be an admission that something is shared — which is the
defect being guarded against.

### Two algorithmic levers, one of which does not exist

**Continuation in the flux label is worth 1.004× — nothing.** The predictor for
every point after the first already comes from the previous point of the
*same* surface, so continuation from the surface at `Ψ_j` to the one at
`Ψ_{j+1}` can only save `traceFromAxis`'s bracket and one corrector per surface,
and there is no trade against parallelism over surfaces. Take the parallelism.

**The per-`ψ` cache MaNTA needs is worth `nodes/surfaces` and nothing eats it**:
60 physics nodes over 3 residual evaluations cost 6.55 s naively and 1.29 s
served from one family per `ψ`, a factor of **5.1**.

**AND HERE IS THE NUMBER THAT DECIDES THE COUPLING'S DESIGN.**
`dGeometry_dpsi` by differencing costs one extraction per `ψ` degree of
freedom: **0.447 s × 46,080 dofs ≈ 5.7 hours for a single Jacobian, serial.**
That is what the shape derivative has to beat, and it is the only part of the
chain where a core count is worth a factor rather than a few percent.

**THE SHAPE DERIVATIVE IS THE LEVER THAT IS STILL OWED** (`TODO`, the MaNTA
coupling entry). A flux-surface average is an integral over a surface whose
location is itself set by `ψ`, so its derivative has two parts — the integrand
moving and the surface moving — and both have closed forms: one extraction plus
a quadrature per degree of freedom, against `nFieldDOF` re-extractions. **The
differenced derivative is then the TEST and must not be deleted**:
`MANTA-COUPLING.md` §6 records that MaNTA never assembles its Jacobian, so a
missing surface-motion term costs Newton iterations and not the answer, and the
remedy is the one MEQ uses on `dFdPsi` — check the closed form against a
difference, as a unit test.

### Eigen in `SurfaceFit`

`SurfaceFit.cpp` uses `Eigen::JacobiSVD` at both call sites. `find_package(Eigen3
REQUIRED NO_MODULE)` with no version, then 3.3 or newer checked by hand — Eigen 3.4's version file refuses a range reaching past 3.x and Eigen 5's refuses a bare `3.3`, and both are built against — **REQUIRED rather than optional-with-fallback**, because a
second numerical path is a maintenance burden; `PRIVATE` to `meq_core` with the include confined to the `.cpp`, so
`SurfaceFit` stays MFEM-free *and* Eigen-free to its consumers.

**`JacobiSVD` and not the faster `CompleteOrthogonalDecomposition`**, for two
reasons: `gaugeFreeFit` applies `σ/(σ² + μ)` and so needs the singular values and
`V` explicitly, and the diagnostics report the design matrix's spectrum — a
rank-revealing QR gives a rank and a solve and no spectrum. A one-sided Jacobi
SVD also has high *relative* accuracy in the small singular values, which IN-4's
soft tail needs.

**`EIGEN_DONT_PARALLELIZE` is set.** Read from the source, `Parallelizer.h` bails to the sequential
path when `omp_get_num_threads() > 1`, so Eigen does **not** nest inside an
OpenMP region and `setNbThreads(1)` is unnecessary for that. It is pinned because
*outside* a parallel region Eigen would take `omp_get_max_threads()`, and a
threaded GEMM blocks differently at different thread counts — **MEQ's answers
would depend on `OMP_NUM_THREADS`.** `EIGEN_USE_BLAS` and `EIGEN_USE_LAPACKE`
are not set, per the MKL rule.

The kernel survey's three measured non-starters are recorded in
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *A kernel survey: the Kintner recurrence, Vandermonde + GEMM, and batched field evaluation*

### IN-6: the `(Ψ, θ)` file, the per-`ψ` cache, and a cut that cannot be discovered

`src/meq/FluxFamily.{hpp,cpp}` — **MFEM-free** — holds the
family, the flux label, the interpolation and `meq::GeometryCache`;
`src/meq/FluxExtraction.{hpp,cpp}` is the trace-fit-average loop that needs a
mesh; `meq::FluxGridWriter` in `Output.{hpp,cpp}` writes the file;
`[output] FluxSurfaces` reaches it from TOML. `tests/unit/FluxFamilyTests.cpp`,
`tests/convergence/FluxGridConvergence.cpp` and
`DriverAcceptance::theDriverWritesTheFluxSurfaceGrid` are the acceptance.

**MEQ WRITES ITS EQUILIBRIUM FOUR WAYS, AND THE FOURTH IS NOT THE
EQUILIBRIUM.** The other three are one object at three resolutions — a field on
a domain. `<stem>_surfaces.nc` is a **reduction**: the surfaces themselves and
the integrals over them, against a flux label, which is what a 1-D transport
code reads and what no rasterised `ψ` can be turned into without redoing the
whole of this item at the far end, by a code that does not have `q`.
`tools/README.md` and `docs/output.rst` carry the layout.

**IT IS OFF BY DEFAULT AND THE REASON IS NOT CAUTION.** It costs a contour trace
and an angle fit per surface, and it is the **one output that can be impossible
on a run that solved perfectly well** — a level whose surface is not closed or
not star-shaped has no flux-surface average. A failure there is a warning on
stderr and does not move the exit code, because the equilibrium is already
written and is unaffected.

**THE LABEL IS `ρ = √Ψ_N` AND THE FILE SAYS SO.** IN-3 measured that choice at
**204×** in the worst fit error with the conditioning untouched, so it is the
square-root branch point at the axis and not the algebra. `Ψ_N` is carried
beside it; the interpolation is in `ρ`.

### The separatrix cut: nothing gives out

**The cut is a decision, because there is no convergence failure to discover
it by.** Swept on a curved Miller boundary at seven
levels on two meshes, every trace closed, every fit converged, **zero** rays
stalled, transversality moved 0.730 → 0.684, and `|ψ_h − c|` sat at 2e-13 at
every level up to `Ψ_N = 0.995`. What changes is what the surface is **made
of**, with the deepest band excursion **halving exactly with `h`** — 3.07e-02 →
9.84e-03 at 0.95. **The extension answers as confidently as an element does and
the residual cannot tell them apart** (2.04e-13 at `Ψ_N = 0.50` against 2.23e-13
at 0.995), so the per-node mask is the only signal there is and the cut is a
decision about **data provenance** rather than about convergence.

MEQ ships `Ψ_N ∈ [0.05, 0.95]`, configurable, and **refuses rather than
extrapolating** outside it — the opposite of FreeGS, and it is
`MANTA-COUPLING.md` §8's *fail by throwing* applied to a boundary condition.
**The band is `O(h)`, so the right cut moves with the mesh**: the operational
rule is to read `extrapolated`, not to trust the default.

**And the two ends are cut for different reasons, which is why they are two
numbers.** The outer end is the band. The inner end is that `traceFromAxis()`
brackets a level by walking a ray and near the axis the bracket is a fraction of
an element wide — `dρ/dψ`'s `1/(2√Ψ_N)` divergence belongs to the **coordinate**
(IN-3's product settling at 1.148) and is not what fails first.

### The coarea formula is a third cross-check, and it is free

Implicit quadrature on the level set, the third extraction IN-2's cross-check
names, is declined (→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Implicit quadrature
on the level set as IN-2's third cross-check*). There is a cheaper check for
`V'` alone. Green's theorem
gives the enclosed volume as `V = ∮ πR² dz`, a contour integral with **no
gradient in it at all**, against `V' = ∮ 2πR dl/|∇ψ|`, which divides by the flux
at every node; the coarea formula says `V' = |dV/dψ|`. Nothing in common but the
node positions, and no reference value anywhere. At `k = 3, n = 48`:

**The differenced column is flat to three figures across a fourfold change of
step** — 4.71, 4.70, 4.70, 4.70e-05 — which is the metric trap's own signature:
a column that stops moving is measuring the instrument. The Richardson finding
again, and the **third** reading of the metric trap after IN-1's arc length and
IN-2's average, on an integrand neither of them touched.

**And `V'` IS `|dV/dψ|`, WHICH `SurfaceAverage.hpp` COULD BE READ EITHER WAY
ON.** It says both *"`V' = ∮2πR dl/|∇ψ|`"*, positive by construction, and
*"dV/dψ with V the volume enclosed"*, which carries a sign. They agree on
`nstx()`, where the axis is an interior **minimum** of `ψ`; on a fixture whose
axis is a maximum they differ by a sign. `V'` is the positive one, `|dV/dψ|`.

### The cache is keyed bitwise, on MaNTA's own wording

`MANTA-COUPLING.md` §5: `Geometry` is **pointwise** — once per physics node, per
residual evaluation, handed the whole `ψ` vector each time. Its §8 then asks that a
stale cache be **impossible** rather than unlikely, and that a served answer
equal a cold one **bit for bit**, zero tolerance.

**So the key is the `ψ` vector compared entry by entry with `memcmp`.** A hash
would be cheaper and makes staleness *unlikely*, which is the word §8 rules out.
`memcmp` and not `==`, and the difference is in the safe direction: two vectors
differing only in the sign of a zero compare **equal** under `==` and unequal
under `memcmp`, so `memcmp` recomputes where `==` would serve; and a NaN
compares **equal to itself** under `memcmp`, which is correct and is what stops
the cache defeating itself on a state the consumer is entitled to hand it. It
costs nothing: a served query over 400 dofs is **0.47 µs** against an extraction
of **0.27 s** on the fixture beside it — five orders, and the gap widens with
the mesh, since the comparison is `O( nDOF )` and the extraction is not.

**`resetForRun()` IS NOT REDUNDANT WITH THE KEY, AND THAT IS THE HALF EASIEST TO
MISS.** The key catches a changed `ψ`. It cannot catch a changed **extractor** —
a second run whose `ψ` happens to start where the first ended, against a
different mesh, matches the key and is served the first run's geometry. That is
§8's *"keyed on the object rather than the run"*, and the cache cannot detect it
for itself. The unit suite asserts that a reset forces the rebuild, and — the
part that makes the reset necessary rather than decorative — that **without one
the cache correctly does not**.

**A FAILED EXTRACTION COMMITS NOTHING.** Leaving the previous family under the
previous key serves a different state's geometry the moment the caller retries
at the old `ψ`; leaving it under the new key serves it immediately. Both are the
fudge §8 forbids, so the cache is invalidated *before* the extractor is entered
and the key is committed only on success. And a `ψ` carrying a non-finite entry
is refused **before** the extractor, since `MANTA-COUPLING.md` §1 guarantees
MEQ is called far from equilibrium routinely and a NaN reaching the tracer is
an unbounded search rather than a message.

**THE SAVING IS `nodes/surfaces`, AND THE BASELINE HAS TO BE NAMED OR THE
NUMBER MEANS NOTHING.** Against a naive that locates the **one** surface through
each node — which is what a consumer without a cache would write, and what IN-P
measured — the saving is `nodes/surfaces`: **3.3× at 40 nodes over 12 surfaces**,
against a predicted 3.33. Against a naive that rebuilds the whole family per
node it is **42×**. Quote the first.

**AND A FAMILY WITH A HOLE IS REFUSED RATHER THAN RETURNED.**
`extractFluxSurfaces()` throws on the first level it cannot reach, naming the
level and its `Ψ_N`. A missing surface would be bridged **silently** by the
interpolation, which is a plausible number for a place MEQ could not look at —
for a family, the failure `ContourStatus` refuses for one contour: a partial
curve labelled as a closed one.

### What the geometry reads, and what the file does not carry

Against the converged reference on the **exact** field, `k = 2`, `n = 48`, 12
surfaces at 256 angles: `V'` to **1.4e-07**, `⟨R^{-2}⟩` to **8.9e-08**, and every
node within **5.2e-08 m** of the exact contour. Not a rate study —
`SurfaceAverageConvergence` measures the averages at `k+1` and nothing here adds
to it; what this asserts is that assembling a whole family delivers what the
one-surface route already does.

**`safety_factor` IS ABSENT RATHER THAN ZERO WHEN IT IS UNKNOWN, AND PRESENT ON
THE ONE ROUTE THAT KNOWS `g`.** `V' g ⟨R^{-2}⟩/4π²` needs `g(ψ) = R B_φ`, and a
`meq::Source` carries `g g'` and not `g`: recovering
`g = sqrt( g_edge² + 2∫ g g' dΨ )` from a **prescribed** field needs a constant
of integration no `[source]` key supplies, so there the driver writes no such
column — a column of zeroes, which is what a "sensible default" would give, is
indistinguishable from a machine with no toroidal field, and the file says which
by not having the variable.

**`[source] SafetyFactorFile` IS THE EXCEPTION AND IT IS THE RUN THAT NEEDS IT
MOST**, because the outer Newton solves for `g²` itself, at its knots.
`src/meq/Run.cpp` sets `FluxFamilyOptions::toroidalField` from that spline, and
the surfaces file carries `safety_factor` beside `toroidal_field_driven`,
`g_squared_knots`, `g_squared` and `safety_factor_target` — so the round trip
is readable off the output rather than taken on faith. **The reported `q` is the
target to 4.5e-07 over 24 surfaces**,
which is an order better than the same run's recovered `g` because the target
was measured on this mesh.

**THE CONVENTION PAIR IS THE HAZARD AND IT BITES AT BOTH ENDS OF THE LOOP.**
`extractFluxSurfaces` calls the callback with the **raw** `ψ`, while the
spline is in the **source's** `Ψ`, so the callback converts with
`( ψ − ψ_bnd )/( ψ_ax − ψ_bnd )` — `meq::normalisedFlux` being zero on the axis
where the source's `Ψ` is one. Reading one as the other reverses the profile
and reports a `q` that is smooth and plausible; `examples/q-driven-q.dat`'s
header records the identical trap on the way **in**. And positivity is checked
across the family's cut before the callback is installed: outside the knots the
spline's end cubics are continued and nothing guarantees `g² > 0` there, and
`sqrt` of a negative is a NaN in a file whose only per-node mask is about the
band. A failure leaves the variable absent and says so.

**AND THE EXTRACTION HAPPENS BEFORE THE VTK STEP, WHICH IS LOAD BEARING.**
`src/meq/Run.cpp` bends the mesh boundary out onto `Γ` for the `.vtu`, which
changes the map from reference to physical space — and the tracer reads geometry
at every corrector step. Extracting afterwards would trace contours of a field
on a mesh that is not the mesh it was solved on. The same reason the
driver already gives for the sampler, one consumer further along.

### Standing warnings about using the machinery

None of these is work to do; each will bite somebody who changes a parameter or
points the tracer at a new geometry, and they stand as long as the code does.

* **`Δs` chosen once and left.** The error split rests on the step being tuned
  to `h` and `k`; a fixed `Δs` reintroduces the floor the method exists to
  avoid, and it looks like the method failing rather than the parameter being
  wrong. `SurfaceAverageConvergence` ties the step to `h` for this reason.
* **The axis.** `1/|∇ψ|` diverges there, surfaces shrink to a point, and the
  corrector's `∇ψ(c−ψ)/|∇ψ|²` is `0/0`. Locating the axis first (IN-A) is the
  mitigation; the innermost surfaces may still want the elliptical Hessian
  approximation LIUQE uses, and `axisShapeFromHessian()` is that ellipse.
* **A rotating equilibrium's `p`.** It is not a flux function, so its contours
  are a different family with critical points of their own, and none of the
  scoping in `docs/flux_surfaces.rst`, *How many critical points there can be*,
  applies (→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, the inversion's
  out-of-scope list).
* **IN-A's axis against the solver's `ψ_ax` under `NodalMaximum`.** Two
  different quantities, both correct, `O(h^{k+1})` apart; see *`CriticalPointFinder`'s
  axis and `GradShafranovSolver::psiAxis()` are THE SAME POINT*.

### What is next

**Every stage is done.** What is below are the notes and the open items the
stages leave.

**IN-5's in-surface coordinate is arc length**, normalised to `[ −1, 1 ]` for
Chebyshev rather than to `2π`: a disc chart has no meaning through a separatrix
and an angle about the axis has none on an open line. Arc length does **not**
fix axis regularity — for similar surfaces it is a `ρ`-independent relabelling
and buys the same one order — which is why the two concerns are handled by
separate machinery.

**IN-6 evaluates no fit at many points.** Vandermonde-plus-GEMM evaluation of a
fit is worth **34.7×**, but the `(Ψ, θ)` file is written from the traced nodes
rather than from a `SurfaceFit`, so there is no Vandermonde in the path at all;
it becomes worth taking the moment a consumer asks for the geometry on its own
grid rather than on MEQ's.

**The tracer, and what is open in it:**

* **`setWalkDepth()` defaults to 12, for a reason that is not the timing.** Four
  rings suits `trace()`, which steps a fraction of an element, and not the
  *rays* of a parametrisation, which are placed by angle and land one to two
  cells apart: depth 4 searches the whole mesh on 183 of 576 rays and
  depth 12 on none. **`traceFromAxis()` takes `CriticalPoint::element` as its
  seed hint**, so `SurfaceAverage.cpp` and `FluxExtraction.cpp`, which reach the
  tracer only through it, seed without a search; `trace()` and `traceOpen()`
  take a bare point and search once each.

  **NO GUARD IS WRITTEN AND THAT IS DELIBERATE.** `locate()` already checks the
  hint twice — `tryElement()` refuses an index outside `[ 0, GetNE() )`, and an
  element is accepted only after inverting **its own** map and finding the point
  `Inside` — so an axis located against a different mesh, or a
  default-constructed one carrying `-1`, costs a failed walk and falls through to
  the search that would have run anyway. The degradation is in the cost and
  never in the answer, and a hint that is merely *near* is the ordinary case:
  `CriticalPoint::overshoot` records that a root beside a face sits slightly
  outside the element that rooted it, and the first ring absorbs it.

  **`Contour::fallbackLocations` CANNOT SEE A SEED.** `sampleAt()` declares a
  local `int fallbacks = 0`, hands it to `sampleField()` and throws it away, on
  both the six- and seven-argument overloads — so the public seam reports no
  fallback however it located the point, and
  `theTracerClosesAndTheElementWalkDoesNotFallBack` cannot see a seed's
  full-mesh scan. Measuring one needs a breakpoint on
  `ContourTracer::elementAt()`. **An instrument that cannot see the thing it is
  named for is worse than no instrument.**

  **ONE TRACER SERVES MANY THREADS.** `fitByAngle()` and `faceJump()` reach the
  counted last resort on real fixtures — 1 in `SurfaceAverageConvergence`, 17 in
  `FluxGridConvergence`, 10 in `OpenSurfaces` — and it is `elementAt()`, reentrant.
  `extractMirrorGeometry()` shares one over its lines; a `( Ψ, θ )` family's
  surfaces are still traced one after another.
* **`fitByAngle()` does NOT throw where the corrector would accept.** It keeps
  its best iterate, accepts it, and counts it in `stalledRays`; the only throw
  left on that path is a ray on which *every* evaluation left the field, which
  is a real failure and not a tolerance problem. **So no caller wraps it in a
  tolerance ladder that catches `std::runtime_error`**, which would swallow every
  *other* reason it throws and report the ladder's own guess;
  `SurfaceAverageConvergence` calls it once, and the settled fit stalls on
  **0 of 2048 rays**.
* **The band mask is per NODE.** The contour builder marks **each Gauss node
  for itself** through the seven-argument `sampleAt()`. Marking a whole segment
  from its endpoints is conservative in one direction and **wrong in the
  other**: the band does not respect the segment a node sits in, so a segment
  can have both endpoints inside `Ω_h` and still cross `Γ_h` in between, which
  **under-reports** — a band quantity presented as a solved one. And the fit
  builder samples **nothing at all**: `AngleParametrisation` keeps the
  potential, the flux and the band flag its own ray Newton found, so the
  averages read them instead of re-deriving them. `potential` sits beside
  `fluxR`/`fluxZ` for this, and it is deliberately *not* the surface's level — on a stalled ray the node sits
  as close to the level as the field's jump allows and no closer, and this
  records where it actually is.
* **Implicit quadrature on the level set is declined**, not outstanding: two extractions
  agree to 3.6e-10 and the leg it would replace is 1.8% of the chain. →
  **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Implicit quadrature on the
  level set as IN-2's third cross-check*.
* **Maschke & Perrin is in `tests/analytic/`**, as `MaschkePerrin.hpp` and
  `MaschkePerrinConvergence.cpp`. See `CLAUDE_FLOW.md`, *Maschke & Perrin is
  the second exact rotating benchmark*, and note what it does **not** buy: its PDE is Li & Zhu's
  renamed, so the discretisation study is a restatement. What it buys is the
  **source**.

What the tracer deliberately does not do — disjoint islands, X-point awareness,
true arc length — is recorded in
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Open-surface averages and an X-point-aware tracer*
