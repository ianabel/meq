# Toroidal flow: the generalised Grad-Shafranov equation of RoPP (136)

**MEQ's rotating-source half**, a campaign rather than part of the core
method — FL-0 to FL-8, **done** — and the free-boundary rotating mirror built
on it, MR-0 to MR-5, **done**.
`CLAUDE.md` is the index; `CLAUDE_HDGGS.md` has the equation, the
discretisation, Newton and the bordered Newton that this source is driven
through, and `CLAUDE_FB.md` and `CLAUDE_INVERSION.md` are the other two
campaigns.

**`docs/rotation.rst` is the derivation**, and `RotatingSource.hpp` defers to
it. What is here is what a maintainer needs: the measurements, the three errors
in Li & Zhu, and the traps.

**Nothing here changes the discretisation.** A rotating equilibrium is the same
equation with a different `F`, and `meq::RotatingSource` is a `meq::Source` —
which is why the `k+1` / `k+2` rates, the sign conventions and the Newton
machinery are all `CLAUDE_HDGGS.md`'s and are inherited rather than restated.

**Measurement tables live in `MEASUREMENTS.md`** under stable `M-nn` anchors.
**Do not renumber the anchors.**

## Toroidal flow: FL-0 to FL-8

**`meq::RotatingSource` solves the generalised Grad-Shafranov equation of
`refs/RotatingGK.pdf` (136)**, closed by its (96) and (97), for two species in
the local gauge `φ₀(R_ref) = 0`. `docs/rotation.rst` is the derivation; this
section is only what a maintainer needs. **Three or more
species is `Closure::RootFind`** — a safeguarded scalar Newton on (97) with
`φ₀`'s two `ψ`-derivatives by implicit differentiation — and
`meq::NormalisedRotatingSource` puts the profiles in normalised flux, where
`ψ_ax` is an unknown and the existing bordered Newton closes it.

**ROTATION IS REACHABLE FROM A TOML FILE (FL-8).** `[source] Type =
"rotating"` takes an array of `[[source.species]]` tables — mass, charge and a
temperature profile each — plus `Omega`, one density profile and `GGPrime`.
That array is **MEQ's first array-of-tables in the schema**, read by
`Table::getTableArrayOr()`, which names its elements `source.species[i]` so a
fault in the third one says so. `examples/rotating-rectangle.toml` is the
worked example and `examples/rotating-normalised.toml` the same thing in
normalised flux, where `ψ_ax` is an unknown and the bordered Newton closes it —
`makeSource` **throws** on a normalised config and `makeNormalisedSource` is
the other door, because handing a normalised source to the plain path would
converge to a different equilibrium rather than fail.

**AND ROTATION REACHES `ψ` ITSELF THERE, WHICH IS A MEASUREMENT RATHER THAN A
CLAIM.** Against the same configuration with `Omega = 0` and nothing else
changed, `‖ψ(ω) − ψ(0)‖/‖ψ(0)‖ = 1.2683e-01` in L2 over 4608 dofs, and
`max ψ` moves 9.755876e-02 → 1.079860e-01, up 10.7%.
`theDriverSolvesARotatingEquilibrium` re-measures both every run and gates the
shift at `> 5e-2`, so an edit that shrinks the pressure term fails loudly
instead of quietly re-vacuating the example. **It is not free**: it needs
`GGPrime` down from 2.0 to 0.8 so the pressure term is a real part of `F`
rather than a correction on `g g′` — 15 / 29 / **47** / 66 / 81 % of `F` from
`RMin` to `RMax` at `Omega = 4.0e5`, which is `M = 1.33` and squarely the sonic
regime RoPP is about.

**TWO PROFILE TABLES SHIP, AND THE REASON IS A TRAP.** Re-expressing `f(ψ)`
against `Ψ = ψ/ψ_ax` divides the abscissa by the axis flux and **multiplies the
derivative column by it**. `examples/rotating-density.dat` and
`rotating-density-normalised.dat` are the same profile written both ways; hand
one to the wrong configuration and it parses, solves and converges to a plasma
whose density gradient is out by a factor of ten. Both headers say so, and they
are also the only place in `examples/` that documents the `SplineProfile` file
format at all.

**(136) collapses to `F = μ₀ R² ∂p/∂ψ|_R + g g′`** with `p = Σ_s n_s T_s`,
because the `∂φ₀/∂ψ` terms cancel identically against quasineutrality. So the
residual needs `φ₀` and never its derivative; only the Jacobian does. **Two
species need no root find at all** — (97) is linear in `φ₀` after logs, giving
`C = ω²(Z₁m₂ − Z₂m₁)/(Z₁T₂ − Z₂T₁)` as the exponent both species share, exact
with the electron mass kept. **Three or more species are handled by the root
find**, `Closure::Automatic` picks between the two, and the ceiling is
`meq::maxSpecies = 8`, enforced at parse rather than at construction.
**Where every density vanishes at once** — a label where a table's profiles
vanish together, the box's precondition, which the cut rule reads exactly on
the label — (97) is `0 = 0` and the root
find would be `0/0`; it runs instead on the leading Taylor coefficients,
`n_s/t^q`, whose root is the limit (`theClosureTakesItsLimitWhereEveryDensityVanishes`).
The closed form reads no density and has no such point.

**A ROTATING SOURCE NEEDS `meq::Profile`'S THIRD DERIVATIVE LEVEL.**
`MHDSource` stores the *products* `p′` and `g g′`, so `F` is one evaluation and
`∂F/∂ψ` is one `prime()` — two levels. A rotating `F` is *already* `∂p/∂ψ` of
something built from flux functions, so the Jacobian spends a second derivative
of every input, and no reparametrisation avoids it. `doublePrime()` is a
**pure** virtual, so every subclass answers rather than one silently returning
zero. **The caveat is
real**: a Hermite cubic is `C¹`, so its second derivative jumps at every
interior knot — `the_second_derivative_jumps_at_an_interior_knot` asserts that
rather than pretending otherwise, and nothing has measured what it costs Newton.

## `ConfineToPlasma` reaches the rotating source

**`meq::NormalisedRotatingSource::f()` and `dFdPsi()` gate on
`insidePlasma()`, as `meq::NormalisedMHDSource`'s three gates do.** The key is
reachable from a file — `Config.cpp`'s Rotating branch accepts
`ConfineToPlasma` and calls `readPlasmaSupport()`, and `src/meq/Run.cpp` calls
`setPlasmaSupport( true )` on whatever normalised source it built — so a source
that ignored the flag would parse, report nothing and solve the unconfined
problem.

**AN UNGATED SOURCE IS WORSE THAN A MISSING ZERO, BECAUSE THE PROFILES EXTEND.**
`meq::SplineProfile` continues past its knot range from its end value and slope
and flattens within a tenth of the span, so an ungated source does not tail off
outside the plasma: it sits near its plasma-edge value out to the wall — on a
source with `gg' = 1`, `ψ_ax = 1`, `ψ_bnd = 0`, `f( R = 1, Ψ = −0.5 )` is
**1.0** ungated against the MHD source's **0**, a current density filling the
vacuum region.

**HALF A CONFINEMENT IS HARDER TO SEE IN AN ANSWER THAN NONE.** The element-level
half, `GradShafranovSolver::plasmaComponentWanted()`, reads `plasmaSupport()`,
so XP-1's flood fill masks whole elements whatever the source does; only the
pointwise gate inside the elements it keeps confines the rest. The shape is the
one `CLAUDE.md` catalogues under *A reserved key is only reserved on the paths
that call the refusal*: one source type reads a key directly where another goes
through a shared helper, so a test asserts the pairing on every source type.
`aConfinedRotatingSourceVanishesOutsideThePlasma` in
`tests/unit/RotatingSourceTests.cpp` is the test, mutation-checked — 30
failures with the two gates removed, none with them in.

**THE NORMALISATION COLUMN IS ANALYTIC.**
`NormalisedRotatingSource::normalisationDerivatives()` is
`meq::NormalisedMHDSource`'s algebra under `g → H`: the class is a pure wrapper,
`F = S H( Ψ )/span`, so the normalisation enters only through `Ψ` and the
overall `1/span`, and the closure's own derivative is already paid inside
`inner.dFdPsi()`. Outside the plasma both derivatives are zero. The bordered
Newton therefore never differences that column — a difference perturbs the
normalisation, which moves the edge, so it would straddle a kink rather than
measure a derivative, and the support can move.
`theRotatingNormalisationDerivativesAreAnalytic` in
`tests/unit/RotatingSourceTests.cpp` is the test.


## What is measured

**LI & ZHU CARRY THREE ERRORS, ALL OF THE KIND THAT CONVERGE BEAUTIFULLY.** Li & Zhu's (12)–(16) write `M₀²` where their prose
defines `M₀` as the group without a square root — the group is an energy ratio,
so it is a Mach number *squared*, and `RotatingSoloviev.hpp` names its member
`machSquared` and cites the exponent rather than their symbol. Their (9) carries
**two reversed signs**, on the `dΩ/dψ` and `dT/dψ` corrections, which
transcription, an unrelated numerical check and MEQ's own derivation each
confirm independently. **Neither of their
own benchmarks can see it**, because both have `dC/dψ = 0`. And their (6) omits
the `μ₀` their (9) carries.

**THERE IS AN INDEPENDENT IMPLEMENTATION OF (136) ON THIS MACHINE.** `../../freegs4e`'s
`ProfilesCentrifugalMirror` — driven by `../../geq`, a rotating-mirror wrapper —
implements Abel (136) closed by its (96) and (97), the same paper from the same
equations, in Python, by finite differences and Picard. So it and
`meq::RotatingSource` are two independent implementations of one equation, which
is a rarer thing than it sounds and is the outside check of the `C′(ψ)` gap.

`tools/geq-benchmark/` is the harness and
`tests/convergence/GeqSourceComparison.cpp` the acceptance, a registered ctest.
No solver runs on either side: the export writes a prescribed state and the test
evaluates MEQ's `F` at it against geq's own `μ₀ R Jtor`, which separates the
source from the discretisation and the iteration exactly. Both of MEQ's closures
are covered — two species takes `ClosedForm`, three takes `RootFind` and carries
`Z = 6`.

→ **[M-167](MEASUREMENTS.md#m-167)** — the state · the agreement · what the
residual is · the knot sweep · the gauge

**THE DISAGREEMENT IS THE REFERENCE'S, BY MEASUREMENT.** MEQ agrees with geq as
it ships to **2.223e-06** at two species and **6.338e-06** at three — stable,
reproducible and, by a knot sweep, *not* tabulation, all of which would be
equally consistent with a small fault in MEQ. The **reference measured against
itself** attributes it: `solve_quasineutrality_global` converges the `φ₀` field
to 5.5e-05 rms in `Σ Z_s n_s`, and recomputing **geq's own** `Jtor` with `φ₀`
solved pointwise moves it by **2.223068e-06** against MEQ's **2.223054e-06** —
six figures, with nothing of MEQ's in the first number. Against the tightened reference the
agreement is **5.98e-09** and falls about 4× per knot doubling, so **neither
implementation has an error floor of its own**.

**A FLOOR IS NOT A TOLERANCE UNTIL SOMETHING EXPLAINS IT**, and the only
experiment that can attribute a residual to one side of a comparison is a
measurement of the reference against itself.

**IT IS THE OUTSIDE CONFIRMATION OF THE `C′` CHECK.**
`tests/analytic/VaryingCentrifugal.hpp`, which closes the gap, is manufactured
and shares an author and a reading of the paper with MEQ. geq's state drifts `C`
by **7.58×** against that fixture's 2.50×, and nothing in it comes from MEQ.

**Both run here**, in MEQ's own benchmark venv at
`tools/freegs4e-benchmark/venv` with `geq/src` on `PYTHONPATH`; geq's own
`tests/test_jtor_abel.py` passes. The venv carries `pint` and `xarray`, which
`geq.utils` and so `geq.fast_species` need; nothing in the (136) path does. **geq's `CLAUDE.md`
names a conda env and `/Users/...` paths and is another machine's recipe**;
it does not mean geq is unrunnable here.

## The free-boundary mirror: MR-0 to MR-5

**MEQ SOLVES A ROTATING MIRROR FREE BOUNDARY AND AGREES WITH geq TO geq'S OWN
RESOLUTION** ([M-263](MEASUREMENTS.md#m-263)), and runs it from a file
([M-264](MEASUREMENTS.md#m-264)). `docs/rotation.rst`, *A magnetic mirror* and
*The gauge*, is how a mirror is posed — the standing assumption on the exterior,
the two labels at points, the box support in `( Ψ, z )`, the two midplane gauges
and the mirror's stabilisation — and `docs/configuration.rst`, *A mirror's
support*, has the keys and what is refused beside the box.
`tools/geq-benchmark/README.md` is the comparison protocol and what the
reference changes in geq; `CLAUDE_DRIVER.md` has the driver's branches beside
the box. What is open is `TODO`'s *The free-boundary mirror: what is still
open*.

| stage | what it built or answered | where |
|---|---|---|
| MR-0 | `ρ_Γ` and `N`: with `Γ` outside the machine the exterior is admissible at every Mach number ([M-169](MEASUREMENTS.md#m-169)), and the copper, not the plasma, sets `N` — `ρ_Γ = 3.0`, 32 modes ([M-260](MEASUREMENTS.md#m-260)). The diagnostic: the fraction of `∫\|F\|/R` the answer puts beyond `Γ`, warned above 1e-4, exactly zero on both shipped mirrors ([M-310](MEASUREMENTS.md#m-310)) | `GradShafranovSolver::checkExteriorSource()`, `meq::exteriorSupportIntegral()`, `ExteriorSourceCheck::warningFraction`; `source_outside_gamma_fraction` in the `.nc` |
| MR-1 | the support as a box in `( Ψ, z )`, `0 < Ψ ≤ 1` and `\|z\| ≤ z_edge`, the source vanishing on all three sides; XP-1's fill off under it as a stated branch; the current density the cutoff cuts through reported ([M-258](MEASUREMENTS.md#m-258)) | `meq::PlasmaSupportShape::Box`, `NormalisedSource::setPlasmaSupportShape()`, `plasmaComponentWanted()`, `checkAxialCutoff()`; `MirrorSupport`, `RotatingSourceTests`, `SourceViewTests`, `CoilsTests` |
| MR-2 | `ψ_ax` pinned at a prescribed point by `setBoundaryFluxPoint()`'s row; at a tokamak's located axis it is `LocatedAxis`'s equilibrium, quadratic where that is linear | `AxisConstraint::PrescribedPoint`, `setAxisFluxPoint()`; `PrescribedAxisPoint`, `SolverContract` |
| MR-3 | the vacuum mirror through MEQ: geq's packs meshed inside `Γ = 3.0`, `ψ` at `k + 1` against `meq::coilPsi()`, and against geq to geq's own coil model ([M-260](MEASUREMENTS.md#m-260)) | `VacuumMirror`, `MirrorMachine.hpp`, `tools/geq-benchmark/export_vacuum.py` |
| MR-4 | the free-boundary rotating mirror against geq, in the mode geq solves in. **MR-4a** the reference: direct free boundary, profiles vanishing at the labels at orders 2 and 3, `φ₀` tightened, `N_D` held ([M-261](MEASUREMENTS.md#m-261)); **MR-4b** MEQ converges on it from the vacuum, quadratically, with a negative span; **MR-4c** MEQ against itself in `h` and `k`, in L2 over the plasma box ([M-262](MEASUREMENTS.md#m-262), [M-781](MEASUREMENTS.md#m-781)); **MR-4d** MEQ against geq at 129², 257² and 513² as a matrix, the difference falling at geq's rate, with shipped geq's bias as the control ([M-263](MEASUREMENTS.md#m-263)) | `RotatingMirror` (`solve`, `resolution`), `tools/geq-benchmark/export_rotating.py` and `reference/rotating/` |
| MR-5 | the mirror from a file: `[boundary.electrode]` (`ψ_inner`), `SupportShape = "box"`, `AxialEdge`, `AlignPlasma`; the driver reproduces the library to the bit ([M-264](MEASUREMENTS.md#m-264)), adaptively under a judged estimator ([M-279](MEASUREMENTS.md#m-279)), on the card ([M-280](MEASUREMENTS.md#m-280)), and with no retry rung beside the box ([M-277](MEASUREMENTS.md#m-277)) | `examples/mirror-rotating.toml`, `ConfigTests`' `mirror_keys`, `RotatingMirror` (`driver`, `adaptive`, `device`); `CLAUDE_DRIVER.md` |

**THE BOX RUNS ON THE EXACT CUT RULE** (`EDGE-NEWTON-PLAN.md` §1.9, CE-8):
`[discretisation] CutRule`, true by default beside a box, has
`GradShafranovSolver::setCutPlasmaEdge()` read both labels as edges, each
with its own `[F]` and border edge part, `ψ_inner`'s in the axis slot; an
element both labels cut stops the solve by name
(`meq::DoublyCutElementsError`), and under `[adaptivity]` the loop refines it
and solves the cycle again (the driver's exit 2 without). The box's ends are
the planes `|z| = AxialEdge`, meshed: `meq --mesh-command` emits each end as
a polygon from the axis through `PlasmaRMax` to the arc
(`meq::throatPlane()`, halfdisc.py's `--throat-polygon`), the vacuum beyond
them is element attribute 40, and the run keeps the source off it by element
(`setPlasmaExclusion()`, `NormalisedSource::setAxialBoundByElement()`). A
mesh whose ends are the plane over the plasma box alone is refused if any
element straddles it.
`NormalisedRotatingSource` admits the cut rule in either gauge, and the
midplane gauge's knot columns read it
(→ [M-472](MEASUREMENTS.md#m-472) to [M-476](MEASUREMENTS.md#m-476),
[M-691](MEASUREMENTS.md#m-691)). Under `--device` the cut rule is
`meq::DeviceCutRoute`'s for an mhd box, both labels and the meshed throat
included (CE-6); a rotating mirror, whose source has no device form, is
refused there by name and runs with `CutRule = false`. Every box run
prints the throat's `μ₀ a |j_φ|/B` and the field's angle to the ends, and
warns above `[source] ThroatWarningRatio`.

The two midplane gauges and the mirror's stabilisation carry no stage label:
`Gauge = "midplane"` ([M-278](MEASUREMENTS.md#m-278),
[M-283](MEASUREMENTS.md#m-283)), `Gauge = "vacuum-midplane"`
([M-281](MEASUREMENTS.md#m-281), [M-282](MEASUREMENTS.md#m-282)) and
`meq::MirrorStabilisation` ([M-291](MEASUREMENTS.md#m-291),
[M-293](MEASUREMENTS.md#m-293), [M-294](MEASUREMENTS.md#m-294)), below;
`RotatingMirror`'s `midplane`, `vacuum_gauge`, `border` and `route` suites.

**WITH `Γ` OUTSIDE THE MACHINE, MEQ'S SEMICIRCULAR EXTERIOR IS ADMISSIBLE**
for a machine whose flux tube leaves the domain (MR-0,
→ [M-169](MEASUREMENTS.md#m-169)): no current lies beyond `Γ` at any Mach
number, and lower Mach costs only modes. *An admissibility test is a statement
about where `Γ` was put, not about the machine*, and a threshold measured at one
arbitrary value of a free parameter is a statement about that value. The
diagnostic counts only the exterior support connected to `Γ`, because the box
has no radial bound off the mesh and the labels recur on the midplane far out
beyond the expander, where the centrifugal source is not finite.

**IF `Γ` EVER HAS TO SIT CLOSE** — a mesh budget, or a machine whose plasma
genuinely leaves the domain — the extension that fits is FB-7's split
generalised. `ψ = ψ_ext + ψ̃` holds for any known exterior current, not only a
coil's: the iterate's own exterior plasma current, evaluated from the exterior
model, would have its field on `Γ` added to both halves of the datum together,
which FB-7 warns must happen together or not at all. It needs a quadrature over
an unmeshed region, so it is built only if a measurement says `ρ_Γ` cannot
move; [M-169](MEASUREMENTS.md#m-169) has the irreducible error at a close `Γ`
that it would buy back.

**The coils are meshed inside `Γ = 3.0`**, so `ρ_Γ` is set by the copper and
not the plasma (`CLAUDE_FB.md`, FB-7). **`Ψ = 1` is a moving edge of the box**,
so a mirror's `F` keeps the design order only where it vanishes at the inner
label as well as the outer one (`docs/rotation.rst`, *A magnetic mirror*),
which is how MR-4 writes its profiles and transfers geq's; on the exact cut
rule a jump there costs the order, `ψ_h` at `min( k + 1, j + 1.5 )`, and
nothing else (CE-8, M-472, M-473). **On MR-4's case** ([M-262](MEASUREMENTS.md#m-262)): the bordered Newton converges with a negative
span from a vacuum guess, undamped; geq's `N_D` hold works inside geq; the
stopping target, relative to the cold residual, is not loose against the
plasma's own flux; and zero initial exterior coefficients cost nothing.

**RECONCILE THE `φ₀` GAUGE FIRST — IT IS NOT A DETAIL.** MEQ pins
`φ₀(ReferenceRadius, ψ) = 0`, one condition per flux surface. geq pins **one
point globally**, at `ψ_n = 0.5` on the midplane. `N_s(ψ)` absorbs the difference
through `exp(Z_s e δ/T_s)`, so **the two codes' tabulated densities mean
different things** until it is fixed. Compare `n_s(R,z)` and `F`; never `N_s(ψ)`.
Smaller traps beside it: geq wants `T` in **eV** and MEQ in **Joules**; geq
derives `ω` from a Mach number or a voltage and re-derives it every Picard step,
so its `omega_profile` callable is the only way to hand both codes the same
`ω(ψ)`; and geq sets `gg′ ≡ 0` unconditionally, which on MEQ's side means
`GGPrime = 0` and the trivial-branch warning in
`examples/rotating-rectangle.toml`. **And geq's Mach number is not
M-167's**: geq's `M = ωR/√( 2T_i/m_i )` is M-167's `M`, on `T_e`, divided by
about 1.55, so geq-Mach 2 and 4 are M-167's 3.1 and 6.2.

**A MIRROR CAN TAKE THE OTHER LOCAL GAUGE**, `[source] Gauge = "midplane"`:
`φ₀ = 0` where each surface crosses `z = 0`, so the densities are midplane
densities and stay within a double at high Mach with impurities, which the
fixed radius does not (`docs/rotation.rst`, *The midplane gauge*,
→ [M-278](MEASUREMENTS.md#m-278)).
Three traps from building it. **Read the midplane flux off `q`, not `ψ_h`**:
`ψ_h` jumps between elements by more than the plasma's own flux on a coarse
mirror mesh, and a crossing table built on it stalls Newton. **The crossings
are border unknowns**, `R₀` at 32 knots in `Ψ` by default
(`GradShafranovSolver::setMidplaneGaugeKnots()`), and Newton is quadratic; a
table frozen within each iteration makes it linear, at a contraction that grows
with the pressure. **The gauge's coupling is not what caps a dense plasma**: a
held table with nothing moving stalls at the same peak density and merit as the
bordered gauge (→ [M-283](MEASUREMENTS.md#m-283),
[M-285](MEASUREMENTS.md#m-285)); the stabilisation, below, is what lifts it.
**A nearer start does not pay**: the same densities solved first on the
vacuum's crossing held save one bordered step of three at most and cost more
than they save (→ [M-284](MEASUREMENTS.md#m-284)). **A density flat at a
label is not flat at fixed `R`** under this gauge where `ω` is non-zero there.

**THE FIXED-RADIUS EXPONENT IS AN UPPER BOUND, ABOUT TWICE THE REAL ONE**, which
is why the fixed radius still carries MR-4's two species.
`m_s ω²( R_ref² − R_mid² )/2T_s` is the `φ₀ = 0` limit; with the electrons in,
quasineutrality makes the deuteron's exponent the shared
`m_D ω²ΔR²/( 2( T_e + T_i ) )`, the form [M-167](MEASUREMENTS.md#m-167)
measured, and carbon's is exactly six times deuterium's, the two having the same
`Z/m`. Before a double overflows, what stops a three-species mirror at high Mach
is the Hermite table, whose relative error is `( E′h )⁴/384` on an exponent of
slope `E′`: thousands of knots for carbon at `M = 6`. So the midplane gauge is
the route for three species at high Mach, not a precondition for every mirror.
`R_ref` is already at its range-minimising value, so no tuning of it helps.

**THE MIDPLANE GAUGE DOES NOT MAKE geq'S BENCHMARK EASIER.** MEQ's `n_s0` and
geq's `N_s` are not one quantity up to geq's global offset: under MR-4a's hold
geq's `N_s` are its zero-potential densities, not midplane ones, so geq's plasma in the midplane gauge is geq's
quasineutrality solved at each surface's crossing on geq's 513² state: an
output, `nmid_*.dat`, beside geq's answer, and farther from `N_s` than the
fixed-radius transfer. `theGaugeTransferIsLoadBearing` is pointed at the
fixed-radius gauge by name and asserts the refusal under the midplane gauge too
(`tools/geq-benchmark/README.md`).

**AND A FIXED CURVE IS A GAUGE TOO**, `[source] Gauge = "vacuum-midplane"`,
`RotatingSource::Gauge::FixedCurve`: `φ₀ = 0` on the vacuum's crossing
`R_0vac( Ψ )`, installed once by `GradShafranovSolver::installVacuumGauge()`
from `ψ_c` and a zero remainder, normalised by `ψ_c` at the label points, and
never refreshed. `F` is pointwise again and Newton quadratic; the transfer to
the solved crossing is only the plasma's own displacement of its surfaces
(→ [M-281](MEASUREMENTS.md#m-281)). Three things to know. **The
vacuum is `ψ_c`**, so the gauge is refused without `[conductors]` subtracting.
**`F` at the labels is read before the solve** —
`RotatingSource::labelCheck()`, each label swept only over the radii its surface
reaches, `meq::labelTolerance` of the peak — and refused as a configuration
error only with the cut rule off (`CutRule = false`, a rotating box under a
Device), where the Jacobian has no edge term for the jump; on the exact cut
rule the jump costs only the order. Under the midplane gauge the same reading
can only be made on the answer, which the driver reports, warning above the
tolerance. **The pressure cap is not the freeze**: on the
vacuum's curve, with an exact Jacobian, three species at `M = 6` stall on the
coarsest mesh at the density where the midplane gauge does and converge on the
finer ones at constant `τ = 1`. **That cap is the HDG stabilisation's, not the
plasma's**: an element-local fold at constant `τ = 1`, which is why **a box
support defaults to the mirror's stabilisation**, `τ = 3/max(R, 0.1 m)`
(`meq::MirrorStabilisation`, the one place its two numbers are written —
`Config` reads it for the driver and `MirrorMachine.hpp` for the fixtures).
Under it the coarsest mesh reaches the posed problem's own, mesh-converged fold
near 4.16e19 to about 1% (`CLAUDE_HDGGS.md`, *A constant `τ` folds inside one
element*, → [M-291](MEASUREMENTS.md#m-291),
[M-293](MEASUREMENTS.md#m-293)). **Two stalls look alike and are not**: 2e19
on level 0 is the discretisation's in both gauges, and the mirror's default
solves it; 5e19 on this curve is past the plasma's own fold and nothing
numerical does — while the SAME tables under the midplane gauge, a different
plasma, converge at 5e19 on the coarsest mesh, which the suite asserts, and fold only where `τ` does, linearly in `τ₀` and near 2.15e20 at
`τ₀ = 3`. A tokamak keeps constant `τ = 1`; beside the box `Tau` without
`TauScaling` is refused, since it could be either `τ` or `τ₀`.
A ceiling is located by creeping up the primary branch in small steps, since a
long continuation jump near either fold can land on an up-down asymmetric
branch. **A cold start reaches about 0.75–0.85 of its rung's fold**: GF1, at
ten times that pressure, folds at 1.25–1.30 of its density on L1 `k = 3` and
the vacuum start stops between 0.9 and 1.0, while `τ₀ = 10` lifts it clear
(→ [M-345](MEASUREMENTS.md#m-345)).
Every rotating mirror's `.nc` carries `midplane_n_<species>` on the
solved crossing (→ [M-282](MEASUREMENTS.md#m-282)).

## The `C′(ψ)` gap, and the mutation tests

**THE `C′(ψ)` GAP IS CLOSED BY A MANUFACTURED FIXTURE, AND NO PUBLISHED
BENCHMARK CAN CLOSE IT**; the independent *implementation* in geq confirms it at
7.58× the drift, [M-167](MEASUREMENTS.md#m-167).
`C` constant is what collapses Maschke &
Perrin's (4.6) to its (4.8) and makes the equation solvable at all, so a varying
`C` is exactly what has no closed form — the route is manufactured by necessity
and there is no point looking for another paper.
`tests/analytic/VaryingCentrifugal.hpp` and
`tests/convergence/VaryingCentrifugalConvergence.cpp` are it.

**THE CONSTRUCTION RUNS BACKWARDS FROM `C`, AND THAT IS THE DESIGN DECISION.**
Choosing `ω` and the temperatures and reading `C` off leaves it a ratio whose two
derivatives are awkward to state; prescribing `C(ψ)` as a quadratic and deriving
`ω = √( C D / K )` from (97) makes `C`, `C′` and `C″` two lines each and leaves
the temperatures free. `C` then drifts **2.50×** over the sweep with `C″ = 2.00`
exactly, the densities vary **33.8×** across the box, and the two
implementations agree at **7.13e-16 in `F`** and **5.26e-16 in `dF/dψ`**:

**AND TWO TRANSCRIPTIONS AGREEING ONLY PROVES THE COPYING WAS CONSISTENT**, so
the fixture carries a second route to its own pressure: `potentialByBisection()`
solves (97) by bisection with **`C` appearing nowhere**, and differencing it
reaches the closed form's derivatives. A slip shared between MEQ's `C`-chain and
the fixture's would pass the pointwise comparison and fail this one.

**THE GAP IS `C′` AND `C″`, NOT `C`.** `RotatingSourceTests`'
`thePressureMatchesTheIsothermalClosedForm` writes the exponent out by hand and
pins `pressure()` and `densityExponent()` against it to **1e-14**, at profiles
whose `C` drifts 1.21× — so **`C` itself is independently pinned**, and
`RotatingNewtonConvergence` runs at `C′ ≠ 0` as well. `C′` and `C″` enter
nothing but `dp/dψ` and `d²p/dψ²` — that is, nothing but `f()` and `dFdPsi()` —
and without the fixture only central differences at 1e-6 to 1e-7 check them,
which catch an `O(1)` error and miss a term smaller than the differencing floor.

**THE FIXTURE ALSO COVERS THE CHARGE WEIGHTING.**
`closedFormState()` is built on `Z₁T₂ − Z₂T₁`, `Z₁m₂ − Z₂m₁` and `m₁T₂ − m₂T₁`,
and **every two-species rotating configuration in the tree runs at `Z = ±1`**,
where those collapse to `T₁ + T₂` and `m₁ + m₂`. `Z = 6` appears only in
three-species sets, which take `RootFind` and never form the closed-form
combinations at all. **A closed form that wrote the plain sums would have passed
everything in this tree.** The fixture is at `Z₁ = +2`, where `Z₁T₂ − Z₂T₁` is
40.0% away from `T₁ + T₂` — nine orders above the tolerance — so the agreement
above says the *weighting* is right and not only the chain rule.
`theChargeWeightedCombinationsAreNotPlainSums` records it.

**THE MANUFACTURED SOLVE IS REACHABLE AND ITS VALUE IS NARROW.** `meq::Source`
is `f( R, z, ψ )`, so a test-local source adds a `ψ`-independent remainder built
from **the fixture** rather than from MEQ's own `f()` — which is what
`RotatingNewtonConvergence` does, and is why there `ψ_e` stays exact whatever
`f()` computes. Rates are 1.999 / 2.997 / 3.999 in `ψ` at `k = 1, 2, 3`, Newton
three steps throughout. The pointwise sweep is nine orders sharper, so the solve
is not what closes the gap; what it reaches is the **assembly** — `SourceIntegrator`
evaluating this source and its Jacobian at quadrature points, at `Z₁ = +2` and a
quadratic `C`.

**THE +5% MUTATION REPRODUCES ON A THIRD SOURCE.** Perturbing `dFdPsi` by 5%
leaves both `L2` errors unchanged to seven figures and moves the observed Newton
order 1.792 → 1.173 and the count 3 → 4. **1.792 is not a shortfall**: the first
step already takes 500× off the residual, so the best triple straddles the
pre-asymptotic step — `r₂/r₁² = 1.2e-02` says the iteration is quadratic and
there is simply no clean tail. The threshold was calibrated between the two
readings rather than copied.

**`ψ`-DEPENDENT `T` AND `ω` ARE NOT PART OF THAT GAP, AND THE TWO ARE
WORTH KEEPING APART.** Maschke & Perrin's §4 leaves `T(ψ)` free and `ω(ψ)` with
it, so `MaschkePerrinConvergence.cpp` drives `meq::RotatingSource` on five
varying profiles against a closed form. **`C′ ≠ 0` is what remains**, and no
exact solution can reach it — see *Maschke & Perrin is the second exact rotating
benchmark*.

**THE +5% MUTATION ON THE ROTATING CASE REPRODUCES THE STATIC RESULT EXACTLY.** Perturbing `RotatingSource::dFdPsi` by 5% leaves every
L2 error and every convergence rate unchanged **to all seven digits printed**, at
`k = 1, 2, 3`; Newton goes 3 iterations to 6, observed order 1.980 to 1.055, and
the assembled-Jacobian check 3.5e-11 to 2.1e-04. So the rate tables FL-4 rests on
are blind to the defect, and the Jacobian check and the order are what see it.

**THREE TRAPS OF FL-5 TO FL-7, ALL OF THE SAME SPECIES.**

**A control on the reference curve is blind to the entire rotation chain rule.**
The gauge pins `φ₀(R_ref) = 0`, so at `R = R_ref` the exponent and *both* its
`ψ`-derivatives vanish and `∂²p/∂ψ²` collapses to `P₀″(ψ)` — the answer a
non-rotating source gives. A check that `∂F/∂ψ` varies with `ψ`, placed there,
read 0.333 against 7.300 at the outboard edge. **The one radius where the gauge
is exact is the one radius where a rotating source is indistinguishable from a
static one.**

**The best observed Newton order is not the order.** The bordered history opens
6.24e-02 → 4.01e-02 → 7.44e-03, whose "order" reads **3.81** — the iterate
walking into the basin. Asserting on the best triple would pass on that and keep
passing with a Jacobian degraded enough to destroy the tail. The assertion is on
the last triple above the round-off floor and is bounded **both** sides: 1 is a
broken Jacobian, 3.8 is an artefact.

**A comparison against an exact zero has no relative tolerance.** `φ₀` vanishes
identically on `R = R_ref`, and identically everywhere at `ω = 0`, so the
root-find-against-closed-form check compared 1e-33 with 0.0 and failed at every
such point. The floor is the problem's own energy scale, not one read off the
configuration, which fails at `ω = 0`, where that scale is itself zero.

## Maschke & Perrin is the second exact rotating benchmark, and what it buys is the SOURCE and not the discretisation

`tests/analytic/MaschkePerrin.hpp` and `tests/convergence/MaschkePerrinConvergence.cpp`.

**ITS §4 IS (136)'S ISOTHERMAL CLOSURE, NOT AN ADIABATIC ONE, DESPITE THE `γ` IN
ITS EQUATIONS.** `refs/MaschkePerrin.pdf` — *Plasma Physics* **22** (1980) 579, not the Phys.
Lett. A 102 (1984) everyone cites — carries two solutions, and its **§4** takes
the temperature as a surface quantity and is (136)'s isothermal closure. `γ`
appears there once, only inside `γΩ²`, whose job is to convert between the
adiabatic sound speed of (4.11)'s Mach number and the isothermal one the
equation actually knows, so it cancels out of the solution: **every `γ` works,
not just `γ = 1`**, and `γΩ²` is the isothermal Mach number squared at `R₀`. Its
**§3**, the actual polytrope, carries a **power law** where §4 carries an
exponential and is **not** ours. Three closures that look alike are this
project's standing hazard. `μ₀` is restored by `p_SI = p_M&P/μ₀`, the paper working in
`j = ∇×B`.

**THE PDE IS LI & ZHU'S RENAMED.** Read (4.10) against Li & Zhu's (12):

```
Δ*ψ = −p₁ r² exp[ M₀²( r²/R₀² − 1 ) ] − F₀           Li & Zhu (12)
Δ*ψ = −( P/R₀⁴ ) r² exp[ m r²/2R₀² ]   − M/R₀²       M&P (4.10),  m := γΩ²
```

— the same equation, differing by a constant absorbed into the amplitude; and
(4.17)'s harmonic terms `1`, `R²`, `X²R² − R⁴/4` are three of Li & Zhu's four,
with the same exponential particular solution. **So a convergence study on it is
a restatement of `RotatingSolovievConvergence.cpp`**, and anything claiming this
fixture is a second independent test of the *discretisation* is wrong.

**WHAT IT BUYS IS THE ONLY EXACT SOLUTION MEQ HAS WITH `T′ ≠ 0` AND `ω′ ≠ 0`.**
(4.7) constrains only the **ratio** `ω²/(R̄T)`, leaving `T(F)` an arbitrary
surface function and `ω(F)` following it through (4.13). Every other closed-form
check of `meq::RotatingSource` in this tree runs at **constant** `T` and
**constant** `ω` — `RotatingSourceConvergence.cpp`'s species carry
`ConstantMassProfile` for both, because Li & Zhu's Solov'ev case holds `T₀` and
`Ω₀` constant and no closed form survives otherwise. What checks the varying
case is a central difference of MEQ's own `f()`, which **cannot see a term
missing from both `f()` and `dFdPsi()`**.

In MEQ's language §4 is exactly two conditions: **`C(ψ)` constant** (that is
(4.7)) and **`p₀(ψ)` linear** (that is (4.9)). Satisfying both while leaving
every profile varying takes one shape function `θ(ψ) = 1 + σψ`, with
`T_s = τ_sθ`, `ω = ω₀√θ` — which **is** (4.13) — and `n_s0 = c_s N(ψ)/θ` with
`N` linear and `Σ Z_s c_s = 0`. **Five profiles varying, and their variations
cancel to a source independent of `ψ`.** Measured over the benchmark box:

| | |
|---|---|
| `meq::RotatingSource` against (4.10) | **4.3e-16** relative |
| `dF/dψ`, which (4.9)'s linear `p_T` makes zero | **2.6e-15** |
| the shared exponent's drift with `ψ`, i.e. (4.7) | **2.2e-16** |
| the terms cancelling inside `μ₀r² d²p/dψ²` | **1.957**, so the zero above is not vacuous |
| the same with (4.7) **broken** | **2.9e-01** and `dF/dψ = 5.8e+00` |

and the production source drives the solve to **1.996 / 2.997 / 3.998** in `ψ`
and 1.987 / 2.989 / 3.989 in `q`, Newton taking **1** step everywhere.

**IT DOES NOT CLOSE THE `C′(ψ)` GAP AND NO EXACT SOLUTION CAN.** `C` constant is
precisely what collapses (4.6) to (4.8); a varying `C` is what makes the
equation unsolvable in closed form. `tests/analytic/VaryingCentrifugal.hpp` is
what closes it, and it is manufactured for exactly this reason — see *Toroidal
flow* above.

**THE GEOMETRIC CONSTANTS NEED THEIR OWN CHECK, AND SUBSTITUTION INTO THE PDE
CANNOT SUPPLY IT.** `C` of (4.18) and `ε_a` multiply `Δ*`-**harmonic** terms, so
a wrong one leaves `F`, `Δ*ψ` and every rate exact — `Soloviev.hpp`'s lesson on a
different paper. (4.19)'s axis ellipticity is the independent statement:
separately published, recoverable from `ψ`'s own Hessian, reading **2.297442550
against 2.297442541**. Mutating `C` is caught by that case and by nothing else in
the file — the `Δ*` scan and all four rate tables stay green, which is the
property being relied on rather than an accident. **(4.19) holds only at `M = 0`**,
the poloidal-current term moving `∂²ψ/∂X²` and not `∂²ψ/∂R²`: at `M = 0.3` the
true elongation is 1.767 against (4.19)'s 2.297, and that 23% is asserted as a
control so the scope is not a footnote.
