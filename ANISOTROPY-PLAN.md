# Anisotropic pressure, in MEQ, against geq

**Item 13 of `ROADMAP.md`. AN-7 is high priority, ahead of its order (the
user, 2026-12-26)**, and is MEQ on a distribution function it is
given: AN-7a to AN-7e are done, and AN-7f but for GFFP's half. AN-0 to AN-5 are
done and AN-6a to AN-6h done or answered. **What is left is *After the first
version*, at the end of AN-7, and GFFP's half.** *Stages* below says what each
is.

**The target**: MEQ solves the anisotropic generalisation of RoPP (136) on the
free-boundary rotating mirror. The answer is checked against geq's
`PrescribedAnisotropy`, which freegs4e's `ProfilesCentrifugalMirror` folds into
its `Jtor`. The machine and the gauge are the free-boundary rotating mirror's,
`docs/rotation.rst`, *A magnetic mirror* and *The gauge*, and the comparison
protocol is MR-4's (`CLAUDE_FLOW.md`, `tools/geq-benchmark/README.md`); this
plan reuses all three. `CLAUDE_FLOW.md` is the rotating
source. `MEASUREMENTS.md` holds the tables.

**The reference is pinned**: `refs/AlphaGK.pdf`, eq (6.18). It is an
unpublished draft, and `refs/Refs.md` carries what it says, its two typos
(confirmed by the first author), and the check that exposes them. geq and freegs4e cite a later version's numbering,
Appendix B, (B18).

## The equation, in MEQ's convention

```
−∇̄·( (1 − Δ)/R ∇̄ψ ) = F/R

F = μ₀R² Σ_s ∫d³w m_s w_∥² ∂F_s/∂ψ|_{ε_s, μ_s}
  + μ₀R⁴ ω ω′ Σ_s m_s n_s
  + Ī Ī′/( 1 − Δ )

Δ = μ₀ Σ_s ( p_∥s − p_⊥s )/B²
```

The left-hand side is (6.18)'s, because `R ∇̄·( (1−Δ)/R ∇̄ψ ) =
(1 − Δ)Δ*ψ − ∇̄Δ·∇̄ψ`. `F` is (6.18)'s right-hand side, negated and in SI, with
the rotation term's `R⁴` that the draft drops. **At `Δ = 0`, with every species
Maxwellian, `F` is `docs/rotation.rst`'s `F` term for term**: (6.19) is the
bracket, and `Ī` is `g`.

**Every species may carry a `Δ_s`.** The draft sums over its energetic species
because of its ordering. An equilibrium has no such restriction: a species is
whatever `F_s` it has, a Maxwellian is the case `Δ_s = 0` with (6.19) as its
integral, and nothing in the equation tells a thermal species from a fast one.
**So MEQ has no "fast species" concept.** A population with its own
distribution is its own species. geq's `fast_fraction` is bookkeeping for
carrying fast ions inside the bulk density, and it is translated once, at the
reference (AN-4), rather than built into MEQ.

**The source is at fixed `( ε, μ )`, not at fixed `B`** (page 14), because `ε`
carries the centrifugal energy. MEQ names it for what it is. freegs4e's
`dp_par/dpsi|_{B,Psi}` is that misnaming.

**`B` enters through `Δ`.** With `g = 0`, `B = |∇̄ψ|/R`. With a toroidal field,
`B² = |∇̄ψ|²/R² + Ī²/( R²(1 − Δ)² )`, so a `Δ` that depends on `B` is implicit
in itself. **The mirror has `g = 0` and avoids this entirely**, which is one
reason the mirror comes first and the tokamak is not on this plan's path.

## What changes in MEQ

### 1. The flux mass, and with it the meaning of `q`

`GradShafranovSolver::buildForms()` puts `( R q, v )` in `MixedSystemForm`'s flux
mass, the inverse of the diffusion coefficient `1/R`, with `q = (1/R)∇̄ψ`. The
anisotropic operator makes that `( R/(1 − Δ) q, v )`, with
`q = ( (1 − Δ)/R )∇̄ψ`.

* **`Δ` depends on `ψ`**, through `Ψ` and therefore through both labels, and
  later on `B = |q|/(1 − Δ)`. **So the flux mass becomes non-linear and couples
  to the potential.** MEQ uses only the potential-mass non-linear slot today
  (`GetPotentialMassNonlinearForm()`). The installed MFEM has the block slot,
  `MixedSystemHybridization::SetBlockNonlinearIntegrator()`, and a block form forces
  `LocalOpType::FullNL`. **`FullNL` has no factored Schur complement**
  (`mixed_system_hybridization.hpp`, beside `LocalOpType::FluxNL`'s), so every element
  solve gets dearer; that cost is open (*Open*, below).
* **The linear `( R q, v )` leaves the bilinear form whole** once the law is
  on (AN-2a). *A nonlinear potential mass and a linear one do not mix* is the
  trap on the potential side (`CLAUDE.md`, *Traps*); the flux side is assumed
  to share it, unmeasured.
* **Every consumer of `q` reads it as `(1/R)∇̄ψ` on the isotropic path.**
  AN-1's audit table says what each does under an anisotropy.

**The route not taken: geq's.** geq keeps `Δ*` and moves the anisotropy into
the current, `∇Δ` lagged one Picard step. Its divergence form is the same idea
with no division. MEQ's whole method is a Newton on an exact Jacobian, and
freegs4e measures the lag failing at `Δ = +0.2` (a limit cycle). So MEQ puts `Δ`
where the operator has it. **This is declined on argument, not on
measurement.** If `FullNL`'s cost proves prohibitive, the lagged source is
the fallback to measure against it.

### 2. Coil subtraction stops being free

The shipped mirror subtracts geq's 20 filaments. Under the vacuum operator
`ψ_c` is annihilated. Under the anisotropic one it is not, wherever `Δ ≠ 0`.

Write `q = q_c + q_r`, with `q_c = (1/R)∇̄ψ_c` the vacuum flux, divergence-free
away from the filaments. The divergence equation of the remainder is unchanged.
Its flux equation gains a known load:

```
( R/(1 − Δ) ) q_r − ∇̄ψ_r = −( Δ/(1 − Δ) ) ∇̄ψ_c
```

The load is supported where `Δ` is, which is inside the plasma and away from
every filament. It is non-linear in `ψ` through `Δ`. **`Δ` and `B` read the
total flux**: `B = |q_r + q_c|/(1 − Δ)`.

AN-0 checks it by substitution (`tools/anisotropic_equation.py`). In
`MixedSystemForm`'s `u = −q` (`CLAUDE_HDGGS.md`) the remainder's dual flux is
`R/(1 − Δ) u_p − (Δ/(1 − Δ))∇̄ψ_c`, and AN-3b measures it
(→ **[M-334](MEASUREMENTS.md#m-334)**).

### 3. The source

`NormalisedRotatingSource` gains, per species:

* **`Δ_s`**, prescribed;
* **the species' source integral**, prescribed, in place of its Maxwellian
  bracket. A Maxwellian species keeps the bracket, and `Δ_s = 0`.

The rotation term keeps every species' density. That matches the draft's
(6.17), which carries `m_α n_α R² ω ω′` for the energetic species too. It also
matches freegs4e, which leaves the rotation term unscaled on purpose.

Prescribed means a function of `( Ψ, R, z )`, and of `B` from AN-6a. A kinetic
closure is a later consumer of the same interface: geq's `KineticClosure`
tables from mirrorfp at AN-6e, and MaNTA's distribution function at AN-7.

### 4. The stabilisation

A box support defaults to `τ = 3/max(R, 0.1 m)`, measured for the coefficient
`1/R` (M-293). The coefficient becomes `(1 − Δ)/R`, and `τ(1 − Δ)` is the
obvious candidate, `setStabilisationFollowsAnisotropy()`. **The `τ` precedents
(M-292, M-293) say to measure it and not to assume it**: on the mirror at
`δ₀ = −0.3` it moves the ladder's differences by under 1e-3 of themselves, so
it is off by default (AN-3a).

### 5. Refusals

* **`1 − Δ ≤ 0` anywhere in the support is the firehose limit**, where the
  operator stops being elliptic. MEQ refuses it before a solve and at every
  residual. It does not clip, which is where geq differs:
  `PrescribedAnisotropy` clips at `delta_max = 0.8`, with a warning.
* **A `Δ` that does not vanish at a support edge is a coefficient jump.** HDG
  represents a jump exactly when the jump lies on element faces, which
  `[mesh.generate] AlignPlasma` arranges for the box's `z` edges. The labels
  are flux surfaces and are not faces, so a jump there costs order the way a
  stepped source does (M-09). **Whether to refuse it, or to warn and report it,
  is open**, to be decided by what it measurably costs. A `Δ` that does not
  vanish on `Γ_h` is refused (AN-3a).

## The reference: what geq solves

**MEQ is compared against the latest geq**, and against the freegs4e it runs
on, the tip of `feature/rotation_equilibrium`: fetched, run at the tip, and the
commits recorded in the reference's `meta.txt` (`tools/geq-benchmark/README.md`,
*Regenerating the reference*). Both carry the hook: `PrescribedAnisotropy` in
geq, the anisotropic `Jtor` in freegs4e.

**Six facts about geq set the reference.**

1. **`Δ` is lagged, in one of two rearrangements.**
   * The historical one divides by `1 − Δ` and differences `∇Δ` with
     `np.gradient`.
   * `aniso_divergence_form=True` adds a lagged `−∇·((Δ/R)∇ψ)/μ₀`.
   * They agree only at convergence. **Their difference is a control** on
     geq's own discretisation of `∇Δ`.
2. **`Δ > 0` fails in the historical form**: `+0.2` is a Picard limit cycle,
   measured in freegs4e's docstring on the GF1 mach-6 case. The divergence
   form at `Δ > 0` is unmeasured. **The comparison is posed at `Δ < 0`**, the
   pickup-ion sign, where freegs4e measured `−0.1` to `−0.6` converging.
3. **`∇Δ` is taken on the unmasked field.** A `Δ` that does not decay at the
   mask edge draws a warning, and the jump is not represented.
4. **The box end differs between the codes.** geq's support ends at its domain
   edge, `|z| = 1.5`. MEQ's box ends at `z_edge = 1.5`, inside `Γ = 3.0`. A
   `Δ` that is non-zero there is a coefficient jump in MEQ, and invisible to
   geq's Green's-function boundary. **So `Δ = δ₀ g( ψ_n ) h( z )`**, with `g`
   vanishing at both labels to an order and `h` vanishing before `|z| = 1.5`.
   That is the label precondition MR-4 established, extended to the box end.
5. **geq's input file cannot pose it.** At HEAD, `[physics.anisotropy]` offers
   only a constant or a Gaussian `Δ( ψ_n )`; a Gaussian does not vanish at the
   labels. **The cases are per-case
   scripts with a callable `Δ`**, in the shape of
   `cases/geq_<shape>.py`, calling only geq's and freegs4e's interfaces.
6. **`fast_fraction` scales the named species' pressure bracket by `1 − f`
   and leaves its rotation term and quasineutrality alone.**
   `dp_par_dpsin` is then the fast population's full source term. The two are
   given together or not at all. **The first comparison sets both to zero**,
   which isolates the operator and needs no translation. The translation into
   MEQ's species is AN-6e's.

**The flux variable flips.** geq's `ψ_n` is MEQ's `1 − Ψ`. `Δ`'s shape is
mirrored, and `dp_par_dpsin`'s sign is negated, exactly as MR-4's profiles were.

## Stages

### AN-0 — the equation, pinned and checked — DONE

`tools/anisotropic_equation.py` runs four checks and exits non-zero on any
failure:

* **The reduction**: `Δ = 0`, every species Maxwellian, reduces the equation
  above to `docs/rotation.rst`'s `F` term for term, by sympy, with (6.19)
  **derived** from a Maxwellian at fixed `( ε, μ )`. It is the check that
  catches the draft's two typos, each run both ways: the corrected form holds
  and the printed one does not.
* **The identity** `R ∇̄·( (1−Δ)/R ∇̄ψ ) = (1 − Δ)Δ*ψ − ∇̄Δ·∇̄ψ`, by sympy.
* **The subtraction load** of *What changes* §2, by substitution.
* **A manufactured fixture**, `tests/analytic/ManufacturedAnisotropic.hpp`:
  Example 5's flux and box with two `Δ` models, a position one (AN-1's) and
  `Δ = d ψ²` (AN-2's), checked by 50-digit finite differences.

`AnisotropicConvergence` checks the fixture against a central difference of
its own operator, against the script's symbolic `F` to 1e-13, against Example
5 at `Δ = 0`, and that `1 − Δ > 0.5` on the box. Flipping the sign of the
`∇Δ·∇ψ` term fails the first two.

### AN-1 — the operator, with `Δ` a function of position — DONE

→ **[M-328](MEASUREMENTS.md#m-328)**.

**The interface.** `meq::Anisotropy`, MFEM-free, gives `Δ( R, z )`.
`GradShafranovSolver::setAnisotropy()` weights the flux mass by
`R/(1 − Δ)`, as `fluxMassRadius` times a `1/(1 − Δ)` coefficient. **So `q` is
`( (1 − Δ)/R )∇̄ψ`**, and `flux()` says so. The flux mass stays a bilinear form,
so the linear path and the Newton path both take it.

**Refusals.** `buildForms()` refuses `1 − Δ ≤ 0` at every vertex and every
point of an order-`2k + 2` rule, serially, before any assembly; an exception
cannot leave the threaded loops. It also refuses every anisotropy under a
Device, since none has a device route (`DEVICE-PLAN.md` §10, M-470), and
beside `setExtension()` or `setExteriorCoupling()` unless `Δ` vanishes on the
boundary of the mesh (AN-3a).

**The audit of `q`'s consumers**, as built:

| consumer | under an anisotropy |
|---|---|
| the warm start's `q` seed | weighted like the flux mass, so the seed is the `q` the solve carries |
| `Reconstruct()`, `ψ*` | consistent with no change, since it reads the forms: `ψ*` converges at `k+2` |
| `CriticalPointFinder` | unchanged: the zeros of `q` are `∇ψ`'s, and at a zero the Hessian is scaled by `1/(1 − Δ) > 0`, so the classification stands |
| `ResidualEstimator` | **refused**: its terms are the isotropic operator's |
| `ContourTracer` and the flux surfaces | **refused**: they read `|q|` as `B_p`. A box mirror's lines are not theirs: the band carries `1 − Δ`, and the traced ones use `q`'s direction alone (AN-6f) |
| the extension on `Γ_h`, the DtN | refused unless `Δ` vanishes on the boundary of the mesh (AN-3a) |
| `ConductorField` | carried by MEQ's anisotropic flux law (AN-3b) |
| `Field.hpp`'s B and the driver's output | the `.nc`'s `B_R`, `B_Z` and `eq.at()` divide `1 − Δ` out of the sampled total flux (AN-6f), and so does the answer's midplane field (`midplaneField()`), which the band-edge report and the `.nc`'s midplane densities read; the VTK's `B` is divided at `q`'s own nodes, and the `.nc` keeps it as `field_coefficients` for `meq-convert` |
| the bordered midplane gauge | divides `1 − Δ` out of `q` along `z = 0`; its rows, `midplaneCovector( R, state, … )`, carry `Δ`'s derivatives in `ψ_h` and both labels in closed form, and the knot corner is the divided slope. A `Δ` that reads `B` takes both components of the total flux there, and the rows carry its derivatives in them |
| the throat's report | the angle is `B`'s whatever `Δ` is; the ratio reads `B` as `|q|`, so the run warns where `Δ` reaches the box's ends |

**A constant `Δ` is the isotropic problem with `F/(1 − Δ)` and
`τ/(1 − Δ)`**, with `q_Δ = (1 − Δ) q₀`, exactly, and that is what is
asserted: substituting `q = (1 − Δ) q′` divides the conservation and
constraint rows by `1 − Δ`. It is not `ψ₀/(1 − Δ)`, which ignores the
boundary data and HDG's stabilisation. To keep the stabilisation in
proportion to the diffusion, `τ` scales with `1 − Δ` (*What changes* §4).

### AN-2 — `Δ` a function of the flux

**Split in two**, so the non-linear flux law is measured before the labels
are added on top of it.

#### AN-2a — `Δ( R, z, ψ )`, physical `ψ`, plain Newton — DONE

→ **[M-329](MEASUREMENTS.md#m-329)**.

**The interface.** `meq::Anisotropy` is general: `delta( R, z, ψ )`,
`dDeltaDPsi()` and `dependsOnPsi()`. `meq::PositionAnisotropy` is AN-1's case,
and keeps the linear flux mass bit for bit.

**The flux law.** A `Δ` that reads `ψ` puts **the whole** flux mass on
`mfem::MixedConductionNLFIntegrator( FunctionDiffusionFlux )`, with weight
`R/(1 − Δ)` and derivative `R Δ′/(1 − Δ)²`; there is no linear `M_u`.
`MixedSystemForm::Reconstruct()` lifts `M_u` whenever it exists and would drop a law
beside it, so `M_u` is never asked for on this branch. Under Picard the
derivative is zero, as the source's reaction term is.

**Refusals.**

* A `ψ`-independent coefficient source is refused; pose it as a `meq::Source`
  with `dFdPsi = 0`.
* **The firehose limit is checked on the solve's last `ψ`.** A solve that ends
  past it is refused. A solve that fails with its last iterate past it names
  the limit rather than the iteration.

**Two Jacobian instruments.** The observed Newton order on the NPC path the
solve drives: zeroing the law's derivative costs 10 steps in place of 4, best
order 1.22. And the condensed operator's Jacobian against a central
difference of its residual, as `NewtonConvergence` checks Example 5's
(→ **[M-333](MEASUREMENTS.md#m-333)**).

**Threaded assembly is the serial solve, bit for bit**, in `ψ`, `q` and `ψ*`
and the Newton count. `Reconstruct()`'s frozen law is reentrant upstream, so
MEQ's `SetIntegratorsThreadSafe()` promise covers only its own callbacks
(→ **[M-333](MEASUREMENTS.md#m-333)**).

#### AN-2b — `Δ( Ψ )`, through the labels — DONE

→ **[M-330](MEASUREMENTS.md#m-330)**.

**The interface.** `Anisotropy::argument()` names what `delta()` reads:
`Position`, `Flux` or `NormalisedFlux`. Under `NormalisedFlux` the solver
hands it `Ψ = (ψ − ψ_bnd)/(ψ_ax − ψ_bnd)`, from the normalised source's labels
as the bordered Newton last set them. It applies `1/(ψ_ax − ψ_bnd)` to
`dΔ/dΨ` itself, in `anisotropyAt()`, the one place that mapping is made.

**The label columns carry the flux law beside a `Δ` in `Ψ`.** The source's
analytic `normalisationDerivatives()` are `dF/ds` on the potential block, and
the flux row moves with the labels too: `dΔ/ds ( R u − ∇̄ψ_c )/( 1 − Δ )²`,
with `dΔ/dψ_ax = −dΔ/dψ Ψ` and `dΔ/dψ_bnd = dΔ/dψ ( Ψ − 1 )` in closed form
from `dDeltaDPsi()`. `assembleNormalisationColumn()` adds it on the flux block
through the law's own integrator (`addAnisotropicLabelColumn()`), for a
`Δ( B )` through its pressure's slope at fixed flux. Measured as a mutation:
on the source's share alone, Newton is linear, order 1.000, 16 steps in place
of 4. `RotatingMirrorAnisotropicMidplane` holds both columns to the
residual's differences, in either gauge.

**The axis label at a point, and what it costs `ψ*`.**

* Under the located axis read from `ψ_h`, `ψ_ax`'s irregular error goes
  straight into the operator. `LabelReading::PostProcessed` reads the located
  axis's label from `ψ*` as well, below; the driver asks for it with
  `[discretisation] LabelReading = "post-processed"`, and its default is
  `ψ_h`.
* With the label at a prescribed point, as a mirror reads its labels, Newton
  is quadratic.
* **Read from `ψ_h`, `ψ*` is not at `k+2`.** The label is `ψ_h` at a point,
  so `Δ` carries `ψ_h`'s pointwise error, `k+1` with a constant that moves
  with where the point sits in its element. That bounds `ψ*`, and it holds for
  any operator coefficient read through the labels.
* **Read from `ψ*`, it is**, → **[M-331](MEASUREMENTS.md#m-331)**.
  `setLabelReading( LabelReading::PostProcessed )` reads each prescribed
  label from `ψ*` by defect correction. Each pass's label row is
  `ψ_label − ψ_h(x) − c = 0`, with `c` the last pass's `(ψ* − ψ_h)(x)`, so the
  bordered Newton within a pass is the ordinary one. At the
  fixed point the label is `ψ*(x)`. `ψ*` is back at `k+2` for `k = 1…3`, in 2
  to 6 passes. The corrections are exactly zero by default, so every other
  path is unchanged.
* **At the located axis the same passes read `c` in the label's own
  element**, at the root's reference coordinates there, which may lie a
  little outside it. Read in the element that contains the point instead,
  `c` corrects a different polynomial from the one the label is read from,
  and `ψ*` reads 0.18, 5.9, −1.6 at `k = 1`. Read in the label's element,
  `ψ*` is at `k+2` for `k = 1…3`
  (`theLocatedAxisLabelReadFromPsiStarGivesPsiStarItsOrder`,
  → **[M-623](MEASUREMENTS.md#m-623)**).

**Refused.**

* `Flux` beside a normalised source, which is not measured.
* `NormalisedFlux` without one, since there are no labels to read.
* **`setPlasmaCurrent()` beside any anisotropy.** The constraint integrates
  `F/R`, and under `Δ`, `Δ*ψ = (∇ψ·∇Δ − F)/(1 − Δ)`, so `F/R` is not the
  toroidal current.

### AN-3 — the mirror, through MEQ

**Split in two: the meshed machine, then the subtracted one.** Under
subtraction the remainder's flux row carries `−(Δ/(1 − Δ))∇ψ_c` (*What
changes* §2, verified at AN-0). That is an **affine** flux law, `f u + g`,
with `g` depending on `ψ`. `MixedSystemForm::Reconstruct()` carries a law's value
at zero flux, `g` frozen at `ψ_h`, as the local flux right-hand side, so `ψ*`
sees it.

#### AN-3a — the operator beside the mirror's machinery — DONE

→ **[M-332](MEASUREMENTS.md#m-332)** for a position `Δ`,
**[M-333](MEASUREMENTS.md#m-333)** for a `Δ` in `Ψ`.

**What is built.**

* **The extension and exterior refusals are lifted where `Δ` vanishes on the
  boundary of the mesh**, checked at every vertex and boundary quadrature
  point: before assembly for a position `Δ`, on the solved `ψ` for one that
  reads it.
* **Beside the extension a flux law takes a flux mass form holding the
  extension's face integrator alone.** `Reconstruct()` decides on `M_u`'s
  domain integrators, so it lifts the law, and refuses a law beside a domain
  `M_u`, which MEQ never builds.
* **`setStabilisationFollowsAnisotropy()`** puts `τ(1 − Δ)` on every face.

**The test.** `AnisotropicMirror` puts two `Δ`s on MR-4's machine and
plasma, with the packs meshed: a smooth bump `Δ = δ₀ b(R) h(z)`, and AN-4's
shape in `Ψ`, `Δ = δ₀ (4Ψ(1 − Ψ))³ h(z)`.

* a zero bump is the meshed mirror bit for bit;
* `δ₀ = −0.1` and `−0.3` converge from the vacuum in 3 steps, either `Δ`, as
  the isotropic mirror does in 3 or 4;
* on a `k = 3` ladder over levels 0 to 2 the anisotropic `ψ*` differences
  match the isotropic control's, within 6% for the bump and 10% for `Δ(Ψ)`;
* a `Δ` that does not vanish on `Γ_h` is refused: before assembly for the
  bump, on the solved `ψ` for one in `Ψ`.

**`τ` measured.** `τ(1 − Δ)` moves the differences by under 1e-3 of
themselves at `δ₀ = −0.3`. It stays off by default, as measured and
immaterial here; a `Δ` nearer the firehose limit is where it would matter.

**What the ladder cannot say.** The meshed-pack ladder itself reads 7.3 then
2.3 against `ψ*`'s design 4, isotropic as well. Level 0 is pre-asymptotic,
and something then limits it, most likely the packs' rectangle corners. That
is not measured, and it is the meshed route's, not the anisotropy's.

#### AN-3b — the subtracted mirror — DONE

→ **[M-334](MEASUREMENTS.md#m-334)**.

**What is built.** Beside `setConductorField()` every `Δ`, a position one
included, goes on MEQ's own law, `GradShafranovSolver::AnisotropicFluxLaw`:

```
R/(1 − Δ) u_p − (Δ/(1 − Δ)) ∇̄ψ_c,    Δ at ψ_p + ψ_c
```

in `MixedSystemForm`'s `u = −q`. Its `ψ`-Jacobian is
`Δ′/(1 − Δ)² (R u_p − ∇̄ψ_c)`. A position `Δ` cannot stay on the linear mass:
`Reconstruct()` carries a law's value at zero flux, but nothing on a linear
mass's right-hand side. Without a conductor field the law is
`FunctionDiffusionFlux`'s arithmetic to the bit, so AN-2's measurements stand
on it unchanged. `ψ_c` and `∇̄ψ_c` are tabulated once per mesh at the law's
own element rule, since each rectangle's `ψ_c` is a cross-section
quadrature; a point of any other rule is evaluated directly. The checks of
the solved `ψ`, the firehose limit and `Γ_h`, read the total.

**The test.** `AnisotropicMirror` subtracts the same two packs it meshes, on
the same mesh:

* a zero bump through the law is the isotropic subtracted mirror, to 6e-16
  on a scale of 1e-3;
* the bump and `Δ(Ψ)` at `δ₀ = −0.3` converge from the subtracted vacuum in
  3 steps;
* **the subtracted mirror is the meshed one.** On levels 0 to 2 at `k = 2`,
  the RMS of the two routes' total `ψ*` over the machine region is 0.99 to
  1.00 of the isotropic control's, for either `Δ`. Dropping the load, which
  still converges quadratically, leaves it flat at 2e-3 to 3e-3, 16 to 3,000
  times the control.

**What the instrument cannot say.** The isotropic control itself falls at
6.3 and then 0.74, the meshed route's own limit (M-332). So it shows the
anisotropic load is right to the level the two routes agree, not an order.

### AN-4 — geq's reference — DONE

→ **[M-335](MEASUREMENTS.md#m-335)**, at the latest geq.

`tools/geq-benchmark/export_anisotropic.py`, beside `export_rotating.py`, whose
problem and protocol it takes whole: direct `freeBoundary`, `φ₀` tightened every
Picard step, `N_D` held, `rtol = 2e-9`, the labels by `psiRZ` at their points.
`export_rotating.build()` and `solve()` take an optional anisotropy, absent by
default, so MR-4's reference is unchanged. To that it adds

```
Δ = δ₀ (4ψ_n(1 − ψ_n))³ (1 − (z/1.2)²)³,   δ₀ = −0.1, −0.3
```

through geq's `PrescribedAnisotropy`, with `dp_par_dpsin = fast_fraction = 0`,
in **both** rearrangements. The shape is symmetric in `ψ_n`, so it is
`AnisotropicMirror`'s `MirrorProfile` in MEQ's `Ψ`. The problem is
`reference/rotating/`'s tables with `reference/anisotropic/meta.txt`; geq's
answer is regenerated, not committed.

**Accepted:**

* `δ₀ = 0` through the hook is the hook absent, bit for bit, in either form,
  and the latest geq reproduces M-261's answer to 9e-13;
* geq's self-convergence at 129², 257² and 513², order 2.1 to 2.3;
* the two rearrangements' difference falls at exactly 4 a doubling, to 3e-8
  and 7e-8 at 513², 13 to 18 times under geq's own 257-against-513
  difference.

**Seen, and geq's:** Picard's step count at `δ₀ = −0.3` is 13 at 129² and
257² and 40 at 513², against the isotropic solve's 9, 9 and 12. A lagged `∇Δ`
whose gain grows with resolution would do that. Not measured further.

### AN-5 — MEQ against geq — DONE

→ **[M-337](MEASUREMENTS.md#m-337)**.

`RotatingMirror --run_test=anisotropic`, the ctest
`RotatingMirrorAnisotropic`: MR-4d's matrix with AN-4's `Δ` in both codes.
MEQ solves `GeqReference.hpp`'s `ReferenceAnisotropy`, read at
`reference/anisotropic/meta.txt`'s `z_cut` and `δ₀`, through the flux law
beside the subtracted filaments, at level 2, `k = 3`, read by `ψ*`. Level 1
bounds its error. (M-337's table is the `k = 4` run; at `k = 3` every bound
holds, the own-error bound by 3.0 times at least → M-354 §2.) Against each `δ₀` and each of geq's forms at 129², 257² and
513², on the 65 × 65 nodes less geq's corners, in both norms:

* the difference falls at every step;
* each step falls within 0.30 of the slower of geq's own three-grid rate and
  the rate of geq's two forms' difference;
* at 513² it is under geq's own 257-against-513 difference, and so is MEQ's own
  error;
* `ψ*` at both label points is geq's `psi_axis` and `psi_bndry` to within that
  difference;
* it is under a thousandth of what `Δ` moves geq's answer by.

**The slower of two rates, not geq's one.** geq's error carries a part of
exactly second order, its lagged `∇Δ`: the forms differ by that alone, and
their difference falls at 2.00 from 257² to 513². The rest falls faster, so
the whole decelerates towards 2. At `δ₀ = −0.1`, MR-4d's single rate, read off
three grids' differences, over-states the last step by 0.30 and 0.32 rms. One
rate across the three grids is a precondition. That is what is relaxed; the
0.30 is not.

### AN-6 — beyond geq: `Δ( B )`, the firehose side, and a mirrorfp closure

**The target**: geq and MEQ race on an anisotropic mirror whose pressure is
**the form mirrorfp hands geq**, through each code's own front end, by
`race_geq.py`'s protocol. Each stage before the race builds one thing it
needs, and the firehose side, which geq has no reference for, is measured on
the way.

#### What mirrorfp emits, and how geq reads it

* **mirrorfp writes a closure `.npz` per flux surface**, through
  `mirrorfp/closure.py`'s `save_closure()`. Each holds 49 nodes along a half
  field line from the anchor to the throat, with these columns:
  * `s`, the normalised arc length, and `z`;
  * `b = B/B_mid`;
  * `n`, `p_∥`, `p_⊥` and `χ`, in code units.
  * **The bridge to SI is `p[Pa] = p_code · 2 n_D T_i[J]`.** The factor 2 is a
    known trap.
  * Its tables are **deuterium only, the whole population**, bulk and pickup
    ring. The electrons stay geq's Boltzmann Maxwellian.
* **geq reads it through `geq.kinetic_closure.KineticClosure`**, numpy and
  scipy only, **from scripts and never from its input file**: `[physics.anisotropy]`
  has no closure key. In production it is in z-mode:
  * the table is read at `ẑ = |Z|/Z_thr( ψ_n )`;
  * one surface's shape is carried to every `ψ_n` by its midplane `n_D T_i`,
    or several surfaces' shapes are interpolated in `ψ_n`;
  * `Δ = μ₀( p_∥ − p_⊥ )/B²`, with **`B` the iterate's `|B|`**;
  * `dp_par_dpsin` is AlphaGK's source integral at fixed `( ε, μ )`, in closed
    form from the tables, `dlnN`, `dlnT`, `χ` and `dlnB_mid/dψ_N`;
  * `fast_fraction = 1`: the tables replace deuterium's whole Maxwellian
    bracket, and its rotation term keeps the Boltzmann density.
* **So the form is `Δ( Ψ, z, B ) = μ₀ Δp( Ψ, ẑ )/B²` with a source
  `S_D( Ψ, z )`.** `Δp` and `S_D` are functions of position and label once
  `Z_thr( ψ_n )` and `B_mid( ψ_n )` are held. The dependence on `B` is the
  operator's.
* **geq converges it only with help, by its own record.**
  * `B_mid` read every Picard step is a limit cycle, so it is frozen
    (`freeze_field`) and refreshed in an outer loop.
  * The lagged `∇Δ` has a gain near 1 at the grid scale, which shows as a
    6-cell ripple in `B_z`. The divergence form removes the `∇δψ` channel. The
    `dΔ` channel, through `B = |∇ψ|/R` and the tables' steep slope, needs
    `smooth_delta`, a binomial filter on the grid.
  * The Newton polish often fails and is latched off.

#### The problem the race holds fixed

A race needs one well-posed equation that both codes solve. geq's outer loops
are not that equation, so the race poses the fixed point they converge to:

* **`Z_thr( ψ_n )`, `B_mid( ψ_n )` and the `ψ_n` map are held**: taken once off
  GF1's isotropic answer, written as tables, and read by both codes. Neither
  refreshes them.
* **No `smooth_delta`.** It is a filter on geq's grid, not part of the
  equation, and it would put a grid-dependent term into the reference.
* **The divergence form is the reference**, as geq's `resolve()` forces. The
  historical form is a control where it converges.
* **The machine and plasma are GF1's, geq's design.** The coils are already
  MEQ's mirror fixture: geq's two-pack at 4 T, `r_i = 0.7855`, `L = 1`,
  `dz = 3`, its 20 filaments, and the scan family's midplane label pair
  `( 0.10, 0 )`/`( 0.35, 0 )` (`MirrorMachine.hpp`, reference/rotating). The
  plasma is not: reference/rotating's `N = 5e18`, `T_D = 1.53 keV` is a test
  plasma on GF1's coils. The closure table was solved on GF1's 0.4 MV working
  point at `n_e = 1e20` (`n_D = 8.9e19`, `T_i = 7.84 keV`, `B_mid = 0.93 T`
  at `ψ_n = 0.5`), so that point is the race's plasma, with e, D and C⁶⁺ at
  `Z_eff = 1.55`, and the table needs no scaling. Deuterium's bracket becomes
  `S_D`.

#### Stages

* **AN-6a — `Δ` reading `B`, in MEQ — DONE** →
  **[M-338](MEASUREMENTS.md#m-338)**. `meq::FieldAnisotropy` hands the
  solver `μ₀Δp`, of position or a label, and the solver forms
  `Δ = μ₀Δp/B²` at the iterate's `B`. With `g = 0`, `B = |q|/( 1 − Δ )`,
  where `q` is the total flux the law carries, so each law point solves
  `Δ |q|² = μ₀Δp ( 1 − Δ )²` (`meq::fieldDelta()`). That is a quadratic,
  taken on the root that vanishes with `Δp`, in closed form, with `∂Δ/∂q` in
  the law's flux-flux Jacobian and `∂Δ/∂ψ` in its flux-potential one.
  * **The operator is elliptic only for `−1 < Δ < 1`.** Linearised, its
    coefficient across `∇ψ` is `1 − Δ` and along it `1 + Δ`, since
    `|q| = B − μ₀Δp/B`. For `Δp > 0` the root lies in `( 0, 1 )` at every
    `|q|`, so at fixed flux the firehose limit is unreachable. For `Δp < 0`
    it exists only while `|q|² ≥ −4μ₀Δp`: there `Δ = −1`, `B² = −μ₀Δp`, and
    no `B` carries less flux. A solved answer past that fold is refused,
    as the firehose limit is; a Newton iterate past it is held at the fold.
    **So `δ₀` of a `Δ( B )` is a pressure and not a `Δ`**: on the mirror,
    `δ₀ = −0.2` solves with `Δ` down to `−0.34`, `−0.24` still converges, and
    `−0.3` has no equilibrium at this flux.
  * **The reconstruction freezes `Δ` at the solved flux.** MFEM lifts a flux
    law into `ψ*`'s local problem by its Jacobian at zero flux, and at zero
    flux there is no `B`. Under `postProcess()` the law reads `|q|` from the
    solved flux instead. Without it `ψ*` converges at order 1.
  * **The condensed residual's element solves start from the stored flux**,
    and zero flux is past the fold wherever `Δp < 0`. MEQ's Newton is NPC's
    and makes none; a solver started cold on the condensation would.
  * **Accepted**: the manufactured position model posed as `Δ( B )`, on a
    box without `ψ`'s O-point, converges at `k + 1` in `ψ` and `q` and
    `k + 2` in `ψ*`; its Jacobian matches a central difference at either
    sign; restarted near the answer, Newton is quadratic at either sign;
    threaded is serial to the bit. On the mirror, `Δ( B )` beside the
    subtracted filaments is the meshed route, as AN-3b has it, and its
    ladder is the isotropic one's.
* **AN-6b — `Δ > 0` towards the firehose limit — MEASURED** →
  **[M-339](MEASUREMENTS.md#m-339)**. MEQ against itself only, since geq has
  no converged reference there.
  * **A `Δ` of position converges to `δ₀ = 0.99`** in 3 or 4 Newton steps,
    and its ladder converges, with differences 3 to 21 times the isotropic
    ones at `0.9`: the operator is nearly degenerate at the bump's peak.
  * **`Δ( B )` converges at every pressure tried, to `3.0`**, in 3 or 4 steps,
    its ladder the isotropic one's: at fixed flux the limit is not reachable.
  * **`Δ( Ψ )` converges fast to `0.75`, and past it in small steps**: 4 or 5
    Newton steps from the vacuum to `0.75`, damped past it, 11 at `0.9` and 22 at
    `0.95`; stepped in `δ₀` from the last answer, 4 to 6 undamped steps a solve to
    `0.95` → **[M-819](MEASUREMENTS.md#m-819)**. **Not the Jacobian and not a
    fold** → **[M-351](MEASUREMENTS.md#m-351)**: the line search walks exact
    steps whose curvature, through the boundary label's column, reaches 3·10⁴
    times the bump's.
* **AN-6c — GF1's working point, the closure on it, and the size of `Δ`.**
  * **GF1's isotropic equilibrium from geq's front end**:
    `tools/gf1_scan_points.py 1.0`, power balanced, at geq's and freegs4e's
    tips. The scan the table names, `scan_V0.4MV_B4.0T/eq_ne_1p00e20.nc`, is
    not on this machine, so the point is solved cold and its `n_D`, `T_i` and
    `B_mid` at `ψ_n = 0.5` are checked against the table's `meta_*`.
  * **The same point in MEQ — MEASURED** →
    **[M-342](MEASUREMENTS.md#m-342)**. `tools/geq-benchmark/gf1.py` writes
    the case, `cases/gf1/`, tapered and held, and `race_geq.py --case gf1`
    runs it. The two codes agree to either's resolution. At the box default
    `τ₀ = 3` the coarse rungs fold inside one element
    (**[M-345](MEASUREMENTS.md#m-345)**), so the case carries its own
    `τ₀ = 30`, which solves all twelve from the vacuum at no cost in accuracy
    (**[M-347](MEASUREMENTS.md#m-347)**); the timed race waits for an idle
    machine. The host's default `τ` follows the reaction
    (**[M-564](MEASUREMENTS.md#m-564)**), and solves GF1's rungs without a
    `τ₀` of its own (**[M-348](MEASUREMENTS.md#m-348)**).
  * **`KineticClosure` on it**, with the GF1 table
    (`geq/tests/data/p2_closure_gf1.npz`, tracked in geq), in
    `closure_mode = "multi"` even for one file, which mirrorfp's
    troubleshooting asks for. Hold `Z_thr`, `B_mid` and the map, then measure
    `Δ`'s range against AN-6a's fold, and whether `Δ` vanishes at both
    labels, at the box end and on `Γ_h`, which MEQ's support needs.

  * **MEASURED**: geq at its tip reproduces the table's point to 0.3%
    (**[M-341](MEASUREMENTS.md#m-341)**), seeded near its temperatures; from
    the runner's own start its power balance walks the wrong way and fails.
  * **GF1's profiles do not vanish at the labels** (M-341): densities and
    temperatures at 4 to 5% of peak, `ω` at 60% and 17%, and geq zeroes the
    density outside them. MEQ's box takes such densities on the cut rule, its
    default; AN-6a's support still needs `Δ` to vanish there. **Decided with the author: the densities are
    tapered**, to geq's 1e14 floor with edge order 3 (`gf1.py`), and the
    plasma is held and not power balanced.

  * **The closure's `Δ` on it — MEASURED** →
    **[M-800](MEASUREMENTS.md#m-800)**, `tools/geq-benchmark/export_closure.py`.
    `μ₀Δp` reaches −0.316 T², twice what a reading of the table without its
    bridge's factor 2 gives. On the isotropic answer `Δ` reaches −0.44; solved,
    the diamagnetic field falls and `Δ` grows as `1/B²`. **At `n_e = 1e20` the
    whole closure has no elliptic answer**: three quarters of it reaches −0.92,
    and past that `Δ < −1`. With the taper `Δ` is below 3e-4 within 0.02 of
    either label and below 6e-5 at the box's end, as MEQ's support needs.
  * **So the race is posed at `n_e = 0.2e20`, with mirrorfp's table for that
    point** (`refs/gf1_0p2e20_voltage_closure_iter3.npz`, tracked there, made
    with kinetic electrons), whole: `Δ` reaches −0.41 and the least `1 + Δ` is
    0.59. The machine, the labels, the taper, `ω` and the temperatures' shapes
    are cases/gf1's, and the table is read in units of the case's own
    `n_D T_i`. It is a benchmark's plasma, not the balanced point the table was
    solved at.
* **AN-6d — geq's reference — ANSWERED, there is one** →
  **[M-800](MEASUREMENTS.md#m-800)**. With `B_mid`, `Z_thr` and the map held,
  geq's Picard converges to 1e-9 with the `B` in `Δ` live, no filter and the
  divergence form, and its answers close at second order: 2.7e-4 of the label
  span from 129² to 257² and 6.4e-5 from 257² to 513². So the smaller claim,
  `B` held in `Δ`, is not needed. **Convergence is not the acceptance**: past
  the mirror limit Picard still returns an answer, at `1 + Δ = −0.2`, to an
  equation that is not elliptic there. The reference states its least `1 + Δ`.
  * **The case is `reference/closure/`**, the held tables and geq's answer,
    written by `tools/geq-benchmark/closure_case.py`.
* **AN-6e — MEQ on the closure — DONE** →
  **[M-801](MEASUREMENTS.md#m-801)**, **[M-802](MEASUREMENTS.md#m-802)**. MEQ − geq
  falls at geq's own rate, to a quarter of geq's own 257² to 513² difference at
  513². The equation, with deuterium's Maxwellian
  bracket taken out and its rotation term left, as geq's
  `fast_fraction = 1` has it:

      F = μ₀R² [ Σ_{s ≠ D} p_s( … )_s + S_D( ψ, ẑ ) + Σ_s m_s n_s R² ω ω′ ],
      Δ = μ₀ Δp( ψ, ẑ )/B².

  * **`Δp`: `meq::TabulatedFieldAnisotropy`**, a `FieldAnisotropy` on a
    `meq::ClosureTable`: the not-a-knot bicubic in `( Ψ, |z| )`, which is
    scipy's, so both codes read one function.
  * **`S_D`: `RotatingSource::setSpeciesClosure()`**, a species whose pressure
    bracket is a table. **One species' bracket depends on the potential's gauge**,
    which the sum over species does not, so the table names the species whose
    `χ` vanishes on the gauge's curve (`SpeciesClosure::pinned`): geq's is the
    electrons. Its density stays the Boltzmann one in the quasineutrality and the
    rotation term. `S_D( ψ_N, z )` enters `f()`, `dFdPsi()`, the inside
    evaluations and the slopes in `R` and `z`, all of which the cut rule, the
    labels' columns and the band read. It has no `B` in it.
  * **This is not `PressureSource`'s equation.** AN-7 reads `Δ` and `F` off one
    `P( ψ_N, R, z, B )`, so that force balance along the field holds by
    construction. geq's `Δp` and `S_D` are two functions of `( ψ_N, ẑ )`, tied
    only through the table they came from, and the pair is not any `P`'s: a
    `PressureFunction` cannot carry it, having one mixed slope `P_ψB` for both.
    The race needs geq's pair and the physics AN-6h's.
  * **The export — DONE**: `export_closure.py --tables N`, geq's own `Δp` and
    `S_D` on a dense `( ψ_N, |z| )` grid, not a reimplementation of them, and
    `closure_case.py`, the two tables MEQ and geq both read. A
    bicubic spline is within 3.7e-5 and 4.5e-4 of each one's largest on 256
    cells each way, and closer on 512 (**[M-800](MEASUREMENTS.md#m-800)**).
  * **The closure has a corner across `z = 0`**, so the table is in `|z|` and
    MEQ's mesh has to have element faces along `z = 0`: inside an element `Δ`'s
    slope would jump, and the rate with it. `tools/mesh/halfdisc.py
    --symmetric` makes such a mesh.
  * **GF1 is posed in the bordered midplane gauge, so the gauge's rows read `B`
    too**: `Δ` along `z = 0` is the root at the total flux there, both components
    of it, and `midplaneCovector( R, state, … )` carries its derivatives.
  * **Accepted on**: `F` and `Δp` are geq's at its own grid points to the
    export's error; the Jacobian is a central difference's; `w = 0` is the
    Maxwellian plasma's solve to the bit; and then AN-5's matrix against AN-6d, each
    code refined separately.
* **AN-6f — the driver's keys and the `.nc`.**
  * **The prescribed `Δ( Ψ, z )` — DONE.** `[source.anisotropy]
    Type = "prescribed"` poses `Δ = A f( Ψ ) h( z )`, `meq::SeparableAnisotropy`,
    from two tables in MEQ's three-column format, `FluxShapeFile` in `Ψ` and
    `AxialShapeFile` in `z`, each zero outside its first and last knot, on a
    box mirror only (`docs/configuration.rst`, `docs/rotation.rst`). geq's
    `dp_par_dpsin` and `fast_fraction` are read as `DpParDpsin` and
    `FastFraction` and refused unless zero, AN-6e being their counterpart.
    The `.nc` carries `delta` on the grid and `B` with `1 − Δ` divided out.
    Refused beside a Device and `[adaptivity]`, each by name; a box already
    refuses `PlasmaCurrent`.
    `RotatingMirrorDriver`'s
    `theAnisotropicMirrorThroughTheDriverIsTheLibrarys` holds the driver to
    the library on the same tables, dof for dof, and to the closed form to the
    tables' resolution; `PythonDriverParity` holds `from_dict()` to the file.
  * **The bordered midplane gauge under it — DONE.** The gauge's rows divide
    `1 − Δ` out of `q` along `z = 0` and carry `Δ`'s derivatives in `ψ_h`
    and both labels exactly (`GradShafranovSolver::midplaneCovector( R,
    state, … )`); the knot columns are unchanged, `Δ` not reading the
    crossing; the label columns carry the flux law as AN-2b has them.
    `RotatingMirrorAnisotropicMidplane` holds the rows to
    their own differences, under a `Δ( B )` too, the solve quadratic, and
    `δ₀ = 0` to the isotropic gauge; `RotatingMirrorDriver`'s
    `theAnisotropicMirrorInTheMidplaneGaugeSolvesThroughTheDriver` the same
    through the file.
  * **The closure — DONE** (→ **[M-803](MEASUREMENTS.md#m-803)**). `Type =
    "closure"` reads AN-6e's two tables, the species they describe, the one
    that pins their gauge and a fraction; `cases/closure/meq.toml` is the case,
    written by `closure_case.py config`. A third table, `p_∥`, is for the
    outputs: it cannot be made from the other two. The `.nc` carries `p_∥`,
    `p_⊥`, `Δ` and geq's two margins. `RotatingMirrorDriver`'s
    `theClosureThroughTheDriverIsTheLibrarys` holds it to the library that
    AN-6e holds to geq.
  * **The VTK and the field lines — DONE**, under either type: `ClosureMirror`
    holds the drawn `B` to the grid's, `meq-convert`'s file to the run's byte
    for byte, and the band's lines to the traced ones as the degree rises.
  * **`B` along a closure's lines has real second wells and spurious ones**
    (→ **[M-804](MEASUREMENTS.md#m-804)**): the outer lines' are the
    equilibrium's; the rest are the mesh's error beside the tables' corner and
    shrink with it.
* **AN-6g — the race — DONE** (→ **[M-817](MEASUREMENTS.md#m-817)**).
  `race_geq.py --case closure`: geq's script with `KineticClosure`,
  `cases/closure/geq_closure.py`, and MEQ's `meq.toml`, on the same held tables, by
  M-295's protocol. **From four threads MEQ is first to 5e-6 and below, geq to 1e-4;
  at 2e-5 geq is first at four and MEQ at eight**. Only MEQ is under 1e-6, in 8.2 s at
  four threads.
  * **Open**: MEQ's speed at loose error (`TODO`).
* **AN-6h — mirrorfp's distribution itself, through AN-7 — DONE, to the mirror
  limit** (→ **[M-818](MEASUREMENTS.md#m-818)**). What geq cannot pose: `Δ` and `F`
  from one `f_s( ψ_N, E, μ )` at the iterate's own `B`, where a table in `ẑ` keeps
  the `p_⊥` of the field it was made in. `tools/geq-benchmark/distribution_case.py`
  reads `f` from mirrorfp's checkout and carries it to every surface by geq's own
  family, `F = N T^(−3/2) Φ̂( ε/T, μB_mid/T )`, whose `∂F/∂ψ` at fixed `( E, μ )` is
  closed in `Φ̂`'s two slopes and the maps'.
  * **The loss boundary is a cell edge**: the barrier is the throat for every
    trapped particle, so it is `E = U_t + μB_t`, a straight line in `( E, μ )`.
  * **The moments are mirrorfp's** to 4e-4 at the midplane, and the closure table's
    columns within 1.5% out to twice the midplane's `B`; they part at the throat, where
    the table smears the boundary.
  * **At a tenth of the race's density the answer is AN-6e's** to 1.1e-3 of the
    plasma's flux, which is what freezing `p_⊥( ẑ )` costs there.
  * **The race's own density is past the mirror limit**, met near a fifth of it, and
    this mode refuses an answer past it. The frozen tables hide that: they have no
    `∂p_⊥/∂B` in the equation.
  * **`φ` is found by the tool**, standing in for GFFP, pass by pass; the passes
    contract by about a half and are under-relaxed. Near the limit they stop closing.

#### For the author at AN-6c

* **Which table — GF1's.** It is a kinetic solve at GF1's working point, and
  the race is posed there, so it is used as solved.
* **One surface or several — open.** A single table carried by `n T` under-states
  `p_⊥` on the flanks by 45 to 55%, by geq's own measurement. That does not
  matter for a benchmark, and it would matter for physics.

### AN-7 — the distribution function as an input: `f_s( ψ_N, E, μ )`, `φ( ψ_N, z )` and `ω( ψ_N )` given

**High priority, ahead of every other item (the user, 2026-12-26).** It waits
on no other stage: of AN-6 it needs the source of section 3, which it builds
in a more general form, and not AN-6c, AN-6d, AN-6g or AN-6e's readers.

**What the mode is (the user, 2026-12-26).** MEQ solves the equilibrium of a
distribution it is GIVEN. GFFP owns `ω`, `n_s( l )` and `φ( l )` for mirror
transport and hands them on with `f_s`; MEQ has no content rows, no
quasineutrality and no unknown `ω` or `n̂_s` here. Route A
(`MANTA-EQUILIBRIUM-PLAN.md` §8.5) stays as it is, for isotropic runs.

* **`f_s` is used as given.** MEQ does not rescale it to MaNTA's contents. It
  returns the content its answer carries, and the outer loop closes the
  difference. **What that can cost is a pressure limit met sooner**: with
  contents held a falling field widens the tube and the pressure falls, and
  with `f_s` held it does not.
* **The residual charge is reported, not removed.** `φ` is neutral on the
  geometry GFFP computed it on and not quite on the answer's. What GFFP's own
  state leaves is its force's, small beside the pressure's and the field's
  (**[M-833](MEASUREMENTS.md#m-833)**).
* **Beyond an interior peak of `U_s + μB` the densities are of what got there,
  and the pressure is not.** `f_s( E, μ )` carries no place, so read beyond the
  peak it counts what is held inside it. `meq::PassedDensity` gives the
  densities, the contents, the angular momentum and the residual charge
  without it, off the answer's lines. The solve's `P` keeps it: on GF1 that is
  1e-4 of the source along a line
  (**[M-832](MEASUREMENTS.md#m-832)**, `TODO`, *The pressure beyond an interior
  peak*).
* **The first version is on the host, in double, with no response**: AN-7a to
  AN-7f. The linearised response and the device route come after it, and both
  are refused by name until then.

#### The equation: one function, the parallel pressure

A species' parallel pressure at a point is a function of the surface, the
field and its potential energy there,

    p_∥,s( ψ, B, U ) = ∫ d³w m_s w_∥² f_s( ψ, E, μ ),   m_s w_∥²/2 = E − U − μB,

    U_s( ψ, R, z ) = Z_s e φ( ψ, z ) − m_s ω²( R² − R_0² )/2,

`ω` and `R_0` functions of `ψ`, `E`'s zero on the midplane at `R_0( ψ )`,
where `φ = 0`. **Every other moment is a derivative of it**, for any `f_s`:

    n_s = −∂p_∥,s/∂U,      p_⊥,s = p_∥,s − B ∂p_∥,s/∂B.

With `P( ψ, R, z, B ) = Σ_s p_∥,s( ψ, B, U_s( ψ, R, z ) )`, the equation at
`g = 0` is

    −∇̄·( (1 − Δ)/R ∇̄ψ ) = F/R,

    F = μ₀R² ∂P/∂ψ|_{R,z,B},      |q| = B(1 − Δ) = B − μ₀ ∂P/∂B.

* **It is (6.18)**: `∂P/∂ψ` is `Σ_s ∫d³w m_s w_∥² ∂f_s/∂ψ|_{E,μ}` with
  `−Σ_s n_s ∂U_s/∂ψ`, which is the rotation term with `R_0`'s own, and
  `−( Σ_s Z_s e n_s ) ∂φ/∂ψ`. The last is zero where the plasma is neutral.
  Kept, it is the electric force on the residual charge, the same force
  parallel balance carries along the line, so the answer balances forces
  whatever charge is left.
* **Parallel force balance holds at every iterate, and to round-off if every
  moment is a derivative of one `p_∥`**, tabulated or not. So `p_∥` is what is
  tabulated and nothing else is.
* **It is variational**: the equation is the stationarity of
  `∫( B²/2μ₀ − P ) dV` in `ψ`, `B = |∇̄ψ|/R`. So at a point
  `∂( ∇̄ψ )/∂ψ|_q` and `∂( F/R )/∂q|_ψ` are the same vector,
  `μ₀R ∂²P/∂ψ∂B/( 1 − μ₀ ∂²P/∂B² )` along `q`, and the element blocks they
  fill are each other's transpose up to sign: a check on the Jacobian that
  needs no difference.
* **The two limits are its convexity.** `|q| > 0` is the firehose limit.
  `d|q|/dB = 1 − μ₀ ∂²P/∂B² = 1 + ( μ₀/B ) ∂p_⊥/∂B > 0` is the mirror mode's.
  Past either the operator is not elliptic; an answer there is refused by
  name, and an iterate is held, as AN-6a holds its fold.

**What this needs of `f_s`**: `p_∥`'s second derivatives in `( B, U )` and, in
`ψ`, the first derivative at fixed `( E, μ )` for `F` and the second for
Newton. **`∂f_s/∂ψ_N` at fixed `( E, μ )` is handed over, and MEQ never
differentiates `f_s` across surfaces** (the user, 2026-12-26).

**Across the surfaces MEQ holds MaNTA's own discretisation**
(`meq::TransportCells`, MFEM-free). MaNTA's functions are discontinuous
polynomials: `k + 1` Chebyshev nodes inside each of its radial cells, so `f_s`,
its slope and every profile come as values and slopes at those nodes.

* In each cell a handed function is ONE function `g`: `∂g/∂ψ_N` is the
  degree-`k` polynomial through the handed slopes, and `g` its antiderivative,
  its constant set so that `g` misses the handed values by nothing on average.
  It is of order `k + 2` in the value and `k + 1` in the slope. A value and a
  slope interpolated each on its own would be two functions, and `F` would not
  be `P`'s derivative.
* `g` jumps at a cell's faces, as MaNTA's own solution does, and the jump is
  left in: `F` reads `∂P/∂ψ` inside a cell and no delta at a face.
* How far the values and the slopes are from belonging to one function is
  reported (`disagreement()`), over the function's largest.
* A moment is linear in `f_s`, so the same weights act on `p_∥` at fixed
  `( B, U )`, and no `( E, μ )` mesh is interpolated.

#### What MEQ is handed, per species on each surface, a surface at every one of MaNTA's nodes

| | |
|---|---|
| `f_s` | on GFFP's `( E, μ )` cells: `μ` is a coordinate line, so a cell is a trapezoid with sides at fixed `μ` and straight lower and upper edges, or the triangle one of its sides collapses to. The cells' vertices and coefficients; `meq::NumericalDistribution` carries both. Plus any number of whole Maxwellians, in closed form |
| `∂f_s/∂ψ_N` at fixed `( E, μ )` | on the same cells as `f_s`, at the same degree and with the same factor `e^{−E/T}`: the mesh's own motion and `T`'s included |
| `φ( ψ_N, z )` and `∂φ/∂ψ_N` at fixed `z` | on `z` nodes common to every surface and fixed for a session. **`z` and not `s`**: a point's `z` is its own, and its `s` belongs to its whole line, which would put a line map inside every residual. **MEQ supplies the conversion** from `φ` and its slope at a line's nodes, on the geometry they were computed on. The nodes span the box, `\|z\| ≤ AxialEdge`: every served line ends on those planes and `F` is zero beyond them, so no node lies past a line's end. A line of GFFP's ends at its own maximum of `B`, up to millimetres short of the plane; there `φ` is continued by its value and slope in `z`, and how far is reported |
| `ω( ψ_N )`, `R_0( ψ_N )`, with slopes | `F` reads both slopes |
| the open edges | the edges of the mesh that stand for `v_∥ = 0` at the midplane. **Below them `f_s` goes on at the edge's value, `μ` by `μ`, times the factor**, since an iterate's midplane `B` may be under GFFP's; how far, in cells, is reported and bounded. Not the cell's own polynomial: at a triangle's apex any step below is many cell heights, and a slope's coefficients found by a fourth-order difference came out 4% wrong in `∂p_∥/∂ψ_N` at `B` 6% under the mesh's |

**`f_s` is zero off its mesh everywhere else**, the loss region above all. So
a species whose loss region is empty states its whole `f_s` on the mesh; a
Maxwellian beside a mesh fills the loss region too.

**What GFFP has.** `f_s = g e^{−E/T}`, `g` a polynomial of degree 2 on each
cell, in MFEM's discontinuous Gauss–Legendre nodal basis, `T` one number a
surface; quadrilaterals counter-clockwise from `( E_i, μ_j )`, a triangle the
same with its repeated vertex dropped. It is the whole population, one mesh a
species; a separate fast-ion one may follow. It has no `∂f_s/∂ψ_N` yet, and
no export format.

* **The slope's polynomial is one degree more in `E` than `f_s`'s**: at fixed
  `( E, μ )` the factor's own slope is `E T′/T²` times it. Both are stated at
  the higher degree.

#### Stages

Each ends at its own acceptance, and none is started on a red one.

* **AN-7a — the moments of one surface, exactly — DONE** →
  **[M-789](MEASUREMENTS.md#m-789)**. `src/meq/DistributionMoments.{hpp,cpp}`,
  MFEM-free: `meq::DistributionSurface`, the cells and coefficients of `f_s`
  and `∂f_s/∂ψ_N` on one surface, and
  `moments( field, potentialEnergy, value, slope )`, each a
  `meq::DistributionMoments`: `n`, `p_∥`, `p_⊥`, and `∂n/∂B`, `∂n/∂U`,
  `∂p_⊥/∂B`, `∂p_⊥/∂U`.
  * `f_s` and its slope are each a polynomial on every cell, times `e^{−E/T}`
    where a `T` is stated.
  * At fixed `μ` the integral over `E` is in `t = ( E − U − μB )^{1/2}`, from
    the turning surface or the cell's lower edge to its upper one. The
    integrand is a polynomial in `t`, so Gauss is exact; with the factor it is
    one times an entire function, and the points added for it, or the pieces
    `t` is cut into, are set by the range of `t²/T` alone.
  * In `μ` the two limits are square roots of linear functions. Each cell is
    halved towards their zeros until a panel is either free of both or ends
    on one, where `μ`'s distance to it is a square. Every panel's integrand
    is then analytic with its nearest singularity a fixed distance off, so
    the count of points is a number and not a function of the state. With the
    factor it is halved as well until `e^{−E/T}` changes by at most `e²` along
    either limit.
  * The derivatives are the integral's own, with the jumps of `f_s` across
    cell edges, and never a difference.
  * **Where the turning surface touches the end of an edge `f_s` jumps
    across, the derivatives move as the square root of the distance to it**,
    and along a whole such edge they are infinite. That is a discontinuous
    `f_s`'s own, and AN-7b's table smooths over it at its own scale.
  * **Accepted** (`DistributionMomentsTests`): a constant `f_s` below an
    energy gives the sphere's moments at any `B` and `U`, to round-off; on a
    discontinuous random `f_s` `∂p_∥/∂B = ( p_∥ − p_⊥ )/B` and
    `∂p_∥/∂U = −n` hold to differencing's floor, and so do the four
    derivatives returned; more points move nothing above round-off; a
    bi-Maxwellian's closed form is reached at better than order `k + 1` in
    the mesh, its derivatives at better than `k`; with the factor a Maxwellian
    and its `ψ_N`-slope are their closed forms to round-off on cells up to
    48 `T` high, and the rest holds as without it.
* **AN-7b — `P` and its table — DONE** → **[M-790](MEASUREMENTS.md#m-790)**.
  `src/meq/DistributionPressure.{hpp,cpp}`, MFEM-free: every surface and
  species as one function `P( ψ_N, R, z, B )` with its first and second
  derivatives, whole Maxwellians in closed form beside it, and
  `fieldStrength()`, `B` from `|q|` on the branch that joins `Δ = 0`, with its
  derivatives, or none past the mirror limit.
  * **The width**: a residual reads `P` at every quadrature point, about 1e5
    to 1e6 of them, each independent. Read off the cells a point costs
    6 ms on two species (M-790), several times over in `B`'s root, which is
    minutes a residual on 15 cores. So each transport cell's `p_∥` is tabulated once per handed
    `f_s`: `transport cells × species × nodes in B` independent units.
  * **The table is `p_∥` and its derivatives in `B` and `U`, from the moments
    themselves**: a bicubic Hermite interpolant on nodes in `B`, geometric, and
    at each of them nodes in `U` of its own, which is `C¹`. It is one function,
    so `n = −∂P/∂U` and `p_⊥ = p_∥ − B∂P/∂B` are its own derivatives. Order 4
    in `P`, 3 in its first derivatives and 2 in its second.
  * **Along a line `U` is nearly a function of `B`**, so a rectangle in
    `( B, U )` is mostly empty: `ranges()` gives each node in `B` the stretch
    of `U` the solve's own points have there, and a margin. Beyond, the table
    goes on linearly and says so.
  * **`B` from `|q|` needs no iteration**: between two nodes in `B`,
    `B − μ₀∂P/∂B − |q|` is a quadratic, so the root is found interval by
    interval outwards from `B = |q|`, in closed form. The first one met is on
    the branch that joins `Δ = 0`.
  * **`φ` is a cubic spline on uniform `z` nodes**, common to every surface.
  * **Accepted** (`DistributionPressureTests`, `TransportCellsTests`): a
    Maxwellian on cells is the Maxwellian in closed form; every derivative is
    a central difference of the function; the table converges to the cells it
    was made from at the three orders above; the force along the field
    balances; the root and its derivatives are a closed form's, and none is
    found past the mirror limit; the table is the same to the bit at any
    thread count.
  * **How many nodes**: 17 × 9 is 1e-3 of `∂P/∂B` and of `∂P/∂ψ_N`, and 1.7 s
    on 10 cores for GF1's 96 surfaces. On geq's mirror it leaves 2e-7 in
    `ψ`, three orders under the mesh's own miss (M-792).
* **AN-7c — the solver on `P` — DONE** → **[M-791](MEASUREMENTS.md#m-791)**,
  **[M-792](MEASUREMENTS.md#m-792)**, **[M-793](MEASUREMENTS.md#m-793)**.
  `meq::PressureFunction` is the function, `src/meq/PressureSource.{hpp,cpp}`
  the source and the law at a point, `src/meq/PressureIntegrator.{hpp,cpp}`
  MEQ's own `mfem::BlockNonlinearFormIntegrator`: `( R/(1 − Δ) q, v )` and
  `( F/R, w )` with all four element blocks, `∂F/∂q` in `( 1, 0 )`, and the
  labels' columns. `setSource()` takes it as any other source.
  * **It runs** on the meshed coils and on the subtracted ones, where `B` reads
    the total flux; with both labels unknown; and on the exact cut rule, where
    the law is integrated on each side of a cut element as the source is, and
    each label's motion moves both rows.
  * **`Δ` need not vanish at the labels**: MaNTA's band has a jump there
    (`MANTA-COUPLING.md` §3). It costs `q_h` up to an order beside the label,
    where `∇̄ψ` jumps, and `ψ_h` and the labels nothing (M-793).
  * **An iterate past the mirror limit holds the limit's own law, and an ANSWER
    past it is refused**, naming the point; so is one that reads the table
    past its ends.
  * **On `Γ_h` `Δ` must vanish** beside an exterior or an extended boundary,
    which read `q` there as `∇̄ψ/R`; an answer that breaks it is refused.
  * **Two MFEM defects are stepped round, both reported**
    (`CLAUDE_MFEM.md`, *Traps in MFEM's API*): the blocked element solve
    leaves out the `( 1, 0 )` block, so a border's columns go one at a time
    through the elements; the condensed operator leaves it out of its local
    Newton, so `reducedOperator()` is refused.
  * **Refused by name**: a Device, a prescribed plasma current, a `τ` following
    the reaction, a second anisotropy, a source that reads the midplane, the
    cut rule beside an X-point unknown, `linearise()` and every tangent, and
    `meq::ResidualEstimator`.
  * **Accepted** (`PressureSourceTests`, `PressureIntegratorTests`,
    `PressureFunctionConvergence`, `PressureMirror`, `PressureCutRule`): a
    Maxwellian `f_s` on cells, with `φ` neutral, is
    `meq::NormalisedRotatingSource`'s equilibrium; a bi-Maxwellian is its closed
    form in `Δ` and `ψ` at both signs; a manufactured solution converges at
    `k + 1` in `ψ` and `q` and `k + 2` in `ψ*`; the Jacobian is a central
    difference, label columns and the edges' parts included, and its cross
    blocks are transposes; Newton is quadratic; threaded is serial to the bit.
* **AN-7d — the inputs, and what the answer says of them — DONE** →
  **[M-794](MEASUREMENTS.md#m-794)**, **[M-795](MEASUREMENTS.md#m-795)**.
  `SessionInput::held` (`meq::HeldFields`) with each species' Maxwellians and
  `f_s` is the mode, `src/meq/HeldInput.{hpp,cpp}` makes the plasma of it, and
  `meq.Session.resolve( species=, held= )` is the same from Python
  (`docs/rotation.rst`, *A plasma given whole*; `docs/output.rst`, *A held
  plasma's own variables*). A box mirror's alone.
  * **What the answer says**, in the snapshot (`heldLines`, `held_lines`) and
    the `.nc`: on the grid `n_s`, `p_∥`, `p_⊥`, `Δ` and the mirror margin; on a
    band's line at each transport node each species' content and the
    angular momentum, the largest residual charge, `Δ`'s range, the least
    mirror margin and how far `f_s` was read past an open edge.
  * **A state is a function of its input and its start.** The table's range is
    the start state's, so two starts differ by the table's own error; the same
    input stated again from its own answer reads the same table and takes no
    Newton step, and its bits are the state's.
  * **`φ` is handed on uniform heights and not on a line's nodes**, since the
    source reads `∂φ/∂ψ_N` at fixed `z`. `meq::potentialOnHeights()` carries it
    there, slope and all.
  * **What limits a round trip is where the lines are.** `φ` belongs to the
    band's lines, whose `R` is about 1e-6 m from the solved field's own
    contours on GF1 at `k = 2`, and carbon's exponent, about 100, reads that in
    `ψ`. It falls with the mesh's degree and not with the transport grid. The
    contents are read on the band's lines, where `φ` was handed, and come back
    within 6e-6.
  * **Refused by name**: a table, a content or an angular momentum beside it; a
    species missing or not named; profiles off the transport nodes; a potential
    that does not hold the box; `TauFollowsReaction`, `GGPrime`,
    `[source.extension]`, `[source.anisotropy]` and VTK; an adapt; the
    response.
  * **Accepted** (`HeldInputTests`, `HeldSession`, `PythonHeld`): route A's GF1
    answer handed back is that answer, to what the grid and the lines carry; a
    Maxwellian and its `f_s` on cells are one plasma; a bi-Maxwellian's `.nc`
    is its closed form at the file's own `B`; a content stated after it is
    route A's answer again; and a refusal leaves the run as it was.
  * **The table is of `p_s exp( U/T )`**, `T` each surface's own `p_∥/n`, since
    carbon's `U` spans over a hundred temperatures on a line: nine nodes in `U`
    then carry it. Its stretches end where `f_s`'s cells do, and go no further
    under the plasma's least `U` than the margin's fraction of a temperature,
    since `f_s` need not be there.
* **AN-7e — the lines, under an anisotropy — DONE** →
  **[M-796](MEASUREMENTS.md#m-796)**. The band (`INVERSE-EQUILIBRIUM-PLAN.md`
  §2) solves the equation above in its own coordinates, `( 1 − Δ )` inside both
  of its terms and `B = |∇ψ|/R` the map's own, so there is no root to find:
  `InverseBandProblem::law`, which `PressureSource::atField()` gives a held
  plasma. `B` along a line is `q̃`'s through `PressureSource::fieldAtFlux()`,
  and `∂B/∂ψ` its gradient's (`fieldOf()`). `Snapshot.lines()`,
  `[output] FluxSurfaces` and `_surfaces.nc` serve a held plasma's lines as any
  mirror's, and `heldLines` is read on them.
  * **What reads `|∇ψ|`** in the family is `B`, `∂B/∂ψ` and `∂R/∂V`, all from
    `B`; the rest is the map's.
  * **A held plasma's lines have no tangent**, so `mirrorFamilyTangent()` and
    the response refuse it by name.
  * **Accepted** (`InverseBandTests`, `DistributionPressureTests`,
    `HeldSession`, `PythonHeld`): with no `Δ` a law's band is the source's to
    the bit; a circle under four laws is met spectrally; the Jacobian is the
    residual's central difference; the band's lines and the traced ones close on
    each other as the degree rises, `V′`, `L_∥`, `∂R/∂V` and `B` among them; and
    route A's lines come back within 2e-6. A line whose `B` has more than one
    well is named, as an isotropic one's is.
* **AN-7f — the session and MaNTA's adapter — MEQ's half DONE** →
  **[M-797](MEASUREMENTS.md#m-797)**, **[M-798](MEASUREMENTS.md#m-798)**,
  **[M-799](MEASUREMENTS.md#m-799)**. **GFFP's half is not there**: it hands
  over no `∂f/∂ψ_N` at fixed `( E, μ )` and has no export, so no loop with
  GFFP in it has been run. Its place is taken in the tests by a line solve that
  finds `φ`, `ω` and the densities holding MaNTA's contents on the lines MEQ
  served, Maxwellian, so that the loop's fixed point is known.
  * **The session**: a run of resolves, `f_s`, `φ` and `ω` all changed from one
    to the next, is the same bits run again, by the same session or a new one,
    under `TraceSolverReproducible`. A session does not open at a held plasma
    (`RunOptions::opening` refuses one), its table being made at a solved
    state.
  * **The snapshot's content lines** serve a held plasma as route A's do, `ω`,
    `φ_j`, `n_j` and `R_0` with their `x`-derivatives, and each species'
    content, the angular momentum and the residual charge, on every line and
    output point.
  * **`meq.manta`**: `[MEQEquilibrium] GivenPlasma = true` and
    `MirrorCoupling.give()`. The slots `Z_j` and `dZ_j_dx` are every run's;
    `content_<s>` and `residual_charge` a given plasma's.
    `delivered_misses()` is what the loop closes. The response and MEQ's
    `[adaptivity]` are refused by name.
  * **Until a plasma is given the answer is the content-driven one**, and a
    given one is solved warm from it. That is where the kinetic code gets its
    first lines, and it decides the branch: **a held plasma has more than one
    equilibrium** on GF1, and from the configuration's tables the solve lands
    on another, 9% off in `ψ_inner` with a residual charge near one (M-798).
  * **On GF1 the loop must be mixed.** Each answer handed straight back moves
    away by 2.7 a pass, with one sign, whatever the transport grid, so no
    under-relaxation turns it; `meq.manta.LineMixer`, Anderson's method on the
    lines, closes it in eight passes (M-799).
  * **A node on a transport cell's face takes the mean of its two sides** in the
    band's equation (`PressureSource::meanAtField()`): a held plasma's slopes
    jump there, and a Chebyshev node lands on `ψ_N = 1/2` to the last bit.
  * **Accepted** (`HeldSession`, `ContentResponse`, `PythonMantaGiven`,
    `PythonMantaGivenGF1`): the loop closes on geq's mirror and on GF1 at a
    fixed transport state, and what it misses of MaNTA's contents falls with
    the transport cells.
  * **Open**: the loop with GFFP in it; and a formulation whose plain loop
    contracts at `M = 6`, `R_0( ψ )` live in MEQ's Newton as the midplane
    gauge's knots are, for one, so that a line moving out does not carry its
    density up by the centrifugal factor.

**After the first version**: the response to `δf_s`, `δφ` and `δω`
(`linearise()` refuses an anisotropy); the device route; `τ` following the
reaction, which reads `∂²F/∂ψ²`; and `f_s( P_φ, E, μ )` at finite `ρ/a`, where
the source is the toroidal current moment along each orbit, not local in `ψ`,
and (6.18) is its limit.

## Open

* **`FullNL`'s cost.** Not measured. **Under a Device it runs only on the
  host**: its residual and gradient run in MFEM's host element loop and every
  batched non-linear route declines it, so every anisotropy is refused there
  until MEQ's half exists, a device `Δ` on upstream's seams, which are in the
  library (`DEVICE-PLAN.md` §10,
  → **[M-470](MEASUREMENTS.md#m-470)**).
* **Whether geq's divergence form converges at `Δ > 0`.** If it does, AN-6b's
  firehose leg gets a reference after all.
* **What a prescribed `Δ( ψ, z )` is physically.** Parallel force balance ties
  `∂p_∥/∂s` to `( p_∥ − p_⊥ ) ∂ ln B/∂s`. A `Δ` prescribed independently of
  `B`, with an `h( z )` cut, is a statement of a coefficient and not of a
  distribution. That is enough for a code benchmark, and it is called that.
  A self-consistent `Δ` is AN-6a's `Δ( B )` and, beyond it, a kinetic closure.
