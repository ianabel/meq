# Anisotropic pressure, in MEQ, against geq

**Item 13 of `ROADMAP.md`, and second in its order.** AN-0 to AN-5 are done,
AN-6a and AN-6b are done, AN-6c is under way on GF1's working point, and
AN-6f's keys for a prescribed `Δ( Ψ, z )` are done;
*Stages* below says what each is and what is next.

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
| `ContourTracer` and the flux surfaces | **refused**: they read `|q|` as `B_p` |
| the extension on `Γ_h`, the DtN | refused unless `Δ` vanishes on the boundary of the mesh (AN-3a) |
| `ConductorField` | carried by MEQ's anisotropic flux law (AN-3b) |
| `Field.hpp`'s B and the driver's output | the `.nc`'s `B_R`, `B_Z` and `eq.at()` divide `1 − Δ` out of the sampled total flux (AN-6f), and so does the answer's midplane field (`midplaneField()`), which the band-edge report and the `.nc`'s midplane densities read; the VTK's `B`, `q` relabelled, is refused, and `meq-convert` makes no VTK of an anisotropic `.nc` |
| the bordered midplane gauge | divides `1 − Δ` out of `q` along `z = 0`; its rows, `midplaneCovector( R, state, … )`, carry `Δ`'s derivatives in `ψ_h` and both labels in closed form, and the knot corner is the divided slope. A `Δ` that reads `B` is refused beside it |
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
  * **`Δ( Ψ )` converges to `0.7`, and then crawls**: 12 Newton steps at
    `0.9`, 23 at `0.95`, and no convergence at `0.99`. That is a defect, open
    in `TODO`, and not the operator's: the bump shares its `1 − Δ` and
    converges. **Not the Jacobian and not a fold** →
    **[M-351](MEASUREMENTS.md#m-351)**: the bordered direction is
    exact along every step of the crawl, label columns included, and
    continuation in `δ₀` reaches 0.99 in undamped steps. The line search walks
    exact steps whose curvature, through the boundary label's column, reaches
    3·10⁴ times the bump's.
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

  **Estimated, not measured**: the table's midplane `p_∥ − p_⊥` is −1.12
  `n_D T_i`, so `μ₀Δp ≈ −0.158 T²` and `Δ_mid ≈ −0.18` at `B_mid = 0.93 T`.
  AN-6a's fold is at `B = √(−μ₀Δp) ≈ 0.40 T`.
* **AN-6d — geq's reference, or the finding that there is none.** A per-case
  script, `KineticClosure` held as above, at 129², 257² and 513², with no
  smoothing. **The feasibility question comes first**: does Picard converge
  with the `B` in `Δ` live and no filter? If it does not, the race falls back
  to a rung with `B` held in `Δ`: `Δ( Ψ, z )` from the held answer, and the
  same `S_D`. That is AN-5's operator with mirrorfp's shape and source, a
  smaller claim, and called that.
* **AN-6e — MEQ on the closure.**
  * **A species' source integral in place of its bracket**, section 3's
    interface, with `S_D( Ψ, z )` and its `Ψ`-derivative, and geq's paired
    `dp_par_dpsin` and `fast_fraction` translated into it.
  * **Readers for the held tables**: `Δp( Ψ, ẑ )` dense in two dimensions,
    `Z_thr( Ψ )` and `B_mid( Ψ )`. MEQ reads a dense export of geq's
    interpolant, not a reimplementation of it. The export's own error is
    measured by doubling it, and must sit far under geq's 257-against-513
    difference.
  * Then AN-5's matrix against AN-6d.
* **AN-6f — the driver's keys and the `.nc`.**
  * **The prescribed `Δ( Ψ, z )` — DONE.** `[source.anisotropy]
    Type = "prescribed"` poses `Δ = A f( Ψ ) h( z )`, `meq::SeparableAnisotropy`,
    from two tables in MEQ's three-column format, `FluxShapeFile` in `Ψ` and
    `AxialShapeFile` in `z`, each zero outside its first and last knot, on a
    box mirror only (`docs/configuration.rst`, `docs/rotation.rst`). geq's
    `dp_par_dpsin` and `fast_fraction` are read as `DpParDpsin` and
    `FastFraction` and refused unless zero, AN-6e being their counterpart.
    The `.nc` carries `delta` on the grid and `B` with `1 − Δ` divided out.
    Refused beside a Device, `[adaptivity]`, `[output] VTK` and
    `FluxSurfaces`, each by name; a box already refuses `PlasmaCurrent`.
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
    their own differences, the solve quadratic, `δ₀ = 0` to the isotropic
    gauge, and a `Δ( B )` refused beside it; `RotatingMirrorDriver`'s
    `theAnisotropicMirrorInTheMidplaneGaugeSolvesThroughTheDriver` the same
    through the file.
  * **Open**: a `Δ` the driver forms from `p_∥` and `p_⊥` (AN-6e's tables),
    `p_∥`, `p_⊥` and the firehose and mirror-mode margins in the `.nc`
    (geq's `anisotropy_stability`), and the VTK's `B` and the flux surfaces
    under an anisotropy.
* **AN-6g — the race.** A `race_geq.py` case: geq's script with
  `KineticClosure`, MEQ's `meq.toml` with AN-6f's keys, both reading the same
  held tables. Timed by M-295's protocol.

#### For the author at AN-6c

* **Which table — GF1's.** It is a kinetic solve at GF1's working point, and
  the race is posed there, so it is used as solved.
* **One surface or several — open.** A single table carried by `n T` under-states
  `p_⊥` on the flanks by 45 to 55%, by geq's own measurement. That does not
  matter for a benchmark, and it would matter for physics.

### AN-7 — MaNTA's distribution function: `f_s( ψ, E, μ )`, then `f_s( P_φ, E, μ )`

**Where it comes from.** Coupled to MaNTA, each species' `n_s` and
`U_s = ∫ d³v ( m_s v²/2 ) f_s` are evolved. On each flux surface MaNTA calls a
Fokker–Planck solver whose solution carries those two conserved quantities,
and it passes MEQ that solution. The object is `f_s( ψ, E, μ )` or
`f_s( P_φ, E, μ )`, with `P_φ` the canonical toroidal angular momentum, which
is proportional to `ψ` when `ρ/a` is small. The contract is
`MANTA-COUPLING.md` §3, *The distribution function MEQ receives*.

**MEQ takes `f_s` in its invariants, not moment tables along the line** (the
user's decision, 2026-11-13). MEQ maps `f_s` along each field line by
conservation of `E` and `μ`, and takes its moments at the iterate's own `|B|`
and electrostatic potential `φ`. So parallel force balance holds at every
iterate, and nothing in a solve goes stale. AN-6's tables are made at the
field the kinetic solve was given, which is why geq has to freeze `B_mid` and
refresh it in an outer loop. `Δ` then behaves as AN-6a's `Δ( B )`, which
converges at every pressure tried (→ **[M-338](MEASUREMENTS.md#m-338)**,
**[M-339](MEASUREMENTS.md#m-339)**), and not as `Δ( Ψ )`, whose crawl near
the firehose limit is M-351's.

**What MEQ computes from `f_s( ψ, E, μ )`**, at a point on surface `ψ`:

* `n_s`, `p_∥,s` and `p_⊥,s`, as velocity integrals over the accessible
  `( E, μ )` at that point's `|B|` and `φ`, with rotation entering `E` as
  (6.18) has it. `Δ = μ₀ Σ_s ( p_∥,s − p_⊥,s )/B²`, as AN-6a forms it.
* The source integral of section 3, which needs `∂f_s/∂ψ` at fixed `( E, μ )`.
  That is the input most easily left out: either MaNTA passes it, or its
  surfaces are dense enough to differentiate across.
* `∂/∂|B|` and `∂/∂φ` of each moment, for Newton's Jacobian. These are
  velocity integrals of `f_s` too.
* Quasineutrality along each line with a kinetic species. MEQ's `φ₀` solve is
  Boltzmann for every species today. A mirror-trapped species' density
  depends on `φ` through the accessible region, which the throat's `B_max` and
  `φ` bound. **Who solves for `φ` is to settle**: under route A MEQ does, at
  every point inside its Newton; DM3 has MaNTA hand `φ` over with `f_s`
  (`MANTA-EQUILIBRIUM-PLAN.md` §8.3, §8.5).

**Its shape**: one table per surface per solve, the moments and their
derivatives in `( |B|, φ )`, read at quadrature points by interpolation, with
a device route as every quadrature loop has. Between MaNTA's surfaces it is
interpolated in `ψ`, smoothly enough for the source's `ψ`-derivative. It
needs AN-6e's source-integral interface, and not AN-6d's or AN-6g's race.

**`f_s( P_φ, E, μ )`, at finite `ρ/a`, is a second step.** There the source is
the toroidal current moment `Σ_s Z_s e ∫ d³v v_φ f_s` with `P_φ` evaluated
along each orbit, which is not local in `ψ`, and (6.18) is its small-`ρ/a`
limit.

**Accepted when**:

* A Maxwellian `f_s( ψ, E, μ )` reproduces MEQ's isotropic source, rotation
  included (RoPP (136)), to the moment tables' floor, with `Δ = 0` exactly.
* An `f_s` whose `p_∥` and `p_⊥` have closed forms in `|B|` reproduces
  AN-6a's `Δ( B )` on the same pressures, to the same digits.
* The tables' own error, measured by doubling them, sits far under the
  discretisation error. The Jacobian matches a central difference of the
  residual, and Newton is quadratic.
* On GF1, if mirrorfp can emit `f_s` in invariants, MEQ on AN-7 agrees with
  MEQ on AN-6e's tables to the tables' resolution.
* At `f_s( P_φ, E, μ )`: the answer converges to `f_s( ψ, E, μ )`'s as `ρ/a`
  falls.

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
