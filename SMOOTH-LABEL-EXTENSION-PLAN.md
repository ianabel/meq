# SMOOTH-LABEL-EXTENSION-PLAN.md: a mirror's profiles continued smoothly to zero past its labels

**THE USER'S IDEA, 2026-12-09.** "Let's extend the profiles to zero, but
keep the labels where they are, so the extensions are psi_N < 0 and
psi_N > 1. We don't pin where the profiles go to zero, we just extend with a
predetermined function C(x) where C(x) = 0 for x < 0, C(x) ~ x for x >> 1,
everywhere positive and blended to go to zero at say 3rd or 4th order, so we
don't have the negative issue, and we don't have to work out where the zero
crossing is a priori; this will be steep, but steep and smooth beats the jump
it seems."

**A design and a measuring prototype, behind a key and off by default.**
Nothing here is wired into the MaNTA coupling, and nothing changes a default;
the user decides both on SL-0's measurement (below).

## Why

A mirror's band is the whole plasma, `ψ_N ∈ [0, 1]`, from the electrode's
label to the limiter's (`MIRROR-BAND-PLAN.md`, MB-0). A transport code hands
over nonzero boundary values, so the profiles stop at the labels with a
nonzero value and slope and F JUMPS there. `ψ` is then only `C¹` across a
label, its second derivatives jump, and the label is a `ψ`-level set cutting
through elements. The HDG gradient converges at `O(h)` in those elements
whatever `k` is: 1.4 to 3.2 a halving at `k = 3` at and within a few mm of
the labels, against 7.6 to 26 inside, and `k = 4` does not recover it
(→ **[M-636](MEASUREMENTS.md#m-636)**, MB-3a). On GF1 with the jump that is
what holds the label lines' `B` and `dR/dV` short of 1e-4 on the uniform
ladder (MB-1, *Does the jump decide it*), and what MB-2's grading pays for.

This plan removes the cause instead of grading around it: the profiles are
continued past each label by a function that is `C^ℓ` at the label and
reaches zero at order `m`, so F has no jump anywhere and the band's edges are
smooth level lines.

## What does not change

* **The labels**: `ψ_inner` at the limiting electrode (`[boundary.electrode]`),
  `ψ_bnd` at the limiter (`[boundary.limiter]`), and with them `ψ_N`.
* **The band**: `ψ_N ∈ [0, 1]`, label to label. Its edges are now smooth
  level lines rather than F's jumps.
* **The profiles on `[0, 1]` are exactly the transport code's**, bit for bit:
  the extension is read only where the argument is outside `[0, 1]`.
* **No density is ever negative** (the user's rule, MB-0): the extension is
  positive by construction and exactly zero beyond its zero.
* **Tokamaks**: untouched. The keys are refused beside anything but a
  `SupportShape = "box"` rotating source.

## 1. `C(x)`, the blend

`C(x) = 0` for `x ≤ 0`, `C(x) = x` for `x ≥ 1`, and on `(0, 1)` the
polynomial of degree `2m − 1` that vanishes to order `m` at 0 and meets `x`
to order `m − 1` at 1:

    C^(i)(0) = 0,  i = 0 … m − 1;    C(1) = 1,  C'(1) = 1,  C^(i)(1) = 0,  i = 2 … m − 1.

| `m` | `C(x)` on `(0, 1)` | `max C'` | `max \|C^(m)\|` |
|---|---|---|---|
| 2 | `2x² − x³` | 1.33 | 4 |
| 3 | `6x³ − 8x⁴ + 3x⁵` | 1.51 | 36 |
| **4** | **`20x⁴ − 45x⁵ + 36x⁶ − 10x⁷`** | 1.66 | 480 |
| 5 | `70x⁵ − 224x⁶ + 280x⁷ − 160x⁸ + 35x⁹` | 1.79 | 8,400 |

Each is positive and strictly increasing on `(0, 1]` (checked on 1e5 points;
`C'(x) > 0` there, and `C(x)/x` rises from 0 to 1), so `C ∈ C^{m−1}` on the
whole line, `C ≥ 0`, and `C(x) ≤ max(x, 0)·1.66` at `m = 4`.

**`m` is `[source.extension] ZeroOrder`, default 4** — the user's "3rd or 4th
order", and the least `m` whose zero does not cap `k = 3` (below). It is a
MODEL order, not a rule order: it defines the problem, so it must not follow
`PolynomialDegree` (a convergence ladder in `k` would solve a different
problem at each rung). Accepted 2 to 5.

**How its order enters the source.** A density `C^{m−1}` at its zero puts
`p` in `C^{m−1}` and `F = μ₀R²∂p/∂ψ` in `C^{m−2}` there, so `ψ` is `C^m`
across the zero line with a jump in its `(m+1)`-th derivative. The best
approximation's gradient error in an element that line cuts is then
`O(h^m)` pointwise, and `ψ_h` in `L²` at `min(k+1, m+0.5)`
(`EDGE-NEWTON-PLAN.md` §0's `min(k+1, j+1.5)` at its `j = m − 1`). **`m = 4`
leaves `q_h` its design `O(h^{k+1})` at `k ≤ 3`.** The blend's other end,
`x = 1`, is `C^{m−1}` too, with the same consequence.

## 2. The argument: `C^ℓ` at the label, the zero found and not pinned

At each label, `s ≥ 0` is the distance outward in the profile's own argument
(`s = x − 1` past `x = 1`, `s = −x` past `x = 0`), and `v_L, v_L′, v_L″,
v_L‴` the profile's value and outward derivatives at the label, from its own
end piece (a Hermite cubic: all four are the table's). With a floor `f`
(below):

    A(s) = Σ_{i ≤ ℓ} v_L^(i) s^i / i!  −  ( v_L − f )( s/w )⁴
    E(s) = f + δ C( ( A(s) − f )/δ ),   δ = β ( v_L − f ),   for s < s₀,
    E(s) = f                                                   for s ≥ s₀,

with `s₀` the first root of `A − f` on `s > 0`.

* **`ℓ`, `[source.extension] LabelOrder`**: the Taylor continuation's order.
  `ℓ = 1` is the user's (value and slope, linear extrapolation in `ψ_N`);
  `ℓ = 3` matches the end cubic entirely. Accepted 1 to 3 (a Hermite cubic
  has nothing past its third derivative). **The label is then `C^ℓ`**,
  since at `s = 0` the argument of `C` is `1/β ≥ 1`, where `C` is the
  identity, and the backstop term has no derivative below the fourth there.
  So F is `C^{ℓ−1}` across the label and the gradient error in the label's
  elements is `O(h^{ℓ+1})`: **`ℓ = 1` gives 4× a halving at `k = 3`, not the
  interior's 16×; `ℓ = 3` is what reaches it.** That is the first thing SL-0
  measures. Default 1 in the prototype, as proposed; the recommendation waits
  on the measurement.
* **The zero is the argument's own**: with a falling profile,
  `s₀ ≈ v_L/|v_L′|` at `ℓ = 1`, where the linear extrapolant meets zero, moved
  by the backstop by `O((s₀/w)⁴)` of itself. Nothing places it a priori.
* **The backstop, `w`, `[source.extension] Width`, default 0.1 of the band.**
  A profile flat or rising at its label (the shipped mirror's, at both
  labels: `n′ = 0` there) has no zero in its Taylor continuation. The
  quartic term guarantees one: a flat profile ends at exactly `s₀ = w`, and a
  falling one where its slope says, within `(s₀/w)⁴`. It is a MODEL width —
  where a flat profile is taken to end, which nothing in the transport
  code's state determines — so its default is **the user's decision**, and
  the key is required to stay configurable. Quartic and not `(s/w)^{ℓ+1}`, so
  the label's derivatives to the third are untouched at every `ℓ`.
* **`β`, `[source.extension] Blend`, default ½**: the fraction of the
  label's height over which `C` rounds the argument off, `δ = β(v_L − f)`.
  Derived from the label's value, so the extension scales with the profile
  and is invariant under its units. `0 < β ≤ 1`; `β ≤ 1` is what keeps the
  blend away from the label.
* **The blend never acts inside `[0, 1]`**: the wrapper returns the table
  itself there (the same call, so the same bits), and outside reads only the
  four label numbers.

**Positivity is structural**: `E ≥ f ≥ 0` because `C ≥ 0`, for any table,
any label data and any `ℓ`; nothing in it can be made negative by a steep or
a rising profile. Beyond `s₀`, `E = f` exactly; a Taylor polynomial that
turns back up past its first root is never read.

## 3. What extends

| | extension | floor `f` | why |
|---|---|---|---|
| each ion's `n̂_s` (or `Density`, incl. a `Neutralising` ion's quasineutral density) | `E`, its own label data | 0 | the profile goes to zero |
| the electrons' `n̂_e` | `−(1/Z_e) Σ_ions Z_i E_i`, quasineutrality's | — | positive since every `E_i` is; `C^ℓ` at the label since the label data already satisfy quasineutrality; **route A's own rule** (`MANTA-EQUILIBRIUM-PLAN.md` §8.5.1: `n̂_e = −(1/Z_e) Σ Z_i n̂_i`) |
| each `T_s` | `E` with a floor | `θ T_L`, `[source.extension] TemperatureFloor` `θ`, default ½ | a temperature must stay positive where a density is not zero (the closure refuses otherwise); it falls to `θ T_L` and holds |
| `ω` | `A(s)` with no backstop and no blend | — | any sign; read only inside the support, `s < max s₀`, so bounded |
| `g g′` | refused unless zero | — | a box mirror's is zero; a table would need its own decision |
| `φ` | quasineutrality's root at every point, unchanged | — | where every density is zero at once the closure already reads no potential (`leadingCoefficients()`) |

More than one negative species is refused (the electrons' rule names one).

**The support** becomes `x_lo < Ψ ≤ x_hi` with `x_lo = −max_s s₀^in`, `x_hi
= 1 + max_s s₀^out` over the ions' densities: the outermost zero. F vanishes
there to order `m − 1`, so the support's motion with `ψ_inner` and `ψ_bnd`
carries no edge term. The axial bound is unchanged.

**The midplane gauge's crossing** `R_0(Ψ)` must cover the support: its
`meq::CardinalSpline` clamps outside its range, which would put a kink in F
at the label through `R_0 R_0′`. Its knots keep their spacing and are
continued past each label to the first knot at or beyond the support's end
(`GradShafranovSolver::setMidplaneGaugeRange()`); every surface in the
extension still crosses the midplane once (its precondition, checked as
now). On `[0, 1]` the interpolant moves at the `h⁴` level of the knots, the
not-a-knot spline being global. The fixed-radius gauge needs nothing.

**Route A (not in the prototype).** The line solve and the moment rows stay
on `[0, 1]`: each ion's content `Ñ_s = V′⟨n_s⟩` and `L̃` are MaNTA's on the
band, and the extension's particles and angular momentum are in neither.
The extension reads `n̂_s`'s label value and derivatives, which are linear in
the content unknowns, and `E` is algebraic in them, so its columns in the
rows are closed form (`∂E/∂v_L^(i)` through `A` and `δ`). `s₀` moves with
them, but F vanishes there to order `m − 1`, so its motion has no column.
**What MaNTA must know**: the fraction of the particles (and of `L̃`) that
sit beyond the labels, which no moment carries. SL-0 reports it.

## 4. What it removes or changes

* **The jump at the labels.** F is `C^{ℓ−1}` across each label, so the
  label's edge term is zero and the label is no longer a support boundary.
* **The cut rule.** It cuts at `Ψ = 0` and 1, where with the extension F is
  continuous and nonzero on both sides; it would have to cut at the zeros
  instead, where F vanishes to order `m − 1`. Neither cut is needed for the
  Jacobian (no jump), only for quadrature: a fixed rule on an element a
  `C^r` kink crosses errs at `O(h^{r+1})` of the element's integrand.
  **The prototype runs the fixed rule** (`CutRule = false`) and refuses the
  cut rule with the extension on. SL-2 restores exact integration by cutting
  at the labels as breakpoints of a two-sided integrand and at the zeros.
* **The support's ends** move from the labels to the zeros.
* **The label definitions**: unchanged (above).
* **The band**: still `[0, 1]`; its edge lines are now smooth level lines.
  MB-3's one-sided readings at the labels become ordinary readings.
* **The expected HDG rate at the labels**: `q_h` pointwise
  `O(h^{min(k+1, ℓ+1)})`, at the zeros `O(h^{min(k+1, m)})`, both once the
  mesh resolves the extension (§5).
* **The label warning** (`Run`: "F at the outer label is … of its peak …
  order 1.5") reports a jump the extension removes; with the extension on
  the run prints the extension's reach instead.
* **MB-0's "no read outside the band"** (`BandSplineProfile::outsideReads()`)
  changes meaning: the extension reads the table at its ends only, never
  beyond, so the counter stays zero; a test asserts it at SL-3.

## 5. Risks

* **Steepness against the mesh — the measurement's main question.** On
  `gf1-jump` the densities fall from 10% of their peak with 64% of their
  steepest slope at the labels: `s₀ ≈ 0.057` (`ℓ = 1`) or `0.050` (`ℓ = 3`)
  in `Ψ`, about 14 mm at the midplane (`ψ_N` 0.01 is 2.5 mm there), and the
  blend acts over its outer half, about 7 mm. The coarse rungs' plasma
  elements are 100, 50 and 25 mm: **the whole extension lies inside one
  element on every rung**, and to the mesh it is a smeared jump. The rates
  above are asymptotic; they apply once `h` is a fraction of `s₀`, and SL-0
  measures where the coarse rungs stand. The width is the profile's own
  (`C¹` matching fixes it at `v_L/|v_L′|`); it can be widened only by
  breaking the match, which is a decision for the user. Near the throats the
  flux surfaces close in and the extension narrows with them.
* **Newton**: F's slope in the extension is the profile's own steepness;
  `dF/dψ` carries `C′` and `C″` of a steep argument. No edge term is missing
  anywhere, so the Jacobian is exact. SL-0 reports the steps.
* **`requirePositiveDensities()`** (route A) checks the band's own basis on
  `[0, 1]` and is unaffected; the extension cannot be negative.
* **The answer changes, by design.** The extension carries current where
  today F is zero: on the shipped mirror, whose profiles are flat at
  `1e18 m⁻³` (3.6% of the peak) at both labels, it carries the whole edge
  pressure drop that the jump model leaves with no current; on GF1 the
  current between the labels and the zeros. The equilibrium with and
  without it are different problems; SL-0 states by how much.
* **The tokamak path**: unchanged; refused by name beside it.
* **The device path**: the rotating source has no device form
  (`SourceView.hpp`); the extension is refused under a Device until it does.

## 6. The stages

| stage | what | acceptance (each fails first) | state |
|---|---|---|---|
| SL-0 | the prototype: `[source.extension]`, `meq::LabelExtensionProfile`, the support range, the gauge range; the fixed rule only; file-driven runs only (refused under a session or a table handed in) | unit: `C` against its closed form at `m` 2 to 5 (values and derivatives at 0, 1 and inside, `C ≥ 0`); the wrapper bit for bit on `[0, 1]`; one-sided derivatives at the label equal to order `ℓ` and not `ℓ + 1`; `C^{m−1}` at the zero; the derivatives against differences; the electrons' extension quasineutral. **The measurement** (below) | **built and measured** (M-660), branch `feature/smooth-label-extension` |
| SL-1 | the rate at the labels as a test | a convergence case on `gf1-jump` whose `q_h` at the label lines converges at `min(k+1, ℓ+1)` once `h < s₀/2`, against M-636's `O(h)` with the extension off (red on `main`) | planned, on SL-0's evidence |
| SL-2 | exact integration: the cut rule at the labels as breakpoints of a two-sided integrand, and at the zeros | `ψ_h` at `min(k+1, ℓ+1.5, m+0.5)` in `L²` on the cut rule; the fixed and cut rules within the discretisation error of each other | planned |
| SL-3 | route A: the extension's columns in the content rows; the session; `linearise()` | Newton quadratic on the content-driven mirror with the extension; `linearise()` against differenced solves; the extension's particle fraction an output of the snapshot; `outsideReads()` zero | planned; needs the user's go-ahead on the coupling |
| SL-4 | defaults and docs | the user's decision on `ℓ`, `m`, `w`, `β`, `θ` and whether it becomes a box's default | — |

### SL-0's measurement

`tools/mirror-band/sl0.py` (one thing changed per comparison) runs
`gf1-jump` and the shipped mirror (`control`) at `k = 3`, PlasmaSize 0.1,
0.05 and 0.025, each against a `k = 5` (or `k = 4`, `table
--reference-degree 4`), PlasmaSize 0.025 reference of the same problem,
and reads `B` on a fine `(R, Z)` grid in strips of the reference's `Ψ` at
the labels, at 0.01 and 0.99, inside, and at the zeros, with the particle
fraction beyond the labels and the least density.
→ **[M-660](MEASUREMENTS.md#m-660)**.

What it shows, and what it leaves open for the user's decision:

* **The extension's width is set by the profile, not by the mesh.** On
  `gf1-jump` the outer extension is 6.5 mm at the midplane and an element
  of the coarse rungs 25 to 100 mm, so the outer label is pre-asymptotic on
  every rung and reads as the cut rule does; the inner one (55 mm) reads 2
  to 6 times below it. SL-1's rate needs `h < s₀/2` there, about 3 mm at
  the outer label: the grading the extension was meant to avoid, or
  label-line accuracy from MEQ adapting inside a MaNTA session
  (`MIRROR-BAND-PLAN.md`, the item after MB-0).
* **Beside profiles already flat at the labels it is a regression**: the
  shipped mirror's labels lose a factor 46 to 150 (§5's steepness risk,
  measured). A key that is on for a jumping profile only is one answer;
  `Width` scaled to the mesh is another.
* **Where the inner zero lies past the axis's `Ψ`**, the extended density
  reaches `R = 0` non-zero (the shipped mirror): the electrode's shadow
  fills with plasma.
* **The added plasma moves the answer** by 1.4e-3 of the span inside on
  `gf1-jump`: a change of the model the user chooses, not an error.

## How this differs from what came before

* **MB-0's removed band-edge extension** (`MIRROR-BAND-PLAN.md`, *Inventory*:
  `meq::BandEdgeExtension`) replaced the transport code's profiles INSIDE
  the plasma, on `[0, α]` and `[1 − α, 1]`, by a polynomial
  `v tᵖ(1 + a u + b u²)` reaching the labels. That polynomial was not
  sign-definite, and on GF1 went to `N_D = −1.07e19`, which is why a
  density is never negative and the band became the whole plasma. **This
  extension leaves `[0, 1]` untouched, lives only beyond the labels, and is
  positive by construction** (`C ≥ 0`): it answers the rule rather than
  relaxing it.
* **MB-2's grading** buys the label's `O(h)` back with a small `h` around
  the label lines. This removes the `O(h)` instead, and moves the question
  to whether the mesh resolves the extension's width (§5). The two compose:
  a graded mesh resolves the extension too.
* **MB-3a** (M-636) attributed the label lines' slow `B` to the solved
  field's own gradient in the labels' cut elements, which is exactly what a
  continuous F removes.
* `CLAUDE_DECLINED.md` carries no entry on band-edge extensions; MB-0's
  inventory is their record.

## Parallel width

The extension is per-point algebra inside the source's evaluation — a
quartic, `C` and its derivatives — so the unit is the quadrature point as
today, threaded wherever the source is, with no shared state (the label data
and zeros are computed once per profile at construction, `O(1)`: a scan and
bisection per label). The gauge's extra knots are a handful more border
unknowns. No new loop.
