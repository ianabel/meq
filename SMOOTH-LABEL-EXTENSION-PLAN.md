# SMOOTH-LABEL-EXTENSION-PLAN.md: a mirror's profiles continued smoothly to zero past its labels

**THE USER'S IDEA, 2026-12-09.** "Let's extend the profiles to zero, but
keep the labels where they are, so the extensions are psi_N < 0 and
psi_N > 1. We don't pin where the profiles go to zero, we just extend with a
predetermined function C(x) where C(x) = 0 for x < 0, C(x) ~ x for x >> 1,
everywhere positive and blended to go to zero at say 3rd or 4th order, so we
don't have the negative issue, and we don't have to work out where the zero
crossing is a priori; this will be steep, but steep and smooth beats the jump
it seems."

**AN OPTION, OFF BY DEFAULT, THAT ACTS ONLY WHERE F JUMPS.** The user's
decisions on SL-0's measurement (2026-12-09):

1. `[source.extension] Type = "smooth"` stays an option and off by default,
   in `meq` and in `meq.manta`. With it on, it acts at a label only where F
   would jump there, decided per label and per profile (§3, *Where it
   acts*); a label where F is continuous keeps today's path, so the shipped
   mirror runs bit for bit as with the key off.
2. The ramp's width stays the profile's own (slope-derived, §2) by
   default. The physical boundary layer is narrow anyway; the outer label
   of a steep profile is not resolved without grading, and that is
   accepted. A minimum ramp width is opt-in, with no default (§2, *The
   minimum ramp width*), and whether adaptivity at the labels serves better
   waits for adaptivity inside a session (`TODO`).
3. Where the inner extension would end past the axis, §3, *Where the inner
   extension ends*, says why and what the run does.
4. The plasma the extension puts beyond the labels, and the shift it makes
   inside, are a modelling choice, recorded in `docs/rotation.rst` as one;
   the plain jump stays available with the key off.

The stages SL-1 to SL-3 follow; no default changes (SL-4 is not taken), and
SL-2 is not built: where the extension acts the source is integrated on the
fixed rule (§4, *The cut rule*).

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
  A density flat or rising at a label where F jumps (a flat density beside a
  sloped temperature, or under the midplane gauge with `ω ≠ 0`, §3) has no
  zero in its Taylor continuation. The quartic term guarantees one: a flat
  profile ends at exactly `s₀ = w`, and a falling one where its slope says,
  within `(s₀/w)⁴`. **The rule is the slope's width smoothly capped at `w`**:
  `s₀` is a smooth minimum of the slope's width `a = (v_L − f)/|v_L′|` and
  `w`, continuous and monotone in the label's data, so a steep profile ends
  near `a` and a flat one at `w`. A cap that never shortened a sloped ramp
  would not be continuous: as the slope goes to zero `a` grows without bound
  while the flat profile ends at `w`, and a Newton iterate or a resolved
  table crossing zero slope would jump between models. Where the cap
  shortens a ramp the mesh must resolve the shorter one: at the default
  inner width `gf1-jump`'s inner ramp, its slope's near 0.057, ends at 0.027
  (→ **[M-670](MEASUREMENTS.md#m-670)**). It is a MODEL width — where a flat profile is taken to
  end, which nothing in the transport code's state determines — and stays
  configurable; the width of a falling profile's ramp is its slope's, by the
  user's decision. A rigid rotor gives no other length to take it from.
  **At the inner label the width is a fraction of the vacuum's room**,
  `w_in = f (Ψ_ax,vac − 1)`, `[source.extension] InnerWidthFraction` `f`,
  default ⅓; `Width` is the outer label's. `Ψ_ax,vac − 1 =
  ψ_inner/(ψ_bnd − ψ_inner)` of the `[[coils]]`' vacuum field at the two
  label points (`meq::innerExtensionRoom()`: the filaments under
  `"filament"`, the rectangles otherwise), read before the solve, so every
  start and every resolve takes the same width and the model is fixed: a
  requested mode that converges. **Why ⅓**: the user's rule was ⅓ unless the
  gap from the inner label to the axis is typically only one or two cells,
  then ½; on `gf1-jump` and both shipped mirrors (one set of coils and
  labels, room 0.0932) the gap spans 2.2 cells at PlasmaSize 0.1, 4.8 at
  0.05, 6.5 at 0.035, 10.0 at 0.025 and 11.1 at 0.02 along the midplane,
  so ⅓ (→ **[M-671](MEASUREMENTS.md#m-671)**). `1 − f` is the
  share by which the plasma may shrink the room (`gf1-jump`'s answer by
  23%) before a flat density's inner zero passes the axis. *Not taken:* a
  width of one or two cells would make the model change with `h` and
  converge to the plain jump as `h → 0`, not to a fixed extended model — a
  regularisation of the jump, not a requested mode that converges — and it
  would give back the rate the extension buys. Quartic and not
  `(s/w)^{ℓ+1}`, so the label's derivatives to the third are untouched at
  every `ℓ`.
* **`β`, `[source.extension] Blend`, default ½**: the fraction of the
  label's height over which `C` rounds the argument off, `δ = β(v_L − f)`.
  Derived from the label's value, so the extension scales with the profile
  and is invariant under its units. `0 < β ≤ 1`; `β ≤ 1` is what keeps the
  blend away from the label.
* **The blend never acts inside `[0, 1]`**: the wrapper returns the table
  itself there (the same call, so the same bits), and outside reads only the
  four label numbers.

### The minimum ramp width

**`[source.extension] MinimumWidth`, `w_min`: opt-in, with no default.**
Absent, the run is the slope-derived extension above, bit for bit. Given,
a density whose slope width `a = v/|v′|` at a label is under `w_min`
(falling faster than `v/w_min`) takes a relaxing slope in place of its
Taylor line:

    A′(s) = s_min + (v′ − s_min) e^{−s/λ},   λ = a/2,   s_min = −v/(2 w_min − a),

the backstop and `C` as before. So `A(0) = v`, `A′(0) = v′` (`C¹` at the
label), and the slope rises from `v′` towards `s_min`, never steeper than
the Taylor line, so `E` lies above the slope-derived extension everywhere;
positivity is `C`'s, as before. The fall of the first, steep part is
`|v′ − s_min| λ < v/2`, and `s_min` is chosen so that what is left ends at
`w_min` (to the exponential's tail and the backstop's `(s/w)⁴`). At
`a = w_min` it is the Taylor line exactly, so it switches on continuously
in the table, though not differentiably. Its columns are closed form: `λ`
and `s_min` are algebraic in `v` and `v′`, and the table weights carry
them (`LabelExtensionProfile`, forward partials). Densities only, and
`LabelOrder = 1` only: at `ℓ = 2` the relaxing slope cannot meet `v″` and
reduce to the Taylor curve at the switch, which would then jump.

*Why `λ` follows the slope and not `w_min`*: the user's sketch ties the
relaxation length to `w_min`. A slope `v′` held over a length `λ` falls by
about `|v′| λ`, and when that exceeds `v` the profile reaches zero within
`λ`, at its own steep width. No `λ` fixed by `w_min` survives an
arbitrarily steep label. With `λ = a/2` the steep part spends at most half
the label's value, and `s_min` places the zero.

**Positivity is structural**: `E ≥ f ≥ 0` because `C ≥ 0`, for any table,
any label data and any `ℓ`; nothing in it can be made negative by a steep or
a rising profile. Beyond `s₀`, `E = f` exactly; a Taylor polynomial that
turns back up past its first root is never read.

## 3. What extends

| | extension | floor `f` | why |
|---|---|---|---|
| each ion's `n̂_s` (or `Density`, incl. a `Neutralising` ion's quasineutral density) | `E`, its own label data | 0 | the profile goes to zero |
| the electrons' `n̂_e` | `−(1/Z_e) Σ_ions Z_i E_i`, quasineutrality's | — | positive since every `E_i` is; `C^ℓ` at the label since the label data already satisfy quasineutrality; **route A's own rule** (`MANTA-EQUILIBRIUM-PLAN.md` §8.5.1: `n̂_e = −(1/Z_e) Σ Z_i n̂_i`) |
| each `T_s` | `E` with a floor, where sloped at the label; else its table | `θ T_L`, `[source.extension] TemperatureFloor` `θ`, default ½ | a temperature must stay positive where a density is not zero (the closure refuses otherwise); it falls to `θ T_L` and holds |
| `ω` | `A(s)` with no backstop and no blend, where sloped; else its table | — | any sign; read only inside the support, `s < max s₀`, so bounded |
| `g g′` | refused unless zero | — | a box mirror's is zero; a table would need its own decision |
| `φ` | quasineutrality's root at every point, unchanged | — | where every density is zero at once the closure already reads no potential (`leadingCoefficients()`) |

More than one negative species is refused (the electrons' rule names one).

### Where it acts

**At a label, the extension acts where F jumps there**, read before the solve
off the unextended source (`RotatingSource::labelCheck()`): `max |F|/R` over
`R ∈ (0, R(label)]` at that label, against `|F|/R`'s peak along the straight
curve from the limiter's point (`Ψ = 0`) to the electrode's (`Ψ = 1`), above
**`[source.extension] JumpThreshold`, derived as `[accuracy] Target`** (5e-7)
unless given. F is the test and not the tables' slopes: `F = μ₀R²∂p/∂ψ|_R`
carries each density's `e^{A_s}`, and under the midplane gauge a set of
tables all flat at a label still has `∂n_s/∂ψ|_R ∋ −n_s m_s ω² R_0 R_0′/T_s`
wherever `ω ≠ 0` (the `φ′` terms cancel by quasineutrality,
`RotatingSource.hpp`, *What F is*). Under the fixed radius F is pointwise
and the curve gives only the radii; under the midplane gauge `R_0′` at a
label is the answer's, and the line's stands in for it in a test against a
threshold. The run prints each label's relative F and what it decided.

At a label where it acts, per profile, each at the same threshold:

* **an ion's density is extended to its zero**, flat or not, unless it is
  zero at the label (its value below the threshold times its peak, where
  nothing falls). A flat density left as its table would stay non-zero to
  the support's end, and any temperature still ramping there would put F's
  jump at the support's end instead;
* **a temperature and `ω` are extended only where sloped** (`|v′|` above the
  threshold times their largest `|v|` on `[0, 1]`); a flat one is its table
  as it stands, today's path, read past its end (the run's "reads a profile
  table past its ends" warning names it);
* **the electrons** are quasineutrality's past a label where an ion is
  extended, and their table elsewhere.

Where it acts at neither label nothing is wrapped, the support stays
`(0, 1]`, the gauge's knots and the cut rule are today's, and the run is
today's bit for bit. Measured: on the shipped mirror (fixed radius
`R_ref = 0.213`, every table flat at both labels) F is exactly 0 at both
labels, and `ψ`'s coefficients, `ψ*`'s, `ψ`, `B_R` and `B_Z` with the key on
equal the key-off run's to the bit at `k = 3`, PlasmaSize 0.1, 0.05 and
0.025 (PARDISO reproducible at 8 threads); on `gf1-jump` (every table sloped
at both labels) the run is the one measured before the test existed, to the
bit, at every rung. **The shipped mirror in the midplane gauge is
extended, as intended** (the user's decision): there F at the outer label
is 1.8e-3 of its peak on the line (1.1e-3 on the solved answer) and at the
inner 1.5e-4, through `ω`'s term above — a jump the rule exists to remove —
so the extension acts and its flat densities end at `Width`.

### Where the inner extension ends

`ψ = 0` on `R = 0`, so the largest `Ψ` anywhere is the axis's,
`Ψ_ax = ψ_bnd/(ψ_bnd − ψ_inner)`, the same at every `z`: past the inner
label there is `Ψ_ax − 1 = ψ_inner/(ψ_bnd − ψ_inner)` of room, the flux the
electrode's shadow holds over the flux between the labels. For a uniform
vacuum field that is `R_e²/(R_l² − R_e²)`, 0.089 for the shipped labels at
0.1 and 0.35 m. Measured: the shipped mirror's starting state and answer
1.093; `gf1-jump`'s start 1.093 and answer 1.072 (its plasma's diamagnetism
shrinks the room).

* **The shipped mirror's case was the flat one**: forced on, its flat
  densities end at `Ψ₀ = 1 + w = 1.1`, past 1.093. With the extension acting
  only where F jumps it is not extended at all in its own fixed-radius
  gauge.
* **`gf1-jump`'s inner zero**: its slope's is at `Ψ₀ = 1.057`; capped at
  the default inner width it is at `Ψ₀ = 1.027`, `R = 0.0786 m` at the
  midplane, 0.045 of the span short of its answer's `Ψ_ax` (1.072).
* **A jumping profile can reach past it.** At `ℓ = 1` a density falling
  inward ends by `w` and at its slope's linear width `v_L/|v_L′|` if sooner,
  so it reaches the axis once both exceed the room; a density rising inward
  can end past `w`. So past-the-axis is reachable with the default `Width`
  0.1 against rooms near 0.07 to 0.09.
* **What the run does.** Under a crossing gauge (midplane, vacuum-midplane)
  the midplane crossing `R_0(Ψ)` exists only below `Ψ_ax`, and the gauge's
  knots past it have no crossing: the solve cannot start (measured: the
  midplane-gauged shipped mirror at `Width` 0.1 stops in its first residual).
  **Refused by name** on the starting state's `Ψ_ax`, naming the inner
  width that fits. The default inner width, ⅓ of the vacuum's room, ends a
  flat density at `Ψ = 1.031` against the vacuum axis's 1.093.
  Since the answer's room can be smaller than the start's (`gf1-jump`), a
  solve that then fails says so beside its Newton report. Under the fixed
  radius the solve is well posed, the densities reach `R = 0` non-zero, and
  the write phase warns by name and records `plasma_support_past_axis`,
  `plasma_support_axis_psi_n` and `plasma_support_axis_density` in the
  `.nc`. Clipping the support at the axis is not a remedy: no point lies
  past `Ψ_ax`, so it would change nothing.

**The support** becomes `x_lo < Ψ ≤ x_hi` with `x_lo = −max_s s₀^in`, `x_hi
= 1 + max_s s₀^out` over the ions' densities: the outermost zero. F vanishes
there to order `m − 1`, so the support's motion with `ψ_inner` and `ψ_bnd`
carries no edge term. The axial bound is unchanged.

**The midplane gauge's crossing** `R_0(Ψ)` must cover the support: its
`meq::CardinalSpline` clamps outside its range, which would put a kink in F
at the label through `R_0 R_0′`. Its knots span the extension's reach, at a
spacing no wider than the band's (`GradShafranovSolver::setMidplaneGaugeRange()`):
on each side it acts, the further of the support and the label's backstop
width, which no support the data give passes. The reach is the inputs', so a
resolve whose table moves the extension's zeros keeps the knots where they
were, and each crossing stays one unknown, as the state's response reads it
(`MirrorLabelExtension`'s table handed in); every surface in the
extension still crosses the midplane once (its precondition, checked as
now). On `[0, 1]` the interpolant moves at the `h⁴` level of the knots, the
not-a-knot spline being global. The fixed-radius gauge needs nothing.

**Route A.** The moment rows integrate on `[0, 1]` only (the user's
decision): each ion's `V′⟨n_s⟩` and `L̃` are MaNTA's on the band, and the
plasma past the labels is counted in neither. That plasma is a modelling
artefact of the extension, not a conserved quantity: **each species' share
beyond the labels, as a fraction of its `[0, 1]` content**, is recorded in
the `.nc` (`content_beyond_labels_<species>`) and the snapshot
(`contentBeyondLabels`, the module's `content_beyond_labels`), integrated by
the moment rows' own points over the whole support and split at the labels
(`GradShafranovSolver::contentBeyondLabels()`). The extension reads each
unknown table's label value and derivatives, linear in the content
unknowns, and `E` is algebraic in them, so its columns are closed form:
`ContentBasis::basisThrough()` maps the wrapper's table weights
(`Profile::tableWeights()`, value and slope levels separately, and the
continuous curvature's) through the basis's entry map, at the three column
sites (`columnAt`, the face columns, the motion of the inputs), whichever
profile is the unknown. `s₀` moves with them, but F vanishes there to order
`m − 1`, so its motion has no column. **What extends, and the support's
range, are the inputs' alone**, so every start solves one discrete problem
(an unchanged content resolves in no step): the labels it acts at are those
where the configuration's tables put a jump in F (§3's rule, the factory's);
there every ion's `N_s` and `ω` extend whatever the unknowns' values, and the
temperatures, being tables, by §3's per-profile rule. The range is
**`contentExtensionHeadroom` = 1.5 times** the label's backstop width, since
the support must be fixed while the zeros move with the unknowns, and a
range read off the start's zeros would move the gauge's knots, and so the
answer, with the start. An iterate whose zero leaves that range is refused
(`ExtensionBeyondSupportError`) and the line search rejects the step;
1.5 is a margin, not a measured optimum. `LabelOrder` 3 is refused there
(its table weights are not built). The gauge's reach is this support, its
knots spanning it exactly (rounding the range out to whole spacings can pass
the axis's `Ψ`, where the crossing does not exist), and they are laid again
on a session's reused solver, whose new source can move from a table's reach
to the contents' (`Run`, `layMidplaneGauge()`).

## 4. What it removes or changes

* **The jump at the labels.** F is `C^{ℓ−1}` across each label, so the
  label's edge term is zero and the label is no longer a support boundary.
* **The cut rule.** It cuts at `Ψ = 0` and 1, where with the extension F is
  continuous and nonzero on both sides; it would have to cut at the zeros
  instead, where F vanishes to order `m − 1`. Neither cut is needed for the
  Jacobian (no jump), only for quadrature: a fixed rule on an element a
  `C^r` kink crosses errs at `O(h^{r+1})` of the element's integrand.
  **Where the extension acts the run takes the fixed rule** in place of
  a box's default cut rule, says so, and refuses a `CutRule = true` the
  file writes; where it acts at neither label the cut rule runs as today.
  The fixed rule's order is `2k + [source.extension]
  QuadratureExtraOrder`, 4 by default: M-670 measured the rule's share at
  `2k + 4` as of the discretisation's size on its rungs, and M-680 that no
  order to 25 meets `[accuracy] Target` at `k = 2` or 3, the share falling
  about 3 a halving of `h` and not steadily with the order, so no formula
  in `k` and `Target` derives it; `extra = 4` meets 1e-4 at PlasmaSize
  0.025 and 1e-3 on every rung measured.
  **SL-2, the exact rule cutting at the labels and the zeros, is not built**
  (the user's decision): the extension is already a modelling
  approximation, and the exact cut rule's cost is what made the plain jump
  expensive (`CLAUDE_DECLINED.md`, *A nested two-level-set cut rule under
  the label extension*).
* **The support's ends** move from the labels to the zeros.
* **The label definitions**: unchanged (above).
* **The band**: still `[0, 1]`; its edge lines are now smooth level lines.
  MB-3's one-sided readings at the labels become ordinary readings.
* **The expected HDG rate at the labels**: `q_h` pointwise
  `O(h^{min(k+1, ℓ+1)})`, at the zeros `O(h^{min(k+1, m)})`, both once the
  mesh resolves the extension (§5).
* **The label warning** (`Run`: "F at the outer label is … of its peak …
  order 1.5") reports a jump the extension removes; where the extension acts
  the run prints the extension's reach instead, and where it acts nowhere
  the warning is today's.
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
  (`C¹` matching fixes it at `v_L/|v_L′|`), and stays so (the user: the
  physical boundary layer is narrow anyway); an unresolved outer label
  without grading is accepted. Near the throats the flux surfaces close in
  and the extension narrows with them.
* **Newton**: F's slope in the extension is the profile's own steepness;
  `dF/dψ` carries `C′` and `C″` of a steep argument. No edge term is missing
  anywhere, so the Jacobian is exact. SL-0 reports the steps.
* **`requirePositiveDensities()`** (route A) checks the band's own basis on
  `[0, 1]` and is unaffected; the extension cannot be negative.
* **The answer changes, by design, and the user accepts it as a modelling
  choice.** The extension carries current where today F is zero, between
  the labels and the zeros: on `gf1-jump` about 2% of the particles sit
  beyond the labels and `ψ` inside moves by 1.4e-3 of the span
  (→ **[M-669](MEASUREMENTS.md#m-669)**). The plain jump stays available
  with the key off; `docs/rotation.rst` states the trade-off.
* **The tokamak path**: unchanged; refused by name beside it.
* **The device path**: the rotating source has no device form
  (`SourceView.hpp`); the extension is refused under a Device until it does.

## 6. The stages

| stage | what | acceptance (each fails first) | state |
|---|---|---|---|
| SL-0 | the prototype: `[source.extension]`, `meq::LabelExtensionProfile`, the support range, the gauge range; acting per label and per profile where F jumps (§3); the fixed rule where it acts; file-driven runs only (refused under a session or a table handed in) | unit: `C` against its closed form at `m` 2 to 5 (values and derivatives at 0, 1 and inside, `C ≥ 0`); the wrapper bit for bit on `[0, 1]` and past an inactive label; one-sided derivatives at the label equal to order `ℓ` and not `ℓ + 1`; `C^{m−1}` at the zero; the derivatives against differences; the electrons' extension quasineutral; `JumpThreshold` derived from the target and read off-default. **The measurement** (below); the shipped mirror bit for bit with the key on | **built and measured** (M-669), branch `feature/smooth-label-extension` |
| SL-1 | the rate at the labels as a test | `MirrorLabelExtension`: `gf1-jump` at `k = 3`, the PlasmaSize 0.1 mesh refined uniformly to `h` 0.0125, the reference-free successive differences of `B` in the inner label's strip, both ratios at least 3 a halving with the extension at `ℓ = 1` (design 4), at `InnerWidthFraction` 0.6, where the inner ramp is its slope's and the rungs resolve it; the same assertion red without it on the fixed rule and on the cut rule (controls run by name). The outer label's extension, 6.4 mm, is under `h/2` on no rung the test can afford and is printed, not asserted (decision 2). | **built and measured** (M-783): 5.4 and then 6.9 at 0.6 on both half-discs, and 2.5 and then 2.1 on the cut rule without the extension; on rungs meshed at each PlasmaSize (M-670), at the default ⅓, where the cap shortens the inner ramp to 0.027, 3.7 and then 1.6, a resolution matter (`TODO`, *Adaptivity at a mirror's labels*) |
| SL-2 | exact integration: the cut rule at the labels as breakpoints of a two-sided integrand, and at the zeros — **not built** (the user's decision; §4, *The cut rule*): the fixed rule where the extension acts, its order `QuadratureExtraOrder` | the three cases of the rule taken (acts and absent: fixed; written true: refused; acts at neither: the cut rule), `RunSession`; the order's share per `k` at `2k + 4` to `2k + 16` against `2k + 25`: no order meets `Target`, the share falls with `h` (M-680); parked, `EXTENSION-QUADRATURE-NOTE.md` | not built; the fixed rule and its key built, untested until the merge gate clears |
| SL-3 | route A: the extension's columns in the content rows; the session; `linearise()`; the key reaching MEQ through the coupling's table, off by default in `meq.manta` | Newton quadratic on the content-driven mirror with the extension; `linearise()` against differenced solves; the extension's particle fraction an output of the snapshot; `outsideReads()` zero | in progress: tables handed in (a front end's, a session's) are extended and decided afresh at each resolve; the wrappers' table weights built (unit-tested against differences, LabelOrder 1 and 2; 3 refused), and `stateResponse()` on `gf1-jump` with the electrons' density handed in matches four resolves differenced to 3.3e-7 of its scale (`MirrorLabelExtension`). Route A built: `ContentDrivenMirror`'s step pieces meet their difference ladders with the extension on, under a fixed and a following `τ` (red with the extension's columns replaced by the table's); a content session beside the extension resolves warm (`RunSession`); `meq.manta`'s `[MEQEquilibrium] Extension` table, off unless given |
| SL-4 | defaults | — | not taken: the extension stays off by default (decision 1) |

### SL-0's measurement

`tools/mirror-band/sl0.py` (one thing changed per comparison) runs
`gf1-jump` and the shipped mirror (`control`) at `k = 3`, PlasmaSize 0.1,
0.05 and 0.025, each against a reference of the same problem at PlasmaSize
0.025, and reads `B` on a fine `(R, Z)` grid in strips of the reference's
`Ψ` at the labels, at 0.01 and 0.99, inside, and at the zeros, with the
particle fraction beyond the labels and the least density. **The reference
is `k = 4`** (`table --reference-degree 4`, the default): the cut rule's
`k = 5` reference on `gf1-jump` needs 8.7 GB, over the budget. A `k = 4`
reference bounds the finest rung's error only to its own, so that rung's
rate against it is a lower bound where the two errors are alike; the
successive differences, which need no reference, carry the rates.
→ **[M-669](MEASUREMENTS.md#m-669)**.

What it shows:

* **The extension's width is set by the profile, not by the mesh.** On
  `gf1-jump` the outer extension is 6.4 mm at the midplane and an element
  of the coarse rungs 25 to 100 mm, so the outer label is pre-asymptotic on
  every rung and reads as the cut rule does; the inner one (55 mm) reads 2
  to 6 times below it. The outer label's rate needs `h < s₀/2`, about 3 mm:
  grading, or label-line accuracy from MEQ adapting inside a MaNTA session
  (`MIRROR-BAND-PLAN.md`, the item after MB-0). Accepted (decision 2).
* **Applied where F is continuous, it costs the labels** 150 to 210 times
  on the shipped mirror. With the extension acting only
  where F jumps the shipped mirror is not extended and runs bit for bit as
  without the key (§3, *Where it acts*).
* **The added plasma moves the answer** by 1.4e-3 of the span inside on
  `gf1-jump`: accepted as a modelling choice (decision 4).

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
