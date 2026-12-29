# One bordered Newton at the plasma edge: exact cut integration and semismooth maxima

**Built in part** (§7). On `main`: CE-0 to CE-3 in the library; CE-6 for an
mhd box; CE-8, the driver's default beside a mirror's box, short of its GF1
race. On branches: CE-5, red (`feature/ce5-driver-no-sweeps`), and MEQ's half
of CE-7 (`test/limited-jzero-refinement`, `fix/limited-k3-psib-floor`). CE-4
is not started. A tokamak still runs on the fixed rule and the freeze.

It replaces every outer loop MEQ runs at the plasma edge — `[solver] PlasmaSupportSweeps`, the freeze it rests on, and
`[solver] PicardSweeps` — with **one bordered Newton**, and makes a profile
that does not vanish at the edge (`j = 0`) solvable. Its two halves:

* **Route A, exact cut integration.** On each element the plasma edge cuts,
  the source is integrated exactly over the plasma's part of the element on a
  rule rebuilt at every iterate, and the Jacobian carries the edge's domain
  derivative.
* **Route B, semismooth Newton.** The remaining max-type decisions — the
  support's membership, the limiter contact, limited against diverted, the
  axis value — are kinks, and each step takes an element of their Clarke
  generalised Jacobian.

`CLAUDE_FB.md`, *The plasma edge caps the order* and *At `j = 0` the
question does not arise*, is the record this starts from.
`PLASMA-EDGE-PLAN.md` is its **later extension**. That plan puts the interface
into the discretisation, to go past the cap this plan stops at; nothing here
depends on it.

**WHAT HAS CHANGED SINCE THE CUT RULE WAS DECLINED** (`CLAUDE_DECLINED.md`,
*Cut quadrature, Algoim and moment fitting*): nothing about the order. An
exact rule still moves the `k ≤ j` threshold not at all. What this plan buys
is the other two things.

* **`j = 0` solvable.** This is a capability MEQ lacks. It is not a repair of
  the shipped machines: every confined example has `F( 0 ) = 0`
  (→ **[M-423](MEASUREMENTS.md#m-423)**). What it opens is a physical
  pedestal table, whose current does not vanish at the separatrix.
* **No outer loop.** The freeze the support sweeps rest on manufactures a
  jump at any `j`. The threshold is held in absolute flux while `F` is
  evaluated at the live normalisation, so where `ψ` crosses the frozen value
  the live `Ψ` is not zero. F shaped's cold first attempt fails on exactly
  that (→ **[M-315](MEASUREMENTS.md#m-315)**). Under a live support with a
  fixed rule, a Jacobian that jumps as quadrature points cross the edge holds
  Newton to order 1.7–1.8 at `j = 1` (`CLAUDE_FB.md`, *At `j = 0`*). An exact
  rule removes both.

The user chose both routes together, and chose to start only from cut rules
as published on simplices. §4 is that choice worked out.

## 0. The accuracy this delivers

The best approximation of unfitted `P_k`, with `F ~ Ψ^j` at the edge
(→ **[M-09](MEASUREMENTS.md#m-09)**):

| | best approximation, unfitted `P_k` | MEQ's fixed rule today | this plan |
|---|---|---|---|
| `ψ_h` | `min( k+1, j+2.5 )` | `min( k+1, j+1.5 )` | `min( k+1, j+1.5 )` |
| `q_h` | `min( k+1, j+1.5 )` | at its bound | at its bound, `j = 0` included |
| `ψ*` | `min( k+2, j+2.5 )` | `min( k+2, j+2 )`, `j+2.5` with the rule raised | `min( k+2, j+2.5 )` at `j ≥ 1`; short of it at `j = 0`, `k ≥ 2` |

**Measured at CE-2** on `MovingPlasmaEdge`, the support read off `ψ_h` and
integrated on the cut rule (→ **[M-434](MEASUREMENTS.md#m-434)**).
`j = 0` is solvable, which is the capability, and `q_h` reaches its bound
there. **On a fixed mesh with exact cut integration `ψ_h`'s target is
`min( k+1, j+1.5 )`**: the exact rule leaves `ψ_h` where the fixed rule has
it, to the second figure, at every `j` and `k`. The unfitted best
approximation's `min( k+1, j+2.5 )` is `PLASMA-EDGE-PLAN.md`'s acceptance, on
the two-subdomain route. `ψ*` gains its half order at `j ≥ 1` (3.49 and
3.55 at `j = 1`, `k = 2, 3`, against the fixed rule's 2.77 and 2.66), and at
`j = 0` reads 2.65, 1.51 and 2.14 against 2.5, a deliberate red in
`PlasmaEdgeConvergence` (`TODO`, *The cut rule's rates at the plasma edge*).
That shortfall is the far field's answer to the discrete edge's position
error: on the current route it has the shape and size of the delivered
current's error, whose edge part, `[F]` times that position error, falls at
about `ψ_h`'s rate at the edge, 1.4 at `k = 2`, and dominates it on fine
meshes (→ **[M-437](MEASUREMENTS.md#m-437)**). **Prescribing the plasma
current does not remove it**: with the current border the delivered current
is the exact one by construction, and `ψ*` reads 2.53, 1.54 and 2.14, its
errors within 18% of the current route's at every `k` and `n`; the scale
restores the total by moving the interior's source, and the edge's
displacement stays (→ **[M-441](MEASUREMENTS.md#m-441)**). So on this
route `ψ*`'s far field at `j = 0` is held to `ψ_h`'s edge accuracy,
`j+1.5`, on either border; whether the target moves is the user's decision.

## 1. The discrete residual and its Jacobian

### 1.1 Conventions

`σ = ψ_a − ψ_b` is **signed**. The Solov'ev fixtures have their axis at a
minimum and every mirror's span is negative, and
`NormalisedSource::supportAdmits()` tests a product for that reason. Write
`s = sgn σ`. Then

```
Ψ = ( ψ − ψ_b )/σ                  Ω_p = { Ψ > 0 } = { s( ψ − ψ_b ) > 0 }
F( R, z, ψ ) = λ P( R, Ψ )/σ       P = μ₀ R² p′( Ψ ) + g g′( Ψ ),  λ the current scale
```

`F_out( R, z )` is `NormalisedSource::fOutsidePlasma()`: zero for a plasma
source, and the coil term for `meq::CoilAugmentedNormalisedSource`. The
potential row of the NPC residual carries `−w F/R φ_i` (`SourceIntegrator`),
and the flux and trace rows carry no `F`.

### 1.2 The level set is the element's own `ψ_h`

**The cut on element `K` is the zero set of `s( ψ_h|_K − ψ_b )`, a
polynomial of degree `k`** in the reference coordinates. It is degree `k`
because `ψ_h` is the `P_k` potential; `ψ*` is the `P_{k+1}` field.
`ψ_h` is discontinuous across faces, so the edge is a broken curve. That
matters to nothing here: each element integrates its own piece, and the
pieces' mismatch at a face is the face jump's size, `O( h^{k+1} )`, which no
cap above reaches.

Three reasons, each sufficient, for this field and not another:

1. **The cut is where the integrand's own argument changes sign.** `F` reads
   `Ψ( ψ_h )`. With the cut on `ψ_h`, every volume point has `Ψ > 0`, and no
   profile table is evaluated below `Ψ = 0`. What a table does past the edge
   then stops mattering: the freegs4e-derived tables' even extension to
   `Ψ = −0.3`, and any future table's. On any other field the two disagree in
   an `O( h^{k+1} )` sliver. There `F` is either read below the edge or cut
   where its argument is not zero, and at `j = 0` that is a term with no
   counterpart in the problem.
2. **The Jacobian stays element-local**, which is what the hybridization can
   eliminate. `δψ_h` on `K` involves only `K`'s potential dofs, so the edge
   term is a block on `K`'s diagonal. A continuous surrogate (`ψ̃_h`,
   `meq::StateInterpolant`) couples `K` to its vertex neighbours' dofs. `ψ*`
   couples it to `Reconstruct()`, whose transpose upstream gives per listed
   element, at one restricted reconstruction per input on the host
   (`BuildReconstructionOperator()`, → **[M-419](MEASUREMENTS.md#m-419)**). Either is the coupling that made
   `ψ_ax` a border rather than a rank-one update (`CLAUDE_HDGGS.md`, *What
   works*).
3. **The edge located more exactly buys no order.** The exact edge is an
   upper bound on what `ψ*` could buy, and it buys none (`CLAUDE_DECLINED.md`,
   *Locating the plasma edge with `ψ*`*).

**Under `[conductors] Model` the level set is `ψ_p,h + I_r ψ_c`**. `I_r ψ_c`
is the degree-`r` nodal interpolant of the exact conductor flux on `K`, at
`r`'s Gauss–Lobatto nodes and written in `K`'s own degree-`k` basis, cached
once per mesh, since the currents do not move in a forward solve
(`SourceIntegrator::buildConductorInterpolant()`). The source's per-point
cache (`SourceIntegrator::buildConductorCache()`) is at fixed points, and a
cut rule's points move every iterate; evaluating `ψ_c` there would cost 23
cross-section quadratures per point on a 23-rectangle machine. Every cut
consumer reads the sum's point values and gradients: the rule, the residual
and `J^Γ`, the borders' edge parts, the delivered integrals, the element
regions, the estimator and the driver's current. An uncut element keeps the
exact per-point cache. Free coil currents are refused beside a conductor
model (`solveWithNormalisation()`), so the interpolant never meets a moving
current. **`r` is `CutPlasmaEdge::conductorInterpolantDegree`, derived
`r = k`**, so the level set stays one degree-`k` polynomial; `1 ≤ r ≤ k` is
taken and `r > k` refused, since the rule, its tables and every cut
consumer's point values and gradients would then read a second polynomial.
Measured: the interpolant's largest error at the cut rule's points converges
at `r+1` (2.15, 3.11, 4.81 at `r = k = 1, 2, 3`; 2.15 and 3.11 at
`r = k−1`), and the split on the cut rule reaches the unsplit answer's
errors to 0.4% (→ **[M-442](MEASUREMENTS.md#m-442)**).

### 1.3 The residual on one element

```
r_K,i = − ∫_{K ∩ Ω_p} F( R, z, ψ_h ) φ_i / R  dx  −  ∫_{K \ Ω_p} F_out φ_i / R  dx
```

Each integral is taken on a rule that is exact for `K ∩ Ω_p` and its
complement (§4). The pointwise gate `insidePlasma()` is **not** applied at a
cut rule's points. A point within round-off of the edge could flip, and a
flip is the jump of size `w_q F( 0 )` this plan exists to remove. An uncut
element is certified wholly inside or wholly outside (§4.3), and keeps today's
rule and gate, which then agree with it.

**Membership** — which inside pieces belong to the plasma — stays XP-1's
connected component, decided per evaluation (§2.1), with one refinement at a
tracked X-point (§1.6).

### 1.4 The Jacobian: the interior and the edge

Perturb the unknowns. `Ω_p`'s level-set function is `φ_L = s( ψ_h − ψ_b )`,
with `|∇φ_L| = |∇ψ_h|` and outward normal `−∇φ_L/|∇φ_L|`. The edge then moves
outward at

```
V_n = δφ_L/|∇φ_L| = s( δψ_h − δψ_b )/|∇ψ_h|       on Γ_p
```

There is no `δψ_a` term because `ψ_h = ψ_b` on `Γ_p`. By Reynolds' transport
theorem (Delfour & Zolésio),

```
δr_K,i = − ∫_{K∩Ω_p} δF φ_i/R dx   −   ∫_{Γ_p∩K} [F] φ_i V_n / R ds
         └ what MEQ assembles today ┘  └──────── the edge term ────────┘

[F]( R, z ) = F( R, z, ψ_b⁺ ) − F_out( R, z ) = λ P( R, 0 )/σ
```

`δF` carries `∂F/∂ψ`, the analytic `ψ_a`, `ψ_b` derivatives
(`normalisationDerivatives()`) and `∂F/∂λ`, all as they are today. **`[F]` is
the jump across the edge and a function of position**: `μ₀ R² p′( 0 )`
varies along `Γ_p`, and a coil term inside `Ω_p` would cancel out of it. In
matrices, on each cut element:

```
J^Γ_ij  = − s ∫_{Γ_p∩K} [F] φ_i φ_j / ( R |∇ψ_h| ) ds  =  − ∫ λ P( R,0 ) φ_i φ_j / ( |σ| R |∇ψ_h| ) ds
c^Γ_i   = + s ∫_{Γ_p∩K} [F] φ_i / ( R |∇ψ_h| ) ds         ( into the ψ_b column )
```

`J^Γ` is an **interface mass matrix in `K`'s potential block**. That block is
where `−( ∂F/∂ψ )/R M` already sits, so the hybridization eliminates it with
no change. A positive edge current is a negative mass, which is the same
sense as a positive reaction. `[F] = 0` at `j ≥ 1`, and the term vanishes
there; at `j ≥ 1` the exact rule changes only the interior integral's domain.

**What MEQ assembles is the cut rule's own derivative, not this form.** The
residual sums over the rule's inside and outside points, and every point and
weight moves with the level set: the crossings and the interface nodes by the
implicit function theorem on `φ_L = Σ c_k B_k`, the sub-elements' points and
weights through the maps that place them (`CutRule::build()` with its motion,
`CutQuadrature::motionCount`). So the edge term is
`Σ_q [ δw_q G( x_q ) + w_q ∇G( x_q )·δx_q ]`, `G = |det J| F φ_i/R`, chained to
the dofs and the labels through the Bernstein coefficients
(`SourceIntegrator::ruleMotion()`, `levelSetJacobian()`). The transport form
above is that sum's limit as the rule becomes exact, and differs from it by the
derivative of the rule's own quadrature error: 3.3e-7 and 7.9e-7 of the label
columns on the three-species mirror at the derived orders (→
**[M-572](MEASUREMENTS.md#m-572)**), which the rule's own derivative removes
(→ **[M-574](MEASUREMENTS.md#m-574)**). `F`'s `R` and `z` derivatives at
fixed `ψ` are the source's own, exact (`NormalisedSource::
fInsidePlasmaSlopes()`): the sum is a small interface flux assembled from
volume terms of `G`'s full size, since every point of a sub-element moves,
so an error in them returns amplified, and a second-order difference's
`1e-8` left `ψ_bnd`'s column `1.8e-8` off; for the same reason, below
double the sum is taken on the construction rebuilt in double wherever it
places the same points (`CutTable::exact`), the float motion having left a
refined multi-arc solve unconverged. It costs 2–4 times the transport form's
gradient per cut element. The X-point's patch (§1.6) and the device route
(§5.3) keep the transport form, and `CutPlasmaEdge::ownDerivative = false`
is the control that takes it everywhere.

**At `j ≥ 1` this also makes the Jacobian Lipschitz.** With a fixed rule,
`∂F/∂ψ` jumps from `F′( 0⁺ )` to zero as a point crosses, so the Jacobian
jumps and Newton reads 1.7–1.8. Integrated exactly, `∫_{K∩Ω_p} F′ δψ φ` is a
Lipschitz function of the domain. Measured at CE-2: one Newton step from the
converged state perturbed by `ε`, `e₁/e₀²` constant to three figures over
three decades of `ε` at `j = 0` and `j = 1` on the cut rule, and wandering by
up to 13× on the fixed rule at `j = 1`
(→ **[M-433](MEASUREMENTS.md#m-433)**).

### 1.5 The border columns and rows

Each border is listed against what the edge adds. A row that integrates
something over `Ω_p` gains an edge part exactly as the residual does, with
that integrand's jump in place of `[F]`.

| border | column (`∂R/∂p`) | row (`∂G/∂u`, corner) |
|---|---|---|
| `ψ_a` | **no edge part**, since `V_n` has no `δψ_a` | unchanged: the located axis, or §2.4's candidate |
| `ψ_b` | **`c^Γ` added** to the analytic column (`assembleNormalisationColumn()`) | unchanged: the bounding point's row, or §2.3's max |
| `λ`, a prescribed current | none: `λ` does not move the edge | **the current row `∫_{Ω_p} λ P/(σR)` gains `s∫_{Γ_p} [F_p] φ_j/(R\|∇ψ_h\|)` on cut elements' dofs, and its `ψ_b` corner gains `−s∫_{Γ_p} [F_p]/(R\|∇ψ_h\|)`** |
| the q-driven rows and every delivered `Ω_p` integral (`meq::PsiIntegrand`) | — | the same pattern, with that integrand's value at `Ψ = 0⁺` |
| exterior modes `a_n` | none: `a` enters through the flux row's load on `Γ` | unchanged |
| X-point `( R_X, z_X )` | **zero except on the X-point element's dividing line** (§1.6) | unchanged: `q_h( x_X ) = 0` |
| free coil currents (IV) | constant, as now: a coil is outside `Ω_p` | targets unchanged |

`[F_p]` is the plasma term's jump, `scaledF()` at `Ψ = 0⁺`. The current row
missing its edge part is the defect `CLAUDE_FB.md` records for its two corner
entries: Newton goes linear at about 0.8 a step.

**What this costs the elimination: nothing new except the X-point's two
columns.** `c^Γ` joins a column that is already assembled. The current row
already spans every plasma element. The X-point columns are not identically
zero: `∂r_i/∂x_X = e ∫_seg [F] φ_i/R ds` and `∂I/∂x_X = −e ∫_seg [F_p]/R ds`
over the dividing line's segment inside `{ Ψ > 0 }`, `e` its unit normal
towards the core. **They are built** (`SourceIntegrator::xPointColumns()`,
the segment's ends the exact roots of the level set's restriction) and are
the residual's and the current's derivatives to 7e-12 to 5e-10 on one element
at `k = 1, 2, 3`, at two backsolves a step. **They are not assembled by
default** (`CutPlasmaEdge::xPointColumnWeight = 0`): at the solved state they
are 1e-16 of `ψ_b`'s column at `j ≥ 1`, where `F` vanishes at the edge
(→ **[M-440](MEASUREMENTS.md#m-440)**), and 3e-4 of it at `j = 0`. Off the
root they are not small at any `j`: the line is not the edge, and across it
the source jumps by `F` at the line's own `Ψ`, up to 0.4 on the cold path's
first steps. Assembled, they leave the `j = 0` order where it is and throw
the cold diverted machine's first step, a metre's move of `x_X`, past the
X-point's relocation cap (→ **[M-443](MEASUREMENTS.md#m-443)**).

### 1.6 The X-point

**THE `1/|∇ψ|` SINGULARITY CANCELS IN THE DIRECTION THE BORDERED STEP TAKES,
AND IS FINITE ENTRY BY ENTRY.** Under XP-3 the `ψ_b` row is
`ψ_b − ψ_h( x_X ) = 0`, with `q_h( x_X ) = 0`. Linearised:

```
δψ_b = δψ_h( x_X ) + ∇ψ_h( x_X )·δx_X − r_b
δψ_h( x ) − δψ_b = [ δψ_h( x ) − δψ_h( x_X ) ] − ∇ψ_h( x_X )·δx_X + r_b
```

* The bracket is `O( |x − x_X| )`, and it meets `1/|∇ψ| ~ 1/|x − x_X|`, so
  the integrand is bounded.
* `∇ψ_h( x_X )` is `O( h^k )` and not zero, because `R q_h − ∇̄ψ_h` is the
  lifting of the trace jump.
* `r_b` is the row's residual. The row is linear in `( ψ_b, ψ_h )` at fixed
  `x_X`, so `r_b` is second order after the first step.

On the discrete level nothing is infinite. The level set through `x_X` is a
hyperbola whose own saddle sits `O( h^k )` away, so `∫ ds/|∇ψ_h|` is cut off
at `|∇ψ_h( x_X )|`.

→ **[M-422](MEASUREMENTS.md#m-422)**: with `g = ∇ψ_h( x_X )` and `a`, `b` the
Hessian's eigenvalues, an entry is `( 4/√( ab ) ) ln( h/|g| )`, 5 to 65 times a regular element's over `|g|` from 1e-4 to 1e-12. The combined
integral is bounded. The cancellation costs one to two digits. On the
diverted machine solved on the cut rule the X-point element's
`∫ ds/( R |∇ψ_h| )` is 97 times the median cut element's, and the combined
integral along M-422's direction about a tenth of it
(→ **[M-440](MEASUREMENTS.md#m-440)**).

**So the singularity needs no special algebra.** The integrand peaks on the
scale `|g|/|H| ≪ h`, which no fixed interface element resolves; the rule's
own refinement does. The X-point element's rule is graded geometrically
towards `x_X` (`CutPlasmaEdge::xPointLevels`, derived `k log₂( 1/h )`, `h`
the element's diameter over the mesh's), each leaf under R5's a-posteriori
check (§4.3). Measured, the grading changes nothing: the edge integral reads
the same to ten digits at 0 to 20 levels, R5 and the certificate's
refinement having resolved the saddle already.

**ITS NEIGHBOURS ARE NOT COVERED.** Each element's `ψ_h` is its own
polynomial, with its own saddle near `x_X`, and the `ψ_b` row's cancellation
holds in the X-point element's polynomial only. At `j = 0` the X-point
element or one touching it carries the Newton tail on every mesh measured,
where `|∇ψ_h|` on the cut is small: a cut through a neighbour's vertex 3.5 mm
from `x_X`, whose area goes as `v²/|∇ψ_h|²` in the vertex's value, stalls the
43026-element solve at a field residual of 2e-10 with the Jacobian the
residual's derivative along every step; and a neighbour crossed by the
dividing line counts its private side as plasma
(→ **[M-452](MEASUREMENTS.md#m-452)**, `TODO`, SECOND).

**The remedy: the patch cut from the located X-point.** On every element sharing a vertex with the X-point element
the dividing line's split, and the level set
`Λ = ψ_b + ½ ΔxᵀHΔx + ( ψ_h − T₂ )`, `Δx = x − x_X`, `T₂` the element
polynomial's second-order Taylor part at `x_X` and `H = R_X sym( ∇q_h( x_X ) )`
the located X-point's Hessian: every element of the patch cuts on one saddle,
its critical point `x_X` and its value there `ψ_b`, its higher terms the
element's own (`CutPlasmaEdge::xPointPatchRings`, `xPointAnchor`,
`xPointLocatedHessian`, `k ≥ 2` on affine elements, refused by name
otherwise). `H` is three border unknowns, each row `H − h( U, x_X )` re-read
at every refresh, so the source reads the flux block near `x_X` through
`H`'s own columns, `−s ∫ [F] φ_i ( ∂Λ/∂H )/( R |∇Λ| ) ds`, inside the one
bordered Newton. The edge moves with `x_X`, `∂Λ/∂x_X = −HΔx − ∇P₃` with
`P₃` the polynomial's cubic Taylor part, in XP-3's two columns, and with
each dof less its Taylor part at `x_X`, not with `ψ_b`; at `k = 2` not with
the element's own dofs at all. Every column is the residual's derivative on
every element of the patch, the patch's consistency error falls at `k+1`
(3.18 to 3.59 at `k = 2`, 4.08 to 4.78 at `k = 3`, the off-diagonal moved by
5% falling at 2), and along the bordered step the Newton model's miss falls
as the damping, where without `H`'s columns it stays put
(→ **[M-805](MEASUREMENTS.md#m-805)**); the three `j ≥ 1` roots stand
(→ **[M-806](MEASUREMENTS.md#m-806)**). The patch is the plasma's
by its cut: XP-1's fill neither walks it nor shares it out, and it joins the
fill's component whole where the fill touches it, since the fill's nodal
test left the X-point element's core sector out at every level, an area
that does not fall with `h` (→ **[M-460](MEASUREMENTS.md#m-460)**). Branch
A converges at every level to 172583 elements at pedestals 0.02 and 0.03,
in 4 or 5 steps with no crawl; at 0.03 its differences' last pair reads
1.76, 1.73, 1.47 in `ψ_ax`, `ψ_b` and the scale, and at 0.02 its last pair
does not fall; under each element's own Hessian 172583 crawls at both (→ **[M-807](MEASUREMENTS.md#m-807)**, `TODO`, SECOND). The
bordered step moves the field along `x_X`'s and `H`'s backsolved columns
(→ **[M-457](MEASUREMENTS.md#m-457)**, **[M-805](MEASUREMENTS.md#m-805)**). On the X-point element `Λ` crosses
itself at `x_X`, so every element of the patch is integrated in polar
coordinates about `x_X`, fanned from it and each fan triangle in Duffy's
coordinates, where `Λ − ψ_b = u² P`
with `P` a polynomial of degree `2k − 2` that crosses nothing, cut by the
element rule's own construction (`SourceIntegrator::certifyPolar()`, 46 to
110 thousand points an element, → **[M-456](MEASUREMENTS.md#m-456)**), a
half of a fan triangle that is its own round-off at every sample read as no
level set, the bound from the arithmetic (→ **[M-459](MEASUREMENTS.md#m-459)**),
which reads a remainder under about `10⁴ ε` of a saddle's as none in either
format and in single floors the patch's area at `k = 3` from `n = 32`
(→ **[M-471](MEASUREMENTS.md#m-471)**);
the graded rule below is the control's (`xPointAnchor` off). Under the patch the shipped
mesh's cold `j ≥ 1` solve from `ψ_b = 0` ends at the relocation cap, the
roots standing; the cold diverted solve's start is §9's open row
(→ **[M-455](MEASUREMENTS.md#m-455)**, **[M-706](MEASUREMENTS.md#m-706)**,
`TODO`, SECOND).

**THE PRIVATE FLUX REGION MUST BE CUT OFF INSIDE THE X-POINT ELEMENT, OR THE
RESIDUAL JUMPS AT ANY `j`.** Near the node,

```
s( ψ − ψ_X ) ≈ ½( a ξ₁² − b ξ₂² )    a, b > 0, in the eigenframe of s ψ's Hessian
{ Ψ > 0 } = two opposite sectors about ±ξ₁: the core, and the private flux region
```

The element holding `x_X` contains both sectors. During a Newton step
`Δ = ψ_h( x_X ) − ψ_b` is not zero. On one side of zero the two sectors join
through a neck, a component fill then admits the private flux region, and
the residual jumps by its whole current. That is the `O( 1 )` lobe the fill
exists to prevent, at any `j`. Today the watershed hands whole straddling
elements to one lobe. With an exact rule, the X-point element's inside piece
is two sectors, and the element must be split.

The split is **the plasma in the X-point element is `{ Ψ > 0 } ∩ { ±ξ₁ > 0 }`**.

* The line is `ξ₁ = 0`: through `x_X`, along the Hessian's negative-curvature
  eigenvector, with the sign pointing at the magnetic axis.
* Its direction is read from `∇q_h( x_X )`, which XP-3's corner block already
  has exactly.
* The line moves with `x_X`, and that motion is the X-point's two columns.
  They are supported on the segment of the line inside `{ Ψ > 0 }`, which has
  length `O( |∇ψ_h( x_X )| + √|Δ| )` and vanishes at the converged state.
* The line's rotation is a dependence on the element's dofs. Measured with
  the translation (§1.5): at `j ≥ 1` both are nothing, at `j = 0` the
  rotation is 1.7e-07 per radian against the translation's 8.3e-05 per
  metre and `ψ_b`'s 0.26. The translation is built and off by default
  (§1.5); the rotation is not built.
* **Built** (`meq::XPointSplit`, `SourceIntegrator::certifySplit()`): the
  bordered loop sets the split at every X-point it locates, and the rule on
  the X-point element is the core's side clipped, fanned, graded and each
  piece cut as an element is, the private side whole to the outside rule.

**What stays non-smooth.** Near a saddle the area between level sets goes as
`Δ ln|Δ|`, the logarithmic divergence of `dV/dψ` at a separatrix. The residual
is therefore continuous and not Lipschitz in `Δ` at `Δ = 0`. Newton keeps
`Δ` second order through the linear `ψ_b` row, so the term enters as
`e² ln e`. That is superlinear, and quadratic up to the logarithm. On the
diverted machine (`j ≥ 1`) every component's tail is quadratic, the field
block 3.99e-06, 4.25e-08, 4.23e-12 (→ **[M-440](MEASUREMENTS.md#m-440)**).
At `j = 0`, the machine with a pedestal on each profile reached by
continuation, one step from the root moved by `ε` reads superlinear and not
cleanly quadratic: across a sweep of `ε` over 1e-3 to 3e-6 the field block's
order is 1.87, the current row's 1.99 and `ψ_b`'s 2.66, with `e₁/e₀²`
wandering by a factor of 4.6 in the field block where at `j ≥ 1` it is
constant to three figures (→ **[M-443](MEASUREMENTS.md#m-443)**). The
sweep's two largest perturbations move a ring element out of the fill for
one step, so their `e₁` is that element's jump; below them `e₁/e₀²` still
wanders, by 5× at 0.05 and 10× at 0.01, and a uniform shift gives
`e₁ ∝ e₀^1.5` (→ **[M-451](MEASUREMENTS.md#m-451)**).

**Without XP-3** — a limited plasma, or `ψ_b` from a point — `Γ_p` passes no
saddle and none of this arises. A saddle near the edge but outside the plasma
is a large `1/|∇ψ|`, not an unbounded one.

### 1.7 Topology changes

| event | the residual there | what carries it |
|---|---|---|
| the cut's configuration inside one element changes: through a vertex, tangent to an edge, a closed curve appearing | `C¹`, because the region is the same set however the rule tiles it | **only if the rule's error is below the Newton tolerance** (§4.2): otherwise each switch is a jump of the rule's error. CE-0's slide test |
| a lobe born at an extremum crossing `ψ_b` | continuous, a kink in the derivative (area `∝ Δ`) | semismooth; and outside the component, so not in the residual unless it is the core |
| two components meeting at a TRACKED saddle | continuous, `Δ ln Δ` | §1.6's split |
| two components meeting at an UNTRACKED saddle (a second null, a lobe near a coil) | **a jump**: membership changes by a whole lobe | the active set of §2.1, with its safeguard; a run that ends on a held decision says so |
| the plasma touching the limiter, or the bounding point switching | a kink in `ψ_b` | §2.2 and §2.3 |

### 1.8 Corrections to the two explainers

The explainers the user evaluated are the starting point. These are their
errors, corrected above.

1. **`ψ_h|_K` is degree `k`, not `k+1`.** `ψ*` is the degree-`k+1` field. At
   `k = 1` the cut is a straight segment, which is CEDRES++'s P1 setting.
2. **`δn = ( δψ_h − δψ_b )/|∇ψ_h|` holds only for `σ > 0`.** It is
   `s( δψ_h − δψ_b )/|∇ψ_h|`, and MEQ runs both signs.
3. **"`F( 0 )`" is the jump `[F]( R, z ) = λ P( R, 0 )/σ − F_out`**, which
   varies along the edge through `R² p′( 0 )`. It is not a constant, and not
   `F` alone where a coil term survives outside.
4. **The edge term enters every border row that integrates over `Ω_p`**, the
   current row and its `ψ_b` corner first, and not only the potential block
   and the `ψ_b` column.
5. **"machine-a's `p′( 0 ) = 3.88` … this covers the cases MEQ races
   against" is wrong.** `p′( 0 ) = 0`; 3.88 is at `Ψ = ±0.01`, and machine-a is
   `j = 2`. Every confined example has `F( 0 ) = 0`
   (→ **[M-423](MEASUREMENTS.md#m-423)**).
6. **The X-point cancellation is right in the continuum and incomplete
   discretely.** The entries are finite and log-large, since
   `|∇ψ_h( x_X )| = O( h^k )`. The cancellation is exact only to that size.
   The surface rule must be graded. The private flux sector must be cut off,
   or membership jumps (§1.6).
7. **"Membership changes only when the topology changes" holds only with the
   X-point split.** Without it the fill admits the private flux region
   whenever `ψ_b` overshoots `ψ_X` in a step.
8. **"`j ≥ 1`: semismooth, and MEQ already does this … matches MEQ's measured
   quadratic convergence" is wrong twice.** MEQ's production path freezes the
   support, so it does not take the active-set Jacobian. And the measured order
   at `j = 1` on a live support is 1.7–1.8, which is superlinear and what a
   jumping Jacobian gives. It is not quadratic.
9. **The axis maximum must be over the plasma component, conductors
   excluded,** or a coil's O-point wins: measured, inside P1L
   (`CLAUDE_FB.md`, *`findAxis()` returns a COIL's O-point*). Its semismoothness
   has a sharper reason than Lipschitz continuity: it is **convex** in `u`
   (§2.4).
10. **`ψ_b = max( max_L ψ_h, ψ_h( x_X ) )` is the `σ > 0` case.** It is
    `s·max( s·max_L ψ_h, s·ψ_h( x_X ) )`. MEQ's configuration today refuses
    `[boundary.limiter]` beside `[boundary.xpoint]`.
11. **The attribution of the domain derivative to FEEQS (Heumann & Rapetti
    2017) is not checked** and is dropped here. CEDRES++ is the checked
    precedent. It differentiates its discrete Galerkin form on P1, which is a
    straight cut per triangle, and it distrusts Blum's continuous derivative at
    critical points. §1.6 is the discrete answer to that distrust.

### 1.9 The mirror's box: two labels and a throat

**The box's plasma lies between two labels**, `ψ_inner` read at the
electrode and `ψ_bnd` read at the limiter, and is cut axially by the throat's
plane `|z| = z_edge` (`SupportShape = "box"`, `AxialEdge`). At `j = 0` the
source jumps at both labels, so each is a moving edge with its own `[F]`, its
own edge term (§1.4) and its own border's edge part (§1.5): `ψ_inner`'s
column gains a `c^Γ` as `ψ_b`'s does. geq's own profiles are this case: they
do not vanish at the labels, and MEQ's GF1 case tapers them to `j = 3` only
to stay off it (`tools/geq-benchmark/gf1.py`, *THE TAPER*). Three
assumptions, the user's, keep each element to one level set and leave §4's
rule unchanged:

1. **An element both labels cut is rejected for refinement.** The
   certificate classifies each element against both level sets,
   `s( ψ_h − ψ_bnd )` and `s( ψ_inner − ψ_h )`
   (`SourceIntegrator::certifyBox()`), and builds the rule on the one that
   cuts it (`CutQuadrature::levelSet`). An element cut by both is not
   integrated: the bordered solve stops at the first residual that meets one,
   naming it (`meq::DoublyCutElementsError`), for the driver's adaptive loop
   to refine. Two level sets in one element, a multi-component domain that
   Fries & Omerović do not publish on triangles, are therefore never
   integrated. **Stopping, not damping through, is the default, by
   measurement**: on the manufactured box no residual of any solve at
   `n ≥ 16` meets one, from the exact solution or cold, and where one appears
   (`n = 8`) it is the discrete answer's own, so the line search rejects every
   trial that reaches it and fails after 6 to 9 steps, where stopping names
   it at step 0; the named elements refined twice, the solve converges
   (→ **[M-474](MEASUREMENTS.md#m-474)**).
   `CutPlasmaEdge::doublyCutStops = false` is the diagnostic that damps
   through.

   **An element one label cuts into more than one arc is rejected for
   refinement too**, wherever the cut rule runs: its label crosses its
   boundary four times or more, counted exactly from the certificate's own
   Bernstein form (`CutRule::boundaryCrossings()`, after R1;
   `SourceIntegrator::labelCrossings()`), and the X-point's patch, whose
   split is the saddle's own four crossings, is exempt. Such an element's
   own equations nearly fold and the damped loop crawls there; refined once,
   the `j = 0` box converges quadratically with no crawl, and no finer root
   has one, so the shape is under-resolution
   (→ **[M-550](MEASUREMENTS.md#m-550)**). **It is refused where the solve
   stops without converging, not at the first residual that meets one and
   not at a root**, by measurement: the bordered loop's first iterate
   carries multi-arc elements at every refinement, and refining what it
   meets grows the named set without end; and the diverted machine at `j = 0`
   converges in six steps to a root with one beside its saddle. One met on
   the way is counted (`multiArcEvaluations()`, `multiArcSeen()`) and damped
   through.
   `meq::MultiArcElementsError` names them; it and `DoublyCutElementsError`
   are `meq::RefusedCutElementsError`s, which the driver's adaptive loop
   refines and solves again, and which without `[adaptivity]` exit 2 naming
   the elements. `CutPlasmaEdge::multiArcStops = false` is the diagnostic
   that only counts. At `k ≥ 3` a closed curve beside an arc crosses the
   boundary twice and is not counted. The crawl has other configurations
   refinement does not remove, an arc with both ends on one edge and a cut
   at a vertex (→ **[M-551](MEASUREMENTS.md#m-551)**, `TODO`).
2. **The box's ends are the planes `|z| = z_edge`, meshed.** Each end is a
   polygon of straight element faces (`[mesh.generate] AlignPlasma` beside a
   box): the plane from the axis `( 0, ±z_edge )` through the plasma box's
   outer radius `PlasmaRMax` to the mesh's arc (`meq::throatPlane()`), so no
   element straddles an end anywhere, inside the plasma box or out to the
   arc. The vacuum beyond the ends is element attribute 40, the source kept
   off it by element (`setPlasmaExclusion()`,
   `NormalisedSource::setAxialBoundByElement()`), so membership is by element
   and fixed during the solve; the ends move with nothing, so they carry no
   edge term. A mesh whose ends are the plane over the plasma box alone (the
   library's fixtures) is read by membership too, and with **any** element
   straddling the plane is refused; the alignment tolerance is
   `CutPlasmaEdge::throatAlignmentTolerance`, derived `max( 1e-12, 64 ε )` of
   the element's diameter. **The ends are not fitted to the field.** On the
   shipped mirrors the field crosses the planes within 0.11° of their normal
   where the plasma crosses them (0.054° to 0.071° on average), and the throat
   warning stays quiet. A plane has no vertex for the inverse band's lines to
   meet, so the band's ψ spectra decay geometrically to the ends (tails 1e-10
   to 1e-13; a vertex where the lines meet an end holds them at 1e-8,
   M-690). The mirror family's
   lines end on the planes, and its volumes carry no end cap
   (→ **[M-691](MEASUREMENTS.md#m-691)**).
3. **The source at the throat is negligible.** The plasma current there is
   small against the field's own scale, `|j_φ| ≪ B/(μ₀ a)` with `a` the
   field's length scale, so Ampère's law there is `∇×B ≈ 0`. A label's edge
   `Γ_p` therefore ends on the throat's faces with no corner term, and the
   source's truncation at the plane is not differentiated. Each box run
   reports `μ₀ a max|j_φ| / B` on the throat's faces, with `a = |B|/|∇B|`
   there (`GradShafranovSolver::checkThroatSource()`, the closed form's to
   1e-10 in `B` and `a`, → **[M-475](MEASUREMENTS.md#m-475)**), and warns
   above `[source] ThroatWarningRatio`, 0.1 by default: the user's chosen
   modelling tolerance, not derived, to be tightened from real mirror runs
   (`TODO`, FIRST).

**Built and measured (CE-8).** Each label's edge term reads its own `[F]`
(`NormalisedSource::edgeJump()`, `innerEdgeJump()`) and sign, `s` at `ψ_bnd`
and `−s` at `ψ_inner`; `ψ_inner`'s column, in the axis slot, gains its
`c^Γ` as `ψ_bnd`'s does, the current row reads both edges and each corner its
own. On a manufactured annulus whose source jumps at both labels
(`meq::analytic::TwoLabelEdge`), in both orientations of the span: every
element and border piece is the residual's derivative to 1e-11 to 6e-09, the
assembled Jacobian's miss falls as the step's square, and each label's
edge-off control fails exactly the pieces that label moves
(→ **[M-472](MEASUREMENTS.md#m-472)**); Newton on the bordered solve, the
labels at an electrode and a limiter point, is quadratic in the field block,
and linear with either label's edge off; `ψ_h` converges at `1.5` at
`k = 1, 2, 3` from cold in four steps at every mesh
(→ **[M-473](MEASUREMENTS.md#m-473)**). The rotating source admits the cut
rule, and the midplane gauge's knot columns read it: geq's mirror solves on
it in three quadratic steps, 2.5e-09 of `ψ_inner` from the fixed rule's
answer, its profiles vanishing at both labels
(→ **[M-476](MEASUREMENTS.md#m-476)**). The driver runs it:
`[discretisation] CutRule`, true by default beside a box, refused elsewhere
until CE-5, and under `--device` on the cut rule's device route (CE-6) for an
mhd box, refused for a rotating one, whose source has no device form; the mirror at `k = 2`, PlasmaSize 0.1 on either rule is one equilibrium,
the rules 6.4e-08 apart in `ψ_inner` where halving PlasmaSize moves it
1.1e-07 (→ **[M-491](MEASUREMENTS.md#m-491)**). Under `[adaptivity]` the loop
refines a doubly cut element and solves the cycle again from its own
initial state (→ **[M-495](MEASUREMENTS.md#m-495)**), and an element one
label cuts into more than one arc the same way; without `[adaptivity]` a run
that meets either exits 2 naming it.

**A non-zero edge density is a pressure jump at each label**, and the surface
current that jump implies is dropped by geq's source and by MEQ's truncated
`F( ψ )` alike. The comparison is like for like; neither code models it.

## 2. The semismooth pieces

The residual `G( u )` of the bordered system, `u` the NPC unknown with the
borders, is piecewise smooth once route A has removed the jump. Piecewise
smooth maps are semismooth. **Each step takes `V_k` from the B-subdifferential
`∂_B G( u_k )`**, the limits of nearby Jacobians and not their convex hull, so
`V_k` is always one branch's exact Jacobian. If every element of the
generalised Jacobian at the root is nonsingular, Qi & Sun give local
superlinear convergence, quadratic where `G` is strongly semismooth, which
piecewise `C²` branches are. What the
theory does not cover — a merge at an untracked saddle — is a jump, and the
safeguard of §2.5 carries it.

### 2.1 The support's membership: the active-set reading

| | |
|---|---|
| the decision | which inside pieces form the plasma: XP-1's component, seeded at the located axis, the X-point element split (§1.6) |
| `∂_B` element | the Jacobian with the membership of the current iterate |
| active-set rule | **re-decided at every residual and every Jacobian evaluation**, line-search trials included, as `refreshPlasmaComponent()` already does on an unfrozen solve |
| what it replaces | the support sweeps, which are this active set with each inner solve run to convergence (Hintermüller, Ito & Kunisch) |

The element classification feeding the fill (§4.3) is the cut rule's own
certificate, so the fill and the rule cannot disagree about an element.
**Classification is not a decision**: an element moving from inside to cut
changes the rule and not the integral.

### 2.2 The limiter contact

| | |
|---|---|
| the function | `ψ_b = s·max_{x∈L} s·ψ_h( x )`, `LimiterConstraint::LocatedContact` |
| why it is semismooth | for fixed `x`, `ψ_h( x )` is linear in `u`, so the max is **convex in `u`** (concave where `s < 0`), and convex functions are semismooth (Mifflin) |
| `∂_B` element | the shape-function row at one argmax: Danskin's theorem, the envelope argument `GradShafranov.hpp` gives |
| active-set rule | the argmax of the current iterate; on a tie (two faces within `1e-12` of the span), keep the previous accepted step's |

This is `LocatedContact` as it stands, with the tie stated.
`meq::limiterPolygonMaximum()` stays the one implementation.

### 2.3 Limited against diverted

| | |
|---|---|
| the function | `ψ_b = s·max( s·ψ_lim( u ), s·ψ_h( x_X( u ) ) )`, `ψ_lim` from §2.2 |
| why it is semismooth | a max of a convex function and a smooth one; `x_X( u )` is smooth by the implicit function theorem on XP-3's rows |
| `∂_B` element | the active branch's row: the limiter's shape functions, or XP-3's `ψ_b` row with its `( R_X, z_X )` entries |
| active-set rule | the larger branch at the iterate; the X-point rows `q_h( x_X ) = 0` stay in the system on both branches, because the null exists either way and its position is the switch's other half |
| what it needs | `[boundary.limiter]` and `[boundary.xpoint]` accepted together; today the configuration refuses the pair as alternatives |

The switch moving inside one solve is what lets a plasma that changes from
limited to diverted under refinement or an adaptive cycle stay one solve.

### 2.4 The axis value, as a candidate

| | |
|---|---|
| the function | `ψ_a^max = s·max_{x ∈ Ω_c} s·ψ_h( x )`, `Ω_c` the plasma component less the conductors, the max of each element's polynomial and not of its nodes |
| why it is semismooth | **convex in `u`** (concave where `s < 0`) for a fixed candidate set, for §2.2's reason; single-valued and Lipschitz where the located axis (a root of the discontinuous `q_h`) has two values (→ **[M-414](MEASUREMENTS.md#m-414)**) |
| `∂_B` element | the shape-function row at one argmax, with no position term: Danskin, exactly |
| active-set rule | the argmax element of the iterate, a tie kept as in §2.2 |
| what it is measured against | MEQ's located axis, which stays the default until CE-4 says otherwise |

**Its known hazards are on record, and CE-4 measures each.** A coil's
O-point wins an unrestricted max, and so the set excludes conductors. The
largest *nodal* values on FB-A's half-disc are a layer along `R = 0`, and the
control `AxisConstraint::NodalMaximum` reads it (`CLAUDE_DECLINED.md`,
*Narrowing ψ_ax's nodal maximum*). A polynomial maximum over the component is
a different object from both, and whether it lands at the order the located
axis does is a measurement. A max is not the axis the profile's `Ψ = 1` labels
unless the discrete `ψ_h` peaks where `q_h` vanishes, and they differ by
`O( h^{k+1} )`. Adopting it changes which `ψ_ax` MEQ reports at that order.
**It becomes the default if CE-4's numbers support it** (§9).

### 2.5 The safeguard against cycling

A decision flipping back and forth between steps is the failure an active-set
method meets. MEQ's period-4 limit cycle on §4.5 is the shape
(`PLASMA-EDGE-PLAN.md` §7). The safeguard is three rules.

1. **The merit decides every trial with its decisions re-made.** A trial is
   the residual at `u + αd` with the membership, the argmaxes and the branch
   taken at `u + αd`. The Armijo test is today's, on the augmented norm.
2. **Hysteresis.** Each accepted step records a signature: a hash of the
   component mask and the active branch of each max. If a signature recurs
   within two accepted steps without the merit falling by a factor `ρ = 0.5`,
   the recurring decisions are **held** for the next step. That step is then
   Newton on one smooth branch, whose root is the max's root if that branch is
   active there.
3. **Consistency at convergence.** A run that converges on a held decision
   re-evaluates it live. If it differs, the hold is released and the loop
   continues. Past a flip cap (eight releases) the solve exits 2, naming the
   decision that cycled. It never reports the held branch as the answer.

Rule 3 is the active-set method's own termination test. A support that
repeats is the exact solution, as the support sweeps' stopping rule already
reads it.

## 3. The globalisation: one loop

```
u_0, the borders' starting values                      ( as solveWithNormalisation() takes them )
loop k = 0, 1, …
    decisions at u_k:  classification and cut rules,  the component and the X-point split,
                       the limiter argmax,  limited or diverted,  the axis
    R( u_k ), G( u_k ), the merit m_k = ‖( R, γG )‖,  γ frozen at the first iterate
    stop when m_k meets the tolerance and §2.5's consistency holds
    V_k = policy( measurements ) ∈ { exact ∂_B element, Picard, a blend }        ( §3.1 )
    d   = −V_k⁻¹( R, G ), by the bordered elimination as it stands
    α   = Armijo on m, trials re-deciding everything;  §2.5's hold where a decision cycles
    u_{k+1} = u_k + α d
```

**It is `solveWithNormalisation()`'s loop with the freeze taken out.** The
merit, `γ` frozen at the first iterate, the elimination, the Armijo loop and
the stall limit are unchanged. Every border the loop carries today is carried.
**A solve on the cut rule runs it whatever its borders** (CE-2): with the
labels fixed it carries none, and its trials re-decide every element's
certificate and rule because the residual builds them from the trial's own
`ψ_h`. The KINSOL and unbordered Picard routes, which drive iterations of
their own, are refused beside the cut rule.

**Orders are read per component**, field residual and border rows apart. A
composite merit read across the step where its leading term changes from the
borders to the field manufactures an order: `XPointBorder`'s 1.53 against
3.03 is that, with the field residual quadratic at `r/r²` ≈ 201 then 207,
measured on branch `support-mask`. Every acceptance in §7 that asserts a Newton
order reads the field block's residual and each border row separately.

### 3.1 The `V_k` hook: Newton, Picard or a blend, chosen per step

**The hook is the user's research instrument, and the loop admits it without
assuming what it chooses.** It is built (CE-2): a per-step policy, a library
interface (`GradShafranovSolver::setLinearisationPolicy()`) and not a TOML
key, in `GradShafranov.hpp`:

```
struct LinearisationChoice { double reaction;   // θ ∈ [0, 1] on −( ∂F/∂ψ )/R M
                             double edge;       // θ_Γ ∈ [0, 1] on J^Γ, c^Γ and the rows' edge parts
                             double slack; };   // η_k ≥ 0, summable: the acceptance's nonmonotone allowance
class LinearisationPolicy { virtual LinearisationChoice initial() const;
                            virtual LinearisationChoice choose( StepRecord const & ) = 0;
                            virtual double stoppingTarget( double target, double reference ) const;
                            virtual int budgetPhases() const;
                            virtual bool wantsPrediction() const;  virtual bool wantsStiffness() const; };
```

`meq::FieldLinearisation::Picard` is the choice `θ = θ_Γ = 0`, and a blend
scales the source's reaction and the edge term in `SourceIntegrator`'s
gradient. The loop asks `choose()` at the head of every iteration and at
each site where it would otherwise end the solve (`StepRecord::Site`): an
inverse solve's best fit, one linearisation's step budget spent, a line
search with no finite trial, a run of crawls. A change at any of those sites
continues the solve; the budget restarts with each linearisation, and the
loop's whole budget is `budgetPhases()` times `setNewtonControl()`'s cap.

**What a policy may read** (`StepRecord`) is what the loop has already
measured:

* the merit history and the field block's, per accepted iterate;
* the last step's actual against predicted reduction of the field block's
  residual. The prediction is `‖R + α J d‖`, `J d` one residual difference
  along the step's field direction, so it costs one residual evaluation and
  no transpose, and only when `wantsPrediction()`;
* the damping each step took;
* the decision flips: elements whose cut-rule certificate changed over the
  last step;
* a stiffness indicator, when `wantsStiffness()`: the reaction against the
  diffusion on each element's own scale, `max |∂F/∂ψ| h_K²` over the plasma,
  and the edge term's, `max |[F]| h_K/|∇ψ_h|` over the cut elements'
  surface points. One pass over the source rule's points, the device route
  taking them from the plasma loops' kernel.

**What the loop guarantees for any choice:**

* `V_k` is nonsingular wherever the bordered elimination is. `θ = 0` is
  `A_lin` with the borders, the matrix `BorderedPicardThenNewton` already
  solves.
* The residual, the merit and the decisions never depend on the choice. Only
  the direction does, so the fixed points are the zeros of `G` whatever
  `V_k` is.
* Acceptance is today's Armijo test with `slack = 0`. A Picard or blended
  direction need not descend the merit, so a policy may return `slack > 0`.
  The test then becomes Li & Fukushima's derivative-free nonmonotone rule,
  `m( u + αd ) ≤ ( 1 + η_k ) m( u ) − σ₁ ‖αd‖²` with `Σ η_k < ∞`. It needs no
  `Jᵀ`, which MEQ does not have (`CLAUDE_DECLINED.md`, *Methods that need
  Jᵀ*).

**The policies that ship:**

* `Newton` (`θ = θ_Γ = 1`, `slack = 0`) is the default and the semismooth
  method.
* `BorderedPicardThenNewton` is `θ = θ_Γ = 0` until its handoff criterion,
  then `Newton`, the same loop and the same answers. The handoff is the merit
  reaching `max( target, tolerance × reference )` at the head, or any of the
  loop's ending sites under `A_lin`. The driver's retry rung keeps its name
  and its behaviour, and `Globalisation::BorderedPicardThenNewton` is this
  policy.

**No blend is a default.** A Newton–Picard blend on the unbordered path broke
`NewtonConvergence`'s one-step and `k = 2` cases (`CLAUDE_DECLINED.md`, *Step
controls for the unbordered Newton*), and `Globalisation` must not be a TOML
key (`CLAUDE.md`). The hook changes no default, and a policy that moved one
would be a new decision with its own measurement.

### 3.2 `PicardSweeps`, and what replaces it

`[solver] PicardSweeps` is a basin finder outside the border. It freezes the
normalisation, solves the unbordered problem by `PicardThenNewton`, re-reads
`ψ_a` and `ψ_b`, and repeats: freegs4e's algorithm, as an initialiser. It is
declined as a repair. It closes none of the six cold failures, and it turns
three into `exit 0` with a wrong answer (`CLAUDE_DECLINED.md`, *A Picard
pre-stage, and BorderedPicardThenNewton, as repairs*). No shipped example sets
it. Its frozen-label solves rest on `freezePlasmaEdge()`, which goes; CE-5
removes both, and a file that sets the key is refused.

**Nothing replaces it on the default path.** Its research role, choosing a
direction that reaches a basin, is what §3.1's hook is for, inside the loop
and against the loop's own merit. **It is deleted** (§9).

## 4. The cut rule

### 4.1 The choice: Fries & Omerović 2016

**Fries & Omerović, used as published, on MEQ's triangles.** Their method
places an interface element of order `m` on the zero level set inside each
element. It finds the crossings on the edges, then the interior nodes by a 1D
search. It builds sub-elements on each side with the interface element as a
side, and maps standard Gauss rules onto them and onto the interface. It is
published for triangles, quadrilaterals and 3D, at high order.

| | Fries & Omerović 2016 | Lehrenfeld 2016, isoparametric | Olshanskii & Safin 2016 |
|---|---|---|---|
| published on simplices | yes | yes | yes |
| what it reads | **one element's level-set polynomial**, element by element | a continuous (`H¹`) level set, through a mesh deformation `Θ_h` built from it | a comparison of subdivision, moment fitting, local quasi-parametrisation and Monte Carlo |
| on MEQ's discontinuous `ψ_h` | **as published**: the construction is element-local, and continuity across faces matters only to a conforming interface mesh, which a source integral does not need | not as published. It would need a continuous surrogate, which breaks §1.2's reasons 1 and 2, and a global deformation that couples neighbours in the Jacobian | its quasi-parametrisation is element-local too |
| volume and surface rules | both, from one interface element; the edge term needs the surface rule | both | per method |
| weights | positive: mapped Gauss rules on sub-elements with a positive Jacobian | positive | moment fitting can go negative |
| at `k = 1` | exact polygon clipping, CEDRES++'s P1 setting | the same | — |

**Fries & Omerović, because it is the one published simplex method whose
input is exactly MEQ's: one element's own polynomial.** Olshanskii & Safin is
the comparison to read before CE-0. If CE-0's cost or robustness disappoints,
its quasi-parametrisation is the candidate to measure against. Lehrenfeld's is
declined (`CLAUDE_DECLINED.md`). Saye's method (2015, 2022) and MFEM's
`MomentFittingIntRules` and `AlgoimIntegrationRules` are published for
hyperrectangles. Carrying any of them to triangles is a generalisation that
needs its own analysis, and is deferred.

**What `meq::CutRule` takes from the paper.** The construction as Fries et
al. 2017 (`refs/Refs.md`, the same authors) restate it from the 2016 paper,
on triangles: the edge crossings; an interface element of order `m` whose
`m − 1` inner nodes start equally spaced on the chord and move to the zero set
by the Newton iteration of their eq. (3.1) along the chord's normal (their
variant 13); a sub-triangle at the lone corner and a sub-quadrilateral at the
other two, with nodes placed by the transfinite map of their appendix 7.1
(Gordon and Hall's blending on the quadrilateral) and each sub-element
isoparametric on them; Gauss rules mapped onto both and onto the interface.
All of it in the reference element, as the paper does it. Two points, each
settled:

* **An element whose cut the construction does not accept** — an edge cut
  twice, a closed curve inside, a saddle — is refined, the reference element
  split four ways and each child treated as published. That is the paper's
  own recursion. The paper decides validity from the signs at a sample grid;
  `meq::CutRule` certifies it from the Bernstein form instead (§4.3, R2),
  and refines a sub-element whose Jacobian is not positive, as the paper
  does.
* **Node placement is equal spacing**, the paper's standard Lagrange
  elements. The 2017 paper's text says nothing on optimised placement.
  Chebyshev–Gauss–Lobatto parameters on the chord (M-421's prototype) are a
  departure from the published method: they measure about 14× smaller errors
  at `m = 6` on CE-0's disc (`h/r` 0.42 and 0.21), and are not adopted
  without the user's decision. R5 (§4.3) brings the published placement to
  the floor at every `h` →
  **[M-424](MEASUREMENTS.md#m-424)**.

### 4.2 The rule's error must be below the Newton tolerance, not merely high order

The Jacobian of §1.4 is the derivative of the **exact** cut integral. Newton
converges to a root of the **rule's** residual. The two differ by the rule's
geometric error `ε`, and through it:

* the Jacobian is wrong by `∂ε/∂u`, which turns quadratic into linear at a
  rate set by `ε/h`;
* every configuration switch (§1.7) is a jump of size `ε`, which is the
  discontinuity this plan removes, at a smaller size.

**So `m` and the rule order are chosen to put `ε` below the Newton
tolerance.** That is an accuracy target for the Jacobian's sake, not for the
discretisation's, which needs far less. It is the case where a rule's last
digits are amplified: into a jump at every configuration switch and a
Jacobian error at every step. It costs `m = 6` rather than 2 on a few per
cent of the elements.

→ **[M-424](MEASUREMENTS.md#m-424)**: with R5 off, the published
order-6 interface element reads 3.1e-08, 2.4e-10 and 3.6e-13 relative in a
disc's area at `h/r` = 0.42, 0.21 and 0.10, order 7; `m = 2` gives order
about 4 and is not enough on its own. R5 on, `m = 6` is at 1.8e-15 or below at
every `h`. The edge term is integrated on the surface rule of the same
interface element. That makes it the derivative of the volume rule's
integral as the interface moves, up to `ε`. CE-1's central difference is the
check that this holds → **[M-425](MEASUREMENTS.md#m-425)**,
**[M-429](MEASUREMENTS.md#m-429)**. Two parts of `ε` move with the
interface, and the check sees both:

* **R5's tolerance**, at `j = 0`: at `m = 6`, `p = 8`, 7e-10 of `‖J‖` on one
  element at `k = 3` with R5 at `1e-12`, against 3e-11 at `64 ε`, which costs
  twice the points. In single, at `m = k`, it is 4.2e-04 and 3.8e-04 at
  `k = 2, 3`, above a plain difference's 2.4e-04
  (→ **[M-428](MEASUREMENTS.md#m-428)**); at the tight target's `m = 2k + 4`,
  4.6e-05 to 6.5e-05 at `k = 1, 2, 3` with each cut element's sums
  compensated, flat in the Gauss count and, where the interface element is
  exact, in R5's tolerance, and above the uncut elements' floor of 1.3e-05
  to 3.5e-05 (→ **[M-429](MEASUREMENTS.md#m-429)**). That reading is the
  Richardson difference's `step⁴` truncation at single's step, which double
  reads alike at that step; at half the step the rule's own round-off shows,
  its points 3 to 23 ulps from a double construction's
  (→ **[M-431](MEASUREMENTS.md#m-431)**). By the user's decision the
  single bound is the larger of the uncut floor and that truncation, measured
  in the same run on the same cut elements (7.0e-05, 6.6e-05 and 1.1e-04 at
  `j = 0`), and the check passes there. A
  plain running sum over the cut element's thousands of points gathers
  round-off as their number, 1.5e-04 to 1.1e-03; the sums are compensated
  (Neumaier, which CE-6's kernels can keep in `real_t`).
* **The volume rules' quadrature error**, at `j ≥ 1`, where the integrand is
  smooth across the edge and the points move with it: at `m = k`, `k = 1`'s
  four points a direction read 3.4e-08 at `j = 2`, above the check's 1e-08.
  At M-429's construction the volume degree is integrated through the
  order-`(2k + 4)` maps, 24 points a direction at `k = 1`, and reads 5.2e-12.
  **A cut element's points move with the cut, so its quadrature error is in
  the Jacobian**, where an uncut neighbour's is not.

### 4.3 Robustness

M-421's prototype met four configurations that break a naive rule, and one
resolution limit:

| hazard | the rule |
|---|---|
| **R1. The level set through a vertex.** Both crossings land at the vertex: a zero chord, NaN | a corner value within `ε₀ = 45 ε` (1e-14 in double) of the element's coefficient scale is **outside**, which is `insidePlasma()`'s strict `> 0`. Two crossings within `√ε/100` (1.5e-10 in double) in reference length are no cut, the sliver at the lone corner dropped. The integral is continuous in the vertex value, so the snap moves it by `O( ε₀ )` |
| **R2. A closed curve inside one element, or an edge cut twice.** Invisible to vertex and edge tests, and to fifteen interior samples at 1.35e-03 | **a sign certificate, not samples.** The element's polynomial in Bernstein form — its values at the degree-`k` lattice through a fixed `( k+1 )( k+2 )/2` square transform — is one-signed if its coefficients are (the convex hull property). A child the construction accepts is **certified valid**: its corners split one against two, each edge at the lone corner has exactly one sign change in its edge coefficients and the third edge none (Descartes' rule in Bernstein form), and the derivative along the chord's normal is one-signed, so every search line meets the zero set once and the zero set is one curve. Anything else is subdivided by blossoming (Reuter et al., `refs/Refs.md`). The derivative test is what sees a closed curve beside a cut whose corners and edges are clean |
| **R3. Tangency.** A double root on an edge; subdivision never terminates at exact tangency | a depth cap at the child of area `16 ε |K|`: `d_max = 24` in double, 9 in single, where a tangency's band of round-off would otherwise multiply children that can never be certified. A child at the cap is classified by the sign of its mean. The area mislaid is inside capped children of area `4^{−d_max}|K|`, and the arc mislaid is their diameter each. The recursion follows the tangency only, so it costs `O( d_max )`: six refinements and eighteen leaves a level in double |
| **R4. Tiny pieces.** A pocket crossing an edge by 1e-06: perimeter 1.4e-03 wrong when dropped | integrated, never dropped: a child holding the pocket is an accepted configuration with a short interface element. **No stability term is owed**: the unknowns are not cut and only the integrand is, so CutFEM's ghost penalties do not arise |
| **R5. Curvature the interface element does not resolve** (`h/r = 2.5`: 2.7e-07 at `m = 6`; the X-point element) | an a-posteriori check: `|ψ_h − ψ_b|/|∇ψ_h|` at the surface rule's points against a tolerance in the element's reference length, `Target/(20√2)` from the accuracy target and no lower than `max( 1e-12, 64 ε )` (§4.5), and the element subdivided where it fails. A sub-element whose map's Jacobian is not positive at a Gauss point is subdivided too, as the paper does, which keeps the weights positive |

The certificate (R2) is also the classification of §2.1, so the fill, the
rule and the uncut elements' gate read one answer.

### 4.4 The cost, per cut element per iterate

**At the tight target's construction** (§4.5: at `k ≥ 2`, `m` and the
volume degree both `2k + 4`, R5 at `1e-12`) R5 has little left to do, and a
cut element is usually one child of two sub-elements of `p²` points: 3200
and 7200 volume points at `k = 2, 3`, built in up to 245 µs. At `k = 1`
the interface is a chord and `m = 1` is exact: 32 points at every target.
At a looser target `m` falls with R5's tolerance (§4.5,
→ **[M-599](MEASUREMENTS.md#m-599)**). On CE-1's fixture a
cut element costs 58 to 245 uncut ones in the source leg, and the source leg
is 4.5× to 31× the fixed rule's (→ **[M-429](MEASUREMENTS.md#m-429)**).
At `m = k` R5 does the interface element's work instead: an order-2
interface element converges at about order 4, so `1e-12` asks for children
some 1e-4 of the element along the whole cut, 195,000 volume points per cut
element on CE-0's disc at `n = 8`, and a cut element costs 900 to 7000 uncut
ones (→ **[M-428](MEASUREMENTS.md#m-428)**).

At `m = 6`, `p = 8`, measured on CE-0's disc (→
**[M-424](MEASUREMENTS.md#m-424)**) and against the assembled source in
CE-1 (→ **[M-425](MEASUREMENTS.md#m-425)**):

* **About 60 level-set evaluations** for the crossings and the five interior
  nodes of an unrefined child, and the certificate's transform.
* **A child is 128 volume points and 8 surface points** (64 on each
  sub-element), against 25 for the uncut element's order-10 rule. R5 refines
  where the interface element does not resolve the cut: 3.1 refinements and
  1016 points per cut element at `h/r = 0.42`, 1.6 and 612 at 0.21, 0.6 and
  315 at 0.10, 0.2 and 188 at 0.05.
* **So a cut element costs 8 to 28 uncut ones in the source leg**, falling
  with `h`, and its rule takes 9 to 47 µs to build. On CE-1's fixture, with
  6 to 12% of elements cut, the source leg is 1.4× to 4.3× the fixed rule's.
* **Cut elements are a few per cent of a mesh**: 3% at `n = 64` on the
  disc, falling as `h`. The source leg is 23–48% of a step
  (→ **[M-80](MEASUREMENTS.md#m-80)**).
* **The driver's `--profile` reads it against the source leg at CE-5**, the
  first stage the driver reaches the rule.

### 4.5 Where it lives, and the MFEM API

**MEQ builds it first, as `meq::CutRule`, MFEM-free.** Its input is a
polynomial in Bernstein form on the reference triangle. Its output is
reference-coordinate volume rules for both sides, a surface rule with
reference-to-physical arc-length factors applied by the caller, and the
certificate. MFEM-free means CI gates it, as it gates `meq::PlasmaComponent`
and `meq::ExteriorDtN`. MEQ does not wait for upstream for a capability whose
acceptance is MEQ's.

**Then an upstream request, Appendix A.** MFEM's `CutIntegrationRules`
interface takes the level set as an `mfem::Coefficient` and projects it to a
space of order `lsOrder`. That is wrong for MEQ twice over: a projection is
not the element's own polynomial, and a `Coefficient` cannot be read on a
device. What MEQ needs from MFEM is:

1. a simplex `CutIntegrationRules` implementing Fries & Omerović, beside
   `AlgoimIntegrationRules` and `MomentFittingIntRules`;
2. an overload taking the level set **as element dofs**, `( FiniteElement,
   Vector )`, with no projection;
3. both sides' volume rules and the surface rule from one call, since they
   share the interface element;
4. the certificate as a query: inside, outside or cut;
5. a batched device form of 2–4 over an element list, writing ragged rules
   with offsets.

Items 1–4 are in both installs as `mfem::SimplexCutIntegrationRules`
(`fem/intrules_cut.hpp`): `Classify()` and `GetRules()` on an element's dofs
and a threshold, the surface weights in reference arc length.

**MEQ adopts upstream's rule when its symbol is in both installs and
MEQ's CE-0 cases pass on it**, and then deletes `meq::CutRule`.
`SimplexCutRule` runs CE-0's cases through upstream's API at MEQ's derived
parameters, and **five fail in double and two of them in single**
(→ **[M-427](MEASUREMENTS.md#m-427)**), so MEQ keeps `meq::CutRule`. The cases it fails are `disabled()` in that suite
and run by name; they are the adoption gate:

* **a triangle is accepted as one curve when it is not.** An island beside a
  cut whose corners and edges are clean is lost (area 0.0051 against 0.0734),
  at every interface order and depth; and an arc of more than a semicircle
  over its chord is accepted, the slide's step holding at 2.3e-02 at `m = 2`
  and its worst area error 5.0e-04 at the derived `m = 8` and 6.6e-05 at
  `m = 16`, in both precisions. R2's derivative along the chord's normal is
  what `meq::CutRule` refuses both with;
* **no a-posteriori check** that the interface element resolves the cut
  (R5), so in double the floor is reached on a whole-element disc only at
  `m = 16`, and on the disc on a mesh at `m = 10`; in single from `m = 6`.

What it does that `meq::CutRule` does not: it splits a triangle at an edge
touch, so an exact tangency loses no arc in single (4.6e-09 at `m = 6`,
against `meq::CutRule`'s 1.2e-02), and it integrates a vertex sliver rather
than dropping it.

**EVERY ORDER, DEPTH AND TOLERANCE OF THE RULE IS A PARAMETER, NONE A
CONSTANT.** The interface order `m`, the volume rules' exactness degree, the
subdivision depth and R5's tolerance are fields of `CutPlasmaEdge`
(`std::optional`, unset meaning derived), set through `setCutPlasmaEdge()`
and the run file's `[discretisation.cut]`, and resolved per element degree
by `meq::cutRuleOptions()` into `meq::CutRule`'s construction; upstream's
constructor takes `order`, `interface_order` and `max_depth` the same way.
The volume degree `q` is the degree integrated exactly where the interface
element is exact, through the sub-elements' order-`m` maps, which is
upstream's reading of its `order`: `meq::cutGaussPoints()` gives
`p = ⌈m( q + 2 )/2⌉` Gauss points a direction where the degree is given. Where
it is derived, `meq::cutGaussPointsWithin()` gives `⌈( q + m + 1 )/2⌉`: the
order-`m` map's higher terms fall geometrically, as the interface element's
distance does, so the count that carries the degree and one map is within the
tolerance (→ **[M-823](MEASUREMENTS.md#m-823)**). A default is derived and says
from what:

* R5's tolerance from `[accuracy] Target`, `τ = 0.1 Target/(2√2)`: the area
  the interface element can mislay is `τ` times the interface's length, at
  most `√2` in a reference triangle of area 1/2, and the integrand jumps
  across it by at most `|F|` at `j = 0`, so each cut element's integral is
  within a tenth of the target of itself. No lower than the working
  precision's floor, `max( 1e-12, 64 ε )`, the floor M-424 reaches on every
  configuration.
* `m` from `τ` and `k`: 1 at `k = 1`, where the level set is linear and the
  interface a chord, exact at any tolerance. Above, an order-`m` interface
  element's distance from a smooth curve falls geometrically in `m`, so the
  digits it reaches are proportional to `m`, with M-429's constant: the
  uncut source rule's degree `2k + extraOrder` reaches `1e-12`. So
  `m = ⌈( 2k + extraOrder ) log τ/log 1e-12⌉`, between `k` and
  `2k + extraOrder`: 8 at `k = 2` at the tight target, 6 at the default
  5e-7, 3 at 1e-3 (→ **[M-599](MEASUREMENTS.md#m-599)**). The tolerance
  moves with the order: **Fries & Omerović's equal orders, `m = k`, at
  `1e-12`** leave R5 to make up the rest, an order-2 interface element
  converging at about order 4, at 100 to 300 times the points of `m = 6`
  (→ **[M-428](MEASUREMENTS.md#m-428)**), so a given `m` with no given
  tolerance takes the tolerance that order reaches.
* the volume degree is the uncut source rule's, `2k + extraOrder`, so a cut
  element is integrated no worse than its neighbours are; at a target below MEQ's default 5e-7 the nearly affine
  pieces also integrate two more degrees a decade, the integrand not being a
  polynomial (at `k = 1`, `m = 1`, CE-1's fixture reads 3.8e-9, 2.5e-12 and
  1.5e-15 at degrees 6, 8 and 10, → **[M-599](MEASUREMENTS.md#m-599)**).
* the depth is the deepest child of area `16 ε |K|`, 24 in double and 9 in
  single, R3's cap at a tangency (→ **[M-424](MEASUREMENTS.md#m-424)**).

From `k = 7` the tight target's `m` is above `meq::CutRule`'s 16 and the rule is
refused when switched on unless `InterfaceOrder` is given; at `k = 6` a
degree given at the uncut rule's is 144 Gauss points a direction, within
`meq::CutRule`'s 160.

**R1's two guards are not parameters**: the corner snap `45 ε` and the chord
floor `√ε/100` stay inside `CutRuleOptions::defaults()`, scaled with the
working precision, by the user's decision. They are tolerances on round-off
in the level set's own values, not on the rule's accuracy.

A setting upstream's rule cannot take is a request to upstream, never a
constant in MEQ. The tests run each parameter at a value other than its
default, so a parameter that nothing reads fails.

## 5. HDG and device integration

### 5.1 The serial route: `SourceIntegrator`

`AssembleElementVector()` and `AssembleElementGrad()` receive the element's
own potential dofs, `elfun`. A cut element builds its certificate and rule
from `elfun` there, so the residual and the Jacobian read one classification
by construction. That keeps it element-local, on a `thread_local` scratch,
and consistent with the state. The lattice shapes and the rule's tables are
built once per space (`SourceIntegrator::buildCutTables()`). The fill of
§2.1 reads the same certificate from the same state at CE-5.

**The switch is `GradShafranovSolver::setCutPlasmaEdge( enabled, θ_Γ )`**,
off by default; the driver switches it on beside a box support
(`[discretisation] CutRule`, CE-8). Beside
`setTauFollowsReaction()` the face term reads `∂F/∂ψ` at each face point as
the certificate classifies it (`SourceIntegrator::cutAdmits()`, M-563), and
the pair is refused beside the X-point border, whose patch that reading does
not split. It is refused for a source that does not admit it; under a Device it is
refused where §5.3's route cannot take it: a build without device kernels, a
source with no POD form, a degree above `meq::DeviceTriangleBasis`'s 4, a
depth cap above the device's stack, and beside the following tau, whose face
reading is a host loop. Beside a normalisation border it runs
with every border's edge part (§1.5), beside the conductor split on
`ψ_p,h + I_r ψ_c` (§1.2), and beside a box support on both labels, the
throat read by membership (§1.9).

* **`AssembleElementVector()`**: an uncut element as today. A cut element
  sums `−w F φ_i/R` over the inside rule and `−w F_out φ_i/R` over the outside
  rule, with no pointwise gate.
* **`AssembleElementGrad()`**: the interior term on the inside rule, plus
  `J^Γ` as the rule's own derivative (§1.4). Under `θ_Γ < 1` the edge part is
  scaled, and under Picard both are skipped, as today's early return does.
* **New source methods**: `NormalisedSource::edgeJump( R, z )` returns
  `[F]`, and `fInsidePlasma()` and `dFdPsiInsidePlasma()` are `F` and
  `∂F/∂ψ` with the support's gate not applied, which is what the inside rule
  reads; `admitsCutEdge()` says a source implements them. MFEM-free, and
  forwarded by `CoilAugmentedNormalisedSource`, the forwarding obligation
  every other support method carries. `NormalisedMHDSource` and
  `NormalisedRotatingSource` implement them; the switch refuses a source that
  does not.
  `SourceTests` pins the jump against a one-sided limit. `SourceView`'s
  counterparts are `sourceFInside()`, `sourceDFdPsiInside()`,
  `sourceNormalisationDerivativesInside()` and `sourceEdgeJump()`, the gated
  `sourceF()` and its kin written over them, which K4 reads.

**Every consumer that integrates over the plasma reads the same rule**, or it
integrates a different plasma. Each reads it through
`GradShafranovSolver::cutRuleAt()`, the residual's own certificate and rule
from the element's `ψ_h`:

| consumer | on the cut rule |
|---|---|
| the potential row | `SourceIntegrator` (CE-1) |
| the retained linearisation's applied Jacobian, `applyRetainedJacobian()` through `sourceTerm()`, which `solveTangent()` and `solveLinearised()` refine against | the value inside and outside, ungated, and the slope's interior term with the edge term `J^Γ` beside it; the refined tangent reaches the factorisation's floor at every `j` (`CutSourceJacobian`) |
| `assemblePlasmaCurrent()`, the delivered current | the plasma term at the inside points; on the cut rule the confined source is the plasma's whatever the borders (`plasmaSource()`) |
| `meq::PsiIntegrand`'s delivered integrals | the integrand at the inside points |
| the residual estimator's `η₁` | `F/R + ∇̄·q_h` on the inside and outside rules |
| the element regions' plasma fractions | the inside rule's share of the element |
| the driver's own `plasmaCurrentOf()` in `Run.cpp` | the solver's rule, through the solver whose space the field lives on |
| the analytic `ψ_a` and `ψ_b` columns, the current's column, row and corner | the integrand at the inside points, ungated, and the edge parts of §1.5 as the rule's own derivative of the integral each differentiates (`SourceIntegrator::integrateCutBorder()`, §1.4), weighted by `θ_Γ` and `CutPlasmaEdge::borderEdgeWeight`, the control that leaves the borders' alone |
| the q-driven rows: `assembleGGPrimeDerivative()`, `assemblePsiIntegrandColumn()`, the toroidal flux pin | the columns at the inside points, ungated, with no edge part, since a parameter moves no edge; the flux pin's row gains `assemblePsiIntegrandEdge()`'s, the rule's own derivative of `∫ g/R` (§1.4). `addSourceColumns()` refuses a consumer with no cut reading where the rule is in force |

`PlasmaEdgeConvergence`'s `everyPlasmaConsumerReadsTheCutRule` checks the
delivered current, the plasma's area and `η₁` at `j = 0` against closed forms
(→ **[M-435](MEASUREMENTS.md#m-435)**). `CutBorderJacobian` checks every
border column and row against a central difference of the bordered residual
at `j = 0`, and a delivered `Ω_p` integral's edge part against its own
(→ **[M-438](MEASUREMENTS.md#m-438)**). Under a Device the residual, the
Jacobian, the borders' columns and rows, the delivered current and the
certificates take §5.3's route; the consumers that have no device quantity
yet -- the q-driven integrals and rows, the retained linearisation's source
term, a policy's stiffness -- refuse under a Device by name
(`refuseCutOnDevice()`). Of the post-solve ones `η₁` runs on the device where
the source has a device form (`cutEstimatorTerms()`), and the element regions
and `Run.cpp`'s current are host loops, each marked `TODO(CE-6)`.

### 5.2 The batched NPC route: a cut/uncut split

Upstream's caller-integrand route, `NonlinearResidualBatched()` and
`NonlinearGradientBatched()`, takes **one rule**, the integrator's
`GetIntRule()`, and refuses an integrator without one. It calls `f( element,
point, x, y, u )` at that rule's points.

**The choice is a split, and not per-element ragged rules in upstream's
kernel.**

* **Uncut elements**, almost all of them, stay on the uniform route
  unchanged. MEQ's integrand returns zero at every point of a cut element; it
  already receives the element index.
* **Cut elements** are integrated by MEQ's own kernel on their ragged rules,
  into one potential-row vector and one potential block each.
* **Those reach the block algebra through one new upstream hook**: an additive
  element-local term, for a list of elements, added to the local residual's
  potential row before `NonlinearResidualFinish()` and to `D` before the
  element loop factors it.

Ragged rules inside upstream's kernel would mean per-element shape
tabulation, offsets and a non-uniform point loop in the route that carries
everything else. That route's uniformity is its speed, and the cut elements
are a few per cent of it. **The split asks less of upstream, and keeps the
bulk fast.** A ragged-rule route would also give curved meshes a batched
source, since today a non-uniform `OrderW()` declines the route
(`SourceIntegrator::rule()`). That is worth asking for on its own merits, and
is not asked here.

### 5.3 The device kernels

Each field-sized loop gets a device route; porting is pre-approved, and the
order is `mfem` abstraction, then CUB, then a manual kernel. They are
`meq::DeviceCutRoute` (`CutRoute.{hpp,cpp}`, the launches in
`CutRouteDevice.cpp`, K3's arithmetic in `CutKernels.hpp`), which
`meq::SolverSourceHooks` drives at each evaluation of the Newton operator,
and each kernel's parity against its host loop is `CutRouteTests`. **K3 and
K4 take the level set as input per element** -- the Bernstein coefficients
of `s( ψ_h − label )`, the label, its sign and which label it is -- so a
box's two labels are K1's, and K4 reads per element which edge's parts the
element carries.

| kernel | loop | route |
|---|---|---|
| K1. classification | every element: the Bernstein transform of `s( ψ_h − ψ_b )` and, beside a box, of `s( ψ_inner − ψ_h )`, and the certificate | `mfem::forall`, one thread per element, `SourceIntegrator::certify()`'s and `certifyBox()`'s arithmetic (each level set formed in double as the host forms it) and `CutRule::classify()`'s, to the bit; the lattice shapes uploaded once. Beside a box, in `certifyBox()`'s order: outside either label Outside, inside both Inside, cut by one Cut on that label's coefficients, label and sign (`−s` for the inner), cut by both doubly cut -- Inside, unlisted, and named through `DeviceCutRoute::doublyCut()` for `DoublyCutElementsError`. Each cutting label's boundary crossings are counted beside it for the multi-arc check (`cutBoundaryCrossings()`, `DeviceCutRoute::multiArc()`). The throat is the fill's flags where the ends are meshed (the elements beyond them excluded by `beyondThroatAttribute()`) and `throatMembership()` where the plane is read pointwise. The X-point's patch is host-classified, counted |
| K2. the cut list | compaction of K1's flags | `mfem::CopyFlagged` (MFEM's `general/scan.hpp`, CUB beneath it) |
| K3. rule construction | every cut element: crossings, interface nodes, sub-elements, R5's check | `meq::cutRuleLeaves()`, one thread per cut element: `CutRule::build()`'s refinement on `CutRule::tables()`, operation for operation, recording leaves and checking R5 and the Jacobians at the points without storing them; then `meq::cutLeafPoint()`, one thread per leaf, regenerates the points into ragged arrays offset by `mfem::InclusiveScan`. Bounded: `m` and the depth the rule's, the stack `meq::cutStackDepth` levels, the volume points per element `CutPlasmaEdge::devicePointBound` (derived `36 d p²`, a tangency followed to the depth cap `d`, which a limited plasma's limiter contact is: 83 `p²` on the shipped machine, → **[M-511](MEASUREMENTS.md#m-511)**), the leaves that over `p²`. An element past any bound is flagged, built and integrated on the host, and counted (`GradShafranovSolver::cutDeviceOverflows()`) |
| K4. the cut source | every cut element: the residual vector, the potential block with `J^Γ`, the edge parts of the `ψ_b` column (and beside a box the `ψ_inner` slot's at the inner label), the current's column and row, the corner, the delivered current, each label's edge weight | a coefficient per point (`meq::cutPointCoefficient()`, one thread per point), then one thread per output entry summing its element's points in the host's order, Neumaier-compensated as `SourceIntegrator`'s sums are: `meq::DeviceRows`' ordered single-thread contract, no reassociating reduction. The rows and blocks go to §5.2's hook; a border's rows are scattered into its column after the plasma loops skip the cut elements (`DevicePlasmaLoops::exclude()`). **The q-driven rows are not yet a quantity**, and refuse under a Device |
| K5. the component fill | every element, now at every evaluation and never frozen | **not new to this plan**: the live fill already runs per evaluation on an unfrozen solve, and its device route is `DEVICE-PLAN.md`'s. This plan makes it the production path, so it moves up that plan's list |
| the conductor interpolant `I_r ψ_c` | every element near the plasma, once per mesh | host setup, which `CLAUDE.md` exempts |

**What stays on the host under a Device is counted and printed**: K3's
overflow and the X-point's patch, whose split and anchored polar rules
(`certifySplit()`, `certifyPolar()`) are not ported, are built and
integrated by the host's own element assembly and added through the same
hook (`cutHostClassified()`). The driver's `--device` beside
`ConfineToPlasma` waits for CE-5.

## 6. What is deleted, and which reds move

**Deleted at CE-5** (built on `feature/ce5-driver-no-sweeps`):

* **`[solver] PlasmaSupportSweeps`.** The key, its parse and refusals in
  `Config`. In `Run.cpp`, `runSolveWithSupportLoop()`, `sweepState`,
  `supportSettled`, `firstFreezeTaken` and its axis and boundary, the sweep
  table in the summary, and the support timing legs. The `.nc`'s
  `plasma_support_settled`. The key line in the 22 shipped examples that set
  it. Its writers in `tools/freegs4e-benchmark/` (`make_diverted_case.py`,
  `mastu_meq_config.py`) and its reader (`race_arm_meq.py`).
* **`NormalisedSource::freezePlasmaEdge()`, `thawPlasmaEdge()`,
  `plasmaEdgeIsFrozen()`, `supportAxis()` and `supportBoundary()`.** The
  support test reads the live normalisation, and the forwarding overrides go
  with them. Also `GradShafranovSolver::setPlasmaSupportFrozen()` and the
  refresh suppression behind it. The retry rung stays, started from where the
  first attempt started.
* **`[solver] PicardSweeps`** (§9): the key,
  `runPicardPrestage()`, `PicardBlend`, their refusals.
* **Branch `support-mask` and its worktree**: a held per-point membership
  inside a sweep, a refinement of the freeze this plan removes. Its F(0)
  inventory is carried over as **[M-423](MEASUREMENTS.md#m-423)**. Its order
  reading is §3's per-component rule.
* **The `j ≥ 1` precondition** wherever it is stated: `setPlasmaSupport()`'s
  and `normalisationDerivatives()`' comments, `docs/free_boundary.rst`,
  `docs/configuration.rst`'s `ConfineToPlasma`, and `CLAUDE_FB.md`'s FB-4 row.
  §9 decides what replaces it.

**Tests that exist only for them, deleted**:

* `ConfigTests`' `PlasmaSupportSweeps` parse and refusal cases, and its
  `PicardSweeps` cases if that key goes;
* `RotatingMirror`'s `aMirrorWithPicardSweepsIsRefusedAtParse`;
* `CoilsTests`' freeze-forwarding case;
* `MirrorSupport`'s freeze case;
* `DriverAcceptance`'s assertions that `PlasmaSupportSweeps` reaches the
  solve, its alternation message, and its `PicardSweeps` variant;
* `DeviceParity`'s stripping of the key, which becomes moot.

**Adapted, not deleted**: the freeze set-up lines in `BorderAssembly`,
`InverseSolve`, `PlasmaConnectivity` and `DivertedMachine.hpp`, which become
the live support.

**`XPointOuter`, XP-2, is the one with a choice**:

* the outer fixed point on `ψ_b` survives without the freeze, as `ψ_b`
  fixed per outer iterate with the support live inside, now solvable;
* `XPointBorder`'s `theBorderAndTheOuterLoopReachTheSameEquilibrium` keeps it
  as XP-3's independent control.

Recommended; §9.

**The deliberate reds**:

| red | under this plan |
|---|---|
| `PlasmaEdgeConvergence`'s `theMovingEdgeCostsTheRateNothingAndTheCutRuleSolvesJZero` | **inverted at CE-2**: it asserts the cut rule's convergence at `j = 0` cold, from the exact solution and under the bordered Picard, and the fixed rule's failure the same three ways as the control |
| `PlasmaEdgeConvergence`'s `theCutRuleConvergesAtTheBestApproximationsRate` | **red, CE-2's measurement**: `ψ*` is short of `j+2.5` at `j = 0`, `k ≥ 2` (§0, → **[M-434](MEASUREMENTS.md#m-434)**) |
| `XPointBorder`'s `theXPointBorderClosesOnTheSaddle`, its bootstrap alternating odd and even (→ **[M-410](MEASUREMENTS.md#m-410)**) | **green at CE-5** (→ **[M-701](MEASUREMENTS.md#m-701)**): the branch stage's field block reads 2.03 over 17 steps, no crawl. There is no bootstrap sweep, and an exact rule has no points crossing the edge. Asserted on the field block's order, §3 |
| `QDrivenConsistency`'s two-valued axis (→ **[M-414](MEASUREMENTS.md#m-414)**) | green only if CE-4's numbers support adopting the axis maximum (§9) |
| `AnisotropicMirror`'s firehose crawl; the single build's adaptive crawl and q-driven cases | unrelated; they stay. The mirror's box support at `j = 0` is CE-8 (§1.9), which does not touch them |

**Records rewritten as each stage lands**, present tense:

* `CLAUDE_FB.md`: FB-4, *At `j = 0`*, XP-2, XP-4's sweep half, *A limiter's
  constraint is the maximum over the faces bounding it*, *The diverted machine's
  support*;
* `CLAUDE_DRIVER.md`'s freeze notes;
* `docs/free_boundary.rst`, *The plasma support*;
* the `MEASUREMENTS.md` tables that only the freeze needs (M-82, M-160,
  M-315), deleted when nothing current cites them.

## 7. Staging

Each stage ends at a measured rate or a measured acceptance. Orders are read
per component (§3).

| | | acceptance |
|---|---|---|
| **CE-0** | **The rule.** `meq::CutRule`, MFEM-free, with its unit suite | Exact integration of polynomials up to the rule's order on every configuration R1–R5 builds: a one-signed element, a single cut, a vertex cut, a tangency, a closed curve, a pocket. Area and perimeter of a disc converging at the interface element's order and **reaching the floor at the shipped `m`**. **The slide test**: a disc slid through vertices and tangencies at `2^n` positions; the largest step between neighbouring positions falls as the sampling refines. That is the discriminator between a jump and a slope (`CLAUDE_FB.md`, *At `j = 0`*). The certificate never misclassifies a closed curve. Cost per cut element. The same suite in single, at `eps`-scaled tolerances. **The same cases on upstream's `SimplexCutIntegrationRules`**, `SimplexCutRule`, are the gate for adopting it: five fail in double and two in single (§4.5, → **[M-427](MEASUREMENTS.md#m-427)**) |
| **CE-1** | **The cut source and the edge Jacobian**, serial route, one element and assembled, at `j = 0, 1, 2` | The element's and the assembled Jacobian, edge term included, against a central difference of the residual. **At `j = 0` this is the test**, and it reaches the floor: on one element, Richardson-extrapolated, at `m = 6`, `p = 8` the existing check's 4e-11 of `‖J‖` at `k = 1, 2` and `j ≥ 1`, and R5's `∂ε/∂u` at `k = 3` (7e-10, §4.2); at the derived construction (§4.5), each cut element's sums compensated, 6e-13 to 8e-11 in double; in single it is held to the instrument's own floor, the fixed rule's reading at the same step on the fixture's uncut elements (8e-06 to 3.5e-05), by the user's decision: 3.4e-06 to 5.7e-06 at `j ≥ 1`, and at `j = 0`, 4.6e-05 to 6.5e-05, flat in the Gauss count, the difference's own truncation at single's step, which the bound includes as measured in the same run, by the user's decision (→ **[M-429](MEASUREMENTS.md#m-429)**, **[M-431](MEASUREMENTS.md#m-431)**); assembled, in double only (the user's decision: single's floor is above what a difference resolves, M-425), on **what production's Newton differentiates**: the NPC residual in `( q, ψ, ψ̂ )` and its Jacobian through its own factorisation (`solveTangent()` with no refinement pass, and at CE-2 with it, its refinement reading the cut rule's slope and edge term through `sourceTerm()`, §5.1), at `k = 1, 2, 3`, held to three times the fixture's floor, the fixed rule at `j = 1` (1.8e-09 to 1.3e-08 at a step of 1e-4), **with the precondition asserted** that no element changes its cut within the step. An element that does switches between the fixed rule and the cut rule, and the residual jumps by the fixed rule's quadrature error on a smooth integrand, 6e-14 to 2e-09 of the element's source, asserted directly (→ **[M-430](MEASUREMENTS.md#m-430)**). The edge term **switched off** fails it at `j = 0`: by `O( 1 )` on the element, and by 5.5e-03 against a floor of 6e-10 assembled, where the source is a part of the operator beside the diffusion. That is the control that says the check can see it. At `j ≥ 1` the edge term is zero, so the Jacobian with it is the Jacobian without it to the bit, and on every element the certificate calls uncut the residual and Jacobian are today's to the bit. The cut source against the fixed rule's in assembly time. The switch refused under a Device |
| **CE-2** | **`PlasmaEdgeConvergence` with a live support**, `MovingPlasmaEdge` and `PlasmaEdge` | **The globalisation is owed**: an undamped Newton across a classification switch two-cycles between an outside and a cut state with an exact Jacobian (→ **[M-430](MEASUREMENTS.md#m-430)**, on one element's local solve), so §3's loop is what makes the next two lines reachable. At `j = 0`: Newton converges from the exact solution and from cold, at `k = 1, 2, 3` and `n = 8 … 64`. The three-way failure case inverted. Newton's observed order 2 on the field block at `j = 0` and **at `j = 1`, where the fixed rule reads 1.7–1.8**. Rates at `j = 0, 1, 2` under the two-tier rule: `ψ_h` at `min( k+1, j+1.5 )`, the fixed-mesh target (§0); `q_h` at `min( k+1, j+1.5 )`; `ψ*` at `min( k+2, j+2.5 )`, M-09's best approximation. Newton counts printed against `n`, which says whether they are flat. Every plasma consumer of §5.1 checked to read the cut rule, by a `j = 0` delivered current against its closed form. **Measured** (→ **[M-433](MEASUREMENTS.md#m-433)** to **[M-435](MEASUREMENTS.md#m-435)**): every solve on the cut rule runs §3's loop; at `j = 0` (`MovingPlasmaEdge` at amplitude 1, its default near a fold of its own linearisation, → **[M-432](MEASUREMENTS.md#m-432)**) Newton converges cold in 4 or 5 steps and from the exact solution in 3 or 4 at every `k` and `n`, flat in `n`, with full steps and one answer, and under the bordered Picard; the fixed rule fails all three ways. `e₁/e₀²` constant over three decades of perturbation on the cut rule at `j = 0` and 1, wandering on the fixed rule. `ψ_h` and `q_h` at their targets everywhere and `ψ*` at `min( k+2, j+2.5 )` at `j ≥ 1`; `ψ*` short at `j = 0`, `k ≥ 2`, red. The consumers within the rule's floor of the closed forms; the `LinearisationPolicy` hook built, `BorderedPicardThenNewton` one policy |
| **CE-3** | **The bordered columns.** The `ψ_b` column's and the current row's edge parts; the q-driven rows'; the X-point split and its two columns; the graded X-point surface rule; the conductor interpolant `I_r ψ_c` | Each against a central difference of the bordered residual at `j = 0` (`BorderJacobian`'s pattern), with an edge-off control. M-422 re-measured on a solved diverted state: the X-point element's entries, the cancellation's digits, the graded rule's convergence. The X-point columns' share of the step, which decides whether they are assembled. `I_r ψ_c` against the exact `ψ_c` at the rule's points, at the `r` that reaches the floor. `HighBetaConvergence` and the FB-1 cases unchanged to every printed digit, since they have no cut. **Measured** (`CutBorderJacobian`, → **[M-438](MEASUREMENTS.md#m-438)** to **[M-440](MEASUREMENTS.md#m-440)**): every column and row the borders carry — `ψ_ax`'s and `ψ_b`'s columns, the current's column, row and corner, and a delivered `Ω_p` integral's row — is the bordered residual's derivative to 7e-12 to 6e-09 at `j = 0`, `k = 1, 2, 3`, the step's square, and misses by 1.9e-02 to 1.6 without its edge part (`CutPlasmaEdge::borderEdgeWeight = 0`). Newton on a bordered `j = 0` solve (`ψ_ax` located, `ψ_b` at a point, the current prescribed) is quadratic in the field block and the current row, pair orders 1.97 to 2.04, and without the borders' edge parts linear, the current row contracting by 0.64, 1.02 and 0.45 a step at `k = 1, 2, 3`. The X-point split is built and the diverted machine solves on the cut rule with the support live, quadratic in every component, at XP-3's answer to 3e-07 of `ψ_ax` given the driver's relocation cap; its X-point element's edge integral is 97 times a cut element's median, the grading changes it in no digit, and its two columns are 1e-15 of `ψ_b`'s. **The conductor interpolant** `I_r ψ_c` is built at `r = k` (derived; `1 ≤ r ≤ k`, `r > k` refused) and converges at `r+1` at the rule's points; the split solves on the cut rule, quadratically, at the unsplit answer (→ **[M-442](MEASUREMENTS.md#m-442)**). **The diverted machine at `j = 0`** solves by continuation in a pedestal; its dividing line's X-point columns, 3e-4 of `ψ_b`'s, are built and exact and **are not assembled by default** (→ **[M-443](MEASUREMENTS.md#m-443)**). The machine has three discrete equilibria at `j ≥ 1`, each converging with `h`, and which one a cold solve reaches depends on the mesh, the seed and `ψ_b`'s start (→ **[M-449](MEASUREMENTS.md#m-449)**); at pedestal 0.05 A sits 0.002 to 0.004 below a fold of its branch and does not converge under refinement, while B at the same pedestal converges at order 3 (→ **[M-450](MEASUREMENTS.md#m-450)**). On the X-point's patch, its quadratic part the located X-point's Hessian with `H`'s three columns and rows in the border (§1.6), every column is the residual's derivative, the patch consistent at `k+1`, the bordered step Newton's, and the three `j ≥ 1` roots stand, quadratic warm (→ **[M-805](MEASUREMENTS.md#m-805)**, **[M-806](MEASUREMENTS.md#m-806)**); A at 0.02 and 0.03 converges at every level to 172583 elements, its differences' last pair 1.76, 1.73, 1.47 at 0.03 and not falling at 0.02 (→ **[M-807](MEASUREMENTS.md#m-807)**). A prescribed current the plasma term cannot tell from zero is refused (→ **[M-441](MEASUREMENTS.md#m-441)**) |
| **CE-4** | **The semismooth maxima.** The limiter contact's tie rule; limited against diverted as a max, with the configuration accepting both keys; the axis maximum as a candidate | A limiter case and a diverted case each solved with both bounding borders present, reaching the single-border answer to the printed digit. A configuration swept across the switch (a coil current ramped) staying one solve, with the branch flip counted. **The axis maximum against the located axis** on `HighBetaConvergence`, `XPointBorder`, `QDrivenConsistency`'s box and the machine fixtures: `ψ_ax` apart, at what order under refinement, Newton counts. Its hazards each a case: a conductor O-point excluded, and the `R = 0` layer on FB-A's half-disc |
| **CE-5** | **The driver with no sweeps**: the freeze deleted; §2.5's safeguard; §3.1's hook with the `Newton` and `BorderedPicardThenNewton` policies | **Every shipped `examples/*.toml`** through `meq` and `meq-run` against main: `ψ_ax`, `ψ_bnd`, exit code, Newton steps (main's summed over sweeps), decision flips and holds, wall time. A row that converges on both is within main's own discretisation error, read as main against one refinement up. A row that moves further is a **branch change** (FB-R): investigated against `freegs4e` before it is accepted. No row exits worse. `XPointBorder` green on the field block's order. The `BorderedPicardThenNewton` policy reproduces `theBorderedPicardReachesTheSameEquilibriumAsTheBorderedNewton` to every printed digit. The `Newton` policy reproduces the plain loop bit for bit. **Built, red** (branch `feature/ce5-driver-no-sweeps`): the keys and the freeze deleted, removed keys refused by name; §2.5's safeguard; §3.1's policies, each reproducing its route bit for bit; `XPointBorder` green on the field block's order, 2.03 (→ **[M-701](MEASUREMENTS.md#m-701)**). The cold diverted solve's branch stage reaches A under a 0.1 m relocation cap (→ **[M-700](MEASUREMENTS.md#m-700)**), but the cap's length chooses the branch (→ **[M-702](MEASUREMENTS.md#m-702)**), and the table (→ **[M-703](MEASUREMENTS.md#m-703)**) has seven rows exiting worse and six moved, machine A's crawling 170 steps; the rows without an X-point are main's within 2.7e-06 |
| **CE-6** | **The device route**: K1–K4, §5.2's upstream hook | `DeviceParity` on printed digits for a confined limited case, a diverted case and a `j = 0` case, in `builds/single`'s `cuda` and `debug` arms; a parity unit case per kernel against its host loop; K3's overflow count printed and zero on the shipped meshes. Then `--device` with `ConfineToPlasma` is allowed. **Measured, single, the driver not yet reaching the cut rule, so at the library** (`CutRouteParity`, `CutRouteTests`): K1's list and K3's rules are the host's to the bit on `debug` and the card, K4 within 18 ε of each element's largest entry (→ **[M-510](MEASUREMENTS.md#m-510)**); K3 overflows nothing on the shipped machine at the derived bound (→ **[M-511](MEASUREMENTS.md#m-511)**); the hook's residual is the serial element loop's to 17 ε. Printed-digit parity is **not met in single**: the limited machine agrees in Newton steps and differs in `ψ_bnd`'s seventh digit, the host's own element terms through the hook as much as K4's; the `j = 0` box reaches the same field a step sooner; the diverted fixture, on which single's host already takes another branch than double's, ends at the relocation cap under a Device, the residual's round-off (→ **[M-513](MEASUREMENTS.md#m-513)**, **[M-514](MEASUREMENTS.md#m-514)**, `TODO`). **The box, through the driver**: K1 certifies both labels and the throat as `certifyBox()` does, to the bit, the doubly cut elements the host's, K4's per-label edges within 28 ε; an mhd mirror on the cut rule reproduces the host's printed `ψ_inner` and `ψ_bnd` and its Newton count on `debug` and, to single's last printed digit, on the card, with no cut element built on the host (`DeviceParity`, `RotatingMirror`; → **[M-515](MEASUREMENTS.md#m-515)**). A rotating mirror stays refused under `--device` on the cut rule, its source having no device form. **The rule's own derivative on the route** (§1.4): K3 builds each cut element's rule again in double with its points' motion, `build()`'s to the bit, and K4 sums each edge part's derivative through the moving points, `J^Gamma`, both columns, the current row and both corners each the host loop's within 5.6 ε on `cuda` and `debug`, an element whose construction in double places other counts the host's (→ **[M-576](MEASUREMENTS.md#m-576)**). The q-driven rows and the X-point's patch are open |
| **CE-7** | **A `j = 0` machine case against `../../freegs4e`**, at its tip, commits recorded | FB-6's limited circular machine with a profile that does not vanish at the edge, each code through its own front end, in the same mode (forward, the coil currents given). Agreement at the floor FB-6 reaches at `j ≥ 1` (→ **[M-02](MEASUREMENTS.md#m-02)**). MEQ's own refinement converging at `min( k+1, 2.5 )` in `ψ`. **MEQ's own refinement is on `test/limited-jzero-refinement`**, and `fix/limited-k3-psib-floor` takes its `k = 3` floor further, its tip unreviewed; the comparison with `freegs4e` is not started |
| **CE-8** | **The mirror's box at `j = 0`** (§1.9): both labels' edge terms and their borders' edge parts, the doubly cut element's rejection for refinement, the throat's alignment check and source ratio; the cut rule allowed beside a box support. Needs of CE-5 only the driver running the cut rule beside a box, which has no sweeps and no branch question, so it goes before CE-5's diverted cases (`TODO`, FIRST); independent of CE-4, CE-6 and CE-7 | On a manufactured two-label fixture whose source jumps at both labels: the element and assembled Jacobian against a central difference of the residual at `j = 0`, in double, with an edge-off control per label; Newton quadratic per component; `ψ_h` at `min( k+1, j+1.5 )`. A coarse mesh with a doubly cut element: the element named, refined, and the refined solve converging; a transient doubly cut element's handling measured. A mesh straddling the throat refused. The throat ratio printed, and its warning tested off the default threshold. Then **geq's GF1 untapered**, and the shape cases with edge values that make `[F]` non-zero, each code through its own front end at geq's tip, commits recorded, in the mode geq solves in: agreement at the floor the tapered race reaches (→ **[M-342](MEASUREMENTS.md#m-342)**), and MEQ's own refinement at `min( k+1, 1.5 )` in `ψ_h`. **Measured, the library** (`MirrorBoxCutRule`, → **[M-472](MEASUREMENTS.md#m-472)** to **[M-476](MEASUREMENTS.md#m-476)**): every element and border piece at both labels the residual's derivative to 1e-11 to 6e-09 in both orientations, the assembled miss falling at the step's square, each label's edge-off control failing exactly what that label moves; Newton quadratic in the field block, `e₁/e₀²` constant to three figures, and linear with either label's edge off; `ψ_h` at 1.77, 1.55, 1.51 over `n = 16 … 128` at `k = 1, 2, 3`, cold, four steps a solve; the doubly cut element named, refined twice and the solve converging, and none transient at `n ≥ 16`, so the default stops; a mesh with any element straddling the plane refused by name; the throat ratio the closed form's; geq's mirror on the cut rule in the midplane gauge in three quadratic steps, 2.5e-09 of `ψ_inner` from the fixed rule's. **Measured, the ends and the driver** (→ **[M-691](MEASUREMENTS.md#m-691)**, **[M-491](MEASUREMENTS.md#m-491)**): the box's ends the planes, meshed to the arc, `B` within 0.11° of their normal where the plasma crosses them; `[discretisation] CutRule`, true beside a box, the shipped mirror on either rule one equilibrium; under `--device` an mhd box runs the cut rule (CE-6) and a rotating one is refused, its source having no device form; the adaptive loop refining the elements both labels cut and solving the cycle again (→ **[M-495](MEASUREMENTS.md#m-495)**); the mirror family's lines ending on the ends, their nodes at the field's rate (→ **[M-492](MEASUREMENTS.md#m-492)**). **Open**: the GF1 race |

CE-0 to CE-3 are library work and change no answer the driver gives. CE-5 is
where answers can move, and where the freeze goes.

## 8. Risks and open questions

Each with the measurement that settles it.

| risk | the measurement |
|---|---|
| **The rule's error is not at the floor on production cuts** — curvature, the X-point element — and the Jacobian is wrong by `∂ε/∂u` | CE-0's floor on the shipped meshes' own cut elements: the largest R5 residual over every cut element of every confined example at its converged state |
| **Configuration switches inside an element leave jumps of the rule's error** | CE-0's slide test: the largest step must fall with the sampling |
| **Removing the freeze moves which equilibrium a diverted machine reports.** Where `ψ_bnd` starts selects the equilibrium (FB-R → **[M-132](MEASUREMENTS.md#m-132)**, → **[M-315](MEASUREMENTS.md#m-315)**) | CE-5's table: a moved row is checked against the axis position, the topology and `freegs4e` before acceptance |
| **The active set cycles** on the component or a max | CE-5's flip and hold counts per run. A run that ends on the flip cap names the decision |
| **The edge term makes the Jacobian near-singular.** A positive edge current is destabilising, and a free-boundary equilibrium's vertical mode lives there | `linearisedInverseNorm()` at `j = 0` against `j = 1` on the same machine, and its growth under refinement (→ **[M-376](MEASUREMENTS.md#m-376)**) |
| **Newton counts grow with refinement.** Mesh-independent superlinear convergence in function space needs a norm gap (Ulbrich), which is not shown here | CE-2's counts against `n`: flat, 3 to 5 at every `k` and `j` from `n = 8` to 64 on `MovingPlasmaEdge` (→ **[M-433](MEASUREMENTS.md#m-433)**); CE-5's on the machines |
| **The `Δ ln Δ` at a tracked saddle costs the order** more than the logarithm | CE-3's per-component order on the diverted machine: quadratic in every component at `j ≥ 1` (→ **[M-440](MEASUREMENTS.md#m-440)**); at `j = 0`, with a pedestal, superlinear, 1.87 to 2.66 across a perturbation sweep, `e₁/e₀²` wandering by up to 46×, the X-point's columns not the cause (→ **[M-443](MEASUREMENTS.md#m-443)**); the sweep's largest perturbations measure a ring element leaving the fill, and below them `e₁ ∝ e₀^1.5` under a uniform shift (→ **[M-451](MEASUREMENTS.md#m-451)**); every `j = 0` tail measured is one element, the X-point element or one touching it, at small `|∇ψ_h|`, with the Jacobian the residual's derivative along the step (→ **[M-452](MEASUREMENTS.md#m-452)**); the neighbours cut from the located X-point, the patch the plasma's by its geometry, close the 0.02 stall in 5 steps (→ **[M-454](MEASUREMENTS.md#m-454)**, **[M-460](MEASUREMENTS.md#m-460)**); with the patch's quadratic part the located X-point's Hessian every level to 172583 elements converges at 0.02 and 0.03 in 4 or 5 steps, where under each element's own Hessian 172583 crawls and does not converge at either, at 0.03 an element's smaller eigenvalue changing sign within a step (→ **[M-458](MEASUREMENTS.md#m-458)**, **[M-807](MEASUREMENTS.md#m-807)**) |
| **The cost is not a few per cent** | CE-0's `--profile` leg against the source leg, and CE-5's wall-time column |
| **The axis maximum lands at a lower order than the located axis**, or reads a layer | CE-4. The located axis stays the default until it is settled |
| **The conductor interpolant's error enters the source** | `I_r ψ_c` against exact at the rule's points: its largest error converges at `r+1`, and the split on the cut rule reaches the unsplit answer to 0.4% at every `k` and `j` (→ **[M-442](MEASUREMENTS.md#m-442)**). An uncut element's gate reads the exact `ψ_c` where its certificate read the interpolant, so the two can disagree within `O( h^{r+1} )` of the edge; unmeasured, and a jump of `w [F]` at `j = 0` where they do |
| **Single precision.** The rule's tolerances, the certificate's snap and the cancellation's lost digits | CE-0 runs its suite in single in every build: the configurations' areas within 2.5e-06 and arcs within 1.4e-05 of exact, except an exact tangency, whose capped children at depth 9 mislay 1.2e-02 of arc (→ **[M-424](MEASUREMENTS.md#m-424)**). Upstream's rule splits a triangle at an edge touch and loses no arc there (4.6e-09 at `m = 6`), and is not adopted for §4.5's reasons (→ **[M-427](MEASUREMENTS.md#m-427)**). In single CE-1's element check is held to the larger of the instrument's floor on the uncut elements and the difference's own truncation on the cut elements, measured in the same run, by the user's decision: at `j = 0` it reads 4.6e-05 to 6.5e-05, the difference's `step⁴` truncation at single's step, which double reads alike, against 6.6e-05 to 1.1e-04; each cut element's sums are compensated, since a plain sum gathers round-off as the number of points; its assembled check runs in double only (→ **[M-429](MEASUREMENTS.md#m-429)**, **[M-431](MEASUREMENTS.md#m-431)**). At half the step the rule's `real_t` geometry shows, 3 to 23 ulps from a double construction's. CE-6 in `builds/single` |
| **The mirror's box support**: a second edge at `Ψ = 1` and the box's ends at the throat | **CE-8** (§1.9), under the user's three assumptions: an element both labels cut is rejected for refinement, so no element holds two level sets (a multi-component domain, which Fries & Omerović do not publish on triangles); the box's ends are mesh-aligned planes; the source at the throat is negligible. The shipped mirrors' profiles vanish at both labels (→ **[M-423](MEASUREMENTS.md#m-423)**), and the box has no sweeps. A doubly cut element stops the solve by name, and on the manufactured box none is transient at `n ≥ 16` (→ **[M-474](MEASUREMENTS.md#m-474)**). What is left open: a run whose throat ratio its warning flags |

**Open, and not this plan's**: `ψ_h` beyond `min( k+1, j+1.5 )`, to the
unfitted best approximation's `min( k+1, j+2.5 )` and past it. That is
`PLASMA-EDGE-PLAN.md`'s two-subdomain route, and it is unchanged by this one.

## 9. Decisions

| decision | the rule |
|---|---|
| **`j = 0` under `ConfineToPlasma`** | supported: the run **warns**, naming the edge current `∮ [F]/R` against the total, and continues |
| **The removed keys** `PlasmaSupportSweeps` and `PicardSweeps` in a user's file | **refused**, with a message naming why and what replaces them |
| **`PicardSweeps`** | **deleted**; §3.1's hook is where basin research goes |
| **XP-2, `XPointOuter`** | **kept, rewritten** on the live support as XP-3's independent control; **low priority**, after CE-7 |
| **The axis maximum** | becomes the default **if CE-4's numbers support it**; otherwise it stays a control |
| **Both bounding borders in one file** (§2.3) | **accepted**: `[boundary.limiter]` beside `[boundary.xpoint]`. Moving smoothly between limited and diverted as coil currents change is wanted, and not an acceptance criterion |
| **The cold diverted solve** | decided (2026-12-13): it **continues from a small plasma current**, where the equilibrium is unique and near the vacuum field, to the requested one, and no cap chooses the branch. **Open**: built as the opt-in `[solver] CurrentContinuationStart` (`solveContinuingInCurrent()`), it reaches none of four machines' requested equilibria, because with the coil currents held a small-current equilibrium sits at a saddle of the vacuum field, one on machine A 0.6 m from the requested plasma and several on the others (→ **[M-706](MEASUREMENTS.md#m-706)**); the default cold path stays CE-5's branch stage under the cap |
| **CE-5's acceptance where a branch moves** | a moved row **blocks** the stage until it is checked against `freegs4e`, or against NICE where `freegs4e` does not converge |
| **The mirror's box at `j = 0`** (§1.9) | **in this plan, CE-8**, under three assumptions: an element both labels cut is rejected for refinement; the throat's plane is always mesh-aligned; the throat's density is low enough that its source is negligible, `∇×B ≈ 0` there |
| **This plan's place in `ROADMAP.md`'s order** | **first**, the mirror's stages before the diverted machine's |
| **The `j = 0` diverted refinement study's state** (2026-12-11) | **A at pedestal 0.03**, `freegs4e`'s branch and off its fold, under the X-point patch's located Hessian; not A at 0.05, which sits below A's fold between 0.0525 and 0.053 (M-450). It asserts the finest pair's order in `ψ_ax`, `ψ_b` and the scale against `j + 1.5`. **This case may give up an order** if one has to be lost somewhere: it is the hardest case the suite refines. 0.02's last pair, which does not fall, is an open defect, not the assertion. A separate case asserts that a solve parked at the fold, or chattering on the support, **fails by name**. Built on `test/jzero-refinement-at-0.03`, but for that separate case; `main`'s study still takes 0.05 |
| **The branch control for a cold diverted solve on the cut rule** (2026-12-13) | **open.** Continuation in the plasma current was decided and is built as an opt-in (`[solver] CurrentContinuation*`, `feature/ce5-driver-no-sweeps`). With the coil currents fixed, a small-current equilibrium sits at a saddle of the vacuum field, which on the shipped machines is not where the requested plasma is, and on most of them is one of several (that branch's M-706). Its cold path is a branch stage under the X-point's relocation cap, whose length chooses the branch (B at 0.08 m, A at 0.10 m; its M-700, M-702), until the user decides again. Not a start rule for `ψ_bnd`, which reaches A or B by mesh (M-449). A crawl on the way is a defect, not an acceptance |
| **Appendix A upstream** | **filed** (Appendix A) |

## 10. References

Each doi is checked against Crossref by title. `refs/Refs.md`, *The plasma
edge: cut-cell quadrature and semismooth Newton*, carries them with file
names.

* T.-P. Fries, S. Omerović, *Higher-order accurate integration of implicit
  geometries*, Int. J. Numer. Meth. Engng. 106 (2016) 323–371.
  doi:10.1002/nme.5121
* C. Lehrenfeld, *High order unfitted finite element methods on level set
  domains using isoparametric mappings*, Comput. Methods Appl. Mech. Engrg.
  300 (2016) 716–733. doi:10.1016/j.cma.2015.12.005
* M. A. Olshanskii, D. Safin, *Numerical integration over implicitly defined
  domains for higher order unfitted finite element methods*, Lobachevskii J.
  Math. 37 (2016) 582–596. doi:10.1134/s1995080216050103
* R. I. Saye, *High-order quadrature methods for implicitly defined surfaces
  and volumes in hyperrectangles*, SIAM J. Sci. Comput. 37 (2015) A993–A1019.
  doi:10.1137/140966290
* R. I. Saye, *High-order quadrature on multi-component domains implicitly
  defined by multivariate polynomials*, J. Comput. Phys. 448 (2022) 110720.
  doi:10.1016/j.jcp.2021.110720
* B. Müller, F. Kummer, M. Oberlack, *Highly accurate surface and volume
  integration on implicit domains by means of moment-fitting*, Int. J. Numer.
  Meth. Engng. 96 (2013) 512–528. doi:10.1002/nme.4569
* E. Burman, S. Claus, P. Hansbo, M. G. Larson, A. Massing, *CutFEM:
  discretizing geometry and partial differential equations*, Int. J. Numer.
  Meth. Engng. 104 (2015) 472–501. doi:10.1002/nme.4823
* M. C. Delfour, J.-P. Zolésio, *Shapes and Geometries*, 2nd ed., SIAM
  (2011). doi:10.1137/1.9780898719826
* H. Heumann et al., *Quasi-static free-boundary equilibrium of toroidal
  plasma with CEDRES++*, J. Plasma Phys. 81 (2015). doi:10.1017/s0022377814001251
  (in `refs/Refs.md` already)
* T.-P. Fries, S. Omerović, D. Schöllhammer, J. Steidl, *Higher-order meshing
  of implicit geometries, part I*, Comput. Methods Appl. Mech. Engrg. 313
  (2017) 759–784. doi:10.1016/j.cma.2016.10.019 (in `refs/Refs.md` already)
* M. Reuter et al., barycentric Bernstein subdivision, The Visual Computer 24
  (2008) 187–200. doi:10.1007/s00371-007-0184-x (in `refs/Refs.md` already)
* L. Qi, J. Sun, *A nonsmooth version of Newton's method*, Math. Programming
  58 (1993) 353–367. doi:10.1007/BF01581275
* R. Mifflin, *Semismooth and semiconvex functions in constrained
  optimization*, SIAM J. Control Optim. 15 (1977) 959–972. doi:10.1137/0315061
* F. H. Clarke, *Optimization and Nonsmooth Analysis*, SIAM Classics (1990).
  doi:10.1137/1.9781611971309
* M. Ulbrich, *Semismooth Newton Methods for Variational Inequalities and
  Constrained Optimization Problems in Function Spaces*, SIAM (2011).
  doi:10.1137/1.9781611970692
* M. Hintermüller, K. Ito, K. Kunisch, *The primal-dual active set strategy as
  a semismooth Newton method*, SIAM J. Optim. 13 (2002) 865–888.
  doi:10.1137/s1052623401383558
* D.-H. Li, M. Fukushima, *A derivative-free line search and global
  convergence of Broyden-like method for nonlinear equations*, Optim. Methods
  Softw. 13 (2000) 181–201. doi:10.1080/10556780008805782
* X. Chen, L. Qi, D. Sun, *Global and superlinear convergence of the
  smoothing Newton method …*, Math. Comp. 67 (1998) 519–540.
  doi:10.1090/s0025-5718-98-00932-6 — the smoothing route, declined
  (`CLAUDE_DECLINED.md`)

## Appendix A. The upstream request

Filed as `../../mfem-hdg-dev/doc/CUT-SIMPLEX-RULES-FROM-MEQ.md`. The text:

> # Request: a simplex cut rule on an element's own polynomial, and an additive element-local term in the batched caller-integrand route
>
> MEQ integrates its plasma source exactly over the part of each triangle
> where the element's own potential polynomial exceeds a threshold. The
> threshold and the polynomial both move every Newton iterate. The edge's
> domain derivative goes into the Jacobian, which makes a profile that does
> not vanish at the plasma edge solvable by Newton. Today the assembled
> residual is discontinuous there.
>
> ## Why MEQ needs it
>
> The cut moves every iterate, so the rule is rebuilt on a few per cent of
> the elements every residual evaluation. MEQ is building it as
> `meq::CutRule`, Fries & Omerović (doi:10.1002/nme.5121) on triangles, and
> its acceptance tests (CE-0) are listed under *Tests you would own* below;
> a prototype's measurements are MEQ's M-421. We would rather it lived in
> MFEM beside `AlgoimIntegrationRules` and `MomentFittingIntRules`, which are
> published for quadrilaterals and hexahedra.
>
> ## What we would ask
>
> 1. **A `CutIntegrationRules` for simplices, Fries & Omerović as published:**
>    interface elements on the zero level set, mapped sub-elements, standard
>    Gauss rules mapped onto both.
> 2. **The level set as element dofs.** An overload taking
>    `( const FiniteElement &, const Vector &dofs, real_t threshold )` with no
>    projection. The level set is the element's own discontinuous polynomial,
>    and a `Coefficient` projected to `lsOrder` is a different curve.
> 3. **Both sides' volume rules and the surface rule from one call.** They
>    share one interface element, and the surface rule's weights should be
>    reference arc length, so the caller applies the map.
> 4. **The sign certificate as a query**: inside, outside or cut, from the
>    Bernstein form's coefficients with subdivision, exact rather than
>    sampled. A closed curve inside an element is otherwise invisible.
> 5. **In the batched caller-integrand route** (`NonlinearResidualBatched()`,
>    `NonlinearGradientBatched()`): **an additive element-local term**. This
>    is device arrays of per-element potential-row vectors and potential
>    blocks over an element list, added to the local residual before
>    `NonlinearResidualFinish()` and to `D` before the element loop factors
>    it. MEQ integrates the cut elements itself on ragged rules, and keeps the
>    uniform route for the rest by returning zero at a cut element's points.
> 6. **Later, and only after 1–4: a batched device form of 2–4** over an
>    element list, writing ragged rules with offsets.
>
> ## Tests you would own
>
> * Polynomial exactness on every configuration: one-signed, single cut,
>   through a vertex, tangent, a closed curve, a pocket.
> * A disc's area and perimeter converging at the interface element's order.
> * For 5, the batched route with a zero integrand and the additive term
>   reproducing the serial element loop's residual and `D` on a mixed list.
>
> The full-NPC path is all MEQ uses.
