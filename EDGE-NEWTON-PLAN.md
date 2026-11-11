# One bordered Newton at the plasma edge: exact cut integration and semismooth maxima

**A design, not an implementation.** It replaces every outer loop MEQ runs at
the plasma edge — `[solver] PlasmaSupportSweeps`, the freeze it rests on, and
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
| `ψ_h` | `min( k+1, j+2.5 )` | `min( k+1, j+1.5 )` | `min( k+1, j+2.5 )`, **a hypothesis CE-2 measures** |
| `q_h` | `min( k+1, j+1.5 )` | at its bound | at its bound |
| `ψ*` | `min( k+2, j+2.5 )` | `min( k+2, j+2 )`, `j+2.5` with the rule raised | `min( k+2, j+2.5 )` |

These hold **at `j = 0` as at every other `j`**, which is the capability. The
`ψ_h` row is the hypothesis that the half order MEQ's rule loses is the rule's
blindness to the kink. A Gauss rule's rate does not move as it is refined
(`CLAUDE_FB.md`, *The plasma edge caps the order*), and an exact rule is the
test of that reading.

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
   couples it to `Reconstruct()`, whose transpose upstream does not expose
   (→ **[M-419](MEASUREMENTS.md#m-419)**). Either is the coupling that made
   `ψ_ax` a border rather than a rank-one update (`CLAUDE_HDGGS.md`, *What
   works*).
3. **The edge located more exactly buys no order.** The exact edge is an
   upper bound on what `ψ*` could buy, and it buys none (`CLAUDE_DECLINED.md`,
   *Locating the plasma edge with `ψ*`*).

**Under `[conductors] Model` the level set is `ψ_p,h + I_r ψ_c`**. `I_r ψ_c`
is the degree-`r` interpolant of the exact conductor flux on `K`, cached once
per mesh, since the currents do not move in a forward solve. The source's
per-point cache (`SourceIntegrator::buildConductorCache()`) is at fixed
points, and a cut rule's points move every iterate; evaluating `ψ_c` there
would cost 23 cross-section quadratures per point on a 23-rectangle machine.
`ψ_c` is harmonic and smooth where a plasma edge can be, so the interpolant is
spectrally accurate there. CE-3 measures its error against the exact `ψ_c` at
the rule's points. Free coil currents are refused beside a conductor model
(`solveWithNormalisation()`), so the interpolant never meets a moving
current.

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

**At `j ≥ 1` this also makes the Jacobian Lipschitz.** With a fixed rule,
`∂F/∂ψ` jumps from `F′( 0⁺ )` to zero as a point crosses, so the Jacobian
jumps and Newton reads 1.7–1.8. Integrated exactly, `∫_{K∩Ω_p} F′ δψ φ` is a
Lipschitz function of the domain. CE-2 asserts the order moving to 2.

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
already spans every plasma element. The X-point columns are no longer
identically zero, so they cost two backsolves where XP-3 pays none (§1.6);
CE-3 measures whether they are worth keeping.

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
integral is bounded. The cancellation costs one to two digits.

**So the singularity needs no special algebra, but it needs a special
rule.** The integrand peaks on the scale `|g|/|H| ≪ h`, which no fixed
interface element resolves. The X-point element's surface rule is graded
geometrically towards `x_X`, about `k log₂( 1/h )` levels, under M-421's
a-posteriori check (§4.3).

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
* The line's rotation is a dependence on the element's dofs. Its size is
  `O( h^k )`; CE-3 measures it, and it is assembled if Newton's order reads it.

**What stays non-smooth.** Near a saddle the area between level sets goes as
`Δ ln|Δ|`, the logarithmic divergence of `dV/dψ` at a separatrix. The residual
is therefore continuous and not Lipschitz in `Δ` at `Δ = 0`. Newton keeps
`Δ` second order through the linear `ψ_b` row, so the term enters as
`e² ln e`. That is superlinear, and quadratic up to the logarithm. CE-3 reads
the order per component.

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
**That is the user's decision once CE-4 has the numbers** (§9).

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

**Orders are read per component**, field residual and border rows apart. A
composite merit read across the step where its leading term changes from the
borders to the field manufactures an order: `XPointBorder`'s 1.53 against
3.03 is that, with the field residual quadratic at `r/r²` ≈ 201 then 207,
measured on branch `support-mask`. Every acceptance in §7 that asserts a Newton
order reads the field block's residual and each border row separately.

### 3.1 The `V_k` hook: Newton, Picard or a blend, chosen per step

**The hook is the user's research instrument, and the loop admits it without
assuming what it chooses.** `meq::FieldLinearisation` today picks one of two
field blocks for a whole phase. It becomes a per-step policy, a library
interface and not a TOML key:

```
struct LinearisationChoice { double reaction;   // θ ∈ [0, 1] on −( ∂F/∂ψ )/R M
                             double edge;       // θ_Γ ∈ [0, 1] on J^Γ, c^Γ and the rows' edge parts
                             double slack; };   // η_k ≥ 0, summable: the acceptance's nonmonotone allowance
class LinearisationPolicy { virtual LinearisationChoice choose( StepRecord const & ) = 0; };
```

**What a policy may read** (`StepRecord`) is what the loop has already
measured:

* the merit history, per component;
* the last step's actual against predicted reduction. The prediction is
  `‖R + J d‖`, with `J d` applied as `solveLinearised()` applies it, so it
  costs one residual-difference and no transpose;
* the step length the line search took;
* the decision flips;
* a stiffness indicator: the reaction's and the edge term's share of the field
  block. One quadrature pass gives `max |∂F/∂ψ|/R` against the field block's
  diagonal.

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
  then `Newton`, the same loop and the same answers. The driver's retry rung
  keeps its name and its behaviour.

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
three into `exit 0` with a wrong answer (`CLAUDE_DECLINED.md`, *PicardSweeps
and BorderedPicardThenNewton*). No shipped example sets it. Its frozen-label
solves rest on `freezePlasmaEdge()`, which goes.

**Nothing replaces it on the default path.** Its research role, choosing a
direction that reaches a basin, is what §3.1's hook is for, inside the loop
and against the loop's own merit. Deleting it is the recommendation, and
**the user's decision** (§9).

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

**Two things to confirm on reading Fries & Omerović, before CE-0.** First,
their treatment of an element whose cut is not one their sub-element
construction accepts: an edge cut twice, a closed curve inside, a saddle.
§4.3 subdivides the reference element and treats each child as published, and
follows the paper where it differs. Second, their recommended node placement
on the interface element. Fries et al. 2017 (`refs/Refs.md`) reports that
placement optimised for integration beats equal spacing; M-421 used
Chebyshev–Gauss–Lobatto.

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

→ **[M-421](MEASUREMENTS.md#m-421)**: on a resolved cut (`h/r ≤ 0.2`) an
order-6 interface element with `p = 8` reaches round-off; `m = 2` gives order
about 4 and is not enough. The edge term is integrated on the surface rule of
the same interface element. That makes it the derivative of the volume rule's
integral as the interface moves, up to `ε`. CE-1's central difference is the
check that this holds.

### 4.3 Robustness

M-421's prototype met four configurations that break a naive rule, and one
resolution limit:

| hazard | the rule |
|---|---|
| **R1. The level set through a vertex.** Both crossings land at the vertex: a zero chord, NaN | a vertex value within `ε₀ = 1e-14` of the element's level-set scale is **outside**, which is `insidePlasma()`'s strict `> 0`. Two crossings within `1e-10 h` are no cut. The integral is continuous in the vertex value, so the snap moves it by `O( ε₀ )`. In single, `ε₀` scales with `eps` |
| **R2. A closed curve inside one element, or an edge cut twice.** Invisible to vertex and edge tests, and to fifteen interior samples at 1.35e-03 | **a sign certificate, not samples.** The element's polynomial in Bernstein form — a fixed `( k+1 )( k+2 )/2` square transform from MEQ's Gauss–Lobatto potential basis — is one-signed if its coefficients are (the convex hull property). Otherwise it is cut or uncertain, and it is subdivided by barycentric Bernstein subdivision (Reuter et al., `refs/Refs.md`) until each child is certified or holds a configuration the construction accepts |
| **R3. Tangency.** A double root on an edge; subdivision never terminates at exact tangency | a depth cap `d_max = 24`. Below it a child is classified by its majority sign. The piece mislaid is inside a child of area `4^{−24}|K| ≈ 3.6e-15 |K|`, and the recursion follows the tangency only, so it costs `O( d_max )` |
| **R4. Tiny pieces.** A pocket crossing an edge by 1e-06: perimeter 1.4e-03 wrong when dropped | integrated, never dropped: a child holding the pocket is an accepted configuration with a short interface element. **No stability term is owed**: the unknowns are not cut and only the integrand is, so CutFEM's ghost penalties do not arise |
| **R5. Curvature the interface element does not resolve** (`h/r = 2.5`: 2.7e-07 at `m = 6`; the X-point element) | an a-posteriori check: `|ψ_h − ψ_b|/|∇ψ_h|` at the surface rule's points against `ε h`, and the element subdivided where it fails. A sub-element whose map's Jacobian is not positive at every point is subdivided too, which keeps the weights positive |

The certificate (R2) is also the classification of §2.1, so the fill, the
rule and the uncut elements' gate read one answer.

### 4.4 The cost, per cut element per iterate

At `k = 3`, `m = 6`, `p = 8`, from M-421's counts:

* **About 20 level-set evaluations** for the two crossings and the five
  interior nodes. The certificate is one 10-coefficient transform; the
  prototype's 30 samples were its stand-in.
* **50 to 130 volume points and 6 to 8 surface points**, against 25 for the
  uncut element's order-10 rule. Each point needs shapes at a non-tabulated
  point and an `F` evaluation.
* **So a cut element costs 2 to 5 uncut ones in the source leg.**
* **Cut elements are a few per cent of a mesh**: 3% at `n = 64` on M-421's
  disc, falling as `h`. The source leg is 23–48% of a step
  (→ **[M-80](MEASUREMENTS.md#m-80)**).
* **The estimate is a few per cent of a step**, with the rule construction
  (order `10⁴` flops per cut element) below it.
* CE-0 measures it under `--profile`, against the source leg.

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

**MEQ adopts upstream's rule when its symbol is in `../../mfem/install` and
MEQ's CE-0 cases pass on it**, and then deletes `meq::CutRule`.

## 5. HDG and device integration

### 5.1 The serial route: `SourceIntegrator`

`AssembleElementVector()` and `AssembleElementGrad()` receive the element's
own potential dofs, `elfun`. A cut element builds its rule from `elfun` there.
That keeps it element-local, on a `thread_local` scratch, and consistent with
the state by construction. The classification is computed once per evaluation
in `refreshPlasmaComponent()`, from the same state, and read by both.

* **`AssembleElementVector()`**: an uncut element as today. A cut element
  sums `−w F φ_i/R` over the inside rule and `−w F_out φ_i/R` over the outside
  rule, with no pointwise gate.
* **`AssembleElementGrad()`**: the interior term on the inside rule, plus
  `J^Γ` on the surface rule. Under `θ_Γ < 1` the edge part is scaled, and under
  Picard both are skipped, as today's early return does.
* **New source method `NormalisedSource::edgeJump( R, z )`** returns `[F]`.
  It is MFEM-free and forwarded by `CoilAugmentedNormalisedSource`, the
  forwarding obligation every other support method carries. `SourceView` and
  `sourceF()` get its POD counterpart. `SourceViewTests` pins the two to the
  bit, and `SourceTests` pins it against a one-sided limit.

**Every consumer that integrates over the plasma reads the same rule**, or it
integrates a different plasma:

* the potential row;
* the analytic `ψ_b` column, `assembleNormalisationColumn()`;
* `assemblePlasmaCurrent()` and the current row;
* the q-driven rows and `meq::PsiIntegrand`'s delivered integrals;
* the residual estimator's element residual;
* the element regions' plasma fractions;
* the driver's own `plasmaCurrentOf()` in `Run.cpp`.

CE-2 lists them in its acceptance by name.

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
order is `mfem` abstraction, then CUB, then a manual kernel. Each kernel's
parity test against its host loop is part of CE-6.

| kernel | loop | route |
|---|---|---|
| K1. classification | every element: the Bernstein transform of `s( ψ_h − ψ_b )` and the certificate | `mfem::forall`, one thread per element; the transform is a per-degree constant uploaded with `meq::DeviceConstants` |
| K2. the cut list | compaction of K1's flags | an `mfem` scan if one exists by then, otherwise CUB `DeviceSelect` |
| K3. rule construction | every cut element: crossings, interface nodes, sub-elements, R5's check | one thread per cut element. Bounded work: fixed `m`, the subdivision depth capped, a fixed upper bound of points per element. An element that overflows the bound is flagged, counted and built on the host, and the count is printed, never silent |
| K4. the cut source | every cut element: the residual vector, the potential block with `J^Γ`, the edge parts of the `ψ_b` column, the current row and the q-driven rows | one block per cut element; written into the arrays §5.2's hook takes. The border sums keep the bit-identity contract `meq::DeviceRows` makes (`CLAUDE.md`, *preferring a maintained library*) |
| K5. the component fill | every element, now at every evaluation and never frozen | **not new to this plan**: the live fill already runs per evaluation on an unfrozen solve, and its device route is `DEVICE-PLAN.md`'s. This plan makes it the production path, so it moves up that plan's list |
| the conductor interpolant `I_r ψ_c` | every element near the plasma, once per mesh | host setup, which `CLAUDE.md` exempts |

**Until CE-6 the cut elements are a host loop under a Device**, which the
rule forbids in production. So CE-5 and CE-6 merge to `main` together. On the
branch between them, `--device` beside `ConfineToPlasma` is refused, and the
refusal says why.

## 6. What is deleted, and which reds move

**Deleted once CE-5 passes:**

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
* **`[solver] PicardSweeps`**, if the user agrees (§9): the key,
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
| `PlasmaEdgeConvergence`'s `theInterfaceDatumIsWhatBuysThatOrder`, PE-0's `ψ*` through the transfer | **stays red.** It belongs to `PLASMA-EDGE-PLAN.md`, the later extension |
| `PlasmaEdgeConvergence`'s `theMovingEdgeCostsTheRateNothingAndCostsNewtonEverythingAtJZero`, green today because it asserts the `j = 0` FAILURE three ways | **inverted at CE-2**, before it would go red: it asserts convergence cold, from the exact solution and under the ladder, and the moving edge's rates at `j = 0` |
| `XPointBorder`'s `theXPointBorderClosesOnTheSaddle`, its bootstrap alternating odd and even (→ **[M-410](MEASUREMENTS.md#m-410)**) | **expected green at CE-5.** There is no bootstrap sweep, and an exact rule has no points crossing the edge. Asserted on the field block's order, §3 |
| `QDrivenConsistency`'s two-valued axis (→ **[M-414](MEASUREMENTS.md#m-414)**) | green only if CE-4's axis maximum is adopted, which is the user's decision |
| `AnisotropicMirror`'s firehose crawl; the single build's adaptive crawl and q-driven cases | unrelated; they stay. The mirror's box support is outside this plan (§8) |

**Records rewritten as each stage lands**, present tense:

* `CLAUDE_FB.md`: FB-4, *At `j = 0`*, XP-2, XP-4's sweep half, *The first
  support freeze reads the limiter's own functional*, *The diverted machine's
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
| **CE-0** | **The rule.** `meq::CutRule`, MFEM-free, with its unit suite | Exact integration of polynomials up to the rule's order on every configuration R1–R5 builds: a one-signed element, a single cut, a vertex cut, a tangency, a closed curve, a pocket. Area and perimeter of a disc converging at the interface element's order and **reaching the floor at the shipped `m`**, as M-421. **The slide test**: a disc slid through vertices and tangencies at `2^n` positions; the largest step between neighbouring positions falls as the sampling refines. That is the discriminator between a jump and a slope (`CLAUDE_FB.md`, *At `j = 0`*). The certificate never misclassifies a closed curve. Cost under `--profile` against the source leg. The same suite in single, at `eps`-scaled tolerances |
| **CE-1** | **The cut source and the edge Jacobian**, serial route, one element and assembled, at `j = 0, 1, 2` | The assembled Jacobian, edge term included, against a central difference of the assembled residual. **At `j = 0` this is the test**, and it reaches the existing check's floor, about `4e-11` relative. The edge term **switched off** fails it at `j = 0` by `O( 1 )`: the control that says the check can see it. At `j ≥ 1` the edge term is zero, and the Jacobian is unchanged where the rule is |
| **CE-2** | **`PlasmaEdgeConvergence` with a live support**, `MovingPlasmaEdge` and `PlasmaEdge` | At `j = 0`: Newton converges from the exact solution and from cold, at `k = 1, 2, 3` and `n = 8 … 64`. The three-way failure case inverted. Newton's observed order 2 on the field block at `j = 0` and **at `j = 1`, where the fixed rule reads 1.7–1.8**. Rates at `j = 0, 1, 2` against M-09's best-approximation row under the two-tier rule: `ψ_h` at `min( k+1, j+2.5 )`, red with a message if it stays at `j+1.5`. `q_h` at `min( k+1, j+1.5 )`; `ψ*` at `min( k+2, j+2.5 )`. Newton counts printed against `n`, which says whether they are flat. Every plasma consumer of §5.1 checked to read the cut rule, by a `j = 0` delivered current against its closed form |
| **CE-3** | **The bordered columns.** The `ψ_b` column's and the current row's edge parts; the q-driven rows'; the X-point split and its two columns; the graded X-point surface rule; the conductor interpolant `I_r ψ_c` | Each against a central difference of the bordered residual at `j = 0` (`BorderJacobian`'s pattern), with an edge-off control. M-422 re-measured on a solved diverted state: the X-point element's entries, the cancellation's digits, the graded rule's convergence. The X-point columns' share of the step, which decides whether they are assembled. `I_r ψ_c` against the exact `ψ_c` at the rule's points, at the `r` that reaches the floor. `HighBetaConvergence` and the FB-1 cases unchanged to every printed digit, since they have no cut |
| **CE-4** | **The semismooth maxima.** The limiter contact's tie rule; limited against diverted as a max, with the configuration accepting both keys; the axis maximum as a candidate | A limiter case and a diverted case each solved with both bounding borders present, reaching the single-border answer to the printed digit. A configuration swept across the switch (a coil current ramped) staying one solve, with the branch flip counted. **The axis maximum against the located axis** on `HighBetaConvergence`, `XPointBorder`, `QDrivenConsistency`'s box and the machine fixtures: `ψ_ax` apart, at what order under refinement, Newton counts. Its hazards each a case: a conductor O-point excluded, and the `R = 0` layer on FB-A's half-disc |
| **CE-5** | **The driver with no sweeps**: the freeze deleted; §2.5's safeguard; §3.1's hook with the `Newton` and `BorderedPicardThenNewton` policies | **Every shipped `examples/*.toml`** through `meq` and `meq-run` against main: `ψ_ax`, `ψ_bnd`, exit code, Newton steps (main's summed over sweeps), decision flips and holds, wall time. A row that converges on both is within main's own discretisation error, read as main against one refinement up. A row that moves further is a **branch change** (FB-R): investigated against `freegs4e` before it is accepted. No row exits worse. `XPointBorder` green on the field block's order. The `BorderedPicardThenNewton` policy reproduces `theBorderedPicardReachesTheSameEquilibriumAsTheBorderedNewton` to every printed digit. The `Newton` policy reproduces the plain loop bit for bit |
| **CE-6** | **The device route**: K1–K4, §5.2's upstream hook | `DeviceParity` on printed digits for a confined limited case, a diverted case and a `j = 0` case, in `builds/single`'s `cuda` and `debug` arms; a parity unit case per kernel against its host loop; K3's overflow count printed and zero on the shipped meshes. Then `--device` with `ConfineToPlasma` is allowed |
| **CE-7** | **A `j = 0` machine case against `../../freegs4e`**, at its tip, commits recorded | FB-6's limited circular machine with a profile that does not vanish at the edge, each code through its own front end, in the same mode (forward, the coil currents given). Agreement at the floor FB-6 reaches at `j ≥ 1` (→ **[M-02](MEASUREMENTS.md#m-02)**). MEQ's own refinement converging at `min( k+1, 2.5 )` in `ψ` |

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
| **Newton counts grow with refinement.** Mesh-independent superlinear convergence in function space needs a norm gap (Ulbrich), which is not shown here | CE-2's counts against `n`, printed and read |
| **The `Δ ln Δ` at a tracked saddle costs the order** more than the logarithm | CE-3's per-component order on the diverted fixture |
| **The cost is not a few per cent** | CE-0's `--profile` leg against the source leg, and CE-5's wall-time column |
| **The axis maximum lands at a lower order than the located axis**, or reads a layer | CE-4. The located axis stays the default until it is settled |
| **The conductor interpolant's error enters the source** | CE-3's `I_r ψ_c` against exact |
| **Single precision.** The rule's tolerances, the certificate's snap and the cancellation's lost digits | CE-0 and CE-6 in `builds/single` |
| **The mirror's box support**: a second edge at `Ψ = 1` and the throat's plane `\|z\| = z_edge` | **Out of scope.** Two level sets in one element are a multi-component domain, which Fries & Omerović do not publish on triangles. Mirror profiles vanish at both labels (→ **[M-423](MEASUREMENTS.md#m-423)**), and the box has no sweeps. The box keeps today's rule; a box element meeting a cut is refused, not integrated wrongly |

**Open, and not this plan's**: going past the cap
`min( k+1, j+2.5 )`. That is `PLASMA-EDGE-PLAN.md`'s two-subdomain route, and
it is unchanged by this one.

## 9. Decisions for the user

| decision | the choices | recommendation |
|---|---|---|
| **`j = 0` under `ConfineToPlasma`** | refuse a profile with `F( 0 ) ≠ 0` beyond round-off; or support it and **warn**, naming the edge current `∮ [F]/R` against the total | **Support and warn.** A+B makes `j = 0` solvable, so a refusal is no longer needed. The warning keeps a pedestal table from going unnoticed |
| **The removed keys** `PlasmaSupportSweeps` (and `PicardSweeps`) in a user's file | refused with a message naming why and what replaces it; or accepted and ignored with a warning | **Refused**: MEQ's refusals are its convention, and a key that silently does nothing is the defect shape this tree records |
| **`PicardSweeps`** | delete; or keep, rewritten on the live support | **Delete.** It is declined as a repair and used by no example, and §3.1's hook is where basin research goes |
| **XP-2, `XPointOuter`** | delete with the freeze; or keep, rewritten as the live-support control for XP-3 | **Keep, rewritten.** An independent route to the same equilibrium is the only check on XP-3 that is not XP-3 |
| **The axis maximum** after CE-4 | adopt as the default; keep as a control; drop | decided on CE-4's numbers. It changes the reported `ψ_ax` at `O( h^{k+1} )`, which is the user's to accept |
| **Both bounding borders in one file** (§2.3) | accept `[boundary.limiter]` beside `[boundary.xpoint]`; or keep them alternatives and drop the switch | **Accept both**: the switch is what the user asked for, and the configuration is its only route |
| **CE-5's acceptance where a branch moves** | a moved row blocks the stage until explained; or it is recorded and the stage proceeds | **Blocks** until checked against `freegs4e`, FB-R's standard |
| **This plan's place in `ROADMAP.md`'s order** | before, beside or after anisotropy (item 13) and Python (item 14) | the user's |
| **Filing Appendix A upstream** | file it now, at CE-0's close, or at CE-6 | **At CE-0's close**: by then MEQ's rule is measured, and the request can cite its tests |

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

## Appendix A. The upstream request, drafted and not filed

To be written to `../../mfem-hdg-dev/doc/CUT-SIMPLEX-RULES-FROM-MEQ.md` at
CE-0's close (§9). The text:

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
> the elements every residual evaluation. MEQ has built and measured it as
> `meq::CutRule`, Fries & Omerović (doi:10.1002/nme.5121) on triangles. Its
> acceptance and costs are in MEQ's `MEASUREMENTS.md`, CE-0. We would rather
> it lived in MFEM beside `AlgoimIntegrationRules` and `MomentFittingIntRules`,
> which are published for quadrilaterals and hexahedra.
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
