# The HDG Grad-Shafranov solver: the equation, the discretisation, the solve

**`CLAUDE.md`'s core-solver half** — stages 0 to 6 of the port, and everything
about how MEQ solves the equation rather than about what it is pointed at.
`CLAUDE.md` is the maintainer's index and carries the build, the commands,
the traps and the layout. The two campaign files are `CLAUDE_FB.md` (free
boundary) and `CLAUDE_INVERSION.md` (flux-surface inversion); both inherit
everything below.

**`refs/Refs.md` indexes the papers.** The two marked ✔ there are not background
reading — they *are* the method, and `src/meq` is an implementation of them.

**Measurement tables live in `MEASUREMENTS.md`** under stable `M-nn` anchors.
**Do not renumber the anchors.** The file is written in the present tense: what
is, what is open and what the rule is, with no history.

**Toroidal flow is `CLAUDE_FLOW.md`**, being a campaign rather than part of the
core method — though a rotating equilibrium is the same equation with a different
`F`, so everything below is what it is driven through.

## The equation being solved

Fixed boundary: the plasma boundary `Γ` is known and taken to be the level set
`ψ = 0`, so this is an interior Dirichlet problem. From
`refs/HDG-GradShafranov.pdf` eqs (1)–(4):

```
-∇̄·( (1/R) ∇̄ψ ) = F(R,z,ψ) / R     in Ω ⊂ R²
ψ = 0                               on Γ = ∂Ω

F(R,z,ψ) := μ₀ R² dp/dψ + g dg/dψ
```

`∇̄ := (∂_r, ∂_z)` acts formally like a vector of partial derivatives independent
of the coordinate system — it is *not* the cylindrical gradient, and the
distinction is the whole content of the `1/R` and `R` weights below. `p(ψ)` is
the plasma pressure and `g(ψ)/R` the toroidal field function; both are user
input, and it is their `ψ`-dependence that makes the problem semi-linear.

Recast as a first-order system by introducing the **flux** `q = (1/R)∇̄ψ`:

```
q − (1/R)∇̄ψ = 0,      −∇̄·q = F/R,      ψ = 0 on Γ
```

Introducing `q` is not a numerical convenience. The physically interesting output
is the magnetic field, which is built from `∇ψ`, so discretising `q` directly is
the reason to prefer HDG here — it gives the derivative at the same order as the
potential rather than one order down.

### The two papers disagree about the sign of the Solov'ev source

Checked, resolved, and worth not rediscovering.

`refs/HDG-GradShafranov.pdf` eq. (10) gives `F = −((1−A)r² + A)`.
`refs/HDG-GradShafranov-Adaptive.pdf` eq. (21) gives `F = +((1−A)r² + A)`.

**The first is right**, and the second contradicts its own eq. (1). Applying
`Δ*` to the particular solution *both* papers publish settles it analytically:

```
Δ*( r⁴/8 )            =  r²
Δ*( (A/2) R² ln R )   =  A
Δ*( −A r⁴/8 )         = −A r²
                        ─────────────────
Δ*( ψ_P )             =  (1−A) r² + A
```

and since both papers define `−Δ*ψ = F`, `F = −((1−A)r² + A)`. The twelve
homogeneous terms contribute nothing, being `Δ*`-harmonic. This is confirmed
numerically: `Soloviev.hpp`'s `deltaStarFD()` recomputes `Δ*ψ` by central
differences, and `SolovievConvergence.cpp`'s `solovievSourceMatchesTheOperator`
asserts it against `−f()` over the benchmark rectangle, so the whole twelve-term
transcription is checked rather than trusted, and checked against the same `f()`
the solver is actually fed.

Take this as the standing warning about the benchmark: **the published
coefficients are not self-checking**, and a sign error here would show up as a
solver that converges beautifully to the wrong equilibrium.

### A third erratum: eq. (20)'s `η₅` does not vanish on the exact solution

`ψ̂_h ∈ P_k(e)`, but `ψ*`'s trace has degree `k+1`, which no element of `M_h` can
represent. Orthogonality splits the term:

```
‖ψ̂ − ψ*‖²_e = ‖ψ̂ − P_M ψ*‖²_e + ‖(I − P_M) ψ*‖²_e
```

The second piece survives even when you substitute the *exact* solution and the
best possible trace, at `O(h^{k+3/2})`, which `h_e^{-1}` and `O(h^{-2})` edges
turn into an `O(h^k)` floor. Measured, the printed term **is** that floor —
agreeing with it to between 0.05% and 1.8% at every `k` and every mesh — so it
converges at `k`, not `k+1`, and drags the total to 1.44/2.32/3.55 instead of
1.99/2.99/3.97.

Taking the difference *inside* `M_h` restores `k+1` and reproduces the rates
GS-2's own Table 1 reports. `TraceComparison::Projected` is the default;
`Literal` is kept so the suite keeps measuring the difference.

**On the extension path `η₅` compares `ψ*` against the `φ_h` actually imposed
on `Γ_h`.** Against a trace pinned to *zero* the difference is
`O(dist(Γ_h, Γ)) = O(h)`: `η = 4.09e-1` where `η₁ = 2.12e-3`, converging at
~0.5 — a loop that runs, produces plausible pictures, and refines the wrong
elements. **Excluding those faces is the wrong repair** — it restores `k+1` by
deleting the term exactly where the geometry error lives.
`setTransferredBoundary()` takes the datum as a second argument —
`GradShafranovSolver::transferredDatum()`, built on
`mfem::TransferredDatumCoefficient` — so the faces stay in. Measured on the
extension benchmark at `k = 2` over `h = 0.213 / 0.106 / 0.053`, all three
treatments on one solve, the term is **two percent of `η₁`** and converges at
`k+1`. `theTransferredDatumRestoresEtaFive` in `ExtensionConvergence.cpp` is
that table, and it keeps the pinned column as its control: if that ever
converges, the comparison is empty.

**η BARELY MOVES, AND THAT IS THE POINT.** The excluded and datum columns agree
to four figures, because a correctly evaluated `η₅` on `Γ_h` is small. What the
datum adds is that the boundary elements *have* an `η₅` contribution, so the
marking sees them. The adaptive loop reads 97 → 254 → 342 → 449 elements, `η`
4.7352e-04 → 6.8668e-05.

**THE SIGN IS THE THING TO GET RIGHT, AND IT IS TESTED SEPARATELY.**
`transferredDatum()` must hand `mfem::PathLiftCoefficient` the **raw flux
block**, which holds `−q`, and not `flux()`, whose sign is undone. Feed it the
wrong one and `φ_h` comes back as `−ψ` rather than `ψ`, because the `g(a(x))`
that would otherwise survive is zero on `Γ`. So the failure is the answer with
its sign reversed, not a small bias.
`theTransferredDatumReproducesTheImposedCondition` checks `φ_h` against the
exact `ψ` it transfers — 1.65e-3 → 4.0e-5 relative, converging at 3.25 then 3.63
— and a sign error reads about 2.

## The discretisation

HDG, in the LDG-H form of `refs/HDG-GradShafranov.pdf` eq. (8) — restated in
`refs/HDG-GradShafranov-Adaptive.pdf` eq. (13) with the block structure made
explicit, which is the more useful version when writing assembly.

```
(R q_h, v)_Th + (ψ_h, ∇̄·v)_Th − ⟨ψ̂_h, v·n⟩_∂Th   = 0
(q_h, ∇̄w)_Th − ⟨q̂_h·n, w⟩_∂Th                    = (F/R, w)_Th
⟨q̂_h·n, μ⟩_∂Th\Γh                                 = 0
ψ̂_h = φ_h on Γh

q̂_h·n := q_h·n + τ(ψ_h − ψ̂_h)        on ∂Th
```

Spaces, all of the **same degree** `k` — hybridization removes the inf-sup
compatibility condition that a classical mixed method would impose:

```
V_h = [P_k(K)]²    flux            L2_FECollection, vdim 2
W_h = P_k(K)       potential       L2_FECollection
M_h = P_k(e)       hybrid trace    DG_Interface_FECollection
```

The two volume collections are `meq::L2Collection` and the total flux's
`meq::RTCollection` (`TriangleBasis.hpp`): MFEM's nodes, functions and names,
evaluated by a product where MFEM's triangle elements solve an LU at every
point. A space made from a stored collection's name goes through
`meq::collectionNamed()`, never `FiniteElementCollection::New()`, or
`meq-convert`'s files differ from the run's in the last bits.

**The volume spaces are on the closed Gauss-Lobatto basis, and that is a
convention rather than a requirement** — `convdiff.cpp`'s "as it is customary for
HDG to match trace DOFs". A nodal
basis does not change the *space*: Lobatto and Legendre both span `P_k(K)`, so
the discretisation cannot see the choice, and nothing in the hybridization needs
volume dofs to sit on faces — every coupling is a face **integral**, computed by
quadrature against both bases. Measured, with both volume spaces switched to
`GaussLegendre` and nothing else touched: rates 1.996/3.001/3.998 in `ψ`, the
curved benchmark's `L2` at 2.742813e-05 down both paths agreeing to 6.6e-15, and
the `k = 3` Newton history reproducing the one recorded below to seven digits.
The finest Solov'ev error reads 5.510484e-10 against 5.510486e-10 — the last
place.

So it is kept for alignment with the miniapp MEQ was ported from, and for nothing
else. **What it costs** is that a dof is a point value *on* the element boundary,
where an L2 field is discontinuous, so reading `W_h` by nodal interpolation at
another mesh's dof points is ambiguous — measured, 9% to 28% wrong.
`meq::FieldTransfer` projects rather than interpolates, which is basis-agnostic
and is what a non-nested transfer needs anyway.

### The assembled flux is −q, and the papers' τ carries the wrong sign

Two conventions settled by measurement rather than argument, both of which cost
time if rediscovered. `tests/convergence/SolovievConvergence.cpp` records what
every alternative produces.

**`MixedSystemForm` holds `−q`, not `q`.** It is built for `u = −k ∇p`, the opposite
sign to `q = (1/R)∇̄ψ`, and the two integrators that make the hybridization
consistent — `NormalTraceJumpIntegrator` and the trace rows of
`HDGDiffusionIntegrator` — have that sign baked in and take no scaling argument,
so there is no way to flip it in the assembly. `GradShafranovSolver::flux()`
undoes it once, into a separate GridFunction; the block vector stays in
`MixedSystemForm`'s convention, because a stage-4 Newton residual assembled by
`MixedSystemForm` will expect it there. Do not change one without the other.

The same convention makes the potential right-hand side `−(F/R, w)`: with the
default `bsymmetrize = true` the second block row is assembled as
`−B q − M_p ψ = b_p`. `bsymmetrize = false` is not an escape — it does not work
here at all, giving an error flat at 3e-1 for every combination of signs.

**And `τ` carries the opposite sign to `refs/HDG-GradShafranov.pdf` eq (8e)**,
which prints `q̂·n := q·n + τ(ψ − ψ̂)`. With that paper's own `q = (1/R)∇̄ψ` and
`−∇̄·q = F/R`, testing (8a)–(8d) against `(v,w,μ) = (q_h, ψ_h, ψ̂_h)` gives

```
(R q, q) − τ‖ψ − ψ̂‖²_∂Th = 0
```

which is indefinite, and the local solves are not guaranteed invertible. The
stable sign is `−τ`, which is exactly what assembling in `MixedSystemForm`'s convention
with a positive `τ` produces. This is a second sign slip in the same pair of
papers as the Solov'ev source one above. It is a well-posedness argument, not an
observed failure: **both** signs converge at `k+1` on this benchmark, with
`τ > 0` in `MixedSystemForm`'s convention giving slightly the smaller error at `k = 1`.

**`τ = 1`.** Both papers set it there and note that optimal order needs only
`τ = O(1)`; another constant needs a measurement to justify it.

**And MFEM will not give you a constant `τ` unless you ask.**
`HDGDiffusionIntegrator`'s built-in stabilisation is

```
τ± = ( β ± (α/2)(u·n)/|u·n| ) { h⁻¹ Q }
```

— the LDG choice, scaled by the inverse local mesh size *and* by the diffusion
coefficient, and not what the papers use. Measured on the Solov'ev benchmark it
costs a full order in the flux: `q` converges at `k`, not `k+1`, while `ψ` still
converges at `k+1`, so **a study of `ψ` alone would have passed it**.

The designed way out is the `HDGStabilization` hook in
`fem/mixed_system/bilininteg_hdg.hpp`: subclass it, return the constant from `Eval()`,
install it with `SetStabilization()`. `meq::ConstantStabilization` is that
subclass. Read `StabValue()` there — with a hook installed it divides the
quadrature weight out before calling and multiplies it back after, so returning
a bare `τ` yields exactly `⟨τψ, w⟩`. The MFEM tree has no ready-made constant
implementation; the only subclasses are the test fixtures in
`tests/unit/fem/test_bilininteg_hdg.cpp` and `test_mixed_system_degenerate.cpp`, which
are the idiom to copy.

**Keeping `IsConstant()` true also keeps MEQ out of an `EvalGrad` trap.** That
header warns that omitting `EvalGrad` for a *non-constant* stabilisation gives
"no wrong answer, only slow Newton convergence — a failure that survives a
passing regression suite". A constant `τ` never calls it. One more reason to
keep `τ` constant unless something measured says otherwise, which is also the
sibling project's standing advice: **do not derive `τ` from the local
coefficient.** That advice is about a SOLUTION-dependent coefficient; the one
exception MEQ offers, scaling by the position-dependent `ν = 1/R`, needs no
`EvalGrad` and is the next section — measured, and the default only beside a
mirror's box support.

### A constant `τ` folds inside one element, and `τ = τ₀/max(R, R_f)` is the mirror's default

**THE ELEMENT-LOCAL PROBLEM IS SINGULAR ON THE TOP-DEGREE MODES AT `τ = 0`**,
whatever the mesh: a `ψ ∈ P_k` orthogonal to `P_{k−1}` has no discrete gradient
(`(Rq, v) = −(ψ, div v) = 0` for every `v ∈ P_k²`), so the face term is the
whole of its energy. The lowest eigenvalue of the local block with `ψ̂ = 0`,
`S = Gᵀ M_R⁻¹ G + T_τ` against the `ψ` mass, is therefore

```
λ_min = (k + 1) τ |∂K|/|K|        while τ h/ν is small          (k + 1 exact, any triangle)
λ_min → c_K ν/h²                   for k ≥ 3 as τ h/ν → ∞        (the cubic bubble; never for k ≤ 2)
```

with `ν = 1/R` the operator's diffusion coefficient — the `R` the flux mass
form carries is its inverse, and `μ₀` is in `F`, not in `ν` — so `τ` is in
`m⁻²`, not dimensionless. A positive reaction `c = (1/R) ∂F/∂ψ` reaching
`λ_min` makes the local solve singular, and the DISCRETE problem folds inside
that one element: Newton's minimum residual grows past it, the step between
converged neighbours lives in one element and grows like `(n_c − n)^(−1/2)`.
**The fold arrives before the smooth reaction reaches `λ_min`**, because the
state's own soft mode is excited and inflates `c` in that element — on the
rotating mirror's three-species `M = 6` case the element-local margin
`λ_min(S − M_c)` computed on the `τ = 1` branch's own states falls to zero at
the measured ceiling, while computed on a stiffly stabilised branch's states it
only bounds it from above. The global linearised operator's lowest plasma mode
agrees with the one element's to under 1%: the trace coupling does not move it
(→ **[M-287](MEASUREMENTS.md#m-287)**).

**Read on the answer, the criterion predicts the `τ₀` a cold start needs.**
On GF1, over eleven rungs of three meshes and four degrees, the `τ₀` making
the answer's hottest `c_K` equal `λ_K` puts L1 `k = 3`'s fold where
continuation finds it, and a cold start converges at `τ₀` ≥ 1.6× that need and
fails at 1.3×: Newton's path from the vacuum passes through iterates needing
2.3–2.6× what the answer does, so a margin on the answer is a margin on the
path. The exception is L0 `k = 1`, where the largest-point `c_K` over-reads an
element that resolves nothing (→ **[M-347](MEASUREMENTS.md#m-347)**). That is
the ground for a `τ` that follows the reaction, element by element (`TODO`).

**A constant `τ` is weakest relative to the operator where `ν` is largest**, at
small `R`, which is where a mirror's plasma sits. `τ = τ₀ ν` makes the
criterion `∂F/∂ψ < (k + 1) τ₀ |∂K|/|K|`, the same at every radius and in
`m⁻¹` throughout — `τ₀` is the `1/ℓ` of Nguyen, Peraire and Cockburn's
`κ/ℓ`. Below a floor radius `R_f` it stops growing: `τ = τ₀/max(R, R_f)`, for
the axis's reasons below. **It is `GradShafranovSolver::setTauScaling(
TauScaling::Diffusion[, R_f] )`, `[discretisation] TauScaling = "diffusion"`
with `TauFloorRadius = R_f`, `R_f` = 0.1 m unless given — and the DEFAULT
BESIDE A BOX SUPPORT, at `τ₀ = 3 m⁻¹`, `R_f = 0.1 m`
(`meq::MirrorStabilisation`, below); every other run keeps constant
`τ = 1`.** `meq::DiffusionScaledStabilization` reads the physical point off the
transformation MFEM hands `Eval()`, which every route sets — the per-face loop,
the batched face tables, the nonlinear residual and gradient — so it is exact
at each quadrature point. **It is position dependent and state independent**,
so `IsConstant()` is true and no `EvalGrad()` is owed: the bilinear path, which
refuses a state-dependent stabilisation, assembles it, and Newton stays at four
steps on Example 5.

**What it buys, measured on the mirror.** Matched at the plasma's radius
`R ≈ 0.3`, `τ₀ = 0.3 τ` reproduces the constant-`τ` ceiling to within 10% and
`ψ_bnd`'s error to within 25%, and `τ₀ = 3` reaches the posed problem's own fold on the
coarsest mesh where `τ = 1` stops at a third of it; on the next mesh `τ₀ = 1`
does. The requirement scales like `h`, so under
refinement a fixed `τ₀` only gets safer; **`h`-scaling `τ` is not warranted**,
and MFEM's `h⁻¹` precedent costs an order in `q` (above). **What it costs**:
`τ h/ν = τ₀ h` small keeps `ψ`, `q` and `ψ*` at `k+1`, `k+1` and `k+2`, but a
larger `τ` buys `ψ` and costs `q` and `ψ*` a constant — on Solov'ev `τ₀ = 3` is
up to 2.6× in `q` and 2.5× in `ψ*`, `τ₀ = 10` up to 8.4× — while near the axis
`ψ` improves 10–24× and `q` does not move
(→ **[M-289](MEASUREMENTS.md#m-289)**). **Too small a `τ` folds an
analytic benchmark too**: Example 5's reaction `∂F/∂ψ ≈ 14` fails Newton on the
4-cell mesh at `k = 1` for constant `τ = 0.3` and for `τ₀ = 0.3` alike, which
is the same local criterion.

**UNBOUNDED, `τ₀/R` FAILS AT THE AXIS TWICE, AND THE FLOOR IS WHAT FIXES
BOTH.** (→ **[M-290](MEASUREMENTS.md#m-290)**, **[M-292](MEASUREMENTS.md#m-292)**)

* **On a face meeting `R = 0` at a vertex** `∫ τ₀/R φ²` diverges like
  `log(1/R)`, so what is assembled is the face rule's sum: `∫_e τ ds`, which is
  `τh`, is `√2 τ₀ Σ w_q/x_q` on a diagonal face — 12.7, 15.6, 17.7 at
  `k = 1, 2, 3`, `τ₀ = 3` — at EVERY `h`, and larger for a finer rule. HDG's
  flux estimate carries `τ h^{k+1} |ψ|_{k+1}` beside `h^{k+1} |q|_{k+1}`, so
  with `τ ~ 1/h` the strip of elements touching the axis has `q` at `k`, and a
  strip of width `h` reads `k + 1/2` in L2: 1.50, 2.49, 3.49 on
  `AxisConvergence`'s vacuum — MFEM's `h⁻¹` LDG cost confined to the strip.
* **On a face lying ON `R = 0`** a gmsh mesh's transformation puts quadrature
  points at `|R| ~ 1e-18`, of either sign, not at zero. A rule for the axis
  face that tests `R ≤ 0` — the owning element's centroid's `R` there —
  misses `R = +2e-18`, where `τ ~ 1e18` swamps the residual in round-off:
  the vacuum mirror's level-0 `k = 1` solve stalls near `1e-2` for thirty
  steps. That, not conditioning, is "the
  round-off floor" — the trace system's diagonal ratio and the floor of a
  Cartesian axis mesh, whose points ARE exactly zero, do not move with `R_f`.

Floored, `τ ≤ τ₀/R_f` at every point whatever `h` and whatever the rule, so
`τh → 0`, and the axis face needs no rule of its own. What is
left at the axis is what a constant `τ` has there: at `k = 3` `q` reads 4.00
for every `R_f` from 0.025 to 0.2 m on meshes from `h = 0.125` to 0.0078, so
from a fifth of an element to twenty-five — **`R_f` is a length, and need not be
an element** — and costs a constant growing about as `R_f^{-1/2}`, the floored
strip being `R_f` wide. At `k ≤ 2` that fixture's own axis layer (the
`( R q, v )` weight vanishing, `AxisConvergence`'s header) holds even constant
`τ = 1` to `k + 1/2`, and the floored rates sit above it and drift towards it;
on the vacuum mirror's machine region the floor returns `q` to constant `τ`'s
rates, 1.94 and 3.10 at `k = 1, 2`, where `R_f → 0` reads 1.48 and 2.59.
**`R_f = 0` is refused, not offered**; a tiny one is reachable, and at
`1e-6` m it is the first defect without the second. `τ₀ = 1` is under-stabilised wherever
`R > 1 m` and fails as constant `τ = 0.3` does
(→ **[M-290](MEASUREMENTS.md#m-290)**). And the mirror's "ceiling" was the
element-local fold in every stall measured but one: under `τ = 3/R` the
midplane gauge solves 5e19 and does not fold below 9.1e19, and only the
vacuum-midplane gauge has a fold of its own, near 4.15e19
(→ **[M-291](MEASUREMENTS.md#m-291)**).

**THE MIRROR'S DEFAULT, AND WHERE ITS TWO NUMBERS LIVE.** A `[source]
SupportShape = "box"` run defaults to `TauScaling = "diffusion"`, `Tau = 3`,
`TauFloorRadius = 0.1`, each part replaced by a key the file gives; `Tau`
without `TauScaling` is refused beside the box, since it would be `τ₀` in `m⁻¹`
by the box's default and a constant `τ` in `m⁻²` by every other run's.
`meq::MirrorStabilisation` in `Config.hpp` is the one place the numbers are
written: `Config` reads it for the driver, `MirrorMachine.hpp`'s
`mirrorSolver()` and `RotatingMirror`'s `Options` for the fixtures, and
`RotatingMirrorDriver` compares the two dof for dof, so they cannot drift.
Swept over `τ₀` ∈ {1, 2, 3, 5, 10} and `R_f` ∈ {0.05, 0.1, 0.2} on every mirror
suite, every cell converges and keeps every order in double, so the fold
chose: `τ₀ = 1` stops 22% short of the vacuum-midplane gauge's own fold on the
coarsest mesh, `τ₀ = 3` is the smallest within about 1% of it, `τ₀ = 10` keeps
`ψ*`'s `k = 2` rate only 0.04 inside its band, and `R_f = 0.2` costs `ψ_h` and
`ψ_ax` against geq (→ **[M-293](MEASUREMENTS.md#m-293)**). The
mirror suites' bounds are measured under it
(→ **[M-294](MEASUREMENTS.md#m-294)**); **in single the
round-off floor rises with `τ`'s size**, scaled or constant alike, so a
meshed-coil solve sits above the solver's `10 ε` target and three fixture
floors are measured for it rather than at `τ = 1`. **The tokamak
default is constant `τ = 1`**: its fixtures and bounds are measured there,
and on a tokamak box `3/max(R, 0.1)` is constant `τ = 3`'s answer and cost
(M-290).

### Post-processing is back, from `MixedSystemForm::Reconstruct()`

**Eq. (20)'s estimator uses `ψ*` in four of its five terms** (`η₁`, `η₂`, `η₄`,
`η₅`), and **`MixedSystemForm::Reconstruct()` supplies it, measured at `k+2`**: rates
3.03, 4.03, 5.00 for `k = 1, 2, 3`, surviving the extension path and Newton,
with no hand-written local solve. `thePostProcessedPotentialSurvivesNewton` is
that measurement: MFEM lifts the non-linear potential integrators as a Jacobian
frozen at the computed potential, which on Example 5 delivers 3.05, 4.05, 5.03
and is 47×, 113×, 125× smaller than `ψ_h` on the finest mesh.

The measurement that justifies *requiring* `ψ*` rather than quoting it: building
`η₂` on raw `ψ_h` loses **exactly one order at every `k`** — 2.002 vs 0.998,
3.000 vs 2.002, 3.992 vs 2.981 — and is 124× to 407× larger on the finest mesh.

**THE LOCAL POST-PROCESSING PROBLEM CLOSES ON THE ELEMENT AVERAGE, ALWAYS, AND
WITHOUT `gf-hdg-dev`'s FIX IT IS WRONG SILENTLY AND PER ELEMENT.** It is a pure
**Neumann** problem by construction — the total flux driving it is in H(div), so
the element's flux balance is already satisfied and the potential is determined
only up to a constant — so the element average is what closes it,
unconditionally. Without the fix a flag set on the mere presence of a
non-linear integrator skips the mean-value branch, and a singular matrix is
factored anyway with `Factor( m, TOL = 0.0 )` testing `|pivot| <= 0.0` and the
return value discarded. Where `∂F/∂ψ` vanishes the integrator's Jacobian *is*
the zero matrix, so the term **is** singular.

**The flag is per element, so the corruption is too**, and that is what makes it
invisible. With `∂F/∂ψ` vanishing on an eighth of the domain — a tabulated
profile with a flat segment, which is ordinary — elements are **20× wrong**
while the whole-domain norm reads 1.87; at half the domain, 61× against 7.57.
**Any global check misses it.** And a floor of **1e-12** on `∂F/∂ψ` — twelve
orders below everything else in the problem, incapable of moving a solution —
takes the ratio from 7.565317 to 0.998525. That is a singular matrix and nothing
else.

The fix is `gf-hdg-dev`'s *"The postprocessing closes on the element average,
always"*. Measured from MEQ's side on a case that reads 20.3, 64.1 and 61.6 on
dead elements without it: **1.0069 with the fix, against 1.0048 where `∂F/∂ψ`
does not vanish at all.** With it the driver's adaptive loop reaches `η`
6.87e-5 on **449** elements, where the degraded estimator needs 1069 to reach
4.77e-4.

**MEQ carries no runtime check for this, deliberately.** A solver should not
stand permanently on guard against its dependency.
`thePostProcessedPotentialIsCorrectWhereTheJacobianVanishes` asserts the correct
behaviour and goes red on a library without the fix.

**And the defect does not reach the solve — measured, not argued.** The forward
solve's local problem takes its potential block from the HDG stabilisation on
`Mnl_p`'s **interior faces**, a fixed bilinear form whatever the source does,
while `Reconstruct()` builds a different local problem whose regularisation is
what fails. `theReconstructionDefectDoesNotReachTheSolve` compares both paths
in `ψ_h` **and** `q_h` over `k = 1…4` and three meshes: worst relative
difference **1.6e-13** and **2.6e-13**, against discretisation errors from 2.2e-3
down to 7.3e-11. It also checks that post-processing leaves both bit-identical,
since the driver writes them afterwards.

**Two things to keep.** The fix is on `gf-hdg-dev` and on no other branch, so a
`meq-integration` rebuilt without it silently loses this — see the merge recipe.
And the failure mode is the transferable part: **a per-element defect that a
global norm cannot see, in a quantity four of the estimator's five terms are
built on.**

### The reconstruction as a function of the state, and its tangent

**`Reconstruct()` is linear in the state only where nothing it freezes moves
with the state.** It freezes a reaction-following `τ` at the solved `ψ_h` and
a flux-law anisotropy at the reconstructed state's own `ψ` (a field
anisotropy's `B` at the solved `q_h`). `reconstructState( x, ψ*, q*, frozenAt )`
is the reconstruction as a function of the state, those read at `frozenAt` or
at `x`; at the solved state it is `postProcess()`'s pair.
**`reconstructFields()` is its tangent**: at a fixed `τ` the reconstruction of
the direction; under the following `τ` MFEM's `ReconstructTangent()` with `τ`
held at `ψ_h` and `δτ` handed in as a host stabilization
(`ReactionTangent`): `followScale()·∂c/∂ψ·δψ`, `EvalGrad()`'s own slope,
plus `(1/R) ∂/∂ψ[motion]` for what else the tangent moves in the source —
`tangentSourceMotion()`'s `ψ_ax`, `ψ_bnd` and `gg′` direction, the border
columns' face-term integrands. The frozen-coefficient map
(`reconstructState( dx, ψ*, q*, &x0 )`) misses that term by 1e-4 to 1e-3 on
the `q`-driven box and up to 0.4 on the three-species mirror
(→ **[M-575](MEASUREMENTS.md#m-575)**). **A flux-law anisotropy is refused**:
its tangent is not built upstream (`CLAUDE_MFEM.md`). `ReconstructionTangent`
and `RotatingMirror`'s case 5d difference `reconstructState()` against both.

### The face term reads a table built once per mesh

**`meq::TabulatedHDGDiffusionIntegrator` is MFEM's `HDGDiffusionIntegrator`
reading `meq::FaceQuadratureTable`.** `buildForms()` installs it on both face
constraints and builds the table beside the non-linear forms. For every face
side the table holds the side element's reference points and shape values, the
trace's shape values, and two weights per point that MFEM forms from the face
Jacobian and `Q = R`: `w Q (n·n)/|J|` and `w |n|`. `AssembleHDGFaceVector()`,
`AssembleHDGFaceGrad()` and `AssembleHDGFaceMatrix( side )` read them with
MFEM's arithmetic in MFEM's order, so every double is MFEM's.
`FaceQuadratureTableTests` compares by `memcmp`, not at a tolerance, because a
reassociated product passes 1e-15 and moves the pinned `ψ_ax` digits. It covers
straight and curved meshes, four stabilizations, `k = 1–4`, interior faces and
both boundary routes. The stabilization is still called at every point, with the
side's transformation set to the table's point, because a reaction-following `τ`
reads the state and the position.

**A call the table was not built for gets MFEM's own body.** That covers another
mesh or mesh sequence, another coefficient, a rule set by the caller, a velocity
or matrix coefficient, and a trace map that is not VALUE. A side's element table
is shared with every side that has the same reference points: on straight
triangles that is at most six per degree (three local faces, two orientations).
`addReactionFaceColumns()` reads the same table for the border's face columns.
The build is threaded per face into disjoint slots, and the sharing pass is
serial. → **[M-627](MEASUREMENTS.md#m-627)** for the cost, the memory and the
answer check.

## The NPC port, and its parity gap

**MEQ's only ordering is `NonlinearOrdering::NPC`** — `mfem::MixedSystemNPCOperator`
with `mfem::MixedSystemNPCSolver`, Newton on the full `(q, ψ, ψ̂)` system with the
Jacobian solved by hybridized elimination, Nguyen, Peraire & Cockburn eqs
(14)–(18) (`GradShafranov.hpp`, *NPC is the only ordering*). The reference is
`../../mfem-hdg-dev/doc/HDG-ORDERING-API.md`. MFEM has no
`LineariseThenCondense`: an `Operator` on the trace alone has nowhere to keep
NPC's fields, which are Newton state.

**`solution` is the NPC unknown, block for block**: a three-block
`{ flux, potential, trace }` `BlockVector` on a four-entry `blockOffsets`, with
`darcyFlux`, `potentialGf` and `traceGf` all `MakeRef`'d into it. So the fields
are in place when the iteration returns, and `RecoverFEMSolution()` is off the
Newton path.

### What NPC bought, measured

**`GetNumLocalNLIterations()` is exactly zero**, which is the acceptance signal
that this is NPC and not a condensation wearing the name.
`SolverContract::theOrderingNeverIteratesInsideAnElement` asserts it on
Example 5, beside the L2 against the exact solution.

**AN NPC ITERATION IS THREE TO FOUR TIMES CHEAPER THAN A CONDENSATION ONE**,
having no element-local non-linear solve: 4.3× and 3.7× on wall clock at the
same or fewer iterations, on two cases where both orderings converge and agree.
So the honest currency for comparing orderings is seconds, not iteration
counts.

**The bordered Newton is simpler and stronger, and this is the real prize.**
With `ψ` an unknown rather than a function of the trace, two of the three
bordered quantities are not finite differences, and there is no frozen-seed
apparatus — `formSystem()` is not re-called per accepted step, because there is
no element-local non-linear solve whose initial guess could go stale. The
constraint is satisfied to machine zero, and `HighBetaConvergence` runs in
3.3 s.

### What NPC costs: coarse meshes

**Undamped Newton under NPC fails on coarse-mesh cases a condensation solves,
and wins on resolved ones.** **The pattern is resolution, not stiffness**: NPC
loses where the mesh is too coarse for the source and wins where it is not —
`k = 2, n = 24` and `k = 3, n = 16` go to NPC. The §4.3 barrier defeats both
orderings at `k = 1` and `k = 2` on `n = 16` without `setInitialGuess()`; with
the ramp seed of *Picard, then Newton*, `k = 2` converges — the guess does the
work there, and the two tables are not to be confused.

**AND WHEN NPC FAILS IT FAILS CHEAPLY.** On that barrier at `k = 1, n = 16`,
both orderings reaching a cap of 60, NPC finds out a factor of 33 sooner. That
is the uniformity upstream's §6 promises, and it holds on an iteration going
nowhere as much as on one that is working — which makes NPC the better thing to
*try first* even on the cases it loses. Upstream's §6 says as much: *"**NPC is
not automatically faster.** Its advantage is uniformity of the local work … not
fewer floating-point operations."*

### MFEM's own test suite reproduces the parity gap

MFEM's own tests over the Darcy and HDG tags, at `meq-integration`
`974871c456`:

```
MKL_NUM_THREADS=1 \
  ./tests/unit/unit_tests "[DarcyForm],[NPC],[HDG],[DarcyHybridization],[NonlinearDarcy]"
```

**72 of 74 test cases pass; 98,434 of 98,436 assertions.** Both failures are in
`tests/unit/fem/test_darcy_npc.cpp`, and both are NPC on a stiff pedestal:

| test | what fails |
|---|---|
| *"A stiff source converges by condensation and by NPC alike"* | the condensation section **passes**, the NPC section **fails** |
| *"NPC solves stiff problems LineariseThenCondense cannot"* | fails outright |

Both at `n = 32`, order 1, `σ² = 0.003`, stalling at **1.1590e-03** after 41
iterations with `local_nl_iters = 0` — so it really is NPC, and the residual
sits at 1e-3 exactly as MEQ's §4.5 does at its own `n = 32`. **The call is
`RunNPC( P, 40, true, GM::Assembled )`, where the `true` is the backtracking
line search** — upstream's recommended globalisation, on, and still failing.
So the gap is not about MEQ's discretisation: it reproduces on a fixture MEQ
did not write. Whether a later upstream commit moves these two tests is not
measured.

### Why it fails, measured — and why a line search does not fix it

**IT IS A PROPERTY OF THE TWO ALGORITHMS, NOT A DEFECT IN EITHER, AND THE
MECHANISM IS MEASURED RATHER THAN ARGUED.**

Both orderings take a bad first step — §4.2 at `k = 1, n = 16` goes 1.14e-01 →
6.25e+00 under NPC and 7.78e+00 → 5.57e+01 under the condensation. The
condensation recovers and reaches its quadratic endgame in 14; NPC wanders
non-monotonically between 1e-2 and 1e+1 for sixty steps and never enters a
basin. Not a stall, not divergence to NaN — undamped Newton outside its basin.

**Where the Newton remainder goes, per block.** At the cold iterate
`x = [0, 0, 2.771]` — flux and potential zero, trace carrying the Dirichlet
datum — one full step gives

**The flux and trace rows of the NPC residual are LINEAR in `(q, ψ, ψ̂)`** — the
flux equation and the flux constraint carry no `F` — so a Newton step annihilates
them *exactly*, to 1e-16 and 1e-13. **All the non-linearity is in the potential
row**, and so is the entire Newton remainder: 8.1e-02 → 6.25e+00. And the
correction is `O(10²)` against a solution where `ψ ~ 0.3`, because at `ψ ≡ 0` the
linearised operator `−∇̄·((1/R)∇̄·) − (∂F/∂ψ)/R` is at its most indefinite — the
pedestal sits at `max|∂F/∂ψ|/λ₁ ≈ 7`.

**What the condensation does instead is nonlinear elimination, and that is a
preconditioner.** Its element-local solves take `(q, ψ)` to the *exact* solution
of each element's non-linear problem at the current trace, so the fields never
take an unphysical linear excursion and the outer residual is a tamer function of
a much smaller unknown. That is a real and well-understood robustness mechanism,
and it is precisely what NPC gives up in exchange for uniform local work.

**A line search on the full residual does not fix it**: measured in MEQ, it
makes every case worse, creeping about 1% a step.
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *A backtracking line search on the full residual*

**What DOES work is fixing WHERE the iterate is rather than how far it steps**,
which is the reactive ladder, and this also explains why: Picard
hands NPC a physically sensible `(q, ψ, ψ̂)` instead of `(0, 0, g_D)`, and the
huge first correction never arises. It is the same observation as the warm-start
one below — **under NPC the fields are state, so what they start at matters**,
and `(0, 0)` is the worst place to start.

**Both failures are cured by the reactive ladder, which is what the driver
runs**, so nothing in production is affected:

and both are cured by refinement as well, which is the standing reading of these
sources: *a difficulty measured at one resolution is not a property of the
problem*.

### There is no cheap discriminator, and the obvious one is ANTI-correlated

**Neither the first step's `‖r₁‖/‖r₀‖` nor `‖r₀‖` predicts failure** — the first
is ANTI-correlated and the second measures the
boundary data — so the ladder stays reactive, and no predictive trigger goes in
without a measurement that separates those fourteen rows.
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Predictive solver selection: the killed detectors*

### Should `PicardThenNewton` simply be the default? No, and cost is the weakest of the three reasons

**No.** It costs 1.4× to 3.1× on everything that already works,
it does not cover the barrier, and — decisively —
it silently changes which discrete solution is reported: MEQ's two NPC routes,
plain and `PicardThenNewton`, reach `max ψ_h` **1.0%** apart on an
under-resolved mesh ([M-26](MEASUREMENTS.md#m-26); no test prints the
comparison on the current Picard map, M-303), and `CondenseThenLinearise` is
not a cheaper rung either. So `Globalisation::None` is the default and the
ladder is reactive.
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *`PicardThenNewton` as the default, and `CondenseThenLinearise` as a cheaper rung*

**A corollary for anyone comparing the two orderings**: do it on a *resolved*
mesh. A disagreement at `k = 2, n = 16` is this, not a defect.
On Example 5 at `n = 8` both converge in 4 steps
and agree to 1e-9 — reachable only because the discretisation there has one
solution.

### KINSOL: the two orderings are exact opposites

Measured over §4.2 at `k = 1, n = 32` and `n = 40`, `k = 2, n = 24`, `k = 3,
n = 32`:

**The wiring is ruled out, and sharply.** Under NPC `KIN_NONE` goes through the
same `ShiftedResidual`, the same `MixedSystemNPCOperator` and the same
`MixedSystemNPCSolver` and reproduces plain Newton's iteration count **exactly** — 9
against 9, 8 against 8 — so the residual, the Jacobian and the sign convention
are all correct and the fault is in the globalisation alone.
`kinsolAgreesWithNewtonWhereBothConverge` picks the strategy that converges
for the ordering under test, which is a sharp adapter check: a line search may
take a different path to the same answer, an undamped KINSOL may not.

**`KIN_LINESEARCH` and MEQ's own backtracking fail on the same cases**, both
driving an `ℓ²` merit over the whole residual — KINSOL's is `½‖fscale·F‖²` with
`fscale = 1`. **This is one finding, not two.** They fail *differently*, though,
and the difference is instructive: KINSOL applies an Armijo sufficient-decrease
condition and so gives up honestly, while the hand-written one has only a
monotone test and creeps instead. See the mechanism in `CLAUDE_DECLINED.md`,
*A backtracking line search on the full residual*.

### The flux is seeded, and it buys a diagnostic and not one iteration

Projecting the guess onto the potential and the trace while leaving the **flux
block at zero** is the obvious thing and is wrong under NPC, where `q` is an
unknown: the guessed state is then inconsistent in exactly the row that couples
them, and `‖r₀‖` goes **up** with a good guess — at `k = 3`, cold 1.771e-01
against warm 2.638e-01. A guess for `ψ` says nothing about `q` without
differentiating it, and a bare `mfem::Coefficient` cannot be differentiated.

`setInitialGuess( mfem::GridFunction const & )` seeds it, and the projection
is **weighted**:

```
( R q_h, v ) = ( ∇̄ψ_g, v )     on each element,   block := −q_h
```

which is the flux row of (8a) itself rather than an approximation of it — so the
seeded state SATISFIES the row instead of merely being near it. Writing
`q = (1/R)∇̄ψ_g` and interpolating at the nodes is the obvious alternative and is
wrong twice: the closed Gauss-Lobatto basis puts nodes ON element boundaries, so
on FB-A's domain some sit at `R = 0` exactly where `1/R` divides one numerical
zero by another; and nodal interpolation is not what the residual asks for.
**The weight `R` removes the singularity rather than guarding it.** `V_h` is
discontinuous so the solve is element-local — one small dense factorisation each.

**AND IT DOES NOT CHANGE THE ITERATE.** The whole residual is **affine in `q`** — the flux row, the
potential row and the trace row are all linear in it, and `F` depends on `ψ`
alone — so an undamped Newton step lands on the *same* point whatever `q` it
started from. Measured on the free-boundary limited tokamak
(`examples/limited-tokamak.toml`), seeded and unseeded: **bit-identical residual
histories from iteration 1 through 17**, seven digits, with only `‖r₀‖` moving.
The warm-start iteration counts are unmoved too — 2 against 4 cold, and
4 / 2 / 2 against 4 / 4 / 4 across adaptive cycles.

What it buys is an **honest initial residual**, which matters because
`‖r₀‖` is what a reader uses to judge whether a guess was any good, and it
matters on the free-boundary path where a guess is part of the problem
statement. It buys no iterations, and it cannot: **the same argument says
seeding the exterior coefficients would buy none either**, the residual being
affine in `a` as well. What decides the branch is `ψ`, `ψ̂`, `ψ_ax`, `ψ_bnd` and
the scale, and nothing else.

**Where `‖r₀‖` still goes up is where the state genuinely cannot satisfy the
row**: on the coupled free-boundary path the exterior coefficients start at zero,
so the datum on `Γ_h` is absent, and no `q` makes the flux row vanish there. The
limited case reads 5.697e-01 unseeded against 7.424e-01 seeded for exactly that
reason. `aWarmStartCutsTheWorkAndNotTheAnswer` asserts strictly fewer iterations
and an unmoved answer, which is the property that survives all of this.

### One more test moved from the stopping rule to the property

`MillerConvergence::diagnosticExactSolutionOnThePolygon` asserts the **drop**,
`‖r₁‖/‖r₀‖ < 1e-8`, on the Solov'ev source, whose `∂F/∂ψ` is zero, so the
system is affine and step one must be exact. **`newtonIterations() <= 1` would
measure the stopping rule.** MFEM stops at `max(rel_tol·‖r₀‖, abs_tol)`, so
whether an exact step is also the *last* step depends on where `‖r₁‖/‖r₀‖` —
round-off over the residual's scale — falls relative to `rel_tol`, and NPC's
residual, being the full system rather than the trace, puts it just over 1e-12:

```
1.466e-02  ->  1.567e-14  ->  2.708e-17
```

Twelve orders in step one, against a target of 1.466e-14 that 1.567e-14 misses by
7%. The sweep meets the drop between 4.8e-13 and 3.1e-11 — the floor *degrades*
with refinement, because `‖r₁‖` sits at round-off while `‖r₀‖` shrinks with the
mesh — against the `O(1)` an inexact step on an affine system would give. Rates
read 1.995 / 2.999 / 3.999.

## Newton, and the obligation it creates

MEQ uses **Newton**. Both papers use Anderson-accelerated Picard. This is a
deliberate departure, and it has a cost that must be respected everywhere a
source term is written.

`refs/HDG-GradShafranov.pdf` §4 states the design MEQ is reversing: the authors
keep `F` as opaque problem data so the solver "relies only on the discretization
of the toroidal operator `Δ*`", and pay for it by iterating on *every* source,
even one linear in `ψ` that could have been folded into the bilinear form.

Newton makes the opposite trade. It puts `∂F/∂ψ` into the operator — a mass term
`−(∂F/∂ψ)/R` on the potential block, carried through hybridization by
`MixedSystemForm::GetGradient`. So:

**Every `Source` must supply `dFdPsi`, and every `Profile` must supply `Prime`.**
A profile that cannot differentiate itself cannot be used. This is why
`src/meq/Profiles.hpp` keeps the Hermite cubic — it gives `f` and `f'` from the
same data — and why `SourceTests.cpp` checks `dFdPsi` against a finite difference
of `F`. That test is not box-ticking; it is what stands between a typo in a
derivative and a Newton iteration that quietly fails to converge quadratically
while still converging.

**And a source whose profiles are functions of NORMALISED flux must be a
`meq::NormalisedSource`, not a `meq::Source`** — because `ψ_ax` is then a
functional of the solution and the Jacobian acquires non-local terms through it,
which `dFdPsi` cannot carry and the finite-difference check on `dFdPsi` cannot
see. That is a whole section of its own, below.

There is independent support for the choice, from the free-boundary literature
rather than the HDG one. CEDRES++ (`refs/CEDRES.pdf`) reports that fixed-point
iterations "usually suffer from very slow convergence or even fail to converge,
which made researchers move towards Newton-type methods", and names **vertically
unstable plasmas** as a case where Picard does not converge at all. Lackner's own
review says the same from the other end: his plain Picard, eq. (3), "will
converge to the physically trivial solution ψ ≡ 0 if admitted by the formulation
of the problem".

Three further things from CEDRES++, all of which bite before free boundary does.

**Differentiate the discrete residual, not the continuous one.** A continuous-
level Newton derivative for the plasma-current term exists (Blum 1989) and
CEDRES++ deliberately does not use it: *"there is no theoretical evidence that
this formula holds also for plasma equilibria with boundaries that contain
X-points. In particular the second term on the right-hand side seems to blow up
if ψ reaches a critical point."* They differentiate the Galerkin form instead.
MEQ gets this right for free, since `MixedSystemForm::GetGradient` differentiates the
assembled operator — but know that the shortcut fails exactly where the physics
is interesting.

**Normalised flux will make the Jacobian non-local.** Their profiles, like
`meq::Profile`, are functions of `ψ_N = (ψ − ψ_ax)/(ψ_bnd − ψ_ax)` on `[0,1]`.
`ψ_ax` and `ψ_bnd` are global functionals of the solution, so `∂F/∂ψ` acquires
terms through them, and those "lead to non-local entries in the stiffness
matrix". Fixed boundary with `ψ = 0` on a known `Γ` does not need the
normalisation and so does not have the problem — but a source driven by
normalised flux whose `dFdPsi` omits those terms is incomplete, **and the
finite-difference test does not catch it**, because `f()` and `dFdPsi()` miss
the same terms.

**`ψ_ax` is an unknown of the non-linear system**, and `HighBetaConvergence`
asserts it. This is the section to read before touching normalised profiles or
free boundary.

`refs/GourdainContour.pdf` §V eq (39) specifies profiles the way equilibrium
codes actually do — `p = Σ aᵢ Ψⁱ`, `F² = F²_ax − (F²_ax − F²_bnd) Σ bᵢ Ψⁱ`, with
`Ψ` the normalised flux — and
`refs/CowleyHighBeta.pdf` / `refs/HsuCowleyHighBeta.pdf` construct high-`β_p`
equilibria of that kind asymptotically. `tests/analytic/HighBetaPoloidal.hpp` is
that source.

**Holding `ψ_ax` fixed makes a normalised profile a different problem**
(`theFixedNormalisationIsADifferentProblem` keeps that as the control), and
closing `ψ_ax ← max ψ` outside the solver meets a pole beside its own fixed
point → **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Fixing `ψ_ax`, or
closing it outside the solver*.

**AT A FIXED `ψ_ax` THIS EQUATION HAS A SECOND SOLUTION THAT IS NOT THE
EQUILIBRIUM**, separate from the normalisation. Measured at `ν = 4`, `A = 1`,
`ψ_ax = 0.42` there is a small positive solution and a large one, 3.0e-3 and
6.2e-1. Only the large one can satisfy `max ψ = ψ_ax`, so the constraint takes
the small branch out of the solution set — **but not out of the iteration's
reach**, and Newton from the Dirichlet datum walks straight onto it. So this
path needs `setInitialGuess()` with a bump of about the right height, and that
is part of the problem statement rather than an optimisation. It is *not* the
trivial-branch trap: unlike every GS-2 §4.2–4.5 source this one does not vanish
at `ψ = 0`, the smallest `|F(R,z,0)|` over the box being 0.2.

### What works: `ψ_ax` inside the residual, as a bordered Newton

`meq::NormalisedSource` is the interface — a `Source` that also has
`setNormalisation()` — and
`GradShafranovSolver::setSource( NormalisedSource &, double )` takes `ψ_ax` as an
unknown. The system Newton closes is

```
R( λ, s ) = 0                     the hybridized trace residual, source normalised by s
G( λ, s ) = s − max ψ_h( λ, s )   = 0
```

with the Jacobian bordered,

```
[  A    c  ]     A = ∂R/∂λ            the existing hybridized Jacobian
[  bᵀ   d  ]     c = ∂R/∂s            dense
                 b = −∂(max ψ_h)/∂λ   sparse
                 d = 1 − ∂(max ψ_h)/∂s
```

**`c` and `b` are the non-local terms**, in exactly the sense CEDRES++ means when
it warns that a normalised profile "leads to non-local entries in the stiffness
matrix": `ψ_ax` is a functional of the whole solution, so a perturbation of the
trace near the magnetic axis moves the source *everywhere*.

**Why it cannot be a rank-one update inside the element blocks**, which is what a
CG code would do. In an `H¹` discretisation `ψ_ax` is one entry of the global
unknown and the Jacobian simply acquires a rank-one term. Hybridization
eliminates flux and potential **element by element**, and a term coupling every
element to the one element holding the axis is precisely what that elimination
cannot represent. The border is where it goes instead — and it costs **one
factorisation and two backsolves**, not a second matrix: solve `A y = R` and
`A z = c`, then `δs = (b·y − G)/(d − b·z)` and `δλ = −y − z δs`.

**`c` is dense and `b` is not, and the asymmetry is structural.** `s` enters
every element's source, so `∂R/∂s` has an entry on every trace dof — one central
difference in a *scalar*, two residual evaluations. `max ψ_h` is one nodal value
of one element, and under hybridization that element's recovered potential
depends only on the trace dofs of its own faces, so `b` has at most `3(k+1)`
entries and the rest are **exactly zero**. Measured, not assumed:
`theAxisSensitivityIsLocalToItsElement` perturbs trace dofs off that element and
`max ψ_h` moves by **0.0000e+00**, against 7.0e-5 for the element's own dofs.

**THE COLUMN `c` IS AVAILABLE IN CLOSED FORM.** `s` reaches the
residual **only through the source**, so `∂R/∂s` is the assembly of `∂F/∂s`, and
that is one line of algebra. With `F = g(Ψ)/σ`, `σ = ψ_ax − ψ_bnd` and
`Ψ = (ψ − ψ_bnd)/σ`:

```
∂F/∂ψ_ax  = −( g′(Ψ)·Ψ + g(Ψ) )/σ²
∂F/∂ψ_bnd =  ( g′(Ψ)·(Ψ − 1) + g(Ψ) )/σ²
```

`g(Ψ) = μ₀r²p′(Ψ) + gg′(Ψ)` is what `f()` already builds, and `g′` is one
`Profile::prime()` of each stored profile — the second derivative level that
exists because the rotating source needed it.
`meq::NormalisedSource::normalisationDerivatives()` is the interface, non-pure
so a source that has not implemented it keeps working, and
`the_normalisation_derivatives_are_analytic` pins it against a
Richardson-extrapolated difference at **1.5e-12 to 5e-12** over four values of
`ψ`, both derivatives.

**WHY IT MATTERS IS THE MOVING SUPPORT AND NOT THE SPEED.** A differenced column
floors the iteration — measured on the half-disc, a coupled solve descends to
about **3e-09 and then sits there** for as many iterations as it is given, which
is the difference's accuracy and not the discretisation's. And with
`ConfineToPlasma` on it is worse than a floor: perturbing `s` **moves the edge**,
so the two evaluations have different supports and the difference straddles a
kink. The closed form returns **exactly zero** outside the plasma, asserted.

**IT IS WIRED IN AND THE SIGN IS CHECKED RATHER THAN ARGUED.**
`GradShafranovSolver::assembleNormalisationColumn()` runs `SourceIntegrator`'s
own quadrature loop over `∂F/∂s`, into the potential block and nowhere else, with
the same `−w F/R` sign — the flux and trace rows carry no `F`.
`setBorderColumn()` keeps the differenced route as a control and
`BorderColumn::Analytic` is the default, falling back silently for a source that
does not supply the derivatives.

**`ψ_ax`'s column is assembled once per Newton step, where the step reads it.**
The step that moves the iterate marks it stale. The next step assembles it after
the stopping test and the budget check, so the converged step does not pay an
element sweep and a face sweep for a column nothing reads. Nothing between the
mark and the assembly moves the iterate, `s`, `ψ_bnd` or the source. Under a
reaction-following `τ` the column's face part, `addReactionFaceColumns()`, reads
the face term's table. The profile's `border assembly` leg times and counts a
nested assembly (the face columns inside a column) once, at the outermost call.
→ **[M-628](MEASUREMENTS.md#m-628)**.

**WHAT IT BUYS, MEASURED BOTH WAYS ON ONE PROBLEM.**
`theAnalyticColumnAgreesWithTheDifferencedOne` reads `ψ_ax` and `ψ_bnd` agreeing
to **ten digits** between the two routes — which is what says the sign and the
block are right — and a final residual of **5.70e-16 against 1.69e-13**, a factor
of **296**: the assembled column has no difference floor.
`HighBetaConvergence` is **bit identical** under either route.

**AND IT IS NOT A UNIVERSAL SPEED-UP.** On the `( N + 1 )` coupled system with a
non-linear source the two routes are indistinguishable — 4 Newton steps each,
the same residual to every digit. The assembled column earns its place where the
*difference* is poor: a stiff border, and structurally wherever a moving support
makes the two evaluations straddle the plasma edge.

**AND THE WRAPPER MUST FORWARD IT, WHICH IS THE SAME TRAP AS
`setPlasmaSupport`'s.** `CoilAugmentedNormalisedSource` overrides
`normalisationDerivatives()` to delegate — the coil term is amperes and
contributes exactly zero to either derivative — because the base's default
returns `false`, so without the override **every run carrying a `[[coils]]`
block falls back to a differenced column** and nothing says so.

**AND THE AXIS POSITION NEEDS NO DERIVATIVE, WHICH IS A THEOREM AND NOT A
SHORTCUT — AND IT IS WHAT MAKES THE LOCATED AXIS AFFORDABLE.** `ψ_ax` is a
*stationary* value, so if the axis position moves with
the solution the chain rule gives `dψ/dλ = ∂ψ/∂λ + ∇ψ·∂(R*,z*)/∂λ` and
**`∇ψ = 0` at an interior extremum**. The second term vanishes identically, so
the largest *nodal* value loses nothing the Jacobian would have used — the
envelope theorem. **It does not extend to an X-point**, where the constraint is `q = 0`
rather than a stationary value and the corner block is `∇q` — written in closed
form and exact, since Newton differentiates the discrete `q_h`; see
`CLAUDE_FB.md`, *XP-3*.

**ON THE DISCRETE FIELDS THE SAME THEOREM HOLDS ONLY TO `O(h^k)`.** With `ψ_ax` constrained at the LOCATED axis,
`G = ψ_ax − ψ_h( x* )` and `x*` moves with the solution. `∇̄ψ = R q` makes the
position term vanish for the continuous fields, but `R q_h − ∇̄ψ_h` is the
local lifting of the trace jump, so `∇ψ_h( x* )` is `O(h^k)` and the row
carries an envelope half on the axis element's flux dofs,
`w = ( ∇q_h )^{−T} ∇ψ_h`, `0.03` to `0.16%` of the row (M-120).
`AxisRow::Adaptive` adds it once a full step has cut the merit tenfold; without
it the constraint converges linearly (→ **[M-410](MEASUREMENTS.md#m-410)**).
The value half is the potential shape functions of `x*`'s element at `x*`:
`( k+1 )( k+2 )/2` entries, exact, one element; `−e_j` is the special case
where `x*` lands on a node.

**The border differentiates the discrete residual, never the continuous
equation** — the principle CEDRES++ states for the local term. Under NPC, `ψ`
being an unknown, neither half needs the sensitivity of the element-local
eliminations, which `MixedSystemHybridization` does not expose; a differenced border,
where a control takes one, differences the assembled residual.

**`ψ_ax` IS THE FLUX AT THE LOCATED MAGNETIC AXIS, AND THE NODAL MAXIMUM IS THE
CONTROL.** `setAxisConstraint()` chooses; `AxisConstraint::LocatedAxis` is the
default and constrains `ψ_ax` at a zero of `q_h`.

**THE LABEL IS `ψ_h` AT THAT ZERO, AND A NORMALISED SOURCE READS IT.**
`ψ_h` at a point is `k+1`, with a constant that moves with where the point
sits in its element, and every profile in `Ψ` is divided by `ψ_ax`, so that
pointwise error is an error in the source and the whole solution carries
it. On the shipped machines it is what stalls `ψ_ax` and `ψ*` together
under refinement: `fixed-h-circular` at `k = 2` reads 4.88e-07 then
4.17e-07 from level 2 to 3, and on levels 1 to 3 its error is −0.37 to
−0.42 times `(ψ* − ψ_h)` at the label's point
(→ **[M-623](MEASUREMENTS.md#m-623)**).
`setLabelReading( LabelReading::PostProcessed )` reads the label from `ψ*`
by defect correction (ANISOTROPY-PLAN.md, AN-2b), with the correction read
in the element and at the reference coordinates the label is read from,
which may lie a little outside that element. Read in the element that
contains the point instead it corrects a different polynomial, `ψ_h`
jumping `O(h^{k+1})` across the face, and `k = 1` stays stalled. Under it
`ψ_ax` converges at `k+2` on the machines. The driver asks for it with
`[discretisation] LabelReading = "post-processed"`; its default is `ψ_h`
(`TODO`, *The labels from `ψ*` through the driver: what the passes leave
unmeasured*).

**`AxisConstraint::PrescribedPoint` IS `setBoundaryFluxPoint()`'s ROW FOR
`ψ_ax`**, selected by `setAxisFluxPoint( R, z )`: a fixed point, the exact row,
corner 1, no envelope term, no root find. Unlike `LocatedAxis` its row is live
at iteration 0, because it is built from the point located once per solve and
not from `constraintLocated`, which the cold reference clears. It exists for the
mirror, which has no interior extremum (MR-2, `CLAUDE_FLOW.md`). On a tokamak
pinned at the located axis it is the same equation with the position term held
exactly, so it is also the control that isolates the located row's dropped
envelope term: same root, quadratic where `LocatedAxis` is linear.

What follows describes `AxisConstraint::NodalMaximum`, which is what the control
does and is why it is worth having: the largest nodal value differs from the
maximum of the polynomial by `O(h^{k+1})`, both converge to `max ψ`, and the
nodal one is differentiable in a form the border can use directly. *The
measurement* below shows what separates the two definitions in practice.

**A backtracking line search is not optional here.** The full step converges for
the mild profiles and wanders for `ν = 4` at amplitude 10, the augmented residual
reading 2.7e-1, 6.6e-2, 2.0e0, 7.7e-1, 2.5e2, 6.7e4, 7.7e6, 3.8e8 before `ψ_ax`
crosses zero and the source refuses the normalisation. That is not the Jacobian
being wrong — the same Jacobian finishes the milder cases at observed order 2 —
it is the equilibrium being a **mountain-pass solution of a superlinear problem**,
where the linearised operator is indefinite and an undamped step leaves the
basin.

**The printed residual is `‖(R, γG)‖` with `γ` frozen at `‖c‖` from the first
iterate.** `G` is a flux and `R` is a trace residual, so the two cannot simply be
concatenated; `‖c‖` is the factor that converts a perturbation of `ψ_ax` into the
units `R` is measured in. Freezing it keeps the history a comparison of like with
like — a `γ` recomputed each step would put the Jacobian's own variation into the
convergence history and manufacture orders out of it. The **control** path gets
the same `γ`, computed the same way, or the two histories would not be
comparable.

### The located axis on the continuous pair: built, measured, and not the default

**THE DEFECT.** `q_h` jumps across faces, so where the axis sits near one
each neighbouring element's polynomial has a root of its own and each is an
axis: the constraint closes on either, and in single `QDrivenConsistency`'s
limited box lands on `ψ_ax` 0.19985 or 0.20044 by the warm start
(→ **[M-414](MEASUREMENTS.md#m-414)**).

**WHAT `setContinuousAxis()` DOES.** The axis is the root of `q̃_h + q_c` and
`ψ_ax = ψ̃_h( x* ) + ψ_c( x* )`, `( ψ̃_h, q̃_h )` the moment interpolant of the
solve's own fields, `meq::StateInterpolant`: `ψ̃_h` in `H¹` of degree `k+1`
from `ψ_h`'s vertex means, `ψ̂`'s `P_{k−1}` moments on interior edges, `ψ_h`'s
own trace on boundary ones and its cell moments; `q̃_h` in `[H¹]²` of degree
`k` from `q_h = −`(the flux block). Its stages are `ContinuousInterpolant`'s
with every input an index of the unknown, so they read an iterate where it
lies. Both converge at `k+1` (`ContinuousFieldConvergence`'s
`theSolvesOwnPairKeepsItsSourcesOrder`). The search is unchanged and reads an
element-wise copy of `−q̃_h` into the solve's own flux space, which is exact,
so the device route, the conductor table and filter, the warm start and the
score carry over; on the pair a root outside its element is a root of that
element's extension and not of `q̃_h`, so the score takes clean roots first.
The row is the derivative of `G` with both halves functionals of the pair at
`x*`, pulled back onto the unknown through the interpolant's transpose
(`StateInterpolant::pullBack()`); it spans the axis element's vertex
neighbours' potential dofs, its edges' trace dofs and their flux dofs, and a
central difference of the constraint meets it to 1.0e-10
(`InnerSolveStall`'s `theAxisRowIsTheDerivativeOfItsConstraint`).
`linearise()` re-roots `q̃_h + q_c` from the solve's axis by Newton across
faces and takes the same row, conductors included; `meq::solvedAxis()`, the
driver's check and the q-driven tangent's ray origin read the same root. The
apply, the copy and the point's gather are `LinearBlocks` on the device; the
pull-back is host arithmetic over one point's support.

**WHY THE SOLVE'S OWN FIELDS AND NOT `ψ*`, `q*`.** The extraction's pair is
`ContinuousInterpolant` of `Reconstruct()`'s fields, which under a Device runs
on upstream's batched route. Per axis evaluation it still costs 80 to 160 times
the solve's pair on the card and 400 to 800 on the host, and the row would need
the reconstruction's transpose, which upstream exposes only as a global
forward map: one reconstruction per entry of a 132-entry row, 3.4 s on the
card at 2048 elements (→ **[M-419](MEASUREMENTS.md#m-419)**). The
extraction's pair is the more nearly stationary at its own root, `|∇ψ̃*|` 40 to
75 times smaller than `|∇ψ̃_h|`, and `ψ̃_h( x* )` sits 1.2e-3 above both `ψ̃*`
and `ψ_h` at their roots on `InnerSolveStall`'s box: an element-local
reconstruction operator from upstream would make that pair affordable.

**IT IS SINGLE-VALUED.** One `gg′` on the limited box solved from five starts
reaches one `ψ_ax`, and `QDrivenConsistency`'s limited box closes in single
where the `q_h` root exits 2 (→ **[M-416](MEASUREMENTS.md#m-416)**).

**THE ENVELOPE HALF IS NOT SMALL THERE, SO IT IS IN THE ROW FROM THE FIRST
LOCATED STEP.** `∇ψ̃_h` at a root of `q̃_h` reads 7% of the row on
`InnerSolveStall`'s box, against `0.03`–`0.16%` for `ψ_h` at a root of `q_h`:
`ψ̃_h` and `q̃_h` are consistent only weakly, as `ψ_h` and `q_h` are, and the
interpolant's gradient carries more of it. Under `AxisRow::Adaptive`'s late
engagement `XPointBorder`'s three converging solves do not converge; with the
half from the first located step they do (→ **[M-417](MEASUREMENTS.md#m-417)**).

**AND IT IS NOT THE DEFAULT, BECAUSE THE BORDERED NEWTON FAILS ON IT WHERE
THE `q_h` ROOT CLOSES.** The suite run on it reads new reds, among them the
very limited box it is for, in double (→ **[M-417](MEASUREMENTS.md#m-417)**).
Its row meets a central difference, its interpolant keeps its rates, and the
envelope's early engagement repairs `XPointBorder` and not the rest; what is
measured is that the discrete problem is a different one: on `InnerSolveStall`'s box
`ψ_ax` moves 2.5 times faster with the innermost knot than on `q_h`'s root,
and the warm continuation that reaches the knot at `× 1.003` on `q_h` folds
before it. `PrescribedAxisPoint`'s premise, that a pin at the located axis is
the same equation, does not hold of it, since the pin reads `ψ_h`. The 43
examples' `ψ_ax` under it are **[M-418](MEASUREMENTS.md#m-418)**. `TODO`,
*The axis on the continuous pair*, says what is open.

### The measurement, and the control that makes it mean something

`k = 2`, `n = 8`, converged `ψ_ax` against the dimensional estimate
`√(νA/λ₁)`:

**UNDER `AxisConstraint::LocatedAxis` THE `ν = 4` ROWS READ 9% ABOVE THE
NODAL-MAXIMUM CONTROL'S.** The `ν = 2` rows agree with the control to six
figures; the `ν = 4` ones read 3.068708e-01 against 2.834510e-01, in 10/9/8
iterations against 8/11/10. The constraint's own residual is
`normalisationResidual()`, which the test asserts directly.

**AND WHY `ν = 4` DIFFERS IS THE CLEAREST DEMONSTRATION OF WHAT THE NODAL
MAXIMUM GETS WRONG.** `sweep()` on the converged `ν = 4, n = 8` field finds
**exactly one** maximum, at `( 1.1112, −0.0083 )` with `|q| = 2.8e-14`,
carrying `ψ = 3.068708e-01`. The largest NODAL value is **3.348506e-01 at
`( 1.1500, 0.0000 )` — 9% ABOVE the field's only magnetic axis** — because
`ψ_h` is discontinuous and that node sits on an element boundary where one
element's polynomial overshoots. **The nodal constraint pins `ψ_ax` to an
overshoot.** The gap converges away: 7.63e-02 → 1.94e-03 → 7.63e-04 at
`n = 8, 16, 32`.

**AND THE LOCATED VALUE IS NOT MORE ACCURATE ON A COARSE MESH, WHICH IS WORTH
SAYING BECAUSE IT WOULD BE THE COMFORTABLE CLAIM.** The `n = 32` answer is about
2.841e-01, and at `n = 8` the located reading (3.069e-01) is *further* from it
than the nodal one (2.835e-01) — the overshoot compensates. **The argument for
the definition is meaning, not accuracy.**

At `ν = 2` the source is linear in `ψ` and the problem is a linear eigenvalue
problem, which is why `ψ_ax` is converged in the mesh to six figures between
`n = 8` and `n = 16`. At `ν = 4` it is genuinely non-linear and under-resolved at
`n = 8`, which is what the paragraph above measures.

**`Normalisation::Decoupled` is the control, and it is what a test of this can
actually assert on.** It is the same solver, mesh, guess, line search and
stopping rule with exactly three quantities zeroed — `c`, `b` and `d − 1` — so
the step in `ψ_ax` reduces to `ψ_ax ← max ψ_h` and the trace step is a Newton
step that does not know `ψ_ax` is about to move. That is `ψ_ax` outside the
residual, done as favourably as possible. Measured at `ν = 2`, `A = 1`:

**It does not converge slowly. It does not move.** It is the test that can
*see* the missing terms, and it is needed for the reason recorded under *A wrong Jacobian is invisible to
a convergence table*: `SourceTests`' finite-difference check on `dFdPsi`
structurally cannot see this one, because `f()` and `dFdPsi()` are both evaluated
at whatever normalisation is set and agree with each other however wrong it is.

### The trap that cost the most, and it is in MFEM's local solves

**`MixedSystemHybridization` captures the element-local Newton's initial guess at
`FormLinearSystem()` time and keeps it for the life of the reduced system.**
`EliminateVDofsInRHS` copies the flux and potential blocks into `darcy_u` and
`darcy_p`, and every local solve in every subsequent residual evaluation,
gradient and recovery starts there — however far the trace has since travelled.
`ComputeSolution()` does **not** use the output vector as a guess, so seeding
that is inert.

**Under NPC there is no element-local non-linear solve, so MEQ's solve does not
meet this** (`GetNumLocalNLIterations()` is zero). Any route that does run
local non-linear solves — a condensation — meets it as a performance problem on
an ordinary Newton path and a **correctness** problem wherever it differences
the residual. Measured on a condensation at `ν = 4`, amplitude 10, `n = 16`,
`k = 2`: 40,000 to 60,000 element-local iterations per outer step, most of them
hitting the cap of 100 — and a local solve that runs out of iterations returns
whatever it reached, which is not a function of anything. Differencing `ψ_ax`
by 9e-6 then moves `max ψ_h` from 0.8961 to **2.04**, and on the next step to
**3.84**; the corner of the border reads 1.6e5 where it should read about 1, the
step in `ψ_ax` collapses to 1e-8 against a constraint residual of 3e-3, and the
iteration stalls — looking exactly like a singular border and being nothing of
the kind. Re-forming the system from the recovered state once per accepted step
(`formSystem()`) keeps every local solve within an iteration or two of its
answer, so it converges, is continuous in `ψ_ax`, and the difference is a
derivative.

**Anything that differentiates a hybridized residual by differencing it
through local non-linear solves will hit this.** It is the reason a
solver-level finite difference is not simply "one more residual evaluation".

### The production normalised source, and what a working Newton looks like

`meq::NormalisedMHDSource` is the production source built on two `meq::Profile`s
in normalised flux. **It is wired**: `makeNormalisedSource` serves it as well as
the rotating source, so `[source] Type = "mhd"` with `Normalised = true` reaches
the bordered Newton. `makeSource` **throws** on a normalised configuration rather than
returning one, since a `NormalisedSource` is-a `Source` and the plain path would
converge with `ψ_ax` frozen at the guess.

**What working Newton looks like.** CEDRES++ Table 2, on 577k unknowns: relative
residual `2.7e0 → 9.2e-2 → 1.8e-3 → 5.3e-6 → 3.9e-12` in five iterations. That is
the shape stage 4 should produce. A run that grinds down linearly means the
Jacobian disagrees with the residual.

MEQ's own, measured at `k = 3`, `h = 0.1`, 832 trace dofs:

```
   it            ||r||    ||r||/||r_0||    order
    0     1.121994e+01     1.000000e+00        -
    1     4.085930e-02     3.641669e-03        -
    2     5.744224e-04     5.119658e-05    0.759
    3     1.411243e-07     1.257800e-08    1.949
    4     4.142741e-14     3.692303e-15    1.810
```

### The Solov'ev coefficients, and how they are checked

`Soloviev.hpp`'s `nstx()` does **not** use the coefficients printed in
`refs/HDG-GradShafranov-Adaptive.pdf` eq. (22c); `nstxAsPublished()` keeps those,
and the fixture's header records why. Two errors stand between the printed set
and a correct one.

**The published set satisfies none of Cerfon & Freidberg's twelve
constraints.** `refs/CerfonFreidberg.pdf` §IX eq. (28) gives them for an up-down
asymmetric single null. At the four points where `ψ` must vanish the printed
coefficients give `−7.5e-3`, `+3.9e-4`, `+2.9e-2`, `−9.8e-3` — the third being
11% of the axis flux.

**And `α` is not `δ`.** Eq. (11)'s `N₁ = −(1+α)²/(εκ²)` and
`N₂ = (1−α)²/(εκ²)` mean `α` itself, which for `δ = 0.35` is
`arcsin(0.35) = 0.3576`; substituting `sin α = δ` gets two of three conditions
wrong. `N₃ = −κ/(ε cos²α)` is immune, since `cos²α = 1 − δ²` either way.
Differentiating C&F's model surface eq. (9) directly at `τ = 0, π, π/2` gives
`N₁ = −0.5907049043`, `N₂ = +0.1322804125`, `N₃ = −2.9220542041`, each matching
the `α` form exactly and the `δ` form by 1.1% and 2.4% at the two equatorial
points.

**Checking a solve against the formula it used cannot detect a misread
formula.** A re-solve verified against its own `N` passes whatever `N` it
misread. Only an independent quantity catches that — here the curvature of the
surface the coefficients are supposed to reproduce, which the set in `nstx()`
matches to 2e-11, 3e-10 and 2e-12.

**How they are checked.** `tests/convergence/SolovievGeometryConvergence.cpp`
evaluates all of C&F's conditions on every set in the fixture, and
`nstxUsesTheCorrectAlpha` checks both readings of `α` side by side so a silent
revert fails rather than passing both ways.

The reason this needed a dedicated test at all: every `ψ_i` is `Δ*`-harmonic, so
**any** coefficients leave `F`, `Δ*ψ` and every convergence rate exact. Nothing
else in the suite can see a wrong one. The absolute-error ceilings move, which is
why they are recorded beside each `checkOrder()` call with the value they were
set from.

`ExtensionConvergence` still takes `Γ` to be the interior surface `ψ = −0.03`
rather than `ψ = 0`: with correct coefficients `ψ = 0` *is* the separatrix, which
passes through an X-point — a **corner** of `Γ`, where both transfer-path
families give out and the Cockburn–Solano analysis does not reach.

**A tooling warning.** `pdftotext` silently drops this paper's minus signs, and
an `ε` in another. **Read the rendered page.**

**AND ON `refs/CEDRES.pdf` IT DOES SOMETHING DIFFERENT AND MORE DANGEROUS: IT
DROPS RADICALS AND DISPLACES EXPONENTS.** Checked against the page rendered at
900 dpi, on the kernel of their boundary form (3.5):

| quantity | the page | `pdftotext -layout` |
|---|---|---|
| `M`'s denominator | `2π(r₁r₂)^{3/2}` | `2π(r1 r2 ) 2`, with the `3` on the **next line** |
| `k` | `k = √( 4r_j r_k / ((r_j+r_k)² + (z_j−z_k)²) )` | **the `√` is absent entirely** |
| `δ_±` | `√( r₁² + (ρ_Γ ± z₁)² )` | `r12 + (ρΓ ± z1 )2` — **no `√`** |
| (3.1)'s weights | `∫ψ²r`, `∫(∇ψ)² R^{−1}` | exponents displaced to the line above |

The minus signs come through correctly there, which is the point: **the
failure mode is the tool's and it is not the same failure twice.** Two of those
four are silently fatal. Losing the radical on `k` turns the **modulus** into
the **parameter** — `E(k)` against `E(k²)`, which is the classic elliptic-integral
error and converges to a wrong answer rather than failing; and `(r₁r₂)^{3/2}`
read as `(r₁r₂)²` or `(r₁r₂)^{1/2}` changes the weight `dΓ/R` the whole
exterior separation turns on (`docs/free_boundary.rst`, *The exterior on a
semicircle*). **Render the page for any equation
carrying a radical, a fractional exponent or a weight**, which in this subject
is most of them.

### The derivative of the discrete solution, and a retained linearisation

`δx = −J⁻¹ ∂R/∂p` at a converged state is the derivative of the **discrete**
solution in anything `F` reads. `assembleSourceDerivative()` is `∂R/∂p` from a
pointwise `∂F/∂p`; `solveTangent()` solves it unbordered with a fresh
factorisation; `linearise()` keeps one, with `ψ_ax`'s border when the source
is normalised, and `solveLinearised()`, `linearisedTangent()` and
`linearisedInverseNorm()` reuse it.

* **Discretise, then differentiate, converges.** The tangent reaches `k + 1`
  in `ψ` and `q` and `k + 2` in `ψ*`, at `ψ`'s own error, on a closed form
  that reads its parameter inside the non-linearity
  (→ **[M-373](MEASUREMENTS.md#m-373)**). Bordered, `dψ_ax` converges too,
  and the tangent is a Richardson difference of two round-off solves to
  4.7e-12 (→ **[M-375](MEASUREMENTS.md#m-375)**).
* **The Dirichlet datum is lifted, not handed to the solve.** Newton's step is
  zero on the essential trace dofs, so a right-hand side there is discarded;
  `J v_b = R(x + v_b) − R(x)` exactly, since `R` is affine in the trace.
* **The row is the constraint's exact derivative.** Under `LocatedAxis` it
  carries the position term `(∇G)^{−T}∇ψ_h` on the flux dofs at the axis,
  which the Newton's own row may drop. It is second order where `∇ψ_h ≈ 0`,
  so only the Richardson check sees it.
* **A retained linearisation shares the hybridization's element-local
  blocks**, so any residual, gradient or solve on the same solver overwrites
  it — the local-solve trap above and CLAUDE.md's "no residual evaluation between
  `NPCGradient()` and its solves". Every one bumps a generation and a stale
  linearisation is **refused**. A caller that keeps solving keeps its
  linearisation on a solver of its own.
* **The tangent is refined, as Newton's iterate is.** One back-solve through
  `J` carries `eps κ(J_h) ~ eps/h²`, which in single is 1.6e-04 at `k = 3`
  where `ψ_h` is at 4e-08.
  `solveLinearised()` corrects against `r = b − J dx` with `J` **applied** —
  the residual with every non-linear term held out (the source, a following
  `τ` above its floor), differenced, plus those terms' derivatives — and
  one pass brings the tangent to the solution's own accuracy; double does not
  move (→ **[M-378](MEASUREMENTS.md#m-378)**). **Held out, not evaluated at the
  moved state and subtracted**: there a Boltzmann factor makes them any size,
  and their rounding becomes the operator (→ **[M-582](MEASUREMENTS.md#m-582)**).
  A residual evaluated on the retained operator between back-solves leaves its
  factorisation intact.
* **Near a fold the error grows as `1/σ`** (→ **[M-374](MEASUREMENTS.md#m-374)**),
  and `linearisedInverseNorm()` tracks it as `C/δ` from the factorisation the
  tangent already has (→ **[M-376](MEASUREMENTS.md#m-376)**). It is the least
  eigenvalue's modulus in the residual's scaling: read it as a ratio.
* **Refused**: every border but `ψ_ax`'s — `ψ_bnd`, a prescribed current, the
  X-point, the exterior coupling, an inverse solve, the bordered gauge — and a
  reaction-following `τ` or an anisotropy.

### A wrong Jacobian is invisible to a convergence table

The single most useful thing measured in stage 4, and the justification for
asserting on Newton's *order* rather than merely on the rates.

Perturbing `∂F/∂ψ` by **+5%** and re-running the whole Example 5 study leaves
**every error and every convergence rate unchanged to six significant figures**.
The discretisation is untouched, because Newton converges to the same discrete
solution whatever Jacobian carried it there. What changes is only the path:
observed order drops to exactly `1.000`, and it takes 10 iterations instead of 4.
At +50% Newton diverges to NaN; drop the Jacobian mass term entirely and McCarthy
takes 87 iterations instead of 1, at a constant contraction of 0.7711 per step,
with the errors again unchanged.

So a rate table cannot see a Jacobian error at all. Three things can, and all
three are in the suite: the finite-difference check on the assembled Jacobian
(4e-11 relative, at the `O(step²)` floor), the assertion on observed Newton
order, and the McCarthy rung, whose affine source must finish in exactly one
step.

**A run sees it too: the bordered solve reports its LINEAR TAIL**
(`GradShafranovSolver::linearTail()`, `meq::linearTail()`): the full Newton
steps at its end whose observed order is at most 1.5 — `quadraticTail()`'s
line — with the step that ends the solve and a round-off floor skipped. The
driver warns on stderr where the tail took more steps than a quadratic one
from its first step would, and writes `newton_linear_tail`; the Python
snapshot carries `linear_tail`. A **crawl** is the other stall, a step the
line search damps below 1/64 (`longestCrawl()`), and neither sees the other:
GF1's first Solve at `Tau = 5` ends in fifteen whole steps at 0.21 a step
with no crawl. Nothing refuses a solve on either; whether a linear tail
should is the user's call. `BorderDiagnostics` holds a halved `∂F/∂ψ` to a
linear tail and the exact Jacobian to none.

### Why MEQ's Newton struggles where other Newton solvers do not

**THREE OF THE FOUR "STIFF" SOURCES ARE MERELY UNDER-RESOLVED.** Raw Newton,
undamped, cold start, over `n = 16, 24, 32, 48`: **§4.2, §4.3 and §4.5 are
ordinary problems on a resolved mesh** — 7 to 17 iterations — and both
refinement paths cure them independently: `h`-refinement takes §4.2 at `k = 1`
from 42 to 9, and `p`-refinement takes `n = 16` from 42 to 10 without touching
the mesh. `k = 3, n = 48` on the pedestal takes **7**. A benchmark run at a
single under-resolved point, such as `k = 1, h = 0.05`, says nothing about the
problem.

**Element-local non-linear solves are not the cause, and an ordering does not
fix a stiff source.** NPC has **no element-local non-linear iteration at all**
(`GetNumLocalNLIterations() == 0`) and loses on precisely the under-resolved
cases; what it buys is uniform local work and 3.7×–4.3× of wall clock, not
robustness (*The NPC port*). Do not reason from the structure of an ordering to
its robustness.

**§4.4 is the exception and is genuinely unsolved.** It fails at *every* order
and every mesh tried, including `k = 3, n = 48`. Refinement does nothing, and
neither does Picard.

**And the reason is measured, not guessed: the Jacobian's reaction term sweeps
past ~26 eigenvalues of the operator it is added to.** `∂F/∂ψ` for eq. (26)
ranges over `[−579.5, +565.7]`, against a first Dirichlet eigenvalue of
`λ₁ = π²(1/w² + 1/h²) = 22.3` on the benchmark box. The linearised operator
`−∇̄·((1/R)∇̄·) − (∂F/∂ψ)/R` is therefore strongly indefinite, and the continuous
problem is **multi-valued**. The driver is the `c₃(1 − e₂)cos(c₄ψ)` term at
`c₃ = −18`, `c₄ = 10π` — the very feature that empties the core of current —
whose derivative carries `c₃c₄ ≈ 566`.

That is why refinement is powerless: there is no discretisation error to remove.
The pedestal itself sits at 7 times `λ₁` and converges, so exceeding `λ₁` is not
by itself fatal; 26 is. **§4.4 is not the trivial-branch problem**: `F(R, 0) = 0`
is true and the trivial branch is real — see *Traps in the solve* below — but
runs on non-homogeneous ramp data, which keeps `ψ` away from zero, fail anyway.
Do not file §4.4 under stiffness.

**§4.4 does have a solution, and continuation reaches it.** Adaptive
continuation in the added term's amplitude — halve the step on failure, grow it
by 1.3 on success — walks `c₃` from 0 to −18 at `k = 2, n = 32` in **9 solves
with 2 retreats**, the last taking 8 Newton iterations. Uniform steps do not do
it (ten of them stall at `c₃ = −10.8`), so the step control is the point, and
there is **no limit point on the branch** — the step never has to fall below
1e-3, it simply has to shrink over the last sixth.

**THIS MUST NOT GO INTO THE DRIVER, AND THE REASON IS NOT TASTE.** What is
ramped is `c₃`, a constructor argument of the `CurrentHole` *test fixture*. The
`Source` interface exposes `f( R, z, ψ )` and `dFdPsi( R, z, ψ )` and nothing
else — **there is no amplitude parameter in it and no way to recover one from a
black-box `F`**. The continuation is unavailable to a driver on principle, not
merely inadvisable. The black-box analogue, `F_λ = λF`, *is* expressible but is
**untested and a different homotopy**: at `λ = 0` it degenerates to the harmonic
problem, where the path above starts from the converged *pedestal*.

**And it cannot be predicted that continuation is needed.** `max|∂F/∂ψ|/λ₁` is
computable black-box, `dFdPsi` being mandatory — but the pedestal converges at 7
and the hole fails at 26 (two points, no threshold), and the ratio needs the
range of `ψ`, which is not known before solving. A detector calibrated on that
would be fitting noise. **The driver gets a reactive ladder, never a predictive
one**; see also *There is no cheap discriminator*. If continuation is ever
wanted generally the prerequisite is a `Source` that can parameterise itself,
which is an interface change to argue on its own merits.

So the remedy for a production run is **resolution** — the adaptive loop rather
than a globalisation. What globalisation buys is the **coarse start** an
adaptive loop necessarily begins from, which is exactly where raw Newton fails.

**A measurement technique worth reusing: cross-linearisation residuals.**
Evaluate the reduced residual twice at one state, relinearising *at a different
state* in between. An operator whose local problems are solved to convergence
reads exactly 0.000e+00; any nonzero answer says the operator carries hidden
state and no Newton can converge on it.

**Anderson-accelerated Picard keeps every local problem linear, and is a
bridge.** `Globalisation::AndersonPicard` is `KINSolver(KIN_FP)` over the fixed
point `ψ^{k+1} = G(ψ^k)`, where `G` freezes `F` at the previous iterate and does
one linear solve — the papers' own method. **`G` is evaluated as a correction
on Newton's own NPC residual**, with the reaction left out of the Jacobian
(`FieldLinearisation::Picard`), not by solving the condensed system for the
whole field: the two are the same map in exact arithmetic, but the second puts
the whole field through the element-local eliminations every step and parks the
fixed point about a thousand `eps` from Newton's root, in either format — one
step of it at Newton's converged answer moves `ψ` by 4.4e-05 against 0.3 in
single, and Anderson-Picard's `max ψ` then misses Newton's by 1.6e-05 to
3.1e-05. As a correction its floor is Newton's, so `picardTolerance()` is
`newtonTolerance()` (`solveByPicard()` carries the measurement). On §4.2 at
`k = 1, h = 0.05`:

| method | outcome |
|---|---|
| Newton | fails at a cap of 60; 226 iterations at a cap of 500 |
| Picard, undamped | stalls |
| Picard, `ω = 0.5` | 248 iterations |
| **Anderson, depth 1, undamped** | **162 iterations** |
| Anderson, depth 2 and above | fails |

**The Newton row is read on the current Picard map and Newton**:
`PedestalConvergence`'s `pedestalConvergenceIsAResolutionThreshold` prints
`FAILED 60` at `k = 1, n = 16` in double and in single, and at a cap of 500
Newton wanders between this mesh's two discrete roots for 226 steps in double
([M-303](MEASUREMENTS.md#m-303)). Anderson depth 1's 162 is
`andersonPicardReachesTheSameSolutionAsNewton`'s own record on the current map.
**No test prints the two plain-Picard rows or the depth-2 row on the current
map** (open). On the resolved meshes the same case prints Newton 9, 9, 9 against
Anderson 240, 48, 34 at `n = 32`, 48, 64 in double, and 8, 9, 8 against 112,
31, 17 in single.

**Two defaults are set from measurement rather than from the papers.** Plain
Picard *needs* damping and Anderson does not — so `setPicardDamping` defaults to
1.0, which is right for one path and wrong for the other. And **HDG-GS-1's
`m = 2` fails here** where `m = 1` converges, so `setAndersonDepth` defaults to
1; whether that is this fixed point's conditioning or KINSOL's implementation is
not established, and raising it expecting the papers' behaviour will not work.

It is a **robustness route, not a faster one**: 162 iterations on a mesh where
Newton does not converge in 60, and 34 to 240 against Newton's 9 on the
resolved ones, each one a full linear solve.
`andersonPicardReachesTheSameSolutionAsNewton` pins that both reach the same
discrete solution — `ψ` agreeing to seven figures — which is what makes it an
alternative rather than a different problem.

### Picard, then Newton — the route for a coarse mesh

**This is what reaches the hard cases without refining them, and it is
`Globalisation::PicardThenNewton`.**
Anderson-accelerated Picard walks the iterate into Newton's basin; plain Newton
takes it from there and supplies the quadratic endgame Picard structurally cannot.
With `setInitialGuess()` seeding the ramp, three of the four hard cases are
reachable on a coarse mesh. §4.3 at `k = 1, h = 0.05` is the one to quote:
plain Newton fails at 60 there, and the handoff finishes in four Newton steps,
`8.3e-01 → 1.5e-03 → 1.0e-04 → 7.4e-07 → 3.7e-11`, agreeing with Picard's own
answer to **4.7e-10**. That agreement is what makes it a handoff rather than a
change of problem, and `picardThenNewtonRecoversQuadraticOrder` asserts it.

**Be precise about what this is worth, because refinement reaches the same three
cases.** Raw Newton solves §4.2, §4.3 and §4.5 perfectly well once resolved — see
the table under *Why MEQ's Newton struggles* — so the handoff is **not** the only
route to them, and it is not the route to prefer when refining is available. What
it is for is the **coarse mesh**: an adaptive run must solve on its initial mesh
before it has an estimator to refine with, and that first solve is exactly the
under-resolved regime where raw Newton fails. That is a real job, and it is a
narrower one than "the route for stiff sources".

**It does not rescue §4.4.** The current hole fails under Picard, under the
handoff, and at every order and mesh up to `k = 3, n = 48`. Its problem is the
continuous one — a reaction term past ~26 eigenvalues and a multi-valued
problem — not the iteration, and continuation in `c₃` is what reaches it.

**Picard's job is not to solve the problem.** §4.5 converges at both orders from
a Picard state that never met its own tolerance, so stage 1 stopping short is an
expected outcome, not an error, and `solveByPicardThenNewton()` swallows that
throw deliberately. This is a globalisation, not a two-solver pipeline.

**Do not replace the tolerance with an iteration budget.** The handoff is *not
monotone* in Picard effort — on §4.5 at `k = 1`, budgets of 400 and 3 converge
while 40 and 10 fail, and on §4.3 at `k = 1` a budget of 3 diverges to `1e4`. A
budget tuned on one mesh will betray you on the next. Picard's own tolerance is
the trigger that works wherever it is reached.

It is not cheap: stage 1 spends 122 to 290 iterations, each a full linear solve.
Reach for it when `Globalisation::None` fails, not before.

**A caution on reading the printed order.** Taking the best observed order over
any triple of a short or non-monotone history manufactures values of 3.2, 3.6 and
9.36 out of runs that are not converging at all. Only a monotone tail supports an
order claim; the 2.02, 2.01 and 1.96 above are those.

**`setGlobalisation()` resets `built` as well as `prepared`**, because
`buildForms()` branches on `usesNonlinearForms()` — which reads
`globalisationChoice` — to decide whether the potential block goes on the
linear or the nonlinear form. `PicardThenNewton` switches globalisation twice
inside one `solve()`, and a live solver switched without the reset reuses the
other path's blocks.

### On SUNDIALS

`mfem::KINSolver` **derives from `mfem::NewtonSolver`** (`linalg/sundials.hpp`)
and is reachable through `setGlobalisation()`; `SetJFNK` and `EnableAndersonAcc`
come with it. SUNDIALS 7.5.0 is built in at `../../sundials/cuda-install`.

**IT IS NOT A DROP-IN, AND THE DIFFERENCE IS SILENT.** `NewtonSolver::Mult(b,x)`
forms `R = oper(x) − b`, while **`KINSolver::Mult` declares its first argument
without a name** and solves `oper(x) = 0`. MEQ's trace right-hand side is not
zero, so handing it straight to KINSOL converges — to the solution of a
different problem. `ShiftedResidual` in `GradShafranov.cpp` is the adapter, and
it reproduces `NewtonSolver`'s residual exactly, which is what makes any
comparison between the two paths mean anything.
`kinsolAgreesWithNewtonWhereBothConverge` would catch it being dropped or its
sign flipped. For how the globalisations behave under NPC see *KINSOL: the two
orderings are exact opposites*.

**Globalising an outer iteration does not globalise inner ones.** A line search
chooses how far to move the *trace*; it cannot make element-local non-linear
problems at that trace well posed, and KINSOL never sees them. NPC has no
element-local non-linear solve, so MEQ does not meet this; a condensation does,
and its cures are damping the **local** solves, continuation, or **Picard on the
outer loop**, which leaves every local problem linear — what both papers do.

**`MFEM_USE_LAPACK` CHANGES ROUNDING, NOT ROBUSTNESS.** MEQ sets
`LPrecType::LU`, both implementations partial-pivot on the same rule, and
`Factor( m, TOL = 0.0 )` is `dgetrf`'s singularity condition exactly, so what
differs is blocked BLAS-3 against unblocked scalar loops — identical
arithmetic, different summation order, `O(1e-16)` — and **the BLAS here is
threaded MKL**, whose reduction order depends on the thread count. On a marginal
mesh that can tip an iteration count (§4.2 at `k = 1, h = 0.05`: 42 with
LAPACK, a failure at 60 without); at `h = 0.0333` both read 23. Do not treat a
marginal mesh's count as reproducible: the coarse mesh's trouble is its several
discrete roots (M-303).

**`MFEM_USE_EXCEPTIONS` is enabled** and does what the driver's exit codes need:
`MFEM_ERROR_THROW` is the default error action and `mfem::ErrorException`
derives from `std::exception`, so **MEQ needs nothing of its own** — a plain
`catch ( std::exception const & )` catches it. §4.4 at `k = 1, n = 16` reports a
failure with a usable iteration count rather than taking the process down with
SIGABRT, so a driver can return exit code 2 rather than dying.

**A caveat worth keeping in view**: the throw unwinds out of the middle of MFEM,
and the objects are left as the throw found them. MEQ's paths construct a fresh
solver per solve and so do not care, but **do not assume a
`GradShafranovSolver` is reusable after a caught `ErrorException`.**

### A coarsest usable mesh belongs to the solver as much as to the benchmark

**`internalLayerSelfConverges`, GS-2 §4.5 at `k = 1`, runs on `{ 48, 96, 192 }`**,
because §4.5's ridge is **about 0.025 wide in space** and `n = 24` gives
`h = 0.0333` — a feature thinner than a cell, where a self-difference measures
the approach to the asymptotic regime and not the rate, the same objection the
fixture ladder makes against starting `k = 2, 3` coarser than 16. Plain NPC
converges at all three points, 12/13/12, at design order. **At `k = 2` it
runs on `{ 32, 64, 128 }` and at `k = 3` on `{ 32, 48, 72 }`**: at `n = 16`
the ridge is half a cell, and the `k = 2` solve there crawls for 33 to 60
Newton steps by PARDISO's threaded bits (M-620) to roots `6e-2` apart; on
these ladders every mesh reaches one root at every thread count, at design
order in double. `k = 3` stops at 72 because single's `q_h` floor grows with
`1/h` and owns the last difference at 128, and skips `n = 40` and 64, where
its cold Newton wanders (`TODO`, the single-precision round, items 6 and 7).

**The coarser points fail in two distinct characters.** At `n = 24` Newton
wanders. At `n = 32` it does not diverge: the residual descends 7.99e-02 →
2.69e-03 in ten steps and then *orbits*, period 4 to a mean relative mismatch of
0.041 against 0.32–0.44 at every other period, eleven orders short of its
target — Newton with a stable periodic orbit.

**NONE OF IT IS THE DISCRETISATION.** Every route that converges reaches the
same discrete solution, agreeing to between 2.9e-11 and 2.3e-09 in L2 at every
mesh from 24 to 192 with **bit-identical** self-differences, so the rate does
not depend on the route. Both failing points are reachable: `PicardThenNewton`
takes 11 Newton steps at `n = 24` and **4** at `n = 32`.

**AND THE BASIN FOLLOWS THE FEATURE, NOT THE DOF COUNT.** Marking on `|∂F/∂ψ|`
at the datum ramp — an a-priori marker using nothing the solve is not given —
and refining that band once from `n = 24` puts the solve inside the basin on
**54%** of uniform `n = 48`'s dofs, with 21% more than the uniform mesh that
fails. The band must be generous: marking at half the peak takes only 102 of
1152 elements and still fails, because the datum is only a proxy for where the
ridge sits. This does not go into the self-convergence study — a rate needs a
uniform `h` — but it is the right move for anyone who needs a coarse solve on a
localised-feature source.

**A "coarsest usable mesh" is a property of the solver as much as of the
benchmark**: re-measure a mesh sequence after any change to the ordering or the
globalisation.

**`pedestalConvergenceIsAResolutionThreshold` ASSERTS THE CURES, AND DOES NOT
SOLVE THE COARSE MESH.** At `k = 1, n = 16` the discrete problem has two roots
and Newton wanders between them, failing at the cap of 60 in both formats
([M-303](MEASUREMENTS.md#m-303)); nothing is entitled to assert that crawl, in
either direction, and it is open in `TODO`. The case asserts the two independent
refinement cures:

That two independent paths both cure it is what identifies the cause as
under-resolution. §4.4 is the control: it fails at every order and mesh tried,
because its trouble is that the problem is multi-valued. The threshold is not
asserted as a cost: "the coarse mesh takes at least twice the steps" would make
a crawl the green state.

**THESE COARSE DISCRETISATIONS CARRY MORE THAN ONE SOLUTION.** `andersonPicardReachesTheSameSolutionAsNewton`
cannot gate one mesh at 1e-6; over a sweep it reads 9.1e-05, 1.2e-13, 3.3e-06
and 4.9e-13 at `n = 16, 24, 32, 48` — round-off on some meshes and 1e-5 on
others, **with no trend in the mesh**. It is not a stopping tolerance:
tightening rtol from 1e-8 to 1e-12 leaves the `n = 16` figures *bit identical*.
Both iterations are fully converged and their fixed points differ. The test
sweeps three meshes and asserts the two things actually entailed — the **best**
agreement is at round-off, which is what says the Picard path solves MEQ's
problem rather than a neighbouring one, and the **worst** is bounded well below
a different problem. A per-mesh gate at 1e-6 is not possible. See
*Should `PicardThenNewton` simply be the default?* for the same phenomenon at
1.0% between two solve routes.

**`NewtonConvergence`'s finite-difference Jacobian check reads 4e-11**, the
`O(step²)` floor, and MEQ keeps its hoisted `GetGradient()` regardless of
whether the library requires it: holding the linearisation fixed across a
difference is the right thing to write, and upstream's own finding is that
re-taking the gradient *after* a difference silently buys extra corrections and
can hide exactly this class of defect.

## Toroidal flow → `CLAUDE_FLOW.md`

`meq::RotatingSource` solves RoPP (136) closed by its (96) and (97), reachable
from a TOML file as `[source] Type = "rotating"`. It is a campaign of its own and
lives in `CLAUDE_FLOW.md`: two species in closed form, `n` species by a
safeguarded root find, normalised flux through the bordered Newton above, the
third derivative level it cost `meq::Profile`, the three errors found in Li & Zhu
— all of which converge beautifully — and Maschke & Perrin as the one exact
solution MEQ has with `T′ ≠ 0` and `ω′ ≠ 0`.

## The linear solves, and what they should be

A hybridized HDG scheme needs exactly two linear solvers: one for the global
face-coupled trace system, one for the small dense per-cell systems.

| | what MEQ uses | |
|---|---|---|
| global trace | **selectable**: `PardisoSolver` (`REAL_STRUCTURE_SYMMETRIC`, the default where the build has it, refinement cap 0, M-301), `UMFPackSolver` (METIS ordering, the default otherwise), `CuDSSSolver` (`NONSYMMETRIC` + `FULL`); a direct solver is required, there is no iterative one | three unsymmetric sparse LUs, agreeing to 5e-14; `setTraceSolver()` |
| per-cell dense | MFEM `LUFactors`, partial-pivot LU | as a 2×2 block: LU on the flux block `A`, local Schur `S`, LU on `S` |

When `ψ_ax` is an unknown there is no third solver: the
bordered system is solved by block elimination against the same factorisation of
the trace Jacobian, so it costs one extra backsolve per Newton step and nothing
else. Assembling the border into an `(n+1)` matrix would put a dense row and a
dense column into the factorisation for no gain, which is why it is not done.

**There is no per-cell non-linear solver.** Condense-first Newton would put
`∂F/∂ψ` inside the local problem and need one, an element-local Newton per
element per residual evaluation. NPC, MEQ's only ordering, differentiates the
full `(q, ψ, ψ̂)` system first and hybridizes the linear system that results,
so every element-local operation is a linear solve and
`GetNumLocalNLIterations()` stays at **zero** — asserted, not assumed, by
`SolverContract::theOrderingNeverIteratesInsideAnElement`. See *The NPC port*.

**And something that is not a solver decides how fast they run**:
`setAssemblyMode()`, which threads the element loop that builds them. Measured
under *Threading, measured*.

**The trace solver is a run-time choice**: `setTraceSolver()` picks among
whichever of the three the build has, and
`traceSolverAvailable()` says which those are without throwing. All four
construction sites — Picard, Newton, the bordered Newton and the linear path —
go through one factory, so the *only* thing that differs between them is
whether the symbolic analysis is retained. It is, everywhere except the linear
path, which factorises once and destroys the object.

**Choosing one is never a numerical decision.** `theTraceSolversAgree` drives
each of them through the whole solver and pins the recovered `ψ` against the
first — 5.0e-14 for PARDISO against UMFPack — and cuDSS is checked the same way
by the `TraceSolverCuDSS` ctest, which is separate only because cuDSS needs an
`mfem::Device` and that is global state a Boost test case should not be
configuring.

### The trace matrix is symmetric on the fitted path and is not on the extension path

**And that is not a defect — it is what the extension technique is.** This is the
single most important thing in this section, and measuring only the easy
configuration misses it.

**On the fitted benchmark the trace matrix is symmetric to round-off and
negative definite** — so on a fitted mesh `−A` is
SPD and every symmetric method applies. The only positive diagonals are exactly
the essential trace dofs (64/96/128 of them, all exactly `1.0`), which is
`DIAG_ONE` putting a unit row in.

The **Newton Jacobian is the same** on that path: free–free block symmetric to
5e-16, every Rayleigh quotient in `[−1.91, −1.30]`, for `∂F/∂ψ` of either sign.
Its whole-matrix asymmetry reads 0.52, but that is entirely `GetGradient`
zeroing the essential rows without eliminating the matching columns — a
boundary-condition artefact, not a property of the operator. **Measure the
free–free block, not the assembled matrix**, or this looks like a wildly
unsymmetric problem.

**On the extension path none of that holds.** Same measurement, same code, a
curved `Γ`:

The cause is `HDGExtensionIntegrator`, and it is structural rather than a bug.
Its element matrix is

```
elmat( dof*di + i, dof*dj + j ) += w * nor(di) * shape(i) * L(j, dj)
```

— an outer product of the normal trace of basis `i` against the **path lifting**
of basis `j`, two unrelated vectors. Measured on `Γ_h` faces its relative
asymmetry is exactly **1.0**, and it is **16.8× larger** than the `(R q, v)`
domain term it sits beside, which is itself symmetric to the last bit
(`max|A_ij − A_ji| = 0`). `MixedSystemForm::AssembleFluxMassBdrFaces()` deposits it
straight into the hybridization's per-element flux block, so it reaches both the
local factorisation and, through the Schur complement, the global trace matrix.

**So the transfer technique costs self-adjointness.** The continuous
Grad–Shafranov operator is self-adjoint; `Δ*` with a transferred Dirichlet datum
is not, because the datum on a face depends on the flux along a path leaving the
element. That is a property of Cockburn–Solano transfer, not of this
implementation, and it means **MEQ's headline configuration is genuinely
non-symmetric**. UMFPACK's unsymmetric LU is the right solver for it.

What survives on both paths is that the **symmetric part is negative definite** —
every Rayleigh quotient measured is negative on either path. So `−A` has positive
definite symmetric part, which is what gives GMRES a convergence bound and what
makes a preconditioned Krylov method reasonable at all.

### The symbolic analysis is reused across Newton steps

`NewtonSolver::Mult` calls `prec->SetOperator( *grad )` every iteration while
the sparsity pattern does not change between Newton steps, so a `SetOperator`
that does not keep its symbolic analysis recomputes and discards it each time —
a quarter of every Newton step, and dearer under the METIS ordering MEQ asks
for. **`UMFPackSolver` keeps `Symbolic` as a member and MEQ calls
`SetReuseSymbolic()`.** Verified by count rather than by clock —
`theSymbolicAnalysisIsReusedAcrossNewtonSteps` prints and asserts it:

```
  Newton took 4 iterations: 1 symbolic analyses, 4 numeric factorisations
```

One analysis, one factorisation per step. **A count, not a timing, on purpose**:
a timing here would be a measurement about this machine, and this is a
measurement about the code. It is also the *only* thing that could notice the
reuse lapsing — the pattern check is exact and re-analyses whenever it fails, so
a lapse costs speed and nothing else. No wrong answer, no failed convergence,
nothing a rate table or an error norm could ever see.

**Where it is switched on, and where deliberately not:**

| site | reuse | why |
|---|---|---|
| Newton path | **yes** | `NewtonSolver::Mult` re-`SetOperator`s the same object every iteration |
| Picard path | **yes**, and the solver is **a member** | a solver built inside `picardStep()` would have nothing to reuse across calls; Picard runs 122 to 290 full factorisations, a larger absolute win than Newton's |
| linear path | no | one factorisation, object destroyed immediately: retaining the analysis buys nothing and costs a copy of the pattern |

The Picard hoist is safe across `prepare()` rebuilding `reduced` every iteration,
because `SetReuseSymbolic()` documents comparing the **pattern**, entry by entry,
rather than the object — it "accepts a matrix reassembled in place and a matrix
rebuilt into a fresh object with the same structure alike", and re-analyses
whenever the check fails. Reuse is a request, never an assumption.

### Threading, measured — and the two axes are not the same axis

**`tests/performance/` is the harness and is deliberately NOT a ctest**:
everything it reports is a timing, and this project's standing rule is that a
threaded timing on this machine is a measurement about the machine.
`TraceSolverScaling` returns non-zero only for the two *correctness* properties
that make its timings mean anything — threaded assembly reproducing serial
assembly bit for bit, and PARDISO reproducing UMFPACK. `scan.sh` drives it one
process per point, because MKL fixes its threading at first use and an
in-process sweep would measure the first setting five times.

**Two knobs, and sweeping them together is actively misleading:**

| | drives |
|---|---|
| `OMP_NUM_THREADS` | `MixedSystemHybridization`'s threaded element assembly, and PARDISO's own calls (`[solver] TraceSolverThreads`, default `"openmp"`, M-620) |
| `MKL_NUM_THREADS` | UMFPACK's BLAS, every other MKL call, PARDISO only under `TraceSolverThreads = 0`, **and MFEM's element-local dense LU** |

That third entry is the surprise, and it is why the axes must be separated: swept
together, the `k = 3` assembly blow-up swamps every other column. Full account
under *`MKL_NUM_THREADS`, measured* below; the short of it is `MKL_NUM_THREADS=1`, non-negotiable, and the
culprit is `ComputeH()`'s dense LU rather than UMFPACK.

**THREADED ASSEMBLY IS NOW EVERY ELEMENT-LOCAL LOOP, NOT JUST `ComputeH()`,
AND THAT INVERTS THE DEFAULT.** `SetAssemblyMode( Threaded )`
threads more than the assembly: `MultNL()` too — the residual and the Jacobian
assembly, and so `NPCResidual()` and `NPCGradient()`,
which is **every NPC step** — plus `ReduceRHS()`, `ComputeSolution()` and the
two RHS eliminations. The two kinds of loop are threaded differently and the
difference is the scatter *target*: `ComputeH()` writes an unfinalized
`SparseMatrix`, which carries one `current_row` and one RowNode allocator for
the whole matrix, so its scatter stays serial and in element order; `MultNL()`
writes a `Vector`, where disjoint indices really are independent, so it is
walked in element **colour** order. Both are bit for bit — a colouring only
changes the order in which a face's two elements accumulate, and `a + b = b + a`.
MFEM notes this would *not* survive an `H1_Trace` (EDG) trace space, where a dof
takes more than two contributions; MEQ's is `DG_Interface_FECollection`, so it
holds.

**ON THE BORDERED PATH THE LARGEST LEG IS `NPCReduce()` AND `NPCRecover()`**,
the element loops either side of the trace solve, which is how `J^-1` is
applied. `J^-1` is applied to the field residual **and to every border column**
— `psi_ax`, `psi_bnd`, the prescribed current, the X-point's two coordinates and
the `N` exterior modes, all against the one factorisation — through
`MixedSystemNPCSolver::ArrayMult()`. So the traversal is `O( elements x columns )`
where the integrator-bound loops are `O( elements )`, and its share grows with
the border and again with every exterior mode: under 6% of a fixed-boundary,
single-right-hand-side step, and on DIII-D at 10 modes, serial, **0.212 s at one
thread and at eight, 30.6% of the threaded step**. Upstream threads both loops;
what that is worth on MEQ's run is `CLAUDE_MFEM.md`'s (M-135).

`StepProfile` has a leg for it, timed as the wall clock of `ArrayMult()`
**minus** the trace solve inside it, so it is disjoint from the backsolve leg
rather than containing it: `TimedSolver` decorates the TRACE solver, so it times
the middle of `NPCReduce -> solve -> NPCRecover` and neither end.

→ **[M-126](MEASUREMENTS.md#m-126)** — the leg split at 1 and 8 threads · the
barrier spin

**AND A THIRD OF THE `%CPU` ON THAT RUN IS BARRIER SPIN RATHER THAN WORK**,
which matters here because it is what a utilisation figure is read off.
`OMP_WAIT_POLICY=passive` takes the CPU from about 308% to about 188% for
roughly 1.5% of the wall clock; MEQ's own OpenMP regions and MKL's contribute
independently and about equally. **Set it before reading anything into a
`%CPU`**, and do not read a low one as idle cores — here it is the honest number
and the high one is the artefact.

**AND THE ONE INTEGRATOR MEQ EVALUATES PER ELEMENT UNDER THREADING IS ITS
OWN, WHICH IS WHY THIS IS SAFE.** MFEM's stock integrators are not uniformly
thread safe — `VectorMassIntegrator`, `MassIntegrator` and `DiffusionIntegrator`
hold their scratch as plain members, and 67 of the 99 classes carrying scratch
are unguarded. MEQ installs the first of those. It is never reached from a
threaded loop, and the reason is structural rather than lucky:

* `CopyLinearGradBlocks()` **always declines for MEQ**, on
  `lop_type == LocalOpType::PotNL`.
* On that branch `ConstructGrad()` skips the flux block outright —
  `else if ( !ad_done && !A_empty && lop_type != PotNL )` — because a
  specialised local operator keeps its block factored in place.
* What it does evaluate per element is `m_nlfi_p`, and that is
  **`meq::SourceIntegrator`**, MEQ's own and reentrant (below). See
  `CLAUDE_MFEM.md`, *Traps in MFEM's API*.

The bit-exactness assertions between assembly modes are the independent check;
a shared-scratch integrator on eight threads does not survive them. MFEM refuses
threaded assembly on a problem whose threaded loop evaluates an integrator
unless `SetIntegratorsThreadSafe()` is called, which MEQ does
(`CLAUDE_DEVICE.md`, *`AssemblyMode::Threaded` is a PROMISE MEQ makes*).

**AND WITHOUT IT `--profile`'s `cores` COLUMN INVERTS.** A serial leg reads
HIGH, not low, because the other seven threads are spinning through it: on one
run `constraint location` reads 1.01 cores under `passive` and **5.76** under
the default, and `I_p` reads 1.03 against **8.95**.

**MEQ'S DEFAULT IS THEREFORE `Threaded`.**

**The bordered Newton is the case that argues hardest FOR the flag**, and the
reason is structural rather than lucky: it is dominated by residual evaluations
rather than by assembly, and residuals are what `MultNL()` threading covers. It
does not cost anything at one thread either, which is what makes this safe as a
default rather than merely faster on average.

`defaultAssemblyMode()` is **build-conditional**, and it has to be:
`buildForms()` passes the mode straight to MFEM, whose abort-rather-than-fall-back
is only guarded by `setAssemblyMode()`, and the constructor bypasses the setter.
A build without `MFEM_USE_OPENMP` or `MFEM_THREAD_SAFE` therefore defaults to
`Serial`. `Config`'s default is a plain `Threaded` because that header is
MFEM-free; `src/meq/Run.cpp` downgrades it when the build cannot honour it, and
**refuses** only when the file said `"threaded"` explicitly.

**THE BIT-EXACTNESS HOLDS AT `MKL_NUM_THREADS=1` AND NOT ABOVE IT**, which is
not a defect. `threadedAssemblyReproducesSerialAssemblyExactly` and
its nonlinear sibling both require `0.000e+00`, and both get it under ctest,
which sets that variable. At `MKL_NUM_THREADS=8` the two modes differ by
**1.3e-15 in `ψ` and 1.3e-13 in the flux** — because the serial path hands MKL
eight threads and the threaded path hands it one, so a blocked BLAS-3 sums in a
different order from an unblocked loop. Arithmetic reassociation inside MKL,
not a race in MFEM or in MEQ. It is also independent confirmation of the nesting
result below: the only way the two modes can round differently is if MKL is
doing something different in each.

**A LINEAR SOURCE CANNOT SEE THE LOOP THAT MATTERS, SO THERE IS A NONLINEAR
CASE.** `threadedAssemblyReproducesSerialAssemblyExactly` builds its source as an
`mfem::FunctionCoefficient`, which takes MEQ's **linear** path:
`usesNonlinearForms()` is false, `meq::SourceIntegrator` is never installed and
`MultNL()` is never called, so it exercises `ComputeH()` and nothing else.
`threadedAssemblyReproducesSerialAssemblyOnANonlinearSource` asserts three
things: `ψ`, the flux, **and the Newton iteration count**.
The count is the one with teeth — a racing *residual* moves the answer and the
first two catch it, while a racing *gradient* reaches the same discrete solution
by a longer path, which is exactly the failure *A wrong Jacobian is invisible to
a convergence table* says no error norm and no rate can see.

**THE ONE INTEGRATOR MEQ INSTALLS ON THAT LOOP KEEPS ITS SCRATCH BEHIND
`MFEM_THREAD_SAFE`.** MFEM states the obligation plainly and says it cannot check
it: *"Any integrator the caller installs … sits on this loop and must be
thread-safe too. An integrator holding per-point scratch as a plain member will
race, silently."* `meq::SourceIntegrator`'s `mfem::Vector shape`, resized and
refilled per quadrature point, would be shared across every element of a
colour, and `SourceIntegrator` **is** the whole semi-linear term; it is guarded
the way MFEM guards its own (`HDGDiffusionIntegrator`'s dozen members likewise,
and MEQ's build has `MFEM_THREAD_SAFE = YES`, so they do not exist here).
`meq::PoloidalFieldCoefficient` is guarded too, though nothing constructs it.

**The test DISCRIMINATES, not merely passes.** With the guard removed it fails
3 runs out of 3 — and it fails *loudly*, `NewtonSolver` aborting on a NaN residual rather than returning
a quietly wrong answer, because a concurrent `Vector::SetSize` is a reallocation
and so is memory corruption rather than merely a stale read. **Do not read that
as a guarantee the failure would always be loud**: the same race on a different
mesh or thread count can just as easily return finite nonsense.

**One obligation is recorded and NOT closed**: `meq::RotatingSource` throws from
`f()` and `dFdPsi()` when a species temperature goes non-positive or the
quasineutrality root find fails, and an exception escaping an OpenMP structured
block is undefined behaviour. It is left recorded because the loop is MFEM's —
MFEM has the same exposure through its own `MFEM_VERIFY` under
`MFEM_USE_EXCEPTIONS` — and inventing an error path the library does not support
would replace a crash with a silent NaN. Prefer `Serial` for a rotating source
until the iterate is known good.

**PARDISO beats UMFPACK on the trace solve, and beats it even sequentially** —
1.50x on analyse-plus-factor and 1.41x on the backsolve at 37,248 trace dofs
with `MKL_NUM_THREADS=1` on both sides, agreeing to 1.0e-14 or better at every
point. It scales to about 8 threads (1.87x setup, 1.96x solve; 16 buys nothing
more).

**AND THOSE THREADS ARE SPENDABLE: THREADED ASSEMBLY UNLOCKS THEM.**
`MKL_NUM_THREADS` is process-wide, and the setting that makes PARDISO fast would
make the serial element loop's dense work slower at `k = 3`. PARDISO's own calls
take the OpenMP budget for the calling thread alone
(`MKL_Set_Num_Threads_Local()`, `[solver] TraceSolverThreads`, M-620), so a run
keeps `MKL_NUM_THREADS=1` and the trace solve still threads. **A handle keeps one
count**: a factorisation at a count other than its analysis's analyses afresh,
and its back-solves run at its count, because a retained analysis factorised at
another count gave a NaN iterate and a corrupt heap (`BudgetedPardiso`, M-662).
Raising
`MKL_NUM_THREADS` as well is safe under threaded assembly, because:

**MKL SUPPRESSES ITS OWN THREADING INSIDE AN ACTIVE OpenMP REGION.** Once the
element loop is itself such a region, the element-local dense work is *nested*,
MKL runs it sequentially, and `MKL_NUM_THREADS` costs it nothing — while the
trace solve, which runs on the master thread **outside** any parallel region,
still takes all of them. Measured on a whole nonlinear solve, `k = 3, n = 16`,
`OMP_NUM_THREADS=8`:

**1285x between the two modes at `MKL=8`.** The recipe is therefore
`AssemblyMode::Threaded` + `TraceSolver::Pardiso` + `OMP_NUM_THREADS` above one,
PARDISO taking the same count by default. What PARDISO's threads
themselves add on top is modest — 0.1313 s to 0.1163 s at `k = 2, n = 24`, about
**1.13x** — so the threading win is overwhelmingly the assembly and PARDISO is
the part that makes it *safe* to ask for MKL threads at all.

**TWO CONFIGURATIONS TO REFUSE OR WARN ABOUT.**

* **UMFPACK can never take MKL threads, whatever the assembly mode.** Its BLAS
  calls are in the trace solve, on the master thread, outside any parallel
  region — so they are *not* nested and get the full count. Measured in situ: a
  `NpcThreadScaling` sweep at `MKL=8` that included UMFPack rows sat at **266%
  CPU making no progress**, which is precisely the barrier-spinning signature
  *`MKL_NUM_THREADS`, measured* records for `SolovievConvergence` at 1.24 s against
  177.83 s. If
  `MKL_NUM_THREADS > 1`, use PARDISO.
* **Threaded assembly at `OMP_NUM_THREADS=1` with MKL threads on is
  catastrophic**, and it is a configuration a user can reach by accident. A team
  of one thread does not get the nested-region suppression. Measured on the
  isolated element-local kernels: **12.4 s against 0.069 s serial** at `k = 3`.
  `src/meq/Run.cpp` warns about exactly this combination at startup, and only when
  it is actually present.

**WHAT DEGRADES IN `ComputeH()` UNDER MKL THREADS IS NOT THE LU.** Measured on
the kernels at MEQ's own block sizes, `dgetrf` **does not degrade at all** —
0.0137 s at `MKL=1` against 0.0138 s at `MKL=8` at `k = 3`, and 0.0256 against
0.0262 at `k = 4`. MKL does not thread a `dgetrf` that small. What degrades is
the **back-substitution** (`dgetrs` with `nrhs` = the element's trace dofs) and
the **Schur-complement `dgemm`**: at `k = 3`, 0.0070 to 0.0331 and 0.0020 to
0.0294. The `k = 2` / `k = 3` threshold *`MKL_NUM_THREADS`, measured* records
holds — `k = 2` does not move at any thread count — and on the clean single-MKL
link line the isolated kernels give 3.3x. In situ, on the whole nonlinear solve,
the cost is far larger, because `MultNL()`'s element-local work is hit on every
residual and every Jacobian rather than once per assembly.

**cuDSS is correct here and not measurable here.** It agrees with UMFPACK to
**3.5e-14 or better** from 9,408 to 148,224 trace dofs, which is the question
that needed answering locally. The timings are irreproducible **by a factor of
thirty at fixed size** — three runs of the same binary on the same 9,408-dof
problem gave 1.05 s, 1.13 s and 2.81 s — because WSL2 shares the GPU with the
Windows host, whose load MEQ does not control, and because a consumer card runs
FP64 at 1/32 of FP32 where a datacentre part runs it at about 1/2. It won nothing
on this hardware. **Do not re-time it here**; it needs a different machine, not
another afternoon. The card's free memory is the Windows host's load and says
nothing about the card or MEQ; the FP64 ratio is the part that decides.

**A DEVICE TIMING NEEDS A SYNCHRONISE.** cuDSS queues work on a
stream and returns. Timed without a device synchronise, the warm setup of a
**148,224-unknown factorisation reads 2.0e-04 s** — four orders of magnitude
out, and *plausible enough to publish*, because "the reordering was reused, so
of course it is fast" is a story that fits. `TraceSolverScaling` calls
`cudaDeviceSynchronize()` inside the timing loop for **every** solver, CPU ones
included, so the sync can never be the thing that was forgotten. **Any future
device timing in this project must do the same.**

**What a fresh `GradShafranovSolver` does:** `setTraceSolver()` is `UMFPack`
(the only backend present in every build, and what every rate in the suite was
measured with); `setAssemblyMode()` is **`Threaded` wherever the build can
honour it** and `Serial` otherwise — build-conditional, see
above; `MKL_NUM_THREADS` is 1, set on every ctest.

**The fastest reachable set is PARDISO plus threaded assembly at 8**, and the
1.24x figure is what a **linear** solve gives, where the flag threads assembly
and nothing else. On a **nonlinear** solve — which is what MEQ does — the same
set is worth **2.8x to 3.0x**, because the flag
threads the residual and the Jacobian too. PARDISO's own contribution within
that is about **1.13x**; the rest is the assembly mode.

Threaded assembly **is** the default, and so is PARDISO **wherever
`MFEM_USE_MKL_PARDISO` is set** — `defaultTraceSolver()` is build-conditional
for the reason `defaultAssemblyMode()` is, and most builds do not have it, since
oneMKL's terms are not everybody's to accept. `setTraceSolver()`,
`traceSolverAvailable()` and `[solver] TraceSolver` choose explicitly. **The reason to
take it is not its 1.13x** — it is that PARDISO is the only trace solver that
tolerates `MKL_NUM_THREADS > 1` at all, and UMFPACK collapses there whatever the
assembly mode.

### MEQ's own threaded loops, and the rule they keep

**`OMP_NUM_THREADS` MUST NOT CHANGE A PRINTED DIGIT**, at `MKL_NUM_THREADS=1`.
Every threaded loop MEQ owns is asserted at `0.000e+00` across thread counts
rather than at a tolerance, because the suite pins `psi_ax` to every printed
digit in several places and a loop that moves the last bit turns those pins into
coin tosses. **A loop that cannot be made exact comes back for an argument; it
is not taken with a tolerance.** Three designs meet it:

| | what | why it is exact | asserted by |
|---|---|---|---|
| the border rows | `meq::CompressedRows`: each exterior and current row stored on its support only | dropping a term that is exactly zero leaves every partial sum unchanged in ascending index order; the build checks that the support covers every nonzero | `theCompressedBorderRowsContractExactly` |
| the five plasma element loops | `assemblePlasmaCurrent()`, the current row, column and corner, and the `ψ_ax` column, through `MEQ_OMP()` (`src/meq/Threading.hpp`) | the potential space is L2, so the vector scatter is disjoint; the two scalar loops write one partial per element and sum them in element order | `theBorderAssemblersAreThreadSafe` |
| `CriticalPointFinder::sweep()` | per-element candidate buffers | the deduplication is order-dependent, so it runs serially over an element-ordered concatenation | `theAxisSweepDoesNotDependOnTheThreadCount` |

**Per-element partials are exact across thread counts and not against a serial
running total**, whose association crossed element boundaries: against that
the regrouping is 6.9e-15 relative in `ψ` and moves no physical quantity.

**The hazards each of these pays, and a new loop pays them too:**

* **Scratch is declared inside the loop.** An `mfem::Array` or `mfem::Vector`
  declared above a threaded loop is shared, and a concurrent `SetSize` is a
  reallocation, so the failure is memory corruption rather than a stale read.
* **The caller-allocated `GetElementTransformation()`**, into a `thread_local`
  (`CLAUDE.md`, *Traps*).
* **No exception escapes a region.** A throw out of an OpenMP structured block
  is undefined behaviour and `meq::RotatingSource` throws from `f()`, so each
  region catches into a per-thread `std::exception_ptr` and rethrows after it.
* **`GridFunction::GetValue()` is reentrant here only because MEQ's flux and
  potential spaces are L2 with a scalar range and a value map**; the other
  branch reaches the mesh's shared scratch. **`GetElementDofs()` builds its
  table lazily**, so the sweep makes one serial call before its region. And
  `L2_TriangleElement::CalcShape` holds mutable scratch unless
  `MFEM_THREAD_SAFE`, so every region is guarded on
  `MFEM_USE_OPENMP && MFEM_THREAD_SAFE`.
* **No nested regions.** These loops are entered from the Newton loop's master
  thread or from the driver, never from inside MFEM's threaded element loop.

OpenMP is asked for in `CMakeLists.txt` and linked `PUBLIC` onto `meq_core`,
not inherited from MFEM's flags. **Read a profile under
`OMP_WAIT_POLICY=passive`**, or a serial leg's `cores` column reads high. The
three are worth `1.16×` on the whole DIII-D run at eight threads;
size anything new against
**[M-172](MEASUREMENTS.md#m-172)**, then **[M-138](MEASUREMENTS.md#m-138)**, in
seconds rather than shares.
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *MEQ's own threading: the routes not taken*

### What to do, in order of value

**The element-local dense work does not need getting off threaded MKL, which is
the obvious place to start.** `AssemblyMode::Threaded` settles it: MKL
suppresses its own threading inside an active OpenMP region, so once the element
loop *is* such a region the local work is nested and free — **1285× between the
two modes at `MKL=8`, `k = 3`**. Two details worth having, because both are easy
to get wrong: it is not the dense **LU** that degrades — `dgetrf` does not move
at these block sizes at all — but the back-substitutions and the
Schur-complement `dgemm`; and **`LocalFactorMode::Batched` does not address
it** — on the host, keeping the condensation cache, it is a small consistent
gain of about 4% on `ComputeH`, inside the serial arm's spread on the wall, so the host default stays `Serial`; under a Device it is the default,
because it is the route that moves the element-local dense algebra at all
(`CLAUDE_DEVICE.md`, *Which integrators need device offload, and the batched routes*).

**MFEM's condensation cache is refused under the host's default `τ`.**
`CanCacheCondensation()` keeps A⁻¹(∓Bᵀ), A⁻¹Cᵀ and their products with B
and C across a Newton loop under `PotNL`. It refuses beside a live potential
face constraint (`c_nlfi_p`), and `TauFollowsReaction` is one:
`buildForms()` sets `FaceConstraintMode::Live` for it. So every paper case
at default prints `condensation cache NO`. A file that names `Tau`,
`TauScaling` or `TauFloorRadius` takes the cache, as do a Solov'ev source
and `--device`. The live term moves only D, E, G and H, so all but the
E- and G-carrying parts of the cache stay valid. Keeping them needs MFEM;
the request is drafted and held, not sent
(`HDG-PARTIAL-CONDENSATION-CACHE-FROM-MEQ.md`): ComputeH
per gradient falls to 0.41–0.60, which is 3.2–8.9 % of setup + solve on one
core and 0–4.1 % at eight threads (→ **[M-631](MEASUREMENTS.md#m-631)**).
Where the cache is taken, its peak RSS is 12.6 kB per element at k = 4.

**Symbolic reuse and a run-time trace solver are both in.**
`theSymbolicAnalysisIsReusedAcrossNewtonSteps` asserts the reuse by count —
about 23% off each step for no numerical change, on both paths — and
`setTraceSolver()` picks among three backends that agree to 5e-14 through the
whole solver. **The default is PARDISO where the build has it and UMFPack where it does
not**; PARDISO's *sequential* advantage is 1.50× on the factorisation with no
MKL threads at all.

**And the ranking below is the one the ASYMMETRY finding gives.** Ranking
Cholesky highly is what measurements taken only on the fitted path suggest, and
it is wrong wherever `Γ` is curved.

1. **There is no iterative trace solver, and MEQ does not build without a
   direct one.** GMRES with a Gauss-Seidel smoother takes 4,179 Krylov
   iterations on DIII-D's first solve and does not finish in 1,800 s (M-179), so
   it is not a fallback worth keeping. `CMakeLists.txt` refuses an MFEM with
   neither SuiteSparse nor oneMKL PARDISO, `GradShafranov.cpp` has the same rule
   as an `#error`, and `[solver] TraceSolver` is one of umfpack, pardiso and
   cudss. cuDSS alone is not enough: it needs a device for every run.

The rest of the ranking is what NOT to reach for — symmetric methods and
CHOLMOD, Cholesky on the flux block, AMG, and re-timing cuDSS on this machine:
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *Symmetric solvers, flux-block Cholesky, AMG, and re-timing cuDSS*

### PARDISO and the MKL link line

*Threading, measured* carries the numbers; three things belong here.

**PARDISO wants oneAPI's MKL, and the defect in Debian's is packaging.**
Debian's `intel-mkl` 2020.4.304 returns error `-3` from PARDISO at 12,544 and
28,032 trace dofs — the sizes MEQ actually runs. Against oneAPI at
`/opt/intel/oneapi/mkl/latest` it runs at every size and agrees with UMFPACK to
round-off. **Both paths must keep shipping**: oneMKL's licence is not
everybody's to accept and `MFEM_USE_MKL_PARDISO` is off in most builds, so
`tests/convergence/TraceSolverComparison.cpp` compiles and passes either way,
skipping the PARDISO columns when they are absent. It asserts only the
**agreement**; the timings are printed, per the standing rule.

**`SetReuseSymbolic()` exists on `PardisoSolver` too**, with the same
pattern-comparison contract as `UMFPackSolver`'s, so *The symbolic analysis is
reused across Newton steps* carries over without re-arguing.

**MEQ BUILDS ITS OWN SuiteSparse SO THAT EXACTLY ONE MKL IS LOADED, AND THE LINK
LINE IS ONLY HALF OF WHY.** Take Debian's and the line carries oneAPI's
`mkl_gnu_thread` from the explicit `BLAS_LIBRARIES` beside Debian's
`mkl_intel_thread` plus `iomp5` behind SuiteSparse — two MKL *versions*, two MKL
threading layers and two OpenMP runtimes, working only because oneAPI comes
first in the link order.

**THE HALF THAT NO CMAKE VARIABLE COULD FIX**: Debian's `libumfpack.so` and
`libcholmod.so` carry a hard `NEEDED` on `libblas.so.3`, which on this machine
is a Debian alternatives symlink to **`libmkl_rt.so`**. So Debian's MKL 2020
loads at runtime whatever the link line says. **Editing the link line alone
looks like a fix and leaves the real defect in place.**

**The fix is MEQ's own SuiteSparse**, at `../../suitesparse`, exactly as
`../../sundials/cuda-install` is MEQ's own SUNDIALS. It is built from **v7.12.2 —
the same version Debian ships** — so the only variable that changes is the BLAS,
not the numerics:

```sh
MKL="-L/opt/intel/oneapi/mkl/latest/lib;-Wl,-rpath,/opt/intel/oneapi/mkl/latest/lib;\
-lmkl_intel_lp64;-lmkl_gnu_thread;-lmkl_core;-lgomp;-lpthread;-lm;-ldl"
cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX=/home/ian/projects/suitesparse/install \
  -DSUITESPARSE_ENABLE_PROJECTS="suitesparse_config;amd;btf;camd;ccolamd;colamd;cholmod;klu;umfpack" \
  -DBLAS_LIBRARIES="$MKL" -DLAPACK_LIBRARIES="$MKL" -DBLA_VENDOR=Intel10_64lp \
  -DBLAS_INCLUDE_DIRS=/opt/intel/oneapi/mkl/latest/include \
  -DCMAKE_C_FLAGS=-I/opt/intel/oneapi/mkl/latest/include \
  -DBUILD_STATIC_LIBS=OFF -DSUITESPARSE_USE_CUDA=OFF -DSUITESPARSE_USE_FORTRAN=OFF
```

**Three snags, none of them obvious, each a configure round trip.**

* SuiteSparse takes `BLAS_LIBRARIES` as-is if you set it — but its threading
  probe then does `string(REGEX MATCH "^Intel" ... ${BLA_VENDOR})` on a
  `BLA_VENDOR` that is **empty**, because supplying the libraries skips
  `find_package(BLAS)`. Set `BLA_VENDOR` anyway; it is informational.
* That probe's `try_run` passes `LINK_LIBRARIES` but **never
  `BLAS_INCLUDE_DIRS`**, so it fails on a missing `mkl.h`. The include path has
  to go in `CMAKE_C_FLAGS` as well.
* Only the nine projects MFEM needs are built. `SUITESPARSE_ENABLE_PROJECTS`
  keeps GraphBLAS — which dwarfs everything else — out of the build entirely.

**AND ON THE MFEM SIDE A STALE CACHE MUST GO.** `mfem_find_package` resolves
SuiteSparse's `BLAS` requirement through **CMake's own `FindBLAS`**, which
caches Debian's paths in `BLAS_mkl_*_LIBRARY`. Deleting those
(`cmake -U "SuiteSparse_*" -U "BLAS_mkl_*" -DSuiteSparse_DIR=...`) is what lets
MFEM's explicit oneAPI `BLAS_LIBRARIES` win.

**Why `FindBLAS` chooses the WRONG threading layer**: it selects `mkl_gnu_thread` + `gomp` only when a
**Fortran** compiler is loaded and is GNU; otherwise it takes
`mkl_intel_thread` + `iomp5`. SuiteSparse and MFEM are C/C++ builds, so the
default is Intel threading — mismatched with everything else here. That is
`FindBLAS.cmake:505-513`, and it is why the libraries are handed over
explicitly rather than discovered.

**VERIFIED THREE WAYS, because "one MKL" is a claim about the loader and not
about a text file.** The installed `config.mk` carries oneAPI and nothing else;
`ldd` on a test binary resolves `libmkl_intel_lp64`, `libmkl_gnu_thread` and
`libmkl_core` to `/opt/intel/oneapi/...` with **no `libmkl_rt`, no `libblas.so.3`,
no `libiomp5`, and `libgomp` as the only OpenMP runtime**; and `LD_DEBUG=libs`
shows the only MKL objects *initialised* are oneAPI's. Debian's `libmetis` is
still on the line and is **not even loaded** — CHOLMOD bundles its own,
prefixed `SuiteSparse_*`/`cholmod_*`, so there is no symbol collision and
UMFPACK keeps its METIS ordering.

**`MKL_THREADING_LAYER=GNU` is inert and is set nowhere**: there is no
`libmkl_rt` dispatcher for it to configure, and output is bit-identical with it
set and unset.
→ **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *MKL_THREADING_LAYER=GNU*

**A stray `libmkl_sequential` on the line is LOAD BEARING, not a source of wrong
answers**: it makes MKL resolve sequential for everything, so timings taken
against it are fast and hide that threaded MKL is ruinous here, and removing it
— the *correct* thing to do — exposes a 140x regression. A property of the link
line masquerading as a property of the code.

**And the honest caveat on all of it**: on a hard case the dominant cost is not
the global solve. Globalisation is a bigger lever than anything in this
section.

**The transferable lesson**: a property measured on the easy configuration is
not a property of the code. Symmetry held to 2e-16 on a fitted rectangle and failed at 5.4e-1 on the
geometry MEQ is actually for.

## Traps in the solve

**A convergence target scaled to `‖r₀‖` makes a good initial guess FAIL, and
the better the guess the more certain the failure.** MFEM's `NewtonSolver` stops
at `‖r‖ ≤ max(rel_tol·‖r₀‖, abs_tol)` with `‖r₀‖` measured at the iterate it was
handed. Warm-start from a converged answer and `‖r₀‖` is already small, so the
target shrinks with it — and past a point it falls below the round-off floor,
where nothing can meet it. Measured on Example 5 at `k = 3, n = 8`, restarting
from the exact answer: the residual reaches the floor in **two** iterations and
is then reported as a failure at the thirtieth.

```
   it 0   1.180694e-03
   it 1   8.782203e-13
   it 2   4.151551e-14      <- converged; the floor
   ...    ~4e-14 for 28 more iterations, then FAIL
```

The target was `max(1e-12 × 1.18e-3, 1e-14) = 1e-14`, under the 3.7e-14 this
problem can reach. Cold, `‖r₀‖ = 11.2` gives a target of 1.1e-11 and it converges
in four. **This is the failure mode that matters most for how MEQ is used** —
moving to an adjacent equilibrium should cost one or two Newton steps, and a
target scaled to `‖r₀‖` throws away a converged answer instead.

`solve()` therefore takes the reference from the **cold** iterate — the Dirichlet
datum alone, where this solve would have started with no guess — and sets a pure
absolute target from it. `rel_tol` keeps its meaning, a cold solve is
unaffected because there the reference *is* `‖r₀‖`, and a warm one converges in
one step. It costs one extra
residual evaluation, and only when a guess was set. **Cold means every unknown
cold, the border unknowns included**: the bordered solve reads its cold residual
with the exterior coefficients `a` at zero, since they reach the residual as the
flux block's load and `setInitialState()` hands them over at the answer's. Read
at the start's `a`, a resolve warm from its answer took a target 400× tighter
than its cold start's, at the absolute floor, and met it or not by where the
last Newton step had landed (→ **[M-778](MEASUREMENTS.md#m-778)**,
`aResolveWarmFromItsAnswerStopsAtTheColdStartsTarget`).

**A request below the format's reach stops at the round-off floor, and a
fixed floor in its place is a quadratic step short.** The two Newton paths
take `setNewtonControl()`'s tolerances as a request and, below the request
floored at ten `eps` (`meq::newtonTolerance()`, a GATE), stop where
the residual is within four times what one ulp of every unknown moves it by,
or where a step fails to halve it (`newtonStoppedAtRoundOff()`). In double
every request in the tree is above ten `eps`, the gate is the request, and
nothing moves. In single a ten-`eps` stop sits 17 times over the median
floor, and on `XPointBorder`'s machine stops every warm sweep of the bordered
Picard route on its one Picard step, 1.1e-04 short of the bordered Newton's
answer (→ **[M-306](MEASUREMENTS.md#m-306)**). The one-ulp measure alone is
not a stop: an ulp moves a quadrature point across a source's jump at the
plasma edge and reads orders over the floor, and it misses the rotating
mirror's source rounding by up to twelve. A best fit's stationarity stop has
no failing step to read and stays at the gate.

**`NewtonSolver` needs `iterative_mode = true`, and the failure is silent.** The
Dirichlet values ride in the iterate, so with `iterative_mode` left false
`NewtonSolver` zeroes `x` on entry and throws the boundary data away — silently,
because the residual is masked on exactly those rows, so nothing complains and
the answer is merely wrong.

**Every GS-2 §4.2–4.5 source vanishes at `ψ = 0`, so the paper's own problem has
a trivial branch — and MEQ falls into it.** `F(R, 0) = 0` for eqs (24), (25),
(26) and (27); for (25) because `b = 2` makes the bracket `O(ψ²)`. With
homogeneous Dirichlet data `ψ ≡ 0` therefore *solves* the problem, and Newton —
which starts from the Dirichlet data — lands on it and stops in **zero
iterations** with an identically zero residual. Not a hypothesis: GS-1's
Algorithm 2 literally opens `ψ⁰ ; // Non-trivial initial guess`.

**`setInitialGuess()` exists** — in `Coefficient` and `GridFunction` overloads —
and it is what those four cases need; without it `prepare()` resets the iterate
and `solve()` calls `prepare()`, so no caller could work round the trivial
branch. They are posed with a non-homogeneous ramp that puts `ψ = 0` in the
interior. **Under NPC a `GridFunction` guess seeds the flux block too**, where
a `Coefficient` guess, which cannot be differentiated, leaves it at zero; see
*The flux is seeded*.

**A RESIDUAL EVALUATION MAY NOT SIT BETWEEN `NPCGradient()` AND THE SOLVES IT
ENTITLES.** `NPCResidual()` is non-`const` on `MixedSystemHybridization` where
`NPCReduce()` and `NPCRecover()` are `const`, and under a moving support MEQ's
own `fieldResidual()` calls `refreshPlasmaComponent()` as well — so neither the
factored local blocks nor the *problem they were factored for* survive it by
contract. This is why the bordered step's differenced `psi_bnd` column flushes
its queue before differencing rather than solving across it. The failure it
guards has no symptom: a column solved against a Jacobian belonging to a
different plasma support is a plausible number, and Newton converges to
something.

**A NON-FINITE RESIDUAL IS AN `mfem::ErrorException`, NOT A FAILED SOLVE,
UNTIL `solve()` SAYS OTHERWISE.** `mfem::NewtonSolver` refuses a non-finite norm
by `MFEM_VERIFY` at the top of its loop, before the monitor sees it, and leaves
that iterate in the unknown. Anything catching `std::runtime_error` to report a
failed solve — `solveChecked()`'s firehose check, the driver's ladder — was
skipped by it. The plain Newton path catches it, establishes the non-finite
entry itself (`Vector::Norml2()` skips a NaN), puts back the last iterate with a
finite residual, and throws its own `std::runtime_error`
(→ **[M-350](MEASUREMENTS.md#m-350)**).

## `MKL_NUM_THREADS`, measured

**Every run needs `MKL_NUM_THREADS=1`**, which every registered ctest sets. It
is a no-op wherever MKL is absent, so it costs a non-MKL machine nothing.

**`MKL_THREADING_LAYER=GNU` is set nowhere** — not in the ctests, the
performance harness or the driver. It guards the `libmkl_rt` **dispatcher** —
what `/usr/lib/x86_64-linux-gnu/libblas.so.3` resolves to on this machine —
whose default threading layer silently corrupts UMFPACK's BLAS-3: you get
numbers, and they are wrong. MEQ does not load the dispatcher, building against
its own SuiteSparse (`CLAUDE_DECLINED.md`, *MKL_THREADING_LAYER=GNU*). **The
trap is live for anyone using Debian's SuiteSparse**, and
`../../mfem-hdg-dev/CLAUDE.md` records it.

`MKL_NUM_THREADS=1` is the **factor of 140** one. Measured, one
process, nothing else running: `SolovievConvergence` **1.24 s** against
**177.83 s** at `=16`, and `FieldConvergence` 1.11 s against 198.35 s — at 273%
of *sixteen* cores, which is the shape of the answer: the threads are spinning
on barriers, not working. `SamplerConvergence`, which never reaches a direct
solver, does not move.

**It is MFEM's element-local dense LU, and not UMFPACK.** `ComputeH()` factors `A`, forms the
Schur complement and factors that, on blocks of order 10–30, once per element,
through `LUFactors` → LAPACK → MKL:

→ **[M-59](MEASUREMENTS.md#m-59)** — assembly + reduction · `MKL=1` · `MKL=2`

**`k = 2` does not move and `k = 3` degrades by a factor of forty**, putting
MKL's threading threshold between those two block sizes. The suite runs `k` up
to 4 and every element of every mesh pays it, which is why the whole-test
factors dwarf anything in the solver columns. **A production run at `k ≥ 3` with
MKL threading left on would be unusable and would look like a solver problem.**

**It is MKL and not OpenMP**, which the obvious cross settles: `FieldConvergence`
at `OMP=16 MKL=1` is **1.19 s at 99% CPU**, and at `OMP=1 MKL=16` is 183.54 s at
266%.

The collapse is the element-local dense LU, not UMFPACK: separated out,
`UMFPackSolver::SetOperator` degrades by about 40% across the thread range.

**A `libmkl_sequential` behind SuiteSparse hides all of this**, since MKL then
resolves sequential whatever it is asked for — see `CLAUDE_HDGGS.md`,
*PARDISO and the MKL link line*.

**`MKL_NUM_THREADS=1` IS RIGHT FOR THE SERIAL ELEMENT LOOP AND WRONG FOR
PARDISO, AND THE ASSEMBLY MODE RECONCILES THEM — THE TWO DEFAULTS MOVE
TOGETHER.** Everything above is a measurement of the
*serial* element loop. Under `AssemblyMode::Threaded`, which is the default, the
element-local dense work is nested inside an active OpenMP region and MKL
suppresses its own threading there, so `MKL_NUM_THREADS` costs it nothing —
while the trace solve runs on the master thread outside every region and takes
every thread. **So PARDISO is the default trace solver wherever
`MFEM_USE_MKL_PARDISO` is set**, chosen by `defaultTraceSolver()`, which is
build-conditional for exactly the reason `defaultAssemblyMode()` is: the
constructor bypasses `setTraceSolver()`, and an unhonourable default would reach
`makeTraceSolver()` and throw out of a solve.

→ **[M-78](MEASUREMENTS.md#m-78)** — driver wall by solver × MKL · per-stage solve · what is free and what is not

The short form: **the solver change is worth 8–10% and is free**, user time
falling with it; **the MKL threads are worth a further 7–9% and cost 75% more
CPU**; and UMFPack moves the *other* way under them, 6% slower for 30% more CPU,
which is why the pair is chosen together and not separately. The 1.9× that
`setTraceSolver()`'s documentation quotes for PARDISO's threads is an isolated
trace-solve figure and does not survive to the wall clock.

**The registered tests pin `MKL_NUM_THREADS=1` and must**, because the
bit-exactness assertions between the two assembly modes hold at that value and
not above it: at `MKL=8` the modes hand MKL different thread counts and a
blocked BLAS-3 reassociates, measured at 1.4e-15 in ψ and 1.8e-13 in the flux.
That is arithmetic, not a race, and `NpcThreadScaling`'s own diagnostic says
so rather than sending the reader to hunt for shared scratch in MEQ's
integrators.

## The fixture ladder, and how to assert a rate

**Unfitted convergence needs a two-tier rate assertion.** On a fitted mesh a
single-pair rate is tight enough to assert at 0.15 of slack. On the extension
path it is not: `Ω^h` is the union of background elements lying inside `Ω`, and
*which* elements those are is not a smooth function of `h`. At `k = 3` the error
is not even monotone in the mesh count — 2.02e-5, 3.03e-5, 3.88e-5 at
`n = 6, 7, 8` — and `{12,24,48,96}` is a worse sequence than `{8,16,32,64}`.
That is geometry, not the transfer: all four path families give the same
numbers. So `ExtensionConvergence` allows 0.30 per pair and asserts 0.15 on the
rate across the whole sequence.

**Newton is not monotone on a stiff source, so assert on the best triple, not on
every one.** Example 5 gives a clean four-step quadratic run; the GS-2 sources do
not. A typical history wanders for four to eight steps with observed orders of
0.02, 0.33, −0.37, −5.9 and *then* enters the quadratic regime and finishes
1e-9 → 1e-13 in two. §4.5 at `k = 2` even rises mid-run, 1.7e-2 → 5.3e-1 at
iteration 3, before recovering. Print the whole history; assert on the best
triple above the round-off floor.

**A self-convergence study on a rectangle cannot demonstrate `k+1`, and the cap
has nothing to do with the physics.** Measured on a *Solov'ev* source — constant
in `ψ`, `dF/dψ ≡ 0`, one Newton step — with homogeneous data on the benchmark
box, the self-difference rate is 2.00/2.86/2.96 in `ψ` and 1.88/2.25/2.18 in `q`:
flat at about 3 and 2.2 from `k = 2` on, with nothing nonlinear anywhere. That is
the `r² log R` corner term of a right angle — the solution sits in `H^{3−ε}` and
its gradient in `H^{2−ε}`, and no polynomial degree recovers it. The
exact-solution studies are immune because there the datum *is* the trace of a
smooth solution.

It is worse on a polygon approximating a curved boundary. GS-1 Example 6 on a
fixed 40-gon gives 2.12 in `ψ` at `k = 3`, against 1.995/3.000/4.000 for a
Solov'ev control **on exactly the same meshes** — the singular exponent at an
interior angle of `π − 2π/40` is `40/38 = 1.0526`, and interior pollution goes at
about twice that. **This is precisely the difficulty GS-2's curved-boundary
technique exists to remove**, and it is worth knowing before anyone designs
another fitted-polygon study.

**Mutation-test a suite you are relying on.** `ProfilesTests` and `SourceTests`
were checked by deliberately introducing fifteen defects — a dropped `r²`, `p'`
replaced by `p`, `μ₀` on the wrong term, the Solov'ev sign flipped, an
off-by-one in the interval lookup at a knot, `write()` truncated to six
significant figures — and confirming each was caught. That is a cheap way to
find out whether a green suite means anything, and worth repeating for the
convergence tests, where the risk of a test that passes regardless is higher.

Analytic solutions live in `tests/analytic/`, and they form a deliberate ladder
in how the source depends on `ψ` — which is to say, in what they demand of a
Newton Jacobian:

| fixture | source | `∂F/∂ψ` | what it catches |
|---|---|---|---|
| `Soloviev.hpp` | constant in `ψ` | `0` | the discretisation alone; Newton must converge in one step |
| `McCarthy.hpp` | linear in `ψ` | `T`, a nonzero constant | a Jacobian missing its mass term |
| `ManufacturedNonlinear.hpp` | `ψ²` and `e^(−ψ)` | varies | a Jacobian that is present but wrong |
| `SimilarityExponential.hpp` | `f₀e^{nψ}(1+εr²)` | `nF` | the same, against an *exact* rather than manufactured solution |

The last two are both nonlinear but are not redundant, and the difference is
worth keeping straight. **`ManufacturedNonlinear` is manufactured**: a convenient
`ψ` was chosen and `F` built to fit it, so its `F` is not of a form any physical
profile produces. **`SimilarityExponential` is exact**: the free function is
chosen — `f(u) = f₀e^{nu}` — and the solution follows from a similarity
reduction (Kaltsas & Throumoulopoulos; `refs/Refs.md`). So it tests the solver
against a nonlinear equation somebody might pose, rather than one reverse
engineered from an answer. It is also a cleaner shape: the whole `ψ`-dependence
is one exponential, so `∂F/∂ψ = nF` exactly, and at `n = 3` that exponential
varies by a factor of 29 across the benchmark rectangle.

The middle rung earns its place: with `∂F/∂ψ = 0` a Solov'ev run cannot tell a
correct Jacobian from an absent one, and in the nonlinear case the algebra is
messy enough to hide a factor. McCarthy's `∂F/∂ψ` is a single constant, so the
mass term is either there or it is not.

Each fixture checks its own transcription rather than trusting it: `deltaStarFD()`
recomputes `Δ*ψ` by central differences and the suite asserts it against `−f()`.
For McCarthy's eighteen-term Bessel and Neumann expansion that agrees to 3.6e-6,
and its analytic gradients match finite differences to 5e-9.

### And a rung above them all with no closed form at all: six machines, fixed boundary

**THE LADDER ABOVE IS ANALYTIC, AND THESE ARE THE RUNG BETWEEN IT AND THE WHOLE
FREE-BOUNDARY APPARATUS.** Every other machine-geometry case is free boundary —
the half-disc reaching the axis, the DtN coupling, the two borders, the moving
plasma edge — and the fixed-boundary examples are the fixtures above or one
768-element box. `examples/fixed-*.toml` are that rung: **six real
machines posed fixed boundary, 1,086 to 102,840 elements**, each with a
tabulated `p'` and `gg'` and an independent code's answer to check against.

**Ian's recipe, and it is what makes them a REFERENCE rather than only a source
of geometry.** Solve the machine free boundary in `freegs4e` at `257²`; fit MXH
to its `psi_n = 0.95` surface; hand MEQ that curve with `psi = 0` on it. `psi` is
defined only up to an additive constant, so that is the **same equilibrium in a
different gauge**, and the free solution shifted by the surface's flux is the
answer MEQ must reproduce. `tools/freegs4e-benchmark/make_case.py` is the
generator, `make_fixed.sh` the driver.

**AND `psi_n = 0.95` IS WHAT LIFTS THE ORDER CAP, WHICH IS THE WHOLE REASON
THESE EXIST.** On every free-boundary machine case `ConstrainPaxisIp` at
`alpha_n = 1.2` makes `p'` a fractional power of `1 − Psi` at the plasma edge and
the rate is capped at about **1.2** whatever the degree. At 0.95 that
singularity is outside the domain and the profiles are analytic across Γ — so
`psi*` reaches **`k + 2` on machine geometry**, measured at 3.15, 4.05 and 5.50
for `k = 1, 2, 3`. The separatrix is also excluded for a second reason worth
keeping: it passes through an X-point and has a **corner**, and MXH is a
truncated Fourier series that cannot turn one.

→ **[M-147](MEASUREMENTS.md#m-147)** — the six, their cost, their agreement
with `freegs4e` · the rate table · and the cure for
the three roots

**THIS IS THE FIXED-BOUNDARY COMPARISON AND NOT THE FREE-BOUNDARY ONE**, which
is worth saying because the machines are the same and the two are easy to
confuse. At `psi_n = 0.95`, a `257²` reference and twenty harmonics it reads
**5.0e-05 to 1.1e-04**; what limits it, in order as the grid and the harmonic
count rise, is the contour, then the fitter, then MEQ.

**`Normalised = true` REMOVES THE UPPER ROOT** rather than navigating around
it, so these need no seed. A ramp at 12× the axis height *does* reach the physical root, so the branch is reachable and the
selection is **not monotone in the amplitude**. `CLAUDE_FB.md`, *Root selection
is the finding, not the agreement*, carries both.

**They carry no conductors and that is structural.** Γ is the plasma edge, so
every coil is outside the computational domain and its whole influence is a
Dirichlet datum that is identically zero — `[conductors] Model` has nothing to
act on. A fixed-boundary case that **can** measure coil subtraction needs a
domain larger than the plasma, which is what `examples/coils-rectangle.toml` is
and why its split reads exactly 1.00×: that box is not graded to its coils.
`TODO` carries what is still owed.

`tests/convergence/MachineFixedBoundary.cpp` is the acceptance, and it drives
the **shipped binary on the shipped file** on purpose: what rots about an
example is the FILE, and a library-level fixture would re-implement the curved
path and notice none of it.
