# The mirror's band as a field-aligned inverse equilibrium

The user's decision of 2026-11-23: a mirror's field-line geometry is computed by
solving the equilibrium again inside the band in field-aligned coordinates. The
coordinates of each point, `X(ψ, σ) = (R, Z)`, are the unknowns. Tracing contours
of `ψ_h` and fitting each line is retired.

Not to be confused with `INVERSE-AND-RECONSTRUCTION-PLAN.md`, which is about
reconstructing an equilibrium from measurements.

## 1. Why

- **The extraction costs more than the solve it follows.** Its least-squares
  Chebyshev fit costs samples × modes². On GF1 at k = 3 it takes 103 s, 883 s and
  1664 s at L0, L1 and L2. On MaNTA's loop mesh (57k elements) it ran for over
  three hours (`TODO`, *The mirror's field-line extraction*).
- **It reads the solution's kinks.** Fitted geometry inherits `q_h`'s face jumps
  and `q̃`'s gradient kinks. M-SESSION-8 measured V′ departing from smooth by
  1e-8 before B was read from `q̃`, and the Ω table 11× over contract after.
- **Its derivative is a code path of its own.** MC-6 planned dual numbers through
  about 1000 lines: root finds, end clips, fits in moving abscissae.
- **The literature diagnosed this in 1980.** DeLucia, Jardin & Todd
  (`refs/InverseEquilibrium.pdf`, J. Comput. Phys. 37, 183) note that contouring
  a real-space solution is limited by "truncation error in the original (x, z)
  solution and in the contouring". An inverse solve satisfies its own discrete
  equations to an arbitrarily small tolerance. The same point is made by Hicks,
  Dory & Holmes (`refs/HicksDoryHolmes.pdf`, Comput. Phys. Rep. 1, 373) and by
  Takeda & Tokuda's review (`refs/TakedaReview.pdf`, §4.2–4.3).
- **The mirror's band is the easy case for an inverse method.** There is no
  magnetic axis in [α, 1 − α]; the axis singularity is the main difficulty in all
  three papers. The domain is a logically rectangular strip.

## 2. The problem

### Coordinates
- **ψ itself is the radial coordinate**, on [ψ_a, ψ_b]. ψ_a and ψ_b are the band
  edges, ψ_N = α and 1 − α. The labels ψ_inner and ψ_bnd are held during the
  inverse solve; they come from the HDG solve. So ψ_N is a fixed affine map of ψ,
  and no flux normalisation is solved for.
- **σ ∈ [−1, 1] is each line's normalised total arc length.** σ = ±1 are the
  line's two ends, at the throat polygons. The condition is
  `R_σ² + Z_σ² = (L(ψ)/2)²`, i.e. `∂_σ(R_σ² + Z_σ²) = 0` in the interior.
- **MaNTA's s (DM6)** is the arc length from Z = 0, normalised per half. Because
  arc length is uniform in σ, s is piecewise linear in σ on each half: s = 0 at
  the σ₀(ψ) where Z(ψ, σ₀) = 0. MaNTA's nodes are found by evaluating the series
  at the mapped σ. On an up/down-symmetric line σ₀ = 0 and s = σ, so MaNTA's CGL
  nodes are the solver's.

### The equations
Let D = R_ψ Z_σ − R_σ Z_ψ, and 𝒥 = R D (the axisymmetric volume Jacobian per 2π).
Then:
- ∇ψ = (Z_σ, −R_σ)/D;
- ∇σ = (−Z_ψ, R_ψ)/D;
- |∇ψ|² = (R_σ² + Z_σ²)/D²;
- ∇ψ·∇σ = −(R_σ R_ψ + Z_σ Z_ψ)/D².

The inverse Grad–Shafranov equation, the form of DeLucia (3a), is

    (R/D) [ ∂_ψ( (R_σ² + Z_σ²)/(R D) ) − ∂_σ( (R_σ R_ψ + Z_σ Z_ψ)/(R D) ) ] = F(ψ, R, σ).

F is MEQ's source in its sign convention. For the rotating mirror it depends on R
through the centrifugal factor, and on σ through MaNTA's φ(ψ_N, s) (DM3), which is
defined in these very coordinates. Under anisotropy (AN-*), the operator's
coefficient carries (1 − Δ), as in the real-space form.

Per interior node there are two equations, the inverse GS and the arc-length
condition, for the two unknowns R and Z. L(ψ) is not an unknown: it is
`∫ |X_σ| dσ`.

### Boundary conditions: fixed boundary, all four sides from ψ_h
- **ψ = ψ_a and ψ = ψ_b:** the node lies on HDG's band-edge contour,
  `ψ_h(X) = ψ_{a,b}`, and the arc-length condition holds along the edge.
- **σ = ±1:** the node lies on the throat's end curve (the field-fitted polygon,
  CE-8), `E_±(X) = 0`, and on its flux surface, `ψ_h(X) = ψ`.

ψ_h enters only on the boundary: four curves, no interior reading. The interior
is smooth by construction, so no kink of q_h or q̃ reaches a slot.

### Discretisation (the user's choice)
- **Chebyshev on CGL nodes in σ**, and **Chebyshev in ψ**: collocation, with
  unknowns R and Z at the tensor nodes. The ψ count and the σ count are
  parameters with derived defaults, tested off-default (no hard-coded orders).
- **If Chebyshev in ψ fails** (insufficient smoothness across the band), use
  high-order elements in ψ with Chebyshev kept in σ.
- **A first size:** 33 × 65 × 2 ≈ 4.3k unknowns. A dense Newton step is about a
  second, and the Kronecker structure allows better. Measure before optimising.

### The solve
- **One Newton,** with an exact Jacobian: the collocation equations differentiated
  in R and Z, and F's R-slope exact (`fInsidePlasmaSlopes`). No outer
  metric/flux alternation, unlike all three papers.
- **Warm start:** ψ_h's contours at the nodes, which are root finds of ψ_h along
  rays at the σ nodes (no fit). Across a MaNTA session, the previous snapshot's X
  is the warm start.
- **The cross-check is built in.** HDG and the inverse solve are two
  discretisations of one equilibrium. In the band their difference is HDG's
  discretisation error, so report it.

### What comes out
Every MaNTA slot (DM4) is algebraic in X and its spectral derivatives at the
nodes:
- R_j, Z_j at the nodes;
- |B_pol| = |∇ψ|/R = |X_σ|/(R |D|);
- B_mid and R_mid at σ₀, and the throat B and R at σ = ±1;
- V′ = dV/dψ = 2π ∫ R |D| dσ (Clenshaw–Curtis);
- L∥ per half;
- dR/dV at fixed s.

### Tier 1
E′ is the derivative of X with respect to MEQ's state and MaNTA's inputs:
- **Through the boundary data:** ψ_h on the four boundary curves, one root's
  derivative per boundary node.
- **Through F:** the profiles, φ, and the held labels.

Each direction is one solve with the inverse system's Jacobian, which is already
factored at convergence. This replaces MC-6's dual-number differentiation of the
extraction.

## 3. Stages

| | | acceptance |
|---|---|---|
| **IE-0** | Solov'ev or a manufactured X(ψ, σ) in a box: the inverse operator and the collocation | spectral convergence of R, Z against the closed form in both counts; the Jacobian against central differences |
| **IE-1** | The fixed-boundary solve on a shipped mirror, warm from ψ_h | converges in a few Newton steps; X against ψ_h's contours at HDG's error, converging as HDG refines; spectral convergence in the counts at fixed boundary data |
| **IE-2** | The slots, replacing the extraction in the session (MC-1) and in the file output | each slot against the extraction at the extraction's own accuracy, run once as a bespoke cross-check (never the ladder); cost against the extraction on GF1 L0 to L2 and MaNTA's mesh |
| **IE-3** | Smoothness (MC-2's contract) | noise and departure within contract, with no kink (there is no interior reading of ψ_h) |
| **IE-4** | E′ and E′ᵀ | against central differences; the dot-product test; cost per direction |
| **IE-5** | Asymmetric lines | σ₀ ≠ 0, MaNTA's per-half s, on an asymmetric fixture |

Every stage runs in both builds, with the same tests and bounds (5e-7 for final
quantities).

## 4. Tokamaks: the same solve on an annulus (the user, 2026-11-23)

The same inverse solve serves a tokamak's closed surfaces, minus the axis.
- **The domain is the annulus ψ_N ∈ [0.05, 1].** The inner boundary is the
  surface at ψ_N = 0.05, found from ψ_h. Near the axis that surface is close to
  a circle (an ellipse in general).
- **The axis singularity never enters the solve.** It is the main difficulty in
  all three papers.
- **The angle coordinate is periodic.** It takes Fourier modes (as in AXE and
  VMOMS) in place of Chebyshev. Its condition is a choice of Jacobian, e.g.
  equal arc or straight field line (DeLucia's 𝒥 ∝ x^m ψ^n, AXE's D = J(ρ)R^l).
- **The ψ direction** takes Chebyshev, or elements if Chebyshev fails, as for
  the mirror.
- **Inside ψ_N = 0.05**, the near-axis quantities come from ψ_h's local
  expansion, as the located axis gives them today.
- **Open:** a diverted boundary at ψ_N = 1 has an X-point where |∇ψ| = 0, so
  the map degenerates there (D → 0). Treat the band as [0.05, 1 − δ], or follow
  the papers' separatrix treatments (Shumaker's, cited by Hicks, Dory & Holmes).
  A limited boundary has no such point.

This would replace tracing and contour fitting for tokamaks too (FluxFamily,
the flux-surface extraction). It waits until the mirror stages, IE-0 to IE-5,
have settled the method.

## 5. Open questions, each with the measurement that settles it

- **Is ψ smooth enough across the band for Chebyshev?** IE-1's coefficient decay
  in ψ answers it; elements are the fallback.
- **The throat corner.** The ends are polygons (CE-8). A polygon end makes
  σ = ±1 a piecewise-linear curve, so the corner nodes may cost spectral
  convergence. Measure it in IE-1. Remedies include a smooth fitted end and
  graded end nodes.
- **D's sign and lower bound.** The map must stay one-to-one. Assert D > 0 at
  every node, and refuse by name if it fails.
- **Where the band meets the cut rule.** In the band the inverse solve is
  independent of the cut rule. The labels stay HDG's.
- **Single precision.** Spectral differentiation amplifies round-off by about the
  number of nodes squared. Measure IE-0's floor in single before choosing counts.
