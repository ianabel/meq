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
  three hours.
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
  magnetic axis in the band; the axis singularity is the main difficulty in all
  three papers. The domain is a logically rectangular strip.

## 2. The problem

### Coordinates
- **ψ itself is the radial coordinate**, on [ψ_a, ψ_b]. ψ_a and ψ_b are the band
  edges, the labels ψ_inner and ψ_bnd, ψ_N = 0 and 1. They are held during the
  inverse solve; they come from the HDG solve. So ψ_N is a fixed affine map of ψ,
  and no flux normalisation is solved for.
- **σ ∈ [−1, 1] is each line's normalised total arc length.** σ = ±1 are the
  line's two ends, at the throats. The condition is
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

    (R/D) [ ∂_ψ( (R_σ² + Z_σ²)/(R D) ) − ∂_σ( (R_σ R_ψ + Z_σ Z_ψ)/(R D) ) ] = −F(ψ, R, σ).

The bracket is Δ*ψ, and F is MEQ's source in its own sign convention, −Δ*ψ = F
(`Source.hpp`). For the rotating mirror it depends on R
through the centrifugal factor, and on σ through MaNTA's φ(ψ_N, s) (DM3), which is
defined in these very coordinates.

**Under an anisotropy** (`InverseBandProblem::law`, `ANISOTROPY-PLAN.md` AN-7e)
each term of the bracket carries 1 − Δ inside its derivative, as the real-space
form does. Δ is a function of ψ, R, Z and B, and B = |∇ψ|/R is the map's own, so
nothing is solved for at a node; its slopes in R, Z and B go into the exact
Jacobian.

Per interior node there are two equations, the inverse GS and the arc-length
condition, for the two unknowns R and Z. L(ψ) is not an unknown: it is
`∫ |X_σ| dσ`.

### Boundary conditions: fixed boundary, all four sides from ψ_h
The boundary flux is ψ̃ + ψ_c: ψ̃ is the continuous flux the extraction roots
(`ContinuousField.hpp`, degree k + 2), ψ_c the conductors' exact flux under the
split. Its gradient is ψ̃'s own, not q̃, so the boundary rows' Jacobian is
exact.
- **ψ = ψ_a and ψ = ψ_b:** the node lies on the band-edge contour,
  `ψ̃(X) + ψ_c(X) = ψ_{a,b}`, and the arc-length condition holds along the edge.
- **σ = ±1:** the node lies on the throat's end curve z = g(R) (a box's
  end, the plane |z| = AxialEdge; the band takes any polygon or spline end,
  `meq::polygonEnd()`, `meq::splineEnd()`), and on its flux surface. The corners take the ends' two conditions.

The boundary flux enters only on the boundary: four curves, no interior
reading. The interior is smooth by construction, so no kink of q_h or q̃ reaches
a slot.

### Discretisation (the user's choice)
- **Chebyshev on CGL nodes in σ**, and **Chebyshev in ψ**: collocation, with
  unknowns R and Z at the tensor nodes (`src/meq/InverseBand.{hpp,cpp}`,
  `meq::solveInverseBand()`). Each direction is a `BandAxis` (nodes, a
  differentiation matrix, periodic or not), so the angle's basis is a choice and
  a periodic one drops the ends' rows (§4).
- **σ is two Chebyshev domains, split at the midplane σ = 0** (the user's
  decision; `InverseBandOptions::sigmaDomains`, derived 2), patched C¹: each
  interface is a pair of nodes whose rows are X and X_σ continuous, on an edge as
  inside, so the edge's node there sits off the contour by the σ interpolant's
  error (→ **[M-690](MEASUREMENTS.md#m-690)**). CGL's clustering then sits at the midplane, where
  a rotating mirror's current bends every line, as well as at the throats: GF1's
  current bends its lines within a few centimetres of z = 0, which one domain does
  not resolve (Newton does not converge at 33 nodes or fewer, and 65 leave
  1.3 mm), and two do from 25 nodes a half (→ **[M-580](MEASUREMENTS.md#m-580)**).
  **σ per half is MaNTA's s (DM6)**: on an up–down symmetric line σ = 0 is the
  midplane and each half's σ its normalised arc length, so the band's nodes on
  each half are MaNTA's CGL nodes; on an asymmetric line each half's own
  normalisation, the midplane pinned at σ = 0, is IE-5's. One domain remains an
  option.
  **A machine marked its own image** (`[conductors] UpDownSymmetric`) has its band
  solved on the upper half alone, `Z = 0` and `R_σ = 0` at `σ = 0`: the interface's
  C¹ on a line that is its own image (→ **[M-788](MEASUREMENTS.md#m-788)**).
- **The counts are derived from the coefficient tails** (`meq::solveInverseBand(
  problem, options, rays )`): each direction's count starts at 9 and goes
  n → 2n − 1, nesting the CGL nodes, warm from the last rung, until its tail —
  the largest coefficient over its top quarter of degrees, over the extent — is
  below 1e-2 of the 5e-7 target (a slot differentiates X once, and reads about
  20× X's tail on the closed form), or stops falling fourfold, or reaches 65.
  A direction also stops where the data are the limit: a rung's gap to the
  boundary flux's contours that held within a quarter of the last rung's is
  HDG's error, not the band's truncation, and a direction whose tail is below a
  tenth of it is resolved past what HDG can tell. **The run's own band, whose
  lines are delivered, stops on what they deliver**: a direction is refined
  until every delivered quantity moves by at most `[accuracy]
  BandDeliveredShare` of `Target` from the last rung, since the tail
  under-reads the delivered error by four to five orders
  (→ **[M-663](MEASUREMENTS.md#m-663)**). Every direction reaches its
  second rung, 17, before its tail is read: a first rung's few coefficients
  under-read the truncation, by 150× in a slot on the closed form. Past that a
  rung refines one direction, the one with the larger tail, since doubling both
  costs the LU 64×. Each is a
  parameter, tested off-default (→ **[M-581](MEASUREMENTS.md#m-581)**). A
  session freezes the counts it settled at (`MirrorGeometry::bandPsiNodes`,
  `bandSigmaNodes`, `bandSigmaDomains`).
- **A cold band's Newton step is one dense LU.** An interior equilibrium row couples every
  unknown, since ∂_ψ acts on a quantity built from X_σ: the Jacobian is 47% full
  at 33 × 65, so a sparse direct solve has no structure to exploit. The LU is
  66% to 90% of a band solve on one thread. It runs on `InverseBandOptions::
  threads` threads, derived from the OpenMP budget: LAPACK's algorithm
  blocked by hand, handed in through `InverseBandOptions::denseSolver`, each
  tile of 192 columns updated by sequential BLAS calls on one thread, so the
  band is the same bits at every thread count; Eigen's, the MFEM-free
  default, serial (→ **[M-614](MEASUREMENTS.md#m-614)**). The assembly and the rows'
  scaling share the nodes over the same threads, each σ sum over its own
  domain. The last step's LU is kept with the answer (`InverseBandSolution::
  solveJacobian()`): a tangent or an implicit-function solve (IE-4) reuses it
  and factors nothing (→ **[M-579](MEASUREMENTS.md#m-579)**,
  **[M-584](MEASUREMENTS.md#m-584)**).
- **At fixed counts a state's band factors nothing.** By default
  (`MirrorBandNewtonKrylov`) it starts from the last state's band and each
  Newton step solves J d = −r by GMRES, J v a forward difference of the
  residual, right-preconditioned by the last band's kept LU; a step whose
  GMRES misses its cap (`MirrorBandKrylovIterations`, derived from the
  size, `inverseBandKrylovCap()`) refactorises there, and that LU
  preconditions the rest. The kept factors are then another state's, so a
  tangent asked of the band refactorises at its answer first
  (`refactorInverseBand()`, in `Run::mirrorFamilyTangent()`). The
  triangular sweeps are threaded by hand as the LU is, the same bits at
  every thread count (→ **[M-667](MEASUREMENTS.md#m-667)**,
  **[M-668](MEASUREMENTS.md#m-668)**).

### Elements in ψ (the user, 2026-12-16)
The user's choice: hp elements in ψ inside the band, σ kept Chebyshev, built
beside the Chebyshev ψ axis and selectable (`InverseBandOptions::psiBasis`,
`[output] MirrorBandPsiBasis`), Chebyshev the default until the measurements
below decide. The reason is M-692: Chebyshev in ψ converges spectrally on
smooth data and does not converge on kinked data (the edge lines' dV′/dψ on the
circle with ψ̃-like face kinks, and gf1-jump's density taper), and its dense LU
grows as (N_ψ N_σ)³.
- **The elements.** The ψ axis is a `BandAxis` of E domains, each p + 1 CGL
  nodes (`psiNodes` is then the nodes per element, as `sigmaNodes` is per σ
  domain). p is the ladder's, from `startNodes`; it is tested off the default.
  An interface is a pair of lines at one ψ, each its own element's, so the ψ
  derivative matrix is block-diagonal. Collocation patched C¹ at the
  interfaces converges as h^(2⌊p/2⌋), not h^(p+1) (a 1-D check, and the closed
  form's h study in `InverseBandTests`: orders 2.0, 2.2, 4.0, 4.3 at
  p = 2, 3, 4, 5), so p is even: the default start, 9 nodes, and n → 2n − 1
  keep it so. The band starts from `psiElements` equal elements, derived
  (`maxNodes` − 1)/(`startNodes` − 1), 8 at the defaults: as many start-count
  elements as the cap's one domain spans; an equal edge within a quarter
  spacing of a kink's is dropped.
- **Element edges on the data's kinks.** The problem names them
  (`InverseBandProblem::psiKinks`, a ψ and the size of the kink): the labels,
  where F jumps, and the knots of the band tables. A label lies on the band's
  edge on a mirror (the band is the whole plasma), so it is an edge already. A
  table knot is an element edge where the table's second derivative jumps by
  more than `kinkThreshold` of its largest slope over the band; derived: the
  accuracy target. A Hermite table's knots are each a jump in F′, so X_ψψψ
  jumps there. gf1-jump's 1025-knot tables give 25 such knots at each end, in
  the taper (relative jumps 1e-3 to 0.13; the rest are below 1e-4); the
  shipped mirrors' tables give none (below 1e-5), so their band starts as one
  element; a MaNTA session's face-knot table gives every face.
- **The edges, given** (`InverseBandOptions::psiEdges`, `[output]
  MirrorBandPsiEdges`, a session's `band_psi_edges`): fractions of the band,
  then all of the edges, and the ladder refines p alone. A MaNTA session's
  are MaNTA's faces, which `meq.manta` hands over under `MirrorBandPsiBasis =
  "elements"`. A session's decisions hold the edges with the counts: every
  state, tangent, adapted generation and restart from its `.nc` is on them.
- **The interface rows.** X is C¹ in ψ across a kink of F: ψ is C¹ in (R, Z)
  and the jump is in ψ_nn alone, so the lines' curvature, and with it the
  tangential slip of X_ψ, are continuous; X_ψψ is what jumps. So, as at σ's
  interface: the right line's nodes are the left line's (X continuous), and
  the left line's interior nodes carry X_ψ continuous, each side by its own
  element. The left line keeps its own rows where it has them: on an end, the
  end's two conditions; on σ's interface, σ's two rows. There X_ψ's
  continuity is not imposed, as X_σ's is not at the edges' σ interface.
  Of X_ψ's two components, the rows impose the one the equation is in
  conservation form for: D = R_ψ Z_σ − R_σ Z_ψ continuous (the flux through
  the line, |X_σ|²/(R D), with X_σ already continuous), beside the line's own
  arc-length row; X_ψ continuous in full in place of the arc length gave the
  same error to three digits on the closed form. The left line carries no
  equation, and its element's derivatives there are the poorer (10 to 300
  times on the closed form, M-694), so a line read on an interface takes the
  right element's.
- **The Jacobian is stored by line windows.** Each row holds the columns of
  the lines its node couples to: its element's, and on an interface's left
  line both elements'. One ψ domain is the dense matrix, entry for entry, so
  Chebyshev's path and its LU are unchanged.
- **The LU: static condensation over the elements, threaded.** Each element's
  interior lines (all but its interface lines) are eliminated by a dense LU
  with partial pivoting; the interface lines' Schur complement is
  block-tridiagonal, one interface line (2 N_σ unknowns) a block once the
  right line is substituted by the left, and is factored by a block LU, each
  diagonal block pivoted. The solve, the transposed solve (the adjoint) and
  the kept factors serve the Newton, Newton–Krylov and the tangents as the
  dense LU does (`BandDenseSolver`).
  **Parallel width:** the unit is one element's condensation: a dense LU of
  m = 2 N_σ (p − 1) unknowns, its coupling solves (4 N_σ right-hand sides) and
  its Schur products, (2/3) m³ + 8 N_σ m² + 32 N_σ² m flops and
  m² + 12 N_σ m doubles. There are E units, independent, each on one thread
  with sequential BLAS, summed in element order: the same bits at every thread
  count. What stays serial is the interface chain, E − 1 blocks of 2 N_σ at
  about 5 (2 N_σ)³ flops each. At N_σ = 66 (33 a σ domain) and p = 8:
  m = 924, 1.1e9 flops and 13 MB a unit; E = 51 (gf1-jump's taper) is 5.6e10
  flops over 51 units and 5e8 serial, the line-window Jacobian 0.7 GB; the
  dense LU at 65 × 66 nodes is 4.2e11 flops on 0.6 GB, at 129 × 66 3.3e12 on
  2.3 GB. Per unit the cost is fixed by p and N_σ, so the work is linear in E.
- **The ladder in ψ: two directions, h and p.** With the delivered stop
  (`InverseBandOptions::delivered`), ψ is two directions beside σ: **p**, every
  element's nodes n → 2n − 1 (nested), and **h**, each edge element halved,
  a geometric grading toward the band's edges (`psiEdgeSplits`, the ratio
  `psiEdgeRatio`, derived 1/2, capped at `maxEdgeSplits`, derived log₂ of
  `maxNodes − 1`). Each rung's delivered change is charged to the direction
  that rung refined, and the unresolved direction with the larger change is
  refined next, as the two directions are today. The tails' stop (no
  delivered) refines p alone, on the largest element's tail. An element
  starts at 5 nodes, and no rung is taken whose elements' LUs are over twice
  one domain's at the cap in both directions, about 11 GB at 65: a direction
  that would is held there, and the stop says it is unmet.
- **The tangent holds the edges as fractions of the band.** A kink is a
  profile's knot in the profiles' argument Ψ, so it moves with the levels:
  the tangent to a change of the levels keeps each edge's place in the band,
  and its finite-difference check moves the kinks with the levels.
- **What the measurements say (M-694).** On kinked data the elements
  resolve what Chebyshev cannot (gf1-jump's edge lines' dV′/dψ: elements
  agree to 1e-5, Chebyshev at its cap 1e-3 away); on smooth data Chebyshev is
  cheaper for the same error, and equal elements leave the band's edge layer
  to the edge splits. At 1e-4 neither basis closes the delivered stop at the data's own
  error: σ, which both share, converges algebraically in dL/dψ and dz/dψ
  (σ33's error ~9e-5 and 1.5e-4 on the shipped mirrors), and its 17-to-33
  change understates it 2 to 3 times.
- **At a session's fixed counts, edges at the faces (M-829):** 7 nodes an
  element on 8 cells hold every line slot to 1e-4, dV′/dψ included, for about
  the time of 25 in one domain, which is 2e-2 away in dV′/dψ and at 65 still
  8e-3. From 16 cells 5 nodes are within 4e-4.
- **Open:** σ's algebraic rate in dL/dψ and dz/dψ, which caps both bases at
  tight targets; whether elements are a MaNTA session's default (Chebyshev at
  25 is); p per element, which edges at the breaks leave little to gain from,
  every element then converging alike; the equation on the interface's left line, and the
  penalty for a line on an interface on gf1-jump (1e-4 at 9 nodes, not
  explained); edges at the breaks of a closure's own tables, which are given
  by hand; single precision (deferred by the user).

**The measurements that decide** (MEASUREMENTS, before any default changes):
on gf1-jump a14 (MB-1's `k3-h0.1-a14`, `--mesh-ready`), both shipped mirrors
(`examples/mirror-rotating.toml`, `examples/mirror-three-species.toml`) and
the circle study (`printEdgeDerivativeConvergence`, the exact, kinked-flux
and table arms), Chebyshev in ψ against elements: the delivered groups' error
(against the closed form on the circle, against the finest rung elsewhere)
against seconds and peak memory, at `[accuracy] Target` 1e-3 and 1e-4. And
whether the delivered stop closes, below its cap, at the data's own error: the
rung where the change stops falling as the band refines, ψ̃'s gap to its
contours (the ladder's `gap`) beside it.

### The solve
- **One Newton,** with an exact Jacobian: the collocation equations differentiated
  in R and Z, and F's R-slope exact (`fInsidePlasmaSlopes`). No outer
  metric/flux alternation, unlike all three papers.
- **Warm start:** the boundary flux's contours at the nodes, from root finds
  and no fit (`meq::inverseBandWarmStart()`): each line's end nodes along its
  end curve, each interior node along the horizontal ray at the σ node's own
  height between its line's ends. From there Newton takes three full steps on
  the rotating mirror and four on GF1, quadratic. A given start replaces the
  rays (`Run::InverseBandRequest::startRadius`), which is how a MaNTA session's
  previous X is used.
- **D's sign is the map's orientation**, inner edge to outer and lower end to
  upper: D (ψ_b − ψ_a) > 0 at every node of the start and the answer, or the
  solve is refused by name. Only a step that would fold the map is damped.
- **Single precision.** The Newton runs in double in both builds; its working
  precision is a choice only so that single's floor could be measured (a few ε
  of the extent, not N²ε, M-579). A single build's ψ̃ is float, and the derived
  step tolerance is the data's round-off, 64 ε of it (`dataEpsilon`).
- **The cross-check is built in.** HDG and the inverse solve are two
  discretisations of one equilibrium. In the band their difference is HDG's
  discretisation error, so report it.

### What comes out
The geometry slots (DM4) are algebraic in X and its spectral derivatives, at
any line (`meq::inverseBandFamily()`, into `MirrorGeometry`, column for column
the traced extraction's). B and what reads |∇ψ| are MEQ's continuous flux q̃ at
the line's own points (the user, 2026-11-26). q_h jumps across element faces, so
B_j jumped as a node crossed one (MC-6); q̃ is single-valued there. Under a held
plasma's anisotropy q̃ is (1 − Δ)∇ψ/R's, and B and its gradient are what its
pressure makes of it (`PressureSource::fieldOf()`):
- R_j, Z_j at the nodes;
- dR/dV at fixed s from q̃: (a n + c t)_R / V′, with a = 1/|∇ψ| = 1/(R|B|) read
  from q̃. n and t are the line's normal and tangent, and c is pinned on the
  box's end (X_ψ·(−g′, 1) = 0) and on the midplane (Z_ψ = 0), then integrated
  along each half, c_s = a κ|X_s| + L_half′. Off the map, its ψ-derivative at
  the band's edge lines amplifies round-off by about N² (→ **[M-591](MEASUREMENTS.md#m-591)**);
- |B_pol| from q̃ at each node, B_mid at σ₀, and the throat B extrapolated
  from inside the box, where the field converges faster than beyond the
  support. Off the map, |X_σ|/(R |D|) amplifies the data's
  round-off by about N²: 1e-4 to 1e-3 in single (→ **[M-589](MEASUREMENTS.md#m-589)**);
- R_mid at σ₀, the throat R at σ = ±1;
- V′ = dV/dψ = 2π ∫ R |D| dσ (Clenshaw–Curtis);
- L∥ per half;
- dR/dV at fixed s, σ₀'s motion carried;
- V, π ∫ R² Z_σ dσ and the ends' caps, measured from the inner label's own line,
  ψ̃'s contour there by the band's rays: the one reading of ψ̃ off the band's
  boundary, for one scalar, as the extraction measures it.

A label of any of the six (Ψ, ψ_N, √ψ_N, ψ, R_mid, V) names its own line
(`meq::bandLabelToPsiN()`): exact for the flux labels, Newton on the band's own
R_mid(ψ) and V(ψ) otherwise. No line is interpolated between.

### Tier 1
E′ is the derivative of X with respect to MEQ's state and MaNTA's inputs:
- **Through the boundary data:** ψ_h on the four boundary curves, one root's
  derivative per boundary node.
- **Through F:** the profiles, φ, and the held labels.

Each direction is one solve with the inverse system's Jacobian, which is already
factored at convergence (`InverseBandSolution::solveJacobian()`), and its
transpose one transposed solve on the same factors (`meq::inverseBandTangent()`,
`meq::inverseBandTangentTranspose()`). This replaces MC-6's dual-number
differentiation of the extraction. The counts are frozen and δX is at fixed
node index, the ψ nodes riding the edge levels. The levels' column of R_data is
exact: the flux rows' −w_i, the interior rows' g·div/Δ (X_ψ scales as 1/Δ, Δ
= ψ_b − ψ_a, and g·div as Δ), and F_ψ w_i, from the problem's
`sourcePsiSlope`.

The slots' tangent (`meq::InverseBandFamilyTangent`) is built once per state,
a small dense matrix per line, and applied to any number of directions, with
its transpose on the same matrices. A line at fixed ψ_N sits at a fixed place
across the band, so it rides the levels too.
- R_j, Z_j, R_mid: δX at the point plus X_σ δσ, with δσ₀ = −δZ(σ₀)/Z_σ and each
  node's σ_j moving as (1 ± s_j) δσ₀.
- B at every point it is read: q̃'s own state derivative there, given at the
  tangent's read points, plus ∇q̃ times the point's motion. The throats are
  the same extrapolation of three points inside, differentiated.
- dR_mid/dψ (DM4's dR_mid/dx, times dψ/dx) off the map, R_ψ + R_σ σ₀′ at σ₀:
  the midplane node's own dX/dψ, so R_mid and dR_mid/dx are the s = 0 node's
  R_j and dR_j_dx to the bit, and their directions to round-off
  (→ **[M-611](MEASUREMENTS.md#m-611)**).
- V′ from δX and δX_ψ, the ψ scale's motion with the levels included, since V′
  stays the band's; L per half from δ|X_σ| and δσ₀.
- dR/dV is not a DM4 slot and is not linearised.

MC-7 reads MaNTA's φ(ψ_N, s) at points (R, Z) inside the band:
`meq::bandCoordinatesAt()` inverts the map by a 2×2 Newton per point, its stop
a thousandth of the accuracy target. `meq::BandCoordinatesTangent` gives
(δψ, δσ) at fixed (R, Z), −[X_ψ X_σ]⁻¹ δX plus the levels' motion of ψ, and its
transpose.

## 3. Stages

| | | acceptance |
|---|---|---|
| **IE-0** | **done** — a closed form in a box (concentric circles cut by tilted ends, non-orthogonal): the inverse operator and the collocation, `InverseBandTests` | geometric in each count to 1e-12; the value to 1e-10; the Jacobian against a ladder of central differences; single's floor at a few ε (→ **[M-579](MEASUREMENTS.md#m-579)**) |
| **IE-1** | **done, on two σ domains by default** — the fixed-boundary solve warm from ψ̃, `MirrorInverseBand`, `Run::inverseBand()` | three (GF1: four) quadratic Newton steps; X against ψ̃'s contours at HDG's error, falling at HDG's rate; geometric in the counts at fixed boundary data down to the boundary data's own smoothness. **Red on the whole band**: the shipped mirror's nodes lie 3.9e-7 m from `ψ̃`'s contours against 3e-7 (`theShippedMirrorsBandSolvesWarmFromItsContours`, → **[M-580](MEASUREMENTS.md#m-580)**; `TODO`, *A mirror's band from label to label*) |
| **IE-2** | **done**, in the file output, `Run::mirrorSurfacesAt()` and a session's snapshot — the slots, `meq::inverseBandFamily()`, the counts derived from the tails, `MirrorInverseBand`'s `theMirrorFamilyIsReadOffTheBand` | each slot against the extraction at the extraction's own accuracy, run once as a bespoke cross-check (never the ladder); cost against the extraction (→ **[M-581](MEASUREMENTS.md#m-581)**) |
| **IE-3** | **done** — smoothness (MC-2's contract), `SessionSmoothness`'s `theMirrorIsSmoothInItsTables` | noise and departure within contract, with no kink (there is no interior reading of ψ_h) |
| **IE-4** | **built** — E′ and E′ᵀ, down to the band's data, held to 2e-9 of each slot's scale by `MirrorFamilyTangent` on the session band (M-821). Owed: E′ᵀ carried to the HDG state, and single | against central differences; the dot-product test; cost per direction |
| **IE-5** | **done** — asymmetric lines, `MirrorGeometry`'s `theSolvedAsymmetricFamilyConvergesOnTheTracedField` | σ₀ ≠ 0, MaNTA's per-half s, on an asymmetric fixture |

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

- **The throat's ends are the planes** (the user's decision, M-691): a box's
  ends are |z| = AxialEdge, meshed to the arc, so the band's lines meet no
  vertex. On the shipped mirrors and the adapted gf1-jump case the ψ tails
  fall to 1e-10 to 1e-13 and the end columns are spectral to 1e-12. A vertex
  where the lines meet an end holds the ψ counts at 5e-8 to 1.5e-7 m and puts
  the delivered stop at its cap (M-580, M-690); with bent ends, a line read
  between ψ nodes misses its end by 2.8e-5 m (M-585), and the natural cubic
  spline through the vertices (`meq::splineEnd()`, `BandEnds::smooth`) is
  geometric to 9e-10 m but its third derivative jumps at its vertices (M-589).
- **Where the edge lines' dV′/dψ stops converging** (M-692): with the plane
  ends and the C¹ edge-interface node, the remaining refinement change on
  gf1's edge lines follows the density tables' taper knees, not the band.
  Elements in ψ resolve them (*Elements in ψ*, §2; M-694).
- **Why σ converges algebraically**, in the delivered `dL/dψ` and `dz/dψ`: at
  1e-4 neither ψ basis closes the delivered stop, since both share σ. **First,
  by the user's decision, before more on ψ.**
- **ψ is smooth enough for Chebyshev** in the band: geometric in the interior
  (M-580). The data's own kinks are the open floor (M-692).
- **Where the band meets the cut rule.** In the band the inverse solve is
  independent of the cut rule. The labels stay HDG's.
- **A device route.** The band is a small dense problem on the host: its LU is
  LAPACK's, its assembly threaded beside it, and the boundary flux is read at
  its boundary nodes (a few hundred points per Newton step, located by
  `meq::PointLocator`), not over the HDG mesh. Whether a run under a Device wants the LU on it (cuSOLVER) is a
  timing question; a session refuses a Device.
