# CLAUDE_DECLINED.md

**WHAT MEQ DECIDED AGAINST, ONE LINE EACH.** Every route considered and not
taken — declined, reverted, deferred or out of scope — with the reason it is
not taken. **Read it before proposing a route**, since most obvious ones are
here. The companion that owns the subject keeps the argument where it still
matters; this file keeps the verdict.

**Entry titles are stable references** (other files point here as
`CLAUDE_DECLINED.md`, *<entry title>*), so do not rename them. A route that is
later built is not declined: delete its line. **Before reopening one, say what
has changed** — a new library, mesh or case can move a cost.

## Newton, globalisation and solver selection

* **Border scaling: a per-border ruler for the bordered merit** — reverted. A
  merit scale per border (BS-1) closes none of the six cold bordered failures
  and moves which equilibrium three of them report; continuation in `μ₀ I_p`
  fails at every ramp step. The X-point relocation cap (BS-5) is built, on the
  retry rung.
* **A backtracking line search on the full residual** — reverted. It makes
  every case worse, the converging ones included: each creeps by about 1% a
  step to the iteration cap.
* **Deuflhard's natural monotonicity test as the bordered loop's step
  acceptance** — declined. It closes neither `j = 0` box crawl in any variant
  (scaled or plain norm, with or without the predictor, restricted or
  standard), stalls a box case and three shipped examples that converge under
  Armijo, and moves `free-boundary-halfdisc` to another equilibrium, 1.8%
  away under refinement (M-530).
* **Step controls for the unbordered Newton** — none kept. Error-oriented
  damping fails on every mesh; pseudo-transient continuation slows the resolved
  meshes and moves some to another root; a Newton–Picard blend and refusing a
  step that multiplies the residual both break `NewtonConvergence`'s one-step
  and `k = 2` cases.
* **Predictive solver selection: the killed detectors** — declined. The ladder
  stays reactive: a first-step blow-up does not predict failure (the largest
  converges, the two that fall both fail), and `‖r₁‖/‖r₀‖` is anti-correlated
  with it.
* **`PicardThenNewton` as the default, and `CondenseThenLinearise` as a cheaper
  rung** — declined. It costs 1.4× to 3.1× on what already works, covers less,
  and reports a different discrete solution on under-resolved meshes;
  condense-first is not cheaper.
* **Fixing `ψ_ax`, or closing it outside the solver** — declined. A fixed
  `ψ_ax` makes a normalised profile inert, a different problem; `ψ_ax` is an
  unknown of the bordered Newton.
* **Continuation in the driver** — declined. A `Source` exposes `F` and
  `∂F/∂ψ` and no amplitude, so the driver has nothing to continue in, and
  `λF` is a different homotopy that does not reach the same branch.
* **Methods that need Jᵀ: merit-gradient Armijo, dogleg, trust region, JFNK,
  full-space SQP** — declined. The NPC Jacobian is solve-only (`Mult` aborts
  after `ComputeH()`), and there is no `Jᵀ`.
* **`Normalisation::Decoupled`: a Picard on the border round a Newton on the
  field** — declined as a route. It stalls at 8.2e-02 where the coupled border
  converges to round-off in four steps.
* **KINSOL and Anderson acceleration on the bordered fixed point** — declined.
  KINSOL drives one vector to zero and cannot carry the border's constraints;
  a bordered Picard is a loop in `solveWithNormalisation()`.
* **The bordered globalisation campaign, BG-0 to BG-7** — closed. The bordered
  Picard (`BorderedPicardThenNewton`) is built and closes none of the six cold
  failures, four of them reaching a worse minimum than Newton; a frozen source
  is not built, since `meq::FieldLinearisation` covers the Jacobian side.
* **A Picard pre-stage, and BorderedPicardThenNewton, as repairs** —
  declined. The pre-stage fixes none of the six cold failures and turns three
  into `exit 0` with a wrong answer and no warning; `[solver] PicardSweeps` is
  removed (EDGE-NEWTON-PLAN.md, CE-5), and a cold diverted solve chooses its
  branch on the X-point element alone instead.
* **Globalisation, and a transferable merit weight, as the repair for the cold
  failures** — declined. None of the six has a non-finite direction; they are
  single fatal steps, one chronic case and X-point excursions, and the merit's
  weights are a per-machine local optimum, not a transferable setting.

## Linear solves, threading and the build

* **MKL_THREADING_LAYER=GNU** — declined as a standing guard. It only
  configures the `libmkl_rt` dispatcher, which MEQ does not link, and it names
  a library most machines lack.
* **Symmetric solvers, flux-block Cholesky, AMG, and re-timing cuDSS** —
  declined.
  * CG, MINRES or CHOLMOD: valid on the fitted path only; the extension path's
    trace matrix is not symmetric.
  * Cholesky on the per-cell flux block: wrong on the extension path for the
    same reason.
  * AMG: at 2D serial sizes a direct solve wins.
  * Re-timing cuDSS on this machine: its GPU decides nothing about timing.
* **An iterative trace solve: GMRES, and Ginkgo** — closed for GMRES with a
  Gauss-Seidel smoother (247 iterations on the easiest case, unfinished in
  1,800 s on `machine-f-diiid`). A trace-aware preconditioner is open in
  `TODO`.
* **MFEM as a submodule** — declined. Its history makes every clone
  expensive, it needs its own out-of-tree build, and a pin would fight
  `../../mfem-hdg-dev`.
* **Threading the output writers (E) and the Newton loop's remainder (F)** —
  declined. The writers are about 4–6% of a run and serialization, not
  arithmetic; the remainder is MFEM `Vector` arithmetic MEQ cannot thread, and
  its vectors are already hoisted.
* **Handing the reaction-following `τ` to MFEM as a linear face constraint,
  to take the condensation cache** — declined. `τ` moves with `ψ` through
  `c₊`, and on `fixed-h-circular` the default moves the answer by 1.0e-2
  against a frozen `τ_b`. A frozen constraint is another discretisation,
  and its Jacobian lacks `∂τ/∂ψ`. The cache's invariant half needs
  upstream; that request is drafted and held, not sent (M-631).
* **MEQ's own threading: the routes not taken** — declined.
  * Threading the border's dense solve or a BLAS-3 GEMM: it was a sparsity
    problem, and dropping the zeros is exact where a GEMM reassociates.
  * Threading `I_p` and the transmission sweep: under 2% of a run, already
    threaded below.
  * A `reduction(+:)` for the scalar plasma loops: it reassociates and breaks
    bit-identity with the serial loop.
  * Gating the plasma loops on the source type: a refusal belongs at the
    source, not in the loop.
  * Threading the critical-point sweep's deduplication: which candidate wins
    would depend on the thread schedule.

## Device and single precision

* **`mfem::future::dual` as MEQ's dual number** — declined. It mixes a dual
  with a plain number through `real_t`, so in a single build a
  `dual<double, ...>` times a double rounds the double to float first;
  `meq::Dual` takes every mixed operand in its own scalar (`DualTests`,
  `aPlainOperandKeepsTheDualsOwnPrecision`).
* **A looser `VertexConePath` path tolerance in single precision
  (`meq::pathTolerance()`)** — reverted. Every value loose enough to help moves
  an answer.
* **`mkl_set_num_threads_local()` around the trace solve** — declined. Threaded
  assembly with `OMP = MKL` already spends the threads, and MKL suppresses its
  own inside the OpenMP region.
* **A per-pair rate criterion, or a wider `rateSlack`, in single precision** —
  declined. No per-pair criterion separates round-off contamination from a
  rate, and a wider slack accepts what it should refuse; single skips the
  degrees it cannot carry.
* **A GPU performance verdict from this machine** — deferred to other
  hardware. Consumer FP64 runs at 1/32 to 1/64 of FP32, so a local timing can
  invert the production conclusion.
* **`TraceSolver = "cudss"` from a configuration file alone** — declined
  without a Device. The trace solve is a fifth of a threaded step, so reaching
  cuDSS alone pays a bus crossing on the other four fifths, and without a
  Device cuDSS dies inside CUDA.
* **Partial assembly** — declined. It is not implemented for the HDG
  integrators and wants tensor-product elements; MEQ's device route is the
  batched element and face kernels.
* **`AssemblyMode::Batched` as a host default** — declined. It is a 15–27%
  loss on the host; under a Device it is the default.
* **A fully device-resident solve as a commitment** — deferred.
  `DEVICE-PLAN.md` is the audit, not a commitment.
* **Device findings MEQ does not file upstream** — declined: anything measured
  against upstream's unfinished work, and MEQ's own aliases onto the solution
  blocks, which no test in MFEM's tree can see.

## Free boundary: borders, limiter, X-point and the plasma support

* **Starting from vacuum, and amplitude continuation** — declined. At
  `F_plasma = 0` every border unknown degenerates at once: no axis, no edge, no
  support.
* **Changing the fill, or blocking axis-touching elements, to keep the axis out
  of the support** — declined. The fill is right on those iterates, and
  blocking axis-touching elements switches `p′` off in the levitated dipole and
  the mirror.
* **Corner-only refinement for the ψ_ax layer** — declined. The largest nodal
  values are a layer along the whole `R = 0` boundary, not the corner.
* **Narrowing ψ_ax's nodal maximum instead of locating the axis** — declined.
  Excluding boundary-touching elements removes a whole boundary layer, and
  restricting the argmax to the plasma component still reads a nodal value;
  the located O-point is the default.
* **Initialising ψ_bnd from its own border row** — declined. It helps the
  diverted machine and makes the limited one drift for 183 steps to the cap.
* **Starting ψ_bnd at the frozen support edge** — declined as a default. It is
  a branch control: it cures F shaped and loses E, E shaped and MAST-U, and
  moves TCV to another equilibrium.
* **Narrowing which saddles the plasma component stops at** — declined, four
  rules (→ **[M-813](MEASUREMENTS.md#m-813)**). `ψ_N ≤ 0` alone, skipping a
  saddle with a second axis beyond it, the line replaced by the far lobe of
  `ψ > ψ_saddle` with saddles inside the X-point's cap skipped, and that lobe
  only where `ψ_N = 0` crosses the saddle's element: each still switches the
  support on or off as the iterate moves, so `XPointBorder` stays red, and
  the first and last lose M-812's speedups.
* **Saddle lines frozen per accepted step** — declined (the user,
  2026-12-27): a frozen support is another residual, and the frozen edge
  stalled TCV between basins (M-786).
* **Auxiliary globally-coupled unknowns** — closed. The bordered elimination
  needs no condensation support; `NPCReduce()`/`NPCRecover()` are public and
  `MixedSystemNPCSolver::ArrayMult` batches the columns.

## Free boundary: geometry, conductors, meshing and the benchmarks

* **The Lackner / von Hagenow Green's-function route** — declined. Its
  precompute-and-reuse structure is lost when the geometry changes every
  adaptive cycle.
* **A directly coupled BEM, and an outer fixed point between interior and
  exterior** — declined. On MEQ's semicircle the BEM operator is diagonal and
  assembled as such; an outer fixed point converges linearly where the coupled
  Newton is quadratic.
* **Lost coverage as the cause of the red tiling, and relaxing the gate** —
  declined. The tiling residual was the extension's cone making the foot map
  backtrack, which upstream now turns off by default; the gate stays.
* **A coil field, or a value-and-slope match, as FB-1's exact answer** —
  declined. A filament's field is log-singular, so `k+1` is unreachable, and a
  value-and-slope match leaves the source discontinuous.
* **`a = 0` exactly for a conductor outside `Γ`, and comparing two meshes by
  projection** — declined. The discrete `a` is the interior error projected
  onto the modes and converges with the mesh; a dof is two-valued on an
  element boundary, so meshes are compared at fixed points.
* **FB-6's smaller falsifications: an additive softening, a monotone `ψ_bnd`,
  regenerating the tables** — an additive softening in `mkexactguess.py`'s
  Green's-function sum is declined: it damps the whole near field. The
  separation is floored at the source cell's geometric-mean distance.
* **Triangle, CGAL Mesh_2 and MMG as the mesh generator** — declined. Triangle
  has no subdomain tagging worth the name, CGAL is a large dependency for 2D,
  and MMG re-meshes rather than generates; gmsh is what MFEM's examples assume.
* **Cold-start guesses: the vacuum field alone, a filament column, a
  rectangular column** — declined. The vacuum field alone converges to a branch
  with its axis outside the machine, a filament is singular where the axis
  search looks, and a rectangle's corners are worse than an ellipse's.
* **η₆ in the marking** — declined. Adding the exterior indicator to the
  marking refines `Γ_h` and does not move `|a − exact|`; `η₆` stays in the
  stopping rule.

## Plasma edge

* **Cut quadrature, Algoim and moment fitting** — declined for the order, and
  Algoim and moment fitting on triangles. An exact cut rule buys `q_h` nothing
  and moves the `k ≤ j` threshold not at all. Algoim and
  `MomentFittingIntRules` are published for quadrilaterals and hexahedra, and
  the latter is fragile on nearly degenerate cuts. A cut rule's other gains,
  `j = 0` solvable and one Newton loop, are `EDGE-NEWTON-PLAN.md`'s, on Fries
  & Omerović's simplex rule.
* **Lehrenfeld's isoparametric cut rule, and a cut on a continuous surrogate of
  `ψ_h`** — declined. It wants an `H¹` level set and a global mesh deformation,
  so on MEQ's discontinuous `ψ_h` it puts the cut off the integrand's own sign
  change and couples neighbours in the Jacobian.
* **Smoothing the support's Heaviside (smoothing Newton)** — declined for
  `j = 0`. With a fixed rule the width cannot go to zero, so the smoothing is
  part of the discretisation and adds a consistency error an exact cut rule
  does not have.
* **A nested two-level-set cut rule under the label extension** (SL-2) —
  declined. Where `[source.extension]` acts, `F` is continuous at the labels
  with kinks at the extension's zeros, so an exact rule must cut at both:
  two level sets per element. The extension is already a modelling
  approximation, and the exact cut rule's cost is what made the plain jump
  expensive. The fixed rule, at `2k + QuadratureExtraOrder`, is taken there
  (SMOOTH-LABEL-EXTENSION-PLAN.md §4).
* **Locating the plasma edge with `ψ*` rather than `ψ_h`** — closed. The exact
  edge, an upper bound on what `ψ*` could buy, buys no order.
* **The source-including post-processing of Sánchez-Vizuet, Solano & Cerfon
  (2020, §2.7, eq. 19) in place of `Reconstruct()`'s** — declined. It pins
  `ψ*`'s element means to `ψ_h`'s as `Reconstruct()` does, and `ψ*`'s `j = 0`
  shortfall away from the edge is `ψ_h`'s mean error (→
  **[M-436](MEASUREMENTS.md#m-436)**), so it cannot move it. Where `F` is
  smooth its extra term is `O( h^{k+1} )` and changes no rate. On cut elements
  it needs a non-linear local solve that switches class, an upstream
  `Reconstruct()` that takes a source, and a device route. Its one gain is
  matching the reconstruction that Sánchez, Sánchez-Vizuet & Solano's
  estimator analysis assumes.
* **Fitting the mesh to `Γ_p`, or enriching the space (XFEM/GFEM)** —
  declined. Fitting is a remesh per iterate and caps at second order with
  straight sides; enrichment breaks the `k+2` post-processing theorem.
* **The interior-interface plan's scope: `j` stays in the physics, and the
  fixed-boundary path gains nothing** — out of scope: a profile with
  `p′(0) ≠ 0` still has a current jump, and a fixed boundary already has `Γ`.
* **The X-point element's cut from `x_X` on the graded rule, or fanned from
  `x_X` without Duffy's coordinates** — declined. `Λ` crosses itself at
  `x_X`, a double zero the rule refines to its depth cap: 23 million points a
  piece and 23 GB (M-456). The polar rule integrates it.
* **A single global Fourier modal border on a cornered `Γ_p`** — declined.
  Spectral convergence needs a smooth interface; the modal border is per arc.

## Inverse solve

* **An outer loop round the forward solve for the coil currents** — declined.
  A differenced outer Jacobian costs an equilibrium per current per step, and
  machines carry up to 26 coils; the currents are border unknowns instead.
* **Machinery right only for reachable targets: one least squares over every
  row, row four with the iterate's `H`, and the augmented-norm merit** —
  reverted. Each fails on an unreachable target: the corner traded the
  equilibrium's equations against it, the best fit crept uphill, and the line
  search refused every step.

## Coil subtraction

* **CS-5's acceptance against `freegs4e`** — declined. `freegs4e`'s shaped
  coils cap at six points per triangle, so its floor cannot accept an exact
  conductor field; MEQ's own quadrature reference does.
* **A total `GridFunction` `psi_p + psi_c` for consumers to read** — declined.
  Projecting `psi_c` reintroduces the mesh error and the singularity the split
  removes.
* **Shrinking `Γ` once the conductors are out of the mesh** — declined. `Γ`
  must contain the plasma, and an exterior conductor must clear `Γ`; on MAST-U
  no radius does both.
* **A clearance rule, a perturbed node or a finite part for a filament on a
  mesh point** — declined. Exact coincidence is refused and nothing else;
  each alternative changes the problem without saying so.
* **Subdivided filaments as the default** — declined. Subdivision converges to
  the rectangle and away from a point-filament reference; one filament per
  block stays the default and the run says which it took.
* **`InterpolatedFlux` as the default** — declined. It moves a cold normalised
  solve's `psi_ax` by up to 7.5e-02 by changing which candidate roots are
  accepted; it is safe warm and off by default.
* **An mgrid-style interpolated grid for `psi_c`** — declined. It would turn
  the split's exact identities into tolerances; the cache holds values at
  MEQ's own points.
* **Refusing a `.gf` warm start under a subtracting model** — declined: the
  run warns that the file is read as `psi_p`.
* **`psi_c` by a cached per-element interpolant at route A's moment
  points** — declined. It is an approximation the target must budget,
  where the filaments' own `psi_c`, held at the points for the session
  while the conductors' digest holds (`conductorPointCacheStats()`,
  M-668), is exact and costs nothing at a point that has not moved.

## Solution inversion

* **Open-surface averages and an X-point-aware tracer** — out of scope. An
  open curve encloses no volume, and at a separatrix the level set is not a
  1-manifold.
* **Implicit quadrature on the level set as IN-2's third cross-check** —
  declined. The quadrature is 1.8% of the extraction chain, and two
  independent extractions already agree below its gain.
* **Other ways to extract a contour: marching, subdivision, rational contours,
  unprojected ODEs, rays, Morse–Smale** — declined. Marching and
  subdivide-then-march cap at second order whatever `k`; exact rational
  contours cap at `k = 2`; unprojected tracing drifts; ray bisection is kept as
  a cross-check, not the primary route.
* **A kernel survey: the Kintner recurrence, Vandermonde + GEMM, and batched
  field evaluation** — closed. The Kintner recurrence saves 11.5% of a 0.6%
  stage; Vandermonde + GEMM is worth it only for a many-point consumer that
  does not exist; batched field evaluation by element is no faster.

## Toroidal flow and the mirror

* **XP-1's element flood fill on the mirror path** — declined. A mirror has no
  axis to seed it, and the axial cutoff makes the support a bounded box.
* **A plasma-current border for the mirror** — declined. Both labels are
  pinned, so the support is not free and no current eigenvalue arises.
* **A user-supplied gauge curve, as a table file** — declined. The curve
  defines what every `Density` means, so it must not depend on an earlier
  run's mesh; the vacuum's crossing does not.
* **The midplane gauge's knots started from a vacuum-gauge solve** —
  declined. The bordered Newton from the vacuum is already quadratic in three
  steps, and the held start costs 1.35× to 1.66×.
* **The frozen midplane table, and the outer loop on the curve** — declined.
  A table frozen per iteration makes Newton linear and lifts no pressure
  ceiling; the outer loop is the same fixed point at 3 to 6 times the cost.
* **Tuning `R_ref`, and RoPP's flux-surface-average gauge, for a high-Mach
  mirror** — declined. `ReferenceRadius` already minimises the range, and
  RoPP's gauge is a surface average of the unknown on every surface where the
  midplane gauge needs one crossing.
* **The following `τ` sampled as the element's interior maximum of `c`** —
  declined. The maximum is non-local in the element, so
  `HDGStabilization::EvalGrad()` has no slot for its derivative: the Jacobian
  and the border columns omit it and Newton is not quadratic. MFEM would have
  to carry a per-element rank-one derivative. `TauFollowsReaction` samples `c`
  at each face point instead.
* **Route A's moments on strips whose knot is placed on the strip's
  linear interpolant, or by the cut rule's chord** — declined. The label
  lines' contents are the fit's end values, read through `q ~ Ψ²`, so a
  misplaced knot costs them far more than the lines inside: on the shipped
  mirror at 17 knots such strips meet the cut leaves' label lines to 1e-5
  only with every edge placed to 1/256 of an interval, on twice the cut
  leaves' points (M-635), and the chord misses the moments by 1.6e-5 at
  base order 8 and 2.4e-6 still at 12 and 16 (M-664). This is not the shipped rule: the strips' EDGES lie
  on the corners' linear interpolant, midway between knots where the
  integrand is smooth, and each strip's KNOT is placed by `meq::CutRule`
  on `Ψ_h`'s own polynomial with an interface of order 2 or more
  (`contentMomentInterfaceOrderFor()`), which is why that order is never
  the chord (M-664).

* **`∂f_s/∂ψ_N` found by MEQ, from a spline or a difference across surfaces**
  — declined, by the user: it is handed over with `f_s` (`ANISOTROPY-PLAN.md`
  AN-7).
* **An open edge's cell continued below it as its own polynomial** — declined.
  At a triangle's apex that magnifies the coefficients' error without bound;
  the edge's value goes on instead (`meq::DistributionCell::openBelow`).

## Interpolatory HDG

* **The interpolatory source: seven hypotheses rejected** — declined.
  * Interpolating `F( ψ_h )` into `W_h`: it loses the post-processed solution's
    superconvergence.
  * Feeding `Reconstruct()`'s `ψ*` to the source: it changes the method, not
    its cost.
  * Interpolating `F/R`: a pole at `R = 0`.
  * Counting on the quadrature of `F` disappearing, or on `ComputeH()` getting
    cheaper: neither is where the time goes at MEQ's degrees.
  * Citing the paper for a speed-up: it reports none.
  * Exposing the source as a performance key: it changes the answer.

## Output and sampling

* **Smoothing the boundary displacement on the vdof graph, and a global
  backoff** — declined. The vdof graph couples `R` to `Z`, and a global backoff
  costs every face the worst face's limit; the backoff is per node.
* **Rebuilding the ParaView collection per frame** — declined. The `.pvd`
  index then lists only the last frame; the collection survives between frames
  and is rebound with `SetMesh()`.
* **Pinning ∇q in the band** — declined. It pins two of four entries, leaves
  the traceless part differentiated, and needs the source in `GridSampler`.
* **Face averaging in the grid sampler: gslib's SetL2AvgType** — declined. A
  face average is the wrong rule for a discontinuous field sampled at a point;
  the first owning element is kept.

## Out of scope

* **Iron and the evolution problem** — out of scope: ferromagnetic structures
  are a second nonlinearity, and quasi-static evolution is another problem.
* **What the X-point pathway does not reach: the plasma edge, inversion
  through a separatrix, a fixed boundary on one** — out of scope: the
  plasma-edge plan is limiter-only, and a disc chart has no meaning through a
  separatrix.
* **The inversion's out-of-scope list: topology, 3D, straight-field-line
  angles, `p` contours and the inverse-equilibrium formulation** — out of
  scope: MEQ is axisymmetric, averages need no straight-field-line angle, and
  an inverse-equilibrium code is a different code.
* **NetCDF profiles and MaNTA coupling** — deferred to `TODO`, *Read p'(psi)
  and FF'(psi) from NetCDF*, and `MANTA-COUPLING.md`.
