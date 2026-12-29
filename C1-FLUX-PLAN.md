# C¹ flux plan: a smooth q for the reads that need it

**Status: planned, not started, not queued.** B along a served line is a
Chebyshev fit to |q̃| (→ **[M-787](MEASUREMENTS.md#m-787)**), which has one well
and a derivative of every order along the line, so what this plan is left to
bring is smoothness **as the state moves**: the fit's samples cross element
faces, where ∇q̃ jumps. It builds on the continuous pair
(`docs/continuous_pair.rst`, `src/meq/ContinuousField.hpp`). It serves the
open field lines' reads (`INVERSE-EQUILIBRIUM-PLAN.md`) and the throat
rescale (`THROAT-PLAN.md`).

## Why

q̃, MEQ's continuous flux, is C⁰: its gradient jumps across element faces.
Anything read along a field line from q̃ inherits that.
- **B_j kinks.** As MaNTA's state moves a node across a face, B_j's slope
  jumps: 3 of 1089 entries over the measured range, slope jumps of 7.6% to 83%,
  each at most 1.7e-3 of B_j's scale (M-593), read node by node. In the fit a
  sample's kink reaches every node of its line, by the fit's weights: 36 of
  1225 entries over that range on the session band, each at most 3.7e-4 of
  B_j's scale, against 2 at 1.0e-3 node by node there
  (→ **[M-787](MEASUREMENTS.md#m-787)**). E′, MEQ's tier-1 response, is
  one-sided at each of them.
- **The throat.** σ_max, the root of ∂_σ|B| = 0, has a derivative
  −δ(∂_σ|B|)/∂²_σ|B| that needs ∂²_σ|B|. A C⁰ q̃ gives ∂_σ|B| a jump and
  ∂²_σ|B| a delta wherever the maximum sits on a face.
- **The meshed end faces.** q̃ averages the two sides there. The rate that
  costs the throat B was read on the fitted ends (2.45 against 3.94 from the
  support side); on the plane ends (M-691) `B_throats` passes
  `MirrorGeometry`, so what is left is the shape beside the throat.

A q that is C¹ or smoother, read on the support's side, removes all three for
the reads that need it:
- B and its derivatives along the lines;
- the throats and σ_max;
- dR/dV's normal part.

q̃ stays for what needs it exactly linear and local in the state, at its
current cost: the flux-surface tracer's default, the q-driven tangents and the
band's boundary data. That's unless a measurement shows the smooth field is
better there too.

## What it must deliver

- **Order:** the HDG flux's own rate, k+1 (q*'s), in the value; and its
  derivative's rate one lower.
- **Smoothness:**
  - at least C¹ on every read point;
  - one-sided at the box's meshed end faces: support-side data only, which
    subsumes `draft/throat-two-valued`'s purpose for these reads;
  - the throat a smooth single maximum and the midplane a smooth single
    minimum (the user's rule), counted at zero threshold.
- **Linearity in the state:** a fixed linear map from (ψ*, q*, ψ̂) for a fixed
  read point, so that E′ applies it to the state direction, plus the read
  point's own motion times its exact gradient.
- **Width:** the evaluation runs for almost every element, and meshes can be
  large: 1e5 to 1e6 elements, about 10 to 30 read or quadrature points each.
  So the construction has to be as wide as the mesh: independent per point or
  per mesh entity, batched, with a device route (the project's rule for any
  per-dof, per-element or per-quadrature loop). A serial pass or a global
  solve doesn't qualify.

## The candidates

| | smoothness | order | parallel width | per-unit cost | memory | dependencies |
|---|---|---|---|---|---|---|
| **A. Moving least squares (MLS) at each read point** | C∞ (smooth weights) | k+1 with a degree-(k+1) local basis | **one independent solve per read point**: 1e6 to 3e7 at the sizes above | normal equations m×m from n_s samples: about n_s m² flops; k = 3: m = 15, n_s ≈ 60 to 120, so 1.5e4 to 3e4 flops a point; both components share the matrix | recompute the weights per call; storing them per point is about m·n_s ≈ 1.8e3 doubles a point, 14 GB at 1e6 points, so not stored | none: point location (meq::PointLocator) and an element-neighbour patch |
| **B. Argyris quintic (C¹ FE space) by averaging** | C¹ (second derivatives jump) | value up to P5, so it holds k+1 for k ≤ 4. Vertex derivatives averaged from q* lose one order each | **three entity-parallel stages, as q̃'s**: vertices (value, 2 first and 3 second derivatives, averaged), then edges (a normal derivative), no cells; width the entity count, about 0.5 to 3e6 | O(1) per entity, then a standard FE evaluation per read point | one global field: 21 dofs per triangle per component | **a new element**: MFEM has no Argyris space, so either an upstream request or MEQ's own basis with its non-affine transformation per element |
| C. Clough–Tocher / Powell–Sabin macro-elements | C¹ | the cubic and quadratic versions fall short of k+1 at k ≥ 3; the higher-degree macro-elements are rarer | entity-parallel, as B | split-element evaluation | moderate | as B |
| D. C² ψ, then B from ∇ψ/R | C¹ B | as the chosen ψ space | as A or B, one degree higher | higher | higher | as A or B |

**Throughput estimate for A**, at 1e6 points and 3e4 flops a point:
- 3e10 flops: a few seconds on this machine's 16 CPU cores, well under a second
  on a GPU;
- it is batched small dense solves, the shape the device route already has
  for q̃'s blocks.
At the line reads alone (a few thousand points per family), it's negligible.

**Throughput estimate for B:**
- the three averaging stages cost about what q̃'s cost now, entity-parallel;
- evaluating the field is then ordinary;
- the cost sits in implementing the element and its transformation, not at run
  time.

## Recommendation

**A, MLS, first, at the read points that need smoothness.**
- It needs no new FE space and no upstream work.
- It is C∞, so B along a line has no kinks at any order, and ∂²_σ|B| exists
  at the throat.
- It parallelises perfectly: one independent small solve per point, batched
  on the device.
- One-sided reads come for free, by choosing the samples: support-side
  elements only at a meshed end face.

**B, Argyris, if a global C¹ field is ever wanted** (the tracer over the
whole plasma, say), where per-point solves at every quadrature point of every
element would dominate. It is entity-parallel like q̃.

## Open design points

1. **The sample set:** q* at the quadrature points of the read point's element
   and its face neighbours (the default), or a fixed radius derived from h.
   Either way, the radius and the polynomial degree derive from k and h, with
   no literals.
2. **The weight function:** a smooth compact kernel (Wendland C⁴, say) of
   radius ρ. Smoothness of the read field is the kernel's.
3. **Near Γ_h, the axis and the meshed ends:** one-sided samples, with a check
   that the local least-squares matrix's conditioning stays bounded (a
   derived threshold that refuses by name).
4. **Derivative for E′:** δq_MLS(x) = W(x) δq*, plus ∇q_MLS(x)·δx for a moving
   read point. Both come from one weighted solve, through meq::Dual or by
   hand. W(x) is recomputed, not stored.

## Stages

| stage | what | acceptance |
|---|---|---|
| C1-0 | MLS evaluation of q at given points on the host, threaded per point | the rate k+1 on the analytic fixtures (Solov'ev); smoothness: B along a line differenced at a large step shows no kinks; one-sided reads at a fitted end face |
| C1-1 | the band family's B, σ_max (THROAT-PLAN) and dR/dV read through it | MirrorFamilyTangent's B_j asserted at the large step (s = 64); the kink table empty; the throat's single smooth maximum |
| C1-2 | its derivative in E′ | MirrorFamilyTangent against Richardson differences at the existing bound; E′ two-sided everywhere |
| C1-3 | the device route: batched per-point solves | parity with the host; throughput measured against the width estimate above, on a quiet machine |
| C1-4 | (only if a global C¹ field is wanted) Argyris by averaging | as C1-0, plus the entity-parallel stages' parity |

Each stage runs in double first, with single owed, and every tolerance derives
from `[accuracy] Target`.
