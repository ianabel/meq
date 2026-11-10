# The magnetic axis on the continuous pair

A plan, not yet built. It makes the located-axis constraint single-valued.
The defect it removes is MEASUREMENTS.md M-IS-5.

## The defect

`AxisConstraint::LocatedAxis` closes `psi_ax - psi_h( x* )` with `x*` a root
of `q_h`. `q_h` is discontinuous across faces. Where the axis sits near a face,
each neighbouring element's polynomial has its own root, and each is an axis.
The inner problem is then two-valued. On `QDrivenConsistency`'s limited box in
single, one spline gives psi_ax = 0.19985 or 0.20044, and the warm start
decides which. The q loop measures a noise floor of 2.5e-2 and stalls. M-391
met the same ambiguity in the tangent and moved the ray origin by the root's
derivative; in the solve it is the equilibrium itself that is ambiguous.

## The change

`x*` becomes the root of `q~_h + q_c`, and `psi_ax` is constrained to
`psi~_h( x* ) + psi_c( x* )`. Here `( psi~_h, q~_h )` is the moment
interpolant (ContinuousField.hpp) of the SOLVE's own fields:

* `psi_h`, the potential block, L2 of degree k;
* `q_h = -( the flux block )`, L2 of degree k, vdim 2;
* `psihat`, the trace.

Not of `psi*` and `q*`: those come from `DarcyForm::Reconstruct()`, which is
upstream's, host-only, and too dear for every residual evaluation. The
interpolant is linear in the state, so the constraint is a smooth function of
it wherever the root is transversal. `q~_h` is continuous, so its root is
single-valued.

## Pieces

1. **A second kept interpolant** on the solve's spaces, beside the
   post-processed one: `psi~_h` in H1 of degree k+1, `q~_h` in [H1]^2 of
   degree k. It is applied to the iterate on every axis evaluation, on the
   device under one (`applyLinearBlocksOnDevice()`).
2. **The root**, by the existing CriticalPointFinder and its seeded and
   swept searches, the conductor filter and the score. The continuous fields
   are copied element-wise into L2 spaces of the same degrees (exact), so the
   finder sees the same kind of field it does today.
3. **The row**: `dG/du = -[ dpsi~( x* )/du + grad psi~ . dx*/du ]`, with
   `dx*/du = -( grad q~ )^-1 dq~( x* )/du`. Both halves are a functional of
   the continuous fields' dofs at `x*`, pulled back through the interpolant
   by its transpose: a new `applyLinearBlocksTranspose()`, which walks the
   stages in reverse and accumulates into each block's inputs and knowns. The
   row spans the axis element's neighbourhood: the vertex means' elements,
   the edge moments' trace and the cell's own dofs. Under AxisRow::Adaptive the
   envelope half joins as it does today.
4. **linearise()'s axis row**, the same root and the same row. It also gains
   the conductors it misses today, both in the root (the total q) and in the
   gradients (`grad psi_c`, `grad q_c` differenced).
5. **The device routes**:
   * the interpolant's apply (kernel exists);
   * the root (AxisSearch's kernels on the L2 copies, whose element-wise copy
     is a gather, so a LinearBlocks block of unit weights);
   * the row's pull-back on the host, over the support of one point's
     functional, a few hundred entries.
6. **What reports the axis**: psiAxis(), axisR/Z(), checkAxis(), solvedAxis()
   and the .nc. All of them read the same located point, so they move
   together.

## What it changes

psi_ax and the axis position move by `psi~_h - psi_h` at the axis, and by the
root's move: `O( h^( k+1 ) )`, the interpolant's error. Every run reports a
different psi_ax at that level. That is the point and is recorded in
CLAUDE_HDGGS.md, where the located axis is documented.

## Acceptance

* **The rates:** SolovievConvergence, NewtonConvergence,
  HighBetaConvergence and the tangent tests, unchanged in order.
* **The 43 examples:** a table of psi_ax before and after. Each change is
  `O( h^( k+1 ) )` and shrinks with refinement on one example refined.
* **The single limited box:** one branch across every gg' draw.
* **The device:** DeviceParity, and the `debug` and `cuda` arms of every
  touched route.
* **ExtractionContinuity in single:** re-measured, and which way it moved.

## Stages

1. **Host, value and root only, behind an `AxisConstraint` value.** Measure
   how far the examples' psi_ax move. Tried as a throwaway: the value and the
   root moved while the solve's row and linearise() stayed on q_h. The
   limited box's q loop then stalls at a removable 7e-4 in all five single
   draws, because the outer tangent no longer linearises the constraint the
   solve closes. So the limited box cannot judge stage 1 alone. It is judged
   after stage 3, and the uniqueness itself is measured directly: one spline
   re-solved from several warm starts, one psi_ax.
2. **The row's pull-back and the envelope**: Newton quadratic again, measured
   on HighBetaConvergence and InnerSolveStall.
3. **linearise()** with the conductor terms, held by the tangent tests and
   QDrivenFreeEdge's conductor case.
4. **The device routes**, with their parity arms.
5. **The default switched**, the full suites, and the documentation.
