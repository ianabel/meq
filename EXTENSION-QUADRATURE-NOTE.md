# The extension's quadrature order: a parked note

Parked by the user, 2026-12-10. Not a plan: nothing here is scheduled. It
holds what is known about the quadrature where the smooth label extension
acts (`SMOOTH-LABEL-EXTENSION-PLAN.md`), so that a return to it starts from
the measurement and not from scratch.

## The decision

**`[source.extension] QuadratureExtraOrder` stays at 4 and does not follow
`[accuracy] Target`** (the user, 2026-12-10). The measurement behind it is
**[M-680](MEASUREMENTS.md#m-680)**.

## What M-680 found

* No extra order from 4 to 16 meets the 5e-7 target against the order-25
  rule on `gf1-jump`, at `k = 2` and 3.
* The rule's share of `B` does not fall steadily with the order. It
  sometimes rises from one order to the next. The order-25 reference sits
  about as far from its neighbours as they sit from each other.
* The share falls about threefold per halving of `h` at `extra = 4`.
* At the production targets (1e-4 to 1e-3), `extra = 4` meets 1e-3 on
  every rung, and 1e-4 at PlasmaSize 0.025. The densities `n_s` are the
  stricter reading.
* At `extra = 4` the rule's share is 0.2 to 0.4 of the discretisation's own
  change between the two meshes.

## Why the order does not help

Where the extension acts, the integrand is not smooth on an element:

* `C(x)` is `C^{m−1}` at both ends of its blend (`x = 0`, the zero, and
  `x = 1`), with `m = ZeroOrder`, default 4.
* The argument `A` joins a Taylor continuation to a backstop.

A fixed rule on an element that one of these level lines cuts converges in
`h`, at a rate set by the integrand's smoothness. It does not converge in
the rule's order. That is the pattern M-680 shows.

The same holds for the measurement's reference. Order 25 is not exact on
those elements, so a table against it bounds each order's error only to
within the reference's own.

## The thought for later (the user's)

**The extension's form is known exactly.** On each side of its breakpoints,
`C` is a fixed polynomial of degree `2m − 1` in `x`. The breakpoints are
level lines of `ψ` at values the extension sets itself:

* the zero, `x = 0`;
* the blend's end, `x = 1`;
* the label, where the Taylor continuation starts.

So unlike the general cut rule, which SL-2 declined as too costly, a rule
for the extension needs no search for its interfaces. Two routes, neither
built:

* **Split a cut element along those known level lines, and integrate each
  piece with the fixed rule.** Each piece's integrand is then smooth, so the
  order counts again. The cost is the split, on the elements those lines
  cut only.
* **Integrate the polynomial part of `C` in closed form, or by a rule exact
  for its degree, on the piece it lives on.** Leave the fixed rule for the
  smooth remainder.

Either should restore convergence in the order. The order could then follow
`Target`, as the cut rule's orders do.

Unmeasured:

* the cost against the fixed rule at `extra = 4`;
* whether `B`'s and `n_s`'s shares then fall below 1e-4 on the coarser mesh.

Adaptivity at the labels (`TODO`) is the other route to the same accuracy.
