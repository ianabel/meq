# The content moments' order, chosen per knot interval

Route A's moments (`GradShafranovSolver::momentPoints()`) are read on a
triangle rule whose order sets most of a coupled run's moment time: on GF1 at
`[accuracy] Target = 1e-3` through mirror-physics, order 3 in place of 6 cut
`content_moment_rows` from 152 s to 71 s and MEQ's time by 28%. Order 3
everywhere moves what the session delivers by far more near the labels than
inside, so a session chooses the order interval by interval from what each
interval's quadrature delivers, not from a rule written for one fixture.

## What it does

`GradShafranovSolver::selectMomentOrders()`, reached as
`meq::Run::selectContentMomentOrders()` and `Session.select_content_moment_orders()`;
`meq.manta` calls it after its first Solve and after an adapt
(`MirrorCoupling._select_moment_orders()`).

* **Top and floor.** The order the run asks (`[discretisation]
  ContentMomentOrder`, else the target's, `contentMomentOrderFor()`) is the
  top; `contentMomentFloor` (3) the floor. A solve with no selection held runs
  at the top everywhere, so a plain `meq` run and a session's first Solve are
  unchanged. **The order asked for is the top, so a run that asks 3 asks the
  floor and nothing is chosen**: it runs order 3 everywhere, its error at the
  inner label included. A coupled run that wants the choice writes no
  `ContentMomentOrder`, or 6, `meq.manta`'s default.
* **Measured at the held answer.** Three builds without the motion: every
  interval at the floor, at the top and at the reference, top + 2. A part is
  counted in the band interval holding its least `psi_N`
  (`PlasmaPoint::interval`), so the intervals partition the parts; each
  interval's moments are its parts' points summed alone. The reference less
  the floor or the top, as rows (`ContentSystem::evaluate()`), through the
  rows' Jacobian in the unknowns (`contentRowJacobian()`), is what that
  interval's quadrature moves N_s and omega by at every knot.
* **The measure.** At each knot, the delivered profile's move, `|dv| + 4/27 h
  |ds|` over the block's largest knot value, and its gradient's, `|ds| + 3/2
  |dv| / h` over the block's largest slope. Summed over the intervals in
  absolute value, knot by knot; the estimate is the largest sum.
* **The choice.** Raise intervals to the top, the greatest gain first, until
  the estimate is within `contentMomentShare` (0.1) of the target. The
  selection lives on the session (`Run::Impl::momentOrderSelection`), and every
  later solver on the same mesh adopts it (`adoptMomentOrderSelection()`
  checks `meshDigest()`); on another mesh it is dropped.

**Parallel width:** the three builds and the sums are `momentPoints()`' and
`contentMomentsOn()`', threaded over elements and points. The rest is
intervals × blocks × knots, serial and small.

## What it found on GF1

At the fixed MaNTA state of the coupled GF1 run, at Target 1e-3, with 25 band
knots (24 intervals), order 3 measured against 8:

* **The linearisation holds.** Each unknown's predicted move against a full
  order-3 solve's: correlation 0.98 over the 100 unknowns. The delivered ω's
  worst move, 6.6e-5 of its scale, is predicted at 7.6e-5.
* **The labels carry it.** The inner interval moves the profiles and gradients
  by 1.0e-2 at order 3. The outer intervals 20, 22 and 23 move them by 2e-4 to
  6e-4, mostly the edge gradient. The middle intervals move them by 1e-6 to 1e-5.
* **Whole parts, not cut parts, at the inner label.** In the inner interval
  the whole parts give 9.9e-3 and the cut parts 1.8e-4, so the error is the
  integrand's and not the cut geometry's. Interval 22 has no whole parts.
* **The choice.** Intervals 0, 18, 20, 22 and 23 are raised, which takes the
  estimate from 1.0e-2 to 8.0e-5 against a budget of 1e-4. The motion build
  lays 2.1M points, against 3.3M at 6 and 1.3M at 3. Selecting takes 6.9 s.

## Open

* **A paired coupled run**: the selection against 6 everywhere through
  mirror-physics, with the profiles at both edges. It needs a run that asks
  order 6 or no order; mirror-physics' own default is 3.
* **Staleness.** The choice is made at the first Solve's answer and kept for
  the mesh. A run whose profiles move far from there may need the choice made
  again: `estimate_selected` against `budget` at a later answer is the test.
* **Why the inner interval's whole parts are worst.** The probe has not split
  them by position (radius, distance to the throat), which separates the
  integrand's variation near the electrode from the label surface's path.
* **The ladder.** Two rungs, floor and top. An intermediate rung (4 or 5)
  would cost one more build.
