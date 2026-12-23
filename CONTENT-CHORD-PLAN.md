# The content step held across Newton steps: a chord on Route A's border

**What it is.** In a content-driven solve (Route A, the coupled run's), every
Newton step of the bordered Newton calls `prepareContentStep()`
(`GradShafranov.cpp`, the bordered loop's `ContentStep contentStep`). That
builds the content border's blocks at the iterate:

* `C`, the columns `dR/du` (`content_columns`);
* `B`, the moments' rows, with the cut points' motion (`content_moment_rows`);
* the moments' derivatives in the unknowns, labels and gauge knots
  (`content_point_sums`);
* `A` and its LU (`content_rows_lu`).

`factorBorderedStep()` then forms `Y = J⁻¹C` from the same blocked trace solve
as the step, and the Schur complement `A − B Y` (`content_elimination`).

This plan **holds the first four**, which do not read `J`, across Newton steps
and across a session's resolves. Each step still takes:

* the HDG Jacobian `J`, exactly;
* `Y = J⁻¹C` against the new `J`;
* the Schur complement;
* the residual and the content refresh, exactly.

The border's Jacobian blocks are then those of an earlier state, which makes
this a chord, or Shamanskii, method on the border alone.

**Why.** On cold GF1 (tier 0, `NewtonRelativeTolerance = 1e-6`,
`NewtonAbsoluteTolerance = 1e-9`) the content step is 52.5% of Newton time:
580 s of 1106 s over 208 Newton steps in 107 solves. That is about 2.8 s a
step, against about 5.3 s for the whole step. The moments' rows are 71% of the
content step, and the build that locates the moment points with their motion
is 89% of the rows. Every figure is from the `TimingsFile` records of the
2026-12-21 and 2026-12-22 coupled runs (`MANTA-MIRROR-COUPLING-REQUESTS.md`,
`ReportTimings` and `TimingsFile`). The solves are warm: a resolve starts at
`‖r₀‖` between 2e-7 and 1e-4 and takes 1 to 3 steps. So the state moves little
between consecutive content steps, and the blocks are nearly the ones already
built.

## What it does not change

* **The converged answer**, to the stopping test. The residual, the content
  refresh and the target `max( abs, rel·‖r_cold‖ )` are exact and unchanged;
  only the path to them changes. Two paths land at different points inside the
  tolerance, as two warm starts already do.
* **The response MaNTA reads** (tier 0's consistency). A tangent asks
  `contentStepAt()` at the converged state, whose `isHere()` matches the state
  to the bit. So the held step is kept in a slot of its own, never handed to a
  tangent, and the response is the exact linearisation at the answer, as now.
* **The cold solve and the continuation's stages.** A step that starts cold, or
  a stage of `continue_to()`, builds its content step as now. The chord is for
  a resolve whose start is an answer's neighbour. This keeps branch selection
  (CLAUDE.md, *Globalisation*) where it is.

It is **not** `CLAUDE_DECLINED.md`'s frozen midplane table. That froze a term
of the residual and made Newton linear in the answer. This holds only Jacobian
blocks, and the residual is exact.

## The rule for rebuilding

The held step is rebuilt, and the step re-taken from the current iterate with
the fresh blocks, when any of these holds:

1. there is none, or its structure is not this solve's: block count, the
   unknowns' layout, the gauge's knots, the mesh generation (an adapt), the
   labels' bordering;
2. the last step contracted the residual by less than a factor `θ`, that is
   `‖r_{k+1}‖ > θ ‖r_k‖`, with `θ` to be measured (CC-0) and 0.1 the
   starting value;
3. it has served `K` steps, with `K` measured; this is a cap against a slow
   drift that rule 2 sees too late.

Every rule reads the residual history and the step count alone, so a run
repeats to the bit, and MaNTA sees a function of its state with no clock in
it. **No rule is an iteration cap on the solve**: the stopping test is the
fixed threshold it is now. Mirror-physics asked for exactly this, since an
input-dependent stop would make the equilibrium a non-smooth function of
MaNTA's state.

## Parallel width

Nothing new is threaded. The held step is the same `size` full-state vectors
`C` and `B` the loop already allocates each step, kept one step longer, plus
the small dense blocks. Each step still takes the `size` back-solves of `C`
in the one blocked trace solve, at the cost `npc_traversal` and `trace_solve`
already show, under 3.5% of a step on GF1.

## Stages

| stage | | acceptance |
|---|---|---|
| CC-0 | **Measured.** A probe held the step under the rules above on cold GF1 at θ = 0.1, K = 4, across solves (since replaced by CC-1: `[MEQEquilibrium] ContentChordTheta = 0.1` with `ContentChordUses = 4` is that run's setting, CC-1 always carrying the step across solves as `across = 1` did). MaNTA's \|F\| matched the run without it at every slice to four figures and converged at slice 10. Newton steps 208 → 251, content steps prepared 208 → 70, content step 637 s → 227 s, Newton time −21.5%, wall −14.1%. 181 of 251 steps took the held step; held steps contracted by 0 to 0.094. A quarter of holds reached K = 4. The content refresh, 298 s, is now the largest content leg | — |
| CC-1 | **Built.** `GradShafranovSolver::setContentChord( θ, uses )` and `adoptContentChord()`. The held step has its own slot beside `lastContentStep`, so a tangent never reads it. `meq::Run::setContentChord()` puts the rule on every solver, and every snapshot carries the step held at its state (`EquilibriumSnapshot::contentChordStep`), which a resolve warm from it adopts, so a resolve warm from a snapshot is the same bits whatever was solved since (not across an adapt). The `content_steps_held` count is in `Session.timings()`. Off by default | `test_the_held_content_step_reaches_the_exact_steps_answer`: two resolves, the second's steps all held; every slot within 1.4e-10 of its scale of the exact steps' answer |
| CC-2 | **Measured.** `[MEQEquilibrium] ContentChordTheta` and `ContentChordUses` (4 where not given), through `Session.set_content_chord()`; no TOML key. GF1 cold through mirror-physics at `ContentMomentOrder = 3`, `[accuracy] Target = 1e-3`, θ = 0.1, K = 4, paired against the same run without it: 251 Newton steps against 208, 70 content steps prepared and 181 held; content step 324 s → 106 s, Newton time −22.8%, MEQ time −20.7%, wall 967 s → 793 s (−18.0%). The converged profiles agree to 5.3e-7 of their scale or better. The content refresh (148 s) and the elimination (105 s) are now larger than the content step | GF1 cold A/B through mirror-physics: \|F\| at every slice to 3 digits, MEQ call time reported, `content_steps_prepared` and `content_steps_held` per Newton step reported |
| CC-3 | **Built in `meq.manta`**: on by default at θ = 0.1 (`CONTENT_CHORD_THETA_DEFAULT`) and 4 uses; `ContentChordTheta = 0` turns it off, so a caller writing the key tests the value's presence, not its truth: one that writes nothing for a θ of 0 gets the chord. `Session` and the driver keep it off unless asked; `content_steps_held` in the timings says whether a run took it. | The suite green as before; `MEASUREMENTS.md` gets the A/B table |

## What decides it

The prize is bounded by how many content steps are saved, less the extra
Newton steps the chord's slower convergence costs:

* a step without the prepare costs about 2.5 s on GF1, against about 5.3 s;
* holding the step across resolves, where 1-to-3-step solves leave most of
  the prepares, is where most of the saving is.

So CC-0 has to report three numbers: prepares per Newton step, steps per
solve, and the total, against the A/B's 208 steps and 1363 s of MEQ call
time.

## Open

* **`K`**: a quarter of CC-0's holds reached 4, so a larger cap is the next measurement.
* **Holding across resolves.** Whether the held step stays good from one of
  MaNTA's calls to the next, which is the larger saving, or only within one
  solve. CC-0 measures both.
* **The refreshes.** There are 4.3 content refreshes per Newton step, and two
  thirds of the refreshes that build their points miss the moment cache. They
  are separate from this plan (`content_refresh`, 20% of Newton on GF1), and
  CC-0's histories show whether the line search's trial residuals are taken at
  all from a warm start.
