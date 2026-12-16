# fix/tau-edge-term: resume record

UNTRACKED; do not commit this file or `resume/`. The branch's source is WIP
commit aeea931 on fix/tau-edge-term. That commit carries TEMPORARY DIAGNOSTIC
blocks and must not merge as it stands.

**The user's landing rule.** The branch merges only when all of the following hold:
- the cost is back near base;
- the s = 160 margin is resolved, or explained and decided with the user;
- every double red is fixed. None may be moved to known-red.

Precision is double on CPU and on device. Single precision is deferred.
Results copied out of the session's scratchpad are under `resume/`; paths
below are relative to this worktree.

## Design as built (off 93ab6f8)

There are three steps, and the final commit message names all three. It
points to M-642 for the measurements and carries the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

1. **E_K, the cut rule's edge share.** The share is
   `E_K = (1/|K|) Σ_q w_q s [F]_q |det J_q| / (R_q |∇_ξ ψ_h|_q)`, taken over
   the cut rule's surface quadrature (`SourceIntegrator::edgeShare()`).
   Its derivatives:
   - along the element's dofs, through the surface motion;
   - along the cutting label;
   - along source parameters, through `reactionSamples`.

   On the X-point's patch and on a doubly cut box element, E_K = 0, and τ
   reads the pointwise gated c there. The TODO entry for the patch says so.
2. **The C¹ join.** `τ = J_δ(τ_b, s_K r)` with `s_K = θ|K|/((k+1)|∂K|)`
   (`meq::followingTauJoin()` in DeviceNPC.hpp):
   - `δ = join·τ_b`, with `followingJoinDefault` = 0.5;
   - join 0 is the hard max;
   - `∂τ/∂r = s_K w`, with `w ∈ [0, 1]`.

   Host and device share the function. No TOML key sets the join;
   `setTauFollowsReaction(θ, join)` does.
3. **c̄_K, the element's mean reaction.** c̄_K is the mean of
   `(1/R) ∂F/∂ψ` over the element's plasma part:
   - on a cut element, the cut rule's inside points, with rule motion in
     the derivatives;
   - inside the plasma, the element's own rule;
   - outside it, 0.

   Beside the cut rule, `r = c̄_K + E_K`. Off the cut rule, and on patch or
   doubly cut elements, `r` is the pointwise c.
   - c̄_K has no device route. This is stated in the code and in M-642.
   - elementFold()'s criterion is unchanged: c's peak plus E_K, over λ_K.
   - `setTauReactionMotion(false)` drops c̄_K's rule motion, as a mutation
     instrument.
4. **The cost fix: a per-call share table** (coordinator-approved design).
   - `ShareTableNPCOperator` wraps `mfem::MixedSystemNPCOperator`
     (`npcOperatorFor()`), and every Newton, linearise and KINSOL build site
     uses it.
   - Each `Mult()` and each `GetGradient()` fills its own
     `ReactionFollowingStabilization::ShareTable` from that call's x:
     - `fillShareTable()` is one threaded element pass, with per-thread
       scratch, one slot per element, so the bits do not depend on the
       thread count;
     - the gradient's table carries its derivative data from that same pass.
   - Face sides (`openElement()`) borrow an entry only when the element's
     potential values match the table's bit for bit.
   - No table outlives its call, so no key is needed.
   - `edgeShares()`, which serves the border columns, takes its own pass.
   - The earlier step table (StepShareHold, holdStep, stepCovers) is
     deleted. The coordinator rejected keying on potential bits alone.
   - The Picard fixed-point path (around line 9275) still builds a plain
     MixedSystemNPCOperator. Decide whether it needs the table.

Other files touched by the branch:
- `tests/convergence/EdgeShareTau.cpp` (new);
- `ReconstructionMiss.hpp`: joinRegion, and switchedPoints counting
  join-region changes;
- TODO edits: the floor-switch entry is removed; the patch/doubly-cut
  exception sits in the patch entry;
- the M-634 pointer in MEASUREMENTS.md.

An upstream note was written outside this repository:
`~/projects/mfem-hdg-dev/doc/HDG-ELEMENT-SHARE-STABILIZATION-FROM-MEQ.md`.

## Owed before landing

- **Remove every TEMPORARY DIAGNOSTIC** in `src/meq/GradShafranov.cpp`
  (`grep -n "REMOVE BEFORE COMMIT"`):
  - `diagTableCount`, the hit/miss counters under `MEQ_DIAG_TABLE`;
  - edgeShare's `MEQ_DIAG_POINTWISE` switch;
  - the `MEQ_DIAG_JOIN` and `MEQ_DIAG_NOMOTION` overrides in
    `setTauFollowsReaction()`;
  - the `MEQ_DIAG_STEP` hook at the top of the bordered loop. It covers the
    spectrum and element table, the `MEQ_DIAG_JAC` column checks
    (resume/stall/jac-block.txt), and the DIAGJ block.
  - the "Newton step against the linearisation" block before the line
    search. It covers DIAGN, the `MEQ_DIAG_SCAN` merit scan, the DIAGS and
    DIAGSW lines, and its `std::_Exit`.

  Also drop `#include <atomic>` if nothing else needs it.
- **Write M-642 after M-634.** The draft is `resume/M-642.md`; fill in its
  PENDING_* markers. It must cover:
  - double only;
  - cuda parity pending;
  - the debug arm in a CPU tree skipping kernel claims;
  - the margin red;
  - the cost, before and after;
  - GF1;
  - the stall findings.
- **Not to edit:** `docs/formulation.rst` names c_K the peak, and its max
  formula lacks the join. Report this; do not edit it (standing instruction).
- **FollowingTauSeam** is red on main's CUDA tree. It is being fixed on
  fix/double-device-reds, not here. CUDA parity stays pending in M-642.
- **Before the commit:** run the targeted tests only, no full suites:
  - EdgeShareTau, ContinuousReaction, CutRuleTests, CutRouteTests,
    CutRouteParity, CutSourceJacobian, DeviceIntegrals, FollowingTauSeam;
  - MirrorBoxCutRule, PlasmaEdgeConvergence, ReconstructionTangent,
    RotatingMirror, ContentDrivenMirror.

  The earlier logs are in resume/ck-double (branch) and resume/rr-base
  (base).

## Open reds, with evidence and next step

### 1. The s = 160 margin (the GF1-style mirror sweep)

`resume/margin/` holds the inputs (`midplane-th10-s*.toml`,
`mirror-three-species.msh`), `mirror_margin.py` and the results, as
Newton steps (failure = exit 2):

| case | branch | base (93ab6f8) |
|---|---|---|
| th10-s40 | 5 | 5 |
| th10-s80 | 7 | 7 |
| th10-s160 | fails | 13 |
| th10-s320 | fails | fails |
| th4-s80 | 7 | 7 |
| th4-s160 | 20 | 13 |

Findings at th10-s160 (resume/stall):
- **The Jacobian is right.**
  - `applyLinearised` against a central difference of the assembled
    residual, on a seeded random direction, at branch step 15: flux
    6e-13, potential 3.1e-10, trace 4.5e-10 at h = 1e-6, O(h²).
  - Columns:
    - ψ_inner: 1.8e-3 down to 1.8e-9, O(h²).
    - Gauge knots 8, 16, 24: O(h²).
    - ψ_bnd: not monotone (1.6e-4, 7.5e-5, 1.1e-8, 2.8e-9), so the
      residual is non-smooth within about 1e-4 of the span in ψ_bnd. The
      derivative is still right.
  - τ's own derivative is about 2% of J·d.
- **The loop's own Newton step is exact.** J_lin applied to the step
  `[dx; ψ_inner; ψ_bnd; 32 modes; 32 knots]` misses -R by:

  | | potential | trace | border rows |
  |---|---|---|---|
  | branch, step 15 | 9.2e-13 | 1.2e-11 | round-off |
  | base, step 8 | 9.6e-14 | 6.3e-12 | round-off |
- **The merit along the step is smooth; there is no kink.** The scan covers
  about 290 α values with a switch log (resume/stall/scan-*).

  | | branch, step 15 | base, step 8 |
  |---|---|---|
  | minimum | 0.98438 m0 at α = 0.0297 | 0.866 m0 at α = 0.26 |
  | merit at α = 1 | 8.6e8 m0 | 2.07 m0 |
  | second difference of merit/m0 | 29–31 down to spacing 1.2e-5 | about 3.6 |

  - On the branch, the line search's 1/32 is the true minimiser along the
    Newton direction.
  - Face join-edge crossings and element class changes occur along the
    path. c̄_K stays continuous through them.
  - Base has one small bump near α = 6.3e-4.
- **The near-null mode is the same on both.** 1/σ_min = 2.0785e3, 99.6% on
  the border. Its top elements are vacuum and on the floor: c = c̄ = E = 0,
  S least 1.5e-2.
  - The branch's step at 15 has |y| = 27.6 and dψ_bnd = -3.1e-3.
  - Base's step at 8 has |y| = 1.47 and dψ_bnd = +4.5e-4.
- **The paths diverge at step 7.**
  - Dampings agree through step 6: 1, 1/8, 1/2, 1/4, 1/2, 1, 1.
  - At step 7 base takes 1 and the branch takes 1/8. From step 8 the branch
    sits at 1/64 to 1/32.
- **Next:**
  1. Scan step 7 on both trees: `MEQ_DIAG_STEP=7 MEQ_DIAG_JAC=1
     MEQ_DIAG_SCAN=1`, using the step-7 block of
     `resume/stall/chain9.sh`.
  2. Run the 2×2 at s = 160 with `--profile`:
     - base;
     - c̄_K with the join (default);
     - c̄_K with the hard max (`MEQ_DIAG_JOIN=0`);
     - pointwise with the join (`MEQ_DIAG_POINTWISE=1`);
     - pointwise with the hard max.

     Compare damping tables, to find which ingredient sends the path into
     base's near-null mode.
  3. If an ingredient is responsible, make it continuous or fix it. Do not
     retune θ.

### 2. RotatingMirror driver cases (a) and (b): fixed in the test; rerun pending

- The cases are `theShippedMirrorSolvesThroughTheDriver` and
  `theAnisotropicMirrorThroughTheDriverIsTheLibrarys`.
- Cause: the library side left `tauFollowsReaction` at 0, while the driver
  runs the default θ = 10. They agreed before only because the hard max
  never engaged on this case; the join does.
- Evidence (resume/rm):

  | run | (a) gap | (b) gap |
  |---|---|---|
  | branch, join | 1.3e-6 relative | 4.4e-6 |
  | `MEQ_DIAG_JOIN=0` | 5.6e-16 | 2.2e-16 |
  | pointwise, hard max | same as hard max | same as hard max |
  | OMP 1, join | 1.652e-9, unchanged | |
- The fix sets `o.tauFollowsReaction = meq::DiscretisationConfig::
  defaultTauFollowsReaction` in both library Options. No bound moved.
- **Next:** rerun those two cases.

### 3. RotatingMirror `midplane/theGaugeKnotsAreInTheBorderedTangentUnderAFollowingTau` (θ = 1000)

- 34 of 35 quantities resolve.
- "The state" rung is 1.4e-6, against base's 9.7e-7, with the bound at 1e-6.
  Base is already near the bound.
- The Richardson miss is 3.1e-7, against base's 2.6e-9. This suggests face
  points cross a join band edge within the fixed step of 2e-3, which the
  test's comment says must not happen.
- **Next:** run the join, hard-max and pointwise variants
  (`resume/scripts/chain7.sh`). If the band edges are the cause, the step
  rule must ensure no point changes join region. That is an instrument
  change, and it needs the coordinator's agreement first.

### 4. ReconstructionTangent `underAFollowingTauTheTangentIsTheReconstructionsDerivative` (3 cases, q~)

- Evidence is in resume/ck-double/ReconstructionTangent.log.
- The least-spread settling rule picks q~ at a step with small spread (6.4e-10
  at 1e-4) while the miss is still on a plateau: 4.5e-9 there, 2.5e-10 at
  1e-5. On knot 0, ψ* plateaus at about 1.5e-7 from 1e-3 to 3e-5, then
  falls.
- **Next:** run five variants:
  - default;
  - c̄_K with the hard max;
  - pointwise with the join;
  - pointwise with the hard max;
  - c̄_K motion dropped (`MEQ_DIAG_NOMOTION=1`); this should fail far worse.

  Then say with evidence whether the rule is an instrument flaw. Change
  neither the rule nor the bound without the coordinator's agreement.

### 5. MirrorBoxCutRule, k = 3, the face part

- The mutation check is weakened at k = 3.
- Deferred by the coordinator until reds 1 and 4 are understood.

## The cost

- The original defect: c̄_K and E_K were recomputed on every face side, three
  times an element an evaluation. Same binary, s = 40: 44 s with c̄_K against
  9 s with the pointwise switch (resume/cost/diag-*).
- The per-call table is in the source, untimed.
- **Next:**
  1. Run `pbase-1/2` against `pcall-1/2` at th10-s40 with `--profile`, and
     `pcall-omp1` (one) for the thread-count bits. The script is in
     `resume/stall/chain9.sh`.
  2. Compare the legs. Bits must not change with the thread count; compare
     the residual histories with the pre-table branch run
     (resume/cost/edge-1).
  3. If the three border-column passes per step (`edgeShares()`) are a
     material leg, tell the coordinator before keying any cross-call table.
     A key would have to cover the potential bits, every border unknown,
     and a generation over every source, table, mesh and classification
     change.
- **New test, not yet built or run:**
  `EdgeShareTau/eachEvaluationReadsTheLabelsAndTablesAsTheyStand`.
  - A used solver, after only ψ_bnd moves or only ω's table is replaced,
    must give a fresh solver's residual and J·d bit for bit.
  - Both must differ from the first evaluation.

## GF1 (resume/gf1; captures in runs/gf1-stall)

- Branch against base:
  - warm: one stage of 26 steps, against base's refusal followed by 13 + 18.
  - T05, noA, ps03: the same stage sequence as base.
- The python build predates the per-call table, so re-time after it.
- The warm crawl at about 0.237 per full step also appears on base. The
  coordinator has assigned it elsewhere (main's session route).

## Tooling notes

- Builds: `cmake --build <tree> -j6` under nice 19, behind the gate with
  `GATE_LOW_PRIORITY=1` (MB-0 has priority), one job at a time.
- Runs: `OMP_NUM_THREADS=8 MKL_NUM_THREADS=1`.
- `resume/scripts/` holds `gate.sh`, `cont-build-long.sh`, `edge-run.sh` and
  the syntax-check commands.
- The deleted trees were configured like main's double CPU tree against
  `mfem/install-nocuda`. `build-edge-base` built `wt-edge-base`, which was
  93ab6f8 plus the same diagnostic hooks; that worktree is deleted. To
  rebuild base, check out 93ab6f8 in a new worktree and re-apply the hook
  blocks from `resume/base-diagnostic-hooks.diff` (base's adapted copy).
- Another session's job (wt-as RunSession) calls `gate.sh` by its old
  scratchpad path.
