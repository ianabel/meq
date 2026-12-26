# Making the suite faster and more targeted

The recorded ctest costs (`builds/double/Testing/Temporary/CTestCostData.txt`)
add up to about 38,000 s over 242 tests. The 36 tests that take 60 s or more
carry 95% of that, and the session tests (`RunSession*`, `SessionSmoothness`)
about 25,000 s of it. So every change here is in those 36. **No change may
weaken an assertion**: a case is merged, shared, split or moved to a study, and
what it asserts stays asserted somewhere in the suite.

The savings below are estimated from the code's structure and the recorded
costs, not from per-case timings. Each tier is checked against a timed pass of
the long tests on an idle machine, before and after.

## The budget

The suite is run more than once a week, so its wall time is a budget and not
a consequence: **the whole suite within 1 h at `ctest -j4`, and no single
ctest above 10 min.** The fast tier, `ctest -LE long`, stays within 10 min.
A check that cannot meet the budget on its fixture moves to a smaller fixture
that shows the same property, and the large fixture's run becomes a
`disabled()` study or a `weekly` label, never the only place the property is
asserted. Tiers 1 to 3 below do not reach it on their own: what does is
Tier 4's PARDISO item and the fixtures of the session tests (Tier 5).

## Where the suite stands

Tiers 1 to 3, the PARDISO item, the eleven output points and Tier 5 are
in (below). A ctest's time in a whole-suite run is up to 3 times its time alone (`ContentResponseBand`
929 s alone, 2,836 s in the suite), so per-ctest times are compared alone
or at a stated `-j`. The tests' reproducible `N` at 8 or 4 makes no
difference alone (929 s and 1,026 s). The ctests above 10 min in the last
whole suite take, alone at `ctest -j2`: `MirrorGeometry` 576 s and
`AdaptiveTarget` 355 s (M-777), `MirrorLabelExtension` 581 s (not re-timed since its rungs became one mesh refined, M-783),
`PlasmaEdgeConvergence` 358 s and `MirrorBoxCutRule` 270 s.

## Tier 1: work that asserts nothing, or repeats a solve exactly

| | change | saving | what stays asserted |
|---|---|---|---|
| T1-1 | `RunSession`'s three `theCostOf…` cases become `disabled()` studies, run by name; the `cost` group leaves ctest | ~2,100 s | nothing is lost: they require only that their solves succeed |
| T1-2 | `SessionSmoothness`: the ±h step table (72 of 176 resolves) moves to a disabled study | ~1,000 s | `requireSmooth()` reads only the floor and the fine scan's spike |
| T1-3 | `MirrorTableResponse`: the session-τ arms, which match the fixed τ to round-off on this fixture (its header), become disabled studies | ~780 s | the cut rule and the fixed rule, each under fixed τ |
| T1-4 | `test_manta_adapter.py`: `_lines_differenced`' three identical k = 3 sessions become one module fixture | ~10–20 min | every case reads geometry only |
| T1-5 | `test_manta_adapter.py`: the output-time case opens from a restart of the fixture's answer, not a cold first Solve | ~5–10 min | the property is about the steps after the opening |
| T1-6 | `QDrivenConsistency`'s limited box solves its reference once; `QDrivenFreeEdge`'s default-tracer arm and `MirrorBoxCutRule`'s damped arm, printed only, move to studies | ~100–200 s | the 1e-15 tracer's bound; the default's stop contract |

Not taken: the `finally` resolves in `test_manta_adapter.py` that restore the
session are warm at the answer's own state, so they take no Newton step and
cost little; a `hold()` in their place would leave the solver as the
differences left it, which the next case may read.

## Defects found in the review

* `test_each_solve_is_timed_by_leg` asserts ratios of wall times, which a
  loaded machine moves: the remainder is now a missing leg only where the
  wall and the CPU clocks both show it.
* `ContentResponse.cpp`'s last resolve required only that a restart
  converges; it asserts the base's state to the bit.
* `SafetyFactorShapeDevice_debug` reads the host loop twice in a host build,
  so beyond the debug Device's memory checks it compares a loop with itself,
  and its registration calls it cheap at 128 s: where the time goes is to be
  measured before its registration changes.

## Tier 2: merging cases that rebuild the same history

What a merged case loses is diagnosis: a red says that something differs, and
the parts are run apart to say which.

* The reproducible GF1 history is built six times in `RunSessionThreads`,
  `RunSessionSpare` and the hold case; the hold case's is the spare case's
  exactly (~1,000–1,500 s).
* `RunSessionAdapt`'s adaptive cold solve, 11 times where about 6 do
  (~700–1,000 s).
* `RunSessionLong`'s three per-variant mirror cases, 16 cold solves where 8 do
  (~800 s).
* `RunSessionContent`'s repeated cold solves, and one `ContentResponse` case's
  third GF1 solve (~300–500 s each).

## Tier 3: splits for `ctest -j` (wall time only)

`DriverAcceptance` (44 cases) in about five groups, keeping the cases that
share a static together; `PythonMantaAdapter` in three or four; and
`RunSessionAdapt`, `MirrorBoxCutRule`, `MirrorTableResponse` and
`RotatingMirrorBorder` in two or three each.

## Tier 4: savings that need code or a measurement first

* **PARDISO's reproducible solve**: every PARDISO call runs at N threads and
  solves blocked (M-774). Its saving across the bit-for-bit tests is to be
  measured on an idle machine.
* **Output points**: the adapter's fixture sessions serve 11, the GF1 case
  MaNTA's own 301.
* `AdaptiveLabelLines` runs 1, 2, …, N cycles as separate solves, which grows
  with N²: a per-cycle hook on `meq::Run` makes it N.
* The rotating mirror's k = 4, level 2 reference is solved in three ctests: a
  `FIXTURES_SETUP` test can write it once a ctest run.
* The device `debug` arms in a host build repeat the host tests' rates to the
  bit (M-383): a coarsest-rung check keeps their memory-checking coverage.
* `MirrorLabelExtension` at k = 2: its design rate is l + 1 = 2 either way,
  but it is to be re-measured before it is adopted.

## Tier 5: fixtures sized to the property

The session tests assert contracts -- a resolve is a restart to the bit, the
bits do not move with the thread count, a hold reinstates a snapshot, an
adapt changes nothing below target -- that are properties of the session and
not of the band's resolution. **Their time is the band's**: derived, the
counts ladder reaches its cap of 65 on both session fixtures and costs about
120 s a state, against 2 to 4 s at 25 by 25; the mesh and the degree hardly
move it (M-775).

* **Done, the C++ session tests.** `SessionCases.hpp` fixes the band at 25
  by 25, `meq.manta`'s count for a coupled run. The cases whose assertion
  reads the derived counts or the ladder -- the decisions a resolve and an
  adapt keep, the warm band against the ladder's last rung -- take
  `ladderBand()`, the ladder capped at 17. `MirrorTableResponse` keeps each
  line's nodes at 129, its set-aside bound being a share of them. The
  thirteen ctests take 2,057 s together at `ctest -j3`, each under 7 min
  (M-775).
* **Done, the Python session tests**, which run at MEQ's default
  `[accuracy] Target` and so on the derived band: `harness.session_band()`
  and the MaNTA adapter's `[MEQEquilibrium]` table fix it at 25 by 25;
  `test_the_bands_counts_are_decisions` and
  `test_the_mirror_defaults_are_derived` take `harness.ladder_band()`, and
  the 25-by-25 rule's own case takes the counts out of the table. The six
  ctests take 305 s together at `ctest -j2`, each under 4 min (M-775).
* **Done, the remaining ctests above 10 min.** `MirrorGeometry`'s cases
  that assert how a traced family is built run on the exact field at twice
  its cell, and its driver suite is `MirrorGeometryDriver`;
  `AdaptiveTarget`'s session case is `AdaptiveTargetSession`, and its warm
  judge, which says which way the session went wrong and asserts nothing
  the cold judge does not, is a study run by name (M-777).
* **Next**, re-measure the `long` label in a whole-suite run, against the
  budget: an hour at `-j4`, no ctest above 10 min.
