# Performance runs owed

**F shaped still fails its first bordered Newton on every cold rung** and is
solved by the Picard-then-Newton retry, to the same currents. The cause is
measured ([M-315](MEASUREMENTS.md#m-315)): the support is frozen at the guess's
X-point flux, 0.0914, while the `psi_bnd` unknown starts at zero and the first
step carries it to −0.188, so `F` jumps at the frozen edge and the Jacobian
cannot see it. Starting `psi_bnd` at the edge cures F and is a branch control;
so are three ways of making the source continuous. None is landed, and the
candidate left is a continuous source as a rung reached only on failure.

**C's k2 h1.00 rung exits 4**, a best fit at a target residual of 4.7e-09, with
the fix and without it: the inverse best fit's stationarity stop (`TODO`, the
single-precision round's item 3), not a branch question.

## Memory: a graded mirror's cut elements cost 17 regular ones

A run must fit in 8 GB; going over is the user's decision. GF1 with F jumping
at both labels (AS-0's `gf1-jump`, k = 3, graded toward the labels by
`tools/adaptive-session/reference.py`) breaks that rule because of three
structures. Peak resident set, sampled every 0.5 s, with each phase named by
gdb stacks at every 0.5 GB step and attributed by massif on the 4,504-element
rung:

| label size | elements | cut by the labels | solve peak | output peak | wall |
|---|---|---|---|---|---|
| 30 mm | 4,504 | 438 | 1.07 GB | 3.54 GB | 191 s |
| 16 mm | 12,979 | 864 | 2.53 GB | 4.70 GB | 205 s |
| 8 mm | 42,554 | 1,649 | 6.52 GB | 7.47 GB | 232 s |
| 2 mm | 92,366 | 6,570 | — | 19.2 GB | 284 s (M-682) |

The three solve peaks fit 1.575 MB a cut element plus 93 KB an element, with
a constant of −0.04 GB. That fit predicts 18.6 GB for the 2 mm run, which peaks at 19.2.

* **The cut rule's per-element cache, about 1.58 MB a cut element.**
  `SourceIntegrator::sharedRules` (`GradShafranov.hpp:2094`) keeps each cut
  element's last rule, its motion included. `builtRule()` fills it at
  `GradShafranov.cpp:1790` (`slot->rule = out`), and
  `shareResidualMotion()` (`GradShafranov.cpp:3300`) sizes it for the whole
  solve. Each cut element has about 5,960 inside and outside points
  on `cutGaussPoints()`'s exact count, which the table above is at and a given
  `VolumeDegree` takes; on the derived count (`cutGaussPointsWithin()`,
  → **[M-823](MEASUREMENTS.md#m-823)**) it has a tenth of that at `k = 2` and
  the cache is smaller in proportion, the peak not yet re-measured. Each point carries
  3 × 10 motion doubles. Massif at the peak: 633 MB of motion and 63 MB of
  points, 57 % of the heap, 1.59 MB a cut element. Grading toward the labels
  multiplies exactly this count, so at 2 mm it is about 10 GB of the 19. The
  motion is 91 % of the cache. Caching a rule without its motion would keep
  the reuse and drop that 91 %. The cost is rebuilding the motion where the
  gradient and the rows ask for it, which is not yet measured. It is the
  control `CutPlasmaEdge::shareRuleMotion` (C++ only), a trade of time for
  memory, and the user decides it.
* **The band's dense Jacobian, 2.13 GiB, whatever the mesh.**
  `evaluate()` sizes it 4n² at `InverseBand.cpp:316`, n = 65 × 130 nodes at
  the ladder's cap (`InverseBand.cpp:1580`). The LU (`InverseBandField.cpp:79`)
  factors it in place and keeps it as `lastFactors`. The 33-node rung's
  0.55 GiB stays alive while the 65-node rung allocates its own, because the
  ladder keeps the last rung that solved in case the next one fails. On the
  8 mm rung the band takes 217 s of the 310 s wall time. It reaches the cap
  on every graded rung here; MB-1's uniform h = 0.00625 stopped at 33.
* **The bordered Newton's columns, about 38 KB an element.** Every step
  holds 67 columns at the full state's length, n = 36 per element
  (12.3 MB each at 42,554 elements). They are 32 exterior modes, kept in
  `exteriorColumnCache`; 32 gauge knots (`assembleGaugeColumns()`,
  `GradShafranov.cpp:18451`); the residual and the normalisation column; and
  the solve of each one (`exteriorZ`, `gaugeZ`, `y`, `z`). `ArrayMult` stages
  three more trace-length vectors for each column. An exterior column is
  nonzero only beside Γ. The Schur complement needs B Z, not Z, so a final
  solve could replace storing it.

What is in scale: MFEM's element blocks (about 27 KB an element at k = 3);
PARDISO's factor (255,924 equations, 36.4M nonzeros in L + U); the face
quadrature table (14 MB).

## The timing runs owed

None. The inverse race's MEQ arms on F, C and D shaped are
[M-343](MEASUREMENTS.md#m-343) and [M-344](MEASUREMENTS.md#m-344), and IH-0's
five repeats are [M-314](MEASUREMENTS.md#m-314).

## The next hotspots, after the face table and the once-per-step column

Callgrind on fixed-g-mastu at k = 4, one thread, at the M-628 build
([M-627](MEASUREMENTS.md#m-627), [M-628](MEASUREMENTS.md#m-628)), shares of
the whole process:

* **`postProcess()` is 40 %.** It is `MixedSystemForm::ReconstructFluxAndPot()`'s
  per-element LU back-substitutions (`DGETRS`, 25 %) and
  `ReconstructTotalFlux()` (17 %). It runs once, after `solve()`, so a timing
  of setup + solve does not see it, but a user's wall time does.
* **Inside `solve()`, the gradient is the largest leg** (17 % of the
  process): the tabulated face gradient (8.1 %, of which the dense
  accumulation into the face matrix is 2.9 % self) and `ComputeElementH()`
  (7.4 %).
* **`L2_TriangleElement::CalcShape()` is still called 1.12M times** (14 %
  inclusive, most of it the Vandermonde solve). The callers are
  `CalcPhysShape()` in the per-solve re-assembly of the flux mass and
  divergence blocks, and `GridFunction::GetVectorValue()` in the axis search
  (`CriticalPointFinder`, 5.6 %). Tabulating those two the way M-624 and
  M-627 tabulate the source and the faces is the obvious next step. Neither
  is measured in wall time.
* **The condensation cache is refused at the host default.** The
  reaction-following `τ` is a live face constraint, and MFEM's
  `CanCacheCondensation()` refuses beside one. So every gradient redoes
  A⁻¹Bᵀ, A⁻¹Cᵀ and their products, none of which moves. Keeping them is
  MFEM's to build. It is projected at 3.2–8.9 % of setup + solve on one core
  and 0–4.1 % at eight threads, and is bit-identical by construction
  ([M-631](MEASUREMENTS.md#m-631)). That is not worth upstream's work, so the
  request, `HDG-PARTIAL-CONDENSATION-CACHE-FROM-MEQ.md`, is a draft held
  here and not sent. Send it if `ComputeH`'s share of a profile grows.
* **Owed: the face table under a device.** This tree has no device build.
  A device run takes MFEM's batched face kernels where it is allowed them,
  and the table serves only the per-face host route.

## Before any timing that follows a fix

* **A quiet machine.** The race enforces this itself (`--load-max`,
  `--quiet-wait`); `runs/inverse-race/queue.sh` adds a five-minute
  `/proc/stat` gate before each configuration.
* **Commit what is being measured, then build and install from it**, so
  `meq --version` and every record's `provenance.tree` name a commit rather
  than `-dirty`.
* **The race arms at the default `OMP_WAIT_POLICY`**, with
  `OMP_NUM_THREADS=8 MKL_NUM_THREADS=8`, the physical core count
  (`tools/freegs4e-benchmark/cores.py`).

## Not in this round, deliberately

* **Copying `ir4-{f,c,d}-final`** from `runs/freegs4e-benchmark/race-runs/`
  into the tracked `tools/freegs4e-benchmark/race-runs/`, beside the stages
  tracked there. Not decided.
* **Why F's cold start got about 10× cheaper** between `c57ae78` and `0e7177a`
  (k3 h0.50: 307 s to 31 s, same 2 iterations and 3 sweeps). Not measured.
* **E and G shaped**, which have never been run for any code. A separate,
  all-codes stage.
* **The exterior settings.** Moving F's `[boundary.exterior] Radius` from 3.4 m
  to 3.6 m and its modes from 10 to 20 cuts F's error 4–9× at k3–k5, but it
  changes the problem MEQ's file poses, so it is an accuracy decision with its
  own write-up, not a change to slip in under a timing re-run.
