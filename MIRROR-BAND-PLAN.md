# MIRROR-BAND-PLAN.md: a mirror's band is the whole plasma

**THE USER'S DECISION.** A density is never negative. A box mirror has no
band-edge extension: the band a transport code solves on is the whole
plasma, `ψ_N ∈ [0, 1]`, from `ψ_inner` (the limiting electrode's field line,
`[boundary.electrode]`) to `ψ_bnd` (the limiter's, `[boundary.limiter]`).
Wherever the transport code's boundary values are not zero, F, the densities
and the pressure JUMP at the labels: F is the profiles' inside the plasma and
zero outside. MEQ grades its mesh toward the labels, so that the jump costs
as little as it can. Tokamaks are out of scope.

What the source computes at a label: `F = R² ∂p/∂ψ|_R + …` read from the
tables inside the support and zero outside, so a label where a table's SLOPE
is not zero is a jump of F (`j = 0` in the cut rule's terms), and a label
where only the VALUE is not zero leaves F continuous and the pressure's jump
carried by no surface current. Both are the decision's; the cut rule
integrates either exactly (EDGE-NEWTON-PLAN.md §1.9).

## Inventory: what the band edge and the extension touched

Every place a mirror run met the band edge or the extension, and what it is
now. **Nothing is kept for tokamaks: `meq::BandEdgeExtension` had no tokamak
use**, so it is removed whole.

| where | was | now |
|---|---|---|
| `src/meq/BandEdge.{hpp,cpp}` (1,385 lines) | `BandEdgeExtension`: the band tables on `[α, 1 − α]` extended to the labels — a density by `v tᵖ(1 + a u + b u²)`, a temperature by the knee, `ω` held — with its derivative and transpose for route A, `bandEdgeIntervals()`, `bandEdgeKneeKnots()`, the sign report | **removed**; `src/meq/BandTable.{hpp,cpp}` (308 lines): `bandTable()` on `[0, 1]`, ends to `bandEdgeAbscissaTolerance` = 1e-12, a density or temperature whose Hermite cubic reaches zero anywhere refused (`hermiteMinimum()`, exact per piece) |
| `[source] BandEdgeOrder`, `BandEdgeSmoothness`, `BandEdgeIntervals`, `BandEdgeKnee`, `BandEdgeWarningRatio`, `BandEdge{Ion,Electron}TemperatureOrder`, `BandEdgeOmegaOrder` | the extension's shape | **removed**, each refused by name ("the whole plasma") on a box and a one-sided support |
| `[output] MirrorBandEdge` (default 0.08) | `α`, read by both codes; the lines spanned `[α, 1 − α]` | **removed**, refused by name |
| `[accuracy] BandEdgeTolerance` | the extension's interval count | **removed**, refused by name |
| `meq::Run`: band tables in, the edge-ratio report, `bandEdgeReport` | extended each table, reported `n_s(α)/n_peak` | **removed**; Run reports "band tables on psi_N in [ 0, 1 ], label to label" |
| `meq::ContentBasis` / `ContentSystem` (route A) | Hermite on the band's face knots, extended to the labels through precomputed linear columns, two kinds (`Vanishing`, `Held`) | **trivial**: one Hermite basis on knots spanning `[0, 1]`; `minimum()` exact; `requirePositiveDensities()` before every install, `NonPositiveDensityError` naming the species and where |
| `ContentSource::read()`'s early return where an extended density was not positive | the residual kept `A` there and the Jacobian dropped its derivatives: Newton went linear or stalled (the two TODO entries M-632 measured) | **unreachable**: it throws `std::logic_error` ("installed unchecked"), since no non-positive density is ever installed |
| `densitySignChanges` (Snapshot, Python `density_sign_changes`) | reported a negative extension | **removed** (nothing to report) |
| `Profiles`: a band table's profile | a plain `SplineProfile` over the extended knots | `BandSplineProfile`: reads beyond an end at the end and **counts it** (`outsideReads()`, `outsideReach()`), so a test asserts the source never reads off the band |
| `MirrorGeometry` / `MirrorExtraction` / `inverseBandFamily()` `bandEdge` | the lines' sub-band `[α, 1 − α]` | **trivial**: the run passes 0, the group attribute `band_edge` reads 0. The parameter stays inside the library, where `MirrorInverseBand` solves sub-bands; MB-3 removes it with the attribute |
| `meq::Run`'s ray bracket for the band's warm start | the crossing's last knot | **fixed in MB-0**: with the lines at the labels the bracket missed the outer label's line (below) |
| Python: `meq.BandTable`, `meq.manta` | `alpha` scaling, extension options | `BandTable(psi_n, value, derivative)` on `[0, 1]`; `meq.manta` refuses `MirrorBandEdge` |
| `tests/unit/BandEdgeTests.cpp`, `tests/convergence/BandEdgeSweep.cpp`, `tests/python/test_band_edge.py` | the extension's closed forms, the α sweep | **removed**; `BandTableTests`, `GF1Mirror` (BandEdgeSweep's GF1 instruments, kept), `test_band_table.py` |
| `MEASUREMENTS.md` M-571, M-632 | the extension's measurements | **deleted**; M-570 trimmed to the single-precision gap TODO cites |

## The stages

| stage | what | state |
|---|---|---|
| MB-0 | the extension removed; band tables on `[0, 1]`; a density never negative or zero, at a table and at every content iterate | **built**, branch `feature/mirror-band-whole-plasma` |
| MB-1 | what the jump costs: error against elements, dofs and wall time at `k = 2, 3`, in `ψ`, the labels and the served slots | **measured** (below) |
| MB-2 | grading the mesh toward the labels | **planned**: a priori grading toward the label lines recommended on MB-1's evidence |
| MB-3 | MEQ's geometry on the whole band: the family, its slots and the vacuum table's tool, at the labels | **planned**, with what MB-0 already measured |

### MB-0: built

**Acceptance, and the tests that hold it** (the same tests and bounds in
both builds; run here in double, the single tree not built for MB-0):

* **No density or temperature is evaluated outside the band.**
  `BandTableTests/aBandTablesProfileIsReadOnTheBandAlone` (the counter's
  closed form), `RotatingSourceTests/theBandTablesAreReadOnTheBandAlone`,
  `ContentSourceTests/theBasisIsHermiteOnTheWholeBand`, and
  `ContentDrivenMirror`'s `requireTheBandAlone()` after every solve: zero
  outside reads over the whole Newton.
* **F is exactly zero outside the labels**: `requireTheBandAlone()` reads
  `F` and `dF/dψ` at `ψ_N ∈ {−0.5, −1e-3, −1e-9, 1 + 1e-9, 1 + 1e-3, 1.5}` on
  a lattice of `R` and `z`, `== 0`, and beyond the throat where the
  support's axial bound is the plane.
* **Newton on the content-driven mirror is quadratic with no linear tail**:
  `ContentDrivenMirror/aSteepOuterEdgeIsReproducedQuadratically` (the
  M-632 steep edge, `w/v = −12` per knot interval, on the cut rule under the
  following `τ`), `RunSession`'s steep case solving to the gate.
* **A density is never negative**: `BandTableTests/aDensityOrTemperatureIsPositiveOnTheWholeBand`
  (refused at a knot and between knots, at the exact minimum `1/4 ± δ`),
  `ContentSourceTests/aNonPositiveDensityIsRefusedByName`, `PythonBandTable`.
* **`ContentSource::read()`'s early return is unreachable**: it throws, and
  `ContentSourceTests/aVanishingTemperatureAndAnInfiniteMachNumberAreReadOrRefusedByName`
  asserts the throw.
* The retired keys refused by name on every support
  (`ConfigTests/the_retired_band_edge_keys_are_refused_by_name`).

**Found and fixed in MB-0:**

* With the lines at the labels, the band's warm start bracketed each ray's
  root up to the midplane crossing's last knot. The crossing is the midplane
  gauge's reading (`ψ` integrated from `q` along `z = 0`), the band's sides
  read the boundary flux, and the two put `ψ_bnd`'s level a discretisation
  error apart: 2e-4 m on the shipped mirror at PlasmaSize 0.1, `k = 2`. The
  outer label's line fell outside the bracket and every mirror run lost its
  `_surfaces.nc`. The bracket now runs one band width past the crossing
  (`Run::Impl`, the band's problem).
* `contentRows()` set the held entries before installing them; a refused
  install left them moved. Installed first now.
* A failed `_surfaces.nc` told a mirror to narrow `FluxInnerCut`, which a box
  has no use for; a box is now told to refine at the labels.
* `meq.manta`'s `opening_variables()` still multiplied the angular momentum
  by the retired stretch: a `NameError` on MaNTA's first GF1 solve.
* The fixtures whose profiles fall to a millionth of their peak at the
  labels (the three-species GF1) are cut to `ψ_N ∈ [0.08, 0.92]` and
  stretched to the whole band wherever a test hands MEQ a content or a band
  table (`SessionCases.hpp`'s `gf1EdgeCut`, `test_manta_adapter.py`'s
  `EDGE_CUT`): a transport code hands over nonzero boundary values, and a
  taper to 1e-7 is not positive once projected on 16 cells (deuterium's
  content −1.0e13 per unit `ψ_N` at the outer label, refused by name).
* `test_session.py` read the content asked for by LINEAR interpolation
  between 17 knots, a 10% error of its own between them on the whole band;
  it reads the table's own Hermite cubic now.
* The label-jump warning, the alpha comments in `Run.hpp`,
  `EquilibriumSnapshot.hpp` and `SessionInput.hpp`, and `docs/rotation.rst`'s
  account of the band's tables say what is: the band is the whole plasma
  and F may jump at its labels.

**Open after MB-0, red and named** (`TODO`): route A's contents on the
LABEL LINES miss the content asked for — 6.2e-2 at `ψ_N = 0` and 1.36e-1 at
1 on the shipped mirror, where every line inside is within 4.9e-3 — and the
gap does not move from 9 knots to 65 nor from PlasmaSize 0.1 to 0.025
(inside, both fall to 3.9e-3 to 5e-3). It is not the rows' resolution and
is not yet attributed. `PythonSession` asserts it last, at the bound it
held on the old band. On the same line `PythonResponse`'s `T_e` direction
reads `V′` against Richardson at 1.13e-6 of its scale in one take and
3.96e-7 in another, against the 5e-7 target: a knife edge. And MaNTA's first GF1 solve
(`PythonMantaAdapter`, `test_manta_s_first_gf1_solve_continues_from_the_tables`)
stops at `λ = 0.67` of its continuation: its fixture is MaNTA's initial
state on the OLD band, read on the whole one as another state; MaNTA's
whole-band state replaces it, and whether the stall is a fold or a Newton
that cannot reach an existing solution is open.

### MB-1: what the jump costs

`tools/mirror-band/mb1.py` runs each case on the shipped machine and solver
with ONE thing changed, writes under `runs/mirror-band/`, and tabulates
(`mb1.py table`) each run against a reference:

| case | what | F at the labels |
|---|---|---|
| `control` | `examples/mirror-rotating.toml` as shipped | continuous |
| `jump` | the same, its tables cut to `[0.08, 0.92]` and stretched to `[0, 1]` | jumps, by a few per cent of `dp/dψ_N`'s peak at the outer label |
| `gf1` | `tools/geq-benchmark/cases/gf1/meq.toml`, three species, midplane gauge | 1e-6 of its peak |
| `gf1-jump` | GF1 cut and stretched the same way | jumps; the densities' slopes at the labels 64% of their largest, the densities 10% of their peak |

Each at `k = 2, 3` on PlasmaSize 0.1, 0.05, 0.025, 0.0125 (1,163, 3,295,
10,638, 37,756 elements; trace dofs 5,343 to 170,352 at `k = 2`, 7,124 to
227,136 at `k = 3`), five lines (`ψ_N` = 0, ¼, ½, ¾, 1) at 33 nodes, and
`ψ*` on a 71 × 121 lattice over the band and past each label. An error is
relative: `ψ` to `ψ_bnd − ψ_inner`, a slot to its own magnitude on its line.
Groups: *labels* (`ψ_inner`, `ψ_bnd`), *ψ* (the lattice), *R* (`R_mid`, `R`
along the line, `R_max`, `R_min`), *B* (`B_midplane`, `B` along the line, the
throats), `V′`, `L_∥`, `dR/dV`; *ends* is the lines at `ψ_N` 0 and 1, *inside*
the line at ½.

**The reference, and how its error is known.** The reference is `k = 3`,
PlasmaSize 0.00625 (141,771 elements, 851,712 trace dofs). Its error is
checked three ways: against the next uniform rung (`k = 3`, 0.0125), against an independent
discretisation (`k = 4`, 0.0125, a different `k` and `h`), and by the one
closed form a mirror offers, `R_mid` at each label against the label
point itself, `( 0.1, 0 )` and `( 0.35, 0 )`:

| case | against `k3`, 0.0125 | against `k4`, 0.0125 | `R_mid` pin, inner / outer |
|---|---|---|---|
| `control` | ≤ 1.1e-7; `dR/dV` 1.3e-6 | — | 1.2e-10 / 9.8e-10 |
| `jump` | ≤ 3.8e-7; `dR/dV` 1.4e-6 | ≤ 2.8e-7; `dR/dV` 1.4e-6 | 3.0e-8 / 4.4e-8 |
| `gf1` | ≤ 1.4e-6; `dR/dV` 1.0e-5 | — | 1.4e-9 / 7.9e-8 |
| `gf1-jump` | labels 1.9e-6, `ψ` 1.2e-6, `R` 6.9e-6, `V′` 9.7e-7, `L` 1.3e-7; **`B` 7.3e-5, `dR/dV` 1.5e-4** | labels 1.8e-6, `ψ` 1.2e-6, `R` 5.5e-6, `V′` 1.1e-6; **`B` 4.6e-5, `dR/dV` 8.2e-5** | 5.9e-7 / 5.1e-7 |

So the reference is below 1e-5 in every quantity on `control` and `jump`,
and in every quantity but two on `gf1-jump`. **RED: on `gf1-jump` the
reference's `B` and `dR/dV` at the END lines are not known to 1e-5**: two
independent discretisations at 37,756 elements and the reference at
141,771 differ there by 4.6e-5 to 1.5e-4, while the same slots inside agree
to 3e-6. Their 1e-4 costs below are therefore not measured; their 1e-3
costs are. MB-2's graded reference is what closes this.

**What each target costs, uniform PlasmaSize** (elements to reach it,
log-log interpolated between rungs; "1st": the first rung, 1,163
elements, already does; "—": not reached by 37,756; `R`, `V′` and `L` are
the larger of the ends' and the inside's cost; at `k = 3` `control` and
`jump` reach 1e-3 on the first rung everywhere):

| case | k | target | labels | `ψ` | `R` | `B` ends | `B` inside | `V′` | `L` | `dR/dV` ends | `dR/dV` inside |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `control` | 2 | 1e-3 | 1st | 1st | 1st | 1st | 1st | 1st | 1st | 1,169 | 1,173 |
| | 2 | 1e-4 | 1,743 | 1,824 | 1,617 | 1,652 | 3,082 | 1st | 1st | 2,232 | 6,040 |
| | 3 | 1e-4 | 1,172 | 1st | 1st | 1,243 | 2,073 | 1st | 1st | 1,407 | 3,511 |
| `jump` | 2 | 1e-3 | 1st | 1st | 1st | 1st | 1st | 1st | 1st | 1st | 1st |
| | 2 | 1e-4 | 1,673 | 1,525 | 1,602 | 1,285 | 2,551 | 1st | 1st | 2,066 | 4,732 |
| | 3 | 1e-4 | 1st | 1st | 1st | 1,326 | 1,787 | 1st | 1st | 1,583 | 2,476 |
| `gf1` | 2 | 1e-3 | 1st | 2,496 | 1,462 | 2,710 | 4,446 | 1,188 | 1st | 2,810 | 4,630 |
| | 2 | 1e-4 | 4,280 | 5,938 | 4,335 | 8,381 | 11,226 | 3,200 | 1st | 12,313 | 14,846 |
| | 3 | 1e-3 | 1,186 | 1,406 | 1st | 1,348 | 3,244 | 1st | 1st | 1,686 | 2,913 |
| | 3 | 1e-4 | 2,320 | 2,967 | 1,864 | 2,638 | 5,924 | 1,658 | 1st | 5,670 | 6,704 |
| `gf1-jump` | 2 | 1e-3 | 1st | 2,266 | 1,467 | 2,599 | 4,253 | 1st | 1st | 2,617 | 4,352 |
| | 2 | 1e-4 | 4,735 | 5,849 | 4,730 | —, 1.0e-4 at 37,756 | 10,159 | 3,226 | 1st | —, 1.6e-4 | 18,189 |
| | 3 | 1e-3 | 1st | 1,377 | 1st | 1,906 | 2,628 | 1st | 1st | 1,784 | 2,416 |
| | 3 | 1e-4 | 2,801 | 2,956 | 2,189 | (27,521) | 5,180 | 1,768 | 1st | —, 1.5e-4 | 5,497 |

(parenthesised: within the reference's own error in that slot, so not a
measurement.) Wall time is in `mb1.py table`'s per-run rows, but **it does
not rank anything here**: the
machine's load moved through the runs (`gf1-jump`, `k = 2`, 37,756
elements: 423 s to solve in 7 Newton steps, against 72 s at `k = 3` on the
same mesh), so elements and dofs are the cost this table states. Newton
takes 2 to 3 steps on `control` and `jump` and 6 to 7 on `gf1` and
`gf1-jump` alike (the jump adds none), its tail quadratic to round-off on
the references (orders 1.8 to 2.2), not a crawl. The
band's own geometry (`MirrorLineCount` 5, 33 × 33 nodes) took from a
fraction of the solve's time to 40 times it on `gf1-jump` (`k = 3`,
PlasmaSize 0.05: 119.5 s against 4.3 s): MB-3's cost to measure.

**Does the jump decide it?** Two comparisons, each changing the jump alone.
On the shipped mirror (`control` against `jump`, `F`'s jump a few per cent
of `dp/dψ_N`'s peak) the costs agree within the ladder's resolution at both
targets: there the jump costs nothing measurable. On GF1 (`gf1` against
`gf1-jump`) the INSIDE costs the same with and without it (`B` inside, `k = 2`:
11.2k against 10.2k elements to 1e-4; `dR/dV` inside 14.8k against 18.2k),
and so do the ends at 1e-3 (`B` 2.7k against 2.6k): GF1's interior cost is
its profiles', not the jump's. **At 1e-4 the jump decides the END slots.**
Without it `B` and `dR/dV` on the label lines fall by 5 to 11 a halving of
`h` (`k = 2`, PlasmaSize 0.05 → 0.025 → 0.0125: `B` 5.9e-4, 6.4e-5,
6.0e-6; `dR/dV` 6.4e-4, 1.3e-4, 1.5e-5) and reach 1e-4 at 8.4k and 12.3k
elements (`k = 2`) or 2.6k and 5.7k (`k = 3`). With it they fall by 1.6 to
3.5 a halving (`B` 5.5e-4, 3.5e-4, 1.0e-4; `dR/dV` 5.6e-4, 3.1e-4, 1.6e-4),
and `dR/dV` does not reach 1e-4 by 37,756 elements at either degree.
**Raising `k` does not buy it back**: at PlasmaSize 0.0125, `B` on the label
lines reads 1.0e-4, 7.3e-5 and 4.6e-5 against the reference at `k = 2, 3`
and 4, where inside it reads 2.3e-5, 2.6e-6 and 3.0e-6 (the last at the
reference's own level). Both readings lean on a reference the RED above
says is not known at the ends, so they are checked against the `k = 4` run
instead: there `k = 3` and `k = 4` at PlasmaSize 0.0125 differ by 3.2e-5 in
`B` and 7.1e-5 in `dR/dV` on the label lines and by 7.6e-7 and 2.2e-6
inside, the same `h` and the next `k`, no reference involved; and `B` on
the label lines at `k = 2` falls 5.0e-4 → 3.3e-4 from PlasmaSize 0.05 to
0.025 against it (5.5e-4 → 3.5e-4 against the reference), a halving
resolved to about 20% since the two references sit 4.6e-5 apart there.
The LAST halving's ratio is not resolved by either. The jump's cost is
local to the label lines, which is what MB-2 grades for. The fits `e = c( h^p − h_ref^p )` to the `gf1-jump`
end slots give `p` 0.7 to 0.75 for `B` and `h ≈ 3` to 5 mm for 1e-4 (an
extrapolation, three points each, a rough guide only).

**The design point, 1e-3 to 1e-4.** 1e-3 everywhere costs the first rung
on the shipped mirror with or without a jump, and 2.6k to 4.4k elements on
`gf1-jump` (`k = 2`) or 1.9k to 2.6k (`k = 3`). 1e-4 costs 1.4k to 6.0k on
the shipped mirror. On `gf1-jump` it costs 3k to 6k at `k = 3` everywhere
but at the end lines, whose `B` and `dR/dV` the uniform ladder does not
bring to 1e-4 by 37,756 elements.

### MB-2: grading toward the labels

**The options.**

| | what | measured on MB-1's runs | for a MaNTA session |
|---|---|---|---|
| A, a priori | `halfdisc.py` grades toward the label lines: a gmsh `Distance` field from points on the two label lines and a `Threshold` to a label size within a band of width `w`, joined to the plasma and coil `Box` fields by their `Min` (`_install_size_field()`), so nothing else about the mesh moves. The lines are the vacuum's (MEQ's filaments, exact to round-off, MB-3c's table) or a first solve's (`_surfaces.nc`, `psi_n` 0 and 1) | the solved label lines lie within 1.5 mm of the vacuum's on the shipped mirror (`control`, `jump`, at `k = 3`, PlasmaSize 0.00625, the vacuum level line through the same label point from the run's own filaments) and up to **32 mm** on `gf1-jump` (`z = −0.46`): the vacuum lines serve the shipped mirror at any `w` of a few mm; GF1 grades from its own first solve, or a band 3 cm wide | the mesh is made once, before the session; `w` has to cover the label lines' excursion over the session, which the first solve and the session's own range of `β` bound |
| B, a posteriori | the driver's adaptive loop (`[adaptivity]`, Dörfler, the residual estimator), as it ships | `gf1-jump`, `k = 2`, from PlasmaSize 0.1, θ 0.5: at 3,152 elements (8 cycles) against the uniform 3,295 its errors are 11× smaller in the labels, 8× in `ψ`, 5× in `R`, 6× in `B`, 4× in `dR/dV`. **It does not refine at the labels**: its median element size is 15 to 23 mm at every `ψ_N` in `[0, 1]` and 93 mm past `ψ_N = 2`, so it wins by leaving the vacuum coarse, and its worst slot is still `B_midplane` on the inner label (3.5e-4). **At `k = 3` it stops in `FieldTransfer`** on its first hand-off (the runs asking 2, 4 and 6 cycles all exit 1 there): `TODO`, *Adaptive GF1 stops in the warm transfer*, the same node at `( 0.001071, 2.833959 )` | only before the session: MaNTA's mesh is fixed through it |
| C, both | B started from A's mesh | not measured | as A |

**Recommendation: A, with B as its instrument.** MB-1's evidence is that
the cost above the interior's is LOCAL to the label lines: with the jump
the end slots fall by 1.6 to 3.5 a halving of `h` whatever `k`, where
without it they fall by 5 to 11 and the inside is unchanged (MB-1, *Does
the jump decide it*), so what buys them back is a small `h` within a band
around each line, and a uniform or a plasma-wide refinement pays for that `h`
everywhere. The estimator does not find the labels on its own (its
placement above), and cannot run where MaNTA runs. A's elements, at a
label size `h_L` over a band of width `w` on two lines of length `L ≈ 3 m`,
number about `2 L w/( 0.43 h_L² )` beside the interior's: for the end slots'
1e-4 on `gf1-jump` that is `h_L` 3 to 5 mm (the fits in MB-1), about 1e4
elements at `w = 2 cm`, against more than the 37,756 of the finest uniform
rung, which does not reach it. **That estimate is MB-2's to measure, not a
result.**

**MB-2's acceptance.** On `gf1-jump` and `jump`, `k = 2` and 3, A, B (at
`k = 2` until the transfer defect is fixed) and C, each as a ladder: the
elements, trace dofs and solve time to reach 1e-3 and 1e-4 in every group
of MB-1's table, the end slots included, against MB-1's uniform ladder,
measured against a reference whose own error is below 1e-5 in EVERY slot
— which MB-1's uniform ladder cannot give for `B` and `dR/dV` at the ends
(MB-1, *The reference*), and A's graded ladder at `k = 3` should, checked against a `k = 4`
graded run and the `R_mid` pin. The label size and `w` are parameters with
derived defaults (from `[accuracy] Target` and the line spacing), tested off
default; no literal sizes.

**Parallel width.** Meshing: gmsh's 2-D mesher over `Mesh.MaxNumThreads2D`;
the size field is one nearest-point query per mesher point against a few
thousand label points (gmsh's `Distance` field, an ANN tree), once per
mesh. The solve's width is unchanged: the unit is still an element. A
first solve for GF1's lines is one more solve, at the base mesh.

### MB-3: MEQ's geometry on the whole band

MaNTA does not generate geometry; MEQ does. MB-3 makes MEQ serve good field
lines across the WHOLE band, the electrode's and the limiter's label lines
through the throat included, from a solved equilibrium (`_surfaces.nc`,
`eq.surfaces()`, `Snapshot.lines()`) and from the vacuum table's tool.

**What MB-0 already measured** (the MB-1 runs, `tools/mirror-band/mb1.py`):

* **The family reaches the labels.** With MB-0's bracket fix the run serves
  lines at `ψ_N = 0` and 1 on every case and rung tried (41 runs: `k = 2`
  to 4, PlasmaSize 0.1 to 0.00625, uniform and adaptive). On the shipped
  mirror (`control`, `jump`) no line carries a status bit, the label lines
  included: the throat is a smooth single maximum there as inside. On GF1,
  with and without the jump, every run flags the lines at `ψ_N` ½, ¾ and 1
  `MirrorMinimumOffMidplane`: `B` is not least at the midplane there (its
  least 0.88 to 0.99 of `B_midplane`, at `z = ±0.06` to `±0.13 m`, on the
  reference), while it is at `ψ_N` 0 and ¼. That is GF1's field, not the
  labels': the flag is the same without the jump, and not on the inner
  label's line. A transport code reading `B_midplane` as a GF1 line's
  least field is told otherwise by the flag.
* **A label line passes through its label point to the solve's error** — the
  closed form MB-3 pins: `R_mid(0)` against the electrode's 0.1 m and
  `R_mid(1)` against the limiter's 0.35 m. Measured (MB-1's runs, m,
  inner / outer): `control` at `k = 2` 2.9e-5 / 3.4e-4 at PlasmaSize 0.1,
  1.2e-8 / 2.1e-9 at 0.0125; `gf1-jump` at `k = 2` 6.4e-4 / 1.1e-3 at 0.1,
  2.4e-6 / 2.7e-6 at 0.0125, and the reference (`k = 3`, 0.00625) 5.9e-7 /
  5.1e-7. MB-3b turns this into a convergence assertion.
* **Every slot at a label is a one-sided reading, and exact as one.** The
  band is collocated inside and its `ψ` sides are boundary data, the solved
  flux's level lines; the source the band reads is the profiles' inside the
  plasma. So `R`, `B`, `V′`, `L`, `dR/dV` and their tangents at `ψ_N = 0, 1`
  are the map's own values and derivatives at its ends, with no reading
  across the label, where `ψ` is `C¹` and its second derivatives jump when
  F does. Measured: where F is continuous at the labels the ends converge
  with the inside, no slower (MB-1's `control` and `gf1`, *ends* against
  *inside*); where it jumps, the ends' `B` and `dR/dV` converge more slowly
  than the inside (MB-1, *Does the jump decide it*): MB-2's to buy back.
  It is the solve's own field (MB-3a, `MEASUREMENTS.md` M-636): `ψ_h` at
  the labels converges as inside, its gradient read straight from the
  solve converges 1.4 to 3.2 a halving at and within a few mm of the
  labels at `k = 3`, `k = 4` does not recover it, and the served `B`
  tracks it. Grading the mesh there is the user's decision.
* **The band's own expansion converges more slowly once it reaches the
  labels.** `MirrorInverseBand/theShippedMirrorsBandSolvesWarmFromItsContours`
  (IE-1's acceptance, M-580, measured on `[0.08, 0.92]`) is RED on the whole
  band: on the shipped mirror at PlasmaSize 0.02, `k = 2`, `17 × 17` nodes,
  the nodes lie 3.9e-7 m from `ψ̃`'s contours (bound 3e-7; 1.6e-7 on the old
  band), and the `ψ` ladder's 17 against 33 nodes reads 9.3e-7 m against its
  3e-7 floor (9 → 13 → 17: 3.1e-4, 9.5e-6, 9.3e-7 m). Not yet separated:
  `ψ̃`'s own error in the label's cut elements, against the band's `ψ`
  resolution at its ends.
* **The vacuum table's tool** (`manta/mirror-physics/tools/meq_vacuum_field.py`
  over `meq_tables.py`): run here on a copy, on this branch's module,
  `examples/mirror-rotating.toml`, `--margin 0 --lines 20 --ns 65`.
  As it stands it does not run on MB-0, and it needs two changes:
  1. `meq_tables.solve()` puts `MirrorBandEdge` into `[output]`, which MB-0
     refuses at any value: drop the key and `--band-edge`.
  2. `make_table()` asks the end lines by `R_midplane = [rmin, rmax]`. At
     `--margin 0` those ARE the label lines, and the family's own `R_mid`
     there reads 0.1 + 1.1e-15 m: refused as outside the family by one
     rounding. Ask them by `psi_n = [0, 1]`, which names the label lines
     exactly (and on a solved plasma, where the gap is the solve's error and
     not a rounding, is the only right request).
  With both, it runs: the table's `ψ_N` spans 0 to 1, `R0` 0.1 to 0.3 m
  to 1.1e-15 m, no status bit on any line, the label lines lie on `ψ_c`'s contours to 3.5e-16 m (the
  vacuum is the filaments' closed form), check 1 (`2π∮dl/B` against `V′`)
  reads 3.9e-8, and its resolution check (`k` 2 → 3, mesh × 1.5, nodes 65 →
  129, lines 20 → 30) moves `B` 3.4e-7, `R` 1.7e-7, `dV/dψ` 1.8e-7, `L`
  3.1e-7. At margin 0 `place_labels()` returns the bracket's ends, `rmin`
  and `rmax`, so the root-finding there is the identity. MEQ's refusal now
  names the family's ends in the label asked and says the label lines are
  `psi_n` 0 and 1.

**What MB-3 builds:**

| | what | acceptance |
|---|---|---|
| MB-3a | the band to the solve's error on the whole plasma: separate `ψ̃`'s error in the labels' cut elements from the band's `ψ` resolution at its ends, and fix whichever it is. On GF1 with the jump it is the solve's field (M-636), reported for the user's grading decision; the shipped mirror's IE-1 red is not yet separated | IE-1's bounds (`MirrorInverseBand`, red now) on `[0, 1]`, unchanged |
| MB-3b | the slots at the labels under `h` and `k`: `MirrorGeometry/theShippedMirrorsFamilyConvergesUnderHAndK` and its single twin extended to the label lines, on a jump case beside the shipped control | the label lines' `R`, `B`, `V′`, `L`, `dR/dV` within 5e-7 of the reference at the rung MB-1 names, in double and single; `R_mid` at both labels against the label points |
| MB-3c | the vacuum tool's label lines | MaNTA's two changes above (MaNTA's tree); MEQ's: `eq.surfaces()` accepts an `R_midplane` or `V` within rounding of a label line as that line, or keeps refusing and says so (decided in MB-3) |
| MB-3d | the internal `bandEdge` parameter of `MirrorGeometry`, `inverseBandFamily()` and `MirrorExtraction`, and the group attribute `band_edge` | removed; `MirrorInverseBand`'s sub-band cases (`gf1sBandSolvesWhereItsFirstRungCannot`, at 102/1024) re-posed on the whole band or deleted with the reason |

**Parallel width.** Two more lines of a family the band already serves:
the band's Newton is one dense solve on `N_ψ N_σ` nodes, threaded and
bit-identical across thread counts (M-614); each line is an independent read
of the band, so the unit is a line, there are `MirrorLineCount` of them
(5 to 120), and each costs one Clenshaw evaluation over `N_σ` nodes and
`q̃`'s sample at `MirrorNodeCount` points, a few thousand points a family.
MB-3a's separation is two runs per rung; no new loop is serial.

## MaNTA's change

Configuration only: **its grid spans `ψ_N ∈ [0, 1]` (no `MirrorBandEdge`
anywhere), and its boundary values are nonzero, positive, and can be made
lower.**

Beside it, relayed and not MaNTA's physics: the vacuum table's tool takes
MB-3c's two changes (no `--band-edge` or `MirrorBandEdge`; the end lines
asked by `psi_n = [0, 1]`), and MEQ's fixture of MaNTA's first GF1 solve
wants MaNTA's initial state on the whole band in place of
`tests/data/manta-gf1-initial.dat` (MB-0, *Open after MB-0*).

## What each stage changes

| stage | tests | docs | `TODO` |
|---|---|---|---|
| MB-0 | `BandTableTests` (new), `ContentSourceTests`, `RotatingSourceTests`, `ConfigTests`, `ContentDrivenMirror`, `RunSession`, `ContentResponse`, `SessionSmoothness`, `MirrorGeometry`, `MirrorInverseBand`, `GF1Mirror` (from `BandEdgeSweep`), `PythonBandTable`, `PythonSession`, `PythonResults`, `PythonMantaAdapter` | `configuration.rst` (*A mirror's band: the whole plasma*), `output.rst` | the two route-A sign entries closed; `TAU_K`'s note |
| MB-1 | none: a measurement, `tools/mirror-band/mb1.py` | `MEASUREMENTS.md` (the tables below, once accepted) | — |
| MB-2 | `ConfigTests` (the grading keys: refused where meaningless, defaults derived from `[accuracy] Target`, run off default); a convergence case on `gf1-jump` whose end slots reach 1e-4 on the graded ladder at fewer elements than the uniform one, against a graded `k = 3` reference checked by `k = 4` and the `R_mid` pin; `RotatingMirror` on the shipped example graded; `PythonSession`'s label-line red re-read on the graded mesh | `configuration.rst` (`[mesh.generate]`), `running.rst` | — |
| MB-3 | `MirrorInverseBand` (IE-1 on `[0, 1]`, red now); `MirrorGeometry`'s `theShippedMirrorsFamilyConvergesUnderHAndK` and its single twin on the label lines (`B_throats` red now), with a `jump` twin and the `R_mid` pin; `PythonResults` (`band_edge` gone); `PythonSession` (`eq.surfaces()` at a label by `R_midplane` within rounding, as MB-3c decides) | `output.rst` (*A mirror's open field lines*), `surface_geometry.rst` | — |
