# Requests to MaNTA: the mirror case coupled to MEQ (MC-8)

From MEQ, for MaNTA's owner. MEQ's half of MC-8 is built on `manta/adapter`:
`meq.manta`, a `manta.EquilibriumModel` over a content-driven `meq.Session`
(MANTA-EQUILIBRIUM-PLAN.md section 4.7 and MC-8's row; route A, section 8.5).
The coupled acceptance — tier 0, tier 1 differenced and tier 1 MEQ's own
reaching one steady state on GF1 (DM5), with the equilibrium-solve counts —
needs the mirror case to read its geometry from an equilibrium model. **The
mirror case is mirror-physics' `mirror_plasma`** (`~/projects/manta/mirror-physics`),
a Python case with no C++ counterpart; `src/python-physics/mirror-plasma` is a
frozen copy and is not the one to change.

MaNTA's main admits an equilibrium model beside a case with scalars
(`nScalars > 0`), which the mirror case has, and reads the scalars' geometry
at the `k + 1` basis nodes under `Superconvergent`. MEQ serves its geometry
at the faces and at the basis nodes of the first solve (section 2), which
covers those points.

What MEQ asks of the mirror case:

## 1. Attach the model

```python
import meq                      # first: it binds OpenMP and MKL at import
from meq import manta as meq_manta
manta.registerEquilibriumModel("MEQ", lambda config, grid: meq_manta.model(config, grid))
```

**The factory passes on the whole config it is handed**, on both run paths:
the model reads its own `[MEQEquilibrium]` table and MaNTA's solver keys
under `[configuration]` from it, each table indexed by name (a `TomlValue`
missing a key at its top level searches its subtables, so no solver key is
indexed on the whole config).

with `EquilibriumModel = "MEQ"` and `FieldCoupling = "consistent"` (tier 0)
or `"reduced"` (tier 1; the model declares `response = Model`). The model's
`[MEQEquilibrium]` table, which states nothing MaNTA's own keys state:

| key | meaning |
|---|---|
| `Config` | MEQ's configuration for the box mirror, its species named: a path to its TOML (GF1: `tests/data/mirror-three-species.toml`), or the table itself as `[MEQEquilibrium.Config]`, so one TOML drives MaNTA and MEQ; relative paths in the table read against `BaseDirectory` |
| `Ions`, `Electron`, `Charges` | the species, as MEQ's TOML names them, and each ion's `Z` |
| `Contents` | {ion: column of `states["Variable"]`}: each ion's content `Ñ_s = V′⟨n_s⟩` per unit `x` |
| `IonEnergy`, `ElectronEnergy` | the columns of the ions' and the electrons' energy contents `W` per unit `x`; `T = (2/3) W/Ñ`, one `T_i` for every ion (Q6), `T_e` over the electrons' quasineutral content `Σ Z_i Ñ_i` |
| `AngularMomentum` | the column of `L̃` per unit `x` |
| `ContentScale`, `EnergyScale`, `MomentumScale` | the case's units into SI (1 by default) |
| `MirrorNodeCount` | the nodes per line, odd, fixed for the run |
| `PolynomialDegree` | MEQ's degree (3, D8); the band is the whole plasma, `x = ψ_N`, and `MirrorBandEdge` is refused |
| `ReportTimings` | one line per call to stderr: its wall time, the adapter's legs and MEQ's (Newton steps, the solve and its Newton, the snapshot and the band inside it, then the Newton's own legs and `newton_other`, what none names, the content step's five parts, and the moments' points located with and without their motion and the rows' scatter, with busy cores); off by default, and the record (`model.coupling.timings`, `timing_summary()`) is kept either way |
| `TimingsFile` | each call's record appended as one JSON line (MEQ's legs as `[wall, cpu]`), for reading a run's timings without parsing stderr; relative to the working directory; none by default |
| `ContentChordTheta`, `ContentChordUses` | the content step held across MEQ's Newton steps and from one Solve to the next while the last step contracted by θ or better, for at most the uses given; the residual and stopping test stay exact, so the answer is unchanged. On by default at θ = 0.1 and 4 uses; `ContentChordTheta = 0` turns it off |
| `TraceSolverReproducible` | MEQ's `[solver]` key for the session: PARDISO's reproducible mode at a fixed `N`, the same bits at every thread count and from run to run (off unless MEQ's TOML sets it) |
| `ContentMomentOrder`, `ContentMomentSelection` | the content moments' rule order, and whether the session lowers it per knot interval where that keeps the delivered profiles within a tenth of MEQ's target (true by default). **The order is the TOP of that choice**: leave it out, or ask 6, its default; 3 is the floor, so asking 3 runs order 3 everywhere |
| `MirrorBandPsiNodes`, `MirrorBandSigmaNodes` | the band's counts: MEQ's TOML's, else 25 each at a `Target` of 1e-3 or looser, else derived |
| `ContinuationMinimumStep` | the smallest step of the first `Solve`'s continuation, 2⁻⁶ by default |
| `Extension` | MEQ's `[source.extension]` table for the session (`Type = "smooth"`), off by default |
| `RestartFile` | the `.nc` the model wrote beside MaNTA's restart file, set by the driver on a restart; without it the first `Solve` continues from the tables |
| `BaseDirectory` | what `Config`'s and `RestartFile`'s relative paths are read against |

**From MaNTA's `[configuration]`**, one source of truth: `Superconvergent`
(false where absent) is the scheme, and `PolynomialDegree` (or its alias
`Polynomial_degree`) the degree, required except on a restart, whose order is
the restart file's (`restartRunOrder()`). The first `Solve`'s `k + 1` basis
nodes a cell fix `k` on every path, and a `PolynomialDegree` that disagrees
with them is refused there, naming both. A `[MEQEquilibrium]` that still sets
`Superconvergent` or `TransportDegree` is refused, saying to delete them.

## 2. The label and the points

- **`x = ψ_N`** on `[0, 1]` (DM1), the band the whole plasma, the case's own label.
- **The geometry is served at the grid's faces, at the `k + 1` basis nodes
  every `Solve` is handed (`Y.getPoints()`, in both schemes), and, under
  `Superconvergent`, at each cell's `k + 2` star nodes**
  (`Postprocessor::starPointsOn()`), where the transport physics and tier 1's
  `A_g` read it; the model places the star nodes from the grid and the degree
  at its first `Solve`, exactly as MaNTA does. All of them are frozen for the run with the
  rest of MEQ's extraction decisions, so the scalars' second `Geometry` call on
  the cached equilibrium and tier 1's one `applyResponse` at the star and basis
  nodes together are served; a call at any other point is refused by name.
- **The output points are served for their values only**: the `n` points
  `x_i = lo + i (hi − lo)/(n − 1)` where the NetCDF output and the restart file
  read every slot (`initialiseNetCDF()`, `WriteRestartFile()`), `n` the
  `[configuration] OutputPoints` (301 where absent) and `lo`, `hi` the grid the
  factory is handed, are frozen at the first `Solve` beside the lines. One that
  is none of them is extracted at every `Solve` and read by `Geometry` as a
  lookup, with no response: an `applyResponse` asked there is refused by name.
  This stands until MaNTA's batched output API gives the points in advance.
- **The scalars are not read**: a geometry source is never handed them, and
  an empty `Scalars` entry in the state is passed over.
- **The contents, `L̃` and the energies are read at the basis nodes**: the
  adapter takes their moments against MEQ's face-knot basis exactly,
  `b_j = ∫ l_j Ñ dx` on the degree-`k` polynomial the nodes fix in each cell,
  by Gauss–Legendre at enough points for degree `p + k` (MaNTA's reply,
  MANTA-CONTENT-BASIS-DEGREE item 3; its `weights`, exact only to degree `k`,
  are not used), and projects `T`'s cellwise interpolant onto the same space
  with the exact mass matrix. A content that is not positive at a node is
  refused.

## 3. Read the geometry by DM4's names

In place of the case's vacuum-field geometry, per line at `x`, SI:

| slot | |
|---|---|
| `psi`, `dpsi_dx` | the line's flux and `dψ/dx` |
| `Vprime` | `dV/dψ` |
| `R_mid`, `B_mid`, `dR_mid_dx` | the line's own midplane radius and field, `dR_mid/dx`: the band map's `s = 0` node, `R_j` and `dR_j_dx` there to the bit |
| `R_throat_lower`, `R_throat_upper`, `B_throat_lower`, `B_throat_upper` | each throat |
| `L_par_lower`, `L_par_upper` | each half's length |
| `R_j_<i>`, `B_j_<i>` | `i = 0 … MirrorNodeCount − 1`, each half's Chebyshev–Gauss–Lobatto nodes in `s`, the lower throat first, so `dl_j = L_half w_j` reproduces the case's `dl` |
| `dVprime_dx`, `dL_par_lower_dx`, `dL_par_upper_dx` | `dV′/dx` and each half's `dL/dx` |
| `dR_j_dx_<i>`, `dB_j_dx_<i>` | `dR/dx` and `dB/dx` at each node at fixed `s`: the node's motion off the band's map, and `∇|B| ·` that motion |

Each is the served value's own `x`-derivative: the band's polynomial in `ψ`
read exactly.

## 4. Read route A's outputs where `solve_line` serves them now

MEQ runs the line solve in its own Newton (route A, Q1), so `φ` between the
throats is MEQ's, and mirror-physics keeps `solve_line` for runs without MEQ;
the two agree to round-off on a fixed geometry (MEQ's gate,
`tools/manta-line-gate`, MEASUREMENTS.md M-597 item 7: within 0.05 `ε |A|max`
on GF1 at the physical `m_e` as with it negligible). Per line:

| slot | |
|---|---|
| `omega`, `domega_dx` | `ω` and `dω/dx` |
| `R_midplane`, `dR_midplane_dx` | the gauge's crossing `R_0(Ψ)` at the line's label, where `φ = 0` and `n_hat_<s>` are taken, and its `x`-derivative: the case's `R0` |
| `n_hat_<s>`, `dn_hat_dx_<s>` | each species' density at `R_midplane` and its `x`-slope |
| `phi_j_<i>` | `φ` (V) at each node, 0 at `R_midplane` |
| `n_j_<s>_<i>` | each species' density at each node |
| `dphi_j_dx_<i>`, `dn_j_dx_<s>_<i>` | `φ`'s and each density's `x`-derivative at each node at fixed `s` |

**`R_mid` and `R_midplane` are two radii.** `R_mid` is the flux surface's
own midplane radius, the band map's `s = 0` node. `R_midplane` is the
midplane gauge's crossing: the solve's crossings at the gauge's knots,
border unknowns of its Newton, joined by the gauge's cardinal spline in
`R_0²/2`. They differ by the gauge's interpolation and the band's
discretisation (M-619). With `R_midplane` as `R0` in `C = ½ω²(R0² − R²)`,
`n_j/n_hat = exp A` holds at every node to round-off, so the case needs no
re-zeroing. In `Snapshot.lines()` the gauge's crossing is `R_crossing` with
`dR_crossing_dpsi`, and `dR_mid_dpsi` is `R_mid`'s.

**The electrons' mass** is in both codes: MEQ's, in each species' centrifugal
energy and in `L̃`, and mirror-physics' `solve_line` and `moment_of_inertia`
from its main at 75daa0e (`mu_e = m_e/m_ref`, `J = Σ_s (μ_s + Z_s μ_e) n_s(0)
⟨e^{−ψ_s} R²⟩`). MEQ's gate holds the two to round-off at the physical mass
as with it negligible (M-597 item 7).

## 5. Tier 1

`applyResponse` is MEQ's own, exact, every direction through one
factorisation at the equilibrium it is asked at, every slot of sections 3
and 4 included, and the electrons' content's response as
`electron_moments`. Not yet served: its transpose (MaNTA's default
assembles `G′` column by column).

**A `Solve` between two steps leaves the run as it was** (PR #105's
output-time equilibria), provided `warm` is passed on every `Solve`. Each
`Solve` starts from `warm`'s own state, and the solver a resolve reuses is a
fresh one's to the bit. An `applyResponse` at an `Equilibrium` the session
has since moved off holds its snapshot again, with no Newton step. So the
next step's `Solve` and every `applyResponse` are the same bits with an
extra `Solve` between as without it. For whole runs to repeat to the bit,
run MEQ with `[solver] TraceSolverReproducible` (PARDISO's reproducible
mode).

## 6. Where to run it

MaNTA's module must be built from its main at `960d615` or later (which
carries `Adapt`, `WriteRestart` and `writesRestart`) for the Python MEQ's
module is built for, 3.14: the two import into one interpreter, MEQ first.
The `manta` in `src/.venv`'s site-packages is stale and predates
`EquilibriumModel`. Here that build is `~/projects/manta/src/build/release`,
configured with `-DPython3_EXECUTABLE=/usr/bin/python3.14` (MaNTA's
`MANTA_VENV_PYTHON` names only the venv's interpreter; pybind11 builds
against `Python3_EXECUTABLE`, which otherwise resolves to the repository's
3.13 `.venv`) and `-DSUNDIALS_DIR=../../sundials/install/lib/cmake/sundials`
(MaNTA's `CMakeUserPresets.json` is not tracked). MEQ's `PythonMantaAdapter` registers the model against
that build when `MEQ_MANTA_PYTHONPATH` names its `python/` directory, and
skips its MaNTA cases loudly otherwise.
