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

**MaNTA's prerequisite is `fix/scalars-with-geometry`**:
`SystemSolver::checkGeometrySource` refuses an equilibrium model beside a
case with scalars (`nScalars > 0`), which the mirror case has; the branch
lifts that, and reads the scalars' geometry at the `k + 1` basis nodes too
under `Superconvergent`. MEQ serves its geometry at the faces and at the basis
nodes of the first solve (section 2), which covers those points.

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
| `Config` | MEQ's TOML for the box mirror, its species named (GF1: `tests/data/mirror-three-species.toml`) |
| `Ions`, `Electron`, `Charges` | the species, as MEQ's TOML names them, and each ion's `Z` |
| `Contents` | {ion: column of `states["Variable"]`}: each ion's content `Ñ_s = V′⟨n_s⟩` per unit `x` |
| `IonEnergy`, `ElectronEnergy` | the columns of the ions' and the electrons' energy contents `W` per unit `x`; `T = (2/3) W/Ñ`, one `T_i` for every ion (Q6), `T_e` over the electrons' quasineutral content `Σ Z_i Ñ_i` |
| `AngularMomentum` | the column of `L̃` per unit `x` |
| `ContentScale`, `EnergyScale`, `MomentumScale` | the case's units into SI (1 by default) |
| `MirrorNodeCount` | the nodes per line, odd, fixed for the run |
| `MirrorBandEdge`, `PolynomialDegree` | `α` (MEQ's 0.08 by default) and MEQ's degree (3, D8) |

**From MaNTA's `[configuration]`**, one source of truth: `Superconvergent`
(false where absent) is the scheme, and `PolynomialDegree` (or its alias
`Polynomial_degree`) the degree, required except on a restart, whose order is
the restart file's (`restartRunOrder()`). The first `Solve`'s `k + 1` basis
nodes a cell fix `k` on every path, and a `PolynomialDegree` that disagrees
with them is refused there, naming both. A `[MEQEquilibrium]` that still sets
`Superconvergent` or `TransportDegree` is refused, saying to delete them.

## 2. The label and the points

- **`x = (ψ_N − α)/(1 − 2α)`** on `[0, 1]` (DM1), the case's own label.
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
- **The contents, `L̃` and the energies are read at the basis nodes with the
  run's own `weights`**: the adapter takes their moments against MEQ's
  face-knot basis with MaNTA's quadrature, as the answers file has it
  (`b_j = Σ_q w_q l_j(x_q) Ñ(x_q)`), and projects `T` onto the same space in
  that inner product. A content that is not positive at a node is refused.

## 3. Read the geometry by DM4's names

In place of the case's vacuum-field geometry, per line at `x`, SI:

| slot | |
|---|---|
| `psi`, `dpsi_dx` | the line's flux and `dψ/dx` |
| `Vprime` | `dV/dψ` |
| `R_mid`, `B_mid`, `dR_mid_dx` | the midplane radius and field, `dR_mid/dx` |
| `R_throat_lower`, `R_throat_upper`, `B_throat_lower`, `B_throat_upper` | each throat |
| `L_par_lower`, `L_par_upper` | each half's length |
| `R_j_<i>`, `B_j_<i>` | `i = 0 … MirrorNodeCount − 1`, each half's Chebyshev–Gauss–Lobatto nodes in `s`, the lower throat first, so `dl_j = L_half w_j` reproduces the case's `dl` |
| `dVprime_dx`, `dL_par_lower_dx`, `dL_par_upper_dx` | `dV′/dx` and each half's `dL/dx`: the served values' own `x`-derivatives (the band's polynomial in `ψ` read exactly) |
| `dR_j_dx_<i>`, `dB_j_dx_<i>` | `dR/dx` and `dB/dx` at each node at fixed `s`: the node's motion from `q̃` (`dR/dV V′ dψ/dx`), and `∇|B| ·` that motion |

The `x`-derivatives are served at every tier; the tier-1 response of
`dR_j_dx_<i>` and `dB_j_dx_<i>` is not yet (section 5).

## 4. Read route A's outputs where `solve_line` serves them now

MEQ runs the line solve in its own Newton (route A, Q1), so `φ` between the
throats is MEQ's, and mirror-physics keeps `solve_line` for runs without MEQ;
the two agree to round-off on a fixed geometry (MEQ's gate,
`tools/manta-line-gate`, MEASUREMENTS.md M-597 item 7: within 0.05 `ε |A|max`
on GF1 at the physical `m_e` as with it negligible). Per line:

| slot | |
|---|---|
| `omega`, `domega_dx` | `ω` and `dω/dx` |
| `n_hat_<s>`, `dn_hat_dx_<s>` | each species' midplane density and its `x`-slope |
| `phi_j_<i>` | `φ` (V) at each node, 0 at the gauge's crossing |
| `n_j_<s>_<i>` | each species' density at each node |

**The electrons' mass** is in both codes: MEQ's, in each species' centrifugal
energy and in `L̃`, and mirror-physics' `solve_line` and `moment_of_inertia`
from its main at 75daa0e (`mu_e = m_e/m_ref`, `J = Σ_s (μ_s + Z_s μ_e) n_s(0)
⟨e^{−ψ_s} R²⟩`). MEQ's gate holds the two to round-off at the physical mass
as with it negligible (M-597 item 7).

## 5. Tier 1

`applyResponse` is MEQ's own, exact, every direction through one
factorisation at the equilibrium it is asked at. Not yet served: its
transpose (MaNTA's default assembles `G′` column by column), and the response
of `dφ_j/dx`, `dn_j/dx` and the nodes' `x`-derivatives `dR_j_dx_<i>`,
`dB_j_dx_<i>`, whose rows of `G′ dp` are NaN until it is (MEQ's `TODO`).
`apply_response` serves the electrons' content's response as
`electron_moments`.

## 6. Where to run it

MaNTA's module is `build/release/python` at e279d76; the `manta` in
`src/.venv`'s site-packages is stale and predates `EquilibriumModel`. MEQ's
module is built for the same Python (3.14) and imports beside it, MEQ first;
MEQ's `PythonMantaAdapter` registers the model against that build when
`MEQ_MANTA_PYTHONPATH` names it.
