# Requests to MaNTA: the mirror case coupled to MEQ (MC-8)

From MEQ, for MaNTA's owner. MEQ's half of MC-8 is built on `manta/adapter`:
`meq.manta`, a `manta.EquilibriumModel` over a content-driven `meq.Session`
(MANTA-EQUILIBRIUM-PLAN.md section 4.7 and MC-8's row; route A, section 8.5).
The coupled acceptance — tier 0, tier 1 differenced and tier 1 MEQ's own
reaching one steady state on GF1 (DM5), with the equilibrium-solve counts —
needs the mirror case to read its geometry from an equilibrium model, which
it does not yet: `python-physics/mirror-plasma/mirror_plasma` reads no
`state.geom` slot, and `src/PhysicsCases/MirrorPlasma/` is empty. What MEQ
asks of it:

## 1. Attach the model

```python
import meq                      # first: it binds OpenMP and MKL at import
from meq import manta as meq_manta
manta.registerEquilibriumModel(
    "MEQ", lambda config, grid: meq_manta.model(config["MEQEquilibrium"], grid_faces(grid)))
```

with `EquilibriumModel = "MEQ"` and `FieldCoupling = "consistent"` (tier 0)
or `"reduced"` (tier 1; the model declares `response = Model`). The model's
`[MEQEquilibrium]` table:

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

## 2. The label and the points

- **`x = (ψ_N − α)/(1 − 2α)`** on `[0, 1]` (DM1), the case's own label.
- **The geometry is served at the grid's faces and at the basis nodes of the
  first `Solve`**, frozen for the run with the rest of MEQ's extraction
  decisions; a `Geometry` call at any other point is refused by name. A case
  that evaluates its physics elsewhere asks MEQ for those points as well.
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

## 4. Read route A's outputs where `solve_line` serves them now

MEQ runs the line solve in its own Newton (route A, Q1), so `φ` between the
throats is MEQ's, and mirror-physics keeps `solve_line` for runs without MEQ;
the two agree to round-off on a fixed geometry (MEQ's gate,
`tools/manta-line-gate`, MEASUREMENTS.md M-597 item 7: within 0.54 `ε |A|max`
with `m_e` negligible). Per line:

| slot | |
|---|---|
| `omega`, `domega_dx` | `ω` and `dω/dx` |
| `n_hat_<s>`, `dn_hat_dx_<s>` | each species' midplane density and its `x`-slope |
| `phi_j_<i>` | `φ` (V) at each node, 0 at the gauge's crossing |
| `n_j_<s>_<i>` | each species' density at each node |

**The electron mass**: MEQ keeps it, in each species' centrifugal energy and
in `L̃`; `solve_line` takes the electrons massless. The gap at the physical
mass on GF1 is `φ` 8.7e-4 of its largest value, `ω` 2.7e-4, `n̂` 1.4e-4
(M-597 item 7): MaNTA's to decide whether mirror-physics carries it.

## 5. Tier 1

`applyResponse` is MEQ's own, exact, every direction through one
factorisation at the equilibrium it is asked at. Not yet served: its
transpose (MaNTA's default assembles `G′` column by column), and the response
of `dφ_j/dx`, `dn_j/dx` and the electrons' content (MEQ's `TODO`).

## 6. Where to run it

The `manta` in `src/.venv`'s site-packages predates `EquilibriumModel`;
`build/release/python` has it. MEQ's module is built for the same Python
(3.14) and imports beside it, MEQ first.
