# The `geq` benchmark: MEQ's rotating source against an independent implementation

`geq` drives `freegs4e`'s `ProfilesCentrifugalMirror` for **rotating
magnetic mirrors** — Python, finite differences on a uniform `(R, Z)` grid,
Picard with adaptive blending. It implements Abel et al. 2013,
Rep. Prog. Phys. 76 116201, **eq (136)** closed by its **(96)** and **(97)**:
the same paper, from the same equations, as `meq::RotatingSource`. Two
independent implementations of one equation is a rarer thing than it sounds,
and this directory is what spends it.

**→ [M-167](../../MEASUREMENTS.md#m-167)** is the measurement.
`tests/convergence/GeqSourceComparison.cpp` is the acceptance and it is a
registered ctest.

## What is compared, and what is not

**The SOURCE, and nothing else.** No solver runs on either side and no mesh
exists. The export writes a *prescribed* state — a vacuum-field mirror with
species, rotation and the quasineutrality potential solved — and the test
evaluates MEQ's `F` at geq's own state against geq's own `mu0 R Jtor`. A
disagreement between two equilibrium codes is three things at once: the source
each was given, the discretisation it solves with, and the iteration that got
there. This separates the first from the other two exactly, which is the same
reason `tools/freegs4e-benchmark/source_check.py` exists for the MHD source.

**The two forms agree analytically**, so a disagreement would mean something.
geq writes

```
mu0 R Jtor = mu0 R^2 Sum_s n_s [ T_s dlnN_s/dpsi + ( chi_s + 1 ) T_s dlnT_s/dpsi ]
           + mu0 R^2 Sum_s m_s n_s R^2 omega domega/dpsi
```

and MEQ writes `F = mu0 R^2 dp/dpsi|_r + g g'` with `p = Sum_s n_s T_s`.
Expanding MEQ's derivative reproduces geq's bracket term for term once the
`Sum_s Z_s n_s d( e phi_0 )/dpsi` piece is dropped — and it drops by
quasineutrality, the cancellation `docs/rotation.rst` records and the reason
MEQ's residual needs `phi_0` but never its derivative.

**Not compared**: `g g'`, which is identically zero on every geq path, so this
checks the pressure term alone; anything about the discretisation, the
boundary, or the iteration; and geq's **anisotropic and kinetic closures**
(`kinetic_closure.py`, `fast_species.py`). This is pinned to the isotropic
`ProfilesCentrifugalMirror` path and must stay there. A prescribed anisotropy
is compared as a solve, not as a source: `export_anisotropic.py`, below.

## The gauge is the conversion, and it is not a detail

| | where `phi_0` is pinned | what the density table means |
|---|---|---|
| MEQ | `phi_0( R_ref, psi ) = 0`, **one condition per flux surface** | `n_s0( psi )`, the physical density on the curve `R = R_ref` |
| geq | **one global point**, `psi_n = 0.5` on the midplane | `N_s( psi )`, in that gauge |

`N_s` absorbs the difference through `exp( Z_s e delta( psi )/T_s )`, which is a
**different factor for every species** — so the two codes' tabulated densities
mean different things and no single rescaling relates them. Compare `n_s(R,z)`
and `F`; **never** `N_s( psi )`.

**The transfer is geq's own quasineutrality, solved at `R = R_ref`.** For each
`psi`,

```
Sum_s Z_s N_s( psi ) exp( [ m_s omega^2 R_ref^2/2 - Z_s e Phi ]/T_s ) = 0
```

has a unique root — the sum is strictly decreasing in `Phi` — and the densities
it produces **are** MEQ's `n_s0`. This needs no interpolation of geq's `phi_0`
field, works at any `R_ref`, and satisfies `Sum_s Z_s n_s0 = 0` to root-find
precision, which is what `meq::RotatingSource`'s constructor checks.

**It is not circular.** The transfer fixes the densities on ONE curve; what is
then compared is MEQ's evaluation everywhere else — its own `phi_0( R, psi )` at
every other radius, the `psi`-derivative chain through `N`, `T` and `omega`, and
the `C( psi )` closure. A shared sign error would cancel at `R_ref` and survive
off it, which is where the comparison lives.

**Its `psi`-derivative is by implicit differentiation, not by differencing.**
`F` is `mu0 R^2 dp/dpsi`, so the derivative column of the density table is not a
convenience — it *is* the thing being compared.

**And the raw tables are exported too**, as `Nraw_<name>.dat`, so
`theGaugeTransferIsLoadBearing` can assert that handing them to MEQ is wrong.
It fails as a **refusal** rather than as a bad number: `Sum_s Z_s N_s` is
9.999994e-01 of the density scale at `R_ref` and the constructor throws. Without
that assertion, a transfer that happened to be near-identity would look like a
passing comparison.

## Files

| | |
|---|---|
| `export_mirror.py` | the geq side. Builds the state, does the gauge transfer, writes the reference |
| `reference/two/` | electron + deuterium at **M = 6.0**, the mirror operating point. MEQ takes `Closure::ClosedForm` |
| `reference/three/` | + carbon at `Z = 6`, at **M = 0.76**. MEQ takes `Closure::RootFind`, and the charge weighting stops being a plain sum |
| `export_vacuum.py`, `reference/vacuum/` | the **vacuum** machine, no plasma, for MR-3's solve. See *The vacuum mirror* below |
| `export_rotating.py`, `reference/rotating/` | the **solved** free-boundary rotating mirror, for MR-4, and its midplane-gauge tables. See *The rotating mirror* below |
| `export_anisotropic.py`, `reference/anisotropic/` | the same mirror with a **prescribed pressure anisotropy**, for `ANISOTROPY-PLAN.md`'s AN-4. See *The anisotropic mirror* below |
| `export_closure.py` | GF1 with deuterium's pressures a **mirrorfp closure's**, held, through geq's `KineticClosure`, for AN-6c to AN-6e: geq's answer, `Δ`'s range, and the closure as a table. Nothing of it is tracked; it writes under `runs/geq-benchmark/closure/` |
| `closure_case.py`, `reference/closure/` | the **closure case**, for AN-6e: that closure as two tables which geq and MEQ both read through one interpolant, geq's answer to them at 129², 257² and 513², and geq's own source and `Δ` there. See *The closure case* below |
| `distribution_case.py` | the distribution that closure was made from, as the plasma MEQ is given whole (`Session.resolve( held= )`), for AN-6h. It reads mirrorfp's checkout and writes nothing of it here. geq cannot pose it |

**THE TWO MACH NUMBERS ARE FORCED, NOT CHOSEN**, with
`M² = m_i ω² R( z=0 )²/T_e` on the `ψ_n = 0.5` surface and `meta.txt` recording
it per case. The gauge transfer carries
`exp( m_s ω²( R_ref² − R_mid² )/2T_s )`, an exponent **linear in species mass**:
at `M = 6` that is +31.2 to −51.8 for deuterium and **+187.2 to −310.5 for
carbon**, a dynamic range of 1e216 against a double's `exp( 709.8 )` ceiling. The
three-species transfer loses its root-find bracket and **cannot be posed at
`M = 6`**. That is MEQ's own interface rather than anything about the comparison,
and `R_ref` is already at its range-minimising value, so it is not a tuning
failure; the midplane gauge (`docs/rotation.rst`) is MEQ's answer.

Per case: `meta.txt` (species constants, `R_ref`, `mu0`, the flux range),
`omega.dat`, `T_<name>.dat`, `n_<name>.dat` in MEQ's own three-column
`psi f f'` profile format, `Nraw_<name>.dat`, and two point sets, which are
geq's OUTPUT, tracked beside the problem they answer —

| | |
|---|---|
| `points.dat` | `R z psi F` at geq's own `phi_0`, exactly as it ships |
| `points_tight.dat` | the same with `phi_0` solved pointwise to root-find precision |

**THE SECOND ONE EXISTS BECAUSE THE FIRST HAS A FLOOR THAT IS NOT MEQ'S.**
geq converges its `phi_0` *field* to about 5.5e-05 rms in `Sum_s Z_s n_s`, which
is ample for a Picard equilibrium solve and is not ample as a reference for a
source that solves the same condition to 1e-14 pointwise. Measured, that
residual alone moves **geq's own** `Jtor` by 1.324206e-03 at `M = 6`, against
MEQ's disagreement of 1.324231e-03 — four figures, with nothing of MEQ's in the
first number, and the same to six figures at `M = 0.76`. Against the tightened
reference the agreement is **4.45e-07** at `M = 6` and **6.17e-09** at `M = 0.76`,
and both fall with the table resolution, so neither implementation has an error
floor of its own.

**geq's own `φ₀` residual is 600x larger at `M = 6`** — a stiffer quasineutrality
problem is one its field solve converges less far on — which is why the loose
bound is per case in the test.

Nothing of MEQ's enters `points_tight.dat`: the species model, the profiles and
the `Jtor` expression are all geq's, and only the scalar condition both codes
state identically is solved harder.

## Regenerating the reference

Needs `geq` and `freegs4e` beside the project directory and the benchmark venv.
**Every case's problem and geq's answer to it are tracked together** in
`reference/<case>/`, so the tests that read them run on any clone, CI's
included, with neither code beside it. This section is how they are made.

**THE TRACKED REFERENCE IS THE LATEST geq**, and the freegs4e it runs on, the
tip of `feature/rotation_equilibrium`: every case is at geq `a2d1eee` and
freegs4e `cf2b7a3`. `git fetch --dry-run` in each says whether the remote has
moved. To compare against a newer one, export into the runs directory (each
script's default `--out`) and point the case's override at it; to move the
reference, export with `--out tools/geq-benchmark/reference/<case>`, which
writes the problem and the answer together, rerun the geq tests, and
re-measure what moves. Every export records the geq and freegs4e it imported
in `meta.txt` (the solved cases) or its log, and the race in its provenance,
so a reference says which geq it answers. Both import from their checkouts:
`PYTHONPATH=../../freegs4e:../../geq/src`, freegs4e first, since the venv's
installed copy is there only for its package metadata.

```sh
cd /home/ian/projects/meq/source
PYTHONPATH=/home/ian/projects/freegs4e:/home/ian/projects/geq/src \
tools/freegs4e-benchmark/venv/bin/python tools/geq-benchmark/export_mirror.py \
    --case two --knots 2049 --omega-axis 4.758e6

PYTHONPATH=/home/ian/projects/freegs4e:/home/ian/projects/geq/src \
tools/freegs4e-benchmark/venv/bin/python tools/geq-benchmark/export_mirror.py \
    --case three --knots 1025
```

**EVERY EXPORT SCRIPT WRITES THE ANSWER AND THE PROBLEM TO DIFFERENT PLACES.**
geq's answer goes to `--out`, default `runs/geq-benchmark/reference/<case>/`
under the project directory. The problem — `meta.txt` and the tables — goes
to `--tables`, default the same directory, and each table is then reported
against the tracked one in `reference/<case>/`. The tests read the TRACKED
problem and answer, so `THE PROBLEM MOVED` means the answer just written
answers a different problem; `--out tools/geq-benchmark/reference/<case>`
refreshes both, and that is a change to commit.

`geq`'s own `CLAUDE.md` names a conda env and `/Users/...` paths; that is
another machine's recipe. Here both packages import from the venv at
`tools/freegs4e-benchmark/venv` with `geq/src` on `PYTHONPATH`, and geq's own
`tests/test_jtor_abel.py` passes. The venv carries `pint` and `xarray`, which
`geq.utils` and so `geq.fast_species` need; nothing in the (136) path does.

**`--knots` is a genuine knob and the sweep is in M-167.** At `M = 0.76` the
error falls about 4x a doubling; at `M = 6` a clean **8x**, third order, because
the density table spans 22 orders and the interpolant has to work for it. The
committed 2049 gives 4.45e-07 at `M = 6` and 4097 gives 5.59e-08 at twice the
file size. **High Mach does not break the agreement, it makes the tables work
harder.** Do not read a change in that number as a change in the physics without
re-running the sweep.

`MEQ_GEQ_REFERENCE` points the test at another directory, which is how the sweep
is taken without touching what is committed.

## The vacuum mirror: `export_vacuum.py` and `reference/vacuum/`

MR-3 compares MEQ's **solve** with geq's field, which is the
other half of what this directory does: no plasma, geq's two packs, MEQ's
half-disc with the exterior coupling live. `tests/convergence/VacuumMirror.cpp`
is the acceptance and is a registered ctest.

**WITH NO PLASMA geq'S FIELD IS A CLOSED-FORM SUM, NOT A SOLVE**, and the script
asserts it to round-off before writing anything: freegs4e's `Equilibrium.psi()`
is then the machine's Greens sum over the coils' own filament lists. So what MEQ
is compared with is a **coil model**, read off freegs4e rather than assumed:

| | |
|---|---|
| a pack | a `MultiCoil` with `R` and `Z` given as lists, so `turns = len( R )` and the `turns` geq passes is ignored on that branch. Each filament carries `current`, and the pack's total is `current * nfil` |
| the area | never enters the field; it is a current-density limit for the self-force. With `Nr = 1` the pack is **ten filaments at the radial centre**, `z = zc ± 0.05 … 0.45` — exactly `meq::filamentStack( coil, 1, 10 )`, the midpoint rule for the rectangle |
| `psi` | weber per radian on both sides: freegs4e's `Greens` carries `mu0/2pi` and says "Webers/2pi", `meq::filamentPsi()` is `R A_phi` |
| the sign | both packs carry the same current — a mirror, not a cusp |

`reference/vacuum/` holds `meta.txt`, the machine as geq computed it — pack radii,
length, centre, current, filament count, which the test **reads** rather than
re-deriving geq's tape-and-turn arithmetic — and `points.dat`, geq's output,
tracked beside it, `R z psi` on every other node of geq's 65 × 65 grid (`R ∈ [0.05, 0.63]`, `|z| ≤ 1.5`, the corners
and the midplane kept). Regenerate with

```sh
cd /home/ian/projects/meq/source
PYTHONPATH=/home/ian/projects/freegs4e:/home/ian/projects/geq/src \
tools/freegs4e-benchmark/venv/bin/python tools/geq-benchmark/export_vacuum.py
```

and `MEQ_GEQ_VACUUM_REFERENCE` points the test elsewhere.

**THE AGREEMENT IS LIMITED BY geq'S COIL MODEL, AND THE TEST SAYS SO BY
REMOVING IT.** MEQ meshes the pack as the rectangle it is, uniform current
density over the winding; geq's ten filaments are that rectangle's midpoint rule.
The test measures geq's filaments in MEQ's own kernel (round-off: every
convention agrees), geq against `meq::coilPsi()` with no solve at all (the model
floor), MEQ against both, and finally MEQ handed geq's own twenty filaments by
subtraction — at which point the floor is gone. → **[M-260](../../MEASUREMENTS.md#m-260)**.

## The rotating mirror: `export_rotating.py` and `reference/rotating/`

MR-4 compares MEQ's free-boundary rotating mirror with
geq's, **in the mode geq solves in**: Picard, the twenty filaments FIXED, both
labels read every step at `( 0.10, 0 )` and `( 0.35, 0 )`, no current
constraint. Unlike `reference/two/` this is a solve, not a prescribed state.
MR-4b and MR-4d's ctests read it.

**IT IS NOT SHIPPED geq**, for three reasons, and
the script changes nothing in geq or freegs4e — every change is a
monkeypatch from the script:

1. **The direct `freeBoundary`, not von Hagenow.** The reference is exact
   and its matrix is cacheable. The CONTROL is freegs4e's
   `freeBoundaryHagenowOffset`, whose observation points sit a fixed
   `eps = 1e-2` m outside the grid: it biases `ψ` by about 1% of the plasma
   flux, and its own self-convergence cannot see that. It is solved once, at
   257²: a comparison that cannot read its bias cannot resolve an error that
   size. (`freeBoundaryHagenow` evaluates the single layer on the boundary and
   has no such bias, so it would not be a control.)
2. **New profiles, flat at both labels to a stated order.** geq's Gaussians
   step there, which MEQ's support cannot take. Every profile — `T_e`, `T_D`,
   `N_e = N_D`, `ω` — is
   `f_edge + ( f_peak − f_edge )·C ψ_n³( 1 − ψ_n )⁴`, `C = 1/( (3/7)³ (4/7)⁴ )`,
   peaked at `ψ_n = 3/7`, and is evaluated **analytically** inside geq rather
   than through its cubic splines, whose not-a-knot ends would leave an
   `O( h³ )` slope at the labels.
3. **`φ₀` tightened inside every Picard step**, by a pointwise Newton on
   `Σ_s Z_s n_s = 0` after geq's global solve.

**THE SHAPE IS SET BY THE EDGE ORDER, AND IT IS ASYMMETRIC ON PURPOSE.** What
an edge costs MEQ is its order `j`, `p′ ~ d^j` at distance `d` inside a label:
`CLAUDE_FB.md`, *The plasma edge caps the order*, has `ψ*` keep `k + 2` only for
`k ≤ j`. The obvious choice, `16 ψ_n²( 1 − ψ_n )²`, is `j = 1` and would cap
MR-4c's rates from `k = 2`. This shape is `j = 2` at the inner label and `j = 3`
at the outer, and `J_φ` on the converged state falls as `d^2.000` and `d^3.000`
there. The asymmetry is the second reason for it: every table differs from its
own reflection by 35–54% of its peak, so a reader that took them in `ψ_n`
rather than `Ψ` gets different numbers, and the sense of the abscissa,
`Ψ = 1 − ψ_n`, is something this reference can catch.
`--shape quartic` and `--shape sextic` (`64 ψ_n³( 1 − ψ_n )³`, `j = 2` both sides)
remain as options; both are symmetric and neither is the reference.

**AND `N_D` IS HELD.** geq rebuilds the deuteron's flux function every step from
the electrons' midplane density. Here `AllSpecies.set_flux_density` is a no-op
and the deuteron is flagged `_density_eval`, so both `N_s` are the prescribed
profiles and `φ₀` alone carries quasineutrality. With both `N_s` prescribed no
gauge freedom is left, so geq's one-point pin of `φ₀` (`ψ_n = 0.5` on the
midplane) becomes a wrong value at ONE node, and that node is why fact 3 is
needed every step and not just at the end: tightening only the converged state
leaves `ψ` at the untightened fixed point, which is 7e-05 away at 129² — the
size of the offset form's bias, and far above geq's own resolution floor. Off that
node geq's global solve is already neutral to round-off. The script asserts
after every solve that geq has replaced none of the prescribed profiles.

**THE DENSITY IS SET IN geq'S GAUGE, SO ITS SCALE IS NOT conftest's.**
conftest prescribes the midplane density; here `N_s` is the density at zero
potential, and the midplane density is `N_s exp( m_D ω² R²/2( T_e + T_D ) )`, an
exponent of 2.2 at the peak. So `N_peak = 5e18` puts the physical midplane peak
near conftest's 5e19. And `ω_edge` is a fifth of `ω_peak`, because the same
exponent grows as `R²` against a cold edge: at half the peak, the outer edge's
density is hundreds of times the peak's and the first Picard step diverges.

| | peak, `ψ_n = 3/7` | edge, both labels |
|---|---|---|
| `T_e` | 1.28 keV | 128 eV |
| `T_D` | 1.53 keV | 153 eV |
| `N_e = N_D` | 5e18 m⁻³ | 5e17 m⁻³ |
| `ω` | geq-Mach 2 at `R = 0.240` | `ω_peak/5` |

`R = 0.240` m is the converged midplane radius of `ψ_n = 3/7`, rounded, so geq's
Mach there is 2.00 and M-167's is 3.09.

**THE TABLES ARE IN MEQ'S CONVENTIONS**: `Ψ = 1 − ψ_n` ascending, slopes
`d/dΨ`, `T_s` in joules, `ω` in rad/s; `n_<name>.dat` is the physical density on
`R = R_ref`, carried there by `export_mirror.py`'s own transfer, and
`Nraw_<name>.dat` is geq's prescribed `N_s`. `R_ref = 0.213` m is the radius that
minimises the largest `| ln( n_s/n_s0 ) |` over the plasma's nodes, at ±1.16;
the midplane radius of the peak, 0.240, gives −1.60 to +0.98. Evaluated through
MEQ's own gauge from the tables, `ln n_D` matches geq's at random `( R, ψ_n )` to
1e-11. The 2049 knots are the fewest power-of-two count whose Hermite
interpolant is within 1e-10 of every table's values, pointwise and relative;
the slopes, which `F` is built from, are within 2.6e-09 of their largest. `meta.txt`
records the measured error of each.

**THE PROBLEM IS TRACKED AND geq'S ANSWER IS NOT.** Tracked, because they are
what MEQ is given: `meta.txt` — provenance, every setting, `R_ref`, the two
points, the machine under `export_vacuum.py`'s keys and the species under
`export_mirror.py`'s — the tables, and `filaments.dat` (`R z current`, the
twenty fixed filaments). With both `N_s` prescribed, the transfer to `R_ref` is
pointwise quasineutrality on the prescribed profiles, so the tables do not
depend on geq's solve; `R_ref` was chosen on the solved state and is fixed here
as a setting. Tracked beside them, geq's output: `solution.txt` — the labels by `psiRZ` at the two points for each
resolution, the optimal `R_ref`, the Mach numbers on the converged state and
the fitted edge orders — and `psi_direct_{129,257,513}.dat` and
`psi_hagenow_257.dat` (the offset-form control), total `ψ` as `R z psi` on the 65 × 65 nodes every
resolution shares.

**AND THE SAME PLASMA IN MEQ'S MIDPLANE GAUGE**, `nmid_<name>.dat`, written
beside geq's answer: the density where each surface crosses
`z = 0`, which `[source] Gauge = "midplane"` takes. It is
**not** the near-identity one might expect. geq's `N_s` here are held as its
ZERO-POTENTIAL densities, so the midplane tables are geq's quasineutrality solved
at each surface's own crossing `R_0( ψ )`, with the slope carried along the
crossing, and `R_0` is read off geq's solved 513² state — max `|ln( n_mid/N_s )|`
is 2.37, against 1.17 for the fixed-radius tables. Because they need geq's
answer they are an output; `RotatingMirrorMidplane` reads them and fails naming
the command when they are absent. `solution.txt` records their Hermite error and
both log ranges under `midplane_*`.

**geq's four grid corners carry exactly half the plasma's own flux** — a share
of 0.500000 at `( 0.05, ±1.5 )` and 0.500002 at `( 0.63, ±1.5 )`, at every
resolution, direct and offset-Hagenow alike, while neighbouring nodes agree with MEQ to
3e-06. The cause is not located. Drop the corners from any comparison of `ψ`;
`RotatingMirrorResolution` asserts the share, so it goes red if geq changes, and
excludes them (MEASUREMENTS.md M-263).

```sh
cd /home/ian/projects/meq/source
PYTHONPATH=/home/ian/projects/freegs4e:/home/ian/projects/geq/src \
tools/freegs4e-benchmark/venv/bin/python tools/geq-benchmark/export_rotating.py
```

About eleven minutes, nine and a half of them the 513² direct solve (5 s at
129², 41 s at 257², the offset-form control under 10 s), and 2 GB of memory.
Picard runs with `atol = 0` and `rtol = 2e-09`, because geq's default
`atol = 1e-06` is what actually stops it. `--cache DIR` keeps each solve and
reuses it.

## The closure case: `closure_case.py` and `reference/closure/`

`ANISOTROPY-PLAN.md`'s AN-6e, and **→ [M-801](../../MEASUREMENTS.md#m-801)**: GF1's
machine and profile shapes at a peak `n_e` of 2e19, the deuterium's pressures a
mirrorfp closure's, held. `closure_case.py tables --table <mirrorfp .npz>`
writes the problem: `pressure.dat`, `μ₀( p_∥ − p_⊥ )` in T², and `bracket.dat`,
`dp_∥/dΨ` at fixed `( E, μ )` in Pa, with the electrons' and carbon's densities,
and `parallel.dat`, `p_∥` in Pa, which MEQ's outputs read and neither equation.
`closure_case.py config` writes `cases/closure/meq.toml`, the problem as MEQ's
file, from `gf1.py`'s: `meq-run` it from a run directory; and `geq_closure.py`
beside it, the same problem as a geq user's script, cold from the vacuum.
`closure_case.py check` asserts both are current, and `race_geq.py --case
closure` races them.
`closure_case.py solve` writes geq's answer to it and needs no mirrorfp: about
half a minute for the three grids at once. The temperatures and `ω` are
`cases/gf1/`'s, the filaments `reference/rotating/`'s.

**The bracket has a gauge.** One species' `dp_∥/dψ` at fixed energy moves with a
flux function added to the potential, and only the sum over species does not.
geq's is the gauge in which the electrons' potential energy at `z = 0` is
`m_e ω² R_0²/2`; MEQ is told so by `PinnedSpecies`, `SpeciesClosure::pinned`.

`RotatingMirrorClosure` reads it, or a whole export named by
`MEQ_GEQ_CLOSURE_REFERENCE`.

## The anisotropic mirror: `export_anisotropic.py` and `reference/anisotropic/`

`ANISOTROPY-PLAN.md`'s AN-4: `export_rotating.py`'s problem, every hold and
patch of it, with a prescribed anisotropy handed to freegs4e's
`ProfilesCentrifugalMirror` through geq's `PrescribedAnisotropy`:

```
Δ( ψ_n, z ) = δ₀ ( 4ψ_n( 1 − ψ_n ) )³ ( 1 − ( z/1.2 )² )³,   δ₀ = −0.1, −0.3
```

zero outside `0 < ψ_n < 1` and `|z| < 1.2`. `dp_par_dpsin` and
`fast_fraction` are both zero, so the operator is all that changes. The shape is
symmetric in `ψ_n`, so it is MEQ's `Δ( Ψ )` too, and it vanishes at both labels
and before the box end, which MEQ's support needs. `GeqReference.hpp`'s
`ReferenceAnisotropy` is the same function, read at `meta.txt`'s `z_cut` and
`δ₀`; `RotatingMirrorAnisotropic` (AN-5) solves it against this answer.

**BOTH OF freegs4e'S REARRANGEMENTS ARE SOLVED**, each lagged one Picard step:
the historical `( Jtor − ∇ψ·∇Δ/μ₀R )/( 1 − Δ )` and the divergence form
`Jtor − ∇·( (Δ/R)∇ψ )/μ₀`, both with `np.gradient`. They agree only at
convergence and as the grid resolves `∇Δ`, so their difference is a control on
geq's own discretisation of it.

**AGAINST THE LATEST geq**, as every comparison here is (*Regenerating the
reference*). `meta.txt` records the commits imported. `PrescribedAnisotropy`
is imported from `geq.fast_species` as a geq user imports it.

**THE PROBLEM IS `reference/rotating/`'S**, so only `meta.txt` is tracked here:
`Δ`, `δ₀`, the forms and the settings. geq's answer, in `runs/`, is
`psi_<form>_<δ₀>_<n>.dat` on the 65 × 65 common nodes, in `export_rotating.py`'s
layout, and `solution.txt`. Three checks are printed and recorded:

* **`δ₀ = 0` through the hook is M-261's solve**, bit for bit against the hook
  absent in either form, and against M-261's own `psi_direct_<n>.dat`;
* geq's self-convergence at each `δ₀` and form;
* the two forms' difference at each resolution.

```sh
cd /home/ian/projects/meq/source
PYTHONPATH=/home/ian/projects/freegs4e:/home/ian/projects/geq/src \
tools/freegs4e-benchmark/venv/bin/python tools/geq-benchmark/export_anisotropic.py
```

About an hour and a half, most of it the 513² solves, and `--cache DIR` reuses
solves. → **[M-335](../../MEASUREMENTS.md#m-335)**; MEQ against it,
**[M-337](../../MEASUREMENTS.md#m-337)**.

## The shape cases: `shapes.py` and `cases/`

One mirror, four profile shapes, each written as **a geq user's script and a
MEQ user's configuration** of the same problem. `shapes.py` is the one place
they are defined; it writes `cases/<shape>/`, and `--check` asserts the tracked
files are what it would write.

| | |
|---|---|
| `geq_<shape>.py` | geq's input. geq has no input file: its user poses a case in a script, as geq's own `tools/run.py` does, and this is one in that shape, calling only geq's and freegs4e's interface with nothing patched |
| `meq.toml` | MEQ's input, for `meq-run` |
| `*.dat` | MEQ's profile tables, in `Ψ = 1 − ψ_n` with their slopes |

**The problem is geq's own statement of a mirror**: the electron density is
given where each flux surface crosses `z = 0` (`density_Z0`) and the deuterons
follow by quasineutrality, which is MEQ's `Gauge = "midplane"` with the deuteron
`Neutralising`. geq's machine, the labels at the electrode `( 0.10, 0 )` and the
limiter `( 0.35, 0 )`, `T_e` and `T_D` peaking at 1.28 and 1.53 keV, `n_e( z = 0 )`
at 2e19, and `ω` at geq-Mach 2 on `R = 0.25 m`. Every profile is
`f_edge + ( f_peak − f_edge ) g( ψ_n )` with one shape `g` per case:

| case | `g( ψ_n )` | edge order `j` |
|---|---|---|
| `flattop` | `( 1 − u⁴ )²`, `u = 2ψ_n − 1`: broad, flat across the middle | 1, 1 |
| `quartic` | `16 ψ_n²( 1 − ψ_n )²`: singly peaked | 1, 1 |
| `skew` | `C ψ_n³( 1 − ψ_n )⁴`, peak at 3/7: MR-4's shape | 2, 3 |
| `double` | `C ψ_n³( 1 − ψ_n )³[ ( ψ_n − 0.55 )² + 0.01 ]`: peaks of 1 and 0.485, a dip to 0.222 | 2, 2 |

**The source must vanish at both labels**, and every `g` is flat there. A
parabola `1 − u²` is not, which is why the flat-top stands in for it. Under the
midplane statement a flat density still carries `−n m ω² R₀R₀′/T` in `dp/dψ`
wherever `ω` does not vanish, so **the density falls to 1e-6 of its peak at both
labels** (geq's own habit: `tools/run.py`'s edge is 1e14 against 5e19) and the
source there is about 1e-7 of its peak.

**`ω` cannot vanish at the labels here, and that is geq's limit, not the
problem's.** geq's first `φ₀` guess (`solve_quasineutrality_global_no_phi0`) is a
shape times `m_e ω² R²/2e`, which vanishes with `ω`: on the skew at 129², `ω`'s
edge at 0.2 and 0.01 of its peak solves in 13 and 14 Picard steps, and at 1e-4
raises `Can't find a phi0 guess` before the first. So `ω`'s edge is 0.1 of its
peak.

```sh
cd /home/ian/projects/meq/source
python3 tools/geq-benchmark/shapes.py            # rewrite cases/
python3 tools/geq-benchmark/shapes.py --check    # assert they are current
```

### GF1: `gf1.py` and `cases/gf1/`

**GF1's working point on the same machine and labels**: geq's 0.4 MV, 4 T point
at `n_e = 1e20`, with electrons, deuterons and fully stripped carbon at
`Z_eff = 1.55`, **held and not power balanced**
(**[M-341](../../MEASUREMENTS.md#m-341)**). `gf1.py` writes it, in
`shapes.py`'s layout, and `race_geq.py --case gf1` runs it.

* **The temperatures** are geq's GF1 Gaussians,
  `generate_temperature_profile( ψ_n, peak, 10 eV, 1 )`, with M-341's balanced
  peaks held as inputs: 4911, 7817 and 8020 eV.
* **The densities are tapered.** geq's GF1 profiles sit at 4.4% of their peak
  at the labels and geq zeroes them outside, which the box refuses. `n_e( z = 0 )`
  is geq's `generate_density_z0_profile( ψ_n, 1e20, 1e14, 1 )` brought to geq's
  own 1e14 floor by `t( ψ_n ) = S( ψ_n/0.1 ) S( ( 1 − ψ_n )/0.1 )`,
  `S( u ) = u³( 10 − 15u + 6u² )` below 1: unchanged on `0.1 ≤ ψ_n ≤ 0.9`, and
  edge order 3 at both labels. Carbon is `0.55/30` of it, as freegs4e derives it
  from `Z_eff`.
* **`ω` is M-341's solved profile, held**, as a degree-8 polynomial in `ψ_n`
  within 1.0e-3 of its peak. geq's voltage drive moves `ω` with the equilibrium
  every Picard step, which MEQ does not pose. It is not tapered.

* **The stabilisation is the case's own, `τ = 30/max(R, 0.1 m)`**, not the
  box default `τ₀ = 3`. At 3 the coarse rungs fold inside one element and do
  not solve from the vacuum (**[M-345](../../MEASUREMENTS.md#m-345)**); of 3, 10
  and 30, 30 is the smallest that solves every rung cold, and it moves the
  reference by 2e-7 (**[M-347](../../MEASUREMENTS.md#m-347)**). It is a
  statement about this benchmark: a case at another pressure needs its own
  sweep until `τ` follows the reaction (`TODO`).

```sh
python3 tools/geq-benchmark/gf1.py               # rewrite cases/gf1/
python3 tools/geq-benchmark/gf1.py --check       # assert it is current
```

## The race: `race_geq.py`

MEQ and geq solving **the same rotating mirror**, one of `cases/`, each run
**through its own user's front end** and timed. `--case` names the shape,
`gf1` or `closure`, and `skew` is the default.

* **geq** runs the case's `geq_<shape>.py` by path in a fresh process. The
  harness writes a copy with its `N`, `RTOL` and `OUTPUT` lines changed and
  nothing else, and imports nothing of geq's itself. `N` is 65, 129, 257 or
  513, each holding the 65 grid, at two Picard tolerances: `1e-6`, geq's own
  stopping scale, and `2e-9`.
* **MEQ** runs the case's `meq.toml` through the installed
  `install/double/bin/meq`, with only `[mesh] RefinementLevels`,
  `[discretisation] PolynomialDegree`, the threads and the output grid changed,
  plus `[mesh.generate] PlasmaSize` with `--plasma-size`. The variant is written
  under `runs/`, so its input tables are named by absolute path. The mesh is
  generated once by `meq-run --mesh-only` and is not timed. **PlasmaSize is the
  knob that matters**: MEQ's error peaks inside the plasma near the midplane,
  and uniform refinement also refines the vacuum out to Γ.

**geq is run as its user runs it**, so it converges to its own limit: its `φ₀`
as its global solve leaves it, its profiles through its splines, the boundary
freegs4e's von Hagenow integral, `freeBoundaryHagenow`, which evaluates the
single layer on the boundary and integrates the Green's function's log
exactly. It agrees with the direct `freeBoundary` to 9.7e-8 in ψ_axis on GF1
at 129² and 8.3e-9 at 257², at a fraction of its cost. That is what the race
shows; the
controlled comparison of the two codes' equations is `export_rotating.py`'s,
below, and it is not a race.

**The error is measured at geq's nodes.** `[output] GridRMin` to `GridZMax`
put MEQ's grid exactly on geq's 65 × 65 common nodes, sampled from the exact
`ψ*` rather than interpolated. The harness checks the two node sets agree
on every geq run that solves; a geq run that does not converge is a FAILED row,
not the end of the race. geq's four corners are dropped, for the reason above.
The reference is MEQ at level 2, `k = 4`, and it is not a race entry. Its own
error is not known on these cases, so `race.md` reads its nearest rungs, L2
`k = 3` and L1 `k = 4`, against it; a target below those is not resolved.

**Two tables, as in `race_desc.py`, and only the second decides anything.**
*Matched unknowns* sets geq's `n²` against MEQ's `faces × ( k + 1 )` trace
unknowns, which is a choice. *Time to accuracy* takes the cheapest run of each
code that reaches each max-error target.

**The protocol is `race_nke.py`'s.** Each run is a fresh process, the arms are
interleaved, a configuration's time is the median of three takes (one for a run
over two minutes), and every row carries provenance. The load average is waited
on once, before anything runs. Before each run the gate is the cores busy at
that moment, read from `/proc/stat` over two seconds, because after a
multithreaded run the one-minute average mostly measures that run. Both codes run at one thread and at the physical core
count, with OMP, MKL and OpenBLAS all set to it.

```sh
cd /home/ian/projects/meq/source
tools/freegs4e-benchmark/venv/bin/python tools/geq-benchmark/race_geq.py --case double

# on a machine others are using: at most 4 threads, and only while 4 of 16 cores are free
tools/freegs4e-benchmark/venv/bin/python tools/geq-benchmark/race_geq.py --case closure \
    --quiet 1000 --idle 12 --threads 1,4 --reference-build <install>
```

**MEQ from Python**: `--meq-front python` runs MEQ through a Python user's
front end, and `--meq-front binary,python` races both as two interleaved arms,
`meq` and `meq-py`, on one variant file. The harness writes a few-line script
under the run's directory, outside the source tree, and runs it in a fresh
process: `import meq` first (its OpenMP import order), `meq.Equilibrium(variant,
mesh_ready=True)`, `.solve()`, `.write()`. The mesh, the output grid, the
threads and the variant are the binary arm's, and its `.nc` equals the
binary's to the bit; only the front end differs. The headline time is the whole
process, as for the binary and geq. `script solve s` in `race.md` is a clock
inside the script around `solve()` alone, and the rows' `solve` is that clock.
The module comes from `install/<name>/lib/python*/site-packages`, which exists
only for a build configured with `-DMEQ_PYTHON=ON`; a build without it, or
`--meq-device cuda`, is refused. Each row records its `front`, and the
provenance records the module's path, version and `build_info`.

**MEQ on the GPU**: `--meq-device cuda`, with `--meq-build single` for
single precision; `--meq-build` takes an install name under `install/` or a
prefix, and the reference is always `install/double` on the host. geq has no device path, so it stays on the host. This
machine's GPU is consumer silicon, with FP64 at 1/32 to 1/64 of FP32, so a
double device time here says something about this card and not about devices.

**mirrorgs**: `--mirrorgs` adds `../../mirrorgs`'s CUDA reimplementation of
geq's Picard solve, `mirrorgs.solve_equilibrium`, a drop-in for geq's, as the
arm `mirrorgs`. It is off by default and uses the same `--geq` grids, the same
`--geq-rtol` ladder and the same thread environment as geq, interleaved with it.
It runs the case's geq script by path, `mgs_<case>_n<N>_r<rtol>.py`, with four
exact-once substitutions, each a failure if it does not match once: the import
from `mirrorgs`, `solve_method="cuda"`, `fixed_omega=True` in the boundary dict
(mirrorgs ignores geq's `omega_profile` key and with no `mach` or `voltage`
cannot find the rotation; for an ω that is a pure function of ψ_n, keeping the
initial ω table fixed is its equivalent), and `verbose=True`, which prints
geq's `iter NNN: psi_relchange=...` lines for the harness to count. The error is
measured as geq's, at the 65 × 65 nodes against MEQ's reference, and a failed
run is a FAILED row (GF1 at 65² fails in geq and in mirrorgs). The harness
refuses up front without a `python/mirrorgs/_mirrorgs*.so` under the sibling
checkout; build it with cmake and `-DCMAKE_CUDA_ARCHITECTURES=<this GPU's>` and
copy the `.so` into `python/mirrorgs/`. Provenance records mirrorgs's commit
(`-dirty` if modified), the `.so` and the GPU's name.

**mirrorgs's boundary is not geq's, so its error is flat in `N`.** mirrorgs
always applies von Hagenow's boundary with its observation points displaced
1 cm outside the grid, fixed in metres: freegs4e's old form, kept there as
`freeBoundaryHagenowOffset`. The case scripts' geq arm uses
`freeBoundaryHagenow`, on the boundary itself. mirrorgs converges to a
different limit: ψ_axis differs by 3.5e-6 Wb on skew and 1.5e-4 Wb (3.8%) on
GF1, not shrinking with `N`. So its error against MEQ's reference stops
falling, near 4e-6 on skew, where geq's keeps falling. That floor is the
displacement, not von Hagenow's method. `race.md` carries the note under the
mirrorgs rows, and mirrorgs is in neither the matched-unknowns nor the
time-to-accuracy table, which compare geq with MEQ. The GPU is consumer
silicon, so its time is evidence about this card.

A case takes 30 to 45 minutes, most of it MEQ's ladder and geq's 513² solves. The results go to
`runs/geq-benchmark/race/<stamp>-<case>/race.md` and `race.json`, under the
project directory. M-276 (device) raced `reference/rotating/`'s problem with a
geq arm that called `export_rotating.solve()` inside the harness, not a geq
script, so its table is not this protocol's and is not comparable with it. The five races at
the latest geq, on freegs4e's fixed von Hagenow boundary, with MEQ's single
CUDA ladder beside them, are M-520; M-336 is the same races on the direct
boundary, and M-295 the agreement pass at geq `73b9a72`.

## The race to the field lines: `race_lines.py`

MEQ and geq to **the same open field lines and their derivatives**, solve and
extraction in one process: nine levels of `ψ_n` on `[ 0, 1 ]`, 129 points of each
line's arc length, `R`, `Z` and `B` at each, `V′`, and across the lines `dV′/dψ`,
`dR_mid/dψ`, `dR/dψ` and `dB/dψ`. geq has no route to the derivatives, so
`field_lines.py` gives it one: lines put on the levels of its own spline by Newton, and
differences of neighbouring lines. MEQ's arms are a session's lines as MaNTA reads
them, the band's counts fixed (`band25`), and `field`, `field_lines.py`'s extraction
on MEQ's field.

```sh
tools/freegs4e-benchmark/venv/bin/python tools/geq-benchmark/race_lines.py --case closure \
    --meq-build <install> --threads 1,4,8
```

Every error is read against two references, `field` on MEQ's L2, `k = 4` and geq's
finest grid, and one below their difference is not resolved. Results go to
`runs/geq-benchmark/lines/<stamp>-<case>/`.

## The tier race: `race_tiers.py`, `tier_cases.py` and `race_tiers_queue.sh`

**What each code costs to reach an accuracy**, case by case, at the tiers
1e-2, 1e-3, 1e-4, 1e-5, 1e-6 and 5e-7, with the cheapest run of each code
that meets each tier, its median wall clock over three takes and that time's
split into setup, solve and output. `race_tiers.py`'s docstring is the
protocol; what follows is what it rests on.

* **The measure** is the largest error in the normalised flux label: `max |ψ −
  ψ_ref|/|ψ_bnd − ψ_inner|_ref` over the 65 × 65 common nodes inside the plasma
  (`0 ≤ ψ_N ≤ 1` by the reference), geq's corners dropped. `ψ` is the same in
  either electrostatic gauge, so the density tables, which are not, are never
  compared. The vacuum case takes every node and its own closed form.
* **The reference** is MEQ at `PlasmaSize 0.025`, level 1, `k = 4`, checked
  against its neighbours in `h` and `k`, against geq's tight runs (their order)
  and against geq's two finest grids Richardson-extrapolated. A tier under ten
  times the nearest check's difference is reported as unresolved.
* **The ladders.** MEQ: `PlasmaSize × RefinementLevels × k`; geq: `N` up to
  1025². Each rung is run tight first to find its error; then, per tier, the
  cheapest rungs that meet it are run at a tolerance matched to the tier
  (geq's `RTOL`, MEQ's `NewtonRelativeTolerance` with `[accuracy] Target`),
  `T/10`, `T/100`, `T/1000` in turn. A run counts only if its own error meets
  the tier. `[accuracy] Target` changes nothing these runs compute (it governs
  the band, the tracer and the q-driven solve), and the harness shows it on one
  rung rather than assuming it.
* **The machine.** Both codes at 1, 4 and 8 threads (8 is every physical core),
  every threading variable set and the process pinned by `taskset` to that many
  physical cores: 1 and 4 on the second CCX, which shares one L3, and 8 across
  both CCXs, sharing a core with any standing load. Before every
  run, no build, test or other run, and under 1.5 busy cores. Every run's peak
  memory is measured (`/usr/bin/time -v`); a run predicted over 8 GB waits for
  that much free plus 4 GB or is skipped and says so, and a watchdog kills a run
  that takes the machine under 1.5 GB free. geq at 1025² approaches the
  machine's 28 GB.
* **Each code's own front end**, as `race_geq.py`'s race has it. geq runs at its
  latest commit and freegs4e at the tip of `fix/hagenow-on-boundary` (which
  contains `feature/rotation_equilibrium`'s), both archived under
  `runs/race-tiers/tips/` and put first on `PYTHONPATH`; the sibling checkouts
  do not move.

`tier_cases.py` writes the two cases the shape race does not have: `three`,
`examples/mirror-three-species.toml` with its tables named in place and the
same plasma as a geq script (carbon at 1% through its `Z_eff` share, 0.3), and
`vacuum`, the machine with no plasma. **In the vacuum case geq is exact and MEQ
is not quite**: geq returns the filaments' Green's sum on its grid, and MEQ's
delivered `ψ` carries the remainder's solve, 1.3e-7 of the label span at level
0, `k = 1`, falling under refinement, its largest error at the grid corner
nearest the copper.

```sh
cd /home/ian/projects/meq/source
tools/freegs4e-benchmark/venv/bin/python tools/geq-benchmark/race_geq.py tiers skew --lock <lock>
tools/geq-benchmark/race_tiers_queue.sh <gate.sh> <lock> [case ...]   # every case, waiting for quiet
tools/freegs4e-benchmark/venv/bin/python tools/geq-benchmark/race_tiers.py --combine
```

A case writes `runs/race-tiers/<case>/case.json` (every take, and per case the
medians and the time-to-accuracy table) and `race.log`; `--combine` gathers
them into `runs/race-tiers/results/results.json`. A rerun resumes from
`case.json`. `--no-quiet --out <dir>` is a functional check whose times are
not measurements.
