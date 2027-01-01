# MESH-SIZING-PLAN.md: a mirror's mesh sized from its own source

**The user, 2026-12-28**: "we should be able to beat geq on almost all inputs."
At one thread and equal error MEQ's uniform `PlasmaSize` spends most of its
elements where the source needs none. This plan replaces that one number by a
size at every point, computed before the solve from the configured source.

**An option, off by default**: `[mesh.generate] SizeFromSource = true`. A file
that gives `PlasmaSize` is meshed exactly as before.

## 1. The rule

HDG at degree `k` leaves `ψ_h` a local error of `h^(k+2) |D^(k+2) ψ|`, and
`D^2 ψ` is the source, so equal local error everywhere is

    h = ( τ Δψ / |D^k G| )^( 1/(k+2) ),    |D^k G| = |G|/ℓ^k,    ℓ^2 = |G|/|D^2 G|

`Δψ` the span between the labels, `G = -Δ*ψ` the right side the operator sees.
`τ` is a fraction of the span and follows `[accuracy] Target` (§4). `ℓ` stands
for every derivative past the second, which a profile table does not have.

* **`G` is the configuration's own source on the VACUUM field**: `ψ_N` from the
  coils' field `ψ_c` and its values at the two label points, the source's gauge
  crossing taken from `ψ_c` on `z = 0`. No solve, so no mesh is needed to make
  the mesh. Under `[source.anisotropy]`, `G = ( F - ∇Δ·∇ψ )/( 1 - Δ )`, `Δ` at
  the vacuum's `B`.
* **Smoothed over `w`**, since a table's knots and the jump at a label have no
  second derivative; `|D^2 G|` is the RMS of `∂_R^2` and `∂_z^2` over `w`.
* **Capped** in the plasma by the distance between the labels at that `z`: an
  element that meets both labels cannot be solved on. `Size` outside.
* **Graded**: `h` changes by at most `g` per unit distance.
* **Finer on the line the gauge reads.** `Gauge = "midplane"` finds where each
  surface crosses `z = 0` by integrating `q_h` along it, one order lower than
  `ψ_h`, and that crossing enters `F` everywhere. So on `z = 0` in the plasma
  the size `h_0` satisfies the same bound at one order less,

      h_0 = ( h^(k+2)/( ( k+2 ) d ) )^( 1/(k+1) ),    d the labels' separation there

  a source that does not read the midplane has no such line.

## 2. The constants

| | value | why |
|---|---|---|
| `w` | the labels' separation on `z = 0`, over 20 | the profiles are functions of `ψ_N`, so their features scale with that separation. It is also the least size: below `w` the indicator has been smoothed away |
| `ℓ`, from above | the box's half length | no feature is longer than the plasma |
| `g` | 0.4 | the mesher's: past about 0.5 gmsh's triangles degrade |
| cap | the labels' separation at that `z` | above |

§5 records what moving each does.

## 3. How the sizes reach the mesh

`meq --mesh-command` stays the one reader of the configuration. With the key on
it evaluates the rule, writes the table to `<File>.sizes` beside the mesh and
prints `--size-table <File>.sizes --size-digest <hex>` in the command.
`meq-run`, the adaptive tools and MaNTA's drivers run that command as they do
any other, so the Python session and `meq.manta` need nothing: they open the
mesh that command made.

* The digest is in the command because `meq-run`'s stamp holds the command: a
  profile edited in its own file changes the digest and the mesh is remade.
  `halfdisc.py` refuses a table whose digest is not the one named.
* `halfdisc.py` hands the table to gmsh's `Structured` field, bilinear, and
  takes the minimum with the coils' size fields.
* The table opens with `#` lines saying what it was sized for and whether the
  least size was reached, which the generator prints.

**Parallel width.** The unit is one point of the evaluation grid, about
`20 R_max/Δ × 40 L/Δ` of them (2e4 to 1e5 on GF1's box), each one source
evaluation of a few microseconds and one elliptic pair per filament: threaded
over rows. The smoothing is threaded over rows, then columns. The grading is a
sweep, serial, on the coarser table. Memory is five doubles a point. It is host
work before any Device exists, like all meshing.

## 4. `Target`, and Newton's stop

`Target` is the largest error of `ψ` over the span. The error follows the
envelope `C_k τ^(3/4)` on the five race cases (§5), so with a margin of 2

    τ = ( Target/( 2 C_k ) )^(4/3),    C_2 = 7e-4, C_3 = 7e-5, C_4 = 1.1e-5 (and above) The key is refused without
`[accuracy] Target`: its default, 5e-7, is not a mesh anybody asked for.

Newton's stop is `Target/100` relative where the key is on and the file gives
neither tolerance, for `meq` and `meq.Equilibrium`. A session, a response, a `q`-driven loop, an inverse solve and an adaptive loop keep the
file's: their answers are differenced, or read against that stop.

## 5. What is measured

geq's five race cases (`tools/geq-benchmark`), the error of `ψ` against MEQ at
degree 4 on `PlasmaSize = 0.03`, over the span.

**The calibration.** With `Target` from 1e-2 to 1e-5 at degrees 2, 3 and 4 every
run is below its `Target`, the worst at 0.95 of it (GF1, degree 4, 1e-5, in the
race), but where the least size `w` is reached: at degree 2, `Target = 3e-5`
gives 1.05 of it on the closure and 0.95 on GF1, and 1e-5 gives 2.5 and 3.7.
The generator prints that the least size was reached. The remedy is the degree.

**The midplane's line.** Without it the closure and GF1 scatter by 3 to 20 at
one `τ`, the error largest at `z = 0`. Halving the elements within 0.03 m of it
takes the closure from 7.6e-4 to 7.6e-5 and GF1 from 2.8e-3 to 1.4e-4 at degree
2, for a fifth more elements. Newton's stop, the source's quadrature and the
outer `Size` move neither.

**Degree 1** does not follow the rule: GF1 stays between 4e-3 and 9e-3 as `τ`
falls, not monotonically. Hence §6.

**The constants**, on the closure, GF1 and `double` at two `τ`. `w` at a tenth
of the separation has fewer elements and up to 4 times the error; at a fortieth
more elements and no less error for each. `g = 0.3` costs 15% more elements at
one error; 0.6 saves 15%, its errors inside the scatter.

**The table** takes 0.13 s on one core, and gmsh and the interpreter 0.1 s more.

**Below 1e-5 the calibration does not hold.** At degree 5 and `Target` 1e-6 the
closure is at 3.6 of its `Target`, GF1 at 2.8 and `double` at 1.4, the last with
no warning; `skew` and `flattop` meet it. `C_4` serves degree 5 unmeasured there.

**The race with geq** (`race_geq.py --sized`, median of three, idle node, a take
again wherever another job overlapped it). For each geq grid, its fastest
tolerance's wall time and error in `ψ` (Wb; the span is 0.0605), and the fastest
sized run with no more error, at 1 / 4 / 8 threads. geq is one thread at every
count. The mesh, 0.22 to 0.27 s, is made before MEQ's clock starts:

| case | geq | s | error | MEQ sized | s at 1 / 4 / 8 | error | geq/MEQ |
|---|---|---|---|---|---|---|---|
| closure | 65² | 0.68 | 5.4e-5 | k 2, 1e-3 | 0.92 / 0.34 / 0.24 | 2.9e-5 | **0.7** / 2.0 / 2.8 |
| closure | 129² | 1.05 | 1.8e-5 | k 2, 3e-4 | 1.36 / 0.47 / 0.32 | 5.9e-6 | **0.8** / 2.2 / 3.3 |
| closure | 257² | 2.83 | 4.5e-6 | k 3, 1e-4 | 1.66 / 0.57 / 0.38 | 2.4e-6 | 1.7 / 5.0 / 7.5 |
| closure | 513² | 12.76 | 1.3e-6 | k 3, 1e-5 | 3.03 / 0.98 / 0.62 | 2.1e-7 | 4.2 / 13 / 21 |
| gf1 | 65² | fails | | k 2, 3e-3 | 0.47 / 0.22 / 0.18 | 3.7e-5 | |
| gf1 | 129² | 1.23 | 2.4e-5 | k 2, 1e-3 | 0.54 / 0.24 / 0.19 | 8.9e-6 | 2.3 / 5.0 / 6.4 |
| gf1 | 257² | 3.57 | 3.0e-6 | k 3, 1e-4 | 1.14 / 0.44 / 0.31 | 2.4e-6 | 3.1 / 8.1 / 12 |
| flattop | 65² | fails | | k 2, 3e-3 | 0.24 / 0.12 / 0.10 | 1.7e-5 | |
| flattop | 129² | 0.82 | 1.4e-5 | k 2, 1e-3 | 0.24 / 0.12 / 0.11 | 1.0e-5 | 3.4 / 6.6 / 7.7 |
| flattop | 257² | 1.97 | 2.7e-7 | k 3, 1e-5 | 0.88 / 0.34 / 0.24 | 1.3e-7 | 2.2 / 5.8 / 8.2 |
| skew | 65² | 0.60 | 1.5e-7 | k 3, 1e-5 | 0.88 / 0.34 / 0.24 | 1.2e-7 | **0.7** / 1.8 / 2.5 |
| skew | 129² | 0.82 | 4.8e-8 | k 4, 3e-6 | 1.66 / 0.58 / 0.39 | 3.3e-8 | **0.5** / 1.4 / 2.1 |
| skew | 257² | 1.96 | 1.0e-8 | k 5, 1e-6 | 5.36 / 1.76 / 1.18 | 3.1e-9 | **0.4** / 1.1 / 1.7 |
| double | 65² | 0.60 | 3.1e-6 | k 3, 1e-4 | 0.44 / 0.19 / 0.15 | 1.3e-6 | 1.4 / 3.2 / 4.1 |
| double | 129² | 0.82 | 7.8e-8 | k 4, 3e-6 | 1.97 / 0.69 / 0.46 | 6.2e-8 | **0.4** / 1.2 / 1.8 |
| double | 257² | 1.96 | 1.7e-8 | not reached | | | |

Uniform `PlasmaSize = 0.1` at degrees 2 and 3 reaches geq's error in two of
these rows: `flattop` 129² (0.67 s at one thread) and `double` 65² (1.11 s).
At one thread geq is still ahead on the closure to 129², and wherever a smooth
case is asked for 1e-7 Wb or less. The reference on the closure and GF1 is known
to about 1e-7, so nothing below that is resolved there.

**GF1 as MaNTA poses it**: `mirror-physics`'s configuration, the contents of a
converged coupled run on 11 cells, the band on elements of 9 by `σ` 49, a mesh
sized by the file's own profiles and not by those contents. Differences from
degree 5 at `PlasmaSize = 0.03`, relative to each slot's largest, over every
surface / over `0.02 < ψ_N < 0.98`, and `dB/dψ` over `0.05 < ψ_N < 0.95`; Newton's stop
1e-9, warm the median of three contents within 3% at the file's own stop of
1e-3, four threads beside other load. Degree 4 at `PlasmaSize = 0.02` says what
the reference resolves:

| mesh | elements | warm, s | `V'` | `dV'/dψ` | `dB/dψ` | `dB/dψ`, 0.05 to 0.95 | throat `dB/dψ`, of its own |
|---|---|---|---|---|---|---|---|
| k = 4, 0.02 | 15956 | 4.1 | 4e-6/4e-6 | 2e-3/1e-3 | 8e-2/7e-2 | 1e-2 | 4e-2/2e-2 |
| k = 3, 0.1 | 1268 | 0.83 | 1e-4/1e-4 | 2e-2/2e-2 | 4e-1/1e-1 | 1e-1 | 9e-2/9e-2 |
| k = 3, 0.05 | 3410 | 1.13 | 2e-5/2e-5 | 2e-2/2e-3 | 3e-1/1e-1 | 2e-2 | 9e-2/5e-2 |
| k = 3, `Target` 1e-3 | 493 | 0.87 | 8e-4/8e-4 | 1e-1/1e-1 | 4e-1/2e-1 | 2e-1 | 1e-1/1e-1 |
| k = 3, 1e-4 | 604 | 0.79 | 1e-4/1e-4 | 8e-3/8e-3 | 4e-1/1e-1 | 7e-2 | 9e-2/9e-2 |
| k = 3, 3e-5 | 785 | 1.18 | 3e-5/3e-5 | 1e-2/8e-3 | 3e-1/1e-1 | 3e-2 | 7e-2/7e-2 |
| k = 3, 1e-5 | 1062 | 0.83 | 2e-5/2e-5 | 1e-2/3e-3 | 3e-1/1e-1 | 3e-2 | 4e-2/4e-2 |
| k = 4, 3e-5 | 789 | 0.95 | 2e-5/2e-5 | 5e-3/4e-3 | 3e-1/1e-1 | 2e-2 | 7e-2/7e-2 |

The sized mesh reaches `PlasmaSize = 0.05`'s `V'`, `dV'/dψ` and `dB/dψ` between
the walls on a third to a quarter of the elements. **It does not help `dB/dψ` at
the wall**, whose largest error on every mesh lies within 0.01 of the inner
label in `ψ_N`: the contents have a layer there that the file's profiles do not,
and the least size is wider than it. Even the two references differ by 8e-2
there, so nothing here says what it converges to. A weight on the served fields
in the indicator would not see that layer either; sizing by the delivered
contents, or an element graded to the label, would.

At degree 4 some sessions fail on the way to these contents, the
continuation's Newton stopping at a crawl: `Target` 1e-5 and 1e-6, and equally
`PlasmaSize` 0.1, and 0.02 at the tight stop. No degree-3 session did. It is not the sizing's, and
is open.

## 6. What is refused

* beside `PlasmaSize`, which is the other way to say it;
* without `[accuracy] Target`;
* anything but a box support on a normalised source with `[[coils]]`,
  `[boundary.electrode]` and `[boundary.limiter]` as points: `ψ_N` is known
  before the solve only there. A tokamak's axis is not;
* without `AlignPlasma`: the ends must be element faces, since the rule sees no
  jump there;
* below degree 2, where the rule's order is too low for its calibration to hold (§5);
* a source that does not evaluate on the vacuum's flux (a gauge crossing that
  is not monotone, `Δ ≥ 1`), naming why.

A content-driven session is sized by the profiles in its file, not by the
contents it is handed later.
