# Meshing

MEQ's own meshes come from `mfem::Mesh::MakeCartesian2D` — a rectangle of
triangles — with curved and non-rectangular geometry reached by the extension
technique on top of it. That is enough for every fixed-boundary configuration in
`examples/`, and it is not enough for free boundary.

`halfdisc.py` is the generator for what free boundary needs.

```sh
python3 tools/mesh/halfdisc.py --rho 1.5 --size 0.15 \
    --coil 0.90 -0.86 0.25 0.12 --coil 0.90 0.74 0.25 0.12 \
    --plasma 0.30 -0.55 0.70 1.10 --plasma-size 0.035 \
    --check -o machine.msh
```

`File = "machine.msh"` under `[mesh]` is how a run reads it — MFEM
reads gmsh's format natively, with no converter.

## Or drive it from the configuration itself

`[mesh.generate]` puts the geometry above in the same TOML file as the
equilibrium, and `meq-run` makes the mesh and then solves:

```sh
mkdir -p ../runs/mesh && cd ../runs/mesh      # from source/: the mesh is written here
../../install/double/bin/meq-run ../../source/examples/diverted-tokamak-generated.toml
```

**The conductors are then written once.** The `--coil` rectangles are derived
from the file's `[[coils]]` blocks, in file order — which is exactly the
agreement *What the attributes mean* below records, and which is what makes the
derivation possible at all. The command that results is printed by `meq
--mesh-command <config>`, and written beside the mesh as `<mesh>.meq-mesh` so a
re-run that would produce the same command skips the meshing.

Nothing about this file changes: it is still a plain gmsh script with the CLI
below, `meq-run` invokes it through that CLI, and `[mesh.generate]`'s schema is
MEQ's own — four bounds where `--plasma` takes a corner and two extents, a
centre and half-extents where `--coil` takes a corner and two extents. The
driver converts.

## Why R = 0 is the requirement, not a preference

`docs/free_boundary.rst`, *The exterior on a semicircle*, expands the exterior
field in Gegenbauer functions of order −1/2 on a **semicircle centred on the
axis**. The expansion is a statement about that geometry and about no other, and `meq::ExteriorDtN`'s
diagonal symbol is the DtN map of that shape.

So a domain stopping at `R = 0.05` is not a slightly worse version of it — the
basis does not span the exterior of that shape at all, and nothing downstream
would report the difference: the solve converges, at full order, to the wrong
exterior problem. `--check` therefore asserts on `R == 0.0` **exactly** rather
than within a tolerance. The axis is a straight geometric edge at `x = 0`, so
every node OCC places on it lands there bit exactly, at geometric order 1 and
at order 2 alike.

Read `--rho` as *where Γ is*, and note that Γ must **enclose every conductor**:
outside it the field has to be Δ\*-harmonic, and a current there is not. The
tool refuses a coil that reaches or crosses Γ, and refuses one that reaches the
axis for the same reason `meq::Coil` and `[[coils]]` do.

**With the exterior coupling on, `--rho` is one step further out than that.**
`[boundary.exterior] Radius` is Γ, and Ω_h is cut *from* this mesh as the
elements lying inside it — so the arc drawn here is the **background's** outer
edge and Γ is a smaller semicircle within it, with the band between the
resulting staircase and Γ bridged by the same Cockburn–Solano transfer the
curved path uses. The driver refuses a Γ that does not fit strictly inside the
mesh, and with `[mesh.generate]` it refuses it before gmsh runs.

## A mirror needs no new option, and its `--rho` is set by the copper

A mirror's packs are long solenoids straddling every radius a plasma-sized Γ
would take — geq's span `ρ = 1.27 … 2.18` while its plasma reaches `ρ ≈ 1.5` at
the throat — so no semicircle puts them outside Γ, and they are meshed **inside**
it like any other `--coil`. `tests/convergence/VacuumMirror.cpp` makes its mesh
with these options, the pack read at full precision from geq's `meta.txt`:

```sh
python3 tools/mesh/halfdisc.py --rho 3.4 --size 0.4 \
    --coil 0.7855 -2.0 0.0706 1.0 --coil 0.7855 1.0 0.0706 1.0 --coil-size 0.07 \
    --plasma 0.0 -1.7 0.75 3.4 --plasma-size 0.1 --check -o mirror.msh
```

with Γ at `ρ = 3.0` inside the arc. **The mode count then follows the copper and
not the plasma**: a source reaching `ρ_max` inside Γ puts mode `n` on Γ at about
`( ρ_max/ρ_Γ )^n`, so moving `--rho` out trades mesh area for modes exactly as
for the plasma, at the copper's radius. →
**[M-260](../../MEASUREMENTS.md#m-260)**.

## `--align-plasma`, for a source that jumps across a prescribed line

`--plasma` is a size field: it says where elements are small, not where
anything is. `--align-plasma` also fragments that box in, so its four edges are
element faces — and stay faces under uniform refinement, whose midpoints of a
straight edge lie on it. The pieces keep the vacuum attribute; the box is where
the faces are, not a region anything names.

It exists for a mirror's **axial cutoff**. `PlasmaSupportShape::Box` drops the
source at `|z| = z_edge`, where the current is not small — geq's rotating
mirror carries several per cent of its peak across it — so the source **jumps**
there. A jump across a line that cuts elements caps the order as a source
stepping at a plasma edge does (`CLAUDE_FB.md`, *The plasma edge caps the
order*, at `j = 0`); across element faces it costs nothing. The line is
prescribed input, so it is aligned to, for the coils' reason one line further
on. `tests/convergence/RotatingMirror.cpp` makes its mesh this way, with the
packs left out because its coils are subtracted filaments:

```sh
python3 tools/mesh/halfdisc.py --rho 3.4 --size 0.4 \
    --plasma 0.0 -1.5 0.75 3.0 --align-plasma --plasma-size 0.1 --check -o mirror.msh
```

and `theAlignedCutoffKeepsTheOrder` there measures the same ladder with the
fragmentation dropped and nothing else changed. `meq --mesh-command` no
longer emits it for a box: it fits the ends to the field instead, below.

The box must lie inside the arc and clear of every conductor — a piece of it
inside a coil would be told a coil by its centre of mass — and under
`--symmetric` it is geometry, so it must be symmetric about `z = 0`. Each is
refused rather than resolved.

## `--throat-polygon`, a mirror box's end

`--throat-polygon R0 Z0 R1 Z1 ...`, at most twice, one per end, makes the end
of a mirror's box a polygon of element faces from the axis to the arc
(`EDGE-NEWTON-PLAN.md` §1.9, assumption 2), so that no element straddles it
beyond the plasma box either. `meq --mesh-command` emits one per end when
`AlignPlasma` is set beside a box, and then no `--align-plasma`: the plane
`|z| = z_edge` as `( 0, ±z_edge )`, `( PlasmaRMax, ±z_edge )` and the arc
(`meq::throatPlane()`).

The first vertex must be on the axis, `R` must increase along it, and the
last must lie on the arc, where it is snapped to the arc's radius: **the arc
does not move**, so every node stays inside the semicircle that closes the
exterior problem. The vacuum surfaces beyond the ends take element attribute
40 (`BEYOND_THROAT_ATTRIBUTE`, `meq::beyondThroatAttribute`), which the run
keeps the box's source off by element. Refused beside `--align-plasma` or
`--symmetric`, and as a third polygon.

## `--align-coil`, a conductor as geometry only

`--align-coil RMIN ZMIN WIDTH HEIGHT`, repeatable, fragments a rectangle in as
`--align-plasma` fragments the box: its edges become element faces, its pieces
keep the vacuum attribute, and no size field grades it. It is for a conductor
the solve **subtracts** — `[conductors] Model = "subtracted"` or `"filament"`,
under which `meq --mesh-command` emits no `--coil` — so that the cells its
copper occupies are whole cells of it, which is what
the `.nc`'s element record reads (`docs/output.rst`). `[mesh.generate]
AlignConductors = true` emits one per `[[coils]]` block. The solve does not
need it: subtracted copper is vacuum to the remainder equation.

Without `--coil-size` the geometry is the one `--coil` would build, and on
the shipped mirror and `limited-tokamak-filament` the element counts agree
with `--coil`'s; only the attribute differs. On those two machines it costs 3%
of the elements →
**[M-267](../../MEASUREMENTS.md#m-267)**. `--coil`'s refusals apply — inside the
arc, clear of the axis, an area — and an `--align-coil` may not overlap a
`--coil`, cut a `--limiter`, or go unpaired under `--symmetric`.

## What the attributes mean

| | |
|---|---|
| element attribute `1` | everything that is not a conductor |
| element attribute `10 + i` | the `i`-th `--coil`, **in command-line order** |
| boundary attribute `1` | Γ, the arc — carries the transferred exterior datum |
| boundary attribute `2` | the axis — carries a plain essential condition |

The coil numbering is by command-line position rather than by whatever tag OCC
assigned, so a caller writing `[[coils]]` blocks in the same order has the two
lists lined up. That is the only way the attributes are usable.

**Γ and the axis must not share an attribute**, since they carry different
conditions, and they are told apart by geometry rather than by tag order —
which OCC does not promise and which `fragment` reshuffles.

## The coils are meshed to, not cut

A conductor's geometry is **prescribed input**: it does not move with the
solution, so it can always be aligned to. FB-2 measured what that is worth —
rates of 1.33 / 1.27 / 1.09 with the conductor cut by elements, against
1.99 / 2.88 / 3.01 aligned. `occ.fragment` is what does it.

Only the plasma support genuinely moves, and FB-4 measures what *that* costs.

## Coarse disc, refined plasma

Γ has to sit far enough out for the exterior expansion to converge, and the
plasma occupies a small part of what that encloses. Meshing the whole disc at
the plasma's resolution spends most of the elements on vacuum that carries no
source and needs no accuracy. `--plasma`/`--plasma-size` refine a box, with a
graded transition out of it; `--coil-size` does the same inside the conductors.

Measured, two coils, plasma box `R ∈ [0.30, 1.00]`, `z ∈ [-0.55, 0.55]` at
`h = 0.035`:

| `--rho` | graded | uniform at `h = 0.035` | saving |
|---|---|---|---|
| 1.5 | 2,965 | 7,672 | 2.6× |
| 3.0 | 3,368 | 30,392 | **9.0×** |

The saving grows with `rho`, which is the direction the exterior coupling
pushes: moving Γ from 1.5 to 3.0 costs the graded mesh 14% more elements and
the uniform one four times as many.

## `--size-table`, a size at every point

A box has one size. `--size-table FILE --size-digest HEX`, in place of
`--plasma-size`, reads a grid of sizes over the disc instead, which `meq
--mesh-command` writes for a mirror under `[mesh.generate] SizeFromSource`
(`docs/configuration.rst`; MESH-SIZING-PLAN.md has the rule). The digest is the
table's own, and a file that does not match it is refused, so a stale table
cannot make a mesh. gmsh reads it as a `Structured` field, bilinear, beside the
coils' sizes. The table's `#` lines say what it was sized for, and are printed.

## `--symmetric`, when the solve will project onto the symmetric subspace

`[solver] UpDownSymmetry` finds the up–down symmetric equilibrium by projecting
the iterate onto the fields even in `z`, which is what makes the two saddles of
a double null exactly degenerate when the X-point search looks for them. It is
a **dof-for-dof average**, so it needs a mesh that is its own mirror image, and
`meq::GradShafranovSolver` refuses one that is not — by name, rather than
projecting away an asymmetry the mesh describes.

**A symmetric machine does not give a symmetric mesh.** Every triangulation
picks diagonals and gmsh picks them freely: measured on MAST-U, 3624 of 4735
vertices have no mirror partner while all 23 conductors are paired to the last
printed digit. `--symmetric` meshes the half `z ≥ 0` and reflects it, sharing
the nodes on `z = 0`:

```sh
python3 tools/mesh/halfdisc.py --rho 3.4 --size 0.30 --symmetric --check \
    --coil ... -o machine.msh
```

It is **opt-in and changes nothing without it** — the default path is the same
mesh it always was, to the byte.

**The geometry has to be symmetric and an asymmetric one is refused**, naming
what is unpaired: a conductor with no mirror partner, a `--limiter` circle off
the midplane (the option names one circle, and a mirror pair of them is two),
a `--vessel` outline that is not its own image. Reflecting any of those would
produce a mesh of a machine nobody built, converging at full order, with
nothing downstream able to question it. A conductor centred on `z = 0` — every
spherical tokamak's solenoid — is its own mirror and is clipped rather than
refused.

**`--plasma` is not refused when it is asymmetric**, and the distinction is the
point: it is a size field rather than geometry, so the machine is unaffected.
The half that is meshed gets exactly the refinement asked for and the other
half gets the reflection of it. The tool says so on stdout rather than leaving
it to be noticed.

**A reflected conductor carries its PARTNER's attribute.** `10 + i` is the
`i`-th `--coil` in command-line order, so the image of coil `i` has to come out
as coil `i`'s partner `j`; anything else gives every conductor below the
midplane its opposite number's current.

## `--symmetry-check FILE` asks the question MEQ asks

```sh
python3 tools/mesh/halfdisc.py --symmetry-check machine.msh
```

It reads any `.msh` — one this tool made or one it did not — pairs every node,
and reports three things in ascending order of teeth: how many nodes have no
partner; whether the pairing is an **involution**, `map[ map[ i ] ] == i`, which
is what catches every way a pairing goes wrong short of leaving something
unmatched; and whether the **element set** maps onto itself, since symmetric
nodes do not make a symmetric mesh — the diagonal a triangulation picks is
exactly what a node-only check cannot see. It also prints the attribute pairing
it finds and the count of elements whose signed area came out non-positive, a
reflection being orientation-reversing.

`--symmetric --check` runs it on what it has just written.

## Always pass `--check` when the geometry changes

It re-reads the written file — not the model still in memory, which would share
every assumption with the code that built it — and asserts that `R` reaches 0
exactly, that Γ and the axis are the outer boundary and nothing else, and that
each coil attribute covers exactly its rectangle.

That last group exists because the first version of this tool got it wrong.
Γ and the axis were selected by asking each 1-D entity where its centre of mass
sat, and after `fragment` the model also contains **each conductor's own
outline** — every one of which is "not on the axis", so they joined Γ. A 1-D
physical group is written to the `.msh`, and MFEM's reader turns 1-D elements
into *boundary* elements whether or not they are topologically on the boundary.
Measured: 64 boundary faces, of which 32 on the arc, 20 on the axis and **12 on
the coil rectangles**, carrying Γ's attribute in the middle of the mesh.

That is not a cosmetic mis-tag: attribute 1 carries the transferred exterior
datum, so the run would have imposed Γ's Dirichlet condition on twelve edges
buried inside the conductors. `getBoundary( surfaces, combined = True )` is the
fix, and the check is what says it stayed fixed.

## Why Python, and why gmsh is not linked into `meq_core`

gmsh ships a C++ API and a Python module, and **the Python module is `ctypes`
over the same `libgmsh.so`**, generated from the same `api/gen.py`: identical
function set, identical meshes, the same code doing the work. There is no
capability or speed argument between them.

What linking would buy is in-process access to gmsh's *in-memory* model — and
nothing MEQ does needs it, because MFEM reads the `.msh` natively and the file
is the whole interface. What it would cost is `libgmsh-dev` as a build
dependency of a tree whose CI cannot build the solver at all, and whose
meshing would then become untestable there too.

The one thing that would change the answer is a run that re-meshes *during* the
solve — moving conductors, or a shape optimiser. MEQ's adaptive loop *refines*
an existing mesh through `meq::AdaptiveDomain` rather than re-meshing, so that
is not planned; and if it arrives, this script transliterates, because it
is the same API.
