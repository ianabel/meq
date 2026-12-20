# Where a mirror's equilibrium stops being unique

A mirror run can have more than one answer. Sometimes the discrete problem
has several solutions, sometimes the posed problem does, and sometimes the
statement of the problem picks between plasmas. This file lists every place
known to MEQ where that enters, what each one is, what is in force against
it, and what is open. A tokamak's branches are in `CLAUDE_FB.md` and M-449
to M-455; they are summarised at the end only for contrast.

The rule this file serves: **the reference answer is the cold solve's, and
the reactive ladder is never predictive** (`CLAUDE.md`, `CLAUDE_DRIVER.md`).
Anything that can reach a different equilibrium from the cold solve's — a
warm start, a session's resolve, a continuation — has to either land on the
cold solve's equilibrium or say that it did not.

## The catalogue

| | where it enters | what kind | in force | status |
|---|---|---|---|---|
| 1 | one element's local HDG block | discretisation: a fold inside one element when the reaction reaches `(k+1) τ \|∂K\|/\|K\|` | `τ = 3/max(R, 0.1 m)` beside a box; `TauFollowsReaction` on the host; exit 2 past the fold criterion | understood (M-291, M-345, M-560) |
| 2 | the density, on the vacuum-midplane gauge's curve | the posed problem's own fold, mesh-converged near 4.16e19 | none needed: past it there is no equilibrium on any mesh | understood (M-291, M-294) |
| 3 | the gauge | the problem statement: one set of tables is two plasmas, one per gauge | `Gauge` is a key the user sets; the `.nc` carries the true-midplane densities | understood (M-278, M-282, M-770) |
| 4 | z → −z | symmetry breaking: a long continuation jump near either fold can land on an up-down asymmetric branch | creep in small steps when locating a ceiling; `[mesh.generate] Symmetric` meshes a symmetric mirror as its own image | no measurement of the asymmetric branch itself (`CLAUDE_FLOW.md`) |
| 5 | the served band, not the field | the band's own equations have more than one solution: Newton-Krylov from an earlier state's band converges to one 3.1 cm off `ψ̃`'s contours | nothing: the band is served at any distance from its field | **open, a defect** (M-771) |
| 6 | the route to the answer | two NPC routes reach discrete solutions 1% apart in `max ψ_h` on an under-resolved mesh | `Globalisation` is not exposed | understood for the fixed boundary (M-26); not measured on a mirror |
| 7 | the throat | a field value two-valued, not two equilibria: `q̃` across the box's fitted ends | none; the plane ends move the end off the throat | draft only (`draft/throat-two-valued`, unbuilt) |

### What is ruled out

- **The anisotropic mirror's crawl towards the firehose limit is not a fold.**
  Along every step the bordered Newton direction is exact and continuation
  in `δ₀` reaches 0.99; what crawls is the Armijo search (M-351).
- **The element-local fold (1) is not the plasma's.** It scales with `τ`
  and moves with the mesh; the posed problem's (2) does neither.
- **gf1-jump on the plane ends has one equilibrium at its densities.** A
  session's field after its resolve, the cold solve's and a fine loop
  started from the session's answer agree to 1e-6 in their midplane
  crossings; what differed was the band read off the field (entry 5,
  M-771).

## The entries

### 1. The element-local fold

One element's local HDG block goes singular when `(1/R) ∂F/∂ψ` reaches its
lowest eigenvalue, `(k+1) τ |∂K|/|K|`. Below that the discrete problem can
still have a second, spurious equilibrium: GF1's L1 `k = 3` at the box
default converges to one (M-560). So the driver refuses an answer with any
element past the criterion (exit 2, `GradShafranovSolver::elementFold()`),
unless `τ` follows the reaction, which keeps every element below it. A cold
start reaches about 0.75 to 0.85 of its rung's fold (M-345).

### 2. The posed problem's fold

On the vacuum-midplane gauge's curve the three-species mirror at `M = 6`
folds near 4.16e19 m⁻³, mesh-converged. 5e19 has no equilibrium there. The
same tables in the midplane gauge are another plasma and converge at 5e19
(M-291, M-294). Near a fold there are two branches by construction; which
one a continuation reaches depends on its step (entry 4).

### 3. The gauge

`Gauge = "midplane"` pins the potential where each flux surface crosses
`z = 0` in the solution; `"vacuum-midplane"` where the vacuum field's
does. The same density tables give two different plasmas, 4e-2 of the
largest `ψ*` apart on the three-species mirror (M-770). This is a choice in
the problem statement, not a non-uniqueness of the solution, but the
midplane gauge is a fixed point: the crossing it reads depends on the
solution it produces. Whether that closure can have more than one solution
is not measured.

### 4. Up-down symmetry breaking

A mirror with coils paired about `z = 0` and symmetric tables has an
up-down symmetric equilibrium. Near a fold a long continuation jump can
land on an asymmetric one (`CLAUDE_FLOW.md`). Nothing measures the
asymmetric branch. On a mesh that is not its own mirror image the
symmetric equilibrium carries an odd part that is the triangulation's
error alone (M-769); `[mesh.generate] Symmetric = true` removes it, so a
symmetric mesh is the instrument for telling a broken symmetry from a
mesh's asymmetry. `[solver] UpDownSymmetry`, which would impose the
symmetry, is refused beside a box.

### 5. The served band's own solutions

A box mirror's open field lines are served off an inverse band: a
field-aligned inverse equilibrium solved by its own Newton on the run's
source, between the labels (`INVERSE-EQUILIBRIUM-PLAN.md`). Its equations
can have more than one solution, and only one lies on the field. With
`[output] MirrorBandNewtonKrylov` on, its default, each band starts from
the last one solved. In `AdaptiveTarget`'s session (M-771) that start
converges, to a residual of 2e-15, to a band whose nodes are 3.1 cm off
`ψ̃`'s contours: R_mid 0.1969 at `ψ_N = 0.25` where the field's own crossing
is 0.2215. The field is the cold solve's. With the key off the band is
solved from the rays and sits on the field, and the case passes. So:

- the warm-started band answers to the band's equations and not to the
  field, and nothing checks the distance before serving it;
- a key documented as changing only the steps changes the served lines,
  which a performance key must not do (`CLAUDE.md`, *Status*).

### 6. The route

On an under-resolved fixed-boundary mesh MEQ's two NPC routes, plain and
`PicardThenNewton`, reach discrete solutions 1.0% apart in `max ψ_h`
(M-26). That is why `Globalisation` is not a key. No mirror case has
been measured the same way.

### 7. The throat's two-valued field

Distinct from the rest: one equilibrium, and a field `q̃` with two values
across the fitted ends where they meet the throat. `draft/throat-two-valued`
reads the support's side; it is a draft, never built. On the plane ends the
end sits at `|z| = AxialEdge` and not on the throat, so whether this
remains is to be checked rather than assumed.

## Open, in order

1. **Refuse a band that is off its field.** The band records each node's
   distance from `ψ̃`'s contours (`inverse_band_normal_gap`). A warm-started
   band past a bound is solved again from the rays; a band from the rays
   past it is refused. The bound is to be measured against a cold band's
   gap at the shipped cases' resolutions.
2. **Find which start reaches the wrong band.** The session's first band
   is the opening solve's, at 0.25 of the densities on another mesh;
   whether a single run's Newton-Krylov band (one state from the last
   adaptive cycle's) can land so is not measured.
3. **Map the band's solutions for gf1-jump** in the densities factor, so
   that the bound in 1 is set from where the second one lies.
4. **Decide what a session does when a field continuation leaves the cold
   solve's branch.** Not seen on a mirror yet; refusing, as the driver
   refuses past the element fold, is the likely answer.
5. **Measure entry 6 on a mirror.**

## A tokamak, for contrast

The diverted machine has three equilibria at `j ≥ 1` on the cut rule,
within 3 cm of one another; which a cold solve reaches depends on the mesh,
the seed and where `ψ_b` starts (M-449), and the `j = 0` stage sits just
below a fold of one branch (M-450). MEQ's one branch control is the
bordered retry rung's X-point relocation cap, legal only there (M-247,
M-313). A mirror has no X-point and no retry rung beside a box (M-277), so
none of that applies; what a mirror has instead is entries 1 to 5.
