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
| 5 | the densities, on the plane ends (gf1-jump) | two equilibria at the same inputs on one mesh, 11% apart in R_mid: the cold solve and a continuation from half the densities | nothing: a session serves whichever it reached | **open** (M-771) |
| 6 | the route to the answer | two NPC routes reach discrete solutions 1% apart in `max ψ_h` on an under-resolved mesh | `Globalisation` is not exposed | understood for the fixed boundary (M-26); not measured on a mirror |
| 7 | the throat | a field value two-valued, not two equilibria: `q̃` across the box's fitted ends | none; the plane ends move the end off the throat | draft only (`draft/throat-two-valued`, unbuilt) |

### What is ruled out

- **The anisotropic mirror's crawl towards the firehose limit is not a fold.**
  Along every step the bordered Newton direction is exact and continuation
  in `δ₀` reaches 0.99; what crawls is the Armijo search (M-351).
- **The element-local fold (1) is not the plasma's.** It scales with `τ`
  and moves with the mesh; the posed problem's (2) does neither.
- **A resolve at unchanged inputs does not move.** On the mesh where (5)
  shows, the cold answer resolved from itself stays to every printed digit
  (M-771), so the resolve poses the same problem as the cold solve.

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
is not measured, and it is the first candidate for entry 5.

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

### 5. Two equilibria at gf1-jump's densities on the plane ends

`AdaptiveTarget`'s session (M-771): on one mesh, the cold solve at the
case's densities gives R_mid 0.2215 at `ψ_N = 0.25`; resolving to 0.5 and
back to 1 gives 0.1969, and opening at 0.25 or 0.4 and resolving to 1 gives
0.1969 too. Both report Solved, and the labels' `Ψ` agree to 1e-7. The
fitted ends' session from 0.4 lands on 0.2215. So:

- the branch the continuation reaches is not the cold solve's;
- the densities path decides which one a session serves;
- it is not known whether 0.1969 exists in the continuous problem.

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

1. **Is entry 5's second equilibrium real?** The judge's adaptive loop
   started from the session's answer falls to the cold solve's equilibrium
   (M-771), so `AdaptiveTarget`'s session fails its accuracy assertion
   against that warm judge as well as its identity assertion against the
   cold one. That loop opens on a mesh coarser than the session's, so it
   does not yet say whether the second equilibrium is lost there or under
   refinement: warm-start the session's own adapted mesh and refine it
   uniformly, keeping the second answer at every level or losing it at one.
   If it is lost under refinement it is a discretisation artefact that the
   estimator does not see, and the session's claim to meet its Target is
   false there.
2. **Does it show on the fitted ends along the same path?** Open at 0.25
   and resolve to 1 on the fitted ends. If it does, the plane ends are not
   the cause.
3. **Map the branch diagram for gf1-jump** in the densities factor, by
   arclength continuation from both answers, on a symmetric mesh so that a
   symmetry break shows as itself.
4. **Decide what a session does when its continuation leaves the cold
   solve's branch.** Refusing, as the driver refuses past the element fold,
   is the likely answer; detecting it without a cold solve each time is the
   problem.
5. **Measure entry 6 on a mirror.**

## A tokamak, for contrast

The diverted machine has three equilibria at `j ≥ 1` on the cut rule,
within 3 cm of one another; which a cold solve reaches depends on the mesh,
the seed and where `ψ_b` starts (M-449), and the `j = 0` stage sits just
below a fold of one branch (M-450). MEQ's one branch control is the
bordered retry rung's X-point relocation cap, legal only there (M-247,
M-313). A mirror has no X-point and no retry rung beside a box (M-277), so
none of that applies; what a mirror has instead is entries 1 to 5.
