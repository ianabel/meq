# The half mesh: an up-down symmetric mirror solved on z >= 0

A design, not built. Nothing in `src/meq` reads it.

## 1. What it is

A mirror's box, its coils, its profiles and its label points are their own
image about `z = 0`, so `ψ( R, −z ) = ψ( R, z )` and the lower half of the mesh
repeats the upper. The half problem is the same equation on the elements of
`z ≥ 0`, with the symmetry as the condition on the new edge:

    q · n = 0 on z = 0      ( ∂ψ/∂z = 0, natural )

Under the conductor split `q_c · n` vanishes there too when the coils are
symmetric, so the remainder's condition is the same one. Under an anisotropy
`q = ( 1 − Δ )/R ∇ψ` and Δ reads `|B|`, so the condition is unchanged.

`--symmetric` meshes already are a half mesh and its reflection, faces on
`z = 0`, so the half problem has half the elements of today's mesh and, on it,
**the same discrete solution to round-off**: the full mesh's solution is even,
its trace residual on a face of `z = 0` is twice the half's. That equality is
the acceptance, and it needs no rate.

`[solver] UpDownSymmetry` is another thing: it projects an iterate on the full
mesh onto even fields, for an X-point, and the system keeps its size. It is
refused beside a box.

## 2. What it is worth

**About 0.6 of the one-thread cost on the thermal case; on the closure
between 0.55 and 0.9, not settled without a prototype.** In instructions,
which a busy node does not move:

* The thermal (skew) mirror at `k = 3` on two graded meshes, one Newton step
  each: 5.68e9 on 992 elements and 8.09e9 on 1554, so 4.3e6 an element and
  1.4e9 that does not follow the count. At half of 1554 elements that is
  4.8e9, **0.59 of the whole**.
* The closure's slope between a graded and a uniform mesh, three steps each,
  is 2.1e6 an element at `k = 2` (786 and 1178 elements) and 4.0e6 at `k = 3`
  (872 and 1178), which would make the half 0.89 and 0.85. That overstates the
  ratio: the uniform mesh's extra elements are outside the plasma, where one
  costs least, and a half mesh halves the dear ones too. What does not halve
  is the midplane's own work, its runs, panels, fields and crossing tables,
  about 9% of the run, and the set-up, which puts the lower bound near 0.55.

At 4 and 8 threads the saving is smaller, since the half mesh is half the
parallel width and the serial legs stand. The same factor applies to memory
and to a session's every solve.

## 3. What it touches

| part | what changes |
|---|---|
| mesh | `halfdisc.py` writes the half before `_reflect_msh()`, with `z = 0` an attribute of its own. The seam's curve is found there already |
| trace condition | a third boundary marker beside `gammaHMarker` and `fittedMarker`: the flux divergence's and the stabilisation's boundary integrators on it, so that a flux constraint is registered, and no essential dof. Every loop over `fittedMarker` that means "has a datum" is separated from "has a face term" |
| exterior modes | only even degrees `n` are even in `z`, so half the columns and rows. The modes stay orthogonal on the quarter circle with `h_n/2`, so the transmission block, its rows and `ExteriorDtN`'s mass agree on one factor. Degrees stop being `firstMode() + i`: about ten sites assume it |
| midplane gauge | the runs lie on boundary faces and the elements above them, which the locator picks at present in half the ties. `q_Z` on them is zero to the method's error, not exactly |
| labels | both electrode points are on `z = 0`: a point on the boundary of one element, and the row is that element's. On the full mesh the row reads whichever of the two the locator returns, equal to round-off |
| conductors | `[conductors] UpDownSymmetric` states and checks the coils' symmetry; required. `ψ_c` stays the whole set's |
| integrals | every one over the plasma or Γ is half the machine's: the prescribed current, content rows, `∫F/R`, the exterior-source fraction, stored energy, areas |
| output | the grid is sampled at `|z|` with `B_R`'s sign turned. The mesh and coefficients in the `.nc` are the half's or are reflected; a restart, `meq-convert`, the VTK files and MaNTA's adapter read them. Reflecting on write keeps every reader and costs a copy |
| transfer paths | a path from `Γ_h` to Γ beside the corner at `z = 0` must stay in the upper half, or its foot be reflected |
| band | solved on the upper half under the same key already, from its own data |
| adaptivity | none on the symmetric edge beyond its own face jump, twice `q · n` |

## 4. What refuses

A machine whose coils, throats, plasma box, label points or profiles are not
their own image (a gravity or an `( R, z )` source read off a table that is not
even); an X-point; `[inverse]` with an asymmetric target; a mesh with no
`z = 0` attribute; a Device, until the boundary's batched routes carry the
third marker.

## 5. Stages

| | | acceptance |
|---|---|---|
| HM-0 | even modes alone, on the full mesh | the full run's answer to round-off; odd coefficients absent. Worth having alone: half the border's mode columns |
| HM-1 | the third marker, on a fixed-boundary Solov'ev half domain | `k+1` in both fields, and the full mesh's answer to round-off |
| HM-2 | the free-boundary mirror without a gauge, then the gauge, the labels and the split | the full mesh's `ψ` to round-off at every upper node |
| HM-3 | output, restart, `meq-convert`, the session and MaNTA's adapter | the full run's file, field by field |
| HM-4 | a key, off by default | the race's cases, one thread |

HM-1 is a contained change to `buildForms()`; HM-2 is not contained, since the
modes, rows and integrals each carry a factor of two that a wrong sign or a
missed site turns into a converged wrong answer. So no part is prototyped
inside a speed change.
