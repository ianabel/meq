The continuous pair :math:`\tilde\psi`, :math:`\tilde q`
=========================================================

Everything MEQ solves for is discontinuous across element faces. The flux
:math:`q_h` jumps there, the potential :math:`\psi_h` jumps there, and so do the
post-processed :math:`\psi^\star` and :math:`q^\star` (:doc:`postprocessing`).
That is the method working as intended, and it is harmless to the solve. It is
not harmless to anything that **follows a level set** or **differences the
geometry**, and MEQ's flux-surface extraction does both. For those readers MEQ
builds a second pair of fields from the solved ones: a potential
:math:`\tilde\psi` and a flux :math:`\tilde q` that are **continuous** across
every face, interpolated from the solution by moments. This page is what they
are, how they are built, how they are differentiated, and what reads them.

.. contents::
   :local:
   :depth: 1

Why a continuous pair
---------------------

Three readers need one.

**A root.** A flux-surface point is a root of :math:`\psi - c` along a ray, and
the magnetic axis is a root of :math:`q`. Where a root lies within the jump of a
face, each neighbouring element's polynomial has a root of its own, and the
method that reads the answer cannot say which is *the* root.

**A weight.** The surface averages are integrals of :math:`1/(R\,|q|)` along the
surface (:doc:`surface_geometry`), and :math:`\gradbar\tilde\psi` is not a
substitute: the normal component of a gradient jumps at a face, even of a
continuous potential. The weight needs a continuous *flux*.

**A difference.** A caller who differences the geometry at a relative step of
:math:`10^{-8}`, as a transport code's Jacobian does, divides every jump the
geometry makes by that step. A surface node whose ray root slides from one
element to its neighbour lands on the neighbour's polynomial and the geometry
*jumps*, by the discontinuous Galerkin jump. That is inside the discretisation's
accuracy and so invisible to every convergence test, and it is a factor
:math:`10^{8}` in a derivative. On the continuous pair the same crossing is
smooth: a central difference straddling one is off by the noise and not by a
multiple of the derivative. ``ExtractionContinuity`` asserts it, with
:math:`\psi^\star` and :math:`q^\star` as the control that shows the jump.

The pair is built from the post-processed fields, so it needs
``postProcess()`` first (the driver post-processes on every run).

What they are
-------------

Write :math:`k` for the degree of :math:`\psi_h` and :math:`q_h`. The inputs are

.. list-table::
   :widths: 22 78
   :header-rows: 1

   * - Field
     - Space
   * - :math:`\psi^\star`
     - :math:`L^2`, degree :math:`k+1` on each element, discontinuous
   * - :math:`q^\star`
     - :math:`[L^2]^2`, degree :math:`k+1`, discontinuous; in MEQ's sign, so
       :math:`\gradbar\psi \approx R\,q`
   * - :math:`\hat\psi`
     - the HDG trace, degree :math:`k` on each face and **single valued** — the
       one unknown of the solve that is defined on a face and not on a side of it

and the outputs are

.. list-table::
   :widths: 22 78
   :header-rows: 1

   * - Field
     - Space
   * - :math:`\tilde\psi`
     - :math:`H^1`, **degree** :math:`k+2` — continuous, with a gradient that
       is not
   * - :math:`\tilde q`
     - :math:`[H^1]^2`, **degree** :math:`k+1` — continuous

Both live on the solve's own mesh, triangles or quadrilaterals, and the
interpolant refuses any other element.

**Not a projection.** There is no global problem: no matrix couples two
elements, and nothing is solved on the mesh. Each degree of freedom of
:math:`\tilde\psi` or :math:`\tilde q` belongs to one **entity** — a vertex, an
edge or a cell — and is written by one small *moment* condition on that entity
alone, reading only what the entities before it in that order wrote. The map is
*unisolvent* and *reproduces polynomials of its degree*: if the solved field is
already a continuous polynomial of the output degree the pair returns it.
``ContinuousFieldConvergence`` asserts that, on triangles and on quadrilaterals.

The stages
----------

Write :math:`p` for the output's degree (:math:`k+2` for :math:`\tilde\psi`,
:math:`k+1` for :math:`\tilde q`).

**1. Vertices.** The value at a vertex :math:`v` is the mean, over the elements
:math:`K` meeting there, of the solved field's own value at :math:`v`:

.. math::

   \tilde\psi(v) = \frac{1}{|\mathcal E_v|}\sum_{K \in \mathcal E_v}
       \psi^\star|_K(v),
   \qquad
   \tilde q(v) = \frac{1}{|\mathcal E_v|}\sum_{K \in \mathcal E_v} q^\star|_K(v).

No side is chosen: the mean is the one value every neighbour can agree to.

**2. Edges.** An edge :math:`e` carries :math:`p - 1` degrees of freedom beyond
its two vertex values. They are fixed by matching moments against Legendre
polynomials :math:`P_m` of the edge's arc parameter, with the vertex values
already written:

.. math::

   \int_e \bigl(\tilde\psi - \hat\psi\bigr)\, P_m \,\mathrm ds = 0,
   \quad m = 0, \dots, k
   \qquad\text{(interior edges of }\tilde\psi\text{)}

.. math::

   \int_e \bigl(\tilde q_c - \tfrac12 ( q^\star_c|_{K^+} + q^\star_c|_{K^-} )\bigr)
       P_m\,\mathrm ds = 0,
   \quad m = 0, \dots, k - 1
   \qquad\text{(interior edges of component } c \text{ of } \tilde q\text{)}

On a **boundary** edge there is one side, so nothing is chosen: both fields take
the moments of the solved field's own trace there.

**The degree of** :math:`\tilde\psi` **is** :math:`k+2` **because of the first of
those lines.** An edge of a degree-:math:`p` space has :math:`p+1` dofs, two of
them vertices, and so :math:`p - 1` free ones; the trace :math:`\hat\psi` has
:math:`k+1` moments. Degree :math:`k+2` is the lowest at which the edge can carry
*all* of them, and then :math:`\tilde\psi`'s trace projects onto :math:`\hat\psi`
on every interior edge — the interpolant inherits the solve's own single-valued
unknown instead of averaging two sides' potentials. ``ContinuousFieldConvergence``
asserts the moments. On :math:`\Gamma_h` the trace unknown is a pinned zero
rather than the potential imposed, so :math:`\tilde\psi` takes
:math:`\psi^\star`'s own trace there like any boundary edge.

**3. Cells.** The remaining interior degrees of freedom, in number
:math:`\dim P_{p-3}` on a triangle and :math:`\dim Q_{p-2}` on a quadrilateral,
are fixed by the solved field's moments against that same space :math:`\Pi(K)`,
every boundary dof of the cell already written:

.. math::

   \int_K \bigl(\tilde u - u^\star\bigr)\,\varphi\;\mathrm dx = 0
   \quad \forall\,\varphi \in \Pi(K),
   \qquad u \in \{\psi, q_R, q_Z\}.

The measure in every moment is the *geometric* one, the isoparametric mapping's
Jacobian times the reference rule's weight, not an :math:`R`-weighted one: the
moments make the field continuous and recover its polynomial content, and carry
no physics. Every edge and cell system is solved in double precision, by Gaussian
elimination with pivoting, on a Gauss rule of order :math:`2p+2`; each is at most
:math:`(p-1)\times(p-1)`.

**Where this sits in the literature.** The construction is an *averaging*
quasi-interpolant with *moment* degrees of freedom. Its vertex stage, the mean
over the neighbouring elements of each one's value, is the averaging operator
that :cite:t:`Oswald1993` introduced for :math:`P_1` and that
:cite:t:`KarakashianPascal2003` use to map a discontinuous Galerkin field to a
continuous one; :cite:t:`ScottZhang1990` average to nodal values in the same
spirit, and :cite:t:`ErnGuermond2017` give the general quasi-interpolation
theory for spaces with continuity across faces. Its edge and cell stages fix
the remaining degrees of freedom by moments, as in the face moments of the HDG
projection of :cite:t:`CockburnGopalakrishnanSayas2010`. It is **not** a
reconstruction by local solve: no element or edge problem is solved for a
field. The local-solve reconstruction in this method is the post-processing of
:cite:t:`Stenberg1991` that produces :math:`\psi^\star` itself
(:doc:`postprocessing`); the pair here is an interpolation of
:math:`\psi^\star`, :math:`q^\star` and :math:`\hat\psi`, and does not replace it.

**What the stages are not.** :math:`\tilde\psi`'s gradient is still discontinuous
across a face, so the level set :math:`\{\tilde\psi = c\}` is one connected
curve that bends where it crosses one. The cubic Hermite interpolant the tracer
builds from tangents (:doc:`flux_surfaces`) is smooth and misses the bend; the
representation error that leaves falls with :math:`h` and sits inside the
accuracy MEQ owes, so it is left alone. And :math:`\tilde q` is *not*
:math:`\gradbar\tilde\psi/R`: the two are consistent only as :math:`\psi^\star`
and :math:`q^\star` are, weakly. Which of the two a reader asks for is therefore
part of what it computes (below).

What the two fields converge to
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:math:`\tilde\psi` keeps :math:`\psi^\star`'s order, :math:`k+2`, and
:math:`\tilde q` keeps :math:`q^\star`'s, and each is within a small factor of
its source's own error (``ContinuousFieldConvergence``, against Solov'ev's closed
form). The extracted geometry moves by less than its own discretisation error
when the pair replaces the discontinuous one.

How they are built: one map, kept
---------------------------------

Every coefficient of the construction belongs to the spaces and the mesh, none
to the solution: :math:`\tilde\psi` and :math:`\tilde q` are **linear** in
:math:`(\psi^\star, \hat\psi, q^\star)`. ``meq::ContinuousInterpolant`` does each
entity's quadrature and moment solve **once** per set of spaces and keeps the
result as three stages of small dense matrices, one block per entity,

.. math::

   \tilde u|_{\text{block}} = M_{\text{block}}\;
       \begin{pmatrix}\text{inputs}\\ \text{outputs an earlier stage wrote}\end{pmatrix},

for :math:`\tilde\psi` and for each component of :math:`\tilde q`; no two blocks
write the same entry. ``apply()`` is then three gathered matrix products per
field: it does no quadrature and builds no space. The solver keeps one
(``GradShafranovSolver::continuousInterpolant()``) and rebuilds it only when its
spaces or the mesh change. ``continuousPotential()`` and ``continuousFlux()``
apply it to the current post-processed fields on first use and keep the result
until the next solve; ``buildContinuousFields()`` is the same thing for a caller
with no solver, building a one-off interpolant.

**Routes.** All three give the same numbers.

* **Host, serial or threaded.** Each degree of freedom is written by one entity,
  stage by stage, and the vertex means are summed serially in element order, so
  the threaded build is the serial one **bit for bit**
  (``theThreadedBuildIsTheSerialOne``). The quadratures are done once, at
  construction, in the same loops.
* **Device.** The same loop as a kernel, one thread per block
  (``applyLinearBlocksOnDevice()``), compiled without fused multiply-add
  contraction so that it is the host's loop operation for operation. Under a
  ``Device`` the interpolant takes it by default (``Route::Automatic``), reads
  its inputs and writes its outputs there, and hands the result back to the
  host for the tracer, whose raw readers need it. The ``debug`` backend
  reproduces the host to the bit.
* **Explicit.** ``Route::Host`` and ``Route::Device`` force one for a test.

The solve's own pair
~~~~~~~~~~~~~~~~~~~~

A second interpolant, ``meq::StateInterpolant``, is the same construction on the
**solve's own unknown** instead of the post-processed fields: :math:`\tilde\psi_h`
in :math:`H^1` of degree :math:`k+1` from :math:`\psi_h`, the :math:`P_{k-1}`
moments of :math:`\hat\psi` on interior edges, :math:`\psi_h`'s own trace on
boundary ones and its cell moments; :math:`\tilde q_h` in :math:`[H^1]^2` of
degree :math:`k` from :math:`q_h`, which is minus the unknown's flux block
(``MixedSystemForm`` holds :math:`-q`). Its inputs are indices of the unknown
:math:`(q\,|\,\psi\,|\,\hat\psi)`, so it reads an iterate where it lies, on the
device under one. It exists for the *located axis* below: a functional of the
pair at a point is a functional of the unknown, and ``pullBack()`` is the
transpose of the map, walked over that functional's support only.

Their derivative
----------------

Because the map is linear and its coefficients depend on the spaces and not on
the state, **the derivative of the pair is the pair of the derivative**. For a
direction :math:`\delta x` in the state — the linearised solve's tangent, for
instance, which the q-driven loop takes for each knot of its :math:`gg'` spline
(:doc:`flux_surfaces`) —

.. math::

   (\delta\psi^\star, \delta q^\star, \delta\hat\psi)
       = \texttt{reconstructFields}(\delta x),
   \qquad
   \delta\tilde\psi = \mathcal I_\psi(\delta\psi^\star, \delta\hat\psi),\quad
   \delta\tilde q = \mathcal I_q(\delta q^\star).

The reconstruction is the element-local post-processing applied to the tangent
(it is linear), and the interpolant is the *same kept map*, applied once per
direction on the same spaces, with no new quadrature. Nothing about the
interpolant needs differentiating, because it has no dependence on the state to
differentiate. A direction given on the solve's own unknown skips the
reconstruction: ``StateInterpolant::apply()`` maps :math:`\delta x` straight to
:math:`(\delta\tilde\psi_h, \delta\tilde q_h)`.

A **point functional** is the same linear map read at one place:
``StateInterpolant::pointFunctional()`` returns the weights, on the pair's
degrees of freedom, of :math:`a\,\tilde\psi(x) + b\cdot\tilde q(x)` at a point
:math:`x` of an element, and ``pullBack()`` carries it onto the unknown. That is
how the located axis's constraint row is made (below). Both are checked against
a central difference of the constraint (``InnerSolveStall``).

What reads the pair
-------------------

**The flux-surface extraction.** The default of the tracer and of every run's
surfaces (``Potential::Continuous``,
:ref:`flux-surfaces-potential`): the ray roots are roots of
:math:`\tilde\psi - c`, and :math:`\tilde q` gives the tangent, the weight
:math:`1/(R|\tilde q|)` and the metric. ``Potential::Raw`` reads
:math:`\psi_h` with :math:`q_h` and ``Potential::PostProcessed`` reads
:math:`\psi^\star` with :math:`q^\star`, which is what a study of the field
error uses. An anisotropic run is refused, its :math:`q` not being the poloidal
field. The label
:math:`\Psi_N` is normalised by :math:`\tilde\psi` at the located axis where the
solve has no :math:`\psiax` of its own.

**The q-driven tangents.** ``SafetyFactorTangent`` and ``SafetyFactorShape``
(the exact Jacobian of the :math:`q`-driven solve) apply the kept interpolant to
the base state and to every tangent, then differentiate the extraction through
:math:`(\delta\tilde\psi, \delta\tilde q)` as above; the ray origin's motion is
the derivative of the axis root.

**The axis, optionally.** By default the located axis is a root of the solved
:math:`q_h`, which jumps; where the axis sits near a face each neighbour's
polynomial has a root and the constraint can close on either. With
``setContinuousAxis( true )`` it is the root of :math:`\tilde q_h + q_c` and
:math:`\psi_{ax} = \tilde\psi_h + \psi_c` there — one point, in the solve's
constraint row, in ``linearise()``, in the driver's axis check and in the
q-driven tangent's ray origin. **It is off by default** and a reactive,
diagnostic setting, not a performance key, since it changes the discrete problem:
on the cases measured the bordered Newton closes on the :math:`q_h` root where it
fails on this one (``CLAUDE_HDGGS.md`` in the repository is the record).

**The inverse band's boundary data.** A box mirror's open field lines are read off
a band solved as an inverse equilibrium (:doc:`output`). The band's four sides
are :math:`\tilde\psi` plus the conductors' flux where there are any, and its
gradient, both exact and evaluated in double precision from the degrees of
freedom at the point itself — not interpolated again — at points located once by
the mesh's point locator.

**What the band's** :math:`B` **reads.** The line's geometry is the band's, and
:math:`|B|` along it is a fit to the pair's :math:`\tilde q`, with the
conductors' field added back. :math:`\tilde q` is continuous across an element's
face and its slope is not, so :math:`|B|` read point by point has wells no deeper
than the mesh's error, and a bounce average along the line is refused by a second
well of any depth. The fit is a Chebyshev series along the line, through 128
Gauss points of it, at the one degree for all the lines at which their
coefficients meet the field's noise (:doc:`output`, *A mirror's open field
lines*). The throat ratios, the status bits, the normal part of :math:`dR/dV`
and :math:`dB/d\psi` are that fit's too. Read off the band's map instead,
:math:`B` carries the boundary data's round-off amplified by about :math:`N^2`
(the square of the band's expansion count), in single precision an error of
:math:`10^{-4}` to :math:`10^{-3}`.

**Not readers.** The ``.nc``'s :math:`\psi` and :math:`B` on the uniform grid are
:math:`\psi^\star` and its continued gradient (:doc:`output`), not the pair: a
grid node is sampled, not rooted or weighted.

See also
--------

:doc:`postprocessing` for :math:`\psi^\star` and :math:`q^\star`;
:doc:`flux_surfaces` for the tracer and the choice of potential;
:doc:`surface_geometry` for the averages the weight feeds; :doc:`output` for the
mirror's lines and the band; :doc:`formulation` for the spaces and the trace
:math:`\hat\psi`.
