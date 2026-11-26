The discretisation
==================

This page describes what the solver actually does: the equation it forms, the
spaces it forms it in, and the conventions those spaces carry. The parts you
cannot skip if you are extending MEQ are :ref:`the two sign conventions
<sign-conventions>`.

The equation
------------

MEQ solves the fixed-boundary Grad–Shafranov problem
:cite:p:`SanchezVizuetSolano2019`,

.. math::

   -\gradbar \cdot \left( \frac{1}{R} \gradbar \psi \right)
       = \frac{F(R, z, \psi)}{R} \quad \text{in } \Omega \subset \mathbb{R}^2,
   \qquad \psi = 0 \ \text{ on } \Gamma = \partial\Omega,

with

.. math::

   F(R, z, \psi) := \mu_0 R^2 \frac{\mathrm{d}p}{\mathrm{d}\psi}
                  + g \frac{\mathrm{d}g}{\mathrm{d}\psi}.

.. important::

   :math:`\gradbar := (\partial_r, \partial_z)` **acts formally like a vector
   of partial derivatives and is not the cylindrical gradient.** The
   distinction is the whole content of the :math:`1/R` and :math:`R` weights
   above. Writing the operator as a cylindrical divergence of a cylindrical
   gradient gives a different equation.

   The operator on the left is :math:`-\dstar`, the Grad–Shafranov operator.

:math:`p(\psi)` is the plasma pressure and :math:`g(\psi)/R` the toroidal field
function; both are user input, and it is their :math:`\psi`-dependence that
makes the problem semi-linear. Everything MEQ knows about the physics arrives
through :math:`F` and :math:`\partial F/\partial\psi` — see :doc:`sources`.

The first-order system
----------------------

Introduce the **flux**

.. math::

   q := \frac{1}{R}\gradbar\psi,

and the problem becomes a first-order system

.. math::

   q - \frac{1}{R}\gradbar\psi = 0, \qquad
   -\gradbar\cdot q = \frac{F}{R}, \qquad
   \psi = 0 \ \text{ on } \Gamma.

Introducing :math:`q` is not a numerical convenience. The physically
interesting output is the magnetic field, which is built from
:math:`\gradbar\psi`; discretising :math:`q` directly gives the derivative at
the *same* order as the potential rather than one order down. That is the whole
reason to prefer a mixed method for this equation.

The LDG-H method
----------------

On a triangulation :math:`\Th` of the domain, the hybridizable discontinuous
Galerkin method in LDG-H form :cite:p:`SanchezVizuetSolano2019,SanchezVizuet2020adaptive`
seeks :math:`(q_h, \psi_h, \hat\psi_h)` satisfying

.. math::

   (R\, q_h, v)_{\Th} + (\psi_h, \gradbar\cdot v)_{\Th}
       - \langle \hat\psi_h, v\cdot n \rangle_{\partial\Th} &= 0 \\
   (q_h, \gradbar w)_{\Th}
       - \langle \hat{q}_h\cdot n, w \rangle_{\partial\Th}
       &= \left( \frac{F}{R}, w \right)_{\Th} \\
   \langle \hat{q}_h\cdot n, \mu \rangle_{\partial\Th \setminus \Gamma_h} &= 0 \\
   \hat\psi_h &= \varphi_h \ \text{ on } \Gamma_h

for all test functions, with the **numerical flux**

.. math::

   \hat{q}_h\cdot n := q_h\cdot n + \tau\,(\psi_h - \hat\psi_h)
   \qquad \text{on } \partial\Th .

The third equation is the transmission condition: it says the normal numerical
flux is single valued across every interior face, and it is what couples the
elements to one another.

.. _formulation-spaces:

The spaces
----------

.. list-table::
   :header-rows: 1
   :widths: 14 20 26 40

   * - Space
     - Holds
     - MFEM
     - Notes
   * - :math:`V_h = [P_k(K)]^2`
     - the flux :math:`q_h`
     - ``L2_FECollection``, ``vdim 2``
     - Discontinuous, element by element.
   * - :math:`W_h = P_k(K)`
     - the potential :math:`\psi_h`
     - ``L2_FECollection``
     - Discontinuous.
   * - :math:`M_h = P_k(e)`
     - the trace :math:`\hat\psi_h`
     - ``DG_Interface_FECollection``
     - Lives on faces only. **This is the globally coupled unknown.**

All three are of the **same degree** :math:`k`. That is not an oversight or a
simplification: hybridization removes the inf-sup compatibility condition that
a classical mixed method would impose between the flux and potential spaces
:cite:p:`CockburnGopalakrishnanLazarov2009`, so equal order is admissible and
gives :math:`k+1` convergence in both :math:`\psi` and :math:`q`.

.. note::

   **The volume spaces use a closed nodal (Gauss–Lobatto) basis, and that is a
   convention rather than a requirement.** A nodal basis does not change the
   *space*: Lobatto and Legendre both span :math:`P_k(K)`, so the
   discretisation cannot see the choice, and nothing in the hybridization needs
   volume degrees of freedom to sit on faces — every coupling is a face
   *integral*, computed by quadrature against both bases. This was measured
   both ways and the answers agree to the last place.

   It is kept for alignment with the MFEM miniapp MEQ was ported from. **What
   it costs** is that a degree of freedom is a point value *on* the element
   boundary, where a discontinuous field is ambiguous — so reading
   :math:`W_h` by nodal interpolation at another mesh's node points is not
   well defined. :cpp:class:`meq::FieldTransfer` projects rather than
   interpolating, which is basis-agnostic and is what a non-nested transfer
   needs in any case.

Hybridization
-------------

The point of the method is that the flux and potential can be eliminated
**element by element**. Every element's contribution to the global system is
expressed in terms of the trace on its own faces, leaving one globally coupled
system in :math:`\hat\psi_h` alone, whose size is the number of face degrees of
freedom — independent of how many volume unknowns each element carries.

That elimination is a small dense solve per element, and it is where MEQ's
Newton iteration meets its most interesting structural question, because when
:math:`F` depends on :math:`\psi` the elimination can itself be nonlinear. That
is the subject of :ref:`nonlinear-ordering`, and it is the single largest
performance and robustness lever in the code.

.. _formulation-tau:

The stabilisation :math:`\tau`
------------------------------

:math:`\tau` is a constant, and its default is **1** — except beside a
mirror's box support, below. Both source papers set it there and note that
optimal order requires only :math:`\tau = O(1)`. It is configurable as
``[discretisation] Tau``. It is not dimensionless: the face term
:math:`\langle \tau(\psi_h - \hat\psi_h), w\rangle` has the units of
:math:`q\cdot n` with :math:`q = \bar\nabla\psi/R`, so :math:`\tau` is in
:math:`\mathrm{m}^{-2}`.

``[discretisation] TauScaling = "diffusion"`` scales it by the operator's
diffusion coefficient instead, floored at a radius :math:`R_f`,
:math:`\tau(x) = \tau_0/\max(R, R_f)` — which is :math:`\tau_0\,\nu(x)` with
:math:`\nu = 1/R` wherever :math:`R \ge R_f` — with ``Tau`` read as
:math:`\tau_0`, in :math:`\mathrm{m}^{-1}`, and ``TauFloorRadius`` as
:math:`R_f`, 0.1 m unless given (:cpp:class:`meq::DiffusionScaledStabilization`).
It depends on position and not on the solution, so it needs no derivative of
its own.

**Why the choice exists.** The element-local HDG problem has modes — the
degree-:math:`k` polynomials orthogonal to degree :math:`k-1` — whose whole
energy is the face term, so the lowest local eigenvalue is about
:math:`(k+1)\,\tau\,|\partial K|/|K|` while :math:`\tau h/\nu` is small. A
source whose reaction :math:`(1/R)\,\partial F/\partial\psi` is positive and
reaches that value makes the local solve singular, and the discrete problem
folds inside one element: a pressure ceiling that is an artefact of the
discretisation, and that rises with :math:`\tau` and under refinement. A
constant :math:`\tau` is weakest relative to the operator where :math:`\nu` is
largest, at small :math:`R`; scaling by :math:`\nu` makes the criterion read
:math:`\partial F/\partial\psi < (k+1)\,\tau_0\,|\partial K|/|K|` everywhere.
A larger :math:`\tau` costs the flux and the post-processed :math:`\psi^*` a
constant, not an order, while :math:`\tau h/\nu` stays small.

**Why the floor.** Unbounded, :math:`\tau_0/R` has no definite value at the
axis. On a face meeting :math:`R = 0` at a vertex, :math:`\int \tau_0/R` against
a shape function that does not vanish there diverges logarithmically, so what
is assembled depends on the face quadrature rule, and :math:`\tau h` there is a
constant that refinement never reduces: in the strip of elements touching the
axis the flux converges an order slower, which over the whole mesh is half an
order. And a quadrature point on a face lying on the axis is computed at
:math:`R` of order :math:`10^{-18}` rather than exactly zero, where
:math:`\tau_0/R` is so large that the residual cannot be evaluated to Newton's
stopping target. Floored, :math:`\tau \le \tau_0/R_f` everywhere and both go away:
what is left at the axis is what a constant :math:`\tau` has there, and
:math:`R_f` sets the size of the flux's error near the axis rather than its
order. :math:`R_f = 0` is refused for that reason. On a mesh that stays
farther than :math:`R_f` from the axis — every tokamak box — the floor never
binds. Both effects, and the choice of :math:`R_f`, were measured on MEQ's own
suite; check the flux's rate and Newton's history on your own axis-reaching
problem before relying on it.

**The default is constant, except on a mirror.** Every run keeps
:math:`\tau = 1`, which is what every tokamak rate in the suite is measured with,
unless ``[source] SupportShape = "box"``: a mirror defaults to
:math:`\tau = 3/\max(R, 0.1\,\mathrm{m})`, because its plasma sits where
:math:`\nu` is 3 to 10 and a constant :math:`\tau = 1` folds there far below the
pressure the posed problem allows (:ref:`configuration-mirror-support`). On a
tokamak the scaled form at the mirror's :math:`\tau_0` behaves as a constant
:math:`\tau` of the same size — a better :math:`\psi_h` for a worse flux and
:math:`\psi^*` — and a smaller :math:`\tau_0` is too weak where
:math:`R > 1\,\mathrm{m}`, so a tokamak is not given it. The ceiling, the
scaled stabilisation's reach on the rotating mirror, the sweep that chose the
mirror's two numbers and the cost on the analytic benchmarks are in
``MEASUREMENTS.md``; measure on your own problem before choosing.

**A stabilisation that follows the reaction.** Any fixed :math:`\tau_0` is a
guess at the pressure: the fold above arrives wherever the reaction
:math:`c = (1/R)\,\partial F/\partial\psi` reaches
:math:`(k+1)\,\tau\,|\partial K|/|K|`, and a case at a new pressure needs a
new sweep. ``[discretisation] TauFollowsReaction`` = :math:`\theta` keeps that
criterion with a margin instead,

.. math::

   \tau = \max\!\Bigl(\tau_b(x),\; T_K\Bigr), \qquad
   T_K = \theta\,\frac{|K|}{(k+1)\,|\partial K|}\,\bar c_K, \qquad
   \bar c_K = \frac{1}{|K|}\int_{K_p} c^+,

at every face point of element :math:`K`, with :math:`\tau_b` the
stabilisation above and :math:`K_p` the element's plasma part as the rule in
force classifies it: beside the exact cut rule, the part of a cut element
inside the plasma, on the level set the rule cuts; elsewhere the source's own
test at each quadrature point. The pieces, as MEQ computes them:

.. math::

   c = \frac{1}{R}\,\frac{\partial F}{\partial \psi}, \qquad
   c^+ = \max(c, 0), \qquad
   \beta_K = \theta\,\frac{|K|}{(k+1)\,|\partial K|},

with :math:`c` read at the iterate, :math:`|K|` the element's area and
:math:`|\partial K|` its perimeter, so that :math:`T_K = \beta_K \bar c_K`.
Under the conductor split, :math:`F` is read at the total flux,
:math:`\psi_h` plus the conductor flux's interpolant. A mean over the element
rather than a reading at the face point, so :math:`\tau` moves smoothly with
the solution as a label crosses the element. **The criterion it keeps** is the
element fold's:

.. math::

   \lambda_K = \frac{(k+1)}{|K|}\int_{\partial K} \tau\,ds, \qquad
   r_K = \frac{c_K}{\lambda_K},

with :math:`c_K` the largest :math:`c` over the element's quadrature points,
and an element with :math:`r_K \ge 1` is past it. **Its derivative**, which
Newton, the border columns and the tangents carry, is that of :math:`T_K` in
every unknown of the element:

.. math::

   \frac{\partial \tau}{\partial \psi_j} =
   \begin{cases}
     g_{K,j} = \dfrac{\partial T_K}{\partial \psi_j}
       & T_K > \tau_b, \\[1ex]
     0 & \text{otherwise},
   \end{cases}

with :math:`\psi_j` the element's potential unknowns, so the face term
:math:`\tau\,(\psi - \hat\psi)` adds to the element's rows and its faces'
the rank-one block :math:`\sum_f \int_f (\psi - \hat\psi)\,[\phi;\mu]
\otimes g_K`. On a cut element :math:`g_K` carries the cut rule's own motion
of the edge along each unknown. A tie, :math:`T_K = \tau_b` exactly, takes the
:math:`\tau_b` branch, with zero derivative. For a parameter :math:`p` that
moves :math:`F` — a label, the current scale, a midplane gauge knot — the
border column reads :math:`\partial T_K/\partial p` on the same branch, the
edge motion along the label that cuts an element included. :math:`\tau` then
depends on the solution, as Nguyen, Peraire and Cockburn's :math:`s(u, \hat u)`
does, and MEQ carries its derivative into every block and border column of the
Jacobian, so Newton is quadratic, and into the tangent of the reconstruction
:math:`\psi^*`, :math:`q^*`, which a :math:`q`-driven run differentiates.
Where the reaction is weak — the vacuum, the edge — it is :math:`\tau_b`
exactly. It does not lift a fold the posed problem has of its own. On the
faces of an element it gives :math:`(k+1)\int_{\partial K}\tau\,ds/|K| \ge
\theta\,\bar c_K`, so the element's ratio to the criterion is at most
:math:`(c_K/\bar c_K)/\theta`: below one wherever :math:`\theta` exceeds how
far :math:`c` peaks inside the element above its mean. The margin that solves
is set by the fold instead: on the GF1 benchmark it is above 6, measured on
the face-point law this replaces.
**Under a fixed** :math:`\tau` **a converged answer with an element past the
criterion is refused** (:doc:`running`); the following :math:`\tau` is not
checked. **It is the host's default**, at :math:`\theta = 10`, wherever the
file sets no ``Tau`` key: an empirical margin, above the fold on every case
measured, and not one the bound above derives, since nothing bounds how far
:math:`c` peaks inside an element. Under ``--device`` the default is the fixed
:math:`\tau`, because parts of its solve are still host loops there.
Measure the margin and the accuracy on your own problem before relying on
it; the figures are in ``MEASUREMENTS.md``.

.. warning::

   **MFEM will not give you a constant** :math:`\tau` **unless you ask.** The
   HDG diffusion integrator's built-in stabilisation is the LDG choice, scaled
   by the inverse local mesh size *and* by the diffusion coefficient — which is
   not what the papers use, and which was measured to cost **a full order in
   the flux**: :math:`q` converges at :math:`k` rather than :math:`k+1`, while
   :math:`\psi` still converges at :math:`k+1`.

   **A convergence study of** :math:`\psi` **alone would have passed it.** That
   is the argument for measuring both norms in every rate table, and it is why
   :cpp:class:`meq::ConstantStabilization` exists.

.. important::

   **A solution-dependent** :math:`\tau` **must carry its own derivative.**
   The following :math:`\tau` depends on :math:`\psi`, and omitting
   :math:`\partial\tau/\partial\psi` from the Jacobian gives "no wrong
   answer, only slow Newton convergence" — a failure that survives a passing
   regression suite. MEQ carries it (above) into every block, border column
   and tangent, and the suite checks the assembled Jacobian against a
   central difference of the residual. The diffusion scaling, by contrast,
   depends on position only and has no state derivative.

.. _sign-conventions:

The two sign conventions
------------------------

.. warning::

   **The assembled flux block holds** :math:`-q`, **not** :math:`q`.

MFEM's ``DarcyForm`` is built for :math:`u = -k\nabla p`, the opposite sign to
:math:`q = \gradbar\psi/R`, and the integrators that make the hybridization
consistent have that sign baked in and take no scaling argument — so there is
no way to flip it during assembly.

:cpp:func:`meq::GradShafranovSolver::flux` undoes it once, into a separate grid
function. The block vector inside the solver stays in the library's convention,
because a Newton residual assembled by the library expects it there.

The consequences, all of which have bitten:

* :cpp:func:`meq::GradShafranovSolver::flux` and
  :cpp:func:`meq::GradShafranovSolver::postProcessedFlux` return MEQ's
  :math:`+q`. :cpp:func:`meq::GradShafranovSolver::totalFlux` is in the
  library's convention, deliberately, because the constraint equation it is
  projected through is written that way.
* :cpp:func:`meq::poloidalField` and
  :cpp:func:`meq::GridSampler::samplePotentialWithFlux` want ``flux()``.
* :cpp:func:`meq::GradShafranovSolver::transferredDatum` internally wants the
  **raw** block. Feeding it ``flux()`` gives :math:`-\psi` where :math:`\psi`
  was wanted — the answer with its sign reversed, not a small bias.
* The potential right-hand side is assembled as :math:`-(F/R, w)` to match.

The second convention concerns :math:`\tau` itself:

.. warning::

   :math:`\tau` **carries the opposite sign to the published numerical flux.**

The papers print :math:`\hat q\cdot n := q\cdot n + \tau(\psi - \hat\psi)`.
Testing the system against itself with that sign gives

.. math::

   (R q, q) - \tau \|\psi - \hat\psi\|^2_{\partial\Th} = 0,

which is indefinite, so the element-local solves are not guaranteed invertible.
The stable sign is :math:`-\tau`, which is exactly what assembling in the
library's convention with a positive :math:`\tau` produces.

This is a well-posedness argument rather than an observed failure — both signs
converge at :math:`k+1` on the benchmark. It is the second sign slip in the
same pair of papers as the one below.

.. _formulation-soloviev-sign:

The papers disagree about the sign of the Solov'ev source
---------------------------------------------------------

Checked, resolved, and recorded here so that nobody rediscovers it.
:cite:t:`SanchezVizuetSolano2019` gives :math:`F = -((1-A)R^2 + A)`;
:cite:t:`SanchezVizuet2020adaptive` gives :math:`F = +((1-A)R^2 + A)`.

**The first is right**, and the second contradicts its own statement of the
equation. Applying :math:`\dstar` to the particular solution *both* papers
publish settles it analytically:

.. math::

   \dstar\!\left(\tfrac{1}{8} R^4\right) &= R^2 \\
   \dstar\!\left(\tfrac{A}{2} R^2 \ln R\right) &= A \\
   \dstar\!\left(-\tfrac{A}{8} R^4\right) &= -A R^2

so that, summing,

.. math::

   \dstar \psi_P = (1-A) R^2 + A

and since both papers define :math:`-\dstar\psi = F`, the source is
:math:`F = -((1-A)R^2 + A)`. The twelve homogeneous terms contribute nothing,
being :math:`\dstar`-harmonic.

MEQ does not take this on trust. The Solov'ev fixture recomputes
:math:`\dstar\psi` by central differences and the test suite asserts it against
the very :math:`F` the solver is fed, so the whole twelve-term transcription is
checked rather than believed.

.. warning::

   Take this as the standing caution about analytic benchmarks: **the published
   coefficients are not self-checking**, and a sign error here shows up as a
   solver that converges beautifully to the wrong equilibrium. See
   :ref:`testing-fixtures`.

Boundary conditions
-------------------

On the **fitted** path, :math:`\Gamma` is the mesh boundary and the trace
degrees of freedom there are essential: they carry the Dirichlet datum
directly, and ``[boundary] Type = "zero"`` sets it to zero.

On the **extension** path, :math:`\Gamma_h` is the boundary of a polygonal
subdomain strictly inside the plasma, and the datum :math:`\varphi_h` imposed
there is *transferred* from the true :math:`\Gamma` along paths. Two things come
off a face marked that way: the HDG stabilisation (:math:`\tau` is zero on
:math:`\Gamma_h`, and leaving it on loses one order at :math:`k = 1` and two at
:math:`k = 2`, measured) and the flux constraint. See :doc:`curved_boundary`.

.. note::

   **On the extension path** :cpp:func:`meq::GradShafranovSolver::trace` **is
   not** :math:`\hat\psi` **on** :math:`\Gamma_h`. Those trace degrees of
   freedom remain in the essential list at zero; the datum actually imposed is
   :math:`\varphi_h`, and it is never stored anywhere.
   :cpp:func:`meq::GradShafranovSolver::transferredDatum` rebuilds it on
   request, which is what the error estimator needs.

.. _formulation-symmetry:

Is the trace matrix symmetric?
------------------------------

On a fitted mesh, **yes**, to round-off, and negative definite besides — so
:math:`-A` is symmetric positive definite and every symmetric Krylov method and
a Cholesky factorisation would apply. The Newton Jacobian is the same, for
:math:`\partial F/\partial\psi` of either sign.

On the **extension path, no**, and that is not a defect — it is what the
transfer technique *is*.

The extension integrator's element matrix is an outer product of the normal
trace of one basis function against the *path lifting* of another: two
unrelated vectors, so the contribution is structurally unsymmetric, and it is
substantially larger than the mass term it sits beside. It goes straight into
the hybridization's per-element flux block, so it reaches both the local
factorisation and, through the Schur complement, the global trace matrix.

.. important::

   **The transfer technique costs self-adjointness.** The continuous
   Grad–Shafranov operator is self-adjoint; :math:`\dstar` with a *transferred*
   Dirichlet datum is not, because the datum on a face depends on the flux
   along a path leaving the element. That is a property of the method
   :cite:p:`CockburnSolano2012`, not of this implementation — and it means
   MEQ's headline configuration is genuinely non-symmetric, which is why an
   unsymmetric sparse LU is the right solver for it. See
   :doc:`linear_solvers`.

What survives on both paths is that the **symmetric part is negative
definite**, which is what gives a Krylov method a convergence bound and makes
preconditioning meaningful.

.. warning::

   **Measure the free–free block, not the assembled matrix.** Imposing
   essential boundary conditions zeroes rows without eliminating the matching
   columns, which makes even the fitted-path Jacobian look wildly unsymmetric
   when the whole matrix is examined. That is a boundary-condition artefact and
   says nothing about the operator.

   More generally: this is the place where measuring only the easy
   configuration was most misleading. Symmetry held to round-off on a fitted
   rectangle and failed outright on the geometry MEQ is actually for.
