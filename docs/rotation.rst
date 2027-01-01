Toroidal rotation
=================

A tokamak plasma rotating at sonic speed is not described by the ordinary
Grad–Shafranov equation, because **the density is no longer a flux function**.
Centrifugal force sweeps the heavy species to the outboard side, and an
electrostatic potential arises to stop that separating the charges.

MEQ solves the generalised equation of :cite:t:`Abel2013` (their eq. 136),
closed by their expressions for the poloidal density variation and for the
potential, for an arbitrary number of species in a local gauge.

.. code-block:: toml

   [source]
   Type = "rotating"
   ReferenceRadius = 1.0
   Omega = 4.0e5
   GGPrime = 0.8

   [[source.species]]
   Name = "D"
   Mass = 3.3435837768e-27
   Charge = 1.0
   Temperature = 1.0
   TemperatureScale = 1.602176634e-16
   DensityFile = "rotating-density.dat"
   DensityScale = 1.0e20

   [[source.species]]
   Name = "e"
   Mass = 9.1093837015e-31
   Charge = -1.0
   Temperature = 0.8
   TemperatureScale = 1.602176634e-16
   Neutralising = true

.. _rotation-equation:

The equation, in MEQ's convention
---------------------------------

MEQ solves :math:`-\gradbar\cdot\left(\gradbar\psi/R\right) = F/R`, so what
rotation changes is :math:`F`. Written out, with :math:`g \equiv rB_\phi` and
:math:`e` the elementary charge,

.. math::

   F(R, z, \psi) = \mu_0 R^2 \sum_s n_s
       \Big\{ T_s (\ln N_s)'
         + \big[ Z_s e \phi_0 - \tfrac{1}{2} m_s \omega^2 R^2 + T_s \big]
           (\ln T_s)' \Big\}
     + \mu_0 R^4 \omega \omega' \sum_s m_s n_s
     + g g',

closed pointwise by the poloidal density variation and by quasineutrality,

.. math::

   n_s(R, \psi) &= N_s(\psi)\,
       \exp\!\left[\frac{m_s \omega^2(\psi) R^2}{2 T_s(\psi)}
                   - \frac{Z_s e \phi_0}{T_s(\psi)}\right], \\
   0 &= \sum_s Z_s n_s(R, \psi) \qquad \text{which determines } \phi_0(R,\psi).

Here :math:`N_s`, :math:`T_s`, :math:`\omega` and :math:`g` are flux functions;
:math:`n_s` and :math:`\phi_0` are **not**, and that is the whole of what makes
this a different equation.

That is the form as the source paper writes it, in *its* gauge. MEQ fixes the
gauge differently, which replaces :math:`R^2` in the exponent by
:math:`R^2 - r_{\text{ref}}^2` and gives each :math:`N_s` a physical meaning —
see :ref:`the next section <rotation-changes>` for the form MEQ evaluates and
`The gauge`_ for why.

.. _rotation-changes:

.. note::

   **The brace collapses, and that is the form MEQ implements.** Differentiating
   :math:`p = \sum_s n_s T_s` at fixed :math:`R`, the
   :math:`\partial\phi_0/\partial\psi` terms collect into
   :math:`-e\,(\partial\phi_0/\partial\psi)\sum_s Z_s n_s`, which vanishes
   *identically* by quasineutrality. What is left is

   .. math::

      F(R, z, \psi) = \mu_0 R^2
          \left.\frac{\partial p}{\partial\psi}\right|_r + g g',
      \qquad p(R, \psi) = \sum_s n_s(R, \psi)\, T_s(\psi),

   which is :cpp:class:`meq::MHDSource`'s shape with an :math:`R`-dependent
   :math:`p`. MEQ codes :math:`p` and differentiates it, rather than coding the
   brace term by term: there are fewer places to drop a factor, and the brace
   then becomes a *check* on the derivative rather than the thing being checked.

Two independent confirmations, both worth repeating before anything new rests on
this form. It is :cite:t:`Abel2013`'s own force balance projected on
:math:`\nabla\psi`; and at :math:`\omega \to 0` it gives
:math:`F \to \mu_0 R^2 \sum_s p_s' + gg'`, which is that paper's low-Mach
result and is the ordinary Grad–Shafranov source MEQ already solves.

Conventions, and where they differ from the source paper
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Every one of these has to be right for the equation above to be the equation in
the paper, and none of them is visible in a convergence rate.

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * -
     -
   * - **Units**
     - :cite:t:`Abel2013` is Gaussian — :math:`4\pi` where MEQ has
       :math:`\mu_0`, and a :math:`c` MEQ does not carry. Their :math:`I` is
       MEQ's :math:`g`.
   * - **The sign**
     - Their current expression makes :math:`\Delta^\star\psi` *negative* in
       the brace, so :math:`F = -\Delta^\star\psi` is **positive** — matching
       :cpp:class:`meq::MHDSource`'s :math:`F = \mu_0 R^2 p' + gg'`.
   * - :math:`2\pi` **in** :math:`\psi`
     - :math:`\psi` is poloidal flux **per radian**, in Wb/rad. That is what
       MEQ's :math:`gg'` already assumes and what EQDSK tabulates as ``FF'``.
       There is no :math:`2\pi` to insert.
   * - :math:`\Delta^\star`
     - :math:`\partial_{rr} - R^{-1}\partial_r + \partial_{zz}`, on which the
       source paper, :cite:t:`LiZhu2021` and MEQ all agree.

What changes, and what does not
-------------------------------

Exactly one thing changes: the pressure. Each species' density acquires a
poloidal variation,

.. math::

   n_s(R, \psi) = n_{s0}(\psi)\,
       \exp\!\left[\frac{m_s \omega^2 (R^2 - r_{\text{ref}}^2)}{2 T_s}
                   - \frac{Z_s e \phi_0}{T_s}\right],

with :math:`\phi_0` determined by quasineutrality :math:`\sum_s Z_s n_s = 0`.
Everything else about MEQ — the operator, the discretisation, :math:`\tau`, the
hybridization, the estimator, the adaptive loop, the curved boundary — is
untouched; a mirror's box support, not the rotation, is what changes
:math:`\tau`'s default (:ref:`rotation-mirror`).

.. note::

   **The equation collapses to** :math:`F = \mu_0 R^2\,
   \partial p/\partial\psi|_r + gg'` **with** :math:`p = \sum_s n_s T_s`,
   because the :math:`\partial\phi_0/\partial\psi` terms cancel identically
   against quasineutrality. So the residual needs :math:`\phi_0` and never its
   derivative; only the **Jacobian** does.

With :math:`\omega = 0` the source reduces to :cpp:class:`meq::MHDSource`'s
equation exactly, and MEQ checks that it does — both pointwise against the
static source and end to end through the solver, where it reproduces the static
benchmark's errors to every printed digit.

.. _rotation-gauge:

The gauge
---------

:math:`\phi_0` is determined by quasineutrality only up to an additive function
of :math:`\psi`. :cite:t:`Abel2013` resolve this with a flux-surface average,
which MEQ deliberately does not have; MEQ instead pins

.. math::

   \phi_0(r_{\text{ref}}, \psi) = 0

on the curve :math:`R = \texttt{ReferenceRadius}`, a constant radius rather than
the magnetic axis and not a flux-surface quantity at all.

.. important::

   **The consequence is the useful part**: each ``Density`` is then the
   *physical* density of that species on :math:`R = r_{\text{ref}}` — a number a
   user can state and another code can be checked against.

   **The consequence is also the trap**: two sets of densities differing by the
   gauge factor :math:`\exp(Z_s e\,\delta/T_s)` describe *exactly the same
   plasma*. So "our density disagrees with yours" is a statement about
   ``ReferenceRadius`` until proved otherwise, and two codes must agree on it
   before their profiles can be compared at all.

The midplane gauge
~~~~~~~~~~~~~~~~~~

A mirror takes the other local gauge, ``[source] Gauge = "midplane"``, its
default beside ``SupportShape = "box"`` unless the file gives a
``ReferenceRadius``:

.. math::

   \phi_0(R_0(\psi), \psi) = 0,

with :math:`R_0(\psi)` the radius at which the surface :math:`\psi` crosses the
midplane :math:`z = 0`. Each ``Density`` is then the physical density **where its
surface crosses the midplane**.

**Why a mirror needs it.** The fixed-radius gauge carries every surface's
densities to one radius through
:math:`\exp\bigl(m_s\omega^2(r_{\text{ref}}^2 - R_0^2)/2T_s\bigr)`, an exponent
*linear in the species mass*. On a mirror at Mach 6 that factor spans hundreds of
decades for carbon, past a double's :math:`e^{709.8}`, so a three-species mirror
at its operating point cannot be written down in the fixed-radius gauge at all.
And a fixed radius need not cut every surface: a surface it misses is
re-referenced at a radius it never reaches. Short of the overflow the spread
still costs Newton: GF1's carbon re-posed at 0.12, 0.2 and 0.3 m spans 24, 37
and 64 decades, and Newton is quadratic, stalls near 1e-6, and fails
(``MEASUREMENTS.md`` M-SESSION-11). Under the midplane gauge the factor is one
on every surface by construction, and each ``Density`` table spans only the
physical density range.

**Why it is a mirror's only.** It is one condition per surface only where
:math:`\psi` is monotone along :math:`z = 0`. A tokamak's midplane crosses every
surface twice, inboard and outboard of the magnetic axis, so the parse refuses
``Gauge = "midplane"`` without ``SupportShape = "box"``, and the solver checks
the monotonicity itself rather than assuming it.

**What it costs.** :math:`R_0(\psi)` is a functional of the solution, so the
source is no longer a pointwise function of :math:`(R, z, \psi)` alone. MEQ makes
it one again by making :math:`R_0` at 32 uniform knots in :math:`\Psi` unknowns
of the bordered Newton, beside :math:`\psi_{\text{ax}}`, :math:`\psi_{\text{bnd}}`
and the exterior modes. Each knot carries one equation, that the flux along the
midplane at :math:`R_0` be its surface's — the flux along the midplane is
:math:`q` integrated rather than :math:`\psi_h` read pointwise, since
:math:`\psi_h` is discontinuous between elements — and the source's table at
every residual is the :math:`C^2` cubic spline of :math:`R_0^2/2` through the
knots. The Jacobian is then the whole one and Newton is **quadratic**, in about
the fixed-radius gauge's three steps; each knot costs one more backsolve per step
against the same factorisation, so a step costs about one and a half fixed-radius
steps. The knots start on the starting iterate's own crossings — the vacuum's on
a cold start, the previous cycle's answer on an adaptive one — where the solver
also checks the monotonicity, and checks it again on the answer: a solve may not
converge on crossings its own field could not give.

The knot count is a library setting,
:cpp:func:`meq::GradShafranovSolver::setMidplaneGaugeKnots`, and not a key: the
interpolant between the knots is part of the discrete problem, so the count moves
the answer, by an amount that was measured well under the discretisation error
on the test suite's meshes. Measure it against your own mesh's error before
relying on a finer one. Freezing a table tabulated once per iteration instead —
which MEQ did — leaves the table's pull by the field out of the Jacobian and
makes Newton linear, slower by a factor that grows with the pressure; and
starting the knots from the same densities solved first on the vacuum's
crossing saves at most one step and costs more than it saves.

**And it changes what "flat at a label" means.** The design order needs
:math:`F` to vanish at both labels: a jump there costs the order (and, off the
exact cut rule, the Jacobian's edge term). Under the midplane gauge a ``Density``
flat at a label still carries :math:`-m_s\omega^2 R_0 R_0'/T_s` in its
:math:`\psi`-derivative at fixed :math:`R` wherever :math:`\omega` does not
vanish there, so :math:`F` vanishes at a label only where the densities
themselves, or the rotation, fall away there — or where the tables are
transferred from a fixed-radius statement of the same plasma, as the test
suite's mirror cases are. A transport code's band tables do neither: the band
is the whole plasma, its boundary values are not zero
(:ref:`configuration-band-edge`), and :math:`F` jumps at the labels. The exact
cut rule integrates the jump; what it costs is accuracy at the labels on a
uniform mesh, which a mesh finer there buys back.

``examples/mirror-three-species.toml`` is the worked example: electrons,
deuterons and carbon at Mach 6 on the mirror of :ref:`rotation-mirror`, with
densities that fall to a millionth of their peak at the labels. At ``k = 2``
and ``PlasmaSize`` 0.035 its labels are within 3e-7 of a refined reference,
the cheapest setting within 5e-7 (``MEASUREMENTS.md`` M-498).

.. code-block:: sh

   ../../install/double/bin/meq-run ../../source/examples/mirror-three-species.toml

The vacuum-midplane gauge
~~~~~~~~~~~~~~~~~~~~~~~~~

``[source] Gauge = "vacuum-midplane"`` pins the potential on a **fixed** curve
instead,

.. math::

   \phi_0(R_g(\Psi), \Psi) = 0, \qquad R_g = R_{0,\text{vac}},

where :math:`R_{0,\text{vac}}(\Psi)` is the radius at which the *vacuum's*
surface of normalised flux :math:`\Psi` crosses :math:`z = 0` — the conductors'
own field, normalised by its own flux at the two label points, so that the
curve passes through both. Each ``Density`` is then the density **where the
vacuum's surface crossed the midplane**.

**Why it is a gauge at all.** A gauge pin does not have to lie on the surface
it labels: quasineutrality fixes :math:`\phi_0(R, \psi)` pointwise, at any
:math:`(R, \psi)`, which is also why ``ReferenceRadius`` is a gauge on a mirror
whose surfaces never reach it. Any curve known before the solve is one.

**What it buys.** The curve is fixed, so the source is again a pointwise
function of :math:`(R, z, \psi)` and the Newton Jacobian is exact, border
columns included: Newton is **quadratic**, with no knots to carry. And it keeps
what the midplane gauge is for. The
transfer from a ``Density`` to the density where the *solved* surface crosses
:math:`z = 0` is
:math:`\exp\bigl(m_s\omega^2(R_{0,\text{vac}}^2 - R_0^2)/2T_s\bigr)` with
:math:`\phi_0` aside — an exponent set by how far the plasma moves its own
surfaces, not by the machine's span of radii.

**What it costs.** The tables are stated at the vacuum's crossing, which is not
where the solved surface crosses, so the same tables pose a slightly different
plasma in the two midplane gauges. The ``.nc`` carries every rotating mirror's
densities at its solved crossing (:ref:`the true midplane <output-midplane>`),
and those columns, written as ``DensityFile`` tables, pose the same plasma in
``Gauge = "midplane"``.

**What it needs.** The vacuum is read as the subtracted conductors' own field
:math:`\psi_c`, which is known before the solve only when ``[conductors]``
subtracts them and :math:`\Gamma`'s data is zero, so the gauge is refused
otherwise. With the coils meshed the vacuum would be a solve of its own, and a
curve read off anything else — the starting guess, a previous answer — would
make what each ``Density`` means depend on it. For the same reason there is no
key for a curve of the user's own.

**And** :math:`F` **at the labels is known before the solve.** A jump of
:math:`F` at a label, across a contour that cuts elements, costs the order:
:math:`\psi_h` at :math:`\min(k+1, j+1.5)`, :math:`j = 0` for a jump. On the
exact cut rule, the box's default (``[discretisation] CutRule``), that is the
whole cost: the residual integrates the jump and the Jacobian carries the
label's edge term, so Newton stays quadratic. With ``CutRule = false``, as a
rotating box runs under ``--device``, the Jacobian misses that edge term. On
the vacuum's curve a ``Density`` flat at a label still carries
:math:`-n_s m_s\omega^2 R_g R_g'/T_s` in its :math:`\psi`-derivative wherever
:math:`\omega` does not vanish there; but the curve is known in advance, so
:math:`F` at the labels is too, and with the cut rule off a run whose
:math:`F` at a label exceeds a millionth of its peak, at any radius that
label's surface can reach, is refused before it solves, exit code 1, naming
the label and the cut rule. Under the midplane gauge :math:`R_0'` at a label is
the answer's, and the vacuum's is not close enough to it to read :math:`F` there
in advance — a profile set whose :math:`F` vanishes at the labels on its own
solved crossings need not on the vacuum's — so the run reads it on the answer
and warns above the same millionth.

.. code-block:: toml

   [source]
   Gauge = "vacuum-midplane"
   # no ReferenceRadius; [conductors] Model = "filament" or "subtracted"

Species
-------

Between two and :cpp:var:`meq::maxSpecies` of them, and the two-species minimum
is not arbitrary: quasineutrality is what determines :math:`\phi_0`, and it
needs charges of both signs.

.. warning::

   **Charge is** :math:`Z_s` — **signed and dimensionless.** Not coulombs.
   :math:`+1` for a proton, :math:`-1` for an electron, :math:`+6` for stripped
   carbon.

   **Temperature is in JOULES.** Not eV, not keV. There is no hidden conversion
   anywhere in MEQ. ``TemperatureScale`` is how a file stays readable — write
   ``1.0`` keV with the conversion in the scale, rather than a raw number with a
   comment.

**Exactly one species must set** ``Neutralising = true``, and it must not carry
a density of its own. Fixing the gauge removes one function's worth of freedom
from the set of densities, so for :math:`n` species there are :math:`n-1`
independent ones. The marked species' density is derived as
:math:`-(1/Z_s)\sum_{\text{others}} Z_{s'} n_{s'0}`, **exact at every derivative
level** rather than differenced. Asking an author for two profiles that happen
to balance is asking for two that do not.

The upper limit is a fixed cap rather than a vector so that the per-quadrature-
point work allocates nothing and needs no mutable scratch — which a source
evaluated from a threaded assembly must not have.

Closing the potential
---------------------

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - ``Closure``
     - 
   * - ``ClosedForm``
     - **Two species need no root find at all.** After taking logarithms the
       quasineutrality condition is linear in :math:`\phi_0`, giving a single
       exponent that both species share, exact with the electron mass kept.
   * - ``RootFind``
     - Three or more: a safeguarded scalar Newton on the quasineutrality
       condition, with :math:`\phi_0`'s two :math:`\psi`-derivatives obtained by
       implicit differentiation rather than by differencing.
   * - ``Automatic``
     - The default: closed form at two species, root find above.

The two agree to round-off at two species, which is what makes ``RootFind``
usable as a cross-check rather than merely as a fallback.

At two species the condition is linear in :math:`\phi_0` after taking
logarithms, and both species end up sharing one exponent:

.. math::

   e\phi_0 = \frac{\omega^2 (R^2 - r_{\text{ref}}^2)}{2}\,
             \frac{m_1 T_2 - m_2 T_1}{Z_1 T_2 - Z_2 T_1},
   \qquad
   C = \omega^2\,\frac{Z_1 m_2 - Z_2 m_1}{Z_1 T_2 - Z_2 T_1}.

The numerator is a mass-weighted temperature difference, so two species with
equal :math:`m/T` leave nothing for the field to separate and :math:`\phi_0`
vanishes identically. MEQ keeps :math:`m_e/T_e` rather than dropping it: it costs
one term and removes a question.

Above two species the condition is transcendental and is solved at each
evaluation point. **It is as well behaved as such a thing gets**, and that is a
property of the equation rather than of the solver:

.. math::

   \frac{\partial}{\partial\phi_0}\sum_s Z_s n_s
       = -e \sum_s \frac{Z_s^2}{T_s} n_s \;<\; 0
   \qquad\text{strictly,}

because every term carries :math:`Z_s^2`. With at least one charge of each sign
the left-hand side runs monotonically from :math:`+\infty` to :math:`-\infty`,
so the root **exists, is unique, and can be bracketed** — a safeguarded Newton
cannot fail on it. The bracket comes from the two-species formula above, which is
exact at :math:`n = 2` and close when the impurity fraction is small.

.. warning::

   :math:`\phi_0`'s :math:`\psi`-derivatives, which the Jacobian needs, are
   obtained by **implicit differentiation** of the quasineutrality condition and
   never by differencing the root find. Differencing an inner solve from outside
   gives a derivative whose accuracy is the inner tolerance, and Newton then
   degrades from quadratic to linear with no wrong answer and no failing test.

   For the same reason MEQ does **not** cache :math:`\phi_0` across Newton steps,
   although the previous iterate at the same quadrature point would be a good
   guess: anything that makes an evaluation depend on history stops it being a
   function of its arguments, and an assembled Jacobian is then differentiating
   something that is not one.

The cost in derivatives
-----------------------

This is the one structural change rotation forced on the rest of MEQ. A
rotating :math:`F` is *already* :math:`\partial p/\partial\psi` of something
built from flux functions, so the Jacobian spends a **second** derivative of
every input — where :cpp:class:`meq::MHDSource` stores the products :math:`p'`
and :math:`gg'` and needs only one. :cpp:func:`meq::Profile::doublePrime` exists
for this, and no reparametrisation avoids it. See :doc:`profiles`, including the
caveat that a tabulated profile's second derivative jumps at every knot.

.. _rotation-errata:

Three published errors, all of which converge
---------------------------------------------

Recorded because each is exactly the kind that produces a beautiful convergence
table for the wrong equation.

**A Mach number that is really its square.** :cite:t:`LiZhu2021` write
:math:`M_0^2` in their solutions where their prose defines :math:`M_0` as a
group without a square root. The group is an energy ratio, so it *is* a Mach
number squared. MEQ's fixture names its member accordingly and cites the
exponent rather than the symbol.

**Two reversed signs in a derivative.** The same paper's expression for
:math:`\partial p/\partial\psi` carries the wrong sign on both the
:math:`\mathrm{d}\Omega/\mathrm{d}\psi` and the
:math:`\mathrm{d}T/\mathrm{d}\psi` corrections, relative to differentiating its
own definition of :math:`p`. Found independently three times — by
transcription, by an unrelated numerical check, and by MEQ's own derivation
agreeing with the corrected form.

.. important::

   **Neither of that paper's own benchmarks can see it**, because both have
   constant temperature and constant rotation, so the offending terms are
   identically zero. That is the general shape of the hazard here: a benchmark
   that does not exercise a term cannot validate it.

   The same gap is why **no published rotating benchmark exercises the term
   MEQ's Jacobian is most at risk in** — the derivative of the shared density
   exponent with respect to :math:`\psi`. Every exact rotating solution holds
   that exponent constant, because holding it constant is what makes the
   equation solvable in closed form. Only MEQ's own finite-difference sweep
   touches it.

**A citation that is wrong nearly everywhere.** :cite:t:`MaschkePerrin1980` is
a second exact rotating benchmark, and almost every citation of the result names
a different, later paper by the same authors. It is section 4 of the 1980 paper
— temperature a surface quantity — that is the isothermal closure MEQ solves;
that paper's section 3 is a genuine polytrope and is a *different* equation.

That section 4 constrains only the *ratio* of the rotation frequency squared to
the temperature, leaving both free functions of :math:`\psi`. It is therefore
the exact solution MEQ measures :cpp:class:`meq::RotatingSource` against with
**every profile varying** — two temperatures, two densities and the rotation —
whose variations have to cancel to a source independent of :math:`\psi`. Its
equilibrium equation is otherwise the same one :cite:t:`LiZhu2021` solve, so it
is a second test of the source rather than of the discretisation.

.. warning::

   **Rotating-equilibrium papers use at least three different closures that look
   alike on the page**: isothermal on a flux surface, adiabatic/polytropic, and
   variants with the density as a flux function. Check any borrowed closed form
   against the operator by finite differences before trusting it. MEQ's fixtures
   all do.

Normalised flux
---------------

:cpp:class:`meq::NormalisedRotatingSource` puts the profiles in normalised flux,
where :math:`\psiax` becomes an unknown and the bordered Newton of
:doc:`normalised_flux` closes it. ``examples/rotating-normalised.toml`` is the
worked example, and it is the same plasma as ``examples/rotating-rectangle.toml``
re-expressed — which is a good way to see what the two formulations do and do
not have in common.

.. _rotation-mirror:

A magnetic mirror
-----------------

``examples/mirror-rotating.toml`` solves a rotating mirror free boundary from a
file:

.. code-block:: sh

   ../../install/double/bin/meq-run ../../source/examples/mirror-rotating.toml

It is ``geq``'s machine and ``geq``'s problem — two coil packs carried as twenty
point filaments, electrons and deuterons in rigid rotation — which the test
suite also poses through the library and compares with the binary's answer
degree of freedom for degree of freedom, at its own coarser resolution.

**The file's resolution is the cheapest that puts both labels within 5e-7 of
a refined reference**: ``k = 2`` at ``PlasmaSize`` 0.02, within 3e-7, in about
forty seconds on four threads (``MEASUREMENTS.md`` M-498); at 0.1, where the
test suite runs it, they are 2e-5 and 6e-4 off, a resolution not yet in the
asymptotic range (M-494). ``[adaptivity]`` does not get there cheaper: its
estimator refines the current peak at the midplane, while ``ψ_inner`` is
read at the electrode, which it reaches only after seven cycles (M-497).

Nothing in the rotating source changes for a mirror. What changes is how the
free-boundary problem is posed, since every free-boundary default — a magnetic
axis to locate, a support bounded by one flux surface, a gauge at one radius —
was written for a tokamak.

.. _rotation-mirror-exterior:

The standing assumption
~~~~~~~~~~~~~~~~~~~~~~~

A mirror is posed on the same exterior as a tokamak: :math:`\Gamma` is a
semicircle centred on the axis, ``[boundary.exterior]``, and everything beyond
it is the sum of current-free Gegenbauer modes decaying as :math:`\rho^{1-n}`.
That map is exact only where the exterior carries no toroidal current, so MEQ
assumes

.. important::

   :math:`\Gamma` **is large enough, and the plasma confined well enough, that
   the plasma's toroidal current is negligible on and beyond** :math:`\Gamma`.

It is **not** the assumption that there is no plasma outside :math:`\Gamma` —
only that whatever is there does not move the field. It is a modelling choice,
and the right one for a well-confined centrifugal mirror: the plasma ends inside
the machine, so a :math:`\Gamma` placed outside the machine has no plasma current
beyond it **at any Mach number**. That was measured on the example's machine at
low and high Mach alike. Lower Mach costs exterior modes, and not many; it never
costs admissibility. The flux tube's flaring into the expander does not reach
:math:`\Gamma` either, because the support's axial cutoff (below) ends the
current at the throat.

**What decides** :math:`\rho_\Gamma` **is the copper, not the plasma.** A
mirror's coil packs sit at radii the plasma's own throat reaches, so no
semicircle passes between them and the plasma: the packs are inside
:math:`\Gamma`, meshed or subtracted (``[conductors]``), and the mode count is
set by their field's tail on :math:`\Gamma`, which falls as
:math:`(r_{\mathrm{coil}}/\rho_\Gamma)^n`. The example puts :math:`\Gamma` at
3 m, clear of copper reaching 2.18 m, with 32 modes, on the plateau of a sweep
of both. Area outside the machine is vacuum where the field is smooth, and the
adaptive loop coarsens it unprompted.

**And the run checks the assumption rather than taking it.** The Mach number is
a property of the configuration while the current on :math:`\Gamma` is a
property of the answer, so every free-boundary mirror run evaluates its source
on the exterior expansion's flux and reports the fraction of
:math:`\int |F|/R` its answer would put beyond :math:`\Gamma` (``source outside
Gamma`` on the console, ``source_outside_gamma_fraction`` in the ``.nc``),
counting only the part of the exterior support connected to :math:`\Gamma`, and
warns when that is above :math:`10^{-4}`. On the example the fraction is
exactly zero. The cure for a warning is a larger ``Radius``.

The two labels
~~~~~~~~~~~~~~

**A mirror has no magnetic axis.** Its plasma is an annulus between two
prescribed flux surfaces, so both labels are read at points:
:math:`\psi_{\mathrm{inner}}` at the limiting electrode,
``[boundary.electrode] R, Z``, and :math:`\psi_{\mathrm{bnd}}` at
``[boundary.limiter] R, Z``, the outer one. Both float with the solve, as
``geq``'s do, and neither has a starting value to give: the machine's geometry
sets them, and each starts at the starting state's flux at its point — the
vacuum's here — so ``[source] PsiAxis`` is refused beside the box. The inner
label is the *smaller* flux, so the span
:math:`\psi_{\mathrm{inner}} - \psi_{\mathrm{bnd}}` is **negative**, and
nothing needs saying about that: :math:`\Psi` is written in the span.
The inner label is not located: it is
``AxisConstraint::PrescribedPoint`` (:doc:`normalised_flux`), the same exact
border row the outer label's point gives :math:`\psi_{\mathrm{bnd}}`, so
nothing is searched for and nothing is differenced, and the magnetic-axis
check is not asked of it.

**The profiles are in** :math:`\Psi`, **which is** :math:`1 - \psi_N` in
``geq``'s convention: :math:`\Psi = 1` at the inner label and 0 at the outer.
A table carried over from a code that labels the other way round has to have
its abscissa reversed and its slopes negated. :math:`\Psi = 1` is an edge of
the support as well as :math:`\Psi = 0`, so the source :math:`F` keeps the
design order only where it vanishes at **both** labels, as the example's does,
its slopes falling as :math:`(1 - \Psi)^2` and :math:`\Psi^3` at the two; a
jump at either costs the order and nothing else on the exact cut rule
(:ref:`configuration-band-edge` and the vacuum-midplane gauge below).

``GGPrime = 0``: a mirror has no toroidal field, and that is also what lets the
plasma's flux reach :math:`R = 0` without an infinite current density there
(:ref:`running-refusals`).

The support: a box in :math:`(\Psi, z)`
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``[source] SupportShape = "box"`` makes the support

.. math::

   0 < \Psi \le 1 \qquad\text{and}\qquad |z| \le z_{\mathrm{edge}},

with :math:`z_{\mathrm{edge}}` the key ``AxialEdge``. A tokamak's support is
:math:`\Psi > 0` alone, because there :math:`\psiax` is the extremum of
:math:`\psi` and :math:`\Psi \le 1` holds by itself; a mirror needs the two
further bounds.

**Radially**, the inner label is not an extremum, so :math:`\Psi > 0` alone
would admit everything inside the inner surface, down to :math:`R = 0`. The
profiles hold their end values outside their tables, so the source there would
not vanish: it would sit at its inner-edge value all the way to the axis.

**Axially**, beyond the throat the flux tube flares into the expander, the
centrifugal potential stops confining, and the density is best taken as zero in
this model. Flux is not a function of :math:`z` along a tube, so the same
:math:`\Psi` recurs in the expander, and no flux-based mask can exclude it. The
cutoff :math:`|z| \le z_{\mathrm{edge}}` is **prescribed**, at or near the
throat, and it is a modelling approximation: where current still flows there it
is a jump in :math:`F`. So the run reports the current density it cuts through
beside the peak (``axial cutoff`` on the console, ``axial_cutoff_relative`` in
the ``.nc``), and ``[mesh.generate] AlignPlasma`` meshes the cutoff as element
faces, since a jump across a line that cuts elements costs the order: each end
the plane :math:`|z| = z_{\mathrm{edge}}` from the axis to the mesh's arc,
which the field crosses within about 0.1° of its normal where the plasma does
on the shipped mirrors. It also prints
:math:`\mu_0 a |j_\phi| / B` on the cutoff's faces, with
:math:`a = |B|/|\nabla B|`: the plasma current there against the field's own
scale. The box's edges end on the cutoff as if :math:`\nabla \times B
\approx 0` there, so the run warns when the ratio exceeds ``[source]
ThroatWarningRatio``, 0.1 by default: the user's chosen modelling tolerance,
not derived, to be tightened once real mirror runs exist.

The box is defined pointwise, so it needs no seed and no connected component:
the element-level fill that keeps a tokamak's support to the component around
its magnetic axis is switched off under it, as a stated branch.
:ref:`configuration-mirror-support` has the keys and what is refused beside
them.

Continuing the profiles past the labels
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A transport code hands over profiles that end at the labels with a value and
a slope, and then :math:`F` jumps there. :math:`\psi` is only :math:`C^1`
across a label, and the gradient converges at :math:`O(h)` in the elements
the label cuts whatever the degree. ``[source.extension] Type = "smooth"``
(:ref:`configuration-mirror-support`) removes the jump by continuing each
profile past the label: each ion's density by its Taylor continuation rounded
to zero at a chosen order, the electrons by quasineutrality, a sloped
temperature down to a floor, a sloped :math:`\omega` by its Taylor
continuation. The support then ends at the densities' zeros, where :math:`F`
vanishes smoothly. It acts only at a label where :math:`F` jumps; a profile
set whose :math:`F` is continuous at its labels is solved as without it.
Under the midplane gauges that test is on :math:`F` and not on the tables:
tables flat at a label still give :math:`F` a jump there wherever
:math:`\omega \ne 0`, through the :math:`-n_s m_s\omega^2 R_0 R_0'/T_s` term
of :math:`\partial n_s/\partial\psi|_R`, and the extension acts there as it
should. ``examples/mirror-rotating.toml`` is one such case: flat at its
labels, it is not extended at its fixed radius and is extended in
``Gauge = "midplane"``.

**It is a choice of model, and it changes the answer.** The plasma no longer
stops at the labels: the extension puts particles and current between each
label and its zero, a few per cent of the particles on a steep edge, and
:math:`\psi` inside moves with them, by more than the discretisation error.
The profiles on :math:`[0, 1]` and the labels are unchanged; what lies beyond
them is the extension's, not the transport code's. With the key off the
profiles stop at the labels and :math:`F` jumps there, which is the other
model, and the one to choose when nothing may lie beyond the labels.

**Beside a transport code's contents the particles past the labels are not
counted.** Under route A the contents MEQ holds are MaNTA's
:math:`V'\langle n_s\rangle` on :math:`0 \le \Psi \le 1`, and the extension
continues the midplane densities it solves for past the labels as it
continues a table. What lies past the labels is then an artefact of the
extension, not a conserved quantity: nothing in the transport code's state
holds it, and it changes as the profiles at the labels do. The run records it,
per species, as a fraction of that species' content on the band
(:ref:`configuration-mirror-support`), so its size can be judged against the
accuracy asked for.

**And the mesh must resolve it to gain the order.** The ramp's width is the
profile's own, its value over its slope at the label, and on a steep edge it
is a few millimetres: narrower than the elements of a uniform mesh, which then
reads it as the jump it replaced. Where the mesh does resolve it the labels
converge at the extension's order, :math:`O(h^{\min(k+1, \ell+1)})` in the
field. ``MinimumWidth`` widens a steeper ramp to about the width it names,
which the mesh can resolve, and puts more plasma past the labels; it is off
unless given. Past the inner label there is only the electrode's shadow, up
to the axis's :math:`\Psi = \psi_\mathrm{bnd}/(\psi_\mathrm{bnd} -
\psi_\mathrm{inner})` (:math:`\psi = 0` on :math:`R = 0`), and there the
ramp is smoothly capped at a fraction of the vacuum's room, a third by
default (``InnerWidthFraction``): a flat density ends at the cap, and a
sloped one wider than it is shortened to about it, which the mesh must then
resolve; an extension reaching past the axis is refused
under the midplane gauges and warned of under the fixed radius. Where the
extension acts the source is integrated on the fixed rule, not the box's
exact cut rule. Measure both models on your own case.

Under ``Gauge = "midplane"`` or ``"vacuum-midplane"`` (:ref:`rotation-gauge`)
the densities are stated at a midplane crossing — the solved surface's or the
vacuum's — rather than at one radius, which is what keeps a high-Mach,
multi-species mirror's densities within a double.

The stabilisation
~~~~~~~~~~~~~~~~~

**The stabilisation is the mirror's own.** Beside the box the HDG stabilisation
defaults to :math:`\tau = 3/\max(R, 0.1\,\mathrm{m})` rather than the constant
:math:`\tau = 1` of every other run, with no key in the file
(:ref:`formulation-tau`). At :math:`\tau = 1` the mirror's plasma, which sits
where the diffusion coefficient :math:`1/R` is 3 to 10, folds inside a single
element at a pressure set by the discretisation and not by the plasma: the
three-species example's plasma then stops converging on the test suite's
coarsest mesh at a few times the example's density. Under the mirror's default
that fold moves far above it, and in the midplane gauge the same mesh solves
ten times the example's density.
In the vacuum-midplane gauge the posed problem has a fold of its own, near
eight times the shipped density, which no stabilisation or mesh moves.

.. _rotation-anisotropy:

A pressure anisotropy
~~~~~~~~~~~~~~~~~~~~~

A mirror's fast ions carry more pressure across the field than along it, or
the reverse, and that anisotropy enters the **operator**, not the source:

.. math::

   -\gradbar\cdot\left(\frac{1 - \Delta}{R}\,\gradbar\psi\right) = \frac{F}{R},
   \qquad
   \Delta = \mu_0 \sum_s \frac{p_{\parallel s} - p_{\perp s}}{B^2},

with :math:`F` the rotating source above. :math:`\Delta = 0` is the isotropic
equation exactly; :math:`\Delta \to 1` is the firehose limit, where the
operator stops being elliptic, and MEQ refuses an answer at or past it rather
than clipping :math:`\Delta` as geq does. The solved flux becomes
:math:`q = (1 - \Delta)/R\,\gradbar\psi`, so the field is
:math:`q/(1 - \Delta)` relabelled, which is what the ``.nc`` writes.

**From a file, a prescribed** :math:`\Delta` **is posed** as
:math:`\Delta(\Psi, z) = A\, f(\Psi)\, h(z)`, two tables beside the mirror's
other profiles (:ref:`configuration-anisotropy` has the keys and what is
refused beside them):

.. code-block:: toml

   [source.anisotropy]
   Type = "prescribed"
   Amplitude = -0.3
   FluxShapeFile = "delta-psi.dat"    # Psi, f, df/dPsi: Psi = 1 at the inner label
   AxialShapeFile = "delta-z.dat"     # z, h, dh/dz, inside |z| < AxialEdge

That is the form geq's ``PrescribedAnisotropy`` takes with a shape in the
labels and a cut in :math:`z`, and the one MEQ is benchmarked against geq on:
:math:`f = (4\Psi(1-\Psi))^3` and :math:`h = (1 - (z/z_{\mathrm{cut}})^2)^3`,
each vanishing to third order at its ends. Two conventions to carry over:
geq's :math:`\psi_n` is :math:`1 - \Psi`, so a shape written in it is mirrored
and its slope negated; and geq's ``dp_par_dpsin`` and ``fast_fraction`` — a
fast population's own source term, and its share of a bulk density — are
accepted only at zero, which is the prescribed :math:`\Delta` alone.

**A species whose pressures a kinetic code tabulated is a closure**,
``Type = "closure"``: geq's ``KineticClosure``. Its
:math:`\mu_0(p_\parallel - p_\perp)` is a table in :math:`(\Psi, |z|)`, so that
:math:`\Delta` follows the solve's own :math:`B`, and a second table takes the
place of its Maxwellian term in :math:`F`:

.. code-block:: toml

   [source.anisotropy]
   Type = "closure"
   Species = "deuterium"
   PinnedSpecies = "electron"
   PressureFile = "pressure.dat"
   BracketFile = "bracket.dat"
   ParallelPressureFile = "parallel.dat"

``tools/geq-benchmark/cases/closure/meq.toml`` is a worked case, benchmarked
against geq. The two tables are two functions of the surface and the height, so
nothing ties them to one distribution at the field the solve finds; a plasma
given whole, below, is what does.

**Every gauge takes it.** The midplane gauge reads each surface's crossing
off the solved flux, which under :math:`\Delta` is :math:`(1 - \Delta)` times
the field's; it divides that out along :math:`z = 0`, and its Newton carries
the division's derivatives exactly.

**Choose a negative** :math:`\Delta` **to compare with geq**: geq lags
:math:`\Delta` a Picard step behind the flux, and at :math:`\Delta > 0` that
lag has been seen to cycle rather than converge. MEQ carries :math:`\Delta` in
its Newton Jacobian, and solves either sign.

**What a prescribed** :math:`\Delta` **is.** Parallel force balance ties
:math:`p_\parallel` and :math:`p_\perp` to :math:`B` along each line, so a
:math:`\Delta` written independently of :math:`B` states a coefficient, not a
distribution: enough to compare two codes on one equation, and not a
self-consistent plasma.

.. _rotation-held:

A plasma given whole
~~~~~~~~~~~~~~~~~~~~

A kinetic code that has solved for the distributions, the potential and the
rotation of a mirror needs MEQ for the magnetic field alone. In a session
(``meq.Session.resolve(held=...)`` in Python, ``meq::SessionInput::held`` in
C++) it hands all of them over, and MEQ finds none of them: **nothing is made
neutral, no content is asked for, and the pressure is what the distributions
make**, anisotropic where they are. There is no key for it in the
configuration, which still names the species, the box and the coils.

The equation then rests on one function, the parallel pressure as a function of
the surface, the place and the field:

.. math::

   P(\psi_N, R, z, B) = \sum_s \int \mathrm{d}^3 w\; m_s w_\parallel^2 f_s,
   \qquad
   F = \mu_0 R^2 \left.\frac{\partial P}{\partial \psi}\right|_{R, z, B},
   \qquad
   (1 - \Delta) B = B - \mu_0 \frac{\partial P}{\partial B},

so that force balance along a field line holds by construction, and
:math:`\Delta` and :math:`F` cannot disagree.

**What is given**, all of it at the nodes of the transport code's own
discontinuous grid in :math:`\psi_N` (``meq.transport_nodes(faces, degree)``:
``degree + 1`` Chebyshev nodes of the first kind in each cell), and each with
its :math:`\psi_N`-derivative:

.. list-table::
   :header-rows: 1
   :widths: 26 74

   * - Entry of ``held``
     - What it is
   * - ``faces``, ``degree``
     - the grid: the faces from 0, the inner label, to 1, the outer
   * - ``potential``, ``heights``
     - :math:`\phi(\psi_N, z)` in volts, at each node a block of values at
       uniform :math:`z` between the two heights, which hold the box. Its slope
       is at fixed :math:`z`. ``meq.potential_on_heights()`` makes both from a
       potential on the field lines' own nodes
   * - ``rotation``
     - :math:`\omega`, rad/s
   * - ``midplane_radius``
     - :math:`R_0(\psi_N)`, m: where the potential energy
       :math:`U_s = Z_s e\phi - m_s\omega^2(R^2 - R_0^2)/2` is measured from
   * - ``field_nodes``, ``potential_nodes``, ``margin``
     - the pressure table's nodes in :math:`B` and in the potential energy, and
       how far either may move from the state the solve starts at. Optional

Every species the configuration names, and no other, then states in ``species``
its Maxwellians, each by its density where :math:`U_s = 0` and its temperature;
or an :math:`f_s(E, \mu)`, as a polynomial on each cell of a mesh in
:math:`(E, \mu)`, with **its derivative in** :math:`\psi_N` **at fixed**
:math:`(E, \mu)`; or both. The derivative is the kinetic code's to give: the
source is made of it, and MEQ does not difference one surface against the next.
``help(meq.Session.resolve)`` has every array's shape and unit.

**What comes back** is what the answer says of what was given. On each line
(``Snapshot.held_lines``) and in the ``.nc`` (:ref:`output-held`): each species'
content and the angular momentum, which are the answer's and not targets; the
largest residual charge, since the potential was neutral on the geometry it was
found on; :math:`\Delta`'s range and both limits' margins; and how far an
:math:`f_s` was read below an edge it is open at.

**Beyond an interior peak the density is of what got there.** An
:math:`f_s(E, \mu)` is one function for a whole line and says nothing of where on
it a particle is. Where :math:`U_s + \mu B` peaks short of the throat, as an
ion's does when the potential peaks inside the line, a particle held inside the
peak has an energy that is allowed again beyond it. The densities, contents,
angular momentum and residual charge MEQ reports leave it out: at each place
they count only energies above every place between it and the midplane. The
pressure the equation is solved with does not, so beyond the peak
``p_par`` is a little above what the reported densities carry. It matters
where the density is already small. A species stated as Maxwellians fills the
line and is not cut.

The open field lines, ``Snapshot.lines()`` and ``[output] FluxSurfaces``, are
the answer's as any mirror's are: their equation carries :math:`1 - \Delta`, and
:math:`B` along them is the field itself, :math:`|\nabla\psi|/R`.

**Solve it warm from the answer its lines came from**, as a session does by
itself when the last state is that answer. A fast plasma given whole can have
more than one equilibrium, since a field line that moves outward carries its
density up with it, and the state the solve starts from decides which is found.
On the wrong one the residual charge is of order one.

**A loop between MEQ and a kinetic code may need mixing**, for the same reason:
each code's answer handed straight to the other can move away from the loop's
fixed point. ``meq.manta.LineMixer`` extrapolates the lines from the last few
passes, and ``meq.manta.MirrorCoupling.give()`` takes a plasma on MaNTA's
surfaces.

**Watch the charge at the plasma's edge.** A distribution whose exponent is
large, a heavy ion's, multiplies the error the grid makes in :math:`\phi`: a
volt in ten thousand is a per cent of a carbon density. The charge falls with
the transport grid at the grid's own order, so it says when that grid is too
coarse.

**Refused**, each by name, with the session untouched: an answer at or past
either limit; one that reads the pressure's table past its ends; a table, a
content or an angular momentum stated beside ``held``; ``[source.anisotropy]``,
``[source.extension]``, ``GGPrime`` and ``[discretisation] TauFollowsReaction``;
``--device``; ``[output] VTK``; an adapt; and the response. A content
stated again ends the mode.

Output
------

A rotating run writes a density field per species and the electrostatic
potential beside :math:`\psi` and :math:`\mathbf{B}` in the NetCDF file, each
field's description saying which gauge pinned it. The
potential is written as :math:`e\phi_0` in **joules** rather than volts, because
that is the combination every exponent above contains. A rotating *mirror*, in
any gauge, also writes each species' density where each solved surface crosses
the midplane, as a table that can be fed back as a ``DensityFile``
(:ref:`the true midplane <output-midplane>`).

.. warning::

   Any field derived from the geometry must be evaluated at **the node's own
   radius**. In the band between :math:`\Gamma_h` and :math:`\Gamma` (see
   :ref:`output-band`) it is tempting to reuse the value at the foot on
   :math:`\Gamma_h`, and for a density whose exponent carries :math:`R^2` that
   is wrong by orders of magnitude rather than by the width of the band. This
   was measured, deliberately, as a controlled experiment — the same closed form
   evaluated both ways over the same band nodes — because the trap had just been
   met and dodged for one field while a neighbouring one was left in it.
