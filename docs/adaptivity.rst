Adaptivity
==========

.. code-block:: toml

   [adaptivity]
   Enabled = true
   MaxIterations = 4
   Strategy = "doerfler"
   Theta = 0.6
   TargetError = 1.0e-8

One turn of the loop is **solve → post-process → estimate → mark → refine**. It
stops when the estimated error falls below its aim, when ``MaxIterations``
solves have been done, or when marking selects nothing — and it says which.
The aim is ``TargetError`` when the file gives it, and ``SessionMargin``
times ``[accuracy] Target`` when the file gives ``Target`` and no
``TargetError`` (:ref:`adaptivity-to-target`).

.. note::

   ``MaxIterations`` counts **solves**, not refinements. Four means at most
   three refinements, and one means a single solve with an estimate printed —
   which is a useful thing to ask for on its own.

The estimator
-------------

MEQ implements the residual estimator of
:cite:t:`SanchezVizuet2020adaptive`, whose analysis for the semi-linear
unfitted case is :cite:t:`SanchezSanchezVizuetSolano2021`. It has five terms,
exposed individually by :cpp:func:`meq::ResidualEstimator::component`:

.. list-table::
   :header-rows: 1
   :widths: 22 16 62

   * - Term
     - Symbol
     - Measures
   * - ``Divergence``
     - :math:`\eta_1`
     - The residual of :math:`-\gradbar\cdot q = F/R` on each element.
   * - ``Constitutive``
     - :math:`\eta_2`
     - The residual of :math:`q = \gradbar\psi^\star / R`.
   * - ``FluxJump``
     - :math:`\eta_3`
     - The jump in :math:`q_h` across interior edges.
   * - ``PotentialJump``
     - :math:`\eta_4`
     - The jump in :math:`\psi^\star` across interior edges.
   * - ``TraceMismatch``
     - :math:`\eta_5`
     - :math:`\hat\psi_h` against :math:`\psi^\star` on element boundaries.

**Four of the five are built on the post-processed potential**, which is why
:doc:`postprocessing` is a prerequisite rather than a refinement. The estimator
throws if it is asked to compute before ``postProcess()`` has been called.

.. warning::

   **A ``TargetError`` chosen against a run from before the estimator moved
   onto** :math:`\psi^\star` **is not comparable.** It is a different and
   smaller quantity on the same mesh. ``TargetError`` is absolute, in the
   estimator's own norm, so there is no way to make it portable across such a
   change; re-calibrate it.

.. note::

   The estimator **caches**, keyed on the mesh sequence. It recomputes when the
   mesh changes or when one of its setters is called, and **not** when the
   solver it borrows is solved again on the same mesh — which the mesh sequence
   cannot see. Call ``Reset()`` after a second solve, or build a fresh
   estimator.

.. _adaptivity-boundary:

:math:`\eta_6`, the boundary indicator
--------------------------------------

The five terms above estimate the **interior** discretisation error. On a
free-boundary run — ``[boundary.exterior]`` in :doc:`configuration` — there is a
second error they structurally cannot see: the Gegenbauer coefficients on
:math:`\Gamma` are a **boundary functional**, a transmission integral reached by
extension from :math:`\Gamma_h`, and nothing in :math:`\eta_1 \ldots \eta_5`
measures it.

That is not a defect in :math:`\eta`. :math:`\eta_5` on :math:`\Gamma_h` compares
:math:`\psi^*` against the datum actually imposed, so it correctly reports the
boundary as well resolved *for the interior problem*. Both are true at once, and
left alone the loop refines the interior of a problem whose answer has stopped
moving on its boundary: measured on the half-disc, the elements touching
:math:`\Gamma_h` are 11 % of the mesh and carry **0.00 %** of :math:`\eta^2`.

:math:`\eta_6` is the transmission residual. The coupling imposes only the
**projection onto the retained modes**, so at convergence the pointwise mismatch

.. math::

   d(x) = q_h\cdot\nu(x)
          - \frac{1}{R}\sum_n a_n\,\sigma_n\,C_n(\mu),
   \qquad \sigma_n = \frac{1-n}{\rho_\Gamma}

is orthogonal to :math:`C_2 \ldots C_{N+1}` and is **not zero** — what survives is
the modes past the truncation and the discretisation error. It is accumulated as
:math:`h_e \int |d|^2\,\mathrm{d}\Gamma` per element, the scaling :math:`\eta_3`
uses for a flux jump.

.. important::

   **Summing it into** :math:`\eta` **is not enough on its own.** :math:`\eta_6`
   is small against the interior terms — measured, :math:`8.6\times10^{-4}`
   against an :math:`\eta` of :math:`2.5\times10^{-1}`, a share of
   :math:`\eta^2` around :math:`10^{-5}` — so a Dörfler competition never
   reaches it, and :math:`\Gamma_h` keeps every face it started with.

   This is **not a threshold to lower.** An interior discretisation error and a
   boundary functional are different quantities in different units, and one sum
   over both is a comparison with no meaning however it is weighted. The driver
   therefore marks the boundary term on **its own** distribution and unions the
   two sets, so the loop drives both errors down; :math:`\eta_6` stays *in*
   :math:`\eta` because the **stopping** rule does have to see it.

With the second pass in place, :math:`\Gamma_h` refines 34 → 46 → 57 → 64 faces
over four cycles and the coefficients' error falls
:math:`1.32\times10^{-3} \rightarrow 1.53\times10^{-4}`, against a control that
does not move at all. It is automatic: a run with ``[boundary.exterior]`` and
``[adaptivity]`` gets it, and a run without a coupling has :math:`\eta_6`
identically zero and is unchanged.

.. _adaptivity-eta5:

Two problems with :math:`\eta_5`, and both are recorded because they converge
-----------------------------------------------------------------------------

**The first is an erratum in the published term.** As printed, :math:`\eta_5`
compares :math:`\hat\psi_h \in P_k(e)` against :math:`\psi^\star`, whose trace
has degree :math:`k+1` — which no element of :math:`M_h` can represent.
Orthogonality splits it:

.. math::

   \|\hat\psi - \psi^\star\|^2_e
     = \|\hat\psi - P_M \psi^\star\|^2_e
     + \|(I - P_M)\psi^\star\|^2_e .

The second piece survives even when the *exact* solution and the best possible
trace are substituted. Scaled by the :math:`h_e^{-1}` the estimator carries, it
becomes an :math:`O(h^k)` floor, and measured, the printed term **is** that
floor — so it converges at :math:`k` rather than :math:`k+1` and drags the
total down with it.

Taking the difference *inside* :math:`M_h` restores :math:`k+1` and reproduces
the rates the paper's own table reports. That is
:cpp:enumerator:`meq::ResidualEstimator::TraceComparison::Projected`, and it is
the default; ``Literal`` is kept so the suite keeps measuring the difference.

**The second is specific to the curved path and was nearly fatal.** On
:math:`\Gamma_h` the term was comparing :math:`\psi^\star` against a trace
pinned to *zero*, rather than against the :math:`\varphi_h` actually imposed
there — see :doc:`curved_boundary`. The difference is then the geometric gap,
:math:`O(h)`. Unmitigated, :math:`\eta_5` was orders larger than every other
term and converged at about half an order: the loop would have run, produced
plausible pictures, and **refined the wrong elements**.

The repair is to give the estimator the datum:

.. code-block:: cpp

   auto datum = solver.transferredDatum();
   estimator.setTransferredBoundary( domain.gammaHMarker(), datum.get() );

so that :math:`\eta_5` compares against the condition actually imposed. The
term then converges at :math:`k+1` and is a small fraction of :math:`\eta_1`
rather than orders larger than it. The driver does this automatically.

.. note::

   **The total estimator barely moves under that repair, and that is the point
   rather than a disappointment.** Passing ``nullptr`` instead simply *excludes*
   those faces, which also restores the rate — by deleting the term exactly
   where the geometry error lives. The two agree closely, because a correctly
   evaluated :math:`\eta_5` on :math:`\Gamma_h` is small.

   What changes is that the boundary elements now *have* an :math:`\eta_5`
   contribution instead of none, so the marking can see them. That the adaptive
   loop is otherwise unchanged is what says the repair did not perturb what
   already worked.

Marking
-------

.. list-table::
   :header-rows: 1
   :widths: 20 20 60

   * - ``Strategy``
     - ``Theta``
     - Behaviour
   * - ``"doerfler"``
     - fraction in :math:`(0, 1]`
     - Marks the **smallest** set of elements carrying that share of the total
       estimated error. Small ``Theta`` refines very locally; ``Theta``
       approaching 1 approaches uniform refinement.
   * - ``"maximum"``
     - fraction in :math:`[0, 1]`
     - Marks every element with :math:`\eta_K \ge \texttt{Theta} \cdot \max_K
       \eta_K`. **The parameter runs the opposite way**: large ``Theta``
       refines locally, small ``Theta`` approaches uniform.

Dörfler marking is the default and is what the contraction analysis assumes
:cite:p:`CockburnNochettoZhang2015`. The published Grad–Shafranov experiments
used *maximum* marking, for which the analysis is open — so MEQ offers both, and
means it.

.. note::

   Both marking functions take :math:`\eta_K` itself, **not** the squares, so
   that they take the same argument and neither can be fed the wrong one.
   ``markDoerfler`` squares them itself. ``localSquares()`` is available
   separately for anyone assembling their own criterion, because the squares are
   the additive quantity.

.. _adaptivity-label-term:

The label term, where :math:`F` jumps at a mirror's label
---------------------------------------------------------

Beside a box support :math:`F` may jump at a label — a density or a
temperature that stands sloped at :math:`\psi_N = 0` or 1. :math:`\psi` is
then :math:`C^1` across the label and its gradient kinks, so :math:`q_h`, and
the field :math:`B` read from it, carries an error of the size of the elements
the label cuts, whatever the polynomial degree. :math:`\eta` is an energy
norm and Dörfler marking on it does not refine those elements, so the open
field lines' quantities on the label lines stop improving while
:math:`\eta` falls.

The **label term** reads that error where it is, in the units the served
quantities are judged in:

.. math::

   e_K = c\,\frac{h_K}{k}\,\max_{x \in \text{label} \cap K}
         \frac{|[F](x)|}{R(x)\,|B(x)|},

on every element :math:`K` a label cuts, :math:`[F]` the jump across it,
:math:`k` the degree. It is zero where :math:`F` is continuous, and it is on
in every adaptive run beside a box: on a case whose :math:`F` is continuous
at its labels it refines nothing Dörfler's marking would not. Every such
element with :math:`e_K` above ``SessionMargin`` times ``[accuracy] Target``
is refined beside Dörfler's set; the two are never summed. The term halves
with each bisection, so the loop drives it under its threshold within a few
cycles. The cycle table prints its largest value (``label``) and the
elements it added (``by label``), and the ``.nc`` records both and the last
cycle's term per element (:doc:`output`).

Under ``--device`` the term, and :math:`\eta` on the cut elements, are
computed on the device for an ``"mhd"`` source, and the run prints how many
cut elements the device read and how many the host loop took beside it.

The constant :math:`c` was measured on a closed form, where the term bounds
the error; how closely it bounds the field on your own case is worth reading
off the ``.nc`` against a finer run.

.. _adaptivity-to-target:

Adapting to ``[accuracy] Target``
---------------------------------

.. code-block:: toml

   [accuracy]
   Target = 1.0e-4

   [adaptivity]
   Enabled = true
   MaxIterations = 12

With ``[accuracy] Target`` and no ``TargetError``, the loop stops on an
estimate in ``Target``'s units, the relative accuracy asked of every
quantity the run serves:

.. math::

   E = \max\left( \Big( \frac{1}{N_P} \sum_{K \in P}
         \frac{\eta_K^2}{\|B\|_K^2} \Big)^{1/2},\ \max_K e_K \right),

:math:`P` the :math:`N_P` elements wholly inside the plasma and cut by no
label, :math:`\|B\|_K` the field's own norm on :math:`K` on the
estimator's rule, the conductors' field included: the root mean square of
each element's relative error over the plasma, beside the label term's
largest. Each is a relative error, as every served quantity is judged on its
own scale, and the two are compared, never summed. Without a plasma element,
the first is :math:`\eta/\|B\|` over the mesh. The loop stops once
:math:`E` is at or below ``SessionMargin`` times ``Target``, the aim a
session's adapt takes too. Dörfler's marking on :math:`\eta` runs only while
the first is above that aim, so a mesh whose interior already meets it is
refined at the labels alone. A looser ``Target`` stops on a coarser mesh.

**The label term can mark in one shot**, with ``[adaptivity] OneShot =
true``; it is off by default. Its :math:`e_K` is linear in :math:`h_K`, so
an element marked far above the aim needs several refinements, not one.
In one shot the loop refines it, then refines again, before the next
solve, every element of it that the label still cuts, while
:math:`e_K (h/h_K)^p` stays above the aim: which elements the label cuts is
read off the solved field, and :math:`p` is ``[adaptivity] LabelRate``, 1
by default, the term's own form. The depth stays within the refinements
``MaxIterations`` leaves, and the next solve checks :math:`E`. Where the
domain is cut from a background mesh (a curved :math:`\Gamma`), the passes
refine the background mesh. It is off by default because where the
interior sets how many cycles the loop takes, refining the label lines
first makes every later solve a large one: on the mirror it was measured on,
it cost more solve time than it saved, at the same accuracy. Measure it on
your own case before turning it on.

The cycle table prints the first term (``interior``) and the elements the
one-shot passes refined (``one-shot``, zero unless ``OneShot`` is on). How far :math:`E` sits from your
quantities' true error is worth measuring against a finer run on your own
case: the interior term is a mean over the plasma, and was measured to
bound the served quantities inside on one mirror, not derived to.

.. _adaptivity-companion:

The companion mesh, and why the curved path needs one
-----------------------------------------------------

.. warning::

   **Refining the computational mesh does not move** :math:`\Gamma_h`.

Refine an element of :math:`\Omega_h` and its children are still inside
:math:`\Gamma`, so :math:`\Gamma_h` stays exactly where it was while the local
element size halves. The ratio :math:`\mathrm{dist}(\Gamma_h, \Gamma)/h_{loc}`
therefore **doubles every cycle** — and the transfer of the Dirichlet datum is
only analysed, and only optimal, while that ratio is :math:`O(1)`. A naive
adaptive loop on the curved path silently walks out of the regime the method is
proved in.

:cpp:class:`meq::AdaptiveDomain` implements the companion-mesh update of
:cite:t:`SanchezVizuet2020adaptive`: it keeps the full background mesh beside
the computational one, and when refining it marks not only the elements the
estimator chose but also **every companion element that** :math:`\Gamma`
**cuts and that shares an edge with a marked one**. Some of those children then
fall inside :math:`\Gamma`, so :math:`\Omega_h` *grows* towards it and the ratio
stays bounded. Measured, it does; without the update it doubles per cycle as
predicted.

``refineWithoutCompanion()`` exists to do the wrong thing deliberately — "it is
what the paper says does not work, and it is here to be measured failing rather
than argued about".

.. important::

   **The refinement will look as though it is crowding** :math:`\Gamma`, **and
   that is the companion update doing its job** rather than the estimator
   concentrating there. Reading it the other way sends you looking for a bug in
   the estimator that is not there.
   :cpp:func:`meq::AdaptiveDomain::lastProximityAdditions` reports how many
   elements came from the proximity rule rather than from the indicator, which
   is how to tell the two apart. The driver prints it as the ``wide`` column.

.. note::

   :cpp:func:`meq::AdaptiveDomain::refine` **invalidates**
   :cpp:func:`meq::AdaptiveDomain::computational` — it builds a new submesh — so
   the solver, the transfer path and every grid function living on it must be
   rebuilt. The driver tears down in order for exactly this reason, and a
   warm-started next cycle transfers the previous answer across the boundary
   first.

Warm starting between cycles
----------------------------

Each cycle after the first begins from the previous cycle's converged answer,
interpolated onto the refined mesh by :cpp:class:`meq::FieldTransfer`. On the
curved path :math:`\Omega_h` grows as it refines, so the refined mesh has points
the coarse one does not cover, all of them between the coarse
:math:`\Gamma_h` and :math:`\Gamma`. Each takes the boundary extension's own
continuation: :math:`\psi_h` at the foot of the transfer path through it, plus
the line integral of the flux along that path. Where :math:`\Gamma_h` ends on
fitted boundary — the axis of a free-boundary half disc — the end vertex's path
leaves the boundary at an angle, and a point in the wedge between the two is
continued from the end vertex along the straight ray to it. Both converge at the
order of the spaces. A point on no path and in no such wedge is an error, since
it cannot lie between the two boundaries.

For a source whose :math:`\partial F/\partial\psi` vanishes this changes
nothing — Newton takes one step from anywhere — so the shipped adaptive example
cannot demonstrate it. For a genuinely nonlinear source it cuts the total Newton
work substantially while leaving the answer unmoved, and the test suite asserts
both halves of that. See :ref:`running-warm-start` for the trap that comes with
it.

.. _adaptivity-session:

Adapting inside a session
-------------------------

A session (``meq.Session`` in Python, ``meq::Run::resolve()`` in C++) solves
again in memory as a transport code changes its tables. **A resolve never
remeshes**: with ``[adaptivity]`` it solves once, on the mesh the session
holds. The mesh moves only when the caller asks, at a point where no answer
computed before the call is still in use — ``meq.Session.adapt()``
(``meq::Run::adapt()``):

* it estimates the state the session holds, and at or below the target
  returns ``"unchanged"``: nothing is solved and nothing moves. With
  ``[accuracy] Target`` and no ``TargetError`` the estimate is :math:`E`
  (:ref:`adaptivity-to-target`) and the target is ``Target``; with
  ``TargetError`` it is :math:`\eta` and the target ``TargetError``;
* above it, the adaptive loop runs again **from the opening mesh**, its first
  cycle warm from the held answer, at the same tables, to the aim — ``SessionMargin``
  times ``Target``, or ``TargetError`` — and returns
  ``"adapted"``: the same equilibrium on a new mesh, in the next **mesh
  generation**. Rebuilding from the opening mesh makes the mesh a function of
  the state alone, and refinement left behind by a moving feature does not
  accumulate. Adapting to ``SessionMargin`` times ``Target`` and not to
  ``Target`` itself leaves room: a state that drifts slowly keeps its mesh
  until its estimate passes ``Target``;
* an adapt that fails — a solve that does not converge, or a loop that does
  not reach its aim within ``MaxIterations`` — leaves the session
  exactly as it was and returns ``"failed"`` with its reason.

A snapshot belongs to one generation: its state is numbered by that mesh, so
``resolve(warm=...)`` and ``hold()`` refuse a snapshot of an older one. The
open field lines a mirror session serves keep their meaning across
generations, being at the session's frozen decisions. ``adapt()`` needs
``[adaptivity]`` and the curved path (``[boundary.shape]`` or
``[boundary.exterior]``), whose background mesh is never refined; on the
fitted path it is refused.

**A restart resumes on the adapted mesh.** On the curved adaptive path the
``.nc`` carries the background its mesh was cut from, refined
(``background_mesh``), and a digest of the ``[mesh]`` it refines. A run whose
``[initialguess] File`` is that ``.nc``, with the same ``[mesh]``, cuts its
domain from the file's background, so its first solve is on the mesh the
file was solved on and takes the file's whole state: at the file's inputs it
is the answer in no Newton step, a fresh session in generation 0 on the
adapted mesh. A box's band comes back with the state: the run serves the
band the file's state served, at the lines and counts it was solved at, so
the geometry is the file's to the bit whichever route solved that band. A
later ``adapt()`` starts from the configuration's own opening
mesh, as in any session. A file from another ``[mesh]`` is a guess
interpolated onto the opening mesh. A re-solve (``meq.Equilibrium.solve()``
again, ``meq::RunOptions::restartFrom``) of an adaptive configuration resumes
in the same way and, as a session's resolve, solves once on that mesh without
refining; a run given the file in its own ``[initialguess]`` goes on with its
loop to its target. On the fitted path, whose file carries no background, a
re-solve is refused.
