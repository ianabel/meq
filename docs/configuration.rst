Configuration reference
=======================

A run is described entirely by a TOML file. This page documents every table and
every key; :doc:`examples` walks through the shipped configurations.

.. code-block:: toml

   [mesh]
   RMin = 0.6
   RMax = 1.4
   ZMin = -0.6
   ZMax = 0.6
   NR = 8
   NZ = 8
   RefinementLevels = 1

   [discretisation]
   PolynomialDegree = 3

   [source]
   Type = "soloviev"
   A = -0.52

Three tables are **required**: ``[mesh]``, ``[discretisation]``, ``[source]``.
The rest — ``[boundary]``, ``[solver]``, ``[output]``, ``[initialguess]``,
``[adaptivity]``, ``[accuracy]``, ``[conductors]``, ``[inverse]`` — are optional, and an absent table behaves
exactly like a present but empty one. ``[[coils]]`` is an *array* of tables
rather than a table, so "absent" there means no conductors at all.

.. note::

   **Configuration keys are** ``UpperCamelCase``, **and table names are
   lowercase.** That is a deliberate mismatch with the C++ naming convention,
   inherited from a sibling project, and it is not an oversight to be
   reconciled.

How the parser behaves
----------------------

.. important::

   **An unknown key is an error, and so is an unknown table.** The message names
   the nearest accepted spelling:

   .. code-block:: text

      MEQ: configuration error in 'run.toml', key 'mesh.RefinmentLevels':
      is not a key of [mesh]; did you mean 'RefinementLevels'? accepted keys
      are: RMin, RMax, ZMin, ZMax, NR, NZ, RefinementLevels, File

   This is the whole point of having a schema. A key that is silently ignored is
   a run that quietly did something other than what the file says.

Numbers accept either TOML spelling: ``RMin = 0`` and ``RMin = 0.0`` both work.
Counts do **not** — ``NR = 4.0`` is refused rather than truncated.

.. warning::

   That distinction cost a real bug once, and the obvious fix was worse than the
   bug. Reading every number as a float rejects ``RMin = 0``; but the natural
   remedy in the TOML library used here **returns the default** when a
   conversion fails, because a failed conversion is indistinguishable from a
   missing key. That turns a loud failure into a silent wrong answer in the
   configuration, which is the last place anybody wants one. MEQ therefore
   checks the node's type explicitly.

Every error is a :cpp:class:`meq::ConfigError`, carrying the file name and the
fully-qualified key — including array elements, as
``source.species[2].Mass``. **Construction either succeeds and leaves every
accessor meaningful, or throws**; there is no partially valid configuration.

.. _configuration-paths:

Relative paths
--------------

**A path the configuration READS is relative to the configuration file; a path
the run WRITES is relative to the working directory.** So a configuration and
its data move together, and a run's products land where the run was made:

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Relative to the TOML file
     - Relative to the working directory
   * - ``[source] PPrimeFile``, ``GGPrimeFile``, ``SafetyFactorFile``,
       ``OmegaFile``; ``[[source.species]] TemperatureFile``, ``DensityFile``;
       ``[initialguess] File`` and ``MeshFile``; ``[mesh] File`` when the file
       has no ``[mesh.generate]``
     - ``[output] Directory``; ``[conductors] CacheFile``; ``[mesh] File``
       when ``[mesh.generate]`` makes it

An absolute path is used as given. A configuration built from a string rather
than a file — :cpp:func:`meq::Configuration::fromString` — has no file to be
relative to, and every relative path in it resolves against the working
directory.

``[mesh]``
----------

The background mesh: either a box that MEQ triangulates, or a file.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``RMin``
     - *required*
     - Lower radial bound. Must not be negative — :math:`R` is a cylindrical
       radius, and a box reaching :math:`R = 0` contains the operator's
       singularity.
   * - ``RMax``
     - *required*
     - Upper radial bound; must exceed ``RMin``.
   * - ``ZMin``, ``ZMax``
     - *required*
     - Vertical bounds; ``ZMax`` must exceed ``ZMin``.
   * - ``NR``, ``NZ``
     - ``1``
     - Cells across each direction **before** refinement. Cells are split into
       triangles, so the initial element diameter is the cell diagonal.
   * - ``RefinementLevels``
     - ``0``
     - Levels of uniform refinement; each halves :math:`h`. Applies whether the
       mesh came from a box or a file.
   * - ``File``
     - ``""``
     - Any mesh format MFEM reads. Non-empty selects file mode, in which the box
       keys and ``NR``/``NZ`` are not used. Relative to the configuration file,
       or to the working directory when ``[mesh.generate]`` makes it — see
       :ref:`configuration-paths`.

.. note::

   **The gridded output takes its extent from the mesh itself when the mesh
   comes from a file**, since ``RMin``…``ZMax`` describe a box that was not
   built. That is also the right answer: the mesh's extent is exactly the
   region the solve claims anything about.

   It used to be degenerate, and a run that had already solved was then lost at
   the output stage — which is not a corner case for free boundary, where the
   half-disc reaching the axis cannot come from ``MakeCartesian2D`` and the mesh
   is *always* a file. See ``tools/mesh/README.md``.

.. warning::

   ``File`` **still gives up something on the curved path.** The box bounds are
   what set the search length for the transfer paths of ``[boundary.shape]``,
   and a mesh file supplies none — so a file plus a shape is not a configuration
   to reach for. A file with no shape, which is the free-boundary case, is fine.

``[mesh.generate]``
-------------------

The mesh as **this file's own build product** rather than as an input. With
this block present, ``File`` is where a generator *writes* and where the solve
then reads — relative to the working directory, since it is the run's product —
and ``meq-run`` — :doc:`running` — is the one command that does both.

MEQ links MFEM and not gmsh, deliberately (``tools/mesh/README.md`` has the
reasoning; the short form is that the coupling between MEQ and a mesher is a
*file*). So ``meq`` does not run the generator. What it does is print the
command the block describes:

.. code-block:: sh

   meq --mesh-command ../../source/examples/diverted-tokamak-generated.toml

and **refuse to solve** such a configuration unless the caller passes
``--mesh-ready`` to say the mesh has been made from it. Without that refusal an
edited geometry is answered from the previous geometry's mesh, at full order,
with every printed number looking exactly as it should.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Tool``
     - *required*
     - Which generator. ``"halfdisc"`` is the only one — ``tools/mesh/halfdisc.py``,
       a semicircle reaching :math:`R = 0` exactly with the conductors
       fragmented in. Naming it is what makes the block recognisable at all.
   * - ``Radius``
     - *required*
     - The **disc's** radius, metres. Not :math:`\Gamma` — see the warning below.
   * - ``Size``
     - *required*
     - Background element size, metres.
   * - ``Order``
     - ``1``
     - Geometric order. Above 1 the arc's mid-edge nodes are placed on the true
       circle rather than on the chord, and the axis stays exact.
   * - ``CoilSize``
     - *the background* ``Size``
     - Element size inside the conductors.
   * - ``PlasmaRMin``, ``PlasmaRMax``, ``PlasmaZMin``, ``PlasmaZMax``
     - *none*
     - A box to refine inside, in the same four-bounds form ``[mesh]``'s own box
       uses. All four go together with ``PlasmaSize`` or ``SizeFromSource``.
   * - ``PlasmaSize``
     - *none*
     - Element size in that box.
   * - ``SizeFromSource``
     - ``false``
     - **A mirror's element sizes computed from its own source**, in
       ``PlasmaSize``'s place, for the error ``[accuracy] Target`` asks of
       :math:`\psi` over the flux between the labels:
       :ref:`configuration-size-from-source`.
   * - ``LimiterR``, ``LimiterZ``, ``LimiterRadius``
     - *none*
     - A circular limiter **fragmented into** the geometry, so its edges are mesh
       faces, written as element attribute 20 — which is what
       ``[boundary.limiter] SurfaceAttribute`` reads.
   * - ``Vessel``
     - *none*
     - A closed vessel polygon, alternating :math:`R` and :math:`Z` in metres,
       **fragmented into** the geometry so its edges are mesh faces. Everything
       inside :math:`\Gamma`, outside this and not a conductor takes element
       attribute **30**, which ``[source] ExcludeAttributes`` can then name as a
       region that can never be plasma. At least three points, every
       :math:`R \ge 0`, and a non-zero area. It is **not** confinement:
       ``psi_bnd`` is what confines the plasma, and this covers the one case
       connectivity cannot settle — several O-points across a saddle.
   * - ``Transition``
     - *four background sizes*
     - Width of the graded transition out of a refined region, metres.
   * - ``Check``
     - ``true``
     - Re-read the written file and assert MEQ's preconditions on it: that
       :math:`R` reaches 0 **exactly**, that :math:`\Gamma` and the axis are the
       outer boundary and nothing else, and that each coil attribute covers its
       rectangle.
   * - ``Symmetric``
     - ``false``
     - Mesh :math:`z \ge 0` and **reflect it**, so the mesh is exactly
       mirror-symmetric about :math:`z = 0`. This is what makes
       ``[solver] UpDownSymmetry`` usable: that projection averages every
       degree of freedom with the one at its own reflection, and gmsh's
       triangulation of a symmetric geometry is *not* symmetric — it picks a
       diagonal and picks freely. The generator **refuses** this on a geometry
       that is not itself mirror-symmetric — an unpaired conductor, a limiter
       off the midplane, a vessel outline that is not its own image — rather
       than reflecting your machine into a different one. ``Plasma*`` is the
       exception and may be asymmetric: it is a size field, not geometry, so
       the meshed half is refined as asked and the other half gets the
       reflection. **Beside a mirror's** ``SupportShape = "box"`` it is how to
       pose an up-down symmetric mirror on a mesh that is too: the box's two
       ends, the planes :math:`z = \pm` ``AxialEdge``, are each other's image,
       so the end above the midplane is meshed and the one below is its
       reflection, with the vacuum beyond it. On an asymmetric triangulation
       the field's part odd in :math:`z` is the mesh's error alone, and it
       converges unevenly from one mesh to the next; a symmetric mesh has
       none. The coils must pair about :math:`z = 0`, as for any machine.
   * - ``AlignPlasma``
     - ``false``
     - **Fragment the** ``Plasma*`` **box into the geometry**, so its four edges
       are element faces and uniform refinement keeps them so. Requires the
       ``Plasma*`` box, inside the disc, and under ``Symmetric`` symmetric about
       :math:`z = 0` — aligned, the box is geometry rather than a size field.
       **Beside a mirror's** ``[source] SupportShape = "box"`` it is
       **required**, ``PlasmaZMin`` and ``PlasmaZMax`` must be exactly
       ``-AxialEdge`` and ``AxialEdge``, and it aligns the support's **ends**
       instead of the rectangle: each end is the plane
       :math:`z = \pm` ``AxialEdge`` as element faces from the axis through
       ``PlasmaRMax`` out to the arc, so no element straddles it anywhere; the
       vacuum beyond the ends is element attribute 40, and the plasma's source
       is kept off it by element. The rectangle remains the refined region.
   * - ``AlignConductors``
     - ``false``
     - **Fragment the** ``[[coils]]`` **rectangles into the geometry as
       geometry only**, under a subtracting ``[conductors] Model``: their edges
       become element faces, with no coil attribute and no ``CoilSize``
       grading, and the solve still sees no source there. It changes no
       answer — the subtracted copper is vacuum to the remainder equation — and
       buys whole conductor cells in the element record, where an unaligned
       mesh has cells the copper only partly fills. Off by default, since the
       point of subtracting is a mesh that need not resolve the conductors;
       its price is a few per cent more elements, measured on the shipped
       mirror and ``limited-tokamak-filament`` — measure it on your own
       machine. Refused under ``Model = "meshed"``, which already fragments
       every rectangle in.

.. _configuration-size-from-source:

.. rubric:: ``SizeFromSource``: a mirror's mesh sized from its own profiles

``PlasmaSize`` is one number for the whole plasma box, and a mirror's source is
nowhere near uniform in it. With ``SizeFromSource = true`` MEQ evaluates the
file's own source on the coils' vacuum field, before any solve, and asks for
small elements where the source changes quickly and large ones where it does
not. The same accuracy then takes fewer elements, and a run asks for an accuracy
rather than a size:

.. code-block:: toml

   [mesh.generate]
   Tool = "halfdisc"
   Radius = 3.4
   Size = 0.4
   PlasmaRMin = 0.0
   PlasmaRMax = 0.75
   PlasmaZMin = -1.5
   PlasmaZMax = 1.5
   SizeFromSource = true
   AlignPlasma = true

   [accuracy]
   Target = 1.0e-3

``Target`` is the largest error of :math:`\psi`, relative to the flux between
the two labels. The relation is calibrated with a margin of two on a family of
mirrors at one machine's proportions, for targets of 1e-5 and looser; it is not
a bound, and below 1e-5 expect to miss it. Compare against a
smaller ``Target`` on your own case.

* **Choose the degree for the target**: 2 at 1e-3, 3 at 1e-4, 4 below. Elements
  are never smaller than a twentieth of the labels' separation at
  :math:`z = 0`, and where that is reached the generator prints that the mesh
  may miss its target and that a higher ``PolynomialDegree`` is what reaches it.
* **It sizes for** :math:`\psi`. The derivatives of what the field lines
  deliver, :math:`\partial B/\partial\psi` above all, converge more slowly:
  judge those on their own.
* ``meq --mesh-command``, and so ``meq-run``, writes the sizes to
  ``<File>.sizes`` beside the mesh and names them by a digest in the command, so
  editing a profile in its own file makes ``meq-run`` make the mesh again.
* **Newton stops at a hundredth of** ``Target``, relative, where the file gives
  neither ``NewtonRelativeTolerance`` nor ``NewtonAbsoluteTolerance``, in
  ``meq`` and ``meq.Equilibrium``. A ``meq.Session``, an adaptive loop, a
  ``q``-driven or an inverse solve keep ``[solver]``'s.
* A session whose contents are handed to it is sized by the profiles in its
  file.

It needs a normalised source with ``SupportShape = "box"``, ``[[coils]]``,
``[boundary.electrode]`` and ``[boundary.limiter]`` as points,
``AlignPlasma = true``, ``PolynomialDegree`` of at least 2 and an
``[accuracy] Target``, and is refused without any of them, or beside
``PlasmaSize``. A tokamak's normalised flux is not known before its solve, so it
has no such mesh.

.. note::

   **The conductors are not repeated here, and that is the point.** The
   generator's ``--coil`` rectangles are derived from the ``[[coils]]`` blocks,
   in file order — which is the order ``halfdisc.py`` assigns its ``10 + i``
   element attributes in. So a machine's conductors are written once.

   That is not tidiness. FB-2 measured what meshing *to* a conductor is worth
   against cutting through it — rates of 1.99 / 2.88 / 3.01 aligned, against
   1.33 / 1.27 / 1.09 cut — so a coil the mesh is not aligned to costs a full
   order, silently. Deriving one list from the other makes that unreachable rather than
   unlikely, and it aligns the mesh to the rectangle ``meq::Coil``'s quadrature
   uses *to the last bit*, which a hand-copied command line cannot be.

   The two conventions differ and MEQ's is what the file carries: ``[[coils]]``
   is a centre and half-extents, ``halfdisc.py`` takes a corner and two extents,
   and the refined box is four bounds here and a corner plus extents there. The
   driver converts. One file does not get to hold two meanings of four numbers.

``examples/diverted-tokamak-generated.toml`` is the worked example for a
tokamak, and ``examples/mirror-rotating.toml`` for a mirror, whose
``AlignPlasma`` meshes the support's ends to the arc. **Its
``PlasmaSize`` and ``PolynomialDegree`` are the cheapest that put the labels
within 5e-7**: at ``k = 2`` and 0.02 both sit within 3e-7 of a refined
reference, in about forty seconds on four threads, where 0.1 is 2e-5 and
6e-4 off (``MEASUREMENTS.md`` M-494, M-498); the three-species mirror takes
0.035 (M-498).
``[adaptivity]`` does not reach those labels cheaper on a mirror: its
estimator refines the plasma's current peak and not the points the labels
are read at.

.. warning::

   **``Radius`` is the disc and not** :math:`\Gamma`, and it is easy to read
   them as one number. :math:`\Omega_h` is cut *from* the generated mesh as the
   elements lying inside ``[boundary.exterior] Radius``, so the arc gmsh draws
   is the background's outer edge and :math:`\Gamma` is the smaller semicircle
   inside it. The two are checked against each other at parse time, before gmsh
   runs.

.. note::

   Two more things become parse errors once the mesh's geometry is in the file,
   each of which otherwise costs a mesh generation to discover: a
   ``[boundary.limiter] SurfaceAttribute`` naming a region this mesh will not
   carry — which at the solve reads *"psi_bnd = max psi_h over the empty set"* —
   and a limiter circle through the axis.

``[discretisation]``
--------------------

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``PolynomialDegree``
     - *required*
     - The degree :math:`k` of all three HDG spaces. The source papers report
       :math:`k = 1` to :math:`5`; beyond about 5, or eight refinements,
       round-off dominates and a table that flattens there is behaving
       correctly.
   * - ``Tau``
     - ``1.0``; ``3.0`` beside a box support
     - The HDG stabilisation, positive: :math:`\tau` in :math:`\mathrm{m}^{-2}`
       under ``TauScaling = "constant"``, and :math:`\tau_0` in
       :math:`\tau = \tau_0/\max(R, R_f)`, in :math:`\mathrm{m}^{-1}`, under
       ``"diffusion"``. Optimal order needs only :math:`\tau = O(1)`. Beside
       ``[source] SupportShape = "box"`` it is **refused without**
       ``TauScaling``, which there would decide whether it is :math:`\tau` or
       :math:`\tau_0`, a factor :math:`1/R` apart; ``"diffusion"`` alone takes
       the mirror's 3.0, ``"constant"`` alone the constant 1.0. See
       :ref:`formulation-tau` before changing it.
   * - ``TauScaling``
     - ``"constant"``; ``"diffusion"`` beside a box support
     - ``"constant"`` or ``"diffusion"``: whether :math:`\tau` is ``Tau`` or
       ``Tau`` times the diffusion coefficient :math:`1/R`, floored at
       ``TauFloorRadius``. Anything else is refused, and so is
       ``"diffusion"`` on a mesh reaching :math:`R < 0`. It changes the
       discretisation, so the answer at a fixed mesh. A mirror —
       ``[source] SupportShape = "box"`` — defaults to
       :math:`\tau = 3/\max(R, 0.1\,\mathrm{m})`, and every other run to the
       constant :math:`\tau = 1`. See :ref:`formulation-tau`.
   * - ``TauFloorRadius``
     - ``0.1``
     - :math:`R_f`, in metres, in :math:`\tau = \tau_0/\max(R, R_f)`: the
       radius below which the diffusion-scaled :math:`\tau` stops growing.
       Positive; zero, the unbounded :math:`\tau_0/R`, is refused, because it
       costs the flux half an order on a mesh reaching :math:`R = 0`. Refused
       too under a constant :math:`\tau` — ``TauScaling = "constant"``, or
       ``TauScaling`` absent from a run whose support is not a box — since a
       constant :math:`\tau` never reads :math:`R`. It matters only where the
       mesh comes within :math:`R_f` of the axis. See :ref:`formulation-tau`.
   * - ``TauFollowsReaction``
     - 10 on the host when the file sets no ``Tau``, ``TauScaling`` or
       ``TauFloorRadius``; off under ``--device`` and beside a Solov'ev
       source
     - A margin :math:`\theta > 0` that raises :math:`\tau` where the
       source's reaction :math:`c = (1/R)\,\partial F/\partial\psi` would
       otherwise make one element's local problem singular:
       :math:`\tau = \max(\tau_b, \theta\,c^+\,|K|/((k+1)|\partial K|))` at
       every face point, :math:`\tau_b` the stabilisation the keys above
       give, :math:`c` read at the iterate's own :math:`\psi`, so
       :math:`\tau` follows the solve and Newton stays quadratic. Where
       :math:`\partial F/\partial\psi` reads a profile table's curvature
       — a rotating source's, whose :math:`F` spends two derivatives of its
       profiles — :math:`c` reads the curvature's continuous interpolant
       through the table's knots, since a Hermite table's own curvature
       jumps at every knot and :math:`\tau`, and the residual, would jump
       with it as the iterate crossed one; :math:`F` and its Jacobian read
       the table as it is. Where the reaction is weak :math:`\tau` is
       :math:`\tau_b` exactly. It changes the discretisation where it binds,
       so the answer at a fixed mesh.
       Beside ``CutRule = true``, the default wherever the plasma has an edge, each
       face point reads :math:`c` as the cut rule classifies that point, so
       :math:`c` is zero on the part of a cut element outside the plasma, at
       both of a box's labels and at its throat. A :math:`q`-driven run
       (``SafetyFactorFile``) takes it too: the loop differentiates :math:`q`
       along its tangents' :math:`\psi^*` and :math:`q^*`, which carry
       :math:`\tau`'s own derivative. Refused if not positive, beside a
       Solov'ev source (no reaction), and under ``--device``, where parts of
       the solve would run as host
       loops. **So the host and the device defaults differ**: a run with no
       ``Tau`` key takes :math:`\theta = 10` on the host and the fixed
       :math:`\tau` under ``--device``, and the two answers differ wherever
       the following :math:`\tau` binds; a comparison of host against device
       sets ``Tau``, or runs both under ``--device`` (``--device cpu``
       included). The 10 is an empirical margin, not a derived one: see
       :ref:`formulation-tau`. Under any fixed :math:`\tau` a converged answer
       with an element past the fold criterion is refused with exit 2, and
       this key is the remedy.
   * - ``CutRule``
     - ``true`` wherever the plasma has an edge: beside a box support, and
       beside a normalised source confined to the plasma; ``false``
       otherwise
     - Whether the plasma's edge is integrated **exactly**, on each element
       the edge cuts, or on the element's fixed quadrature rule with the
       source switched off point by point. A discretisation choice: the two
       are discretisations of the same equilibrium and converge to it
       together, the exact rule at the edge's own rate where the source jumps
       there. Beside ``[source] SupportShape = "box"`` it defaults to
       ``true``, both of the box's labels edges; beside a one-sided support
       confined to the plasma (``ConfineToPlasma = true``, ``Normalised =
       true``) it defaults to ``true``, the plasma's edge at
       :math:`\psi_b`. Where there is no edge to cut ``true`` is refused.
       Beside ``[boundary.xpoint]`` the cut rule takes a fixed :math:`\tau`
       (``TauFollowsReaction`` is refused there). Under ``--device`` the exact rule runs
       on the device for an ``"mhd"`` source; ``true`` is **refused** there
       for a rotating source, which has no device form, and beside
       ``SafetyFactorFile``: run those on a device with ``CutRule = false``.
       An element both labels cut is not integrated, and one that a label
       cuts into more than one arc where the solve stops unconverged is
       refused: under ``[adaptivity]`` the loop refines either and solves the
       cycle again from the same start; without it the run exits 2 naming the
       elements.
   * - ``LabelReading``
     - ``"potential"``
     - Where a label at a point is read from: :math:`\psi_h` there
       (``"potential"``) or the post-processed :math:`\psi^*` there
       (``"post-processed"``). The labels at a point are
       :math:`\psi_{\mathrm{ax}}` at the located magnetic axis, a zero of
       :math:`q_h`, or at ``[source.axis]`` or ``[boundary.electrode]``, and
       :math:`\psi_{\mathrm{bnd}}` at ``[boundary.limiter] R, Z``;
       :math:`\psi_{\mathrm{bnd}}` at an X-point or over a limiter surface
       is read as it is under ``"potential"``. :math:`\psi_h` at a point
       converges at :math:`k+1` with a constant that moves with where the
       point falls in its element, and a normalised source divides every
       profile by :math:`\psi_{\mathrm{ax}}`, so that error is in the source
       and the whole solution carries it; read from :math:`\psi^*`,
       :math:`\psi_{\mathrm{ax}}` and :math:`\psi^*` converge at
       :math:`k+2` on the shipped machines. A discretisation choice: it moves
       :math:`\psi_{\mathrm{ax}}` at a fixed mesh by the label's own error.
       ``"post-processed"`` solves by defect correction, each pass a solve
       whose label rows carry the last pass's :math:`\psi^* - \psi_h` at the
       label's point: 2 to 6 passes on the shipped cases measured, and 1.8 to
       3.5 times the wall time. Refused without ``[source] Normalised = true``,
       where no label is an unknown, and under ``--device``. The choice is
       one of the inputs a restart compares, so a restart at the other
       choice is a changed problem; one at the same choice starts its passes
       from no correction and lands within round-off of the file's
       :math:`\psi_{\mathrm{ax}}`, not on it. Any other value is refused.
       See :ref:`the output's label_reading <output-label-reading>` for
       what the ``.nc`` records.
   * - ``ContentMomentForm``
     - ``"strips"``
     - How a content-driven run cuts each element until a part holds at
       most one of the face-knot basis's knots: ``"strips"``, along the
       level lines between the knots, about one part per element and knot;
       or ``"quadtree"``, four ways at a time, whose parts grow as the knots
       squared. The two are discretisations of the same moments, and differ
       by the rule's own error.
   * - ``ContentMomentInterfaceOrder``
     - from ``[accuracy] Target``
     - The order :math:`m` of the curved element on which a cut part places
       its knot's level set, 1 to 16: 2 at the default target and any
       looser one, more below. ``1`` is the chord through the level set's
       crossings, which misses the moments by about 1.6e-5 at rule order
       8, and 2.4e-6 still at 12 and 16, and the label lines' contents by
       more.
   * - ``ContentMomentOrder``
     - from ``[accuracy] Target``
     - The order of the triangle rule that reads a content-driven run's
       moments (route A: each species' content against the face-knot
       Hermite basis, integrated over the plasma), 1 to 25. Each element is
       cut into strips between the basis's knots, and each knot is placed
       on :math:`\psi_h`'s own level set with a curved interface; this is
       the order of the rule on each piece. Absent, it follows the target:
       8 at the default 5e-7, 6 at any looser target, and one order more
       for each 0.75 decade below 5e-7. A MaNTA coupling (``meq.manta``)
       sets 6 unless its ``[MEQEquilibrium]`` table or this key says
       otherwise. Below 6 the moments' Jacobian is no longer exact, so a
       Newton step converges more slowly. A discretisation choice: it
       moves the delivered contents by the rule's own error. Measure the
       difference against a higher order on your case before relying on a
       low one. In a session (``meq.Session``), this order is the highest
       one: ``select_content_moment_orders()``, which ``meq.manta`` calls
       after its first solve, measures each of the basis's knot intervals
       at the held answer and keeps an interval at order 3 wherever what
       its quadrature moves the delivered profiles and their gradients by
       stays within a tenth of ``[accuracy] Target``. The later solves on
       that mesh read the choice, which ``Session.timings()`` reports.

``[discretisation.cut]``
~~~~~~~~~~~~~~~~~~~~~~~~

The parameters of the exact cut rule at the plasma edge, which integrates the
source over the plasma's part of each element the edge
:math:`\psi_h = \psi_{\mathrm{bnd}}` cuts, the edge read from the element's own
:math:`\psi_h`. ``[discretisation] CutRule`` says whether the rule is on; these
keys set the rule the solver holds, and move an answer only where it is. A
value the rule cannot build is refused when the solver is made. Each key is
optional, and an absent one is derived as its row says.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``InterfaceOrder``
     - from ``InterfaceTolerance`` and :math:`k`
     - The order :math:`m` of the interface element that represents the edge
       inside an element, at least 1 and at most 16. At :math:`k = 1` the edge
       is a straight line and the default is 1, exact. Above, the default is
       the order whose interface element reaches ``InterfaceTolerance`` on a
       well-resolved edge: it grows with the tolerance's digits, from
       :math:`k` at a loose target to :math:`2k + 4` at
       :math:`10^{-12}`. Where ``InterfaceTolerance``'s default is held at the
       precision's floor -- single precision at every target -- the default
       is :math:`2k + 4`, so the edge sits far under the floor. A lower order leaves the rule to subdivide the
       element until the edge is resolved, which costs far more; so with this
       key given and ``InterfaceTolerance`` not, the tolerance is loosened to
       what the given order reaches. From :math:`k = 7` a tight target's
       default is above 16, and the key must be given. Under ``OrderLadder``
       this default is the order an element takes only where no lower one
       will do; a given order is every cut element's.
   * - ``OrderLadder``
     - ``false``
     - Whether each cut element takes the lowest interface order, from
       :math:`k` up, whose interface element meets ``InterfaceTolerance`` on
       that element without subdividing it, and the ``InterfaceOrder``
       default only where none below does. Every order is held to the same
       tolerance, so each element's accuracy is the default's; a gently
       curved edge is integrated with fewer points, and a strongly curved one
       climbs. ``false`` is the default order on every cut element. A given
       ``InterfaceOrder`` fixes the order, and this key then does nothing; so
       does a default ``InterfaceTolerance`` at the precision's floor — in
       single precision, and in double at a ``[accuracy] Target`` below about
       :math:`2.8\times 10^{-11}` — where a lower order would be held to less
       than the target asks. Off by default because the order is chosen from
       the iterate: where an element's choice changes, the discretisation
       jumps with it, and a Newton step across that jump can stall short of
       the requested tolerance. ``true`` is honoured on the host and under
       ``--device``, where the device route builds the lowest order only and
       hands every element that climbs back to the host.
   * - ``VolumeDegree``
     - :math:`2k + 4`, more at a tight target
     - The polynomial degree the volume rules on either side of the edge
       integrate exactly where the interface element is exact, not negative.
       The default is the degree of the rule on an uncut element; at a
       ``[accuracy] Target`` below 5e-7 it is two more degrees a decade. Unset,
       the rules take the points that reach the interface's own order at that
       degree, whose error is below that of the uncut neighbours' rule; a
       degree given here is integrated exactly through the curved interface
       element, at three to five times the points a direction. Give
       :math:`2k + 4` to ask whether the difference matters in your case.
   * - ``MaximumDepth``
     - 24 in double, 9 in single
     - How many times an element whose cut the construction cannot take — an
       edge cut twice, a closed curve inside, a tangency — is subdivided, not
       negative. The default is the depth at which a child is 16 machine
       epsilons of the element. A level set that touches zero along a curve
       is refused once more than 36 times this many children reach the depth.
   * - ``InterfaceTolerance``
     - :math:`\mathrm{Target}/(20\sqrt{2})`, at least
       :math:`\max(10^{-12}, 64\epsilon)`
     - How far, in the element's reference length, the interface element may
       lie from the edge before the element is subdivided, positive; ``inf``
       switches the check off. The default keeps each cut element's integral
       within a tenth of ``[accuracy] Target`` of itself: the area the edge
       can mislay is the tolerance times the edge's length, at most
       :math:`\sqrt{2}` of a reference triangle of area :math:`1/2`, and the
       source jumps across it by at most its own size.

``[source]``
------------

``Type`` is required, and the accepted keys depend on it — so ``Normalised``
under a Solov'ev source is an unknown key, not an ignored one.

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - ``Type``
     - 
   * - ``"soloviev"``
     - :math:`F = -\left((1-A)R^2 + A\right)`, independent of :math:`\psi`. The
       problem is linear and Newton converges in one step.
   * - ``"mhd"``
     - :math:`F = \mu_0 R^2 p'(\psi) + (gg')(\psi)`, from two tabulated
       profiles.
   * - ``"manufactured"``
     - The nonlinear manufactured solution of
       :cite:t:`SanchezVizuetSolano2019`, whose :math:`\psi`-dependence is
       linear, quadratic and exponential.
   * - ``"rotating"``
     - A rotating multi-species plasma. See :doc:`rotation`.

``Type = "soloviev"``
~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``A``
     - *required*
     - Dimensionless, with the flux normalised so that :math:`A + C = 1`. The
       NSTX benchmark uses ``-0.52``.

``Type = "mhd"``
~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``PPrimeFile``
     - *required*
     - Path to tabulated :math:`\mathrm{d}p/\mathrm{d}\psi`. See
       :ref:`profiles-file-format`.
   * - ``GGPrimeFile``
     - *required*
     - Path to tabulated :math:`g\,\mathrm{d}g/\mathrm{d}\psi` — what EQDSK
       calls ``FF'``. **An alternative to** ``SafetyFactorFile``; naming both is
       refused.
   * - ``SafetyFactorFile``
     - —
     - Path to a tabulated **target** :math:`q(\Psi)`, which makes
       :math:`g\,\mathrm{d}g/\mathrm{d}\psi` an **output** of the run rather
       than an input. Requires ``Normalised = true`` and **exactly one** of
       ``R0B0``, ``ToroidalFlux`` and ``PlasmaCurrent``. See
       :ref:`configuration-q-driven`.
   * - ``R0B0``
     - —
     - :math:`g = R B_\phi` on the boundary, in T m — the vacuum field the TF
       coils set. One of the three scale pins of ``SafetyFactorFile``, and
       refused without it. Positive.
   * - ``ToroidalFlux``
     - —
     - :math:`\Phi_\mathrm{edge}`, the toroidal flux inside the boundary, in
       Wb — VMEC's ``PHIEDGE`` — held as the solved equilibrium's own
       :math:`\int g/R\,\mathrm{d}A`. One of the three scale pins of
       ``SafetyFactorFile``, and refused without it, and refused beside
       ``[boundary.limiter]`` or ``[boundary.xpoint]``.
   * - ``ToroidalKnotCount``
     - derived
     - Beside ``SafetyFactorFile`` only, at least 6: the knots :math:`g^2` is
       carried at. Absent derives it from the mesh and the polynomial degree,
       about two flux surfaces per element across the minor radius, between
       6 and 128; given, it is used as it stands, which is how a run raises
       it past 128.
   * - ``ToroidalFieldGuess``
     - —
     - **Required with** ``SafetyFactorFile`` beside ``ToroidalFlux`` or
       ``PlasmaCurrent``; refused beside ``R0B0``, where the loop opens at
       :math:`g = R_0 B_0`. The constant :math:`g = R B_\phi` the loop opens
       at — a machine's vacuum :math:`R_0 B_0`.
   * - ``PPrimeScale``, ``GGPrimeScale``
     - ``1.0``
     - Constant multiplying the table as read, so unit conversion needs no edit
       to the file.
   * - ``Mu0``
     - SI :math:`\mu_0`
     - Vacuum permeability on the :math:`R^2 p'` term. Set to 1 for a run in
       normalised units.
   * - ``Normalised``
     - ``false``
     - The tables are functions of :math:`\Psi = \psi/\psiax` rather than of
       :math:`\psi`. See :doc:`normalised_flux`.
   * - ``PsiAxis``
     - —
     - **Required when** ``Normalised = true``, **refused otherwise** — and
       refused beside ``SupportShape = "box"``, whose inner label starts at
       the electrode's flux (:ref:`configuration-electrode`). A starting guess
       for the Newton iteration, not a scale factor. Must be finite and
       non-zero.
   * - ``ConfineToPlasma``
     - ``false``
     - :math:`F` and :math:`\partial F/\partial\psi` are **zero outside the
       plasma**, so the plasma's *support* moves with the solution instead of
       being the whole domain. The plasma is the **connected** region of
       :math:`\Psi > 0` containing the magnetic axis, found by a flood fill over
       the mesh's element adjacency: a level of :math:`\psi` can cut the domain
       into several pieces, and the ones that do not contain the axis are
       pockets rather than plasma. **Refused unless** ``Normalised = true``,
       since the test is on :math:`\Psi`. See the note below on profiles
       that do not vanish at the edge.
   * - ``ExcludeAttributes``
     - ``[]``
     - Mesh **element attributes** that can never be plasma, whatever the flux
       says there — the far side of a vessel wall, a port, a pocket the mesh
       carries for the coils' sake. ``psi_bnd`` already confines the plasma and
       the connectivity fill already separates the lobes of :math:`\Psi > 0`
       that a level set leaves joined; what neither can do is know that a lobe
       is *behind a wall*, which matters where several O-points sit across a
       saddle. An attribute rather than a polygon because the support is
       re-decided on every residual evaluation and a vessel does not move.
       ``[mesh.generate] Vessel`` is how to produce one, as attribute ``30``.
       **Refused unless** ``Normalised = true``, and an attribute this mesh does
       not carry is **refused** rather than ignored: a silently empty exclusion
       would converge, report nothing unusual, and describe a machine with a
       current channel behind its own wall.
   * - ``SupportShape``
     - ``"one-sided"``
     - What ``ConfineToPlasma`` confines the source to. ``"one-sided"`` is the
       tokamak's :math:`\Psi > 0`. ``"box"`` is a **magnetic mirror's**:
       :math:`0 < \Psi \le 1` between two labels, and
       :math:`|z| \le` ``AxialEdge``. Requires ``ConfineToPlasma = true``,
       ``AxialEdge``, the inner label at the electrode,
       ``[boundary.electrode] R, Z`` (:ref:`configuration-electrode`), and the
       outer one at ``[boundary.limiter] R, Z``. See
       :ref:`configuration-mirror-support`.
   * - ``AxialEdge``
     - —
     - **Required with** ``SupportShape = "box"``, **refused otherwise.** The
       throat, in metres from :math:`z = 0`: a prescribed cutoff of the
       support, finite and positive.
   * - ``ThroatWarningRatio``
     - 0.1
     - Beside ``SupportShape = "box"`` only, positive. Every box run prints
       :math:`\mu_0 a |j_\phi| / B` on the throat's faces,
       :math:`a = |B|/|\nabla B|`: the plasma current there against the
       field's own scale. The box's edges end on the throat as if
       :math:`\nabla \times B \approx 0` there, and the run warns when the
       ratio exceeds this threshold. A modelling tolerance, not a numerical
       one, and not derived: 0.1 is the user's chosen default, to be
       tightened once real mirror runs show what a throat carries. Set it to
       what your problem can bear.
   * - ``MidplaneGaugeKnots``
     - ``0``
     - A rotating box's only: the knots of the midplane crossing
       :math:`R_0(\Psi)` the Newton carries as border unknowns, under either
       midplane gauge. ``0`` is 32, the measured default; given, at least 4.
       More resolve the crossing's interpolant further and cost one more
       backsolve a step each.

.. note::

   Profile paths are resolved against the **directory the configuration file
   lives in**, not against the working directory of the run; see
   :ref:`configuration-paths`.

.. note::

   **A profile that does not vanish at the plasma edge**, :math:`p'(0) \ne 0`,
   makes the source *jump* across the plasma boundary. On the exact cut rule,
   the default beside ``ConfineToPlasma = true``
   (``[discretisation] CutRule``), the Jacobian carries the moving edge's
   derivative and such a source converges quadratically. On the fixed rule
   (``CutRule = false``) the assembled residual is discontinuous in the
   unknowns and there is no Jacobian to iterate with: measured, it does not
   converge at any degree, on any mesh, from the exact solution, or under
   ``PicardThenNewton``, so there the profile must vanish at the edge, and
   nothing can check that for you — the profile is a table.

   Note also that :math:`\psi_{\mathrm{bnd}}` is zero unless a limiter is
   given.  With ``[boundary.limiter]`` present it is an unknown of the same
   bordered Newton, pinned by :math:`\psi_h` **at the contact point given**,
   and the plasma edge is then *found* rather than pinned at
   :math:`\psi = 0`.

.. note::

   ``ProfileFile``, and ``PPrimeVariable``/``PPrimeFit``/``GGPrimeVariable``/
   ``GGPrimeFit`` beside it, are **reserved** for reading several profiles out
   of one NetCDF file. That is not implemented, and all five are *refused* with
   a message saying so rather than accepted and ignored. The same holds of the
   corresponding keys on every other source type.

``Type = "manufactured"``
~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``R0``
     - *required*
     - The radial **offset** in :math:`\sin(K_r(R + R_0))`. **Not a major
       radius.**
   * - ``Kr``, ``Kz``
     - *required*
     - Radial and vertical wavenumbers.

``Type = "rotating"``
~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``species``
     - *required*
     - An array of tables, written ``[[source.species]]``. Between 2 and
       :cpp:var:`meq::maxSpecies` of them.
   * - ``Omega`` / ``OmegaFile``
     - ``0``
     - Rotation frequency :math:`\omega(\psi)`, as a constant or a table.
       **Giving neither means no rotation**, and the source reduces to the
       static equation.
   * - ``GGPrime`` / ``GGPrimeFile``
     - *required*
     - :math:`g\,\mathrm{d}g/\mathrm{d}\psi`, as a constant or a table.
   * - ``OmegaScale``, ``GGPrimeScale``
     - ``1.0``
     - Scales for whichever form was given.
   * - ``Gauge``
     - ``"midplane"`` beside ``SupportShape = "box"`` with no
       ``ReferenceRadius``; ``"fixed-radius"`` otherwise
     - **Where the electrostatic potential is pinned on each flux surface**, and
       so where each ``Density`` is the physical density: ``"fixed-radius"`` at
       ``ReferenceRadius``, ``"midplane"`` where each surface crosses
       :math:`z = 0`, or ``"vacuum-midplane"`` where the *vacuum's* surface of
       the same :math:`\Psi` crosses it — a fixed curve, so Newton keeps an
       exact Jacobian. Both midplane gauges are a mirror's — refused without
       ``Normalised = true`` and ``SupportShape = "box"`` — and are what keep a
       high-Mach, multi-species mirror's densities within a double.
       ``"vacuum-midplane"`` reads the vacuum as the conductors' own field, so it
       is also refused unless ``[conductors]`` subtracts them and
       ``[boundary] Type = "zero"``, and a run whose profiles leave :math:`F`
       standing at a label of the box on that curve is refused before it
       solves. A mirror's default is ``"midplane"``: a fixed radius need not
       cut every flux surface, and a surface it misses is re-referenced through
       a Boltzmann factor at a radius the surface never reaches. A mirror that
       gives ``ReferenceRadius`` keeps the fixed radius. See
       :ref:`rotation-gauge`.
   * - ``ReferenceRadius``
     - ``1.0``
     - **The fixed-radius gauge's radius**: where the electrostatic potential
       vanishes, and therefore where each ``Density`` is the physical density. A
       constant radius — not the magnetic axis, not a flux-surface average.
       **Refused beside** either midplane gauge, which has no radius to give.
       See :doc:`rotation`.
   * - ``Mu0``, ``Normalised``, ``PsiAxis``, ``ConfineToPlasma``,
       ``ExcludeAttributes``, ``SupportShape``, ``AxialEdge``
     - as ``"mhd"``
     - 

``[[source.species]]``
~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Name``
     - ``"species<i>"``
     - Used in output variable names.
   * - ``Mass``
     - *required*
     - Particle mass in kilogrammes.
   * - ``Charge``
     - *required*
     - :math:`Z_s`: **signed and dimensionless**, not coulombs.
   * - ``Temperature`` / ``TemperatureFile``
     - *required*
     - :math:`T_s` **in joules**, as a constant or a table.
   * - ``TemperatureScale``
     - ``1.0``
     - Scale on whichever was given — this is how a file stays readable, with
       ``1.0`` keV and the conversion in the scale.
   * - ``Density`` / ``DensityFile``
     - *required unless* ``Neutralising``
     - :math:`n_{s0}` in :math:`\mathrm{m}^{-3}`, **on the curve**
       :math:`R = \texttt{ReferenceRadius}` — or, under ``Gauge = "midplane"``,
       **where each flux surface crosses** :math:`z = 0`, and under
       ``"vacuum-midplane"`` where the vacuum's surface of the same
       :math:`\Psi` crosses it.
   * - ``DensityScale``
     - ``1.0``
     - 
   * - ``Neutralising``
     - ``false``
     - This species' density is *derived* from the others by charge neutrality.
       **Exactly one species must set it**, and that species must not carry a
       density.

Cross-key rules, each with its own message: a constant and a file for the same
profile is an error; a ``*Scale`` with nothing to scale is an error; the species
must carry charges of both signs; and ``*Variable``/``*Fit`` keys are reserved
for a facility that does not exist yet and are refused rather than ignored, on
this source type and on every other.

.. _configuration-axis-point:

``[source.axis]`` — :math:`\psi_{\mathrm{ax}}` at a prescribed point
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

By default a tokamak's :math:`\psi_{\mathrm{ax}}` is the flux at the
**located** magnetic axis. This sub-table pins it at a point instead:
:math:`\psi_{\mathrm{ax}} = \psi_h(R, Z)`, the same exact row
``[boundary.limiter] R, Z`` gives :math:`\psi_{\mathrm{bnd}}`. It is a
statement of the **problem** — where the label is read — and not a solver
setting.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``R``, ``Z``
     - *both required*
     - The point, in metres. ``R`` must be strictly positive:
       :math:`\psi(0, z) = 0` exactly, so a label on the symmetry axis would
       pin :math:`\psi_{\mathrm{ax}}` to zero.

**A magnetic mirror has no magnetic axis**, and its inner label is not posed
here but at its electrode, ``[boundary.electrode]``; this sub-table is refused
beside ``SupportShape = "box"``. On a tokamak, pinned at the
located axis it reproduces the default's equilibrium; pinned anywhere else it
is a different equilibrium, and nothing checks that the point is an axis. The
run says so: the magnetic-axis check is **not asked** of a prescribed point,
and the ``.nc`` carries ``axis_constraint = "prescribed point"`` with
``axis_point_r`` and ``axis_point_z`` in place of ``axis_normalised_flux``.

It goes under ``[source]`` because :math:`\psi_{\mathrm{ax}}` enters only
through the source's normalisation, beside ``PsiAxis``, its starting value —
which stays required. **A sub-table, so every key written after its header
belongs to it** until the next header; a ``[source]`` key written there by
mistake is refused by name.

Refused without ``Normalised = true``, and refused at the same point as
``[boundary.limiter] R, Z``, where the span would be zero.

.. _configuration-mirror-support:

A mirror's support: ``SupportShape = "box"``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A mirror's plasma is an **annulus between two prescribed flux surfaces**: the
inner label :math:`\psi_{\mathrm{inner}}`, the flux at the limiting electrode
``[boundary.electrode] R, Z``, and the outer label :math:`\psi_{\mathrm{bnd}}`
at ``[boundary.limiter] R, Z``. Its span
:math:`\psi_{\mathrm{inner}} - \psi_{\mathrm{bnd}}` is **negative** — the
inner label is the smaller flux — and nothing about that needs a key, since
:math:`\Psi` is written in the span itself. What does need one is the
support's shape: :math:`\Psi > 0` alone would admit everything inside the
inner surface down to :math:`R = 0` and, beyond the throat, the expander.
``SupportShape = "box"`` adds :math:`\Psi \le 1` and
:math:`|z| \le` ``AxialEdge``.

.. code-block:: toml

   [source]
   Normalised = true
   ConfineToPlasma = true
   SupportShape = "box"
   AxialEdge = 1.5                    # no PsiAxis: it is refused here

   [boundary.electrode]               # the inner label, psi_inner
   R = 0.1
   Z = 0.0

   [boundary.limiter]                 # the outer label
   R = 0.35
   Z = 0.0

``examples/mirror-rotating.toml`` is the worked example, and
:doc:`rotation` explains it.

.. warning::

   **A source that does not vanish at a label costs order.** :math:`\Psi = 1`
   is an edge of the box as well as :math:`\Psi = 0`. On the exact cut rule,
   the box's default (``[discretisation] CutRule``), a jump of :math:`F` at a
   label is integrated exactly and the Newton Jacobian carries the label's edge
   term, so Newton stays quadratic, and what the jump costs is the order:
   :math:`\psi_h` at :math:`\min(k+1, j+1.5)` for :math:`F \sim t^j` at the
   label, :math:`j = 0` for a jump. With ``CutRule = false``, as a rotating box
   runs under ``--device``, the Jacobian has no edge term for a jump, and the
   vacuum-midplane gauge refuses a profile set whose :math:`F` stands at a
   label (:doc:`rotation`). Let the source vanish at the labels to keep the
   design order, or continue the profiles past them (below).

**Continuing the profiles past the labels: ``[source.extension]``.** A
rotating box's option, off by default. Where :math:`F` would jump at a label
it continues the profiles past it to zero, so :math:`F` is continuous there
and vanishes smoothly at the extension's end; the labels, and the profiles on
:math:`0 \le \Psi \le 1`, are unchanged. It is a modelling choice, not a
numerical one: :doc:`rotation` (*Continuing the profiles past the labels*)
says what it changes.

.. code-block:: toml

   [source.extension]
   Type = "smooth"        # "none", the default, is today's box
   LabelOrder = 1         # match value and slope at the label (1 to 3)

.. list-table::
   :header-rows: 1
   :widths: 20 12 68

   * - Key
     - Default
     - Meaning
   * - ``Type``
     - ``"none"``
     - ``"smooth"`` turns it on. Beside a box support only.
   * - ``JumpThreshold``
     - ``[accuracy] Target``
     - It acts at a label where :math:`\max |F|/R` there exceeds this times
       its peak, per profile where its slope (temperatures, ``Omega``) or its
       value (densities) exceeds this times its own scale. Where it acts at
       neither label the run is the one without the key, bit for bit, and the
       run prints what it decided at each label.
   * - ``LabelOrder``
     - 1
     - :math:`\ell`: the profile's Taylor continuation at the label to this
       order, 1 to 3, so the label is :math:`C^\ell`.
   * - ``ZeroOrder``
     - 4
     - :math:`m`: a density reaches zero at this order, 2 to 5.
   * - ``Width``
     - 0.1
     - In :math:`\Psi`, the cap on the ramp at the outer label, if it acts
       there. A falling density's ramp is its own slope's width, its value
       over its slope at the label, smoothly capped at this; a flat one ends
       at exactly this. The cap is smooth so that the ramp moves
       continuously as the slope goes to zero.
   * - ``InnerWidthFraction``
     - 1/3
     - The cap at the inner label, as a fraction :math:`f` of the room the
       ``[[coils]]``' vacuum field leaves between it and the axis:
       :math:`f(\Psi_\mathrm{ax,vac} - 1)`, with
       :math:`\Psi_\mathrm{ax,vac} = \psi_\mathrm{bnd}/(\psi_\mathrm{bnd} -
       \psi_\mathrm{inner})` of the vacuum at the two label points
       (:math:`\psi = 0` on :math:`R = 0`), read before the solve. In
       :math:`(0, 1)`. The plasma shrinks that room, and :math:`1 - f` is
       the share it may shrink by before a flat density's zero passes the
       axis. A sloped ramp wider than the cap is shortened to about it, and
       the mesh must then resolve the shorter ramp to converge at the
       extension's order there.
   * - ``Blend``
     - 0.5
     - The fraction of the label's height the rounding to zero acts over,
       in :math:`(0, 1]`.
   * - ``TemperatureFloor``
     - 0.5
     - A temperature falls to this fraction of its label value and holds, in
       :math:`(0, 1)`.
   * - ``QuadratureExtraOrder``
     - 4
     - Where the extension acts the source is integrated on the fixed rule,
       of order :math:`2k` plus this. Measured, the rule's error across the
       extension's kinks falls with the element size and not steadily with
       this order, so the default is the cheapest order measured and the
       accuracy near the extension's zeros is a matter of resolution there;
       measure it on your case. :math:`2k` plus it is at most 25, the
       highest order of MFEM's triangle rules that are exact with positive
       weights.
   * - ``MinimumWidth``
     - none (off)
     - Opt-in, with no default. Given, a density falling past a label more
       steeply than its value over this width relaxes its slope towards a
       ramp about this wide, and never steepens. Absent, a falling
       density's ramp is its slope's. ``LabelOrder = 1`` only.

Where it acts at a label, the source is integrated on the fixed rule in place
of a box's exact cut rule (the run says so), since the exact rule cuts at the
labels, where the extension makes :math:`F` continuous, and not at the
extension's zeros; a ``CutRule = true`` the file writes is refused there.
Where it acts at neither label the box's default stands. Under
``Gauge = "midplane"`` or ``"vacuum-midplane"`` an inner extension reaching
past the starting state's axis :math:`\Psi` is refused, naming the width that fits;
under the fixed radius the run warns and records it in the ``.nc``
(``plasma_support_past_axis``). Tables handed in by a front end or a
session are extended as files are, decided afresh at each resolve. Refused
under ``--device``.

Beside a content-driven session's contents (route A) the unknowns are
extended at each label where the configuration's tables put a jump in
:math:`F`: each ion's midplane density :math:`N_s` to its zero, :math:`\Omega`
by its Taylor continuation, the electrons by quasineutrality, and the
temperatures as above. That is decided from the inputs alone, never from the
unknowns a resolve starts at, so every start solves the same discrete problem.
``LabelOrder`` is at most 2 there. The contents are
held on :math:`0 \le \Psi \le 1` only, which is MaNTA's
:math:`V'\langle n_s\rangle`. The particles the extension puts past the
labels are a **modelling artefact of the extension, not a conserved
quantity**: the run records them per species as a fraction of that species'
content on :math:`[0, 1]`, in the ``.nc`` (``content_beyond_labels_<species>``)
and in the session's snapshot (``content_beyond_labels``). The support past
each label is fixed at 1.5 times that label's backstop width (a flat
density's zero); a Newton iterate whose density reaches past it is rejected
as a step, so an answer whose density rises past a label that far is not
reached.

**The cutoff is a modelling approximation.** ``AxialEdge`` is prescribed, and
where current still flows at the throat it is a jump in :math:`F`. Every mirror
run reports the current density on the cutoff beside the peak (``axial
cutoff``, and ``axial_cutoff_relative`` in the ``.nc``); no threshold is
calibrated to refuse on. With ``[mesh.generate]`` the cutoff is aligned to,
by ``AlignPlasma``: each end is the plane :math:`|z| =` ``AxialEdge`` as
element faces out to the arc, and the run reports the angle between the field
and the ends' normal beside the throat's source ratio (on the shipped mirrors
about 0.1° where the plasma crosses).

**The exterior must carry no current.** ``[boundary.exterior]`` represents
everything beyond :math:`\Gamma` by current-free modes, so a free-boundary
mirror run also reports how much of :math:`\int |F|/R` its answer would put
beyond :math:`\Gamma` (``source outside Gamma`` on the console,
``source_outside_gamma_fraction`` in the ``.nc``), counting the part of the
support connected to :math:`\Gamma`: the box's labels recur far out on the
midplane, beyond the expander along the same field lines, and that branch is
not the plasma. It warns above :math:`10^{-4}`, where the field that current
makes on :math:`\Gamma` is measured to be at least the truncation error the
mode count was chosen to leave there. The cure is a ``Radius`` beyond the
plasma; the shipped examples read exactly zero.

**The stabilisation defaults to the mirror's.** A box run that gives no
``[discretisation]`` stabilisation key solves at
:math:`\tau = 3/\max(R, 0.1\,\mathrm{m})` — ``TauScaling = "diffusion"``,
``Tau = 3.0``, ``TauFloorRadius = 0.1`` — where every other run keeps the
constant :math:`\tau = 1`. A mirror's plasma sits at small :math:`R`, where the
diffusion coefficient :math:`1/R` is 3 to 10 and a constant :math:`\tau = 1`
lets one element's local problem go singular well below the pressure the
problem itself allows (:ref:`formulation-tau`). Each key the file gives
replaces its own part of the default; ``Tau`` alone is refused, since beside
the box it could mean either :math:`\tau` or :math:`\tau_0`. The two numbers
were chosen by sweeping MEQ's own mirror suites; measure your own mirror before
relying on them.

**Refused beside the box**, each because it would be accepted and do nothing or
poses a problem not measured on a mirror: ``ExcludeAttributes`` (it acts
through the connectivity fill, which the box switches off), ``PlasmaCurrent``,
``SafetyFactorFile``, ``[boundary.limiter] SurfaceAttribute``,
``[boundary.xpoint]``, ``[solver] UpDownSymmetry``, ``TopologyRetry`` and
``BorderRegularisation`` (applied only with an X-point), ``[inverse]`` and
``[output]``'s ``FluxSurfaceCount``, ``FluxAngleCount``, ``FluxInnerCut`` and
``FluxOuterCut`` (a mirror has no closed surfaces about an axis: its
``FluxSurfaces`` are its open field lines, sized by the ``Mirror*`` keys).

**Both labels start at the starting state's flux at their own points** — the
vacuum's on a cold start — and neither is a key. :math:`\psi_{\mathrm{bnd}}`
would otherwise start at zero, where the first span would come out positive and
put the box around the axis; :math:`\psi_{\mathrm{inner}}` is set by where the
electrode is, so a free starting value could only select a branch, and
``[source] PsiAxis`` is refused beside the box. An exact restart from a
``.nc`` (the same mesh and degree) starts both at the file's values instead,
and the midplane gauge's crossings at the file's
``midplane_gauge_crossings``, with the rest of its state. Both midplane gauges are
accepted under adaptivity and ``--device`` and are not yet measured there.

.. _configuration-band-edge:

A mirror's band: the whole plasma
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A transport code coupled to a box mirror solves on the band
:math:`\psi_N \in [0, 1]`, **the whole plasma**: :math:`\psi_N = 0` at the
inner label, the electrode's field line, and :math:`\psi_N = 1` at the outer,
the limiter's. From Python a profile can come on the band as a
``meq.BandTable`` in place of a ``meq.Table`` (the ``meq`` module's own
documentation); its first knot is 0 and its last 1, and the run reads it as it
is. Nothing is invented between a band edge and a label, because there is no
gap.

* **A density or a temperature is positive everywhere on the band**, and a
  band table whose Hermite cubic reaches zero anywhere on it, at a knot or
  between two, is refused, naming the least value and where it is.
  :math:`\omega`'s sign is a direction and is free. In a **content-driven
  session** (route A, where MEQ solves for each species' midplane density
  from its content) the densities are the solve's own unknowns, and a state
  whose density reaches zero on the band is refused as a Newton trial, so the
  line search shortens the step.
* **F jumps at each label** wherever the transport code's boundary values are
  not zero: inside the plasma F is the profiles', outside it is zero. The
  exact cut rule (``[discretisation] CutRule``, a box's default) integrates
  that jump, and Newton's Jacobian carries its edge terms. The jump costs the
  discretisation order, :math:`\psi_h` converging at
  :math:`\min(k + 1, 1.5)` rather than :math:`k + 1`; what that costs in
  elements at a given accuracy is measured case by case, so measure your
  own.
* **The transport code's grid spans the band**, so its boundary values are
  the plasma's values at the labels. They may be small, and they may not be
  zero.

A temperature at zero where a density is not has no Maxwellian, and the
quasineutrality root refuses it by name; where every density of an ordinary
table vanishes with it, the point carries no plasma and no potential is read.
A band table cannot vanish on the band.

.. _configuration-anisotropy:

``[source.anisotropy]`` — a pressure anisotropy
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Puts :math:`\Delta = \mu_0 \sum_s (p_{\parallel s} - p_{\perp s})/B^2` in the
operator, :math:`-\bar\nabla\cdot\bigl((1-\Delta)/R\,\bar\nabla\psi\bigr) = F/R`
(:ref:`rotation-anisotropy`). ``Type`` says where :math:`\Delta` comes from:
``"prescribed"``, a function of the labels and the height, or ``"closure"``, one
species' pressures from a kinetic code.

**Prescribed**, :math:`\Delta` is separable:

.. math::

   \Delta(\Psi, z) = A\, f(\Psi)\, h(z).

.. code-block:: toml

   [source.anisotropy]
   Type = "prescribed"
   Amplitude = -0.3                   # A; default 1
   FluxShapeFile = "delta-psi.dat"    # Psi, f, df/dPsi
   AxialShapeFile = "delta-z.dat"     # z [m], h, dh/dz

.. list-table::
   :header-rows: 1
   :widths: 22 14 64

   * - Key
     - Default
     - Meaning
   * - ``Type``
     - required
     - ``"prescribed"``; ``"closure"`` is below.
   * - ``Amplitude``
     - ``1``
     - :math:`A`, dimensionless, any finite sign.
   * - ``FluxShapeFile``
     - required
     - :math:`f(\Psi)` as a profile table — three columns, :math:`\Psi`,
       :math:`f`, :math:`df/d\Psi`, read as every profile table is — in MEQ's
       normalised flux :math:`\Psi`, **1 at the inner label and 0 at the
       outer**, the variable the mirror's other profiles are in. geq's
       :math:`\psi_n` is :math:`1 - \Psi`: mirror a shape written in it, and
       negate its slope.
   * - ``AxialShapeFile``
     - required
     - :math:`h(z)`, the same format in :math:`z`, metres; its knots must lie
       inside the box, :math:`|z| \le` ``AxialEdge``.
   * - ``DpParDpsin``, ``FastFraction``
     - ``0``
     - geq's ``dp_par_dpsin`` and ``fast_fraction``: accepted at zero and
       refused otherwise: a species' own source term beside its
       :math:`\Delta` is ``Type = "closure"``.

**Each table is zero outside its first and last knot**, as AN-4's closed form
:math:`\delta_0 (4\Psi(1-\Psi))^3 (1 - (z/z_{\mathrm{cut}})^2)^3` is zero
outside :math:`0 < \Psi < 1` and :math:`|z| < z_{\mathrm{cut}}` — so tabulate
:math:`f` on :math:`[0, 1]` and :math:`h` on :math:`[-z_{\mathrm{cut}},
z_{\mathrm{cut}}]`. A table whose end value is not zero puts a jump in
:math:`\Delta` there, which costs the order; let both vanish at their ends,
and :math:`h` before the box's ends, where the run warns otherwise. Relative
paths are the file's, as every table's; ``[source.anisotropy]`` is part of the
restart's input fingerprint, the tables by their bytes.

**A closure** replaces one species' Maxwellian pressures by tables of a
kinetic code's, in :math:`(\Psi, |z|)`, on a ``Type = "rotating"`` source:

.. code-block:: toml

   [source.anisotropy]
   Type = "closure"
   Species = "deuterium"              # whose pressures the tables are
   PinnedSpecies = "electron"         # whose potential energy fixes the gauge
   Fraction = 1.0                     # of the species' density; default 1
   PressureFile = "pressure.dat"      # mu0 ( p_par - p_perp ), T^2
   BracketFile = "bracket.dat"        # dp_par/dPsi at fixed ( E, mu ), Pa
   ParallelPressureFile = "parallel.dat"   # p_par, Pa; for the outputs alone

.. list-table::
   :header-rows: 1
   :widths: 24 14 62

   * - Key
     - Default
     - Meaning
   * - ``Species``
     - required
     - The ``Name`` of the ``[[source.species]]`` the tables describe. Its
       density stays the Boltzmann one, in the quasineutrality and in the
       rotation's drive.
   * - ``PinnedSpecies``
     - required
     - The ``Name`` of the species whose potential energy at :math:`z = 0` is
       the centrifugal one alone. One species' bracket moves with a flux
       function added to the potential, though the sum over species does not, so
       the table has to say which gauge it was made in.
   * - ``Fraction``
     - ``1``
     - The share of the species the tables stand for, in :math:`[0, 1]`; the
       rest keeps its Maxwellian. Both pressures and the bracket are multiplied
       by it.
   * - ``PressureFile``
     - required
     - :math:`\mu_0(p_\parallel - p_\perp)`, in :math:`\mathrm{T}^2`.
       :math:`\Delta` is this over :math:`B^2` at the solve's own :math:`B`.
   * - ``BracketFile``
     - required
     - :math:`\partial p_\parallel/\partial\Psi` at fixed energy and magnetic
       moment, in Pa for a unit of :math:`\Psi`, which is one at the inner
       label: its sign is the opposite of a derivative in :math:`\psi_N`.
   * - ``ParallelPressureFile``
     - none
     - :math:`p_\parallel`, in Pa. Neither equation has it; with it the ``.nc``
       carries the pressures and the mirror mode's margin
       (:ref:`output-anisotropy`).

Each table's file is numbers separated by white space, ``#`` starting a comment
line: the two counts, the :math:`\Psi` knots, the :math:`|z|` knots, and the values
with :math:`|z|` fastest. The knots span :math:`\Psi \in [0, 1]` and start at
:math:`z = 0`, and end inside the box; beyond the last height a table is zero.

**The mesh needs faces on** :math:`z = 0`. A table in :math:`|z|` has a corner
there, and an element across it loses the order. ``[mesh.generate]`` must say
``Symmetric = true``; on a mesh made elsewhere the run counts the elements that
lie across and warns.

**Every gauge takes an anisotropy.** Under ``Gauge = "midplane"`` the crossings the
gauge reads off the solved flux divide :math:`1 - \Delta` out of :math:`q`
along :math:`z = 0`, and the Newton carries that division's derivatives in
:math:`\psi` and both labels exactly, so the solve stays quadratic.

**What it writes.** Every :math:`B` MEQ writes — the ``.nc``'s, the ParaView
file's, the field lines' — has :math:`1 - \Delta` divided out of the solved flux,
which under the anisotropy is :math:`q = (1-\Delta)/R\,\bar\nabla\psi`, what
``_grad_psi.gf`` holds. :ref:`output-anisotropy` lists what the ``.nc`` carries
besides.

**Refused**, each naming its key:

* anywhere but a box mirror — a source with ``Normalised = true`` and
  ``SupportShape = "box"`` (``Type = "rotating"`` or ``"mhd"``), since
  :math:`\Delta` reads the box's labels and the anisotropic operator is
  measured on the mirror; ``PlasmaCurrent`` is refused beside the box
  already, and would be beside any anisotropy, its constraint integrating
  :math:`F/R`, which under :math:`\Delta` is not the toroidal current;
* under ``--device``, ``cpu`` included: no anisotropy has a device route;
* ``[adaptivity] Enabled``: the estimator is the isotropic operator's;
* a closure on ``Type = "mhd"``, whose source has no species, and beside
  ``[source.extension]``; in a session, a closure with a stated content, whose
  integrals are the Maxwellians'.

The solve itself refuses :math:`1 - \Delta \le 0` on its answer (the firehose
limit), and a :math:`\Delta` that does not vanish on :math:`\Gamma_h`.

``PlasmaCurrent`` — the third border
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``[source] PlasmaCurrent`` makes the profile **scale** an unknown of the bordered
Newton and prescribes the current instead: the profiles then give the current's
**shape** and this gives its **size**. It is how every production free-boundary
code poses the problem. Absent, the amplitude is fixed and the current is
whatever it comes out as.

**Beside** ``SafetyFactorFile`` **it is not a border.** There it is the scale pin
of :ref:`configuration-q-driven-scale`: the profile scale stays one, so the
pressure is the table's, and the current is a condition of the outer loop. A
scale border there would multiply :math:`p'` and :math:`g g'` together, and the
loop would report a :math:`g` the equilibrium does not have.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``PlasmaCurrent``
     - *absent*
     - :math:`I_p` in **amperes**, signed. Requires ``Normalised = true``.

.. note::

   **It is in amperes here and** :math:`\mu_0 I_p` **at the library, and the
   difference is deliberate.** :cpp:func:`meq::GradShafranovSolver::setPlasmaCurrent`
   takes :math:`\mu_0 I_p` because everything inside the solver already does —
   Ampère's law reads the flux integral as :math:`-\mu_0 I_p` and the constraint
   is assembled as :math:`\int F/R`, which *is* :math:`\mu_0 I_p` — and a solver
   taking amperes would need a :math:`\mu_0` of its own, which could disagree
   with the source's and scale two terms of one equation differently.

   The configuration layer has no such problem: the file names exactly one
   :math:`\mu_0`, under ``[source]``, and it is the same one ``[[coils]]`` uses
   for its ``Current``. The conversion happens once, in the driver.

An explicit ``PlasmaCurrent = 0.0`` is **refused** rather than read as the
default: a prescribed current of zero is satisfied by driving the profile scale
to zero, which is a converged solve describing no plasma.

.. warning::

   **With one constraint and one scale the counting is right and the solution is
   not unique.** ``freegs4e`` fixes *two* quantities against two parameters — the
   axis pressure **and** :math:`I_p`. MEQ's border fixes one, so Newton has no
   reason to prefer the physical branch over a larger, flatter plasma carrying
   the same current. The initial guess is what selects it; see
   ``[initialguess]``.

``[boundary]``
--------------

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Type``
     - ``"zero"``
     - ``"zero"`` imposes :math:`\psi = 0` — the fixed-boundary problem proper.
       ``"exact"`` imposes the source's known exact solution and is a
       convergence-study device.

.. warning::

   ``Type = "exact"`` **is refused by the driver**, with an explanation and exit
   code 1. :cpp:class:`meq::Source` carries :math:`F` and
   :math:`\partial F/\partial\psi` and no closed-form solution — those live in
   the test fixtures, where they are the thing being converged against. It
   remains usable from the library. See :ref:`running-refusals`.

``[boundary.shape]``
~~~~~~~~~~~~~~~~~~~~

Present, this selects the **curved** path: see :doc:`curved_boundary`.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Type``
     - ``"none"``
     - ``"none"``, ``"miller"`` or ``"mxh"``.
   * - ``R0``
     - *required unless* ``"none"``
     - Major radius.
   * - ``Z0``
     - ``0.0``
     - Centre height.
   * - ``MinorRadius``
     - *required unless* ``"none"``
     - 
   * - ``Elongation``
     - ``1.0``
     - :math:`\kappa`.
   * - ``Triangularity``
     - ``0.0``
     - ``"miller"`` only. :math:`\delta`, which **enters as**
       :math:`\arcsin\delta`.
   * - ``Squareness``
     - ``0.0``
     - ``"miller"`` only. Zero gives the original three-parameter Miller shape.
   * - ``CosCoefficients``
     - ``[]``
     - ``"mxh"`` only. :math:`c_0, c_1, \ldots` — **starts at** :math:`c_0`,
       the tilt.
   * - ``SinCoefficients``
     - ``[]``
     - ``"mxh"`` only. :math:`s_1, s_2, \ldots` — **starts at** :math:`s_1`;
       there is no :math:`s_0`.

Each shape refuses the other's keys rather than ignoring them, and ``"mxh"``
with no harmonics at all is refused with a message suggesting ``"miller"``,
since that is an ellipse.

``[solver]``
------------

.. list-table::
   :header-rows: 1
   :widths: 30 16 54

   * - Key
     - Default
     - Meaning
   * - ``NewtonMaxIterations``
     - ``20``
     - 
   * - ``NewtonRelativeTolerance``
     - ``1.0e-8``
     - Relative to the residual at the **cold** iterate — see
       :ref:`running-warm-start` for why that matters.
   * - ``NewtonAbsoluteTolerance``
     - ``1.0e-12``
     - Both tolerances are a request. Where the build's precision cannot reach
       it — a single-precision build asked for ``1e-12`` — Newton stops at the
       residual's own round-off floor instead of failing.
   * - ``XPointMeritWeight``
     - ``1.0``
     - How heavily the X-point's two rows count in the **line search's merit**,
       as a multiplier on the length :math:`R h` that converts :math:`q` into a
       flux. It changes the merit and nothing else — the border still solves
       :math:`q_r = q_z = 0`, so a converged answer is the same answer at any
       weight, and what moves is how many iterations it costs. **There is no
       good universal value and the sensitivity inverts between machines**: one
       benchmark case goes from 56 iterations to 35 at weight 20 and fails
       outright at 30, while another goes from 14 to 82 at weight 4. Measure
       your own case and do not carry a value between them. Refused without
       ``[boundary.xpoint]``, and refused if non-positive.
   * - ``CurrentContinuationStart``
     - ``0.125``; off unless one of the three continuation keys is given
     - Solve a cold run first at this fraction of ``[source] PlasmaCurrent``,
       then at ``Growth`` times it per converged stage up to the request, each
       stage one Newton warm from the last. ``1`` asks for the current at
       once. **Not the default, and not a way to choose a branch on a free
       boundary**: with the coil currents held, a small-current equilibrium
       sits at a saddle of the vacuum field, which on the shipped machines is
       far from the requested plasma (``MEASUREMENTS.md`` M-706). In ``(0, 1]``;
       refused without a ``PlasmaCurrent`` and beside ``SupportShape = "box"``.
   * - ``CurrentContinuationGrowth``
     - ``2.0``
     - The factor on the current from one converged stage to the next; a
       failed stage is retried at its square root, and a failed first stage
       at the start divided by it. Greater than one.
   * - ``CurrentContinuationRetries``
     - ``6``
     - Cuts in a row before the run fails. Not negative.
   * - ``AssemblyMode``
     - ``"threaded"``
     - ``"serial"``, ``"threaded"`` or ``"batched"``. Who computes the
       element-local work. See :ref:`linear-threading`. Under ``--device`` a
       mode the file does not state is ``"batched"``, MFEM's element and face
       kernels, because a host loop under a device runs on one core. Those
       kernels sum in an order that can move the last bit against the host
       loops; a run that has to match another to the bit names ``"serial"``,
       and ``"threaded"`` is refused under ``--device`` above one thread.
   * - ``CompensatedResidual``
     - ``false``; ``true`` for the :math:`q`-driven solve in single precision
     - Evaluate MFEM's residual, and the element-local recovery it rests on,
       with error-free products and compensated sums in working precision
       (``MixedSystemHybridization::SetCompensatedResidual()``): under ``--device
       cuda`` through MEQ's device integrand, and on the host wherever MFEM's
       compensated element loop applies (``CanCompensateElementLoop()``);
       where it does not, the solve stops and says so. Its cost is below
       run-to-run noise. Off by default, but for the :math:`q`-driven solve
       in single precision, where it and ``CompensatedAssembly`` are on unless
       set false: there every equilibrium stops at round-off and the loop
       amplifies that into :math:`g^2`, 1.2e-6 off against 5e-7 without them
       and 4.0e-7 with them on the round-trip test.
   * - ``CompensatedAssembly``
     - ``false``; ``true`` for the :math:`q`-driven solve in single precision
     - Assemble MFEM's flux divergence ``B`` and trace constraint ``C`` from
       bases, exact monomial integrals and exact geometry, each entry rounded
       once (``MixedSystemHybridization::SetCompensatedAssembly()``). In single
       precision MFEM's own assembly breaks their discrete divergence
       identity by an element-common half to two ulps, which biases the
       answer; with this on, the limited tokamak's :math:`\psi_{ax}` comes
       from 1.7e-4 of double's to 1.35e-5 on the host. Neither switch yet
       brings single to 5e-7 there. Off by default, but on for the
       :math:`q`-driven solve in single precision unless set false, as
       ``CompensatedResidual``.
   * - ``TraceSolver``
     - ``"pardiso"``
     - ``"umfpack"`` or ``"pardiso"``. Which direct solver factorises the
       hybridized trace system. The default falls back to ``"umfpack"`` on a
       build without oneMKL — a value the file *states* is refused there, one it
       merely inherits is downgraded. See :ref:`linear-trace-solver`.
       ``"cudss"`` is a third value and it needs ``--device`` on the command
       line — see the note below.
   * - ``TraceSolverReproducible``
     - ``0``
     - PARDISO's conditional numerical reproducibility. ``0`` is off: a
       threaded factorisation sums in an order that follows its threads, so
       the last bits change run to run and with the thread count (in single,
       the q-driven solve's answer by up to 6e-7). A number ``N > 0`` makes
       a run the same bits at every thread count, more than ``N`` included.
       **The bits depend on** ``N``, so hold it fixed across the runs you
       compare rather than setting it to each run's thread count. On it,
       PARDISO runs every call at ``N`` threads whatever the run's thread
       count and ``TraceSolverThreads`` say, since a solve's bits follow the
       thread count its factorisation ran at; a run at fewer threads than
       ``N`` shares its cores with PARDISO's. Measure what it costs your case
       with ``--profile``. PARDISO only, and
       only PARDISO: MKL's other work in the run is not covered. Beside a
       box it also solves every mirror band by the dense Newton from the
       rays (``[output] MirrorBandNewtonKrylov`` and ``MirrorBandWarmStart``
       are set aside), so that a state's lines do not depend on the states
       solved before it.
   * - ``TraceSolverThreads``
     - ``"openmp"``
     - MKL's threads for PARDISO's own calls — the trace factorisation and its
       solves — set around each call alone, so every other MKL call in the run
       keeps the count it inherits. ``"openmp"`` is the run's OpenMP thread
       count (``OMP_NUM_THREADS``); ``0`` is MKL's inherited count
       (``MKL_NUM_THREADS``); a number ``N`` is ``N``. The default lets a run
       keep ``MKL_NUM_THREADS=1``, which MFEM's element-local dense work wants
       (see the warning below), and still factorise and solve the trace on
       every thread: on MaNTA's mirror at :math:`k = 3` the backsolves take a
       quarter of their one-thread time. Threads change the last bits of a
       factorisation, from run to run as well as with the count, so set
       ``TraceSolverReproducible`` where runs must agree to the bit; its
       ``N`` stands whatever count this key gives. ``--profile`` prints the
       count the calls ran at. PARDISO on a threaded MKL only.

.. note::

   **The plasma support moves inside the one Newton.** With
   ``ConfineToPlasma = true`` the set of elements carrying :math:`F` is a
   functional of the iterate, re-decided at every residual. On the exact cut
   rule (``[discretisation] CutRule``, the default beside a confined
   normalised source) the Jacobian carries the moving edge's derivative, so
   there is no outer loop: ``[solver] PlasmaSupportSweeps``, ``PicardSweeps``
   and ``PicardBlend`` are removed, and a file that still sets one is refused
   with a message naming what replaces it. A decision that cycles between
   steps -- the plasma's component, a limiter's contact -- is held until the
   merit falls and re-made live at convergence; the run prints how many
   times each decision flipped and was held.

.. note::

   **Neither of the last two may change the answer, and that is what makes them
   safe to expose.** The two assembly modes are asserted **bit for bit** against
   each other, on a linear source and on a nonlinear one; the three trace
   solvers agree to about 1e-14. So the same configuration file with a different
   value for either must produce the same equilibrium, and if it does not, that
   is a defect rather than a tuning outcome.

   They are also the only keys in the file whose validity depends on how MFEM
   was **built**. A misspelling is refused when the file is parsed; a value
   naming a solver or a threading mode this binary does not have is refused at
   startup, before any mesh is built, with a message naming the CMake option.
   Two different faults, two different messages — MEQ never substitutes a
   solver you did not ask for, precisely because all three reach the same answer
   and the substitution would be invisible.

.. note::

   ``TraceSolver = "cudss"`` needs a device, and the driver refuses it when the
   run configured none. ``meq --device cuda config.toml`` honours it; the
   configuration file **alone** cannot reach it, on a build that has cuDSS or
   any other.

   **The gate is the device rather than the key**, because a device solver is
   only worth having if the data **stays** on the device. Under ``--device`` the
   caller is already paying for every vector to live there, and cuDSS is then
   the one trace solver that does not force a round trip; MEQ's own element
   integrand, the batched local solve and the whole NPC traversal are on the
   device beside it. Without one, configuring a device for the trace solve alone
   would buy a fifth of a Newton step — measured — and pay a bus crossing per
   iteration for the other four fifths. MFEM's own HDG device-offload plan
   reaches the same conclusion about moving that group by itself: *"doing only
   those is worse than doing nothing … plausibly slower than staying on the host
   throughout"*.

   Without a device there is an immediate failure as well, which is what makes
   the refusal a message rather than an abort: cuDSS does not fall back. It
   reads host pointers as device pointers and dies inside CUDA, with a
   diagnostic that says nothing about the key that caused it.

   **Time it before you keep it, and hold everything else equal.** cuDSS 0.8.0
   is not deterministic run to run, and its deterministic mode is supported for
   a single right-hand side where MEQ's bordered step solves :math:`N + 4`
   columns at once — so a cuDSS run gives up the digit-for-digit agreement
   between ``--device cuda`` and ``--device cpu`` that the driver's own device
   defaults are chosen to preserve. That agreement is the only instrument that
   can tell a wrong kernel from a narrower arithmetic, which is why ``--device``
   does not change the default trace solver. ``MEASUREMENTS.md`` M-223 is the
   device timing on the production free-boundary case, and the choice is exposed
   precisely so that you can take it again on your own machine and your own
   problem.

.. warning::

   ``AssemblyMode = "threaded"`` with ``OMP_NUM_THREADS=1`` and
   ``MKL_NUM_THREADS`` greater than one is a **pathological** combination and
   MEQ warns about it at startup. A one-thread OpenMP team does not get MKL's
   nested-region suppression, so the element-local dense work pays full MKL
   threading on every call: measured 12.4 s against 0.069 s at :math:`k = 3`.
   Either raise ``OMP_NUM_THREADS`` or set ``MKL_NUM_THREADS=1``; with the
   latter PARDISO keeps its threads (``TraceSolverThreads``).

.. note::

   ``LinearMaxIterations`` and ``LinearTolerance`` were once accepted here and
   are now **refused**, with a message saying why. They configure an *iterative*
   inner solve, and MEQ solves the hybridized trace system with a **direct**
   solver — UMFPACK, PARDISO or cuDSS — which has no iteration count and no
   tolerance to set.

   They were parsed and validated and read by nothing, which is worse than
   either accepting or rejecting them: a key that validates is a key its author
   believes is doing something. If you have a configuration file carrying
   either, delete the line.

``[[coils]]``
-------------

Poloidal field coils of rectangular cross-section, each carrying a **uniform**
current density. Written as an *array of tables* — one ``[[coils]]`` block per
conductor, in any order — and the set may be empty, which is what every
fixed-boundary configuration has.

A coil adds to the Grad–Shafranov source

.. math::

   F_{\mathrm{coil}}(R, z) = \mu_0\, R\, \frac{I_k}{|\Omega_{c_k}|}

inside coil :math:`k` and exactly zero outside it, summed over the coils
containing the point. The coil current is **data**: it does not depend on
:math:`\psi`, it contributes nothing to the Jacobian, and a solve driven by
coils alone is affine and finishes in one Newton step.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Name``
     - ``"coil<i>"``
     - Diagnostics only. It is what a refusal or a mesh-coverage warning quotes
       back, so it is worth writing.
   * - ``CentreR``, ``CentreZ``
     - *required*
     - The centre, in metres.
   * - ``HalfWidth``, ``HalfHeight``
     - *required*
     - Half-extents in :math:`R` and :math:`z`, metres. Strictly positive, and
       ``CentreR - HalfWidth`` must be strictly positive too — a coil reaching
       the axis is refused, because the operator's :math:`1/R` is not integrable
       through :math:`R = 0`.
   * - ``Current``
     - *one of the two*
     - The **total** current through the cross-section, amperes. Signed, and
       zero is allowed. A real winding's turns are not modelled, so this is
       turns × amps per turn.
   * - ``CurrentDensity``
     - *one of the two*
     - The uniform :math:`j_\phi` in A/m², multiplied by the area
       :math:`4\,\texttt{HalfWidth}\,\texttt{HalfHeight}`.
   * - ``FilamentsR``, ``FilamentsZ``
     - *from* ``FilamentSize``
     - This block's own filament stack, under ``[conductors] Model =
       "filament"`` **only**. Both or neither. See
       :ref:`dividing-a-rectangle`.
   * - ``Free``
     - ``false``
     - Marks this coil's current as an **unknown** of an inverse solve, with
       ``Current`` as its starting value; ``[inverse]``'s targets are what
       determine it, and a ``Free`` current with no ``[inverse]`` is refused.
       A coil in a ``[[circuits]]`` block may not carry it; write it on the
       circuit. See :ref:`config-inverse`.

.. important::

   **Give exactly one of** ``Current`` **and** ``CurrentDensity``. Naming both is
   refused rather than resolved by precedence: an author who writes both has two
   numbers in mind, and silently honouring one of them is how a coil set ends up
   carrying a current nobody chose. Naming neither is refused for the same
   reason.

.. note::

   **There is no** ``Mu0`` **key on a coil block, deliberately.** The coil term
   and the plasma term are *added*, so they must share a permeability, and the
   coils take ``[source] Mu0``. A run in normalised units setting
   ``[source] Mu0 = 1`` while the coils kept the SI value would be summing two
   terms scaled a million-fold apart — and would converge, at full order, to a
   machine nobody described. Two keys that must agree are a way of writing down
   a disagreement.

.. warning::

   **A coil the mesh does not reach contributes nothing, silently.** :math:`F`
   is assembled by quadrature over the elements, so a coil outside the ``[mesh]``
   box is never sampled: the run converges, writes its files, and describes a
   machine with that conductor switched off. MEQ prints a warning naming the
   coil and both boxes, because nothing in the output could otherwise show it —
   the current appears in the ``.nc`` file's ``coil_current`` attribute whether
   or not it did any work.

The source is **discontinuous at every coil edge**, which is physics rather than
a modelling shortcut: a conductor has a boundary. It costs the convergence
*rate* wherever an element straddles that edge, exactly as a re-entrant corner
does, and the remedy is the same — put element edges on the coil edges, or
accept the rate. A study measuring an order should align the mesh; nothing else
needs to.

``examples/coils-rectangle.toml`` is the worked example, and it writes its two
currents one each way so that both spellings are exercised.

.. _config-circuits:

``[[circuits]]``
----------------

Conductors on one supply: **one** current, and a signed multiplier per member
coil. This is how a real machine is wired, and an up–down pair in
**anti-series** is a pair of multipliers of opposite sign.

.. code-block:: toml

   [[coils]]
   Name = "P6U"
   CentreR = 1.45
   CentreZ = 0.90
   HalfWidth = 0.05
   HalfHeight = 0.05

   [[coils]]
   Name = "P6L"
   CentreR = 1.45
   CentreZ = -0.90
   HalfWidth = 0.05
   HalfHeight = 0.05

   [[circuits]]
   Name = "P6"
   Current = 1.0e4
   Coils = [ { Name = "P6U", Multiplier = 1.0 },
             { Name = "P6L", Multiplier = -1.0 } ]

Each member carries ``Multiplier × Current`` amperes in total, so a winding's
turns belong in its multiplier. For a forward solve a circuit is a notation:
the run is identical to writing every member's current on its ``[[coils]]``
block. What it changes is what an inverse solve may adjust — one current per
supply, not one per conductor — and freeing every conductor of a machine that
is wired in circuits gives such a solve freedoms the machine does not have.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Name``
     - *required*
     - Distinct across circuits, and not ``default``: the output groups every
       coil outside a ``[[circuits]]`` block into a circuit of that name, which
       has no supply (:ref:`output-element-materials`).
   * - ``Current``
     - *required*
     - The supply's current, amperes, signed.
   * - ``Coils``
     - *required*
     - The members, each ``{ Name = ..., Multiplier = ... }``: the ``Name`` of
       a ``[[coils]]`` block and its signed share of ``Current``.
       ``Multiplier`` is required and non-zero — there is no default, because
       a default of 1 would wire an anti-series pair in series without saying
       so.
   * - ``Free``
     - ``false``
     - The circuit's current is an unknown of an inverse solve, starting from
       ``Current``, as on a coil. See :ref:`config-inverse`.

.. important::

   **A member coil names no current of its own**, neither ``Current`` nor
   ``CurrentDensity``, and no ``Free``: the circuit's current is the one number
   and the circuit's ``Free`` the one unknown. A coil in two circuits, a member
   name matching no coil or two coils, and a circuit with no members are all
   refused. A coil in no circuit is its own supply and needs its own current,
   exactly as before.

.. _config-inverse:

``[inverse]``
-------------

**What determines the** ``Free`` **currents.** With it, the run is an *inverse*
solve: the free coil and circuit currents are unknowns of the same Newton
iteration as the equilibrium, and the targets below are the equations that fix
them. ``examples/machine-f-diiid-inverse.toml`` is the worked example.

.. code-block:: toml

   [inverse]
   Gamma = 0.0

   [[inverse.isoflux]]          # psi( R1, Z1 ) = psi( R2, Z2 )
   R1 = 2.3162
   Z1 = 0.0719
   R2 = 2.2834
   Z2 = 0.2128

   [[inverse.xpoint]]           # an X-point at ( R, Z )
   R = 1.2009
   Z = -0.9995
   Track = true

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Gamma``
     - ``0``
     - Regularisation of the step in every free current, in flux per ampere.
       ``0`` is none: among the steps that meet the targets, the smallest is
       taken. Larger values damp the currents towards the forward problem.
   * - ``[[inverse.isoflux]]``
     - —
     - ``R1``, ``Z1``, ``R2``, ``Z2``: the two points must lie on one flux
       surface. One equation each.
   * - ``[[inverse.xpoint]]``
     - —
     - ``R``, ``Z``, and ``Track`` (default ``true``). With ``Track = true``
       the X-point that ``[boundary.xpoint]`` makes an unknown is put at
       ``( R, Z )``, which needs that block and allows one such target. With
       ``Track = false`` *some* critical point is asked for there, which an
       O-point also satisfies. Two equations each.

**Free currents and targets come together.** A ``Free`` current with no
``[inverse]``, an ``[inverse]`` with nothing free, an ``[inverse]`` naming no
target, and ``[inverse]`` on a source that is not ``Normalised`` or under a
``[conductors] Model`` other than ``"meshed"`` are all refused when the file is
read. The driver also refuses ``[inverse]`` under ``--device`` and beside
``[solver] BorderRegularisation``.

**What the run reports.** Each free current against its starting value, the
largest target residual, and the *rank* and *nullity* of the targets'
equations over the currents, with their conditioning. A nullity above zero is
a warning: the targets left that many directions in the currents undetermined,
and those were chosen by the smallest step rather than by anything the file
asked for. A shape can be matched closely by currents nothing like a real
machine's; the rank and conditioning are how to tell. The ``.nc`` carries the
same as ``inverse_*`` attributes.

**Targets the currents cannot meet** are not a failure: the run converges to
the best fit, with every other equation of the equilibrium satisfied, writes
it, says so, and exits ``4`` rather than ``0`` — see
:ref:`running-exit-codes`.

.. _config-conductors:

``[conductors]``
----------------

*How* the ``[[coils]]`` blocks enter the equation. One key decides it, and the
default is what every file written before this table existed already means.
:doc:`conductors` explains what each model does to the equation.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Model``
     - ``"meshed"``
     - ``"meshed"``, ``"subtracted"`` or ``"filament"``. See below.
   * - ``QuadratureOrder``
     - the library's
     - Gauss points per direction per rectangle, for ``"subtracted"`` **only**.
   * - ``FilamentSize``
     - one per block
     - Target filament **cell** size in metres, for ``"filament"`` **only**.
       See below.
   * - ``CacheFile``
     - none
     - A netCDF file holding :math:`\psi_c` at this run's own points, read if
       it is there and matches and written if it is not. Relative to the
       working directory, since the run writes it. Refused under
       ``"meshed"``, which subtracts nothing. See below.
   * - ``InterpolatedFlux``
     - ``false``
     - Root the critical points on :math:`q_c`'s interpolant rather than on
       :math:`q_c`. A large speedup on a **warm** run and not safe on a cold
       one. See below.
   * - ``UpDownSymmetric``
     - ``false``
     - The ``[[coils]]`` are their own image about :math:`z = 0`. A box
       mirror's field lines are then solved on their upper halves, with
       :math:`Z = 0` and :math:`\partial R/\partial Z = 0` at the midplane,
       and every column along a line is its own image to the bit, :math:`B`
       included; it is also the faster solve. The equilibrium itself is solved
       on the whole mesh. Checked against the coils: one with no partner at
       :math:`-Z` of its size, current and filaments is refused, and so is the
       key without ``SupportShape = "box"``. See :ref:`output-mirror-lines`.

``"meshed"``
   Each rectangle carries a uniform current density and enters as a **domain
   source** on the mesh, which is the route described above. The mesh must
   resolve the conductor, and ``[mesh.generate] CoilSize`` is what grades it.
   This is the only route that puts the conductor's own current inside the
   interior equation, which is where a force calculation would have to read it.

``"subtracted"``
   The same rectangles, integrated analytically and **taken out of the mesh**.
   MEQ writes :math:`\psi = \psi_c + \psi_p`, computes :math:`\psi_c` from the
   conductors exactly, and solves

   .. math::

      \Delta^{*}\psi_p = -\mu_0\, R\, J_{\mathrm{plasma}}(\psi_c + \psi_p),

   which is legitimate because :math:`\Delta^{*}` is linear and the conductor
   currents are prescribed inputs of a forward solve: the conductor's own
   :math:`\delta`-like source cancels exactly, so the mesh need not carry it.
   The conductors are then resolved to machine precision rather than to the
   mesh's order, and the mesh loses both the conductor elements and the grading
   around them.

``"filament"``
   A **point filament** at each rectangle's centre carrying the same total
   current, subtracted the same way. This is the only way MEQ can carry a
   filament at all: a point source has no finite-element representation as a
   current density, and :math:`\psi` near it is logarithmic, so the subtraction
   *is* the representation. It is also the cheaper field — one closed-form
   evaluation per point per conductor against a tensor quadrature per rectangle.

.. important::

   **The three are not three ways of writing one machine.** ``"meshed"`` and
   ``"subtracted"`` describe the same conductors and must agree to the
   discretisation; ``"filament"`` describes **different** ones. Measured on
   DIII-D's eighteen conductors, a filament model differs from the rectangles by
   :math:`6.1\times10^{-3}` globally and :math:`4.1\times10^{-2}` *inside* the
   conductors, against :math:`6.7\times10^{-5}` off them for the matched model
   — a per-cent-level answer near the coils and far better away from them. That
   is a mode to choose deliberately, and the ``.nc`` file records which one
   produced it in its ``conductor_model`` attribute.

   The difference is concentrated **at** the conductor, where :math:`\psi` of a
   line current diverges. Measured through a whole MEQ solve on
   ``examples/coils-rectangle.toml``, filament against rectangle: 1.23 relative
   everywhere, :math:`3.8\times10^{-3}` beyond 0.10 m of a coil centre — i.e.
   outside the conductor — and :math:`6.9\times10^{-4}` beyond 0.40 m. Choose
   ``"filament"`` when the field near the conductors is not what you are asking
   about.

.. _caching-psi-c:

Reusing :math:`\psi_c`: ``CacheFile``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The subtracted conductors' flux is built once per mesh, at every potential
degree of freedom and every source quadrature point. That is a precompute rather
than a per-iteration cost, but it is paid again by every *run* — and a transport
code driving MEQ changes the profiles while leaving the machine alone, so each
of those runs rebuilds a :math:`\psi_c` that could not have changed.

``CacheFile`` names a netCDF file to keep it in:

.. code-block:: toml

   [conductors]
   Model = "subtracted"
   CacheFile = "psi_c.nc"

The first run writes it and later runs read it. The file holds two things:
:math:`\psi_c` at every potential degree of freedom and every source quadrature
point, and :math:`q_c = (1/R)\,\bar\nabla\psi_c` at every flux-space element
node — the second being what the critical-point search needs, and the more
expensive of the two.

**What that is worth depends entirely on the conductor model**: for rectangles,
where one field point costs a whole cross-section quadrature, it is a measured
**8.4×** on the wall clock; for filaments, where a field point is one elliptic
integral, **1.05×** — there is simply nothing to save.

**The answer does not move.** Both fields are stored at exactly the points MEQ
evaluates them at, not sampled onto a grid and interpolated back, so a reload
*is* the recompute — every printed number is identical between a cold run and a
warm one.

**One thing is not cached**, and cannot be: writing the ``.nc`` grid adds
:math:`\psi_c` and :math:`B_c` back at every grid node, and the grid is not the
mesh. At ``GridNR = GridNZ = 129`` that is about a fifth of a warm run. Lower
the grid if you are running many warm solves and do not need it.

**A cache can only cost you time, never correctness.** It is bound to the mesh,
the polynomial degree and the conductors it was built for, and any of those
moving means the file is refused and rebuilt, with the reason printed. A file
that is absent, stale or corrupt is likewise a rebuild and a message. If you
change a coil current and forget to delete the file, MEQ notices.

The same data is written into the equilibrium ``.nc`` as a ``psi_coil`` group
whenever the split is in use, so a file that carries the answer also carries the
means to warm start from it. See :doc:`output`.

.. _interpolated-flux:

Searching faster: ``InterpolatedFlux``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Finding the magnetic axis is an element-local Newton, and it evaluates
:math:`q_c` at every **iterate**. For subtracted rectangles each of those is a
cross-section quadrature of elliptic integrals, which makes the axis search the
largest item in a warm run — larger than the solve it serves.

MEQ already tabulates :math:`q_c` at the flux space's element nodes, and that
space is nodal, so the table is exactly a finite-element field. Setting

.. code-block:: toml

   [conductors]
   Model = "subtracted"
   InterpolatedFlux = true

roots that field instead: one polynomial evaluation per iterate. On a warm run
of a rectangle machine it is worth about **1.5×** on the wall clock, and takes
the axis leg from 9.5 s to 0.4 s.

.. warning::

   **This can change which equilibrium you get, and it is off by default for
   that reason.** The interpolant differs from :math:`q_c` by the interpolation
   error between nodes, which perturbs *which* candidate roots the search finds
   — and a normalised solve selects among discrete equilibria. Measured on a
   cold solve it moved :math:`\psi_{ax}` by up to 7.5e-02 where the exact field
   is reproducible to 5.6e-17, and the discrepancy does **not** fall under mesh
   refinement.

   **Use it warm.** Starting from a guess near the answer there is no branch
   left to select: the search refines one root rather than choosing among
   several, which is the case for a transport code re-solving a machine whose
   coils have not moved. In that regime it is measured to leave every printed
   digit of :math:`\psi_{ax}` unchanged.

.. _dividing-a-rectangle:

Dividing a rectangle: ``FilamentSize``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

One point at a rectangle's centre is exact in the **far** field — the collapse
conserves the total current — and it is not a small approximation anywhere
else. On MAST-U's solenoid, 0.012 m by 3.180 m sitting beside the plasma rather
than beyond it, one filament at its centre gives a flux at the plasma that is a
**factor of 5.3** from the rectangle's own.

``FilamentSize`` divides each block instead. It is a target **cell** size in
metres, so a block of half-extents :math:`(a, b)` becomes a
:math:`\lceil 2a/s \rceil \times \lceil 2b/s \rceil` stack of filaments at the
cell centres, each carrying its share of the current:

.. code-block:: toml

   [conductors]
   Model = "filament"
   FilamentSize = 0.05      # metres

.. list-table::
   :header-rows: 1
   :widths: 22 26 18 34

   * - MAST-U block
     - cross-section
     - aspect
     - stack at 0.05 m
   * - ``Solenoid``
     - 0.012 × 3.180 m
     - 265
     - 1 × 64
   * - ``PX1``
     - 0.025 × 0.403 m
     - 16
     - 1 × 9
   * - ``D11``
     - 0.086 × 0.086 m
     - 1
     - 2 × 2

A **length** rather than a count, because the accuracy criterion is one: a
cell's error at a field point goes as :math:`(h/d)^2` in its standoff
:math:`d`, so one number buys a predictable accuracy across conductors of every
shape — and no single *count* is right for a machine whose blocks range over an
aspect ratio of 265.

A block may also name its own stack, which overrides the size for that block
alone:

.. code-block:: toml

   [[coils]]
   Name = "Solenoid"
   FilamentsR = 2
   FilamentsZ = 128

Both counts or neither: naming one is a parse error rather than a block whose
stack is half explicit and half derived. ``1`` is a legal count and is the
single filament in that direction.

.. important::

   **A divided block is a different conductor model from an undivided one, not
   a finer one, and the default is undivided for a reason.** The stack is the
   midpoint rule for the integral the rectangle's own field is, so it converges
   to the **rectangle** at second order in the cell size — measured, order
   2.000 over four refinements, taking an aspect-8 coil from
   :math:`7.4\times10^{-2}` at one filament to :math:`1.5\times10^{-6}` at
   16 × 128.

   That is towards the rectangle and therefore **away from a point-filament
   reference.** MEQ reproduces ``freegs4e``'s ``H_limited_circular`` — which
   carries point filaments at exactly the centres MEQ puts its own — to
   :math:`3.5\times10^{-5}` in :math:`\psi_{\mathrm{ax}}` undivided, and to
   :math:`1.2\times10^{-4}` with ``FilamentSize = 0.02``: **3.5 times worse**,
   and 10.8 times worse in :math:`\psi_{\mathrm{bnd}}`. Neither setting is the
   safe one. Divide when you are modelling the winding; leave it alone when you
   are comparing against a code that models filaments. A run says which it took,
   on stdout and in the ``.nc`` conductor table, which carries every filament
   individually.

   Refinement does **not** help *inside* the winding, and no cell size closes
   it: a stack has :math:`n_R n_Z` logarithmic singularities where a rectangle
   has none. Use ``"subtracted"`` if the field inside the conductor is what you
   are asking about.

.. warning::

   **Under a subtracting model the warm start changes meaning, and so does the**
   ``.gf`` **MEQ writes.** The solved field is :math:`\psi_p`, so
   ``[initialguess] File`` is read as :math:`\psi_p` and ``<stem>_psi.gf`` holds
   :math:`\psi_p`. A ``.gf`` carries no record of which it is — the format has
   no slot for one — so a guess written by a run *without* ``[conductors]`` is
   read as though :math:`\psi_c` had already been taken out of it. MEQ warns on
   standard output whenever both are set.

   **Both halves of that now have an answer.** ``[initialguess] Content =
   "total"`` says the stored file holds :math:`\psi` and MEQ takes
   :math:`\psi_c` off it as it reads it; and a subtracting run writes a fourth
   grid function, ``<stem>_psi_total.gf``, holding
   :math:`\psi_h + I_h( \psi_c )` for looking at. That one is exact at the
   nodes and an interpolation between them, which is the right trade for a
   picture and the wrong one for a restart — **the restart is the** ``.nc``,
   which carries the coefficients, the space, ``content``, and the conductor
   table that says what the remainder is a remainder *from*.

   **The two sampled outputs are unaffected and always carry the physical**
   :math:`\psi`. The gridded ``.nc`` adds :math:`\psi_c` back at every located
   node, and :math:`B` with it; ``<stem>_surfaces.nc`` traces level sets of
   :math:`\psi_c + \psi_p` and averages over them. Both can, because they
   *evaluate* :math:`\psi_c` at a point rather than representing it in the
   finite-element space — which is the same reason the ``.gf`` cannot, and for
   a filament could not even in principle.

.. note::

   **The table is refused when there is nothing to subtract.** ``Model`` naming
   anything but ``"meshed"`` with no ``[[coils]]`` blocks is a parse error, not a
   no-op: a run that asked to take its conductors out of the mesh and had none
   would converge, report every diagnostic it always did, and be slower than it
   should be, with nothing anywhere to look at. ``QuadratureOrder`` is refused
   on the other two models for the same reason — a filament has no cross-section
   to integrate over and a meshed coil is integrated by the mesh — and
   ``FilamentSize`` and ``[[coils]] FilamentsR``/``FilamentsZ`` are refused on
   the other two, which divide nothing. And
   ``[mesh.generate] CoilSize`` is refused beside a subtracting model: it grades
   the mesh around conductors the generator is no longer told about, so it names
   an element size for a region that does not exist.

.. note::

   **A subtracting model changes the mesh, and that is the point.** With
   ``[mesh.generate]``, ``meq --mesh-command`` emits no ``--coil`` at all under
   ``"subtracted"`` or ``"filament"``, so the generator neither fragments nor
   grades the conductors. ``meq-run`` stamps the mesh with the command it used,
   so changing ``Model`` changes the command and the mesh is rebuilt with
   nothing else to do. Measured: ``examples/mastu-nke``'s 23 conductors take its
   mesh from 9361 triangles to 4716, and
   ``examples/diverted-tokamak-generated``'s four from 2854 to 2322.

.. note::

   **This example is not free boundary.** With ``[boundary] Type = "zero"`` on a
   mesh that is the plasma, the conductors sit *inside* the plasma and the
   boundary is where the file says it is rather than where the coil currents put
   it. A machine case additionally needs a domain with a vacuum region, the
   plasma boundary flux as an unknown, and the exterior coupling that makes
   :math:`\psi` on the outer boundary the field the currents produce. The last
   two are ``[boundary.limiter]`` and ``[boundary.exterior]`` above.

``[boundary.limiter]``
~~~~~~~~~~~~~~~~~~~~~~

What pins :math:`\psi_{\mathrm{bnd}}`, making it an unknown of the bordered
Newton beside :math:`\psi_{\mathrm{ax}}`.  Give **either** a contact point or a
meshed limiter surface to find the contact on — not both.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``R``, ``Z``
     - *both required if either is given*
     - The limiter contact, in metres, prescribed. ``R`` must be strictly
       positive.
   * - ``SurfaceAttribute``
     - *none*
     - The **element** attribute of the region the limiter encloses.  The
       limiter is that region's boundary and the contact is **found** on it.

The profiles are functions of
:math:`\Psi = (\psi - \psi_{\mathrm{bnd}})/(\psi_{\mathrm{ax}} - \psi_{\mathrm{bnd}})`,
so :math:`\psi_{\mathrm{bnd}}` is a functional of the solution exactly as
:math:`\psi_{\mathrm{ax}}` is.

With ``R`` and ``Z`` the constraint is that it equals :math:`\psi_h` **at the
point given**, evaluated inside the element containing it.  With
``SurfaceAttribute`` it is
:math:`\psi_{\mathrm{bnd}} = \max \psi_h` **over the limiter surface**, which is
what a machine actually does: the plasma edge is the flux surface that touches
the limiter, and where it touches is an output of the solve.  Either way the
border row is the contact element's potential shape functions there, exact and
undifferenced — for the found contact because at a maximum along the surface the
*tangential* derivative vanishes while the contact moves tangentially, so the
envelope theorem removes the position term, as it does for
:math:`\psi_{\mathrm{ax}}` at the located axis.

.. note::

   **The mesh must be fitted to the limiter**, which is what
   ``SurfaceAttribute`` means: the limiter is the boundary of a region of
   elements, so it is a union of mesh faces and the contact lies on one.
   :program:`tools/mesh/halfdisc.py --limiter` fragments the limiter circle into
   the geometry and writes the enclosed region as attribute ``20``.  The limiter
   MEQ then uses is the **polygon** those faces make; fitting the mesh to the
   curve puts its vertices on the true curve, so the polygon inscribes rather
   than approximates.

.. note::

   Prescribing the contact is an :math:`O(h)` choice and finding it is not, so
   prefer ``SurfaceAttribute`` when the limiter can be meshed.  A contact
   named in the wrong place is wrong by
   :math:`\mathrm{dist} \times |\nabla\psi|` however fine the mesh — measured,
   a contact 0.15 m along the same curve is nearly thirty thousand times further
   from the answer than the found one, and its error does not fall under
   refinement at all.  If you must prescribe a point, give it the point the
   machine actually touches, and be aware that a contact read off another
   code's grid is a maximum over *cells*.

   Where the contact was actually found is reported on the run and written into
   the ``.nc`` as ``limiter_r``, ``limiter_z`` and ``limiter_contact_located``.

.. note::

   **On a magnetic mirror this point is the outer label**, and with
   ``[source] SupportShape = "box"`` it is required — as a point, since a
   mirror's labels are both read where the problem pins them.  See
   :ref:`configuration-mirror-support`.

.. warning::

   A limiter is **refused without** ``[source] Normalised = true``.
   :math:`\psi_{\mathrm{bnd}}` enters only through :math:`\Psi`, so on a source
   that does not read it the border would be solved and its answer discarded —
   and the run would converge, at full order, to the equilibrium the file did
   not describe.

.. _configuration-electrode:

``[boundary.electrode]`` — a mirror's inner label
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A mirror's inner label :math:`\psi_{\mathrm{inner}}` is the flux at its
**limiting electrode**: this point. It is an unknown of the bordered Newton,
:math:`\psi_{\mathrm{inner}} = \psi_h(R, Z)`, the same exact row
``[boundary.limiter] R, Z`` gives :math:`\psi_{\mathrm{bnd}}`, so it floats
with the solve.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``R``, ``Z``
     - *both required*
     - The electrode, in metres. ``R`` must be strictly positive:
       :math:`\psi(0, z) = 0` exactly, so a label on the symmetry axis would
       pin :math:`\psi_{\mathrm{inner}}` to zero.

**Its starting value is not a key.** The run reads it off the starting state at
the point — the vacuum's flux there on a cold start, a warm start's or the
previous adaptive cycle's otherwise — exactly as it starts
:math:`\psi_{\mathrm{bnd}}` at ``[boundary.limiter]``, so both label rows read
zero at the first step. ``[source] PsiAxis`` is refused beside it: the
electrode's position sets the label, and a starting value chosen elsewhere
could only select which discrete root the run reaches. The run prints where
both labels started, and reports the converged one as ``psi_inner``.

**Required with** ``[source] SupportShape = "box"`` **and refused without it** —
a tokamak's inner label is its magnetic axis, located or pinned with
``[source.axis]`` (:ref:`configuration-axis-point`), which is in turn refused
beside the box. Also refused at the same point as ``[boundary.limiter] R, Z``,
where the span would be zero. See
:ref:`configuration-mirror-support`.

``[boundary.xpoint]``
~~~~~~~~~~~~~~~~~~~~~

The same unknown as ``[boundary.limiter]`` — :math:`\psi_{\mathrm{bnd}}` — for a
**diverted** plasma, where the bounding point is an X-point rather than a piece
of hardware.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``R``, ``Z``
     - *both required if either is given*
     - Where the X-point is **believed** to be, in metres.  A seed for an
       unknown, not a prescription.  ``R`` must be strictly positive.

A limiter contact is where the drawings say it is.  An X-point is not: it is a
functional of the solution and moves as Newton moves.  So this block does not
pin :math:`\psi_{\mathrm{bnd}}` at a point — it makes the point itself two more
unknowns of the same bordered Newton, closing

.. math::

   q_r(R_X, z_X) = 0, \qquad
   q_z(R_X, z_X) = 0, \qquad
   \psi_{\mathrm{bnd}} - \psi_h(R_X, z_X) = 0

on the same factorisation as everything else.  The two new unknowns cost **no
extra backsolve**: the field residual does not contain :math:`(R_X, z_X)` at
all — they reach it only through :math:`\psi_{\mathrm{bnd}}`, which has a column
already — so both new columns are exactly zero and the system grows only in its
dense corner.

.. note::

   **The seed is an answer's starting value, not the answer.**  A file whose
   numbers are a few centimetres out describes the same equilibrium as one whose
   numbers are exact, and the run reports where the solve actually put the
   null — on the terminal, and in the ``.nc`` as ``xpoint_r``, ``xpoint_z`` and
   ``xpoint_located``.  ``examples/diverted-tokamak-xpoint.toml`` deliberately
   seeds 7 cm away and reports the distance it travelled.

   What the seed **does** decide is **which** null.  This follows one saddle,
   exactly as ``[source] PsiAxis`` follows one O-point, and a machine with two
   nulls has two answers: the shipped example's is an up-down asymmetric double
   null whose upper saddle sits 1.4 m away and 3.5e-03 further out in
   :math:`\psi`.  Get the seed into the right half of the machine.

.. warning::

   ``[boundary.limiter]`` and ``[boundary.xpoint]`` are **alternatives** and
   naming both is refused: all three routes to :math:`\psi_{\mathrm{bnd}}` pin
   one unknown, and a precedence rule would decide which equilibrium the run
   reports on the strength of key order.  Like a limiter, an X-point is refused
   without ``[source] Normalised = true``.

.. note::

   **A diverted run chooses its branch first.**  The border makes the
   X-point's *position* an unknown, which it can be because it is
   differentiable.  On a diverted plasma the level set is disconnected across
   the null, and the machine has more than one discrete equilibrium; a cold
   run on the cut rule solves first with the X-point's element alone, on its
   own :math:`\psi_h`, and then with the X-point's patch warm from that
   answer. The run prints the first stage's Newton steps.

``examples/diverted-tokamak-xpoint.toml`` is the worked example, and
``examples/diverted-tokamak.toml`` is the same machine with the contact
prescribed instead — the comparison between the two is what
``tests/convergence/XPointBorder.cpp`` measures.

``[boundary.exterior]``
~~~~~~~~~~~~~~~~~~~~~~~

Present, this makes the run **free boundary**: :math:`\Gamma` is an artificial
boundary in the vacuum carrying no prescribed datum, and the exact exterior
Dirichlet-to-Neumann map stands in for everything outside it.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Radius``
     - *required*
     - :math:`\rho_\Gamma`, the radius of the semicircle, in metres. Must fit
       strictly inside the ``[mesh]`` box.
   * - ``CentreZ``
     - ``0.0``
     - The axial position of its centre.
   * - ``Modes``
     - ``4``
     - How many Gegenbauer modes, degrees :math:`2 \ldots \texttt{Modes}+1`.

The map is **diagonal**, which is why this block is three numbers rather than a
boundary-element solver: separating :math:`\Delta^*` in spherical coordinates
gives the Gegenbauer equation, whose modes
:math:`\rho^{1-n} C_n(\cos\theta)` each decay independently. The truncation at
``Modes`` is the only approximation in the exterior — the map is exact mode by
mode — and its error falls spectrally in the smoothness of the trace on
:math:`\Gamma`. The converged coefficients are printed by the driver and written
into the ``.nc`` as ``exterior_a2``, ``exterior_a3``, …; they *are* the exterior
solution, since :math:`\psi` outside the mesh is their sum against the basis.

.. warning::

   **The mesh must reach the axis exactly**: ``[mesh] RMin = 0``, and the driver
   refuses anything else. The separation above holds on a semicircle centred on
   the axis and nowhere else, so a box starting at :math:`R = 0.05` does not
   give a slightly worse version of the problem — the modes do not span its
   exterior at all. Every mode vanishes on the axis identically, so the flat
   side needs no treatment in the exterior and is ordinary fitted boundary.

   ``[boundary.exterior]`` and ``[boundary.shape]`` are **alternatives**, and
   naming both is refused: one makes :math:`\Gamma` a semicircle about the axis
   and the other a closed surface that may not reach :math:`R = 0`.
   ``[boundary] Type`` must be ``"zero"`` beside an exterior block, since
   :math:`\Gamma` carries the transmission condition rather than data.

.. note::

   **A limiter and an exterior coupling together are the machine case**, and
   they converge: :math:`\psi_{\mathrm{bnd}}` is one more border and the
   Gegenbauer coefficients are :math:`N` more, all on one factorisation per
   Newton step.  ``examples/limited-tokamak.toml`` is that case and reaches
   freegs4e's own answer to 1.3e-04.  With the limiter absent
   :math:`\psi_{\mathrm{bnd}}` stays at zero, so the plasma edge is the
   :math:`\psi = 0` contour rather than a contact.

``examples/free-boundary-halfdisc.toml`` is the worked example without a
limiter; ``examples/limited-tokamak.toml`` and
``examples/diverted-tokamak-xpoint.toml`` are the two machine cases.

``[output]``
------------

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Directory``
     - ``"."``
     - **Not created by MEQ.** A missing directory is exit code 3. Relative to
       the working directory.
   * - ``Prefix``
     - ``"meq"``
     - The stem of every output name; must not be empty.
   * - ``GridNR``, ``GridNZ``
     - ``129``
     - Sampling **nodes** for the gridded output, so the spacing is
       :math:`(R_{\max} - R_{\min})/(\texttt{GridNR} - 1)`. Nothing to do with
       ``[mesh] NR``.
   * - ``GridRMin``, ``GridRMax``, ``GridZMin``, ``GridZMax``
     - unset
     - The grid's extent, in metres. Each pair is given together or not at
       all; unset, the grid spans :math:`\Gamma`'s bounding box, or the mesh's.
       ``GridRMin`` must not be negative, and each maximum must exceed its
       minimum. Use it to sample on another code's nodes. A node outside the
       solved region reads ``inside = 0``, exactly as on the default grid.
   * - ``GridFunctions``
     - ``false``
     - Also write ``<Prefix>.mesh``, ``_psi.gf``, ``_grad_psi.gf`` and
       ``_psistar.gf`` for GLVis, as ``--gf`` does. Off because the ``.nc``
       carries the same mesh and coefficients and ``meq-convert`` makes these
       from it; see :doc:`output`.
   * - ``VTK``
     - ``false``
     - Also write ``<Prefix>/<Prefix>.pvd`` for ParaView, and an adaptive run's
       per-cycle series, as ``--vtk`` does. Off for the same reason.
   * - ``FluxSurfaces``
     - ``false``
     - Write ``<stem>_surfaces.nc``, the flux-surface geometry and the
       flux-surface averages against a flux label -- beside a box support, a
       mirror's open field lines between the throats instead. Off by default:
       it costs a contour trace and a fit per surface, and it is the one output
       that can be impossible on a run that solved perfectly well.
   * - ``FluxSurfaceCount``
     - ``24``
     - Surfaces in the family. At least 2.
   * - ``FluxAngleCount``
     - ``128``
     - Nodes on each surface, equispaced in the poloidal angle about the
       magnetic axis. At least 3.
   * - ``FluxInnerCut``, ``FluxOuterCut``
     - ``0.05``, ``0.95``
     - The range of normalised flux the family covers, strictly inside
       :math:`(0, 1)`. Both ends are cut and for different reasons; see
       :ref:`output-flux-surfaces`. A value at or past either end is **refused**
       rather than clamped, whether or not the file is being written.
   * - ``MirrorLineCount``
     - ``0``
     - Beside ``[source] SupportShape = "box"`` only: the open field lines in
       a mirror's family, evenly spaced in :math:`\psi_N`. ``0`` derives it,
       one per node of the band's expansion in :math:`\psi`, as many as
       determine it. Otherwise at least 2. See :ref:`output-mirror-lines`.
   * - ``MirrorNodeCount``
     - ``0``
     - A box's only: the nodes in :math:`s \in [-1, 1]` on each line,
       Chebyshev–Gauss–Lobatto points on each half, :math:`[-1, 0]` and
       :math:`[0, 1]`, sharing the midplane :math:`s = 0`. ``0`` derives it,
       :math:`2M - 1` for :math:`M` the band's nodes on each half, so that
       each half carries the band's own. Otherwise odd and at least 3.
   * - ``MirrorBandPsiNodes``, ``MirrorBandSigmaNodes``
     - ``0``
     - A box's only: the band's own Chebyshev nodes in :math:`\psi` and in
       :math:`\sigma` on each half (:ref:`output-mirror-lines`). ``0`` derives
       each on the counts ladder, which stops on what the lines deliver
       (``[accuracy] BandDeliveredShare``). Given, any count of at least 3,
       on the ladder's rungs or between them, is used as it stands; and they
       hold across runs a comparison of neighbouring states would otherwise
       see change, as a derived count can between two of them. A MaNTA
       coupling (``meq.manta``) sets 25 each where ``[accuracy] Target`` is
       1e-3 or looser, unless its ``[MEQEquilibrium]`` table or these keys
       say otherwise; at a tighter target it leaves them derived.
   * - ``MirrorBandStartNodes``, ``MirrorBandMaxNodes``
     - ``0``
     - A box's only: the counts ladder's first count and its cap, for each
       direction left to derive (:ref:`output-mirror-lines`). ``0`` is 9 (5
       for an element in :math:`\psi`, ``MirrorBandPsiBasis``) and
       65, four rungs. The cap is what stops the ladder before the band
       reaches round-off: raise it, and tighten ``[accuracy] Target``, to
       go on. The start is at least 3, the cap at least the start.
   * - ``MirrorBandWarmStart``
     - ``false``
     - A box's only, at fixed band counts: a state's band starts its Newton
       from the last state's band rather than from the rays. The band's
       equations can have more than one solution, and a start from another
       state can reach one that is not the field's; a warm band that lies
       off its field (below) is solved again from the rays. Measure it
       before relying on a saving.
   * - ``MirrorBandNewtonKrylov``
     - ``true``
     - A box's only, at fixed band counts: a state's band is solved from the
       last state's band by Newton-Krylov, GMRES on the residual's
       directional derivative preconditioned by the last band's LU, so a
       warm Solve's band factors nothing. A Newton step whose GMRES misses
       ``MirrorBandKrylovIterations`` refactorises there, and its LU
       preconditions the steps after it. It stops where the dense Newton
       does, at round-off of the band's extent. The band's equations read
       the field on the band's sides alone and can have more than one
       solution, so a start from another state can converge to one off the
       field: **a warm band whose nodes lie farther from the field's contours
       than 1e-4 of its extent, and 16 times farther than the
       band it started from, is solved again from the rays**. A warm band
       that stays is the dense Newton's to round-off: the lines depend on
       the states solved before at that level. **A band farther off than 1e-2 of
       its extent is refused, however it was reached**: it is not the
       field's band. An exact restart serves its snapshot's band again,
       and under ``[solver] TraceSolverReproducible`` every band is the
       dense Newton's from the rays, so two routes to one state then serve
       the same lines to the bit. A tangent asked of
       the band (a session's ``apply_response()``) refactorises at its
       answer first, one dense LU. ``false`` solves every band by the dense
       Newton from the rays.
   * - ``MirrorBandKrylovIterations``
     - ``0``
     - A box's only: GMRES's iterations a band Newton step takes before it
       refactorises. ``0`` derives it as the run goes: the seconds of a
       refactorisation over those of an iteration, as the run measures
       them, so that a step whose GMRES misses costs at most twice the
       cheaper choice; before the first are measured, the band's unknowns
       over 170. Where the derived cap binds, the answer's last bits
       depend on the timings; a fixed value makes them repeat.
   * - ``MirrorBandPsiBasis``
     - ``"chebyshev"``
     - A box's only: the band's basis in :math:`\psi`. ``"chebyshev"`` is one
       Chebyshev domain over the band. ``"elements"`` is
       elements in :math:`\psi`, each a Chebyshev expansion of its own: a
       profile whose second derivative jumps is resolved where the jump lies
       on an edge, and one domain converges on it slowly. The edges are
       ``MirrorBandPsiEdges``, or else each knot of a profile table whose
       second derivative jumps by more than ``[accuracy] Target`` of its
       largest slope. ``MirrorBandPsiNodes``, ``MirrorBandStartNodes`` (5
       by default) and ``MirrorBandMaxNodes`` are then an element's, and no
       count is derived whose storage is over twice one domain's at the cap
       in both directions. On smooth profiles one domain is the cheaper.
       A MaNTA coupling (``meq.manta``) reads the key from
       ``[MEQEquilibrium]`` too and puts the edges at MaNTA's faces.
   * - ``MirrorBandPsiEdges``
     - *none*
     - A box's only: the interior edges of the band's elements, in
       :math:`\psi_N`, ascending strictly between 0 and 1. It asks for
       ``MirrorBandPsiBasis = "elements"`` by itself, and is refused beside
       ``"chebyshev"``. They are then all the edges: the ladder splits none.
   * - ``MirrorStatusTolerance``
     - ``1e-3``
     - A box's only: :math:`\delta`, in :math:`[0, 1)`. A line's status bit is
       set where its ratio of field strengths is below :math:`1 - \delta`,
       with the resolution of :math:`B` along the line, relative to
       :math:`B` at the midplane, as a floor under :math:`\delta`; ``0``
       reads the bits at that floor alone. See :ref:`output-mirror-lines`.

See :doc:`output` for what gets written.

``[initialguess]``
------------------

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Type``
     - ``"none"``
     - ``"none"`` starts from the Dirichlet datum — a cold start. ``"ramp"``
       makes :math:`\psi` run from :math:`-\texttt{Amplitude}` to
       :math:`+\texttt{Amplitude}` across :math:`z`. ``"conductors"`` builds a
       guess out of this file's own ``[[coils]]`` — see below. ``"bump"`` is a
       paraboloid core. ``"gridfunction"`` reads a stored answer.
   * - ``Amplitude``
     - ``0.3``
     - For ``"ramp"`` and ``"bump"``; must be positive. For ``"bump"`` it is the
       peak value at the centre.
   * - ``CentreR``, ``CentreZ``
     - *``CentreR`` required for* ``"bump"``
     - The centre of the paraboloid, in metres. For ``"conductors"`` it is the
       guessed magnetic axis and is optional; leaving it out gives the
       conductors' field with no plasma column in it.
   * - ``RadiusR``, ``RadiusZ``
     - *``RadiusR`` required for* ``"bump"``
     - Its extent. ``RadiusZ`` defaults to ``RadiusR``. ``CentreR - RadiusR``
       must be strictly positive: a bump reaching the axis describes no plasma.
       For ``"conductors"`` these are the semi-axes of the plasma column and
       ``RadiusR`` defaults to half of ``CentreR``, which cannot reach the axis
       whatever ``CentreR`` is.

   * - ``File``, ``MeshFile``
     - *``File`` required for* ``"gridfunction"``
     - A previous run's ``<stem>.nc``, which carries its mesh and says what it
       holds — ``MeshFile`` and ``Content`` are then refused — or a stored grid
       function and the mesh it lives on, since a ``.gf`` cannot be read
       without its mesh. Relative to the configuration file.
   * - ``Content``
     - ``"remainder"``
     - What that file *holds*: ``"total"`` for :math:`\psi` or ``"remainder"``
       for :math:`\psi_p = \psi - \psi_c`. Read only with
       ``Type = "gridfunction"`` and a ``.gf`` — a ``.nc`` says for itself —
       and it matters only when this run subtracts; see below.

``Content`` says what a stored guess holds, because the file cannot
--------------------------------------------------------------------

A ``.gf`` carries the finite-element space and the coefficients and nothing
else, so a file written under ``[conductors] Model`` holds
:math:`\psi_p = \psi - \psi_c` and looks exactly like one that holds
:math:`\psi`. ``Content`` is where the file's author says which it is. **A**
``.nc`` **needs no such key**: its ``content`` attribute says which it holds,
the restart reads it from there, and ``Content`` beside a ``.nc`` is refused.

``"remainder"``, the default, is what a subtracting run writes and what every
file written before this key existed means. ``"total"`` says the file holds the
physical flux — a *meshed* run's answer, say — and MEQ takes :math:`\psi_c` off
it at every node as it reads it, reporting the largest shift on standard output.

**Without it one direction is unreachable, which is why this is not a second
spelling of the same thing.** Restarting a subtracted run from its own output
wants ``"remainder"``. Restarting from a meshed answer — the whole of the
coarse-then-fine route, where a cheap filament solve hands a meshed one a
starting point — wants ``"total"``, and there was no way to ask: the guess
arrived one entire conductor field away from where the solver believed it was.

The key describes the *file*, which does not change because the run reading it
did, so it is accepted and ignored on a run that does not subtract rather than
refused. :math:`\psi_c` is then zero and the two spellings mean the same file.

``Type = "conductors"`` builds the guess from what the file already says
-------------------------------------------------------------------------

A free-boundary problem has more than one converged solution, so something has
to say which is wanted — but that is a physical statement, not a flux field, and
MEQ has everything it needs to build one.

The guess is the sum of two things. The **conductors' own vacuum field**, over
the ``[[coils]]`` in this same file, computed by Carlson's elliptic integrals
and :math:`\Delta^*`-harmonic off the conductors at measured rate 2.00. And,
when ``CentreR`` is given, **the plasma's own current** — ``[source]
PlasmaCurrent`` spread uniformly over an ellipse about that guessed magnetic
axis.

The plasma half is what selects the branch. The conductors alone have the right
scale and topology outside the plasma and say nothing about the core; on
freegsnke's MAST-U they converge in nine iterations to a magnetic axis outside
the machine. The column is an **ellipse** rather than a point or a rectangle for
two measured reasons: the flux of a filament diverges logarithmically at the
filament, which puts an unbounded spike exactly where the axis search has to
look, and a uniform current density over a rectangle carries a logarithm in its
second derivatives at each of its four corners.

How well the ellipse matches the real plasma does not matter much. On MAST-U a
column tuned to the machine and a round one at the default ``0.5*CentreR`` reach
the same :math:`\psi_\mathrm{ax}`, the same :math:`\psi_\mathrm{bnd}` and the
same X-point to every printed digit, in the same number of Newton iterations.
``"bump"`` gives
:math:`\psi = \texttt{Amplitude}\,(1 - (\Delta R/\texttt{RadiusR})^2 - (\Delta z/\texttt{RadiusZ})^2)`
where that is positive and zero elsewhere.

.. important::

   **Once the boundary is free the guess is part of the problem statement.** A
   ramp is antisymmetric in :math:`z` and describes no plasma; it exists so that
   :math:`\psi = 0` falls in the interior and the trivial branch is not a fixed
   point. A free-boundary problem has **more than one converged solution**, and
   the guess is what says which of them is reported — so a core is what selects
   the branch that is an equilibrium. See :doc:`validation`, where three solve
   routes reach discrete solutions 9.4 % apart and the physical root lies
   *between* two that an amplitude sweep reaches.

The ramp is not a nicety: see :ref:`sources-trivial-branch`. A stored guess on
the *same* mesh is an exact restart; on a different one it is interpolated. It
is applied on the first cycle only — later adaptive cycles warm-start from the
previous cycle.

``[adaptivity]``
----------------

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Enabled``
     - ``false``
     - 
   * - ``MaxIterations``
     - ``10``
     - Counts **solves**, not refinements: 4 means at most 3 refinements.
   * - ``Strategy``
     - ``"doerfler"``
     - ``"doerfler"`` or ``"maximum"``.
   * - ``Theta``
     - ``0.6``
     - In :math:`(0, 1]`. **The two strategies read it oppositely** — see
       :doc:`adaptivity`.
   * - ``TargetError``
     - ``1.0e-6``
     - Absolute, in the estimator's own norm. Given, the loop stops on it;
       absent, with ``[accuracy] Target`` given, the loop stops on an
       estimate in ``Target``'s units instead (:ref:`adaptivity-to-target`).
   * - ``SessionMargin``
     - ``0.5``
     - In :math:`(0, 1]`. Beside a box whose :math:`F` jumps at a label, every
       element the label cuts whose label term exceeds ``SessionMargin``
       times ``[accuracy] Target`` is refined as well as Dörfler's set
       (:ref:`adaptivity-label-term`), and a loop stopping on ``Target``
       stops at this share of it. The term falls about twofold per
       refinement, so the default leaves one refinement's room under the
       target.
   * - ``OneShot``
     - ``false``
     - Boolean. In a loop stopping on ``Target``, refine an element the
       label term marks along the label as often as ``LabelRate`` predicts,
       before the next solve, rather than once a cycle
       (:ref:`adaptivity-to-target`). Off by default: measured, it cost
       more solve time than it saved.
   * - ``LabelRate``
     - ``1``
     - Positive. The power of :math:`h` the label term falls as, by which
       ``OneShot`` predicts how often to refine an element a label cuts
       before its next solve. The default is the term's own form.

.. _configuration-accuracy:

``[accuracy]``
--------------

One number, ``Target``, is the relative accuracy asked of a final quantity,
and every tolerance that is an accuracy target, or was derived from one,
follows it by the ratio it was measured at. The default, 5e-7, is MEQ's
standard in single precision as in double, and each derived tolerance is
exactly what it was before the target was a key. A run that wants less,
1e-4 or 1e-5, sets ``Target`` and runs faster at the lower resolution that
reaches it; a run that wants more sets it lower, raises the resolution
(the band counts' cap, ``PolynomialDegree``, the mesh) and
can converge down to the working precision's round-off. **The target is a
request and not a guarantee**: it sets when the derived loops stop, and the
discretisation's own error, chosen by ``PlasmaSize``, ``PolynomialDegree``
and the counts, is what the answer then is.

.. list-table::
   :header-rows: 1
   :widths: 24 16 60

   * - Key
     - Default
     - Meaning
   * - ``Target``
     - ``5e-7``
     - In :math:`(0, 1)`. The accuracy target the tolerances below
       follow, the exact cut rule's ``InterfaceTolerance`` and
       ``InterfaceOrder`` (``[discretisation.cut]``), and the content
       moments' rule (``[discretisation] ContentMomentOrder``,
       ``ContentMomentInterfaceOrder``).
   * - ``BandDeliveredShare``
     - ``0.1``
     - In :math:`(0, 1]`. A box's band, as the run solves it for its open
       field lines: the counts ladder stops refining a direction once what
       the lines deliver (each line's :math:`R` at the midplane,
       :math:`V'`, its lengths and throat fields and their
       :math:`\psi`-derivatives, and every node's :math:`R`, :math:`z`,
       :math:`B` and their derivatives) changes from the last rung by at
       most this share of ``Target``, relative to each quantity's largest
       value. The change measures the coarser rung's error, so the answer
       kept, the finer rung's, is usually well inside it. Where one
       direction reaches ``MirrorBandMaxNodes`` with its change above that,
       the run warns, and the other direction is refined only while it could
       still matter beside it.
       ``MirrorBandPsiNodes`` and ``MirrorBandSigmaNodes`` fix the counts
       instead.
   * - ``BandTailTolerance``
     - ``Target/100``
     - A box's band solved without its lines (``meq::Run::inverseBand()``):
       the counts ladder stops a direction when its coefficient tail,
       relative to the band's extent, is below this. The run's own band
       stops on ``BandDeliveredShare``.
   * - ``BandStepTolerance``
     - ``Target/1000``
     - A box's band: the band Newton stops on a step at most this, relative
       to the extent. Derived, it is never below 64 epsilon of the working
       or the data's precision; given, it is used as it stands.
   * - ``QSolveTolerance``
     - ``2e-3 Target``
     - The q-driven solve (``SafetyFactorFile``): the removable residual of
       its Gauss-Newton on the relative misfits of the q rows (1e-9 at the
       default target).
   * - ``TracerTolerance``
     - ``2e-6 Target``
     - The flux-surface tracer's corrector and ray tolerance, relative to
       the field's scale (1e-12 at the default target), floored at what the
       working precision reaches.

Each key beside ``Target`` replaces its derivation and leaves the others on
the target. A mirror's mesh follows it, and Newton's stop with it, where
``[mesh.generate] SizeFromSource`` asks (:ref:`configuration-size-from-source`).
What does not follow it otherwise: ``[solver] NewtonRelativeTolerance`` and
``NewtonAbsoluteTolerance``, requests in the residual's units with their own
keys; ``[adaptivity] TargetError``, absolute in the estimator's norm; the
resolution keys (``PolynomialDegree``, the mesh sizes, ``Modes``, the cut
rule's ``VolumeDegree``, the coils' ``QuadratureOrder``, ``ToroidalKnotCount``,
``MidplaneGaugeKnots``, ``MirrorBandStartNodes`` and ``MirrorBandMaxNodes``);
round-off guards, which are multiples of the working precision's epsilon;
and modelling thresholds such as ``ThroatWarningRatio`` and
``MirrorStatusTolerance``. From Python, ``Equilibrium.from_dict`` takes
``{"accuracy": {"Target": 1e-4}}`` like any other table.

.. _configuration-q-driven:

Driving the equilibrium by :math:`q(\Psi)`
------------------------------------------

Every other configuration in :doc:`examples` **prescribes** the toroidal field
and reports the safety factor as an output. A transport code hands an
equilibrium code the other way round: :math:`q(\Psi)` is the target and
:math:`g(\Psi)` is what has to be found. ``[source] SafetyFactorFile`` is that
run, and ``examples/q-driven.toml`` is the worked example.

The algebra is a division. RoPP (142) gives

.. math::

   q = \frac{V' \, g \, \langle R^{-2}\rangle}{4\pi^2},
   \qquad\text{so}\qquad
   g = \frac{4\pi^2 q}{V' \, \langle R^{-2}\rangle},

one division per flux surface at **fixed geometry**. What makes it a solver is
that :math:`V'` and :math:`\langle R^{-2}\rangle` are functionals of the
solution, and the solution depends on :math:`g`. So the loop is

.. code-block:: text

   solve  ->  extract the surfaces  ->  invert  ->  rebuild gg'  ->  solve

and its fixed point is an equilibrium whose own :math:`q` is the one asked for.

How it is solved
~~~~~~~~~~~~~~~~

:math:`g^2` is carried as its **values at a set of flux surfaces, the knots**,
interpolated by a not-a-knot cubic in the source's :math:`\Psi`, and the run
solves for them: :math:`q` is matched at every knot, and the scale pin
(below) is one more condition. The knots **follow the mesh** — about two
surfaces per element across the minor radius, uniform in
:math:`\rho = \sqrt{\Psi_N}`, the innermost and outermost one knot spacing from
the axis and from the edge — so there is no degree or count to choose, and the
delivered :math:`q` converges to the requested one as ``RefinementLevels`` and
``PolynomialDegree`` rise. The run prints how many knots it used and over what
range. Outside the innermost and outermost knot, :math:`g^2` is the end cubic
continued and the table is not imposed there; that layer is one knot spacing
wide and shrinks with the mesh. ``[output] FluxSurfaceCount`` is the surfaces
file's and has nothing to do with the loop.

The conditions are solved by **Gauss-Newton**: the :math:`q` rows in least
squares, the pin exactly. :math:`q` cannot be met at every knot exactly — the
discrete problem is not exactly consistent — and what is left, the **misfit**,
falls as the discretisation refines; no :math:`q` condition is dropped. Its
Jacobian is the **linearised solve's exact tangent**: one back-solve per knot
on the factorised Newton matrix of the equilibrium. Then comes the flux-surface
extraction's derivative along each tangent field. That is the derivative of
the extraction's own quadrature, each node's ray root and metric moved, and it
is not a difference. No equilibrium is re-solved and no surface re-traced to
form it. So a Gauss-Newton step costs one equilibrium (more if the line search
backs off), :math:`m` back-solves and two extractions of an :math:`m`-surface
family. Every solve is warm-started from the last.

A relaxed Picard iteration cannot replace the Newton, and that is a theorem
rather than a preference: the inversion :math:`g = 4\pi^2 q/(V'\langle
R^{-2}\rangle)` iterated with relaxation :math:`\omega` has derivative
:math:`1 + \omega(G' - 1)` at its fixed point, which exceeds one for **every**
:math:`\omega > 0` when :math:`G' > 1`.

One thing to get right
~~~~~~~~~~~~~~~~~~~~~~

**The table is in the source's** :math:`\Psi`, one on the axis — like every
other profile table in ``examples/``, and unlike the flux-surface family's own
label, which is zero there. MEQ owns the reflection between them. A table
written the other way round does **not** fail: it converges, at full order, to
an equilibrium with its **shear reversed**, which is a configuration a real
machine can have and which nothing downstream will look at twice. The table
should cover the knots' range; past its ends it is continued linearly.

.. _configuration-q-driven-scale:

The scale: exactly one of ``R0B0``, ``ToroidalFlux`` and ``PlasmaCurrent``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**A target** :math:`q(\Psi)` **and a pressure** :math:`p(\Psi)` **do not
determine the equilibrium.** Fixed-boundary equilibria sharing the two form a
one-parameter family: :math:`q` sets the pitch of the field lines and not the
strength of the field — the reason VMEC wants ``PHIEDGE`` beside
:math:`\iota(s)`. Along the family :math:`g` and :math:`\psi_\mathrm{ax}` grow
together. So a q-driven run names **exactly one** more scalar, which selects
the member:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Key
     - What it holds
   * - ``R0B0``
     - :math:`g` on the boundary, T m: the vacuum toroidal field, read as
       :math:`g^2` continued to :math:`\Psi = 0`. The loop opens at this
       constant :math:`g`.
   * - ``ToroidalFlux``
     - :math:`\Phi_\mathrm{edge}`, Wb: the **delivered** toroidal flux,
       :math:`\int_\mathrm{plasma} g(\psi)/R\,\mathrm{d}A` over the solved
       equilibrium with its own :math:`g`, signed as the target :math:`q`. On
       a curved boundary the integral runs over the mesh, so the thin band
       between the mesh and the boundary is not counted, as it is not for
       :math:`I_p`. **Refused beside a limiter or an X-point**: there
       :math:`\psi_\mathrm{bnd}` is free, and the integrand,
       :math:`g(0) \neq 0` at the edge, jumps as the edge moves across the
       quadrature points, so the delivered flux is not differentiable in the
       state. Pin ``R0B0`` or ``PlasmaCurrent`` there.
   * - ``PlasmaCurrent``
     - :math:`I_p`, A. The profile scale stays one, so :math:`p` is the
       table's.

**Naming none is refused**, since the problem then has no answer to find, and
**naming two is refused** too: each alone selects the equilibrium.

**The pin is met exactly** and the :math:`q` rows in least squares at each
level of the scale, so every pin chooses from the same set of answers: an
equilibrium solved under one pin is returned by the other two when they are
set to the values it reads. Every q-driven ``<stem>.nc`` reports all three of
its answer's own scalars, as ``edge_toroidal_field``, ``toroidal_flux`` and
``plasma_current``, beside ``scale_pin``, the key the run was given, the
loop's cost, ``toroidal_loop_iterations`` and ``toroidal_loop_equilibria``, and
what its answer is worth: ``toroidal_loop_misfit``, the largest relative miss
of :math:`q` at the knots, ``toroidal_loop_residual``, the part of the residual
a further step could still remove, which convergence is judged on,
``toroidal_loop_threshold``, the larger of the tolerance and the floor it was
judged against, and ``toroidal_loop_conditioning``, the Jacobian's
:math:`\sigma_\mathrm{min}/\sigma_\mathrm{max}`. The run prints the scale as
``its scale:``. The numbers behind these choices are in ``MEASUREMENTS.md``
(M-353, M-357, M-361, M-362 and the q-driven solve's own entries) — measure
them on your own case.

When the loop does not converge
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Converged means the part of the residual a further Gauss-Newton step could
remove has reached its floor, and nothing else does.** Every evaluation is an
equilibrium solved only to ``[solver] NewtonRelativeTolerance`` (floored at
ten machine epsilon), so the rows are noisy, and no residual below that noise
means anything. MEQ derives each row's floor from that tolerance and judges
the loop against the larger of the floor and a tolerance of ``1e-9``; the
status line says which. A loop that stops *above* its threshold — a line search
that cannot decrease the residual — has **not** converged and is reported as
such. Loosening ``NewtonRelativeTolerance`` raises the floor with it: the loop
cannot be asked for more than the solves it is made of.

**The floor is a model, and MEQ checks it against the rows themselves.**
Where the floor rather than the tolerance is what the loop is judged on, the
first time the removable residual comes within ten floors MEQ evaluates that
point again from two other starting fields and takes four standard deviations
of the change as a row's floor too, if it is the larger; and a loop that stalls
above its floor is measured the same way before it is called a failure. In
double the tolerance is far above the noise and none of this runs.

**The run exits 2 and writes nothing**, whatever the reason the loop stopped —
a stalled line search, a rank-deficient Jacobian, or the iteration cap:

.. code-block:: text

   MEQ: the q-driven outer loop did not converge: the outer Newton on the toroidal field did not converge: ...

The run is solving *for* :math:`g`, so without a converged :math:`g` there is no
equilibrium it owes. The bordered retry rung of :ref:`running-failure` is **not**
run for this failure: it re-solves one equilibrium at whichever :math:`gg'` the
loop last tried, which converges perfectly well to the equilibrium of a
prescribed field nobody asked for, with a :math:`q` that is not the target. The
loop already absorbs every failed inner solve as a rejected trial step. There
is no key to accept the last iterate instead. A loop that *converges* and whose
answer then fails to re-solve is retried as any other failed solve is.

``meq --q-iteration-cap N`` caps the Gauss-Newton at ``N`` iterations, 30 by
default, which bounds the run's cost; it cannot change the :math:`g` a
converging loop reports, only whether it reports one.

What the run writes
~~~~~~~~~~~~~~~~~~~

The answer is :math:`g`, so it goes into the interchange file: ``<stem>.nc``
carries ``toroidal_field_driven``, ``g_squared_knots`` — the knots' labels in
the family's :math:`\Psi_N`, zero on the axis — and ``g_squared``, :math:`g^2`
at them, and ``safety_factor_target``, with the scale attributes above. Between
the knots :math:`g^2` is the not-a-knot cubic in :math:`\Psi = 1 - \Psi_N`.
There is no ``GGPrimeFile`` beside the output for a reader to look the field
up in, which is why it is recorded rather than left to the configuration; a
restart from the file opens the loop at that :math:`g^2`, read at its own
knots.

**And with** ``[output] FluxSurfaces`` **this is the one route whose surfaces
file reports** :math:`q` **itself.** Everywhere else a ``meq::Source`` carries
:math:`g g'` and not :math:`g`, so there is no :math:`g` to build
:math:`V' g \langle R^{-2}\rangle / 4\pi^2` from and the ``safety_factor``
column is absent rather than zero — see :doc:`output`. Here the loop solved for
:math:`g`, so the column is written, and the round trip can be read straight off
the file: the reported :math:`q` against the table the run was given.

``BorderRegularisation``, ``BorderCollinearityRegularisation``
   Levenberg damping on the dense border solve, so a near-singular Schur
   complement gives a damped step instead of failing. Both default to ``0.0``,
   which is off and leaves the solve bit-identical. The damping is scaled by the
   relative merit, so it vanishes as the solve converges and cannot cost the
   quadratic endgame. ``BorderCollinearityRegularisation`` weights a per-row
   penalty on border rows that have gone parallel to one another, and does
   nothing unless ``BorderRegularisation`` is also set.

``TopologyRetry``
   How many gentle (0.75) reductions a trial step that could not be evaluated at
   all -- a normalisation the source refuses, an X-point outside the mesh -- gets
   before the ordinary halving line search takes over. Default ``0``, which is
   off. A step that breaks the plasma's topology and a step that merely made the
   residual worse are different failures; this is what lets the first be treated
   as one.

``UpDownSymmetry``
   Project every Newton iterate onto the subspace of fields even in :math:`z`.
   Default ``false``. A double null has two saddles at identical flux and
   ``[boundary.xpoint]`` follows whichever its seed is nearer; with the
   constraint on, the two are exactly degenerate and the choice stops mattering.

   **It needs a mirror-symmetric mesh and it refuses one that is not.** The
   projection averages each degree of freedom with the one at its own
   reflection, so a degree of freedom with no partner has nothing to average
   against; MEQ names the first such element rather than projecting away an
   asymmetry the mesh describes. That is a real restriction rather than a
   formality: an unstructured mesher given a perfectly symmetric machine does
   not generally return a symmetric mesh, and neither does a triangulated
   Cartesian grid, which splits every cell along one diagonal. A quadrilateral
   grid symmetric about :math:`z = 0` does.

   **Where MEQ makes the mesh, say so there too.** Set
   ``[mesh.generate] Symmetric = true``, which meshes :math:`z \ge 0` and
   reflects it. Asking for ``UpDownSymmetry`` on a generated mesh *without*
   that key is a **parse error**, because the mirror maps are built inside the
   nonlinear solve rather than at setup — the refusal would otherwise arrive
   minutes in, after the mesh, the spaces, the assembly and the initial guess.
   A mesh you made yourself is left alone: MEQ cannot know whether it is
   symmetric without looking, and finds out the slow way.
