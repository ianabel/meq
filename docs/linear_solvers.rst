Linear solvers and threading
============================

A hybridized HDG scheme needs exactly two linear solvers: one for the global
face-coupled trace system, one for the small dense per-element systems. MEQ has
a **third**, and it is not an oversight — it is the price of using Newton.

.. list-table::
   :header-rows: 1
   :widths: 26 30 44

   * - System
     - What MEQ uses
     - Notes
   * - Global trace
     - A sparse direct solver, selectable at run time
     - See below. MEQ needs UMFPack or PARDISO in MFEM, and does not configure without one.
   * - Per-element dense
     - Partial-pivot LU, as a :math:`2\times 2` block
     - LU on the flux block, a local Schur complement, LU on that.
   * - Per-element **nonlinear**
     - An element-local Newton
     - **Only under** ``CondenseThenLinearise``. MEQ's default ordering removes
       it entirely; see :ref:`nonlinear-ordering`.

And a fourth thing that is not a fourth solver: when :math:`\psiax` is an
unknown, the bordered system is solved by block elimination against the *same*
factorisation of the trace Jacobian, costing one extra backsolve per Newton step
and nothing else. See :doc:`normalised_flux`.

.. _linear-trace-solver:

Choosing a trace solver
-----------------------

.. code-block:: cpp

   if ( meq::GradShafranovSolver::traceSolverAvailable(
            meq::GradShafranovSolver::TraceSolver::Pardiso ) )
       solver.setTraceSolver( meq::GradShafranovSolver::TraceSolver::Pardiso );

.. list-table::
   :header-rows: 1
   :widths: 18 26 56

   * - Backend
     - Needs
     - Notes
   * - **``Pardiso``**
     - oneMKL
     - **The default wherever the build has it.** Measurably faster than
       UMFPACK on both the factorisation and the backsolve even
       single-threaded, and — the reason it is the default rather than merely
       an option — it is the only one of the two whose MKL threads are
       spendable alongside ``AssemblyMode = "threaded"``. See
       :ref:`linear-threading`.
   * - ``UMFPack``
     - SuiteSparse
     - **The default on a build without oneMKL**, being the one package present
       in every build, and what every convergence rate in the suite was
       measured with. oneMKL's licence is not everybody's to accept, which is
       why the fallback is where it is rather than being dropped.
   * - ``cuDSS``
     - CUDA and cuDSS, and an ``mfem::Device`` configured **before** the solver
       is built
     - Correct — it agrees with UMFPACK to round-off — but see the warning
       below about timing it.

.. important::

   **Choosing among them is never a numerical decision.** All three drive the
   whole solver to the same recovered :math:`\psi` to round-off, and the test
   suite pins them against each other. It is a performance and licensing choice.

Why a direct solver at all
--------------------------

Because at these sizes it wins. A two-dimensional serial problem with a few tens
of thousands of trace degrees of freedom factorises in a fraction of a second.
Algebraic multigrid earns its place in three dimensions or in parallel, and
serial MFEM has none in any case.

The trace system is also **not symmetric** on MEQ's headline configuration —
see :ref:`formulation-symmetry` — so an unsymmetric LU is the right kind of
factorisation. On a *fitted* mesh the matrix is symmetric and negative definite,
so a Cholesky factorisation or a symmetric Krylov method on :math:`-A` would
apply there; it would be wrong wherever :math:`\Gamma` is curved, which is what
MEQ is for.

.. note::

   **The symbolic factorisation is reused across Newton steps.** The sparsity
   pattern does not change between iterations, so re-analysing it every time
   throws away a substantial fraction of each step for no numerical gain. It is
   switched on for the Newton and Picard paths and deliberately off for the
   linear path, where the object is factorised once and destroyed.

   MEQ verifies this **by count rather than by clock** —
   :cpp:func:`meq::GradShafranovSolver::symbolicFactorisations` against
   :cpp:func:`meq::GradShafranovSolver::numericFactorisations` — on purpose: a
   timing would be a measurement about the machine, and this is a measurement
   about the code. It is also the only thing that could notice the reuse
   lapsing, since a lapse costs speed and nothing an error norm could ever see.

.. _linear-threading:

Threading
---------

There are **two** independent knobs, and sweeping them together is actively
misleading.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Variable
     - Drives
   * - ``OMP_NUM_THREADS``
     - The threaded element assembly, if enabled, and PARDISO's own calls,
       set around each call alone (``[solver] TraceSolverThreads``, by
       default ``"openmp"``).
   * - ``MKL_NUM_THREADS``
     - UMFPACK's BLAS, every other MKL call, PARDISO's internals only under
       ``TraceSolverThreads = 0``, **and the element-local dense
       factorisations**.

That third entry is the surprise, and it is why the axes must be separated.

.. warning::

   **With serial assembly, set** ``MKL_NUM_THREADS=1``. MEQ's inner loop
   factorises a great many *small* dense matrices — one or two per element, per
   residual evaluation — and above a block size that depends on your BLAS each of
   those calls pays for a thread fork and a barrier that dwarfs the arithmetic.
   Measured on the development machine, a whole nonlinear solve at :math:`k = 3`
   went from 0.28 s to **107 s** when MKL threads were turned on under serial
   assembly.

   Where the threshold sits is a property of your BLAS, not of MEQ, so **measure
   it on your machine**. Every registered test sets the variable for itself, and
   it is a no-op on a machine without MKL.

.. important::

   **Threaded assembly removes this constraint, and that is the main reason to
   take it.** MKL suppresses its own threading inside an *active* OpenMP parallel
   region. Once the element loop is itself such a region, the element-local dense
   work is nested, MKL runs it sequentially, and ``MKL_NUM_THREADS`` costs it
   nothing — while the trace solve, which runs on the master thread outside any
   parallel region, still gets all of them.

   Measured on a whole nonlinear solve at :math:`k = 3`, ``OMP_NUM_THREADS=8``:

   .. list-table::
      :header-rows: 1
      :widths: 34 33 33

      * -
        - ``MKL_NUM_THREADS=1``
        - ``MKL_NUM_THREADS=8``
      * - Serial assembly
        - 0.2797 s
        - **107.19 s**
      * - Threaded assembly
        - 0.0927 s
        - **0.0834 s**

   A factor of **1285** between the two modes with MKL threads on, and threaded
   assembly is simply immune. This is what makes PARDISO's MKL threads spendable
   at all: earlier versions of this page said MEQ "cannot have both" and that
   resolving it needed either a thread-count scope around the trace solve or a
   batched local factorisation. Neither turned out to be necessary.

   **This is MEQ's default configuration**, and the two keys default to it
   together for this reason: ``AssemblyMode = "threaded"`` and ``TraceSolver =
   "pardiso"`` wherever the build has oneMKL. What is left to you is the
   environment — set ``OMP_NUM_THREADS`` and ``MKL_NUM_THREADS`` to the *same*
   value greater than one.

   MEQ does not set either variable for you, and will not: they are
   process-wide, a library has no business writing them, and the registered
   tests deliberately pin ``MKL_NUM_THREADS=1`` because the bit-exactness
   assertions between the assembly modes hold at that value and not above it
   — threaded MKL reassociates a blocked BLAS-3 differently, which is
   arithmetic and not a race.

.. note::

   **Do not read the process's CPU percentage as a utilisation.** Both thread
   pools spin at their barriers before sleeping, and on a free-boundary run
   that spin is about two fifths of the CPU time. Measured on the development
   machine at ``OMP_NUM_THREADS=8`` and ``MKL_NUM_THREADS=8``, setting
   ``OMP_WAIT_POLICY=passive`` takes the process from about 308% to about 188%
   and costs roughly **1.5%** of the wall clock. The two pools contribute
   independently and about equally.

   So ``passive`` is worth setting if you are sharing a machine or are charged
   for CPU time. It is not a speed-up, and it is not quite free either.

   It is worth setting for a second reason that has nothing to do with that
   trade: ``meq --profile``'s ``cores`` column is meaningless without it. Under
   the default policy a **serial** leg reads *high*, not low — the other seven
   threads are spinning through it — so on the same run a leg that reads 1.01
   cores under ``passive`` reads 5.76 under the default.

.. note::

   **A free-boundary run does not scale like a fixed-boundary one, and the
   reason is not in MEQ.** With :math:`\psi_{ax}`, :math:`\psi_{bnd}`, the
   plasma current, the X-point and the exterior modes all unknowns of one
   Newton, each step applies the Jacobian's inverse to every border column, so
   the trace backsolve and the element loops either side of it run once per
   column. Measured on the TCV-shaped machine case at eight threads under
   ``passive``: the residual runs on about 7 cores, but the elimination loop
   (``NPCReduce``) speeds up about 5 times, the recovery loop (``NPCRecover``)
   about 4.5 times, and the per-column staging around them (about 7 ms a call)
   not at all. Eight cores buy about 3.3 on the whole run. See
   ``MEASUREMENTS.md`` M-300 and M-304.

   ``meq --profile`` prints the leg split, including that one, so you can see
   where your own case sits rather than assume it matches.

   ``meq --trace-solver-stats`` lets PARDISO print its own report of every
   factorisation and solve. Read it for two numbers: how many pivots each
   factorisation perturbed, and how many iterative-refinement steps each solve
   then took. A refinement step is a product with the matrix and another solve
   of every border column, so it multiplies the backsolve leg. ``--profile``
   prints the same two counts on one line, read from the solver rather than
   from its report.

   ``meq --trace-refinement-cap N`` sets PARDISO's refinement cap, ``iparm[7]``.
   MEQ's default is ``0``, which refines only after a factorisation that
   perturbed a pivot; MFEM's own default is 2, and a negative value is the cap
   with the residual in extended precision. On the TCV- and DIII-D-shaped
   machine cases no pivot is perturbed, so ``0`` takes no refinement step.
   Against 2, the backsolve is 4 to 5 times faster and the whole run 10 to 18%
   faster, and the answer moves by about ``1e-14`` relative. ``--profile``'s
   line reports the perturbed pivots, so you can check that your own case is in
   the same position, and ``--trace-refinement-cap 2`` reruns it the other way.
   It is a diagnostic rather than a configuration key, because whether a
   different cap changes your answer is a measurement.

.. warning::

   **UMFPACK can never take MKL threads**, whatever the assembly mode. Its BLAS
   calls happen in the trace solve, on the master thread, outside any parallel
   region — so they are not nested and get the full thread count, which is
   exactly the fork-and-barrier collapse described above. If
   ``MKL_NUM_THREADS`` is greater than one, use PARDISO.

   And **do not** combine threaded assembly with ``OMP_NUM_THREADS=1`` and MKL
   threads. A one-thread team does not get the nested-region suppression, and the
   element-local work then pays full MKL threading on every call. MEQ warns about
   this combination at startup.

Threaded assembly
~~~~~~~~~~~~~~~~~

:cpp:func:`meq::GradShafranovSolver::setAssemblyMode` threads **every**
element-local loop in the hybridization: the assembly, and — since MFEM threaded
its ``MultNL`` — the residual and the Jacobian, which is to say every step of
the nonlinear solve. It requires MFEM built with both OpenMP and thread safety,
and it *aborts* rather than falling back without them, so MEQ refuses it at the
setter with a clear message instead and falls back to serial when the mode was
merely inherited rather than asked for.

The two modes agree **bit for bit at** ``MKL_NUM_THREADS=1``, which MEQ asserts
as an exact equality rather than a tolerance, on a linear source *and* on a
nonlinear one. The mechanism is specific: element-local arithmetic reassociates
nothing, the scatter into the trace matrix stays serial and in element order, and
where a colouring is used instead it only changes the order in which a face's two
elements accumulate — and :math:`a + b = b + a` exactly.

.. note::

   Above ``MKL_NUM_THREADS=1`` the two modes differ at round-off — about
   1e-15 in :math:`\psi` — because the serial path hands MKL many threads and
   the threaded path hands it one, and a blocked BLAS-3 sums in a different order
   from an unblocked loop. That is arithmetic reassociation inside MKL, not a
   race, and it is why the exactness assertions run at one MKL thread.

.. note::

   **The default is** ``Threaded`` **on a build that supports it, and it was**
   ``Serial`` **until 2026-09-04.** The change is a change of measurement rather
   than of opinion, and the earlier reasoning is worth knowing because it was
   correct at the time.

   An automatic gate on thread availability had been written and removed: a test
   that assembles a small system hundreds of times inside a bordered Newton got
   **1.8× slower** under it, because the library forks a team and buffers *per
   call*, so a caller that assembles once amortises that and a caller that
   assembles repeatedly pays it every time. Mesh size did not separate the two
   cases, so the solver could not know which caller it had.

   **That argument was about the assembly loop, which was then the only loop the
   flag touched.** Now that the residual and the Jacobian are threaded too, a
   bordered Newton is dominated by work the flag *does* parallelise. The same
   test, same machine, re-measured: **3.2 s serial against 1.33 s threaded** —
   2.4× faster where it was 1.8× slower. The heaviest test in the suite went from
   233 s to 138 s.

   At one thread the flag is a wash (1.01), which is what makes it safe as a
   default; the older note recording 0.86× there no longer holds.

There is still a ceiling, and it is the scatter into the trace matrix. That
cannot be threaded — an unfinalized sparse matrix carries one insertion cursor
for the whole matrix, so two threads writing provably disjoint rows still
collide, and the failure is a hang rather than a wrong answer.

Measuring performance
---------------------

``tests/performance/`` holds the harness and ``scan.sh`` drives it, one process
per point — because MKL fixes its threading at first use, so an in-process sweep
would measure the first setting several times over.

It is deliberately **not** a registered test. Everything it reports is a timing,
and a threaded timing on one machine is a measurement about that machine.

.. warning::

   **A GPU device timing must synchronise inside the timing loop.** A device
   solver queues work on a stream and returns; timed without a synchronise, a
   large factorisation reads several orders of magnitude too fast — and
   *plausibly* so. MEQ's harness synchronises for **every** solver, CPU ones
   included, so that the synchronise can never be the thing that was forgotten.

.. note::

   **Local GPU results here are correctness evidence, not performance
   evidence.** The measurements in this manual are taken from a double-precision
   build, and consumer graphics cards run double precision at a small fraction
   of their single-precision rate where datacentre parts run it at about half —
   so a device timing on a workstation can invert the conclusion a production
   part would give. A single-precision build exists and is the answer on a part
   with that penalty; :ref:`install-precision` says how the two differ.
