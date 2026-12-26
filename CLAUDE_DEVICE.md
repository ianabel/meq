# The device, threading contracts, and single precision

**`CLAUDE.md`'s device half**: every defect class met in making MEQ run under an
`mfem::Device`, the instruments that find them, the residency work, cuDSS, the
threaded-assembly promise MEQ makes to MFEM, the integrator inventory and the
batched routes, and the single-precision build. `DEVICE-PLAN.md` is the plan;
these are the findings.

**The standing rules are `CLAUDE.md`'s.** Measurement tables live in
`MEASUREMENTS.md` under stable `M-nn` anchors, which are not renumbered. The
file is written in the present tense: what is, what is open and what the rule
is, with no history. What was decided against is `CLAUDE_DECLINED.md`.

## Where it stands

* **`--device cuda` reproduces `--device cpu` to every printed digit** on the
  production cases. M-238's sweep covers 29 of the 44 shipped examples, and
  with M-239 and M-299 repaired (below) all 29 reproduce; sweeping the other
  15 is open. Three of upstream's four element-local groups run on
  the device — local factorisation, the NPC traversal, the trace assembly — and
  MEQ's integrand does too. The solve leg is at parity with the host; what a
  device run loses, 1.07–1.13× on the wall, is host threading it has to give up
  (→ **[M-223](MEASUREMENTS.md#m-223)**). Beyond the 29: the four Picard and
  Newton paths of `NewtonConvergence`, a limited frozen-support case under
  `debug`, and both midplane gauges of the three-species mirror reproduce the
  host (→ **[M-318](MEASUREMENTS.md#m-318)**).
* **The driver's device defaults**, each applied only where the file said
  nothing: `LocalFactorMode`, `TraceAssemblyMode` and `AssemblyMode` batched
  (below), and cuDSS as the trace solver under CUDA. Threaded assembly is refused above one thread, and
  `TraceSolver = "cudss"` is refused without a Device.
* **`[discretisation] TauFollowsReaction` is refused under `--device`.** A
  state-dependent `τ` puts the face constraint on MFEM's live non-linear slot.
  The residual and the gradient take upstream's seam wherever the device
  integrand does (M-540); the border columns' face term, the frozen `τ` of the
  reconstruction, its tangent (`ReconstructTangent()`'s per-element route) and
  every `RotatingSource` residual are still host loops.
  `DEVICE-PLAN.md` §8 has the rest of the port.
* **The exact cut rule runs under a Device on `meq::DeviceCutRoute`**
  (`EDGE-NEWTON-PLAN.md` §5.3): K1's certificate -- beside a box against
  both labels and the throat, as `certifyBox()` orders them, the doubly cut
  elements named from the device (`DeviceCutRoute::doublyCut()`) -- K2's list
  (`mfem::CopyFlagged`), K3's rule construction and K4's source on the
  device, into upstream's additive element-local term
  (`MixedSystemHybridization::NPCResidual()`/`NPCGradient()` with an element list)
  while the uniform batched integrand returns zero on the cut elements.
  `meq::SolverSourceHooks` drives it at every evaluation of the Newton
  operator, and the borders' columns and rows and the delivered current
  take it where the iterate is resident. K1 and K3 are `meq::CutRule`'s own
  arithmetic and give its certificate and points **to the bit**, on `debug`
  and on the card. K3 is bounded; what it overflows, and the X-point's
  patch, are built and integrated on the host and counted
  (`cutDeviceOverflows()`, `cutHostClassified()`), and the driver prints both
  after a device run (→ **[M-515](MEASUREMENTS.md#m-515)**). Refused under a
  Device: a build without kernels, a source with no POD form (the driver
  refuses a rotating mirror on the cut rule by name), a degree above 4, and
  the consumers with no device quantity yet (`refuseCutOnDevice()`: the
  q-driven integrals and rows, the retained linearisation's source term, a
  policy's stiffness). The operator's Jacobian integrand reads the
  linearisation's `θ` there too, zero under Picard, as
  `SourceIntegrator::AssembleElementGrad()` does.
* **The residual estimator's label terms run on the cut route**
  (`ADAPTIVE-SESSION-PLAN.md` AS-5): `GradShafranovSolver::cutEstimatorTerms()`
  locates the route at the solved potential and one thread per element K3
  built sums L2's share of `η₁` over the inside and outside rules and L1's
  ratio over the surface rule, in the host loop's point order, `B` carrying
  the conductors' field (`meq::DeviceConductorField`). The elements K3
  overflows and the host-classified ones stay in `ResidualEstimator`'s host
  loop, counted, and the driver prints the split after an adaptive device
  run. Against the host loop on one state the kernel's terms agree to
  round-off, element by element (CutRouteParity). A box's adaptive loop
  with a source of no device form is refused under a named Device.
* **`setAnisotropy()` is refused under any Device**, every kind of `Δ`
  (→ **[M-470](MEASUREMENTS.md#m-470)**). A `Δ` of position puts a host
  coefficient in the flux mass's weight, which upstream's batched element mass
  weighs per point on the host; a `Δ` that reads `ψ`, `Ψ` or `B` is a flux law
  on `LocalOpType::FullNL`, whose residual and gradient run in MFEM's host
  element loop. The driver's `[source.anisotropy]` is refused under any
  `--device`, `cpu` included, at configuration (exit 1), before the library
  would refuse it; `AnisotropicConvergence`'s `debug` and `cuda` arms assert
  the library's refusal.
  `DEVICE-PLAN.md` §10 has the port: upstream's seams are built and
  installed, and MEQ's half is open.
* **Residency is built and gated on the data.** The iterate's readers, the axis
  search and the bordered columns have device routes that open by themselves
  once their input is device-valid. Over a `machine-f-diiid` run the bus carries
  54.3 MB up and 14.0 MB down (→ **[M-320](MEASUREMENTS.md#m-320)**); `ComputeH()` brings nothing down. The fold's own reads
  are a few entries, not the iterate (→ **[M-321](MEASUREMENTS.md#m-321)**).
  What is left of MEQ's own is phase B by the plan's own table, chiefly the
  starting iterate uploaded at each sweep.
* **Under a Device nothing should run on one host core** → **[M-319](MEASUREMENTS.md#m-319)**,
  **[M-321](MEASUREMENTS.md#m-321)**, and on the A100 it holds on the
  fixed-boundary cases: 2.92x against 64 cores on `ff3`'s wall
  (**[M-325](MEASUREMENTS.md#m-325)**). `prepare()`'s seed of the iterate
  from a field guess threads as the warm start does:
  through MEQ's own `GuessFieldValue`
  and `GuessFieldGradient`, because MFEM's `GridFunction` readers write the
  space's `DoFTrans` and, under a Device, reduce through a static workspace.
  Upstream's form build keeps its local blocks on the card and threads the
  extension's boundary faces, which reaches MEQ's level set from several
  threads: **a level set must stay reentrant**. MEQ's own
  whole-mesh host loops in a
  device run take device routes: the post-solve axis sweep
  (`CriticalPointFinder::sweepOnDevice()`), the affine maps, the plasma loops'
  point tables, the material classification's points and potential, and the
  axis-source scan. What stays on the host is per-point classification and the
  few elements touching `R = 0`. **A device read leaves the host page
  protected under `--device debug` until something calls `HostRead()`**, so
  every route that reads a field or a mesh's nodes on the device hands them
  back for the raw host readers after it, and MEQ's own node readers
  (`GridSampler`, `PointLocator`) ask for the nodes on the host first, since
  upstream's batched routes read them on the device too. Upstream's batched
  `Reconstruct()` and `ConstructC()` are taken, and their face and element
  weights and `R` are evaluated in kernels (→ **[M-322](MEASUREMENTS.md#m-322)**).
  **Nothing may give the solver's mesh nodes**: `Mesh::GetGeometricFactors()`
  calls `EnsureNodes()` on a nodeless mesh, and nodes appearing partway
  through a run move `Mesh::FindPoints()` by 1e-15, which the mirror's
  free-boundary solve amplifies to 9e-10 of `psi_h` (`TODO`). So MEQ's device
  routes take their factors from `meq::CoordinateField`
  (`DeviceBasis.hpp`), the degree-1 coordinate field of the mesh's vertices,
  and upstream's from `HDGElementGeometry`. What is left on the host is
  the seed projection of a coefficient guess (MEQ's; a field guess threads);
  upstream's `LUSolve` allocations and
  `EnsureElementQuadratureTables` loop are off the host from `9d57974336`. cuDSS's `SetOperator`
  reuses its analysis, so after the first call it waits on the card.
* **A host fallback under a Device asks for host access** — to its inputs,
  its outputs and its index arrays alike, through `HostRead()`,
  `HostReadWrite()`, `HostWrite()` or `countedHostRead()`, never raw. Every
  device route can refuse: on a documented refusal in a CUDA build, and every
  time where the ten `*Device.cpp` files are host stubs. The loop it falls
  back to runs under the same Device, so a dof array an MFEM operation read on
  the device is as protected as a vector (`entriesAt()`). **And a column an
  upstream route read on the device through an alias is handed back** with
  `HostRead()` where its host copy is valid, because the alias's protection
  never reaches the base's flags, and the next host writer copies into the
  protected page (`flush()`). Neither moves data on any backend. The CPU-only
  `builds/double` is the tree that exercises this: its `debug` arms take every
  fallback, which a CUDA build's never do.
* **The warm start threads under a Device** where its loops cannot reach
  MFEM's memory manager, which is not reentrant: plain HOST memory and no
  registered object read through an MFEM accessor
  (`meq::setupLoopMayThread()`). `debug`'s HOST_DEBUG registers every
  allocation, so under `debug` it stays on one thread; `WarmStartTests_cuda`
  is the arm that threads.
* **Single precision builds and runs at parity with double**, its reds beyond
  double's being CLAUDE.md's single list, and its accuracy is qualified **per problem**.
* **This machine's GPU is an RTX 2070 SUPER** — evidence about correctness,
  never a timing (see the last section).

## The instruments

Every device defect below was found by one of these instruments, and most were
invisible to the others. Reach for them in this order.

1. **`--device cuda` reproducing `--device cpu` to every printed digit.** It
   roots M-79 and M-130, and every ordering decision in the
   device plan exists to protect it: residency is built in **double**, and
   `DeviceParity` pins an exact CUDA arm. **It compares printed digits, not
   bits**, so a reordered sum does not reach it; a caller bisecting a device
   fault to the bit names `AssemblyMode = "serial"`.
2. **`mfem::Device( "debug" )`** has device memory semantics with host
   arithmetic and `mprotect`s the host page. So **a raw host read of a
   device-valid buffer becomes a named fault with a backtrace** rather than a
   wrong number. It costs nothing (`NpcThreadScaling --device debug` takes the
   string). Each fix moves the fault **forward** to the next site, which is the
   only thing that distinguishes a fix from a coincidence. Reach for it before a
   debugger. **Its blind spot is structural**: it catches an access to the
   **wrong location** and cannot see honest flags over a **stale copy**: the
   defects of M-187 and M-206 below run clean under it, one through a
   1170-second run with zero faults.
3. **A stage-by-stage checksum, diffed between `cpu` and `cuda`.** The first
   stage that disagrees names the defect. `meq::stageChecksum()`
   (`src/meq/StageChecksum.{hpp,cpp}`, MFEM-free, with the `mfem::Vector`
   and `mfem::Array<int>` probes in `StageChecksumMfem.{hpp,cpp}`, so that
   `SafetyFactor.cpp` in CI's MFEM-free half can probe the seam back into
   plain doubles) reports each buffer's **validity flags
   before it reads**, so `H- D+` names a stage whose host copy is not live,
   whether or not its value happens to be wrong. It prints only under
   `MEQ_STAGE_CHECKSUM`, an environment variable rather than a key, so a walk
   can be run on a shipped `examples/*.toml` without editing it.
4. **A count of transfers, not of calls or seconds.** `meq::countedHostRead()`
   asks `Memory::DeviceIsValid()` before the read, and so separates a funnel
   call from a data movement. A count of *calls* points at the wrong sites:
   MEQ's busiest funnel, the bordered `( N + 4 )²` row dot, makes 240 reads a
   step and transfers **zero**. `meq::countedDeviceRead()` is the upload mirror
   (`HostIsValid() && !DeviceIsValid()` before the `Read()`). `meq::PhaseScope`
   attributes every crossing to a `DEVICE-PLAN.md` §3.3 residency phase, A to E,
   because the same transfer is the design in phase B and a defect in phase C.
   **Read the two directions together**: uploads in B, zero in C and one
   download in D is residency; zero everywhere is an empty device. Three limits
   of this instrument are measured:
   * A per-site table attributes a transfer to whoever asks **first**, not to
     whoever needs it.
   * It counts MEQ's funnels and nothing beyond them: 0.888 MB on a run that
     `nsys` puts near 950 MB.
   * An instrument that sees only one direction of the bus cannot measure a
     plan whose first phase is an upload.
5. **A `gdb` breakpoint on `mfem::CuMemcpyDtoH`**, for crossings inside
   upstream's code that the counters cannot see. **On `mprotect`, with
   the faulting page as the condition**, when `debug` faults somewhere
   unhelpful. Use a `RelWithDebInfo` build: without debug info, gdb collapses
   inlined template frames onto the wrong function.
6. **`OMP_NUM_THREADS` alone**, which separates a thread-safety defect from a
   memory one (M-188).
7. **`meq::ProbedSolver`**, which sits where `mfem::NewtonSolver` keeps
   `c = J⁻¹r` to itself. It tells a wrong Jacobian from a wrong residual: on
   `mhd-rectangle` it read **the same right-hand side to twelve digits returning
   an increment 36× too small**.

**`DeviceParity` runs three arms, `cpu`, `debug` and `cuda`**
→ **[M-228](MEASUREMENTS.md#m-228)**.
* The arms are not repeats of each other: `debug` and `cuda` catch disjoint
  classes, as item 2 above explains.
* `debug` is the expensive arm: 329 s of the test's roughly 360 s is
  `machine-f-diiid` under it. The card arm costs 35 s.
* It skips loudly where MFEM's own `Device configuration:` line reports no
  device.
* It runs a copy of `diverted-tokamak` with `PlasmaSupportSweeps` stripped, so
  that a **moving** support stays covered (M-239). *A device test's cases have to
  exercise every way host state can move, not only every leg.*
* **It runs `flux-surfaces` and a ToroidalFlux-pinned `q-driven`** (level 0,
  both arms: under `debug` the q loop is 45× the host's, 1254 s against 28 s
  at level 0, and level 1 did not finish in 50 minutes, M-402), the only
  cases that reach the flux-surface extraction and the `q` loop's re-entry,
  and compares the family's surface count beside the four fields: they are the
  only cases that would see the continuous pair built on the device's zeros
  (→ **[M-382](MEASUREMENTS.md#m-382)**).
  `LinearisedSolve`, `TangentConvergence` and `ExtractionContinuity` carry
  `debug` and `cuda` arms of their own under `MEQ_TEST_DEVICE`, on the
  bit-exact routes `MEQ_TEST_SERIAL_ROUTES` names, so a host run with that
  variable alone reproduces the `debug` arm to the bit in double
  (→ **[M-383](MEASUREMENTS.md#m-383)**). The linearised solve is on the device
  (→ **[M-409](MEASUREMENTS.md#m-409)**, `DEVICE-PLAN.md` section 9).
* **A POD profile must be the function past its ends too**, not only between
  its knots: an unconfined source reads gg' far outside a limiter. The `q`
  loop's gg' is an `EndPieceSplineProfile` (`ProfileKind::EndPieceSpline`),
  carried on by its end pieces as the not-a-knot spline is; a plain
  `SplineProfile` tapers flat there (M-360) and stalls
  `QDrivenConsistency`'s limited box at 8e-3
  (→ **[M-409](MEASUREMENTS.md#m-409)**).
* **`setInitialState()` is the iterate a solve starts from under any Device**:
  it copies on the host and syncs the aliases, as `solve()` ends. A
  device-aware copy into `solution` leaves the state on the device while the
  trace datum, written through `traceGf`'s alias with host flags from the guess
  seeding, puts the guess back, so every warm start -- the q-driven loop's, a
  same-mesh restart's -- begins from the guess under `debug`, which only an
  X-point border from the guess (singular) makes visible.
  `LinearisedSolve`'s `theInitialStateIsWhereTheSolveStarts` asserts it on
  every arm (→ **[M-402](MEASUREMENTS.md#m-402)**).
* **The mirror is `RotatingMirrorDevice`'s, not one of its cases**: the box,
  two labels at points and subtracted filaments, `cpu` against `cuda` on the
  exact `ψ_h` and `q_h` within 1e-12 of their largest values. A tolerance and
  not printed digits, because the card differs from itself between takes
  → **[M-280](MEASUREMENTS.md#m-280)**.

**THREE PATTERNS RECUR, AND RECOGNISING THEM IS MOST OF THE WORK.**

* **A partial fix looks like a new defect**, not like progress. The chains below
  are links of one fault, so fixing one link leaves a symptom standing, often a
  worse-looking one.
* ***A cure measured after changing four things attributes nothing***.
  ***A reproduction is not a diagnosis.***
* **A bordered row certifies consistency and not correctness.** It is satisfied
  by the state it was differenced at, so a wrong solve can close its constraint
  at 1e-12 or 1e-16 with every printed line healthy (M-206).

## Where the device code lives

**Ten files in `src/meq` are compiled by `nvcc`** — `PointLocatorDevice.cpp`,
`SourceViewDevice.cpp`, `DeviceNPCDevice.cpp`, `DeviceQuadratureDevice.cpp`,
`DeviceRowsDevice.cpp`, `AxisSearchDevice.cpp`, `ResidentIterateDevice.cpp`,
`ContinuousFieldDevice.cpp`, `SafetyFactorShapeDevice.cpp` (the q-driven
shape derivative's per-node sums, `shapeEntry()` shared with the host loop,
M-411) and `CutRouteDevice.cpp` (the exact cut rule's K1 to K4, without FMA
contraction).
They hold every `mfem::forall` launch in the tree, because `mfem::forall`
`static_assert`s under `g++`. CMake reads the architecture out of MFEM's
`config.mk`. Without CUDA each compiles to a host stub. The non-device halves
are these:

* **`meq::DeviceBasis`** evaluates an L2 grid function at an *arbitrary*
  reference point on a straight triangle, which MFEM cannot do on a device at
  all.
* **`meq::AxisSearch`** finds the magnetic axis by rooting elements on the
  device. The host keeps the selection, the conductor filter and the merge,
  which are the half carrying the physics.
* **`meq::ResidentIterate`** holds the iterate's other readers, each
  reproducing its host loop to the bit.
* **`meq::SourceView`** is the POD form of the source, **held and evaluated
  in double** (`meq::SourceReal`) as `meq::Source` and `meq::Profile` are:
  every device evaluation of F and `dF/dψ` -- the NPC integrands, K4, the
  plasma loops, the axis scan -- is the host's arithmetic, rounded to
  `real_t` once per point where `SourceIntegrator` rounds. In double it is
  `real_t` and nothing moves; in single it costs FP64 on the card and does
  not by itself bring a device solve onto the host's path, the routes' own
  `real_t` geometry differing at the same order (→ **[M-514](MEASUREMENTS.md#m-514)**).
* **`meq::DeviceRows`** is the bordered rows' mirror.
* **`meq::PsiIntegrand`** is a function of the normalised flux as data: the
  delivered toroidal flux's integrand and the `q`-driven pin rows' functions
  of it, integrated and scattered in the plasma loops' kernels. A caller's
  lambda takes the point route instead -- the potential at every point from
  a kernel, the lambda on the host -- which is the interim
  (→ **[M-386](MEASUREMENTS.md#m-386)**, `TODO`).
* **`meq::ContinuousInterpolant`** is the extraction's continuous pair `ψ̃`,
  `q̃` as a linear map: each entity's moment quadrature done once per set of
  spaces and kept as blocks, applied by one kernel per stage
  (→ **[M-385](MEASUREMENTS.md#m-385)**): `applyLinearBlocksOnDevice()`, one
  thread per block, compiled without FMA contraction so that it is the host
  loop operation for operation. `Route::Automatic` takes it under any Device
  that allows one and hands the result back to the host for the tracer's raw
  readers. `meq::StateInterpolant`, the same construction on the solve's own
  unknown (the located axis), runs its apply, its flux-space copy and its
  point gather on the device the same way; its pull-back is host arithmetic over
  one point's support. `CLAUDE_INVERSION.md`, *The continuous pair*, has the
  construction.
* **`meq::DeviceConstants`** holds the per-mesh constants.
* **`meq::DeviceCutRoute`** (`CutRoute.{hpp,cpp}`, its arithmetic in
  `CutKernels.hpp`) is the exact cut rule under a Device, below.
* **`meq::DeviceConductorField`** (`DeviceConductors.{hpp,cpp}`) is the
  conductors' poloidal field at a point no cache holds: the filaments' and
  rectangles' `grad ψ` in `meq::ConductorField`'s order, Carlson's `R_F`
  and `R_D` transcribed from Boost's AGM branches rather than called, since
  nvcc compiles Boost.Math without exceptions and the template would be
  instantiated two ways. It reproduces Boost and the host field to the bit,
  on the host and on the card (`DeviceConductorsTests`).
* **`Crossings`** and **`StageChecksum`** are the two instruments above, and
  neither is part of the solve.

## Memory-validity defects, by class

MFEM keeps a host copy and a device copy of each buffer, with validity flags
that say which copy is current. Every defect in this section is one way of
making those flags lie, or of being honest about the flags while reading the
wrong copy.

### An alias leaves its base's flags stale → [M-79](MEASUREMENTS.md#m-79), [M-130](MEASUREMENTS.md#m-130)

**The mechanism**: `GetAliasDevicePtr()` ends in `AliasProtect()` on the
**base's** host range and never touches the base's flags. `Memory::SyncAlias`'s
comment says so and says what is owed.
* The base still reads `VALID_HOST`. The next `ReadWrite_` computes
  `copy = !( flags & VALID_DEVICE )` = true, and memcpys host-to-device out of
  the page it just protected.
* Under CUDA nothing is protected, so it silently copies the **stale host copy**
  over a device buffer the solve wrote correctly: a whole NPC solve mis-solves
  at `OMP_NUM_THREADS=1` — `example5` reports **0/0 Newton iterations on a case
  that needs four**, with the potential identically zero — and every trace
  solver fails identically, because the fault is common to them.

**MEQ's sites, and what each owes:**
* **The constructor** makes three long-lived `MakeRef` aliases (`darcyFlux`,
  `potentialGf`, `traceGf`) onto the blocks of one `BlockVector solution`. They
  are in the constructor, *not* in the re-entered `buildForms()` where a reader
  looks. `solve()` calls `solution.SyncToBlocks()` and a `SyncMemory()` per grid
  function before the first host read. Both calls are inert with no Device.
* **`prepare()`** seeds the iterate by writing *through* `potentialGf` and
  `traceGf`, which marks the alias device-valid and leaves the base's flags
  unchanged; `formSystem()` makes the `SyncAliasMemory` calls, so
  `darcySolution` and `traceX` do not inherit the lie.
* **`solveWithNormalisation()`** reads `GetEssentialTrueDofs()`, and
  `Array<int>::operator[]` is as raw an accessor as `Vector`'s. Unfunnelled,
  under CUDA the border columns are differenced against a state that is not
  the iterate, and the run reports *"the bordered Jacobian is singular"*.
  **One fault, two faces, and the CUDA face names a border rather than a
  memory.**
* **`assembleExteriorColumns()`** reuses one `mfem::Vector load` across the
  modes, zeroed device-aware (`load = 0.0` is `Write()` then a `forall`) and
  handed to an `mfem::LinearForm` through `Update()`, which *aliases* it. The
  form assembles on the host into the alias, so the **base** read with
  `load.HostRead()` holds the zeros unless `form.SyncAliasMemory( load )` comes
  first.
  * **Mode 0 survives**: a fresh `Vector` has `UseDevice()` false, so its first
    `= 0.0` is a host loop. Every later mode reads zero.
  * The bordered Jacobian's exterior block is then nine tenths missing while
    the exterior coupling stays exact in the **residual**: the M-187 signature,
    the right answer at 4× the work (**31 / 16 / 4** Newton iterations per
    support sweep against the host's **7 / 3 / 2**), linear convergence at a
    fixed factor of about ten, which is what an inexact Jacobian looks like.
  * Neither `debug` nor any assertion can see it; the stage checksum does.

**Upstream's half is `bf27f5a928`.** `MixedSystemNPCOperator::Mult` and
`MixedSystemNPCSolver::Mult` sync a `BlockVector`'s blocks after writing them. In the
second, **order is a constraint**: `Neg()` acts on `xb`'s own `Memory`, so the
blocks are carried up to `xb` *before* it and `xb` up to `x` *after* it.
**Upstream's half alone repairs the iteration count and leaves `max|ψ_h|`
identically zero**: a library-side test cannot see a caller's aliases.

**THE LESSON IS ABOUT THE FUNNELS.** Every sync in MEQ's raw-read sweep is a
`HostRead()` **on the object about to be read**. That is right when that object
is the one that was written, and useless when the write went through an alias.
***A sync on the base cannot see data that is still on the alias.***

### A view or a copy carries its own flags → [M-205](MEASUREMENTS.md#m-205), [M-238](MEASUREMENTS.md#m-238)

* **A copy construction has no accessor in it.** `mfem::Vector v2( v1 )` is a
  raw `memcpy` of `v1`'s host pointer. A sweep asking *is this read funnelled*
  of every `operator()`, `GetData()` and `HostRead()` cannot see it, because a
  copy construction is a **declaration**. The three sites in
  `solveWithNormalisation()` that copy the bordered `unknown` funnel first. To
  find the rest,
  `grep -nE 'mfem::(Vector|Array<[^>]*>) (const )?[a-zA-Z]+\( *[a-zA-Z]'`.
  **A sweep's question can be right and its surface short.**
* ***Funnelling the source of a copy does not funnel the copy.***
  `Vector::Vector( Vector const & )` propagates `UseDevice()` and copies
  device-to-device. So `coldState( unknown )` is born device-valid, with its host
  page protected — unreachable only while another funnel runs first on every
  path, so **deleting** a funnel can expose it.
* **A view is a copy of the `Memory` object, not an alias.** In
  `MixedSystemHybridization::NonlinearGradientFinish()`, `Df_data += Df_lin_data`
  reads stale data unless synced: the caller-integrand residual reads
  `Df_lin_data` on the device through `DenseTensor::NewMemoryAndSize()`, and
  that device read is recorded in the view's flags alone. Reproducing it needs a
  residual *between* two gradients, which is a Newton loop. ***A sync on the
  object cannot see a read taken through a copy of its bookkeeping.***
* **`BlockVector::SyncFromBlocks()` makes each block match its BASE.** A kernel
  writing the blocks of a vector whose base says *host* therefore has its output
  downloaded on the spot — on every backsolved column of
  `MixedSystemNPCSolver::ArrayMult()`, fourteen columns a step, 140 MB over
  `machine-f-diiid`. The repair is `Write()` on the base before the blocks are
  written, plus `UseDevice( true )` on each block by name where `Update()` kept
  blocks made before the base was device-capable.
* **A view's validity flags belong to the view.** `ResidualRowsBatched()` reads
  the base's block **views**, and `darcyRhs.Update()` re-makes them host-only at
  every `prepare()`, so uploading `darcyRhs` itself moves 11 MB and the count not
  at all. *A fix that does not move its number tests the attribution only if it
  reached the object the reader holds.* MEQ writes through the views instead: a
  line-search trial forms the load in `darcyRhs.GetBlock( 0 )` from the
  device-resident exterior columns and calls no `prepare()`, re-based by one host
  assembly per accepted step → [M-317](MEASUREMENTS.md#m-317). Without the
  re-basing every trial forms from the solve's first load and the card rounds
  loads the host assembled: the mirror's card-against-host gap doubles, and a
  far base costs single 0.4 % of `psi*`.
* **A `LinearForm` is device-capable, so a host assembly into one downloads its
  own target.** `Assemble()` opens with `*this = 0.0`, which runs on the card,
  and the first `AddElementVector()` brings the block back down to overwrite it
  — 4 × 465 KB of `prepare()`'s flux load on `machine-f-diiid`, and
  `assembleExteriorColumns()`'s likewise (M-198). The repair is
  `UseDevice( false )` on the form and `SyncAliasMemory()` to the base after
  → [M-317](MEASUREMENTS.md#m-317).
* **`mfem::KINSolver::Mult( b, x )` solves through an alias of `x` and leaves
  `x`'s own flags as they were.** On the way out it makes the alias's host copy
  current, so the host is the one copy it vouches for. A device-capable `x`
  claims a device copy KINSOL wrote past: probed `H0 D1` after the solve.
  `solveByPicard()` hands KINSOL a host-only iterate and reads the result from
  the host → [M-318](MEASUREMENTS.md#m-318).

### A buffer refreshed in place is device-valid from its own previous use → [M-211](MEASUREMENTS.md#m-211), [M-187](MEASUREMENTS.md#m-187), [M-207](MEASUREMENTS.md#m-207)

The mechanism is the same at every site. A fresh `mfem::Vector` or
`mfem::Array` has `UseDevice()` false, so its first raw fill is safe. After its
first `Read()` it is device-valid. `SetSize()` at an unchanged size reallocates
nothing. So the next raw fill writes the host copy while MFEM still believes the
device copy is current, and the following `Read()` copies nothing. ***A fill
that is safe in a constructor is not safe in a refresh*** — and phase B is
exactly the work of turning the first into the second, so expect this defect
wherever work is hoisted out of a loop onto a device.

* **`meq::DeviceRows`' mirror** is re-uploaded once per Newton step, with
  `HostWrite()` before each fill; without it the first call survives and every
  later one writes into a protected page. `theMirrorSurvivesBeingRefreshed`
  uploads five times.
* **`meq::DeviceConstants`** hoists the five per-mesh constants out of
  `meq::DeviceNPCOperator`'s rebuild: 6 uploads and 0.113 MB where the rebuild
  makes 80 and 1.22 MB. A raw refill there ships a **neighbouring answer**,
  `psi_ax = 3.759845e-01` against `3.759851e-01`, with the bordered constraint
  still satisfied at 1e-12. `countedDeviceRead()`'s per-site table shows it as
  **`2 device reads, 1 upload`** on the flag buffer: a fill beside a transfer
  that did not happen.
* **Upstream's `MixedSystemNPCSolver` reuses `b_tr`**, written through an alias in
  `NPCReduce()`'s host route, so it is carried back: otherwise the previous
  call's `b_tr -= r_tr` leaves it device-valid over a stale copy, which is
  M-187's 4× work. MEQ's
  `xLoc.SyncFromBlocks()` stays because the flags should be honest, and its
  comment says it is not load-bearing. **Name the member by running the same
  Newton two ways in one process, not by analogy** — nothing in
  `MixedSystemHybridization` reads `x_loc` as a whole, which reading two functions
  shows. `mhd-rectangle` takes `mfem::MixedSystemNPCOperator` directly (upstream's
  `ce744b84de`): 5 Newton steps under `debug` against 5 on the host.

### An upload of host state is a snapshot → [M-239](MEASUREMENTS.md#m-239)

Under a **moving** plasma support `refreshPlasmaComponent()` changes the mask
at every residual, so the device integrand's element flags must follow it; an
upload at the NPC operator's rebuild is a snapshot, and `diverted-tokamak` under
any Device then converges to a different equilibrium.

**The signature tells semantics from arithmetic**: seven host perturbations
agree exactly, and four device arms agree exactly with each other but not with
the host. Read that before any code. `diverted-tokamak` carries
`PlasmaSupportSweeps = 4`, which puts it on M-132's benchmarked branch rather
than the other, 2.6% from its `freegs4e` reference.

### Host-filled vectors handed to SUNDIALS → [M-206](MEASUREMENTS.md#m-206)

**`mfem::SundialsNVector` binds both of SUNDIALS' pointers into one `Memory`**
(`linalg/sundials.cpp:465`), and KINSOL's CUDA kernels read the device array.
Every vector MEQ fills on the host for KINSOL is a seam, each hidden behind the
one in front of it:
* `FixedPointResidual::Mult` filling `y`.
* `::GetGradient`'s `plus( j ) += step` after a device-aware `plus = x` — a
  zero finite-difference Jacobian, and `-nan`.
* `DenseJacobianSolver::Mult`'s `x = 0.0` followed by a fill.
* `::sameAs`'s comparison of two iterates. **This seam has no symptom of its
  own**: it decides whether the cached Jacobian is reused, so the iteration
  contracts linearly with every norm looking healthy (30 iterations against 12).
  *A raw read on a control decision costs convergence rate rather than
  correctness.*
* The starting guess and the answer in `solveForToroidalField`.
* The outer Newton's own Jacobian-vector product for KINSOL's line search
  (`OuterKINSolver::jacobianTimes`): `countedHostRead` the direction,
  `HostWrite` the product, `Read()` it back up.

**Unsynced, the answer is wrong with nothing printed in red**:
`examples/q-driven.toml` under any configured Device reads `psi_ax =
1.723374e-01` against the host's `3.457380e-01`, KINSOL reports *"converged in
0 iterations … final norm 0"*, and the inner bordered solve takes the same 4
Newton steps on both sides and closes its constraint to 1e-16. Synced at only
the first seam, it spins 730,196 NaN iterations instead.

**`HostWrite()` is not enough on its own.** It makes the flags honest and moves
nothing. What is also needed is a `Read()` *after* the fill, to do the
host-to-device copy into the array the consumer actually reads. *A sync fixes a
lie about where the data is; it does not fix the data being in the wrong place.*

**With every seam synced, CUDA matches the host**, independently of the NPC
operator:
* 5 KINSOL iterations and 36 map evaluations, on both.
* Conditioning `6.440e-03`, the `g²` coefficients and `psi_ax = 3.457383e-01`
  to every printed digit.
* Final max norm `3.28e-10` against the host's `3.54e-10`, both under the
  `1e-9` threshold — the last Newton step squares a residual whose rounding
  differs.

`q-driven` is the only example that re-enters `solve()` from an outer Newton.
*A defect in re-entry needs a case that re-enters.*

### Element blocks read in a host loop → [M-214](MEASUREMENTS.md#m-214)

`MixedSystemHybridization::ReconstructTotalFlux()` reads `Ct_data` in a host
`GOMP_parallel` loop, so under `LocalFactorMode::Batched` the two batched NPC
traversal kernels hand it back with `HostRead()`, as every other kernel reading
those blocks does (upstream's `d720f02d62`). Without that, `Serial` passes and
`Batched` aborts in post-processing under `debug` with the solve already
correct. Under `cuda` it is harmless — `_psistar.gf` on `cpu` against `cuda`
agrees to 6.94e-15 — because a device `Read()` only adds `VALID_DEVICE` and
never clears `VALID_HOST`, no kernel writes `Ct_data`, and only the debug
backend protects the page. *An argument that a defect COULD corrupt something is
not a measurement that it does.*

### A solved field read by a host consumer after the solve → [M-686](MEASUREMENTS.md#m-686)

A solve under a Device leaves `q_h`, `ψ_h`, `ψ̂` and `ψ*` valid on the
device, and a consumer that reads them on the host after it must take
`HostRead()` first. `meq::ResidualEstimator::compute()` read all four
through `GetValue()`, `GetVectorValue()` and `operator()` without it: `debug`
aborted in its element loop at the first estimate of an adaptive run, and
`cuda` printed the host's cycle table, its host copies current there by
accident. `compute()` takes `HostRead()` of each before its loops, **and after
the cut route's kernels have read them**: with the `HostRead()` placed before
`cutEstimatorTerms()`, `debug` faulted in the same loop on CutRouteParity's
`j = 0` box, and placed after it the case passes. A host consumer of the
solved fields takes `HostRead()` after the last device access, not once at
its top.

### Pure waste: device-aware zeroing of host scratch → [M-200](MEASUREMENTS.md#m-200)

`mfem::Vector::operator=( 0.0 )` is device-aware, so zeroing host-only scratch
that way gives it a device copy, and the next host read drags it back. MEQ's
host scratch — `assembleExteriorColumns()`'s `load` and the X-point's
`xFluxField` / `xPotentialField` — carries `UseDevice( false )`: with it
`machine-f-diiid` makes 3 transfers and 0.888 MB, without it 36 and 14.9 MB. No
answer changes, and no leg profile can see it, because the waste happens once
per support sweep.

## A Device and a host OpenMP region are mutually exclusive → [M-188](MEASUREMENTS.md#m-188)

Under any configured `mfem::Device`, MFEM registers buffers lazily into
`general/mem_manager.cpp`'s `maps->memories` and `maps->aliases`. The lazy
registrations are `MakeAlias()`, `SetDeviceMemoryType()`, and the device arms of
`Read`/`Write`/`ReadWrite`. Those maps are bare `std::unordered_map`s with **no
mutex, critical section or atomic anywhere in the file**, so any thread team that
reaches one corrupts it.

**The instrument is a thread count.** `machine-f-diiid` exits 0 at
`OMP_NUM_THREADS=1` and aborts at 8, under `cuda` and `debug` alike. **With every
batched key `"serial"`, `debug` still segfaults at 8**, in
`MemoryManager::Insert()` beneath `meq::CriticalPointFinder::sweep()`'s own
`GOMP_parallel` frame:
* `GridFunction::GetVectorValue()` allocates an `Array<int>` per thread, and
  under a Device that allocation registers.
* `cuda` survives the same loop by luck: its host memory type is `HOST`, which
  leaves owners unregistered, where `debug`'s `HOST_DEBUG` registers them.

**MEQ's half is one condition, stated once.** `meq::hostLoopsAreSafe()` in
`src/meq/Threading.hpp` copies `MixedSystemHybridization::ThreadHostLoops()`'s
`if ( Device::Allows( Backend::DEVICE_MASK ) ) { return false; }` and is carried
into MEQ's eight element loops by `MEQ_OMP()`'s `if` clause. **`--device cpu` is
not a device by that test**, so every host measurement stands and the host path
is bit-identical. **MFEM's half MEQ can only refuse**: with MEQ's loops gated,
`AssemblyMode = "threaded"` under CUDA at 8 threads still aborts. So the driver
exits 1 naming both the key and the device, and
`theDriverRefusesThreadedAssemblyOnADevice` asserts the **pairing**: refused at
two threads, honoured at one, host path untouched.

*A result that is stable and reproducible is still a bug until something
explains it.*

## Residency

**Residency is a property of a CYCLE and not of a leg.** Every host leg must
move with the others, or the one host leg turns every other leg's kernel into an
upload. Two measurements say so:

* **A trace solver on the card buys no residency by itself** (M-229). A
  freshly constructed `mfem::Vector` has `UseDevice()` false, so bordered
  columns declared `mfem::Vector v( n )` stay **`H+ D-`** under any trace
  solver, and a route gated on their device validity cannot open. Making them
  alone device-capable costs **17× the bus traffic**: the crossing MOVES,
  because `unknown.Add( -damping, y )` makes the iterate device-valid and the
  next step's axis search drags it back.
* ***A leg ported in isolation does not remove a transfer, it RENAMES one***.
  Forced open, the axis constraint's 12.5 MB download reappears at
  `refreshXPoint()`, and with that ported too it reappears at `limiterValue()`.
  The count falls only when the **last** host reader goes.

**So every route is gated on the DATA** (`DeviceIsValid() && !HostIsValid()`),
the only form that is right both before and after residency arrives. A route
stays inert until its input lives on the device, and then opens by itself.
`meq::DeviceRows` is the worked example.

### The axis search on the device

**The mesh search is *add a kernel*, once a kernel can evaluate `q_h`.**
`FiniteElement::CalcShape` is a host virtual taking an
`mfem::IntegrationPoint`, so no device code can evaluate a field at an
arbitrary point through MFEM, and an element-local Newton is nothing but such
evaluations; `PointLocatorDevice.cpp` locates and does not interpolate.

* **`meq::DeviceBasis` borrows nothing from MFEM's internals.**
  * The host asks each element for its shape functions at its own nodes, and
    solves for the constant matrix that re-expresses them in barycentric
    monomials. That is phase B in its purest form.
  * A fixed quadrature rule cannot serve: *a rule is a set of points; a
    search needs a function*.
  * **The ceiling is degree 4, a measured conditioning bound.** Outside the
    element, where the Newton deliberately spends time, the error grows twenty
    times per degree and reaches 4.8e-07 at degree 6.
* **The acceptance is the candidate list, not the answer.**
  `meq::axisCandidatesOnDevice()` agrees with `CriticalPointFinder::sweep()` to
  **2.2e-16 in both directions**. *A test on the final answer passes a port that
  found a different set and picked the same one*. `machine-f-diiid`'s `psi_ax`
  is the same whether or not the device list is merged, and the merge is the
  half easy to leave out.
* **The search covers a neighbourhood.** The device roots every element in a
  sweep, because on a card the host's 40× economy for a seeded search inverts — but
  a full sweep costs 36× the host's warm ring search, so the device roots a block around the previous axis.
  It finds the block through `meq::PointLocator`'s CSR bin grid, exposed as
  `PointLocator::grid()`: one grid, not two uploads. A warm attempt that finds
  nothing widens to the whole mesh once. *A neighbourhood that silently missed
  the axis would hand the selection a competition its winner was not entered
  in.*
* **The kernel's reductions are not `mfem::forall( 1, … )`**, which walks the
  flux scale's 1.23 million dofs on one CUDA core, **and its loops are
  templated on the degree**: runtime bounds put the per-thread arrays in local
  memory, **608 bytes of stack frame with zero register spills**. *A stack
  frame with no spills is not register pressure; it is an array whose bounds
  the compiler cannot see.* Templated, the frame is 0 bytes and the sweep
  **11.9 ms** at 102,840 elements (297 ms untemplated), the lists bit-identical.
  It is not `mfem::reduce`, which takes a host reference and would put the
  kernel's one device scalar back on the bus.

**Measured end to end** → **[M-235](MEASUREMENTS.md#m-235)**: the device wins
the production bordered case in both formats.
* `mf`'s solve reads 0.81× and 0.85× of the host, and the fastest of sixteen arms
  is single + CUDA at 2.445 s against the double host's 3.727 s.
* In M-235 the device loses the big fixed-boundary cases, and **not on the
  FP64 rate**: the axis route is correctly off (`0 taken, 15 declined`), so the
  host sweep runs with `hostLoopsAreSafe()` false — 1.00 cores, 18–20% of the
  wall, with the 11.9 ms kernel built and idle beside it.

### The iterate's other readers, and the bordered columns → [M-238](MEASUREMENTS.md#m-238)

`src/meq/ResidentIterate.hpp` gives device routes behind the same gate to:
* the five plasma element loops;
* the transmission gather;
* the `psi_bnd` row;
* the three copy constructions.

Forced open, 126 of 126 evaluations equal their host loops.

* ***A second expression of the physics is bit-identical only where it is the
  same expression.*** A `hermite10Prime` factored where `Profiles.cpp` expands
  costs an ulp in every derivative route, and `SourceViewTests` cannot see it,
  because its derivative envelope is four ulps of `psi` wide.
* **Removing the readers does not open the gate.** Unforced, the routes read
  `0 taken` until the bordered columns are device-capable, and then every route
  opens by itself (the bus totals are *Where it stands*'s).
* **The dense fill's device contraction is bit-identical to `rowDot()`** only
  because `psi_bnd`'s `-limiterValue()` is a flag on the finished sum and not a
  negated weight. *`-( +0 )` is `-0`, and a sum of negated terms from `+0` is
  `+0`.*
* **`rotating-normalised`'s axis sits on the mesh line `z = 0`, which has
  twins.** The host's warm ring walk merges twins by the sweep's rule, so the
  host and `--device debug` take the same one and both read 1.039297e-01
  (→ **[M-299](MEASUREMENTS.md#m-299)**). `diverted-tokamak`'s moving support
  is the snapshot class above (M-239).

### The first evaluation of a solve

**A `Type = "ramp"` guess leaves the flux block zero, so every element reports a
root at the first evaluation**, and the device route takes that list rather
than refusing it: a refusal sends the host fallback to download the iterate it
has just been sent. So the list has no ceiling beyond the mesh, and:
* **`CriticalPointFinder::mergeCandidates()` is grid-indexed** and returns the
  quadratic walk's list to the bit, with the walk itself as the test's oracle.
  The quadratic walk costs 22 s on `ff3`, on the host too; grid-indexed, the
  axis leg reads 0.40 s. *A cost attributed to a route is the route's only if
  the other route does not pay it.*
* The nodal fallback is two exact reductions on the device, because
  `mfem::ArgMaxReducer` gives a tie to whichever element joins *last*.

`GradShafranovSolver::downloadSolution()` is phase D, one download of the
answer.

## cuDSS

**cuDSS runs deterministic, one right-hand side a solve.** cuDSS 0.8.0
reassociates run to run unless `CUDSS_CONFIG_DETERMINISTIC_MODE` is on (6.7e-16,
1.8e-15 and 3.6e-15 at `K = 1, 4, 16` in double), and with it on it refuses more
than one right-hand side. So `Columnwise` walks the bordered step's `N + 4`
columns one `Mult()` at a time on the one factorisation. In single the
blocked solve spread the limited tokamak's `psi_ax` by 4.8e-5 over five runs;
column by column it repeats to the bit (→ **[M-546](MEASUREMENTS.md#m-546)**).

**MEQ is clear of the two wrong-answer traps, checked rather than assumed**:
* `CUDSS_MTYPE_SYMMETRIC`, under which the deterministic switch returns an
  exactly zero solution.
* The setters' order dependence. MEQ builds `NONSYMMETRIC` / `FULL` and calls
  `SetMatrixSymType()` before `SetMatrixViewType()` at both call sites
  (`GradShafranov.cpp`, `TraceSolverScaling.cpp`).

**cuDSS is the trace solver under CUDA** → **[M-229](MEASUREMENTS.md#m-229)**,
whenever `Backend::CUDA_MASK` is allowed and the file named no trace solver.
**It is `CUDA_MASK` and not `DEVICE_MASK`**, because `DEVICE_MASK` includes
`DEBUG_DEVICE`, which has no GPU for a vendor library to run on. The batched
keys beside it rightly use `DEVICE_MASK`, being about memory and routes rather
than a vendor library.

**The parity instrument survives cuDSS**: a run repeats to the bit, and
`DeviceParity` passes with the column-by-column solve.

**`TraceSolver = "cudss"` without a Device is refused, and the reason is
measured.**
* **The immediate failure**: without a Device, `CuDSSSolver` reads host pointers
  through device-aware accessors and aborts with a raw
  `CUDA error … cudaMemcpyDeviceToDevice … invalid argument`. That message names
  nothing about the key that caused it.
* **The trade**: a device solver pays only if the data stays on the device. M-126
  puts the trace solve at 20.1% of a threaded step. A config-file cuDSS on a host
  run would route every `Vector` through the Device and pay a round trip per
  Newton iteration for the one part that moved. That is upstream's
  "group 4 alone" case, which their own measurement calls plausibly slower than
  staying on the host.
* **The gate is *refuse without a device* rather than *refuse always***: with
  the device defaults the solve leg is at parity (→ **[M-185](MEASUREMENTS.md#m-185)**), and on a resident path cuDSS is the only trace solver that does not
  force a round trip.
* **The library route stays open**: `TraceSolverScaling` constructs the Device
  first, and the `cuDSSTraceSolver` ctest is how cuDSS's agreement with UMFPACK
  is checked. `theDriverRefusesASolverItCannotHonour` keeps the config-file route
  closed.

*Exposing a knob makes reachable, by somebody who has not read the library's
documentation, every precondition that documentation records.* The Device
requirement is written in `GradShafranov.hpp`.

## `AssemblyMode::Threaded` is a PROMISE MEQ makes, and it is load bearing

**MFEM refuses threaded assembly on any problem whose threaded element loop
would evaluate an integrator.** `MultNL()` aborts, naming `SetAssemblyMode()`.
The library can see which integrator objects it will call, and nothing about
whether they are reentrant. MFEM's convention is `#ifndef MFEM_THREAD_SAFE`
around the scratch, which is a build switch rather than a property of the class,
and 67 of the 99 scratch-carrying classes do not use it.
`MixedSystemHybridization::SetIntegratorsThreadSafe()` is where a caller who has read
their integrators says so. It is off by default.

**MEQ calls it in `buildForms()`, beside `SetAssemblyMode()`, and the audit is
the justification.** `MixedSystemForm::CanThreadAssembly()` gates the assembly loops on
the same flag, so two sets of integrators are covered:
* `meq::SourceIntegrator`, whose per-point scratch is already under
  `#ifndef MFEM_THREAD_SAFE`.
* `VectorMassIntegrator` and `VectorDivergenceIntegrator`, which upstream guarded.

The `HDGExtensionIntegrator` and `NormalTraceJumpIntegrator` scratch are guarded
upstream too (`CLAUDE_MFEM.md`, *`../../mfem-hdg-dev` is receive-only*).

**It is not decorative, and that is measured rather than argued.** Comment out
the one line and `machine-f-diiid` exits **2** with *"AssemblyMode::Threaded is
unsafe for this problem"*, on both the Newton and the Picard-then-Newton paths.

## Which integrators need device offload, and the batched routes

**The inventory, taken from the installed headers.** Sites are named by function
rather than line number, because line numbers go stale by hundreds of lines.
`grep` for the integrator.

| integrator | where MEQ installs it | device path |
|---|---|---|
| `mfem::VectorMassIntegrator( radius )` | flux mass, domain — `buildForms()` | `AssemblePA`, `AssembleMF`, `AssembleDiagonalPA`, `AddMultPA`, and separately `HDGElementMassBatched()` under `AssemblyMode::Batched` |
| `mfem::VectorDivergenceIntegrator` | flux divergence, domain — `buildForms()` | `AssemblePA` |
| `mfem::TransposeIntegrator( mfem::DGNormalTraceIntegrator )` | flux divergence, interior + boundary faces — `buildForms()` | irrelevant: under hybridization these are never assembled. They are MARKERS (`CLAUDE_MFEM.md`, *A trap in that table*) |
| `mfem::NormalTraceJumpIntegrator` | the hybridization constraint, handed to `EnableHybridization()` | `AssembleEAInteriorFaces` **only**: no `AddMultPA`, nothing for boundary faces |
| **`mfem::HDGDiffusionIntegrator`** | potential mass, interior **and** boundary faces — `buildForms()` | **none** |
| **`meq::SourceIntegrator`** | potential mass NON-LINEAR form, domain — `buildForms()` | **the batched caller-integrand route** (`DeviceNPCDevice.cpp`), and on the exact cut rule the cut elements on `meq::DeviceCutRoute` through upstream's additive element-local term |
| **`mfem::HDGExtensionIntegrator`** | flux mass, boundary faces, curved and free-boundary only — `buildForms()` | **needs no kernel of its own**: `AssembleFluxMassBdrMatricesBatched()` batches the scatter and only checks the element block's size. Agrees to **8.65e-15** → **[M-185](MEASUREMENTS.md#m-185)** |
| `mfem::VectorMassIntegrator( R/(1 − Δ) )`, a `ProductCoefficient` | flux mass, domain, under a `Δ` of position — `buildForms()` | **weights on the host**: `HDGCoefficientOnDevice()` takes no product, so `HDGElementMassBatched()` evaluates it per point. Refused under a Device (M-470) |
| **`mfem::MixedConductionNLFIntegrator( AnisotropicFluxLaw )`** | block non-linear form, under a `Δ` that reads `ψ`, `Ψ` or `B` or beside a conductor field — `buildForms()` | **none**: `FullNL`'s residual and gradient run in the host element loop, and `HDGMixedConductionResidualCanBatch()` refuses any law but `LinearDiffusionFlux`. Refused under a Device (M-470) |
| `mfem::DomainLFIntegrator`, `mfem::VectorBoundaryFluxLFIntegrator` | the two right-hand sides, in the `assemble*Rhs()` helpers | none, and it does not matter: once per mesh |

**The hybridized path never reaches a PA entry point, and PA is not the route.**
Hybridized assembly goes through `BilinearForm::ComputeElementMatrix()`. Partial
assembly stays out of the plan anyway, because its economic case is sum
factorisation and MEQ is triangles.

**`AssemblyMode = "batched"` IS the route.** `MixedSystemForm::Assemble()` calls the
four `Assemble*Batched()` routines **in front of** each element loop. Each
returns false having done nothing unless `Batched` was asked for, and only then
does `ComputeElementMatrix()` run. *A doxygen comment on a member declaration
can say a route is missing while the call site in front of the loop takes it. A
comment documents an intent; the call site is the fact.* On `machine-f-diiid` with all three batched keys, face assembly, local
factorisation, local solve and trace assembly all read yes, with `psi_ax` to
every digit (M-185).

**MEQ's face constraint takes the LINEAR route**, and so is in
`CanBatchPotFaceAssembly()`'s domain. The obvious inference runs the other way —
both HDG face integrators sit on the potential-mass **non-linear** form, by the
decision in `buildForms()` — and it is wrong, as `mixed_system_form.cpp` shows:
* `GetPotentialMassForm()` is called only on the Picard/Anderson path, so on the
  Newton path `M_p` is null.
* `EnableHybridization()` falls past `if (M_p)` to
  `else if (Mnl_p && FaceIntegratorsAreLinear(...))`.
* `FaceIntegratorsAreLinear()` holds, because `meq::SourceIntegrator` makes the
  problem non-linear and both face integrators are plain
  `BilinearFormIntegrator`s.
* So the constraint is `c_bfi_p`, assembled once per solve.
* The stabilization gate in `HDGFaceScatterCanBatch()` passes too, because MEQ's
  hook is `meq::ConstantStabilization`.

*"Which form an integrator is added to" and "which route its constraint takes"
are different questions, and the second is decided by a predicate in somebody
else's translation unit.*

**The three batched keys, and what each is worth.** All three exist on
`GradShafranovSolver` and are settable from a file.
* **`TraceAssemblyMode` batched** is worth 7–9% of the DIII-D solve and is the
  default everywhere.
* **`AssemblyMode::Batched` is a 15–27% LOSS on the host** (M-99) — a
  measurement of the host and not a verdict on the route. It is the device route,
  carrying the 25 `forall` launch sites in `fem/mixed_system/` and `BatchedLinAlg`.
  *A cost is a property of a target, not of a route.*
* **`LocalFactorMode::Batched`** keeps the condensation cache
  (`condensationCacheTaken()` reads yes) and is a small consistent gain on the
  host, about 4% on `ComputeH`. The host default stays `Serial`, because 1% of
  the wall is inside the serial arm's spread, and that is not reason enough to
  move a default never asserted bit-for-bit against the other route. **Under a
  Device it is the default, as a route decision**: `CanBatchLocalSolve()` opens
  on it, so with it off the element-local dense algebra stays on the host.
  Worth 1.54× on `ComputeH` under CUDA (M-185).

**`AssemblyMode` is `Batched` under a Device** → **[M-319](MEASUREMENTS.md#m-319)**,
**[M-321](MEASUREMENTS.md#m-321)**.
* **Why**: `Serial` is one core under a Device, since MFEM switches its host
  threading off there, and the element and interior-face loops are 71% of the
  first assembly on `fixed-f-diiid` at 102,840 triangles.
* **What it costs is the last bit.** Swept bitwise, `AssemblyMode::Batched`
  differs from the host at 3.5e-16 to 4.7e-16: its face kernels
  accumulate `D` through `AtomicAdd` from three or four faces per element.
  **Bit-identity is a test instrument and not a device requirement**: no run is
  converged in the physics to 1e-15, and `DeviceParity` compares printed digits.
  A test or a bisection that wants the exact host loops names
  `AssemblyMode = "serial"`.
* **What it takes with it**: upstream's batched `Reconstruct()` (both halves)
  and, through `SetDefaultAssemblyMode(Batched)` around
  `EnableHybridization()`, the batched constraint block `C`. Both report in
  `--profile` as `constraint block batched`, `reconstruction batched`.
* **What it asks of MEQ**: that the routines can evaluate MEQ's coefficients
  in kernels. Both stabilisations describe themselves to
  `HDGStabilization::GetRule()` and their `Eval()` is that rule, and `R` on
  the flux mass is a `GridFunctionCoefficient` of `meq::CoordinateField`.
  `--profile` prints `face weights on device` and `flux mass weights on
  device`; a stabilisation or a coefficient that cannot be described sends
  the weights back to a host loop per point, which is what those two lines
  are for (→ **[M-322](MEASUREMENTS.md#m-322)**). **In single, the field `R`
  differs from the function `R` at the ulp**: a degree-1 H1 triangle is
  `H1_TriangleElement`, whose shapes go through an inverted Vandermonde
  matrix. In double they agree to the bit.
* **Not `Threaded`**: the host default is `Threaded`, which the driver refuses
  under a Device above one thread (M-188). *An inherited default has to be
  honourable in the configuration that inherits it.*

**The ordered list, weighted by the leg profile** → **[M-80](MEASUREMENTS.md#m-80)**.

1. **`meq::SourceIntegrator`**, the `F(R, z, ψ)` term, evaluated per quadrature
   point per residual **and** per Jacobian. On MEQ's bordered configuration it is
   the dominant leg — **48.2% serial and 23.1% threaded** on the high-beta case,
   because the border spends four residuals per step. **Both sides of the device
   interface are built**:
   * MEQ's half is `meq::SourceView` (the POD), `sourceF()`/`sourceDFdPsi()`,
     and `sourceResidualAtPoint()`/`sourceGradientAtPoint()`.
   * `meq::makePlasmaSourceView()` covers coil-augmented sources by viewing the
     plasma term alone.
   * It is the single `CanBatch*` predicate MEQ fails, `CanBatchLinearResidual()`,
     and that refusal is correct, because the integrator genuinely is
     non-linear. Upstream's half is a sibling for that case, the batched
     caller-integrand residual (`CLAUDE_MFEM.md`).
   * **The POD is a second expression of the physics, and `SourceViewTests` pins
     it to the bit**; that test is load-bearing.
   * `INTERPOLATORY-HDG-PLAN.md` is the plan for replacing this leg with CCSZ
     interpolatory HDG. Read its falsifying experiment first: it gives 1.6–2.0×
     fewer `F` evaluations, `ComputeH()` untouched, and a 23–28% Amdahl ceiling.
2. **Face assembly**: reached through `AssemblyMode = "batched"`, and a loss on
   the host (above).
3. **`mfem::HDGExtensionIntegrator`**: batched through the scatter (above). It
   does **not** disqualify the condensation cache.
   * `Bnl_data` is written only from `grad_Aup`, the potential-dependence of a
     **block non-linear** flux law.
   * This integrator is a `BilinearFormIntegrator` on the flux mass bilinear
     form, so it lands in `A` and is assembled once.
   * It makes `A` asymmetric (5.4e-01) but not solution-dependent. *Asymmetry
     is not state dependence.*
4. **Nothing for the two linear-form integrators**, assembled once per mesh.

## Single precision

**Device work is built and checked in double, and converted to single
afterwards.** A single-precision build destroys the parity instrument: a
disagreement could be a wrong kernel or a narrower format, and nothing
distinguishes the two. A single-precision **host** build needs no device.

**Why it is worth having at all**:
* This card's FP64 runs at 1/32 to 1/64 of FP32, where a datacentre part runs at
  about 1/2.
* Under a partial offload the format hardly matters, because the loss is host
  serialisation.
* A fully resident solve, though, competes against eight host cores in the one
  format the card is crippled for.

**The `override` surface is smaller than a count of `double`s suggests**:
* All 33 `double`-returning overrides in `src/meq` are on MEQ's own MFEM-free
  `Source` / `Profile` / `Coil` hierarchies, which stay `double`.
* What couples to `real_t` is the twelve classes deriving from an MFEM type.

### What it measures

* **It works**. `machine-f-diiid` in single
  precision, on the host and under CUDA, gives `psi_ax = 3.759862e-01` against
  `3.759851e-01`. That is 2.9e-6 relative, FP32's floor, with the axis at the
  same point to four decimals.
* **The accuracy belongs to the case, not the format, over a range of 560×**
  → **[M-204](MEASUREMENTS.md#m-204)**.
  * Against the double build stopped at the **same tolerance** (the control),
    the four-border diverted machine is 2.2 × eps in `psi_ax` and the one-border
    limited case is 1,260 × eps.
  * Borders close at FP32's `eps`.
  * A single-precision equilibrium is qualified per problem, not per build:
    across the examples, `psi_ax` agrees with double from 6.9e-07 on
    `fixed-f-diiid` to 1.1e-03 on the `q(psi)` outer loop
    (→ **[M-221](MEASUREMENTS.md#m-221)**).
  * `NewtonRelativeTolerance = 1.0e-10` cannot be met. The run stalls at 3.3e-07
    and burns 400 iterations.
* **Single's reds beyond double's are `CLAUDE.md`'s list** (*Commands*)
  → **[M-303](MEASUREMENTS.md#m-303)**. MKL 2026.2 and PARDISO's refinement
  cap move single's knife edges both ways
  (→ **[M-302](MEASUREMENTS.md#m-302)**).
  * `k+1` above `k = 1` is a double-build acceptance: round-off contaminates the
    flux by 203× at `k = 2` and by 1.5× on the coarsest mesh at `k = 3`. So it is
    skipped by degree, loudly, with the absolute ceiling still asserted.
    → **[CLAUDE_DECLINED.md](CLAUDE_DECLINED.md)**, *A per-pair rate criterion,
    or a wider `rateSlack`, in single precision*.
  * The port is 38 files and 405 lines (→ **[M-217](MEASUREMENTS.md#m-217)**),
    and every guard is `std::max`'d against its double value, so the double
    build is **bit-for-bit** what it is without the port. A guard in the wrong
    place cannot weaken double.

### Tolerances and floors → [M-217](MEASUREMENTS.md#m-217), [M-219](MEASUREMENTS.md#m-219), [M-220](MEASUREMENTS.md#m-220), [M-306](MEASUREMENTS.md#m-306)

***A tolerance that does not scale with `real_t` is a build-configuration bug
wearing a numerical costume.*** Six constants are right for double, wrong for
single and silent unless they scale, so each is `std::max`'d or `#ifdef`'d
against its double value:
* `PointLocator::insideTolerance`.
* MFEM's `MFEM_VERIFY( err < 1e-10 )`.
* `normalisationDifferenceStep`.
* MFEM's `ExtensionBoundaryQuadrature` `fd_step`.
* `CriticalPointFinder`'s `tolerance`.
* `CriticalPointFinder`'s `jacobianStep`.

**The worst is MFEM's**: `ExtensionBoundaryQuadrature` with a `fd_step` that
does not follow `eps` yields 21 points per face in double and **0** in single,
because its rejection floor does follow `eps`. It returns normally, so the
exterior DtN coupling drops out of the bordered Jacobian while staying in the
residual.

* ***A tolerance tuned against a solve that did not converge is tuned against
  nothing.*** A `newtonRelativeTolerance = 1.0e-12` sits seven orders below
  single's residual floor of 2.2e-06, and a test that stops there never reaches
  its assertion. This is a solver constant, not an assertion, and no assertion
  sweep finds it.
* ***A default is only a default on the paths that do not override it.***
  `setNewtonControl()` is called at some fifty sites with their own literals, so the
  floor is not theirs to apply: they pass the request, and the solver stops the
  two Newton paths at the residual's round-off floor where the request is out of
  the format's reach (`GradShafranovSolver::newtonStoppedAtRoundOff()`).
  `meq::newtonTolerance()`'s ten `eps` is that stop's GATE, and still the floor
  of the iterations with no stop of their own: the tracer, KINSOL, the Picard
  fixed point and the toroidal map's statement of its inner accuracy.
* ***A fixed floor on an absolute residual is a scale left out.*** The floors
  of the suite's single-precision Newtons run from 0.07 to 4.2 `eps`, so ten
  `eps` as every one's stop sits 17 times over the median, a quadratic step
  short: on `XPointBorder`'s machine it leaves the bordered Picard route's
  every warm sweep one Picard step from its last answer, and the two routes
  1.1e-04 apart, where at the floor they agree to 4e-06
  (→ **[M-306](MEASUREMENTS.md#m-306)**). A one-ulp perturbation of the unknowns
  measures the floor within 0.4 to 2.4 on a smooth source and is orders over
  it where the source jumps at the plasma edge, so it decides only under the
  gate, and a step that fails to halve the residual decides where it misses.
* ***A tolerance a solver was GIVEN is the floor on what it can achieve.*** An
  assertion of `< 1e-8` on a solve whose stop is the format's own floor asserts
  the format, not the solve.
* ***A fixed-point iteration's floor is its map's, not Picard's.*** Newton
  squares its residual across the target; Picard contracts by a fixed factor and
  approaches its floor from above. Solving the condensed system for the whole
  field each step, Anderson-Picard stalls at 5.80e-05, because the element-local
  eliminations' forward error is in every iterate at full size. Evaluated as a
  correction on the NPC residual it stalls at 1 to 2.5 `eps`, so
  `meq::picardTolerance()` is `newtonTolerance()`'s `10 eps` (`solveByPicard()`).
  SUNDIALS has no compensated-summation route into KINSOL: that option is ARKODE
  SPRK's alone, and checked.
* ***A difference is not a derivative.*** Two exact routes agree to `eps`; a
  finite difference agrees only to `eps^(2/3)` to `sqrt( eps )`.
* ***A stationary point's POSITION costs half the digits and its VALUE costs
  none***: `sqrt( eps )` = 3.45e-04, measured on the limiter contact and the
  located axis.
* ***An estimator differentiates, so its floor RISES as the mesh falls.*** `eta`
  reads 8.93e-05 rising to 3.93e-04 over four refinements, against double's
  1.927e-08. Past that crossing, refinement genuinely raises the error, so
  **an adaptive loop in a narrow format stops being a descent**.
* **Assert the claim, not double's artefact of it.** "Newton takes one step"
  becomes "one step reaches the round-off floor", which is often the *stronger*
  test. *The robust half of a rate claim survives where the `k+1` half does
  not.* And *a controlled experiment whose signal is below the floor is a
  double-build acceptance, not a tolerance to widen*: loosening one would leave
  a case that cannot tell a 5% Jacobian error from an exact one.
* ***A suite count is not a measurement of a suite.*** A repair can move the
  count by 1 and the inventory by 18, and a test that aborted at its first case
  and now runs all of them moves the count *up*. Read the distinct failing
  cases.

* ***A divergence overflows in one format and runs out of budget in the
  other.*** `AnisotropicConvergence`'s firehose case diverges in both; single
  overflows inside thirty steps, and MFEM's `MFEM_VERIFY( IsFinite( norm ) )`
  is an `mfem::ErrorException`, not the `std::runtime_error` the anisotropy's
  refusal is wired to. So the plain Newton path reports a non-finite residual
  as its own runtime error, with the last finite iterate kept, and single
  reaches the refusal double reaches (→ **[M-350](MEASUREMENTS.md#m-350)**).
* ***A Newton order fitted where the format leaves one triple reads the
  trajectory.*** The anisotropic models' quadratic triples sit 50 to 170 times
  under single's floor, and the triples left read the same in both formats.
  Each claim is asserted against a Jacobian mutation measured in single,
  or skipped loudly where none discriminates; a triple that LANDS on the
  floor can only under-state the order, so it certifies a quadratic one and
  never refutes it (M-350).

### What is not a tolerance

* **`TransformBack()`'s tolerance in single is `meq::inverseTransformTolerance()`,
  `1e-6`** (`1e-15` in double), passed explicitly at MEQ's five
  verdict-consuming sites so it does not depend on the install; upstream's
  default `tol_0` agrees from `meq-integration` `a98f3e04ec` (merge 15, `d10e8c48e7`).
  * A tolerance of `1e-7`, 0.84 of one float epsilon, is tighter than the
    `phys_rtol` of the `InverseElementTransformation` that `TransformBack()`
    constructs, so on a straight triangle the Newton reaches neither exit and
    returns **`Unknown`**, which a caller testing `== Inside` reads as *not
    this element*.
  * **That is a wrong answer and not only a slow one**: the tracer falls back
    on `Mesh::FindPoints` 108, 240 and 95 times over three surfaces against
    none in double, and a band excursion reads 0.628 h against 2.027 h.
* **`mfem::VertexConePath` aborts on a vertex lying exactly on `Γ`**. It
  differences a mean of ray endpoints from the vertex, and gets the zero vector.
  `meq::markingOffset()` keeps `MarkLevelSetSubdomain()` off the set that
  round-off cannot decide. It is exactly zero in double.
* **Structural absences.**
  * UMFPACK is double only, so an example naming `TraceSolver = "umfpack"` fails
    in single. `meq::defaultTraceSolver()` is build-conditional, and **an example
    must name no trace solver**.
  * gslib has no floating-point abstraction, so `MFEM_USE_GSLIB` cannot be
    built beside `MFEM_PRECISION = single`. Every bordered free-boundary case
    fails cold even in double, so the warm start is load-bearing physics, and
    `meq::PointLocator`, not gslib, is what gives a single build one (M-176).
  * `locatePotentialPoint()` keeps the best near miss within
    `meq::samplerInsideTolerance()`.
  * **`install-single` is `install` minus six things, not minus precision**
    (→ **[M-218](MEASUREMENTS.md#m-218)**). SuiteSparse and gslib have no single
    build. MFEM has no guard that `SUNDIALS_PRECISION` matches `real_t`, and
    does not compile in that pairing without `sundials-real-t`. PARDISO resolves
    against `libmkl_sequential`. *A configuration stated in flags is not a
    configuration*, and a red test there cannot say which difference it met.
* **A single build type-checks a seam that the double build collapses.**
  * A function returning both `double` and `real_t` compiles only when the two
    are the same type.
  * `std::max`'s refusal to deduce a common type flags every
    `std::max( 1.0e-300, ‖x‖ )` guard. As a float comparison, a `1e-300` guard
    is below float's smallest subnormal and does not loosen; it disappears.
  * `meq::KnotView::psi` is `real_t` where `meq::Profile`'s abscissae are
    `double`. So an interval boundary moves by an ulp, and at a coil edge that
    switches the whole coil term on or off. That is a boundary predicate, not a
    tolerance.
* **`#ifdef MFEM_USE_SINGLE` in a translation unit that includes no MFEM header
  is silently false.** A test that drives the shipped binary and includes
  nothing of the library is exactly that translation unit.
  `mfem/config/config.hpp` defines the macro.
* **Coin tosses**, measured with M-186's instrument. `pedestalSelfConverges`
  and `PlasmaConnectivity`'s confined half each fail at `MKL_NUM_THREADS=1` and
  converge at higher values, and both are repaired by relaxing a
  **precondition**. `fixed-h-circular` crawls from a ramp at every draw and
  converges in 4 steps from a core at every draw, so `MachineFixedBoundary`
  asserts it in single with no skip (M-296).
  `diverted-tokamak` lands on a branch the driver's axis-source guard refuses —
  *the safety net works; the branch does not* — while `diverted-tokamak-xpoint`,
  on the same machine and mesh, solves.
* ***A run that converges is not a run that converged to your fixed point.***
  `XPointBorder`'s weight 4 can finish in 195 iterations against 11 for the
  others, in a neighbouring basin, reporting `converged`. The discriminator is the
  *work*.

### A bisection needs a stopping rule → [M-242](MEASUREMENTS.md#m-242)

`mfem::VertexConePath`'s `tol_` is `1e-13`, and `FirstCrossing()`'s bisection
floors at `eps*length`, six orders above `1e-13` in single, so without a stop
of its own every ray runs to `max_iter = 100`. It misreports nothing, so only a
clock sees it: a single-precision loss on the two single-threaded host legs,
`setup` and `re-assembly`, that `perf` shows as
`meq::BoundaryShape::shiftedAngle`'s self time — a `double` in both builds, so
a **call count**.

**The repair is the termination, not a tolerance**: every path tolerance loose
enough to help moves an answer (`ConductorSubtraction`, `DriverAcceptance` and
`MachineFixedBoundary` go red). Upstream's `238f719f50` stops the bisection when
the midpoint stops moving, `if ( tm <= ta || tm >= tb )`.
* Float stops at about 20 halvings.
* Double stops at 39, so double is bit-identical.
* All three path classes reach that one `FirstCrossing()`.

Upstream pins it **in double**, with a tolerance no double bracket can reach and
a count of calls: *a format-specific defect is pinned by putting the other format
in the same position*. Single is 0.81× to 0.90× of double per Newton step, and
0.69× to 0.81× on setup.

### The element-local recovery and `Reconstruct()` are refined → [M-379](MEASUREMENTS.md#m-379), [M-380](MEASUREMENTS.md#m-380), [M-381](MEASUREMENTS.md#m-381), [M-387](MEASUREMENTS.md#m-387), [M-388](MEASUREMENTS.md#m-388), [M-389](MEASUREMENTS.md#m-389)

M-371's 200× on `ψ_h` and `Reconstruct()`'s 5.5e-7 are both MFEM's, and
`RecoveryPrecision` separates them with the hybridization's own stored blocks,
checked bit for bit against the fields MFEM recovers.
* **The recovery is an unstable algorithm, not bad data.** `MultInv()` forms
  `A⁻¹ b_u` and subtracts `A⁻¹ Bᵀ p`, two intermediates 36–124× the flux they
  leave (up to 2,190×, as `1/h` and with `k`). The block-Schur route's backward
  error is 11–33ε at the median element, against 0.12ε for one pivoted LU of
  the same matrix, and **the same in ε in double**. `B A⁻¹ b_u − b_p` does not
  cancel, so a rescaling cannot help: a power-of-two block scaling is
  bit-identical, and Ruiz gains ≤ 1.3×.
* **`Reconstruct()`'s floor is its local load, assembled in real_t.** Its solve
  is backward stable and a double solve buys 1.2–1.3×. The load formed in double
  reaches 1.6e-7, and with refined fields as well 0.48e-7, the trace's level.
* **Upstream's fix is one refinement pass with the residual in double**, on the
  factors already held, on the per-element and the batched routes, and the
  reconstruction's load formed and held in double with one pass against it:
  `MixedSystemHybridization::SetLocalRefinement()`, off by default upstream.
  **MEQ turns it on in both precisions, with no key**:
  `GradShafranovSolver::setLocalRefinement()` is true by default and is
  applied in `formSystem()` before every `FormLinearSystem()`, which is where
  `ComputeH()` copies `A` and `D` (set after it, the recovery aborts).
  `Reconstruct()` reads the same flag when it runs, so every `postProcess()`
  and `reconstructAt()` is refined. The setter exists for the instruments.
* **In single it does what M-379 and M-381 predict** (M-387, M-388):
  `ψ_h` at 1.2–1.3× the trace's σ on the host and 1.0–1.1× on the card
  (176–440× unrefined), `ψ*` at 1.1–1.2× and 1.0–1.1× (5.4–7.4e-7 unrefined),
  `q_h` at the trace times `L/h`, which only a quieter trace moves. Upstream's
  pass agrees with `RecoveryPrecision`'s own (d′) to 0.2ε on the host and 3–4ε
  on the card's batched route, and **off reproduces the unrefined numbers to
  every printed digit**.
  In double the switch moves `ψ_h` by 200–1,300ε of its largest value and
  `ψ*` by 15–70ε (`SolverContract`).
* **What it does not reach is the NPC route**: every Newton solve, the
  bordered one, `linearise()`'s retained linearisation and its back-solves,
  and `ReduceRHS()`. There the fields are Newton state and the last Newton
  steps refine them: on the normalised box `ψ_h` is 1.09× the trace with the
  switch on or off, so **the NPC route shows no floor of its own** (M-387).
  The reconstruction is refined on every path, the NPC one included (`ψ*`
  1.7e-7 there, 5.6e-7 unrefined).
* **What is left in single is the trace, `q_h`'s `L/h`, and `ψ̃`.** On the card
  the linear path's trace is cuDSS's one solve, 0.9–3.3ε against PARDISO's
  0.4ε, growing with `n`, and with the recovery refined it is the card's floor.
  `ψ̃`'s dofs sit at 1.6–1.8× the trace with M-385's interpolant, but its
  value at the located axis is 3–13× its value at a fixed point, so the family
  labelled by `ψ̃` at the axis moves 8.4e-6 to 4.3e-5 refined or not, while the
  one labelled by the finder's `ψ_h` is 30–100× quieter refined
  (M-387; `TODO`, *Left open by the local refinement*).
* **Two single-precision assertions hold only on the unrefined recovery's
  noise, so they are asserted where the error still converges at `k+1`**
  (M-390, `meq::tests::discretisationPoints()`, every mesh in double):
  `ExtensionConvergence`'s *`ψ*` below `ψ_h` on the finest mesh* and
  `EstimatorConvergence`'s *`η` above `‖q − q_h‖`*. At `k = 2` on meshes where
  `ψ_h` and `q_h` are already the trace's round-off they rise as `h` falls, and
  unrefined noise keeps `ψ_h` 0.8 % above `ψ*` and inflates `η`.
  `ExtractionContinuity` stays a single-precision red: what it reads is `ψ̃`'s
  noise at the located axis, which the refinement does not reach.
* **The cost is about 2× the recovery and nothing measurable on the
  reconstruction or `FormLinearSystem()`**, on the host and the card's batched
  route, where the reconstruction is itself 2.5× to 50× the recovery, so a
  few per cent of a linear solve (M-389). It does not argue against the
  default.

### The reds in single

A single build's reds beyond double's. Of `CutBorderJacobian`'s four cold
diverted cases (`CLAUDE.md`, *Commands*), the split's case is the only one
that runs in single, the other three in double only; a single build adds `CutRouteParity`'s `theCutRuleSolvesAsOnTheHost` in both
device arms: the cut rule under a Device reaches the host's answer to
single's floor and not to every printed digit (the limited machine's
`ψ_bnd` in its seventh digit, the `j = 0` box at the host's field in its
Newton count on `cuda` in two runs of three and in 8 steps against 12 on
`debug`), the route carrying the cut rule's own derivative
(→ **[M-576](MEASUREMENTS.md#m-576)**), and the
diverted library fixture, on which single's host already takes another
branch than double's, ends at the relocation cap under a Device: the
residual's round-off, M-481's
(→ **[M-513](MEASUREMENTS.md#m-513)**, **[M-514](MEASUREMENTS.md#m-514)**,
`TODO`); and `DriverAcceptance`, whose
`aWarmAdaptiveCycleConvergesOnTheNewtonRung` exits 2 in single: cycle 2's
bordered Newton stalls at 7.0e-2 of its first residual on the mesh double
solves in 7 steps, and the retry rung fails, under every warm-start hand-off
tried (→ **[M-562](MEASUREMENTS.md#m-562)**, M-312's crawl); the limited
tokamak in single lands 1.7e-4 from double's cold, the flux block's residual
noise amplified (→ **[M-478](MEASUREMENTS.md#m-478)**), three q-driven cases, and
`MirrorGeometry`, whose `k ≥ 2` rates on the solved field fall short where
`B` and `dR/dV`, read from `q_h`, meet single's floor; its exact-field cases,
`k = 1` rates and `V′` gap hold at 1e-6 in both builds
(→ **[M-477](MEASUREMENTS.md#m-477)**). `q_h` recovered from a `real_t` trace has a
floor of the trace's rounding differentiated, 16× its 0.43ε at `n = 16`
(→ **[M-479](MEASUREMENTS.md#m-479)**), and the limited tokamak's gap is the
residual's evaluation round-off amplified, not its state's: double's residual
on a float-rounded state holds `psi_ax` within two ulps
(→ **[M-481](MEASUREMENTS.md#m-481)**). Under the filament split the mirrors
already meet 5e-7 in the total field (→ **[M-482](MEASUREMENTS.md#m-482)**),
the target for every final quantity in both builds, so that a run can stay
wholly in single. What reaches 5e-7 for the tokamaks is a residual evaluated
without its
round-off, requested of MFEM
(`../mfem-hdg-dev/doc/HDG-COMPENSATED-RESIDUAL-FROM-MEQ.md`); `[solver]
CompensatedResidual` is refused until it lands (`TODO`, *Single precision at
double's standard*). A restart whose inputs' fingerprint matches the file's
is exact, and any other takes its first step, so a warm resolve registers a
change of any size in single (→ **[M-484](MEASUREMENTS.md#m-484)**). A
given start whose axis row already meets the request is an answer's
neighbour and its first step is coupled wherever the line search takes it
whole, so a warm resolve converges quadratically from it in both builds; a
start from another problem's answer, or a neighbour whose coupled step
would be damped, keeps the decoupled first step
(→ **[M-542](MEASUREMENTS.md#m-542)**).
`SafetyFactorSolverDevice_cuda`'s loop (1.18e-6 against 5e-7 at the
suite's reproducible `N = 8`, where the host's `SafetyFactorSolver` reads
9.3e-8; over `N` from 1 to 16 the two arms read 8.5e-8 to 1.18e-6, each
deterministic, M-612) and `QDrivenCurvedBoundary`
(converged, `g²` 1.1e-5 against 2.4e-6) read the map's own floor (`TODO`,
*The q-driven solve in single precision*).
`QDrivenScalePin`'s three pins sample that floor, `g²` 2.3e-8 to 5.4e-6 apart
over nine `gg′` draws, 45ε at worst, and `DriverAcceptance`'s
`theDriverSolvesForTheToroidalField` reads 11ε to 21ε by the take; both pass
at the user-approved single bound of 50ε (→ **[M-413](MEASUREMENTS.md#m-413)**). `QDrivenConsistency`'s limited box
exits 2: its inner problem is two-valued, the axis a
root of the discontinuous `q_h` and two elements' roots two equilibria
(→ **[M-414](MEASUREMENTS.md#m-414)**). Located on the continuous pair
(`GradShafranovSolver::setContinuousAxis()`) it closes, but that axis is not
the default: the bordered Newton fails on it where the `q_h` root closes
(→ **[M-416](MEASUREMENTS.md#m-416)**, **[M-417](MEASUREMENTS.md#m-417)**,
`CLAUDE_HDGGS.md`, *The located axis on the continuous pair*). None of them is the
Jacobian's: the shape derivative closes the free-edge loops and the card
(→ **[M-407](MEASUREMENTS.md#m-407)**, **[M-408](MEASUREMENTS.md#m-408)**,
`TODO`, *The q-driven solve in single precision*). **A single run repeats to the digit**: MFEM's batched
face kernels sum `D` in a fixed order, and two runs print all 223 failure
messages identically (→ **[M-426](MEASUREMENTS.md#m-426)**). So its other two
single reds are defects, not draws: `theTcvShapedSolvesFromColdOnThreeNearbyMeshes`
(`machine-d-tcv-shaped` exits 2) and `theProfileScaleCrossesEachAdaptiveCycle`
(`scale-gauge-adaptive-doubled` exits 2) (`TODO`, the single-precision round). `DeviceParity`'s `q-driven` card arm
converges in 5 outer iterations in each of six single runs under batched
assembly (→ **[M-408](MEASUREMENTS.md#m-408)**);
in double it repeats its outer
count, cuDSS varying the bits run to run (→ **[M-403](MEASUREMENTS.md#m-403)**). A single
build adds `ExtractionContinuity`'s
continuity case too, at `max( 1e-11, 20ε )`: the family moves up to about
1e-5 between neighbouring states in single, `ψ̃`'s round-off at the located
axis carried into the family's label and divided by the innermost `Ψ_N`
(→ **[M-371](MEASUREMENTS.md#m-371)**). MFEM's local refinement, on by
default, takes the recovery and `Reconstruct()` to the trace's noise and
leaves that label's noise where it was, so the case reads 6.1e-7 in one take
and 8.1e-6 in another (→ **[M-387](MEASUREMENTS.md#m-387)**,
**[M-390](MEASUREMENTS.md#m-390)**, `TODO`). It adds `RunSession`'s `aChangedTableResolvesWarmToTheColdSolve` at MEQ's
1e-7, where the trace and `ψ_ax` agree to a few ε and `q_h`, recovered from the
trace, reads 9.3e-6, 19 times the trace's gap as double's reads 13 times its
own: an accuracy defect the single-parity campaign owns
(→ **[M-SX-3](MEASUREMENTS.md#m-sx-3)**). `SessionSmoothness` holds the
session's smoothness contract in the format's own units, the noise below
`C κ ε` and a jump below `C′` times that (`tests/convergence/SessionContract.hpp`),
and passes in both. `MirrorBoxCutRule` is red in single on
three cases: its assembled Jacobian and the following `τ`'s read the
residual's evaluation round-off through `J⁻¹` at the largest step the cut
rule allows (→ **[M-481](MEASUREMENTS.md#m-481)**, **[M-548](MEASUREMENTS.md#m-548)**,
**[M-563](MEASUREMENTS.md#m-563)**), and its
throat ratio reads `q_h`'s float floor (→ **[M-479](MEASUREMENTS.md#m-479)**;
`TODO`); so does `PedestalConvergence`'s `internalLayerSelfConverges` at
`k = 3`, its `q` rate 4.10 to 4.13 against 4.15 (`TODO`, the
single-precision round, item 7). **A Newton tail that lands on single's floor cannot show its
order**: the round-off stop sits at four ulps' worth of residual, about
0.04 `eps` of the first, one step under the 10 `eps` gate, and an exact
Jacobian and one ten per cent wrong both cross that in one step (the
control 7.6e-9 of its first residual at a last contraction of 1.2e-2, the
exact runs 4.6e-9 to 9.2e-9 at 3.3e-2 to 1.1e-1; compensated, the same).
`RotatingMirror`'s `quadraticTail()` refuses such a history and says so, as
it does a two-step one (M-219); the cases count steps to the floor against
double's instead, and the control counts the wrong Jacobian's against its
own exact run's (→ **[M-587](MEASUREMENTS.md#m-587)**). The anisotropic suites are qualified
in single (→ **[M-350](MEASUREMENTS.md#m-350)**).

## This machine's GPU

An RTX 2070 SUPER with CUDA 13.3, `sm_75`: enough to write and debug a device
path and check its answers. It is **not** representative. Consumer FP64 runs at
1/32 to 1/64 of FP32 where datacentre parts run at about 1/2, so a timing taken
here can invert the conclusion a production part would give. Treat local device
runs as correctness evidence and take timings elsewhere. `TODO` carries the
detail.
