# DEVICE-PLAN.md — a fully device-resident MEQ solve

**THE TARGET IS RESIDENCY.** The whole calculation runs on the device: the
iterate, the local blocks, the trace system and the border live in device memory
from `prepare()` to the last Newton step, and the host issues kernels and reads
scalars. Host threading is not part of the design; an argument about losing it
is an argument about a *partial* offload and does not bear on this plan.

**This plan is an audit of what residency costs, not a commitment to pay it**
(`CLAUDE_DECLINED.md`, *A fully device-resident solve as a commitment*). It
answers five questions separately: what MEQ's own code has to change, what is
missing in the MFEM it links, what order the work goes in, what precision it
runs at, and what tells us it is working. `CLAUDE_DEVICE.md` is the record of
the defects and instruments; this file is the plan and its rules. It draws no
throughput conclusion from a timing on this machine's RTX 2070 SUPER. Every
claim about upstream's code is taken by extracting whole functions from the
installed tree, never by reading a line range. The file is written in the
present tense: what is, what is open and what the rule is, with no history.

## What is next

**UNDER A DEVICE, NOTHING RUNS ON ONE HOST CORE: THAT IS THE ACCEPTANCE**
→ [M-319](MEASUREMENTS.md#m-319), [M-321](MEASUREMENTS.md#m-321). A host loop
under a Device is a loop that should be a kernel, so the work goes to the card
and `mem_manager.cpp`'s thread safety is not requested (§3.3, item 7). The
exceptions are host work on every arm. Meshing is one: the driver configures the
Device after setup, so setup threads everywhere, on MEQ's promise that the level
set is reentrant. The warm start is the other: its loops thread under a Device
where they cannot reach the memory manager (`meq::setupLoopMayThread()`).

**On an A100 the CUDA arm wins on wall time in every case** →
[M-325](MEASUREMENTS.md#m-325): 2.92x against 64 EPYC cores on `ff3`, 2.17x on
`ff2`, 1.48x on `ff1`, 1.44x on `mf`, every arm printing the host's answers.
That card is an A100-80GB, so the device legs' share of the gain is part
software and part bandwidth.

**What is open:**

* **MEQ's: the seed projection of a COEFFICIENT guess** (ramp, bump,
  conductors), about 0.1 s on `ff3`, runs on one core: the guess is a host
  `std::function` MEQ cannot vouch for under threads, so it needs a device form,
  or a thread-safe one, for each guess type. A FIELD guess's seed threads on
  every arm.
* **MEQ's: phase B's remaining uploads** (§3.3).
* **The trace factorisation** (cuDSS, 0.48 s on `ff3`) is the largest single
  CUDA solve leg once the form build is on the card, and is the next leg to
  look at.
* **Upstream's, left and not asked:** the form build keeps its local blocks on
  the card and threads the extension's boundary faces (`06d6680729`), and 278
  MB of blocks still come down during it for host readers.
* **The next A100 run**, whose purpose is to confirm the form build on the card
  and the threaded field seed on `ff3`. Bring the kit up with `update.sh`, then
  `check.sh` and `job.slurm`. What it should bring back, against M-325:
  * **Provenance**: `env.txt` names the commits the kit was packed from. As it
    stands those are `meq 6c68287…` and `mfem 02266d9…` (the mirror's snapshot
    of `meq-integration` `06d6680729`), and `main` is far past them: repack
    first; `nvidia-smi` names the
    card, and **on a 40GB part every CUDA number is confounded with M-325's
    80GB card** and is compared with M-319's hardware instead.
  * **Answers**: `check.sh` PASS on all four cases, every arm printing M-325's
    `psi_ax` (`ff3` 2.897815e-01), 33 of 33 runs exit 0. Anything else — an
    illegal address, an invalid alias, a `psi_ax` past the 7th digit — is the
    headline and outranks every timing.
  * **`mf`'s re-assembly, every arm**: about 0.04 s at several cores. At 0.19 s
    the seed did not thread there (read the cores column).
  * **`ff3`'s re-assembly under CUDA**: 0.25 to 0.35 s, its cores column above
    1.0. Above 0.35 s the 278 MB downloaded during the build is the likely
    reason, and an `NSYS=1` run measures it.
  * **Expected unchanged**: the trace factorisation, the gradient (0.28 s),
    `postProcess` (0.29 s), the writer (0.3 to 0.5 s in every arm), and every
    host arm's solve leg.
* **A run pinned to the 40GB nodes** (`--constraint=gpu&hbm40g`) separates the
  software's gain from the card's.
* **The hardware's**: whether FP32 pays on a resident solve (§7.6), and
  upstream's crossover on MEQ's triangles (§6). The kit has no single arm.
* **The anisotropy on the device** (§10): refused under any Device, and
  upstream's seams built and installed; MEQ's half not started.
* **`TauFollowsReaction` on the device** (§8) and **the accuracy pieces still on
  the host** (§9).

## The rules

* **Under a Device nothing runs on one host core.** A host loop there is a
  loop that should be a kernel; the exceptions are host work on every arm
  (setup, the warm start).
* **Bit-identity with the host is a test instrument, not a device
  requirement.** Parity is checked on printed digits, which a reordered sum does
  not reach. So `AssemblyMode` is `"batched"` under a Device, and a test that
  wants the exact host loops names `"serial"` (§3.5).
* **The yardstick is a count of crossings, not a share of a profile.** A leg's
  share answers *what is expensive on a host run*; residency asks *what crosses
  the bus, and how often*. A leg at 0.9% of a profile that brings the whole
  state to the host for one scalar is a barrier (§3.3).
* **Read transfers, not reads.** A read of a host-valid buffer is free: MEQ's
  busiest funnel, the bordered `( N + 4 )²` row dot, reads 240 times a step and
  transfers nothing.
* **Every route is gated on the DATA**, `DeviceIsValid() && !HostIsValid()`,
  the only form that is right both before and after residency: a route stays
  inert until its input lives on the device and then opens by itself.
* **A leg ported alone renames a transfer; it does not remove one.** The count
  falls only when the last host reader of a buffer goes, and a per-site table
  attributes a transfer to whoever asks first, not to whoever needs it.
  *Residency is a property of a cycle, not of a leg.*
* **Every host reader of a device-written buffer is funnelled** (§1.2), and a
  write through an alias is carried up to its base.
* **A fill that is safe in a constructor is not safe in a refresh.** Hoisting
  work into phase B turns the first into the second; fill with `HostWrite()`.
* **Settle bit-identity or round-off per kernel before writing it** (§3.4a).
* **A bit-exactness claim about a kernel is made on the card**: `debug` is host
  arithmetic and cannot see an FMA.
* **A scalar output does not make a reduction; the body does** (§3.4a).
* **Residency is built and validated in double; precision is last** (§7).
* **The bus instrument is `nsys`, not the crossing counter.** The counter sees
  MEQ's funnels, which is what attribution inside MEQ needs. `nsys profile
  --trace=cuda --cudabacktrace=memory:1 --sample=process-tree` gives every copy
  a caller: the SQLite export joins `CUPTI_ACTIVITY_KIND_MEMCPY` to
  `CUPTI_ACTIVITY_KIND_RUNTIME` on `correlationId`, and the runtime row's
  `callchainId` to `CUDA_CALLCHAINS`. The join returns a second, chainless row
  per copy, so count only rows with a chain.

## 0. Where this starts from

The CUDA MFEM MEQ links is `../../mfem/install-single` (`CLAUDE_MFEM.md`), on
`meq-integration`: `MFEM_USE_CUDA = YES`, `CUDA_ARCH = sm_75`,
`MFEM_USE_CUDSS = YES`, single precision; no double CUDA install is kept. It
has `MFEM_USE_OPENMP` + `MFEM_THREAD_SAFE`, and **`MFEM_USE_MAGMA = NO`**, so
`BatchedLinAlg`'s only device backend is `GPU_BLAS`.

**Upstream's chain pays end to end above about 4k elements, on quads.**
`doc/HDG-DEVICE-OFFLOAD.md`, `hdgdevice -o 2 -cudss` against every device
setting off, one build, one session:

| | device | control | |
|---|---|---|---|
| n=32, 1024 el | 0.1866 | 0.1688 | 1.11x **slower** |
| n=64, 4096 el | 0.4198 | 0.5589 | **1.33x faster** |
| n=128, 16384 el | 1.3059 | 2.1938 | **1.68x faster** |

**Three MEQ-specific facts make that table not MEQ's:**

1. **`hdgdevice` is `Mesh::MakeCartesian2D(n, n, Element::QUADRILATERAL)`; MEQ
   is triangles everywhere** — the driver's `buildMesh()` passes
   `mfem::Element::TRIANGLE`, `tools/mesh/halfdisc.py` runs no recombination,
   and `machine-f-diiid.mesh` is geometry code 2 on all 4848 elements.
2. **MEQ's problems sit at or below that crossover.** Shipped meshes:
   `miller-curved` 450, `soloviev-nstx` 1536, `limited-tokamak` 1601,
   `diverted-tokamak` 2642, `free-boundary-halfdisc` 3866, `machine-f-diiid`
   4848, `machine-d-tcv-shaped` 5093, `machine-g-mastu` 6707. Five of eight are
   below 4096; the fixed-boundary `ff1`/`ff2`/`ff3` (6,245, 25,487 and 102,840)
   are where the device wins most.
3. **MEQ's Newton is a BORDERED Newton.** The border is work MEQ owns (§3.3,
   item 4), not a share to concede.

## 1. What MEQ itself has to do

### 1.1 The integrand

**MFEM's integrators cannot run MEQ's physics on a device.** The quadrature loop
of `meq::SourceIntegrator` calls `ElementTransformation::SetIntPoint`,
`FiniteElement::CalcShape`, `Transform`, `Weight` and `meq::Source::f` /
`dFdPsi`, all host virtuals; `grep -c MFEM_HOST_DEVICE` over the installed
`fem/eltrans.hpp`, `fem/coefficient.hpp`, `fem/fe/fe_base.hpp` and
`fem/nonlininteg.hpp` returns 0 in each. Interpolatory HDG does not dodge this:
`mfem::NodalReactionFunction::Eval` is a host virtual too.

**So the device integrand is the source as data.** `meq::SourceView` is the POD
form of the source — an enum tag, scalars and flat knot arrays — evaluated by
`MFEM_HOST_DEVICE` functions, with the virtual `meq::Source` hierarchy kept on
the host for everything that is not a quadrature loop. `meq::DeviceNPCOperator`
hands it to upstream's caller-integrand seam (`NPCResidual()` /
`NPCGradient()`) as **functor structs**, since nvcc refuses an extended lambda in
three of the shapes it needs. `SourceViewTests` pins the POD to the host source.
The coil term is POD-able (a closed rectangle test and a constant);
`meq::makePlasmaSourceView()` is the second entry point that unwraps the coil
wrappers for a caller asking for the plasma term by name (§3.4a).

**Open: `meq::RotatingSource` has no device form.** It does a safeguarded Newton
root find per point and throws on non-convergence; a device form needs a
fixed-iteration root find with an error flag. The following `τ` is the host's
default for every source but Solov'ev's, and refused under `--device` (§8).

### 1.2 The host-pointer read sweep, and the funnel rule

**MEQ holds no raw pointer into an MFEM container in production code and never
calls the non-`Host` accessors**, so the hazard reduces to aliases and raw
`operator()`. The rules the sweep enforces:

* **Every host reader of a device-written buffer funnels**, through
  `HostRead()`, `HostReadWrite()`, `HostWrite()` or `countedHostRead()`, once at
  the head of the function rather than at each read. Several readers run inside
  OpenMP regions, where a per-read guard would be a per-thread call on a shared
  `Memory`.
* **`HostRead()` is for a buffer that is only read.** A function that writes
  raw takes `HostReadWrite()`, or the device copy stays marked valid and the
  next sync overwrites every write.
* **`HostRead()` leaves both copies valid**, so a later raw read of the same
  buffer is correct until the device writes again. A read that relies on another
  function's funnel of the same vector is protected by ordering, not by a
  guard, and takes its own funnel.
* **A `HostRead()` on a base cannot see data that is still on an alias.** A
  write through a `LinearForm`, a `GridFunction` or a `BlockVector` block marks
  the alias and leaves the base's flags as they were, so the write is carried
  up with `SyncAliasMemory()` before the base is read. The sweep asks both
  questions: *is each read funnelled*, and *for each device-aware write, who
  else views that buffer*.
* **`mfem::Array<int>` is as raw as `mfem::Vector`.** An array handed to a
  device-aware operation comes back device-valid (`Array::Read( use_dev )`), so
  a dof list read after `FormLinearSystem()` funnels too.
* **A sweep that lists call sites over-reports.** Only following each one to
  its accessor settles it: a read through `CompressedRows::dot()` is already
  funnelled by `gather()`.

**Sites 1 and 2 are the Picard fallback**, the path the driver's reactive
ladder takes after an observed Newton failure. They move the iterate between
KINSOL's vectors and the solver's aliases of one memory. Site 1:
`mfem::KINSolver::Mult()` solves through an alias and makes only the alias's host
copy current, so KINSOL's iterate is a host vector filled by `HostWrite()` going
in and read from the host coming out. Site 2: the Picard map's hand-back of its
step from `solution` to `potentialGf`, synced with `SyncToBlocks()` and
`SyncMemory()`. Under `--device cuda` all four nonlinear paths of
`NewtonConvergence` reach the host's iteration counts and L2 error to every
printed digit, and `NewtonConvergencePaths_cuda` holds it
→ [M-318](MEASUREMENTS.md#m-318). **Open: under `--device debug` KINSOL stops
after one iteration at the wrong answer** on the serial N_Vectors MFEM hands it.
It is not attributed, and no `debug` arm of that case is registered.

**A defect of this class is invisible to `debug` when the flags are honest about
a location and wrong about which copy is newer.** The instrument for that is a
stage-by-stage checksum diffed between `cpu` and `cuda` (`meq::StageChecksum`,
`CLAUDE_DEVICE.md`, *The instruments*).

### 1.4 The bordered path

**The border is structural, not small.** A bordered Newton differences its
functionals at `N + 4` perturbed states per step (14 columns on
`machine-f-diiid`), so a step alternates device solve and functional fourteen
times. Its arithmetic is about 2% of a profile; its shape sets the crossing
count for everything else, which is why its columns are device-capable and its
row dots run on the card (item 4). **No residual evaluation may sit between
`NPCGradient()` and the solves it entitles**, and on a device that is a
constraint on when the resident local factors are live. The exterior datum
reaches the system through the right-hand side, so the load is formed in place
from the resident exterior columns (`moveExteriorLoad()`, linear in `a`) and
re-based once per accepted step by one host assembly
→ [M-317](MEASUREMENTS.md#m-317).

## 2. What MFEM provides

**Three questions kept apart**: does a kernel exist, does a route reach it, and
does MEQ take that route.

### 2.1 The integrators

| integrator | device entry points | route under hybridization |
|---|---|---|
| `mfem::VectorMassIntegrator` | PA/MF | not reached; `HDGElementMassBatched()` under `AssemblyMode::Batched` |
| `mfem::VectorDivergenceIntegrator` | PA | not reached; `HDGElementDivBatched()` |
| `TransposeIntegrator( DGNormalTraceIntegrator )` | wrapped class declares none | markers only, never assembled |
| `mfem::HDGDiffusionIntegrator` | none | `HDGFaceScatterBatched()` / `HDGDiffusionFaceMatricesBatched()` |
| `mfem::HDGExtensionIntegrator` | none | bilinear, assembled once; reaches `Af`/`Ae` through `AssembleFluxMassBdrMatricesBatched()`. Nothing is owed |
| `meq::SourceIntegrator` | none | host route; the device route is §1.1's caller integrand |

### 2.2 The predicates, and which route MEQ takes

**`Finalize()` puts MEQ on `LocalOpType::PotNL`**: the flux mass is linear, MEQ
builds no block-nonlinear form, and `Mnl_p` carries `meq::SourceIntegrator`.
`PotNL` buys the condensation cache and refuses `CanBatchLinearResidual()`, so
MEQ's residual and gradient take the caller-integrand route instead
(`CanBatchNonlinearResidual()`, which wants an explicit `IntegrationRule`).
**The face constraint takes the LINEAR route**, `c_bfi_p`, assembled once per
solve, because `FaceConstraintMode` stays at its default `Frozen` wherever `τ` is
fixed — MEQ sets it to `Live` only for a `τ` that follows the reaction — and a
change of that default upstream would move
the constraint onto the per-step route silently. A state-dependent `τ` is
exactly that move (§8). MEQ's own instruments — `batchedPotFaceAssemblyTaken()`,
`batchedTraceAssemblyTaken()`, `batchedLocalFactorTaken()`,
`batchedLocalSolveTaken()`, `condensationCacheTaken()` and the device-integrand
lines — answer per run under `meq --profile`; `batchedLocalFactorTaken()`
reports the predicate (*can*), not the run.

### 2.3 What runs on the device under a Device

Upstream's four element-local groups — local factorisation, the NPC traversal
(`CanBatchNPCTraversal()`, both legs and both overloads, the blocked
`ArrayMult()` included), trace assembly, and the batched element and face
assembly — together with its batched `Reconstruct()` and `ConstructC()`, the face
and element weights and `R` in kernels (`HDGStabilizationRule`,
`HDGElementGeometry`), and `BatchedLinAlg`'s `GPU_BLAS` LU
→ [M-321](MEASUREMENTS.md#m-321), [M-322](MEASUREMENTS.md#m-322).
**Nothing gives the solver's mesh nodes**: upstream's routes read
`HDGElementGeometry` and MEQ's read `meq::CoordinateField`, since
`Mesh::GetGeometricFactors()` calls `EnsureNodes()`.

### 2.4 The simplex wall, and it is a null dereference rather than a refusal

`Mesh::GetFaceGeometricFactors()` segfaults on simplex meshes.
`FaceGeometricFactors`' constructor has no geometry check and calls
`GetFaceRestriction( LEXICOGRAPHIC, … )` unconditionally;
`ConformingFaceRestriction`'s constructor does

```cpp
const TensorBasisElement* el =
   dynamic_cast<const TensorBasisElement*>(fes.GetTypicalFE());
const Array<int> &dof_map_ = el->GetDofMap();   // no null check
```

and a simplex element is not a `TensorBasisElement`. **Every device
face-geometry route in MFEM is tensor-only, and MEQ is triangles.** It does not
block the batched face scatter (`HDGFaceTables` avoids that path) or residency,
which does not route through precomputed face geometry; it removes the
sum-factorisation case for partial assembly. It is a crash where a refusal
belongs, upstream's own `bilininteg_hdg.cpp` records it, and it is not MEQ's to
file (§5).

### 2.5 What upstream lists as open

Parallel shared faces and non-NPC problems; neither is MEQ's, which is serial
and NPC. `general/mem_manager.cpp`'s thread safety is not started and MEQ does
not request it (item 7). The state-dependent face stabilisation is installed and
MEQ's port of it is open (§8).

## 3. The ordered list

### 3.0 What is resident

On `machine-f-diiid` under `--device cuda`: the device integrand, the batched
residual and gradient, the batched local solve, the whole NPC traversal, the
condensation cache, batched trace assembly, cuDSS as the trace solver, the
bordered columns and their row dots, the iterate's readers (the five plasma
element loops, the transmission gather, the `psi_bnd` row, the copy
constructions; `src/meq/ResidentIterate.hpp`), the axis and X-point search, the
post-solve axis sweep (`CriticalPointFinder::sweepOnDevice()`), the affine maps,
the plasma loops' point tables, the material classification, and the axis-source
scan. Every route opens by itself on the data → [M-238](MEASUREMENTS.md#m-238).
The bus carries 54.3 MB up and 14.0 MB down over the run, and `ComputeH()`
brings nothing down → [M-320](MEASUREMENTS.md#m-320). Phase C carries scalars
and per-element partials only, copies of 4 KB or less. What is left of MEQ's own
is phase B (§3.3). What stays on the host is once per sweep or once per solve:
`meq::PlasmaComponent`'s flood fill between sweeps, a graph traversal with no
device shape; the limiter's golden-section search (§3.4a); and the estimator,
the inversion and the writers, which follow phase D.

### 3.3 The order, by RESIDENCY PHASE

**The shape every item is ordered against:**

> setup, reading configs and so on — host · **configure the device problem** ·
> run the problem on the device, receiving only diagnostic data, the host never
> blocking device computation · the compute ends · **and only then** the full
> state returns to the host, to be written out.

| phase | where | what crosses the bus | in MEQ |
|---|---|---|---|
| **A** setup | host, and it may take as long as it likes | nothing | `Phase::Setup`; setup threads |
| **B** configure the device problem | **one upload** | mesh, dof maps, the source POD, the coil table, the initial iterate | `Phase::Upload`; `meq::DeviceConstants`, `meq::DeviceBasis`, the `PointLocator` grid, the exterior columns |
| **C** the solve | **device only** | diagnostics — small, and the host never blocks on them | `Phase::Solve` |
| **D** the answer | **one download** | ψ, `q` and ψ̂, every coefficient, once | `Phase::Download`; `downloadSolution()` |
| **E** output | host | nothing | `Phase::Output`; a transfer counted here is a block phase D did not bring over |

**A transfer in phase B is the design and the same transfer in phase C is a
defect**, which is why `meq::PhaseScope` attributes every crossing to its phase
and `meq::countedDeviceRead()` counts the upload direction beside
`countedHostRead()`'s downloads. **Residency is uploads in B, zero in C and one
download in D; zero everywhere is an empty device** (§4, stage 4c).

**Phase B's state, and what is open in it.** `meq::DeviceConstants` is its
payload — the source's knots, the coil table, XP-1's per-element flags and the
conductor cache — owned by the solver for the life of the mesh and refreshed by
comparison, so the one buffer that moves between support sweeps pays and the
others do not: 6 uploads and 0.113 MB on `machine-f-diiid`. `meq::DeviceBasis`
is a constant of the discretisation, built once per space; the axis search uses
`meq::PointLocator`'s own grid, one table and one upload; the exterior columns
are assembled and uploaded once per mesh. **Open, MEQ's:**

* the device operator is rebuilt whenever the hybridization is re-finalised —
  once per support sweep and after every re-assembly — so its setup is a phase-B
  scope running inside phase C;
* the starting iterate is uploaded at each sweep.

**Open, not MEQ's to control:** the mesh and the dof maps, which MFEM uploads
lazily.

**The call counts the shape rests on.** `machine-f-diiid`, 12 Newton steps,
three sweeps, read off the leg profile's own call counts, which are a property of
the algorithm and not of the assembly mode:

| what the host does to a state the device produced | calls | per Newton step |
|---|---|---|
| scalar constraint functionals — `peakAt`, `refreshXPoint`, the limiter, `I_p`, the exterior `transmissionConstraint` | 253 | 21.1 |
| trace backsolves — the 14 border columns | 168 | 14.0 |
| border row assembly | 66 | 5.5 |
| residual evaluations | 28 | 2.3 |
| right-hand-side re-assembly for the DtN datum | 16 | 1.3 |
| gradient · `NPCReduce` + `NPCRecover` · trace factorisation | 12 each | 1.0 each |

**A count of reads is not a count of transfers**, and this table does not claim
it is: once a read brings the state to the host it stays valid until the device
writes again, so transfers are bounded by the number of device-write/host-read
**alternations**. What the table establishes is the shape — the border
interleaves its 14 backsolves with the functionals it differences, so the step
does not separate into a device phase and a host phase.

**The items, and who owns each.** Built in double; the precision sweep last
(§7).

| # | item | phase | whose | status |
|---|---|---|---|---|
| 1 | the element-local nonlinear residual **and gradient** | C | MEQ + upstream | **built**: `meq::makeDeviceNPCOperator()` routes MEQ's POD integrand through upstream's batched residual and gradient; `--profile` reports `residual yes, gradient yes, device integrand yes`, and the production configuration (coils included) is covered |
| 2 | `NPCReduce` / `NPCRecover` | C | upstream | **built and taken**: `CanBatchNPCTraversal()` reads yes on the production bordered case, both legs and both overloads as kernels, the blocked `ArrayMult()` included. `CanBatchLocalSolve()` reading yes covers only the single-column overloads |
| 3 | the constraint functionals | C | MEQ | **built**: the two reductions are one kernel, `meq::DeviceRows` → [M-190](MEASUREMENTS.md#m-190); `I_p` is an element loop (`meq::plasmaCurrentPerElementOnDevice()` and the plasma loops). The blocker it shares with the point locator — evaluating a field at an arbitrary reference point — is `meq::DeviceBasis` (§3.4). The limiter is a search and stays on the host: one shipped case, 0.7%, no transfers (§3.4a) |
| 4 | the bordered border — `rowDot()` and the `(N+4)²` fill | C | MEQ | **built**: `dotAll()` contracts every border row against every column in one launch, bit-identical to the host `rowDot()`. Gated on `Memory::DeviceIsValid()` of the columns, which `flush()` keeps device-valid, and reported by `borderDotsRanOnDevice()`. The dense Schur complement is `(N+4)²` scalars and stays where the rows are |
| 5 | the host branches | C | MEQ | **need no kernel**: `Norml2()` is an `mfem::reduce`, and the support decision is frozen within a solve |
| 6 | cuDSS as the trace solver under CUDA | C | MEQ | **built** → [M-229](MEASUREMENTS.md#m-229), taken after the exact CUDA arm was pinned ([M-228](MEASUREMENTS.md#m-228)). The default when `Backend::CUDA_MASK` is allowed and the file named no trace solver; `CUDA_MASK`, not `DEVICE_MASK`, since `debug` has no GPU for a vendor library. It buys the trace solve's residency, not a trace-solve speedup, and it spends bit-exactness run to run (§3.5) |
| 7 | `general/mem_manager.cpp` made thread-safe | B, C | upstream | **not requested: the work goes to the device** → [M-319](MEASUREMENTS.md#m-319). MEQ's half is built → [M-188](MEASUREMENTS.md#m-188): every MEQ OpenMP loop carries `meq::hostLoopsAreSafe()` in its `if` clause (`src/meq/Threading.hpp`), and the driver refuses `AssemblyMode = "threaded"` with a Device above one thread, keyed on the thread count because one thread works. Those are what make a device run correct, and they stay |
| 8 | `MFEM_PRECISION = single`, MEQ on `real_t` | all | MEQ | **built and at parity**, qualified per problem (§7) |
| 9 | the axis constraint's mesh search, and the basis it needs | C | MEQ | **built** (§3.4), gated on `DeviceIsValid() && !HostIsValid()`, with the X-point's evaluation by the same mechanism |
| B | configure the device problem, once | B | MEQ | **open in part**: above |
| D | the answer returns, once | D | MEQ | **built**: `downloadSolution()` funnels the state and its three aliases where the answer returns |

**The refusals** are §3.5's: `TraceSolver = "cudss"` without a Device, and
threaded assembly with one above one thread.

### 3.4 The axis search: the hardest item, and the evaluator is why

**An element-local Newton is nothing but evaluations of `q_h` at arbitrary
reference points, and `FiniteElement::CalcShape` is a host virtual taking an
`mfem::IntegrationPoint`.** So no kernel could root `q_h` until a device
evaluator existed; the Newton itself is ordinary device code. The point locator
meets the same blocker from the other side: it locates and does not
interpolate.

* **`meq::DeviceBasis` is the evaluator**: a change of basis to barycentric
  monomials, built once per space from `CalcShape` at the element's own nodes,
  uploaded in phase B. Its ceiling is degree 4, a measured conditioning bound.
* **The search** (`meq::axisCandidatesOnDevice()`) ports `rootInElement()` line
  for line, one thread per element, and the host keeps the selection, which
  carries the physics. Its acceptance is the candidate list, which agrees with
  `CriticalPointFinder::sweep()` to 2.2e-16 in both directions.
* **It searches a neighbourhood, not the mesh**: `meq::PointLocator`'s bin grid
  names a block around the previous axis, and a warm attempt that finds nothing
  widens to the whole mesh once — the ring walk's own *widen, then give up*.
* **The point evaluation at one located point is the easy half**:
  `locateFieldPoint()` inverts the element map without reading the solution, so
  the X-point reads `q_h` at one element and one point in one thread, and
  `refreshXPoint()` brings nothing down.
* **The axis on the device wins the production bordered case** in both formats
  → [M-235](MEASUREMENTS.md#m-235).

**`Mesh::FindPoints` stays on the host**: it is not reentrant and is
`O( elements × points )`. The tracer seeds from `CriticalPoint::element` and
takes the full-mesh scan to zero on the common path; the data-dependent last
resort in `fitByAngle()` and `faceJump()` is host code.

### 3.4a Reductions and searches

**The crossing inventory decomposes by what each body does, not by what it
outputs:**

| # | what | /step | kernel shape | status |
|---|---|---|---|---|
| 1 | exterior transmission contraction | 15.8 | **reduction** — a fixed sparse row dotted against the state | `meq::DeviceRows` |
| 2 | border row assembly + dense solve | 6.5 | **reduction** — `rowDot()`; the 14×14 solve goes where the rows are | `meq::DeviceRows` |
| 3 | plasma current `I_p` | 2.3 | **element-loop quadrature** of the nonlinear source, needing the plasma term as POD (`meq::makePlasmaSourceView()`) | `meq::plasmaCurrentPerElementOnDevice()` |
| 4 | `CriticalPointFinder` axis + X-point | 2.9 | **search** — an element-local Newton per candidate, then an extremum | §3.4 |
| 5 | limiter row | 0 on the bordered machine | **search** — golden-section along every limiter face at arbitrary parameters | host; sampling would choose a different contact and so a different border row |

**The reductions share one contract.** `meq::CompressedRows` stores each row on
its support and gathers the state at the same indices in the same ascending
order, so its sum has the same terms in the same sequence as the dense walk and
is bit-identical to it. `meq::DeviceRows` keeps that contract on the card: one
thread per row, the sum sequential and ascending inside it, and its translation
unit compiled `-fmad=false`, since nvcc otherwise contracts `total += a*b` into
an FMA that rounds once where MEQ's host C++ (`-ffp-contract=off`) rounds twice.
`DeviceRowsTests` asserts `==` on the double, on the debug backend and on the
card under `MEQ_TEST_DEVICE=cuda`. **A contract MEQ has already made outranks
the library-first order**: a reassociating `mfem::reduce` is the wrong primitive
for a sum documented bit-identical to a dense loop.

**Settle the trade per kernel before writing it.** A kernel that reproduces a
host sum to avoid a transfer gives up the FMA and asserts `==`. A kernel whose
arithmetic is the work keeps the default contraction and is accepted to
round-off: `DeviceQuadratureDevice.cpp` (`I_p`, one ulp on the card, exact on
`debug`), `AxisSearchDevice.cpp` (a Newton on a polynomial), and the
element-local residual of item 1, whose acceptance is the rates of §4 stage 3.

### 3.5 The refusals, and what bit-exactness is worth

**`TraceSolver = "cudss"` is refused without a Device and is the default with a
CUDA one.** The refusal is about a partial offload — groups that leave the
integrators on the host copy the local blocks across per iteration — and a
resident run has no such copy. It runs deterministic, one right-hand side a
solve, so a run repeats to the bit (MEASUREMENTS.md M-546).

**What tightness buys is not defect-finding** — a trusted reference arm finds
defects — but three other things:

1. **Interpretable diffs.** Two deterministic transcripts whose every
   difference is a residual at 1e-12 or below say *no semantic cause, do not
   bisect* ([M-186](MEASUREMENTS.md#m-186)). Against a run-to-run variation the
   same diff says nothing.
2. **A tolerance nobody can renegotiate.** `DeviceRowsTests` asserts `==`, and
   `DeviceRows.hpp` says that relaxed to a tolerance the file has stopped being
   what it claims.
3. **Re-derivable published numbers.** `assemblePlasmaCurrent()` refuses
   `reduction( + : )` so its answer does not depend on a thread count.

**None of the three needs the default to be bit-exact; all three need a
reproducible configuration to exist.** Two do → [M-200](MEASUREMENTS.md#m-200):

| batched keys on | reproduces bitwise |
|---|---|
| none | **yes** |
| `LocalFactorMode::Batched`, with the traversal kernels | **yes** |
| + `TraceAssemblyMode::Batched` | **yes** |
| + `AssemblyMode::Batched` | **no** — 3.5e-16 to 4.7e-16, the face kernels' `AtomicAdd` into `D` |

So the all-serial-keys arm exercises the whole device memory path exactly, and
the second arm adds batched arithmetic. The driver's device default is
`"batched"`; a test that wants the exact host loops names `"serial"`.

**cuDSS ordering.** cuDSS 0.8.0 varies run to run (up to 3.6e-15 at 16
columns) but in its deterministic mode, which takes one right-hand side: MEQ
runs it there, a column at a time, so a run repeats to the bit
(→ **[M-546](MEASUREMENTS.md#m-546)**) and is still not the host's bits. **cuDSS and single precision are the two steps that spend the
bit-exactness instrument, so they go last among the residency items, after the
exact baseline is banked** — `DeviceParity`'s exact CUDA arm was pinned before
item 6 for that reason. Printed parity survives cuDSS: the driver prints seven
figures of a quantity perturbed at the fifteenth, and over eight repeats every
field `DeviceParity` compares is identical. If it ever flickers, widen it to the
measured spread.

Residency changes neither partial assembly nor the host default for
`AssemblyMode`, nor what a timing on this machine means (`CLAUDE_DECLINED.md`,
*Partial assembly*, *`AssemblyMode::Batched` as a host default*, *A GPU
performance verdict from this machine*).

## 4. What would tell us it is working

**`mfem::Device( "debug" )` is the first instrument.** It has device memory
semantics with host arithmetic and `mprotect`s the host page, so a raw host read
of a device-valid buffer is a named fault with a backtrace. Each fix moves the
fault forward to the next site, which is what distinguishes a fix from a
coincidence. It is blind to honest flags over a stale copy and to an FMA, which
is why the card arm and the checksum stand beside it.

**Each stage's acceptance is a property, not a tolerance:**

| stage | acceptance | state |
|---|---|---|
| **0. Today's state, as a regression** | `DeviceParity`: the host's `psi_ax`, `psi_bnd`, X-point and **Newton count** to every printed digit under `debug` and `cuda`, skipped loudly where MFEM reports no device | **green** → [M-228](MEASUREMENTS.md#m-228). The card arm costs 35 s; `debug` is the slow arm. The arms catch disjoint classes |
| **1. §1.2's sites** | each under `debug` and `cuda`, reproducing `cpu` | `postProcess()`'s abort is upstream's `Memory<T>::Wrap` non-owning `Delete()` under `HOST_DEBUG`, filed. The Picard sites reproduce the host under `cuda` → [M-318](MEASUREMENTS.md#m-318); **open under `debug`** (§1.2) |
| **1b. Ordering-protected reads** | a limited free-boundary case with the support frozen — no `refreshXPoint`, no `refreshPlasmaComponent` — clean under `debug` | **met**: `examples/limiter-halfdisc.toml` → [M-318](MEASUREMENTS.md#m-318) |
| **2. Threaded assembly under a Device** | the same digits at `OMP = 1` and `OMP = 8` under `debug` | **met for serial assembly**; threaded assembly with a Device is **refused** above one thread, which is the resolution of this row → [M-188](MEASUREMENTS.md#m-188) |
| **3. A device integrand** | the analytic fixture ladder unchanged: `k+1` in `ψ` and `q`, `k+2` in `ψ*`, on `ManufacturedNonlinear` and `SimilarityExponential` at `k = 1…3`, host and device agreeing to round-off. A device path that changes a rate is a wrong integrand | the acceptance for any integrand kernel |
| **4. The whole chain** | *"psi_ax, psi_bnd, the X-point and the Newton count identical to the host ... on machine-f-diiid.toml"*, under `debug` and `cuda` — **and on every nonlinear example**, since a bordered row certifies consistency and not correctness | **met** on the cases `DeviceParity` runs (→ [M-223](MEASUREMENTS.md#m-223)): `machine-f-diiid`, `mhd-rectangle`, a moving-support `diverted-tokamak`, `flux-surfaces` and a pinned `q-driven`. **Open:** the sweep of shipped examples under `cuda` ([M-238](MEASUREMENTS.md#m-238)) covers 29 of the 48 `examples/*.toml` |
| **4b. The crossing count** | transfers of a device-written state per Newton step, instrumented: `meq::countedHostRead()` asks `Memory::DeviceIsValid()` before the funnel and names its site by `__LINE__` | **built**. It sees MEQ's funnels only, its coverage is part of the measurement, and it is the one throughput-shaped acceptance this machine can honour. Correctness cannot tell a resident step from a partial one: an answer right to every digit can come with 4× the work ([M-187](MEASUREMENTS.md#m-187)) |
| **4c. The upload count, and the pair** | uploads in B, zero in C, one download in D, read together | **built** (`countedDeviceRead()`, `PhaseScope`); `Run.cpp` prints the split under `--profile` |
| **5. Anything about speed** | not on this machine | the A100 kit (*What is next*) |

**Two things the instruments cannot see, and they are why stage 0 exists.** A
value whose correct answer is exactly zero is indistinguishable from a value
never read back. And on real hardware a solution written raw to a host page reads
back right while the device copy is stale, so the output half of such a defect is
read back through a device-aware operation; under `debug` the protected page
turns either into a fault.

## 5. What belongs upstream, and what does not

* **Filed and landed**: the host OpenMP NPC traversal
  (`HDG-NPC-TRAVERSAL-FROM-MEQ.md`), 2.61× on the leg →
  [M-135](MEASUREMENTS.md#m-135); the caller-integrand seam
  (`HDG-BATCHED-RESIDUAL-SEAM-FROM-MEQ.md`); the state-dependent face
  stabilisation (§8).
* **Not filed, deliberately**: the `ConformingFaceRestriction` null dereference
  of §2.4. The cast is unguarded in the installed `fem/restriction.cpp`, and
  upstream's own `bilininteg_hdg.cpp` records the crash and makes it the first
  thing to fix if face geometry becomes a kernel. A "filed as" claim in MEQ's
  files needs a check, not a citation.
* **Not to be filed**: findings against upstream's unfinished offload work, and
  MEQ's own aliases (`CLAUDE_DECLINED.md`, *Device findings MEQ does not file
  upstream*).

## 6. What could not be verified

* **Upstream's crossover is quads on their fixture.** Where MEQ's triangles at
  450 to 6707 elements land against it is unmeasured, and is a measurement for a
  card with admissible FP64.
* **The ROCm route of §7.4b** is from documentation, not a compile.

## 7. Single precision, and why it is LAST

**Single precision is built and runs at parity with double**, its reds beyond
double's being `CLAUDE_DEVICE.md`'s, *The reds in single*, and its accuracy is qualified **per
problem** (§7.5).

**It is last because the double build is the instrument.** Every residency item
is validated by `--device cuda` reproducing `--device cpu`, which tells *this
kernel is wrong* from *this format is narrower*; converted first, every
disagreement has two candidate causes.

**The hardware decides whether it is worth doing.** A consumer part runs FP64 at
1/32 to 1/64 of FP32, a datacentre part at about 1/2. On a partial offload the
format hardly matters; on a resident run it is the economics.

**MFEM supports it as one cache variable**, `MFEM_PRECISION`, and cuDSS tracks
`real_t` (`CUDSS_R_32F` under `MFEM_USE_SINGLE`), so the device trace solver
costs nothing. **The host direct solvers do not survive it, which is the right
trade rather than a casualty**: SuiteSparse ships no single-precision UMFPACK, so
a single install has no `TraceSolver = "umfpack"`; a resident run's solver is
cuDSS, and UMFPACK is the host reference. The two installs answer different
questions: `install` (double) is the correctness reference and the suite's home,
`install-single` a device production configuration measured against it.

### 7.1 What MEQ changes

**The coupling to `real_t` is the classes deriving from an MFEM type**, not the
count of `double`: a signature that stops matching its virtual either fails to
compile or silently stops overriding, and MEQ spells `override` everywhere, so
the compiler lists them. MEQ's own hierarchies (`meq::Source`, `meq::Profile`)
are MFEM-free on purpose and stay `double`, as do `Config`, the NetCDF output
and the TOML parse. **The quiet surface is narrowing arithmetic**, a `double`
local fed from a `real_t` field and back. A tree-wide type change is checked the
way a mechanical rename is (`CLAUDE.md`, *Traps*), with `-Wconversion` added.

### 7.2 The convergence tests are the acceptance

**`k+1` above `k = 1` is a double-build acceptance.** Single precision's floor
contaminates the rate tables (on `Solov'ev NSTX`, 203× at `k = 2` on the finest
mesh and 1.5× on the coarsest at `k = 3`), so no mesh sequence a single build
can run measures it. In single those rates are skipped by degree with the
absolute ceiling still asserted. **MEQ's rate acceptance is not a thing single
precision verifies; agreement with the double build is.**

**The tolerance sweep rests on laws, not constants** →
[M-219](MEASUREMENTS.md#m-219), [M-220](MEASUREMENTS.md#m-220),
[M-222](MEASUREMENTS.md#m-222). Each is expressed once in
`tests/convergence/RoundOffFloor.hpp` and reached from every caller:

* *a difference is not a derivative* — `eps` where two routes are exact,
  `eps^(2/3)` to `sqrt( eps )` where one is a finite difference;
* *a tolerance a solver was GIVEN is the floor on what it can achieve*, and a
  fixed-point iteration approaches the floor from above and never crosses it;
* *a stationary point's POSITION costs half the digits and its VALUE none*;
* *a quantity obtained by differentiating rises as the mesh falls* — an
  estimator floors at `eps/h`, a flux-surface average at `eps/h²`, so refining
  past the crossing makes the number worse;
* *a position obtained by ROOTING carries `eps` where one obtained by
  DIFFERENCING carries `eps/h`*;
* *an answer is worth the residual the solver STOPPED at*, since KINSOL reports
  `converged` on a step tolerance as readily as on a function norm;
* *the floor and the ceiling on one Newton order fail in opposite directions*.

**Every helper either `std::max`es against the caller's own double value or is
inert in double**, so a guard in the wrong place cannot weaken the double build.
**`newtonTolerance()` floors the Newton tolerance at the format's**: a tolerance
tuned against a solve that did not converge is tuned against nothing. Repairs in
single relax a precondition, never a tolerance.

### 7.4 gslib is double-only

`fem/gslib.hpp` is raw `double`, so `MFEM_USE_GSLIB` does not survive
`MFEM_PRECISION = single`. **MEQ does not need it**: the warm start is MEQ's own
`meq::PointLocator`, reproducing gslib to every printed digit
→ [M-176](MEASUREMENTS.md#m-176), so `install-single` is built without gslib and
the warm start — load-bearing for every bordered case, which fails cold — runs
in single. gslib's device kernels are tensor-only anyway
(`tensor_product_only`), so MEQ's triangles never reach them.

### 7.4b Beyond CUDA: `rocsolver_csrrf_*` is the likely route

**Recorded as the direction, not as work.** Everything MEQ runs on a device is
vendor-neutral except the trace solve: `gpu_blas.cpp` is one source behind
`MFEM_CU_or_HIP`, `fem/mixed_system/`'s kernels are `mfem::forall`, and MEQ's device
translation units guard on `MFEM_USE_CUDA_OR_HIP_LANG`. There is no `hipDSS`.
`rocsolver_csrrf_*` (analysis, `sumlu`, `splitlu`, `refactlu`, `solve`) is
refactorisation given an existing pattern, like `cusolverRf`: the host does the
first LU and the device refactorises every later matrix of that sparsity. **That
shape is MEQ's already** — the trace sparsity is fixed across Newton steps, and
`UMFPackSolver` and `PardisoSolver` carry `SetReuseSymbolic()` — so a `csrrf`
trace solver would sit behind the existing `TraceSolver` interface. There is no
ROCm on this machine and no MFEM wrapper.

### 7.5 The bordered Newton survives FP32, and the accuracy is per case

→ **[M-204](MEASUREMENTS.md#m-204)**, each machine against the double build
stopped at the same tolerance:

| | its | `psi_ax` single vs double | constraint, single |
|---|---|---|---|
| `limited-tokamak`, one border row | 10 | **1.50e-04** | −1.240e-07 |
| `machine-f-diiid`, four border rows | 1 | **2.7e-07** | −1.863e-07 |

1. **The border closes to the format's floor**: `−1.24e-07` and `−1.86e-07`
   against FP32's `eps = 1.19e-07`.
2. **The Newton tolerance is per file**, and below single's floor a bordered run
   stalls and falls into `PicardThenNewton`; `newtonTolerance()` floors it.
3. **The accuracy is a property of the case and ranges over 560×.** The harder
   machine is the more accurate one — four border rows, a diverted topology and
   a moving support at **2.2 × eps**, against the simple limited case at
   **1,260 × eps**. So a build-wide floor is not enough: the qualification is per
   case, against the double build at the same stopping point, and a file that
   names its commit and not its precision has not said enough for its numbers to
   be read (`meq --version` and the `.nc` carry both).

### 7.6 What this does not settle

1. **Whether 1.5e-04 on `psi_ax` is acceptable physics** — a question for the
   person reading the equilibrium, answered per case.
2. **Whether FP32 pays on a resident solve**, which is what it is for. No
   measurement here is a timing of a resident single-precision run.

## 8. A stabilisation that follows the reaction

**`[discretisation] TauFollowsReaction` is refused under `--device`**
([M-348](MEASUREMENTS.md#m-348), [M-349](MEASUREMENTS.md#m-349)). It makes `τ`
a function of the state, so `IsConstant()` is false, `AssembleHDGFaceMatrix()`
refuses it, and the face constraint goes on
`MixedSystemForm::FaceConstraintMode::Live`'s non-linear slot. **The residual and the
gradient take upstream's seam** wherever MEQ's device integrand does — a
`NormalisedMHD` source, plain or coil-augmented: `ReactionFollowingStabilization`
says `EvaluatedByCaller()` where its floor is an `HDGStabilizationRule`, and
`meq::DeviceNPCOperator` hands `NPCResidual()` and `NPCGradient()` a `FaceTau`
callable that is its `Eval()` and `EvalGrad()` step for step, with `|K|/|∂K|`
and `ψ_c` at the seam's face points in `DeviceConstants`
(`meq::DeviceFaceTauInputs`). `FollowingTauSeam` asserts the batched residual
and gradient taken with the live face constraint admitted, and the answer and
the Newton count of MFEM's element loop (`setFaceTauSeam( false )`), under
`debug` and `cuda` → [M-540](MEASUREMENTS.md#m-540). **Beside the exact cut
rule** the face term reads `c` as the rule classifies each face point, on
`ψ_p,h + I_r ψ_c` with the certificate's tests and the throat by membership
(`ReactionFollowingStabilization::cutReading()`), which `FaceTau` does not
carry: `EvaluatedByCaller()` declines there, and `setCutPlasmaEdge()` refuses
the pair under a Device. Its device route is `FaceTau` given that total and
those tests at the seam's points. **What still runs on one
host core under a Device, and is why the refusal stands:** the border columns'
face term (`addReactionFaceColumns()`), the retained linearisation's applied
`J`, which adds the face term's derivative
(`addReactionFaceExcess()`) to residuals with the non-linear terms held out, the frozen `τ` the reconstruction
reads (`freeze()`, through the per-element route), the reconstruction's
tangent (`reconstructFields()`, `ReconstructTangent()`'s per-element route with
`dτ` a host stabilization, M-575), and the whole residual for
`RotatingSource`, which has no device integrand with or without `τ` and is
every case the following `τ` was made for (GF1, the three-species mirror).
**Until those land the following `τ` is the host's default only**: with no
`Tau` key a host run takes `θ = 10` and a run under `--device` the fixed `τ`,
since a default that took the device solve to one host core would break this
file's acceptance.

**Upstream's half is installed** (both installs; `CLAUDE_MFEM.md`):
`HDGNLGradKindOf()` admits a state-dependent stabilisation; the seam is
`HDGStabilization::EvaluatedByCaller()`, `HDGFacePoint`, a `tau` callable to
`NPCResidual()` / `NPCGradient()`, and `FaceStabilizationPoints()` for the `ψ_c`
key; `FreezeFaceStabilization()` gives the batched `Reconstruct()` the
converged `τ` as data; the batched `ReconstructTangent()` forms `dτ` on the
device from the seam's callable and a caller's `extra( pt, dir )` for the
labels and parameters; and `NPCFaceStabilizationColumn()` serves the border
columns. **Left upstream**: with the face term live, `ComputeH()` downloads E,
G and H once per gradient.

**MEQ's half that is open:**

* the POD `∂²F/∂ψ²` against the host's in `SourceViewTests`: both are analytic
  (`sourceD2FdPsi2()` on the device), and no unit case compares them;
* the border columns through `NPCFaceStabilizationColumn()`, with the mixed
  second derivatives on the device;
* the reconstruction through `FreezeFaceStabilization()`, and its tangent
  through the batched `ReconstructTangent()`, `extra` the face columns'
  `( 1/R ) ∂/∂ψ[ ∂F/∂p ]` as a device callable;
* for `RotatingSource`, a host-filled table threaded on plain host memory as
  `setupLoopMayThread()` allows, uploaded once per evaluation, until a device
  root find exists.

**Declined:** a lagged `τ`, which is linear convergence by construction, and a
`τ` frozen per sweep, since the fold is inside Newton's own path from the vacuum
([M-347](MEASUREMENTS.md#m-347)).

**Stages.**

0. Host: **done** — face-point sampling, the Jacobian exact; `RotatingMirror`'s
   `aTauThatFollowsTheReactionLiftsTheElementFoldAndIsQuadratic` asserts the
   quadratic tail where the follow branch binds.
1. The residual and the gradient on the seam: **done** for the device
   integrand's sources (M-540). Phase-C downloads are not zero: E, G and H per
   gradient, upstream's.
2. The border columns on the device.
3. The frozen `τ` as the batched reconstruction's data, and the batched
   reconstruction tangent.
4. `RotatingSource`.
5. The key under `--device debug` and `cuda`, reproducing `cpu`, once 2 to 4
   land: a `DeviceParity` arm on a `NormalisedMHD` case where the follow
   branch provably binds, with Newton counts as well as digits; the
   three-species mirror at `θ = 10`, `s = 40`, `cpu` against `cuda`; and the
   `--profile` route lines under `cuda`, since parity alone passes on host
   fallbacks.

## 9. The accuracy pieces and the device

**The continuous fields, the linearised solve and the delivered integrals run
under a Device as follows** (their cost under `--device cuda` as host code is
88% of a scaled `q-driven` run's wall outside `solve()`):

1. **The continuous fields `ψ̃`, `q̃`: on the device** →
   [M-385](MEASUREMENTS.md#m-385). `meq::ContinuousInterpolant` does each
   entity's quadrature and moment solve once per set of spaces, in double, and
   keeps the map as three stages of `meq::LinearBlocks` per field — one row per
   vertex (the mean of the meeting elements' corner values, in element order),
   one block per edge, one per cell. Each application is one kernel per stage
   (`ContinuousFieldDevice.cpp`, no atomics) or the same loop on the host; the
   solver keeps one interpolant (`continuousInterpolant()`).
2. **The linearised solve: on the device** → [M-409](MEASUREMENTS.md#m-409).
   The retained operator is Newton's own (`newtonOperator()`,
   `makeDeviceNPCOperator()`); the source terms `S( x )`, `S( x + s t )` and
   `S'( x ) t` are the plasma loops' `SourceValue` and `SourceSlope` kernels; the
   gg' direction's derivative is the source's kernel on a substituted view
   (`assembleGGPrimeDerivative()`), with gg' and every cardinal direction a
   Hermite `EndPieceSplineProfile`; the essential trace rows are zeroed on the
   card (`zeroEssentialRows()`); the refinement stops at `10 ε` of the answer.
3. **The delivered integrals: on the device** →
   [M-386](MEASUREMENTS.md#m-386). `deliveredPlasmaCurrent()` takes the plasma
   loops' kernel under any Device; `sourceTableReach()` is the loops'
   `TableReach` extremes; the delivered flux and the `q`-driven pin rows'
   integrands are data, `meq::PsiIntegrand`, integrated by
   `integratePsiIntegrand()` or scattered by `assemblePsiIntegrandColumn()`.

**Open — what still runs on the host under a Device:**

* **The linearisation's border.** `linearise()` builds the border rows and
  corner from host views of the state, and `solveLinearisedOnce()`,
  `solveLinearised()`, `linearisedTangent()` and `linearisedInverseNorm()` read
  the back-solves' answers on the host — a few entries each, behind counted
  funnels marked *INTERIM HOST FUNNEL* ([M-383](MEASUREMENTS.md#m-383)). They
  go when the rows' dots run on the card as the Newton border's do (item 4).
* **The point route** for a caller's lambda: the potential at every point from
  a kernel, the lambda on the host, the scatter back on the device
  (`addSourceColumns()`, `integrateOverDomain()`). `TODO`, *What is left on the
  point route under a Device*, names what still takes it and what closes it.
* **The tracer**, which reads `ψ̃`, `q̃` downloaded.

**Acceptance for each:** the `cpu` arm against `--device debug` to the bit in
double on a build without device kernels; `cuda` within the existing single
bounds; and a case asserting the kernel ran, skipped loudly where
`deviceKernelsBuilt()` is false.

## 10. The anisotropy

**`setAnisotropy()` is refused under any Device**, every kind of `Δ`, by
`buildForms()`, and `AnisotropicConvergence`'s `debug` and `cuda` arms assert
the refusal by name → [M-470](MEASUREMENTS.md#m-470). The driver's
`[source.anisotropy]` (AN-6f) is refused under any `--device` at
configuration, so `meq --device cuda` never reaches the solver with one.
Accepted, each kind would solve with a
per-point host loop inside the solve, which the refusal exists to prevent:

* **A `Δ` of position** (AN-1, AN-3a's bump) keeps the flux mass linear, but
  its weight `R/(1 − Δ)` is a `ProductCoefficient` with a host
  `FunctionCoefficient` in it, and `HDGCoefficientOnDevice()` takes only a
  constant or a `GridFunctionCoefficient`. So `HDGElementMassBatched()`
  weighs every point on the host, once per assembly
  (`fluxMassWeightsOnDevice()` reads NO), and the condensation cache and the
  caller-integrand routes are not taken.
* **A `Δ` that reads `ψ`, `Ψ` or `B`, or any `Δ` beside a conductor field**,
  is a flux law, `mfem::MixedConductionNLFIntegrator` over
  `AnisotropicFluxLaw`. Beside the source's non-linear potential mass that is
  `LocalOpType::FullNL`, whose residual and gradient (`AtFields`,
  `GradAtFields`) run in MFEM's host element loop, the law a host virtual
  called at every point. No element-local Newton runs in MEQ's NPC solves:
  `MultInvNL()` is called zero times per solve, `Reconstruct()` being the
  post-processing. Every
  caller-integrand and condensation route declines, and the batched
  `Reconstruct()` evaluates the frozen law per point on the host.

**Upstream's three seams are built** (`../../mfem-hdg-dev/doc/HDG-FLUX-LAW-DEVICE-FROM-MEQ.md`,
`meq-integration` from `c9b561fdc1`; `install-nocuda` carries all three):

1. **A pointwise flux-mass weight read on the device.**
   `HDGElementMassOnDevice()` takes a scalar `QuadratureFunctionCoefficient`,
   alone or as a factor of a `ProductCoefficient`, on a `QuadratureSpace` of
   the flux space's mesh with one geometry, **at the integrator's own rule**
   (`mass->SetIntRule( &qs.GetIntRule( 0 ) )`). The values are read, never
   evaluated, so filled on the device the mass stays there. A position `Δ`
   is `ProductCoefficient( GridFunctionCoefficient( R ),
   QuadratureFunctionCoefficient( w ) )`, `w = 1/(1 − Δ)` filled by MEQ. At
   another rule it is weighed on the host; the face routes
   (`HDGCoefficientOnDevice()`) refuse a quadrature function, having no
   values at face points, but take a `ProductCoefficient` of what they take.
2. **`FullNL` with the flux law as a caller device callable**:
   `NPCFluxLawResidual( b, x, x_tr, r, r_tr, law, f[, tau] )` and
   `NPCFluxLawGradient( x, x_tr, law, g[, tau] )`, `law( HDGFluxPoint, F,
   dFdp, dFdu )` at the `MixedConductionNLFIntegrator`'s own rule
   (`2k + OrderW` unless set), `dFdu` column-major. It applies where
   `CanBatchFluxLaw()` holds: one such integrator on an L2 flux of
   `vdim = dim`, one equation, the potential side as the caller-integrand
   route's; elsewhere both calls are `NPCResidual()`/`NPCGradient()`, so the
   callable must be the integrator's host law to the bit. No element-local
   Newton (MEQ runs none), and **no condensation cache**: `A` moves with the
   state.
3. **The reconstruction's frozen law**: `Reconstruct( ..., law )` and
   `ReconstructFluxAndPot( ..., law )`, `law( e, q, x, p, K, g )` giving `K`
   and `g` at zero flux at `p_h`, at the flux mass's rule on the **enriched**
   flux space (`2(k+1) + OrderW`). It returns whether the law was evaluated:
   only on the batched route, so the per-element routes
   (`ReconstructElements()`, `BuildReconstructionOperator()`, `Serial`,
   `Threaded`) keep the host law. **`Δ(B)` reads a solved flux, so its law
   keys that read on `( e, q )` or evaluates it at `x`** — which is also
   the fix for the solved-flux read below.

**What it needs, MEQ's half**:

* **`Δ` as device data.** Every `meq::Anisotropy` is a virtual. The library
  ships one model, `meq::SeparableAnisotropy`, which the driver's
  `[source.anisotropy]` builds, and it has no POD form as `meq::SourceView`
  gives the source. Until it has, the point route is the interim: the points from a
  kernel, `Δ` on the host, the table uploaded (§9's `PsiIntegrand` pattern).
* `AnisotropicFluxLaw::evaluate()`'s arithmetic as device code, with `ψ_c` at
  the law's points (`buildAnisotropicConductorTable()`, built once per mesh)
  uploaded, and `fieldDelta()` callable on the device.
* **The `Δ(B)` law's solved-flux read.** `postProcess()` freezes the law at
  `darcyFlux.HostRead()`'s pointer, and the batched `Reconstruct()` then reads
  that block on the device, so under `--device debug` `solvedFluxAt()` faults
  on the protected page (M-470). It wants a host copy of the block taken
  before the reconstruction, not a pointer into it.
* `checkAnisotropyIsElliptic()`, `checkFieldAnisotropyHasARoot()` and
  `checkAnisotropyVanishesOnTheBoundary()` are serial host loops over every
  element's points, before the solve and on its answer; and
  `setStabilisationFollowsAnisotropy()`'s `τ(1 − Δ)` describes no rule, so its
  face weights are a host loop too.

**Acceptance.** `AnisotropicConvergence`'s device arms turn from the refusal
to parity on the four kinds: `cpu` against `debug` to the printed digit in
double on a host build, `cpu` against `cuda` within the single bounds, the
route predicates asserted taken, and `AnisotropicMirror`'s bump and `Δ(Ψ)`
under `cuda`. With the refusal lifted for a measurement, the `debug` arm in
single already reproduces the host's batched routes to every printed digit
on the position and `Δ(ψ)` kinds (M-470).

