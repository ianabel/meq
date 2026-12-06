# MEQ from Python: a third front end, for transport workflows

**The goal.** A Python process calls MEQ in-process, hands it profiles as
arrays, gets an equilibrium and its geometry back as arrays, and does it again
with the next profiles. **The interface is general, not MaNTA's**: any Python
caller that has species profiles can drive it. MaNTA is its first user, and
for MaNTA it is the LOOSE coupling of `MANTA-COUPLING.md` (its table, the left
column): an outer fixed-point loop in Python, with no derivatives and no
`FieldModel`. It is the file-based `TODO` entry's in-memory twin, and it is
what the tight coupling will later be validated against (`MANTA-COUPLING.md`,
*Which coupling is this?*).

**What it is not.** No `dGeometry_dpsi`, no `A_2`, no `FieldModel` plugin, no
adjoint. Nothing here closes an item of `MANTA-COUPLING.md` §13 except the
geometry served cheaply, which `meq::GeometryCache` already does.

**Where it runs.** MEQ and MaNTA are compiled on the same machine, and both
extensions are built for **the system Python**, 3.14.4 here (headers in
`/usr/include/python3.14`), so that one interpreter imports both.

## The design rule: a front end, not a second driver

**`meq`, `meq-convert` and the Python module are three front ends on ONE run.**
The run is `meq::Run` (`src/meq/Run.cpp`, about 8,100 lines), in four phases
that share state: configuration, setup, solve and refine, and write. Every
refusal, the reactive ladder, the retry rung, the label checks, the warm
start, the exterior-source diagnostic and the outputs live there and nowhere
else. `apps/meq.cpp` is the command line over it.

**A binding over the library pieces (`Configuration`, `makeSource`,
`GradShafranovSolver`) would be a second driver**, and two drivers can each
converge, to different equilibria, which is exactly what M-264 asserts the
driver and the library do not do. It would also lose every refusal the driver
makes on the user's behalf. So the run lives in `meq::Run`, out of `main()`
(PY-0), and the module binds that.

**Python must reproduce `meq` to the bit** on the same configuration. That is
PY-1's acceptance, and it is why the rule exists: a race or a coupling run
through Python is then a run through MEQ's front end
(`races-go-through-user-front-ends`).

## The Python surface

```python
import meq

eq = meq.Equilibrium("examples/mirror-rotating.toml")        # the file, as `meq` reads it
eq = meq.Equilibrium.from_dict(cfg, base_dir="examples/")     # or a dict, MaNTA's PyToml route

# a species profile: values and their derivatives in the abscissa named
eq.set_profile("species.deuterium.Temperature", x, T, dT_dx, abscissa="R_midplane")
eq.set_profile("species.electron.Density", x, n, dn_dx, abscissa="sqrt_psi_n")
eq.set_profile("Omega", x, omega, domega_dx, abscissa="psi")

eq.solve()                # raises meq.ConfigError (exit 1) or meq.SolveError (exit 2)
eq.attributes()           # the .nc's global attributes: psi_axis, newton_iterations, ...
eq.grid()                 # the .nc's (R, Z) fields as numpy, its names and masks
eq.dataset()              # the whole .nc root group in memory
eq.at(R, Z)               # psi, B_R, B_Z, inside, extrapolated at arrays of points
eq.surfaces()             # the _surfaces.nc root group in memory (closed surfaces)
eq.surfaces(rho)          # its 1-D quantities at these labels
eq.write()                # what `meq` would have written, [output] as configured
```

Seven decisions in it, each with its reason:

1. **The configuration is MEQ's TOML, whichever way it arrives.** A dict
   becomes a `toml::value` by MaNTA's `tomlFromPy()` (`../../manta/src/PyToml.hpp`:
   `bool` before `int`, an integral float stays a float, a numpy scalar is
   unwrapped through `item()`), and goes to the existing
   `Configuration( toml::value const &, std::string const & )`. One schema, one
   parser, one set of refusals. `base_dir` does for a dict what a file's own
   directory does in `resolveInputPaths()`.
2. **Profiles are species profiles, on every machine.** Arrays go only into a
   `[source] Type = "rotating"` source: `species.<Name>.Density` and
   `species.<Name>.Temperature` for each species, `Omega`, and `GGPrime`. With
   `Omega` absent the source is the static multi-species equation
   (`Config.cpp`: both keys absent means `ω = 0`), so a tokamak takes the same
   route as a mirror, and `p = Σ n_s T_s` is closed in MEQ by quasineutrality,
   as it is from files. **A slot is named by the key that names its file, less
   `File`.** Refused: a slot the configuration did not give (a `Neutralising`
   species has no density), and arrays for any other source type, which keep
   working from files. Once set, the slot holds those knots in place of the
   file, and the file is never read.
3. **The abscissa is named every time a profile is passed, and MEQ does the
   mapping.** Five choices:

   | `abscissa` | is | moves with the solve |
   |---|---|---|
   | `"Psi"` | MEQ's own normalised flux, 0 at `ψ_bnd`, 1 at the axis or the inner label: what a profile file is in | no |
   | `"psi"` | poloidal flux, Wb/rad, the total the `.nc`'s `psi` is | yes, through the labels |
   | `"psi_n"` | normalised poloidal flux, 0 at the axis or the inner label, 1 at `ψ_bnd`: geq's `ψ_n`, MEQ's `1 − Ψ` | no |
   | `"sqrt_psi_n"` | `√ψ_n` | no |
   | `"R_midplane"` | the radius, m, where the surface crosses `z = 0`; a box mirror's | held at the last answer's crossing |

   **A name, not a default**, because the `ψ_n`/`Ψ` swap is a known silent
   trap: tables read in the wrong one converge, at full order, to an answer
   8.56e-04 away (M-263's mutation). **Every table becomes a Hermite spline in
   `Ψ` on its own knots mapped to `Ψ`**, so the device path reads it as it reads
   a file (`meq::profileFromTable()`, PY-2 below has what that took). **The
   derivative is required, in `x`.** A missing `f′` is refused rather
   than differenced, because the Hermite table's accuracy is the derivative's
   (the `TODO` entry's question 1: MaNTA's `q` is that derivative, for free).
4. **`solve()` after the first warm-starts from the last converged state, on
   the same mesh.** It takes the whole iterate `( q, ψ, ψ̂ )`, labels and
   exterior coefficients, exactly as a `.nc` restart on its own mesh does.
   **The mesh is frozen after the first solve unless `solve( adapt = True )`**:
   an outer fixed-point loop converges to a fixed point of a fixed discrete
   map, and a mesh that moves every outer iteration makes the loop's residual
   the mesh's.
5. **A failed solve raises and leaves the object as it was**, so that an outer
   loop can damp and retry. The exception carries the failed attempt's report.
   "Throw, never fudge" is MaNTA's own contract (`MANTA-COUPLING.md` §8), and a
   Picard driver relies on it more than IDA does. Exit 4, an inverse best fit,
   is a status on the result, not an exception, as it is a status on `meq`.
6. **Results carry the `.nc`'s names, never new ones.** `grid()` is the `.nc`'s
   uniform grid with `inside` and `extrapolated`. `surfaces()` takes the
   `_surfaces.nc` variables. A Python user who later reads a file finds the
   same words.
7. **What a density means is the gauge's, and the result says which gauge.**
   Under the fixed-radius gauge a `Density` is the density at
   `ReferenceRadius`. Under the midplane gauge it is the density where the
   surface crosses `z = 0`, so `R_midplane` with the midplane gauge is exactly
   a midplane profile. That is the M-167 trap (*compare `n_s( R, z )`, never
   `N_s( ψ )`*), and it is why the gauge goes back to the caller with the
   answer.

**The GIL is held for the whole solve, and the module does not declare
`mod_gil_not_used`.** This is MaNTA's reasoning (`Python.cpp`, the comment
above `PYBIND11_MODULE`) and it applies here unchanged: MEQ has statics nobody
has audited for a free-threaded caller, and OpenMP threads are not Python
threads, so holding the GIL costs a sequential outer loop nothing.
**Threads come from the environment exactly as for `meq`**: `MKL_NUM_THREADS`,
`OMP_NUM_THREADS`, and the performance keys in the TOML. The module adds no
knob, for the reason `CLAUDE.md` gives about `Globalisation`.

## Stages

Each stage ends at a measured, asserted result, as every stage here does.

| stage | what | acceptance |
|---|---|---|
| PY-0 | `meq::Run`, the run out of `main()` | `meq` unchanged, to the byte — **done** |
| PY-1 | the `_meq` extension and the `meq` package; `Equilibrium( file )`, `from_dict`, `solve`, `write` | Python's `.nc` equals `meq`'s, every coefficient — **done** |
| PY-2 | species profiles from arrays, on the fixed abscissae `psi_n` and `sqrt_psi_n` | a slot set from a file's knots equals the file, to the bit — **done** |
| PY-2b | the moving abscissae, `psi` and `R_midplane` | Newton stays quadratic; a moving table equals the fixed table it maps to at the answer — **done: `psi` exactly, `R_midplane` as a held map** |
| PY-3 | repeated solves: warm, frozen mesh, transactional failure | the three properties below, asserted — **done**, adaptive configurations solving once |
| PY-4 | results in memory: scalars, `grid()`, `psi`/`B` at points, `surfaces()` | equal to the `.nc` and `_surfaces.nc` the same run writes — **done** |
| PY-5 | a mirror's transport geometry | against a traced coil field, a finite difference, and under `h` and `k` — **done** |
| PY-6 | MEQ and MaNTA in one process, then the first outer loop | each code's answer in the joint process equals its answer alone — **met**; the loop runs from MaNTA's side (`mirror-physics/tools/gf1_meq_loop.py`); MEQ's band-edge extension built and its acceptance met on GF1 (M-570) |

**PY-0: `meq::Run`.** The four phases are methods of a private
`meq::Run::Impl` in `src/meq/Run.cpp` — `configure()`, `setUp()`, `solve()`
and `write()` — and the locals they share are its members, declared in
`main()`'s order so that they are destroyed in it. `main()` keeps `argv`,
`--help`, `--version`, `--mesh-command` and the exit code, and hands the rest
to `meq::RunOptions`. The two lambdas the solve calls (`makeSolver`,
`totalFluxAt`) are members; the one exit is a throw that `execute()` turns
into the exit code; `MEQ_VERSION` is handed in by the front end, whose link
stamps the commit. **The report goes to stdout and stderr**, as `meq`'s
does.

**`meq::Run` is behaviour-free against a `main()` that runs the phases
inline**, and the checks that hold it so are: no member name is used before
the line it is declared on, so `-Wshadow -Winit-self` names no member; the
whole suite; and the `.nc`, exit code and masked report of every shipped
example.

**PY-1: the extension.** Laid out as MaNTA's, and built:

* `extern/pybind11` is a submodule **pinned to MaNTA's commit, `b0fa039`**
  (v3.0.4, `stable`), for the reason toml11 is pinned to MaNTA's: two modules
  loaded into one interpreter should share a pybind11 internals ABI.
* `python/meq/` holds the package, whose `__init__.py` re-exports `_meq`;
  `python/_meq.cpp` is the extension, built by
  `pybind11_add_module( _meq NO_EXTRAS ... )` -- **NO_EXTRAS for MaNTA's
  reasons**: no second LTO, and no strip, because a backtrace from inside MKL
  needs symbols. It is staged into `builds/<name>/python/meq/` by symlink and
  installed to `install/<name>/lib/python3.14/site-packages/meq`.
* **The interpreter is the system `python3`**, found once in
  `python/CMakeLists.txt`, with the headers, the ABI suffix and the test's
  interpreter derived from it. No venv is preferred over it.
* `MEQ_PYTHON` defaults to ON beside `MEQ_BUILD_APP` and needs
  `extern/pybind11` populated; CI, which builds no MFEM, never reaches it.
* **`meq.Equilibrium( path )` is `meq path` a phase at a time** --
  construction is `meq::Run::prepare()`, then `solve()` and `write()`, which
  return `True` or `False` where an inverse solve exits 0 or 4 -- and
  `Equilibrium.from_dict( tables, base_dir=, name= )` takes the TOML's tables:
  `tomlFromPy()`, MaNTA's, makes them TOML text, which `meq::RunOptions`
  carries as `configText` beside `baseDirectory`, and which the `.nc` records
  as `input_toml`. `mesh_ready`, `grid_functions`, `vtk` and `profile` are
  the command line's flags. **The device is not an argument**: `mfem::Device`
  is process-wide and configured once, which one equilibrium among several in
  a process cannot own.
* Failures raise `meq.ConfigError`, `meq.SolveError` and `meq.OutputError`,
  all `meq.Error`, where `meq` exits 1, 2 and 3; a phase out of order, again,
  or after a failed one raises `RuntimeError` (`meq::Run`'s `logic_error`).
* **The report goes to the process's file descriptors 1 and 2**, as `meq`'s
  does, with Python's buffered stdout flushed before each phase so the two
  interleave in order. A notebook does not capture it; capturing it is owed,
  and it is a sink in `meq::Run` beside its 220 `printf`s.
* **No stub**: `pybind11-stubgen` is not in the system Python, so the
  `stubs-check` target MaNTA has is not built. Owed with the interface's next
  change.
* `meq.build_info()` reports version, precision and backends, as `meq
  --version` and the `.nc` do; `meq/_libraries.py`, written after every link
  by `python/record_libraries.py` from `ldd`, records the files the module
  resolves to.

**THE MODULE NEEDS POSITION-INDEPENDENT MFEM AND meq_core, AND HAS BOTH.**
`libmfem.a` and `meq_core` are static and the module is a shared object. The
compiler's default `-fPIE` is position independent for an executable only:
MFEM's objects reach libstdc++'s data PC-relatively, and `meq_core`'s
`thread_local`s use a TLS model a `dlopen`ed object cannot. So
`../../mfem/build` is configured `-DCMAKE_POSITION_INDEPENDENT_CODE=ON`
(`CLAUDE_MFEM.md`'s table), `python/CMakeLists.txt` gives `meq_core` the same
with `-fno-semantic-interposition`, and the module links with
`--exclude-libs,ALL`, which makes MFEM's and `meq_core`'s symbols local to it
and out of the process's global scope.

**AND IT IS THE RUN `meq` RUNS, TO THE BIT, IN A PROCESS THAT LOADS NOTHING
ELSE OF ITS LIBRARIES.** `PythonDriverParity` runs `soloviev-nstx`,
`mhd-rectangle`, `limited-tokamak` (free boundary, coils, a `.gf` guess) and
`mirror-rotating` (a generated mesh, the box, species) through the build's
`meq` and through the module in a child process that imports `meq` alone,
and requires every variable and attribute of the two `.nc` files equal but
`meq_version`; then `from_dict()` against the file it was read from, a
relative table without its `base_dir` refused, each exception against its
exit code, and the phase order.

**THE MODULE CARRIES ITS OWN MKL AND SuiteSparse, STATIC AND HIDDEN, AND
THE ONE RULE LEFT IS `import meq` BEFORE numpy.** Debian's numpy reaches the
2020-era system MKL through the BLAS alternative, and `libmkl_rt` loads MKL's
layers, and Intel's or LLVM's OpenMP with them, into the global scope.
Against a module linking MKL shared (`LD_DEBUG=bindings`), numpy imported
first binds `_meq`'s, UMFPACK's and CHOLMOD's BLAS and PARDISO to the system
MKL, and numpy imported after mixes the two inside MKL's lazily loaded
kernels, moving answers about 1e-13; neither a warm-up of oneAPI's kernels
nor `MKL_CBWR` brings the bits back.

**So `_meq` links oneAPI's static MKL and a static, position-independent
SuiteSparse (`../../suitesparse/install-static`), under `--exclude-libs`**:
it exports `PyInit__meq` and nothing else, loads no MKL kernels, and no import
before or after it can bind to its MKL or it to theirs (`python/CMakeLists.txt`
says how, with a directory of `GROUP` scripts searched first, and leaves the
`meq` binary's link alone). **OpenMP is the exception, and it cannot be made
private**: `libgomp.a` holds local-exec TLS a shared object cannot, and
`RTLD_DEEPBIND`, the other route, makes libgomp read a stale environment and
run 16 threads under `OMP_NUM_THREADS=3`. libgomp stays shared, its calls
bound when `meq` is imported, so `import meq` refuses a process already
holding another OpenMP runtime, as numpy-first does. Imported first, measured:
with numpy and netCDF4 imported after it, `soloviev-nstx`, `mhd-rectangle` and
`limited-tokamak` are the `meq` binary's files to the bit, and `GOMP_parallel`
binds to libgomp. The module is 187 MB, nearly all of it MKL's code paths for
every CPU.

**JAX does not conflict, and the rule is Debian's numpy's.** Measured in
`../../jax-venv` (jax 0.10.1 on the CPU, pip's numpy 2.4.6, this interpreter):
JAX brings `libscipy_openblas64_` (OpenBLAS on pthreads, under prefixed
names), libgfortran and libstdc++, and no MKL and no OpenMP runtime. Imported
before `meq` or after, with a jitted computation run before and after the
solve, `mhd-rectangle` and `limited-tokamak` are the binary's files to the bit
and JAX's own result is the one it gives alone. pip's numpy is the same
OpenBLAS, so the import order matters only beside Debian's. **Not measured: a
CUDA jaxlib**, whose CUDA runtime comes from pip wheels under the same names
(`libcudart`, `libcublas`, `libcusparse`) as the system CUDA `_meq` links; the
import guard compares those names, and would refuse one loaded first.

**PY-2: species profiles from arrays, on the fixed maps — done.**
`meq.Table( x, value, derivative, abscissa= )`, the abscissa a required
keyword, and `profiles={ slot: table }` on both constructors, carried by
`meq::RunOptions::profiles` to `makeSource()` and `makeNormalisedSource()`,
which consult a table before the file. `meq::profileFromTable()` makes every
table a `SplineProfile` in `Ψ`:

* **`Psi`** is the table's own knots, so **a table of a file's own knots is
  the file, to the bit** (`PythonProfiles`, through the module, every
  variable of the `.nc`; and `SourceFactoryTests`, every `F` and `∂F/∂ψ`).
* **`psi_n`** is re-knotted exactly: `x = 1 − Ψ` is affine, so the knots
  reverse at `1 − x` with their slopes negated, and only the rounding of
  `1 − x` separates it from the file.
* **`sqrt_psi_n`** is re-knotted at `Ψ_i = 1 − x_i²` with slope
  `f′( x )/( −2x )`, and at the axis `−a` from `f₀ + a x² + c x⁴` fitted to the
  first interval — the evenness a profile smooth in the flux has, and which a
  table with a slope at `x = 0` lacks and is refused for. **The table is
  re-knotted, never composed as `f( √( 1 − Ψ ) )`**: the device path cannot
  read a composition, and its second derivative grows like
  `( 1 − Ψ )^( −1/2 )` at the axis. **The axis slope is the even fit's, not
  the first Hermite cubic's**, which does not know the profile is even and
  carries the slope `F` reads at second order. With the even fit the answer
  converges at **third order**, a cubic's order in a slope: 2.45e-6 to
  8.4e-11 from 8 to 256 intervals, 2.97 a halving on average.
* **AND PAST THE AXIS, WHICH NO TABLE IN ρ CAN REACH**, a `sqrt_psi_n` table
  that reaches it is continued linearly with the axis value and slope to
  `Ψ = 1.5` (`meq::sqrtPsiNBeyondAxis`). An iterate overshoots there, and a
  profile clamped at `Ψ = 1` stalls the bordered Newton at 6e-3 of its first
  residual — measured on `rotating-normalised`, whose own table reaches 1.5
  for this reason, and which converges cut at `Ψ = 0` and fails cut at
  `Ψ = 1`. The equilibrium reads the continuation only at 1.6e-8. A `Psi`
  or `psi_n` table ending at the axis is not continued: its author can write
  it past the axis, as that file's author did.

**WHAT A RUN READS OUTSIDE THE PLASMA IS PART OF THE PROBLEM IT POSES**,
which a caller handing in tables meets first: `rotating-normalised` does not
confine its source and dips below `ψ = 0` at the wall, so its profile below
`Ψ = 0` moves its answer 5.7e-4 when clamped. A table covers the range the
file it replaces covered.

**Refused by name**, each with a test: an unknown slot, a Neutralising
species' density, a slot the configuration does not give (a constant will
do), a slot the file scales, a normalised abscissa where the source is in
`ψ` itself, knots the spline refuses, a `sqrt_psi_n` table below `x = 0` or
with a slope at it, an unknown abscissa, lengths that disagree, and any table
for a source without species. **The species route without rotation is the
static source**: with `Omega` absent it gives the `mhd` source's `F` and
`∂F/∂ψ` from `p′ = Σ n_s′ T_s` to 1e-13. The `.nc` lists the tables as
`profile_tables`, slot, abscissa and knot count, since `input_toml` names
files the run did not read. **Setting a profile after construction, and
solving again, is PY-3's**: the source is built when the run is prepared.

**PY-2b: the moving maps.** `psi` makes `x` depend on the labels, which are
border unknowns; `R_midplane` on each surface's crossing.

**`psi` is done, for a source whose every profile is a table in `psi` or a
value-constant, and that is exact rather than approximate.** For an
unnormalised source `psi` is the identity, its own argument, and the
normalised names are refused there. For a normalised one each table becomes a
`meq::FluxTableProfile`, `g( Ψ ) = span^k f( ψ_bnd + span Ψ )` read through
labels the source keeps current, `k = 0` for a value and `k = 1` for GGPrime,
which a normalised source holds as `d( g²/2 )/dΨ`. At fixed `ψ` such a
source does not depend on the labels at all, so
`NormalisedRotatingSource::setProfilesInFlux()` makes its label derivatives
exactly zero, the moving support's surface term aside as for every source.
**Measured on `mirror-rotating`**, its two temperatures, its electron density
and its omega handed in as tables in `psi` at the labels its file run
converged to: the same equilibrium, 3.75e-16 of `max |ψ|`, the labels
floating, in 3 Newton steps as from the files. **And the zero is load
bearing**: with the `Ψ` form's derivatives in its place the same mirror takes
8 steps to the same answer.

**What `psi` refuses, and why each one**: a table in `psi` beside a profile in
`Ψ`, from a file or a table, because then the label derivatives are neither
the `Ψ` form nor zero, and building them would need each profile's separate
part in `F` from inside the species closure; a constant GGPrime other than
zero, which is a `d( g²/2 )/dψ` that moves with the span; and a midplane
gauge, whose crossings are tabulated in `Ψ` and bring the labels back. Mixed
abscissae are the next thing to build if a caller needs them.

**`R_midplane` is done, as a held map, not as border unknowns.** A table in
`R` is composed with a crossing `R₀( Ψ )` that is HELD for the solve: the
last answer's, read off its own field along `z = 0` and its labels as the
`.nc`'s true-midplane densities are (`Run::midplaneCrossing()`,
`meq::tabulateMidplaneCrossing()`), and composed as
`meq::CompositeProfile`, `g = outer( R₀ )` with its derivatives by the chain
rule. Inside one solve the map is fixed, so Newton is the `Ψ` table's and
stays quadratic; each `solve()` re-reads the crossing from the answer it
starts from, so repeated solves are a fixed-point iteration on the map, which
is where an outer transport loop already iterates. The alternative, the
crossing as border unknowns (the midplane gauge's 32 knots, M-283), would
couple every table's derivatives into the gauge's border columns, and is not
needed unless a caller wants one solve to be the converged map.
`eq.midplane_crossing()` returns the crossing, `Psi`, `R` and `dR_dPsi` as
lists, for a caller to build its tables from.

**Measured on `mirror-rotating`** (`PythonProfiles`): its four profiles
re-expressed in `R` through the crossing of the solve from its files
re-solve to that answer, 1.3e-12 of `max |ψ|`, in one Newton step, then in
none. With `Omega` 10% up in `R`, successive re-solves move by 1.4e-04,
7.0e-06, 2.7e-07, 9.6e-09, 3.4e-10, 1.2e-11, 4.2e-13, 1.5e-14 of `max |ψ|`:
linear, about 30× a solve, each in one to three Newton steps.

**What `R_midplane` refuses**: a support that is not `SupportShape = "box"`,
by that key, since beside a located axis each surface crosses `z = 0` twice;
and a first solve, which has no answer to hold a crossing at (solve once in
any other abscissa, or from the files). A `CompositeProfile` is not a
`SplineProfile`, so a source holding one evaluates on the host.

**PY-3: repeated solves — done.** `Equilibrium.set_profile( slot, table )`
replaces a profile, and `solve()` may be called again. **A re-solve is a new
`meq::Run`, restarted exactly from the last state**: the current run writes
its state to a private `.nc` (`Run::writeRestart()`, the write phase with no
`[output]` stem and no optional formats), and the new one is prepared from
the same configuration with `[initialguess]` replaced by that file
(`RunOptions::restartFrom`), so the whole iterate `( q, ψ, ψ̂ )`, the labels
and the exterior coefficients come back through the restart path `meq` itself
takes, on the same mesh. **The new run replaces the current one only if it
solves**, which is what makes a failure leave the object as it was. Asserted
in `PythonResolve`, on `rotating-normalised` with `Omega` as the slot:

* **an unchanged re-solve is the answer in no Newton step**, every field of
  its `.nc` the first's, bit for bit, the three attributes that say how it
  solved -- `newton_iterations`, `final_residual`, `warm_start` -- aside;
* **Omega 10% up re-solves warm to the cold solve of the same profiles**,
  1.44e-14 of `max |ψ|` apart, in 4 Newton steps against the cold 6;
* **Omega at 3e6 does not solve, and the `SolveError` leaves the
  Equilibrium as it was**: what it writes is the file a single solve of the
  first profiles writes, every variable and attribute, and it solves again
  afterwards;
* **profiles set before the first solve are the constructor's**, to the bit,
  the prepared run being prepared again, cold;
* **a configuration with `[adaptivity]` solves once**, and its second solve is
  a `ConfigError`: its mesh is the adaptive loop's, a re-solve would rebuild it
  from the file and adapt again, and the restart would not be exact. Freezing
  the adapted mesh, by writing it and naming it, is what lifts that.

With the restart mutated out, three of the five fail. A re-solve pays a
whole setup -- the mesh, the conductors' `ψ_c` unless `[conductors]
CacheFile` keeps it -- which on the shipped cases is small beside the solve.

**PY-4: results in memory — done.** Asserted in `PythonResults`.

**The `.nc` is recorded as it is written.** `meq::NetCDFWriter` and
`meq::FluxGridWriter` write through a file that keeps a copy of itself, a
`meq::Dataset` of every dimension, variable and attribute, made by the same
calls (`Output.cpp`), so what Python reads is the file's numbers by
construction, not a second sampling of the answer; recording it changes no
attribute or variable of the file. `Run::dataset()` is the last `.nc` written; before any `write()` an
`Equilibrium` writes its private state file, the one a re-solve restarts from,
so asking costs the write phase once and the re-solve then reuses it.
`eq.dataset()` is the whole root group, `eq.attributes()` its global
attributes (scalars as Python scalars, the gauge among them) and `eq.grid()`
its ( Z, R ) lattice. The `psi_c` group a `[conductors]` run adds by
reopening the file is the restart's, and is not in it.

**Points go through the write phase's own sampling.** `meq::GridSampler`
takes a point set as well as a lattice, located by the same loop over
elements, the first containing element claiming a node. `Run::sampleAt()` then
runs the band continuation, ψ* with its flux, B with its gradient and `psi_c`
under `[conductors]`, as `Impl::sampleAnswer()` does for the grid.
**At the lattice's own nodes `eq.at( R, Z )` is `grid()` to the bit** on
`rotating-normalised`, on `miller-curved` with its band, and on
`limited-tokamak-filament` with `psi_c`; outside the domain the values are
NaN and `inside` is 0, as in the file. Between nodes, B against ψ's
differences agrees to 1.1e-05 and 1.8e-04 of |B|, which is ψ* against the
solved flux, not rounding.

**Surfaces are the write phase's family.** `eq.surfaces()` is the
`_surfaces.nc` root group, extracted at `[output]`'s count, angles and cuts by
the code `write()` uses (`Impl::writeFluxSurfaces()`), and equal to the file
`write()` then writes; `eq.surfaces( rho )` is its 1-D quantities at labels of
the caller's, by the family's monotone cubic, within 1e-14 at the family's own
labels, and refused outside the cut rather than extrapolated. Refused beside a
box support, whose field lines are open. `meq::GeometryCache`, keyed on the
coefficient vector, stays MaNTA's tight coupling's.

**ψ* is made once, by whichever reading comes first.** The write phase
post-processes, and the tracer and the sampler read ψ*, so `at()` or
`surfaces()` before any write would read a ψ* never made. The tracer refuses
that and the sampler would not, so `Impl::ensurePostProcessed()` is the
first step of all three.

**PY-5: a mirror's transport geometry — done.** Asserted in `MirrorGeometry`,
`PythonResults` and `ConfigTests`. The geometry MaNTA's mirror physics reads
(`MANTA-COUPLING.md` §5), on a box support's open field lines, **built in C++,
written to `_surfaces.nc` and served to Python by one implementation**, so the
binary and the module cannot disagree.

**The definitions** (the user's, 2026-11-13, except where marked):

* **A field line runs between the box's ends**: the planes `|z| = AxialEdge`,
  or the polygons a box's ends are fitted to the field as (`EDGE-NEWTON-PLAN.md`
  §1.9), mesh-aligned and fixed either way, so they add no end terms to
  `V'`; `V` carries each end's `π ∫ R² dz` from the axis to the line.
* **Lines are served on `ψ_N ∈ [α, 1 − α]` only**, `ψ_N = 0` at the inner
  label: `[output] MirrorBandEdge` is `α`, default 0.08 (PY-6, *The edge*), and
  `MirrorLineCount` the count, derived by default as `k + 1` lines per
  element the band spans on the midplane, plus one.
* **Every line is parametrised by `s ∈ [−1, 1]`**: −1 at the lower throat, 0
  at the midplane crossing, +1 at the upper throat, **each half normalised by
  its own arc length**, so that `s = 0` is the midplane on every line,
  symmetric or not; on an up–down symmetric line `s` is `2l/L_∥ − 1`.
  `R( ψ, s )`, `Z( ψ, s )` and `B( ψ, s )` at Chebyshev–Gauss–Lobatto nodes
  on each half, sharing `s = 0`: `MirrorNodeCount` of them, odd, derived by
  default as `2M − 1` for `M` the largest mode count of any line's fit, so
  that each half's `M` nodes determine the fit there (MEQ's choice).
* **Per line**: `L_∥`, and each half's, `L_∥,lower` and `L_∥,upper` — `dl/ds`
  on that half, which carries `s` back to arc length (MEQ's addition); `R_max`
  and `R_min`; `B` at the midplane and at each throat; **the mirror ratio, the
  throat's `B` over the midplane's**, at each end; and a status code. **Each
  bit reads a threshold `δ`** (`MirrorStatusTolerance`, default 1e-3, in
  `[0, 1)`), with the residual of the line's Chebyshev fit of `B` relative to
  `B` at the midplane as a floor under it, so that no bit is claimed below the
  fit's resolution: `δ_l = max( δ, residual/B_mid )`. Bit 1:
  `B_min/B_mid < 1 − δ_l`. Bit 2: on a half of the line,
  `B_throat/B_max < 1 − δ_l` — the per-half reading is MEQ's, so that with
  neither bit set each ratio is `B_max/B_min` on its half to within `δ_l`.
  Bit 1 takes the threshold too, MEQ's choice for the same reason as bit 2's:
  a minimum displaced a little off the midplane is the same knife edge as a
  peak a little inside the throat.
* **Across lines**: `V( ψ )` is `π ∫ R² dZ` along the line less the same for
  the inner label's; `V′ = dV/dψ = sign( ψ_bnd − ψ_inner ) 2π ∫ dl/B`; `ψ( V )`
  is `V` served as a label; `dR/dV` at fixed `s` is
  `( ∇ψ/|∇ψ|² + c( s ) t )_R / V′`, the normal displacement plus the slide
  along the line that holds `s`, from the arc length's stretch under it and
  the pins that hold three points to their planes — each throat to its own,
  and `s = 0` to `z = 0` — so that each half holds its own normalised length
  (`MirrorExtraction.hpp`). On an up–down symmetric line the midplane's pin
  and slide vanish.
* **The labels**: `Psi`, `psi_n`, `sqrt_psi_n`, `psi`, `R_midplane` and `V`.

**The build the run serves** (`Run::fluxSurfaces()`, `Run::mirrorSurfacesAt()`,
`meq::inverseBandFamily()`): the band `ψ_N ∈ [α, 1 − α]` solved again as a
field-aligned inverse equilibrium, `X( ψ, σ )` Chebyshev in both, bounded by
the solved flux on its four sides, and every column algebraic in `X` and its
derivatives at the line asked for (`INVERSE-EQUILIBRIUM-PLAN.md`, IE-2). Its
counts are derived from its coefficient tails; `V` is measured from the inner
label's own line, `ψ̃`'s contour there by the band's rays. A label of any of the
six is the line at that label, read off the band (`meq::bandLabelToPsiN()`), and
a family line's own label that line to the bit.

**The traced extraction** (`meq::extractMirrorGeometry()`, `src/meq/MirrorExtraction.cpp`,
`Run::extractedMirrorGeometry()`), the band's cross-check and a session's
snapshot geometry until its swap (`MANTA-EQUILIBRIUM-PLAN.md`, MC-1):
each line's crossing of `z = 0` is rooted inside the solve's own midplane
crossing; `ContourTracer::traceOpen()` traces it under an axial window at the
throats (`setAxialWindow()`), each end is clipped onto its plane by Newton on
the level set, and `meq::fitOpenSurface()` fits it twice, against the trace's
Hermite arc length and then against that fit's own, so that the parameter is
the curve's normalised arc length `σ` to the fit's accuracy; the midplane is
`σ_0`, where the fit's `Z` vanishes, and `s` is `σ` mapped linearly on each
half, so `L_∥,lower = σ_0 L_∥`. The mode count is the
doubling ladder's rung after which the fit's worst distance — at the traced
points and at the trace's Hermite midpoints, which an oscillating fit misses —
stops halving. Every integral is panelled on the trace's segments, `k + 2`
Gauss points each, since `B`, read by `eq.at()`'s sampling (`Run::sampleAt()`),
jumps at element faces. Its family's monotone cubic serves any label across
lines (`MirrorGeometry::at()`).

Either family is written by `meq::MirrorGeometryWriter` as the group `mirror` of
`_surfaces.nc` (`meq::Dataset` carries groups), the names defined once
(`meq::mirrorLineColumns()`, `mirrorNodeColumns()`), its attribute `geometry`
saying which; `eq.surfaces( x, label = … )` serves the run's. A label outside
the lines is refused. Host post-processing in the write phase. A box run with a
`GGPrime` or a `SafetyFactorFile` is refused: `B` is the poloidal field, the
field only at `g = 0`.

**Measured.**

* **The vacuum mirror against the coil field's own lines**, traced by
  dopri5: every quantity at `k + 1` over the ladder at `k = 1, 2, 3` (1.83 to
  4.01, 3.16 to 5.44, 4.11 to 5.07), every status code the traced field's
  (→ **[M-444](MEASUREMENTS.md#m-444)**). On the coil field itself the
  extraction adds nothing above 4.1e-10.
* **`V′` against a central difference of `V( ψ )`**: 5.4e-05, 2.4e-07, 3.0e-08
  at `k = 2` over levels 0 to 2 (M-444).
* **`dR/dV` at `k + 1`**, its error at `k = 1` `B`'s
  (→ **[M-445](MEASUREMENTS.md#m-445)**).
* **An up–down asymmetric mirror**, the upper pack at half the lower's
  current: on the exact field every quantity within 5e-08 of the traced
  field's at each half's own normalisation, `dR/dV` within 2.1e-10, where the
  whole line's normalisation is 1e-3 away and the slide without the midplane's
  pin 6.4e-4; solved, every quantity at `k + 1` at `k = 2` (2.94 to 4.51)
  (→ **[M-447](MEASUREMENTS.md#m-447)**).
* **mirror-rotating through `meq::Run`**: at `k = 2`, levels 1 to 3, every
  quantity at or above M-262's design `min( k + 1, 3.5 )` (3.53 to 5.14); at
  `k = 1` the flux is not asymptotic there; at `k = 3` the differences are
  under 1e-6 from level 1 and are printed. Its status codes are clear on every
  line at every level and degree, asserted equal across levels: `B`'s peak
  sits 0.3% of the line inside each throat, and a sweep of `δ` puts every
  margin `1 − B_throat/B_max` under 2.8e-4, under `δ` by 3.6 times or more
  (→ **[M-446](MEASUREMENTS.md#m-446)**).
* **The status bits at `δ = 1e-3`**, on the coil field interpolated: none
  with the throat inside the packs' peak; bit 2 on every line with it at 1.8,
  margin `1 − B_throat/B_max` 0.104; bit 1 on every line with a third pack at
  the midplane carrying 0.6 of the packs' current, margin
  `1 − B_min/B_mid` 0.045 to 0.099. `δ` at half and one and a half times the
  throat-at-1.8 margin sets and clears bit 2
  (→ **[M-448](MEASUREMENTS.md#m-448)**).
* **The `.nc` and Python agree to the bit**: `eq.surfaces()` is the file its
  `write()` writes, the group included, and `eq.surfaces( x, label )` at the
  family's own labels is its columns in each of the six labels. `α`, `δ`, the
  line count and the node count, and in `MirrorGeometry` every option
  including the modes and the quadrature, are tested off their defaults.

**Open in single**: `MirrorGeometry`'s exact-field cases, `k = 1` rates and
`V′` gap hold at 1e-6 in both builds (M-477); its `k ≥ 2` rates on the solved
field fall short where `B` and `dR/dV`, read from `q_h`, meet single's floor
(M-479), which waits on the user's decision in `TODO`, *Single precision at
double's standard*.

**PY-6: two codes in one process, then the loop.** Two hazards, read off
`ldd`:

* **SUNDIALS by SONAME.** MaNTA's `_manta` links `libsundials_core.so.7`,
  `kinsol.so.7` and `ida.so.7` from `../../sundials/install`; MEQ links the
  same names from `../../sundials/cuda-install`. The loader binds a SONAME
  once per process, so whichever module is imported first serves both. If the
  builds differ in `sunrealtype` or index size, the second module runs on a
  library it was not built for, silently. A single build of MEQ makes that
  likely.
* **Two MKLs.** Answered for MKL by the module carrying its own, static and
  hidden (PY-1): numpy's and MaNTA's MKL cannot reach it. What is left
  shared is OpenMP, bound at `import meq`.

**The fix is in the build systems, not in the module: one SUNDIALS and one MKL
serve both codes**: MEQ's pair, `cuda-install` and oneAPI, which MaNTA's
`build/mkl-cuda` links. What MEQ builds, so that a mismatch can never be
silent:

* **At configure**, not built on main: `manta/plugin-abi` reads MaNTA's
  `manta.pc` (`MEQ_MANTA_PC`) and adopts or warns on its compile options; a
  check that its SUNDIALS and MKL are the ones MEQ resolved is still to add.
* **At import**, `meq` reads `/proc/self/maps`, and a library already mapped
  under the name of one the module links, from another file, refuses the
  import, naming both files; one that arrives after the import is warned
  about at the next phase. **Built in PY-1** (`meq/__init__.py`, against
  `meq/_libraries.py`). A refusal at import costs nothing, where the wrong
  library costs a wrong answer.

The acceptance is that each code's answer in the joint process, imported in
either order, equals its answer alone, to the bit.

**MET, against MaNTA's `build/mkl-cuda`**, which links
oneAPI MKL 2026.2 and `../../sundials/cuda-install`: the 45 libraries both
modules link resolve to the same files. In one process with no numpy, MaNTA's
`LinearDiffusion` and MEQ's `mhd-rectangle` solved in either order and either
import order: MEQ's `.nc` is the `meq` binary's, and MaNTA's output is MaNTA's
alone, both bit for bit. **With the module's MKL static**: `import meq` first,
MaNTA's `libmkl_rt` finds libgomp loaded and takes the GNU threading layer, so
the process holds one OpenMP runtime, and both codes' answers are their own to
the bit; MaNTA computing before `import meq` brings LLVM's OpenMP with its MKL
and the import is refused. The rule is the same as for numpy: import `meq`
first, or at least before anything has run MKL. Above one MKL thread not
measured.

**Then the loop.** A small Python fixed-point iteration between a MaNTA case
and MEQ on a mirror: MaNTA's `n_s`, `T_s` and `ω` go into MEQ's species slots,
on whichever abscissa MaNTA's case uses, and PY-5's geometry comes back. It
reports the outer contraction per iteration and the damping it needed. That
number is what says whether the loose coupling is a usable workflow, or only
the validation tool for the tight one.

**The edge: MaNTA on `[α, 1 − α]`, MEQ's extension outside it** (the user's
decisions of 2026-11-13 and, for what crosses it, 2026-11-21). The box needs
the source on all of `[0, 1]`, and MaNTA's profiles sit at 1 to 5% of peak at
its domain's ends, so MaNTA does not solve to the labels. **Built**:
`meq::BandEdgeExtension` (`src/meq/BandEdge.{hpp,cpp}`, MFEM-free), applied by
`meq::Run` to `RunOptions::bandProfiles`, and from Python `meq.BandTable` in
place of a `meq.Table` and `meq.BandExtension` as the operator.

* **MaNTA solves on `ψ_N ∈ [α, 1 − α]`, `ψ_N` affine in its label, one `α`
  both codes read** (DM1). `α` is `[output] MirrorBandEdge`, which MaNTA
  passes; MEQ reports the `α` it used (`band_edge`). Its default,
  `meq::mirrorBandEdgeDefault`, is 0.08: `α` is where MaNTA's domain ends,
  which MEQ has nothing of its own to derive from, so the default is the
  value MaNTA's coupled GF1 case runs, and a run that names neither agrees
  with the one producer of band tables. What any `α` costs is the sweep's
  measured multiple of its edge ratios, below. A band table must run from `α` to `1 − α`, to
  1e-12, or it is refused.
* **One map, per quantity, per component.** The identity on the band;
  outside it a function of the edge's value, slope and (at
  `BandEdgeSmoothness = 2`) curvature, tabulated as Hermite knots
  (→ **[M-571](MEASUREMENTS.md#m-571)**). Each density vanishes at its label
  as `t^( j + 1 )`, so `F` does as `t^j`: `j` is `BandEdgeOrder`, by default
  the polynomial degree `k`, the smallest that leaves the label at
  `EDGE-NEWTON-PLAN.md` §0's design orders. Temperatures and `ω` are held,
  flat at the label: `ω` by a polynomial, linear in the edge data, and a
  temperature by the knee `v + c v tanh( P/( c v ) )`, within `( 1 ∓ c ) v`
  for any edge slope (`[source] BandEdgeKnee`, `c = 1/2`), its knots
  following the slope (→ **[M-632](MEASUREMENTS.md#m-632)**). The join is
  C^1 by default, a Hermite table being C^1 at every knot of its own; C^2 is
  measured against it. A density the extension would take negative is
  refused, naming the fix. **The inputs are per species the
  analytic Maxwellians' profiles (density, temperature, rotation drift), the
  numerical part `f_s` and the potential `φ( l )` along each line**: each
  knot carries a block of components, and the map acts on each alike, so
  `f_s` (vanishing, like the density it carries) and `φ` (held, sign free)
  have their slots in `meq::bandEdgeKindOfSlot()` with no change of
  signature. The run refuses those two until a source reads them; the
  Maxwellians' profiles are what runs and what is tested.
* **Its derivative and transpose are operators**: `derivative()` is the
  map's exact linearisation at a band -- the map itself where it is linear --
  and `transpose()` its adjoint, applied without forming the matrix.
* **The extension is an invention, kept controllable.** Every rotating box
  solve reports each species' true-midplane density and `|F|/R` at both band
  edges against its peak along the solved midplane crossing
  (`band_edge_*`), and warns above `[source] BandEdgeWarningRatio`, default
  8e-3: the edge ratio at which GF1's key results move by MEQ's 5e-7 target
  for a final quantity, 8.1e-3 rounded down
  (→ **[M-632](MEASUREMENTS.md#m-632)**). MaNTA's ends at 1 to 5% of peak
  sit above it. Small ratios are a requirement on MaNTA's
  boundary conditions, not something MEQ can supply.
* **Where every density vanishes at once** — on the label, which the cut rule
  reads exactly — the three-species closure and the midplane gauge's columns
  take their limit on the densities' leading Taylor coefficients rather than
  `0/0` (`CLAUDE_FLOW.md`).
* **PY-5's geometry, and the content comparison, are on `[α, 1 − α]` only.**

**Accepted when**, beside the loop's contraction:

* The extension's derivative matches a central difference to round-off, and
  its transpose passes the dot-product test — **met**, `BandEdgeTests` at
  every edge order 0 to 4 and both smoothnesses, and `PythonBandEdge`
  through the module; the run's extension of a `meq.BandTable` is the
  operator's `meq.Table`, to the bit.
* **The key results are nearly independent of `α`** — **met on GF1**,
  `BandEdgeSweep`: on a sweep of `α` from 20/1024 to 123/1024, each against
  the case's own tables at the same `α`, the profiles at fixed radii, PY-5's
  geometry on `ψ_N ∈ [0.15, 0.85]`, the midplane field and the tube contents
  move by at most 7.4e-3 times the edge ratio, from 2.7e-5 of it at
  `r = 3.0e-3` (8.2e-8 at most) to 7.4e-3 at `r = 0.165`; asserted at
  `1e-2 r + 1e-6` in both builds (→ **[M-632](MEASUREMENTS.md#m-632)**).
  Single meets the bound at every `α`; at `α = 20/1024`, where it is
  tightest, carbon's density at fixed radii moves 6.6e-6 against 3.1e-5,
  single's GF1 being 6.5e-6 from double's in `ψ_inner` and 5.4e-5 in the
  carbon density (`TODO`, *Single precision at double's standard*).
  The contraction of the loop on MEQ's extension is MaNTA's side's to
  measure (Open, 2).

## Deliberately not in it

* **Derivatives.** This loop is derivative-free by design: it is the reference
  the tight coupling is validated against, so the two must not share derivative
  code. The tight coupling carries derivatives through Python too, as operators
  (`MANTA-EQUILIBRIUM-PLAN.md` on `manta/design`, its route D2).
* **Releasing the GIL**, until someone does the audit MaNTA's comment asks for.
* **Interrupting a solve with Ctrl-C.** It would need a per-Newton-step hook
  in the solver calling `PyErr_CheckSignals()`. Worth adding if a solve long
  enough to want interrupting turns up; GF1 on level 2 takes seconds.
* **A Python API for meshing.** `[mesh.generate]` runs outside `meq`
  (`meq-run`), because `meq` links MFEM and not gmsh. The module takes a mesh
  file as `meq` does, and a workflow runs `meq-run`'s generator first, or
  `meq --mesh-command`.
* **Arrays for the `mhd`, `soloviev` and `manufactured` sources.** They keep
  working from files; species are the one array route.
* **Writing a source or a field model in Python.** MaNTA cannot do that either
  (`MANTA-COUPLING.md` §11).

## Open

1. **A private OpenMP**, so that the import order stops mattering: a
   position-independent OpenMP runtime built from GCC's or LLVM's sources,
   linked into the module. Not attempted; `import meq` first is the rule
   until something needs more.
2. **The loop on MEQ's extension.** `gf1_meq_loop.py` extends its profiles
   itself, at its own `α` beside `MirrorBandEdge`; handing `meq.BandTable`s
   in `ψ_N` (DM1's abscissa) over at one `α` is MaNTA's side's change.
3. **`f_s` and `φ( l )` through the extension.** Their slots are the map's
   (`meq::bandEdgeKindOfSlot()`) and no source reads them yet: `f_s` waits on
   `ANISOTROPY-PLAN.md` AN-7, `φ` on the tight coupling's line geometry.
