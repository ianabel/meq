# Traps: the build, the code, the shell, and a red test

**The long form of `CLAUDE.md`'s *Traps* checklist** — each entry with the measurement and how the trap hides, which is the half worth keeping. Traps specific to a subject live with it: the solver's in `CLAUDE_HDGGS.md`, MFEM's API and build in `CLAUDE_MFEM.md`, the device in `CLAUDE_DEVICE.md`, the configuration parser in `CLAUDE_DRIVER.md`.

**The standing rules are `CLAUDE.md`'s.** Measurement tables live in `MEASUREMENTS.md` under stable `M-nn` anchors, which are not renumbered. The file is written in the present tense: what is, what is open and what the rule is, with no history. What was decided against is `CLAUDE_DECLINED.md`.

## Reading a red test: the fixture, and the coin toss

**WHERE A CASE LIKE `theTwoBorderSolveReportsATrueMagneticAxis` GOES RED, SUSPECT
THE FIXTURE BEFORE THE SOLVER.** `examples/limited-tokamak.toml` has **every** ingredient the case
has — a domain reaching `R = 0`, `[boundary.limiter]`, `[boundary.exterior]` and
`ConfineToPlasma` — and converges in **11 Newton steps** to a `Ψ` of 1.0000,
reproducing freegs4e to 1.3e-04, because it also has **coils and a prescribed
current**. The fixture carries both, plus the confinement, and is **green at
five limiter radii in a row**, 1.08 to 1.18, with the coil-free control
converging to the wrong topology at three of them; see `CLAUDE_FB.md`,
*`ψ_ax` was the weak point of the whole free-boundary path* for the diagnosis
and *The two-border fixture was the defect* for the repair.

Neither ingredient alone repairs the fixture, and confinement with a prescribed
current does not either; only the full 2 x 2 says so
([M-134](MEASUREMENTS.md#m-134)).

**IT MUST NOT ASSERT `checkAxis().agrees`, WHICH IS A TAUTOLOGY UNDER THE
LOCATED-AXIS CONSTRAINT**: `Ψ` there reads 1 by construction — that very
configuration reports `Ψ = 1.0000 AGREES` on a solve whose axis source is a
pole. A test that cannot fail is worse than no test. It asserts four things, and
`checkAxisSource().bounded` is the one with teeth.

**A FIXTURE MUST CALL `setPlasmaSupport()` ON THE COIL WRAPPER, AFTER
CONSTRUCTING IT.** Called on the plasma source before the wrapper exists, the
wrapper's own flag stays false, `plasmaComponentWanted()` reads false, and
**XP-1's flood fill never runs** — on `XPointOuter`, 333 elements of private
flux region, 44% of the candidates, carrying a current channel nobody asked
for, and a bootstrap solve that fails for reasons that look like the solver's.
`src/meq/Run.cpp` does it in the right order. See `CLAUDE_FB.md`,
*`setPlasmaSupport()` only reaches the fill if it is called on the wrapper*, and
→ **[M-82](MEASUREMENTS.md#m-82)**.

**THE PART WORTH GENERALISING IS HOW IT HIDES.** An experiment that changes one
key and reads the outcome cannot find a switch that is off in **both** of its
arms: with the fill off throughout, the real measurement "turning
`ConfineToPlasma` off makes it converge" supports a wrong conclusion. A
**2 × 2 cross** shows that the fill and the frozen plasma edge are each
necessary and neither sufficient. *A one-key experiment separates two
hypotheses only if everything else is where you think it is.*

Per *Testing stance*, a red suite is the intended signal while a defect stands.
**Do not "fix" it by relaxing an assertion** — the repair in both cases above is
to give a fixture something it is missing, and the assertions do not move.

**A CASE RED WHERE `HEAD` IS GREEN MAY BE NEITHER THE FIXTURE NOR THE SOLVER
BUT A COIN TOSS THAT `HEAD` LOSES TOO.** **A worktree comparison says *this is
not how the tree was*; it does not say *this is a regression***, and the step
that separates them is a **numerically neutral perturbation applied to BOTH
binaries**. `MKL_NUM_THREADS` is that perturbation — it reassociates a blocked
BLAS-3 and changes nothing else. `XPointBorder`'s
`theXPointMeritWeightChangesTheWorkAndNotTheAnswer` at `XPointMeritWeight = 4`,
bootstrap iterations against the file's cap of 200:

| | MKL=1 | MKL=2 | MKL=4 | MKL=8 | MKL=16 |
|---|---|---|---|---|---|
| `HEAD` | 81 | 65 | 115 | **over the cap** | **over the cap** |
| working tree | **over the cap** | 84 | 75 | 103 | 103 |

**`HEAD` FAILS THE SAME CASE IN TWO OF FIVE CONFIGURATIONS**, and every arm that
converges reports `psi_ax` to eleven digits and the X-point to six decimals —
the invariant the case exists for. `MKL_NUM_THREADS=1` — what
`tests/CMakeLists.txt` pins, and the only value ctest ever runs — is one draw,
not a property of a tree. → **[M-186](MEASUREMENTS.md#m-186)**.

**The repair has the same shape as `PedestalConvergence`'s, and no assertion
moves.** A per-weight `BOOST_TEST_REQUIRE( got.sweeps > 0 )` is a
**precondition** on a chaotic plateau — the residual sits near `1.8e-04` for
sixty iterations, RISES to `4.3e-04`, then falls to `1e-12` in five — and in the
more brittle direction, since a `REQUIRE` abandons the weights after it as
well. The case sweeps four weights either side of one, prints and skips a
weight that does not solve inside the cap, and requires three of the four to
compare. **What is relaxed is a precondition, not a tolerance**, and that
distinction is what makes this a repair rather than the thing this section
forbids. **That the majority is a requirement and not a second coin toss is
measured, not assumed**: the other three weights read `13, 13, 14` iterations
at every `MKL_NUM_THREADS` tried, so weight 4 is the only one near the plateau
and at most one dropout is reachable.

**ROUND-OFF HAS NO SEMANTIC CAUSE TO FIND, SO BISECTING IT BURNS THE SESSION.**
Between two such binaries, 192 transcript lines of 377 differ and **every one
is a residual at `1e-12` or below** differing in its fifth figure — `1.5e-17`
absolute against a problem scale of `7e-2`; no iteration count, `psi_ax` or
support count differs. A tolerance written as
`std::max( <the double value>, <something following real_t's epsilon> )` **is**
its double value in double; what moves the last bits is the compilation — a
literal behind a function call or a `std::max` changes which FMA contractions
`g++` emits at `-O3`. *Identity of a constant is not identity of the emitted
code, and on a plateau that is enough.*

## Provenance: what CMake reads once

**ANYTHING A CMakeLists READS WITH `execute_process()` IS READ ONCE, WHEN THE
BUILD DIRECTORY IS CONFIGURED — WHICH IS HOW A BINARY STOPS KNOWING WHICH TREE
IT CAME FROM.** A commit captured that way and `configure_file`d into a header
stamps **every** binary a long-lived build directory produces, and every `.nc`
those binaries write, with whatever `HEAD` was the day the directory was
configured — and the string is *plausible*: a real commit of this repository,
merely not this one.

**THREE THINGS IN THESE NOTES REST ON PROVENANCE**: the `git worktree` recipe
for separating *this was already failing* from *I broke it*; the device
programme, which is a comparison between two builds throughout; and
`docs/running.rst`'s promise that the answer to *which equilibrium did this
plot come from* is a file that can be re-run. `cmake/GitCommit.cmake` runs as a
**build step** and writes `meq_version.hpp` through `copy_if_different`, so the
relink happens when the commit moves rather than once per build, and a `-dirty`
suffix comes from `git status --porcelain --untracked-files=no` — tracked files
only, because this repository's root holds hundreds of untracked run products
and a flag that is always set means nothing.

**THE BUILD IS THE OTHER HALF OF PROVENANCE.** `meq --version` reads
`MEQ 0.1.0 (6a078e2) (MFEM 4.10.1, double, cuda)` and the `.nc` carries
`meq_precision` and `meq_device_backends` beside `meq_version`, because a
double build and a single build are otherwise two binaries with one name
answering to floors three orders apart ([M-204](MEASUREMENTS.md#m-204)).
`meq::realPrecision()` and `meq::deviceBackends()` are in
`src/meq/BuildInfo.cpp` **and not in its header**: they are answers about
MFEM's own preprocessor, and a precision macro tested in a translation unit
that has not included MFEM is not false but UNDEFINED — which is
`MachineFixedBoundary.cpp`'s trap, in `CLAUDE_DEVICE.md`, *Single precision*.

## Linking: one MFEM per test process

**EVERY TEST LINKS `meq_core_tests`, A SHARED LIBRARY CARRYING MEQ'S OBJECTS AND
ALL OF `libmfem.a`, AND NOTHING ELSE OF EITHER.** `meq_core_objects` compiles
`src/meq` once, position independent; `meq_core` (static, with `libmfem.a`
behind it) is what `meq`, `meq-convert` and the Python module link and ship,
and `meq_core_tests` takes the same objects plus `libmfem.a` under
`WHOLE_ARCHIVE`, linked once. A test linking `meq_core` carries the MFEM it
touches — about 70 MB per executable on a CUDA build, 27 MB of host code and
33 MB of fatbins, ninety times over. The library takes `libmfem.a` `PRIVATE`
and passes on only `MFEM::headers` and `MFEM::dependencies`
(`cmake/FindMFEM.cmake`), so the archive stops at it.

**THE TRAP IS A SECOND COPY OF MFEM, AND THE LINKER DOES NOT REPORT IT.** A test
that also links `MFEM::MFEM` or `meq_core` *ahead of* the library takes its own
copy of every object it calls first, and holds two of `mfem::Device`, the memory
manager and `mfem::out` (or of meq's globals); which a call reaches depends on
where it was linked from — a silent ODR violation, not a link error. Linked
*after* the library the archive contributes nothing, so a test can carry the
mistake harmlessly until a reorder. `SharedTestCore` is the check: no test
executable may define, strong (`nm`'s `T`), an `mfem::` or `meq::` function the
library also defines; what a test instantiates from the headers is weak, and a
test's own `meq::` helpers (`ConfigTests`' `operator<<`) are not in the library.
Mutation-tested both ways: `SolverContract` with `MFEM::MFEM` ahead carries
5175 of MFEM's functions and fails it, `ConfigTests` with `meq_core` ahead
carries 155 of meq's. A test's copy-relocated *variable* is not a second copy:
the library reaches MFEM's and meq's globals through the GOT, even under
`-fno-semantic-interposition`, so the executable's copy is the one copy.

**IT NEEDS EVERY STATIC ARCHIVE ON MFEM'S LINK LINE BUILT POSITION
INDEPENDENT** — `libmfem.a` (`CLAUDE_MFEM.md`) and what it names, which here is
gslib's `libgs.a`: `libmfem.a` whole pulls in `FindPointsGSLIB` and so gslib,
where the Python module, linking only what it calls, never meets it. Configure
asks the linker, each archive whole into a shared object with undefined symbols
allowed, a few seconds cached against their timestamps, and against a `-fPIE`
one names it and links the tests to `meq_core`, each with its own MFEM. Under
CUDA the device link of meq's relocatable device code happens once, in the
library (`CUDA_RESOLVE_DEVICE_SYMBOLS`), and `meq_core` carries
`CUDA_SEPARABLE_COMPILATION` so that `meq` and the module still device-link it;
MFEM's kernels are whole-program and need none.

**AND IT IS LINKED `-Bsymbolic-functions`, OR MFEM'S CALLS TO ITSELF GO THROUGH
THE PLT.** MFEM is compiled `-fPIC` with semantic interposition, which a static
link relaxes to direct calls and a shared object cannot. Without the flag a
solver test ran about 5% slower than its static twin (`NewtonConvergence`,
`HighBetaConvergence`, interleaved); with it, within the run-to-run scatter.
Startup costs 3 to 20 ms more on a host build and about 40 ms on a CUDA one,
where loading cuBLAS dominates either way. The flag binds functions only, so the
GOT rule above still holds for variables; what it gives up is the equality of
an inline function's address taken in a test with the same function's address
taken in the library, which nothing here compares.

## Code hygiene no compiler checks

**A BRACELESS `for` ADOPTS THE NEXT BRACED BLOCK AS ITS BODY, WITH NOTHING
IN `-Wall -Wextra` SAYING SO — NOT EVEN `-Wmisleading-indentation`.** The shape:

```cpp
        flush();

        for ( int mode = 0; mode < nModes && mode < 3; ++mode )


        // rowDot() AND THE INVERSE TOGETHER, ...
        {
                LegTimer const denseTimer( ... );
                ...                       // the WHOLE bordered dense solve
        }
```

The loop's body is that block, so in `GradShafranov.cpp` the bordered step's
row contractions and its dense solve run `min( nModes, 3 )` times — and **zero
times whenever `nModes == 0`**, which is every bordered case without exterior
DtN coupling. `rotating-normalised` then stalls with `||r||` CREEPING UP at
observed order 1.000, and the q-driven outer loop and the meshed limiter go
with it.

**`g++ -Wall -Wextra`, `g++ -Wmisleading-indentation` and `clang++ -Wall
-Wextra` all compile the shape silently** — tested, not assumed. A braced
compound statement as a loop body is ordinary C++ and the indentation heuristic
does not fire on it, so **no compiler flag catches this**.

**A VERIFICATION SAMPLE CHOSEN FOR BEING QUICK TO COMPARE CAN BE CHOSEN AGAINST
EXACTLY THE CONFIGURATIONS A DEFECT REACHES.** `machine-f-diiid`,
`limited-tokamak` and `soloviev-nstx` are all immune to the shape above: the
first two carry exterior modes so the loop runs at least once, and the third
takes a single Newton step. Same shape as the six-of-fifty-eight sample under
the rename entry below.

**THE SHAPE IS GREPPABLE, WHICH IS THE CHEAP HALF**: a braceless
`for`/`if`/`while` head whose next *code* line is a bare `{` with blank or
comment lines between them — Allman style puts the brace on the very next line,
so any gap at all is the tell, whatever the indentation. Thirty lines of python
over `src/meq`, `apps` and `tests` reads **zero** today. Run it after any
session that edits a control-flow head; it costs a second and no compiler
offers it.

**The instrument that separates *this was already red* from *I broke it* is a
`HEAD` worktree**: `git worktree add <dir> HEAD --detach`, configure with
`-DMFEM_DIR=` and `-DTOML11_DIR=`, build `meq` alone, and run the failing
example against both binaries. No amount of reading the diff establishes it as
cheaply.

**NEVER COMMIT A FILE A SUBAGENT OWNS ON THE STRENGTH OF ITS COMPILING.**
**Scaffolding compiles**: a file staged after checking it built can carry an
agent's temporary experiment (a `zzExperiment` fixture, 99 lines of it, in one
case). The check that is wanted is a `git diff` against what the file is
supposed to contain, or a `grep` for the marker names an agent uses for its own
workings — not a build. Staging early locks the content against a later write,
and locks in whatever is there at that moment. **Ask the agent to confirm the
file is clean, and read the diff.**

**NEVER `cmake --build` WHILE `ctest` IS RUNNING.** Even a comment-only header
change relinks the test binaries that include it, possibly the one ctest is
starting. Nothing errors — replacing a running executable's file leaves the
running process on its old inode — so the run continues and reports a pass over
a mix of old and new binaries. A suite result is an acceptance measurement only
if every binary in it is the one being committed; kill and re-run such a suite
rather than believing it.

**A MECHANICAL IDENTIFIER RENAME IS NOT VERIFIED BY A BUILD AND A LINT, AND
`-Wshadow` IS THE INSTRUMENT THAT SAYS SO.** Renaming the cylindrical radius
from `r` to `radius` touches about 1,300 sites; the tree builds clean, the
`naming` ctest passes, `sphinx-build -W` passes, and **six sites change an
answer**. C++ is what makes it silent: an inner declaration may shadow an outer
one of the same type, and a declaration may initialise itself. So
`double const r = radius*sin( theta )` inside a loop over `radius` becomes
`double const radius = radius*sin( theta )` — legal, and `-nan` at runtime —
and a lambda parameter renamed onto a captured circle radius quietly redirects
`phi = radius*radius - dr*dr - dz*dz` from the circle to the field point, which
is a different level set that still converges.

Configure a second tree with `-DCMAKE_CXX_FLAGS="-Wshadow -Winit-self"` and grep
its build log for the renamed identifier. **Build it CLEAN**: an incremental
rebuild only re-warns about the files just edited, so the second look at a log
is systematically narrower than the first and says so nowhere.

**A REASON THAT MAKES ONE INSTANCE SAFE IS NOT A REASON ABOUT THE CATEGORY.**
The warnings split into `shadows a previous local` and `shadows a member`. In
`GradShafranovSolver` the member `radius` is an `mfem::FunctionCoefficient` — no
conversion to or from `double` exists, so a stolen binding cannot compile and
the shadowing is provably inert. `meq::analytic::PlasmaEdge` has a member
`radius` too and it is a **`double`**: the disc's radius `a`. Shadowed at its
fifteen sites, `levelSet()` returns `R² − dr² − dz²` instead of `a² − dr² −
dz²` and **the analytic fixture stops being the equilibrium it claims to be** —
`f()` off from `−Δ*ψ` by 3.2e+01 against a 1.0e-08 floor. *The grep that
encodes a reason is applied to the category.*

**A RED TEST CANNOT ALSO SERVE AS A REGRESSION ON SOMETHING ELSE.**
`PlasmaEdgeConvergence` is red by design while the staircase `Γ_{p,h}` stands,
so "PlasmaEdgeConvergence fails" carries no information about the fixture
above; diffing the failure inventories of `HEAD` and the working tree does (4
errors in one case against 318 across seven). `git worktree add <dir> HEAD
--detach`, configured out of it into `../builds/<name>` with `-DMFEM_DIR=` and
`-DTOML11_DIR=` pointed at the main checkout and `-DMEQ_RUNS_DIR=` at `../runs`
— all three defaults are derived from the worktree's own parent — is the whole
recipe, and it is the only check that distinguishes *this was already failing*
from *I broke it*. A tree-wide rename touches every test, including the red
ones.

**WHAT NO COMPILER CAN SEE IS `r` THAT NEVER MEANT A RADIUS**: loop counters for
a **repeat**, a **refinement level** and a table **row**, a range-for over
`Reading`s, `r = rate( ... )`, and the `||r||` residual norm, which the driver
and the test harnesses print as `||r||`. Ask `git` for the originals instead:
`git grep -nE "\b(double|int|auto)\s+(const\s+)?r\s*=" HEAD` and read the
initialisers.

**THE PYTHON HALF FAILS DIFFERENTLY AND `py_compile` IS FREE.** `!r` in an
f-string is the **repr conversion**, not an identifier, so `{float(v)!r}`
renamed to `{float(v)!R}` stops the tool parsing — `SyntaxError: f-string:
invalid conversion character`. Nothing in `ctest` builds the tools, so nothing
says so. The `k3r0` case-stem scheme that `race.py` and `MEASUREMENTS.md`'s
published tables share is data and must not be renamed either. `for f in $(git
ls-files '*.py'); do python3 -m py_compile "$f"; done` catches the first class
outright.

**A FENCED BLOCK HOLDING CAPTURED OUTPUT IS DATA, NOT PROSE.** A rename that
reaches a transcript turns it into a record of something no program ever
printed — a Newton table's header, a mesh check's `minimum r over the mesh`, an
X-point locator's `r = 0.699700`. Extract every fenced block from `HEAD` and
from the working tree and diff them pairwise; the maths blocks SHOULD move under
a convention change and the transcripts must not, so the two are told apart by
asking which program prints the line.

**A VERIFICATION THAT COMPARES PRINTED VALUES MUST NAME WHICH BINARIES IT RAN.**
"Six value-printing tests byte-identical to baseline" can be true and cover
none of the cases that moved. Six of fifty-eight is a sample, and a sample
chosen for being easy to diff is chosen against exactly the tests whose output
is geometry.

## Paths: read beside the file, written beside the run

**A RELATIVE PATH A CONFIGURATION READS IS RELATIVE TO THE TOML FILE; ONE THE
RUN WRITES IS RELATIVE TO THE WORKING DIRECTORY.** Read: the profile tables,
`[initialguess] File` and `MeshFile`, and `[mesh] File` when nothing generates
it. Written: `[output] Directory`, `[conductors] CacheFile`, and the `[mesh]
File` a `[mesh.generate]` block makes. `docs/configuration.rst`, *Relative
paths*, is the list. Two consequences bite:

* **A copy of a configuration moves away from its data.** A test or a tool that
  edits a shipped TOML and writes the variant into its own directory has
  changed what every relative input resolves against; `meq::test::shippedConfig()`
  (`tests/SourceTree.hpp`) re-anchors them, and a hand-rolled copy must do the
  same. `Configuration::fromString()` has no file at all, so its inputs resolve
  against the working directory.
* **Run from a directory under `../runs/`, never from `source/`**: the output,
  a generated mesh and its `.meq-mesh` stamp land in the working directory, and
  untracked output in `git status` is a bug in whatever wrote it.

## Shell and tooling

**A polling loop that can never terminate is *invisible* when the thing it
polls for is also reported some other way**, which is why these are worth
writing down.

* **`cd` persists between Bash tool calls**, so a `cd x && ...` that assumes
  `source/` silently runs somewhere else. Use absolute paths.
* **Shell VARIABLES do not persist**, only the working directory does — the same
  trap read the other way round, and the more dangerous half. `L=...` in one call
  is gone by the next, so `until grep -q '^EXIT=' "$LOG"` with an unset `LOG`
  becomes `grep -q '^EXIT=' ""`, and **`grep -q` with no file argument reads
  stdin**. In a detached background process stdin never reaches EOF, so the loop
  blocks silently for the life of the session.
* **A completion marker appended to a log is not necessarily at the start of a
  line.** `echo "EXIT=$?" >> log` after a Boost test binary lands on the end of
  its final ANSI reset sequence, because Boost's coloured output does not
  terminate with a newline — so `grep -q '^EXIT='` never matches. ctest's output
  *does* end with a newline, so the same waiter works on `ctest` and hangs on a
  bare test binary, which gets diagnosed as "the run is slow". Drop the `^`.
* **THE WAITER MUST GREP FOR THE MARKER THE WRITER ACTUALLY WROTE**, which is
  the same trap one level up and bites hardest when two parties agree on a log
  file but not on its marker: a writer emitting `echo "CTEST EXIT=$?"` against
  a waiter grepping `^EXIT=` never matches, and the waiter polls a finished run
  for the rest of the session. **A shared log file is a shared protocol**: write
  the marker and the pattern in one place, or have the waiter match the loosest
  thing that cannot appear early — `EXIT=` unanchored.
* **`grep -c` exits 1 on zero matches**, so a background check reports failure
  spuriously.
* **`pgrep -f` AND `pkill -f` MATCH THE INVOKING SHELL'S OWN COMMAND LINE**, and
  fail in two different directions. A waiter built on
  `pgrep -f "cmake --install build"` matches *itself*, so it reports the install
  running for as long as the session lasts and the thing it waits for is never
  seen. And `pkill -f ctest` in a shell whose own command line contains `ctest`
  **kills that shell**, which surfaces as an unexplained exit code 144 (128 +
  SIGTERM) rather than as anything mentioning the pattern. Use
  `pgrep -x`/`pkill -x`, which match the process *name*, or check for the
  artefact — a file's timestamp, an exit marker — rather than for a process at
  all.
* **AND `-x` SILENTLY MATCHES NOTHING WHEN THE BINARY'S NAME IS LONGER THAN 15
  CHARACTERS**, which is what the advice above sends you into. `-x` compares
  against the kernel's `comm` field, which is capped at 15 bytes, so
  `pgrep -x PlasmaEdgeConvergence` — 23 characters — never matches and never
  errors: it just answers *not running*. A waiter built on it falls through
  immediately, and what follows reads a **stale binary** and concludes something
  false about it — a `--run_test` filter reporting "no test cases matching" for
  a case that is in the source, because the link has not finished.

  **So both forms fail and in opposite directions** — `-f` never stops, `-x`
  never starts — and `MEQ`'s test binaries are nearly all over 15 characters, so
  the shorter form is the one that looks right here and is not. **Wait on the
  ARTEFACT**: `until grep -q '<marker>' out.txt; do sleep 5; done`, or let the
  harness's own completion notification do it.

* **AND THE WRITER MAY NEVER WRITE AT ALL, WHICH NO PATTERN CAN FIX.** The
  bullet above is about a waiter and a writer disagreeing on the marker; this
  is the case where the writer is *gone* — killed mid-flight, timed out, or
  restarted under a different filename. The file then sits at its last byte
  forever and an unbounded waiter sleeps on it for the life of the session,
  costing nothing but a `sleep` and invisible because every answer it waits for
  arrives by another route.

  **So give a waiter a BOUND**: `for i in $( seq 1 120 ); do <check> && break;
  sleep 30; done` surfaces a dead producer as *gave up* rather than as
  silence. **And when a long run is killed and restarted, kill its waiters
  too** — they are not addressed to the run, they are addressed to a filename.

**If a waiter is used, check it actually fired.**
