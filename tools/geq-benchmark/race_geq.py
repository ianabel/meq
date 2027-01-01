#!/usr/bin/env python
"""MEQ AGAINST geq ON THE ROTATING MIRROR, EACH THROUGH ITS USER'S FRONT END.

The input is one of shapes.py's cases, tools/geq-benchmark/cases/<case>/: geq's
machine, electrons and deuterons with the electron density given at z = 0, the
labels at the electrode ( 0.10, 0 ) and the limiter ( 0.35, 0 ), and one
profile shape -- or gf1.py's, GF1's working point with carbon, on the same
machine and labels, or closure_case.py's, GF1's shapes at a fifth of the density
with the deuterium's pressures a kinetic closure's tables. `--case` names it; skew is the default. Each code is run the way
its user runs it, and the harness changes only what that user would change to
refine a run:

  geq   the case's geq_<case>.py, a geq user's script in the shape of geq's own
        tools/run.py, run by path in a fresh process. geq has no input file, so
        the script IS its input; the harness writes a copy with its N, RTOL and
        OUTPUT lines changed and nothing else. No geq or freegs4e function is
        imported or patched by this harness.
  MEQ   the case's meq.toml through the installed `meq`, with only the
        resolution ( [mesh] RefinementLevels, [discretisation]
        PolynomialDegree, [mesh.generate] PlasmaSize ), the threads and the
        output grid changed, and its input tables named by absolute path, since
        the variant is written under runs/. The mesh is generated once by
        `meq-run --mesh-only` and is not timed.  `--meq-front` picks the front
        end: the binary, a Python user's script (below), or both as two
        interleaved arms on one variant file.

Before anything runs, shapes.py --check ( gf1.py --check, closure_case.py check ) must find the
tracked case current, so
the two inputs state one problem.

TWO RACES, as race_desc.py has them, and only the second decides anything.

  matched   each code at the resolution whose unknown count is nearest the
            other's: geq's n^2 grid values against MEQ's globally coupled trace
            unknowns, faces x ( k + 1 ).  A choice, printed with its definition.
  accuracy  the cheapest run of each code reaching each error target: a Pareto
            front rather than a pair of seconds.

THE ERROR IS MEASURED AT geq'S OWN NODES, the 65 x 65 every geq resolution
shares, R in [ 0.05, 0.63 ] and |z| <= 1.5, less geq's four grid corners
(README.md: there geq carries half the plasma's flux, M-263).  MEQ samples
them exactly: [output] GridRMin..GridZMax put its grid on those nodes, read from
psi*, with no interpolation.  The reference is MEQ at RefinementLevels = 2,
k = 4, and it is NOT a race entry. ITS OWN ERROR IS NOT KNOWN IN ADVANCE on
these cases, so the summary prints the nearest rungs below it, L2 k = 3 and
L1 k = 4, against it: a target below those is not resolved by this reference.
NEITHER CODE IS THE TRUTH, and geq run as its user runs it -- its phi_0 as its
own global solve leaves it, its profiles through its splines -- converges to
its own limit, which this race shows rather than corrects.

THE PROTOCOL is race_nke.py's: fresh processes, the arms interleaved, the
median of repeats, quiet waited for before anything runs, provenance on every
row.  Before each run the gate is the cores busy NOW, from /proc/stat over two
seconds, and not the load average, which after a multi-threaded run is mostly
that run (race_nke.py's own finding) and would add a minute's wait to each.  Both arms run at one thread and at the physical core count, with
OMP, MKL and OpenBLAS all set to it.

ON A SHARED MACHINE the gates are the caller's to set: `--quiet` past any load
and `--idle` at the cores that must be free, less than which it waits, with
`--threads` no more than those. Every row carries the cores busy before it and
the cores others kept busy during it (`others`), and
such times are the shared machine's, not an idle one's. `--retakes` takes a run
again where others were busy, for idle times on a machine that is not always.

    cd /home/ian/projects/meq/source
    tools/freegs4e-benchmark/venv/bin/python tools/geq-benchmark/race_geq.py --case double

THE DEVICE ARM is `--meq-device cuda`, with `--meq-build single` for
single precision and `--geq ""` to reuse a host race's geq rows. geq has no
device path: it is NumPy and SciPy, with numba CPU JIT in two freegs4e
helpers. So the comparison is MEQ on the GPU against geq on the host. The
driver's device defaults apply: cuDSS, serial assembly, one host thread. The
reference stays install/double on the host. CLAUDE.md's caveat stands: this machine's
GPU is consumer silicon, with FP64 at 1/32 to 1/64 of FP32, so a double device
time here is evidence about this card and not about a device.

THE PYTHON FRONT END is `--meq-front python` (`binary,python` races both). A
Python user writes a few lines, so the harness writes them under the run's
directory, outside the source tree: a fresh process that imports meq first
(its OpenMP import order), builds meq.Equilibrium from the very variant file
the binary arm runs, with mesh_ready=True, solves and writes.  The mesh, the
output grid, the threads and the variant are the binary arm's; only the front
end differs, and its .nc is the binary's to the bit.  The headline time is the
whole process, as for the binary and geq; `script solve s` is a clock inside
the script around Equilibrium.solve() alone, and the rows' `solve` is that
clock too.  The module comes from install/<name>/lib/python*/site-packages,
which exists only for a build configured with -DMEQ_PYTHON=ON; a build without
it, or `--meq-device cuda`, is refused.  Rows record the front end, and the
provenance the module's path, version and build_info.

THE SIZED ARM is `--sized k:Target,...`, off by default (MESH-SIZING-PLAN.md): the
binary on a mesh sized from the case's own source, [mesh.generate]
SizeFromSource in PlasmaSize's place, [accuracy] Target given and the file's
Newton tolerances removed, so that Newton stops at the target's own. Its mesh is
made before the clock starts, as every arm's is, and what making it took, the
sizes and gmsh together, is each row's `mesh_seconds` and the summary's line.

THE mirrorgs ARM is `--mirrorgs`, off by default: ../../../mirrorgs's CUDA
reimplementation of geq's Picard solve, `mirrorgs.solve_equilibrium`, a drop-in
for geq's.  It runs the case's geq script, by path, with four exact-once
substitutions (the import, `solve_method="cuda"`, `fixed_omega=True` in the
boundary dict and `verbose=True` on the solve), on the same grids, tolerances and
threads as geq, interleaved with it.  ITS BOUNDARY IS NOT geq's: mirrorgs always
applies von Hagenow's boundary with its observation points 1 cm outside the grid
(freegs4e's `freeBoundaryHagenowOffset`), and the geq arm uses freegs4e's
`freeBoundaryHagenow`, evaluated on the boundary itself, so the two converge to
different limits and mirrorgs's error against MEQ's reference is flat in N
(BOUNDARY_NOTE).  It needs the extension built for this GPU and is refused
without it.

MEQ is the INSTALLED binary, install/<name>/bin/meq (tools/meqpaths.py), or its
module in the same install, and results go to runs/geq-benchmark/race/<stamp>-<case>/, outside the source tree.
"""
import argparse
import glob
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import meqpaths                                                 # noqa: E402

GEQ_SRC = meqpaths.sibling("geq", "src")
MIRRORGS_PY = meqpaths.sibling("mirrorgs", "python")
VENV = meqpaths.source("tools", "freegs4e-benchmark", "venv", "bin", "python")
sys.path.insert(0, meqpaths.source("tools", "freegs4e-benchmark"))
from cores import physical_cores                                # noqa: E402
sys.path.insert(0, HERE)
import shapes                                                   # noqa: E402
import gf1                                                      # noqa: E402

CLOSURE = "closure"

#: The input tables each case's meq.toml names: shapes.py's two species,
#: gf1.py's three with carbon's density, and the closure's three beside those.
INPUT_TABLES = {gf1.NAME: 6, CLOSURE: 9}

#: The reference's install: double precision, on the host, whatever the ladder.
REFERENCE_BUILD = "double"

COARSE = 65
GRID = dict(rmin=0.05, rmax=0.63, zmin=-1.5, zmax=1.5)
TARGETS = (1e-4, 1e-5, 1e-6, 1e-7)

#: The arms that run a geq user's script: geq itself and mirrorgs's drop-in.
GEQ_ARMS = ("geq", "mirrorgs")

#: What distinguishes the mirrorgs arm's answer, printed under its rows.
BOUNDARY_NOTE = (
    "mirrorgs's boundary is von Hagenow's with its observation points displaced "
    "1 cm outside the grid, fixed in metres (freegs4e's freeBoundaryHagenowOffset), "
    "always; the geq arm's script uses freegs4e's freeBoundaryHagenow, evaluated on "
    "the boundary with the Green's function's log integrated exactly. mirrorgs "
    "converges to a different limit (psi_axis 3.5e-6 Wb apart on skew and 1.5e-4 "
    "Wb, 3.8%, on GF1, not shrinking with N), so its error against MEQ's "
    "reference is flat in N. The gap is the displacement, not von Hagenow's "
    "method.")


def mirrorgs_extension():
    """The built extension, or None: python/mirrorgs/_mirrorgs*.so, whatever the
    python version it was built for."""
    hits = sorted(glob.glob(os.path.join(MIRRORGS_PY, "mirrorgs", "_mirrorgs*.so")))
    return hits[0] if hits else None


# ---------------------------------------------------------------------------
# The geq arm: the case's script, run by path
# ---------------------------------------------------------------------------

#: What the mirrorgs arm changes in the case's geq script, each exactly once.
#: mirrorgs ignores geq's `omega_profile` key of the boundary dict, and with no
#: mach or voltage it cannot find the rotation ( "Can't find a phi0 guess" ); for
#: an omega given as a pure function of psi_n, keeping the initial omega table
#: fixed, `fixed_omega=True`, is mirrorgs's equivalent.  `verbose=True` makes it
#: print geq's `iter NNN: psi_relchange=...` lines, which run_geq() counts.
MIRRORGS_SUBSTITUTIONS = (
    ("from geq.solver import solve_equilibrium",
     "from mirrorgs import solve_equilibrium"),
    ('solve_method="picard",', 'solve_method="cuda",'),
    ("mach=None, voltage=None, omega_profile=omega_profile)",
     "mach=None, voltage=None, omega_profile=omega_profile,\n"
     "                 # mirrorgs ignores omega_profile and, with no mach or voltage,\n"
     "                 # cannot find the rotation; for an omega that is a pure function\n"
     "                 # of psi_n, keeping the initial omega table fixed is its equivalent\n"
     "                 fixed_omega=True)"),
    ("psi_bndry=psi_bndry, bndry=bndry)", "psi_bndry=psi_bndry, bndry=bndry,\n"
     "                      verbose=True)"),
)


def geq_script(case, directory, n, rtol, output, solver="geq"):
    """The case's geq script with its grid, its Picard tolerance and its output
    changed, and nothing else; for `solver` mirrorgs also
    MIRRORGS_SUBSTITUTIONS.  Every substitution must match exactly once."""
    source = os.path.join(shapes.CASES, case, f"geq_{case}.py")
    with open(source) as handle:
        text = handle.read()
    for old, new in (("\nN = 257\n", f"\nN = {n}\n"),
                     ("\nRTOL = 1.0e-10\n", f"\nRTOL = {rtol!r}\n"),
                     (f'\nOUTPUT = "geq-{case}.npz"\n', f'\nOUTPUT = "{output}"\n'),
                     # The closure's tables, which the script finds beside itself.
                     *((("os.path.dirname(os.path.abspath(__file__))", repr(os.path.dirname(source))),)
                       if case == CLOSURE else ()),
                     *(MIRRORGS_SUBSTITUTIONS if solver == "mirrorgs" else ())):
        if text.count(old) != 1:
            raise SystemExit(f"{source}: '{old.strip()}' matched {text.count(old)} times")
        text = text.replace(old, new)
    stem = "mgs" if solver == "mirrorgs" else "geq"
    path = os.path.join(directory, f"{stem}_{case}_n{n}_r{rtol:g}.py")
    with open(path, "w") as handle:
        handle.write(text)
    return path


def thread_env(threads):
    t = str(threads)
    return {**os.environ, "OMP_NUM_THREADS": t, "MKL_NUM_THREADS": t,
            "OPENBLAS_NUM_THREADS": t, "MPLBACKEND": "Agg"}


def run_geq(case, directory, n, rtol, threads, tag, solver="geq"):
    """One geq or mirrorgs solve, `python <script>` in `directory`: timed around
    the process, and inside it by the script's own clock around
    solve_equilibrium."""
    os.makedirs(directory, exist_ok=True)
    output = tag + ".npz"
    script = geq_script(case, directory, n, rtol, output, solver)
    env = thread_env(threads)
    env["PYTHONPATH"] = GEQ_SRC + os.pathsep + env.get("PYTHONPATH", "")
    if solver == "mirrorgs":
        env["PYTHONPATH"] = MIRRORGS_PY + os.pathsep + env["PYTHONPATH"]
    started = time.perf_counter()
    done = subprocess.run([VENV, script], capture_output=True, text=True, env=env,
                          cwd=directory)
    seconds = time.perf_counter() - started
    if done.returncode != 0:
        return dict(ok=False, seconds=seconds, why=done.stdout[-400:] + done.stderr[-400:])
    data = np.load(os.path.join(directory, output))
    step = (n - 1)//(COARSE - 1)
    psi, R, Z = (np.asarray(data[k])[::step, ::step] for k in ("psi", "R", "Z"))
    relchange = re.findall(r"psi_relchange=([0-9.eE+-]+)", done.stdout)
    return dict(ok=True, seconds=seconds, solve=float(data["solve_seconds"]),
                iterations=len(re.findall(r"^iter \d+:", done.stdout, re.MULTILINE)),
                relchange=float(relchange[-1]) if relchange else float("nan"),
                psi=psi, R=R, Z=Z, unknowns=n*n)


# ---------------------------------------------------------------------------
# The MEQ arm, through the driver
# ---------------------------------------------------------------------------

def install_binary(build, name):
    """`name` from an install: `build` is an install name under install/
    ( double, single ), a prefix holding bin/, or None for meqpaths' default."""
    prefix = build if build and os.sep in build else meqpaths.install(build)
    return os.path.join(os.path.abspath(prefix), "bin", name)


def python_path(build):
    """The site-packages directory of an install's meq module, or None where the
    install carries no _meq*.so ( a build configured with -DMEQ_PYTHON=OFF )."""
    prefix = build if build and os.sep in build else meqpaths.install(build)
    hits = sorted(glob.glob(os.path.join(os.path.abspath(prefix), "lib", "python*",
                                         "site-packages", "meq", "_meq*.so")))
    return os.path.dirname(os.path.dirname(hits[0])) if hits else None


#: A Python user's script, which the harness writes beside the variant: meq
#: first; the constructor, solve and write are the user's three calls, and the
#: clocks are the only addition.
MEQ_SCRIPT = """\
import meq
import json, sys, time
t0 = time.perf_counter()
eq = meq.Equilibrium(sys.argv[1], mesh_ready=True)
t1 = time.perf_counter()
eq.solve()
t2 = time.perf_counter()
eq.write()
t3 = time.perf_counter()
print("MEQPY " + json.dumps(dict(setup=t1 - t0, solve=t2 - t1, output=t3 - t2,
      newton=int(eq.attributes()["newton_iterations"]))))
"""


#: The example's input tables, relative to examples/ as a configuration's input
#: paths are; a variant written under runs/ names them absolutely.
INPUT_TABLE = re.compile(r'^((?:Omega|Temperature|Density|Pressure|Bracket|ParallelPressure)File = ")([^"/][^"]*)"',
                         re.MULTILINE)


def meq_config(case, directory, mesh, level, order, prefix, plasma_size=0.1, target=None):
    """The case's meq.toml with the resolution, the mesh's path and the output
    changed and its input tables made absolute, and nothing else; with a
    `target`, sized from its source for it (THE SIZED ARM).  Every
    substitution must match exactly once."""
    source = os.path.join(shapes.CASES, case, "meq.toml")
    with open(source) as handle:
        text = handle.read()
    here = os.path.dirname(source)
    text, tables = INPUT_TABLE.subn(
        lambda m: m.group(1) + os.path.normpath(os.path.join(here, m.group(2))) + '"',
        text)
    if tables != INPUT_TABLES.get(case, 4):
        raise SystemExit(f"{source}: {tables} input tables, expected "
                         f"{INPUT_TABLES.get(case, 4)}")
    subs = [
        (f'File = "mirror-{case}.msh"',
         f'File = "{mesh}"\nRefinementLevels = {level}'),
        ("PolynomialDegree = 2", f"PolynomialDegree = {order}"),
        *([("PlasmaSize = 0.1", "SizeFromSource = true"),
           ("NewtonRelativeTolerance = 1.0e-12\n", ""),
           ("NewtonAbsoluteTolerance = 1.0e-14\n", "")] if target
          else [("PlasmaSize = 0.1", f"PlasmaSize = {plasma_size}")]),
        ('Directory = "."', f'Directory = "{directory}"'),
        (f'Prefix = "mirror-{case}"', f'Prefix = "{prefix}"'),
        ("GridNR = 129", f"GridNR = {COARSE}\n"
                         f"GridRMin = {GRID['rmin']}\nGridRMax = {GRID['rmax']}"),
        ("GridNZ = 129", f"GridNZ = {COARSE}\n"
                         f"GridZMin = {GRID['zmin']}\nGridZMax = {GRID['zmax']}"),
    ]
    for old, new in subs:
        if text.count(old) != 1:
            raise SystemExit(f"{source}: '{old}' matched {text.count(old)} times")
        text = text.replace(old, new)
    if target:
        text += f"\n[accuracy]\nTarget = {target!r}\n"
    path = os.path.join(directory, prefix + ".toml")
    with open(path, "w") as handle:
        handle.write(text)
    return path


def trace_unknowns(mesh_text, order):
    """faces x ( k + 1 ) from the run's mesh, MFEM's own text as the .nc carries
    it in `mesh` -- the .nc is MEQ's only default output: Euler for a
    triangulation, ( 3 NE + boundary edges ) / 2, counted rather than
    estimated."""
    lines = mesh_text.split("\n")
    elements = int(lines[lines.index("elements") + 1])
    boundary = int(lines[lines.index("boundary") + 1])
    return elements, ((3*elements + boundary)//2)*(order + 1)


def run_meq(case, directory, mesh, level, order, threads, tag, plasma_size=0.1,
            build=REFERENCE_BUILD, device=None, front="binary", target=None):
    os.makedirs(directory, exist_ok=True)
    config = meq_config(case, directory, mesh, level, order, tag, plasma_size, target)
    env = thread_env(threads)
    # --mesh-ready: the mesh was made once by meq-run --mesh-only from the same
    # [mesh.generate] block, which no variant changes. --device cuda takes the
    # driver's device defaults: cuDSS, serial assembly, one host thread.
    if front == "python":
        script = os.path.join(directory, "meq_front.py")
        with open(script, "w") as handle:
            handle.write(MEQ_SCRIPT)
        env["PYTHONPATH"] = python_path(build) + os.pathsep + env.get("PYTHONPATH", "")
        command = [VENV, script, config]
    else:
        command = [install_binary(build, "meq"), "--mesh-ready", config]
        if device:
            command[1:1] = ["--device", device]
    started = time.perf_counter()
    done = subprocess.run(command, capture_output=True, text=True, env=env,
                          cwd=directory)
    seconds = time.perf_counter() - started
    if done.returncode != 0:
        return dict(ok=False, seconds=seconds, why=done.stdout[-400:] + done.stderr[-400:])
    script_solve = None
    if front == "python":
        py = re.search(r"^MEQPY (\{.*\})$", done.stdout, re.MULTILINE)
        if not py:
            return dict(ok=False, seconds=seconds, why="no MEQPY line: " + done.stdout[-400:])
        py = json.loads(py.group(1))
        script_solve = py["solve"]
        m = newton = None
    else:
        m = re.search(r"MEQ: wall ([0-9.]+) s = setup ([0-9.]+) \+ solve ([0-9.]+) "
                      r"\+ output ([0-9.]+)", done.stdout)
        newton = re.search(r"converged in (\d+) Newton", done.stdout)
    import netCDF4
    with netCDF4.Dataset(os.path.join(directory, tag + ".nc")) as nc:
        psi = np.asarray(nc.variables["psi"][:], dtype=float).T   # ( R, Z ), as geq
        R = np.asarray(nc.variables["R"][:], dtype=float)
        Z = np.asarray(nc.variables["Z"][:], dtype=float)
        inside = np.asarray(nc.variables["inside"][:]).T
        mesh_text = nc.variables["mesh"][...]
    elements, unknowns = trace_unknowns(str(mesh_text), order)
    return dict(ok=True, seconds=seconds,
                solve=(script_solve if front == "python"
                       else float(m.group(3)) if m else float("nan")),
                setup=(py["setup"] if front == "python"
                       else float(m.group(2)) if m else float("nan")),
                output=(py["output"] if front == "python"
                        else float(m.group(4)) if m else float("nan")),
                iterations=(py["newton"] if front == "python"
                            else int(newton.group(1)) if newton else -1),
                script_solve=script_solve,
                psi=psi, R=R, Z=Z, inside=inside, elements=elements,
                unknowns=unknowns)


# ---------------------------------------------------------------------------
# The comparison
# ---------------------------------------------------------------------------

def corner_mask():
    keep = np.ones((COARSE, COARSE), dtype=bool)
    for i in (0, COARSE - 1):
        for j in (0, COARSE - 1):
            keep[i, j] = False
    return keep


def error(psi, reference):
    keep = corner_mask()
    d = (psi - reference)[keep]
    return float(np.max(np.abs(d))), float(np.sqrt(np.mean(d*d)))


def load_average():
    with open("/proc/loadavg") as handle:
        return float(handle.read().split()[0])


def wait_for_quiet(threshold, settle, timeout):
    deadline = time.time() + timeout
    quiet_since = None
    while time.time() < deadline:
        if load_average() < threshold:
            quiet_since = quiet_since or time.time()
            if time.time() - quiet_since >= settle:
                return True
        else:
            quiet_since = None
        time.sleep(5)
    return False


def busy_cores(window=2.0):
    """Cores busy over the last @a window seconds, from /proc/stat: what is
    running NOW, where the one-minute load average is mostly the race's own
    previous run (race_nke.py's finding)."""
    def sample():
        with open("/proc/stat") as handle:
            fields = [float(x) for x in handle.readline().split()[1:]]
        idle = fields[3] + fields[4]
        return sum(fields), idle
    total0, idle0 = sample()
    time.sleep(window)
    total1, idle1 = sample()
    cores = os.cpu_count() or 1
    if total1 <= total0:
        return 0.0
    return cores*(1.0 - (idle1 - idle0)/(total1 - total0))


def cpu_seconds():
    """The machine's busy CPU seconds so far, and this process's children's."""
    with open("/proc/stat") as handle:
        fields = [float(x) for x in handle.readline().split()[1:9]]
    own = os.times()
    return ((sum(fields) - fields[3] - fields[4])/os.sysconf("SC_CLK_TCK"),
            own.children_user + own.children_system + own.user + own.system)


def wait_for_idle(threshold, timeout):
    deadline = time.time() + timeout
    while time.time() < deadline:
        if busy_cores() < threshold:
            return True
    return False


def provenance(ladder, fronts=("binary",), mirrorgs=False, reference=REFERENCE_BUILD):
    def sha(path):
        out = subprocess.run(["git", "-C", path, "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True)
        dirty = subprocess.run(["git", "-C", path, "status", "--porcelain",
                                "--untracked-files=no"],
                               capture_output=True, text=True).stdout.strip()
        return (out.stdout.strip() or "?") + ("-dirty" if dirty else "")
    def imported(module, up):
        # THE CHECKOUT THE geq ARM IMPORTS, under run_geq()'s own PYTHONPATH,
        # which a caller may extend -- a worktree at freegs4e's tip, say -- so
        # the sibling checkout's commit is not necessarily what ran.
        env = {**os.environ,
               "PYTHONPATH": GEQ_SRC + os.pathsep + os.environ.get("PYTHONPATH", "")}
        done = subprocess.run([VENV, "-c", f"import {module} as m; print(m.__file__)"],
                              capture_output=True, text=True, env=env)
        path = done.stdout.strip()
        for _ in range(up):
            path = os.path.dirname(path)
        return path or "?"

    def version(build):
        return subprocess.run([install_binary(build, "meq"), "--version"],
                              capture_output=True, text=True).stdout.strip()
    def python_module(build):
        # THE MODULE THE PYTHON ARM IMPORTS, as run_meq() puts it on the path.
        env = {**os.environ,
               "PYTHONPATH": python_path(build) + os.pathsep + os.environ.get("PYTHONPATH", "")}
        done = subprocess.run(
            [VENV, "-c", "import meq, json; print(json.dumps(dict(path=meq.__file__, "
             "version=meq.__version__, build_info=str(meq.build_info())))) "],
            capture_output=True, text=True, env=env)
        return json.loads(done.stdout.strip().splitlines()[-1]) if done.returncode == 0 \
            else "import failed: " + done.stderr[-300:]
    def mirrorgs_provenance():
        gpu = subprocess.run(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"],
                             capture_output=True, text=True) if shutil.which("nvidia-smi") \
            else None
        names = gpu.stdout.strip().splitlines() if gpu and gpu.returncode == 0 else []
        return dict(commit=sha(os.path.dirname(MIRRORGS_PY)),
                    extension=mirrorgs_extension(),
                    gpu=names[0] if names else "?",
                    boundary=BOUNDARY_NOTE)
    lib = meqpaths.sibling("mfem", "install", "lib", "libmfem.a")
    return {**({"meq_python": python_module(ladder)} if "python" in fronts else {}),
            **({"mirrorgs": mirrorgs_provenance()} if mirrorgs else {}),
            "meq_fronts": list(fronts),
            "meq": sha(meqpaths.SOURCE),
            "meq_version": version(reference),
            "meq_ladder": install_binary(ladder, "meq"),
            "meq_ladder_version": version(ladder),
            "geq": sha(imported("geq.solver", 3)),
            "freegs4e": sha(imported("freegs4e.species", 2)),
            "libmfem_mtime": time.strftime("%Y-%m-%d %H:%M",
                                           time.localtime(os.path.getmtime(lib)))
            if os.path.exists(lib) else "?",
            "physical_cores": physical_cores()}


def closure_stale():
    """What closure_case.py check says is stale, in a process of its own: it
    imports geq, which this harness does not."""
    done = subprocess.run([VENV, os.path.join(HERE, "closure_case.py"), "check"], capture_output=True, text=True,
                          env={**os.environ, "PYTHONPATH": GEQ_SRC + os.pathsep + os.environ.get("PYTHONPATH", "")})
    return [done.stdout + done.stderr[-300:]] if done.returncode else []


def main(argv=None):
    # THE TIER RACE runs under this script's name, `race_geq.py tiers <case>`,
    # so that the build gate, which stays shut while race_geq.py runs, holds
    # for it too: race_tiers.py.
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "tiers":
        import race_tiers
        return race_tiers.main(argv[1:])
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--case", choices=tuple(shapes.SHAPES) + (gf1.NAME, CLOSURE),
                    default="skew",
                    help="the profile shape: tools/geq-benchmark/cases/<case>/")
    ap.add_argument("--out", default=None)
    ap.add_argument("--geq", default="65,129,257,513",
                    help="geq grids; each must contain the 65 grid")
    ap.add_argument("--geq-rtol", default="1e-6,2e-9",
                    help="geq's Picard rtol: 1e-6 is geq's own atol scale, "
                         "2e-9 the reference's")
    ap.add_argument("--levels", default="0,1,2",
                    help="MEQ's uniform refinements; L2 at k = 4 is the reference "
                         "and is never a race entry")
    ap.add_argument("--orders", default="1,2,3,4")
    ap.add_argument("--meq-device", default=None,
                    help="run MEQ's ladder under this mfem::Device, e.g. cuda. The "
                         "driver refuses threaded assembly there, so MEQ runs at one "
                         "host thread; geq has no device path and stays on the host")
    ap.add_argument("--meq-build", default=None,
                    help="MEQ's install for the ladder: a name under install/, e.g. "
                         "single, or a prefix; default $MEQ_INSTALL, else "
                         "install/$MEQ_BUILD, else install/double. The reference "
                         "is --reference-build's, on the host")
    ap.add_argument("--reference-build", default=REFERENCE_BUILD,
                    help="the reference's install, double precision, and the meq-run "
                         "that makes the mesh: a name under install/ or a prefix")
    ap.add_argument("--meq-front", default="binary",
                    help="MEQ's front end: binary ( the installed meq ), python ( a "
                         "fresh process running a script that imports meq ), or "
                         "binary,python for both as two interleaved arms")
    ap.add_argument("--mirrorgs", action="store_true",
                    help="add mirrorgs's CUDA Picard solve as an arm beside geq: the "
                         "case's geq script with mirrorgs's solve_equilibrium, on "
                         "the --geq grids and --geq-rtol ladder. Its boundary is "
                         "von Hagenow's with a 1 cm offset, not geq's, so its error "
                         "is flat in N. Needs python/mirrorgs/_mirrorgs*.so built for this GPU")
    ap.add_argument("--plasma-size", type=float, default=0.1,
                    help="[mesh.generate] PlasmaSize for MEQ's ladder, the element "
                         "size inside the plasma box; the shipped 0.1 by default. "
                         "The reference is always the shipped mesh at L2, k = 4")
    ap.add_argument("--sized", default="",
                    help="the sized arm's rungs, k:Target pairs, e.g. "
                         "2:1e-3,3:1e-4: the mesh sized from the case's source for "
                         "that Target at that degree. Needs --reference-build's "
                         "meq-run, and the ladder's meq, to read SizeFromSource")
    ap.add_argument("--threads", default=None,
                    help="default: 1 and the physical core count")
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--repeats-slow", type=int, default=1,
                    help="repeats for any run whose first take exceeds 120 s")
    ap.add_argument("--quiet", type=float, default=0.5,
                    help="load average to wait under ONCE, before anything runs")
    ap.add_argument("--patience", type=float, default=600.0,
                    help="how long, s, to wait for --idle before each run before "
                         "running anyway")
    ap.add_argument("--retakes", type=int, default=0,
                    help="how often to take a run again whose clock overlapped "
                         "another job: more than --idle cores busy, over the run, "
                         "outside it. Each row carries them as `others`")
    ap.add_argument("--idle", type=float, default=0.5,
                    help="busy cores, from /proc/stat over 2 s, to wait under "
                         "before each run")
    args = ap.parse_args(argv)

    writer = {gf1.NAME: "gf1.py", CLOSURE: "closure_case.py config"}.get(args.case, "shapes.py")
    stale = (gf1.check() if args.case == gf1.NAME else closure_stale() if args.case == CLOSURE
             else shapes.check([args.case]))
    if stale:
        raise SystemExit(f"the tracked case is not what {writer} writes: "
                         + " ".join(stale) + f"; run tools/geq-benchmark/{writer}")
    case = args.case
    fronts = tuple(args.meq_front.split(","))
    if (not fronts or set(fronts) - {"binary", "python"}
            or len(set(fronts)) != len(fronts)):
        raise SystemExit("--meq-front takes binary, python or binary,python")
    if "python" in fronts:
        if args.meq_device:
            raise SystemExit(f"--meq-front python cannot run with --meq-device "
                             f"{args.meq_device}: the module has no device path")
        if python_path(args.meq_build) is None:
            raise SystemExit(f"--meq-front python: the install "
                             f"{os.path.abspath(meqpaths.install(args.meq_build))} "
                             "has no meq module (_meq*.so under lib/python*/"
                             "site-packages); it was built with -DMEQ_PYTHON=OFF")

    if args.mirrorgs and mirrorgs_extension() is None:
        raise SystemExit(f"--mirrorgs: no _mirrorgs*.so under "
                         f"{os.path.join(MIRRORGS_PY, 'mirrorgs')}; build it with cmake "
                         "-DCMAKE_CUDA_ARCHITECTURES=<this GPU's> and copy the .so "
                         "into python/mirrorgs/")

    print(f"waiting for the load average to stay under {args.quiet} for 60 s ...",
          flush=True)
    if not wait_for_quiet(args.quiet, 60, 3600):
        print("  (it never did; running anyway, and saying so)", flush=True)
    out = os.path.abspath(args.out or meqpaths.runs(
        "geq-benchmark", "race", time.strftime("%Y%m%d-%H%M%S") + "-" + case))
    os.makedirs(out, exist_ok=True)
    threads = ([int(t) for t in args.threads.split(",")] if args.threads
               else sorted({1, physical_cores()}))
    record = dict(case=case, provenance=provenance(args.meq_build, fronts, args.mirrorgs, args.reference_build), threads=threads,
                  runs=[])
    print(json.dumps(record["provenance"], indent=1), flush=True)

    # THE MESH, ONCE, UNTIMED: meq-run's generator on the shipped block.
    def make_mesh(path, size):
        probe = meq_config(case, out, path, 0, 2, f"mesh-probe-{size:g}", size)
        done = subprocess.run([install_binary(args.reference_build, "meq-run"),
                               "--mesh-only", probe],
                              capture_output=True, text=True, cwd=out)
        if done.returncode != 0:
            raise SystemExit("meq-run --mesh-only failed:\n" + done.stdout + done.stderr)
    mesh = os.path.join(out, "mirror.msh")
    make_mesh(mesh, 0.1)
    ladder = mesh
    if args.plasma_size != 0.1:
        ladder = os.path.join(out, f"mirror-ps{args.plasma_size:g}.msh")
        make_mesh(ladder, args.plasma_size)

    # THE SIZED ARM'S MESHES, one a rung, made by the ladder's own meq-run.
    sized = [(int(k), float(t)) for k, t in (x.split(":") for x in args.sized.split(",") if x)]
    sized_mesh = {}
    for k, target in sized:
        path = os.path.join(out, f"mirror-sized-k{k}-{target:g}.msh")
        probe = meq_config(case, out, path, 0, k, f"mesh-probe-sized-k{k}-{target:g}", target=target)
        started = time.perf_counter()
        done = subprocess.run([install_binary(args.meq_build, "meq-run"), "--mesh-only", probe],
                              capture_output=True, text=True, cwd=out, env=thread_env(max(threads)))
        if done.returncode != 0:
            raise SystemExit("meq-run --mesh-only failed:\n" + done.stdout + done.stderr)
        sized_mesh[k, target] = (path, time.perf_counter() - started)

    # THE REFERENCE, UNTIMED: MEQ at level 2, k = 4.
    print("\nreference: MEQ, RefinementLevels = 2, k = 4", flush=True)
    ref = run_meq(case, os.path.join(out, "reference"), mesh, 2, 4, max(threads),
                  "reference", build=args.reference_build)
    if not ref["ok"]:
        raise SystemExit("the reference did not solve:\n" + ref["why"])
    if not np.all(ref["inside"] == 1):
        raise SystemExit("a geq node is outside MEQ's domain")
    reference = ref["psi"]

    # geq's NODES ARE MEQ's NODES, checked rather than assumed, on every geq
    # run that solves: a geq grid that does not converge is a race row, FAILED,
    # and does not stop the race.
    def node_gap(r):
        return max(float(np.max(np.abs(r["R"] - ref["R"][:, None]))),
                   float(np.max(np.abs(r["Z"] - ref["Z"][None, :]))))

    entries = []
    for n in (int(x) for x in args.geq.split(",") if x):
        if (n - 1) % (COARSE - 1):
            raise SystemExit(f"geq grid {n} does not contain the {COARSE} grid")
        for rtol in (float(x) for x in args.geq_rtol.split(",")):
            for t in threads:
                for solver in ("geq",) + (("mirrorgs",) if args.mirrorgs else ()):
                    entries.append((solver, dict(n=n, rtol=rtol, threads=t)))
    meq_arm = ("meq" + (f"-{args.meq_device}" if args.meq_device else "")
               + ("-single" if os.path.dirname(os.path.dirname(
                   install_binary(args.meq_build, "meq"))).endswith("single") else ""))
    meq_threads = [1] if args.meq_device else threads
    arms = [(meq_arm if f == "binary" else meq_arm + "-py", f) for f in fronts]
    for level in (int(x) for x in args.levels.split(",")):
        for order in (int(x) for x in args.orders.split(",")):
            for name, front in arms:
                if ( ( level, order ) == ( 2, 4 ) and args.plasma_size == 0.1
                     and name in ( "meq", "meq-py" ) ):
                    continue
                for t in meq_threads:
                    entries.append((name, dict(level=level, order=order, threads=t,
                                               plasma_size=args.plasma_size)))
    for k, target in sized:
        for t in meq_threads:
            entries.append(("meq-sized", dict(target=target, order=k, threads=t)))
    # INTERLEAVED: alternate the arms, cheap to expensive within each; two MEQ
    # fronts on one rung run back to back, then geq's next.
    geq_list = [e for e in entries if e[0] in GEQ_ARMS]
    meq_list = [e for e in entries if e[0] not in GEQ_ARMS]
    order = []
    while geq_list or meq_list:
        for _ in fronts:
            if meq_list:
                order.append(meq_list.pop(0))
        if geq_list:
            order.append(geq_list.pop(0))

    slow = set()
    for repeat in range(args.repeats):
        for arm, cfg in order:
            key = json.dumps([arm, cfg], sort_keys=True)
            if repeat >= args.repeats_slow and key in slow:
                continue
            for take in range(args.retakes + 1):
                if not wait_for_idle(args.idle, args.patience):
                    print("  (the machine never went idle; running anyway, and saying so)")
                load = busy_cores()
                busy0, own0 = cpu_seconds()
                began = time.perf_counter()
                if arm in GEQ_ARMS:
                    tag = f"{arm}-{cfg['n']}-{cfg['rtol']:g}-t{cfg['threads']}-r{repeat}"
                    r = run_geq(case, os.path.join(out, tag), cfg["n"], cfg["rtol"],
                                cfg["threads"], tag, arm)
                elif arm == "meq-sized":
                    tag = f"{arm}-k{cfg['order']}-{cfg['target']:g}-t{cfg['threads']}-r{repeat}"
                    path, mesh_seconds = sized_mesh[cfg["order"], cfg["target"]]
                    r = run_meq(case, os.path.join(out, tag), path, 0, cfg["order"], cfg["threads"], tag,
                                build=args.meq_build, device=args.meq_device, target=cfg["target"])
                else:
                    tag = (f"{arm}-ps{cfg['plasma_size']:g}-L{cfg['level']}-k{cfg['order']}"
                           f"-t{cfg['threads']}-r{repeat}")
                    r = run_meq(case, os.path.join(out, tag), ladder, cfg["level"], cfg["order"],
                                cfg["threads"], tag, cfg["plasma_size"],
                                args.meq_build, args.meq_device,
                                "python" if arm.endswith("-py") else "binary")
                busy1, own1 = cpu_seconds()
                others = max(0.0, busy1 - busy0 - (own1 - own0))/(time.perf_counter() - began)
                if others <= args.idle:
                    break
                print(f"  ({tag} overlapped another job, {others:.1f} cores)", flush=True)
            row = dict(arm=arm, repeat=repeat, load=load, others=others, **cfg)
            if arm not in GEQ_ARMS:
                row["front"] = "python" if arm.endswith("-py") else "binary"
            if arm == "meq-sized":
                row["mesh_seconds"] = mesh_seconds
            if r["ok"] and arm in GEQ_ARMS and node_gap(r) > 1e-12:
                raise SystemExit(f"geq's {cfg['n']}^2 nodes are not MEQ's grid:"
                                 f" {node_gap(r):.2e} m")
            if r["ok"]:
                row.update(seconds=r["seconds"], solve=r["solve"],
                           iterations=r["iterations"], unknowns=r["unknowns"])
                row["max"], row["rms"] = error(r["psi"], reference)
                if arm not in GEQ_ARMS:
                    row.update(elements=r["elements"], setup=r["setup"], output=r["output"])
                    if r["script_solve"] is not None:
                        row["script_solve"] = r["script_solve"]
                else:
                    row["relchange"] = r["relchange"]
                if r["seconds"] > 120.0:
                    slow.add(key)
            else:
                row.update(failed=r["why"])
            record["runs"].append(row)
            with open(os.path.join(out, "race.json"), "w") as handle:
                json.dump(record, handle, indent=1)
            label = (f"{arm} {cfg['n']:4d}^2 rtol {cfg['rtol']:.0e}" if arm in GEQ_ARMS
                     else f"{arm} {cfg['target']:g} k={cfg['order']}" if arm == "meq-sized"
                     else f"{arm} ps{cfg['plasma_size']:g} L{cfg['level']} k={cfg['order']}")
            print(f"  [{repeat}] {label:24s} t={cfg['threads']:2d}  "
                  + (f"{row['seconds']:8.2f} s ({'script ' if 'script_solve' in row else ''}"
                     f"solve {row['solve']:8.2f})  "
                     f"max {row['max']:.3e}  rms {row['rms']:.3e}  busy {load:.2f}"
                     if r["ok"] else "FAILED " + r["why"][-120:]), flush=True)

    summarise(record, out)


def summarise(record, out):
    """Medians per configuration, then the two races."""
    groups = {}
    for row in record["runs"]:
        if "seconds" not in row:
            continue
        key = ((row["arm"], row["n"], row["rtol"], row["threads"]) if row["arm"] in GEQ_ARMS
               else (row["arm"], row["target"], row["order"], row["threads"]) if row["arm"] == "meq-sized"
               else (row["arm"], row["level"], row["order"], row["threads"]))
        groups.setdefault(key, []).append(row)
    table = []
    for key, rows in sorted(groups.items(), key=lambda kv: str(kv[0])):
        first = rows[0]
        table.append(dict(key=key, arm=key[0], threads=key[3], takes=len(rows),
                          seconds=statistics.median(r["seconds"] for r in rows),
                          solve=statistics.median(r["solve"] for r in rows),
                          script_solve=(statistics.median(r["script_solve"] for r in rows)
                                        if "script_solve" in first else None),
                          max=first["max"], rms=first["rms"],
                          unknowns=first["unknowns"], elements=first.get("elements"),
                          ps=first.get("plasma_size", float("nan"))))
    def cell(t):
        if t is None:
            return "not reached", "-"
        k = t["key"]
        res = (f"{k[1]}^2 rtol {k[2]:.0e}" if t["arm"] in GEQ_ARMS
               else f"Target {k[1]:g} k={k[2]}" if t["arm"] == "meq-sized"
               else f"ps {t['ps']:g} L{k[1]} k={k[2]}")
        return res, f"{t['seconds']:.2f}"

    lines = [f"# MEQ against geq on the rotating mirror, case {record['case']}", "",
             "```", json.dumps(record["provenance"], indent=1), "```", "",
             "| arm | resolution | threads | takes | wall s | solve s | script solve s | unknowns | max err | rms err |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for t in table:
        k = t["key"]
        res = (f"{k[1]}^2, rtol {k[2]:.0e}" if t["arm"] in GEQ_ARMS
               else f"Target {k[1]:g}, k = {k[2]}, {t['elements']} elements" if t["arm"] == "meq-sized"
               else f"ps {t['ps']:g}, L{k[1]}, k = {k[2]}")
        lines.append(f"| {t['arm']} | {res} | {t['threads']} | {t['takes']} | "
                     f"{t['seconds']:.2f} | {t['solve']:.2f} | "
                     + ("-" if t["script_solve"] is None else f"{t['script_solve']:.2f}")
                     + f" | {t['unknowns']} | "
                     f"{t['max']:.2e} | {t['rms']:.2e} |")
    if any(t["arm"] == "mirrorgs" for t in table):
        lines += ["", "mirrorgs: " + BOUNDARY_NOTE + " It is not entered in the matched "
                  "or time-to-accuracy tables, which compare geq with MEQ."]
    made = {(r["order"], r["target"]): r["mesh_seconds"] for r in record["runs"] if r["arm"] == "meq-sized"}
    if made:
        lines += ["", "The sized meshes, made before the clock starts: " + ", ".join(
            f"k = {k} Target {target:g} {s:.2f} s" for (k, target), s in sorted(made.items())) + "."]
    # WHAT THE REFERENCE RESOLVES: its own error is not known on these cases,
    # so its nearest rungs are read against it.
    rungs = {(t["key"][1], t["key"][2]): t["max"] for t in table
             if t["arm"] in ("meq", "meq-py") and t["ps"] == 0.1
             and (t["key"][1], t["key"][2]) in ((2, 3), (1, 4))}
    if rungs:
        lines += ["", "The reference, L2 k = 4, has no error bound of its own here: its "
                  "nearest rungs read " + ", ".join(
                      f"L{lv} k = {k} {e:.2e}" for (lv, k), e in sorted(rungs.items()))
                  + " max against it, and a target below those is not resolved."]
    for threads in sorted({t["threads"] for t in table}):
        lines += ["", f"## Matched unknowns, {threads} thread(s): each geq grid against the "
                  "MEQ run whose faces x ( k + 1 ) is nearest its n^2", "",
                  "| geq | unknowns | s | max err | MEQ | unknowns | s | max err |",
                  "|---|---|---|---|---|---|---|---|"]
        meqs = [t for t in table if t["arm"] not in GEQ_ARMS and t["threads"] == threads]
        for g in (t for t in table if t["arm"] == "geq" and t["threads"] == threads):
            if not meqs:
                break
            m = min(meqs, key=lambda t: abs(np.log(t["unknowns"]/g["unknowns"])))  # noqa
            lines.append(f"| {g['key'][1]}^2 rtol {g['key'][2]:.0e} | {g['unknowns']} | "
                         f"{g['seconds']:.2f} | {g['max']:.2e} | {m['arm']} {cell(m)[0]} | "
                         f"{m['unknowns']} | {m['seconds']:.2f} | {m['max']:.2e} |")
    # ONE TABLE PER MEQ ARM AND THREAD COUNT, against geq at the same count.
    # A device arm runs at one host thread, and geq has no device path.
    for arm in sorted({t["arm"] for t in table} - set(GEQ_ARMS)):
        for threads in sorted({t["threads"] for t in table if t["arm"] == arm}):
            lines += ["", f"## Time to accuracy, {arm} at {threads} thread(s) against "
                      f"geq at {threads}: the cheapest run reaching each max-error target",
                      "", "| target | geq | s | MEQ | s | ratio geq/MEQ |",
                      "|---|---|---|---|---|---|"]
            for target in TARGETS:
                best = {}
                for side in ("geq", arm):
                    hits = [t for t in table if t["arm"] == side and t["threads"] == threads
                            and t["max"] <= target]
                    best[side] = min(hits, key=lambda t: t["seconds"]) if hits else None
                g, m = cell(best["geq"]), cell(best[arm])
                ratio = (f"{best['geq']['seconds']/best[arm]['seconds']:.1f}"
                         if best["geq"] and best[arm] else "-")
                lines.append(f"| {target:.0e} | {g[0]} | {g[1]} | {m[0]} | {m[1]} | {ratio} |")
    with open(os.path.join(out, "race.md"), "w") as handle:
        handle.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
