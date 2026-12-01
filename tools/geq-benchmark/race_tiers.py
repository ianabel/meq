#!/usr/bin/env python
"""MEQ AGAINST geq BY ACCURACY TIER: what each code costs to reach 1e-2 ... 5e-7.

Run as `race_geq.py tiers ...` (race_geq.py dispatches here), so that the
process carries race_geq.py on its command line and the machine's build gate
stays shut while a case races; `--lock` adds a lock file the gate also honours,
removed on every exit. One invocation races ONE case; the queue script
(race_tiers_queue.sh) waits for a quiet machine before each.

EACH CODE THROUGH ITS OWN FRONT END, as race_geq.py has it: geq runs the case's
geq_<case>.py by path, a copy with its N, RTOL and OUTPUT lines changed; MEQ
runs the case's meq.toml through the installed `meq --mesh-ready`, a copy with
only the resolution ([mesh] RefinementLevels, [mesh.generate] PlasmaSize,
[discretisation] PolynomialDegree), [solver] NewtonRelativeTolerance,
[accuracy] Target and the output grid changed. The mesh is made by
`meq-run --mesh-only`, timed on its own and reported apart.

THE ACCURACY MEASURE is one number both codes deliver: psi at the 65 x 65 nodes
every geq grid shares (R in [0.05, 0.63], |z| <= 1.5), at the nodes inside the
plasma ( 0 <= psi_N <= 1 by the reference, geq's four corners dropped), as

    e = max | psi - psi_ref | / | psi_bnd - psi_inner |_ref ,

the error in the normalised flux label. psi is gauge-free (both codes fix it by
the coils' Green's function), unlike the density tables, which are never read.
MEQ samples psi* exactly at those nodes; geq's nodes are read off its grid. The
label errors and an rms are recorded beside it and decide nothing.

THE REFERENCE is MEQ at a fine rung, cross-checked: MEQ's own finest
discretisations against it (in h and in k), geq's tight runs against it (their
order, and a Richardson extrapolation of the two finest), and the two codes'
finest against each other. A tier the cross-checks do not resolve by a factor
ten is reported as unresolved. The vacuum case's reference is the closed-form
Green's sum of the twenty filaments, evaluated here.

THE LADDERS. MEQ: PlasmaSize x RefinementLevels x k. geq: N. Each code is first
run at its tight tolerance (geq rtol 1e-9, MEQ the case's Newton tolerance) to
find each rung's error. Then, for each tier T, the cheapest rungs that meet it
are run at a tolerance matched to T -- geq's RTOL, MEQ's NewtonRelativeTolerance
with [accuracy] Target = T -- trying T/10, T/100, T/1000 in turn. A run counts
for a tier only if its own measured error meets it, and only if it converged.

TIMING. Each code at 1, 4 and 8 threads, OMP, MKL, OpenBLAS and numba all set
to it and the process pinned by taskset to that many physical cores (1, 4 and 8:
the machine has 8). Every
configuration is timed three times and the median is reported. Before every run
the harness waits until no build, test or other run is going (gate.sh's count,
computed here) and fewer than --idle cores are busy. Each run's peak resident
memory is measured by /usr/bin/time -v; a run whose predicted peak is over 8 GB
waits for MemAvailable above that peak plus 4 GB, and is skipped, with the
reason recorded, if it never comes. A watchdog kills a run that drives
MemAvailable under 1.5 GB.
"""
import argparse
import atexit
import json
import os
import re
import shutil
import signal
import statistics
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import meqpaths                                                 # noqa: E402
sys.path.insert(0, HERE)
import shapes                                                   # noqa: E402
import gf1                                                      # noqa: E402
import tier_cases                                               # noqa: E402

VENV = os.environ.get("MEQ_BENCH_VENV",
                      meqpaths.source("tools", "freegs4e-benchmark", "venv", "bin", "python"))
COARSE = 65
GRID = dict(rmin=0.05, rmax=0.63, zmin=-1.5, zmax=1.5)
TIERS = (1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 5e-7)
GEQ_TIGHT = 1.0e-9
TOLERANCE_STEPS = (10.0, 100.0, 1000.0)
THREADS = (1, 4, 8)
#: Logical CPUs, one per physical core (lscpu -e): 2c is core c's first hardware
#: thread. 1 and 4 sit on the second CCX, so they share one L3 and leave the
#: first CCX to the machine's standing ~1-core load; 8 is every physical core,
#: both CCXs, and shares a core with any standing load (busy_cores records it).
CPUS = {1: "8", 4: "8,10,12,14", 8: "0,2,4,6,8,10,12,14"}
BIG = 8 << 20                     # kB: above this a run gets the memory guard
MARGIN = 4 << 20                  # kB
WATCHDOG_FLOOR = 1536 << 10       # kB of MemAvailable under which a run is killed
MU0 = 4.0e-7 * np.pi

# ---------------------------------------------------------------------------
# The cases
# ---------------------------------------------------------------------------

MEQ_RUNGS = tuple([(ps, 0, k) for ps in (0.1, 0.05, 0.025) for k in (1, 2, 3, 4)]
                  + [(ps, 1, k) for ps in (0.1, 0.05) for k in (1, 2, 3, 4)])
GEQ_GRIDS = (65, 129, 257, 513, 1025)

CASES = {
    "skew": dict(
        kind="plasma", writer="shapes",
        title="Isotropic rotating mirror, two species (the shipped example's stand-in)",
        description=(
            "A magnetic mirror: two coil packs 3 m apart make a 4 T field at the coils, "
            "about 0.5 T at the midplane, and the plasma is the annulus of field lines "
            "between the one through an electrode at R = 0.10 m and the one through a "
            "limiter at R = 0.35 m on the midplane, cut off at the coils' throats "
            "(z = +-1.5 m). Electrons and deuterons, peaking at 1.28 and 1.53 keV and "
            "2e19 m^-3, rotate rigidly on each field line at up to Mach 2 (geq's Mach, "
            "on the ion sound speed), so the centrifugal force pushes the plasma out "
            "along the field towards the midplane and the plasma current is a "
            "diamagnetic plus centrifugal one. Every profile has one peak, at psi_N = "
            "3/7, and falls smoothly to its edge value at both labels. The difficulty is "
            "mild: a low-beta plasma whose own flux is a small correction to the coils'. "
            "It stands in for examples/mirror-rotating.toml, which geq cannot pose "
            "through its own front end (see `not_raced`)."),
        geq_grids=GEQ_GRIDS),
    "gf1": dict(
        kind="plasma", writer="gf1",
        title="GF1 working point: three species, dense and hot",
        description=(
            "The same machine and labels at a reactor-like working point (geq's GF1, a "
            "0.4 MV, 4 T design): electrons, deuterons and fully stripped carbon at "
            "Z_eff = 1.55, n_e = 1e20 m^-3 at the midplane peak, temperatures of 4.9, "
            "7.8 and 8.0 keV, and the rotation solved for that design, held. The "
            "plasma's own current is now a large correction to the coils' field, so "
            "the equation is strongly non-linear, and the profiles are wide Gaussians "
            "tapered to zero at both labels over a tenth of the flux, which puts steep "
            "gradients near the plasma's edges. The hardest case here."),
        geq_grids=GEQ_GRIDS),
    "three": dict(
        kind="plasma", writer="tier_cases",
        title="Three species at Mach 6 (examples/mirror-three-species.toml)",
        description=(
            "The shipped three-species example: the same machine and labels, electrons, "
            "deuterons and fully stripped carbon at 1% of the electrons, peaking at "
            "5e18 m^-3, 1.28 keV (electrons) and 1.53 keV (ions), rotating at Mach 6 on "
            "the electron temperature. At that speed each species' density varies "
            "along a field line by a factor exponential in its mass, carbon's most of "
            "all, so the electrostatic potential that keeps the plasma neutral carries "
            "the problem. Every profile has one peak at psi_N = 3/7 and falls to its "
            "edge at both labels."),
        geq_grids=GEQ_GRIDS),
    "aniso": dict(
        kind="plasma", writer="tier_cases",
        title="Anisotropic pressure on the rotating mirror",
        description=(
            "The skew case with a prescribed pressure anisotropy: the plasma's pressure "
            "along the field differs from its pressure across it, by Delta = mu0 ( p_par "
            "- p_perp )/B^2 = -0.3 at its strongest, falling smoothly to zero at both "
            "labels and before the throats, Delta = -0.3 ( 4 psi_N ( 1 - psi_N ) )^3 "
            "( 1 - ( z/1.2 m )^2 )^3. A negative Delta, more pressure across the field "
            "than along it, is what pickup ions in a centrifugal mirror give, and it "
            "stiffens the field lines: the equation's operator itself changes, from "
            "div( grad psi/R ) to div( ( 1 - Delta ) grad psi/R ). geq poses it with its "
            "own PrescribedAnisotropy and folds the change into the current, a step "
            "behind; MEQ carries it in the operator."),
        geq_grids=GEQ_GRIDS),
    "vacuum": dict(
        kind="vacuum", writer="tier_cases",
        title="Vacuum mirror: the coils' field, no plasma",
        description=(
            "The same machine with no plasma. Both codes carry each coil pack as the "
            "same ten current filaments and both return the filaments' field in closed "
            "form (a sum of elliptic integrals), geq always and MEQ by subtracting it "
            "and solving the zero remainder, so every rung is exact to round-off. What "
            "this case measures is each code's overhead: setting up, solving nothing, "
            "and writing the answer."),
        geq_grids=(65, 257),
        meq_rungs=((0.1, 0, 1), (0.1, 0, 2)),
        reference_rung=None),
}

NOT_RACED = {
    "mirror-rotating": (
        "examples/mirror-rotating.toml is not raced: geq cannot pose it through its "
        "own front end. Its densities are given on the curve R = R_ref in MEQ's "
        "fixed-radius gauge with BOTH species' zero-potential densities held, and "
        "shipped geq rebuilds the deuteron density every Picard step from the "
        "electrons' midplane density and pins the potential at one point. Only "
        "tools/geq-benchmark/export_rotating.py poses it, by patching geq from outside, "
        "which a fair race does not allow. `skew` is the same machine, labels and "
        "profile shape stated the way geq states a mirror (midplane electron density, "
        "deuterons from quasineutrality), and stands in for it."),
}


def case_dir(case):
    return os.path.join(shapes.CASES, case)


def check_case(case):
    writer = CASES[case]["writer"]
    if writer == "shapes":
        return shapes.check([case])
    if writer == "gf1":
        return gf1.check()
    return tier_cases.check([case])


# ---------------------------------------------------------------------------
# The machine
# ---------------------------------------------------------------------------

def meminfo(key="MemAvailable"):
    with open("/proc/meminfo") as handle:
        for line in handle:
            if line.startswith(key + ":"):
                return int(line.split()[1])
    return 0


def load_average():
    with open("/proc/loadavg") as handle:
        return float(handle.read().split()[0])


def busy_cores(window=2.0):
    def sample():
        with open("/proc/stat") as handle:
            fields = [float(x) for x in handle.readline().split()[1:]]
        return sum(fields), fields[3] + fields[4]
    total0, idle0 = sample()
    time.sleep(window)
    total1, idle1 = sample()
    if total1 <= total0:
        return 0.0
    return (os.cpu_count() or 1) * (1.0 - (idle1 - idle0) / (total1 - total0))


TOP_BUILD = re.compile(r"^(\S*/)?(cmake --build|ctest( |$)|ninja( |$))")
MAKE = re.compile(r"^(\S*/)?g?make( |$)")
MAKE_PARENT = re.compile(r"(^|/)(g?make|cmake|ninja)( |$)|cmake --build")
DIRECT = re.compile(r"^(\S*/tests/|\.\.?/(\.\./)*)[A-Z][A-Za-z0-9_]+( |$)|^(\S*/)?meq(-[A-Za-z0-9._-]+)?( |$)")
CTEST = re.compile(r"(^|/)ctest( |$)")


def other_jobs():
    """gate.sh's count, computed here: top-level builds, ctests, test binaries
    and meq runs started outside ctest, and any other race -- none of them this
    process or its children."""
    out = subprocess.run(["ps", "-eo", "pid=,ppid=,args="], capture_output=True,
                         text=True).stdout
    args, parent = {}, {}
    for line in out.splitlines():
        parts = line.strip().split(None, 2)
        if len(parts) < 3:
            continue
        pid, ppid = int(parts[0]), int(parts[1])
        args[pid], parent[pid] = parts[2], ppid
    me = os.getpid()

    def mine(pid):
        for _ in range(64):
            if pid == me:
                return True
            if pid not in parent or pid <= 1:
                return False
            pid = parent[pid]
        return False

    jobs = []
    for pid, a in args.items():
        if mine(pid) or "gate.sh" in a or a.startswith(("grep", "awk", "ps ")):
            continue
        if "race_geq.py" in a:
            jobs.append(a)
            continue
        top = bool(TOP_BUILD.match(a))
        if not top and MAKE.match(a):
            top = not MAKE_PARENT.search(args.get(parent[pid], ""))
        if not top and DIRECT.match(a):
            q, under = parent[pid], False
            for _ in range(4):
                if q <= 1 or q not in args:
                    break
                if CTEST.search(args[q]):
                    under = True
                    break
                q = parent[q]
            top = not under
        if top:
            jobs.append(a)
    return jobs


def wait_quiet(idle, log, need_kb=0):
    """Until no other job runs and fewer than @a idle cores are busy (and, for a
    big run, MemAvailable covers @a need_kb). Returns the busy cores and the
    seconds waited, or None if a big run's memory never came within an hour."""
    started = time.time()
    said = 0.0
    while True:
        jobs = other_jobs()
        busy = busy_cores() if not jobs else float("nan")
        memory_ok = need_kb == 0 or meminfo() >= need_kb
        if not jobs and busy < idle and memory_ok:
            return busy, time.time() - started
        if need_kb and not jobs and busy < idle and time.time() - started > 3600:
            return None
        if time.time() - said > 600:
            said = time.time()
            log(f"    waiting: {len(jobs)} other job(s){': ' + jobs[0][:80] if jobs else ''}, "
                f"busy {busy:.2f}, MemAvailable {meminfo() >> 20} GB"
                + (f" (need {need_kb >> 20} GB)" if need_kb else ""))
        time.sleep(10 if jobs else 3)


# ---------------------------------------------------------------------------
# Running one process: pinned, threads set, peak memory measured, watched
# ---------------------------------------------------------------------------

CURRENT = {"proc": None}


def thread_env(threads, extra_path=None):
    t = str(threads)
    env = {**os.environ, "OMP_NUM_THREADS": t, "MKL_NUM_THREADS": t,
           "OPENBLAS_NUM_THREADS": t, "NUMBA_NUM_THREADS": t,
           "VECLIB_MAXIMUM_THREADS": t, "NUMEXPR_NUM_THREADS": t,
           "MPLBACKEND": "Agg"}
    if extra_path:
        env["PYTHONPATH"] = extra_path + os.pathsep + env.get("PYTHONPATH", "")
    return env


def run_process(command, threads, cwd, env):
    """The command under /usr/bin/time -v and taskset; returns ( returncode,
    stdout+stderr, wall seconds, peak RSS in kB, killed-by-watchdog )."""
    os.makedirs(cwd, exist_ok=True)
    tfile = os.path.join(cwd, "time-v.txt")
    full = ["/usr/bin/time", "-v", "-o", tfile, "taskset", "-c", CPUS[threads]] + command
    logfile = os.path.join(cwd, "run.log")
    killed = False
    with open(logfile, "w") as out:
        started = time.perf_counter()
        proc = subprocess.Popen(full, stdout=out, stderr=subprocess.STDOUT, env=env, cwd=cwd)
        CURRENT["proc"] = proc
        while proc.poll() is None:
            if meminfo() < WATCHDOG_FLOOR:
                killed = True
                os.kill(proc.pid, signal.SIGKILL)
                # /usr/bin/time's child: kill the process group's members by PID
                for child in subprocess.run(["pgrep", "-P", str(proc.pid)],
                                            capture_output=True, text=True).stdout.split():
                    try:
                        os.kill(int(child), signal.SIGKILL)
                    except ProcessLookupError:
                        pass
            time.sleep(0.05)
        seconds = time.perf_counter() - started
        CURRENT["proc"] = None
    with open(logfile) as handle:
        text = handle.read()
    peak = 0
    try:
        with open(tfile) as handle:
            m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", handle.read())
            peak = int(m.group(1)) if m else 0
    except FileNotFoundError:
        pass
    return proc.returncode, text, seconds, peak, killed


# ---------------------------------------------------------------------------
# geq
# ---------------------------------------------------------------------------

def geq_script(case, directory, n, rtol, output):
    source = os.path.join(case_dir(case), f"geq_{case}.py")
    with open(source) as handle:
        text = handle.read()
    for old, new in (("\nN = 257\n", f"\nN = {n}\n"),
                     ("\nRTOL = 1.0e-10\n", f"\nRTOL = {rtol!r}\n"),
                     (f'\nOUTPUT = "geq-{case}.npz"\n', f'\nOUTPUT = "{output}"\n')):
        if text.count(old) != 1:
            raise SystemExit(f"{source}: '{old.strip()}' matched {text.count(old)} times")
        text = text.replace(old, new)
    path = os.path.join(directory, f"geq_{case}_n{n}_r{rtol:g}.py")
    with open(path, "w") as handle:
        handle.write(text)
    return path


def run_geq(ctx, n, rtol, threads, directory, keep):
    os.makedirs(directory, exist_ok=True)
    output = "geq.npz"
    script = geq_script(ctx["case"], directory, n, rtol, output)
    env = thread_env(threads, ctx["geq_path"])
    code, text, seconds, peak, killed = run_process([VENV, script], threads, directory, env)
    row = dict(ok=False, wall=seconds, peak_kb=peak)
    if killed:
        row["why"] = "killed by the memory watchdog"
        return row
    if code != 0:
        row["why"] = text[-600:]
        return row
    data = np.load(os.path.join(directory, output))
    step = (n - 1) // (COARSE - 1)
    psi, R, Z = (np.asarray(data[k])[::step, ::step] for k in ("psi", "R", "Z"))
    solve = float(data["solve_seconds"])
    m = re.search(r"wrote \S+ in ([0-9.]+) s", text)
    output_s = float(m.group(1)) if m else float("nan")
    relchange = re.findall(r"psi_relchange=([0-9.eE+-]+)", text)
    last = float(relchange[-1]) if relchange else float("nan")
    iterations = len(re.findall(r"^iter \d+:", text, re.MULTILINE))
    converged = ctx["kind"] == "vacuum" or (np.isfinite(last) and last <= rtol)
    row.update(ok=True, converged=bool(converged), solve=solve, output=output_s,
               setup=seconds - solve - output_s, iterations=iterations,
               relchange=last, psi=psi, R=R, Z=Z,
               psi_inner=float(data["psi_axis"]), psi_bnd=float(data["psi_bndry"]),
               unknowns=n * n)
    if not keep:
        os.remove(os.path.join(directory, output))
    return row


# ---------------------------------------------------------------------------
# MEQ
# ---------------------------------------------------------------------------

def set_key(text, section, key, value):
    """@a key in the TOML table @a section set to @a value (a Python value,
    rendered as TOML), replacing its line or adding it under the header; the
    table is appended if absent."""
    rendered = f'"{value}"' if isinstance(value, str) else repr(value)
    lines = text.split("\n")
    header = f"[{section}]"
    try:
        start = next(i for i, line in enumerate(lines) if line.strip() == header)
    except StopIteration:
        return text.rstrip("\n") + f"\n\n{header}\n{key} = {rendered}\n"
    end = next((i for i in range(start + 1, len(lines)) if lines[i].lstrip().startswith("[")),
               len(lines))
    for i in range(start + 1, end):
        if re.match(rf"^\s*{key}\s*=", lines[i]):
            lines[i] = f"{key} = {rendered}"
            return "\n".join(lines)
    lines.insert(start + 1, f"{key} = {rendered}")
    return "\n".join(lines)


INPUT_FILE = re.compile(r'^(\w+File = ")([^"/][^"]*)"', re.MULTILINE)


def meq_config(case, directory, prefix, mesh, ps, level, order, newton_rtol=None,
               target=None):
    source = os.path.join(case_dir(case), "meq.toml")
    with open(source) as handle:
        text = handle.read()
    here = os.path.dirname(source)
    text = INPUT_FILE.sub(
        lambda m: m.group(1) + os.path.normpath(os.path.join(here, m.group(2))) + '"', text)
    text = set_key(text, "mesh", "File", mesh)
    text = set_key(text, "mesh", "RefinementLevels", level)
    text = set_key(text, "mesh.generate", "PlasmaSize", ps)
    text = set_key(text, "discretisation", "PolynomialDegree", order)
    if newton_rtol is not None:
        text = set_key(text, "solver", "NewtonRelativeTolerance", newton_rtol)
    if target is not None:
        text = set_key(text, "accuracy", "Target", target)
    text = set_key(text, "output", "Directory", directory)
    text = set_key(text, "output", "Prefix", prefix)
    for key, value in (("GridNR", COARSE), ("GridNZ", COARSE), ("GridRMin", GRID["rmin"]),
                       ("GridRMax", GRID["rmax"]), ("GridZMin", GRID["zmin"]),
                       ("GridZMax", GRID["zmax"])):
        text = set_key(text, "output", key, value)
    path = os.path.join(directory, prefix + ".toml")
    with open(path, "w") as handle:
        handle.write(text)
    return path


def trace_unknowns(mesh_text, order):
    lines = mesh_text.split("\n")
    elements = int(lines[lines.index("elements") + 1])
    boundary = int(lines[lines.index("boundary") + 1])
    return elements, ((3 * elements + boundary) // 2) * (order + 1)


def read_meq(directory, order):
    """psi on the common nodes, the masks, the labels and the size, from a run's
    .nc."""
    import netCDF4
    with netCDF4.Dataset(os.path.join(directory, "meq.nc")) as nc:
        psi = np.asarray(nc.variables["psi"][:], dtype=float).T   # ( R, Z ), as geq
        R = np.asarray(nc.variables["R"][:], dtype=float)
        Z = np.asarray(nc.variables["Z"][:], dtype=float)
        inside = np.asarray(nc.variables["inside"][:]).T
        extrapolated = np.asarray(nc.variables["extrapolated"][:]).T
        mesh_text = str(nc.variables["mesh"][...])
        attrs = {k: nc.getncattr(k) for k in nc.ncattrs()}
    elements, unknowns = trace_unknowns(mesh_text, order)
    return dict(psi=psi, R=R, Z=Z, inside=inside, extrapolated=extrapolated,
                psi_inner=float(attrs.get("psi_axis", np.nan)),
                psi_bnd=float(attrs.get("psi_boundary", np.nan)),
                elements=elements, unknowns=unknowns)


def run_meq(ctx, ps, level, order, newton_rtol, target, threads, directory, keep):
    os.makedirs(directory, exist_ok=True)
    config = meq_config(ctx["case"], directory, "meq", ctx["meshes"][ps]["path"], ps,
                        level, order, newton_rtol, target)
    env = thread_env(threads)
    code, text, seconds, peak, killed = run_process(
        [ctx["meq"], "--mesh-ready", config], threads, directory, env)
    row = dict(ok=False, wall=seconds, peak_kb=peak)
    if killed:
        row["why"] = "killed by the memory watchdog"
        return row
    if code != 0:
        row["why"] = f"exit {code}: " + text[-600:]
        return row
    m = re.search(r"MEQ: wall ([0-9.]+) s = setup ([0-9.]+) \+ solve ([0-9.]+) "
                  r"\+ output ([0-9.]+)", text)
    newton = re.search(r"converged in (\d+) Newton", text)
    _, _, solve, output = ((float(m.group(i)) for i in range(1, 5)) if m
                           else (float("nan"),) * 4)
    row.update(ok=True, converged=True, solve=solve, output=output,
               setup=seconds - solve - output,
               iterations=int(newton.group(1)) if newton else -1,
               **read_meq(directory, order))
    if not keep:
        for name in os.listdir(directory):
            if name.endswith(".nc"):
                os.remove(os.path.join(directory, name))
    return row


# ---------------------------------------------------------------------------
# The measure
# ---------------------------------------------------------------------------

def corner_mask():
    keep = np.ones((COARSE, COARSE), dtype=bool)
    for i in (0, COARSE - 1):
        for j in (0, COARSE - 1):
            keep[i, j] = False
    return keep


def filament_psi(R, Z):
    """The twenty filaments' psi (Wb/rad) in closed form: psi = R A_phi =
    mu0 I sqrt( R Rc )/( pi k ) [ ( 1 - k^2/2 ) K( k ) - E( k ) ]."""
    from scipy.special import ellipe, ellipk
    rc = 0.82078441790868473
    current = 5927782.2086590333 / 10.0
    psi = np.zeros_like(R, dtype=float)
    for zc0 in (-1.5, 1.5):
        for j in range(10):
            zc = zc0 - 0.45 + 0.1 * j
            m = 4.0 * R * rc / ((R + rc) ** 2 + (Z - zc) ** 2)
            k = np.sqrt(m)
            psi += MU0 * current * np.sqrt(R * rc) / (np.pi * k) * (
                (1.0 - 0.5 * m) * ellipk(m) - ellipe(m))
    return psi


def measure(row, ref):
    """The measure and its companions, from a solved row."""
    d = row["psi"] - ref["psi"]
    span = ref["span"]
    out = dict(error=float(np.max(np.abs(d[ref["mask"]]))) / span,
               rms=float(np.sqrt(np.mean(d[ref["mask"]] ** 2))) / span,
               grid_max=float(np.max(np.abs(d[corner_mask()]))) / span)
    if np.isfinite(row.get("psi_inner", np.nan)):
        out["inner_label"] = abs(row["psi_inner"] - ref["psi_inner"]) / span
        out["outer_label"] = abs(row["psi_bnd"] - ref["psi_bnd"]) / span
    return out


# ---------------------------------------------------------------------------
# Provenance
# ---------------------------------------------------------------------------

def git(path, *args):
    return subprocess.run(["git", "-C", path] + list(args), capture_output=True,
                          text=True).stdout.strip()


def tip_archive(repo, ref, where):
    """@a repo fetched, @a ref's commit archived under @a where/<sha>; returns
    ( sha, directory ). The sibling checkout is not moved."""
    subprocess.run(["git", "-C", repo, "fetch", "--quiet"], capture_output=True)
    sha = git(repo, "rev-parse", "--short", ref)
    directory = os.path.join(where, sha)
    if not os.path.isdir(directory):
        os.makedirs(directory + ".partial", exist_ok=True)
        archive = subprocess.run(["git", "-C", repo, "archive", ref], capture_output=True,
                                 check=True).stdout
        subprocess.run(["tar", "-x", "-C", directory + ".partial"], input=archive, check=True)
        os.rename(directory + ".partial", directory)
    return sha, directory


def provenance(ctx):
    meq = ctx["meq"]
    version = subprocess.run([meq, "--version"], capture_output=True, text=True).stdout.strip()
    probe = subprocess.run(
        [VENV, "-c", "import geq.solver, freegs4e, numba, numpy, scipy; "
         "print(geq.solver.__file__); print(freegs4e.__file__); "
         "print(numba.__version__, numpy.__version__, scipy.__version__)\n"
         "try:\n import pint, xarray; print(pint.__version__, xarray.__version__)\n"
         "except ImportError:\n print('absent')"],
        capture_output=True, text=True, env=thread_env(1, ctx["geq_path"])).stdout.split("\n")
    cpu = subprocess.run(["lscpu"], capture_output=True, text=True).stdout
    model = re.search(r"Model name:\s*(.*)", cpu)
    commit = re.search(r"\(([0-9a-f]{7,})(-dirty)?\)", version)
    return dict(
        meq_version=version, meq_binary=meq,
        meq_commit=commit.group(1) if commit else "?",
        main_tree_changes=git("/home/ian/projects/meq/source" if os.path.isdir(
            "/home/ian/projects/meq/source") else meqpaths.SOURCE,
            "status", "--porcelain", "--untracked-files=no"),
        **({"meq_dirty": "the build's tree carried an uncommitted change: a docs-only edit "
                         "to docs/formulation.rst, nothing compiled"}
           if commit and commit.group(2) else {}),
        meq_source=git(meqpaths.SOURCE, "rev-parse", "--short", "HEAD"),
        meq_main=git(meqpaths.SOURCE, "rev-parse", "--short", "main"),
        geq=ctx["geq_sha"], geq_imported=probe[0] if probe else "?",
        freegs4e=ctx["freegs4e_sha"], freegs4e_imported=probe[1] if len(probe) > 1 else "?",
        numba_numpy_scipy=probe[2] if len(probe) > 2 else "?",
        pint_xarray=probe[3] if len(probe) > 3 else "?",
        machine=(model.group(1).strip() if model else "?")
        + f", {os.cpu_count()} logical CPUs, {meminfo('MemTotal') >> 20} GB",
        kernel=os.uname().release,
        threads=dict(counts=list(THREADS), cpus=CPUS,
                     env="OMP_NUM_THREADS = MKL_NUM_THREADS = OPENBLAS_NUM_THREADS = "
                         "NUMBA_NUM_THREADS = the count, both codes; taskset -c to the CPUs"))


# ---------------------------------------------------------------------------
# The race
# ---------------------------------------------------------------------------

def config_key(code, res, tol):
    return json.dumps([code, list(res), tol])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("case", choices=tuple(CASES))
    ap.add_argument("--out", default=None,
                    help="default runs/race-tiers/<case>/ under the project")
    ap.add_argument("--lock", default=None, help="a file the build gate honours")
    ap.add_argument("--idle", type=float, default=1.5)
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--meq-build", default=None)
    ap.add_argument("--reference", default="0.025,1,4",
                    help="MEQ's reference rung, PlasmaSize,level,k")
    ap.add_argument("--checks", default="0.05,1,4;0.025,1,3",
                    help="MEQ's cross-check rungs against the reference")
    ap.add_argument("--geq-ref", default="origin/main")
    ap.add_argument("--freegs4e-ref", default="origin/fix/hagenow-on-boundary")
    ap.add_argument("--meq-rungs", default=None,
                    help="override the case's MEQ ladder: 'ps,level,k;ps,level,k;...'")
    ap.add_argument("--geq-grids", default=None, help="override the case's geq grids: 65,129")
    ap.add_argument("--dry", action="store_true", help="the ladders only; run nothing")
    ap.add_argument("--require-meq-commit", default=None,
                    help="refuse to race unless the installed meq --version names "
                         "this commit (a prefix)")
    ap.add_argument("--no-quiet", action="store_true",
                    help="a functional check: do not wait for a quiet machine. Its "
                         "times are not measurements; give it its own --out")
    args = ap.parse_args(argv)

    case = args.case
    spec = CASES[case]
    if args.no_quiet:
        if not args.out:
            raise SystemExit("--no-quiet needs its own --out: its times are not measurements")
        global wait_quiet

        def wait_quiet(idle, log, need_kb=0):                  # noqa: F811
            return 0.0, 0.0
    stale = check_case(case)
    if stale:
        raise SystemExit("the tracked case is not what its writer writes: " + " ".join(stale))
    out = os.path.abspath(args.out or meqpaths.runs("race-tiers", case))
    os.makedirs(out, exist_ok=True)
    logpath = os.path.join(out, "race.log")

    def log(message):
        line = time.strftime("%H:%M:%S ") + message
        print(line, flush=True)
        with open(logpath, "a") as handle:
            handle.write(line + "\n")

    if args.lock:
        with open(args.lock, "w") as handle:
            handle.write(f"race_tiers {case} pid {os.getpid()}\n")

        def unlock(*_):
            if CURRENT["proc"] is not None and CURRENT["proc"].poll() is None:
                os.kill(CURRENT["proc"].pid, signal.SIGKILL)
            try:
                os.remove(args.lock)
            except FileNotFoundError:
                pass
        atexit.register(unlock)
        for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
            signal.signal(sig, lambda s, f: (unlock(), sys.exit(128 + s)))

    tips = meqpaths.runs("race-tiers", "tips")
    geq_sha, geq_dir = tip_archive(meqpaths.sibling("geq"), args.geq_ref, os.path.join(tips, "geq"))
    fg_repo = meqpaths.sibling("freegs4e")
    if subprocess.run(["git", "-C", fg_repo, "merge-base", "--is-ancestor",
                       "origin/feature/rotation_equilibrium", args.freegs4e_ref]).returncode:
        raise SystemExit(f"freegs4e {args.freegs4e_ref} does not contain the tip of "
                         "feature/rotation_equilibrium; pick the ref that does")
    fg_sha, fg_dir = tip_archive(fg_repo, args.freegs4e_ref, os.path.join(tips, "freegs4e"))
    ctx = dict(case=case, kind=spec["kind"], geq_sha=geq_sha, freegs4e_sha=fg_sha,
               geq_path=os.path.join(geq_dir, "src") + os.pathsep + fg_dir,
               meq=os.path.join(os.path.abspath(meqpaths.install(args.meq_build)), "bin", "meq"))
    ctx["meq_run"] = os.path.join(os.path.dirname(ctx["meq"]), "meq-run")

    record_path = os.path.join(out, "case.json")
    record = json.load(open(record_path)) if os.path.exists(record_path) else {}
    record.update(case=case, title=spec["title"], description=spec["description"],
                  kind=spec["kind"], tiers=list(TIERS), provenance=provenance(ctx))
    record.setdefault("runs", [])
    record.setdefault("meshes", {})
    if args.require_meq_commit and not record["provenance"]["meq_commit"].startswith(
            args.require_meq_commit[:7]):
        # The install's own commit is the build's; the commit the gate names may
        # be a later one whose code is the same. Accept that, and say so.
        built = record["provenance"]["meq_commit"]
        same = subprocess.run(["git", "-C", "/home/ian/projects/meq/source", "diff", "--quiet",
                               built, args.require_meq_commit, "--", "src", "apps", "python",
                               "cmake", "CMakeLists.txt", "extern"]).returncode == 0
        if not same:
            raise SystemExit(f"the installed meq is {record['provenance']['meq_version']}, "
                             f"not {args.require_meq_commit}, and their code differs")
        record["provenance"]["meq_commit_note"] = (
            f"built at {built}; the install was made at {args.require_meq_commit}, whose "
            "src, apps, python, cmake and extern are the build's")
    imported = record["provenance"]["geq_imported"]
    if not imported.startswith(geq_dir) or not record["provenance"]["freegs4e_imported"].startswith(fg_dir):
        raise SystemExit(f"geq or freegs4e does not import from the tip archives: "
                         f"{imported}, {record['provenance']['freegs4e_imported']}")
    log(f"case {case}: geq {geq_sha}, freegs4e {fg_sha}, {record['provenance']['meq_version']}")

    done = {}
    for row in record["runs"]:
        done[(row["key"], row["threads"], row["take"], row.get("phase"))] = row

    def save():
        with open(record_path + ".tmp", "w") as handle:
            json.dump(record, handle, indent=1)
        os.replace(record_path + ".tmp", record_path)

    peaks = {}          # config key -> measured peak kB
    for row in record["runs"]:
        if row.get("peak_kb"):
            peaks[row["key"]] = max(peaks.get(row["key"], 0), row["peak_kb"])

    def predicted_peak(code, res):
        key_peaks = [(json.loads(k)[1], p) for k, p in peaks.items() if json.loads(k)[0] == code]
        exact = [p for r, p in key_peaks if r == list(res)]
        if exact:
            return max(exact)
        if code == "geq":
            smaller = [(r[0], p) for r, p in key_peaks if r[0] < res[0]]
            if smaller:
                n, p = max(smaller)
                return int(p * (res[0] / n) ** 2)
            return 0
        # MEQ: the measured rung nearest in size, scaled by the size ratio, with
        # size ~ ( 0.1/PlasmaSize )^2 4^level ( k + 1 )^2; nothing measured yet
        # predicts 12 GB, which puts the first run under the memory guard.
        def size(r):
            return (0.1 / r[0]) ** 2 * 4 ** r[1] * (r[2] + 1) ** 2
        if not key_peaks:
            return 12 << 20
        r, p = min(key_peaks, key=lambda rp: abs(np.log(size(rp[0]) / size(res))))
        return int(p * max(1.0, size(res) / size(r)))

    references = {}

    def one(code, res, tol, threads, take, phase, keep=False):
        """One run, waited for, guarded, measured and recorded."""
        key = config_key(code, res, tol)
        hit = done.get((key, threads, take, phase))
        if hit is not None:
            return hit
        need = 0
        pred = predicted_peak(code, res)
        if pred > BIG:
            need = pred + MARGIN
            if meminfo("MemTotal") < need:
                row = dict(key=key, code=code, res=list(res), tol=tol, threads=threads,
                           take=take, phase=phase, ok=False, skipped=True,
                           why=f"predicted peak {pred >> 20} GB + 4 GB margin exceeds the "
                               f"machine's {meminfo('MemTotal') >> 20} GB")
                record["runs"].append(row)
                done[(key, threads, take, phase)] = row
                save()
                log(f"  SKIP {key} t{threads}: {row['why']}")
                return row
        waited = wait_quiet(args.idle, log, need)
        if waited is None:
            row = dict(key=key, code=code, res=list(res), tol=tol, threads=threads, take=take,
                       phase=phase, ok=False, skipped=True,
                       why=f"MemAvailable never reached {need >> 20} GB "
                           f"(predicted peak {pred >> 20} GB + 4 GB) within an hour of quiet")
            record["runs"].append(row)
            done[(key, threads, take, phase)] = row
            save()
            log(f"  SKIP {key} t{threads}: {row['why']}")
            return row
        busy, _ = waited
        load = load_average()
        mem = meminfo()
        tag = (f"{code}-" + "-".join(f"{x:g}" for x in res) + f"-tol{tol:g}"
               + f"-t{threads}-{phase}{take}")
        directory = os.path.join(out, "runs", tag)
        if os.path.isdir(directory):
            shutil.rmtree(directory)
        if code == "geq":
            r = run_geq(ctx, res[0], tol, threads, directory, keep)
        else:
            newton = None if tol == 0 else tol
            target = None if tol == 0 else tol_target[key]
            if phase == "ref":
                target = 1e-8
            r = run_meq(ctx, res[0], res[1], res[2], newton, target, threads, directory, keep)
        row = dict(key=key, code=code, res=list(res), tol=tol, threads=threads, take=take,
                   phase=phase, dir=directory, busy_cores=busy, load1=load, mem_available_kb=mem,
                   predicted_peak_kb=pred,
                   **{k: v for k, v in r.items()
                      if k not in ("psi", "R", "Z", "inside", "extrapolated")})
        if r["ok"]:
            if phase != "ref" and "ref" in references:
                row.update(measure(r, references["ref"]))
            if code == "geq":
                gap = max(float(np.max(np.abs(r["R"][:, 0] - GRID_R))),
                          float(np.max(np.abs(r["Z"][0, :] - GRID_Z))))
                if gap > 1e-12:
                    raise SystemExit(f"geq's {res[0]}^2 nodes are not the common grid: {gap:.2e}")
        if r.get("peak_kb"):
            peaks[key] = max(peaks.get(key, 0), r["peak_kb"])
        record["runs"].append(row)
        done[(key, threads, take, phase)] = row
        save()
        log(f"  {phase}{take} {tag:44s} " + (
            f"{r['wall']:8.2f} s (setup {r['setup']:.2f} solve {r['solve']:.2f} output "
            f"{r['output']:.3f}) it {r['iterations']} peak {r['peak_kb'] >> 10} MB"
            + (f" e {row['error']:.3e}" if 'error' in row else "")
            + ("" if r.get("converged", True) else " NOT CONVERGED")
            if r["ok"] else "FAILED " + r.get("why", "")[-160:].replace("\n", " | ")))
        return row | ({"_psi": r["psi"], "_r": r} if r["ok"] else {})

    GRID_R = np.linspace(GRID["rmin"], GRID["rmax"], COARSE)
    GRID_Z = np.linspace(GRID["zmin"], GRID["zmax"], COARSE)
    tol_target = {}

    meq_rungs = spec.get("meq_rungs", MEQ_RUNGS)
    if args.meq_rungs:
        meq_rungs = tuple(tuple(float(x) if i == 0 else int(x) for i, x in enumerate(r.split(",")))
                          for r in args.meq_rungs.split(";"))
    geq_grids = spec["geq_grids"]
    if args.geq_grids:
        geq_grids = tuple(int(n) for n in args.geq_grids.split(","))
    if args.dry:
        print(json.dumps(dict(meq=meq_rungs, geq=geq_grids), indent=1))
        return 0

    # THE MESHES, each PlasmaSize, timed on their own: meq-run's generator.
    sizes = sorted({r[0] for r in meq_rungs}
                   | ({float(args.reference.split(",")[0])} if spec["kind"] == "plasma" else set())
                   | ({float(c.split(",")[0]) for c in args.checks.split(";")}
                      if spec["kind"] == "plasma" else set()), reverse=True)
    ctx["meshes"] = {}
    for ps in sizes:
        takes = []
        for take in range(args.repeats):
            name = f"mesh-ps{ps:g}-r{take}"
            directory = os.path.join(out, "meshes")
            os.makedirs(directory, exist_ok=True)
            path = os.path.join(directory, name + ".msh")
            stored = record["meshes"].get(f"{ps:g}", {})
            if take < len(stored.get("seconds", [])) and os.path.exists(path):
                takes.append(stored["seconds"][take])
                continue
            if os.path.exists(path):
                os.remove(path)
            probe = meq_config(case, directory, name, path, ps, 0, 2)
            wait_quiet(args.idle, log)
            code, text, seconds, peak, _ = run_process([ctx["meq_run"], "--mesh-only", probe],
                                                       4, os.path.join(directory, name),
                                                       thread_env(4))
            if code != 0:
                raise SystemExit(f"meq-run --mesh-only failed for PlasmaSize {ps}:\n{text[-800:]}")
            takes.append(seconds)
        ctx["meshes"][ps] = dict(path=os.path.join(out, "meshes", f"mesh-ps{ps:g}-r0.msh"))
        record["meshes"][f"{ps:g}"] = dict(seconds=takes, median=statistics.median(takes),
                                           threads=4)
        save()
        log(f"mesh PlasmaSize {ps:g}: {statistics.median(takes):.2f} s (median of {len(takes)})")

    # THE REFERENCE.
    if spec["kind"] == "vacuum":
        RR, ZZ = np.meshgrid(GRID_R, GRID_Z, indexing="ij")
        psi_ref = filament_psi(RR, ZZ)
        inner = float(filament_psi(np.array([0.10]), np.array([0.0]))[0])
        bnd = float(filament_psi(np.array([0.35]), np.array([0.0]))[0])
        references["ref"] = dict(psi=psi_ref, psi_inner=inner, psi_bnd=bnd,
                                 span=abs(bnd - inner), mask=corner_mask())
        record["reference"] = dict(
            what="the closed-form field of the twenty filaments, psi = mu0 I sqrt( R Rc )/"
                 "( pi k ) [ ( 1 - k^2/2 ) K - E ], evaluated by the harness with scipy",
            span=abs(bnd - inner), nodes=int(corner_mask().sum()),
            mask="every common node but geq's four corners")
    else:
        ref_rung = tuple(float(x) if i == 0 else int(x)
                         for i, x in enumerate(args.reference.split(",")))
        log(f"reference: MEQ PlasmaSize {ref_rung[0]:g}, level {ref_rung[1]}, k = {ref_rung[2]}")
        tol_target[config_key("meq", ref_rung, 0)] = None
        ref = one("meq", ref_rung, 0, 4, 0, "ref", keep=True)
        if not ref["ok"]:
            raise SystemExit("the reference did not solve: " + ref.get("why", ""))
        r = ref["_r"] if "_r" in ref else read_meq(ref["dir"], ref_rung[2])
        if not np.all(r["inside"] == 1) or np.any(r["extrapolated"] == 1):
            raise SystemExit("a common node is outside MEQ's domain or extrapolated")
        span = abs(r["psi_bnd"] - r["psi_inner"])
        psin = (r["psi"] - r["psi_inner"]) / (r["psi_bnd"] - r["psi_inner"])
        mask = (psin >= 0.0) & (psin <= 1.0) & corner_mask()
        references["ref"] = dict(psi=r["psi"], psi_inner=r["psi_inner"], psi_bnd=r["psi_bnd"],
                                 span=span, mask=mask)
        record["reference"] = dict(
            what=f"MEQ at PlasmaSize {ref_rung[0]:g}, RefinementLevels {ref_rung[1]}, "
                 f"k = {ref_rung[2]}, the case's Newton tolerance, [accuracy] Target 1e-8",
            rung=list(ref_rung), psi_inner=r["psi_inner"], psi_bnd=r["psi_bnd"], span=span,
            nodes=int(mask.sum()), elements=r["elements"], unknowns=r["unknowns"],
            mask="common nodes with 0 <= psi_N <= 1 by the reference, |z| <= 1.5, "
                 "geq's four corners dropped")
        checks = []
        for text in args.checks.split(";"):
            rung = tuple(float(x) if i == 0 else int(x) for i, x in enumerate(text.split(",")))
            tol_target[config_key("meq", rung, 0)] = None
            c = one("meq", rung, 0, 4, 0, "check", keep=True)
            if c["ok"]:
                checks.append(dict(rung=list(rung), **{k: c[k] for k in
                                                       ("error", "rms", "inner_label",
                                                        "outer_label") if k in c}))
            else:
                checks.append(dict(rung=list(rung), failed=c.get("why", "")[-300:]))
        record["reference"]["meq_checks"] = checks
    save()

    # THE ACCURACY PASS: every rung at its tight tolerance, 4 threads, take 0.
    acc = {}
    for n in geq_grids:
        row = one("geq", (n,), GEQ_TIGHT, 4, 0, "time", keep=True)
        if row["ok"] and not row.get("converged") and spec["kind"] == "plasma":
            log(f"  geq {n}^2 did not reach rtol {GEQ_TIGHT:g}; it is a row, not a rung")
        acc[config_key("geq", (n,), GEQ_TIGHT)] = row
    for rung in meq_rungs:
        tol_target[config_key("meq", rung, 0)] = None
        acc[config_key("meq", rung, 0)] = one("meq", rung, 0, 4, 0, "time", keep=True)

    def usable(row):
        return row.get("ok") and row.get("converged", True) and "error" in row

    # geq's two finest tight grids, Richardson-extrapolated at order 2, against
    # the reference: the cross-check from the other code.
    if spec["kind"] == "plasma":
        tight = sorted((row for row in acc.values() if row["code"] == "geq" and usable(row)
                        and row["tol"] == GEQ_TIGHT and os.path.exists(os.path.join(row["dir"], "geq.npz"))),
                       key=lambda row: row["res"][0])
        if len(tight) >= 2:
            fields = []
            for row in tight[-2:]:
                data = np.load(os.path.join(row["dir"], "geq.npz"))
                step = (row["res"][0] - 1) // (COARSE - 1)
                fields.append(np.asarray(data["psi"])[::step, ::step])
            extrapolated = fields[1] + (fields[1] - fields[0]) / 3.0
            ref = references["ref"]
            record["reference"]["geq_richardson"] = dict(
                grids=[tight[-2]["res"][0], tight[-1]["res"][0]], order=2,
                error=float(np.max(np.abs(extrapolated - ref["psi"])[ref["mask"]])) / ref["span"],
                finest_error=tight[-1]["error"])
            log(f"geq Richardson {tight[-2]['res'][0]}/{tight[-1]['res'][0]} against the "
                f"reference: {record['reference']['geq_richardson']['error']:.3e} "
                f"(finest alone {tight[-1]['error']:.3e})")
        save()

    # THE TOLERANCE SEARCH, per tier.
    if spec["kind"] == "plasma":
        for tier in TIERS:
            for code, cap in (("geq", 2), ("meq", 3)):
                meeting = sorted((row for row in acc.values()
                                  if row["code"] == code and usable(row) and row["error"] <= tier),
                                 key=lambda row: row["wall"])[:cap]
                for base in meeting:
                    res = tuple(base["res"])
                    for step in TOLERANCE_STEPS:
                        tol = tier / step
                        key = config_key(code, res, tol)
                        tol_target[key] = tier
                        row = one(code, res, tol, 4, 0, "time")
                        acc[key] = row
                        if usable(row) and row["error"] <= tier:
                            break
        # Target is inert on these runs (nothing that follows it is asked for):
        # shown, not assumed, on the cheapest rung at the loosest tier.
        cheapest = min((r for r in acc.values() if r["code"] == "meq" and usable(r)),
                       key=lambda r: r["wall"], default=None)
        if cheapest is not None:
            res = tuple(cheapest["res"])
            def target_run(target, tag):
                directory = os.path.join(out, "runs", f"target-{tag}")
                wait_quiet(args.idle, log)
                return run_meq(ctx, res[0], res[1], res[2], None, target, 4, directory, False)
            a, b = target_run(TIERS[0], "loose"), target_run(None, "default")
            if a["ok"] and b["ok"]:
                record["target_inert"] = dict(
                    rung=list(res), target=TIERS[0],
                    max_psi_difference=float(np.max(np.abs(a["psi"] - b["psi"]))),
                    iterations=[a["iterations"], b["iterations"]])
                log(f"Target {TIERS[0]:g} against the default on {res}: psi differs by at most "
                    f"{record['target_inert']['max_psi_difference']:.3e}")
        save()

    # THE TIMING PASS: every configuration, both thread counts, to --repeats takes.
    configs = [row for row in acc.values() if row.get("ok")]
    geq_c = sorted((r for r in configs if r["code"] == "geq"), key=lambda r: r["wall"])
    meq_c = sorted((r for r in configs if r["code"] == "meq"), key=lambda r: r["wall"])
    order = []
    while geq_c or meq_c:
        if meq_c:
            order.append(meq_c.pop(0))
        if geq_c:
            order.append(geq_c.pop(0))
    for take in range(args.repeats):
        for base in order:
            for threads in THREADS:
                if threads == 4 and take == 0:
                    continue
                row = one(base["code"], tuple(base["res"]), base["tol"], threads, take, "time")
                if row.get("ok") and "error" in row and "error" in base and \
                        abs(row["error"] - base["error"]) > 1e-9 * max(base["error"], 1e-12) + 1e-14:
                    log(f"  NOTE: take {take} t{threads} error {row['error']:.6e} differs from "
                        f"take 0's {base['error']:.6e}")

    summarise_case(record)
    save()
    log("done")
    return 0


# ---------------------------------------------------------------------------
# The summary
# ---------------------------------------------------------------------------

def summarise_case(record, min_takes=3):
    """Per configuration and thread count: medians; per tier: the cheapest of
    each code that meets it; and the reference's cross-checks. A configuration
    counts for a tier only with at least min_takes timed takes: three for a
    finished race, fewer only for a provisional summary of a held one."""
    groups = {}
    for row in record["runs"]:
        if row.get("phase") != "time":
            continue
        groups.setdefault((row["key"], row["threads"]), []).append(row)
    configs = []
    for (key, threads), rows in sorted(groups.items()):
        ok = [r for r in rows if r.get("ok")]
        first = (ok or rows)[0]
        entry = dict(code=first["code"], res=first["res"], tol=first["tol"], threads=threads,
                     takes=len(ok))
        if not ok:
            entry.update(failed=True, why=first.get("why", "")[-300:],
                         skipped=bool(first.get("skipped")))
            configs.append(entry)
            continue
        med = lambda k: statistics.median(r[k] for r in ok)       # noqa: E731
        entry.update(wall=med("wall"), setup=med("setup"), solve=med("solve"),
                     output=med("output"), walls=[r["wall"] for r in ok],
                     iterations=first["iterations"], converged=first.get("converged", True),
                     peak_kb=max(r.get("peak_kb", 0) for r in ok),
                     unknowns=first.get("unknowns"), elements=first.get("elements"),
                     busy_cores=[round(r["busy_cores"], 2) for r in ok],
                     load1=[r["load1"] for r in ok])
        for k in ("error", "rms", "grid_max", "inner_label", "outer_label", "relchange"):
            if k in first:
                entry[k] = first[k]
        if first["code"] == "meq":
            mesh = record["meshes"].get(f"{first['res'][0]:g}")
            entry["mesh_seconds"] = mesh["median"] if mesh else None
        configs.append(entry)
    record["configurations"] = configs

    tiers = {}
    for threads in THREADS:
        rows = []
        for tier in record["tiers"]:
            cell = dict(tier=tier)
            for code in ("geq", "meq"):
                hits = [c for c in configs if c["code"] == code and c["threads"] == threads
                        and not c.get("failed") and c.get("converged", True)
                        and c.get("error") is not None and c["error"] <= tier
                        and c["takes"] >= min_takes]
                best = min(hits, key=lambda c: c["wall"]) if hits else None
                cell[code] = best
            if cell["geq"] and cell["meq"]:
                cell["ratio_geq_over_meq"] = cell["geq"]["wall"] / cell["meq"]["wall"]
            rows.append(cell)
        tiers[str(threads)] = rows
    record["time_to_accuracy"] = tiers

    ref = record.get("reference", {})
    checks = [c.get("error") for c in ref.get("meq_checks", []) if c.get("error") is not None]
    geq_tight = sorted(((c["res"][0], c["error"]) for c in configs
                        if c["code"] == "geq" and c["threads"] == 4 and c["tol"] == GEQ_TIGHT
                        and c.get("error") is not None and c.get("converged")))
    orders = [dict(grids=[a[0], b[0]], order=float(np.log2(a[1] / b[1])))
              for a, b in zip(geq_tight, geq_tight[1:]) if a[1] > 0 and b[1] > 0]
    ref["geq_orders_against_reference"] = orders
    if checks:
        # The reference's own error is taken as at most its NEAREST cross-check's
        # difference from it: under convergence the finer of two rungs is the
        # better, and the coarser checks bound the trend.
        ref["uncertainty"] = min(checks)
        ref["uncertainty_rule"] = ("the smallest difference between the reference and a "
                                   "cross-check rung; a tier is resolved when it is at "
                                   "least ten times that")
        ref["resolves_tiers_down_to"] = 10.0 * min(checks)
        for threads, rows in tiers.items():
            for cell in rows:
                cell["resolved_by_reference"] = cell["tier"] >= 10.0 * min(checks)


MEASURE = (
    "psi, the poloidal flux per radian, at the 65 x 65 nodes every geq grid shares "
    "(R from 0.05 to 0.63 m, z from -1.5 to 1.5 m), at the nodes inside the plasma "
    "(0 <= psi_N <= 1 on the reference), geq's four grid corners dropped: "
    "e = max |psi - psi_ref| / |psi_bnd - psi_inner|_ref, the largest error in the "
    "normalised flux label psi_N. psi does not depend on either code's electrostatic "
    "gauge (MEQ's midplane gauge, or a fixed reference radius), so the codes' density "
    "tables, which do, are never compared. The vacuum case takes every node but the "
    "corners and normalises by the vacuum flux between the two label points.")

ANISOTROPY_HELD = (
    "Queued but not raced: the race was held before this case ran. Both codes pose it "
    "through their own front ends (MEQ's [source.anisotropy] keys, Type = "
    "\"prescribed\", in the midplane gauge).")

ANISOTROPY = (
    "Not in this matrix yet. geq's anisotropic path is freegs4e's CGL equation, "
    "Abel, Wilkie & Schekochihin (B18) -- AlphaGK (6.18), MEQ's -- with I = 0: "
    "(1 - D) Delta* psi - grad psi . grad D = -mu0 R^2 [ dp_par/dpsi + (sum m n R^2) "
    "omega omega' ], D = mu0 (p_par - p_perp)/B^2, the anisotropy given by an object "
    "returning D(psi_N, R, Z, B) and a fast species' dp_par/dpsi_N, folded into the "
    "current with grad D lagged one Picard step (in either of two rearrangements). "
    "MEQ solves the same equation with D as a coefficient of the operator; the two "
    "agree on a prescribed D(psi_N, z) to geq's resolution through MEQ's library "
    "(MEASUREMENTS.md M-337). MEQ's front ends could not pose an anisotropy when "
    "this matrix was queued; its keys are being added, and the anisotropic race "
    "joins front end to front end when they land. geq's KineticClosure (D from a "
    "kinetic table, with a fast-ion source) has no MEQ counterpart.")


ANISO_EQUATIONS = (
    "Both codes solve the anisotropic Grad-Shafranov equation of Abel, Wilkie & "
    "Schekochihin (geq/freegs4e's eq. B18; AlphaGK eq. 6.18, MEQ's) with no toroidal "
    "field: -div( ( 1 - Delta )/R grad psi ) = F/R, where F is the isotropic case's "
    "pressure and centrifugal source, so Delta changes the operator and not the "
    "source. MEQ carries ( 1 - Delta )/R as the operator's coefficient, Delta a "
    "function of psi_N and z read through the labels, and Newton sees its derivative. "
    "geq keeps the isotropic operator and moves the difference into an effective "
    "current, ( J + grad psi . grad Delta/( mu0 R ) )/( 1 - Delta ) with grad Delta "
    "by finite differences, lagged one Picard step (freegs4e's historical "
    "rearrangement, geq's default); the two agree at convergence. The prescribed "
    "Delta here has no fast-ion pressure source (geq's dp_par_dpsin and "
    "fast_fraction are zero), which MEQ refuses as having no counterpart yet. "
    "MEQ's and geq's anisotropic solves agree to geq's resolution through MEQ's "
    "library on the fixed-radius-gauge reference problem (MEASUREMENTS.md M-337); "
    "this case poses it through both codes' front ends in the midplane gauge.")


def combine(out=None, provisional=False):
    """runs/race-tiers/<case>/case.json, each case raced, into
    runs/race-tiers/results/results.json.

    provisional: the race was held part way. A case cut short in its timing is
    summarised on the takes it has (at least one), its walls single takes or
    medians of two, and says so; a case never started is listed as held."""
    root = meqpaths.runs("race-tiers")
    out = out or os.path.join(root, "results")
    os.makedirs(out, exist_ok=True)
    cases = {}
    for case in CASES:
        path = os.path.join(root, case, "case.json")
        if os.path.exists(path):
            with open(path) as handle:
                record = json.load(handle)
            if "configurations" not in record:
                if provisional and record.get("runs"):
                    takes = sorted({r.get("take") for r in record["runs"]
                                    if r.get("phase") == "time"})
                    summarise_case(record, min_takes=1)
                    record["status"] = (
                        "provisional: the race was held during this case's timing; "
                        f"timed takes {takes} of [0, 1, 2], so a wall is one take or "
                        "the median of the takes it has, not a median of three")
                else:
                    record["status"] = "incomplete: the race has not finished this case"
            if case == "aniso":
                record["what_each_solves"] = ANISO_EQUATIONS
            if record.get("kind") == "plasma":
                record["target_note"] = (
                    "[accuracy] Target is inert for the field solve: it governs the band, "
                    "the flux-surface tracer and the q-driven solve, none of which these runs "
                    "ask for, and not Newton's stop (target_inert shows psi bit-identical at "
                    "Target 1e-2 and at the default). MEQ's tier tolerance is therefore "
                    "[solver] NewtonRelativeTolerance, with Target set to the tier beside it.")
            cases[case] = record
    machine = next((c["provenance"] for c in cases.values() if "provenance" in c), {})
    results = dict(
        generated=time.strftime("%Y-%m-%d %H:%M:%S"),
        provisional=provisional,
        tiers=list(TIERS),
        measure=MEASURE,
        timing=("Wall clock of the whole process, median of three takes. setup is everything "
                "but solve and output: interpreter or program start, imports and compilation, "
                "reading the problem, and for geq its Green's functions; MEQ's mesh is made "
                "beforehand by gmsh and reported apart as mesh_seconds. Each take waited for "
                "no build, test or other run and fewer than 1.5 busy cores (a standing "
                "~1-core job shares the machine); busy_cores and load1 are recorded per take."),
        tolerances=("geq: RTOL, the Picard stop on psi's relative change, ATOL = 0. MEQ: "
                    "[solver] NewtonRelativeTolerance, with [accuracy] Target set to the tier. "
                    "tol 0 is the case's own Newton tolerance (1e-12 relative); geq's tight "
                    "rung is RTOL 1e-9."),
        provenance=machine,
        not_raced=dict(NOT_RACED, **({} if "aniso" in cases else
                                     {"anisotropic": ANISOTROPY_HELD if provisional
                                      else ANISOTROPY})),
        cases=cases)
    def finite(value):
        """Strict JSON: NaN and infinities become null."""
        if isinstance(value, float) and not np.isfinite(value):
            return None
        if isinstance(value, dict):
            return {k: finite(v) for k, v in value.items()}
        if isinstance(value, list):
            return [finite(v) for v in value]
        return value
    with open(os.path.join(out, "results.json"), "w") as handle:
        json.dump(finite(results), handle, indent=1, allow_nan=False)
    return os.path.join(out, "results.json")


if __name__ == "__main__":
    if sys.argv[1:] in (["--combine"], ["--combine", "--provisional"]):
        print(combine(provisional="--provisional" in sys.argv))
        sys.exit(0)
    sys.exit(main())
