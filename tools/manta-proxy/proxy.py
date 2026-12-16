"""A COUPLED MaNTA RUN'S TIMING PROXY (MEASUREMENTS.md M-661): MaNTA's GF1
(tests/data/mirror-manta-gf1.toml, PlasmaSize from PLASMA_SIZE or the
fixture's 0.05, MEQ at the adapter's k = 3) through meq.manta at MaNTA's
shape of a GF1 run -- 24 cells, transport k = 3 (25 faces + 96 nodes = 121
lines), 65 nodes a line -- with MaNTA's initial state
(manta-gf1-initial.dat, 8 cells at k = 3) read on the 24 cells' nodes
through its cellwise cubic.

The sequence:
  1. the first Solve: the continuation from the configuration's tables;
  2. WARM: 10 Solves, each warm from the last, between states 1 % apart
     along a smooth direction (contents, energies and L each shaped by a
     tenth-amplitude sine or cosine), as the warm coupled path moves;
  3. COLD-PATH STEP: one Solve warm from the last at 0.1 % further, a
     pseudo-transient step at MaNTA's dt cap.
ACCURACY_TARGET sets [accuracy] Target in a copy of the configuration (and
ACCURACY_EXTRA, "Key = value;...", further [accuracy] keys beside it;
OUTPUT_EXTRA the same for [output]);
PROXY_CELLS MaNTA's cells (24 by default, 25 faces); PROXY_MEQ_K MEQ's degree
(the adapter's 3 by default); PROXY_SCAN_THREADS "1,2,4,8" one warm Solve at
each OpenMP count in place of the warm sequence; PROXY_WARM how many
warm Solves (10 by default; fewer drops the cold-path step); PROXY_BARRIER a
path prefix that PROXY_BARRIER_PARTIES proxies (2 by default) share, each
waiting at it for the others before every warm Solve, so that two arms of a
timing comparison run their warm Solves at the same load.
PROXY_TABLE_EXTRA "Key=value;..." further integer keys of [MEQEquilibrium]
(ContentMomentOrder, MirrorNodeCount, ...); REQUEST=smooth asks for
split.py's smooth stand-in of the initial state in place of its 8-cell
cubic (MEASUREMENTS.md M-695).
Each Solve's wall time and Newton steps (PROXY lines, and proxy.json), what
it delivers (delivered.npz: the slots and the delivered contents, angular
momentum and temperatures, by Solve, the lines' x and the content moments
asked for; compare.py differences two runs), and
the session's profile (Session.write(), the last resolve's legs) after the
first Solve, after the first warm one and at the end.

Run with the module and the driver of one build, as the Python suites are:

    PYTHONPATH=<build>/python:source/tests/python MEQ_SOURCE_DIR=source \
    MEQ_DRIVER_PATH=<build>/meq MEQ_RUN_PATH=<build>/meq-run \
    MKL_NUM_THREADS=1 OMP_NUM_THREADS=8 python3 source/tools/manta-proxy/proxy.py [WORKDIR]

WORKDIR defaults to runs/manta-proxy (tools/meqpaths.py). About 40 minutes
at OMP 8 on main at fe9ba7c."""
import meq
import json
import os
import pathlib
import shutil
import sys
import time

import numpy
from meq import manta as adapter

sys.path.insert(0, os.environ["MEQ_SOURCE_DIR"] + "/tests/python")
from harness import FIXTURES, run_binary  # noqa: E402

sys.path.insert(0, os.path.join(os.environ["MEQ_SOURCE_DIR"], "tools"))
import meqpaths  # noqa: E402

work = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else meqpaths.runs("manta-proxy")).resolve()
work.mkdir(parents=True, exist_ok=True)
CELLS, K = int(os.environ.get("PROXY_CELLS", "24")), 3
WARM = int(os.environ.get("PROXY_WARM", "10"))
size = os.environ.get("PLASMA_SIZE")
target = os.environ.get("ACCURACY_TARGET")
config = FIXTURES / "mirror-manta-gf1.toml"
output_extra = os.environ.get("OUTPUT_EXTRA")
solver_extra = os.environ.get("SOLVER_EXTRA")
if size or target or output_extra or solver_extra:
    text = config.read_text()
    if size:
        assert text.count("PlasmaSize = 0.05") == 1
        text = text.replace("PlasmaSize = 0.05", f"PlasmaSize = {float(size)}")
    if target:
        assert "[accuracy]" not in text
        text += f"\n[accuracy]\nTarget = {float(target)}\n"
        # ACCURACY_EXTRA: further [accuracy] keys, ";"-separated, beside it.
        for key in filter(None, os.environ.get("ACCURACY_EXTRA", "").split(";")):
            text += key.strip() + "\n"
    if output_extra:
        # OUTPUT_EXTRA: "Key = value;...", keys added at the top of [output].
        assert text.count("\n[output]\n") == 1
        text = text.replace("\n[output]\n", "\n[output]\n" + "".join(k.strip() + "\n" for k in output_extra.split(";")
                                                                  if k.strip()))
    if solver_extra:
        # SOLVER_EXTRA: "Key = value;...", keys added at the top of [solver].
        assert text.count("\n[solver]\n") == 1
        text = text.replace("\n[solver]\n", "\n[solver]\n" + "".join(k.strip() + "\n" for k in solver_extra.split(";")
                                                                  if k.strip()))
    text = text.replace('"../../tools/', f'"{FIXTURES}/../../tools/')
    config = work / "gf1.toml"
    config.write_text(text)
table = {"Config": str(config), "Ions": ["deuterium"], "Electron": "electron", "Charges": {"deuterium": 1.0},
         "Contents": {"deuterium": 0}, "IonEnergy": 2, "ElectronEnergy": 3, "AngularMomentum": 1,
         "ContentScale": 4.2540824288100614e+19, "EnergyScale": 6815.791466549448,
         "MomentumScale": 0.0062272628562176245, "MirrorNodeCount": 65}
for item in filter(None, os.environ.get("PROXY_TABLE_EXTRA", "").split(";")):
    key, value = item.split("=")
    table[key.strip()] = int(value)
if os.environ.get("PROXY_MEQ_K"):
    # PROXY_MEQ_K: MEQ's own degree (the adapter's PolynomialDegree), 3 by default.
    table["PolynomialDegree"] = int(os.environ["PROXY_MEQ_K"])
mesh = work / "mesh"
mesh.mkdir(exist_ok=True)
if not any(p.suffix == ".msh" for p in mesh.iterdir()):
    assert run_binary(config, mesh, wrapper=True) == 0
here = work / "run"
here.mkdir(exist_ok=True)
for one in mesh.iterdir():
    if one.suffix in (".msh", ".meq-mesh"):
        shutil.copy(one, here / one.name)
os.chdir(here)

# MaNTA's state on 24 cells: the 8-cell initial state's cellwise cubic at
# the 24 cells' Chebyshev nodes; the weights MaNTA's interpolatory rule.
rows = numpy.loadtxt(FIXTURES / "manta-gf1-initial.dat")
coarse = numpy.linspace(0.0, 1.0, 9)
x8, v8 = rows[:, 0].reshape(8, K + 1), rows[:, 2:].reshape(8, K + 1, -1)
faces = numpy.linspace(0.0, 1.0, CELLS + 1)
points = adapter.star_points(faces, K - 1)


def lagrange(nodes, t):
    out = numpy.ones((t.size, nodes.size))
    for i in range(nodes.size):
        for j in range(nodes.size):
            if i != j:
                out[:, i] *= (t - nodes[j]) / (nodes[i] - nodes[j])
    return out


cell = numpy.clip(numpy.searchsorted(coarse, points, side="right") - 1, 0, 7)
variables = numpy.zeros((points.size, v8.shape[2]))
for c in range(8):
    on = cell == c
    variables[on] = lagrange(x8[c], points[on]) @ v8[c]
if os.environ.get("REQUEST") == "smooth":
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import split  # noqa: E402
    variables = numpy.column_stack([split.smooth(points, j) for j in range(v8.shape[2])])
g, gw = numpy.polynomial.legendre.leggauss(K + 2)
g, gw = 0.5 * (g + 1.0), 0.5 * gw
t = (points[:K + 1] - faces[0]) / (faces[1] - faces[0])
weights = numpy.tile((faces[1] - faces[0]) * (gw @ lagrange(t, g)), CELLS)

shape = numpy.column_stack([0.1 * numpy.sin(3.0 * points), 0.1 * numpy.sin(2.0 * points),
                            0.1 * numpy.cos(2.5 * points), 0.1 * numpy.cos(3.5 * points)])
at = lambda s: {"Variable": variables * (1.0 + s * shape * 10.0), "Scalars": numpy.zeros(0)}  # noqa: E731

_from_dict = meq.Session.from_dict
meq.Session.from_dict = lambda *a, **k: _from_dict(*a, **{**k, "profile": True})
coupling = adapter.coupling_from({"configuration": {"PolynomialDegree": K}, "MEQEquilibrium": table}, faces,
                                 mesh_ready=True)
record = []
delivered = {"slot_names": numpy.array(coupling.slot_names())}


def solve(label, s, warm):
    t0 = time.perf_counter()
    answer = coupling.solve(at(s), points, weights, warm)
    wall = time.perf_counter() - t0
    n = answer.snapshot.newton_iterations
    record.append({"label": label, "s": s, "wall": wall, "newton": n, "stages": list(map(str, coupling.stages))
                   if label == "first" else None})
    # What MEQ hands back, kept for a comparison between runs (compare.py):
    # the slots on the physics lines, and the delivered contents, angular
    # momentum and temperatures.
    snap = answer.snapshot
    delivered[f"{label}/slots"] = numpy.asarray(answer.slots)
    for name, values in snap.delivered_contents.items():
        delivered[f"{label}/content/{name}"] = numpy.asarray(values)
    for name, values in snap.delivered_temperatures.items():
        delivered[f"{label}/temperature/{name}"] = numpy.asarray(values)
    delivered[f"{label}/angular_momentum"] = numpy.asarray(snap.delivered_angular_momentum)
    # The lines' x and the moments asked for, so that the delivered contents
    # can be read as rows (MaNTA's int l_j N dx) beside them.
    delivered["lines_x"] = numpy.asarray(coupling.lines_x)
    delivered["knots"] = numpy.asarray(coupling.knots)
    contents = coupling.contents_at(numpy.asarray(at(s)["Variable"], dtype=float))
    for name in coupling.ions:
        delivered[f"{label}/asked/{name}"] = coupling.moments(contents[name], points, weights)
    numpy.savez(work / "delivered.npz", **delivered)
    # The first Solve's continuation counts every stage it converged
    # (continue_to()'s stages); the snapshot's count is the last stage's
    # alone. A refused stage's steps are not reported, and not counted.
    if label == "first":
        n = sum(steps for _, steps in coupling.stages if isinstance(steps, int))
        # The band's counts the session froze at its first state.
        decided = snap.decisions()
        print(f"PROXY band nodes: {decided['band_psi_nodes']} in psi, {decided['band_sigma_nodes']} in sigma, "
              f"{decided['band_sigma_domains']} sigma domains; {decided['nodes']} nodes a line", flush=True)
    record[-1]["newton"] = n
    print(f"PROXY {label} s = {s:.4f}: {wall:.1f} s, {n} Newton steps"
          + (" in the stages that converged" if label == "first" else "")
          + (f", {wall / n:.2f} s a step" if n else "") + (f"; stages {coupling.stages}" if label == "first" else ""),
          flush=True)
    return answer


answer = solve("first", 0.0, None)
# write() reports the last resolve's legs: the first Solve's here, the first
# warm one's below, the cold-path step's at the end.
print("PROXY profile after the first Solve", flush=True)
coupling.session.write()
scan = [int(t) for t in os.environ.get("PROXY_SCAN_THREADS", "").split(",") if t.strip()]
if scan:
    # PROXY_SCAN_THREADS = "1,2,4,8": after the first Solve (at the process's
    # OpenMP count), one warm Solve at each count, each warm from the last and
    # 1 % further, each followed by its legs (Session.write()): the warm
    # step's thread scaling. No other warm Solve and no cold-path step.
    import ctypes
    gomp = ctypes.CDLL("libgomp.so.1")
    for j, threads in enumerate(scan, start=1):
        gomp.omp_set_num_threads(threads)
        answer = solve(f"warm {j} at {threads} threads", 0.01 * j, answer)
        print(f"PROXY profile at {threads} threads", flush=True)
        coupling.session.write()
    (work / "proxy.json").write_text(json.dumps(record, indent=1))
    sys.exit(0)
BARRIER = os.environ.get("PROXY_BARRIER", "")
PARTIES = int(os.environ.get("PROXY_BARRIER_PARTIES", "2"))


def barrier(tag):
    # Each party leaves a file <prefix>.<tag>.<pid> and waits, bounded at an
    # hour, until PARTIES of them are there.
    if not BARRIER:
        return
    import glob, time
    pathlib.Path(f"{BARRIER}.{tag}.{os.getpid()}").touch()
    for _ in range(36000):
        if len(glob.glob(f"{BARRIER}.{tag}.*")) >= PARTIES:
            return
        time.sleep(0.1)
    print(f"PROXY barrier {tag}: the other parties never came", flush=True)


for j in range(1, WARM + 1):
    barrier(f"warm{j}")
    answer = solve(f"warm {j}", 0.01 * j, answer)
    if j == 1:
        print("PROXY profile after warm 1", flush=True)
        coupling.session.write()
if WARM >= 10:
    answer = solve("cold-path step", 0.101, answer)
(work / "proxy.json").write_text(json.dumps(record, indent=1))
warm = [r for r in record if r["label"].startswith("warm")]
if not warm:
    sys.exit(0)
print(f"PROXY warm: {sum(r['wall'] for r in warm):.1f} s over {len(warm)} Solves, "
      f"{sum(r['newton'] for r in warm)} Newton steps, "
      f"{sum(r['wall'] for r in warm) / max(1, sum(r['newton'] for r in warm)):.2f} s a step", flush=True)
# A resolve's legs are written once (Run::write() refuses a second): warm 1's
# already were when it is the last.
if len(record) > 2:
    coupling.session.write()
