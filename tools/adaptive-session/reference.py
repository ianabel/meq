#!/usr/bin/env python3
"""ADAPTIVE-SESSION-PLAN.md AS-0: a reference that knows a mirror's label lines.

A mirror's F jumps across its label lines, psi_N = 0 and 1, and the served
slots there converge as h_K of the elements the lines cut (MEASUREMENTS.md
M-636), so no uniform rung resolves them (M-647).  This tool meshes GF1 graded
toward its label lines (tools/mesh/halfdisc.py `--label-lines`, MB-2's option
A) and solves it, so that slots.py can judge one graded run against another.

    reference.py tables                     the reduced-jump twin's tables
    reference.py lines --from RUN -o FILE   a run's label lines, as polylines
    reference.py run --case gf1-jump --degree 3 --plasma-size 0.0125 \\
                     --label-lines FILE --label-size 0.001

THE CASES.  Both are GF1 (tools/geq-benchmark/cases/gf1/meq.toml, three
species, midplane gauge) with its tables cut to psi_N in [0.08, 0.92] and
stretched to [0, 1] (tools/mirror-band/mb1.py), so F jumps at both labels:

    gf1-jump       MB-1's case
    gf1-jump-low   its twin, with each density and temperature table's value
                   AND slope at each label scaled by LAMBDA, the change
                   confined to within DELTA of the label in psi_N, so the
                   tables beyond are gf1-jump's to the bit.  The rotation
                   profile is unchanged: its value at the electrode is the
                   electrode's, not a transport boundary condition.

The twin stands in for MaNTA's lowered boundary conditions until MaNTA's own
state arrives.  A table f becomes, near the inner label,

    f( x ) - ( 1 - LAMBDA ) ( f( 0 ) + f'( 0 ) x ) phi( x / DELTA ),
    phi( t ) = ( 1 - t )^3 ( 1 + 3 t ),  t in [0, 1],

phi( 0 ) = 1, phi'( 0 ) = 0 and phi C2 to zero at t = 1, and the same at the
outer label.  Each species' n T and its slope at a label scale by LAMBDA^2.

Every run writes under runs/adaptive-session/<case>/<tag>/: run.toml, the mesh
(mesh.log), the solve (solve.log) and timing.json.  The solve is
`meq --mesh-ready`, at OMP_NUM_THREADS (default 8) and MKL_NUM_THREADS=1.
"""

import argparse
import json
import math
import os
import shlex
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(HERE, "..", "mirror-band"))
import meqpaths  # noqa: E402
import mb1  # noqa: E402

LAMBDA = 0.25
DELTA = 0.2
CASES = ("gf1-jump", "gf1-jump-low")


def phi(t):
    return (1.0 - t)**3*(1.0 + 3.0*t), -12.0*t*(1.0 - t)**2


def lowered(rows, lam=LAMBDA, delta=DELTA):
    """A table's (x, f, f') rows with the value and slope at each end scaled by
    `lam`, the change confined within `delta` of the end."""
    (x0, f0, d0), (x1, f1, d1) = rows[0], rows[-1]
    out = []
    for x, f, d in rows:
        cut, slope = 0.0, 0.0
        for end, fe, de, sign in ((x0, f0, d0, 1.0), (x1, f1, d1, -1.0)):
            t = sign*(x - end)/delta
            if 0.0 <= t < 1.0:
                p, dp = phi(t)
                line = fe + de*(x - end)
                cut += line*p
                slope += de*p + line*dp*sign/delta
        out.append((x, f - (1.0 - lam)*cut, d - (1.0 - lam)*slope))
    return out


def tables(args):
    """The twin's tables, from gf1-jump's (written by mb1.py if absent)."""
    path, cfg = mb1.base_config("gf1-jump")
    base = os.path.dirname(path)
    source = meqpaths.runs("mirror-band", "inputs", "gf1-jump")
    target = meqpaths.runs("adaptive-session", "inputs", "gf1-jump-low")
    for table, key in mb1.profile_files(cfg):
        given = os.path.normpath(os.path.join(base, table[key]))
        cut = os.path.join(source, os.path.basename(given))
        if not os.path.exists(cut):
            mb1.cut(given, cut)
        comments, rows = mb1.read_table(cut)
        name = os.path.basename(given)
        if key == "OmegaFile":
            new = rows
        else:
            new = lowered(rows, args.lam, args.delta)
            values = [f for _, f, _ in new]
            if min(values) <= 0.0:
                raise SystemExit(f"{name}: the twin is not positive, least {min(values):g}")
            # Monotone into the plasma within delta of each label, as the cut
            # table is: the twin adds no extremum.
            for lo, hi in ((0.0, args.delta), (1.0 - args.delta, 1.0)):
                part = [(x, d) for x, _, d in new if lo <= x <= hi]
                inward = [d if lo == 0.0 else -d for x, d in part]
                if min(inward) < 0.0:
                    raise SystemExit(f"{name}: the twin turns over within {args.delta} of a label")
            (_, a0, s0), (_, a1, s1) = rows[0], rows[-1]
            (_, b0, t0), (_, b1, t1) = new[0], new[-1]
            print(f"{name}: at psi_N 0 {a0:.4g} -> {b0:.4g}, slope {s0:.4g} -> {t0:.4g}; "
                  f"at 1 {a1:.4g} -> {b1:.4g}, slope {s1:.4g} -> {t1:.4g}")
        with open(os.path.join(target, name), "w") as out:
            out.write(f"# AS-0's reduced-jump twin of MB-1's {name}: value and slope at each label\n")
            out.write(f"# scaled by {args.lam}, within {args.delta} of it. Written by "
                      "tools/adaptive-session/reference.py.\n")
            out.writelines(c for c in comments if c.startswith("#"))
            for x, f, d in new:
                out.write(f"{x:.17e} {f:.17e} {d:.17e}\n")
    print(f"written under {target}")


def barycentric(nodes, values, x):
    """The polynomial through (nodes, values), Chebyshev-Lobatto nodes, at x."""
    n = len(nodes) - 1
    weights = [(-1.0)**j*(0.5 if j in (0, n) else 1.0) for j in range(n + 1)]
    num = den = 0.0
    for xj, fj, wj in zip(nodes, values, weights):
        if x == xj:
            return fj
        c = wj/(x - xj)
        num += c*fj
        den += c
    return num/den


def lines(args):
    """The label lines of a run, as polylines: R and Z along each, from the
    band's own nodes by its Chebyshev-Lobatto interpolant in each sigma domain."""
    import netCDF4
    import numpy
    g = netCDF4.Dataset(os.path.join(args.source, "run_surfaces.nc"))["mirror"]
    s = numpy.asarray(g["s"][:], dtype=float)
    psi_n = numpy.asarray(g["psi_n"][:], dtype=float)
    domains = int(g.getncattr("band_sigma_domains"))
    per = (len(s) - 1)//domains
    if per*domains != len(s) - 1:
        raise SystemExit(f"{len(s)} nodes do not split into {domains} sigma domains")
    with open(args.out, "w") as out:
        out.write(f"# the label lines of {os.path.abspath(args.source)}, R z, written by reference.py\n")
        worst = 0.0
        for index in (0, len(psi_n) - 1):
            if psi_n[index] not in (0.0, 1.0):
                raise SystemExit(f"line {index} is at psi_N {psi_n[index]}, not a label")
            R = numpy.asarray(g["R"][index], dtype=float)
            Z = numpy.asarray(g["Z"][index], dtype=float)
            points = []
            for d in range(domains):
                sl = slice(d*per, (d + 1)*per + 1)
                ns, nR, nZ = s[sl], R[sl], Z[sl]
                for t in numpy.linspace(ns[0], ns[-1], args.samples)[(1 if d else 0):]:
                    points.append((barycentric(ns, nR, t), barycentric(ns, nZ, t)))
                # The interpolant on every other node, read at the nodes it
                # leaves out: an upper bound on the full interpolant's miss.
                for j in range(1, len(ns) - 1, 2):
                    worst = max(worst, math.hypot(barycentric(ns[::2], nR[::2], ns[j]) - nR[j],
                                                  barycentric(ns[::2], nZ[::2], ns[j]) - nZ[j]))
            for R_, Z_ in points:
                out.write(f"{R_:.15e} {Z_:.15e}\n")
            out.write("\n")
    print(f"{args.out}: psi_N 0 and 1, {args.samples} samples a domain; the half-node interpolant misses "
          f"the left-out nodes by {worst:.2e} m at worst")


def configure(case, degree, plasma_size, here):
    path, cfg = mb1.base_config("gf1-jump")
    base = os.path.dirname(path)
    inputs = {"gf1-jump": meqpaths.runs("mirror-band", "inputs", "gf1-jump"),
              "gf1-jump-low": meqpaths.runs("adaptive-session", "inputs", "gf1-jump-low")}[case]
    for table, key in mb1.profile_files(cfg):
        name = os.path.basename(os.path.normpath(os.path.join(base, table[key])))
        target = os.path.join(inputs, name)
        if not os.path.exists(target):
            raise SystemExit(f"{target} is missing: run `reference.py tables` (the twin) or mb1.py (gf1-jump)")
        table[key] = target
    cfg["mesh"]["File"] = "mesh.msh"
    cfg["mesh"]["generate"]["PlasmaSize"] = plasma_size
    cfg["discretisation"]["PolynomialDegree"] = degree
    out = cfg.setdefault("output", {})
    out.update({"Directory": ".", "Prefix": "run", "FluxSurfaces": True,
                "MirrorLineCount": mb1.LINES, "MirrorNodeCount": mb1.NODES})
    out.update(mb1.GRID)
    config = os.path.join(here, "run.toml")
    with open(config, "w") as f:
        f.write(mb1.to_toml(cfg))
    return config


def run(args):
    tag = f"k{args.degree}-h{args.plasma_size:g}"
    if args.label_lines:
        width = args.label_width if args.label_width is not None else args.label_size
        tag += f"-L{args.label_size:g}-w{width:g}-g{args.label_growth:g}"
    tag += args.suffix
    here = meqpaths.runs("adaptive-session", args.case, tag)
    config = configure(args.case, args.degree, args.plasma_size, here)
    meq = os.path.abspath(args.meq)
    env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "8"), MKL_NUM_THREADS="1")
    query = subprocess.run([meq, "--mesh-command", config], cwd=here, env=env, capture_output=True, text=True,
                           check=True)
    words = shlex.split(query.stdout.strip())
    if not words or words[0] != "halfdisc":
        raise SystemExit(f"meq --mesh-command names no halfdisc mesh: {query.stdout!r}")
    generate = [sys.executable, meqpaths.source("tools", "mesh", "halfdisc.py")] + words[1:]
    if args.label_lines:
        generate += ["--label-lines", os.path.abspath(args.label_lines), "--label-size", repr(args.label_size),
                     "--label-growth", repr(args.label_growth)]
        if args.label_width is not None:
            generate += ["--label-width", repr(args.label_width)]
    start = time.perf_counter()
    with open(os.path.join(here, "mesh.log"), "w") as log:
        log.write(" ".join(shlex.quote(w) for w in generate) + "\n")
        log.flush()
        subprocess.run(generate, cwd=here, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    meshed = time.perf_counter() - start
    start = time.perf_counter()
    with open(os.path.join(here, "solve.log"), "w") as log:
        code = subprocess.run([meq, "--mesh-ready", config], cwd=here, env=env, stdout=log,
                              stderr=subprocess.STDOUT).returncode
    wall = time.perf_counter() - start
    with open(os.path.join(here, "timing.json"), "w") as f:
        json.dump({"mesh": meshed, "wall": wall, "exit": code, "threads": env["OMP_NUM_THREADS"]}, f)
    print(f"{args.case} {tag}: exit {code}, mesh {meshed:.1f} s, solve {wall:.1f} s")
    return code


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    tab = sub.add_parser("tables")
    tab.add_argument("--lam", type=float, default=LAMBDA)
    tab.add_argument("--delta", type=float, default=DELTA)
    lin = sub.add_parser("lines")
    lin.add_argument("--from", dest="source", required=True, help="a run directory with run_surfaces.nc")
    lin.add_argument("--samples", type=int, default=4001, help="samples a sigma domain")
    lin.add_argument("-o", "--out", required=True)
    one = sub.add_parser("run")
    one.add_argument("--case", choices=CASES, required=True)
    one.add_argument("--degree", type=int, required=True)
    one.add_argument("--plasma-size", type=float, required=True)
    one.add_argument("--label-lines", default=None)
    one.add_argument("--label-size", type=float, default=None)
    one.add_argument("--label-width", type=float, default=None)
    one.add_argument("--label-growth", type=float, default=0.3)
    one.add_argument("--suffix", default="")
    one.add_argument("--meq", default=meqpaths.meq())
    args = parser.parse_args()
    if args.command == "run" and args.label_lines and args.label_size is None:
        parser.error("--label-lines needs --label-size")
    return {"tables": tables, "lines": lines, "run": run}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
