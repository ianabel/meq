#!/usr/bin/env python3
"""A REPRODUCTION, NOT A TEST: gf1-jump's cold solve crawls and fails when its
electron density table is moved by a small knot-alternating direction
(MEASUREMENTS.md M-SL-CRAWL).

    crawl_repro.py run --amplitude 4e-3 [--arm cut|fixed] [--degree 3] [--plasma-size 0.1]
    crawl_repro.py rough --amplitude 4e-3

THE CASE is tools/mirror-band/mb1.py's `gf1-jump` (GF1's tables cut to Psi in
[0.08, 0.92] and stretched), k = 3, PlasmaSize 0.1, on the exact cut rule (the
box's default, main's path) or the fixed rule, no [source.extension].

THE MOVE: the electron density table n_electron.dat (1025 knots, columns Psi,
n, dn/dPsi) has entries e_j, j = 2i the value at knot i and 2i + 1 its slope
(meq::SplineProfile::entries()). The direction is d_j = e_j cos( 0.37 j + 0.1 ),
and the moved table e_j + a d_j for amplitude a: each knot's value and slope
scaled by 1 + a cos(...), independently, so the moved Hermite cubic wiggles
with a period of about 8.5 knots (8.3e-3 in Psi). This is the direction
tests/convergence/MirrorLabelExtension.cpp first used for its response test.

`run` writes the moved table and the configuration under
runs/smooth-label/crawl/<arm>-a<amplitude>/ and runs meq-run --mesh-only then
meq --mesh-ready there; `rough` prints where the moved profile is roughest.
"""

import argparse
import math
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import meqpaths  # noqa: E402
import mb1  # noqa: E402


def moved_rows(amplitude):
    path, cfg = mb1.base_config("gf1-jump")
    base = os.path.dirname(path)
    inputs = meqpaths.runs("mirror-band", "inputs", "gf1-jump")
    given = os.path.join(base, "n_electron.dat")
    cut = os.path.join(inputs, "n_electron.dat")
    if not os.path.exists(cut):
        mb1.cut(given, cut)
    _, rows = mb1.read_table(cut)
    out = []
    for i, (x, v, s) in enumerate(rows):
        jv, js = 2*i, 2*i + 1
        out.append((x, v*(1.0 + amplitude*math.cos(0.37*jv + 0.1)), s*(1.0 + amplitude*math.cos(0.37*js + 0.1))))
    return out, rows


def configure(amplitude, arm, degree, plasma_size, here):
    path, cfg = mb1.base_config("gf1-jump")
    base = os.path.dirname(path)
    inputs = meqpaths.runs("mirror-band", "inputs", "gf1-jump")
    for table, key in mb1.profile_files(cfg):
        given = os.path.normpath(os.path.join(base, table[key]))
        target = os.path.join(inputs, os.path.basename(given))
        if not os.path.exists(target):
            mb1.cut(given, target)
        table[key] = target
    rows, _ = moved_rows(amplitude)
    moved = os.path.join(here, "n_electron_moved.dat")
    with open(moved, "w") as f:
        f.write(f"# gf1-jump's n_electron moved by a = {amplitude:g} along e_j cos( 0.37 j + 0.1 ): "
                "tools/mirror-band/crawl_repro.py\n")
        for x, v, s in rows:
            f.write(f"{x:.17e} {v:.17e} {s:.17e}\n")
    for sp in cfg["source"]["species"]:
        if sp["Name"] == "electron":
            sp["DensityFile"] = moved
    cfg["mesh"]["File"] = "mesh.msh"
    cfg["mesh"]["generate"]["PlasmaSize"] = plasma_size
    cfg["discretisation"]["PolynomialDegree"] = degree
    if arm == "fixed":
        cfg["discretisation"]["CutRule"] = False
    out = cfg.setdefault("output", {})
    out["Directory"] = "."
    out["Prefix"] = "run"
    out.pop("FluxSurfaces", None)
    with open(os.path.join(here, "run.toml"), "w") as f:
        f.write(mb1.to_toml(cfg))
    return os.path.join(here, "run.toml")


def run(args):
    here = meqpaths.runs("smooth-label", "crawl", f"{args.arm}-k{args.degree}-h{args.plasma_size:g}-a{args.amplitude:g}")
    config = configure(args.amplitude, args.arm, args.degree, args.plasma_size, here)
    env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "8"), MKL_NUM_THREADS="1")
    with open(os.path.join(here, "mesh.log"), "w") as log:
        subprocess.run([os.path.abspath(args.meq_run), "--mesh-only", config], cwd=here, env=env, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    with open(os.path.join(here, "solve.log"), "w") as log:
        code = subprocess.run([os.path.abspath(args.meq), "--mesh-ready", config], cwd=here, env=env, stdout=log,
                              stderr=subprocess.STDOUT).returncode
    print(f"{here}: exit {code}")
    return code


def rough(args):
    moved, rows = moved_rows(args.amplitude)

    def curvature(table, k):
        # the Hermite cubic's second derivative at the left end of interval k
        (x0, f0, d0), (x1, f1, d1) = table[k], table[k + 1]
        h = x1 - x0
        return (6*(f1 - f0)/h - 4*d0 - 2*d1)/h

    worst, where = 0.0, 0.0
    base_worst = 0.0
    for k in range(len(rows) - 1):
        a, b = abs(curvature(moved, k)), abs(curvature(rows, k))
        base_worst = max(base_worst, b)
        if a > worst:
            worst, where = a, rows[k][0]
    least = min(v for _, v, _ in moved)
    peak = max(v for _, v, _ in rows)
    print(f"a = {args.amplitude:g}: largest |n''| {worst:.3e} at Psi {where:.4f} (unmoved table's largest "
          f"{base_worst:.3e}); least n {least:.3e} against the peak {peak:.3e}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    r = sub.add_parser("run")
    r.add_argument("--amplitude", type=float, required=True)
    r.add_argument("--arm", choices=("cut", "fixed"), default="cut")
    r.add_argument("--degree", type=int, default=3)
    r.add_argument("--plasma-size", type=float, default=0.1)
    r.add_argument("--meq-run", default=meqpaths.binary("meq-run") if hasattr(meqpaths, "binary") else "meq-run")
    r.add_argument("--meq", default=meqpaths.binary("meq") if hasattr(meqpaths, "binary") else "meq")
    g = sub.add_parser("rough")
    g.add_argument("--amplitude", type=float, required=True)
    args = p.parse_args()
    sys.exit(run(args) if args.command == "run" else rough(args))


if __name__ == "__main__":
    main()
