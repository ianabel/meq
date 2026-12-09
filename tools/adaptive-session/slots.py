#!/usr/bin/env python3
"""ADAPTIVE-SESSION-PLAN.md section 1: a run's served slots against another's.

A mirror run serves its open field lines in `_surfaces.nc`'s group `mirror`.
Every served slot is judged on its own scale (MEASUREMENTS.md M-647, MB-1's
metric):

    a scalar slot (R_mid, B_midplane, V', L and its halves, both throats' B,
    R_max, R_min, V)  |a - b| / |b|, b the reference's value on that line
    a profile (R, Z, B, dR/dV along the line's nodes)
                      max_j |a_j - b_j| / max_j |b_j|, per line

so B_midplane carries the midplane's error, which the B profile's scale, the
throat field, divides by the mirror ratio.  The two labels, psi_inner and
psi_boundary, are read relative to their difference.  A scalar whose reference
is zero on a line (V on the inner label, zero to its quadrature, a few
parts in 1e10 of its largest) is read relative to its largest
value over the lines.

    slots.py compare RUN REFERENCE          every slot on every line
    slots.py worst --reference REF RUN ...  each run's worst slot on the label
                                            lines and inside, one row a run
    slots.py pins RUN ...                   R_mid at the labels against the
                                            label points

A RUN is a directory holding `run.nc` and `run_surfaces.nc`.  Nothing here
solves; it reads.
"""

import argparse
import json
import os
import re
import sys

import numpy

SCALARS = ("R_mid", "V", "V_prime", "L_parallel", "L_parallel_lower", "L_parallel_upper",
           "R_max", "R_min", "B_midplane", "B_throat_lower", "B_throat_upper")
PROFILES = ("R", "Z", "B", "dR_dV")
SLOTS = SCALARS + PROFILES
LABEL_POINTS = (0.1, 0.35)   # the electrode's and the limiter's R at z = 0, m


def read(here):
    """One run's served slots, its cost and its labels."""
    import netCDF4
    d = netCDF4.Dataset(os.path.join(here, "run.nc"))
    s = netCDF4.Dataset(os.path.join(here, "run_surfaces.nc"))
    g = s["mirror"]
    out = {
        "here": here,
        "elements": int(d.getncattr("elements")),
        "dofs": int(d["trace_coefficients"].shape[0]),
        "degree": int(d.getncattr("polynomial_degree")),
        "newton": int(d.getncattr("newton_iterations")),
        "psi_inner": float(g.getncattr("psi_inner")),
        "psi_boundary": float(g.getncattr("psi_boundary")),
        "psi_n": numpy.asarray(g["psi_n"][:], dtype=float),
        "status": numpy.asarray(g["status"][:]),
    }
    for name in SLOTS:
        out[name] = numpy.asarray(g[name][:], dtype=float)
    out["timing"] = {}
    path = os.path.join(here, "timing.json")
    if os.path.exists(path):
        out["timing"] = json.load(open(path))
    log = os.path.join(here, "solve.log")
    if os.path.exists(log):
        for line in open(log):
            m = re.match(r"MEQ: wall ([0-9.]+) s = setup ([0-9.]+) \+ solve ([0-9.]+) \+ output ([0-9.]+)", line)
            if m:
                out["timing"].update(zip(("wall", "setup", "solve", "output"), map(float, m.groups())))
    d.close()
    s.close()
    return out


def errors(run, ref):
    """Every slot's error on every line, on section 1's scale: a dict of
    slot -> array over lines, and the two labels as scalars."""
    if not numpy.array_equal(run["psi_n"], ref["psi_n"]):
        raise ValueError("the runs serve different lines: %s against %s" % (run["psi_n"], ref["psi_n"]))
    if run["R"].shape != ref["R"].shape:
        raise ValueError("the runs serve different node counts: %s against %s" % (run["R"].shape, ref["R"].shape))
    width = abs(ref["psi_boundary"] - ref["psi_inner"])
    e = {"psi_inner": abs(run["psi_inner"] - ref["psi_inner"])/width,
         "psi_boundary": abs(run["psi_boundary"] - ref["psi_boundary"])/width}
    for name in SCALARS:
        scale = numpy.abs(ref[name])
        floor = 1.0e-8*numpy.max(scale)
        scale = numpy.where(scale > floor, scale, numpy.max(scale))
        e[name] = numpy.abs(run[name] - ref[name])/scale
    for name in PROFILES:
        e[name] = numpy.max(numpy.abs(run[name] - ref[name]), axis=1)/numpy.max(numpy.abs(ref[name]), axis=1)
    return e


def worst(e, lines):
    """The largest slot error over `lines` (indices), and which slot and line."""
    best = (0.0, None, None)
    for name in SLOTS:
        for i in lines:
            if e[name][i] > best[0]:
                best = (float(e[name][i]), name, i)
    return best


def pins(run):
    """R_mid at each label against its label point, relative."""
    return tuple(abs(run["R_mid"][i] - x)/x for i, x in zip((0, -1), LABEL_POINTS))


def compare(args):
    run, ref = read(args.run), read(args.reference)
    e = errors(run, ref)
    lines = ref["psi_n"]
    print(f"{args.run} against {args.reference}: labels {e['psi_inner']:.1e} / {e['psi_boundary']:.1e}")
    print("| slot | " + " | ".join(f"psi_N {x:g}" for x in lines) + " |")
    print("|---" * (1 + len(lines)) + "|")
    for name in SLOTS:
        print(f"| {name} | " + " | ".join(f"{v:.1e}" for v in e[name]) + " |")
    every = worst(e, range(len(lines)))
    print(f"worst {every[0]:.2e}: {every[1]} on psi_N {lines[every[2]]:g}")
    p0, p1 = pins(run)
    print(f"R_mid pins, inner / outer: {p0:.2e} / {p1:.2e}")


def table(args):
    ref = read(args.reference)
    n = len(ref["psi_n"])
    inside = list(range(1, n - 1))
    print("| run | elements | trace dofs | Newton | solve s | band s | labels | worst on psi_N 0 | worst on psi_N 1 "
          "| worst inside | R_mid pins |")
    print("|---" * 11 + "|")
    for here in args.runs:
        run = read(here)
        e = errors(run, ref)
        w0, w1, wi = worst(e, [0]), worst(e, [n - 1]), worst(e, inside)
        t = run["timing"]
        p0, p1 = pins(run)
        print(f"| {os.path.basename(os.path.normpath(here))} | {run['elements']} | {run['dofs']} | {run['newton']} "
              f"| {t.get('setup', 0.0) + t.get('solve', float('nan')):.1f} | {t.get('output', float('nan')):.1f} "
              f"| {max(e['psi_inner'], e['psi_boundary']):.1e} "
              f"| {w0[0]:.1e} {w0[1]} | {w1[0]:.1e} {w1[1]} | {wi[0]:.1e} {wi[1]} | {p0:.1e} / {p1:.1e} |")


def pin_table(args):
    for here in args.runs:
        p0, p1 = pins(read(here))
        print(f"{here}: {p0:.2e} / {p1:.2e}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    one = sub.add_parser("compare")
    one.add_argument("run")
    one.add_argument("reference")
    many = sub.add_parser("worst")
    many.add_argument("--reference", required=True)
    many.add_argument("runs", nargs="+")
    pin = sub.add_parser("pins")
    pin.add_argument("runs", nargs="+")
    args = parser.parse_args()
    {"compare": compare, "worst": table, "pins": pin_table}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
