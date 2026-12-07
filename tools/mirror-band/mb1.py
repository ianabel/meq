#!/usr/bin/env python3
"""MIRROR-BAND-PLAN.md MB-1: what a jump of F at a mirror's labels costs.

The band is the whole plasma, psi_N in [0, 1], and F jumps to zero at each
label wherever the profiles' slopes there are not zero. MB-1 measures ERROR
AGAINST COST -- elements, trace dofs and the solve's wall time -- at k = 2 and
3, in psi_h, the two labels and the slots a transport code is served (B, R,
V', L_parallel, dR/dV at the band's ends and inside), against a reference
whose own error is stated.

    mb1.py run   --case jump --degree 2 --plasma-size 0.05
    mb1.py table --cases control jump gf1 gf1-jump --reference k3-h0.00625 k3-h0.0125

THE CASES, each the shipped mirror's machine and solver, ONE THING CHANGED:

    control    examples/mirror-rotating.toml as shipped: flat profiles at the
               labels, F continuous (zero) there
    jump       the same, its profiles cut to Psi in [alpha, 1 - alpha] and
               stretched back to [0, 1]: every slope at a label is the shipped
               one's at alpha, so F jumps there
    gf1        tools/geq-benchmark/cases/gf1/meq.toml (three species, midplane
               gauge); its taper leaves F 1e-6 of its peak at the labels
    gf1-jump   gf1 cut and stretched the same way

The cut tables are inputs this tool writes under runs/mirror-band/inputs/; it
does not commit them. Every run writes under runs/mirror-band/<case>/, one
directory per (degree, PlasmaSize), the mesh made by meq-run --mesh-only and
the solve run, and timed, by `meq --mesh-ready`.
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
import tomllib

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import meqpaths  # noqa: E402

ALPHA = 0.08
LINES = 5          # psi_N = 0, 1/4, 1/2, 3/4, 1: both labels and three inside
NODES = 33         # s nodes a line, fixed so that every run serves the same points
GRID = {"GridRMin": 0.05, "GridRMax": 0.40, "GridZMin": -1.5, "GridZMax": 1.5, "GridNR": 71, "GridNZ": 121}

CASES = {
    "control": ("examples", "mirror-rotating.toml"),
    "jump": ("examples", "mirror-rotating.toml"),
    "gf1": ("tools", "geq-benchmark", "cases", "gf1", "meq.toml"),
    "gf1-jump": ("tools", "geq-benchmark", "cases", "gf1", "meq.toml"),
}


def read_table(path):
    comments, rows = [], []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            comments.append(line)
        else:
            rows.append([float(t) for t in line.split()[:3]])
    return comments, rows


def hermite(rows, x):
    """The table's cubic Hermite interpolant and its slope at x."""
    lo, hi = 0, len(rows) - 1
    while hi - lo > 1:
        mid = (lo + hi)//2
        if rows[mid][0] <= x:
            lo = mid
        else:
            hi = mid
    (x0, f0, d0), (x1, f1, d1) = rows[lo], rows[hi]
    h = x1 - x0
    s = (x - x0)/h
    h00, h10, h01, h11 = 2*s**3 - 3*s**2 + 1, s**3 - 2*s**2 + s, -2*s**3 + 3*s**2, s**3 - s**2
    g00, g10, g01, g11 = 6*s**2 - 6*s, 3*s**2 - 4*s + 1, -6*s**2 + 6*s, 3*s**2 - 2*s
    value = h00*f0 + h10*h*d0 + h01*f1 + h11*h*d1
    slope = (g00*f0 + g10*h*d0 + g01*f1 + g11*h*d1)/h
    return value, slope


def cut(source, target, alpha=ALPHA, knots=1025):
    """Psi in [alpha, 1 - alpha] of `source`, stretched to [0, 1], into `target`."""
    comments, rows = read_table(source)
    width = 1.0 - 2.0*alpha
    with open(target, "w") as out:
        out.write(f"# MB-1's jump variant of {os.path.basename(source)}: Psi' = (Psi - {alpha})/{width},\n")
        out.write("# the slope scaled by the stretch. Written by tools/mirror-band/mb1.py.\n")
        out.writelines(comments)
        for i in range(knots):
            p = i/(knots - 1)
            v, d = hermite(rows, alpha + width*p)
            out.write(f"{p:.17e} {v:.17e} {d*width:.17e}\n")


def base_config(case):
    path = meqpaths.source(*CASES[case])
    with open(path, "rb") as f:
        cfg = tomllib.load(f)
    return path, cfg


def profile_files(cfg):
    """Every profile file a rotating source names, with where it sits."""
    src = cfg["source"]
    out = [(src, "OmegaFile")]
    for sp in src["species"]:
        for key in ("TemperatureFile", "DensityFile"):
            if key in sp:
                out.append((sp, key))
    return out


def configure(case, degree, plasma_size, here, adaptive=None):
    path, cfg = base_config(case)
    base = os.path.dirname(path)
    inputs = meqpaths.runs("mirror-band", "inputs", case)
    for table, key in profile_files(cfg):
        given = os.path.normpath(os.path.join(base, table[key]))
        if case.endswith("jump"):
            target = os.path.join(inputs, os.path.basename(given))
            if not os.path.exists(target):
                cut(given, target)
            table[key] = target
        else:
            table[key] = given
    cfg["mesh"]["File"] = "mesh.msh"
    cfg["mesh"]["generate"]["PlasmaSize"] = plasma_size
    cfg["discretisation"]["PolynomialDegree"] = degree
    out = cfg.setdefault("output", {})
    out["Directory"] = "."
    out["Prefix"] = "run"
    out["FluxSurfaces"] = True
    out["MirrorLineCount"] = LINES
    out["MirrorNodeCount"] = NODES
    # psi* on a lattice over the band and a margin past each label.
    out.update(GRID)
    if adaptive:
        cfg["adaptivity"] = adaptive
    text = to_toml(cfg)
    with open(os.path.join(here, "run.toml"), "w") as f:
        f.write(text)
    return os.path.join(here, "run.toml")


def to_toml(cfg):
    """The configuration back as TOML: tables, arrays of tables, scalars."""
    lines = []

    def scalar(v):
        if isinstance(v, bool):
            return "true" if v else "false"
        if isinstance(v, (int, float)):
            return repr(v)
        if isinstance(v, str):
            return json.dumps(v)
        if isinstance(v, list):
            return "[" + ", ".join(scalar(x) for x in v) + "]"
        raise TypeError(v)

    def emit(name, table):
        plain = {k: v for k, v in table.items() if not isinstance(v, dict)
                 and not (isinstance(v, list) and v and isinstance(v[0], dict))}
        if name:
            lines.append(f"[{name}]")
        for k, v in plain.items():
            lines.append(f"{k} = {scalar(v)}")
        lines.append("")
        for k, v in table.items():
            if isinstance(v, dict):
                emit(f"{name}.{k}" if name else k, v)
            elif isinstance(v, list) and v and isinstance(v[0], dict):
                for one in v:
                    sub = f"{name}.{k}" if name else k
                    lines.append(f"[[{sub}]]")
                    for kk, vv in one.items():
                        lines.append(f"{kk} = {scalar(vv)}")
                    lines.append("")

    emit("", cfg)
    return "\n".join(lines)


def run_one(args):
    tag = f"k{args.degree}-h{args.plasma_size:g}" + (f"-adapt{args.adapt_iterations}" if args.adapt_iterations else "")
    here = meqpaths.runs("mirror-band", args.case, tag)
    adaptive = None
    if args.adapt_iterations:
        adaptive = {"Enabled": True, "MaxIterations": args.adapt_iterations, "Strategy": "doerfler",
                    "Theta": args.adapt_theta,
                    "TargetError": 1.0e-14}   # MaxIterations decides, cycle by cycle
    config = configure(args.case, args.degree, args.plasma_size, here, adaptive)
    meq_run = os.path.abspath(args.meq_run)
    meq = os.path.join(os.path.dirname(meq_run), "meq")
    env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "8"), MKL_NUM_THREADS="1")
    with open(os.path.join(here, "mesh.log"), "w") as log:
        subprocess.run([meq_run, "--mesh-only", config], cwd=here, env=env, stdout=log, stderr=subprocess.STDOUT,
                       check=True)
    start = time.perf_counter()
    with open(os.path.join(here, "solve.log"), "w") as log:
        code = subprocess.run([meq, "--mesh-ready", config], cwd=here, env=env, stdout=log,
                              stderr=subprocess.STDOUT).returncode
    wall = time.perf_counter() - start
    with open(os.path.join(here, "timing.json"), "w") as f:
        json.dump({"wall": wall, "exit": code, "threads": env["OMP_NUM_THREADS"]}, f)
    print(f"{args.case} {tag}: exit {code}, {wall:.1f} s")
    return code


SCALARS = ("R_mid", "B_midplane", "V_prime", "L_parallel", "B_throat_lower", "B_throat_upper", "R_max", "R_min")
PROFILES = ("R", "B", "dR_dV")
EXACT_R_MID = {"control": (0.1, 0.35), "jump": (0.1, 0.35), "gf1": (0.1, 0.35), "gf1-jump": (0.1, 0.35)}


def read_run(here):
    """One run's measured quantities, or None where it did not solve."""
    import netCDF4
    import numpy
    try:
        timing = json.load(open(os.path.join(here, "timing.json")))
        if timing["exit"] != 0:
            return None
        d = netCDF4.Dataset(os.path.join(here, "run.nc"))
        s = netCDF4.Dataset(os.path.join(here, "run_surfaces.nc"))
    except (OSError, KeyError):
        return None
    g = s["mirror"]
    split = {}
    import re
    for line in open(os.path.join(here, "solve.log")):
        m = re.match(r"MEQ: wall ([0-9.]+) s = setup ([0-9.]+) \+ solve ([0-9.]+) \+ output ([0-9.]+)", line)
        if m:
            split = dict(zip(("wall", "setup", "solve", "output"), map(float, m.groups())))
    keep = numpy.asarray(d["inside"][:], dtype=bool) & ~numpy.asarray(d["extrapolated"][:], dtype=bool)
    out = {
        "wall": timing["wall"],
        "solve": split.get("setup", 0.0) + split.get("solve", float("nan")),
        "output": split.get("output", float("nan")),
        "elements": int(d.getncattr("elements")),
        "dofs": int(d["trace_coefficients"].shape[0]),
        "newton": int(d.getncattr("newton_iterations")),
        "psi_inner": float(d.getncattr("psi_axis")),
        "psi_boundary": float(d.getncattr("psi_boundary")),
        "grid": numpy.where(keep, numpy.asarray(d["psi"][:], dtype=float), numpy.nan),
        "psi_n": numpy.asarray(g["psi_n"][:], dtype=float),
    }
    for name in SCALARS:
        out[name] = numpy.asarray(g[name][:], dtype=float)
    for name in PROFILES:
        out[name] = numpy.asarray(g[name][:], dtype=float)
    return out


def errors(run, ref):
    """Each quantity's error against the reference, relative to its scale:
    psi to psi_bnd - psi_inner, a slot to its own magnitude on that line."""
    import numpy
    width = abs(ref["psi_boundary"] - ref["psi_inner"])
    e = {"psi_inner": abs(run["psi_inner"] - ref["psi_inner"])/width,
         "psi_boundary": abs(run["psi_boundary"] - ref["psi_boundary"])/width}
    both = numpy.isfinite(run["grid"]) & numpy.isfinite(ref["grid"])
    e["psi_grid"] = float(numpy.max(numpy.abs(run["grid"][both] - ref["grid"][both])))/width
    for name in SCALARS:
        e[name] = numpy.abs(run[name] - ref[name])/numpy.abs(ref[name])
    for name in PROFILES:
        scale = numpy.max(numpy.abs(ref[name]), axis=1)
        e[name] = numpy.max(numpy.abs(run[name] - ref[name]), axis=1)/scale
    return e


GROUPS = {
    "labels": ("psi_inner", "psi_boundary"),
    "psi": ("psi_grid",),
    "R": ("R_mid", "R", "R_max", "R_min"),
    "B": ("B_midplane", "B", "B_throat_lower", "B_throat_upper"),
    "V'": ("V_prime",),
    "L": ("L_parallel",),
    "dR/dV": ("dR_dV",),
}


def sort_key(tag):
    parts = tag.split("-")
    adapt = int(parts[2][5:]) if len(parts) > 2 else 0
    return (int(parts[0][1:]), adapt, -float(parts[1][1:]))


def group_error(e, names, where):
    """The largest relative error of a group's quantities on the lines `where`
    (a scalar quantity has no lines and is counted in every `where`)."""
    import numpy
    worst = 0.0
    for name in names:
        v = numpy.atleast_1d(e[name])
        worst = max(worst, float(numpy.max(v if v.size == 1 else v[where])))
    return worst


def cost_to_reach(points, target):
    """(elements, seconds) at which a rung sequence first meets `target`,
    log-log interpolated between the rung before and the rung that meets it;
    None if none does."""
    import math
    previous = None
    for elements, seconds, error in points:
        if error <= target:
            if previous is None or previous[2] <= error:
                return elements, seconds, False
            t = math.log(previous[2]/target)/math.log(previous[2]/error)
            interp = lambda a, b: math.exp(math.log(a) + t*(math.log(b) - math.log(a)))
            return interp(previous[0], elements), interp(previous[1], seconds), True
        previous = (elements, seconds, error)
    return None


def summary(case, runs, ref, refs, targets):
    """Per k: each group's error at the ends (the label lines) and inside, and
    the elements and solve time a uniform ladder needs for each target."""
    import numpy
    n = len(ref["psi_n"])
    ends, inside = [0, n - 1], list(range(1, n - 1))
    print(f"\n### {case}: the cost of each target, uniform PlasmaSize ladder, reference {refs[0]}")
    sizes = sorted({-sort_key(t)[2] for t in runs if sort_key(t)[1] == 0 and t != refs[0]}, reverse=True)
    print("| k | group | where | " + " | ".join(f"error, h {h:g}" for h in sizes) + " | "
          + " | ".join(f"elements (solve s) to {x:g}" for x in targets) + " |")
    print("|---" * (3 + len(sizes) + len(targets)) + "|")
    for k in sorted({sort_key(t)[0] for t in runs}):
        rungs = [t for t in sorted(runs, key=sort_key) if sort_key(t)[0] == k and sort_key(t)[1] == 0
                 and t != refs[0]]
        if not rungs:
            continue
        for group, names in GROUPS.items():
            for label, where in (("ends", ends), ("inside", inside)):
                if group in ("labels", "psi") and label == "inside":
                    continue
                pts = []
                cells = []
                for h in sizes:
                    tag = next((t for t in rungs if -sort_key(t)[2] == h), None)
                    if tag is None:
                        cells.append("")
                        continue
                    err = group_error(errors(runs[tag], ref), names, where)
                    pts.append((runs[tag]["elements"], runs[tag]["solve"], err))
                    cells.append(f"{err:.1e}")
                costs = []
                for x in targets:
                    got = cost_to_reach(pts, x)
                    costs.append("not reached" if got is None
                                 else f"{got[0]:.0f} ({got[1]:.0f})" + ("" if got[2] else ", first rung"))
                print(f"| {k} | {group} | {label if group not in ('labels', 'psi') else ''} | "
                      + " | ".join(cells) + " | " + " | ".join(costs) + " |")
        adaptive = [t for t in sorted(runs, key=sort_key) if sort_key(t)[0] == k and sort_key(t)[1] > 0]
        for tag in adaptive:
            e = errors(runs[tag], ref)
            r = runs[tag]
            worst = {g: max(group_error(e, names, ends), group_error(e, names, inside)) for g, names in GROUPS.items()}
            print(f"| {k} | adaptive {tag} | {r['elements']} elements, solve {r['solve']:.0f} s | "
                  + ", ".join(f"{g} {v:.1e}" for g, v in worst.items()) + " |")


def table(args):
    import numpy
    root = meqpaths.runs("mirror-band", create=False)
    for case in args.cases:
        runs = {}
        for tag in sorted(os.listdir(os.path.join(root, case))):
            got = read_run(os.path.join(root, case, tag))
            if got is not None:
                runs[tag] = got
        refs = [t for t in args.reference if t in runs]
        if not refs:
            print(f"{case}: no reference run among {args.reference}")
            continue
        ref = runs[refs[0]]
        print(f"\n## {case}: reference {refs[0]}" + (f", checked against {refs[1]}" if len(refs) > 1 else ""))
        lines = ref["psi_n"]
        cols = ["psi_inner", "psi_boundary", "psi_grid"]
        for name in ("R_mid", "B_midplane", "V_prime", "L_parallel", "B_throat_lower", "R", "B", "dR_dV"):
            for i in args.lines:
                cols.append((name, i))
        def label(c):
            return c if isinstance(c, str) else f"{c[0]}@{lines[c[1]]:g}"
        def value(e, c):
            return e[c] if isinstance(c, str) else e[c[0]][c[1]]
        print("| run | elements | dofs | solve s | band s | " + " | ".join(label(c) for c in cols) + " |")
        print("|---" * (5 + len(cols)) + "|")
        order = sorted(runs, key=sort_key)
        for tag in order:
            if tag == refs[0]:
                continue
            e = errors(runs[tag], ref)
            r = runs[tag]
            print(f"| {tag} | {r['elements']} | {r['dofs']} | {r['solve']:.1f} | {r['output']:.1f} | "
                  + " | ".join(f"{value(e, c):.1e}" for c in cols) + " |")
        summary(case, runs, ref, refs, args.targets)
        if len(refs) > 1:
            e = errors(runs[refs[1]], ref)
            n = len(ref["psi_n"])
            print(f"\nthe reference against {refs[1]}: "
                  + ", ".join(f"{g} {max(group_error(e, names, [0, n - 1]), group_error(e, names, list(range(1, n - 1)))):.1e}"
                              for g, names in GROUPS.items()))
        exact = EXACT_R_MID.get(case)
        if exact:
            print(f"\nR_mid at the labels against the label points ( {exact[0]}, 0 ) and ( {exact[1]}, 0 ):")
            for tag in order:
                r = runs[tag]
                print(f"  {tag}: {abs(r['R_mid'][0] - exact[0])/exact[0]:.2e} {abs(r['R_mid'][-1] - exact[1])/exact[1]:.2e}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    one = sub.add_parser("run")
    one.add_argument("--case", choices=sorted(CASES), required=True)
    one.add_argument("--degree", type=int, required=True)
    one.add_argument("--plasma-size", type=float, required=True)
    one.add_argument("--adapt-iterations", type=int, default=0)
    one.add_argument("--adapt-theta", type=float, default=0.5)
    one.add_argument("--meq-run", default=os.path.join(meqpaths.install(), "bin", "meq-run"))
    tab = sub.add_parser("table")
    tab.add_argument("--cases", nargs="+", default=["control", "jump"])
    tab.add_argument("--reference", nargs="+", required=True,
                     help="the reference run's tag, then any runs to check it against")
    tab.add_argument("--lines", nargs="+", type=int, default=[0, 2, 4])
    tab.add_argument("--targets", nargs="+", type=float, default=[1.0e-3, 1.0e-4])
    args = parser.parse_args()
    if args.command == "run":
        sys.exit(run_one(args))
    table(args)


if __name__ == "__main__":
    main()
