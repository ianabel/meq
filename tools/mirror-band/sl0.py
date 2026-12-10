#!/usr/bin/env python3
"""SMOOTH-LABEL-EXTENSION-PLAN.md SL-0: what the smooth extension past a
mirror's labels does to the field's convergence at the labels.

    sl0.py run   --case gf1-jump --arm on1 --degree 3 --plasma-size 0.05
    sl0.py table --cases gf1-jump control

THE CASES are MB-1's (tools/mirror-band/mb1.py): `gf1-jump`, GF1 cut to
Psi in [0.08, 0.92] and stretched (F jumps at the labels), and `control`, the
shipped mirror (examples/mirror-rotating.toml, flat at its labels).

THE ARMS, each one thing from its neighbour:

    off       the case as MB-1 ran it: no extension, the exact cut rule
    fixed     off, on the fixed rule ([discretisation] CutRule = false)
    on1       fixed, with [source.extension] Type = "smooth", LabelOrder 1
              (the user's: value and slope)
    on3       on1 with LabelOrder 3
    offr      off, PARDISO in its reproducible mode at 8 threads
    keyr      offr with [source.extension] Type = "smooth", LabelOrder 1:
              where the extension acts at no label, offr's bits

and on any on-arm two suffixes, each one more thing: -w<w> sets
[source.extension] MinimumWidth = w (on1-w0.012), and -q<n> its
QuadratureExtraOrder = n (on1-w0.012-q16), the fixed rule's order above 2k.

Every run is k = 3 at PlasmaSize 0.1, 0.05, 0.025, and a reference k = 4 at
0.025 of the same arm. No flux surfaces are traced: the field is read on a
fine (R, Z) grid -- the run's own write-phase sampling of the solved q_h,
M-636's "field" -- and errors are taken in strips of the reference's Psi:
the labels, 0.01 inside each, three inside lines and, with the extension, its
zeros. |z| <= ZMAX keeps the throat's own cut out of the strips.
"""

import argparse
import json
import os
import subprocess
import sys
import time
import tomllib

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import meqpaths  # noqa: E402
import mb1  # noqa: E402

GRID = {"GridRMin": 0.002, "GridRMax": 0.50, "GridZMin": -1.5, "GridZMax": 1.5, "GridNR": 997, "GridNZ": 61}
ZMAX = 1.0
HALF = 0.002       # a strip is |Psi_ref - c| < HALF: about 0.5 mm at the midplane
ARMS = ("off", "fixed", "on1", "on3", "offr", "keyr")


def parse_arm(arm):
    """An arm's base (one of ARMS) and its MinimumWidth and
    QuadratureExtraOrder suffixes, None where absent."""
    base, *rest = arm.split("-")
    if base not in ARMS:
        raise ValueError(f"no arm {base}: the bases are {ARMS}")
    width = order = None
    for part in rest:
        if part.startswith("w"):
            width = float(part[1:])
        elif part.startswith("q"):
            order = int(part[1:])
        else:
            raise ValueError(f"arm {arm}: a suffix is -w<MinimumWidth> or -q<QuadratureExtraOrder>")
    if (width is not None or order is not None) and not base.startswith("on"):
        raise ValueError(f"arm {arm}: the suffixes are the extension's keys, on an on-arm")
    return base, width, order
RUNGS = (("k3", 3, 0.1), ("k3", 3, 0.05), ("k3", 3, 0.025), ("k4", 4, 0.025))
# The rule's share is read wherever both arms ran, these too.
RULE_RUNGS = (("k2", 2, 0.05), ("k2", 2, 0.025))


def configure(case, arm, degree, plasma_size, here, width):
    arm, minimum_width, extra_order = parse_arm(arm)
    path, cfg = mb1.base_config(case)
    base = os.path.dirname(path)
    inputs = meqpaths.runs("mirror-band", "inputs", case)
    for table, key in mb1.profile_files(cfg):
        given = os.path.normpath(os.path.join(base, table[key]))
        if case.endswith("jump"):
            target = os.path.join(inputs, os.path.basename(given))
            if not os.path.exists(target):
                mb1.cut(given, target)
            table[key] = target
        else:
            table[key] = given
    cfg["mesh"]["File"] = "mesh.msh"
    cfg["mesh"]["generate"]["PlasmaSize"] = plasma_size
    cfg["discretisation"]["PolynomialDegree"] = degree
    if arm in ("fixed", "on1", "on3"):
        cfg["discretisation"]["CutRule"] = False
    if arm.startswith("on"):
        cfg["source"]["extension"] = {"Type": "smooth", "LabelOrder": int(arm[2:]), "Width": width}
        if minimum_width is not None:
            cfg["source"]["extension"]["MinimumWidth"] = minimum_width
        if extra_order is not None:
            cfg["source"]["extension"]["QuadratureExtraOrder"] = extra_order
    if arm == "keyr":
        cfg["source"]["extension"] = {"Type": "smooth", "LabelOrder": 1, "Width": width}
    if arm.endswith("r"):
        cfg.setdefault("solver", {})["TraceSolverReproducible"] = 8
    out = cfg.setdefault("output", {})
    out["Directory"] = "."
    out["Prefix"] = "run"
    out.pop("FluxSurfaces", None)
    out.update(GRID)
    with open(os.path.join(here, "run.toml"), "w") as f:
        f.write(mb1.to_toml(cfg))
    return os.path.join(here, "run.toml")


def run_one(args):
    tag = f"k{args.degree}-h{args.plasma_size:g}"
    here = meqpaths.runs("smooth-label", args.case, args.arm, tag)
    config = configure(args.case, args.arm, args.degree, args.plasma_size, here, args.width)
    meq_run = os.path.abspath(args.meq_run)
    meq = os.path.abspath(args.meq)
    env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "8"), MKL_NUM_THREADS="1")
    with open(os.path.join(here, "mesh.log"), "w") as log:
        subprocess.run([meq_run, "--mesh-only", config], cwd=here, env=env, stdout=log, stderr=subprocess.STDOUT,
                       check=True)
    start = time.perf_counter()
    with open(os.path.join(here, "solve.log"), "w") as log:
        proc = subprocess.Popen(["/usr/bin/time", "-v", meq, "--mesh-ready", config], cwd=here, env=env,
                                stdout=log, stderr=subprocess.STDOUT)
        code = proc.wait()
    wall = time.perf_counter() - start
    rss = None
    for line in open(os.path.join(here, "solve.log")):
        if "Maximum resident set size" in line:
            rss = int(line.split()[-1])/1048576.0
    with open(os.path.join(here, "timing.json"), "w") as f:
        json.dump({"wall": wall, "exit": code, "rss_gb": rss}, f)
    print(f"{args.case} {args.arm} {tag}: exit {code}, {wall:.1f} s, {rss} GB")
    return code


def read_run(here):
    import netCDF4
    import numpy
    try:
        timing = json.load(open(os.path.join(here, "timing.json")))
        if timing["exit"] != 0:
            return None
        d = netCDF4.Dataset(os.path.join(here, "run.nc"))
    except (OSError, KeyError):
        return None
    keep = numpy.asarray(d["inside"][:], dtype=bool) & ~numpy.asarray(d["extrapolated"][:], dtype=bool)
    axis, bnd = float(d.getncattr("psi_axis")), float(d.getncattr("psi_boundary"))
    nan = numpy.nan
    psi = numpy.where(keep, numpy.asarray(d["psi"][:], dtype=float), nan)
    out = {
        "R": numpy.asarray(d["R"][:], dtype=float), "Z": numpy.asarray(d["Z"][:], dtype=float),
        "Psi": (psi - bnd)/(axis - bnd), "psi": psi, "span": axis - bnd,
        "BR": numpy.where(keep, numpy.asarray(d["B_R"][:], dtype=float), nan),
        "BZ": numpy.where(keep, numpy.asarray(d["B_Z"][:], dtype=float), nan),
        "newton": int(d.getncattr("newton_iterations")), "elements": int(d.getncattr("elements")),
        "wall": timing["wall"], "rss": timing.get("rss_gb"),
        "lower": float(d.getncattr("plasma_support_lower")) if "plasma_support_lower" in d.ncattrs() else 0.0,
        "upper": float(d.getncattr("plasma_support_upper")) if "plasma_support_upper" in d.ncattrs() else 1.0,
        "axial": float(d.getncattr("plasma_support_axial_edge")),
        "n": {v[2:]: numpy.where(keep, numpy.asarray(d[v][:], dtype=float), nan)
              for v in d.variables if v.startswith("n_")},
    }
    return out


def strips(ref):
    """Each strip's mask on the grid, from the reference's own Psi."""
    import numpy
    Z = ref["Z"][:, None]*numpy.ones_like(ref["R"])[None, :]
    near = numpy.abs(Z) <= ZMAX
    centres = {"label Psi=0": 0.0, "Psi=0.01": 0.01, "Psi=1/4": 0.25, "Psi=1/2": 0.5, "Psi=3/4": 0.75,
               "Psi=0.99": 0.99, "label Psi=1": 1.0}
    if ref["lower"] < 0.0:
        centres["zero Psi_lo"] = ref["lower"]
        centres["zero Psi_hi"] = ref["upper"]
    return {name: near & (numpy.abs(ref["Psi"] - c) < HALF) for name, c in centres.items()}


def field_error(run, ref, mask):
    import numpy
    dB = numpy.hypot(run["BR"] - ref["BR"], run["BZ"] - ref["BZ"])[mask]
    scale = numpy.nanmax(numpy.hypot(ref["BR"], ref["BZ"])[mask])
    return float(numpy.nanmax(dB)/scale)


def particles(run):
    """Each species' fraction of its particles (sum n R over the grid nodes
    the run's support admits: lower < Psi <= upper and inside the axial
    bound) beyond the labels, by this run's own Psi, and its least density
    there. The .nc writes the tables' clamped values beyond the support too,
    and they are not the solve's plasma."""
    import numpy
    Z = run["Z"][:, None]*numpy.ones_like(run["R"])[None, :]
    R = numpy.ones_like(run["Z"])[:, None]*run["R"][None, :]
    box = (numpy.abs(Z) <= run["axial"]) & (run["Psi"] > run["lower"]) & (run["Psi"] <= run["upper"])
    outside = box & ((run["Psi"] < 0.0) | (run["Psi"] > 1.0))
    out = {}
    for name, n in run["n"].items():
        w = numpy.where(box & numpy.isfinite(n), n*R, 0.0)
        total = w.sum()
        beyond = numpy.where(outside, w, 0.0).sum()
        out[name] = (beyond/total if total > 0 else float("nan"),
                     float(numpy.nanmin(numpy.where(box, n, numpy.nan))))
    return out


def table(args):
    import numpy
    for case in args.cases:
        print(f"\n## {case}")
        runs = {}
        arms = list(dict.fromkeys(args.arms + [a for pair in args.against + args.rule for a in pair]))
        every = RUNGS + (("ref", args.reference_degree, 0.025),) + RULE_RUNGS
        for arm in arms:
            for name, k, h in dict.fromkeys(every):
                r = read_run(meqpaths.runs("smooth-label", case, arm, f"k{k}-h{h:g}", create=False))
                if r is not None:
                    runs[(arm, k, h)] = r
        for arm in args.arms:
            ref = runs.get((arm, args.reference_degree, 0.025))
            ladder = [runs.get((arm, 3, h)) for h in (0.1, 0.05, 0.025)]
            if ref is None or any(r is None for r in ladder):
                missing = sorted({f"k{k}-h{h:g}" for _, k, h in RUNGS + (("ref", args.reference_degree, 0.025),)
                                  if (arm, k, h) not in runs})
                print(f"\n### {arm}: incomplete, missing {missing}")
                continue
            print(f"\n### {arm} (Newton {[r['newton'] for r in ladder]} + ref {ref['newton']}; "
                  f"elements {[r['elements'] for r in ladder]}; wall {[round(r['wall']) for r in ladder]} s; "
                  f"max RSS {max(r['rss'] or 0 for r in ladder + [ref]):.2f} GB; "
                  f"support ({ref['lower']:.4f}, {ref['upper']:.4f}])")
            print("| strip | nodes | B err h=0.1 | 0.05 | 0.025 | rates vs ref | successive diffs | its rate |")
            print("|---|---|---|---|---|---|---|---|")
            for name, mask in strips(ref).items():
                nodes = int(mask.sum())
                if nodes == 0:
                    print(f"| {name} | 0 | | | | | | |")
                    continue
                e = [field_error(r, ref, mask) for r in ladder]
                d = [field_error(ladder[0], ladder[1], mask), field_error(ladder[1], ladder[2], mask)]
                rates = ", ".join(f"{e[i]/e[i+1]:.2g}" for i in range(2))
                print(f"| {name} | {nodes} | {e[0]:.2e} | {e[1]:.2e} | {e[2]:.2e} | {rates} | "
                      f"{d[0]:.2e}, {d[1]:.2e} | {d[0]/d[1]:.2g} |")
            frac = particles(ref)
            print("particles beyond the labels (reference): "
                  + ", ".join(f"{s} {f:.3e} (min n {m:.3e})" for s, (f, m) in frac.items()))
            mins = [min(m for _, m in particles(r).values()) for r in ladder]
            print(f"least density on the ladder: {mins}")
        # The extension's change to the answer, at the reference rung.
        for arm, higher in args.rule:
            for name, k, h in dict.fromkeys(RUNGS + RULE_RUNGS):
                ra, rb = runs.get((arm, k, h)), runs.get((higher, k, h))
                if ra is None or rb is None:
                    continue
                shares = ", ".join(f"{label} {field_error(ra, rb, mask):.2e}" for label, mask in strips(rb).items()
                                   if mask.sum() > 0)
                print(f"the rule's share, {arm} against {higher} at k{k}-h{h:g}: {shares}")
        for a, b in (("fixed", "off"), ("on1", "fixed"), ("on3", "on1")) + tuple(tuple(p) for p in args.against):
            ra, rb = runs.get((a, args.reference_degree, 0.025)), runs.get((b, args.reference_degree, 0.025))
            if ra is None or rb is None:
                continue
            Z = ra["Z"][:, None]*numpy.ones_like(ra["R"])[None, :]
            inside = (numpy.abs(Z) <= ZMAX) & (rb["Psi"] > 0.05) & (rb["Psi"] < 0.95)
            dB = numpy.nanmax(numpy.hypot(ra["BR"] - rb["BR"], ra["BZ"] - rb["BZ"])[inside]) \
                / numpy.nanmax(numpy.hypot(rb["BR"], rb["BZ"])[inside])
            dpsi = numpy.nanmax(numpy.abs(ra["psi"] - rb["psi"])[inside])/abs(rb["span"])
            print(f"{a} against {b} at k{args.reference_degree}-h0.025, Psi in [0.05, 0.95]: B {dB:.2e}, psi {dpsi:.2e} of the span")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    one = sub.add_parser("run")
    one.add_argument("--case", choices=sorted(mb1.CASES), required=True)
    one.add_argument("--arm", required=True, help="one of ARMS, with an on-arm's -w and -q suffixes")
    one.add_argument("--degree", type=int, required=True)
    one.add_argument("--plasma-size", type=float, required=True)
    one.add_argument("--width", type=float, default=0.1)
    one.add_argument("--meq-run", default=os.path.join(meqpaths.install(), "bin", "meq-run"))
    one.add_argument("--meq", default=os.path.join(meqpaths.install(), "bin", "meq"))
    tab = sub.add_parser("table")
    tab.add_argument("--cases", nargs="+", default=["gf1-jump", "control"])
    tab.add_argument("--arms", nargs="+", default=list(ARMS))
    tab.add_argument("--against", nargs=2, action="append", default=[], metavar=("ARM", "BASE"),
                     help="also print ARM's change to the answer against BASE's at the reference rung")
    tab.add_argument("--rule", nargs=2, action="append", default=[], metavar=("ARM", "HIGHER"),
                     help="also print the rule's share: ARM against HIGHER, the same arm at a higher "
                          "QuadratureExtraOrder, rung by rung")
    tab.add_argument("--reference-degree", type=int, default=4,
                     help="the reference's k at PlasmaSize 0.025. k = 5 on the cut rule needs 8.7 GB on gf1-jump")
    args = parser.parse_args()
    if args.command == "run":
        sys.exit(run_one(args))
    table(args)


if __name__ == "__main__":
    main()
