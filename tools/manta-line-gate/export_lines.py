"""MEQ's half of the gate against mirror-physics' line solve (route A).

MANTA-EQUILIBRIUM-PLAN.md section 8.5.9: on a fixed geometry, MEQ's line solve
and mirror-physics' `field_line.solve_line` must agree to round-off. This
script solves a content-driven session through the module -- the
three-species mirror (examples/mirror-three-species.toml, e, D and C6+) or
the two-species one (examples/mirror-rotating.toml) -- and writes, for each
of the session's lines, what solve_line takes and what MEQ found:

  the line's nodes' R and their weights dl/B (Clenshaw-Curtis on each half),
  the throat's R, R_0 the gauge's crossing, T_i and T_e there;
  each ion's tube average <n_s> and the angular momentum per unit tube
  volume, omega Sum_s m_s <n_s R^2>, from MEQ's own densities at the nodes;
  MEQ's omega, phi at the nodes and each species' n-hat.

So both codes solve the same line's equations from the same contents: the
gate is that their phi, omega and n-hat agree, not that MEQ's Galerkin rows
hold MaNTA's contents (that is ContentDrivenMirror's and RunSession's).

Both codes carry the electrons' mass, in their centrifugal energy and in the
angular momentum (mirror-physics' solve_line takes mu_e = m_e/m_ref, its main
at 75daa0e on). `--electron-mass physical` keeps the configuration's m_e;
`negligible` states it 1e-60 kg, the massless limit, which solve_line is
handed as the same mu_e. The gate holds both to round-off.

Run with the system python3, the module on PYTHONPATH, from any directory:

    PYTHONPATH=<build>/python python3 export_lines.py --meq-run <build>/meq-run \
        --case three --electron-mass negligible --out lines.npz
"""

import argparse
import os
import shutil
import subprocess
import sys
import tomllib

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import meqpaths  # noqa: E402

import meq  # noqa: E402  -- before numpy, as meq/__init__.py asks

import numpy  # noqa: E402

CASES = {"three": "mirror-three-species.toml", "two": "mirror-rotating.toml"}
DEUTERON = 3.3435837768e-27


def hermite(knots, values, slopes, x):
    """The Hermite cubic through values and slopes at knots, at x."""
    i = min(max(numpy.searchsorted(knots, x) - 1, 0), len(knots) - 2)
    h = knots[i + 1] - knots[i]
    s = (x - knots[i]) / h
    h00, h10, h01, h11 = (2 * s**3 - 3 * s**2 + 1, s**3 - 2 * s**2 + s, -2 * s**3 + 3 * s**2, s**3 - s**2)
    return h00 * values[i] + h10 * h * slopes[i] + h01 * values[i + 1] + h11 * h * slopes[i + 1]


def table_band(path, scale, knots):
    """A Psi table file, scaled, as a meq.BandTable on knots in psi_n."""
    rows = numpy.array([[float(t) for t in line.split()[:3]] for line in open(path)
                        if line.strip() and not line.startswith("#")])
    psi, value, slope = rows[:, 0], rows[:, 1], rows[:, 2]
    v = numpy.array([hermite(psi, value, slope, 1.0 - x) for x in knots])
    e = 1.0e-6
    d = numpy.array([-(hermite(psi, value, slope, 1.0 - x + e) - hermite(psi, value, slope, 1.0 - x - e)) / (2 * e)
                     for x in knots])
    return scale * v, scale * d


def clenshaw_curtis(n):
    """Clenshaw-Curtis weights on [-1, 1] at the n + 1 Chebyshev-Gauss-Lobatto points."""
    theta = numpy.pi * numpy.arange(n + 1) / n
    w = numpy.zeros(n + 1)
    for k in range(n + 1):
        total = 1.0
        for j in range(1, n // 2 + 1):
            b = 1.0 if 2 * j == n else 2.0
            total -= b * numpy.cos(2 * j * theta[k]) / (4 * j * j - 1)
        w[k] = (1.0 if k in (0, n) else 2.0) * total / n
    return w


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--meq-run", required=True, help="the meq-run that makes the mesh")
    p.add_argument("--case", choices=sorted(CASES), default="three")
    p.add_argument("--electron-mass", choices=("negligible", "physical"), default="negligible")
    p.add_argument("--degree", type=int, default=2)
    p.add_argument("--knots", type=int, default=17)
    p.add_argument("--out", required=True)
    args = p.parse_args()

    examples = meqpaths.source("examples")
    here = meqpaths.runs("manta-line-gate", f"{args.case}-{args.electron_mass}-k{args.degree}")
    cfg = tomllib.loads(open(os.path.join(examples, CASES[args.case])).read())
    scales = {sp["Name"]: sp.get("TemperatureScale", 1.0) for sp in cfg["source"]["species"]}
    cfg["discretisation"]["PolynomialDegree"] = args.degree
    cfg["output"] = dict(cfg.get("output", {}), Directory=".")
    cfg["source"].pop("ReferenceRadius", None)
    cfg["source"]["Gauge"] = "midplane"
    if args.electron_mass == "negligible":
        for sp in cfg["source"]["species"]:
            if sp["Charge"] < 0:
                sp["Mass"] = 1.0e-60
    alpha = cfg["output"].get("MirrorBandEdge", meq.MIRROR_BAND_EDGE_DEFAULT
                              if hasattr(meq, "MIRROR_BAND_EDGE_DEFAULT") else 0.08)
    knots = list(alpha + (1.0 - 2.0 * alpha) * numpy.arange(args.knots) / (args.knots - 1))
    knots[-1] = 1.0 - alpha

    # The mesh, made once by meq-run from the example as given.
    mesh = cfg["mesh"]["File"]
    if not os.path.exists(os.path.join(here, mesh)):
        made = subprocess.run([args.meq_run, os.path.join(examples, CASES[args.case])], cwd=here,
                              capture_output=True, text=True, env=dict(os.environ, MKL_NUM_THREADS="1"))
        if made.returncode != 0 or not os.path.exists(os.path.join(here, mesh)):
            sys.exit(f"meq-run did not make the mesh:\n{made.stdout}\n{made.stderr}")
    os.chdir(here)
    # The temperatures as tables in J, which a resolve's band tables then
    # replace: a scale in the file beside a table is refused.
    tables = {}
    for sp in cfg["source"]["species"]:
        rows = numpy.array([[float(t) for t in line.split()[:3]]
                            for line in open(os.path.join(examples, sp["TemperatureFile"]))
                            if line.strip() and not line.startswith("#")])
        scale = sp.pop("TemperatureScale", 1.0)
        tables[f"species.{sp['Name']}.Temperature"] = meq.Table(rows[:, 0], scale * rows[:, 1], scale * rows[:, 2],
                                                                abscissa="Psi")
    session = meq.Session.from_dict(cfg, base_dir=examples, mesh_ready=True, mirror_lines=knots, profiles=tables)
    table = session.snapshot()

    # Route A's inputs from the table state: each ion's content and the
    # angular momentum that state delivers on each line, both temperatures as
    # the tables give them. The content-driven state is then the table
    # state's to the content rows' Galerkin error.
    src = cfg["source"]
    species = src["species"]
    ions = [sp for sp in species if sp["Charge"] > 0]
    electron = [sp for sp in species if sp["Charge"] < 0][0]
    content = {sp["Name"]: numpy.asarray(table.delivered_contents[sp["Name"]]) for sp in ions}
    momentum = numpy.asarray(table.delivered_angular_momentum)
    x = numpy.asarray(knots)

    def band(values):
        return meq.BandTable(knots, values, numpy.gradient(values, x, edge_order=2))

    temps = {}
    for sp in species:
        v, d = table_band(os.path.join(examples, sp["TemperatureFile"]), scales[sp["Name"]], knots)
        temps[sp["Name"]] = meq.BandTable(knots, v, d)
    given = {sp["Name"]: {"maxwellians": [{"content": meq.content_moments(band(content[sp["Name"]]), alpha),
                                           "temperature": temps[sp["Name"]]}]} for sp in ions}
    given[electron["Name"]] = {"maxwellians": [{"temperature": temps[electron["Name"]]}]}
    session.resolve(species=given, angular_momentum=meq.content_moments(band(momentum), alpha))
    s = session.snapshot()
    lines = s.lines()
    out = s.content_lines
    nodes = lines["R"].shape[1]
    middle = (nodes - 1) // 2
    cc = clenshaw_curtis(middle)
    weights = numpy.zeros_like(lines["R"])
    for i in range(weights.shape[0]):
        lower = 0.5 * lines["L_parallel_lower"][i] * cc
        upper = 0.5 * lines["L_parallel_upper"][i] * cc
        weights[i, :middle + 1] += lower
        weights[i, middle:] += upper
        weights[i] /= lines["B"][i]
    names = [sp["Name"] for sp in species]
    masses = numpy.array([sp["Mass"] for sp in species])
    charges = numpy.array([sp["Charge"] for sp in species])
    n_j = numpy.stack([out["n_j"][name] for name in names])           # species, lines, nodes
    wsum = weights.sum(axis=1)
    nbar = (n_j * weights[None]).sum(axis=2) / wsum[None]
    inertia = (masses[:, None, None] * n_j * lines["R"][None] ** 2 * weights[None]).sum(axis=(0, 2)) / wsum
    t_i = numpy.array([hermite(x, temps[ions[0]["Name"]].value, temps[ions[0]["Name"]].derivative, psi)
                       for psi in lines["psi_n"]])
    t_e = numpy.array([hermite(x, temps[electron["Name"]].value, temps[electron["Name"]].derivative, psi)
                       for psi in lines["psi_n"]])
    numpy.savez(args.out, names=numpy.array(names), masses=masses, charges=charges, psi_n=lines["psi_n"],
                R=lines["R"], weights=weights, R_throat=lines["R"][:, -1], R0=out["crossing"], T_i=t_i, T_e=t_e,
                nbar=nbar, L=out["omega"] * inertia, omega=out["omega"], phi=out["phi_j"],
                n_hat=numpy.stack([out["n_hat"][name] for name in names]), newton=s.newton_iterations,
                electron_mass=args.electron_mass, case=args.case)
    print(f"{args.case}, electrons {args.electron_mass}: {len(lines['psi_n'])} lines of {nodes} nodes, "
          f"the content resolve in {s.newton_iterations} Newton steps; written to {args.out}")


if __name__ == "__main__":
    main()
