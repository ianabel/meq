#!/usr/bin/env python
"""mirrorfp's DISTRIBUTION ITSELF, AS MEQ's HELD PLASMA (ANISOTROPY-PLAN.md AN-6h).

closure_case.py's machine, electrons, carbon and omega, and the deuterium not a
table of two pressures but the f that table was made from: mirrorfp's
bounce-averaged f( x, xi_0 ) on one surface, carried to every surface by geq's
own family,

    f = n ( m/2T )^{3/2} Phi( e, l ),    e = E/T,   l = mu B_mid/T,

n and B_mid each surface's own at its midplane, T( psi_n ) the deuterium's in
cases/gf1, as geq's closure carries its table, E from the midplane. (mirrorfp's
own at psi_n = 1/2 is 3848 eV, half of that; --temperature scales to it.) Its psi_n-slope at fixed ( E, mu ) is closed in Phi's two slopes:

    f' = n ( m/2T )^{3/2} ( ( n'/n - 3T'/2T ) Phi - e ( T'/T ) Phi_e
                            - l ( T'/T - B_mid'/B_mid ) Phi_l ).

PHI. f is even in xi_0 and falls to zero, linearly in xi_0, on the loss boundary

    e = chi_t + b_t l,

the barrier's height and mirror ratio at the throat, where every trapped
particle's barrier is. So the mesh FOLLOWS it: a cell's sides are at fixed l,
its edges at fixed y = ( e - l )/( e_max( l ) - l ), v_par^2 over its largest,
and the loss boundary, a straight line in ( E, mu ), is the top edge y = 1. The
cells next to the boundary, which mirrorfp's grid cuts, are not read: f goes
from the last whole one to zero. Past e = 49, the grid's end, there is no f.

phi( psi_n, z ) is found here and not taken: neutral with Maxwellian electrons
and carbon along the lines MEQ last served, B_mid and R_0 theirs too, pass by
pass until nothing moves. That is the kinetic code's part, done in its place.

    P=/opt/code/projects; export PYTHONPATH=$P/meq/install/<name>/lib/python3.14/site-packages
    $P/venv/bin/python tools/geq-benchmark/distribution_case.py shape   # the moments on the reference surface
    $P/venv/bin/python tools/geq-benchmark/distribution_case.py solve   # the equilibrium

f is mirrorfp's, a private repository's: read from its checkout, --source, and
nothing of it is written here. `shape` needs mirrorfp's environment once, to
rebuild the grid f is on from the specification beside it (--python).
"""

import argparse
import os
import subprocess
import sys
import time
import tomllib

import numpy as np
from scipy.interpolate import PchipInterpolator, RectBivariateSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import gf1                                                       # noqa: E402
import meqpaths                                                  # noqa: E402

QE, MU0 = 1.602176634e-19, 4.0e-7*np.pi
DENSITY = 0.2e19                    # a tenth of the closure case's, whose f is past the mirror limit
STATE, TABLE = "gf1_0p2e20_voltage_coupled_iter3.npz", "gf1_0p2e20_voltage_closure_iter3.npz"
MASS = {"electron": 9.1093837139e-31, "deuterium": 3.3435837768e-27, "carbon": 2.00615026608e-26}
CHARGE = {"electron": -1.0, "deuterium": 1.0, "carbon": 6.0}


def read_state(source, python):
    """f and its grid, and the closure table's columns, from mirrorfp's checkout."""
    script = ("import sys, numpy as np, jax; jax.config.update( 'jax_enable_x64', True )\n"
              "from mirrorfp.grid import grid_from_spec\n"
              "d = np.load( sys.argv[1] ); g = grid_from_spec( d )\n"
              "np.savez( sys.argv[2], f=d['f'], x=g.x_c, x_f=g.x_f, xi=g.xi_c, xi_f=g.xi_f )\n")
    cache = os.path.join(meqpaths.runs("geq-benchmark", "distribution"), "state.npz")
    if not os.path.exists(cache):
        subprocess.run([python, "-c", script, os.path.join(source, "refs", STATE), cache], check=True, cwd=source,
                       env={**os.environ, "PYTHONPATH": source, "JAX_PLATFORMS": "cpu"})
    return dict(np.load(cache)), dict(np.load(os.path.join(source, "refs", TABLE)))


class Shape:
    """Phi( e, l ) and its slopes, on ( l, y ): one spline short of l_cap, where
    the loss boundary meets the grid's end, and one past it."""

    def __init__(self, state, table):
        self.chi, self.ratio = float(table["chi"][-1]), float(table["b"][-1])
        self.end = float(state["x_f"][-1])**2
        self.cap = (self.end - self.chi)/self.ratio
        half = state["f"].shape[1]//2
        f = 0.5*(state["f"][:, half:] + state["f"][:, :half][:, ::-1])
        x, xi, faces = state["x"], state["xi"][half:], state["xi_f"][half:]
        # Each speed's row on common fractions of xi_0 to the loss boundary.
        fractions = np.sin(np.linspace(0.0, np.pi/2, 161))
        rows = []
        for row, speed in zip(f, x):
            edge = self.edge(speed**2)
            whole = faces[1:] <= edge if edge < 1.0 else np.ones(xi.size, bool)
            at, values = xi[whole], row[whole]
            if edge < 1.0:
                at, values = np.append(at, edge), np.append(values, 0.0)
            at, values = np.concatenate([-at[2::-1], at]), np.concatenate([values[2::-1], values])
            rows.append(np.maximum(PchipInterpolator(at, values)(np.minimum(fractions*edge, at[-1])), 0.0))
        rows = np.array(rows)
        speeds = PchipInterpolator(np.concatenate([-x[2::-1], x]), np.concatenate([rows[2::-1], rows]))
        across = PchipInterpolator(fractions, np.eye(fractions.size))

        def raw(e, l):
            speed = np.sqrt(np.maximum(e, 1.0e-12))
            fraction = np.sqrt(np.clip(1.0 - l/np.maximum(e, 1.0e-12), 0.0, 1.0))/self.edge(np.maximum(e, 1.0e-12))
            return np.sum(np.maximum(speeds(np.minimum(speed, x[-1])), 0.0)*across(np.minimum(fraction, 1.0)), axis=-1)
        self.pieces = []
        y = np.linspace(0.0, 1.0, 97)**2
        for low, high, count in ((0.0, self.cap, 61), (self.cap, self.end, 161)):
            l = low + (high - low)*np.linspace(0.0, 1.0, count)**(2 if low == 0.0 else 1)
            L, Y = np.meshgrid(l, y, indexing="ij")
            values = raw(L + Y*(self.top(L) - L), L)
            if low == 0.0:
                values[:, -1] = 0.0
            self.pieces.append(RectBivariateSpline(l, y, values, s=0))

    def edge(self, e):
        """xi_0 on the loss boundary at e, 1 where there is none."""
        return np.sqrt(np.clip(1.0 - (e - self.chi)/(self.ratio*e), 0.0, 1.0)) + 0.0

    def top(self, l):
        return np.minimum(self.chi + self.ratio*l, self.end)

    def __call__(self, l, y, slopes=False):
        """Phi, or ( Phi, Phi_e, Phi_l ), at ( l, y )."""
        l, y = np.broadcast_arrays(np.asarray(l, float), np.asarray(y, float))
        below = l <= self.cap
        pick = lambda **d: np.where(below, self.pieces[0].ev(np.minimum(l, self.cap), y, **d),    # noqa: E731
                                    self.pieces[1].ev(np.maximum(l, self.cap), y, **d))
        value = pick()
        if not slopes:
            return value
        depth = self.top(l) - l
        by_e = pick(dy=1)/np.maximum(depth, 1.0e-300)
        by_l = pick(dx=1) - by_e*(1.0 + y*np.where(below, self.ratio - 1.0, -1.0))
        return value, by_e, by_l

    def moments(self, b, chi, points=(48, 32)):
        """( n, p_par, p_perp ) in units of the surface's n and n T, at B/B_mid
        and U/T: d^3v = 2 pi b dl dv_par for each sign, e = chi + b l + v_par^2."""
        b, chi = np.broadcast_arrays(np.asarray(b, float), np.asarray(chi, float))
        gl, wl = np.polynomial.legendre.leggauss(points[0])
        gv, wv = np.polynomial.legendre.leggauss(points[1])
        out = np.zeros((3,) + b.shape)
        B, C = b[..., None, None], chi[..., None, None]
        start = np.clip(np.where(self.ratio > b, (chi - self.chi)/np.maximum(self.ratio - b, 1.0e-12), 0.0), 0.0, None)
        stop = (self.end - chi)/b
        for low, high in ((np.minimum(start, self.cap), np.full(b.shape, self.cap)), (np.maximum(start, self.cap), stop)):
            width = np.maximum(high - low, 0.0)[..., None]
            u = 0.5*(gl + 1.0)
            l = (low[..., None] + width*u**2)[..., None]
            weight = (width*u*wl)[..., None]
            fastest = np.sqrt(np.maximum(self.top(l) - C - B*l, 0.0))
            v = 0.5*fastest*(gv + 1.0)
            y = (C + B*l + v**2 - l)/np.maximum(self.top(l) - l, 1.0e-300)
            f = self(np.broadcast_to(l, y.shape), np.clip(y, 0.0, 1.0))*weight*0.5*fastest*wv*2.0*np.pi*B
            out[0] += f.sum((-1, -2))
            out[1] += (2.0*f*v**2).sum((-1, -2))
            out[2] += (f*B*l).sum((-1, -2))
        return out

    def mesh(self, refine=1):
        """The cells' sides in l, with cap one of them, and their edges in y."""
        lower = self.cap*np.linspace(0.0, 1.0, 10*refine + 1)**2
        middle = np.linspace(self.cap, 30.0, 14*refine + 1)[1:]
        upper = np.linspace(30.0, self.end, 6*refine + 1)[1:]
        return np.concatenate([lower, middle, upper]), np.linspace(0.0, 1.0, 10*refine + 1)**1.5


def profile(which, x, density=DENSITY):
    """A gf1.py profile and its slope at every x."""
    gf1.NE_PEAK = density
    value, slope = np.array([which(float(at)) for at in np.atleast_1d(x)]).T
    return value, slope


class Plasma:
    def __init__(self, shape, density=DENSITY, temperature=0.0):
        self.shape, self.density = shape, density
        self.scale = temperature/gf1.temperature(gf1.TD_PEAK, 0.5)[0] if temperature > 0.0 else 1.0

    def at(self, x):
        """Every species' ( density at the midplane, its slope, T in J, its slope ), and omega."""
        ne, dne = profile(gf1.electron_density, x, self.density)
        nc, dnc = profile(gf1.carbon_density, x, self.density)
        out = {}
        for name, n, dn, peak, factor in (("electron", ne, dne, gf1.TE_PEAK, 1.0), ("carbon", nc, dnc, gf1.TC_PEAK, 1.0),
                                          ("deuterium", ne - 6.0*nc, dne - 6.0*dnc, gf1.TD_PEAK, self.scale)):
            t, dt = profile(lambda at: gf1.temperature(peak, at), x)
            out[name] = (n, dn, factor*QE*t, factor*QE*dt)
        return out, profile(gf1.omega, x)

    def charge(self, x, R, B, R0, Bmid, phi, fraction):
        """log( positive charge ) - log( electrons ) at nodes, each its own x:
        fraction of the deuterium f, the rest the closure case's Maxwellian. It
        falls with phi all the way."""
        species, (omega, _) = self.at(x)
        swirl = 0.5*omega**2*(R**2 - R0**2)
        n, _, t, _ = species["deuterium"]
        plus = fraction*n*np.maximum(self.shape.moments(B/Bmid, (QE*phi - MASS["deuterium"]*swirl)/t)[0], 1.0e-280)
        t = t/self.scale
        plus = plus + (1.0 - fraction)*n*np.exp((-QE*phi + MASS["deuterium"]*swirl)/t)
        n, _, t, _ = species["carbon"]
        plus = plus + 6.0*n*np.exp((-6.0*QE*phi + MASS["carbon"]*swirl)/t)
        n, _, t, _ = species["electron"]
        return np.log(plus) - np.log(n) - (QE*phi + MASS["electron"]*swirl)/t

    def neutral(self, x, lines, slopes, start, fraction):
        """phi, V, and its psi_n-slope at each line's own node: lines is ( R, B,
        R_0, B_mid ) and slopes theirs. The half z >= 0 alone, the other its mirror."""
        half = lines[0].shape[1]//2
        shape = lines[0][:, half:].shape

        def nodes(which):
            return [np.broadcast_to(v[:, half:] if v.ndim == 2 else v[:, None], shape).ravel() for v in which]
        x, given, slopes = np.broadcast_to(x[:, None], shape).ravel(), nodes(lines), nodes(slopes)
        phi = np.zeros(x.size) if start is None else start[:, half:].ravel().copy()
        low, high, gap = np.full(x.size, -1.0e5), np.full(x.size, 5.0e4), np.zeros(x.size)
        by_phi, at, step = np.zeros(x.size), np.arange(x.size), 5.0
        for _ in range(80):
            pair = [self.charge(x[at], *(v[at] for v in given), phi[at] + d, fraction) for d in (0.0, step)]
            gap[at], by_phi[at] = pair[0], (pair[1] - pair[0])/step
            low[at], high[at] = np.where(pair[0] > 0.0, phi[at], low[at]), np.where(pair[0] > 0.0, high[at], phi[at])
            at = at[np.abs(pair[0]) > 1.0e-8]
            if at.size == 0:
                break
            with np.errstate(divide="ignore", invalid="ignore"):
                trial = phi[at] - gap[at]/by_phi[at]
            phi[at] = np.where((trial > low[at]) & (trial < high[at]), trial, 0.5*(low[at] + high[at]))
        d = 1.0e-5
        ends = [self.charge(x + h, *(v + h*dv for v, dv in zip(given, slopes)), phi, fraction) for h in (d, -d)]
        slope = -(ends[0] - ends[1])/(2.0*d)/by_phi

        def whole(v):
            v = v.reshape(shape)
            return np.concatenate([v[:, :0:-1], v], axis=1)
        return whole(phi), whole(slope), float(np.max(np.abs(gap)))

    def cells(self, x, Bmid, dBmid, degree, refine):
        """The deuterium's f as resolve()'s 'numerical': cells, values and slopes a surface."""
        import meq
        species, _ = self.at(x)
        n, dn, t, dt = species["deuterium"]
        sides, levels = self.shape.mesh(refine)
        nodes = np.asarray(meq.distribution_nodes(degree))
        low, high = np.repeat(sides[:-1], levels.size - 1), np.repeat(sides[1:], levels.size - 1)
        floor, ceiling = np.tile(levels[:-1], sides.size - 1), np.tile(levels[1:], sides.size - 1)
        edge = lambda l, y: l + y*(self.shape.top(l) - l)          # noqa: E731
        six = np.stack([low, high, edge(low, floor), edge(high, floor), edge(low, ceiling), edge(high, ceiling)], axis=1)
        l = (low[:, None] + (high - low)[:, None]*nodes)[:, :, None]
        under, over = (six[:, k][:, None] + (six[:, k + 1] - six[:, k])[:, None]*nodes for k in (2, 4))
        e = under[:, :, None] + (over - under)[:, :, None]*nodes
        phi, by_e, by_l = self.shape(np.broadcast_to(l, e.shape), np.clip((e - l)/(self.shape.top(l) - l), 0.0, 1.0), True)
        size = (n*(MASS["deuterium"]/(2.0*t))**1.5)[:, None, None, None]
        rt, rb, rn = ((a/b)[:, None, None, None] for a, b in ((dt, t), (dBmid, Bmid), (dn, n)))
        scaled = np.concatenate([np.multiply.outer(t/Bmid, six[:, :2]), np.multiply.outer(t, six[:, 2:])], axis=2)
        return {"degree": degree, "open_below": [bool(at == 0.0) for at in floor], "cells": scaled, "values": size*phi,
                "slopes": size*((rn - 1.5*rt)*phi - rt*e*by_e - (rt - rb)*l*by_l)}


def show_shape(args):
    state, table = read_state(args.source, args.python)
    shape = Shape(state, table)
    volume = 2.0*np.pi*np.outer(state["x"]**2*np.diff(state["x_f"]), np.diff(state["xi_f"]))
    f, x2, xi2 = state["f"]*volume, state["x"][:, None]**2, state["xi"][None, :]**2
    own = np.array([f.sum(), 2.0*(f*x2*xi2).sum(), (f*x2*(1.0 - xi2)).sum()])
    middle = shape.moments(1.0, 0.0)
    print("at the midplane, n, p_par, p_perp in n_D and n_D T_i:\n  mirrorfp's own sums ", own,
          "\n  the same f here     ", middle, "\n  one less            ", middle/own - 1.0)
    print("  doubled points      ", shape.moments(1.0, 0.0, (96, 64))/middle - 1.0)
    print("along the line, against the closure's table: z, B/B_mid, chi, n, p_par, p_perp over the table's")
    for k in range(0, table["b"].size, 4):
        got = shape.moments(table["b"][k], table["chi"][k])/middle[0]
        says = np.array([table["n"][k], 2.0*table["p_par"][k], 2.0*table["p_perp"][k]])
        print("  %.3f %.3f %6.3f  " % (table["z"][k], table["b"][k], table["chi"][k]), " ".join("%.4f" % r for r in got/says))
    return 0


def solve(args):
    import meq
    state, table = read_state(args.source, args.python)
    plasma = Plasma(Shape(state, table), args.density, args.temperature)
    base = os.path.join(HERE, "cases", "closure")
    with open(os.path.join(base, "meq.toml"), "rb") as handle:
        config = tomllib.load(handle)
    config["source"].pop("anisotropy")
    config["discretisation"].update(PolynomialDegree=args.order, Tau=args.tau, TauScaling="diffusion")
    out = os.path.abspath(args.out or meqpaths.runs("geq-benchmark", "distribution"))
    os.makedirs(out, exist_ok=True)
    os.chdir(out)
    mesh = os.path.join(out, "mirror.msh")
    config["mesh"]["File"] = mesh
    if not os.path.exists(mesh):
        raise SystemExit(f"distribution_case.py: no mesh; meq-run --mesh-only the closure case and copy it to {mesh}")
    # Faces where gf1.py's taper joins, and closer towards the labels, where it is cubic.
    edge = np.array([0.0, 0.01, 0.03, 0.06])
    faces = np.concatenate([edge, np.linspace(0.1, 0.9, args.cells + 1), 1.0 - edge[::-1]])
    x = np.asarray(meq.transport_nodes(list(faces), args.degree))
    session = meq.Session.from_dict(config, base_dir=base, mesh_ready=True, output_lines=list(x),
                                    band_psi_nodes=17, band_sigma_nodes=17, band_sigma_domains=2)
    species, (omega, domega) = plasma.at(x)
    band = lambda value, slope: meq.BandTable(list(x), value, slope)                 # noqa: E731
    start, before = None, None
    clock = time.perf_counter()
    fractions = [k/args.ramp for k in range(1, args.ramp)] + [1.0]*args.passes
    for turn, fraction in enumerate(fractions):
        snap = session.snapshot()
        lines = snap.lines(output=True)
        span = snap.psi_boundary - snap.psi_inner
        lines = {**{k: np.array(lines[k]) for k in ("R", "Z", "B")},
                 **{k: np.array(lines[k + "_dpsi"])*span for k in ("dR", "dZ", "dB")}}
        if turn > 0:
            # The answer overshoots what it is given by about half: under-relaxed.
            lines = {k: args.relax*v + (1.0 - args.relax)*before[k] for k, v in lines.items()}
        before = lines
        middle = np.argmin(np.abs(lines["Z"][0]))
        if np.max(np.abs(lines["Z"][:, middle])) > 1.0e-9:
            raise SystemExit("distribution_case.py: the lines have no node on z = 0")
        crossing, dcrossing = lines["R"][:, middle], lines["dR"][:, middle]
        Bmid, dBmid = lines["B"][:, middle], lines["dB"][:, middle]
        phi, slope, left = plasma.neutral(x, (lines["R"], lines["B"], crossing, Bmid),
                                          (lines["dR"], lines["dB"], dcrossing, dBmid), start, fraction)
        value, dvalue = meq.potential_on_heights(lines["Z"], lines["dZ"], phi, slope, -1.5, 1.5, args.heights)
        found = time.perf_counter() - clock
        held = {"faces": list(faces), "degree": args.degree, "heights": (-1.5, 1.5), "potential": band(value, dvalue),
                "rotation": band(omega, domega), "midplane_radius": band(crossing, dcrossing), "field_nodes": args.field_nodes,
                "potential_nodes": args.potential_nodes}
        given = {name: {"maxwellians": [{"density": band(*species[name][:2]), "temperature": band(*species[name][2:])}]}
                 for name in ("electron", "carbon")}
        given["deuterium"] = {"numerical": plasma.cells(x, Bmid, dBmid, args.order_f, args.refine)}
        if fraction < 1.0:
            n, dn, t, dt = species["deuterium"]
            for key in ("values", "slopes"):
                given["deuterium"]["numerical"][key] = fraction*given["deuterium"]["numerical"][key]
            given["deuterium"]["maxwellians"] = [{"density": band((1.0 - fraction)*n, (1.0 - fraction)*dn),
                                                  "temperature": band(t/plasma.scale, dt/plasma.scale)}]
        session.resolve(species=given, held=held)
        print(f"  phi in {found:.1f} s, MEQ in {time.perf_counter() - clock - found:.1f} s")
        clock = time.perf_counter()
        snap = session.snapshot()
        said, now = snap.held_lines, snap.lines(output=True)
        moved = float(np.max(np.abs(now["R"][:, middle] - crossing)))
        print(f"pass {turn}, {fraction:.2f} of f: {snap.newton_iterations} steps, psi_inner {snap.psi_inner:.9e} psi_bnd {snap.psi_boundary:.9e};"
              f" R_0 moves {moved:.2e} m; phi's own charge {left:.1e}; residual charge {np.max(said['residual_charge'][(x > 0.05) & (x < 0.95)]):.2e};"
              f" Delta {np.min(said['delta_low']):.4f} to {np.max(said['delta_high']):.4f};"
              f" mirror margin {np.min(said['mirror_margin']):.3f}; B_mid {np.min(now['B'][:, middle]):.4f};"
              f" read below its edge {max(np.max(v) for v in said['continuation'].values()):.2f}", flush=True)
        if args.verbose:
            print(np.array2string(np.stack([x, said["residual_charge"], said["residual_charge_z"], said["delta_low"],
                                            said["mirror_margin"]], axis=1), precision=4, suppress_small=True))
        start = phi
        if fraction == 1.0 and moved < args.tolerance:
            break
    np.savez(os.path.join(out, "answer.npz"), x=x, phi=start, **{k: before[k] for k in ("R", "Z", "B")})
    session.write()
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("what", choices=("shape", "solve"))
    parser.add_argument("--source", default=meqpaths.sibling("mirrorfp"), help="mirrorfp's checkout")
    parser.add_argument("--python", default=sys.executable, help="a Python mirrorfp runs in")
    parser.add_argument("--density", type=float, default=DENSITY)
    parser.add_argument("--temperature", type=float, default=0.0, help="eV, the deuterium's at psi_n = 1/2; 0 is cases/gf1's")
    parser.add_argument("--order", type=int, default=2, help="MEQ's k")
    parser.add_argument("--tau", type=float, default=10.0)
    parser.add_argument("--cells", type=int, default=8, help="the transport grid's, between the tapers")
    parser.add_argument("--degree", type=int, default=3, help="the transport grid's")
    parser.add_argument("--order-f", type=int, default=3, help="f's degree on a cell")
    parser.add_argument("--refine", type=int, default=1, help="of f's mesh")
    parser.add_argument("--field-nodes", type=int, default=65, help="the pressure table's, in B")
    parser.add_argument("--potential-nodes", type=int, default=17, help="the pressure table's, in U")
    parser.add_argument("--heights", type=int, default=129)
    parser.add_argument("--passes", type=int, default=12)
    parser.add_argument("--relax", type=float, default=0.67, help="of the lines, pass to pass")
    parser.add_argument("--ramp", type=int, default=1, help="solves from the Maxwellian deuterium to f")
    parser.add_argument("--tolerance", type=float, default=1.0e-6, help="m, R_0's last move")
    parser.add_argument("--verbose", action="store_true", help="each line's charge, Delta and mirror margin")
    parser.add_argument("--out")
    args = parser.parse_args()
    return {"shape": show_shape, "solve": solve}[args.what](args)


if __name__ == "__main__":
    sys.exit(main())
