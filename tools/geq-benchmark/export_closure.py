#!/usr/bin/env python
"""geq ON GF1 WITH A mirrorfp CLOSURE, HELD: ANISOTROPY-PLAN.md AN-6c and AN-6d.

cases/gf1/geq_gf1.py's machine, labels and tapered plasma, its deuterium
replaced by the pressures of a mirrorfp closure table through geq's
KineticClosure. What makes it one equation that two codes can solve
(ANISOTROPY-PLAN.md, The problem the race holds fixed):

  B_mid( psi_n ), Z_thr( psi_n ) and the psi_n map  held, off the isotropic
        answer, and refreshed by nobody;
  B in Delta = mu0 ( p_par - p_perp )/B^2           the iterate's own;
  smooth_delta                                      off;
  the rearrangement                                 the divergence form.

The table's shape is read in the local n_D T_i's units (local_amplitude), so
that --density moves the whole plasma, closure included. --fraction w poses
w of the closure beside 1 - w of the Maxwellian deuterium; more than one is a
chain, each from the last.

PRINTED for each: Delta's range over the plasma, the least of 1 + Delta, which
is zero where the operator stops being elliptic (section AN-6a), the least B at
z = 0, and the largest | Delta | at each label and at the box's end, which
MEQ's support needs small. WRITTEN to --out, one .npz a solve: psi, the grid,
the labels, and the held maps.

    PYTHONPATH=<freegs4e at its tip>:<geq>/src \\
    tools/freegs4e-benchmark/venv/bin/python tools/geq-benchmark/export_closure.py \\
        --table <mirrorfp>/refs/gf1_0p2e20_voltage_closure_iter3.npz --density 0.2e20 --grid 129

--tables N writes the held closure as MEQ is to read it (AN-6e), beside the
solves: mu0 ( p_par - p_perp ), in T^2, and the pressure bracket
dp_par/dpsi_N at fixed ( E, mu ), in Pa, on N + 1 nodes in psi_n by N + 1 in
| z |, geq's own functions evaluated there and not a copy of them. With the maps
held neither reads R or B. In | z |, because the closure is a function of the
distance from z = 0 with a slope there: a corner across z = 0. The table's error is a bicubic spline's through every
other node, at the nodes it left out, halved cells after halved cells.

A 129^2 solve is a second or two, 257^2 five, 513^2 a minute.
"""

import argparse
import os
import sys
import time

import numpy as np
from scipy.interpolate import RectBivariateSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, os.path.join(HERE, "cases", "gf1"))
import meqpaths                                                  # noqa: E402
import geq_gf1                                                   # noqa: E402
from freegs4e.jtor import ProfilesCentrifugalMirror              # noqa: E402
from geq.kinetic_closure import KineticClosure, mu0              # noqa: E402

MAPS = 129                # nodes in psi_n of the held maps


class Fraction:
    """w of a closure, and of what it replaces."""

    def __init__(self, closure, w):
        self.closure, self.w, self.species_name = closure, w, closure.species_name

    def get_delta(self, *at):
        return self.w * self.closure.get_delta(*at)

    def get_dp_par_dpsin(self, *at):
        return self.w * self.closure.get_dp_par_dpsin(*at)

    def get_fast_fraction(self, *at):
        return self.w * self.closure.get_fast_fraction(*at)


def isotropic(grid, density, rtol, output):
    """geq_gf1.main()'s solve, and what it was made of: ( eq, profiles,
    machine_psi, solve_equilibrium()'s keywords )."""
    kept = []
    solve = geq_gf1.solve_equilibrium

    def keep(eq, profiles, machine_psi, **options):
        result = solve(eq, profiles, machine_psi, **options)
        kept.append((eq, profiles, machine_psi, options))
        return result
    geq_gf1.N, geq_gf1.NE_PEAK, geq_gf1.RTOL, geq_gf1.OUTPUT = grid, density, rtol, output
    geq_gf1.solve_equilibrium = keep
    try:
        geq_gf1.main()
    finally:
        geq_gf1.solve_equilibrium = solve
    return kept[0]


def held(table, eq):
    """The closure on ``eq``'s plasma, its three maps ``eq``'s from here on."""
    closure = KineticClosure.from_equilibrium(table, eq, local_amplitude=True)
    middle = int(np.argmin(np.abs(eq.Z[0])))
    R = eq.R[:, middle]
    label = (eq.psiRZ(R, 0.0 * R) - eq.psi_axis) / (eq.psi_bndry - eq.psi_axis)
    field = np.hypot(eq.Br(R, 0.0 * R), eq.Bz(R, 0.0 * R))
    near = (label >= -0.02) & (label <= 1.02)
    order = np.argsort(label[near])
    psi_n = np.linspace(0.0, 1.0, MAPS)
    B_mid = np.interp(psi_n, label[near][order], field[near][order])
    Z_thr = np.full(MAPS, closure.z_thr_ref)
    closure.freeze_field(psi_n, B_mid)
    closure.freeze_geometry(psi_n, Z_thr)
    return closure, {"psi_n": psi_n, "B_mid": B_mid, "Z_thr": Z_thr}


def report(eq, closure, w):
    label = (eq.psi() - eq.psi_axis) / (eq.psi_bndry - eq.psi_axis)
    B = np.hypot(eq.Br(eq.R, eq.Z), eq.Bz(eq.R, eq.Z))
    plasma = (label > 0.0) & (label < 1.0)
    delta = w * closure.get_delta(label, eq.R, eq.Z, B)
    p = closure.get_pressures_RZ(label, eq.R, eq.Z, B)
    middle = int(np.argmin(np.abs(eq.Z[0])))
    size = np.abs(delta)

    def largest(where):
        return float(np.max(size[where])) if np.any(where) else 0.0
    end = np.zeros_like(plasma)
    end[:, 0] = plasma[:, 0]
    print(f"  Delta {np.min(delta[plasma]):+.4f} to {np.max(delta[plasma]):+.4f}, least 1 + Delta "
          f"{np.min(1.0 + delta[plasma]):+.3f}, least mu0 ( p_par - p_perp ) "
          f"{w * mu0 * np.min((p['p_par'] - p['p_perp'])[plasma]):+.4f} T^2, least B at z = 0 "
          f"{np.min(B[:, middle][plasma[:, middle]]):.4f} T; | Delta | within 0.02 of the labels "
          f"{largest(plasma & (label < 0.02)):.1e} and {largest(plasma & (label > 0.98)):.1e}, at the end "
          f"{largest(end):.1e}", flush=True)


def tabulated(closure, eq, count):
    """( psi_n, z, { name: the closure's own values } ) on count + 1 nodes by
    count + 1, z from 0 to the grid's end."""
    psi_n = np.linspace(0.0, 1.0, count + 1)
    z = np.linspace(0.0, eq.Zmax, count + 1)
    label, height = np.meshgrid(psi_n, z, indexing="ij")
    p = closure.get_pressures_RZ(label, None, height, None)
    return psi_n, z, {"pressure": mu0 * (p["p_par"] - p["p_perp"]),
                      "bracket": closure.get_dp_par_dpsin(label, None, height, None)}


def table_errors(psi_n, z, tables, strides=(8, 4, 2)):
    """For each table, the largest error of the bicubic spline through every
    stride-th node, over the table's largest value."""
    out = {}
    for name, values in tables.items():
        out[name] = [float(np.max(np.abs(RectBivariateSpline(psi_n[::s], z[::s], values[::s, ::s])(psi_n, z)
                                         - values)) / np.max(np.abs(values))) for s in strides]
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--table", required=True, help="a mirrorfp closure .npz")
    parser.add_argument("--density", type=float, default=1.0e20, help="the peak n_e at z = 0, m^-3")
    parser.add_argument("--grid", type=int, default=129, help="N of the N x N grid, 4m + 1")
    parser.add_argument("--fraction", type=float, nargs="+", default=[1.0])
    parser.add_argument("--tables", type=int, metavar="N", help="write the held tables, N a multiple of 8")
    parser.add_argument("--rtol", type=float, default=1.0e-9)
    parser.add_argument("--maxits", type=int, default=400)
    parser.add_argument("--out", default=str(meqpaths.runs("geq-benchmark", "closure")))
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    stem = f"{os.path.splitext(os.path.basename(args.table))[0]}-{args.density:.1e}-{args.grid}"

    eq, profiles, machine_psi, options = isotropic(args.grid, args.density, args.rtol,
                                                   os.path.join(args.out, f"{stem}-isotropic.npz"))
    closure, maps = held(args.table, eq)
    if args.tables:
        psi_n, z, tables = tabulated(closure, eq, args.tables)
        errors = table_errors(psi_n, z, tables)
        for name, found in errors.items():
            print(f"table {name}: largest {np.max(np.abs(tables[name])):.4e}; error on "
                  + ", ".join(f"{args.tables // s} cells {e:.1e}" for s, e in zip((8, 4, 2), found)))
        np.savez(os.path.join(args.out, f"{stem}-tables.npz"), psi_n=psi_n, z=z, **tables)
    print("the whole closure at the isotropic answer's B:")
    report(eq, closure, 1.0)
    for w in args.fraction:
        posed = ProfilesCentrifugalMirror(all_species=profiles.all_species, anisotropy=Fraction(closure, w),
                                          aniso_divergence_form=True)
        started = time.perf_counter()
        try:
            geq_gf1.solve_equilibrium(eq, posed, machine_psi, **{**options, "maxits": args.maxits})
        except RuntimeError as error:
            print(f"fraction {w}: no answer after {time.perf_counter() - started:.1f} s: {error}")
            return 1
        print(f"fraction {w}: converged to {args.rtol:g} in {time.perf_counter() - started:.1f} s")
        report(eq, closure, w)
        np.savez(os.path.join(args.out, f"{stem}-{w}.npz"), psi=np.asarray(eq.psi()), R=np.asarray(eq.R),
                 Z=np.asarray(eq.Z), psi_axis=eq.psi_axis, psi_bndry=eq.psi_bndry, **maps)
    return 0


if __name__ == "__main__":
    sys.exit(main())
