#!/usr/bin/env python3
"""How many elements the inner extension's room spans on a mirror's midplane.

    width_cells.py --config examples/mirror-rotating.toml mesh-0.1.msh mesh-0.05.msh ...

THE ROOM is the vacuum gap between the inner label and the axis, in the
box's flux label Psi (0 at the outer label, 1 at the inner one): from Psi = 1
at [boundary.electrode] to the axis's Psi_ax,vac = -psi_bnd/(psi_inner -
psi_bnd), psi = 0 on R = 0, every psi the filament coils' vacuum field. The
inner extension's width is the fraction f of it, w_in = f (Psi_ax,vac - 1)
(SMOOTH-LABEL-EXTENSION-PLAN.md, the backstop's inner width).

On the line z = +1e-9 (just above the midplane, so a mesh with edges on z = 0
is read from one side), each mesh's elements are cut by the segments
[0, R_inner] (the gap) and [R(1 + w_in), R_inner] for each f. Printed per
segment: the elements it enters, and the cells it spans (the sum over those
elements of the overlap over the element's own chord on the line).

With --outer-cells N ..., the outer label instead: for each N the width w in
Psi whose segment [R_outer, R(-w)] on the midplane spans N cells of the first
mesh -- the vacuum's Psi, so the solved ramp's span is about N -- for
[source.extension] MinimumWidth (SMOOTH-LABEL-EXTENSION-PLAN.md section 2).

Reads the coils from the configuration's [[coils]] (FilamentsR x FilamentsZ
filaments at the cell midpoints, as Coils.cpp places them) and its labels from
[boundary.electrode] and [boundary.limiter]. The mesh is gmsh's, through the
gmsh module.
"""
import argparse
import math
import tomllib

import gmsh
from scipy.special import ellipe, ellipk
from scipy.optimize import brentq


def filaments(cfg):
    out = []
    for coil in cfg["coils"]:
        nr, nz = coil.get("FilamentsR", 1), coil.get("FilamentsZ", 1)
        r0, z0 = coil["CentreR"] - coil["HalfWidth"], coil["CentreZ"] - coil["HalfHeight"]
        dr, dz = 2 * coil["HalfWidth"] / nr, 2 * coil["HalfHeight"] / nz
        current = coil["Current"] / (nr * nz)
        for i in range(nr):
            for j in range(nz):
                out.append((r0 + (i + 0.5) * dr, z0 + (j + 0.5) * dz, current))
    return out


def psi(fils, r, z):
    """The loops' poloidal flux per radian, up to mu0/(2 pi), which cancels in Psi."""
    if r == 0.0:
        return 0.0
    total = 0.0
    for a, zc, current in fils:
        m = 4 * a * r / ((a + r) ** 2 + (z - zc) ** 2)
        k = math.sqrt(m)
        total += current * math.sqrt(a * r) / k * ((1 - m / 2) * ellipk(m) - ellipe(m))
    return total


def chords(path, z):
    """Each element's interval [lo, hi] on the line Z = z, where it has one."""
    gmsh.open(path)
    tags, coords, _ = gmsh.model.mesh.getNodes()
    where = {t: (coords[3 * i], coords[3 * i + 1]) for i, t in enumerate(tags)}
    out = []
    types, _, nodes = gmsh.model.mesh.getElements(2)
    for kind, flat in zip(types, nodes):
        _, _, _, count, _, _ = gmsh.model.mesh.getElementProperties(kind)
        corners = 3 if count in (3, 6, 10) else 4
        for e in range(0, len(flat), count):
            pts = [where[flat[e + c]] for c in range(corners)]
            cuts = []
            for c in range(corners):
                (r1, z1), (r2, z2) = pts[c], pts[(c + 1) % corners]
                if (z1 - z) * (z2 - z) < 0:
                    cuts.append(r1 + (z - z1) * (r2 - r1) / (z2 - z1))
            if len(cuts) >= 2:
                out.append((min(cuts), max(cuts)))
    return out


def span(intervals, a, b):
    entered, cells = 0, 0.0
    for lo, hi in intervals:
        overlap = min(hi, b) - max(lo, a)
        if overlap > 0:
            entered += 1
            cells += overlap / (hi - lo)
    return entered, cells


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--config", required=True)
    p.add_argument("--fractions", nargs="+", type=float, default=[1 / 3, 1 / 2])
    p.add_argument("--outer-cells", nargs="+", type=float, default=[],
                   help="the widths past the outer label spanning these many cells of the first mesh")
    p.add_argument("meshes", nargs="+")
    args = p.parse_args()
    with open(args.config, "rb") as f:
        cfg = tomllib.load(f)
    fils = filaments(cfg)
    inner = cfg["boundary"]["electrode"]
    outer = cfg["boundary"]["limiter"]
    psi_in, psi_bnd = psi(fils, inner["R"], inner["Z"]), psi(fils, outer["R"], outer["Z"])
    label = lambda r: (psi(fils, r, 0.0) - psi_bnd) / (psi_in - psi_bnd)
    axis = label(0.0)
    print(f"vacuum: Psi_ax,vac = {axis:.6f}, room Psi_ax,vac - 1 = {axis - 1:.6f}")
    if args.outer_cells:
        gmsh.initialize()
        gmsh.option.setNumber("General.Terminal", 0)
        intervals = chords(args.meshes[0], 1e-9)
        gmsh.finalize()
        far = max(hi for _, hi in intervals)
        for n in args.outer_cells:
            end = brentq(lambda r: span(intervals, outer["R"], r)[1] - n, outer["R"] + 1e-9, far)
            w = -label(end)
            e, c = span(intervals, outer["R"], end)
            print(f"outer: {n:g} cells of {args.meshes[0]} end at R = {end:.5f} m "
                  f"({end - outer['R']:.5f} m past the label), w = {w:.6f} in the vacuum's Psi ({e} elements entered)")
        return
    ends = {}
    for f in args.fractions:
        target = 1 + f * (axis - 1)
        ends[f] = brentq(lambda r: label(r) - target, 1e-9, inner["R"])
        print(f"f = {f:.4g}: w_in = {f * (axis - 1):.6f}, the extension's end on the midplane R = {ends[f]:.5f} m "
              f"({inner['R'] - ends[f]:.5f} m inside the label)")
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    header = "mesh | gap [0, R_in]: elements, cells | " + " | ".join(
        f"w_in at f = {f:.3g}: elements, cells" for f in args.fractions)
    print(header)
    for path in args.meshes:
        intervals = chords(path, 1e-9)
        row = [path]
        e, c = span(intervals, 0.0, inner["R"])
        row.append(f"{e}, {c:.2f}")
        for f in args.fractions:
            e, c = span(intervals, ends[f], inner["R"])
            row.append(f"{e}, {c:.2f}")
        print(" | ".join(row))
    gmsh.finalize()


if __name__ == "__main__":
    main()
