"""A box mirror's open field lines and their derivatives across lines, from any
field that answers psi, B_R and B_Z at points: race_lines.py's extraction, the same
for geq's equilibrium and for MEQ's.

A line is put on its level by Newton in R at fixed Z, on 2 PANELS + 1 heights
between the ends; its lengths and V' = 2 pi int dZ/| B_Z | (g = 0, plane ends) are
integrals of splines along Z, split at z = 0, where a closure's field has a corner.
An across-line derivative is a fourth-order difference of five such lines STEP of
psi_n apart, one-sided at the plasma's two edges, where the source may jump: at
second order the inner edge's dR/dpsi is 4e-4 off, geq's and MEQ's alike
(MEASUREMENTS.md M-825; dR_mid/dpsi is 1/( R B_Z ), which says so). Every
derivative is per unit psi, at fixed s, as Snapshot.lines() has them.
"""

import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline


def nodes(count):
    """meq::mirrorNodes(): Chebyshev-Gauss-Lobatto on each half, sharing 0."""
    half = np.sin(0.5*np.pi*np.linspace(0.0, 1.0, (count + 1)//2))**2
    return np.concatenate([half - 1.0, half[1:]])


def extract(field, start, psi_inner, psi_outer, lines, count, edge, step=0.004, panels=64):
    """`field( R, Z )` gives psi, B_R, B_Z on flat arrays; `start( psi_n, Z )` a
    line's R to begin from. Returns the family's columns."""
    s = nodes(count)
    span = psi_outer - psi_inner
    levels = np.linspace(0.0, 1.0, lines)
    inner, outer = levels == 0.0, levels == 1.0
    offsets = np.where(inner[:, None], [0.0, 1.0, 2.0, 3.0, 4.0],
                       np.where(outer[:, None], [0.0, -1.0, -2.0, -3.0, -4.0], [0.0, 1.0, -1.0, 2.0, -2.0]))
    one_sided = np.array([-25.0, 48.0, -36.0, 16.0, -3.0])/12.0
    weights = np.where(inner[:, None], one_sided,
                       np.where(outer[:, None], -one_sided, np.array([0.0, 8.0, -8.0, -1.0, 1.0])/12.0))/(step*span)
    every = (levels[:, None] + step*offsets).ravel()
    height = np.linspace(-edge, edge, 2*panels + 1)
    R = np.array([start(level, height) for level in every])
    Z = np.broadcast_to(height, R.shape)
    target = (psi_inner + span*every)[:, None]

    def at(r, z):
        return [np.asarray(v, dtype=float).reshape(r.shape) for v in field(r.ravel(), z.ravel())]

    for _ in range(12):
        psi, bR, bZ = at(R, Z)
        move = (psi - target)/(R*bZ)
        R = R - move
        if np.max(np.abs(move)) < 1.0e-11:
            break
    _, bR, bZ = at(R, Z)

    volume, middle, radius, place = [], R[:, panels], [], []
    for r, slope, b in zip(R, bR/bZ, bZ):
        total, at_s = 0.0, []
        for part, share in ((slice(0, panels + 1), 1.0 + s[s < 0.0]), (slice(panels, None), s[s >= 0.0])):
            z = height[part]
            total += 2.0*np.pi*CubicSpline(z, 1.0/np.abs(b[part])).integrate(z[0], z[-1])
            speed = CubicSpline(z, np.sqrt(1.0 + slope[part]**2))
            along = speed.antiderivative()
            whole = along(z[-1])
            found = np.interp(share*whole, along(z), z)
            for _ in range(4):
                found = found - (along(found) - share*whole)/speed(found)
            at_s.append(np.clip(found, z[0], z[-1]))
        at_s = np.concatenate(at_s)
        volume.append(total)
        place.append(at_s)
        radius.append(CubicHermiteSpline(height, r, slope)(at_s))
    radius, place = np.array(radius), np.array(place)
    _, bR, bZ = at(radius, place)
    one = {k: np.reshape(v, (lines, 5) + np.shape(v)[1:])
           for k, v in dict(Vp=np.array(volume), Rmid=middle, R=radius, Z=place, B=np.hypot(bR, bZ)).items()}

    def across(key):
        return np.einsum("li,li...->l...", weights, one[key])

    return dict(s=s, psi_n=levels, Vpp=across("Vp"), Rmidp=across("Rmid"), dR=across("R"), dB=across("B"),
                **{k: v[:, 0] for k, v in one.items()})


def contour_start(R, Z, psi_n):
    """`start` from psi_n on a grid ( R, Z ), by contourpy as geq.utils has it."""
    from contourpy import contour_generator
    generator = contour_generator(x=R, y=Z, z=psi_n, quad_as_tri=True)

    def start(level, height):
        contour = max(generator.lines(level), key=len)
        contour = contour[np.argsort(contour[:, 1])]
        return np.interp(height, contour[:, 1], contour[:, 0])
    return start


def from_geq(eq, lines, count, edge, **sizes):
    """geq's equilibrium: its bicubic spline and its coils. ITS FOUR CORNER NODES ARE
    REPLACED FIRST: freegs4e's boundary integral is wrong there (race_geq.py leaves
    them out of its error), the inner line passes within a cell of two of them, and
    each is taken from the cubic through its four neighbours along R."""
    from scipy.interpolate import RectBivariateSpline
    plasma = np.array(eq.plasma_psi)
    for j in (0, -1):
        plasma[0, j] = 4.0*plasma[1, j] - 6.0*plasma[2, j] + 4.0*plasma[3, j] - plasma[4, j]
        plasma[-1, j] = 4.0*plasma[-2, j] - 6.0*plasma[-3, j] + 4.0*plasma[-4, j] - plasma[-5, j]
    spline = RectBivariateSpline(eq.R[:, 0], eq.Z[0, :], plasma)

    def field(R, Z):
        return (spline(R, Z, grid=False) + eq.tokamak.psi(R, Z), -spline(R, Z, dy=1, grid=False)/R + eq.tokamak.Br(R, Z),
                spline(R, Z, dx=1, grid=False)/R + eq.tokamak.Bz(R, Z))

    start = contour_start(eq.R, eq.Z, (eq.psi() - eq.psi_axis)/(eq.psi_bndry - eq.psi_axis))
    return extract(field, start, eq.psi_axis, eq.psi_bndry, lines, count, edge, **sizes)


def from_meq(eq, lines, count, edge, **sizes):
    """A solved meq.Equilibrium: psi* and B where the .nc's grid reads them."""
    def field(R, Z):
        found = eq.at(R, Z)
        return found["psi"], found["B_R"], found["B_Z"]

    labels = eq.attributes()
    inner, outer = float(labels["psi_axis"]), float(labels["psi_boundary"])
    R, Z = np.meshgrid(np.linspace(0.02, 0.63, 65), np.linspace(-edge, edge, 65), indexing="ij")
    start = contour_start(R, Z, (eq.at(R, Z)["psi"] - inner)/(outer - inner))
    return extract(field, start, inner, outer, lines, count, edge, **sizes)
