"""A PROXY RUN'S DELIVERED MISS, SPLIT (MEASUREMENTS.md M-695): the run's
delivered V'<n_D> and L on its lines against the request -- MaNTA's 8-cell
initial state as its cellwise cubic (tests/data/manta-gf1-initial.dat), or
with --smooth the stand-in proxy.py's REQUEST=smooth asks for -- relative to
the request's largest, split exactly on every line into

    D - Ntilde = ( n_hat W_fit - Ntilde ) + n_hat ( W_line - W_fit )
               =   the rows' projection   +   the weight,

W_line = D/n_hat the band's line weight and W_fit the rows' fit, from the
probe file wfit.txt that MEQ_PROBE_WFIT writes; for L the weight is
I = Sum_t m_t N_t V_t (I_line = L/omega). The run is proxy.py's first Solve
with MEQ_PROBE_WFIT=<run>/wfit.txt.

--swap also solves the tied deuterium rows in 1-D (checked against MEQ's own
n_hat, printed) with W_line in place of W_fit everywhere, on the first two
knot intervals only, and beyond them only: which region's weight sets which
miss. W_line between the lines is each knot interval's polynomial through
its lines.

usage: split.py [--smooth] [--swap] RUN [RUN ...]"""
import os
import pathlib
import sys

import numpy

FIXTURE = pathlib.Path(__file__).resolve().parents[2] / "tests" / "data" / "manta-gf1-initial.dat"
CONTENT_SCALE, MOMENTUM_SCALE = 4.2540824288100614e+19, 0.0062272628562176245
K = 3
_rows = numpy.loadtxt(FIXTURE)
_x8, _v8 = _rows[:, 0].reshape(8, K + 1), _rows[:, 2:].reshape(8, K + 1, -1)
_coarse = numpy.linspace(0.0, 1.0, 9)
# The smooth stand-in: per variable the Chebyshev least-squares series of
# degree 15 through the 32 node values, no faces (M-695).
SMOOTH_DEGREE = 15
_series = [numpy.polynomial.chebyshev.Chebyshev.fit(_x8.ravel(), _v8.reshape(-1, _v8.shape[2])[:, j], SMOOTH_DEGREE,
                                                    domain=[0, 1]) for j in range(_v8.shape[2])]


def request(x, column):
    """MaNTA's 8-cell request, variable ``column``, its cellwise cubic at x."""
    x = numpy.asarray(x, float)
    cell = numpy.clip(numpy.searchsorted(_coarse, x, side="right") - 1, 0, 7)
    out = numpy.empty_like(x)
    for c in range(8):
        on = cell == c
        out[on] = numpy.polyval(numpy.polyfit(_x8[c], _v8[c, :, column], K), x[on])
    return out


def smooth(x, column):
    """The smooth stand-in for variable ``column`` at x."""
    return _series[column](numpy.asarray(x, float))


def hermite(knots, x):
    """The face-knot Hermite basis at x, BandProfile's layout."""
    out = numpy.zeros((x.size, 2 * knots.size))
    cell = numpy.clip(numpy.searchsorted(knots, x, side="right") - 1, 0, knots.size - 2)
    a, h = knots[cell], knots[cell + 1] - knots[cell]
    t, r = (x - a) / h, numpy.arange(x.size)
    out[r, 2 * cell] = 2 * t**3 - 3 * t**2 + 1
    out[r, 2 * cell + 1] = (t**3 - 2 * t**2 + t) * h
    out[r, 2 * cell + 2] = -2 * t**3 + 3 * t**2
    out[r, 2 * cell + 3] = (t**3 - t**2) * h
    return out


def tie_row(knots):
    """ContentSystem::innerSlopeTie(): knot 0's slope, not-a-knot at knot 1."""
    h0, h1 = knots[1] - knots[0], knots[2] - knots[1]
    w = numpy.zeros(2 * knots.size)
    w[:6] = [3 / h0, 1.0, -3 / h0 + 3 * h0 / h1**2, 2 * h0 / h1 + 2, -3 * h0 / h1**2, h0 / h1]
    return w


def quadrature(knots, order=12):
    g, gw = numpy.polynomial.legendre.leggauss(order)
    a, b = knots[:-1, None], knots[1:, None]
    return (a + (b - a) * 0.5 * (g + 1)).ravel(), ((b - a) * 0.5 * gw).ravel()


def per_interval(knots, x, y, degree=None):
    """Each knot interval's polynomial through its lines (of ``degree``, or
    through all of them), and the worst residual relative to max |y|."""
    polys, worst = [], 0.0
    for a, b in zip(knots[:-1], knots[1:]):
        on = (x >= a - 1e-14) & (x <= b + 1e-14)
        c = numpy.polynomial.polynomial.polyfit(x[on] - a, y[on], on.sum() - 1 if degree is None else degree)
        worst = max(worst, numpy.max(abs(numpy.polynomial.polynomial.polyval(x[on] - a, c) - y[on])) / abs(y).max())
        polys.append(c)

    def f(t):
        cell = numpy.clip(numpy.searchsorted(knots, t, side="right") - 1, 0, knots.size - 2)
        out = numpy.empty_like(t)
        for i, c in enumerate(polys):
            on = cell == i
            out[on] = numpy.polynomial.polynomial.polyval(t[on] - knots[i], c)
        return out
    return f, worst


def load(run):
    run = pathlib.Path(run)
    d = numpy.load(run / "delivered.npz")
    names = [str(s) for s in d["slot_names"]]
    slot = lambda f: d["first/slots"][names.index(f)]  # noqa: E731
    head = open(run / "wfit.txt").readline().split()
    i = head.index("masses")
    masses = {head[j]: float(head[j + 1]) for j in range(i + 1, len(head), 2)}
    probe = numpy.loadtxt(run / "wfit.txt")
    x = d["lines_x"]
    assert numpy.allclose(probe[:, 0], x, atol=1e-13), "the probe's lines are not the run's"
    column = {s: 2 + 3 * k for k, s in enumerate(masses)}
    D = d["first/content/deuterium"]
    assert numpy.allclose(probe[:, column["deuterium"]], D, rtol=1e-14), "the probe's delivered content is not the run's"
    nhat = {s: slot(f"n_hat_{s}") for s in masses}
    return dict(x=x, knots=d["knots"], D=D, L=d["first/angular_momentum"], nhat=nhat, omega=slot("omega"),
                dnhat=slot("dn_hat_dx_deuterium"), b=d["first/asked/deuterium"],
                Wfit=probe[:, column["deuterium"] + 1],
                Ifit=sum(masses[s] * nhat[s] * probe[:, column[s] + 2] for s in masses))


def split(r, req):
    out = {}
    for name, deliv, u, fit, col, scale in (("N_D", r["D"], r["nhat"]["deuterium"], r["Wfit"], 0, CONTENT_SCALE),
                                            ("L", r["L"], r["omega"], r["Ifit"], 1, MOMENTUM_SCALE)):
        asked = req(r["x"], col) * scale
        big = abs(asked).max()
        out[name] = dict(total=(deliv - asked) / big, projection=(u * fit - asked) / big,
                         weight=u * (deliv / u - fit) / big)
    return out


def rows_1d(knots, weight, b):
    """The tied deuterium rows int l_j n W dx = b_j in 1-D for a weight W."""
    xq, wq = quadrature(knots)
    H = hermite(knots, xq)
    M = H.T @ (wq[:, None] * weight(xq)[:, None] * H)
    rhs = b.copy()
    M[1], rhs[1] = tie_row(knots), 0.0
    return numpy.linalg.solve(M, rhs)


def main(argv):
    req = smooth if "--smooth" in argv else request
    for run in [a for a in argv if not a.startswith("--")]:
        r = load(run)
        x = r["x"]
        away, near = x >= 0.1, (x > 0) & (x < 0.1)
        print(os.path.basename(str(run).rstrip("/")))
        for name, s in split(r, req).items():
            print(f"  {name}: x >= 0.1 total {abs(s['total'][away]).max():.2e}, projection "
                  f"{abs(s['projection'][away]).max():.2e}, weight {abs(s['weight'][away]).max():.2e}; x = 0 total "
                  f"{s['total'][0]:+.2e}, projection {s['projection'][0]:+.2e}, weight {s['weight'][0]:+.2e}; "
                  f"0 < x < 0.1 weight {abs(s['weight'][near]).max():.2e}")
        if "--swap" not in argv:
            continue
        k = r["knots"]
        n = r["nhat"]["deuterium"]
        fit, residual = per_interval(k, x, r["Wfit"], degree=3)
        line, _ = per_interval(k, x, r["D"] / n)
        face = numpy.array([numpy.argmin(abs(x - c)) for c in k])
        held = numpy.empty(2 * k.size)
        held[0::2], held[1::2] = n[face], r["dnhat"][face]
        mine = rows_1d(k, fit, r["b"])
        print(f"  1-D rows on W_fit (a cubic per interval to {residual:.0e}) against MEQ's n_hat: values "
              f"{abs(mine[0::2] - held[0::2]).max() / abs(held[0::2]).max():.0e}, slopes "
              f"{abs(mine[1::2] - held[1::2]).max() / abs(held[1::2]).max():.0e}")
        h2 = 2 * (k[1] - k[0])
        asked = request(x, 0) * CONTENT_SCALE
        for label, weight in (("W_fit (MEQ's rows)", fit), ("W_line everywhere", line),
                              ("W_line below 2h only", lambda t: numpy.where(t < h2, line(t), fit(t))),
                              ("W_line beyond 2h only", lambda t: numpy.where(t < h2, fit(t), line(t)))):
            m = (hermite(k, x) @ rows_1d(k, weight, r["b"]) * r["D"] / n - asked) / abs(asked).max()
            print(f"  N_D, rows on {label:>22}: x = 0 {m[0]:+.2e}, 0 < x < 0.1 {abs(m[near]).max():.2e}, "
                  f"x >= 0.1 {abs(m[away]).max():.2e}")


if __name__ == "__main__":
    main(sys.argv[1:])
