"""mirror-physics' half of the gate (export_lines.py says what is compared).

Run with MaNTA's Python, which has JAX, and mirror-physics on the path; its
tree is read, never written:

    <manta>/src/.venv/bin/python solve_lines.py --mirror-physics <manta>/mirror-physics \
        lines.npz

For each line, solve_line in mirror-physics' normalised units -- T0 = 1 keV,
a = 1 m, m_ref the deuteron, n0 = 1e19 m^-3, omega0 = sqrt( T0/( m_ref a^2 ) )
-- from the same nodes, weights, temperatures, R_0, tube averages and angular
momentum as MEQ's, and the worst relative gap of phi (against the line's
largest abs( phi ), and against T_e/e), omega, each ion's n-hat and the
electrons' n-hat = Sum_s Z_s n-hat_s.

THE ROUND-OFF SCALE: each code forms the Boltzmann exponent
A_s = -Z_s e phi/T_s + m_s omega^2 ( R^2 - R_0^2 )/( 2 T_s ) from terms as
large as |A|max = max over species and nodes of the two terms' magnitudes, so
e^A carries a relative rounding of order eps |A|max, and n-hat = nbar/< e^A >
and phi with it. Each gap is also printed in units of eps max( 1, |A|max ).
"""

import argparse
import sys

import numpy

EV = 1.602176634e-19
T0 = 1.0e3 * EV
DEUTERON = 3.3435837768e-27
N0 = 1.0e19
A = 1.0
OMEGA0 = (T0 / (DEUTERON * A * A)) ** 0.5


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mirror-physics", required=True)
    p.add_argument("lines")
    args = p.parse_args()
    sys.path.insert(0, args.mirror_physics)
    import jax
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from mirror_plasma.field_line import solve_line

    d = numpy.load(args.lines)
    charges, masses, names = d["charges"], d["masses"], list(d["names"])
    ions = [i for i, z in enumerate(charges) if z > 0]
    electron = [i for i, z in enumerate(charges) if z < 0][0]
    Z = jnp.asarray(charges[ions])
    mu = jnp.asarray(masses[ions] / DEUTERON)
    worst = {"phi": 0.0, "phi against T_e/e": 0.0, "omega": 0.0, "n_hat ions": 0.0, "n_hat electrons": 0.0}
    exponent = 0.0
    for k in range(len(d["psi_n"])):
        nbar = jnp.asarray(d["nbar"][ions, k] / N0)
        L = d["L"][k] / (N0 * DEUTERON * A * A * OMEGA0)
        ti, te = d["T_i"][k] / T0, d["T_e"][k] / T0
        sol = solve_line(nbar, L, ti, te, d["R0"][k] / A, jnp.asarray(d["R"][k] / A), d["R_throat"][k] / A,
                         jnp.asarray(d["weights"][k]), Z, mu)
        phi = numpy.asarray(sol.phi) * T0 / EV            # V
        miss = numpy.max(numpy.abs(phi - d["phi"][k]))
        worst["phi"] = max(worst["phi"], miss / numpy.max(numpy.abs(d["phi"][k])))
        worst["phi against T_e/e"] = max(worst["phi against T_e/e"], miss / (d["T_e"][k] / EV))
        r2 = d["R"][k] ** 2 - d["R0"][k] ** 2
        for s in range(len(charges)):
            t = d["T_e"][k] if charges[s] < 0 else d["T_i"][k]
            terms = (numpy.abs(charges[s] * EV * d["phi"][k]) + numpy.abs(masses[s] * d["omega"][k] ** 2 * r2 / 2)) / t
            exponent = max(exponent, float(numpy.max(terms)))
        worst["omega"] = max(worst["omega"], abs(float(sol.omega) * OMEGA0 - d["omega"][k]) / abs(d["omega"][k]))
        n0 = numpy.asarray(sol.n0) * N0
        mine = d["n_hat"][ions, k]
        worst["n_hat ions"] = max(worst["n_hat ions"], numpy.max(numpy.abs(n0 - mine) / mine))
        ne = float(numpy.sum(charges[ions] * n0))
        worst["n_hat electrons"] = max(worst["n_hat electrons"],
                                       abs(ne - d["n_hat"][electron, k]) / d["n_hat"][electron, k])
    eps = numpy.finfo(float).eps
    print(f"{str(d['case'])}, electrons {str(d['electron_mass'])}, {len(d['psi_n'])} lines, "
          f"species {', '.join(names)}:")
    print(f"  the exponents' terms reach |A|max = {exponent:.2f}")
    unit = eps * max(1.0, exponent)
    for key, value in worst.items():
        print(f"  {key:18s} worst relative gap {value:.3e} ({value / eps:.1f} eps, "
              f"{value / unit:.2f} eps |A|max)")


if __name__ == "__main__":
    main()
