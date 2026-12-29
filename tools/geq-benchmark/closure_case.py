#!/usr/bin/env python
"""THE CLOSURE CASE: ONE KINETIC CLOSURE, TWO TABLES, READ BY geq AND BY MEQ
(ANISOTROPY-PLAN.md AN-6e). reference/closure/, tracked.

GF1's machine, labels and profile shapes (gf1.py) at a peak n_e of 2e19, the
deuterium's pressures a mirrorfp closure table's, held: export_closure.py's
docstring says what held means and why. BOTH CODES READ THE SAME TWO TABLES,

    pressure.dat    mu0 ( p_par - p_perp ), T^2,
    bracket.dat     dp_par/dPsi at fixed ( E, mu ), Pa per unit Psi,

in ( Psi, |z| ), Psi = 1 - psi_n, through one interpolant: the not-a-knot
bicubic, meq::ClosureTable there and scipy's RectBivariateSpline( s = 0 ) here.
So the tables' own error, below, is in neither side of the comparison. A third,
parallel.dat, p_par in Pa, is in neither equation: MEQ's outputs read it.

  config    writes cases/closure/meq.toml, the problem as MEQ's file: gf1.py's
            with a symmetric mesh, the default tau and [source.anisotropy]; and
            geq_closure.py beside it, geq's as a user's script, for the race.
  check     exits 1 if either is not what config writes.
  tables    makes the PROBLEM, from a mirrorfp closure .npz: the three tables,
            n_electron.dat and n_carbon.dat, and meta.txt. The temperatures and
            omega are cases/gf1/'s files.
  solve     geq's ANSWER to the tracked problem, on one or more grids: the
            isotropic plasma, then the closure from it, by Picard in the
            divergence form. psi_closure_<n>.dat, and the
            finest grid's psi_isotropic_<n>.dat, on the 65 x 65 nodes every
            grid shares, labels_<n>.txt, and source_<n>.dat, geq's own mu0 R Jtor and Delta at those nodes, with
            crossing_<n>.dat, R_0( Psi ), which a comparison of the two SOURCES
            reads.
            No mirrorfp table is needed.

THE KNOTS: 257 uniform in Psi, which the bracket needs, and 49 in z at
z_end ( i/48 )^2, whose ends crowd z = 0 where the closure bends.

    P=/opt/code/projects; export PYTHONPATH=$P/freegs4e:$P/geq/src
    V=tools/freegs4e-benchmark/venv/bin/python
    $V tools/geq-benchmark/closure_case.py tables --table <mirrorfp>/refs/gf1_0p2e20_voltage_closure_iter3.npz
    $V tools/geq-benchmark/closure_case.py solve --grid 129 257 513

Grids run at once, one process each; 513^2 is about two minutes.
"""

import argparse
import os
import subprocess
import sys
import time

import numpy as np
from scipy.interpolate import RectBivariateSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import export_closure                                            # noqa: E402
import gf1                                                       # noqa: E402
import meqpaths                                                  # noqa: E402
from freegs4e.jtor import ProfilesCentrifugalMirror              # noqa: E402

CASE = "closure"
TRACKED = os.path.join(HERE, "reference", CASE)
DENSITY = 0.2e20
PSI_CELLS, Z_CELLS = 256, 48
COMMON = 65
CROSSING_KNOTS = 257
SPECIES = "deuterium"


def commit(module):
    """The commit of the checkout a module was imported from."""
    where = os.path.dirname(os.path.abspath(sys.modules[module].__file__))
    return subprocess.run(["git", "-C", where, "rev-parse", "HEAD"], capture_output=True, text=True,
                          check=False).stdout.strip() or "unknown"


def knots(end):
    return np.linspace(0.0, 1.0, PSI_CELLS + 1), end * np.linspace(0.0, 1.0, Z_CELLS + 1) ** 2


def write_table(path, psi, z, values, what):
    """meq::ClosureTable's text: the counts, both knot vectors, the values."""
    with open(path, "w") as fh:
        fh.write(f"# {what}\n# WRITTEN BY tools/geq-benchmark/closure_case.py, whose docstring says from what.\n"
                 "# The counts, the Psi knots, the |z| knots in m, then one row of values a Psi.\n")
        fh.write(f"{len(psi)} {len(z)}\n")
        for row in (psi, z):
            fh.write(" ".join(f"{v:.17g}" for v in row) + "\n")
        for row in values:
            fh.write(" ".join(f"{v:.9e}" for v in row) + "\n")


def read_table(path):
    with open(path) as fh:
        numbers = np.array(" ".join(line for line in fh if not line.lstrip().startswith("#")).split(), float)
    m, n = int(numbers[0]), int(numbers[1])
    psi, z, values = np.split(numbers[2:], [m, m + n])
    return RectBivariateSpline(psi, z, values.reshape(m, n), s=0), z[-1]


class Tabulated:
    """The two tables as freegs4e's anisotropy: zero outside the plasma and
    past the last z knot, as meq::TabulatedFieldAnisotropy is."""

    species_name = SPECIES

    def __init__(self, directory):
        self.pressure, self.end = read_table(os.path.join(directory, "pressure.dat"))
        self.bracket, _ = read_table(os.path.join(directory, "bracket.dat"))

    def _at(self, spline, psi_n, Z):
        psi, z = 1.0 - np.asarray(psi_n, float), np.abs(np.asarray(Z, float))
        inside = (psi > 0.0) & (psi < 1.0) & (z <= self.end)
        return np.where(inside, spline.ev(np.clip(psi, 0.0, 1.0), np.minimum(z, self.end)), 0.0)

    def get_delta(self, psi_n, R, Z, B):  # noqa: ARG002 -- geq's signature
        return self._at(self.pressure, psi_n, Z) / np.asarray(B) ** 2

    def get_dp_par_dpsin(self, psi_n, R, Z, B):  # noqa: ARG002
        return -self._at(self.bracket, psi_n, Z)

    def get_fast_fraction(self, psi_n, R, Z, B):  # noqa: ARG002
        return np.ones_like(np.asarray(R, dtype=float))


class SourceOnly:
    """The same with no tension: freegs4e's Jtor is then the source alone."""

    species_name = SPECIES

    def __init__(self, whole):
        self.get_dp_par_dpsin, self.get_fast_fraction = whole.get_dp_par_dpsin, whole.get_fast_fraction

    def get_delta(self, psi_n, R, Z, B):  # noqa: ARG002
        return np.zeros_like(np.asarray(R, dtype=float))


def make_tables(args):
    os.makedirs(args.out, exist_ok=True)
    scratch = str(meqpaths.runs("geq-benchmark", CASE))
    eq, _, _, _ = export_closure.isotropic(args.grid[0], DENSITY, args.rtol, os.path.join(scratch, "isotropic.npz"))
    closure, _ = export_closure.held(args.table, eq)

    def values(psi, z):
        label, height = np.meshgrid(1.0 - psi, z, indexing="ij")
        p = closure.get_pressures_RZ(label, None, height, None)
        return (export_closure.mu0 * (p["p_par"] - p["p_perp"]),
                -closure.get_dp_par_dpsin(label, None, height, None), p["p_par"])
    psi, z = knots(eq.Zmax)
    fine_psi, fine_z = np.linspace(0.0, 1.0, 1601), np.linspace(0.0, eq.Zmax, 1601)
    errors, sizes = [], []
    for name, what, table, exact in zip(
            ("pressure", "bracket", "parallel"),
            ("mu0 ( p_par - p_perp ) of the deuterium, T^2",
             "dp_par/dPsi of the deuterium at fixed ( E, mu ), Pa per unit Psi, in the gauge in which\n"
             "# the electrons' potential energy at z = 0 is the centrifugal one, m_e omega^2 R_0^2/2",
             "p_par of the deuterium, Pa"),
            values(psi, z), values(fine_psi, fine_z)):
        write_table(os.path.join(args.out, name + ".dat"), psi, z, table, what)
        spline, _ = read_table(os.path.join(args.out, name + ".dat"))
        sizes.append(np.max(np.abs(exact)))
        errors.append(np.max(np.abs(spline(fine_psi, fine_z) - exact)) / sizes[-1])
        print(f"{name}: largest {sizes[-1]:.4e}, the table's error {errors[-1]:.1e} of it")
    gf1.NE_PEAK = DENSITY
    for stem, profile, what in gf1.PROFILES:
        if stem in ("n_electron", "n_carbon"):
            text = gf1.table_text(profile, what).replace("Case gf1:", "The closure case, 2e19:")
            with open(os.path.join(args.out, stem + ".dat"), "w") as fh:
                fh.write(text)
    with open(os.path.join(args.out, "meta.txt"), "w") as fh:
        fh.write(f"case {CASE}\n# tools/geq-benchmark/closure_case.py's docstring. The machine is reference/rotating's,\n"
                 "# the temperatures and omega are cases/gf1's files.\n"
                 f"geq_commit {commit('geq.solver')}\nfreegs4e_commit {commit('freegs4e.species')}\n"
                 f"closure {os.path.basename(args.table)}\nne_peak {DENSITY:.17e}\nspecies {SPECIES}\n"
                 f"held_on {args.grid[0]}\nlargest_pressure {sizes[0]:.6e}\nlargest_bracket {sizes[1]:.6e}\n"
                 f"largest_parallel {sizes[2]:.6e}\ntable_error_pressure {errors[0]:.3e}\n"
                 f"table_error_bracket {errors[1]:.3e}\ntable_error_parallel {errors[2]:.3e}\n")
    return 0


def edited(text, edits):
    """gf1.py's text with each ( old, new ) made; each must be there once."""
    for old, new in edits:
        if text.count(old) != 1:
            raise SystemExit(f"closure_case.py: gf1.py's file no longer holds {old[:50]!r} once")
        text = text.replace(old, new)
    return text


def meq_text():
    """gf1.py's meq.toml, edited."""
    text = gf1.meq_config()
    head, rest = text.split("\n[mesh]\n")
    head = ("""# MEQ ON THE CLOSURE CASE: cases/gf1/'s machine and shapes at a peak n_e of 2e19,
# the deuterium's pressures a kinetic closure's tables (ANISOTROPY-PLAN.md AN-6).
#
# WRITTEN BY tools/geq-benchmark/closure_case.py config, whose docstring states
# the problem; geq's side is that script's solve. Edit it and re-run it, not
# this file. From a run directory:
#
#     meq-run <this file>
""")
    tau = rest[rest.index("# GF1's own stabilisation"):rest.index("\n[solver]\n")]
    rest = edited(rest, (
            (tau, ""),
            ("mirror-gf1.msh", "mirror-closure.msh"), ('"mirror-gf1"', '"mirror-closure"'),
            ("AlignPlasma = true\n", "AlignPlasma = true\n# Faces on z = 0, where the closure's tables have their corner.\nSymmetric = true\n"),
            ('"n_electron.dat"', '"../../reference/closure/n_electron.dat"'),
            ('"n_carbon.dat"', '"../../reference/closure/n_carbon.dat"'),
            *((f'"{one}.dat"', f'"../gf1/{one}.dat"') for one in ("omega", "T_electron", "T_deuterium", "T_carbon")),
            ("\n[boundary]\n", """
[source.anisotropy]
Type = "closure"
Species = "deuterium"
PinnedSpecies = "electron"
PressureFile = "../../reference/closure/pressure.dat"
BracketFile = "../../reference/closure/bracket.dat"
ParallelPressureFile = "../../reference/closure/parallel.dat"

[boundary]
""")))
    return head + "\n[mesh]\n" + rest


GEQ_CLOSURE = '''class TabulatedClosure:
    """The deuterium's closure, geq's anisotropy interface on the two tables: the
    not-a-knot bicubic in ( Psi, | z | ), Psi = 1 - psi_n, zero past the plasma."""

    species_name = "deuterium"

    def __init__(self):
        self.pressure, self.bracket = self.table("pressure.dat"), self.table("bracket.dat")

    @staticmethod
    def table(name):
        with open(os.path.join(TABLES, name)) as handle:
            numbers = np.array(" ".join(row for row in handle if row[0] != "#").split(), float)
        rows, columns = int(numbers[0]), int(numbers[1])
        psi, z, values = np.split(numbers[2:], [rows, rows + columns])
        return RectBivariateSpline(psi, z, values.reshape(rows, columns), s=0), z[-1]

    @staticmethod
    def at(table, psi_n, Z):
        spline, end = table
        psi, z = 1.0 - np.asarray(psi_n, float), np.abs(np.asarray(Z, float))
        inside = (psi > 0.0) & (psi < 1.0) & (z <= end)
        out = np.zeros(np.broadcast(psi, z).shape)
        psi, z = np.broadcast_arrays(psi, z)
        out[inside] = spline.ev(psi[inside], z[inside])
        return out

    def get_delta(self, psi_n, R, Z, B):
        return self.at(self.pressure, psi_n, Z) / np.asarray(B) ** 2

    def get_dp_par_dpsin(self, psi_n, R, Z, B):
        return -self.at(self.bracket, psi_n, Z)

    def get_fast_fraction(self, psi_n, R, Z, B):
        return np.ones_like(np.asarray(R, dtype=float))


def main():
'''


def geq_text():
    """gf1.py's geq script, edited: the density, the closure and its solve."""
    text = gf1.files()[f"geq_{gf1.NAME}.py"]
    return edited(text, (
        ("geq ON GF1 AT n_e = 1e20, ITS PROFILES TAPERED AT THE LABELS.",
         "geq ON THE CLOSURE CASE: GF1's MACHINE AND SHAPES AT n_e = 2e19, THE DEUTERIUM'S\n"
         "PRESSURES A KINETIC CLOSURE'S TABLES, HELD."),
        ("WRITTEN BY tools/geq-benchmark/gf1.py, which writes meq.toml beside it from the\n"
         "same profiles. Edit gf1.py and re-run it; do not edit this file.",
         "WRITTEN BY tools/geq-benchmark/closure_case.py config, which writes meq.toml\n"
         "beside it. Edit that and re-run it; do not edit this file."),
        ("THE PROBLEM: tools/geq-benchmark/gf1.py's docstring.",
         "THE PROBLEM: tools/geq-benchmark/closure_case.py's docstring."),
        ("import time\n\nimport numpy", "import os\nimport time\n\nimport numpy"),
        ("import InterpolatedUnivariateSpline\n", "import InterpolatedUnivariateSpline, RectBivariateSpline\n"),
        ('OUTPUT = "geq-gf1.npz"\n', 'OUTPUT = "geq-closure.npz"\n'
         'TABLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../reference/closure")\n'),
        ("GF1 at n_e = 1e20, held (MEASUREMENTS.md M-341)", "GF1's shapes at n_e = 2e19, held"),
        (f"NE_PEAK, NE_EDGE = {gf1.NE_PEAK!r}", f"NE_PEAK, NE_EDGE = {DENSITY!r}"),
        ("def main():\n", GEQ_CLOSURE),
        ("ProfilesCentrifugalMirror(all_species=all_species)",
         "ProfilesCentrifugalMirror(all_species=all_species, anisotropy=TabulatedClosure(),\n"
         "                                         aniso_divergence_form=True)"),
    ))


def files():
    """{ path: text } of cases/closure/."""
    return {os.path.join(HERE, "cases", CASE, name): text for name, text in
            (("meq.toml", meq_text()), (f"geq_{CASE}.py", geq_text()))}


def write_config():
    os.makedirs(os.path.join(HERE, "cases", CASE), exist_ok=True)
    for path, text in files().items():
        with open(path, "w") as fh:
            fh.write(text)
    return 0


def check_config():
    """1, naming them, if a tracked file is not what this writes."""
    stale = []
    for path, text in files().items():
        with open(path) as fh:
            if fh.read() != text:
                stale.append(path)
    for path in stale:
        print(f"STALE: {os.path.relpath(path)}")
    return 1 if stale else 0


def write_psi(path, eq, psi, what):
    stride = (psi.shape[0] - 1) // (COMMON - 1)
    with open(path, "w") as fh:
        fh.write(f"# geq's total psi, Wb/rad, {what}: tools/geq-benchmark/closure_case.py.\n# R z psi\n")
        for r, z, p in zip(*(np.asarray(a)[::stride, ::stride].ravel() for a in (eq.R, eq.Z, psi))):
            fh.write(f"{r:.17e} {z:.17e} {p:.17e}\n")


def write_crossing(path, eq, n):
    """R_0( Psi ) and its slope, MEQ's three columns, by bisection on eq's own
    psi along z = 0 and dpsi/dR = R B_z."""
    psi = np.linspace(0.0, 1.0, CROSSING_KNOTS)
    span = eq.psi_axis - eq.psi_bndry
    low, high = np.full_like(psi, 0.10), np.full_like(psi, 0.35)
    for _ in range(60):
        middle = 0.5 * (low + high)
        outward = (eq.psiRZ(middle, 0.0 * middle) - eq.psi_bndry) / span > psi
        low, high = np.where(outward, middle, low), np.where(outward, high, middle)
    radius = 0.5 * (low + high)
    slope = span / (radius * eq.Bz(radius, 0.0 * radius))
    with open(path, "w") as fh:
        fh.write(f"# R_0( Psi ) of geq's closure answer, {n} x {n}: tools/geq-benchmark/closure_case.py. Psi R_0 dR_0/dPsi\n")
        for row in zip(psi, radius, slope):
            fh.write(" ".join(f"{v:.17e}" for v in row) + "\n")


def solve_one(n, args):
    scratch = str(meqpaths.runs("geq-benchmark", CASE))
    eq, profiles, machine_psi, options = export_closure.isotropic(
        n, DENSITY, args.rtol, os.path.join(scratch, f"isotropic-{n}.npz"))
    if n == max(args.grid):
        write_psi(os.path.join(args.out, f"psi_isotropic_{n}.dat"), eq, np.asarray(eq.psi()), f"isotropic, {n} x {n}")
    lines = [f"labels_isotropic_{n} {eq.psi_axis:.17e} {eq.psi_bndry:.17e}"]
    whole = Tabulated(args.problem)
    posed = ProfilesCentrifugalMirror(all_species=profiles.all_species, anisotropy=whole, aniso_divergence_form=True)
    started = time.perf_counter()
    export_closure.geq_gf1.solve_equilibrium(eq, posed, machine_psi, **{**options, "maxits": 400})
    print(f"{n}: the closure solved in {time.perf_counter() - started:.1f} s", flush=True)
    write_psi(os.path.join(args.out, f"psi_closure_{n}.dat"), eq, np.asarray(eq.psi()), f"the closure, {n} x {n}")
    lines.append(f"labels_closure_{n} {eq.psi_axis:.17e} {eq.psi_bndry:.17e}")
    with open(os.path.join(args.out, f"labels_{n}.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")

    # The source and Delta at the answer, freegs4e's own Jtor and the tables,
    # at the shared nodes inside the plasma, z >= 0.
    psi, R, Z = np.asarray(eq.psi()), np.asarray(eq.R), np.asarray(eq.Z)
    Br, Bz = eq.Br(R, Z), eq.Bz(R, Z)
    source = ProfilesCentrifugalMirror(all_species=profiles.all_species, anisotropy=SourceOnly(whole))
    label = (psi - eq.psi_axis) / (eq.psi_bndry - eq.psi_axis)
    phi0 = profiles.all_species.solve_quasineutrality_global(label, R, Z)
    Jtor = source.Jtor(R, Z, psi, eq.psi_bndry, eq.psi_axis, phi0=phi0, Br=Br, Bz=Bz)
    delta = whole.get_delta(label, R, Z, np.hypot(Br, Bz))
    stride = (n - 1) // (COMMON - 1)
    columns = [np.asarray(a)[::stride, ::stride].ravel() for a in
               (R, Z, 1.0 - label, np.hypot(Br, Bz), export_closure.mu0 * R * Jtor, delta)]
    inside = (columns[2] > 0.0) & (columns[2] < 1.0) & (columns[1] >= 0.0)
    with open(os.path.join(args.out, f"source_{n}.dat"), "w") as fh:
        fh.write(f"# geq at its own closure answer, {n} x {n}: tools/geq-benchmark/closure_case.py.\n"
                 "# R z Psi B mu0*R*Jtor( the source alone ) Delta\n")
        for row in zip(*(c[inside] for c in columns)):
            fh.write(" ".join(f"{v:.17e}" for v in row) + "\n")
    write_crossing(os.path.join(args.out, f"crossing_{n}.dat"), eq, n)
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("what", choices=("check", "config", "tables", "solve"))
    parser.add_argument("--table", help="tables: a mirrorfp closure .npz")
    parser.add_argument("--problem", default=TRACKED, help="solve: where the tables are")
    parser.add_argument("--grid", type=int, nargs="+", help="N of the N x N grids; tables: 257, the maps' own")
    parser.add_argument("--rtol", type=float,
                        help="Picard's; default: tables 1e-9; solve 2e-9, export_rotating.py's, which 513^2 reaches")
    parser.add_argument("--out", help="default: tables, the tracked reference; solve, runs/geq-benchmark/closure")
    args = parser.parse_args()
    if args.what == "config":
        return write_config()
    if args.what == "check":
        return check_config()
    if args.what == "tables":
        if not args.table:
            parser.error("tables needs --table")
        args.grid, args.out, args.rtol = args.grid or [257], args.out or TRACKED, args.rtol or 1.0e-9
        return make_tables(args)
    args.grid, args.out = args.grid or [129, 257, 513], args.out or str(meqpaths.runs("geq-benchmark", CASE))
    args.rtol = args.rtol or 2.0e-9
    os.makedirs(args.out, exist_ok=True)
    children = []
    for n in args.grid:
        pid = os.fork()
        if pid == 0:
            code = 1
            try:
                code = solve_one(n, args)
            except RuntimeError as error:
                print(f"{n}: no answer: {error}")
            finally:
                sys.stdout.flush()
                os._exit(code)
        children.append(pid)
    return max(os.waitstatus_to_exitcode(os.waitpid(pid, 0)[1]) for pid in children)


if __name__ == "__main__":
    sys.exit(main())
