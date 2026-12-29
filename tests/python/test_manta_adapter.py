"""PythonMantaAdapter: meq.manta, MaNTA's EquilibriumModel over a
content-driven meq.Session (MC-8, MEQ's half; MANTA-EQUILIBRIUM-PLAN.md
section 4.7 and MC-8's row).

On the shipped rotating mirror (tests/data/mirror-rotating.toml: electrons
and deuterons) at MEQ's k = 2, with MaNTA's mesh stood in for by 8 uniform
cells in x at transport degree 2, its basis nodes (Chebyshev nodes of the
first kind) and Solve weights, and its state by the table state's own: the
ion's content and L per unit x at the nodes (Snapshot.delivered_contents),
W_s = ( 3/2 ) T_s N_s from the files' temperatures. Asserted:
- the face-knot basis is meq::ContentBasis's: the moments of a Hermite
  content are meq.content_moments' to round-off, and the L2 projection of a
  Hermite temperature returns it;
- the moments are the Galerkin moments of MaNTA's state, its polynomial in
  each cell integrated exactly: the content recovered from them converges at
  the face-knot space's order from MaNTA's nodes and weights, and a k = 1
  state's temperatures project;
- the adapter's solve is a fresh session's resolve on the same inputs, to
  the bit (the theta pinch's pattern, MaNTA's python/Tests);
- the lines are MaNTA's faces, the basis nodes of the first solve and, under
  its superconvergent scheme, each cell's k + 2 star nodes, placed as MaNTA
  places them; the geometry there is the snapshot's lines', by DM4's and
  route A's slot names, a point that is no line refused, and the response is
  served at the star and basis nodes together in one call;
- the scalars are never read (an empty Scalars entry in the state);
- Pi' against central differences of Pi;
- applyResponse against Richardson's extrapolation of the adapter's solves;
- a content that is not positive is refused by name;
- MaNTA's output points are served for their values only, the same bits as
  physics lines at the same labels, and a response there is refused;
- a continuation that cannot step is refused by name;
- R_midplane is the gauge's crossing, content_lines' 'crossing' to the bit,
  dR_midplane_dx its served values differenced, and with it as the
  reference n_j/n_hat = exp A at every node to round-off;
- where `manta` imports (MaNTA's python on the path), the model registers
  with MaNTA and answers through its EquilibriumModel base.
- under MEQ's [adaptivity] (AS-4): the first Solve adapts before it
  returns; Adapt above the target is the same inputs on a new mesh, the
  same Solve after it takes no Newton step, and a response at the
  pre-adapt answer is refused by name; at or below it Adapt returns its
  answer; a restart from MEQ's .nc written beside MaNTA's restart file
  reopens on the adapted mesh at MaNTA's state in no Newton step; a reset
  run repeats its adapts to the bit; and, where `manta` imports, MaNTA's
  EquilibriumModel has Adapt and WriteRestart (MaNTA's PR #117), and the
  model's spec asks MaNTA to call WriteRestart.
Marked `long` and run as its own test (PythonMantaAdapterGF1): MaNTA's first
GF1 Solve from its initial state (mirror-manta-gf1.toml,
manta-gf1-initial.dat) is reached by continuation from the tables, the whole
way in one stage stopped at its first crawl.
In this process, which imports meq first (meq/__init__.py).
"""

import copy
import json
import importlib.util
import math
import os
import pathlib
import shutil
import subprocess
import sys
import tomllib

import meq
from meq import manta as adapter

import numpy
import pytest

from harness import FIXTURES, REPRODUCIBLE, SESSION_BAND_NODES, fresh, run_binary

#: THE SMALL FIXTURE every case but MaNTA's first GF1 solve runs on: the
#: shipped rotating mirror (tests/data/mirror-rotating.toml: electrons and
#: deuterons, its densities finite at both labels) at its own k = 2 and
#: PlasmaSize 0.1, on CELLS uniform cells of MaNTA's at TRANSPORT_DEGREE.
#: The adapter's properties are a fixture's, not a resolution's, and each
#: case asserts the same property it would on GF1.
MIRROR = FIXTURES / "mirror-rotating.toml"
ION = "deuterium"


def small_mirror():
    """The shipped mirror in the midplane gauge a content-driven session
    needs (ReferenceRadius's place), in a directory of its own with its
    tables' paths absolute: the configuration's path."""
    here = fresh("manta/inputs")
    text = MIRROR.read_text()
    assert text.count("ReferenceRadius = 0.213") == 1
    text = text.replace("ReferenceRadius = 0.213", 'Gauge = "midplane"')
    text = text.replace('"../../tools/', f'"{FIXTURES}/../../tools/')
    (here / MIRROR.name).write_text(text)
    return here / MIRROR.name


SMALL = small_mirror()
TARGET = meq.DEFAULT_ACCURACY_TARGET
EV = 1.602176634e-19
CELLS = 8
NODES = 33

#: MaNTA's transport degree, which the k + 1 nodes a cell of the first Solve
#: fix; under its superconvergent scheme the star nodes, k + 2 a cell, are
#: served beside the faces and the basis nodes.
TRANSPORT_DEGREE = 2

#: MaNTA's columns: the ion's content, the ions' and the electrons' energy
#: contents, L.
CONFIG = {"Config": str(SMALL), "Ions": [ION], "Electron": "electron", "Charges": {ION: 1.0},
          "Contents": {ION: 0}, "IonEnergy": 1, "ElectronEnergy": 2, "AngularMomentum": 3,
          "MirrorNodeCount": NODES, "PolynomialDegree": 2,
          # The band at 25 by 25, as the coupling fixes it at a target of 1e-3
          # or looser: at the default target its counts are derived, and on
          # this fixture they climb to their cap of 65, at 30 to 60 times a
          # state's cost (harness.SESSION_BAND_NODES, MEASUREMENTS.md M-775).
          "MirrorBandPsiNodes": SESSION_BAND_NODES, "MirrorBandSigmaNodes": SESSION_BAND_NODES,
          # Sessions compared to the bit (a fresh one, a reset run, the output
          # points swapped): PARDISO's reproducible mode, since threaded its
          # bits move from run to run (harness.REPRODUCIBLE).
          "TraceSolverReproducible": REPRODUCIBLE}

#: MaNTA's output points on the fixture's sessions: 11, a tenth apart, where
#: MaNTA's default is 301. A session extracts a line at each, so the count is
#: most of a small fixture's snapshot; what the cases read is the same at
#: either (test_the_output_count_is_manta_s reads the default without a
#: solve, and the GF1 case solves at MaNTA's own 301).
OUTPUT_POINTS = 11

#: The whole config, as MaNTA hands a registered factory on both run paths:
#: its solver keys under [configuration], the model's own table beside them.
WHOLE = {"configuration": {"PolynomialDegree": TRANSPORT_DEGREE, "Superconvergent": True,
                           "OutputPoints": OUTPUT_POINTS},
         "MEQEquilibrium": CONFIG}


class TomlLike:
    """MaNTA's TomlValue: __getitem__ only, and a key missing at a table's top
    level searched for in its subtables -- why the coupling never indexes a
    solver key on the whole config."""

    def __init__(self, table):
        self.table = table

    def __getitem__(self, key):
        if key in self.table:
            value = self.table[key]
            return TomlLike(value) if isinstance(value, dict) else value
        for value in self.table.values():
            if isinstance(value, dict):
                try:
                    return TomlLike(value)[key]
                except KeyError:
                    pass
        raise KeyError(key)


def faces():
    return numpy.linspace(0.0, 1.0, CELLS + 1)


def manta_nodes_and_weights(cells, degree):
    """MaNTA's basis nodes at transport degree ``degree`` on ``cells``
    uniform cells -- Chebyshev nodes of the first kind, k + 1 a cell, as
    star_points() places k + 2 -- and its Solve weights, the interpolatory
    rule on them (Fejer's first), w_i = int_cell l_i."""
    f = numpy.linspace(0.0, 1.0, cells + 1)
    points = adapter.star_points(f, degree - 1)
    g, gw = numpy.polynomial.legendre.leggauss(degree + 2)
    g, gw = 0.5 * (g + 1.0), 0.5 * gw
    t = (points[:degree + 1] - f[0]) / (f[1] - f[0])
    lagrange = numpy.ones((g.size, t.size))
    for i in range(t.size):
        for j in range(t.size):
            if i != j:
                lagrange[:, i] *= (g - t[j]) / (t[i] - t[j])
    return points, numpy.tile((f[1] - f[0]) * (gw @ lagrange), cells)


def nodes_and_weights():
    """MaNTA's basis nodes and Solve weights on the fixture's cells."""
    return manta_nodes_and_weights(CELLS, TRANSPORT_DEGREE)


def file_temperature(name, psi_n):
    """The fixture's temperature table for species ``name`` in J at psi_n,
    its own cubic Hermite in Psi."""
    with open(MIRROR, "rb") as f:
        table = {one["Name"]: one for one in tomllib.load(f)["source"]["species"]}[name]["TemperatureFile"]
    rows = numpy.array([[float(t) for t in line.split()[:3]]
                        for line in open(MIRROR.parent / table)
                        if line.strip() and not line.startswith("#")])
    psi = 1.0 - numpy.asarray(psi_n)
    i = numpy.clip(numpy.searchsorted(rows[:, 0], psi) - 1, 0, len(rows) - 2)
    h = rows[i + 1, 0] - rows[i, 0]
    t = (psi - rows[i, 0]) / h
    return ((2 * t**3 - 3 * t**2 + 1) * rows[i, 1] + h * (t**3 - 2 * t**2 + t) * rows[i, 2]
            + (-2 * t**3 + 3 * t**2) * rows[i + 1, 1] + h * (t**3 - t**2) * rows[i + 1, 2])


@pytest.fixture(scope="module")
def coupled():
    """The adapter opened on the fixture at MaNTA's faces and nodes, the table
    state's contents as MaNTA's state, and one solve."""
    mesh = fresh("manta/mesh")
    assert run_binary(SMALL, mesh, wrapper=True) == 0
    here = fresh("manta/run")
    for one in mesh.iterdir():
        if one.suffix in (".msh", ".meq-mesh"):
            shutil.copy(one, here / one.name)
    old = os.getcwd()
    os.chdir(here)
    try:
        coupling = adapter.coupling_from(WHOLE, faces(), mesh_ready=True)
        points, weights = nodes_and_weights()
        coupling.open(points)
        table = coupling.session.snapshot()
        index = coupling.line_index(points)
        # x is psi_n (the band is the whole plasma), so a content per unit x
        # is the delivered content per unit psi_n.
        nd = numpy.asarray(table.delivered_contents[ION])[index]
        momentum = numpy.asarray(table.delivered_angular_momentum)[index]
        psi = coupling.psi_n(points)
        ti = file_temperature(ION, psi)
        te = file_temperature("electron", psi)
        variables = numpy.column_stack([nd, 1.5 * ti * nd, 1.5 * te * nd, momentum])
        # A source of geometry is never handed the scalars (MaNTA's
        # fix/scalars-with-geometry): an empty Scalars entry is read past.
        states = {"Variable": variables, "Scalars": numpy.zeros(0)}
        answer = coupling.solve(states, points, weights)
        yield coupling, states, points, weights, answer, here
    finally:
        os.chdir(old)


def test_each_solve_is_timed_by_leg(coupled, tmp_path):
    """The timing instruments: the coupling keeps one record per call MaNTA
    makes, a solve's Python legs adding to no more than its wall time, and
    MEQ's legs of the state it holds (Session.timings()), each a wall and a
    CPU second, nested as documented: the Newton inside the solve, the band
    inside the snapshot. The snapshot is taken once per state, so a second
    read of it costs no extraction."""
    coupling, states, points, weights, answer, here = coupled
    solves = [r for r in coupling.timings if r["call"] == "solve"]
    assert solves, "the fixture's solve was not recorded"
    record = solves[0]  # the fixture's own, which `answer` is
    python = sum(record[name] for name in ("inputs", "resolve", "snapshot", "answer"))
    assert 0.0 < python <= record["total"]
    legs = record["meq"]
    assert legs["newton_iterations"] == answer.snapshot.newton_iterations
    for name, value in legs.items():
        if isinstance(value, tuple):
            wall, cpu = value
            assert wall >= 0.0 and cpu >= 0.0, name
    assert legs["solve"][0] > 0.0 and legs["snapshot"][0] > 0.0
    assert legs["newton_total"][0] <= legs["solve"][0]
    assert legs["band_solve"][0] + legs["band_read"][0] <= legs["snapshot"][0]
    before = coupling.session.timings()["snapshot"]
    coupling.session.snapshot()
    assert coupling.session.timings()["snapshot"] == before
    named = sum(legs[name][0] for name in adapter.NEWTON_LEGS)
    other, other_cpu = adapter.newton_other(legs)
    print(f"  Newton {legs['newton_total'][0]:.3f} s: legs {named:.3f} s, unnamed {other:.3f} s")
    assert named <= legs["newton_total"][0] * (1.0 + 1e-6) + 1e-3, \
        "the Newton's legs are disjoint and inside newton_total"
    # Measured 0.05 of 2.08 s on this fixture; a remainder past a tenth is a
    # leg the Newton has and Session.timings() does not name. A loaded
    # machine stretches a wall clock's gaps between the legs and not their
    # CPU time, so the remainder is a missing leg only where both clocks
    # show it.
    assert other <= 0.1 * legs["newton_total"][0] or other_cpu <= 0.1 * legs["newton_total"][1], \
        f"{other:.3f} s of a {legs['newton_total'][0]:.3f} s Newton ({other_cpu:.3f} of " \
        f"{legs['newton_total'][1]:.3f} cpu-s) is in no leg: name it in Run::StateTimings"
    if legs["newton_iterations"] > 0:
        assert legs["residual"][0] > 0.0 and legs["gradient"][0] > 0.0 and legs["trace_solve"][0] > 0.0
    assert legs["content_steps_prepared"] > 0 and legs["content_refreshes"] > 0, \
        "the fixture is content-driven"
    parts = sum(legs[name][0] for name in adapter.CONTENT_STEP_PARTS)
    parts_cpu = sum(legs[name][1] for name in adapter.CONTENT_STEP_PARTS)
    print(f"  content_step {legs['content_step'][0]:.3f} s: parts {parts:.3f} s")
    assert 0.0 < parts <= legs["content_step"][0] * (1.0 + 1e-6) + 1e-3, \
        "content_step's parts are inside it"
    # Its set-up is the rest, small: a larger rest is a part not clocked, on
    # both clocks (above).
    assert parts >= 0.9 * legs["content_step"][0] or parts_cpu >= 0.9 * legs["content_step"][1], \
        f"{legs['content_step'][0] - parts:.3f} s ({legs['content_step'][1] - parts_cpu:.3f} cpu-s) of " \
        f"content_step is in no part"
    # One build with the motion a step, inside its moment rows; and the
    # refreshes the cache did not serve built theirs without it.
    assert legs["content_motion_builds"] == legs["content_steps_prepared"]
    assert 0.0 < legs["content_motion_build"][0] <= legs["content_moment_rows"][0] * (1.0 + 1e-6) + 1e-3
    assert 0 < legs["content_point_builds"] <= legs["content_refreshes"]
    print(f"  moment rows {legs['content_moment_rows'][0]:.3f} s: points with the motion "
          f"{legs['content_motion_build'][0]:.3f} s over {legs['content_motion_builds']}; without it "
          f"{legs['content_point_build'][0]:.3f} s over {legs['content_point_builds']}")
    spent = legs["content_conductor_gradient_thread_seconds"]
    print(f"  coil gradient {spent:.3f} thread-s over {legs['content_conductor_gradient_calls']} calls "
          f"against the motion build's {legs['content_motion_build'][1]:.3f} cpu-s")
    assert spent >= 0.0 and legs["content_conductor_gradient_calls"] >= 0
    line = adapter.timing_line(record)
    assert line.startswith("meq.manta solve") and "Newton" in line
    assert "coil gradient" in line
    laid = legs["content_motion_build_points"]
    print(f"  {laid} points over {legs['content_motion_builds']} builds with the motion, "
          f"{legs['content_point_build_points']} over {legs['content_point_builds']} without")
    assert laid > 0 and legs["content_point_build_points"] > 0
    # meq.manta's order, 6, everywhere on a session's first solve: nothing is raised.
    assert legs["content_moment_order"] == legs["content_moment_raised_order"] == adapter.CONTENT_MOMENT_ORDER_DEFAULT
    assert legs["content_motion_build_raised_points"] == legs["content_point_build_raised_points"] == 0
    # The elimination contracts B on its support, the potential dofs the
    # moments' points reach: 4.8% of the state on this fixture, against the
    # full rows' size^2 + size x targets state lengths a step.
    walked, dense = legs["content_elimination_entries"], legs["content_elimination_dense_entries"]
    print(f"  content elimination: {walked} entries of B multiplied, {dense} on the full rows")
    assert 0 < walked <= 0.1 * dense, \
        "the elimination multiplies the content rows off their support: contract them on ContentStep::rowSupport"
    for name in ("content_point_build", "content_motion_build", "content_row_scatter"):
        assert f" {name} " in line, name
    for name in adapter.CONTENT_STEP_PARTS:
        assert f" {name} " in line, name
    for name in adapter.NEWTON_LEGS + ("newton_other",):
        assert f" {name} " in line, name
    held, coupling.timings_file = coupling.timings_file, str(tmp_path / "timings.jsonl")
    try:
        coupling._report(record)
        coupling._report(record)
    finally:
        coupling.timings_file = held
        del coupling.timings[-2:]
    lines = (tmp_path / "timings.jsonl").read_text().splitlines()
    assert len(lines) == 2, "TimingsFile appends one line a record"
    back = json.loads(lines[0])
    assert back["total"] == record["total"] and back["meq"]["newton_total"] == list(legs["newton_total"])
    summary = coupling.timing_summary()
    assert summary[("solve", record["kind"])]["count"] == len([r for r in solves if r["kind"] == record["kind"]])


def test_the_basis_is_meqs():
    """The moments of a Hermite content per unit psi_n, read through MaNTA's
    quadrature of its content per unit x, are meq.content_moments' to
    round-off; and the L2 projection of a Hermite function returns its
    values and slopes at the faces."""
    coupling = adapter.MirrorCoupling(CONFIG, faces())
    # Four nodes a cell, k = 3, so that the state holds the cubic itself.
    points, weights = manta_nodes_and_weights(CELLS, 3)
    knots = coupling.knots
    value = 2.0 + numpy.sin(3.0 * knots)
    slope = 3.0 * numpy.cos(3.0 * knots)
    entries = numpy.empty(2 * knots.size)
    entries[0::2], entries[1::2] = value, slope
    at = adapter.hermite_basis(knots, coupling.psi_n(points)) @ entries
    mine = coupling.moments(at, points, weights)
    theirs = meq.content_moments(meq.BandTable(list(knots), value, slope))
    reference = numpy.empty_like(mine)
    reference[0::2], reference[1::2] = theirs.value, theirs.derivative
    miss = numpy.max(numpy.abs(mine - reference)) / numpy.max(numpy.abs(reference))
    print(f"  the moments against meq.content_moments: {miss:.3e}")
    assert miss <= 64 * numpy.finfo(float).eps
    back = coupling.projection(at, points, weights)
    miss = numpy.max(numpy.abs(back - entries)) / numpy.max(numpy.abs(entries))
    print(f"  the projection of a Hermite function against itself: {miss:.3e}")
    assert miss <= 1.0e4 * numpy.finfo(float).eps


def smooth_profile(x):
    """A content profile with the scales of a mirror's: a peak and a floor."""
    return numpy.exp(-((x - 0.4) / 0.15) ** 2) + 0.1


def l2_against_profile(coupling, entries):
    """The L2 distance in x of the Hermite function ``entries`` from
    smooth_profile(), by Gauss at 12 points a cell."""
    g, gw = numpy.polynomial.legendre.leggauss(12)
    f = coupling.faces
    x = numpy.concatenate([a + 0.5 * (b - a) * (g + 1.0) for a, b in zip(f[:-1], f[1:])])
    w = numpy.concatenate([0.5 * (b - a) * gw for a, b in zip(f[:-1], f[1:])])
    miss = adapter.hermite_basis(coupling.knots, x) @ entries - smooth_profile(x)
    return math.sqrt(w @ miss**2)


@pytest.mark.parametrize("degree", [3, 4])
def test_the_moments_are_galerkin_at_manta_s_nodes(degree):
    """MaNTA's state at its own basis nodes and with its own Solve weights
    (Fejer's first rule, exact only to degree k, where l_j N is of degree
    p + k): the content recovered from the adapter's moments by the exact
    mass matrix converges at the face-knot space's own order, p + 1 = 4 at
    p = 3, and stays within 1 % of the L2 best approximation of the profile
    in that space at every N -- the moments are the state's Galerkin
    moments, its polynomial in each cell integrated exactly."""
    errors, best = [], []
    for cells in (12, 24, 48, 96):
        coupling = adapter.MirrorCoupling(CONFIG, numpy.linspace(0.0, 1.0, cells + 1))
        points, weights = manta_nodes_and_weights(cells, degree)
        # The exact mass matrix and the profile's own moments, by Gauss at
        # 12 points a cell.
        g, gw = numpy.polynomial.legendre.leggauss(12)
        f = coupling.faces
        x = numpy.concatenate([a + 0.5 * (b - a) * (g + 1.0) for a, b in zip(f[:-1], f[1:])])
        w = numpy.concatenate([0.5 * (b - a) * gw for a, b in zip(f[:-1], f[1:])])
        basis = adapter.hermite_basis(coupling.knots, x)
        mass = basis.T @ (w[:, None] * basis)
        recovered = numpy.linalg.solve(mass, coupling.moments(smooth_profile(points), points, weights))
        errors.append(l2_against_profile(coupling, recovered))
        best.append(l2_against_profile(coupling, numpy.linalg.solve(mass, basis.T @ (w * smooth_profile(x)))))
    rates = [math.log2(a / b) for a, b in zip(errors[:-1], errors[1:])]
    print(f"  k = {degree}: the recovered content's L2 error " + ", ".join(f"{e:.2e}" for e in errors)
          + "; rates " + ", ".join(f"{r:.2f}" for r in rates)
          + "; the best approximation's " + ", ".join(f"{e:.2e}" for e in best))
    for e, b in zip(errors, best):
        assert e <= 1.01 * b, (errors, best)
    assert rates[-1] >= adapter.BASIS_DEGREE + 1 - 0.25, rates


def test_a_first_order_state_s_temperatures_are_projected():
    """At k = 1 MaNTA hands two nodes a cell, 2N values for the 2N + 2
    entries of the face-knot space, and a projection in its own quadrature
    is singular. The projection of the cellwise linear interpolant with the
    exact mass matrix is well posed and converges at k + 1 = 2."""
    errors = []
    for cells in (12, 24, 48, 96):
        coupling = adapter.MirrorCoupling(CONFIG, numpy.linspace(0.0, 1.0, cells + 1))
        points, weights = manta_nodes_and_weights(cells, 1)
        entries = coupling.projection(smooth_profile(points), points, weights)
        assert numpy.all(numpy.isfinite(entries))
        errors.append(l2_against_profile(coupling, entries))
    rates = [math.log2(a / b) for a, b in zip(errors[:-1], errors[1:])]
    print("  k = 1: the projected temperature's L2 error " + ", ".join(f"{e:.2e}" for e in errors)
          + "; rates " + ", ".join(f"{r:.2f}" for r in rates))
    assert rates[-1] >= 2.0 - 0.25, rates


def test_the_adapter_is_a_fresh_session(coupled):
    """The adapter's solve is a fresh session's resolve on the adapter's
    inputs, opened the same way: the same state to the bit."""
    coupling, states, points, weights, answer, here = coupled
    fresh_coupling = adapter.coupling_from(WHOLE, faces(), mesh_ready=True)
    fresh_coupling.open(points)
    species, momentum = fresh_coupling.inputs(states, points, weights)
    fresh_coupling.session.resolve(species=species, angular_momentum=momentum)
    theirs = fresh_coupling.session.snapshot()
    print(f"  {answer.snapshot.newton_iterations} Newton steps from the table state")
    assert numpy.array_equal(answer.snapshot.state, theirs.state)


def test_the_moment_order_is_chosen_where_its_error_lands(coupled):
    """After its first Solve a session chooses each knot interval's content
    moment order from what its quadrature moves the delivered profiles by
    (MEQ's MomentOrderSelection, Session.select_content_moment_orders()): an
    interval stays at the floor, 3, while the sum over the intervals is
    within a tenth of the target, the greatest gains raised to the order
    asked (6) until it is. The next solve reads the selection, and its answer
    is the order asked everywhere's to within the estimate."""
    coupling, states, points, weights, answer, here = coupled
    # At [accuracy] Target 3e-4, whose budget, 3e-5, raises some of this
    # fixture's intervals and not all: at 1e-3 its estimate at the floor,
    # 8.6e-5, is within the budget, and at 5e-7 no choice meets it.
    loose = SMALL.parent / "loose.toml"
    loose.write_text(SMALL.read_text() + "\n[accuracy]\nTarget = 3e-4\n")
    table = dict(WHOLE, MEQEquilibrium=dict(CONFIG, Config=str(loose)))
    low = adapter.coupling_from(table, faces(), mesh_ready=True)
    low.solve(states, points, weights)
    assert [r["call"] for r in low.timings][-1] == "select"
    selection = low.session.timings().get("content_moment_selection")
    assert selection is not None, "the first Solve made no selection"
    floor, top, orders = selection["floor"], selection["top"], selection["orders"]
    raised = [j for j, order in enumerate(orders) if order == top]
    print(f"  floor {floor}, top {top}: intervals {raised} raised of {len(orders)}; estimate "
          f"{selection['estimate_at_floor']:.1e} at the floor, {selection['estimate_selected']:.1e} selected, "
          f"budget {selection['budget']:.1e}, {selection['seconds']:.2f} s")
    print("  at the floor: " + " ".join(f"{x:.1e}" for x in selection["at_floor"]))
    assert (floor, top) == (3, adapter.CONTENT_MOMENT_ORDER_DEFAULT)
    assert set(orders) <= {floor, top}
    assert selection["estimate_selected"] <= selection["budget"]
    assert 0 < len(raised) < len(orders), "nothing to choose on this fixture: the test reads no selection"
    # The greatest gains first: none left at the floor gains more than one raised.
    gain = [a - b for a, b in zip(selection["at_floor"], selection["at_top"])]
    if raised:
        assert all(gain[j] <= min(gain[r] for r in raised) for j in range(len(orders)) if j not in raised)
    # The next solve reads it, against a fresh session's first Solve there,
    # which holds none and runs the order asked everywhere.
    moved = scaled(states, 1.05)
    on = low.solve(moved, points, weights)
    legs = low.session.timings()
    assert legs["content_moment_selection"]["orders"] == orders
    assert legs["content_moment_order"] == floor and legs["content_moment_raised_order"] == max(orders)
    print(f"  {legs['content_motion_build_raised_points']} of {legs['content_motion_build_points']} points "
          f"above the floor")
    fresh_one = adapter.coupling_from(table, faces(), mesh_ready=True)
    off = fresh_one.solve(moved, points, weights)
    names = list(low.slot_names())
    for name in ("omega", "domega_dx", "n_hat_" + low.ions[0], "dn_hat_dx_" + low.ions[0]):
        k = names.index(name)
        a, b = numpy.asarray(on.slots[k]), numpy.asarray(off.slots[k])
        worst = numpy.max(numpy.abs(a - b)) / numpy.max(numpy.abs(b))
        print(f"  {name} on the selection against the order asked everywhere: {worst:.1e} of its scale")
        assert worst <= 3.0 * selection["estimate_selected"] + 1e-8


def test_meq_s_configuration_inline_is_its_toml_s(coupled):
    """[MEQEquilibrium] Config as the table itself, MEQ's tables beneath it,
    so that one TOML drives MaNTA and MEQ: read relative to BaseDirectory,
    the same session as the path to MEQ's TOML, its first answer the same
    state to the bit; and neither the caller's table nor anything else is
    edited by the coupling. A Config that is neither is refused by name."""
    coupling, states, points, weights, answer, here = coupled
    with open(SMALL, "rb") as f:
        inline = tomllib.load(f)
    held = copy.deepcopy(inline)
    table = dict(CONFIG, Config=inline, BaseDirectory=str(pathlib.Path(SMALL).parent))
    whole = dict(WHOLE, MEQEquilibrium=table)
    other = adapter.coupling_from(whole, faces(), mesh_ready=True)
    assert other.meq_config is not inline
    again = other.solve(states, points, weights)
    assert inline == held, "the coupling edited the table it was handed"
    assert numpy.array_equal(again.snapshot.state, answer.snapshot.state)
    assert numpy.array_equal(again.geometry(points), answer.geometry(points))
    with pytest.raises(ValueError, match="a path to its TOML or the table itself"):
        adapter.MirrorCoupling(dict(CONFIG, Config=3), faces())


def test_the_geometry_is_the_lines(coupled):
    """At the nodes and the faces the geometry is the snapshot's lines, by
    slot name; elsewhere it is refused."""
    coupling, states, points, weights, answer, here = coupled
    at = numpy.concatenate([points, faces()])
    g = answer.geometry(at)
    names = coupling.slot_names()
    assert g.shape == (len(names), at.size)
    lines = answer.snapshot.lines()
    index = coupling.line_index(at)
    row = {name: k for k, name in enumerate(names)}
    assert numpy.array_equal(g[row["Vprime"]], lines["V_prime"][index])
    assert numpy.array_equal(g[row["B_j_0"]], lines["B"][index, 0])
    assert numpy.array_equal(g[row[f"R_j_{NODES - 1}"]], lines["R"][index, -1])
    content = answer.snapshot.content_lines
    assert numpy.array_equal(g[row["omega"]], content["omega"][index])
    mid = (NODES - 1) // 2
    assert numpy.array_equal(g[row[f"n_j_{ION}_{mid}"]], content["n_j"][ION][index, mid])
    with pytest.raises(ValueError, match="not one of the session's lines"):
        answer.geometry([0.5 * (points[0] + points[1])])


def test_the_lines_are_the_faces_nodes_and_star_nodes():
    """The lines frozen at the first solve: the faces and the basis nodes it
    is handed, and under the superconvergent scheme each cell's k + 2 star
    nodes (MaNTA's Postprocessor::starPointsOn()); without it the star
    nodes are not served."""
    points, weights = nodes_and_weights()
    plain = adapter.MirrorCoupling(CONFIG, faces())
    expected = numpy.unique(numpy.concatenate([faces(), points]))
    assert numpy.array_equal(plain.lines_for(points), expected)
    star = adapter.star_points(faces(), TRANSPORT_DEGREE)
    assert star.size == CELLS * (TRANSPORT_DEGREE + 2)
    superconvergent = adapter.MirrorCoupling(CONFIG, faces(), superconvergent=True)
    assert numpy.array_equal(superconvergent.lines_for(points), numpy.unique(numpy.concatenate([expected, star])))
    # The degree is the first Solve's points', k + 1 a cell; a stated one
    # that disagrees is refused there, both named.
    assert superconvergent.transport_degree(points) == TRANSPORT_DEGREE
    stated = adapter.MirrorCoupling(CONFIG, faces(), superconvergent=True, transport_degree=TRANSPORT_DEGREE)
    assert numpy.array_equal(stated.lines_for(points), superconvergent.lines_for(points))
    for scheme in (True, False):
        wrong = adapter.MirrorCoupling(CONFIG, faces(), superconvergent=scheme, transport_degree=TRANSPORT_DEGREE + 1)
        with pytest.raises(ValueError, match=rf"PolynomialDegree = {TRANSPORT_DEGREE + 1}, but its first Solve hands "
                                             rf"{TRANSPORT_DEGREE + 1} basis nodes a cell, degree {TRANSPORT_DEGREE}"):
            wrong.lines_for(points)
    # A scheme off where MaNTA asks for a star node is refused at Geometry,
    # naming where the scheme is read.
    with pytest.raises(ValueError, match="Superconvergent = true"):
        plain.lines_x = plain.lines_for(points)
        plain.line_index(star[:1])


def test_what_the_factory_is_handed():
    """MaNTA hands a registered factory the whole config on both run paths,
    its solver keys under [configuration]: the scheme is its Superconvergent
    (false where absent) and the degree its PolynomialDegree or the alias
    Polynomial_degree, required except on a restart, whose order is the
    file's and which the first Solve's points fix. [MEQEquilibrium] does not
    repeat them: a table that does is refused, saying to delete them. Read
    one table at a time, as a TomlValue must be."""
    points, weights = nodes_and_weights()
    star = adapter.star_points(faces(), TRANSPORT_DEGREE)
    for shape in (lambda c: c, TomlLike):
        on = adapter.coupling_from(shape(WHOLE), faces())
        assert on.superconvergent and on.stated_degree == TRANSPORT_DEGREE
        assert numpy.array_equal(on.lines_for(points), numpy.unique(numpy.concatenate([faces(), points, star])))
        off = adapter.coupling_from(shape({**WHOLE, "configuration": {"PolynomialDegree": TRANSPORT_DEGREE}}),
                                    faces())
        assert not off.superconvergent
        alias = adapter.coupling_from(shape({**WHOLE, "configuration": {"Polynomial_degree": TRANSPORT_DEGREE}}),
                                      faces())
        assert alias.stated_degree == TRANSPORT_DEGREE
        with pytest.raises(ValueError, match="no PolynomialDegree"):
            adapter.coupling_from(shape({**WHOLE, "configuration": {"Superconvergent": True}}), faces())
        for key in ("Superconvergent", "TransportDegree"):
            with pytest.raises(ValueError, match=rf"\[MEQEquilibrium\] {key} is MaNTA's own key.*delete it"):
                adapter.coupling_from(shape({**WHOLE, "MEQEquilibrium": {**CONFIG, key: 3}}), faces())
        with pytest.raises(ValueError, match="whole config"):
            adapter.coupling_from(shape(CONFIG), faces())
        # A restart runs at the file's order: a [configuration] degree that
        # differs is not refused at construction, and the first Solve's
        # points fix k.
        for restart in ("restart", "Restart"):
            restarted = adapter.coupling_from(shape({**WHOLE, "configuration": {
                "PolynomialDegree": TRANSPORT_DEGREE + 1, "Superconvergent": True, restart: True}}), faces())
            assert restarted.stated_degree is None
            assert restarted.transport_degree(points) == TRANSPORT_DEGREE
            assert numpy.array_equal(restarted.lines_for(points), on.lines_for(points))
        # A fresh run's degree that disagrees with the first Solve's points.
        wrong = adapter.coupling_from(shape({**WHOLE, "configuration": {"PolynomialDegree": TRANSPORT_DEGREE + 1}}),
                                      faces())
        with pytest.raises(ValueError, match=f"PolynomialDegree = {TRANSPORT_DEGREE + 1}"):
            wrong.lines_for(points)


def test_the_extension_reaches_meq_only_when_given():
    """[MEQEquilibrium] Extension is MEQ's [source.extension], each key as
    MEQ types it, InnerWidthFraction among them; absent, MEQ's TOML stands
    (GF1's has none, so the extension is off); a key MEQ does not have is
    refused by name, as MEQ's parser refuses it."""
    given = {"Type": "smooth", "Width": 0.05, "InnerWidthFraction": 0.5, "LabelOrder": 2}
    for shape in (lambda c: c, TomlLike):
        off = adapter.coupling_from(shape(WHOLE), faces())
        assert "extension" not in off.meq_config.get("source", {})
        on = adapter.coupling_from(shape({**WHOLE, "MEQEquilibrium": {**CONFIG, "Extension": given}}), faces())
        extension = on.meq_config["source"]["extension"]
        assert extension == given
        assert isinstance(extension["LabelOrder"], int) and isinstance(extension["InnerWidthFraction"], float)
    with pytest.raises(ValueError, match="Extension has no key InnerWidth"):
        adapter.coupling_from({**WHOLE, "MEQEquilibrium": {**CONFIG, "Extension": {"InnerWidth": 0.1}}}, faces())


def test_geometry_and_the_response_at_every_set_in_one_call(coupled):
    """Geometry at the star nodes; applyResponse at the star nodes and the
    basis nodes together, in one call, MaNTA's tier 1 under the
    superconvergent scheme: each column the one at its own line."""
    coupling, states, points, weights, answer, here = coupled
    star = adapter.star_points(faces(), TRANSPORT_DEGREE)
    g = answer.geometry(star)
    assert g.shape == (len(coupling.slot_names()), star.size)
    assert numpy.array_equal(g, answer.slots[:, coupling.line_index(star)])
    dp = direction_of(coupling, points)(states)
    both = numpy.concatenate([star, points])
    together = adapter.response(coupling, answer, states, dp, points, weights, both)
    apart = adapter.response(coupling, answer, states, dp, points, weights, points)
    assert together.shape == (len(coupling.slot_names()), both.size)
    assert numpy.array_equal(together[:, star.size:], apart, equal_nan=True)


def direction_of(coupling, points):
    """A direction of MaNTA's state: each content and L shaped by a tenth of
    a sine, the energies by a tenth of a cosine."""
    x = numpy.asarray(points)
    shapes = (0.1 * numpy.sin(3.0 * x), 0.1 * numpy.cos(2.5 * x), 0.1 * numpy.cos(3.5 * x), 0.1 * numpy.sin(2.0 * x))
    return lambda states: {"Variable": numpy.column_stack([
        shape * states["Variable"][:, k] for k, shape in enumerate(shapes)])}


def test_pi_prime_is_pi_differenced(coupled):
    """Pi' dp against Richardson's extrapolation of central differences of
    Pi: the moments exact (linear), the temperatures' projections to
    round-off over the step."""
    coupling, states, points, weights, answer, here = coupled
    dp = direction_of(coupling, points)(states)
    exact = coupling.direction(states, dp, points, weights)

    def flat(species, momentum):
        out = []
        for name in coupling.ions:
            m = species[name]["maxwellians"][0]
            out.append(numpy.concatenate([m["content"].value, m["content"].derivative]))
        out.append(numpy.concatenate([momentum.value, momentum.derivative]))
        ti = species[coupling.ions[0]]["maxwellians"][0]["temperature"]
        te = species[coupling.electron]["maxwellians"][0]["temperature"]
        out.append(numpy.concatenate([ti.value, ti.derivative]))
        out.append(numpy.concatenate([te.value, te.derivative]))
        return out

    def at(h):
        moved = {"Variable": states["Variable"] + h * dp["Variable"]}
        return flat(*coupling.inputs(moved, points, weights))

    e = 2.0e-3
    rungs = [at(2 * e), at(-2 * e), at(e), at(-e)]
    mine = [numpy.concatenate([exact["contents"][n].value, exact["contents"][n].derivative]) for n in coupling.ions]
    mine.append(numpy.concatenate([exact["angular_momentum"].value, exact["angular_momentum"].derivative]))
    mine.append(numpy.concatenate([exact["ion_temperature"].value, exact["ion_temperature"].derivative]))
    mine.append(numpy.concatenate([exact["electron_temperature"].value, exact["electron_temperature"].derivative]))
    for k, name in enumerate(coupling.ions + ["L", "T_i", "T_e"]):
        a2, b2, a1, b1 = (r[k] for r in rungs)
        richardson = (4.0 * (a1 - b1) / (2 * e) - (a2 - b2) / (4 * e)) / 3.0
        scale = numpy.max(numpy.abs(mine[k]))
        miss = numpy.max(numpy.abs(richardson - mine[k]))
        # The ladder's own spread, and each rung's rounding over the step.
        spread = numpy.max(numpy.abs((a1 - b1) / (2 * e) - (a2 - b2) / (4 * e)))
        guard = 16 * numpy.finfo(float).eps * max(numpy.max(numpy.abs(r[k])) for r in rungs) / e
        print(f"  Pi' {name}: {miss / scale:.3e} of its scale, the spread {spread / scale:.3e}, "
              f"the rounding {guard / scale:.3e}")
        assert miss <= spread + guard, name


#: Richardson's noise against the fourth difference's, per unit of the step:
#: under a noise of one size on every solve, Richardson's coefficients
#: ( -1/12, 2/3, -2/3, 1/12 )/eps have Sum c^2 = 0.9028/eps^2, and the fourth
#: difference's ( 1, -4, 6, -4, 1 ) Sum c^2 = 70, so Richardson's standard
#: deviation is sqrt( 0.9028/70 )/eps = 0.1136/eps times the fourth
#: difference's. The two combinations are odd and even in the step, so their
#: noises are uncorrelated.
RICHARDSON_PER_FOURTH_DIFFERENCE = (0.9027777777777778 / 70.0) ** 0.5

#: The fourth differences a noise scale is pooled over: eleven neighbouring
#: entries of a slot, the window shifted inside the slot at its ends.
NOISE_WINDOW = 11

#: How many of those scales bound a Richardson noise: with the noise's size
#: one over the window and Gaussian, a draw beyond ten times the window's
#: largest fourth difference (times RICHARDSON_PER_FOURTH_DIFFERENCE/eps) has
#: probability 2.1e-9 (MEASUREMENTS.md M-621).
NOISE_BOUND = 10.0


def noise_bound(rungs, base, eps):
    """Each entry's bound on the noise Richardson's extrapolation of
    ``rungs`` (at +2 eps, -2 eps, +eps, -eps, entries on the last axis)
    carries: NOISE_BOUND times RICHARDSON_PER_FOURTH_DIFFERENCE/eps times
    the largest fourth difference a2 - 4 a1 + 6 f0 - 4 b1 + b2 over the
    entry's window. The fourth difference annihilates the cubic the step
    leaves, so it is the solves' noise over the inputs -- each solve's own,
    whatever its start -- and nothing of the response."""
    a2, b2, a1, b1 = rungs
    fourth = numpy.abs(a2 - 4.0 * a1 + 6.0 * base - 4.0 * b1 + b2)
    count = fourth.shape[-1]
    width = min(NOISE_WINDOW, count)
    windows = numpy.lib.stride_tricks.sliding_window_view(fourth, width, axis=-1).max(axis=-1)
    first = numpy.clip(numpy.arange(count) - width // 2, 0, count - width)
    return NOISE_BOUND * RICHARDSON_PER_FOURTH_DIFFERENCE / eps * windows[..., first]


def test_the_response_is_the_solves_differenced(coupled):
    """applyResponse's G' dp against Richardson's extrapolation of the
    adapter's solves at -+ 1e-3 and -+ 2e-3 of dp, entry by entry, to MEQ's
    accuracy target of each slot's scale beside 4/3 of the ladder's spread
    D1 - D2 (Richardson is D2 + ( 4/3 )( D1 - D2 ) exactly, so whatever
    error the fine rungs carry beyond the coarse reaches it at 4/3 of the
    spread, and on the slots that barely move it is theirs), a round-off
    guard, and a bound on the solves' noise over the inputs (noise_bound():
    the fourth difference of the rungs and the base, MEASUREMENTS.md M-621).
    A slot whose noise bound is within the target of its response is
    resolved by the differences and held to the target; one whose bound
    is not -- the lines' lengths and their x-derivatives, which move by
    1e-3 of themselves along this direction -- can only be shown
    consistent with the differences within that bound, and the test says
    which slots those are and by how much."""
    coupling, states, points, weights, answer, here = coupled
    dp = direction_of(coupling, points)(states)
    exact = adapter.response(coupling, answer, states, dp, points, weights, points)
    eps = 1.0e-3
    served = []
    for e in (2 * eps, -2 * eps, eps, -eps):
        moved = {"Variable": states["Variable"] + e * dp["Variable"]}
        served.append(coupling.solve(moved, points, weights, answer).geometry(points))
    coupling.solve(states, points, weights, answer)
    a2, b2, a1, b1 = served
    richardson = (4.0 * (a1 - b1) / (2 * eps) - (a2 - b2) / (4 * eps)) / 3.0
    spread = numpy.abs((a1 - b1) / (2 * eps) - (a2 - b2) / (4 * eps))
    size = numpy.max(numpy.abs(numpy.stack(served)), axis=0)
    rounding = 16 * numpy.finfo(float).eps * size / eps
    noise = noise_bound(served, answer.geometry(points), eps)
    over, worst, unresolved = [], [], []
    for k, name in enumerate(coupling.slot_names()):
        scale = numpy.max(numpy.abs(exact[k]))
        if scale == 0.0:
            continue
        miss = numpy.abs(richardson[k] - exact[k])
        bound = TARGET * scale + 4.0 / 3.0 * spread[k] + rounding[k] + noise[k]
        resolved = numpy.max(noise[k]) <= TARGET * scale
        if not resolved:
            unresolved.append(f"{name} {numpy.max(noise[k]) / scale:.1e}")
        j = int(numpy.argmax(miss - bound))
        worst.append((numpy.max(miss / bound), name, numpy.max(miss) / scale))
        if miss[j] > bound[j]:
            what = "resolved, held to the target" if resolved else "not resolvable at this step, held within its noise bound"
            over.append(f"{name} ({what}) at line {j}: {miss[j] / scale:.3e} of its scale, bound {bound[j] / scale:.3e}")
    worst.sort(reverse=True)
    print("  G' dp against the solves differenced, the slots nearest their bounds (miss over bound; the worst "
          "miss of its scale):", ", ".join(f"{n} {r:.2f} ({m:.1e})" for r, n, m in worst[:10]))
    print(f"  not resolvable by differencing at eps = {eps} (the noise bound, of each slot's scale):",
          ", ".join(unresolved) if unresolved else "none")
    assert not over, "G' dp is not the solves differenced: " + "; ".join(over)


def test_the_held_content_step_reaches_the_exact_steps_answer(coupled):
    """Session.set_content_chord() (CONTENT-CHORD-PLAN.md CC-1): two
    resolves along dp from the fixture's answer, with the content step
    prepared at every Newton step and then held across steps and from the
    first resolve to the second; and meq.manta holds it by default, at
    CONTENT_CHORD_THETA_DEFAULT and CONTENT_CHORD_USES_DEFAULT, off at
    ContentChordTheta = 0. The held run takes the held step at some
    steps, the second resolve's first among them (carried from the first's
    solver), and every slot it serves is the exact run's to MEQ's accuracy
    target of the slot's scale: the residual and the stopping test are
    exact, so the two paths end inside one tolerance."""
    coupling, states, points, weights, answer, here = coupled
    dp = direction_of(coupling, points)(states)

    def run(theta, uses):
        coupling.session.set_content_chord(theta, uses)
        served = []
        for e in (1.0e-3, 2.0e-3):
            moved = {"Variable": states["Variable"] + e * dp["Variable"]}
            got = coupling.solve(moved, points, weights, answer)
            served.append((got.geometry(points), coupling.session.timings()))
        return served

    try:
        exact = run(0.0, 0)
        held = run(0.1, 4)
    finally:
        coupling.session.set_content_chord(*coupling.content_chord)
        coupling.solve(states, points, weights, answer)
    assert coupling.content_chord == (adapter.CONTENT_CHORD_THETA_DEFAULT, adapter.CONTENT_CHORD_USES_DEFAULT), \
        "meq.manta holds the content step by default"
    off = adapter.MirrorCoupling(dict(CONFIG, ContentChordTheta=0), faces())
    assert off.content_chord == (0.0, 0)
    assert coupling.content_moment_selection
    assert not adapter.MirrorCoupling(dict(CONFIG, ContentMomentSelection=False), faces()).content_moment_selection
    with pytest.raises(ValueError):
        adapter.MirrorCoupling(dict(CONFIG, ContentMomentSelection=1), faces())
    for (_, legs) in exact:
        assert legs["content_steps_held"] == 0
        assert legs["content_steps_prepared"] == legs["newton_iterations"]
    for k, (_, legs) in enumerate(held):
        print(f"  resolve {k}: {legs['newton_iterations']} Newton steps, {legs['content_steps_prepared']} "
              f"prepared, {legs['content_steps_held']} held (exact: {exact[k][1]['newton_iterations']} steps)")
        assert legs["content_steps_prepared"] + legs["content_steps_held"] == legs["newton_iterations"]
    assert held[1][1]["content_steps_held"] > 0, "the second resolve took no held step"
    worst = []
    names = coupling.slot_names()
    # A node's height and its slope are read against the line's: at the
    # midplane node both are zero but for round-off.
    lines = {kind: [k for k, name in enumerate(names) if name.startswith(kind + "_")] for kind in ("Z_j", "dZ_j_dx")}
    for (a, _), (b, _) in zip(exact, held):
        for k, name in enumerate(names):
            of = next((rows for rows in lines.values() if k in rows), [k])
            scale = numpy.max(numpy.abs(a[of]))
            if scale == 0.0:
                continue
            worst.append((numpy.max(numpy.abs(a[k] - b[k])) / scale, name))
    worst.sort(reverse=True)
    print("  held against exact, the slots furthest apart (of each slot's scale):",
          ", ".join(f"{n} {r:.1e}" for r, n in worst[:6]))
    assert worst[0][0] <= TARGET, f"{worst[0][1]} is {worst[0][0]:.2e} of its scale from the exact steps' answer"


def test_a_solve_from_the_last_answer_lays_no_points_at_its_first_residual(coupled):
    """The moments' points are held across solves (GradShafranovSolver::
    HeldMomentPoints): a solve warm from the session's last answer starts
    where the last solver ended, so its first residual reads the points that
    solver laid last, and it lays one set a Newton step, at the step's new
    state, and no more. Three resolves along dp, the second and third warm
    from the first: the second's first residual is served, the third's,
    after a resolve elsewhere, is laid; and the two reach the same answer to
    the bit, since the held points are the laid ones."""
    coupling, states, points, weights, answer, here = coupled
    dp = direction_of(coupling, points)(states)
    moved = lambda e: {"Variable": states["Variable"] + e * dp["Variable"]}  # noqa: E731
    try:
        first = coupling.solve(moved(1.0e-3), points, weights, answer)
        second = coupling.solve(moved(2.0e-3), points, weights, first)
        held = coupling.session.timings()
        coupling.solve(moved(3.0e-3), points, weights, first)
        again = coupling.solve(moved(2.0e-3), points, weights, first)
        laid = coupling.session.timings()
    finally:
        coupling.solve(states, points, weights, answer)
    for name, legs in (("from the last answer", held), ("after a resolve elsewhere", laid)):
        print(f"  {name}: {legs['newton_iterations']} Newton steps, {legs['content_refreshes']} refreshes, "
              f"{legs['content_point_builds']} builds without the motion, {legs['content_point_serves']} held")
    assert held["newton_iterations"] > 0, "the resolve took no Newton step"
    assert held["content_point_serves"] == 1, "the first residual did not read the last solver's points"
    assert held["content_point_builds"] <= held["newton_iterations"], \
        "a solve from the last answer laid more than one set of points a Newton step"
    assert laid["content_point_serves"] == 0 and laid["content_point_builds"] > laid["newton_iterations"], \
        "the comparison solve was served: it compares nothing"
    assert numpy.array_equal(again.snapshot.state, second.snapshot.state)
    assert numpy.array_equal(again.geometry(points), second.geometry(points))


def test_a_reset_run_repeats_its_first_run_to_the_bit(coupled):
    """MaNTA's resetForRun(): a solver reused for a second run starts cold, as
    a fresh one does. After reset() the coupling opens a new session at the
    next solve, its lines frozen again, and repeats the first run's answer
    to the bit; without it the second run would start warm from the first's
    last state."""
    coupling, states, points, weights, answer, here = coupled
    coupling.reset()
    assert coupling.session is None and coupling.lines_x is None
    again = coupling.solve(states, points, weights)
    assert numpy.array_equal(again.snapshot.state, answer.snapshot.state)
    assert numpy.array_equal(again.geometry(points), answer.geometry(points))


def test_a_content_that_is_not_positive_is_refused(coupled):
    coupling, states, points, weights, answer, here = coupled
    bad = {"Variable": states["Variable"].copy()}
    bad["Variable"][3, CONFIG["Contents"][ION]] = 0.0
    with pytest.raises(ValueError, match=f"'{ION}'"):
        coupling.inputs(bad, points, weights)


def _manta_with_models():
    """MaNTA's python, where it is on the path and has EquilibriumModel."""
    if importlib.util.find_spec("manta") is None:
        return False
    import manta
    return hasattr(manta, "EquilibriumModel")


@pytest.mark.skipif(not _manta_with_models(),
                    reason="no manta with EquilibriumModel imports here: MaNTA's build/release/python is not on "
                           "the path")
def test_the_model_registers_with_manta(coupled):
    """The model is a manta.EquilibriumModel: it registers by name, declares
    its slots, and answers Solve and Geometry through MaNTA's base."""
    import manta

    coupling, states, points, weights, answer, here = coupled
    theirs = numpy.asarray(manta.getPhysicsNodes(list(faces()), TRANSPORT_DEGREE, True))
    assert numpy.array_equal(adapter.star_points(faces(), TRANSPORT_DEGREE), theirs)
    made = adapter.model(WHOLE, manta.Grid(list(faces())), mesh_ready=True)
    assert isinstance(made, manta.EquilibriumModel)
    # MaNTA calls WriteRestart only where the spec it reads says so, and
    # names the file from the spec's name: <base>.restart.meq.nc.
    assert made.spec.writesRestart, "MaNTA would never call the model's WriteRestart"
    assert made.spec.name.lower() == "meq"
    manta.registerEquilibriumModel("MEQ", lambda config, grid: adapter.model(config, grid, mesh_ready=True))
    equilibrium = made.Solve(states, points, weights, 0.0, None)
    assert numpy.array_equal(made.Geometry(equilibrium, points), answer.geometry(points))
    # resetForRun() through MaNTA's base: the next run repeats the first.
    made.resetForRun()
    repeated = made.Solve(states, points, weights, 0.0, None)
    assert numpy.array_equal(made.Geometry(repeated, points), answer.geometry(points))


def test_the_output_points_are_served_for_their_values_only(coupled):
    """MaNTA's output points, x_i = lo + i ( hi - lo )/( n - 1 ) with n its
    [configuration] OutputPoints (301 by default, OUTPUT_POINTS here), where its NetCDF output
    and its restart file read every slot: frozen at the first solve, those
    that are no physics line as lines for their values only. Each is served
    by Geometry; the values there are the extraction at that label, the
    same bits as a session that holds it as a physics line; an
    applyResponse asked there is refused by name, and none is assembled."""
    coupling, states, points, weights, answer, here = coupled
    count = coupling.output_count
    assert count == OUTPUT_POINTS
    grid = numpy.array([0.0 + i * (1.0 - 0.0) / (count - 1) for i in range(count)])
    only = coupling.output_x
    assert only.size + numpy.intersect1d(grid, coupling.lines_x).size == count
    assert numpy.array_equal(numpy.union1d(only, numpy.intersect1d(grid, coupling.lines_x)), grid)
    assert numpy.array_equal(answer.snapshot.decisions()["output_psi_n"], coupling.psi_n(only))
    names = coupling.slot_names()
    g = answer.geometry(grid)
    assert g.shape == (len(names), count)
    # One point a call, as MaNTA writes: the same columns.
    timed = __import__("time").perf_counter()
    one = numpy.column_stack([answer.geometry([x]) for x in grid])
    timed = __import__("time").perf_counter() - timed
    print(f"  {count} single-point Geometry calls: {timed * 1e3:.1f} ms, {timed / count * 1e6:.1f} us a call")
    assert numpy.array_equal(one, g)

    # The same labels as physics lines: a session whose physics lines are
    # this one's output-only lines (and the band's two ends, the faces 0 and
    # 1) and whose output-only lines are this one's interior physics lines.
    swapped = adapter.coupling_from(WHOLE, faces(), mesh_ready=True)
    swapped.lines_for = lambda points: numpy.concatenate([[0.0], only, [1.0]])
    swapped.output_points_for = lambda lines: coupling.lines_x[1:-1]
    theirs = swapped.solve(states, points, weights)
    assert numpy.array_equal(theirs.snapshot.state, answer.snapshot.state)
    mine_out, theirs_in = answer.snapshot.lines(output=True), theirs.snapshot.lines()
    mine_in, theirs_out = answer.snapshot.lines(), theirs.snapshot.lines(output=True)
    for key in mine_out:
        if key == "s":
            continue
        assert numpy.array_equal(mine_out[key], theirs_in[key][1:-1]), key
        assert numpy.array_equal(mine_in[key][1:-1], theirs_out[key]), key
    assert numpy.array_equal(answer.geometry(only), theirs.geometry(only))
    assert numpy.array_equal(answer.geometry(coupling.lines_x[1:-1]), theirs.geometry(coupling.lines_x[1:-1]))

    # No response there: refused by name, alone or beside a physics point.
    dp = direction_of(coupling, points)(states)
    for asked in (only[:1], numpy.concatenate([points[:2], only[3:4]])):
        with pytest.raises(ValueError, match=r"one of MaNTA's output points.*no response is assembled there"):
            adapter.response(coupling, answer, states, dp, points, weights, asked)
    # A point that is neither is refused as before.
    with pytest.raises(ValueError, match="not one of the session's lines"):
        answer.geometry([0.5 * (only[0] + only[1])])


def test_the_output_count_is_manta_s():
    """[configuration] OutputPoints sets the count, MaNTA's 301 where it is
    absent; fewer than two is refused, as MaNTA's grid formula needs two."""
    points, weights = nodes_and_weights()
    for shape in (lambda c: c, TomlLike):
        unset = {**WHOLE, "configuration": {k: v for k, v in WHOLE["configuration"].items() if k != "OutputPoints"}}
        default = adapter.coupling_from(shape(unset), faces())
        assert default.output_count == adapter.OUTPUT_POINTS_DEFAULT
        eleven = adapter.coupling_from(shape({**WHOLE, "configuration": {**WHOLE["configuration"],
                                                                         "OutputPoints": 11}}), faces())
        lines = eleven.lines_for(points)
        out = eleven.output_points_for(lines)
        grid = numpy.array([i * 1.0 / 10 for i in range(11)])
        # x = 0.5 and the ends are faces; the other eight are no line.
        assert numpy.array_equal(out, numpy.setdiff1d(grid, faces()))
        with pytest.raises(ValueError, match="OutputPoints = 1"):
            adapter.coupling_from(shape({**WHOLE, "configuration": {**WHOLE["configuration"],
                                                                    "OutputPoints": 1}}), faces())


#: MEQ's degree for the lines differenced. B along a line is a fit to 128 points
#: of it (MEASUREMENTS.md M-787), so every B_j of the line kinks where any of
#: them crosses an element face, by a jump that falls with k.
LINES_DEGREE = 3

#: The line's x-derivatives the band's polynomial in psi gives exactly, and
#: the values they are of, by slot.
X_DERIVATIVES = {"dL_par_lower_dx": "L_par_lower", "dL_par_upper_dx": "L_par_upper"}


#: The lines' centres and the steps about them that _lines_differenced reads.
LINES_CENTRES = numpy.array([0.23, 0.51, 0.77])
LINES_H = 1.0e-3
LINES_STEPS = numpy.array([0.5, 1.0, 2.0, 4.0])
#: The nodes' steps, in LINES_H as well, down to 2e-6 of x: which steps are
#: clear of a kink is the mesh's. On the fixture's at k = 3 one lies between
#: 5e-4 and 1e-3 of x from two of the three centres.
NODES_STEPS = 2.0 ** numpy.arange(-9, 3)


@pytest.fixture(scope="module")
def lined(coupled):
    """One session at LINES_DEGREE, its lines at MaNTA's points, the centres
    and their neighbours, solved once at the fixture's state: the cases
    below only read its geometry."""
    coupling, states, points, weights, answer, here = coupled
    steps = numpy.union1d(LINES_STEPS, NODES_STEPS)
    extra = numpy.concatenate([LINES_CENTRES[:, None] - LINES_H * steps[None, :],
                               LINES_CENTRES[:, None] + LINES_H * steps[None, :]], axis=1).ravel()
    session = adapter.MirrorCoupling({**CONFIG, "PolynomialDegree": LINES_DEGREE}, faces(), mesh_ready=True,
                                     output_points=OUTPUT_POINTS)
    session.open(numpy.concatenate([points, LINES_CENTRES, extra]))
    return session, session.solve(states, points, weights)


def _lines_differenced(lined, pairs, exact_slots, steps=LINES_STEPS, clear_of_kinks=False):
    """The x-derivatives in ``pairs`` ({derivative: value}) at three lines
    against Richardson's extrapolation of the served values on neighbouring
    lines at x -+ h/2, h, 2h and 4h of one session (one band, so the values
    are one function of x), at matched s: each held to the ladder's spread
    and the rungs' rounding, and beside them, for a slot not in
    ``exact_slots``, MEQ's accuracy target of its scale. The three narrowest
    ``steps`` are read, or, ``clear_of_kinks``, at each line and kind the three
    neighbouring ones whose spread is least over the kind's slots, which the
    differences choose and the derivative judged has no part in; that spread
    is then held under the target too, so a kink no step is clear of fails.
    Prints each kind's central differences' miss as h halves; returns the
    slots over."""
    lined, at = lined
    centres, h = LINES_CENTRES, LINES_H
    row = {name: k for k, name in enumerate(lined.slot_names())}
    exact = at.geometry(centres)
    eps = numpy.finfo(float).eps
    differences = []
    for step in steps:
        plus, minus = at.geometry(centres + h * step), at.geometry(centres - h * step)
        differences.append((plus - minus) / (2.0 * h * step))
    size = numpy.max(numpy.abs(numpy.stack([at.geometry(centres + h * s) for s in numpy.concatenate([steps, -steps])])),
                     axis=0)
    # Richardson's extrapolations of neighbouring steps, and each one's distance
    # from the next.
    rich = numpy.stack([(4.0 * d - wider) / 3.0 for d, wider in zip(differences, differences[1:])])
    spreads = numpy.abs(rich[:-1] - rich[1:])
    kind_of = {name: name.rstrip("0123456789").rstrip("_") for name in pairs}
    scale_of = {name: numpy.max(numpy.abs(exact[row[name]])) for name in pairs}
    rung = {kind: numpy.zeros(len(centres), int) for kind in kind_of.values()}
    over, ladder = [], {}
    if clear_of_kinks:
        for kind in rung:
            worst = numpy.max([spreads[:, row[value]] / scale_of[name] for name, value in pairs.items()
                               if kind_of[name] == kind], axis=0)
            rung[kind] = numpy.argmin(worst, axis=0)
            least = numpy.min(worst, axis=0)
            print(f"  {kind}: read from h x " + ", ".join(f"{steps[r]:g}" for r in rung[kind])
                  + ", spread " + ", ".join(f"{s:.1e}" for s in least))
            over += [f"{kind} at x = {centres[k]}: no step is clear of a kink, the least spread {least[k]:.3e}"
                     for k in numpy.flatnonzero(least > TARGET)]
    for name, value in pairs.items():
        d, v = row[name], row[value]
        kind, scale = kind_of[name], scale_of[name]
        misses = [numpy.max(numpy.abs(diff[v] - exact[d])) / scale for diff in differences]
        ladder[kind] = numpy.maximum(ladder.get(kind, numpy.zeros(len(steps))), misses)
        at_rung = (rung[kind], v, numpy.arange(len(centres)))
        rounding = 16.0 * eps * numpy.max(size[v]) * 3.0 / (2.0 * h * steps[rung[kind]])
        limit = spreads[at_rung] + rounding + (0.0 if name in exact_slots else TARGET * scale)
        miss = numpy.abs(rich[at_rung] - exact[d])
        if numpy.any(miss > limit):
            k = int(numpy.argmax(miss - limit))
            over.append(f"{name} at x = {centres[k]}: {miss[k] / scale:.3e} of its scale, bound {limit[k] / scale:.3e}")
    for kind, misses in ladder.items():
        print(f"  {kind}: central differences at h x " + ", ".join(f"{s:g}" for s in steps) + " miss by "
              + ", ".join(f"{m:.2e}" for m in misses))
    return over


def test_the_lengths_x_derivatives_are_the_lines_differenced(lined):
    """dL_par_*_dx are the band's own psi-derivatives under L's rule: the
    served values' derivatives, to the ladder's spread and rounding, the
    central differences falling at their order as h halves."""
    over = _lines_differenced(lined, X_DERIVATIVES, tuple(X_DERIVATIVES))
    assert not over, "an x-derivative is not its served values differenced: " + "; ".join(over)


def test_v_primes_x_derivative_is_nearer_a_finer_bands_than_its_difference(lined, coupled):
    """dVprime_dx is the band's equation's (MEASUREMENTS.md M-826), not V''s
    own slope, from which it differs by the band's truncation: against the
    slope of a band of 49 nodes' V', it is the nearer of the two at every
    line."""
    _, states, points, weights, _, _ = coupled
    centres, h = LINES_CENTRES, LINES_H
    around = numpy.concatenate([centres + h * step for step in (-1.0, -0.5, 0.5, 1.0)])
    fine = adapter.MirrorCoupling({**CONFIG, "PolynomialDegree": LINES_DEGREE, "MirrorBandPsiNodes": 49,
                                   "MirrorBandSigmaNodes": 49}, faces(), mesh_ready=True, output_points=OUTPUT_POINTS)
    fine.open(numpy.concatenate([points, centres, around]))

    def slope(session, at):
        value = [at.geometry(centres + h * step)[list(session.slot_names()).index("Vprime")]
                 for step in (-1.0, -0.5, 0.5, 1.0)]
        return (4.0 * (value[2] - value[1]) / h - (value[3] - value[0]) / (2.0 * h)) / 3.0

    session, at = lined
    exact = slope(fine, fine.solve(states, points, weights))
    served = numpy.abs(at.geometry(centres)[list(session.slot_names()).index("dVprime_dx")] - exact)
    differenced = numpy.abs(slope(session, at) - exact)
    print(f"  dVprime_dx {exact}: the served misses by {served}, V' differenced by {differenced}")
    assert numpy.all(served < differenced)


def test_the_nodes_x_derivatives_are_the_lines_differenced(lined):
    """dR_j_dx, dZ_j_dx and dB_j_dx are the served R_j's, Z_j's and B_j's x-derivatives at
    fixed s, to MEQ's accuracy target of each slot's scale beside the ladder's
    spread and rounding: the band's map read exactly, B_j's the fit's to q~'s
    gradient (MEASUREMENTS.md M-605, M-787). At steps clear of the fit's kinks,
    where a derivative is one number."""
    pairs = {}
    for j in range(NODES):
        pairs[f"dR_j_dx_{j}"] = f"R_j_{j}"
        pairs[f"dB_j_dx_{j}"] = f"B_j_{j}"
        # The midplane node and the throats are at one Z on every line.
        if j not in (0, (NODES - 1) // 2, NODES - 1):
            pairs[f"dZ_j_dx_{j}"] = f"Z_j_{j}"
    over = _lines_differenced(lined, pairs, (), NODES_STEPS, clear_of_kinks=True)
    assert not over, "a node's x-derivative is not its served value's: " + "; ".join(over[:6])
#: MaNTA's GF1 (tests/data/mirror-manta-gf1.toml) and its initial state at its
#: basis nodes (manta-gf1-initial.dat): the first Solve whose resolve from the
#: tables crawls (MEASUREMENTS.md M-604).
MANTA_GF1 = FIXTURES / "mirror-manta-gf1.toml"
MANTA_GF1_TABLE = {"Config": str(MANTA_GF1), "Ions": ["deuterium"], "Electron": "electron",
                   "Charges": {"deuterium": 1.0}, "Contents": {"deuterium": 0}, "IonEnergy": 2, "ElectronEnergy": 3,
                   "AngularMomentum": 1, "ContentScale": 4.2540824288100614e+19, "EnergyScale": 6815.791466549448,
                   "MomentumScale": 0.0062272628562176245, "MirrorNodeCount": 65}


def manta_gf1_initial_on(cells):
    """MaNTA's GF1 initial state (manta-gf1-initial.dat, 8 cells at k = 3)
    on `cells` cells: the 8 cells' cubics at the new cells' Chebyshev
    nodes, the weights MaNTA's interpolatory rule; 8 cells is the file's
    own nodes and weights. tools/manta-proxy/proxy.py's construction."""
    rows = numpy.loadtxt(FIXTURES / "manta-gf1-initial.dat")
    k = 3
    if cells == 8:
        return rows[:, 0], rows[:, 1], {"Variable": rows[:, 2:], "Scalars": numpy.zeros(0)}
    coarse = numpy.linspace(0.0, 1.0, 9)
    x8, v8 = rows[:, 0].reshape(8, k + 1), rows[:, 2:].reshape(8, k + 1, -1)
    faces = numpy.linspace(0.0, 1.0, cells + 1)
    points = adapter.star_points(faces, k - 1)

    def lagrange(nodes, t):
        out = numpy.ones((t.size, nodes.size))
        for i in range(nodes.size):
            for j in range(nodes.size):
                if i != j:
                    out[:, i] *= (t - nodes[j]) / (nodes[i] - nodes[j])
        return out

    cell = numpy.clip(numpy.searchsorted(coarse, points, side="right") - 1, 0, 7)
    variables = numpy.zeros((points.size, v8.shape[2]))
    for c in range(8):
        on = cell == c
        variables[on] = lagrange(x8[c], points[on]) @ v8[c]
    g, gw = numpy.polynomial.legendre.leggauss(k + 2)
    g, gw = 0.5 * (g + 1.0), 0.5 * gw
    t = (points[:k + 1] - faces[0]) / (faces[1] - faces[0])
    weights = numpy.tile((faces[1] - faces[0]) * (gw @ lagrange(t, g)), cells)
    return points, weights, {"Variable": variables, "Scalars": numpy.zeros(0)}


@pytest.mark.long
@pytest.mark.parametrize("cells", [8, 16])
def test_manta_s_first_gf1_solve_continues_from_the_tables(cells):
    """MaNTA's first Solve on its GF1 from its initial state, on the file's
    8 cells and on 16: it reaches MaNTA's inputs, lambda = 1, and resolved
    again there it does not move. A stage the bordered Newton refuses (a
    trial step that would take a density negative, or a crawl) is allowed
    only as the continuation's own: the next stage half as far from the last
    stage reached. Every stage it accepts is one with no crawl, and every
    density it delivers is positive. Route A's content rows hold this with
    the inner label's end slopes tied (meq::ContentSystem::innerSlopeTie(),
    MEASUREMENTS.md M-693); without the tie the rows' Schur complement is
    singular along those slopes and the continuation stops at lambda 0.109
    (8 cells) and 0.234 (16 cells) (M-604)."""
    points, weights, states = manta_gf1_initial_on(cells)
    mesh = fresh("manta-gf1/mesh")
    assert run_binary(MANTA_GF1, mesh, wrapper=True) == 0
    here = fresh(f"manta-gf1/run-{cells}")
    for one in mesh.iterdir():
        if one.suffix in (".msh", ".meq-mesh"):
            shutil.copy(one, here / one.name)
    old = os.getcwd()
    os.chdir(here)
    try:
        coupling = adapter.coupling_from({"configuration": {"PolynomialDegree": 3}, "MEQEquilibrium": MANTA_GF1_TABLE},
                                         numpy.linspace(0.0, 1.0, cells + 1), mesh_ready=True)
        answer = coupling.solve(states, points, weights)
        print(f"  the continuation's stages, ( lambda, Newton steps or why ): {coupling.stages}")
        reached = 0.0
        for at, (target, outcome) in enumerate(coupling.stages):
            if isinstance(outcome, int):
                reached = target
                continue
            assert at + 1 < len(coupling.stages), f"the continuation ends on a refused stage: {coupling.stages}"
            assert coupling.stages[at + 1][0] == reached + 0.5 * (target - reached), \
                f"a refused stage not halved: {coupling.stages}"
        assert coupling.stages[-1][0] == 1.0 and isinstance(coupling.stages[-1][1], int)
        assert answer.snapshot.longest_crawl == 0
        for name, delivered in answer.snapshot.delivered_contents.items():
            assert numpy.all(numpy.asarray(delivered) > 0.0), f"{name}'s delivered content is not positive"
        # Its inputs are MaNTA's own: resolved at them again from the answer,
        # the state moves by the Newton's own tolerance, in at most one step.
        coupling.session.resolve(species=answer.species, angular_momentum=answer.momentum)
        again = coupling.session.snapshot()
        gap = numpy.max(numpy.abs(again.state - answer.snapshot.state)) / numpy.max(numpy.abs(answer.snapshot.state))
        print(f"  resolved again at MaNTA's inputs: {again.newton_iterations} Newton steps, the state moved {gap:.3e}")
        assert again.newton_iterations <= 1 and gap <= 1.0e-10
    finally:
        os.chdir(old)


def test_a_continuation_that_cannot_step_is_refused_by_name(coupled):
    """Every stage refused: the step halves from the whole way down to
    [MEQEquilibrium] ContinuationMinimumStep, and the first Solve is refused
    naming where the continuation stopped and the key. The session's resolve
    is stood in for by one that refuses, from the coupled session's own
    opening state."""
    coupling, states, points, weights, answer, here = coupled
    stingy = adapter.coupling_from({**WHOLE, "MEQEquilibrium": {**CONFIG, "ContinuationMinimumStep": 0.25}}, faces(),
                                   mesh_ready=True)
    stingy.open(points)

    class Refusing:
        def __init__(self, session):
            self.session = session

        def snapshot(self):
            return self.session.snapshot()

        def resolve(self, **kwargs):
            raise meq.SolveError("meq: resolve() did not converge (a stand-in)")

    stingy.session = Refusing(stingy.session)
    with pytest.raises(meq.SolveError, match=r"continuation .* stopped at lambda = 0\.0: the stage to lambda = "
                                             r"0\.25 refused or stopped at a crawl \(meq: resolve\(\) did not "
                                             r"converge \(a stand-in\)\).*ContinuationMinimumStep = 0\.25"):
        stingy.continue_to(states, points, weights)
    assert [stage[0] for stage in stingy.stages] == [1.0, 0.5, 0.25]
    with pytest.raises(ValueError, match="ContinuationMinimumStep = 0.0"):
        adapter.coupling_from({**WHOLE, "MEQEquilibrium": {**CONFIG, "ContinuationMinimumStep": 0.0}}, faces())


def test_a_refused_stage_is_never_retried_at_once():
    """A refusal halves the stage just refused, not the step: after a stage
    converges the step doubles to the whole way while less than that is left,
    and halving the step alone would try the same target again. With every
    stage to MaNTA's state itself refused, the stages run 1, 1/2, 1, 3/4, 1,
    7/8, ... and stop at 1 - 2^-6, the stage to 1 never tried twice in a row.
    No MEQ solve runs: the session is a stand-in that refuses lambda = 1 and
    accepts every other, and the inputs are lambda itself."""
    coupling = object.__new__(adapter.MirrorCoupling)
    coupling.minimum_step = adapter.CONTINUATION_MINIMUM_STEP_DEFAULT
    target = numpy.ones((4, 5))
    states = {"Variable": target}
    tried = []

    class Stingy:
        def timings(self):
            return {}

        def snapshot(self):
            return type("Held", (), {"longest_crawl": 0, "newton_iterations": 2})()

        def resolve(self, species, angular_momentum, warm, stall_limit):
            tried.append(float(species[0, 0]))
            if tried[-1] == 1.0:
                raise meq.SolveError("meq: resolve() did not converge (a stand-in refusing lambda = 1)")

    coupling.session = Stingy()
    coupling.opening_variables = lambda snapshot, points, states: numpy.zeros_like(target)
    coupling.inputs = lambda moved, points, weights: (numpy.asarray(moved["Variable"]), None)
    with pytest.raises(meq.SolveError, match=r"stopped at lambda = 0\.984375: the stage to lambda = 1\.0 refused"):
        coupling.continue_to(states, numpy.zeros(4), numpy.zeros(4))
    print(f"  the targets tried: {tried}")
    repeated = [(i, a) for i, (a, b) in enumerate(zip(tried, tried[1:])) if a == b]
    assert not repeated, f"a refused target was tried again at once: (stage, lambda) {repeated} of {tried}"
    assert tried == [1.0] + [x for j in range(1, 7) for x in (1.0 - 2.0**-j, 1.0)]
    assert [stage[0] for stage in coupling.stages] == tried


def test_r_mid_is_the_midplane_node(coupled):
    """R_mid and dR_mid_dx are the s = 0 node's R_j and dR_j_dx, the band's
    map read at sigma_0, to the bit (MEASUREMENTS.md M-611); and in G' dp
    to round-off, E' and E'' summing their terms in another order."""
    coupling, states, points, weights, answer, here = coupled
    names = coupling.slot_names()
    mid = (NODES - 1) // 2
    row = {name: k for k, name in enumerate(names)}
    pairs = (("R_mid", f"R_j_{mid}"), ("dR_mid_dx", f"dR_j_dx_{mid}"))
    for a, b in pairs:
        assert numpy.array_equal(answer.slots[row[a]], answer.slots[row[b]]), a
    dp = direction_of(coupling, points)(states)
    response = adapter.response(coupling, answer, states, dp, points, weights, points)
    for a, b in pairs:
        scale = numpy.max(numpy.abs(response[row[a]]))
        miss = numpy.max(numpy.abs(response[row[a]] - response[row[b]]))
        print(f"  G' dp {a} against {b}: {miss / scale:.3e} of its scale")
        assert miss <= 1.0e3 * numpy.finfo(float).eps * scale, a


def test_r_midplane_is_the_gauges_crossing(coupled):
    """R_midplane is the gauge's crossing R_0( Psi ) at each line's label,
    where phi = 0 and n_hat are taken: Snapshot.lines()' R_crossing, which is
    content_lines' 'crossing' (the source's own crossing table) to the bit,
    on the physics lines and the values-only lines alike. The old key
    dR_midplane_dpsi is refused by name, saying what it is now, and so is
    R_midplane, which is R_mid: the line's own midplane radius, the
    _surfaces.nc's column."""
    coupling, states, points, weights, answer, here = coupled
    snapshot = answer.snapshot
    row = {name: k for k, name in enumerate(coupling.slot_names())}
    for output in (False, True):
        lines = snapshot.lines(output=output)
        content = snapshot.output_content_lines if output else snapshot.content_lines
        assert numpy.array_equal(lines["R_crossing"], content["crossing"]), f"output = {output}"
        mine = answer.columns[:, answer.slots.shape[1]:] if output else answer.slots
        assert numpy.array_equal(mine[row["R_midplane"]], lines["R_crossing"]), f"output = {output}"
    # Not the line's own midplane radius: the two differ by the gauge's
    # interpolation and the band's discretisation.
    lines = snapshot.lines()
    gap = numpy.max(numpy.abs(lines["R_crossing"] - lines["R_mid"]) / lines["R_mid"])
    print(f"  R_midplane (the gauge's crossing) against R_mid (the s = 0 node): {gap:.3e} relative at worst")
    with pytest.raises(KeyError, match="dR_mid_dpsi.*R_crossing"):
        lines["dR_midplane_dpsi"]
    with pytest.raises(KeyError, match="'R_midplane' is now 'R_mid'.*R_crossing"):
        lines["R_midplane"]


def test_dr_midplane_dx_is_the_lines_differenced(lined):
    """dR_midplane_dx is the served R_midplane's x-derivative: the gauge's
    spline differentiated exactly, so to the ladder's spread and rounding."""
    over = _lines_differenced(lined, {"dR_midplane_dx": "R_midplane"}, ("dR_midplane_dx",))
    assert not over, "dR_midplane_dx is not R_midplane differenced: " + "; ".join(over)


def test_the_densities_are_boltzmann_from_r_midplane(coupled):
    """With R_midplane as the reference, MaNTA's C = omega^2 ( R0^2 - R^2 )/2
    reproduces MEQ's line: n_j/n_hat = exp A at every node and species,
    A = [ m omega^2 ( R_j^2 - R0^2 )/2 - Z e phi_j ]/T, to round-off -- so
    n_j = n_hat where h = 0, and no re-zeroing is needed. The same read with
    R_mid in R0's place misses by the gap's centrifugal term, printed."""
    coupling, states, points, weights, answer, here = coupled
    with open(MIRROR, "rb") as f:
        species = {one["Name"]: one for one in tomllib.load(f)["source"]["species"]}
    snapshot = answer.snapshot
    lines, content = snapshot.lines(), snapshot.content_lines
    R, R0 = lines["R"], lines["R_crossing"][:, None]
    omega, phi = content["omega"][:, None], content["phi_j"]
    eps = numpy.finfo(float).eps
    for name, one in species.items():
        m, z = one["Mass"], one["Charge"]
        t = numpy.asarray(snapshot.delivered_temperatures[name])[:, None]
        centrifugal = m * omega**2 * 0.5 * (R**2 - R0**2) / t
        electric = z * EV * phi / t
        a = centrifugal - electric
        ratio = content["n_j"][name] / content["n_hat"][name][:, None]
        miss = numpy.abs(ratio / numpy.exp(a) - 1.0)
        # exp's relative rounding is |A|'s: each term's own, the subtraction's.
        bound = 64.0 * eps * (1.0 + numpy.abs(centrifugal) + numpy.abs(electric))
        mid = m * omega**2 * 0.5 * (R**2 - lines["R_mid"][:, None] ** 2) / t - electric
        wrong = numpy.max(numpy.abs(ratio / numpy.exp(mid) - 1.0))
        print(f"  {name}: n_j/n_hat against exp A misses by {numpy.max(miss):.3e} (bound "
              f"{numpy.max(bound):.3e}); with R_mid as R0, by {wrong:.3e}")
        assert numpy.all(miss <= bound), name


def test_an_output_time_solve_leaves_the_next_step_unchanged(coupled, tmp_path):
    """MaNTA's output-time Solve (PR #105): an equilibrium solved between two
    steps at an interpolated state, warm from the latest step's, leaves the
    run as it was. With warm passed on every Solve, as MaNTA passes it, the
    next step's Solve and the applyResponse before and after it are the same
    bits with the extra Solve between them as without it: the response holds
    its Answer's snapshot again (Session.hold()) rather than solving to it,
    and a Solve warm from an Answer starts from that Answer's state whatever
    the session solved since. One session, its step to x = 0.02 solved once;
    at OpenMP 1, 2 and 8 threads the next step, x = 0.04, is solved warm from
    it before and after an output-time Solve at x = 0.03, each with its
    responses. PARDISO in its reproducible mode (TraceSolverReproducible);
    each thread count is compared with itself. The one session crosses
    the counts, its solvers analysed at the ambient count and reused at
    each: a PARDISO handle factorised at a count other than its
    analysis's took a NaN first iterate and corrupted the heap (M-662).
    The session opens on a restart of the fixture's answer, which is at
    x = 0, so its first Solve takes no Newton step and no continuation."""
    import ctypes

    coupling, states, points, weights, answer, here = coupled
    gomp = ctypes.CDLL("libgomp.so.1")
    gomp.omp_get_max_threads.restype = ctypes.c_int
    ambient = gomp.omp_get_max_threads()
    shape = direction_of(coupling, points)(states)["Variable"]
    at = lambda h: {"Variable": states["Variable"] + h * shape, "Scalars": numpy.zeros(0)}  # noqa: E731
    dp = direction_of(coupling, points)(states)
    restart = coupling.write_restart(answer, str(tmp_path / "output-time.restart.meq.nc"))
    # Two output points, the faces' ends: the output lines are not what this
    # checks, and each costs a line extraction on every one of its solves.
    steps = adapter.coupling_from({**WHOLE, "configuration": {**WHOLE["configuration"], "OutputPoints": 2},
                                   "MEQEquilibrium": {**WHOLE["MEQEquilibrium"], "RestartFile": restart}},
                                  faces(), mesh_ready=True)
    assert steps.meq_config["solver"]["TraceSolverReproducible"] == 8
    try:
        first = steps.solve(at(0.0), points, weights)
        assert first.snapshot.newton_iterations == 0 and steps.stages == []
        second = steps.solve(at(0.02), points, weights, first)
        for threads in (1, 2, 8):
            gomp.omp_set_num_threads(threads)

            def next_step():
                before = adapter.response(steps, second, at(0.02), dp, points, weights, points)
                assert steps.session.snapshot().sequence == second.snapshot.sequence
                third = steps.solve(at(0.04), points, weights, second)
                after = adapter.response(steps, third, at(0.04), dp, points, weights, points)
                return before, third, after

            plain = next_step()
            extra = steps.solve(at(0.03), points, weights, second)
            assert steps.session.snapshot().sequence == extra.snapshot.sequence != second.snapshot.sequence
            interleaved = next_step()
            for name, a, b in (("the response at the second step", plain[0], interleaved[0]),
                               ("the third step's state", plain[1].snapshot.state, interleaved[1].snapshot.state),
                               ("the third step's slots", plain[1].slots, interleaved[1].slots),
                               ("the response at the third step", plain[2], interleaved[2])):
                gap = numpy.max(numpy.abs(numpy.asarray(a) - numpy.asarray(b)))
                print(f"  OpenMP {threads}: {name} with and without the output-time Solve: {gap:.3e} apart")
                assert numpy.array_equal(a, b), f"OpenMP {threads}: {name} moved by {gap}"
            assert interleaved[1].snapshot.newton_iterations == plain[1].snapshot.newton_iterations
    finally:
        gomp.omp_set_num_threads(ambient)


def test_the_band_counts_are_25_at_1e_3_and_looser_unless_configured(tmp_path):
    """A MaNTA session's band counts (the user's, 2026-12-09, MEASUREMENTS.md
    M-666): MEQ's [output] MirrorBandPsiNodes = MirrorBandSigmaNodes = 25
    where MEQ's [accuracy] Target is 1e-3 or looser, and left derived (absent)
    at a tighter target, the default 5e-7 and 1e-4 included; [MEQEquilibrium]
    MirrorBandPsiNodes / MirrorBandSigmaNodes, then MEQ's TOML, replace it, the
    table winning. At construction (no solve), on both sides of 1e-3 and off
    the default."""
    # The fixture's table without the counts it fixes, so that the rule decides.
    derived = {key: value for key, value in CONFIG.items() if not key.startswith("MirrorBand")}
    text = pathlib.Path(CONFIG["Config"]).read_text()
    assert "\n[accuracy]" not in text and "MirrorBandPsiNodes" not in text and "\n[output]\n" in text

    def at(target, output_lines="", **table):
        own = tmp_path / f"own-{target}-{len(output_lines)}.toml"
        body = text.replace("\n[output]\n", "\n[output]\n" + output_lines)
        own.write_text(body + ("" if target is None else f"\n[accuracy]\nTarget = {target}\n"))
        coupling = adapter.coupling_from({**WHOLE, "MEQEquilibrium": {**derived, "Config": str(own), **table}},
                                         faces())
        output = coupling.meq_config["output"]
        return output.get("MirrorBandPsiNodes"), output.get("MirrorBandSigmaNodes")

    assert adapter.BAND_NODES_LOOSE == 25 and adapter.BAND_NODES_LOOSE_TARGET == 1e-3
    assert at(None) == (None, None)            # the default target, 5e-7: derived
    assert at(1e-4) == (None, None)
    assert at(9.9e-4) == (None, None)
    assert at(1e-3) == (25, 25)
    assert at(1e-2) == (25, 25)
    assert at(1e-3, MirrorBandPsiNodes=33) == (33, 25)
    assert at(1e-4, MirrorBandSigmaNodes=17) == (None, 17)
    filed = "MirrorBandPsiNodes = 17\nMirrorBandSigmaNodes = 33\n"
    assert at(1e-3, filed) == (17, 33)
    assert at(1e-4, filed) == (17, 33)
    assert at(1e-3, filed, MirrorBandPsiNodes=65) == (65, 33)


def test_a_band_on_elements_breaks_at_mantas_faces(tmp_path):
    """MirrorBandPsiBasis = "elements", in [MEQEquilibrium] or MEQ's [output]:
    the band's elements are MaNTA's cells, where the profiles it hands over
    break, at BAND_NODES_ELEMENT nodes each (fewer on many cells) at a target of 1e-3 or looser and
    derived at a tighter one; edges and counts given stand. At construction, on
    cells that are not equal."""
    cells = numpy.array([0.0, 0.1, 0.3, 0.6, 1.0])
    derived = {key: value for key, value in CONFIG.items() if not key.startswith("MirrorBand")}
    text = pathlib.Path(CONFIG["Config"]).read_text()

    def at(target, output_lines="", **table):
        own = tmp_path / f"own-{target}-{len(output_lines)}.toml"
        own.write_text(text.replace("\n[output]\n", "\n[output]\n" + output_lines) + f"\n[accuracy]\nTarget = {target}\n")
        coupling = adapter.coupling_from({**WHOLE, "MEQEquilibrium": {**derived, "Config": str(own), **table}}, cells)
        output = coupling.meq_config["output"]
        return output.get("MirrorBandPsiEdges"), output.get("MirrorBandPsiNodes"), output.get("MirrorBandSigmaNodes")

    inner = [0.1, 0.3, 0.6]
    each = adapter.BAND_NODES_ELEMENT
    assert at(1e-3) == (None, 25, 25)
    assert at(1e-3, MirrorBandPsiBasis="elements") == (inner, each, 25)
    assert at(1e-3, 'MirrorBandPsiBasis = "elements"\n') == (inner, each, 25)
    assert at(1e-4, MirrorBandPsiBasis="elements") == (inner, None, None)
    assert at(1e-3, 'MirrorBandPsiBasis = "elements"\n', MirrorBandPsiBasis="chebyshev") == (None, 25, 25)
    assert at(1e-3, MirrorBandPsiBasis="elements", MirrorBandPsiNodes=5) == (inner, 5, 25)
    assert at(1e-3, "MirrorBandPsiEdges = [0.5]\n") == ([0.5], each, 25)
    # Sixteen cells are fine enough for 5 nodes each, fifteen are not.
    for count, nodes in ((15, adapter.BAND_NODES_ELEMENT), (16, adapter.BAND_NODES_ELEMENT_FINE)):
        own = tmp_path / f"cells-{count}.toml"
        own.write_text(text + "\n[accuracy]\nTarget = 1e-3\n")
        many = adapter.coupling_from({**WHOLE, "MEQEquilibrium": {**derived, "Config": str(own),
                                                                  "MirrorBandPsiBasis": "elements"}},
                                     numpy.linspace(0.0, 1.0, count + 1))
        assert many.meq_config["output"]["MirrorBandPsiNodes"] == nodes
    # One cell is one domain: no edge to give.
    one = adapter.coupling_from({**WHOLE, "MEQEquilibrium": {**derived, "MirrorBandPsiBasis": "elements"}},
                                numpy.array([0.0, 1.0]))
    assert "MirrorBandPsiEdges" not in one.meq_config["output"]


def test_the_content_moment_order_is_six_unless_configured(tmp_path):
    """A MaNTA session reads its content moments at order 6 whatever the
    target (MEASUREMENTS.md M-664): the coupling gives MEQ's [discretisation]
    ContentMomentOrder = 6 unless [MEQEquilibrium] ContentMomentOrder, or
    MEQ's TOML, gives another, the table's winning. Off the default both
    ways, at construction (no solve)."""
    default = adapter.coupling_from(WHOLE, faces())
    assert default.meq_config["discretisation"]["ContentMomentOrder"] == adapter.CONTENT_MOMENT_ORDER_DEFAULT == 6
    tabled = adapter.coupling_from({**WHOLE, "MEQEquilibrium": {**CONFIG, "ContentMomentOrder": 9}}, faces())
    assert tabled.meq_config["discretisation"]["ContentMomentOrder"] == 9
    text = pathlib.Path(CONFIG["Config"]).read_text()
    assert "\n[discretisation]\n" in text and "ContentMomentOrder" not in text
    own = tmp_path / "own.toml"
    own.write_text(text.replace("\n[discretisation]\n", "\n[discretisation]\nContentMomentOrder = 7\n"))
    filed = adapter.coupling_from({**WHOLE, "MEQEquilibrium": {**CONFIG, "Config": str(own)}}, faces())
    assert filed.meq_config["discretisation"]["ContentMomentOrder"] == 7
    both = adapter.coupling_from({**WHOLE, "MEQEquilibrium": {**CONFIG, "Config": str(own), "ContentMomentOrder": 9}},
                                 faces())
    assert both.meq_config["discretisation"]["ContentMomentOrder"] == 9


# ===========================================================================
# THE SESSION ADAPTS ITS MESH (AS-4, ADAPTIVE-SESSION-PLAN.md sections 2.1 to
# 2.4): the fixture under MEQ's [adaptivity], its estimate eta against
# TargetError, the session's mesh moving only at a safe point -- the first
# Solve's end and Adapt -- and a restart resuming on the adapted mesh.
# ===========================================================================

#: The loop's TargetError and the content factor that takes eta on the mesh
#: the first Solve holds back above it. test_probe_the_adaptive_estimates
#: measures both: at the table state eta is 3.67e-3, 1.32e-3 and 7.07e-4 on
#: the meshes one, two and three cycles leave, so the opening solve stops on
#: its second cycle and the first Solve's adapt meets the target unchanged;
#: on that mesh the contents at 1.5, 2 and 3 times read 1.96e-3, 2.60e-3
#: and 3.85e-3, so at STRONGER an Adapt moves the mesh.
ADAPT_TARGET = 2.0e-3
ADAPT_CYCLES = 4
STRONGER = 2.0


def adaptive_whole(target=ADAPT_TARGET, cycles=ADAPT_CYCLES, **table):
    """The whole config on the fixture with [adaptivity] at ``target`` and
    ``cycles``, and ``table`` over [MEQEquilibrium]."""
    path = SMALL.parent / f"adaptive-{cycles}-{target:.3e}.toml"
    path.write_text(SMALL.read_text() + "\n[adaptivity]\nEnabled = true\n"
                    f"MaxIterations = {cycles}\nStrategy = \"doerfler\"\nTheta = 0.6\nTargetError = {target:.6e}\n")
    return {**WHOLE, "MEQEquilibrium": {**CONFIG, "Config": str(path), **table}}


@pytest.fixture(scope="module")
def adaptive_dir():
    """A run directory beside the fixture's mesh; each case chdirs in."""
    mesh = fresh("manta/adaptive-mesh")
    assert run_binary(SMALL, mesh, wrapper=True) == 0
    here = fresh("manta/adaptive-run")
    for one in mesh.iterdir():
        if one.suffix in (".msh", ".meq-mesh"):
            shutil.copy(one, here / one.name)
    old = os.getcwd()
    os.chdir(here)
    try:
        yield here
    finally:
        os.chdir(old)


def table_state(whole):
    """MaNTA's state at the fixture's tables, as the module fixture makes it,
    on a coupling of ``whole`` opened for it and then reset."""
    coupling = adapter.coupling_from(whole, faces(), mesh_ready=True)
    points, weights = nodes_and_weights()
    coupling.open(points)
    table = coupling.session.snapshot()
    index = coupling.line_index(points)
    nd = numpy.asarray(table.delivered_contents[ION])[index]
    momentum = numpy.asarray(table.delivered_angular_momentum)[index]
    psi = coupling.psi_n(points)
    ti, te = file_temperature(ION, psi), file_temperature("electron", psi)
    coupling.reset()
    return {"Variable": numpy.column_stack([nd, 1.5 * ti * nd, 1.5 * te * nd, momentum]),
            "Scalars": numpy.zeros(0)}


def scaled(states, factor):
    """MaNTA's state with every content and energy content times ``factor``
    (the temperatures kept) and L with them."""
    return {"Variable": factor * numpy.asarray(states["Variable"]), "Scalars": numpy.zeros(0)}


@pytest.mark.skipif(not os.environ.get("MEQ_PROBE_ADAPT"), reason="a probe: MEQ_PROBE_ADAPT=1 runs it")
def test_probe_the_adaptive_estimates(adaptive_dir):
    """THE PROBE BEHIND ADAPT_TARGET AND STRONGER: eta at MaNTA's table state
    on the mesh the opening solve's loop leaves after each count of cycles,
    and on the once-refined mesh at each content factor. Printed."""
    points, weights = nodes_and_weights()
    states = table_state(adaptive_whole(1e-14, 2))
    for cycles in (1, 2, 3):
        coupling = adapter.coupling_from(adaptive_whole(1e-14, cycles), faces(), mesh_ready=True)
        coupling.solve(states, points, weights)
        first = coupling.adapts[0]
        print(f"\n  {cycles} cycle(s): eta {first['estimate_before']:.4e} at the table state")
    coupling = adapter.coupling_from(adaptive_whole(1e-14, 2), faces(), mesh_ready=True)
    coupling.solve(states, points, weights)
    for factor in (1.0, 1.5, 2.0, 3.0):
        got = coupling.solve(scaled(states, factor), points, weights)
        report = coupling.session.adapt()
        print(f"  contents x {factor}: eta {report['estimate_before']:.4e}, "
              f"{got.snapshot.newton_iterations} Newton steps")


def run_sequence(coupling, states, points, weights, restart=None):
    """MaNTA's driven sequence on an adaptive coupling: the first Solve at
    ``states`` (it adapts before it returns), a Solve at the contents
    STRONGER times, Adapt there, and the same Solve again warm from the
    adapted answer; with ``restart``, MEQ's .nc written there after it
    (WriteRestart). The answers in order."""
    first = coupling.solve(states, points, weights)
    stronger = coupling.solve(scaled(states, STRONGER), points, weights, first)
    adapted = coupling.adapt(stronger, 1.0)
    again = coupling.solve(scaled(states, STRONGER), points, weights, adapted)
    if restart is not None:
        coupling.write_restart(again, str(restart))
    return first, stronger, adapted, again


@pytest.fixture(scope="module")
def adapting(adaptive_dir):
    """The adaptive coupling after run_sequence(), MEQ's .nc written beside
    an imagined MaNTA restart file at its end."""
    points, weights = nodes_and_weights()
    whole = adaptive_whole()
    states = table_state(whole)
    coupling = adapter.coupling_from(whole, faces(), mesh_ready=True)
    restart = adaptive_dir / "manta.restart.meq.nc"
    answers = run_sequence(coupling, states, points, weights, restart)
    yield coupling, states, points, weights, answers, restart, whole


def test_the_first_solve_adapts_before_it_returns(adapting):
    """continue_to() ends with an adapt at MaNTA's state, so the first answer
    meets MEQ's target: recorded in ``stages`` and ``adapts``, the answer on
    the generation it left."""
    coupling, states, points, weights, answers, restart, whole = adapting
    first = answers[0]
    record = coupling.adapts[0]
    assert record["time"] is None
    assert record["outcome"] in ("unchanged", "adapted"), record["reason"]
    met = record["estimate_after"] if record["outcome"] == "adapted" else record["estimate_before"]
    print(f"\n  the first Solve's adapt: {record['outcome']}, eta {record['estimate_before']:.4e} -> {met:.4e}")
    assert met <= ADAPT_TARGET
    assert first.snapshot.generation == record["generation"]


def test_an_adapt_is_the_same_inputs_on_a_new_mesh_and_a_stale_response_is_refused(adapting):
    """Adapt above the target: a new Answer at the same inputs in the next
    generation, on another mesh; the same Solve warm from it takes no Newton
    step; and a response at the pre-adapt answer is refused by name, as a
    MaNTA holding a stale Jacobian would ask for it."""
    coupling, states, points, weights, answers, restart, whole = adapting
    first, stronger, adapted, again = answers
    record = coupling.adapts[-1]
    print(f"\n  Adapt at t = 1: eta {record['estimate_before']:.4e} -> {record['estimate_after']:.4e}")
    assert record["outcome"] == "adapted", record["reason"]
    assert record["time"] == 1.0
    assert adapted is not stronger
    assert adapted.snapshot.generation == stronger.snapshot.generation + 1
    assert adapted.snapshot.mesh != stronger.snapshot.mesh
    assert adapted.snapshot.input_fingerprint == stronger.snapshot.input_fingerprint
    assert again.snapshot.newton_iterations == 0
    assert numpy.array_equal(again.snapshot.state, adapted.snapshot.state)
    dp = direction_of(coupling, points)(scaled(states, STRONGER))
    with pytest.raises(meq.ConfigError, match="generation"):
        adapter.response(coupling, stronger, scaled(states, STRONGER), dp, points, weights, points)
    with pytest.raises(meq.ConfigError, match="generation"):
        coupling.write_restart(stronger, str(restart.parent / "stale.restart.meq.nc"))
    assert coupling.session.snapshot().sequence == again.snapshot.sequence, "a refused response moved the session"


def test_an_adapt_at_or_below_the_target_returns_its_answer(adapting):
    """Adapt where the estimate meets the target returns the very answer it
    was handed, and the session does not move."""
    coupling, states, points, weights, answers, restart, whole = adapting
    again = answers[-1]
    held = coupling.session.snapshot().sequence
    assert coupling.adapt(again, 2.0) is again
    assert coupling.adapts[-1]["outcome"] == "unchanged"
    assert coupling.session.snapshot().sequence == held


def test_a_restart_from_meq_s_nc_resumes_on_the_adapted_mesh_in_no_newton_step(adapting):
    """MaNTA's restart (section 2.4): a coupling given the .nc written beside
    the restart file as RestartFile opens its session from it at MaNTA's
    restart state -- the state the file was written at -- on the adapted
    mesh, the file's state and geometry to the bit (the band it served comes
    back with it), in no Newton step and with no continuation, a fresh
    session's generation 0."""
    coupling, states, points, weights, answers, restart, whole = adapting
    again = answers[-1]
    resumed = adapter.coupling_from({**whole, "MEQEquilibrium": {**whole["MEQEquilibrium"],
                                                                "RestartFile": str(restart)}},
                                    faces(), mesh_ready=True)
    answer = resumed.solve(scaled(states, STRONGER), points, weights)
    assert resumed.stages == [], "the restart continued from the tables"
    assert answer.snapshot.mesh == again.snapshot.mesh, "the restart is not on the adapted mesh"
    assert answer.snapshot.generation == 0
    assert answer.snapshot.input_fingerprint == again.snapshot.input_fingerprint
    assert answer.snapshot.newton_iterations == 0
    assert numpy.array_equal(answer.snapshot.state, again.snapshot.state)
    # The band the state served comes back with it (inverse_band_* in the
    # .nc). Under the fixture's reproducible mode every band is also the
    # dense Newton's from the rays; the default route's is the next case's.
    ours, theirs = answer.geometry(points), again.geometry(points)
    rows = numpy.max(numpy.abs(ours - theirs), axis=1)
    print(f"\n  slots equal to the bit: {int(numpy.sum(rows == 0.0))} of {rows.size}")
    assert numpy.array_equal(ours, theirs), "the restart's geometry is not the session's: the band was re-solved"


HIDE_THE_BAND = """
import sys, netCDF4
with netCDF4.Dataset(sys.argv[1], "a") as file:
    file.renameVariable("inverse_band_radius", "hidden_band_radius")
"""


def test_a_restart_on_the_default_band_route_serves_the_session_s_band(adaptive_dir):
    """THE BAND COMES BACK WITH THE .nc. Outside the reproducible mode a
    session's band is solved by Newton-Krylov from its last one ([output]
    MirrorBandNewtonKrylov, the default), which a band re-solved from the
    rays meets only to round-off. A restart from MEQ's .nc serves the band
    the file's state served (inverse_band_*), so its lines are the
    session's to the bit; the same file with the band hidden re-solves it
    and is not, which is what shows this case can fail. The restart's state
    is the file's, taken in no Newton step, so PARDISO's bits from run to
    run do not enter and the reproducible mode is off. The answer written is
    not the last the session held: a later Solve comes between, as MaNTA's
    output time comes after a residual point. No adaptivity: the band's
    route alone."""
    points, weights = nodes_and_weights()
    whole = {**WHOLE, "MEQEquilibrium": {**CONFIG, "Config": str(SMALL), "TraceSolverReproducible": 0}}
    states = table_state(whole)
    coupling = adapter.coupling_from(whole, faces(), mesh_ready=True)
    first = coupling.solve(states, points, weights)
    stronger = coupling.solve(scaled(states, STRONGER), points, weights, first)
    # Written after the session has solved elsewhere, as at MaNTA's output
    # time: the answer is held again (write_restart()) and its own band
    # written, not the last state's.
    coupling.solve(scaled(states, 1.5), points, weights, stronger)
    restart = adaptive_dir / "default-route.restart.meq.nc"
    coupling.write_restart(stronger, str(restart))
    hidden = adaptive_dir / "default-route-hidden.restart.meq.nc"
    shutil.copy(restart, hidden)
    hid = subprocess.run([sys.executable, "-c", HIDE_THE_BAND, str(hidden)], capture_output=True, text=True)

    def reopened(path):
        resumed = adapter.coupling_from({**whole, "MEQEquilibrium": {**whole["MEQEquilibrium"],
                                                                    "RestartFile": str(path)}},
                                        faces(), mesh_ready=True)
        answer = resumed.solve(scaled(states, STRONGER), points, weights)
        assert answer.snapshot.newton_iterations == 0
        assert numpy.array_equal(answer.snapshot.state, stronger.snapshot.state)
        ours, theirs = answer.geometry(points), stronger.geometry(points)
        scale = numpy.maximum(numpy.max(numpy.abs(theirs), axis=1, keepdims=True), numpy.finfo(float).tiny)
        rows = numpy.max(numpy.abs(ours - theirs) / scale, axis=1)
        return ours, theirs, rows

    ours, theirs, rows = reopened(restart)
    print(f"\n  with the band: {int(numpy.sum(rows == 0.0))} of {rows.size} slots equal, "
          f"worst {numpy.max(rows):.3e} of a slot's largest")
    assert numpy.array_equal(ours, theirs), "the restart's geometry is not the session's: the band was re-solved"
    if hid.returncode != 0:
        print(f"  the control is not run: netCDF4 could not hide the band ({hid.stderr.strip()[-200:]})")
        return
    ours, theirs, rows = reopened(hidden)
    print(f"  with it hidden: {int(numpy.sum(rows == 0.0))} of {rows.size} slots equal, "
          f"worst {numpy.max(rows):.3e} of a slot's largest")
    assert not numpy.array_equal(ours, theirs), \
        "the re-solved band is the session's to the bit: this case no longer shows that the .nc carries it"


def test_a_file_s_band_solved_the_other_way_is_not_taken_up(adaptive_dir):
    """[conductors] UpDownSymmetric SAYS WHICH BAND A RUN HAS, NOT THE FILE.
    A .nc written with the band solved whole restarts a run whose coils are
    marked their own image: its state is taken in no Newton step, and its
    band is not, the key being an input its fingerprint covers, so the lines
    are their own images to the bit as that run's are. The marked run's own
    .nc brings its band back, to the bit."""
    points, weights = nodes_and_weights()
    text = SMALL.read_text()
    assert text.count("\n[conductors]\n") == 1
    marked = SMALL.with_name("mirror-rotating-marked.toml")
    marked.write_text(text.replace("\n[conductors]\n", "\n[conductors]\nUpDownSymmetric = true\n"))
    states = table_state({**WHOLE, "MEQEquilibrium": {**CONFIG, "Config": str(SMALL)}})

    def solved(config, restart=None):
        keys = {**CONFIG, "Config": str(config)}
        if restart is not None:
            keys["RestartFile"] = str(restart)
        coupling = adapter.coupling_from({**WHOLE, "MEQEquilibrium": keys}, faces(), mesh_ready=True)
        return coupling, coupling.solve(states, points, weights)

    def odd_part(answer):
        lines = answer.snapshot.lines()
        return max(numpy.max(numpy.abs(lines["R"] - lines["R"][:, ::-1])),
                   numpy.max(numpy.abs(lines["Z"] + lines["Z"][:, ::-1])),
                   numpy.max(numpy.abs(lines["L_parallel_lower"] - lines["L_parallel_upper"])))

    coupling, first = solved(SMALL)
    assert odd_part(first) > 0.0
    unmarked = adaptive_dir / "whole-band.restart.meq.nc"
    coupling.write_restart(first, str(unmarked))
    coupling, second = solved(marked, unmarked)
    assert second.snapshot.newton_iterations == 0
    assert odd_part(second) == 0.0, "the restart serves the file's band, solved whole"
    halved = adaptive_dir / "upper-half.restart.meq.nc"
    coupling.write_restart(second, str(halved))
    _, third = solved(marked, halved)
    assert third.snapshot.newton_iterations == 0
    assert numpy.array_equal(third.geometry(points), second.geometry(points)), \
        "the restart's geometry is not the run's: the band was re-solved"


def test_a_reset_run_repeats_its_adapts_to_the_bit(adapting):
    """MaNTA's resetForRun() on an adaptive coupling: the next run opens on
    the opening mesh and repeats the first, adapts included, to the bit
    (TraceSolverReproducible)."""
    coupling, states, points, weights, answers, restart, whole = adapting
    before = [dict(one) for one in coupling.adapts[:2]]
    coupling.reset()
    assert coupling.adapts == []
    repeated = run_sequence(coupling, states, points, weights)
    for a, b in zip(answers, repeated):
        assert a.snapshot.generation == b.snapshot.generation
        assert a.snapshot.mesh == b.snapshot.mesh
        assert numpy.array_equal(a.snapshot.state, b.snapshot.state)
        assert numpy.array_equal(a.slots, b.slots)
    assert coupling.adapts == before


@pytest.mark.skipif(not _manta_with_models(),
                    reason="no manta with EquilibriumModel imports here: MaNTA's build/release/python is not on "
                           "the path")
def test_manta_adapts_and_restarts_through_the_model():
    """MaNTA's half (MANTA-ADAPTIVE-SESSION-REQUESTS-FROM-MEQ.md): Adapt on
    its EquilibriumModel, optional, and the model's WriteRestart called
    beside each restart file, its path handed back as [MEQEquilibrium]
    RestartFile (MaNTA's PR #117, on its main from 960d615)."""
    import manta

    # hasattr, not vars(): pybind11's trampoline hooks live on the bound
    # base class, which vars() of the Python subclass does not reach.
    assert hasattr(manta.EquilibriumModel, "Adapt"), (
        "MaNTA's EquilibriumModel has no Adapt: MANTA-ADAPTIVE-SESSION-REQUESTS-FROM-MEQ.md, item 5")
    assert hasattr(manta.EquilibriumModel, "WriteRestart"), (
        "MaNTA's EquilibriumModel has no WriteRestart to call beside its restart files: "
        "MANTA-ADAPTIVE-SESSION-REQUESTS-FROM-MEQ.md, item 4")
