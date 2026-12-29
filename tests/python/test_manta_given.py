"""PythonMantaGiven: meq.manta on a plasma GIVEN to it (ANISOTROPY-PLAN.md
AN-7f): GFFP's phi, omega and distributions on MaNTA's surfaces, handed
through MirrorCoupling.give(), and the loop they close with MaNTA's state held.

GFFP's place is taken by kinetic(), a line solve of its own: on the lines MEQ
served it finds the phi, the omega and the midplane densities that hold
MaNTA's contents and angular momentum with every node neutral, each with its
slope across surfaces -- what GFFP does for a Maxwellian plasma, and the
isotropic answer MEQ's own content-driven session finds inside its Newton. So
the loop's fixed point is known. On mirror-rotating at 8 cells, and, `long`,
on MaNTA's first GF1 state. Asserted:
- the loop closes: what it moves falls every pass to MEQ's target's thousandth
  or less, its geometry is the content-driven answer's, and what it misses of
  MaNTA's contents falls with the transport cells;
- on GF1 the answers handed straight back move away, and LineMixer's close;
- the slots a kinetic code reads its lines from, Z_j and dZ_j_dx among them,
  and what the answer delivers of each species and its residual charge;
- the same plasma given again is the same answer with nothing solved; a run
  reset repeats to the bit; f_s on ( E, mu ) cells passes through;
- an answer is held and written after the session has gone on;
- what the mode does not do is refused by name.
"""

import math
import os
import shutil
import tomllib

import meq
from meq import manta as adapter

import numpy
import pytest

from harness import fresh, run_binary
from test_held import MASS, as_cells
from test_manta_adapter import (CONFIG, EV, ION, MANTA_GF1, MANTA_GF1_TABLE, NODES, SMALL, TRANSPORT_DEGREE, WHOLE,
                                coupled, faces, file_temperature, manta_gf1_initial_on,
                                manta_nodes_and_weights)  # noqa: F401

GIVEN = {**CONFIG, "GivenPlasma": True}


def curtis(count):
    """Clenshaw and Curtis's weights on `count` Chebyshev-Gauss-Lobatto nodes
    of [ -1, 1 ]: the integrals of the nodes' Lagrange polynomials."""
    theta = math.pi * numpy.arange(count) / (count - 1)
    orders = numpy.arange(count)
    integrals = numpy.array([0.0 if k % 2 else 2.0 / (1.0 - k * k) for k in orders])
    return numpy.linalg.solve(numpy.cos(numpy.outer(orders, theta)), integrals)


def with_slopes(points, face, values):
    """MaNTA's state at its nodes and its x-derivative there, the cells' own
    polynomials'."""
    k = points.size // (face.size - 1)
    out = numpy.empty_like(values)
    for c in range(face.size - 1):
        cell = slice(c * k, (c + 1) * k)
        t = points[cell] - points[cell].mean()
        fit = numpy.linalg.solve(numpy.vander(t, increasing=True), values[cell])
        out[cell] = sum(j * fit[j] * t ** (j - 1) for j in range(1, k))
    return values, out


def kinetic(coupling, answer, states, points):
    """GFFP's stand-in, one line at a time: the plasma give() takes. A slope
    across surfaces is a complex step along x, every slot and every one of
    MaNTA's profiles moved by its own x-derivative, so it is exact through the
    root finds."""
    step = 1.0e-30
    row = {name: i for i, name in enumerate(coupling.slot_names())}
    g = answer.geometry(points)
    nodes = coupling.nodes
    middle = (nodes - 1) // 2

    def slot(name, slope):
        return g[row[name]] + 1j * step * g[row[slope]]

    def block(name, slope):
        return numpy.stack([slot(f"{name}_{j}", f"{slope}_{j}") for j in range(nodes)], axis=1)
    R, Z, B = block("R_j", "dR_j_dx"), block("Z_j", "dZ_j_dx"), block("B_j", "dB_j_dx")
    lower, upper = slot("L_par_lower", "dL_par_lower_dx"), slot("L_par_upper", "dL_par_upper_dx")
    w = curtis(middle + 1)
    dl = numpy.zeros_like(R)
    dl[:, :middle + 1] += 0.5 * lower[:, None] * w
    dl[:, middle:] += 0.5 * upper[:, None] * w
    # 2 pi | dpsi/dx | dl/B: a content per unit x.
    tube = 2.0 * math.pi * numpy.abs(g[row["dpsi_dx"]])[:, None] * dl / B

    variables = numpy.asarray(states["Variable"], dtype=float)

    def profile(values):
        value, slope = with_slopes(points, coupling.faces, values)
        return value + 1j * step * slope
    content = {name: profile(coupling.content_scale * variables[:, coupling.columns[name]]) for name in coupling.ions}
    charge = {**coupling.charges, coupling.electron: -1.0}
    electrons = sum(charge[name] * content[name] for name in coupling.ions)
    ti = profile((2.0 / 3.0) * coupling.energy_scale * variables[:, coupling.ion_energy]
                 / sum(content[name].real for name in coupling.ions))
    te = profile((2.0 / 3.0) * coupling.energy_scale * variables[:, coupling.electron_energy] / electrons.real)
    temperature = {**{name: ti for name in coupling.ions}, coupling.electron: te}
    momentum = profile(coupling.momentum_scale * variables[:, coupling.momentum])

    r0 = R[:, middle]
    arm = 0.5 * (R ** 2 - r0[:, None] ** 2)
    names = [coupling.electron] + coupling.ions
    # omega at rigid rotation of the tube's mass, to start; then Newton in phi
    # at every node, the densities from the contents and omega from L, until
    # all three stand still. The complex parts follow the real ones.
    mass = sum(MASS[name] * content[name] for name in coupling.ions)
    omega = momentum / (mass * (tube * R ** 2).sum(axis=1) / tube.sum(axis=1))
    phi = numpy.zeros_like(R)
    density = {name: content[name] / tube.sum(axis=1) for name in coupling.ions}
    for _ in range(200):
        density[coupling.electron] = sum(charge[n] * density[n] for n in coupling.ions)

        def shapes(at):
            return {n: numpy.exp(-(charge[n] * EV * at - MASS[n] * omega[:, None] ** 2 * arm)
                                 / temperature[n][:, None]) for n in names}
        for _ in range(60):
            e = shapes(phi)
            net = sum(charge[n] * density[n][:, None] * e[n] for n in names)
            slope = -sum(charge[n] ** 2 * EV / temperature[n][:, None] * density[n][:, None] * e[n] for n in names)
            move = net / slope
            limit = numpy.minimum(1.0, (te.real / EV)[:, None] / numpy.maximum(numpy.abs(move.real), 1e-300))
            phi = phi - limit * move
            if numpy.max(numpy.abs(move)) < 1.0e-13 * numpy.max(te.real) / EV:
                break
        e = shapes(phi)
        old = numpy.concatenate([omega] + [density[n] for n in coupling.ions])
        for n in coupling.ions:
            density[n] = content[n] / (tube * e[n]).sum(axis=1)
        inertia = sum(MASS[n] * density[n] * (tube * e[n] * R ** 2).sum(axis=1) for n in coupling.ions)
        inertia = inertia + MASS[coupling.electron] * sum(charge[n] * density[n] for n in coupling.ions) \
            * (tube * e[coupling.electron] * R ** 2).sum(axis=1)
        # Half of the way in ln: a faster line is a heavier one, so the whole
        # of it overshoots.
        omega = omega * (momentum / (omega * inertia)) ** 0.5
        new = numpy.concatenate([omega] + [density[n] for n in coupling.ions])
        if numpy.max(numpy.abs(new.real / old.real - 1.0)) < 1.0e-14 \
                and numpy.max(numpy.abs((new - old).imag / new.real)) < 1.0e-12 * step:
            break
    else:
        raise AssertionError("the stand-in's line solve did not settle")
    density[coupling.electron] = sum(charge[n] * density[n] for n in coupling.ions)

    def table(z):
        return meq.BandTable(list(points), z.real, z.imag / step)
    return {"potential": {"Z": Z.real, "dZ_dx": Z.imag / step, "value": phi.real, "slope": phi.imag / step},
            "rotation": table(omega), "midplane_radius": table(r0),
            "species": {n: {"maxwellians": [{"density": table(density[n]), "temperature": table(temperature[n])}]}
                        for n in names}}


#: What a loop's pass moves: the slots a kinetic code reads its lines from,
#: each over its largest.
WATCHED = ("Vprime", "R_j", "B_j", "L_par_lower")


def moved(coupling, one, other, points):
    names = coupling.slot_names()
    a, b = one.geometry(points), other.geometry(points)
    out = 0.0
    for kind in WATCHED:
        rows = [i for i, name in enumerate(names) if name.rstrip("0123456789").rstrip("_") == kind]
        assert rows
        out = max(out, float(numpy.max(numpy.abs(a[rows] - b[rows])) / numpy.max(numpy.abs(b[rows]))))
    return out


def apart(coupling, one, reference, other, points):
    """moved() between two couplings' answers, whose slots are not laid out
    alike."""
    mine, theirs = coupling.slot_names(), reference.slot_names()
    a, b = one.geometry(points), other.geometry(points)
    out = {}
    for i, name in enumerate(theirs):
        kind = name.rstrip("0123456789").rstrip("_")
        gap = numpy.max(numpy.abs(a[mine.index(name)] - b[i]))
        size = numpy.max(numpy.abs(b[i]))
        held = out.setdefault(kind, [0.0, 0.0])
        held[0], held[1] = max(held[0], float(gap)), max(held[1], float(size))
    return {kind: gap / size for kind, (gap, size) in out.items() if size > 0.0}


def close_the_loop(coupling, start, states, points, weights, passes, plain=False):
    """The loop at a fixed transport state from ``start``, an answer of
    ``coupling``'s slots: each pass's answer, how far its lines are from those
    its plasma was computed on, how far its contents are from MaNTA's, and its
    residual charge. The lines handed on are LineMixer's, or, ``plain``, the
    answer's own."""
    lines = start if plain else adapter.LineMixer(coupling, points).next(start)
    warm = start if isinstance(start, adapter.Answer) else None
    history = []
    for k in range(passes):
        coupling.give(kinetic(coupling, lines, states, points))
        new = coupling.solve(states, points, weights, warm)
        gap = moved(coupling, new, lines, points)
        misses = coupling.delivered_misses(new, states, points)
        charge = float(numpy.max(new.geometry(points)[coupling.slot_names().index("residual_charge")]))
        print(f"  pass {k + 1}: moved {gap:.2e}, contents missed by "
              + ", ".join(f"{name} {miss:.2e}" for name, miss in misses.items())
              + f", residual charge {charge:.2e}, {new.snapshot.newton_iterations} Newton steps")
        history.append((new, gap, misses, charge))
        warm = new
        lines = new if plain else lines.next(new)
    return history


@pytest.fixture(scope="module")
def looped(coupled):  # noqa: F811
    """The loop on the small mirror, from the table state's own lines."""
    route_a, states, points, weights, answer, here = coupled
    given = adapter.coupling_from({**WHOLE, "MEQEquilibrium": GIVEN}, faces(), mesh_ready=True)
    # The first lines are another plasma's: MaNTA's contents, less a fifth.
    start = given.solve({"Variable": 0.8 * states["Variable"]}, points, weights)
    return given, close_the_loop(given, start, states, points, weights, 5)


def test_the_loop_closes_on_the_content_driven_answer(coupled, looped):  # noqa: F811
    route_a, states, points, weights, answer, here = coupled
    given, history = looped
    gaps = [gap for _, gap, _, _ in history]
    assert all(b < 0.5 * a or b < 1e-10 for a, b in zip(gaps, gaps[1:])), gaps
    assert gaps[-1] < 1e-3 * meq.DEFAULT_ACCURACY_TARGET
    last, _, misses, charge = history[-1]
    assert set(misses) == {ION, "electron", "angular_momentum"}
    found = apart(given, last, route_a, answer, points)
    print("  the fixed point against the content-driven answer: "
          + ", ".join(f"{kind} {gap:.1e}" for kind, gap in sorted(found.items())))
    for kind in WATCHED + ("Z_j",):
        assert found[kind] < 1e-3, kind


def test_what_the_fixed_point_delivers_closes_with_the_cells(coupled):  # noqa: F811
    """The contents, the momentum and the charge a converged loop misses are
    what the transport cells do not carry of phi, omega and the densities:
    they fall as the cells are halved. The lines are the content-driven
    answer's on both to the 1e-3 this fixture's band is fixed for, and do not
    fall with the cells: what is left is MEQ's own mesh and band, on which the
    two pose one plasma differently (MEASUREMENTS.md M-799)."""
    found = []
    for cells in (8, 16):
        face = numpy.linspace(0.0, 1.0, cells + 1)
        points, weights = manta_nodes_and_weights(cells, TRANSPORT_DEGREE)
        given = adapter.coupling_from({**WHOLE, "MEQEquilibrium": GIVEN}, face, mesh_ready=True)
        given.open(points)
        # The table state's contents, as `coupled`'s.
        table, index = given.session.snapshot(), given.line_index(points)
        n = numpy.asarray(table.delivered_contents[ION])[index]
        psi = given.psi_n(points)
        states = {"Variable": numpy.column_stack([
            n, 1.5 * file_temperature(ION, psi) * n, 1.5 * file_temperature("electron", psi) * n,
            numpy.asarray(table.delivered_angular_momentum)[index]])}
        start = given.solve(states, points, weights)
        last, gap, misses, charge = close_the_loop(given, start, states, points, weights, 3)[-1]
        assert gap < meq.DEFAULT_ACCURACY_TARGET
        lines = apart(given, last, given, start, points)
        for kind in WATCHED:
            assert lines[kind] < 1e-3, (cells, kind)
        found.append({**misses, "charge": charge})
    for name, coarse in found[0].items():
        print(f"  {name}: {coarse:.2e} on 8 cells, {found[1][name]:.2e} on 16")
        assert found[1][name] < 0.25 * coarse, name


def test_a_mixer_turns_a_loop_that_runs_away():
    """LineMixer on a map known in closed form, x -> x* + A( x - x* ) with an
    eigenvalue of 2.75: handing the answer back diverges, and three past
    passes end it, exactly on a linear map of three eigenvalues."""
    class Named:
        def slot_names(self):
            return ["R_j_0", "B_j_0", "psi"]

    class At:
        def __init__(self, values):
            self.values = values

        def geometry(self, points):
            return self.values
    points = numpy.array([0.25, 0.75])
    end = numpy.array([[1.0, 2.0], [0.5, 0.7], [0.1, 0.2]])
    gains = numpy.array([[2.75, 0.3], [-0.4, 2.75], [0.3, 0.3]])
    mixer = adapter.LineMixer(Named(), points)
    with pytest.raises(ValueError, match="next"):
        mixer.geometry(points)
    lines = mixer.next(At(end + 0.01)).geometry(points)
    for _ in range(6):
        lines = mixer.next(At(end + gains * (lines - end))).geometry(points)
    assert numpy.max(numpy.abs(lines[:2] - end[:2])) < 1e-10
    with pytest.raises(ValueError, match="points"):
        mixer.geometry(points + 0.1)


def test_until_a_plasma_is_given_the_answer_is_the_content_driven_one(coupled, looped):  # noqa: F811
    route_a, states, points, weights, answer, here = coupled
    waiting = adapter.coupling_from({**WHOLE, "MEQEquilibrium": GIVEN}, faces(), mesh_ready=True)
    first = waiting.solve(states, points, weights)
    gaps = apart(waiting, first, route_a, answer, points)
    assert max(gaps[kind] for kind in WATCHED) < 1e-9
    misses = waiting.delivered_misses(first, states, points)
    print("  content-driven, on MaNTA's nodes: " + ", ".join(f"{name} {miss:.1e}" for name, miss in misses.items()))
    assert set(misses) == {ION, "electron"}
    # The rows hold each in the mean, and eight cells hold a knot each.
    assert max(misses.values()) < 1e-2
    assert numpy.all(first.geometry(points)[waiting.slot_names().index("residual_charge")] == 0.0)


def test_the_slots_are_the_lines_and_what_they_deliver(coupled, looped):  # noqa: F811
    route_a, states, points, weights, answer, here = coupled
    for coupling, one in ((route_a, answer), (looped[0], looped[1][-1][0])):
        row = {name: i for i, name in enumerate(coupling.slot_names())}
        lines, content = one.snapshot.lines(), one.snapshot.content_lines
        span = one.snapshot.psi_boundary - one.snapshot.psi_inner
        at = coupling.lines_x
        g = one.geometry(at)
        for j in (0, 5, NODES - 1):
            assert numpy.array_equal(g[row[f"Z_j_{j}"]], lines["Z"][:, j])
            assert numpy.array_equal(g[row[f"dZ_j_dx_{j}"]], lines["dZ_dpsi"][:, j] * span)
        if coupling is route_a:
            assert not any(name.startswith(("content_", "residual")) for name in row)
            continue
        for name in ("electron", ION):
            assert numpy.array_equal(g[row[f"content_{name}"]], content["content"][name])
        assert numpy.array_equal(g[row["residual_charge"]], content["residual_charge"])
        # At a transport node they are held_lines' own.
        said, index = one.snapshot.held_lines, coupling.line_index(points)
        assert numpy.allclose(g[row[f"content_{ION}"]][index], said["content"][ION], rtol=1e-12, atol=0.0)
        # And an output point has them too.
        assert numpy.all(one.geometry(coupling.output_x)[row[f"content_{ION}"]] > 0.0)


def test_the_same_plasma_is_the_same_answer_and_a_reset_run_repeats(coupled, looped):  # noqa: F811
    route_a, states, points, weights, answer, here = coupled
    given, history = looped
    last = history[-1][0]
    solves = len(given.timings)
    moved_state = {"Variable": 1.01 * states["Variable"]}
    # The plasma is what is given, whatever MaNTA's state does within a pass.
    assert given.solve(moved_state, points, weights, last) is last
    assert given.timings[solves]["kind"] == "unchanged"
    # Two plasmas from a new session, and again after a reset.
    fresh_one = adapter.coupling_from({**WHOLE, "MEQEquilibrium": GIVEN}, faces(), mesh_ready=True)
    plasmas = [kinetic(route_a, answer, states, points), kinetic(given, last, moved_state, points)]
    runs = []
    for _ in range(2):
        warm = None
        for plasma in plasmas:
            fresh_one.give(plasma)
            warm = fresh_one.solve(states, points, weights, warm)
            runs.append(warm.columns)
        fresh_one.reset()
    assert numpy.array_equal(runs[0], runs[2]) and numpy.array_equal(runs[1], runs[3])
    assert not numpy.array_equal(runs[0], runs[1])


def test_distributions_on_cells_pass_through_and_an_answer_is_held(coupled, looped, tmp_path):  # noqa: F811
    route_a, states, points, weights, answer, here = coupled
    given, history = looped
    last = history[-1][0]
    plasma = kinetic(given, last, states, points)
    given.give(plasma)
    plain = given.solve(states, points, weights, last)
    least = float(numpy.min(last.snapshot.lines()["B"]))
    given.give({**plasma, "species": as_cells(plasma["species"], 0.9 * least), "margin": 0.2})
    cells = given.solve(states, points, weights, plain)
    gap = moved(given, cells, plain, points)
    print(f"  f_s on cells moves the lines by {gap:.2e}")
    assert 0.0 < gap < 1e-4
    # The first one again, after the session has gone on: written, and held to
    # the bit.
    path = given.write_restart(plain, str(tmp_path / "held.restart.meq.nc"))
    assert os.path.exists(path)
    assert numpy.array_equal(given.session.snapshot().state, plain.snapshot.state)
    # A run opened from it reaches the same answer from there.
    again = adapter.coupling_from({**WHOLE, "MEQEquilibrium": {**GIVEN, "RestartFile": path}}, faces(),
                                  mesh_ready=True)
    again.give(plasma)
    reopened = again.solve(states, points, weights)
    gap = moved(again, reopened, plain, points)
    print(f"  reopened from its file: {gap:.2e} away")
    assert gap < 1e-7


def test_what_a_given_plasma_does_not_do_is_refused(coupled, looped):  # noqa: F811
    route_a, states, points, weights, answer, here = coupled
    given, history = looped
    last = history[-1][0]
    plasma = kinetic(given, last, states, points)
    empty = adapter.coupling_from({**WHOLE, "MEQEquilibrium": GIVEN}, faces(), mesh_ready=True)
    with pytest.raises(ValueError, match="degree 3"):
        nodes = meq.transport_nodes(list(faces()), TRANSPORT_DEGREE + 1)
        flat = meq.BandTable(list(nodes), numpy.ones(len(nodes)), numpy.zeros(len(nodes)))
        lines = numpy.tile(numpy.linspace(-1.0, 1.0, NODES), (len(nodes), 1))
        empty.give({**plasma, "rotation": flat, "midplane_radius": flat, "potential": {
            "Z": lines, "dZ_dx": 0.0 * lines, "value": 0.0 * lines, "slope": 0.0 * lines}})
        empty.solve(states, points, weights)
    with pytest.raises(ValueError, match="GivenPlasma"):
        route_a.give(plasma)
    for key in ("potential", "rotation", "midplane_radius", "species"):
        with pytest.raises(ValueError, match=key):
            given.give({k: v for k, v in plasma.items() if k != key})
    with pytest.raises(ValueError, match="phi"):
        given.give({**plasma, "phi": plasma["potential"]})
    with pytest.raises(ValueError, match="dZ_dx"):
        given.give({**plasma, "potential": {k: v for k, v in plasma["potential"].items() if k != "dZ_dx"}})
    with pytest.raises(ValueError, match="basis nodes"):
        given.give({**plasma, "rotation": meq.BandTable(list(points + 1e-3), plasma["rotation"].value,
                                                        plasma["rotation"].derivative)})
    # None of them moved what is given.
    assert given.solve(states, points, weights, last) is given.solve(states, points, weights, last)
    with pytest.raises(NotImplementedError, match="response"):
        adapter.response(given, last, states, states, points, weights, points)
    with pytest.raises(ValueError, match="adaptivity"):
        config = {**GIVEN, "Config": {**meq_tables(), "adaptivity": {"Enabled": True}}}
        adapter.MirrorCoupling(config, faces())


def meq_tables():
    return tomllib.loads(SMALL.read_text())


@pytest.mark.long
def test_the_loop_closes_on_gf1():
    """MaNTA's first GF1 state, M = 6, from the content-driven answer: handed
    straight back the lines leave their fixed point, and LineMixer's reach
    it."""
    mesh = fresh("manta/gf1-given-mesh")
    assert run_binary(MANTA_GF1, mesh, wrapper=True) == 0
    here = fresh("manta/gf1-given")
    for one in mesh.iterdir():
        if one.suffix in (".msh", ".meq-mesh"):
            shutil.copy(one, here / one.name)
    old = os.getcwd()
    os.chdir(here)
    try:
        cells = 16
        points, weights, states = manta_gf1_initial_on(cells)
        # A given plasma's tau is fixed, and the box's own leaves elements of
        # this one past the fold criterion.
        fixed = tomllib.loads(MANTA_GF1.read_text())
        fixed["discretisation"].update(Tau=10.0, TauScaling="diffusion")
        given = adapter.MirrorCoupling({**MANTA_GF1_TABLE, "GivenPlasma": True, "Config": fixed,
                                        "BaseDirectory": str(MANTA_GF1.parent)}, numpy.linspace(0.0, 1.0, cells + 1),
                                       mesh_ready=True, output_points=11)
        first = given.solve(states, points, weights)
        print("  the answers handed straight back:")
        gaps = [gap for _, gap, _, _ in close_the_loop(given, first, states, points, weights, 3, plain=True)]
        assert gaps[2] > 2.0 * gaps[1] > 4.0 * gaps[0]
        print("  mixed:")
        history = close_the_loop(given, first, states, points, weights, 8)
        last, gap, misses, charge = history[-1]
        assert gap < meq.DEFAULT_ACCURACY_TARGET
        found = apart(given, last, given, first, points)
        print("  the fixed point against the content-driven answer: "
              + ", ".join(f"{kind} {gap:.1e}" for kind, gap in sorted(found.items())))
        for kind in WATCHED:
            assert found[kind] < 1e-3, kind
        # MEASURED: the transport cells' own (M-799), 2.7e-2 on eight.
        assert max(misses.values()) < 5e-3
    finally:
        os.chdir(old)
