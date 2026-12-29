"""PythonSession: meq.Session, one live run re-solved in memory (MC-4).

MANTA-EQUILIBRIUM-PLAN.md section 8.4, MC-4: the module's session against the
library's, and the loose loop's iterate through it. Asserted: a session's
resolve writes the .nc an Equilibrium's set_profile() and solve() write for
the same tables, to the bit, on rotating-normalised; on the mirror one loop
iterate -- every profile handed over as a band table -- through resolve()
reaches the state set_profile() and solve() reach, to MEQ's 5e-7, at a cost
printed against it; a Snapshot is a value whose lines are at the session's
labels; and what a session cannot read is refused with it untouched. In this
process, which imports meq first (meq/__init__.py).
"""

import time
import tomllib

import meq

import numpy
import pytest

from harness import (EXAMPLES, FIXTURES, REPRODUCIBLE, compare, fresh, ladder_band, run_binary, session_band,
                     session_contract, session_noise_bound)

CASE = "rotating-normalised"
TOML = str(EXAMPLES / f"{CASE}.toml")
MIRROR = FIXTURES / "mirror-rotating.toml"

# The attributes that say how a run solved, not what it solved to.
HOW = {"final_residual", "newton_iterations", "warm_start"}

# The band the loop hands its profiles over on is the whole plasma, psi_N
# in [0, 1] (MIRROR-BAND-PLAN.md MB-0): the fixture's own knots.


def omega(value):
    return meq.Table([-0.5, 1.5], [value, value], [0.0, 0.0], abscissa="Psi")


@pytest.fixture
def where(monkeypatch):
    def into(name):
        path = fresh(name)
        monkeypatch.chdir(path)
        return path
    return into


@pytest.fixture(scope="module")
def mirror_mesh():
    """mirror-rotating's mesh, made once by meq-run."""
    made = fresh("session/mesh")
    assert run_binary(MIRROR, made, wrapper=True) == 0
    return made


def with_mesh(made, here):
    for one in made.iterdir():
        if one.suffix in (".msh", ".meq-mesh"):
            (here / one.name).write_bytes(one.read_bytes())


def read_table(path):
    rows = [line.split()[:3] for line in open(path)
            if line.strip() and not line.startswith("#")]
    return numpy.array([[float(t) for t in r] for r in rows])


def band_from_file(path, factor=1.0):
    """The file's knots on psi_N in [0, 1], psi_N = 1 - Psi."""
    rows = read_table(path)[::-1]
    x = 1.0 - rows[:, 0]
    x[0], x[-1] = 0.0, 1.0
    return meq.BandTable(list(x), factor * rows[:, 1], -factor * rows[:, 2])


def hermite(table, at):
    """A BandTable's own cubic Hermite interpolant at `at`: the content the
    rows are asked for, between knots as at them."""
    x = numpy.asarray(table.x)
    f, d = numpy.asarray(table.value), numpy.asarray(table.derivative)
    i = numpy.clip(numpy.searchsorted(x, at, side="right") - 1, 0, len(x) - 2)
    h = x[i + 1] - x[i]
    s = (numpy.asarray(at) - x[i]) / h
    return ((2 * s**3 - 3 * s**2 + 1) * f[i] + (s**3 - 2 * s**2 + s) * h * d[i]
            + (-2 * s**3 + 3 * s**2) * f[i + 1] + (s**3 - s**2) * h * d[i + 1])


def mirror_config():
    """The fixture, its band at the session fixtures' 25 by 25
    (harness.session_band), and its slots' band tables."""
    cfg = session_band(tomllib.loads(MIRROR.read_text()))
    src = cfg["source"]
    files = {"Omega": FIXTURES / src["OmegaFile"]}
    for sp in src["species"]:
        files[f"species.{sp['Name']}.Temperature"] = FIXTURES / sp["TemperatureFile"]
        if "DensityFile" in sp:
            files[f"species.{sp['Name']}.Density"] = FIXTURES / sp["DensityFile"]
    return cfg, files


def test_a_resolve_writes_what_set_profile_and_solve_write(where):
    """rotating-normalised, Omega 10% up: the session's resolve and an
    Equilibrium's set_profile() and solve() write the same .nc, bit for bit
    -- both restart exactly from the same state, one in memory and one
    through a file. Both in PARDISO's reproducible mode: threaded, its bits
    move from run to run (harness.REPRODUCIBLE)."""
    session_dir = where("parity/session")
    s = meq.Session(TOML, trace_solver_reproducible=REPRODUCIBLE)
    s.resolve(profiles={"Omega": omega(4.4e5)})
    assert s.write()
    equilibrium_dir = where("parity/equilibrium")
    eq = meq.Equilibrium(TOML, trace_solver_reproducible=REPRODUCIBLE)
    eq.solve()
    eq.set_profile("Omega", omega(4.4e5))
    eq.solve()
    assert eq.write()
    compare(equilibrium_dir, session_dir, CASE, skip=HOW)


def test_the_loops_iterate_through_resolve(where, mirror_mesh):
    """THE LOOSE LOOP ON THE SESSION (tier 0): one iterate hands every
    profile over as a band table, Omega 1% up. Through resolve() and through
    set_profile() and solve() it reaches one state -- the labels and B_Z on
    the grid to MEQ's 5e-7 -- and the cost of each is printed."""
    cfg, files = mirror_config()
    bands = {slot: band_from_file(path, 1.01 if slot == "Omega" else 1.0)
             for slot, path in files.items()}
    start = {slot: band_from_file(path) for slot, path in files.items()}

    here = where("loop/session")
    with_mesh(mirror_mesh, here)
    s = meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True, profiles=start)
    t0 = time.perf_counter()
    s.resolve(profiles=bands)
    in_memory = time.perf_counter() - t0
    assert s.write()

    there = where("loop/equilibrium")
    with_mesh(mirror_mesh, there)
    eq = meq.Equilibrium.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True, profiles=start)
    eq.solve()
    t0 = time.perf_counter()
    for slot, band in bands.items():
        eq.set_profile(slot, band)
    eq.solve()
    through_file = time.perf_counter() - t0
    assert eq.write()

    a = s.snapshot()
    attributes = eq.attributes()
    inner = abs(a.psi_inner - attributes["psi_axis"]) / abs(attributes["psi_axis"])
    outer = abs(a.psi_boundary - attributes["psi_boundary"]) / abs(attributes["psi_boundary"])
    import netCDF4
    with netCDF4.Dataset(here / "mirror-rotating.nc") as fa, \
            netCDF4.Dataset(there / "mirror-rotating.nc") as fb:
        fa.set_auto_mask(False)
        fb.set_auto_mask(False)
        inside = numpy.asarray(fb["inside"][...]) == 1
        ba = numpy.asarray(fa["B_Z"][...])[inside]
        bb = numpy.asarray(fb["B_Z"][...])[inside]
    field = numpy.max(numpy.abs(ba - bb)) / numpy.max(numpy.abs(bb))
    print(f"\n  the loop's iterate: resolve {in_memory:.3f} s, set_profile and solve "
          f"{through_file:.3f} s, ratio {through_file / in_memory:.2f}; psi_inner "
          f"{inner:.2e}, psi_bnd {outer:.2e}, B_Z on the grid {field:.2e} apart")
    assert inner < 5e-7 and outer < 5e-7 and field < 5e-7


def test_a_snapshot_is_a_value_at_the_sessions_labels(where, mirror_mesh):
    """Lines at the psi_n the session was given, the decisions frozen; an
    older snapshot unchanged by a resolve; the state's blocks its size."""
    cfg, files = mirror_config()
    here = where("snapshot")
    with_mesh(mirror_mesh, here)
    labels = list(numpy.linspace(0.0, 1.0, 9))
    labels[-1] = 1.0
    # Two resolves compared to the bit below: PARDISO's reproducible mode.
    s = meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True, mirror_lines=labels,
                              trace_solver_reproducible=REPRODUCIBLE)
    first = s.snapshot()
    lines = first.lines()
    assert list(lines["psi_n"]) == labels
    assert lines["B"].shape == (len(labels), len(lines["s"]))
    assert sum(first.blocks) == len(first.state)
    state, field = first.state.copy(), lines["B"].copy()
    decided = first.decisions()

    s.resolve(profiles={"Omega": band_from_file(files["Omega"], 1.01)})
    second = s.snapshot()
    assert second.sequence == first.sequence + 1
    assert numpy.array_equal(first.state, state)
    assert numpy.array_equal(first.lines()["B"], field)
    assert second.decisions() == decided
    assert not numpy.array_equal(second.lines()["B"], field)

    # Warm from the first: the same tables give the same bits whatever the
    # session held.
    s.resolve(profiles={"Omega": band_from_file(files["Omega"], 1.01)}, warm=first)
    assert numpy.array_equal(s.snapshot().state, second.state)


def test_the_midplane_gauge_knots_are_read_and_carried(where, mirror_mesh):
    """A box mirror runs in the midplane gauge: its knots and the R_0 at each
    are on the snapshot and the session, and a warm resolve starts from them
    and answers with them."""
    cfg, files = mirror_config()
    # A ReferenceRadius keeps the fixed radius; a box without one is in the
    # midplane gauge.
    del cfg["source"]["ReferenceRadius"]
    here = where("gauge")
    with_mesh(mirror_mesh, here)
    s = meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True)
    first = s.snapshot()
    knots, crossings = first.midplane_gauge_knots, first.midplane_gauge_crossings
    assert knots.ndim == 1 and knots.size >= 2
    assert crossings.shape == knots.shape
    assert numpy.all(numpy.diff(knots) > 0.0)
    assert numpy.all(numpy.isfinite(crossings)) and numpy.all(crossings > 0.0)
    assert numpy.array_equal(s.midplane_gauge_knots, knots)
    assert numpy.array_equal(s.midplane_gauge_crossings, crossings)

    # A changed table moves the crossings and leaves the knots, which are the
    # gauge's own; the snapshot taken before is a value.
    s.resolve(profiles={"Omega": band_from_file(files["Omega"], 1.01)})
    second = s.snapshot()
    assert numpy.array_equal(second.midplane_gauge_knots, knots)
    assert numpy.array_equal(first.midplane_gauge_knots, knots)
    assert numpy.array_equal(first.midplane_gauge_crossings, crossings)

    # Warm from the first, the tables as the first had them: the gauge's knots
    # kept, and the crossings where the first's were.
    s.resolve(warm=first)
    third = s.snapshot()
    assert numpy.array_equal(third.midplane_gauge_knots, knots)
    assert numpy.allclose(third.midplane_gauge_crossings, crossings, rtol=1e-4, atol=0.0)
    assert numpy.array_equal(s.midplane_gauge_knots, knots)


def test_the_bands_counts_are_decisions(where, mirror_mesh):
    """The band's three counts and the degree of B's fit are given or derived at
    the first state, and frozen: every snapshot of the session reports the
    same. Derived, on the ladder capped at 17 (harness.ladder_band)."""
    cfg, files = mirror_config()
    ladder_band(cfg)
    here = where("band-counts")
    with_mesh(mirror_mesh, here)
    s = meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True)
    decided = s.snapshot().decisions()
    for key in ("band_psi_nodes", "band_sigma_nodes", "band_sigma_domains", "field_degree"):
        assert decided[key] > 0
    s.resolve(profiles={"Omega": band_from_file(files["Omega"], 1.01)})
    after = s.snapshot().decisions()
    assert {k: after[k] for k in decided} == decided
    # Handed in, they stand.
    t = meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True,
                              band_psi_nodes=decided["band_psi_nodes"],
                              band_sigma_nodes=decided["band_sigma_nodes"],
                              band_sigma_domains=decided["band_sigma_domains"],
                              field_degree=decided["field_degree"] + 8)
    assert t.snapshot().decisions()["band_psi_nodes"] == decided["band_psi_nodes"]
    assert t.snapshot().decisions()["field_degree"] == decided["field_degree"] + 8


def test_the_bands_element_edges_are_decisions(where, mirror_mesh):
    """Elements in psi through a session (INVERSE-EQUILIBRIUM-PLAN.md): the
    edges handed in are reported and stay as the profiles move, each element
    of band_psi_nodes; the file's MirrorBandPsiEdges is the same session to the
    bit; a restart from the .nc keeps them; and their lines are one Chebyshev
    domain's at 25, to what 25 by 25 leaves of the answer."""
    edges = [0.125, 0.375, 0.5, 0.75]
    lines = list(numpy.linspace(0.0, 1.0, 9))
    cfg, files = mirror_config()
    cfg["output"]["MirrorBandPsiNodes"] = 7
    cfg["output"]["MirrorNodeCount"] = 33
    cfg["solver"] = {**cfg.get("solver", {}), "TraceSolverReproducible": REPRODUCIBLE}
    here = where("band-edges")
    with_mesh(mirror_mesh, here)
    s = meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True, band_psi_edges=edges,
                              mirror_lines=lines)
    opening = s.snapshot()
    decided = opening.decisions()
    assert numpy.allclose(decided["band_psi_edges"], edges, rtol=0.0, atol=1e-12)
    assert decided["band_psi_nodes"] == 7

    def apart(a, b, bound):
        ours, theirs = a.lines(), b.lines()
        for key in ("R", "Z", "B", "V_prime", "dR_dpsi", "dV_prime_dpsi"):
            x, y = numpy.asarray(ours[key]), numpy.asarray(theirs[key])
            gap = numpy.abs(x - y).max() / numpy.abs(y).max()
            print(f"  {key}: {gap:.1e}")
            assert gap <= bound[key], key
    exactly = dict.fromkeys(("R", "Z", "B", "V_prime", "dR_dpsi", "dV_prime_dpsi"), 0.0)

    # The file's key.
    filed = {**cfg, "output": {**cfg["output"], "MirrorBandPsiEdges": edges}}
    apart(meq.Session.from_dict(filed, base_dir=str(FIXTURES), mesh_ready=True, mirror_lines=lines).snapshot(), opening, exactly)
    # One domain, at the counts a coupling runs it.
    whole = {**cfg, "output": {**cfg["output"], "MirrorBandPsiNodes": 25}}
    one = meq.Session.from_dict(whole, base_dir=str(FIXTURES), mesh_ready=True, mirror_lines=lines).snapshot()
    assert list(one.decisions()["band_psi_edges"]) == []
    apart(opening, one, {"R": 1e-4, "Z": 1e-4, "B": 1e-4, "V_prime": 1e-3, "dR_dpsi": 1e-2, "dV_prime_dpsi": 1e-2})

    s.resolve(profiles={"Omega": band_from_file(files["Omega"], 1.01)})
    moved = s.snapshot()
    assert moved.decisions() == decided

    # The restart, whose band is the session's own.
    assert s.write()
    t = meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True, restart_from=str(here / "mirror-rotating.nc"),
                              profiles={"Omega": band_from_file(files["Omega"], 1.01)}, mirror_lines=lines)
    assert t.snapshot().decisions() == decided
    apart(t.snapshot(), moved, dict.fromkeys(exactly, 1e-9))

    for wrong in ([0.5, 0.25], [0.0, 0.5], [0.5, 1.0]):
        with pytest.raises(meq.ConfigError):
            meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True, band_psi_edges=wrong)


def test_what_a_session_cannot_read_is_refused(where, mirror_mesh):
    """A numerical f_s, an angular momentum with no content, a slot stated
    twice: meq.ConfigError, the session untouched; and it resolves after."""
    cfg, files = mirror_config()
    here = where("refused")
    with_mesh(mirror_mesh, here)
    s = meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True)
    held = s.snapshot()
    density = band_from_file(files["species.electron.Density"])
    with pytest.raises(meq.ConfigError):
        s.resolve(species={"electron": {"maxwellians": [{"density": density}],
                                        "numerical": {"degree": 0, "open_below": [True],
                                                      "cells": [0.0, 1.0, 0.0, 1.0, 1.0, 1.0],
                                                      "values": [1.0], "slopes": [0.0]}}})
    with pytest.raises(meq.ConfigError):
        s.resolve(angular_momentum=meq.content_moments(density))
    with pytest.raises(meq.ConfigError):
        s.resolve(profiles={"species.electron.Density": density},
                  species={"electron": {"maxwellians": [{"density": density}]}})
    assert numpy.array_equal(s.snapshot().state, held.state)
    assert s.snapshot().sequence == held.sequence
    s.resolve(species={"electron": {"maxwellians": [{"density": density}]}})
    assert s.snapshot().sequence == held.sequence + 1


def content_session(where, mirror_mesh, name, **session):
    """The mirror driven by the deuterons' content and the angular momentum on
    17 face knots, unresolved, with what its inputs are made of; `session` goes
    to Session.from_dict()."""
    cfg, files = mirror_config()
    # The midplane gauge, which a content-driven session needs: no fixed R_ref.
    cfg["source"].pop("ReferenceRadius", None)
    here = where(name)
    with_mesh(mirror_mesh, here)
    s = meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True, **session)

    def picked(whole):
        picks = numpy.linspace(0, len(whole.x) - 1, 17).round().astype(int)
        return meq.BandTable([whole.x[i] for i in picks], [whole.value[i] for i in picks],
                             [whole.derivative[i] for i in picks])
    content = picked(band_from_file(files["species.electron.Density"], 0.06))
    omega = picked(band_from_file(files["Omega"]))
    x = numpy.asarray(content.x)
    r2 = 0.1 ** 2 + (0.35 ** 2 - 0.1 ** 2) * x
    mass = 3.3435837768e-27
    c, cp = numpy.asarray(content.value), numpy.asarray(content.derivative)
    w, wp = numpy.asarray(omega.value), numpy.asarray(omega.derivative)
    momentum = meq.BandTable(list(x), mass * w * c * r2,
                             mass * (wp * c * r2 + w * cp * r2 + w * c * (0.35 ** 2 - 0.1 ** 2)))
    species = {"deuterium": {"maxwellians": [{"content": meq.content_moments(content),
                                              "temperature": picked(band_from_file(
                                                  files["species.deuterium.Temperature"]))}]},
               "electron": {"maxwellians": [{"temperature": picked(band_from_file(
                   files["species.electron.Temperature"]))}]}}
    return s, species, momentum, (content, omega, x, r2, mass)


def test_a_content_session_returns_its_prefactors_and_delivered_contents(where, mirror_mesh):
    """MC-7, route A: the deuterons' content and the angular momentum stated
    by their moments on 17 face knots (meq.content_moments), both
    temperatures on the same knots; the snapshot returns the ions' N_s at the
    knots, omega, phi and the densities on its lines (content_lines), the
    electrons' content found, and on each line the content the state
    delivers there -- the electrons' the deuterons' by quasineutrality, and
    both within the rows' error of the content asked for
    (MANTA-EQUILIBRIUM-PLAN.md section 8.5.3)."""
    s, species, momentum, (content, omega, x, r2, mass) = content_session(where, mirror_mesh, "content")
    c, cp = numpy.asarray(content.value), numpy.asarray(content.derivative)
    w, wp = numpy.asarray(omega.value), numpy.asarray(omega.derivative)
    s.resolve(species=species, angular_momentum=meq.content_moments(momentum))
    snap = s.snapshot()
    lines = snap.lines()
    prefactors = snap.content_prefactors
    delivered = snap.delivered_contents
    assert set(prefactors) == {"deuterium"}
    assert set(delivered) == {"electron", "deuterium"}
    psi, value, slope = prefactors["deuterium"]
    assert len(psi) == len(value) == len(slope) > 0
    assert len(snap.content_unknowns) == 2 * 2 * 17
    assert snap.electron_moments.shape == (2 * 17,)
    out = snap.content_lines
    labels = lines["psi_n"]
    assert out["omega"].shape == labels.shape
    assert out["phi_j"].shape == lines["B"].shape
    assert numpy.all(out["omega"] > 0.0)
    asked = hermite(content, labels)
    for name in delivered:
        assert delivered[name].shape == labels.shape
        assert numpy.all(numpy.isfinite(delivered[name]))
        # The Galerkin rows' gap from each line's own content on this mesh,
        # the label lines' included (M-597, M-635).
        gap = numpy.abs(delivered[name] / asked - 1.0)
        print(f"  {name}: delivered against asked, by line: {numpy.array2string(gap, precision=2)}"
              f" at psi_N {numpy.array2string(labels, precision=3)}")
        assert numpy.max(gap) < 5.0e-2, (
            f"{name}'s content delivered misses the content asked for by {gap} at psi_N {labels}")
    neutral = numpy.max(numpy.abs(delivered["electron"] / delivered["deuterium"] - 1.0))
    assert neutral < 1.0e-13, neutral
    # A content falling steeply into the outer label, -h f' = 12 f there,
    # positive on the whole band (MIRROR-BAND-PLAN.md MB-0): it resolves.
    steep_value, steep_slope = c.copy(), cp.copy()
    steep_slope[-1] = -12.0 * steep_value[-1] / (x[-1] - x[-2])
    steep = meq.BandTable(list(x), steep_value, steep_slope)
    steep_momentum = meq.BandTable(list(x), mass * w * steep_value * r2,
                                   mass * (wp * steep_value * r2 + w * steep_slope * r2
                                           + w * steep_value * (0.35 ** 2 - 0.1 ** 2)))
    species["deuterium"]["maxwellians"][0]["content"] = meq.content_moments(steep)
    s.resolve(species=species, angular_momentum=meq.content_moments(steep_momentum))
    print(f"  a steep outer edge: {s.snapshot().newton_iterations} Newton steps")


def test_the_response_on_elements_is_the_resolves_differenced(where, mirror_mesh):
    """The band's tangent on elements in psi, their edges at MaNTA's faces:
    G' dT_e on every slot against Richardson's extrapolation of four resolves,
    to MEQ's accuracy target of the slot's scale and the resolves' round-off
    over the step, as PythonResponse asks it of one Chebyshev domain."""
    faces = numpy.linspace(0.0, 1.0, 9)
    s, species, momentum, _ = content_session(where, mirror_mesh, "content-elements", band_psi_nodes=7,
                                              band_psi_edges=list(faces[1:-1]), mirror_lines=list(faces))
    given = dict(angular_momentum=meq.content_moments(momentum))
    s.resolve(species=species, **given)
    base = s.snapshot()
    t = species["electron"]["maxwellians"][0]["temperature"]
    x, value, slope = (numpy.asarray(v) for v in (t.x, t.value, t.derivative))
    # A bump, times T_e: dT/T = 1 + x ( 1 - x ).
    d = meq.BandTable(list(x), value * (1.0 + x * (1.0 - x)),
                      slope * (1.0 + x * (1.0 - x)) + value * (1.0 - 2.0 * x))
    exact = s.apply_response({"electron_temperature": d})
    names = {"R_mid": "R_mid", "Vprime": "V_prime", "R_j": "R", "Z_j": "Z", "B_j": "B",
             "L_par_upper": "L_parallel_upper"}
    eps = 8.0e-3

    def at(e):
        moved = {**species, "electron": {"maxwellians": [{"temperature": meq.BandTable(
            list(x), value + e * numpy.asarray(d.value), slope + e * numpy.asarray(d.derivative))}]}}
        s.resolve(species=moved, warm=base, **given)
        lines = s.snapshot().lines()
        return {ours: numpy.array(lines[theirs]) for ours, theirs in names.items()}
    a2, b2, a1, b1 = (at(e) for e in (2.0 * eps, -2.0 * eps, eps, -eps))
    for name in names:
        differenced = (4.0 * (a1[name] - b1[name]) / (2.0 * eps) - (a2[name] - b2[name]) / (4.0 * eps)) / 3.0
        scale = numpy.abs(exact[name]).max()
        miss = numpy.abs(differenced - exact[name]).max()
        guard = 1.5 / eps * session_noise_bound(session_contract("bandAmplification")) * numpy.abs(a1[name]).max()
        print(f"  G' dT_e {name}: {miss / scale:.1e} of its scale, round-off guard {guard / scale:.1e}")
        assert miss <= meq.DEFAULT_ACCURACY_TARGET * scale + guard, name


# ---- the session adapts its mesh: AS-3's plumbing ---------------------------
# ADAPTIVE-SESSION-PLAN.md section 2, on the fixture in the midplane gauge as
# RunSession's mirror suite poses it; the configuration gives [adaptivity]
# TargetError, so E is eta and the target and the aim are both TargetError
# (AdaptiveTarget holds the session stopping on [accuracy] Target). RunSession's constants:
# the target between eta on the once-refined mesh and on the opening mesh,
# and the electron density's factor that takes eta above it again.
ADAPT_TARGET = 2.5e-3
STRONGER = 2.0


def adaptive_session(mirror_mesh, here, target=ADAPT_TARGET, cycles=4):
    cfg, files = mirror_config()
    cfg["source"].pop("ReferenceRadius", None)
    cfg["adaptivity"] = {"Enabled": True, "MaxIterations": cycles, "Strategy": "doerfler",
                         "Theta": 0.6, "TargetError": target}
    with_mesh(mirror_mesh, here)
    s = meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True,
                              trace_solver_reproducible=REPRODUCIBLE)
    return s, files


def test_an_adapt_below_target_changes_nothing(where, mirror_mesh):
    """At or below the target: 'unchanged', no cycle, the same generation and
    the same state."""
    s, _ = adaptive_session(mirror_mesh, where("adapt/below"))
    held = s.snapshot()
    report = s.adapt()
    assert report["outcome"] == "unchanged", report
    assert report["target"] == report["aim"] == ADAPT_TARGET
    assert report["cycles"] == 0
    assert s.generation == 0 and report["generation"] == 0
    assert s.snapshot().sequence == held.sequence
    assert numpy.array_equal(s.snapshot().state, held.state)


def test_an_adapt_above_target_is_the_next_generation(where, mirror_mesh):
    """Above it: 'adapted', generation 1, eta at or below the target, the same
    inputs (an unchanged resolve takes no Newton step); the older
    generation's Snapshot refused by resolve() and hold() as meq.ConfigError,
    the session untouched."""
    s, files = adaptive_session(mirror_mesh, where("adapt/above"))
    stronger = {"species.electron.Density": band_from_file(files["species.electron.Density"], STRONGER)}
    s.resolve(profiles=stronger)
    before = s.snapshot()
    report = s.adapt()
    assert report["outcome"] == "adapted", report
    assert report["estimate_before"] > ADAPT_TARGET >= report["estimate_after"]
    assert s.generation == 1 and s.snapshot().generation == 1 and before.generation == 0
    s.resolve()
    assert s.snapshot().newton_iterations == 0
    held = s.snapshot()
    with pytest.raises(meq.ConfigError, match="generation"):
        s.resolve(warm=before)
    with pytest.raises(meq.ConfigError, match="generation"):
        s.hold(before, profiles=stronger)
    assert s.snapshot().sequence == held.sequence


def test_a_failed_adapt_leaves_the_session_as_it_was(where, mirror_mesh):
    """A target the loop cannot reach in its cycles: 'failed' with its
    reason, the session as it was, and it resolves after."""
    s, _ = adaptive_session(mirror_mesh, where("adapt/failed"), target=1.0e-14, cycles=2)
    held = s.snapshot()
    report = s.adapt()
    assert report["outcome"] == "failed", report
    assert report["reason"]
    assert s.generation == 0
    assert s.snapshot().sequence == held.sequence
    assert numpy.array_equal(s.snapshot().state, held.state)
    s.resolve(profiles={"Omega": band_from_file(mirror_config()[1]["Omega"], 1.01)})
    assert s.snapshot().sequence == held.sequence + 1


def test_a_session_without_adaptivity_cannot_adapt(where, mirror_mesh):
    """No [adaptivity]: meq.ConfigError, the session untouched."""
    cfg, _ = mirror_config()
    here = where("adapt/refused")
    with_mesh(mirror_mesh, here)
    s = meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True)
    held = s.snapshot()
    with pytest.raises(meq.ConfigError, match=r"\[adaptivity\]"):
        s.adapt()
    assert s.snapshot().sequence == held.sequence
