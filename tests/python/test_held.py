"""PythonHeld: a held plasma through meq.Session (ANISOTROPY-PLAN.md AN-7d).

The species' distributions, phi and omega given on MaNTA's own discontinuous
nodes and not found: resolve(species=..., held=...). What the library makes of
them is HeldSession's, in C++; here the module's half is asserted, on
mirror-rotating in the midplane gauge. A content-driven answer handed back as
Maxwellians, and those as f_s on ( E, mu ) cells, deliver the content they came
from, so every array arrives in the place it is documented at; what the answer
says of the plasma reads back; and an entry that is unknown, missing or not
whole is refused by name with the session untouched.
"""

import math

import meq

import numpy
import pytest

from harness import FIXTURES
from test_session import (band_from_file, hermite, mirror_config, mirror_mesh,  # noqa: F401
                          where, with_mesh)

MASS = {"electron": 9.1093837139e-31, "deuterium": 3.3435837768e-27}
FACES = [i / 8 for i in range(9)]
DEGREE = 3
HEIGHTS = 65


def on_nodes(table, x):
    """A BandTable's cubic and its slope at x, as a BandTable there."""
    step = 1.0e-6
    inside = numpy.clip(x, step, 1.0 - step)
    slope = (hermite(table, inside + step) - hermite(table, inside - step)) / (2.0 * step)
    return meq.BandTable(list(x), hermite(table, x), slope)


@pytest.fixture(scope="module")
def handed(mirror_mesh, tmp_path_factory):  # noqa: F811
    """A content-driven session, the content it was asked for, and its answer
    as a held plasma: (session, content, species, held)."""
    cfg, files = mirror_config()
    cfg["source"].pop("ReferenceRadius", None)
    # A held plasma's solve takes a fixed tau.
    cfg["discretisation"].update({"Tau": 3.0, "TauScaling": "diffusion"})
    here = tmp_path_factory.mktemp("held")
    with_mesh(mirror_mesh, here)
    with pytest.MonkeyPatch.context() as patch:
        patch.chdir(here)
        x = meq.transport_nodes(FACES, DEGREE)
        s = meq.Session.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True, output_lines=list(x))

        def picked(whole):
            picks = numpy.linspace(0, len(whole.x) - 1, 17).round().astype(int)
            return meq.BandTable([whole.x[i] for i in picks], [whole.value[i] for i in picks],
                                 [whole.derivative[i] for i in picks])
        content = picked(band_from_file(files["species.electron.Density"], 0.06))
        omega = picked(band_from_file(files["Omega"]))
        at = numpy.asarray(content.x)
        r2 = 0.1 ** 2 + (0.35 ** 2 - 0.1 ** 2) * at
        c, cp = numpy.asarray(content.value), numpy.asarray(content.derivative)
        w, wp = numpy.asarray(omega.value), numpy.asarray(omega.derivative)
        m = MASS["deuterium"]
        momentum = meq.BandTable(list(at), m * w * c * r2,
                                 m * (wp * c * r2 + w * cp * r2 + w * c * (0.35 ** 2 - 0.1 ** 2)))
        temperature = {name: picked(band_from_file(files[f"species.{name}.Temperature"])) for name in MASS}
        s.resolve(species={"deuterium": {"maxwellians": [{"content": meq.content_moments(content),
                                                          "temperature": temperature["deuterium"]}]},
                           "electron": {"maxwellians": [{"temperature": temperature["electron"]}]}},
                  angular_momentum=meq.content_moments(momentum))
        snap = s.snapshot()
        lines, out = snap.lines(output=True), snap.output_content_lines
        span = snap.psi_boundary - snap.psi_inner
        value, slope = meq.potential_on_heights(lines["Z"], lines["dZ_dpsi"] * span, out["phi_j"], out["dphi_j_dx"],
                                                -1.5, 1.5, HEIGHTS)
        assert value.shape == slope.shape == (len(x), HEIGHTS)
        held = {"faces": FACES, "degree": DEGREE, "heights": (-1.5, 1.5),
                "potential": meq.BandTable(list(x), value, slope),
                "rotation": meq.BandTable(list(x), out["omega"], out["domega_dx"]),
                "midplane_radius": meq.BandTable(list(x), lines["R_crossing"], lines["dR_crossing_dpsi"] * span)}
        species = {name: {"maxwellians": [{
            "density": meq.BandTable(list(x), out["n_hat"][name], out["dn_hat_dx"][name]),
            "temperature": on_nodes(temperature[name], x)}]} for name in MASS}
        yield s, content, species, held


def as_cells(species, least_field):
    """Every Maxwellian as its f_s on two ( E, mu ) cells to 24 T, less the
    factor exp( -E/T ): in E, a constant and a slope that is linear."""
    nodes = 0.5 * (1.0 + numpy.polynomial.legendre.leggauss(3)[0])
    assert numpy.allclose(nodes, meq.distribution_nodes(2), atol=1e-15)
    out = {}
    for name, one in species.items():
        density, temperature = one["maxwellians"][0]["density"], one["maxwellians"][0]["temperature"]
        N, dN = numpy.asarray(density.value), numpy.asarray(density.derivative)
        T, dT = numpy.asarray(temperature.value), numpy.asarray(temperature.derivative)
        count = len(T)
        rise, top = 0.6 * least_field, 24.0 * T
        middle, last = 0.3 * top / rise, (top + 2.0 * T) / rise
        zero = numpy.zeros(count)
        cells = numpy.stack([numpy.stack([zero, middle, -2.0 * T, 0.3 * top - 2.0 * T, top, top], axis=1),
                             numpy.stack([middle, last, 0.3 * top - 2.0 * T, top, top, top], axis=1)], axis=1)
        eta, xi = nodes[None, None, :, None], nodes[None, None, None, :]
        lower = cells[:, :, 2, None, None] + eta * (cells[:, :, 3] - cells[:, :, 2])[:, :, None, None]
        energy = lower + xi * (top[:, None, None, None] - lower)
        size = (N * (MASS[name] / (2.0 * math.pi * T)) ** 1.5)[:, None, None, None]
        rate = (dN / N - 1.5 * dT / T)[:, None, None, None]
        out[name] = {"numerical": {"degree": 2, "open_below": [False, False], "cells": cells,
                                   "values": numpy.broadcast_to(size, energy.shape),
                                   "slopes": size * (rate + energy * (dT / T ** 2)[:, None, None, None]),
                                   "temperature": T}}
    return out


def test_an_answer_handed_back_delivers_its_content(handed):
    s, content, species, held = handed
    s.resolve(species=species, held=held)
    snap = s.snapshot()
    said = snap.held_lines
    x = meq.transport_nodes(FACES, DEGREE)
    assert numpy.array_equal(said["psi_n"], x)
    assert set(said["content"]) == set(MASS)
    asked = hermite(content, x)
    for name, delivered in said["content"].items():
        gap = numpy.max(numpy.abs(delivered / asked - 1.0))
        print(f"  {name}: delivered to {gap:.2e} of the content asked of route A")
        # The Galerkin rows' own gap on this mesh, as test_session's.
        assert gap < 5.0e-2
    assert numpy.all(said["angular_momentum"] > 0.0)
    for key in ("residual_charge", "residual_charge_z", "delta_low", "delta_high", "delta_high_z",
                "mirror_margin", "mirror_margin_z"):
        assert said[key].shape == x.shape
    # A Maxwellian's pressures are one, so Delta is zero and the margin one.
    assert numpy.max(numpy.abs(said["delta_high"])) < 1.0e-14
    assert numpy.max(numpy.abs(said["mirror_margin"] - 1.0)) < 1.0e-14
    assert said["continuation"] == {}
    # Its open field lines are the answer's as any mirror's are.
    field = snap.lines()["B"]
    assert numpy.all(field > 0.0) and numpy.all(numpy.isfinite(field))

    # The same plasma as f_s on cells: every array where it is documented.
    s.resolve(species=as_cells(species, 0.9), held={**held, "field_nodes": 17, "potential_nodes": 9, "margin": 0.2})
    cells = s.snapshot().held_lines
    assert set(cells["continuation"]) == set(MASS)
    for name in MASS:
        gap = numpy.max(numpy.abs(cells["content"][name] / said["content"][name] - 1.0))
        print(f"  {name} as f_s on cells: its content to {gap:.2e} of the Maxwellian's")
        # f_s's moments are carried between the nodes and the Maxwellian's N
        # and T are: what eight cells carry (HeldSession, in C++).
        assert gap < 1.0e-3


def test_what_is_not_a_whole_held_plasma_is_refused(handed, capfd):
    s, content, species, held = handed
    before = s.snapshot()

    def refused(says, **given):
        capfd.readouterr()
        with pytest.raises(meq.ConfigError) as error:
            s.resolve(**given)
        said = str(error.value) + capfd.readouterr().err
        assert says in said, said
        assert s.snapshot().sequence == before.sequence

    for key in ("faces", "degree", "heights", "potential", "rotation", "midplane_radius"):
        refused(key, species=species, held={k: v for k, v in held.items() if k != key})
    refused("phi", species=species, held={**held, "phi": held["potential"]})
    refused("states no distribution", held=held)
    whole = as_cells(species, 0.9)
    f = whole["electron"]["numerical"]
    for key in ("degree", "open_below", "cells", "values", "slopes"):
        refused(key, species={**whole, "electron": {"numerical": {k: v for k, v in f.items() if k != key}}}, held=held)
    refused("connectivity", species={**whole, "electron": {"numerical": {**f, "connectivity": [0]}}}, held=held)
    refused("electron", species={**whole, "electron": {"numerical": {**f, "values": f["values"][1:]}}}, held=held)
    # f_s with no held plasma: nothing says what its phi is.
    refused("f_s", species=whole)
