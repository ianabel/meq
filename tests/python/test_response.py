"""PythonResponse: meq.Session.apply_response(), MaNTA's tier-1 response (MC-8).

MANTA-EQUILIBRIUM-PLAN.md section 8.5.9: G' dp, the slots MaNTA reads at its
labels moved along a direction of its inputs, on a content-driven session --
the session's mirror (tests/data/mirror-rotating.toml) at k = 3, the coupled
run's degree, under the host's following tau. Asserted: the module's answer
is meq::Run::applyResponse()'s to the bit, against ContentResponse's probe run
in a child process on the same inputs; the answer's shape and what a
direction may name; the refusals, a transpose and a phi varying along the
lines; and one direction, the electron temperature's, against Richardson's
extrapolation of differenced resolves, to MEQ's accuracy target. In this
process, which imports meq first (meq/__init__.py).
"""

import os
import subprocess

import meq

import numpy
import pytest

from harness import fresh

PROBE = os.environ["MEQ_RESPONSE_PROBE"]

# MEQ's accuracy target, [accuracy] Target's default (src/meq/Accuracy.hpp).
TARGET = meq.DEFAULT_ACCURACY_TARGET


def parse(path):
    """The probe's dump: the session's inputs, the directions, the answers."""
    out = {"tables": {}, "content": {}, "temperature": {}, "directions": [], "results": {}}
    lines = open(path).read().split("\n")
    i = 0

    def numbers(count, width):
        nonlocal i
        rows = [[float.fromhex(t) for t in lines[i + k].split()] for k in range(count)]
        i += count
        return numpy.array(rows).reshape(count, width)

    def band(count):
        rows = numbers(count, 3)
        return meq.BandTable(list(rows[:, 0]), rows[:, 1], rows[:, 2])

    while i < len(lines):
        words = lines[i].split()
        i += 1
        if not words:
            continue
        kind = words[0]
        if kind == "config":
            out["config"] = words[1]
        elif kind == "table":
            rows = numbers(int(words[3]), 3)
            out["tables"][words[1]] = meq.Table(rows[:, 0], rows[:, 1], rows[:, 2], abscissa=words[2])
        elif kind in ("content", "temperature"):
            out[kind][words[1]] = band(int(words[2]))
        elif kind == "rotation":
            out["rotation"] = band(int(words[2]))
        elif kind == "direction":
            out["directions"].append({})
        elif kind == "dcontent":
            out["directions"][-1].setdefault("contents", {})[words[1]] = band(int(words[2]))
        elif kind == "dband":
            out["directions"][-1].setdefault("bands", {})[words[1]] = band(int(words[2]))
        elif kind == "dpotential":
            out["directions"][-1]["potential"] = ([0.0], band(int(words[2])))
        elif kind == "dtable":
            count = int(words[2])
            out["directions"][-1].setdefault("tables", {})[words[1]] = list(numbers(count, 1)[:, 0])
        elif kind == "result":
            count = int(words[3])
            out["results"][(int(words[1]), words[2])] = numbers(count, 1)[:, 0]
    return out


def species_input(dump, temperature=None):
    """resolve()'s species: each Maxwellian by its content, as the probe's."""
    temperature = temperature or dump["temperature"]
    return {name: {"maxwellians": [{"content": dump["content"][name],
                                    "temperature": temperature[name],
                                    "rotation": dump["rotation"]}]}
            for name in dump["content"]}


@pytest.fixture(scope="module")
def probed():
    """The probe run in its own directory, and the module's session on the
    configuration, tables and contents it wrote, beside its mesh."""
    here = fresh("response")
    dump = here / "response.txt"
    done = subprocess.run([PROBE, "--run_test=theProbeForPython"], cwd=here, capture_output=True, text=True,
                          env=dict(os.environ, MEQ_RESPONSE_DUMP=str(dump)))
    (here / "probe.txt").write_text(done.stdout + done.stderr)
    assert done.returncode == 0, f"the probe failed; see {here / 'probe.txt'}"
    inputs = parse(dump)
    old = os.getcwd()
    os.chdir(here)
    try:
        session = meq.Session(str(here / inputs["config"]), mesh_ready=True, profiles=inputs["tables"])
        session.resolve(species=species_input(inputs))
        yield session, inputs
    finally:
        os.chdir(old)


def flat(answer):
    """The module's answer laid out as the probe writes it."""
    lines = len(answer["R_mid"])
    out = {name: answer[key] for name, key in
           (("psi", "psi"), ("dpsi_dx", "dpsi_dx"), ("R_mid", "R_mid"), ("dR_mid_dx", "dR_mid_dx"),
            ("B_mid", "B_mid"), ("Vprime", "Vprime"), ("L_par_lower", "L_par_lower"),
            ("L_par_upper", "L_par_upper"), ("state", "state"))}
    out["R_throat"] = numpy.column_stack([answer["R_throat_lower"], answer["R_throat_upper"]]).reshape(2 * lines)
    out["B_throat"] = numpy.column_stack([answer["B_throat_lower"], answer["B_throat_upper"]]).reshape(2 * lines)
    for name in ("R_j", "Z_j", "B_j"):
        out[name] = answer[name].reshape(-1)
    out["labels"] = numpy.concatenate([[answer["psi_inner"], answer["psi_boundary"]],
                                       answer["midplane_gauge_crossings"]])
    return out


def test_the_response_is_the_cpp_call_to_the_bit(probed):
    """Every number of every direction's answer is meq::Run::applyResponse()'s,
    bit for bit, the C++ call run in its own process on the same inputs."""
    session, inputs = probed
    answers = session.apply_response(inputs["directions"])
    assert len(answers) == len(inputs["directions"])
    for d, answer in enumerate(answers):
        mine = flat(answer)
        for (index, name), theirs in inputs["results"].items():
            if index != d:
                continue
            assert numpy.array_equal(mine[name], theirs), f"direction {d}, {name}"


def test_its_shape_and_what_a_direction_names(probed):
    """One dict gives one answer and a list a list; per-line slots are
    (lines,), the node slots (lines, s), as Snapshot.lines() lays them out;
    response_inputs names the contents, the band slots and the tables."""
    session, inputs = probed
    named = session.response_inputs
    assert set(named["contents"]) == set(inputs["content"])
    assert "species.electron.Temperature" in named["bands"] and "Omega" in named["bands"]
    assert named["tables"]["species.deuterium.Temperature"] > 0
    assert list(named["potential_s"]) == [0.0]
    lines = session.snapshot().lines()
    one = session.apply_response(inputs["directions"][1])
    assert isinstance(one, dict)
    assert one["R_mid"].shape == lines["R_midplane"].shape
    assert one["B_j"].shape == lines["B"].shape
    assert one["state"].shape == session.snapshot().state.shape
    assert len(session.apply_response(inputs["directions"][:2])) == 2


def test_what_it_refuses(probed):
    """The transpose, deferred; a phi varying along the lines; a part no
    direction has. The session is left as it was."""
    session, inputs = probed
    held = session.snapshot().state.copy()
    with pytest.raises(NotImplementedError):
        session.apply_response(inputs["directions"][0], transpose=True)
    x = list(inputs["rotation"].x)
    shape = numpy.array([1.0, 1.1, 1.3])
    level = 40.0 * (1.0 + numpy.asarray(x) ** 2)
    varying = meq.BandTable(x, numpy.outer(level, shape), numpy.outer(80.0 * numpy.asarray(x), shape))
    with pytest.raises(meq.ConfigError):
        session.apply_response({"potential": ([-1.0, 0.0, 1.0], varying)})
    with pytest.raises(meq.ConfigError):
        session.apply_response({"densities": {}})
    assert numpy.array_equal(session.snapshot().state, held)


def test_the_electron_temperature_against_the_resolves(probed):
    """G' dT_e against Richardson's extrapolation of central differences of
    four converged resolves warm from the base, at T_e + e dT_e: every slot
    Snapshot.lines() serves and the labels, to MEQ's accuracy target of each
    slot's own scale."""
    session, inputs = probed
    base = session.snapshot()
    direction = inputs["directions"][1]
    (slot, d), = direction["bands"].items()
    assert slot == "species.electron.Temperature"
    exact = session.apply_response(direction)
    eps = 2.0e-3
    t = inputs["temperature"]["electron"]
    served = []
    for e in (2.0 * eps, -2.0 * eps, eps, -eps):
        moved = dict(inputs["temperature"])
        moved["electron"] = meq.BandTable(list(t.x), numpy.asarray(t.value) + e * numpy.asarray(d.value),
                                          numpy.asarray(t.derivative) + e * numpy.asarray(d.derivative))
        session.resolve(species=species_input(inputs, moved), warm=base)
        s = session.snapshot()
        lines = s.lines()
        served.append({"R_mid": lines["R_midplane"], "B_mid": lines["B_midplane"], "Vprime": lines["V_prime"],
                       "L_par_lower": lines["L_parallel_lower"], "L_par_upper": lines["L_parallel_upper"],
                       "R_j": lines["R"], "Z_j": lines["Z"], "B_j": lines["B"],
                       "labels": numpy.array([s.psi_inner, s.psi_boundary])})
    session.resolve(species=species_input(inputs), warm=base)
    exact["labels"] = numpy.array([exact["psi_inner"], exact["psi_boundary"]])
    for name in served[0]:
        a2, b2, a1, b1 = (numpy.asarray(served[k][name]) for k in range(4))
        richardson = (4.0 * (a1 - b1) / (2.0 * eps) - (a2 - b2) / (4.0 * eps)) / 3.0
        scale = numpy.max(numpy.abs(exact[name]))
        miss = numpy.max(numpy.abs(richardson - exact[name]))
        # ContentResponse's round-off guard: a served slot's last bits over
        # the difference's step, where a slot barely moves (M-595).
        guard = 16.0 * numpy.finfo(float).eps * max(numpy.max(numpy.abs(served[k][name])) for k in range(4)) / eps
        print(f"  G' dT_e {name}: {miss / scale:.3e} of its scale {scale:.3e}, round-off guard {guard:.3e}")
        assert miss <= TARGET * scale + guard, name
