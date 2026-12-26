"""PythonBandTable: a mirror's band tables through the module (PY-6, MB-0).

MIRROR-BAND-PLAN.md MB-0: a box mirror's profiles handed over as
meq.BandTable on the band, which is the whole plasma, psi_N in [0, 1] from the
electrode's label to the limiter's. Nothing is extended to the labels: the
source reads the table as it is, and F jumps at a label wherever the table is
not zero there. Asserted here:

  * a meq.BandTable and the meq.Table of the same knots solve to the same
    .nc, to the bit, but for the attributes that name how the profiles came:
    the source reads a band table nowhere a table on [0, 1] is not read;
  * the refusals: a band table off a box, a band that does not span [0, 1],
    a density or a temperature whose cubic reaches zero on the band, f_s and
    phi, which no source reads, and the retired MirrorBandEdge.

The closed forms are BandTableTests' (C++). Solves run in a child process that
imports meq alone, as harness.run_module() says why.
"""

import tomllib

# meq FIRST (meq/__init__.py).
import meq

import numpy
import pytest

from harness import EXAMPLES, FIXTURES, REPRODUCIBLE_ARG, compare, fresh, run_binary, run_module

MIRROR = FIXTURES / "mirror-rotating.toml"


def read_table(path):
    """A profile file's knots: `Psi f f'` a line, '#' comments."""
    rows = [line.split()[:3] for line in open(path)
            if line.strip() and not line.startswith("#")]
    return numpy.array([[float(t) for t in r] for r in rows])


def band_from_file(path):
    """The file's knots on the whole band, psi_N = 1 - Psi in [0, 1]."""
    rows = read_table(path)[::-1]
    x = 1.0 - rows[:, 0]
    x[0], x[-1] = 0.0, 1.0
    return meq.BandTable(list(x), rows[:, 1], -rows[:, 2])


def mirror_slots():
    """mirror-rotating's slots and the files its configuration names."""
    cfg = tomllib.loads(MIRROR.read_text())
    src = cfg["source"]
    out = {"Omega": FIXTURES / src["OmegaFile"]}
    for sp in src["species"]:
        out[f"species.{sp['Name']}.Temperature"] = FIXTURES / sp["TemperatureFile"]
        if "DensityFile" in sp:
            out[f"species.{sp['Name']}.Density"] = FIXTURES / sp["DensityFile"]
    return cfg, out


@pytest.fixture(scope="module")
def mirror_mesh():
    """mirror-rotating's mesh, made once by meq-run."""
    made = fresh("band/mesh")
    assert run_binary(MIRROR, made, wrapper=True) == 0
    return made


def with_mesh(made, here):
    for one in made.iterdir():
        if one.suffix in (".msh", ".meq-mesh"):
            (here / one.name).write_bytes(one.read_bytes())


def run_mirror(here, profiles_expr):
    """mirror-rotating in `here` from a dict, the profiles an expression of
    the child's, and its report; in PARDISO's reproducible mode, since arms
    are compared to the bit (harness.REPRODUCIBLE)."""
    preamble = ("import tomllib\n"
                f"from test_band_table import band_from_file, read_table\n"
                f"cfg = tomllib.loads(open({str(MIRROR)!r}).read())\n")
    run_module(here, f"meq.Equilibrium.from_dict(cfg, base_dir={str(FIXTURES)!r}, mesh_ready=True, "
                     f"profiles={profiles_expr}, {REPRODUCIBLE_ARG})", preamble)
    return (here / "report.txt").read_text()


def test_a_band_table_is_its_tables_twin(where_mesh):
    """Every slot as a meq.BandTable, and the same knots as a meq.Table in
    psi_n: the two .nc files are one, to the bit, but for the attributes that
    name how the profiles came. A band table differs from the table only off
    the band, where the source never reads it."""
    _, files = mirror_slots()
    bands = "{" + ", ".join(f"{s!r}: band_from_file({str(p)!r})" for s, p in files.items()) + "}"
    tables = ("{" + ", ".join(
        f"{s!r}: (lambda b: meq.Table(b.x, list(b.value), list(b.derivative), abscissa='psi_n'))"
        f"(band_from_file({str(p)!r}))" for s, p in files.items()) + "}")
    a, b = where_mesh("band/as-band"), where_mesh("band/as-table")
    report = run_mirror(a, bands)
    assert "band tables on psi_N in [ 0, 1 ], label to label" in report
    run_mirror(b, tables)
    found = compare(a, b, "mirror-rotating", skip={"band_tables", "profile_tables", "input_fingerprint"})
    assert not found, "; ".join(found[:12])


def refused_by_name(capfd, text, make):
    """make() raises a ConfigError, and `text` is in its message or in the
    reason the run printed on stderr."""
    capfd.readouterr()
    with pytest.raises(meq.ConfigError) as caught:
        make()
    printed = capfd.readouterr().err
    assert text in str(caught.value) or text in printed, f"{text!r} in neither {str(caught.value)!r} nor {printed!r}"


def test_a_band_is_refused_where_it_cannot_be_meant(where_mesh, capfd):
    """Off a box (the tokamak rotating-normalised); a band that does not run
    from 0 to 1; a density whose cubic dips to zero; f_s and phi; and
    MirrorBandEdge. Each a ConfigError, each by name. set_profile() with a
    meq.Table replaces a band table in the same slot."""
    _, files = mirror_slots()
    slot = "species.electron.Temperature"
    good = band_from_file(files[slot])
    with pytest.raises(meq.ConfigError):
        meq.Equilibrium(str(EXAMPLES / "rotating-normalised.toml"), profiles={"species.D.Temperature": good})
    where_mesh("band/refused")
    cfg = tomllib.loads(MIRROR.read_text())
    as_table = meq.Table(good.x, list(good.value), list(good.derivative), abscissa="psi_n")
    eq = meq.Equilibrium.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True, profiles={slot: good})
    eq.set_profile(slot, as_table)  # replaces the band table: one map holds the slot
    # An alpha band, [0.08, 0.92]: not the whole plasma.
    x = numpy.asarray(good.x)
    inside = (x >= 0.08) & (x <= 0.92)
    alpha = meq.BandTable(list(x[inside]), numpy.asarray(good.value)[inside],
                          numpy.asarray(good.derivative)[inside])
    refused_by_name(capfd, "whole plasma", lambda: meq.Equilibrium.from_dict(
        cfg, base_dir=str(FIXTURES), mesh_ready=True, profiles={slot: alpha}))
    # A density positive at every knot whose cubic dips below zero between two.
    dip = meq.BandTable([0.0, 0.5, 1.0], [1.0e18, 2.0e17, 1.0e18], [0.0, -5.0e18, 0.0])
    refused_by_name(capfd, "psi_N", lambda: meq.Equilibrium.from_dict(
        cfg, base_dir=str(FIXTURES), mesh_ready=True, profiles={"species.electron.Density": dip}))
    # Neither f_s nor a potential is a table: a held plasma's are resolve()'s.
    for unread in ("species.electron.Distribution", "Potential"):
        with pytest.raises(meq.ConfigError):
            meq.Equilibrium.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True, profiles={unread: good})
    retired = tomllib.loads(MIRROR.read_text())
    retired["output"]["MirrorBandEdge"] = 0.08
    refused_by_name(capfd, "MirrorBandEdge", lambda: meq.Equilibrium.from_dict(
        retired, base_dir=str(FIXTURES), mesh_ready=True))


@pytest.fixture
def where_mesh(monkeypatch, mirror_mesh):
    """A fresh directory of the test's own, with the mirror's mesh in it."""
    def into(name):
        path = fresh(name)
        with_mesh(mirror_mesh, path)
        monkeypatch.chdir(path)
        return path
    return into
