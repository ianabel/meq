"""PythonBandEdge: MEQ's band-edge extension through the module (PY-6).

PYTHON-PLAN.md, PY-6, *The edge*: a box mirror's profiles handed over on the
band psi_N in [alpha, 1 - alpha] alone, as meq.BandTable, which the run extends
to the labels by MEQ's map -- linear for a density and omega, the knee for a
temperature; meq.BandExtension is that map as an operator. Asserted here:

  * the operator through the module: its derivative against a central
    difference, its transpose by the dot-product test against the derivative,
    and the run's own extension of a BandTable equal, to the bit, to the same
    map's meq.Table handed in instead;
  * the edge ratios on every rotating box solve, and the warning either side
    of its threshold;
  * the refusals: a band table off a box, a band that does not span
    [alpha, 1 - alpha], and f_s and phi, whose slots the map has and no
    source reads yet.

The operator's closed forms and its sign checks are BandEdgeTests' (C++); the
alpha sweep on GF1 is BandEdgeSweep's. Solves run in a child process that
imports meq alone, as harness.run_module() says why.
"""

import tomllib

# meq FIRST (meq/__init__.py).
import meq

import numpy
import pytest

from harness import EXAMPLES, FIXTURES, REPRODUCIBLE_ARG, compare, fresh, run_binary, run_module

MIRROR = FIXTURES / "mirror-rotating.toml"
# The fixture's tables are uniform in Psi at 1/2048, so alpha = 102/2048 is a
# knot and so is 1 - alpha: the band is the file's own knots.
STEP = 2048
ALPHA = 102 / STEP


def read_table(path):
    """A profile file's knots: `Psi f f'` a line, '#' comments."""
    rows = [line.split()[:3] for line in open(path)
            if line.strip() and not line.startswith("#")]
    return numpy.array([[float(t) for t in r] for r in rows])


def band_from_file(path, alpha=ALPHA):
    """The file's knots on psi_N in [alpha, 1 - alpha], psi_N = 1 - Psi."""
    k = read_table(path)
    m = round(alpha * STEP)
    rows = k[m:STEP - m + 1][::-1]
    x = 1.0 - rows[:, 0]
    x[0], x[-1] = alpha, 1.0 - alpha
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


# ---- a float from a dict ----------------------------------------------------------

def test_a_dicts_floats_reach_the_run_to_the_bit(where_mesh):
    """from_dict() writes the document as text: a float reaches the run with
    every digit, here alpha at a value six significant figures cannot hold,
    as the .nc's band_edge reads it back."""
    here = where_mesh("band/digits")
    cfg = tomllib.loads(MIRROR.read_text())
    alpha = 0.07123456789012345
    cfg["output"]["MirrorBandEdge"] = alpha
    eq = meq.Equilibrium.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True)
    eq.solve()
    assert eq.attributes()["band_edge"] == alpha


# ---- the operator ---------------------------------------------------------------

def random_band(rng, alpha, n=17):
    x = alpha + (1 - 2 * alpha) * 0.5 * (1 - numpy.cos(numpy.pi * numpy.arange(n) / (n - 1)))
    x[-1] = 1 - alpha
    return meq.BandTable(list(x), rng.normal(size=n), rng.normal(size=n))


def dot(a, b):
    return float(numpy.dot(a.value, b.value) + numpy.dot(a.derivative, b.derivative))


@pytest.mark.parametrize("kind", ["vanishing", "held", "held-sign-free"])
@pytest.mark.parametrize("smoothness", [1, 2])
def test_the_derivative_is_the_maps_and_its_transpose_is_its_adjoint(kind, smoothness):
    """Through the module: derivative() against a central difference of
    apply() -- to round-off where the map is linear, and falling as h^2 to
    round-off for the knee, a temperature's, whose band edges are positive
    and steep here -- and transpose() by the dot-product test against
    derivative()."""
    rng = numpy.random.default_rng(17)
    e = meq.BandExtension(0.08, kind.removesuffix("-sign-free"), order=2, smoothness=smoothness,
                          sign_free=kind.endswith("sign-free"))
    assert e.bounded == (kind == "held")
    u, du = random_band(rng, 0.08), random_band(rng, 0.08)
    if e.bounded:
        u = meq.BandTable(u.x, numpy.abs(u.value) + 0.5, u.derivative * 40.0)
    eps = numpy.finfo(float).eps

    def gap(h):
        plus = meq.BandTable(u.x, u.value + h * du.value, u.derivative + h * du.derivative)
        minus = meq.BandTable(u.x, u.value - h * du.value, u.derivative - h * du.derivative)
        fp, fm, d = e.apply(plus), e.apply(minus), e.derivative(u, du)
        if not (numpy.array_equal(fp.x, d.x) and numpy.array_equal(fm.x, d.x)):
            return None  # the knee's layout switched inside the step
        return max(numpy.max(numpy.abs((fp.value - fm.value) / (2 * h) - d.value)),
                   numpy.max(numpy.abs((fp.derivative - fm.derivative) / (2 * h) - d.derivative)))

    image, d = e.apply(u), e.derivative(u, du)
    scale = numpy.max(numpy.abs(numpy.concatenate([image.value, image.derivative])))
    if e.bounded:
        # The knee's layout is piecewise constant in the data: shrink the step
        # until it holds across both differences, as BandEdgeTests does.
        h, pair = 1e-3, None
        for _ in range(12):
            coarse, fine = gap(h), gap(h / 10)
            if coarse is not None and fine is not None:
                pair = (coarse, fine)
                break
            h /= 4
        assert pair is not None, "the layout moved at every step down to h = %g" % h
        coarse, fine = pair
        assert fine <= max(coarse / 50, 64 * eps * scale / (h / 10)), (h, coarse, fine)
    else:
        assert gap(1e-3) <= 16 * eps * scale / 1e-3
    assert d.x[0] == 0.0 and d.x[-1] == 1.0
    w = meq.BandTable(image.x, rng.normal(size=image.width * len(image.x)),
                      rng.normal(size=image.width * len(image.x)))
    left, right = dot(w, d), dot(e.transpose(u, w), du)
    size = numpy.sqrt(dot(w, w) * dot(d, d)) + numpy.sqrt(dot(e.transpose(u, w), e.transpose(u, w)) * dot(du, du))
    assert abs(left - right) <= 64 * eps * size, (left, right)


def test_the_operator_refuses_what_its_parameters_cannot_be():
    with pytest.raises(ValueError, match="alpha"):
        meq.BandExtension(0.5, "held", order=2)
    with pytest.raises(ValueError, match="smoothness"):
        meq.BandExtension(0.1, "held", order=2, smoothness=0)
    with pytest.raises(ValueError, match="kind"):
        meq.BandExtension(0.1, "density", order=2)
    assert meq.BandExtension.kind_of_slot("species.D.Density") == "vanishing"
    assert meq.BandExtension.kind_of_slot("Omega") == "held"
    assert meq.BandExtension.sign_free("Omega") and not meq.BandExtension.sign_free("species.D.Temperature")
    with pytest.raises(ValueError, match="knee"):
        meq.BandExtension(0.1, "held", order=2, knee=1.0)
    assert meq.BandExtension.for_slot("species.D.Temperature", 0.1, order=2).bounded
    assert not meq.BandExtension.for_slot("Omega", 0.1, order=2).bounded


# ---- through the run -------------------------------------------------------------

def run_mirror(here, profiles_expr, source_keys="", alpha=ALPHA):
    """mirror-rotating in `here` from a dict, the profiles an expression of
    the child's, and its report; in PARDISO's reproducible mode, since arms
    are compared to the bit (harness.REPRODUCIBLE)."""
    preamble = ("import tomllib\n"
                f"from test_band_edge import band_from_file, read_table\n"
                f"cfg = tomllib.loads(open({str(MIRROR)!r}).read())\n"
                f"cfg['output']['MirrorBandEdge'] = {alpha!r}\n"
                f"cfg['source'].update(dict({source_keys}))\n")
    run_module(here, f"meq.Equilibrium.from_dict(cfg, base_dir={str(FIXTURES)!r}, mesh_ready=True, "
                     f"profiles={profiles_expr}, {REPRODUCIBLE_ARG})", preamble)
    return (here / "report.txt").read_text()


def test_a_band_table_is_the_same_maps_table(where_mesh):
    """Every slot as a meq.BandTable, and the same slots as the meq.Table
    meq.BandExtension makes of it at the run's parameters (alpha, j = k = 2,
    C^1, the intervals derived): the two .nc files are one, to the bit, but
    for the attributes that name how the profiles came."""
    _, files = mirror_slots()
    bands = "{" + ", ".join(f"{s!r}: band_from_file({str(p)!r})" for s, p in files.items()) + "}"
    tables = ("{" + ", ".join(
        f"{s!r}: meq.BandExtension.for_slot({s!r}, {ALPHA!r}, order=2)"
        f".table(band_from_file({str(p)!r}), meq.BandExtension.sign_free({s!r}))" for s, p in files.items()) + "}")
    a, b = where_mesh("band/as-band"), where_mesh("band/as-table")
    report = run_mirror(a, bands)
    assert "band tables extended from psi_N in" in report
    run_mirror(b, tables)
    found = compare(a, b, "mirror-rotating", skip={"band_tables", "profile_tables", "input_fingerprint"})
    assert not found, "; ".join(found[:12])


def test_every_rotating_box_reports_its_edge_ratios_and_warns_above_the_threshold(where_mesh):
    """The fixture's own profiles, from its files: the edge ratios in the .nc
    and the report, each in [0, 1]; the warning set and cleared by
    BandEdgeWarningRatio either side of the largest of them."""
    here = where_mesh("band/ratios")
    report = run_mirror(here, "{}")
    assert "band edges psi_N =" in report
    import netCDF4
    with netCDF4.Dataset(next(here.rglob("mirror-rotating.nc"))) as nc:
        attrs = {k: nc.getncattr(k) for k in nc.ncattrs()}
    assert attrs["band_edge"] == ALPHA
    ratios = [v for k, v in attrs.items() if k.startswith("band_edge_") and k.endswith(
        ("_inner", "_outer", "_electron", "_deuterium"))]
    assert len(ratios) == 6, attrs
    assert all(0.0 <= r <= 1.0 for r in ratios)
    largest = max(ratios)
    assert largest > 0.0
    below = run_mirror(where_mesh("band/warned"), "{}", f"BandEdgeWarningRatio={float(0.5 * largest)!r}")
    above = run_mirror(where_mesh("band/quiet"), "{}", f"BandEdgeWarningRatio={float(2.0 * largest)!r}")
    assert "MEQ: warning: at the band edges" in below
    assert "MEQ: warning: at the band edges" not in above


def test_a_band_is_refused_where_it_cannot_be_meant(where_mesh):
    """Off a box (the tokamak rotating-normalised); a band that does not run
    from alpha to 1 - alpha; f_s and phi. Each a ConfigError. set_profile()
    with a meq.Table replaces a band table in the same slot."""
    rng = numpy.random.default_rng(3)
    band = random_band(rng, 0.05)
    with pytest.raises(meq.ConfigError):
        eq = meq.Equilibrium(str(EXAMPLES / "rotating-normalised.toml"),
                             profiles={"species.D.Temperature": band})
    _, files = mirror_slots()
    here = where_mesh("band/refused")
    cfg = tomllib.loads(MIRROR.read_text())
    cfg["output"]["MirrorBandEdge"] = ALPHA
    slot = "species.electron.Temperature"
    good = band_from_file(files[slot])
    as_table = meq.Table(good.x, list(good.value), list(good.derivative), abscissa="psi_n")
    eq = meq.Equilibrium.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True,
                                   profiles={slot: good})
    eq.set_profile(slot, as_table)  # replaces the band table: one map holds the slot
    with pytest.raises(meq.ConfigError):
        meq.Equilibrium.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True,
                                  profiles={slot: band_from_file(files[slot], alpha=0.1)})
    # f_s has the map's slot and no source's yet; no potential has a slot.
    for unread in ("species.electron.Distribution", "Potential"):
        with pytest.raises(meq.ConfigError):
            meq.Equilibrium.from_dict(cfg, base_dir=str(FIXTURES), mesh_ready=True,
                                      profiles={unread: good})


@pytest.fixture
def where_mesh(monkeypatch, mirror_mesh):
    """A fresh directory of the test's own, with the mirror's mesh in it."""
    def into(name):
        path = fresh(name)
        with_mesh(mirror_mesh, path)
        monkeypatch.chdir(path)
        return path
    return into
