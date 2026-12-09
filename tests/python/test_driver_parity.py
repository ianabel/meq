"""PythonDriverParity: the meq Python module is the run `meq` runs.

PY-1's acceptance (PYTHON-PLAN.md). Each case runs one configuration twice,
once through the installed-alike `meq` binary of this build and once through
`meq.Equilibrium` in this process, each in a directory of its own, and requires
the two .nc files to agree in every variable and every attribute but the
version stamp, bit for bit. Then what only the module has: from_dict(), the
exceptions in place of exit codes, and the phase order.

Run by ctest with PYTHONPATH at this build's package and MEQ_DRIVER_PATH,
MEQ_RUN_PATH and MEQ_SOURCE_DIR in the environment.
"""

import os
import pathlib
import shutil
import subprocess
import sys
import tomllib

# meq FIRST, before numpy and netCDF4, as its docstring asks: numpy brings
# another OpenMP runtime, and meq imported after it is refused --
# test_meq_refuses_a_process_holding_another_openmp says so.
import meq

import netCDF4
import pytest

from harness import (DRIVER, EXAMPLES, FIXTURES, REPRODUCIBLE, REPRODUCIBLE_ARG, SOURCE, compare, fresh,
                     run_binary, run_module)

# ---- the binary and the module, file for file ----------------------------------

FILE_CASES = [
    # name, generated mesh
    ("soloviev-nstx", False),        # fixed boundary, linear
    ("mhd-rectangle", False),        # profile tables, Newton
    ("limited-tokamak", False),      # free boundary: coils, limiter, exterior, a .gf guess
    ("mirror-rotating", True),       # a [mesh.generate] mirror, species, the box
]


@pytest.mark.parametrize("name,generated", FILE_CASES, ids=[c[0] for c in FILE_CASES])
def test_the_module_writes_what_meq_writes(name, generated):
    # The mirror at the suite's resolution (tests/data), the shipped problem.
    toml = (FIXTURES if name.startswith("mirror-") else EXAMPLES) / f"{name}.toml"
    binary_dir = fresh(f"{name}/meq")
    module_dir = fresh(f"{name}/module")

    # Both in PARDISO's reproducible mode: threaded, its bits move from run to
    # run, and the two files are compared to the bit (harness.REPRODUCIBLE).
    assert run_binary(toml, binary_dir, wrapper=generated, reproducible=True) == 0, \
        f"meq did not solve {name}; its report is {binary_dir / 'report.txt'}"

    if generated:
        # THE MESH IS A BUILD PRODUCT meq-run MADE, and the module, like meq,
        # cannot make one: it is handed the same file and told it is ready.
        for made in binary_dir.iterdir():
            if made.suffix in (".msh", ".meq-mesh"):
                shutil.copy2(made, module_dir / made.name)

    met = run_module(module_dir, f"meq.Equilibrium({str(toml)!r}, mesh_ready={generated}, {REPRODUCIBLE_ARG})")
    assert met is True
    compare(binary_dir, module_dir, name)


# ---- what only the module has --------------------------------------------------

def test_a_dict_is_the_file_it_was_read_from():
    """from_dict() on the file's own tables, with base_dir its directory, is
    the file -- except input_toml, which is the dict written out as TOML
    rather than the file's text, and the path the file was given by."""
    toml = EXAMPLES / "mhd-rectangle.toml"
    binary_dir = fresh("from_dict/meq")
    module_dir = fresh("from_dict/module")
    assert run_binary(toml, binary_dir, reproducible=True) == 0

    tables = tomllib.loads(toml.read_text())
    run_module(module_dir,
               f"meq.Equilibrium.from_dict(__import__('tomllib').loads(open({str(toml)!r}).read()), "
               f"base_dir={str(EXAMPLES)!r}, name={str(toml)!r}, {REPRODUCIBLE_ARG})")
    compare(binary_dir, module_dir, "mhd-rectangle", skip={"input_toml"})

    with netCDF4.Dataset(module_dir / "mhd-rectangle.nc") as written:
        assert tomllib.loads(written.getncattr("input_toml")) == tables, \
            "the .nc's input_toml does not read back as the dict that was run"


def test_a_relative_table_without_its_directory_is_refused():
    """With no base_dir a dict's relative paths are the working directory's,
    where mhd-rectangle's profile tables are not: refused as the binary
    refuses a file whose tables are missing."""
    tables = tomllib.loads((EXAMPLES / "mhd-rectangle.toml").read_text())
    where = fresh("relative")
    previous = os.getcwd()
    os.chdir(where)
    try:
        with pytest.raises(meq.ConfigError):
            meq.Equilibrium.from_dict(tables)
    finally:
        os.chdir(previous)


def test_a_refused_configuration_raises_config_error():
    tables = tomllib.loads((EXAMPLES / "soloviev-nstx.toml").read_text())
    tables["solver"]["NoSuchKey"] = 1
    toml = fresh("refused/meq") / "refused.toml"
    toml.write_text((EXAMPLES / "soloviev-nstx.toml").read_text()
                    .replace("[solver]\n", "[solver]\nNoSuchKey = 1\n"))
    assert run_binary(toml, toml.parent) == 1
    with pytest.raises(meq.ConfigError):
        meq.Equilibrium.from_dict(tables)
    assert issubclass(meq.ConfigError, meq.Error)


@pytest.mark.parametrize("cap", [1, 2])
def test_a_solve_that_does_not_converge_raises_solve_error(cap):
    """mhd-rectangle capped at `cap` Newton steps and held to a tolerance no
    solve reaches, so the retry ladder cannot rescue it either: meq exits 2,
    and the module raises meq.SolveError, refuses to write, and writes
    nothing. A cap of one is the case that took SIGSEGV: KINSOL clamps the
    Picard fallback's Anderson depth to zero there, and SUNDIALS 7.9.0 then
    dereferences workspace it never allocated, so solveByPicard() runs plain
    damped Picard instead."""
    text = (EXAMPLES / "mhd-rectangle.toml").read_text()
    for old, new in (("NewtonMaxIterations = 20\n", f"NewtonMaxIterations = {cap}\n"),
                     ("NewtonRelativeTolerance = 1.0e-10\n", "NewtonRelativeTolerance = 1.0e-30\n"),
                     ("NewtonAbsoluteTolerance = 1.0e-14\n", "NewtonAbsoluteTolerance = 1.0e-30\n")):
        assert old in text, f"mhd-rectangle.toml no longer says {old.strip()}"
        text = text.replace(old, new)

    # The capped file beside copies of its two tables, so both arms read
    # them from their own directory.
    binary_dir = fresh(f"unconverged-{cap}/meq")
    for table in ("mhd-pprime.dat", "mhd-ggprime.dat"):
        shutil.copy2(EXAMPLES / table, binary_dir / table)
    capped = binary_dir / "capped.toml"
    capped.write_text(text)
    assert run_binary(capped, binary_dir) == 2
    assert not list(binary_dir.glob("*.nc")), "meq wrote output from a failed solve"

    module_dir = fresh(f"unconverged-{cap}/module")
    previous = os.getcwd()
    os.chdir(module_dir)
    try:
        eq = meq.Equilibrium.from_dict(tomllib.loads(text), base_dir=str(binary_dir))
        with pytest.raises(meq.SolveError):
            eq.solve()
        with pytest.raises(RuntimeError, match="earlier phase"):
            eq.write()
    finally:
        os.chdir(previous)
    assert not list(module_dir.glob("*.nc")), "the module wrote output from a failed solve"


def anisotropic_mirror(where, **keys):
    """tests/data/mirror-rotating.toml in `where`, its tables named absolutely,
    with [source.anisotropy] posing AN-4's Delta = delta0 (4 Psi (1 - Psi))^3
    (1 - (z/z_cut)^2)^3 at delta0 = -0.3, z_cut = 1.2 as two tables beside it,
    and `keys` added to the table. Its path."""
    import numpy
    psi = numpy.linspace(0.0, 1.0, 257)
    g = 4.0 * psi * (1.0 - psi)
    numpy.savetxt(where / "f.dat", numpy.column_stack([psi, g**3, 12.0 * g**2 * (1.0 - 2.0 * psi)]),
                  fmt="%.17g")
    z_cut = 1.2
    z = numpy.linspace(-z_cut, z_cut, 241)
    h = 1.0 - (z / z_cut) ** 2
    numpy.savetxt(where / "h.dat", numpy.column_stack([z, h**3, -6.0 * h**2 * z / z_cut**2]),
                  fmt="%.17g")
    text = (FIXTURES / "mirror-rotating.toml").read_text().replace('"../../tools/', f'"{SOURCE}/tools/')
    text += ("\n[source.anisotropy]\nType = \"prescribed\"\nAmplitude = -0.3\n"
             f'FluxShapeFile = "{where / "f.dat"}"\nAxialShapeFile = "{where / "h.dat"}"\n')
    for key, value in keys.items():
        text += f"{key} = {value}\n"
    toml = where / "mirror-anisotropic.toml"
    toml.write_text(text)
    return toml


def test_an_anisotropic_mirror_from_a_dict_is_the_file():
    """[source.anisotropy] in a dict is the table in a file (ANISOTROPY-PLAN.md
    AN-6f): from_dict() on the file's tables writes what meq writes, bit for
    bit. The .nc carries Delta on the grid, at the closed form's peak where
    the grid samples it, and B with 1 - Delta divided out of the solved flux:
    at() at Delta's peak, -0.3, gives B = (1/R) grad psi to within a fiftieth
    of Delta, where q relabelled, (1 - Delta) B, is |Delta| off."""
    import numpy
    binary_dir = fresh("anisotropic/meq")
    module_dir = fresh("anisotropic/module")
    here_dir = fresh("anisotropic/here")
    toml = anisotropic_mirror(binary_dir)
    assert run_binary(toml, binary_dir, wrapper=True, reproducible=True) == 0, \
        f"meq did not solve the anisotropic mirror; its report is {binary_dir / 'report.txt'}"
    for made in binary_dir.iterdir():
        if made.suffix in (".msh", ".meq-mesh"):
            shutil.copy2(made, module_dir / made.name)
            shutil.copy2(made, here_dir / made.name)

    # The module in a process that imports meq and nothing else, as the
    # file-for-file cases run it.
    run_module(module_dir,
               f"meq.Equilibrium.from_dict(__import__('tomllib').loads(open({str(toml)!r}).read()), "
               f"base_dir={str(binary_dir)!r}, name={str(toml)!r}, mesh_ready=True, {REPRODUCIBLE_ARG})")
    compare(binary_dir, module_dir, "mirror-rotating", skip={"input_toml"})

    # at(), in this process: a field-level check, not a bit-level one.
    previous = os.getcwd()
    os.chdir(here_dir)
    try:
        eq = meq.Equilibrium.from_dict(tomllib.loads(toml.read_text()), base_dir=str(binary_dir),
                                       name=str(toml), mesh_ready=True)
        eq.solve()
        grid = eq.grid()
    finally:
        os.chdir(previous)

    with netCDF4.Dataset(binary_dir / "mirror-rotating.nc") as written:
        assert written.getncattr("anisotropy") == "prescribed"
        assert written.getncattr("anisotropy_amplitude") == -0.3
        delta = numpy.ma.filled(written.variables["delta"][...].astype(float), numpy.nan)
    finite = numpy.isfinite(delta)
    assert finite.any()
    # The peak, -0.3 at Psi = 1/2 and z = 0, sampled within a grid step.
    assert -0.3 - 1e-9 <= numpy.nanmin(delta) <= 0.9 * -0.3, numpy.nanmin(delta)
    assert numpy.nanmax(delta) <= 1e-9  # the sign: the tables are non-negative to their interpolation error

    # THE PEAK, Psi = 1/2 on z = 0, where grad Delta = 0: Psi from the
    # labels the .nc records, along z = 0 between the two label points.
    attributes = eq.attributes()
    inner, outer = attributes["psi_axis"], attributes["psi_boundary"]
    line = numpy.linspace(0.1, 0.35, 501)
    os.chdir(here_dir)
    try:
        along = eq.at(line, numpy.zeros_like(line))
    finally:
        os.chdir(previous)
    Psi = (along["psi"] - outer) / (inner - outer)
    assert numpy.all(numpy.diff(Psi) < 0), "Psi is not monotone between the labels"
    R0 = float(numpy.interp(0.5, Psi[::-1], line[::-1]))
    Z0 = 0.0
    h = 1e-5
    R = numpy.array([R0, R0 + h, R0 - h, R0, R0])
    Z = numpy.array([Z0, Z0, Z0, Z0 + h, Z0 - h])
    os.chdir(here_dir)
    try:
        found = eq.at(R, Z)
    finally:
        os.chdir(previous)
    assert list(found["inside"]) == [1] * 5
    psi = found["psi"]
    Psi0 = (psi[0] - outer) / (inner - outer)
    peak = -0.3 * (4.0 * Psi0 * (1.0 - Psi0)) ** 3
    dpsi_dR = (psi[1] - psi[2]) / (2 * h)
    dpsi_dZ = (psi[3] - psi[4]) / (2 * h)
    B = numpy.hypot(found["B_R"][0], found["B_Z"][0])
    gap_R = abs(-dpsi_dZ / R0 - found["B_R"][0]) / B
    gap_Z = abs(dpsi_dR / R0 - found["B_Z"][0]) / B
    print(f"\n  Delta {peak:.4f} at Psi = {Psi0:.4f}, ( {R0:.4f}, 0 ); B from psi's differences "
          f"{gap_R:.1e}, {gap_Z:.1e} of |B|; q relabelled would be {abs(peak):.2f} of |B| off")
    # Divided out, B is (1/R) grad psi* to the discretisation's error, which
    # under Delta is larger than the isotropic case's on this coarse mesh and
    # falls with it: B_Z at ( 0.25, 0 ), Psi = 0.52, 1.2e-03 of itself at
    # PlasmaSize 0.1, 1.1e-04 at 0.05 and 5.5e-06 at 0.025, and at
    # ( 0.2686, 0.0184 ), Psi = 0.45, 2.8e-02, 1.8e-04 and 3e-06. q
    # relabelled, ( 1 - Delta ) B, is |Delta| off.
    assert abs(peak) > 0.29
    assert gap_R < 0.02 * abs(peak)
    assert gap_Z < 0.02 * abs(peak)

    # THE ANSWER'S MIDPLANE CROSSING, R_0( Psi ), integrated from q with
    # 1 - Delta divided out (what the band-edge report and the .nc's midplane
    # densities read), against psi*'s own crossing on the same line: at
    # Psi = 1/2 the two agree to the discretisation, where the slope
    # integrated undivided would put it ( 1 - Delta ) times as far from the
    # inner label as it is.
    os.chdir(here_dir)
    try:
        crossing = eq.midplane_crossing()
    finally:
        os.chdir(previous)
    knots = numpy.asarray(crossing["Psi"])
    order = numpy.argsort(knots)
    integrated = float(numpy.interp(0.5, knots[order], numpy.asarray(crossing["R"])[order]))
    print(f"  R_0( 1/2 ): integrated from q {integrated:.6f}, psi*'s {R0:.6f}, "
          f"{abs(integrated - R0) / (R0 - 0.1):.1e} of the inner label's distance")
    assert abs(integrated - R0) < 0.02 * abs(peak) * (R0 - 0.1)


def test_an_anisotropic_run_refuses_what_reads_q_as_b():
    """Beside [source.anisotropy], meq refuses --device (no anisotropy has a
    device route) and --vtk (its B is q relabelled), each at configuration
    with exit 1; and meq-convert makes no VTK of the run's .nc, refusing
    --vtk by exit 1 and writing the GLVis files alone by default."""
    where = fresh("anisotropic-reads-q")
    toml = anisotropic_mirror(where)
    assert run_binary(toml, where, wrapper=True) == 0
    for extra, phrase in ((["--device", "cpu"], "is not solved under --device"),
                          (["--vtk"], "--vtk draws B")):
        done = subprocess.run([DRIVER, str(toml), "--mesh-ready"] + extra, cwd=where,
                              capture_output=True, text=True)
        assert done.returncode == 1, done.stdout + done.stderr
        assert "[source.anisotropy]" in done.stderr and phrase in done.stderr, done.stderr
    convert = str(pathlib.Path(DRIVER).parent / "meq-convert")
    done = subprocess.run([convert, "--vtk", "mirror-rotating.nc"], cwd=where, capture_output=True,
                          text=True)
    assert done.returncode == 1, done.stdout + done.stderr
    assert "anisotropic" in done.stderr
    done = subprocess.run([convert, "mirror-rotating.nc"], cwd=where, capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    assert (where / "mirror-rotating_grad_psi.gf").exists()
    assert not (where / "mirror-rotating").exists(), "meq-convert drew an anisotropic run's VTK"


@pytest.mark.parametrize("key", ["DpParDpsin", "FastFraction"])
def test_a_fast_species_meq_cannot_pose_is_refused(key, capfd):
    """geq's dp_par_dpsin and fast_fraction, under their MEQ names: zero is
    the prescribed Delta alone, and anything else is refused by name, by meq
    and the module alike (the module's reason on stderr, as meq's)."""
    where = fresh(f"anisotropic-refused/{key}")
    toml = anisotropic_mirror(where, **{key: 0.25})
    assert run_binary(toml, where) == 1
    assert f"source.anisotropy.{key}" in (where / "report.txt").read_text()
    capfd.readouterr()
    with pytest.raises(meq.ConfigError):
        meq.Equilibrium.from_dict(tomllib.loads(toml.read_text()), base_dir=str(where))
    assert f"source.anisotropy.{key}" in capfd.readouterr().err


def mapped(word):
    """Basenames of the shared objects this process has mapped containing `word`."""
    with open("/proc/self/maps") as maps:
        return {os.path.basename(line.split()[-1]) for line in maps if word in line}


def test_meq_refuses_a_process_holding_another_openmp():
    """numpy imported first brings another OpenMP runtime, through the system
    MKL, and meq's threaded loops would bind to it: the import is refused, and
    says why. In a child process, since this one imported meq first on
    purpose. Skipped where numpy brings no OpenMP, since then there is nothing
    to refuse."""
    probe = subprocess.run(
        [sys.executable, "-c",
         "import numpy, os\n"
         "print(any(os.path.basename(p).split('.so')[0] in ('libiomp5', 'libomp')"
         " for p in open('/proc/self/maps').read().split()))"],
        capture_output=True, text=True, check=True)
    if probe.stdout.strip() != "True":
        pytest.skip("numpy here brings no other OpenMP runtime")

    done = subprocess.run([sys.executable, "-c", "import numpy; import meq"],
                          capture_output=True, text=True)
    assert done.returncode != 0, "meq imported after numpy's OpenMP and did not refuse"
    assert "Import meq before numpy" in done.stderr, done.stderr[-600:]


@pytest.mark.parametrize("name", ["mhd-rectangle", "limited-tokamak"])
def test_numpy_after_meq_changes_nothing(name):
    """meq imported first carries its own MKL and SuiteSparse, static and
    hidden, and binds its OpenMP calls to libgomp: so in THIS process, which
    imported numpy and netCDF4 after meq, the module still writes meq's file
    to the bit. The child-process cases above are the claim in a clean
    process; this is the claim beside a second MKL and a second OpenMP."""
    if not (mapped("libmkl") or mapped("libomp") or mapped("libiomp5")):
        pytest.skip("nothing here brought a second MKL or OpenMP to prove against")
    from meq._libraries import LINKED
    shared = sorted(n for n in LINKED if n.startswith(("libmkl", "libumfpack", "libklu", "libcholmod")))
    assert not shared, (f"the module links {shared} shared, so it shares them with numpy's: configure said "
                        "which static archives it missed (python/CMakeLists.txt, "
                        "MEQ_PYTHON_SUITESPARSE_STATIC_DIR and MEQ_PYTHON_MKL_STATIC_DIR)")
    toml = EXAMPLES / f"{name}.toml"
    binary_dir = fresh(f"beside-numpy/{name}/meq")
    module_dir = fresh(f"beside-numpy/{name}/module")
    assert run_binary(toml, binary_dir, reproducible=True) == 0
    previous = os.getcwd()
    os.chdir(module_dir)
    try:
        eq = meq.Equilibrium(str(toml), trace_solver_reproducible=REPRODUCIBLE)
        eq.solve()
        assert eq.write() is True
    finally:
        os.chdir(previous)
    compare(binary_dir, module_dir, name)


def test_an_answer_past_the_element_fold_raises_solve_error():
    """GF1's L1 k = 3 at the box default tau0 = 3 converges to a spurious
    equilibrium with elements past the fold criterion (MEASUREMENTS.md
    M-560): meq exits 2 and writes nothing, and the module raises
    meq.SolveError, refuses to write, and writes nothing. DriverAcceptance's
    theDriverRefusesAnAnswerPastTheElementFold holds the driver's side and the
    following tau's acceptance."""
    case = SOURCE / "tools" / "geq-benchmark" / "cases" / "gf1"
    text = (case / "meq.toml").read_text()
    for table in ("omega.dat", "T_electron.dat", "T_deuterium.dat", "T_carbon.dat",
                  "n_electron.dat", "n_carbon.dat"):
        assert f'"{table}"' in text, f"gf1's meq.toml no longer names {table}"
        text = text.replace(f'"{table}"', f'"{case / table}"')
    for old, new in (('File = "mirror-gf1.msh"', 'File = "fold.msh"\nRefinementLevels = 1'),
                     ("PolynomialDegree = 2", "PolynomialDegree = 3"),
                     ("Tau = 30.0", "Tau = 3.0\nCutRule = false"),
                     ('Prefix = "mirror-gf1"', 'Prefix = "fold"')):
        assert old in text, f"gf1's meq.toml no longer says {old}"
        text = text.replace(old, new)

    where = fresh("fold")
    toml = where / "fold.toml"
    toml.write_text(text)
    assert run_binary(toml, where, wrapper=True) == 2
    assert "past the element fold" in (where / "report.txt").read_text()
    assert not list(where.glob("*.nc")), "meq wrote a refused answer"

    previous = os.getcwd()
    os.chdir(where)
    try:
        eq = meq.Equilibrium(str(toml), mesh_ready=True)
        with pytest.raises(meq.SolveError):
            eq.solve()
        with pytest.raises(RuntimeError, match="earlier phase"):
            eq.write()
    finally:
        os.chdir(previous)
    assert not list(where.glob("*.nc")), "the module wrote a refused answer"


def test_a_state_is_written_once_and_only_after_a_solve():
    where = fresh("order")
    previous = os.getcwd()
    os.chdir(where)
    try:
        eq = meq.Equilibrium(str(EXAMPLES / "soloviev-nstx.toml"))
        with pytest.raises(RuntimeError, match="out of order"):
            eq.write()
        eq.solve()
        assert eq.write() is True
        with pytest.raises(RuntimeError, match="out of order"):
            eq.write()
        # A second solve is a re-solve (PY-3, PythonResolve), and its state is
        # written once in turn.
        eq.solve()
        assert eq.write() is True
        with pytest.raises(RuntimeError, match="out of order"):
            eq.write()
    finally:
        os.chdir(previous)


def test_the_build_is_described():
    info = meq.build_info()
    assert info["version"] == meq.__version__
    assert info["precision"] in ("double", "single")
    assert info["description"]
