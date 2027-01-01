"""[mesh.generate] SizeFromSource (MESH-SIZING-PLAN.md) through the Python
module and meq.manta's path: the mesh is what `meq --mesh-command`'s command
makes, so a session opens it with mesh_ready like any other. And the
generator's refusals, which only a command nobody's meq wrote can reach.
"""

import meq  # first: meq/__init__.py

import shlex
import subprocess
import sys

import numpy
import pytest
import tomllib

from harness import DRIVER, FIXTURES, SOURCE, WRAPPER, session_band

GENERATOR = SOURCE / "tools" / "mesh" / "halfdisc.py"


def sized(where):
    """tests/data/mirror-rotating.toml sized for 1e-3, at `where`."""
    text = (FIXTURES / "mirror-rotating.toml").read_text()
    text = text.replace("../../tools", str(SOURCE / "tools"))
    for old, new in (("PlasmaSize = 0.1\n", "SizeFromSource = true\n"),
                     ("NewtonRelativeTolerance = 1.0e-12\n", ""),
                     ("NewtonAbsoluteTolerance = 1.0e-14\n", ""),
                     ('File = "mirror-rotating.msh"', f'File = "{where}/sized.msh"'),
                     ('Directory = "."', f'Directory = "{where}"')):
        assert text.count(old) == 1, old
        text = text.replace(old, new)
    path = where / "sized.toml"
    path.write_text(text + "\n[accuracy]\nTarget = 1.0e-3\n")
    return path


def test_the_module_and_a_session_open_the_sized_mesh(tmp_path):
    path = sized(tmp_path)
    subprocess.run([WRAPPER, "--mesh-only", str(path)], check=True, capture_output=True)
    subprocess.run([DRIVER, "--mesh-ready", str(path)], check=True, capture_output=True)
    import netCDF4
    with netCDF4.Dataset(tmp_path / "mirror-rotating.nc") as written:
        driver = numpy.asarray(written["psi"][:])
        steps = written.newton_iterations

    equilibrium = meq.Equilibrium(str(path), mesh_ready=True)
    equilibrium.solve()
    # The same stop as meq's: the module's one-answer front end.
    assert equilibrium.attributes()["newton_iterations"] == steps
    numpy.testing.assert_allclose(numpy.asarray(equilibrium.grid()["psi"]).ravel(), driver.ravel(),
                                  rtol=0, atol=1e-10)

    session = meq.Session.from_dict(session_band(tomllib.loads(path.read_text())), base_dir=str(tmp_path),
                                    mesh_ready=True, mirror_lines=[0.25, 0.5, 0.75])
    lines = session.snapshot().lines()
    assert numpy.isfinite(numpy.asarray(lines["B"])).all()


def test_the_generator_refuses_a_table_the_command_does_not_name(tmp_path):
    path = sized(tmp_path)
    asked = subprocess.run([DRIVER, "--mesh-command", str(path)], check=True, capture_output=True, text=True)
    words = shlex.split(asked.stdout)[1:]
    at = words.index("--size-digest") + 1

    def generate(arguments):
        return subprocess.run([sys.executable, str(GENERATOR), *arguments], capture_output=True, text=True)

    stale = words[:at] + ["0" * 16] + words[at + 1:]
    assert "run meq --mesh-command again" in generate(stale).stderr
    assert "go together" in generate(words[:at - 1] + words[at + 1:]).stderr
    both = generate(words + ["--plasma", "0", "-1.5", "0.75", "3", "--plasma-size", "0.1"])
    assert both.returncode != 0 and "nothing left to say" in both.stderr
    assert not (tmp_path / "sized.msh").exists()
    assert generate(words).returncode == 0
