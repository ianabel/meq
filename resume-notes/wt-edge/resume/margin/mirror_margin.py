#!/usr/bin/env python3
"""M-348/M-349's three-species mirror table: examples/mirror-three-species.toml
at level 0, k = 2 as shipped, CutRule = false, cold, both tabled densities scaled by
DensityScale = s, through meq-run.

    mirror_sweep.py OUT BIN THREADS gauge:column:s,s,... [...]

column is `default`, `t<tau0>` (a global TauScaling diffusion Tau = tau0), or
`th<theta>` (TauFollowsReaction = theta over the box default).
"""
import json
import os
import re
import subprocess
import sys

EXAMPLE = "/home/ian/projects/meq/worktrees/wt-edge-base/examples/mirror-three-species.toml"
out, binary, threads = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(out, exist_ok=True)
text0 = open(EXAMPLE).read()
here = os.path.dirname(EXAMPLE)
text0 = re.sub(r'^((?:Omega|Temperature|Density)File = ")([^"/][^"]*)"',
               lambda m: m.group(1) + os.path.join(here, m.group(2)) + '"', text0, flags=re.M)
env = dict(os.environ, OMP_NUM_THREADS=threads, MKL_NUM_THREADS="1")

mesh = os.path.join(out, "mirror-three-species.msh")
results = {}
path = os.path.join(out, "results.json")
if os.path.exists(path):
    results = json.load(open(path))
for spec in sys.argv[4:]:
    gauge, column, scales = spec.split(":")
    for s in scales.split(","):
        tag = f"{gauge}-{column}-s{s}"
        if tag in results:
            continue
        text = text0.replace('Gauge = "midplane"', f'Gauge = "{gauge}"')
        text = text.replace('DensityFile = "', f'DensityScale = {float(s)!r}\nDensityFile = "')
        disc = "PolynomialDegree = 2"
        if column.startswith("th"):
            disc += f"\nTauFollowsReaction = {float(column[2:])!r}"
        elif column.startswith("t"):
            disc += f'\nTauScaling = "diffusion"\nTau = {float(column[1:])!r}'
        text = text.replace("PolynomialDegree = 2", disc)
        text = text.replace('Prefix = "mirror-three-species"', f'Prefix = "{tag}"')
        directory = os.path.join(out, tag)
        os.makedirs(directory, exist_ok=True)
        config = os.path.join(directory, tag + ".toml")
        open(config, "w").write(text)
        if os.path.exists(mesh):
            os.symlink(mesh, os.path.join(directory, "mirror-three-species.msh")) if not os.path.exists(
                os.path.join(directory, "mirror-three-species.msh")) else None
            command = [os.path.join(binary, "meq"), "--mesh-ready", config]
        else:
            command = [os.path.join(binary, "meq-run"), config]
        done = subprocess.run(command, capture_output=True, text=True, env=env, cwd=directory)
        if not os.path.exists(mesh) and os.path.exists(os.path.join(directory, "mirror-three-species.msh")):
            os.rename(os.path.join(directory, "mirror-three-species.msh"), mesh)
            os.symlink(mesh, os.path.join(directory, "mirror-three-species.msh"))
        open(os.path.join(directory, "log.txt"), "w").write(done.stdout + done.stderr)
        newton = re.search(r"converged in (\d+) Newton", done.stdout)
        results[tag] = dict(code=done.returncode, newton=int(newton.group(1)) if newton else None)
        print(tag, results[tag], flush=True)
        json.dump(results, open(path, "w"), indent=1)
