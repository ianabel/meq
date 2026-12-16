#!/usr/bin/env python
"""M-348/M-349's GF1 sweep: every race rung (and the L2 k=4 reference) at one
stabilisation column, through race_geq.py's meq_config() and run_meq().

    gf1_tau_sweep.py OUT PREFIX TAU0 THETA THREADS

TAU0 replaces the case's `Tau = 30.0`, with CutRule = false on every column
(the following tau is refused beside the cut rule); THETA > 0 adds
TauFollowsReaction.
Writes OUT/results.json: per rung, ok, Newton steps, wall, and psi on the race
grid (as .npy beside it).
"""
import json
import os
import sys

import numpy as np

SRC = "/home/ian/projects/meq/worktrees/wt-edge"
sys.path.insert(0, os.path.join(SRC, "tools", "geq-benchmark"))
sys.path.insert(0, os.path.join(SRC, "tools"))
import race_geq  # noqa: E402

out, prefix, tau0, theta, threads = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
os.makedirs(out, exist_ok=True)

original = race_geq.meq_config


def config(case, directory, mesh, level, order, tag, plasma_size=0.1):
    path = original(case, directory, mesh, level, order, tag, plasma_size)
    text = open(path).read()
    assert text.count("Tau = 30.0") == 1
    new = f"Tau = {tau0!r}"
    if theta > 0:
        new += f"\nTauFollowsReaction = {theta!r}"
    text = text.replace("Tau = 30.0", new)
    open(path, "w").write(text)
    return path


race_geq.meq_config = config
race_geq.thread_env = lambda threads: {**os.environ, 'OMP_NUM_THREADS': str(threads), 'MKL_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'MPLBACKEND': 'Agg'}

mesh = os.path.join(out, "mirror.msh")
import shutil
for x in ("mirror.msh", "mirror.msh.meq-mesh"):
    if not os.path.exists(os.path.join(out, x)):
        shutil.copy(os.path.join("/home/ian/projects/meq/runs/replies/gf1-2/t3", x), out)
if not os.path.exists(mesh):
    import subprocess
    probe = original("gf1", out, mesh, 0, 2, "mesh-probe", 0.1)
    done = subprocess.run([race_geq.install_binary(prefix, "meq-run"), "--mesh-only", probe],
                          capture_output=True, text=True, cwd=out)
    if done.returncode != 0:
        raise SystemExit(done.stdout + done.stderr)

rungs = [(l, k) for l in (0, 1) for k in (1, 2, 3, 4)] + [(2, 1), (2, 2), (2, 3), (2, 4)]
results = {}
for level, order in rungs:
    tag = f"L{level}k{order}"
    r = race_geq.run_meq("gf1", os.path.join(out, tag), mesh, level, order, threads, tag, build=prefix)
    row = dict(ok=r["ok"], seconds=r["seconds"])
    if r["ok"]:
        row.update(iterations=r["iterations"], solve=r["solve"])
        np.save(os.path.join(out, tag + ".npy"), r["psi"])
    else:
        row["why"] = r["why"][-300:]
    results[tag] = row
    print(tag, json.dumps(row)[:200], flush=True)
    json.dump(results, open(os.path.join(out, "results.json"), "w"), indent=1)
