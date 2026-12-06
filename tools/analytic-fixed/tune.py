"""Tune a Miller case's five profile parameters to its physics targets, MEQ in the loop.

    V=tools/freegs4e-benchmark/venv/bin/python
    $V tools/analytic-fixed/tune.py fixed-k-negtri-beta1 --x0 p_axis=2.1e5,w=0,... \\
        --free p_axis,w,G_edge,g_edge --target beta_rho05=0.77,beta_rho08=0.45,...

Each evaluation writes the case with make_analytic_cases.build() under
runs/analytic-fixed/tune/<stem>/, solves it with MEQ at PolynomialDegree = 3
and RefinementLevels = 0 (FluxSurfaces on), and reads figures.achieved().  The
free parameters are moved by scipy's least_squares on the RELATIVE target
misfits.  The answer is printed to every digit; it is pasted into
make_analytic_cases.CASES by hand, which is what makes the generator reproduce
the files without MEQ.

THIS IS A DESIGN TOOL, NOT A MEASUREMENT.  Degree 3 on the coarsest mesh moves
the figures of merit by parts in 1e-5 or less against a finer run (checked
for each case and recorded in MEASUREMENTS.md M-625), far inside how closely
any target here is meant to be met.  The figures quoted as achieved are
re-measured on a finer run afterwards.

Runs MEQ on four cores pinned with taskset (MEQ_TUNE_CPUS, default 2,4,6,8):
the machine is shared and cores 14 and 15 are kept quiet for timing work.
"""
import argparse
import copy
import json
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
import meqpaths                                                    # noqa: E402
import make_analytic_cases as mac                                  # noqa: E402
from figures import achieved                                       # noqa: E402

MEQ = os.environ.get("MEQ_BIN") or meqpaths.meq()
CPUS = os.environ.get("MEQ_TUNE_CPUS", "2,4,6,8")


def solve(stem, params, workdir, psi_start, degree=3, refine=0, quiet=True,
          guess=None):
	spec = copy.deepcopy(mac.CASES[stem])
	spec["profiles"].update(params)
	path, meta = mac.build(stem, workdir, spec=spec, psi_axis_start=psi_start,
	                       flux_surfaces=True, grid=65)
	text = open(path).read()
	text = re.sub(r"^PolynomialDegree = .*$", f"PolynomialDegree = {degree}", text, flags=re.M)
	text = re.sub(r"^RefinementLevels = .*$", f"RefinementLevels = {refine}", text, flags=re.M)
	if guess:
		# WARM START from a neighbouring answer, for continuation in the
		# parameters only; the shipped file's cold start is checked apart
		text = re.sub(r"\[initialguess\][^\[]*", "[initialguess]\nType = \"gridfunction\"\n"
		              f"File = \"{guess}\"\n\n", text, count=1)
	open(path, "w").write(text)
	# a stale answer must not be read as this one's: a run whose flux-surface
	# extraction fails still exits 0 (docs/output.rst), so remove both first
	nc = os.path.join(workdir, f"{stem}.nc")
	surfaces = os.path.join(workdir, f"{stem}_surfaces.nc")
	for stale in (nc, surfaces):
		if os.path.exists(stale):
			os.remove(stale)
	env = dict(os.environ, OMP_NUM_THREADS="4", MKL_NUM_THREADS="1")
	done = subprocess.run(["taskset", "-c", CPUS, MEQ, os.path.basename(path)],
	                      cwd=workdir, capture_output=True, text=True, env=env)
	if done.returncode != 0:
		if not quiet:
			print(done.stdout[-2000:], done.stderr[-2000:])
		return None, meta, done.stdout
	if not os.path.exists(surfaces):
		if not quiet:
			print(done.stdout[-2000:], done.stderr[-2000:])
		return None, meta, done.stdout + done.stderr
	fig = achieved(meta, nc)
	fig["newton"] = int(re.search(r"converged in (\d+) Newton", done.stdout).group(1))
	import shutil
	shutil.copy(nc, os.path.join(workdir, "guess.nc"))
	return fig, meta, done.stdout


def parse_kv(text):
	out = {}
	for item in filter(None, (text or "").split(",")):
		k, v = item.split("=")
		out[k.strip()] = float(v)
	return out


def main():
	ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
	ap.add_argument("stem")
	ap.add_argument("--x0", required=True, help="all five profile parameters, k=v,...")
	ap.add_argument("--free", default="", help="parameters least_squares may move")
	ap.add_argument("--target", default="", help="figure=value,... (figures.achieved keys)")
	ap.add_argument("--psi", type=float, default=0.1, help="starting psi_ax")
	ap.add_argument("--max-evals", type=int, default=80)
	ap.add_argument("--warm", action="store_true",
	                help="start each solve from the last converged one")
	a = ap.parse_args()
	params = parse_kv(a.x0)
	free = [k for k in a.free.split(",") if k]
	targets = parse_kv(a.target)
	work = meqpaths.runs("analytic-fixed", "tune", a.stem)
	state = dict(psi=a.psi, n=0, best=None)

	def evaluate(vec):
		p = dict(params)
		p.update(dict(zip(free, vec)))
		fig, meta, log = solve(a.stem, p, work, state["psi"],
		                       guess="guess.nc" if (a.warm and state["n"] > 0
		                                            and os.path.exists(os.path.join(work, "guess.nc")))
		                       else None)
		state["n"] += 1
		if fig is None:
			print(f"  [{state['n']:3d}] {p} MEQ FAILED", flush=True)
			return np.full(len(targets), 10.0)
		state["psi"] = fig["psi_ax"]
		res = np.array([fig[k] / v - 1.0 for k, v in targets.items()])
		print(f"  [{state['n']:3d}] " + " ".join(f"{k}={p[k]:.6g}" for k in free)
		      + " | " + " ".join(f"{k}={fig[k]:.5g}" for k in targets)
		      + f" | psi_ax={fig['psi_ax']:.5g} q0={fig['q_axis']:.4g} q95={fig['q95']:.4g}"
		      f" bt={fig['beta_t']:.4g} bp={fig['beta_p']:.4g} shift={fig['shift_over_a']:.3f}",
		      flush=True)
		if state["best"] is None or np.sum(res ** 2) < state["best"][0]:
			state["best"] = (float(np.sum(res ** 2)), p, fig)
		return res

	if free and targets:
		from scipy.optimize import least_squares
		x0 = np.array([params[k] for k in free])
		least_squares(evaluate, x0, x_scale=np.abs(x0) + 1e-3 * (x0 == 0),
		              diff_step=1e-4, max_nfev=a.max_evals, xtol=1e-10, ftol=1e-10)
	else:
		evaluate(np.array([params[k] for k in free]))
	_, p, fig = state["best"]
	print(json.dumps(dict(stem=a.stem, parameters={k: repr(v) for k, v in p.items()},
	                      figures=fig), indent=1, default=float))


if __name__ == "__main__":
	main()
