#!/usr/bin/env python3
"""MEQ against geq to THE SAME FIELD LINES AND THEIR DERIVATIVES: solve and
extraction, whole process.

Each arm solves one case of cases/ (`closure`, or an isotropic shape such as `skew`)
and delivers one family: LINES levels evenly spaced in psi_n on [ 0, 1 ], each at NODES
points of its normalised arc length s (meq::mirrorNodes()), with R, Z and B at every
point and V' = 2 pi int dl/B; and across the lines dV'/dpsi, dR_mid/dpsi, and dR/dpsi
and dB/dpsi at fixed s, what a transport code reads (Snapshot.lines()).

  geq     field_lines.py's extraction, which geq has no route of its own to: its
          spline's own lines and their differences.
  field   MEQ through that same extraction, psi* and B from Equilibrium.at().
  bandN   MEQ as MaNTA calls it: a Session's cold solve and Snapshot.lines(), the
          band's counts N by N (25 is meq.manta's), or derived where N is 0.

THE ERRORS ARE READ AGAINST TWO REFERENCES, the largest over the family: `field` on
MEQ's L2, k = 4, and geq's finest grid. Where the two disagree by more than an arm's
error, that error is not resolved. R is in m, B relative to the line's own midplane, and
every other column relative to its own largest value over the family. A FALSE WELL is
a minimum of B along a line, at the delivered points and of any depth, beyond those
the first reference's line has: the closure's outer lines have two in the answer.

    race_lines.py --meq-build <install> --case closure --threads 1,4,8
"""

import argparse
import json
import os
import re
import statistics
import subprocess
import time

import numpy as np

import race_geq
from race_geq import meqpaths

LINES = 9
NODES = 129

#: The columns, a line's and a node's.
SCALARS = ("psi_n", "Vp", "Vpp", "Rmid", "Rmidp")
ARRAYS = ("R", "Z", "B", "dR", "dB")

#: What follows geq's solve in its script's main(), before its write, so that `eq`
#: is geq's equilibrium.
GEQ_LINES = '''    lines_started = time.perf_counter()
    import field_lines
    family = field_lines.from_geq(eq, {lines}, {nodes}, 1.5)
    np.savez("lines.npz", lines_seconds=time.perf_counter() - lines_started, **family)

'''

#: MEQ through the same extraction, off its solved field.
FIELD_LINES = '''import meq
import json, sys, time
import numpy as np
import field_lines
began = time.perf_counter()
eq = meq.Equilibrium(sys.argv[1], mesh_ready=True)
eq.solve()
solved = time.perf_counter()
np.savez("lines.npz", **field_lines.from_meq(eq, {lines}, {nodes}, 1.5))
print("LINES " + json.dumps(dict(solve=solved - began, lines=time.perf_counter() - solved)))
'''

#: MEQ as MaNTA calls it: a session's cold solve, and its state's lines.
MEQ_LINES = '''import meq
import json, sys, time
import numpy as np
began = time.perf_counter()
session = meq.Session(sys.argv[1], mesh_ready=True, mirror_lines=list(np.linspace(0.0, 1.0, {lines})),
                      band_psi_nodes={counts}, band_sigma_nodes={counts})
solved = time.perf_counter()
lines = session.snapshot().lines()
names = dict(s="s", psi_n="psi_n", Vp="V_prime", Vpp="dV_prime_dpsi", Rmid="R_mid", Rmidp="dR_mid_dpsi", R="R", Z="Z",
             B="B", dR="dR_dpsi", dB="dB_dpsi")
np.savez("lines.npz", **{{k: np.asarray(lines[v]) for k, v in names.items()}})
print("LINES " + json.dumps(dict(solve=solved - began, lines=time.perf_counter() - solved)))
'''


def config(case, directory, mesh, level, order, tag):
    path = race_geq.meq_config(case, directory, mesh, level, order, tag)
    with open(path) as handle:
        text = handle.read()
    if text.count("[output]\n") != 1:
        raise SystemExit(f"{path}: not one [output]")
    with open(path, "w") as handle:
        handle.write(text.replace("[output]\n", f"[output]\nMirrorNodeCount = {NODES}\n"))
    return path


def timed(command, directory, threads, extra=None):
    started = time.perf_counter()
    done = subprocess.run(command, capture_output=True, text=True, cwd=directory,
                          env={**race_geq.thread_env(threads), **(extra or {})})
    seconds = time.perf_counter() - started
    with open(os.path.join(directory, "log"), "w") as handle:
        handle.write(done.stdout + done.stderr)
    if done.returncode != 0:
        raise RuntimeError((done.stdout + done.stderr)[-500:])
    return seconds, done.stdout


def run_geq(case, directory, n, threads, tag):
    path = race_geq.geq_script(case, directory, n, 1e-6, tag + ".npz")
    with open(path) as handle:
        text = handle.read()
    mark = "    # The output's own clock"
    if text.count(mark) != 1:
        raise SystemExit(f"{path}: the write is not where this looks for it")
    with open(path, "w") as handle:
        handle.write(text.replace(mark, GEQ_LINES.format(lines=LINES, nodes=NODES).lstrip("\n") + mark))
    seconds, _ = timed([race_geq.VENV, path], directory, threads,
                       dict(PYTHONPATH=race_geq.GEQ_SRC + os.pathsep + race_geq.HERE + os.pathsep + os.environ.get("PYTHONPATH", "")))
    data = np.load(os.path.join(directory, "lines.npz"))
    solve = float(np.load(os.path.join(directory, tag + ".npz"))["solve_seconds"])
    return dict(seconds=seconds, solve=solve, lines=float(data["lines_seconds"])), \
        {k: np.asarray(data[k]) for k in ("s",) + SCALARS + ARRAYS}


def run_meq(case, directory, mesh, level, order, threads, tag, build, arm):
    path = config(case, directory, mesh, level, order, tag)
    script = os.path.join(directory, "session.py")
    with open(script, "w") as handle:
        handle.write(FIELD_LINES.format(lines=LINES, nodes=NODES) if arm == "field" else
                     MEQ_LINES.format(lines=LINES, counts=int(arm[4:])))
    seconds, out = timed([race_geq.VENV, script, path], directory, threads,
                         dict(PYTHONPATH=race_geq.python_path(build) + os.pathsep + race_geq.HERE))
    data = np.load(os.path.join(directory, "lines.npz"))
    return dict(seconds=seconds, **json.loads(re.search(r"^LINES (.*)$", out, re.MULTILINE)[1])), \
        {k: np.asarray(data[k]) for k in ("s",) + SCALARS + ARRAYS}


def prominences(b):
    """Each interior minimum's depth, deepest first, relative to B at the
    midplane: the rise to the lower of the two maxima before a lower point."""
    found = []
    for i in range(1, len(b) - 1):
        if not (b[i] < b[i - 1] and b[i] <= b[i + 1]):
            continue
        sides = []
        for side in (b[i::-1], b[i:]):
            below = np.nonzero(side < b[i])[0]
            sides.append(side[:below[0]].max() if len(below) else side.max())
        found.append(float(min(sides) - b[i])/b[len(b)//2])
    return sorted(found, reverse=True)


def false_wells(family, reference):
    count, deepest = 0, 0.0
    for b, r in zip(family["B"], reference["B"]):
        extra = prominences(b)[len(prominences(r)):]
        if extra:
            count += 1
            deepest = max(deepest, extra[0])
    return count, deepest


def errors(family, reference):
    for key in ("s", "psi_n"):
        if family[key].shape != reference[key].shape or np.max(np.abs(family[key] - reference[key])) > 1e-9:
            raise SystemExit(f"the arms' {key} differ")
    middle = NODES//2
    ratio = [np.stack([f["B"][:, 0], f["B"][:, -1]])/f["B"][:, middle] for f in (family, reference)]
    count, depth = false_wells(family, reference)
    out = dict(R=float(np.max(np.abs(family["R"] - reference["R"]))),
               B=float(np.max(np.abs(family["B"] - reference["B"])/reference["B"][:, middle:middle + 1])),
               ratio=float(np.max(np.abs(ratio[0]/ratio[1] - 1.0))), wells=count, depth=depth)
    # The across-line quantities, each against its own largest over the family.
    for key in ("Vp", "Vpp", "Rmidp", "dR", "dB"):
        out[key] = (float(np.max(np.abs(family[key] - reference[key]))/np.max(np.abs(reference[key])))
                    if key in family else float("nan"))
    return out


COLUMNS = ("R", "B", "Vp", "Vpp", "Rmidp", "dR", "dB")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--case", default=race_geq.CLOSURE)
    ap.add_argument("--out", default=None)
    ap.add_argument("--meq-build", default=None, help="MEQ's install with its Python module, a name or a prefix")
    ap.add_argument("--arms", default="band25,field", help="MEQ's arms")
    ap.add_argument("--geq", default="65,129,257,513", help="geq's grids; the last is its reference")
    ap.add_argument("--rungs", default="0:2,0:3,0:4,1:2,1:3,1:4", help="MEQ's level:order")
    ap.add_argument("--threads", default="1,4,8", help="MEQ's; geq does not thread and runs at the first")
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--idle", type=float, default=0.5, help="busy cores to wait under before each run")
    args = ap.parse_args()

    out = os.path.abspath(args.out or meqpaths.runs("geq-benchmark", "lines",
                                                    time.strftime("%Y%m%d-%H%M%S") + "-" + args.case))
    os.makedirs(out, exist_ok=True)
    threads = [int(x) for x in args.threads.split(",")]
    rungs = [tuple(int(x) for x in r.split(":")) for r in args.rungs.split(",")]
    grids = [int(n) for n in args.geq.split(",")]
    mesh = os.path.join(out, "mirror.msh")
    probe = race_geq.meq_config(args.case, out, mesh, 0, 2, "mesh-probe")
    subprocess.run([race_geq.install_binary(args.meq_build, "meq-run"), "--mesh-only", probe],
                   check=True, capture_output=True, text=True, cwd=out)

    def place(tag):
        directory = os.path.join(out, tag)
        os.makedirs(directory, exist_ok=True)
        return directory

    _, ours = run_meq(args.case, place("reference-meq"), mesh, 2, 4, max(threads), "reference", args.meq_build, "field")
    _, theirs = run_geq(args.case, place("reference-geq"), max(grids), threads[0], "reference")
    apart = errors(theirs, ours)
    print("the two references apart: " + "  ".join(f"{k} {apart[k]:.1e}" for k in COLUMNS), flush=True)
    print("wells a line:", [len(prominences(b)) for b in ours["B"]], flush=True)

    entries = [("geq", (n,), threads[0]) for n in grids]
    entries += [(arm, rung, t) for rung in rungs for arm in args.arms.split(",") for t in threads]
    record = dict(case=args.case, provenance=race_geq.provenance(args.meq_build, reference=args.meq_build),
                  lines=LINES, nodes=NODES, references_apart=apart, runs=[])
    for repeat in range(args.repeats):
        for arm, rung, t in entries:
            race_geq.wait_for_idle(args.idle, 600)
            busy = race_geq.busy_cores()
            tag = f"{arm}-{'-'.join(map(str, rung))}-t{t}-r{repeat}"
            row = dict(arm=arm, rung=rung, threads=t, repeat=repeat, busy=busy)
            try:
                if arm == "geq":
                    clock, family = run_geq(args.case, place(tag), rung[0], t, tag)
                else:
                    clock, family = run_meq(args.case, place(tag), mesh, *rung, t, tag, args.meq_build, arm)
                row.update(clock, meq=errors(family, ours), geq=errors(family, theirs))
                print(f"[{repeat}] {arm:7s} {':'.join(map(str, rung)):5s} t={t} {row['seconds']:7.2f} s (solve"
                      f" {row['solve']:6.2f}, lines {row['lines']:6.2f})  "
                      + "  ".join(f"{k} {row['meq'][k]:.0e}/{row['geq'][k]:.0e}" for k in COLUMNS)
                      + f"  false wells {row['meq']['wells']}  busy {busy:.1f}", flush=True)
            except RuntimeError as failure:
                row["failed"] = str(failure)
                print(f"[{repeat}] {arm} {rung} t={t} FAILED {str(failure)[-300:]}", flush=True)
            record["runs"].append(row)
            with open(os.path.join(out, "lines.json"), "w") as handle:
                json.dump(record, handle, indent=1)

    table = ["Errors: against MEQ's L2, k = 4 / against geq's finest grid.", "",
             "| | threads | wall, s | solve | lines | " + " | ".join(COLUMNS) + " | lines with a false well |",
             "|" + "---|"*(6 + len(COLUMNS))]
    for arm, rung, t in entries:
        takes = [r for r in record["runs"]
                 if (r["arm"], tuple(r["rung"]), r["threads"]) == (arm, rung, t) and "seconds" in r]
        name = f"geq {rung[0]}²" if arm == "geq" else f"MEQ L{rung[0]}, k = {rung[1]}, {arm}"
        if not takes:
            table.append(f"| {name} | {t} | failed |" + " |"*(3 + len(COLUMNS)))
            continue
        first = takes[0]
        table.append(f"| {name} | {t} | "
                     + " | ".join(f"{statistics.median(r[k] for r in takes):.2f}" for k in ("seconds", "solve", "lines"))
                     + " | " + " | ".join(f"{first['meq'][k]:.0e} / {first['geq'][k]:.0e}" for k in COLUMNS)
                     + f" | {first['meq']['wells']} |")
    with open(os.path.join(out, "lines.md"), "w") as handle:
        handle.write("\n".join(table) + "\n")
    print("\n".join(table))


if __name__ == "__main__":
    main()
