"""THE freegs4e REFERENCES AS FORWARD SOLVES OF TRACKED INPUTS.

WHAT THE BENCHMARK IS.  Each shipped `examples/machine-*.toml` is one machine
at one set of coil currents with one prescribed plasma current and profile
shape.  Its freegs4e reference is freegs4e's own equilibrium of exactly that
problem -- a FORWARD solve, currents frozen, `I_p` prescribed, which is the
question MEQ is asked.  `inputs/<stem>.json` is that problem written down in
full, the conductors as the freegs4e objects themselves (filaments,
solenoid stacks, shaped coils and their quadrature) rather than a pointer to
`freegs4e.machine`, so the benchmark does not move when freegs4e's machine
definitions do; `inputs/<stem>-seed.npz` is the starting plasma flux.  Both
are tracked, and they are the only thing a reference is computed from.

WHY NOT fgsref.py's INVERSE SOLVE.  fgsref.py makes a reference by asking
freegs4e's control system for coil currents that put the X-points and
isoflux pairs where the case says.  On MAST-U that is six conditions on
thirteen supplies with Tikhonov gamma = 1e-12, so the currents are fixed by
round-off: the same script gives psi_axis 9.95e-02 (local freegs4e),
7.69e-02 (freegs4e 0.16.0 from PyPI) and 9.25e-02 (gamma = 1e-10), against
the 8.39e-02 the shipped file was made from, with Pc anywhere from -1.4 to
+6.5 MA (MEASUREMENTS.md M-800).  An inverse solve is how a NEW machine's
currents are chosen, once (`capture` below takes them from it); it cannot be
how a reference is reproduced.

THE SOLVE.  Forward Picard on an elongated plasma is vertically unstable: on
MAST-U the axis moves 1.16x further off the midplane every pass and the run
leaves the machine after ~60 passes, having come within 7e-06.  So the fixed
point of freegs4e's own Picard map P (one `Equilibrium.solve`, with the
profile's `Ip_logic` holding `I_p`) is found by Jacobian-free Newton-Krylov
on F( psi ) = P( psi ) - psi, which has no trouble with one unstable mode,
and the answer is then CHECKED by one plain Picard pass from it, against
freegs4e's own criterion (relative change below 1e-9).  The answer is
freegs4e's fixed point; Newton only finds it.

THE PROFILE is the analytic shape every generated example's tables carry,
tabulated on 256 points of psi_n and interpolated (fgsref.py's
`--interpolating-profiles`), so the reference and MEQ solve one source.

USAGE (from anywhere; writes under runs/freegs4e-benchmark/forward/)

    python forward_reference.py capture STEM --seed-from FGSREF.npz
        write inputs/STEM.json from examples/STEM.toml (currents, I_p) and
        fgsref.py's case table (grid, profile, conductors), and
        inputs/STEM-seed.npz by continuation in the coil currents from that
        fgsref.py answer's to the file's
    python forward_reference.py solve [STEM ...]
        solve each from its inputs alone; write <ref>[_shaped].npz/.json in
        fgsref.py's format, which make_diverted_case.py and circuits.py read
    python forward_reference.py check [STEM ...]
        solve and compare with the answers recorded for this freegs4e
        version; exit 1 on a difference above 1e-8 of the flux span
    python forward_reference.py record [STEM ...]
        solve and record the answer in inputs/STEM.json under this
        freegs4e's version, beside the others

Run `check` under freegs4e from PyPI as well as the local checkout: README.md,
*Which freegs4e*.
"""

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import benchpaths                                               # noqa: E402
import conductors                                               # noqa: E402
import fgsref                                                   # noqa: E402
from freegs4e import critical, equilibrium, machine             # noqa: E402

INPUTS = os.path.join(HERE, "inputs")
EXAMPLES = os.path.join(HERE, "..", "..", "examples")

# The shipped examples and the fgsref.py case each was first made from:
# make_all.sh's table, with the shaped twins.
CASES = {
    "machine-a-testtokamak": "A_testtokamak_classic",
    "machine-b-ffprime": "B_testtokamak_peaked_ffdom",
    "machine-c-mast": "C_mast_spherical",
    "machine-d-tcv": "D_tcv_conventional",
    "machine-e-diamagnetic": "E_testtokamak_diamagnetic",
    "machine-f-diiid": "F_diiid_conventional",
    "machine-g-mastu": "G_mastu_simple",
}
for _stem, _ref in list(CASES.items()):
    CASES[_stem + "-shaped"] = _ref + "_shaped"

#: Newton's target on max |P( psi ) - psi|, relative to the flux span. The
#: check that follows is freegs4e's own, at 1e-9; TCV's map has a round-off
#: floor near 1e-11 of its span.
NEWTON_TOL = 1.0e-10
PICARD_TOL = 1.0e-9
#: Two runs of one input under two freegs4e versions agree to this, relative
#: to the flux span, or `check` fails.
CHECK_TOL = 1.0e-8


def freegs4e_version():
    """The running freegs4e, as the key its answers are recorded under: the
    distribution's version, and for one installed from a checkout rather than
    PyPI, that checkout's `git describe`, since a fork and PyPI can carry one
    version number and different code."""
    import freegs4e
    import subprocess
    from importlib import metadata
    where = os.path.dirname(os.path.abspath(freegs4e.__file__))
    version = metadata.version("freegs4e")
    try:
        direct = json.loads(metadata.distribution("freegs4e")
                            .read_text("direct_url.json") or "null")
    except Exception:
        direct = None
    if not direct:
        return "freegs4e %s (PyPI)" % version, where
    url = direct.get("url", "")
    described = "unknown checkout"
    if url.startswith("file://"):
        done = subprocess.run(["git", "-C", url[len("file://"):], "describe",
                               "--tags", "--always", "--dirty"],
                              capture_output=True, text=True)
        if done.returncode == 0:
            described = done.stdout.strip()
    return "freegs4e %s (checkout %s)" % (version, described), where


def ref_name(stem):
    return CASES[stem]


def fgs_case(stem):
    base = ref_name(stem).replace("_shaped", "")
    return next(c for c in fgsref.CASES if c["name"] == base)


# ---------------------------------------------------------------------------
# The conductors, as freegs4e objects written out in full
# ---------------------------------------------------------------------------

def _flat_objects(tok):
    """Every conductor of a Machine, circuits walked, as ( label, object ),
    in conductors.flatten()'s order and with its labels."""
    out = []

    def walk(label, item):
        if type(item).__name__ == "Circuit":
            for name, coil, _ in item.coils:
                walk("%s.%s" % (label, name), coil)
            return
        out.append((label, item))

    for label, item in tok.coils:
        walk(label, item)
    return out


def _turns(obj):
    """What conductors.flatten() multiplies an object's own current by to
    get the total through its cross-section."""
    if type(obj).__name__ == "Solenoid":
        return float(obj.Ns)
    return float(getattr(obj, "turns", 1))


def _describe(label, obj, total, shaped_rect=None):
    cls = type(obj).__name__
    d = dict(label=label, kind=cls, total_current=float(total))
    if cls == "Coil":
        d.update(R=float(obj.R), Z=float(obj.Z), turns=int(_turns(obj)))
    elif cls == "Solenoid":
        d.update(Rs=float(obj.Rs), Zsmin=float(obj.Zsmin),
                 Zsmax=float(obj.Zsmax), Ns=int(obj.Ns))
    elif cls == "ShapedCoil":
        # shaped.py's tensor Gauss rule where it put one, written as its
        # rectangle and point counts; otherwise -- a polygon the machine
        # itself describes, on freegs4e's own triangle rule -- the points.
        pts = np.asarray(obj._points, float)
        rule = None
        if shaped_rect is not None:
            rule = dict(kind="gauss-legendre-rectangle",
                        R=float(shaped_rect["R"]), Z=float(shaped_rect["Z"]),
                        half_width=float(shaped_rect["half_width"]),
                        half_height=float(shaped_rect["half_height"]),
                        nr=len(set(np.round(pts[:, 0], 14))),
                        nz=len(set(np.round(pts[:, 1], 14))))
            want = np.asarray(_rectangle_rule(rule))
            if want.shape != pts.shape or np.abs(want - pts).max() > 1e-14:
                rule = None
        if rule is None:
            rule = dict(kind="points",
                        points=[[float(v) for v in p] for p in pts])
        d.update(polygon=[[float(r), float(z)] for r, z in obj.shape],
                 turns=int(_turns(obj)), rule=rule)
    else:
        raise SystemExit("%s: conductor class %s" % (label, cls))
    return d


def _rectangle_rule(r):
    """shaped.py's rectangle_rule with its point counts written down: a
    tensor Gauss-Legendre rule over the rectangle, ( R, Z, weight ), the
    weights summing to one. The counts are stored rather than derived from
    the aspect ratio because the derivation takes a ceiling of a ratio that
    rounding puts either side of an integer for a square."""
    xr, wr = np.polynomial.legendre.leggauss(int(r["nr"]))
    xz, wz = np.polynomial.legendre.leggauss(int(r["nz"]))
    return [(r["R"] + r["half_width"]*a, r["Z"] + r["half_height"]*b,
             0.25*p*q) for a, p in zip(xr, wr) for b, q in zip(xz, wz)]


def _build(d):
    """One conductor back from its description, at its frozen current."""
    current = d["total_current"]
    if d["kind"] == "Coil":
        obj = machine.Coil(d["R"], d["Z"], current=current/d["turns"],
                           turns=d["turns"], control=False)
    elif d["kind"] == "Solenoid":
        obj = machine.Solenoid(d["Rs"], d["Zsmin"], d["Zsmax"], d["Ns"],
                               current=current/d["Ns"], control=False)
    else:
        from freegs4e.shaped_coil import ShapedCoil
        obj = ShapedCoil([tuple(p) for p in d["polygon"]],
                         current=current/d["turns"], turns=d["turns"],
                         control=False)
        r = d["rule"]
        obj._points = (_rectangle_rule(r) if r["kind"] != "points"
                       else [tuple(p) for p in r["points"]])
    obj.control = False
    return obj


def build_machine(inp):
    coils = [(d["label"], _build(d)) for d in inp["conductors"]]
    wall = None
    if inp.get("wall_R"):
        wall = machine.Wall(np.asarray(inp["wall_R"], float),
                            np.asarray(inp["wall_Z"], float))
    tok = machine.Machine(coils, wall)
    tok.getCurrentsVec()         # fgsref.py WORKAROUND 1: no field without it
    return tok


# ---------------------------------------------------------------------------
# The solve
# ---------------------------------------------------------------------------

def build_equilibrium(inp, tok):
    eq = equilibrium.Equilibrium(tokamak=tok, order=int(inp["order"]),
                                 **inp["grid"])
    eq.mask_outside_limiter = None          # fgsref.py WORKAROUND 3
    eq.mask_inside_limiter = None
    eq._updatePlasmaPsi(eq.plasma_psi)
    eq._applyBoundary = fgsref._free_boundary_cached     # WORKAROUND 6
    return eq


def build_profile(inp, eq):
    fgsref.INTERPOLATING_PROFILES = True
    p = inp["profile"]
    psi_n = np.linspace(0.0, 1.0, int(p["npsi"]))
    prof = fgsref.GeneralProfile(
        Ip=float(inp["Ip"]), fvac=float(inp["fvac"]), psi_n=psi_n,
        pprime_data=p["P0"]*fgsref.pshape(psi_n, p["pa"], p["pb"]),
        ffprime_data=p["F0"]*fgsref.pshape(psi_n, p["fa"], p["fb"]),
        Raxis=1.0, Ip_logic=True)
    return prof, psi_n


def newton(eq, prof, say=print):
    """freegs4e's Picard fixed point by Jacobian-free Newton-Krylov, then
    checked by one plain Picard pass. Returns that pass's relative change."""
    from scipy.optimize import newton_krylov
    shape = eq.R.shape
    calls = [0]

    def picard(x):
        calls[0] += 1
        eq.solve(prof, psi=x.reshape(shape))
        return eq.psi().ravel()

    x0 = eq.psi().ravel()
    span = float(x0.max() - x0.min())
    started = time.perf_counter()
    from scipy.optimize import NoConvergence
    try:
        x = newton_krylov(lambda x: picard(x) - x, x0, f_tol=NEWTON_TOL*span,
                          method="lgmres", maxiter=40,
                          verbose=bool(os.environ.get("FWD_VERBOSE")))
    except NoConvergence as stopped:
        # Newton's floor is the Picard map's own round-off, which on some
        # machines sits about at the target; the check below is what decides.
        x = np.asarray(stopped.args[0], float).ravel()
    y = picard(x)
    rel = float(np.max(np.abs(y - x))/(y.max() - y.min()))
    say("Newton-Krylov: %d Picard maps, %.1f s; one Picard pass from the "
        "answer moves psi %.2e of its span" % (calls[0],
                                               time.perf_counter() - started,
                                               rel))
    if not rel < PICARD_TOL:
        raise RuntimeError("not a fixed point of freegs4e's Picard map: "
                           "%.3e" % rel)
    return rel


def answer_of(eq, prof, rel):
    psi = eq.psi()
    opt, xpt = critical.find_critical(eq.R, eq.Z, psi)
    xpt = sorted([[float(v) for v in p] for p in xpt],
                 key=lambda p: abs(p[2] - float(eq.psi_bndry)))
    return dict(psi_axis=float(eq.psi_axis), psi_bndry=float(eq.psi_bndry),
                Raxis=float(opt[0][0]), Zaxis=float(opt[0][1]),
                xpoints=xpt[:4], L=float(prof.L),
                Ip=float(np.sum(prof.jtor)*eq.dR*eq.dZ), picard_rel=rel)


def solve(stem, say=print):
    inp = json.load(open(os.path.join(INPUTS, stem + ".json")))
    tok = build_machine(inp)
    eq = build_equilibrium(inp, tok)
    with np.load(os.path.join(INPUTS, stem + "-seed.npz")) as s:
        eq._updatePlasmaPsi(np.asarray(s["plasma_psi"], float))
    prof, psi_n = build_profile(inp, eq)
    rel = newton(eq, prof, say)
    return inp, tok, eq, prof, psi_n, answer_of(eq, prof, rel)


# ---------------------------------------------------------------------------
# capture: the inputs, once, from a shipped example
# ---------------------------------------------------------------------------

def capture(stem, seed_npz, steps=8, say=print):
    """inputs/STEM.json from examples/STEM.toml's currents and I_p and
    fgsref.py's case table; inputs/STEM-seed.npz by continuation from an
    fgsref.py answer.

    THE SEED IS A freegs4e EQUILIBRIUM, NEVER MEQ's. The fgsref.py answer
    given is freegs4e's equilibrium of the same machine at the currents its
    inverse solve chose; the coil currents are then moved to the file's in
    `steps` equal steps, Newton at each, and the last answer is the seed.
    Where the two current sets are close one step would do."""
    import tomllib
    case = fgs_case(stem)
    is_shaped = stem.endswith("-shaped")
    cfg = tomllib.load(open(os.path.join(EXAMPLES, stem + ".toml"), "rb"))
    total = {c["Name"]: float(c["Current"]) for c in cfg["coils"]}

    tok = case["make"]()
    rects = {}
    if is_shaped:
        # THE RECTANGLES shaped.py BUILT THE COILS ON, which are the native
        # machine's flattened and shrunk -- not the shaped machine's own
        # flattened again, whose extents come back off the polygon rounded.
        import shaped
        flat = conductors.flatten(tok)
        conductors.shrink_to_fit(flat)
        rects = {c["label"]: c for c in flat}
        tok, _ = shaped.shaped_machine(tok, half=conductors.DEFAULT_HALF)
    objs = _flat_objects(tok)
    labels = [l for l, _ in objs]
    if sorted(labels) != sorted(total):
        raise SystemExit("%s: the file's coils %s are not the machine's %s"
                         % (stem, sorted(total), sorted(labels)))

    P0, F0 = fgsref.split_amplitudes(case["frac_p"], case["R0"])
    inp = dict(
        stem=stem, reference=ref_name(stem),
        machine=case["machine"],
        conductor_model="shaped" if is_shaped else "filament",
        notes=case["notes"],
        grid={k: (int(v) if k in ("nx", "ny") else float(v))
              for k, v in case["grid"].items()},
        order=int(case["order"]),
        Ip=float(cfg["source"]["PlasmaCurrent"]), fvac=float(case["fvac"]),
        profile=dict(npsi=int(fgsref.NPSI), P0=float(P0), F0=float(F0),
                     frac_p=float(case["frac_p"]), R0=float(case["R0"]),
                     pa=float(case["pa"]), pb=float(case["pb"]),
                     fa=float(case["fa"]), fb=float(case["fb"])),
        conductors=[_describe(l, o, total[l], rects.get(l)) for l, o in objs],
        wall_R=[] if tok.wall is None else [float(v) for v in tok.wall.R],
        wall_Z=[] if tok.wall is None else [float(v) for v in tok.wall.Z],
        design=dict(
            xpoints=[[float(v) for v in p] for p in case["xpoints"]],
            isoflux=[[float(v) for v in p] for p in case["isoflux"]],
            R0=float(case["R0"]), Ip=float(case["Ip"]),
            fvac=float(case["fvac"]), frac_p=float(case["frac_p"]),
            pa=float(case["pa"]), pb=float(case["pb"]),
            fa=float(case["fa"]), fb=float(case["fb"]),
            seed_paxis=float(case["seed_paxis"]),
            limiter=None if case["limiter"] is None
            else [[float(v) for v in p] for p in case["limiter"]]),
        answers={},
    )
    if case["limiter"] is not None:
        raise SystemExit("%s: a limiter is not carried by these inputs" % stem)

    # The machine back from its description reproduces the file's totals.
    back = {c["label"]: c["current"]
            for c in conductors.flatten(build_machine(inp))}
    worst = max(abs(back[k] - total[k])/max(abs(total[k]), 1e-300)
                for k in total)
    if worst > 1e-14:
        raise SystemExit("%s: currents do not round-trip: %.2e" % (stem, worst))

    # Continuation from the fgsref.py answer's currents to the file's.
    with np.load(seed_npz, allow_pickle=True) as s:
        start = {str(l): float(c) for l, c in zip(s["coil_labels"],
                                                   s["coil_currents"])}
        plasma = np.asarray(s["plasma_psi"], float)
        R0s, Z0s = np.asarray(s["R"], float), np.asarray(s["Z"], float)
    say("%s: seeded from %s, psi_axis there %.6e" % (stem, seed_npz,
                                                      float(np.load(seed_npz)["psi_axis"])))
    tok = build_machine(inp)
    eq = build_equilibrium(inp, tok)
    if R0s.ndim == 2:
        R0s, Z0s = R0s[:, 0], Z0s[0, :]
    if plasma.shape != eq.R.shape or abs(R0s[0] - eq.R[0, 0]) > 1e-12:
        raise SystemExit("%s: the seed is on another grid" % stem)
    eq._updatePlasmaPsi(plasma)
    prof, _ = build_profile(inp, eq)
    objs = [(d["label"], c) for d, (_, c) in zip(inp["conductors"], tok.coils)]
    for k in range(1, steps + 1):
        t = k/steps
        for (label, c), d in zip(objs, inp["conductors"]):
            target = (1.0 - t)*start[label] + t*d["total_current"]
            c.current = target/(d["Ns"] if d["kind"] == "Solenoid"
                                else d["turns"])
        tok.getCurrentsVec()
        newton(eq, prof, lambda *a: None)
        say("  continuation %d/%d: psi_axis %.6e" % (k, steps,
                                                     float(eq.psi_axis)))
    os.makedirs(INPUTS, exist_ok=True)
    np.savez_compressed(os.path.join(INPUTS, stem + "-seed.npz"),
                        plasma_psi=eq.plasma_psi.astype(np.float32))
    inp["seed"] = dict(file=stem + "-seed.npz",
                       made_from="continuation in the coil currents from "
                                 "fgsref.py's inverse answer under %s"
                                 % freegs4e_version()[0],
                       precision="float32: a seed selects the basin")
    with open(os.path.join(INPUTS, stem + ".json"), "w") as f:
        json.dump(inp, f, indent=1)
        f.write("\n")
    say("wrote inputs/%s.json and inputs/%s-seed.npz" % (stem, stem))


# ---------------------------------------------------------------------------
# solve: the reference, in fgsref.py's format
# ---------------------------------------------------------------------------

def write_reference(stem, inp, tok, eq, prof, psi_n, ans, outdir):
    psi = eq.psi()
    L = ans["L"]
    p = inp["profile"]
    pp = L*p["P0"]*fgsref.pshape(psi_n, p["pa"], p["pb"])
    ff = L*p["F0"]*fgsref.pshape(psi_n, p["fa"], p["fb"])
    opt, xpt = critical.find_critical(eq.R, eq.Z, psi)
    lcfs, _ = fgsref.lcfs_from_rays(eq, opt, psi, ans["psi_axis"],
                                    ans["psi_bndry"], 512)
    shape = fgsref.shape_params(lcfs[:, 0], lcfs[:, 1])
    flat = conductors.flatten(tok)
    conductors.shrink_to_fit(flat)
    d = inp["design"]
    name = ref_name(stem)
    npz = os.path.join(outdir, name + ".npz")
    np.savez(
        npz, R=eq.R[:, 0].astype(float), Z=eq.Z[0, :].astype(float),
        psi=psi.astype(float), plasma_psi=eq.plasma_psi.astype(float),
        coil_psi=(psi - eq.plasma_psi).astype(float),
        psi_axis=np.float64(ans["psi_axis"]),
        psi_bndry=np.float64(ans["psi_bndry"]),
        psi_n=psi_n, pprime=pp, ffprime=ff,
        pprime_tabulated=pp, ffprime_tabulated=ff,
        fvac=np.float64(inp["fvac"]), Ip=np.float64(ans["Ip"]),
        Raxis=np.float64(ans["Raxis"]), Zaxis=np.float64(ans["Zaxis"]),
        order=np.int64(inp["order"]),
        machine=np.array(inp["machine"]),
        conductor_model=np.array(inp["conductor_model"]),
        wall_R=np.asarray(inp["wall_R"], float),
        wall_Z=np.asarray(inp["wall_Z"], float),
        xpoints=(np.atleast_2d(xpt).astype(float) if len(xpt)
                 else np.zeros((0, 3))),
        **conductors.to_arrays(flat),
        design_xpoints=np.array(d["xpoints"], float).reshape(-1, 2),
        design_isoflux=np.array(d["isoflux"], float).reshape(-1, 4),
        design_R0=np.array(d["R0"]), design_Ip=np.array(d["Ip"]),
        mode=np.array("forward: inputs/%s.json" % stem),
    )
    rec = dict(name=name, mode="forward", inputs="inputs/%s.json" % stem,
               freegs4e=freegs4e_version()[0], notes=inp["notes"],
               machine=inp["machine"], conductor_model=inp["conductor_model"],
               profile_shape=dict(pprime="P0*(1-psi_n**%g)**%g"
                                  % (p["pa"], p["pb"]),
                                  ffprime="F0*(1-psi_n**%g)**%g"
                                  % (p["fa"], p["fb"])),
               spline_smoothing_pprime=0.0, spline_smoothing_ffprime=0.0,
               design=d, grid=inp["grid"], order=inp["order"],
               xpoints=[[float(v) for v in row] for row in np.atleast_2d(xpt)]
               if len(xpt) else [],
               **{k: v for k, v in ans.items() if k != "xpoints"},
               **shape)
    with open(os.path.join(outdir, name + ".json"), "w") as f:
        json.dump(rec, f, indent=2, sort_keys=True)
    return npz


def _stems(args):
    if args:
        return args
    return sorted(s[:-len(".json")] for s in os.listdir(INPUTS)
                  if s.endswith(".json"))


def main():
    argv = sys.argv[1:]
    if not argv:
        raise SystemExit(__doc__)
    cmd, args = argv[0], argv[1:]
    version, where = freegs4e_version()
    print("%s, from %s" % (version, where), flush=True)
    if cmd == "capture":
        if "--seed-from" not in args:
            raise SystemExit("capture needs --seed-from FGSREF.npz")
        i = args.index("--seed-from")
        seed = args[i + 1]
        del args[i:i + 2]
        steps = 8
        if "--steps" in args:
            i = args.index("--steps")
            steps = int(args[i + 1])
            del args[i:i + 2]
        for stem in args:
            capture(stem, seed, steps)
        return
    outdir = benchpaths.out("forward")
    failed = []
    for stem in _stems(args):
        print("== %s" % stem, flush=True)
        inp, tok, eq, prof, psi_n, ans = solve(stem)
        span = ans["psi_axis"] - ans["psi_bndry"]
        print("   psi_axis %.12e  psi_bndry %.12e  axis ( %.6f, %+.6f )"
              % (ans["psi_axis"], ans["psi_bndry"], ans["Raxis"],
                 ans["Zaxis"]))
        for x in ans["xpoints"][:2]:
            print("   X-point ( %.6f, %+.6f ) psi %.12e" % tuple(x))
        if cmd == "solve":
            print("   wrote %s" % write_reference(stem, inp, tok, eq, prof,
                                                  psi_n, ans, outdir))
        elif cmd == "record":
            path = os.path.join(INPUTS, stem + ".json")
            stored = json.load(open(path))
            stored.setdefault("answers", {})[version] = ans
            with open(path, "w") as f:
                json.dump(stored, f, indent=1)
                f.write("\n")
            print("   recorded under %s" % version)
        elif cmd == "check":
            for other, a in sorted(inp.get("answers", {}).items()):
                worst = max(abs(ans[k] - a[k]) for k in ("psi_axis",
                                                          "psi_bndry"))/abs(span)
                ok = worst < CHECK_TOL
                print("   against %s: %.2e of the span %s"
                      % (other, worst, "ok" if ok else "DIFFERS"))
                if not ok:
                    failed.append((stem, other, worst))
            if not inp.get("answers"):
                print("   nothing recorded to check against")
        else:
            raise SystemExit("unknown command %s" % cmd)
    if failed:
        raise SystemExit("differs: %s" % failed)


if __name__ == "__main__":
    main()
