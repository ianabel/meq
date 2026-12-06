"""Four analytic fixed-boundary cases for the four-code comparison: TOML, tables, meta.

    V=tools/freegs4e-benchmark/venv/bin/python
    $V tools/analytic-fixed/make_analytic_cases.py                # all four, into examples/
    $V tools/analytic-fixed/make_analytic_cases.py -o DIR STEM    # one, elsewhere

WHY THESE EXIST.  examples/fixed-{a,d,e,f,g,h}-*.toml are machine equilibria
re-posed from freegs4e, and every one of them is gently shaped and at modest
beta -- conditions under which a flux-aligned code (CHEASE) or a conformal map
(ECOM) is at its best.  These four are chosen to stress exactly what those
designs find hard, while staying smooth enough that every code's convergence
order is clean:

  fixed-i-st-highbeta      a spherical tokamak, aspect ratio 1.5, kappa 2.5,
                           delta 0.5, beta_t and beta_p high: the axis crowds
                           the outboard edge
  fixed-j-shaped-highbetap a conventional tokamak, aspect ratio 3, kappa 2.2,
                           delta 0.7, beta_p ~ 1.7: a corner-like tip of
                           curvature radius 0.1 m and a large shift
  fixed-k-negtri-beta1     the beta ~ 1 negative-triangularity equilibrium of
                           Gaur, Abel, Dickinson & Dorland, J. Plasma Phys. 89
                           (2023) 905890112, on their Miller boundary, with
                           analytic profiles tuned to their high-beta case
  fixed-l-soloviev-st      Cerfon & Freidberg's up-down symmetric high-beta
                           NSTX Solov'ev equilibrium: an EXACT solution, so
                           psi_ax is known in closed form and every code's
                           error is absolute

WHAT IS EXACT, AND WHERE IT COMES FROM.

  * THE BOUNDARY IS AN MXH CURVE IN ALL FOUR, written to every digit in both
    the TOML and the meta file.  A Miller curve
        R = R0 + a cos( t + arcsin( delta ) sin t ),  Z = Z0 + kappa a sin t
    IS an MXH curve with s_1 = arcsin( delta ) and every other coefficient
    zero, so the three Miller cases carry no fit at all.  The Solov'ev
    boundary is the psi = 0 contour of the closed form, whose MXH constants
    are exact (soloviev_cf.py says why) and whose 36 sine harmonics are the
    discrete sine transform of a contour found to round-off: the curve the
    codes are handed is 7e-15 m from the exact contour (measured).
  * THE PROFILES ARE LINEAR IN Psi (profiles.py), so every code's table
    interpolation -- Hermite, two cubic splines and NICE's piecewise-linear
    one -- reproduces them exactly, and they are analytic across Gamma.
  * psi_ax OF THE SOLOV'EV CASE is closed form; for the other three it is an
    unknown, and the [source] PsiAxis below is a starting value.

THE PARAMETERS ARE THE CASES DICTIONARY BELOW, AND NOTHING ELSE.  For the three
Miller cases p_ax, w, G_e, G_ax and g_e were tuned by tune.py, with MEQ in the
loop, to the targets each entry states; the tuned values are written here to
every digit tune.py printed, so this script reproduces the files exactly
without running anything.  `achieved` is what figures.py measured on MEQ's
answer (MEASUREMENTS.md M-625) and is quoted in each TOML's header, not used.
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "freegs4e-benchmark"))
sys.path.insert(0, os.path.join(HERE, ".."))

import meqpaths                                                   # noqa: E402
from profiles import LinearProfiles, ConstantProfiles, write_table  # noqa: E402
from make_case import choose_mesh, PAD, KEPT_FRACTION             # noqa: E402
from case_text import TEXT                                        # noqa: E402

MU0 = 4.0e-7 * np.pi
KNOTS = 201          # table knots, uniform in Psi; ECOM's driver takes <= 250

CASES = {
	"fixed-i-st-highbeta": dict(
		kind="miller", R0=0.9, Z0=0.0, a=0.6, kappa=2.5, delta=0.5,
		profiles=dict(p_axis=1.023e5, w=0.0317, G_edge=-0.00577, G_axis=-0.0958,
		              g_edge=0.54),
		psi_axis_start=8.13e-2, elements=1500,
		title="A HIGH-BETA SPHERICAL TOKAMAK"),
	"fixed-j-shaped-highbetap": dict(
		kind="miller", R0=1.8, Z0=0.0, a=0.6, kappa=2.2, delta=0.7,
		profiles=dict(p_axis=2.254e5, w=0.0, G_edge=-0.3304, G_axis=-0.1745,
		              g_edge=3.6),
		psi_axis_start=3.08e-1, elements=1500,
		title="A STRONGLY SHAPED CONVENTIONAL TOKAMAK AT HIGH beta_p"),
	"fixed-k-negtri-beta1": dict(
		kind="miller", R0=1.6, Z0=0.0, a=0.6, kappa=1.3, delta=-0.4,
		profiles=dict(p_axis=1.771e5, w=0.504, G_edge=-0.5076, G_axis=-0.2672,
		              g_edge=1.288),
		psi_axis_start=1.17e-1, elements=1500,
		title="A beta ~ 1 NEGATIVE-TRIANGULARITY TOKAMAK (GAUR ET AL. 2023)"),
	"fixed-l-soloviev-st": dict(
		kind="soloviev", eps=0.78, kappa=2.0, delta=0.35, A=-0.52,
		R0=0.85, B0=1.0, qstar=2.0, harmonics=36, elements=1500,
		title="AN EXACT HIGH-BETA SPHERICAL-TOKAMAK SOLOV'EV EQUILIBRIUM",
		targets="Cerfon & Freidberg's NSTX shape at q* = 2, A = -0.52"),
}
for _stem, _text in TEXT.items():
	CASES[_stem].update(_text)


# --------------------------------------------------------------------------
def shape_of(spec):
	"""( R0, Z0, a, kappa, cos, sin, extra ) of the case's MXH curve."""
	if spec["kind"] == "miller":
		return (spec["R0"], spec["Z0"], spec["a"], spec["kappa"],
		        [0.0], [float(np.arcsin(spec["delta"]))], {})
	from soloviev_cf import CerfonFreidberg, physical
	cf = CerfonFreidberg(spec["eps"], spec["kappa"], spec["delta"], spec["A"])
	sines, _ = cf.mxh_sines(spec["harmonics"])
	R0 = spec["R0"]
	extra = dict(cf=cf, sines=sines,
	             physical=physical(cf, R0, spec["B0"], spec["qstar"], sines),
	             distance=cf.mxh_distance(sines) * R0)
	return (R0, 0.0, spec["eps"] * R0, spec["kappa"],
	        [0.0], [float(v) for v in sines], extra)


def profiles_of(spec, extra):
	if spec["kind"] == "miller":
		if any(v is None for v in spec["profiles"].values()):
			raise ValueError("this case's profiles have not been tuned yet")
		return LinearProfiles(**spec["profiles"])
	ph = extra["physical"]
	return ConstantProfiles(ph["P"], ph["G"], ph["g_at_gamma"])


def wrap(values, per_line=4):
	items = [f"{v: .16e}" for v in values]
	rows = [", ".join(items[i:i + per_line]) for i in range(0, len(items), per_line)]
	return "[\n\t" + ",\n\t".join(rows) + "\n]"


def build(stem, outdir, spec=None, psi_axis_start=None, flux_surfaces=False,
          grid=129):
	spec = dict(CASES[stem] if spec is None else spec)
	R0, Z0, a, kappa, cos, sin, extra = shape_of(spec)
	prof = profiles_of(spec, extra)
	os.makedirs(outdir, exist_ok=True)

	if spec["kind"] == "soloviev":
		psi_ax = extra["physical"]["psi_ax"]
		psi_note = "EXACT"
	else:
		psi_ax = psi_axis_start if psi_axis_start is not None else spec["psi_axis_start"]
		if psi_ax is None:
			raise ValueError("no starting psi_ax for this case")
		psi_note = "a starting value"

	# ---- the tables -------------------------------------------------------
	Psi = np.linspace(0.0, 1.0, KNOTS)
	note = (f"{stem}: generated by tools/analytic-fixed/make_analytic_cases.py.\n"
	        f"Analytic: LINEAR in MEQ's normalised flux Psi (1 on the axis, 0\n"
	        f"on Gamma), so every interpolant reproduces it exactly; see\n"
	        f"tools/analytic-fixed/profiles.py.  Parameters:\n"
	        + "\n".join(f"  {k} = {v!r}" for k, v in prof.params().items()) + "\n"
	        f"The value column is d/dPsi, NOT d/dpsi: one factor of\n"
	        f"dpsi/dPsi = psi_ax apart.  meq::NormalisedMHDSource divides by\n"
	        f"psi_ax itself, and psi_ax is an unknown of the solve.")
	pp_name, gg_name = f"{stem}-pprime.dat", f"{stem}-ggprime.dat"
	write_table(os.path.join(outdir, pp_name), Psi, prof.P(Psi), prof.dP(Psi),
	            "dp/dPsi [Pa per unit normalised flux]", note)
	write_table(os.path.join(outdir, gg_name), Psi, prof.G(Psi), prof.dG(Psi),
	            "g dg/dPsi [T^2 m^2 per unit normalised flux]", note)

	# ---- the mesh: make_case.py's sizing, so RefinementLevels is the knob ---
	nr, nz, refine, predicted = choose_mesh(spec["elements"], kappa)
	pad_r, pad_z = PAD * a, PAD * kappa * a
	box = dict(Rmin=max(1e-3, R0 - a - pad_r), Rmax=R0 + a + pad_r,
	           zmin=Z0 - kappa * a - pad_z, zmax=Z0 + kappa * a + pad_z)

	header = toml_header(stem, spec, extra, prof, psi_ax, psi_note, R0, a, kappa)
	toml = header + f"""
[mesh]
# The background the curved boundary is cut FROM. Omega_h is the union of these
# elements lying inside Gamma, so about {KEPT_FRACTION:.0%} of them survive and
# {predicted:.0f} elements are predicted here; MEASUREMENTS.md M-625 has what MEQ
# actually reported. Cells are near square, NZ/NR following the elongation.
#
# RefinementLevels IS THE SIZE KNOB AND THE REFINEMENT STUDY. Bisection of
# triangles is exact, so raising it gives a mesh NESTED in this one and the
# geometry does not move; raising NR or NZ instead changes which elements fall
# inside Gamma, which is a different problem rather than a finer one.
RMin = {box['Rmin']:.6f}
RMax = {box['Rmax']:.6f}
ZMin = {box['zmin']:.6f}
ZMax = {box['zmax']:.6f}
NR = {nr}
NZ = {nz}
RefinementLevels = {refine}

[discretisation]
PolynomialDegree = 3

[boundary]
# psi = 0 on Gamma, which is the MXH curve below and NOT the mesh's rectangle.
Type = "zero"

[boundary.shape]
# GS-2 section 3's extension technique: Omega_h is inscribed in Gamma, the
# datum is carried outward along transfer paths, and the band between them is
# continued with the SOLVED flux. Every digit is written: CHEASE, ECOM and NICE
# are posed from -meta.json's copy of this curve, and a curve rounded to ten
# decimals is a different problem (MEASUREMENTS.md M-622).
Type = "mxh"
R0 = {R0!r}
Z0 = {Z0!r}
MinorRadius = {a!r}
Elongation = {kappa!r}
CosCoefficients = {wrap(cos)}
SinCoefficients = {wrap(sin)}

{guess_block(spec, psi_ax, R0, Z0, a, kappa)}
[source]
Type = "mhd"
# dp/dPsi and g dg/dPsi against MEQ's NORMALISED flux -- one on the axis, zero
# on Gamma -- both LINEAR in Psi and written to seventeen digits with an exact
# derivative column; see the tables' own headers and
# tools/analytic-fixed/profiles.py for why linear.
PPrimeFile = "{pp_name}"
GGPrimeFile = "{gg_name}"

# psi_ax IS AN UNKNOWN OF THE SOLVE AND THIS IS ITS STARTING VALUE.
#
# Normalised = true closes the system with psi_ax - max psi = 0 in the border,
# so Psi is confined to [ 0, 1 ] BY CONSTRUCTION and the profiles are never
# evaluated off their own tables.
Normalised = true
PsiAxis = {psi_ax_start_text(spec, psi_ax)}

[solver]
NewtonMaxIterations = 40
NewtonRelativeTolerance = 1.0e-10
NewtonAbsoluteTolerance = 1.0e-14

[output]
Directory = "."
Prefix = "{stem}"
GridNR = {grid}
GridNZ = {grid}
"""
	if flux_surfaces:
		toml += ("FluxSurfaces = true\nFluxSurfaceCount = 101\nFluxAngleCount = 256\n"
		         "FluxInnerCut = 0.01\nFluxOuterCut = 0.995\n")
	path = os.path.join(outdir, f"{stem}.toml")
	open(path, "w").write(toml)

	meta = meta_of(stem, spec, extra, prof, psi_ax, R0, Z0, a, kappa, cos, sin,
	               box, nr, nz, refine, predicted, pp_name, gg_name)
	json.dump(meta, open(os.path.join(outdir, f"{stem}-meta.json"), "w"), indent=2)
	return path, meta


def psi_ax_start_text(spec, psi_ax):
	# the Solov'ev value is EXACT and written to every digit; the others are
	# starting values and are written to three, so that nothing reads them
	# as an answer
	return f"{psi_ax!r}" if spec["kind"] == "soloviev" else f"{psi_ax:.2e}"


def guess_block(spec, psi_ax, R0, Z0, a, kappa):
	return f"""# THE GUESS IS A CORE, BUILT FROM NOTHING BUT [boundary.shape] AND PsiAxis:
# a paraboloid on the curve's own ellipse (MEASUREMENTS.md M-296 for why not a
# ramp), at the axis height PsiAxis states. See the header for the branch it
# reaches and how that was checked.
[initialguess]
Type = "bump"
Amplitude = {psi_ax_start_text(spec, psi_ax)}
CentreR = {R0:.10f}
CentreZ = {Z0:.10f}
RadiusR = {a:.10f}
RadiusZ = {kappa * a:.10f}
"""


def meta_of(stem, spec, extra, prof, psi_ax, R0, Z0, a, kappa, cos, sin, box,
            nr, nz, refine, predicted, pp_name, gg_name):
	solov = spec["kind"] == "soloviev"
	meta = dict(
		stem=stem, generator="tools/analytic-fixed/make_analytic_cases.py",
		kind=spec["kind"],
		# NO freegs4e REFERENCE: convert_desc.load_case reads this as "no npz"
		reference=None,
		# psi_axis - psi_surface is what the comparison tools PRINT as the
		# reference axis flux.  For the Solov'ev case it is the closed form;
		# for the others it is MEQ's starting value and NOT an independent
		# answer -- psi_axis_is says which.
		psi_axis=float(psi_ax), psi_surface=0.0, psi_bndry=0.0, D=-float(psi_ax),
		psi_axis_is="exact (closed form)" if solov else "starting value (MEQ), not a reference",
		level=1.0,
		shape_error_m=float(extra.get("distance", 0.0)),
		minor_radius=a, R0=R0, Z0=Z0, kappa=kappa, aspect=R0 / a,
		triangularity=float(np.sin(sin[0])),
		shaping=float(max([abs(v) for v in sin[1:]] or [0.0])),
		asymmetry=float(max(abs(v) for v in cos)),
		box=dict(rmin=box["Rmin"], rmax=box["Rmax"], zmin=box["zmin"], zmax=box["zmax"]),
		nr=nr, nz=nz, refine=refine, degree=3, predicted_elements=predicted,
		pprime_at_gamma=float(prof.P(0.0)) / psi_ax,
		ggprime_at_gamma=float(prof.G(0.0)) / psi_ax,
		p_at_gamma=float(prof.p(0.0)), g_at_gamma=float(prof.g_edge),
		pprime_file=None, ggprime_file=None,
		profiles=dict(form="linear in Psi; tools/analytic-fixed/profiles.py",
		              parameters=prof.params(), polynomials=prof.polynomials()),
		targets=spec.get("targets"), achieved=spec.get("achieved"),
		units=dict(
			psi_axis="Wb/rad", psi_surface="Wb/rad", D="Wb/rad",
			pprime_at_gamma="Pa per Wb/rad -- d/dpsi, NOT the -pprime.dat value "
			                "column's d/dPsi; they differ by psi_ax",
			ggprime_at_gamma="T^2 m^2 per Wb/rad -- d/dpsi, and the same caution",
			p_at_gamma="Pa", g_at_gamma="T m", minor_radius="m", R0="m", Z0="m",
			shape_error_m="m", kappa="dimensionless", level="dimensionless",
			profiles="p_axis Pa, w dimensionless, G_edge and G_axis T^2 m^2 per "
			         "unit Psi, g_edge T m"),
		cos=[float(v) for v in cos], sin=[float(v) for v in sin])
	meta.pop("pprime_file"), meta.pop("ggprime_file")
	if solov:
		ph = extra["physical"]
		cf = extra["cf"]
		meta["soloviev"] = dict(
			eps=spec["eps"], kappa=spec["kappa"], delta=spec["delta"], A=spec["A"],
			R0=spec["R0"], B0=spec["B0"], qstar=spec["qstar"],
			c=[float(v) for v in cf.c], Psi0=ph["Psi0"], psi_ax_exact=ph["psi_ax"],
			R_axis_exact=ph["R_axis"], beta_p=ph["beta_p"], beta_t=ph["beta_t"],
			beta=ph["beta"], shift_over_a=ph["shift_over_a"],
			mxh_distance_m=extra["distance"], harmonics=spec["harmonics"],
			note="psi_MEQ( R, Z ) = -Psi0 psi_CF( R/R0, Z/R0 ); "
			     "tools/analytic-fixed/soloviev_cf.py")
	return meta


# --------------------------------------------------------------------------
def toml_header(stem, spec, extra, prof, psi_ax, psi_note, R0, a, kappa):
	from header_text import header
	return header(stem, spec, extra, prof, psi_ax, psi_note, R0, a, kappa)


def main():
	ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
	ap.add_argument("stems", nargs="*", default=sorted(CASES))
	ap.add_argument("-o", "--outdir", default=meqpaths.source("examples"))
	ap.add_argument("--grid", type=int, default=129)
	ap.add_argument("--flux-surfaces", action="store_true")
	args = ap.parse_args()
	for stem in args.stems or sorted(CASES):
		path, meta = build(stem, args.outdir, grid=args.grid,
		                   flux_surfaces=args.flux_surfaces)
		print(f"{stem:28s} {meta['nr']}x{meta['nz']} r{meta['refine']} "
		      f"~{meta['predicted_elements']:.0f} el  psi_ax {meta['psi_axis']:.6e} "
		      f"({meta['psi_axis_is']})  -> {path}")


if __name__ == "__main__":
	main()
