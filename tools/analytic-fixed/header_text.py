"""The explanatory header of each generated TOML, in the house style of
tools/freegs4e-benchmark/make_case.py's: what the case is, why it is in the
comparison, what is exact, what MEQ reaches on it and how the branch was
checked."""
import numpy as np


def _profile_block(prof):
	P0, P1 = float(prof.P(0.0)), float(prof.P(1.0))
	G0, G1 = float(prof.G(0.0)), float(prof.G(1.0))
	return f"""# THE PROFILES ARE LINEAR IN Psi, MEQ's normalised flux (1 on the axis, 0 on
# Gamma), and that is a decision about the comparison rather than the physics:
#
#     p( Psi )   = p_ax Psi ( ( 1 + w ) - w Psi )
#     g^2( Psi ) = g_e^2 + 2 int_0^Psi G,   G( Psi ) = G_e + ( G_ax - G_e ) Psi
#
#     p_ax = {prof.p_axis!r} Pa
#     w    = {prof.w!r}
#     G_e  = {prof.G_edge!r} T^2 m^2
#     G_ax = {prof.G_axis!r} T^2 m^2
#     g_e  = {prof.g_edge!r} T m
#
# so the two tables, P = dp/dPsi from {P0:.6e} on Gamma to {P1:.6e} Pa on
# the axis and G = g dg/dPsi from {G0:+.6e} to {G1:+.6e} T^2 m^2, are straight
# lines. MEQ's Hermite spline, the cubic splines CHEASE and ECOM are handed and
# NICE's piecewise-linear table all reproduce a straight line EXACTLY, so the
# four codes solve one source to the last digit; and a polynomial is analytic
# across Gamma, so no code's order is capped at the edge. g on the axis is
# {float(prof.g(1.0)):.6f} T m against {prof.g_edge:.6f} on Gamma. P does not
# vanish on Gamma, so this is not the trivial branch of CLAUDE.md's Traps
# section."""


def _block(text):
	if not text:
		return "#\n# (not yet measured)"
	return "\n".join("# " + line if line else "#" for line in text.strip("\n").split("\n"))


def header(stem, spec, extra, prof, psi_ax, psi_note, R0, a, kappa):
	title = spec["title"]
	top = f"""# {title}: {stem}
#
#     meq ../../source/examples/{stem}.toml
#
# GENERATED -- edit tools/analytic-fixed/make_analytic_cases.py, not this file,
# and re-run it. MEASUREMENTS.md M-625 has what each code reports on it.
#"""
	tail = f"""#
# WHAT THIS FILE DOES NOT CARRY: no conductors, no exterior coupling, no
# X-point, no limiter and no plasma-current border. Gamma is the plasma edge
# and the problem is one Dirichlet problem with psi = 0 on it, which is what
# the four codes of the comparison (MEQ, CHEASE, ECOM, NICE) can all be handed
# identically: the MXH curve below and the two tables beside this file. The
# -meta.json beside it carries the same curve and the same two polynomials for
# their drivers."""
	if spec["kind"] == "miller":
		delta = spec["delta"]
		body = f"""
# WHAT THIS IS.
{_block(spec.get('why'))}
#
# THE BOUNDARY IS A MILLER CURVE, AND A MILLER CURVE IS AN MXH CURVE EXACTLY:
#
#     R = R0 + a cos( t + arcsin( delta ) sin t ),   Z = Z0 + kappa a sin t
#
#     R0 {R0} m   a {a} m   aspect {R0 / a:.4f}   kappa {kappa}   delta {delta}
#
# is MXH with s_1 = arcsin( delta ) = {float(np.arcsin(delta))!r} and every other
# coefficient zero, which is what [boundary.shape] says. There is no fit: the
# curve below IS the stated shape, to every digit.
#
{_profile_block(prof)}
#
# THE TARGETS, which the five numbers above were tuned to by
# tools/analytic-fixed/tune.py with MEQ in the loop:
#
{_block(spec['targets'])}
#
# WHAT MEQ REACHES ON THEM (tools/analytic-fixed/figures.py on MEQ's answer at
# PolynomialDegree 4, RefinementLevels 1; figures.py has the definitions and
# MEASUREMENTS.md M-625 the runs):
#
{_block(spec.get('achieved'))}
#
# psi_ax IS AN UNKNOWN. [source] PsiAxis and the bump's Amplitude below are a
# starting value, written to three digits so that nothing reads them as an
# answer.
#
# THE BRANCH.
{_block(spec.get('branch'))}"""
	else:
		ph = extra["physical"]
		cf = extra["cf"]
		body = f"""
# WHAT THIS IS.
{_block(spec.get('why'))}
#
# THE EXACT SOLUTION. Cerfon & Freidberg, Phys. Plasmas 17 (2010) 032502, eq (8)
# with their seven smooth-surface constraints, eq (10), at
#
#     eps = {spec['eps']}   kappa = {spec['kappa']}   delta = {spec['delta']}   A = {spec['A']}
#
# (alpha = arcsin( delta ) in their eq (11); tests/analytic/Soloviev.hpp says
# why), scaled to R0 = {R0} m and to C&F's q* = {spec['qstar']} with the vacuum
# field B0 = {spec['B0']} T at R0 (their eq (18)):
#
#     psi_MEQ( R, Z ) = -Psi0 psi_CF( R/R0, Z/R0 ),   Psi0 = {ph['Psi0']!r} Wb/rad
#     c_1..c_7 = {', '.join(f'{v:.15e}' for v in cf.c[:3])},
#                {', '.join(f'{v:.15e}' for v in cf.c[3:5])},
#                {', '.join(f'{v:.15e}' for v in cf.c[5:])}
#
# THE ANSWER EVERY CODE IS SCORED AGAINST:
#
#     psi_ax = {ph['psi_ax']!r} Wb/rad      EXACT
#     R_axis = {ph['R_axis']!r} m
#
# found by Newton on the closed form's own psi_x and psi_xx, to round-off.
# [source] PsiAxis and the bump's Amplitude below are that number.
#
# C&F's figures of merit for it, by quadrature over the exact surface:
# beta_p {ph['beta_p']:.4f}, beta_t {ph['beta_t']:.4f}, beta {ph['beta']:.4f},
# shift/a {ph['shift_over_a']:.4f}. C&F's Table I has the same shape at A = 0 as
# beta_p 1.07, beta_t 0.16 and shift/a 0.34, which soloviev_cf.py reproduces
# as 1.065, 0.162 and 0.344: the check that the closed form is transcribed
# right.
#
# THE BOUNDARY IS THE psi = 0 CONTOUR OF THE CLOSED FORM, written as MXH. Its
# R0, a and kappa are EXACT -- the contour passes through ( R0( 1 +- eps ), 0 )
# with a vertical tangent and through ( R0( 1 - delta eps ), kappa eps R0 ) with
# a horizontal one, by C&F's own constraints -- and up-down symmetry makes
# every cosine coefficient zero. The {spec['harmonics']} sines are the discrete
# sine transform of tR( t ) - t on the contour, found to round-off by
# continuation in t. The curve below lies {extra['distance']:.1e} m from the
# exact contour at its worst, measured as |psi|/|grad psi| on 20001 of its
# points, so the closed form's psi_ax is this file's to that order.
#
# THE INBOARD FIELD IS WEAK. A < 0 makes the toroidal current density negative
# for R < 0.585 R0, and the closed form has a saddle of psi 0.069 R0 inboard of
# the inner equatorial point, where psi exceeds its value on Gamma by 0.5% of
# psi_ax; C&F's equilibrium limit, where that saddle reaches Gamma, is at
# A = -0.7317 for this shape. Nothing in the fixed-boundary problem sees the
# saddle, but the smallest |grad psi| on the outer surfaces falls to 0.18 of
# its value at mid-radius and q rises steeply towards Gamma (below), which is
# the stress this case adds to the comparison.
#
# THE PROFILES ARE THE SOLOV'EV CONSTANTS. mu0 dp/dpsi = Psi0 ( 1 - A )/R0^4 and
# g dg/dpsi = Psi0 A/R0^2, so in MEQ's normalised tables
#
#     P = psi_ax dp/dpsi    = {ph['P']!r} Pa
#     G = psi_ax g dg/dpsi  = {ph['G']!r} T^2 m^2
#
# both constant, which every code's interpolation reproduces exactly. g on
# Gamma is R0 B0 = {ph['g_at_gamma']} T m and p on Gamma is zero.
#
# WHAT MEQ REACHES (MEASUREMENTS.md M-625):
#
{_block(spec.get('achieved'))}"""
	return top + body + "\n" + tail + "\n"
