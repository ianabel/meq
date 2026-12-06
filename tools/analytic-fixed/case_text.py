"""The prose of each generated TOML's header: what the case is, its targets,
what MEQ reaches on it and how its branch was checked.  make_analytic_cases.py
merges TEXT[stem] into CASES[stem]; header_text.py lays it out.

Every number here is a measurement recorded in MEASUREMENTS.md M-625: the
figures at PolynomialDegree 4, RefinementLevels 1 by figures.py, the branch
checks at degree 3, RefinementLevels 0 from cold starts, and the CHEASE
comparisons at NS = NT = 96 against MEQ at degree 4, RefinementLevels 2.
Change a case and these go stale: re-measure, then edit."""

TEXT = {
	"fixed-i-st-highbeta": dict(
		why="""\
A spherical tokamak at aspect ratio 1.5, elongation 2.5 and triangularity 0.5,
at beta_t = 0.35 and beta_p = 1.75. Against the conventional machine cases it
adds a Shafranov shift of 0.435 a, which puts the magnetic axis at R = 1.161 m
against R0 = 0.9 m and packs the outer flux surfaces against the outboard
edge, and a q that rises from 1.30 on the axis to 10.0 at the 95% surface.
beta_N = 8.5 is beyond any ideal-MHD stability limit: this is a numerical
stress case and makes no claim to be a stable equilibrium.""",
		targets="""\
beta_t = 0.35, beta_p = 1.75, q on the axis = 1.3, with B0 = g( Gamma )/R0 =
0.6 T. tools/analytic-fixed/figures.py defines each figure.""",
		achieved="""\
psi_ax 0.081307036 Wb/rad, magnetic axis at R = 1.161041 m
beta_t 0.34995, beta_p 1.74993, beta_N 8.517 (% m T/MA), I_p 1.47915 MA
q on the axis 1.3002, q95 9.977, q monotone
Shafranov shift ( R_axis - R0 )/a = 0.4351""",
		branch="""\
MEQ reaches one answer from PsiAxis and the bump's Amplitude scaled by 0.2,
0.5, 2 and 5 as well as from the values below: at PolynomialDegree 3 and
RefinementLevels 0 the five cold starts give psi_ax = 0.0813069410039146
Wb/rad with a spread of 1.4e-16 Wb/rad, in 6 or 7 Newton steps. CHEASE, posed
from -meta.json's curve and polynomials, converges to the same equilibrium: at
NS = NT = 96 its psi_ax is 0.0813070472 against MEQ's 0.0813070363 at degree 4
and two refinements, 1.3e-7 apart, with CHEASE's own NS = 64 to 96 step 8.5e-8
(MEASUREMENTS.md M-625)."""),

	"fixed-j-shaped-highbetap": dict(
		why="""\
A conventional-aspect-ratio tokamak shaped hard: aspect ratio 3, elongation
2.2 and triangularity 0.7, at beta_p = 1.75. At delta = 0.7 the Miller curve
turns through its upper and lower tips with a radius of curvature of about
0.1 m against a = 0.6 m, which is the corner a conformal map or a flux
coordinate system has to resolve. The plasma is otherwise moderate: beta_t
0.062, a shift of 0.177 a, and q rising from 1.5 on the axis to 5.0 at the
95% surface.""",
		targets="""\
beta_p = 1.75, q on the axis = 1.5, q95 = 5.0, with B0 = g( Gamma )/R0 =
2.0 T. tools/analytic-fixed/figures.py defines each figure.""",
		achieved="""\
psi_ax 0.307505813 Wb/rad, magnetic axis at R = 1.906226 m
beta_t 0.06237, beta_p 1.74996, beta_N 3.955 (% m T/MA), I_p 1.89228 MA
q on the axis 1.4999, q95 4.9998, q monotone
Shafranov shift ( R_axis - R0 )/a = 0.1770""",
		branch="""\
MEQ reaches one answer from PsiAxis and the bump's Amplitude scaled by 0.2,
0.5, 2 and 5 as well as from the values below: at PolynomialDegree 3 and
RefinementLevels 0 the five cold starts give psi_ax = 0.307505810417774 Wb/rad
with a spread of 6.5e-14 Wb/rad, in 4 to 7 Newton steps. CHEASE, posed from
-meta.json's curve and polynomials, converges to the same equilibrium: at NS =
NT = 96 its psi_ax is 0.3075058132 against MEQ's 0.3075058133 at degree 4 and
two refinements, 1.3e-10 apart, at the ten digits CHEASE's EQDSK carries
(MEASUREMENTS.md M-625)."""),

	"fixed-k-negtri-beta1": dict(
		why="""\
The beta ~ 1 negative-triangularity tokamak of Gaur, Abel, Dickinson & Dorland,
J. Plasma Phys. 89 (2023) 905890112, on their Miller boundary (their table 2,
delta = -0.4), with profiles tuned to their high-beta case. Their local beta
is 0.77 at rho = 0.5; here that gives beta_t = 0.43, a shift of 0.432 a, and a
field on the axis depressed to g/R = 0.506 T against the vacuum 0.805 T at
R0. beta_N = 20 is far beyond any ideal-MHD limit. The paper studies this
equilibrium for microstability, and this case makes no claim that it is a
stable operating point.

THE TARGETS ARE NOT ALL MET. Their equilibria are VMEC's, from profiles in
the toroidal flux (their eq (2.8)), and they are monotone in q. MEQ's
profiles here are the five-parameter linear family, and that family:
  - meets their table 3's beta( rho = 0.5 ) = 0.77 and beta( rho = 0.8 ) =
    0.45 together with table 1's q0 = 1.6 and Phi( Gamma ) = 1.0 T m^2 only
    with a paramagnetic edge current, G_e > 0, and q falling to 0.82 at the
    95% surface;
  - with q95 = 2.04 added as a fifth target, stalls at beta( 0.5 ) = 0.83,
    beta( 0.8 ) = 0.40 and q95 = 1.88.
Neither is their equilibrium. This case keeps beta( 0.5 ), q0, Phi( Gamma )
and q95 = 2.04 and drops beta( rho = 0.8 ). 2.04 is their eq (2.8) q at
rho = 0.95; at Psi_N = 0.95, the q95 below, their profile gives 2.07. The
case then reaches beta( rho = 0.8 ) = 0.34 against their 0.45, and q is NOT
monotone: 1.60 on the axis, a minimum of 1.10 near Psi_N = 0.43, 2.04 at the
95% surface. q exceeds one everywhere.

beta( rho ) is THEIR definition, eqs (2.10)-(2.11), with
rho = sqrt( Phi/Phi( Gamma ) ) and B_N taken from the area the Miller curve
actually encloses, 1.4394 m^2 (a_N = 0.6769 m, B_N = 0.6946 T). The paper
quotes a_N = 0.684 m and B_N = 0.681 T, which are the numbers for the
delta = 0 ellipse. At B_N = 0.681 T every beta( rho ) below is 4.0% higher
(refs/Refs.md has the arithmetic).""",
		targets="""\
beta( rho = 0.5 ) = 0.77, q on the axis = 1.6, Phi( Gamma ) = 1.0 T m^2,
q95 = 2.04; beta( rho = 0.8 ) = 0.45 is NOT a target (above). The paper
states no vacuum field; g_e is free and lands at 1.288 T m, B0 = 0.805 T.""",
		achieved="""\
psi_ax 0.117283285 Wb/rad, magnetic axis at R = 1.859206 m
beta( rho = 0.5 ) 0.7705, beta( rho = 0.8 ) 0.3406 (0.8015 and 0.3543 at
B_N = 0.681 T), Phi( Gamma ) 0.99975 T m^2
beta_t 0.4320, beta_p 3.194, beta_N 20.19 (% m T/MA), I_p 1.03359 MA
q on the axis 1.6030, q_min 1.0976, q95 2.0403
Shafranov shift ( R_axis - R0 )/a = 0.4320""",
		branch="""\
MEQ reaches one answer from PsiAxis and the bump's Amplitude scaled by 0.2,
0.5, 2 and 5 as well as from the values below: at PolynomialDegree 3 and
RefinementLevels 0 the five cold starts give psi_ax = 0.117281534676804 Wb/rad
with a spread of 7.8e-13 Wb/rad, in 6 or 7 Newton steps. CHEASE's nonlinear
iteration does not converge on this case. NICE's p1 elements converge towards
MEQ's answer: they are 1.2e-4 from MEQ's 0.1172832854 (degree 4, two
refinements) at a maximum triangle area of 6.25e-5 m^2, and that gap shrinks
5.9-fold from the previous area (MEASUREMENTS.md M-625)."""),

	"fixed-l-soloviev-st": dict(
		why="""\
Cerfon & Freidberg's spherical-tokamak Solov'ev equilibrium at their NSTX-like
shape (eps = 0.78, kappa = 2, delta = 0.35), driven to high beta by A = -0.52,
the value HDG-GS-2 section 4.1 uses for its NSTX case. It is the exact
companion of fixed-i: the same regime of aspect ratio, elongation, shift and
beta, with an answer every code can be scored against in absolute terms.""",
		achieved="""\
psi_ax 0.2118306810 Wb/rad at PolynomialDegree 4, RefinementLevels 1, 4.5e-10
from the exact value (MEASUREMENTS.md M-625 has the ladders)
beta_t 0.4262, beta_p 2.8022, I_p 1.99909 MA, shift/a 0.4073
q on the axis 0.683, below one, which is a property of this Solov'ev at
q* = 2; q95 8.74, and q 27.8 at the 99.5% surface"""),
}
