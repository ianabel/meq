"""The two free functions of the analytic fixed-boundary cases, as polynomials in Psi.

MEQ's normalised flux Psi is 1 on the magnetic axis and 0 on Gamma.  Each case
prescribes the PRESSURE and the SQUARE OF g = R B_phi as polynomials in Psi,

    p( Psi )   = p_ax Psi ( ( 1 + w ) - w Psi ),           p( 0 ) = 0, p( 1 ) = p_ax
    g^2( Psi ) = g_e^2 + 2 int_0^Psi G( s ) ds,            G( Psi ) = G_e + ( G_ax - G_e ) Psi

so that the two tables MEQ reads,

    P( Psi ) = dp/dPsi       = p_ax ( ( 1 + w ) - 2 w Psi )
    G( Psi ) = g dg/dPsi     = G_e + ( G_ax - G_e ) Psi,

are BOTH LINEAR IN Psi.  p_ax is the axis pressure [Pa], w its shape (w = -1 is
p_ax Psi^2, w = 0 is p_ax Psi, w = 1 is p_ax Psi( 2 - Psi )), G_e and G_ax are
g dg/dPsi on Gamma and on the axis [T^2 m^2 per unit Psi] and g_e is g on Gamma
[T m].

WHY LINEAR, WHICH IS THE ONE DESIGN DECISION HERE.  The four codes of the
comparison interpolate a table four different ways: MEQ's meq::SplineProfile is
the cubic Hermite interpolant of ( Psi, f, f' ); CHEASE (through
tools/chease-benchmark/convert_chease.py) and ECOM (through its driver) are
handed a not-a-knot or FMM-end cubic spline resampled from the table; and NICE
interpolates its table LINEARLY in psi_N.  A linear function is reproduced
EXACTLY by all four, so the four codes are handed one source to the last digit
of the table and no code carries an interpolation error the others do not.  A
cubic would be exact for the first three and not for NICE, whose linear
interpolation error at its 2049 knots would then be a floor of its own.  And
a polynomial is analytic across Gamma, which keeps every code's convergence
order clean: the source has no ( Psi )^alpha edge singularity.

The tables also carry the derivative column exactly (it is a constant), and
are written to seventeen significant digits so that the table IS the
polynomial to double precision.
"""
import numpy as np


class LinearProfiles:
	"""p( Psi ), g^2( Psi ) and the two tables, from the five stated parameters."""

	def __init__(self, p_axis, w, G_edge, G_axis, g_edge):
		self.p_axis, self.w = float(p_axis), float(w)
		self.G_edge, self.G_axis, self.g_edge = float(G_edge), float(G_axis), float(g_edge)

	def params(self):
		return dict(p_axis=self.p_axis, w=self.w, G_edge=self.G_edge,
		            G_axis=self.G_axis, g_edge=self.g_edge)

	# the tables
	def P(self, Psi):
		return self.p_axis * ((1.0 + self.w) - 2.0 * self.w * np.asarray(Psi, float))

	def dP(self, Psi):
		return np.full_like(np.asarray(Psi, float), -2.0 * self.w * self.p_axis)

	def G(self, Psi):
		return self.G_edge + (self.G_axis - self.G_edge) * np.asarray(Psi, float)

	def dG(self, Psi):
		return np.full_like(np.asarray(Psi, float), self.G_axis - self.G_edge)

	# what the tables integrate to
	def p(self, Psi):
		Psi = np.asarray(Psi, float)
		return self.p_axis * Psi * ((1.0 + self.w) - self.w * Psi)

	def g2(self, Psi):
		Psi = np.asarray(Psi, float)
		return self.g_edge ** 2 + 2.0 * (self.G_edge * Psi
		                                 + 0.5 * (self.G_axis - self.G_edge) * Psi ** 2)

	def g(self, Psi):
		g2 = self.g2(Psi)
		if np.any(g2 <= 0.0):
			raise ValueError("g^2 <= 0 somewhere in [ 0, 1 ]: no toroidal field")
		return np.sqrt(g2)

	def polynomials(self):
		"""Ascending coefficients in Psi of p, g^2, P and G, for the meta file."""
		pa, w, Ge, Ga, ge = self.p_axis, self.w, self.G_edge, self.G_axis, self.g_edge
		return dict(p=[0.0, pa * (1.0 + w), -pa * w],
		            g_squared=[ge ** 2, 2.0 * Ge, Ga - Ge],
		            pprime=[pa * (1.0 + w), -2.0 * pa * w],
		            ggprime=[Ge, Ga - Ge])


class ConstantProfiles(LinearProfiles):
	"""The Solov'ev case: P and G constant, p_ax = P and w = 0."""

	def __init__(self, P, G, g_edge):
		super().__init__(P, 0.0, G, G, g_edge)


def write_table(path, Psi, value, derivative, what, note):
	"""One of MEQ's three-column tables, to seventeen significant digits."""
	abscissa = ("Three columns: Psi, value, d(value)/dPsi, ascending in Psi and\n"
	            "reaching 0 and 1 EXACTLY -- so meq::SplineProfile interpolates\n"
	            "everywhere the solve can reach and its clamp never fires.")
	with open(path, "w") as f:
		f.write(f"# {what}\n#\n")
		for line in note.strip().split("\n"):
			f.write(f"# {line}\n")
		f.write("#\n")
		for line in abscissa.split("\n"):
			f.write(f"# {line}\n")
		f.write("#\n")
		for x, v, d in zip(Psi, value, derivative):
			f.write(f"{x: .16e}  {v + 0.0: .16e}  {d + 0.0: .16e}\n")
