"""Cerfon & Freidberg's up-down symmetric Solov'ev equilibrium, in closed form.

    A. J. Cerfon and J. P. Freidberg, "One size fits all" analytic solutions to
    the Grad-Shafranov equation, Phys. Plasmas 17 (2010) 032502,
    doi:10.1063/1.3328818 (refs/CerfonFreidberg.pdf).

In C&F's normalisation R = R0 x, Z = R0 y, Psi = Psi0 psi_CF the equation is

    x d/dx( (1/x) d psi/dx ) + d^2 psi/dy^2 = ( 1 - A ) x^2 + A        (C&F 5)

and its up-down symmetric solution is their eq (8): the particular solution
x^4/8 + A( x^2 ln x/2 - x^4/8 ) plus seven Delta*-harmonic polynomials in x,
y and ln x with coefficients c_1..c_7.  The c_n are fixed by the SEVEN
smooth-surface constraints of eq (10): psi = 0 at the outer and inner
equatorial points and the high point, psi_x = 0 at the high point, and the
three curvature conditions with eq (11)'s N_1, N_2, N_3, where
alpha = arcsin( delta ) (tests/analytic/Soloviev.hpp records why it is alpha
and not delta).  C&F choose psi = 0 on the surface and psi < 0 inside.

EVERYTHING HERE IS A CLOSED FORM OR A ROOT OF ONE.  Each term is held as a list
of monomials c x^i y^j ( ln x )^l and differentiated exactly, so psi, its first
and second derivatives, the axis and the psi = 0 contour are all evaluated to
round-off with no finite difference anywhere.  `check()` measures each of the
seven constraints, Delta* psi against the right-hand side at scattered points,
and C&F's Table I figures of merit for A = 0 (beta_p 1.07, beta_t 0.16,
shift/a 0.34), which is the independent test that the transcription is right.

MEQ'S GAUGE.  psi_MEQ( R, Z ) = -Psi0 psi_CF( R/R0, Z/R0 ), positive inside and
zero on Gamma, so

    mu0 dp/dpsi = Psi0 ( 1 - A )/R0^4,      g dg/dpsi = Psi0 A/R0^2,

both constant, and the axis flux is psi_ax = Psi0 m with m = -psi_CF( axis ).
In MEQ's normalised tables ( Psi = psi/psi_ax ) the two columns are the
constants P = psi_ax dp/dpsi and G = psi_ax g dg/dpsi, which every code in the
comparison -- MEQ's Hermite spline, CHEASE's and ECOM's cubic splines and
NICE's piecewise-linear table -- reproduces exactly.
"""
import numpy as np
from scipy.optimize import brentq

MU0 = 4.0e-7 * np.pi

# ---- the terms, as monomials ( c, i, j, l ) = c x^i y^j ( ln x )^l -------------
PARTICULAR_A0 = [(1.0 / 8.0, 4, 0, 0)]
PARTICULAR_A1 = [(1.0 / 2.0, 2, 0, 1), (-1.0 / 8.0, 4, 0, 0)]
HOMOGENEOUS = [                                               # C&F eq (8)
	[(1.0, 0, 0, 0)],
	[(1.0, 2, 0, 0)],
	[(1.0, 0, 2, 0), (-1.0, 2, 0, 1)],
	[(1.0, 4, 0, 0), (-4.0, 2, 2, 0)],
	[(2.0, 0, 4, 0), (-9.0, 2, 2, 0), (3.0, 4, 0, 1), (-12.0, 2, 2, 1)],
	[(1.0, 6, 0, 0), (-12.0, 4, 2, 0), (8.0, 2, 4, 0)],
	[(8.0, 0, 6, 0), (-140.0, 2, 4, 0), (75.0, 4, 2, 0), (-15.0, 6, 0, 1),
	 (180.0, 4, 2, 1), (-120.0, 2, 4, 1)],
]


def d_dx(terms):
	out = []
	for c, i, j, l in terms:
		if i:
			out.append((c * i, i - 1, j, l))
		if l:
			out.append((c * l, i - 1, j, l - 1))
	return out


def d_dy(terms):
	return [(c * j, i, j - 1, l) for c, i, j, l in terms if j]


def evaluate(terms, x, y):
	x = np.asarray(x, float)
	y = np.asarray(y, float)
	log_x = np.log(x)
	total = np.zeros(np.broadcast(x, y).shape)
	for c, i, j, l in terms:
		total = total + c * x ** i * y ** j * log_x ** l
	return total


class CerfonFreidberg:
	"""psi_CF( x, y ) for given ( eps, kappa, delta, A ), C&F's smooth surface."""

	def __init__(self, eps, kappa, delta, A):
		self.eps, self.kappa, self.delta, self.A = eps, kappa, delta, A
		alpha = np.arcsin(delta)
		self.N = (-(1.0 + alpha) ** 2 / (eps * kappa ** 2),
		          (1.0 - alpha) ** 2 / (eps * kappa ** 2),
		          -kappa / (eps * np.cos(alpha) ** 2))
		self.particular = PARTICULAR_A0 + [(A * c, i, j, l)
		                                   for c, i, j, l in PARTICULAR_A1]
		self.outer = (1.0 + eps, 0.0)
		self.inner = (1.0 - eps, 0.0)
		self.high = (1.0 - delta * eps, kappa * eps)
		rows, rhs = [], []
		for constraint in self.constraints():
			rows.append([constraint(h) for h in HOMOGENEOUS])
			rhs.append(-constraint(self.particular))
		M, b = np.array(rows), np.array(rhs)
		self.c = np.linalg.solve(M, b)
		self.system_residual = float(np.abs(M @ self.c - b).max())
		self.terms = self.particular + [(cn * c, i, j, l)
		                                for cn, h in zip(self.c, HOMOGENEOUS)
		                                for c, i, j, l in h]
		self.tx = d_dx(self.terms)
		self.ty = d_dy(self.terms)
		self.txx = d_dx(self.tx)
		self.tyy = d_dy(self.ty)
		self.txy = d_dy(self.tx)

	def constraints(self):
		"""C&F eq (10), each as a linear functional on a term list."""
		N1, N2, N3 = self.N
		xo, yo = self.outer
		xi, yi = self.inner
		xt, yt = self.high
		return [
			lambda T: evaluate(T, xo, yo),
			lambda T: evaluate(T, xi, yi),
			lambda T: evaluate(T, xt, yt),
			lambda T: evaluate(d_dx(T), xt, yt),
			lambda T: evaluate(d_dy(d_dy(T)), xo, yo) + N1 * evaluate(d_dx(T), xo, yo),
			lambda T: evaluate(d_dy(d_dy(T)), xi, yi) + N2 * evaluate(d_dx(T), xi, yi),
			lambda T: evaluate(d_dx(d_dx(T)), xt, yt) + N3 * evaluate(d_dy(T), xt, yt),
		]

	def psi(self, x, y):
		return evaluate(self.terms, x, y)

	def grad(self, x, y):
		return evaluate(self.tx, x, y), evaluate(self.ty, x, y)

	def axis(self):
		"""( x_ax, psi_CF( axis ) ): the minimum on y = 0, by Newton on psi_x.

		Up-down symmetry puts the axis on y = 0.  Bracketed first by a scan,
		then Newton to round-off on the exact psi_x and psi_xx."""
		x = np.linspace(self.inner[0], self.outer[0], 4001)[1:-1]
		x = float(x[np.argmin(self.psi(x, 0.0))])
		for _ in range(30):
			step = float(evaluate(self.tx, x, 0.0) / evaluate(self.txx, x, 0.0))
			x -= step
			if abs(step) < 1e-16:
				break
		return x, float(self.psi(x, 0.0))

	# ---- the psi = 0 contour, and its MXH representation -------------------
	def contour_samples(self, samples):
		"""x on the psi = 0 contour at Z = kappa eps sin t, t = pi k/samples,
		k = 0..samples: the upper half of the plasma surface, outboard to
		inboard.

		BY CONTINUATION, NOT BY BRACKETING.  For A < 0 the closed form has a
		saddle inboard of the plasma and a second psi < 0 lobe beyond it --
		for the NSTX parameters at A = -0.52 the saddle is at x = 0.1506 on
		y = 0, 0.069 R0 inboard of the inner equatorial point, and the lobe
		is x < 0.0689 there and reaches above the high point's height -- so
		a bracket from x = 1 - eps near the top of the plasma brackets the
		lobe's edge and still reads psi = 0 there.  Each point is instead
		Newton's root in x from the previous one, starting at the high
		point, where ( 1 - delta eps, kappa eps ) is on the contour by
		construction; the step in x between neighbours is at most
		eps pi/samples, far inside Newton's basin."""
		t = np.pi * np.arange(samples + 1) / samples
		x = np.empty_like(t)
		mid = samples // 2
		if 2 * mid != samples:
			raise ValueError("samples must be even, so that t = pi/2 is a sample")
		x[mid] = self.high[0]
		for order in (range(mid - 1, -1, -1), range(mid + 1, samples + 1)):
			for k in order:
				prev = k + 1 if k < mid else k - 1
				y = self.kappa * self.eps * np.sin(t[k])
				xk = x[prev]
				if abs(k - mid) == 1:
					# off the high point the contour leaves vertically in x:
					# psi ~ psi_xx dx^2/2 + psi_y dy, so dx = +-sqrt( -2 psi_y dy/psi_xx )
					xt, yt = self.high
					dy = y - yt
					root = np.sqrt(max(0.0, -2.0 * float(evaluate(self.ty, xt, yt)) * dy
					                   / float(evaluate(self.txx, xt, yt))))
					xk = xt + (root if k < mid else -root)
				for _ in range(60):
					step = float(self.psi(xk, y) / evaluate(self.tx, xk, y))
					xk -= step
					if abs(step) < 1e-16:
						break
				x[k] = xk
		x[0], x[-1] = self.outer[0], self.inner[0]
		return t, x

	def mxh_sines(self, harmonics, samples=2048):
		"""s_1..s_harmonics of tR( t ) - t = sum s_n sin( n t ), for the MXH form
		with R0 = 1, a = eps, kappa_MXH = kappa: Z = kappa eps sin t fixes y,
		the contour fixes x, and cos tR = ( x - 1 )/eps.

		THE MXH CONSTANTS ARE EXACT, NOT FITTED.  The contour passes through
		( 1 +- eps, 0 ) with a vertical tangent (psi_y = 0 there by symmetry)
		and through the high point ( 1 - delta eps, kappa eps ) with a
		horizontal one (C&F's psi_x = 0 constraint), so R0, a and kappa of the
		MXH form are 1, eps and kappa identically, and only the harmonics of
		tR - t carry the shape.  Up-down symmetry makes tR - t odd, so every
		cosine coefficient c_n, c_0 included, is zero identically.

		The coefficients are the type-I discrete sine transform of tR - t at
		`samples` + 1 equispaced points of [ 0, pi ]: exponentially
		convergent for this analytic periodic function, and aliasing-free
		well past `harmonics`."""
		from scipy.fft import dst
		t, x = self.contour_samples(samples)
		tR = np.arccos(np.clip((x - 1.0) / self.eps, -1.0, 1.0))
		f = tR - t
		if np.any(np.diff(tR) <= 0.0):
			raise RuntimeError("tR( t ) is not monotone: the continuation left the contour")
		s = dst(f[1:-1], type=1) / samples
		return s[:harmonics], s

	def mxh_distance(self, sines, n=20001):
		"""max over the MXH curve ( R0 = 1, a = eps, kappa ) of the distance to
		the psi = 0 contour, |psi|/|grad psi|, in units of R0."""
		t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
		tR = t.copy()
		for k, s in enumerate(sines, start=1):
			tR = tR + s * np.sin(k * t)
		x = 1.0 + self.eps * np.cos(tR)
		y = self.kappa * self.eps * np.sin(t)
		px, py = self.grad(x, y)
		return float(np.max(np.abs(self.psi(x, y)) / np.hypot(px, py)))

	# ---- C&F's figures of merit, by quadrature over the exact surface ------
	def figures_of_merit(self, sines, n_angle=512, n_radial=64):
		"""Volume V = int x dx dy, circumference C_p, int psi x dx dy and
		int [ A + ( 1 - A ) x^2 ]/x dx dy over the plasma, then C&F eq (19):
		beta_p, and beta_t and beta given q*.

		Quadrature in ( r, t ) with the MXH curve as r = 1: x = 1 + r eps
		cos( tR( t ) ) is NOT used -- instead the map ( u, t ) -> axis +
		u ( boundary( t ) - axis ), u in [ 0, 1 ], which is star-shaped about
		the magnetic axis for these surfaces, with Gauss-Legendre in u and the
		trapezoid rule in t (spectral for the periodic integrand)."""
		xa, _ = self.axis()
		t = np.linspace(0.0, 2.0 * np.pi, n_angle, endpoint=False)
		tR = t.copy()
		dtR = np.ones_like(t)
		for k, s in enumerate(sines, start=1):
			tR = tR + s * np.sin(k * t)
			dtR = dtR + k * s * np.cos(k * t)
		xb = 1.0 + self.eps * np.cos(tR)
		yb = self.kappa * self.eps * np.sin(t)
		dxb = -self.eps * np.sin(tR) * dtR
		dyb = self.kappa * self.eps * np.cos(t)
		u, w = np.polynomial.legendre.leggauss(n_radial)
		u, w = 0.5 * (u + 1.0), 0.5 * w
		U, T = np.meshgrid(u, t, indexing="ij")
		X = xa + U * (xb[None, :] - xa)
		Y = U * yb[None, :]
		# Jacobian of ( u, t ) -> ( x, y ): u [ ( xb - xa ) yb' - yb xb' ]
		J = U * ((xb[None, :] - xa) * dyb[None, :] - yb[None, :] * dxb[None, :])
		Wt = w[:, None] * (2.0 * np.pi / n_angle)
		area_el = J * Wt
		V = float(np.sum(X * area_el))
		I_psi = float(np.sum(self.psi(X, Y) * X * area_el))
		I_src = float(np.sum((self.A + (1.0 - self.A) * X ** 2) / X * area_el))
		Cp = float(np.sum(np.hypot(dxb, dyb)) * 2.0 * np.pi / n_angle)
		beta_p = -2.0 * (1.0 - self.A) * Cp ** 2 / V * I_psi / I_src ** 2
		return dict(V=V, Cp=Cp, I_psi=I_psi, I_src=I_src, beta_p=beta_p,
		            area=float(np.sum(area_el)), x_axis=xa)


def physical(cf, R0, B0, qstar, sines):
	"""The SI problem: Psi0 from q*, then psi_ax, the two constant tables and
	g on Gamma.

	C&F eq (18): 1/q* = -( Psi0/( a R0 B0 ) )( 1/C_p ) int [ A + ( 1 - A ) x^2 ]
	dx dy/x, read with Psi0 > 0 and psi_CF < 0 inside (their sign), i.e.
	Psi0 = a R0 B0 C_p/( q* I_src ).  B0 is the vacuum field at R0, so
	g( Gamma ) = R0 B0 (C&F eq (17) at psi_CF = 0)."""
	fom = cf.figures_of_merit(sines)
	a = cf.eps * R0
	Psi0 = a * R0 * B0 * fom["Cp"] / (qstar * fom["I_src"])
	x_ax, psi_cf_axis = cf.axis()
	psi_ax = -Psi0 * psi_cf_axis
	dp_dpsi = Psi0 * (1.0 - cf.A) / (MU0 * R0 ** 4)
	ggp_dpsi = Psi0 * cf.A / R0 ** 2
	beta_p = fom["beta_p"]
	beta_t = cf.eps ** 2 * beta_p / qstar ** 2
	beta = cf.eps ** 2 * beta_p / (qstar ** 2 + cf.eps ** 2)
	return dict(Psi0=Psi0, psi_ax=psi_ax, R_axis=x_ax * R0,
	            P=psi_ax * dp_dpsi, G=psi_ax * ggp_dpsi,
	            dp_dpsi=dp_dpsi, ggprime_dpsi=ggp_dpsi,
	            g_at_gamma=R0 * B0, beta_p=beta_p, beta_t=beta_t, beta=beta,
	            shift_over_a=(x_ax - 1.0) / cf.eps, fom=fom)


def check(cf):
	"""The transcription, measured: the seven constraints, Delta* psi against
	C&F (5) by the exact second derivatives, and the high point a maximum."""
	out = {}
	out["constraints"] = [float(c(cf.terms)) for c in cf.constraints()]
	rng = np.random.default_rng(1)
	x = 1.0 + cf.eps * (rng.random(16) * 1.6 - 0.8)
	y = cf.kappa * cf.eps * (rng.random(16) * 1.6 - 0.8)
	lhs = (evaluate(cf.txx, x, y) - evaluate(cf.tx, x, y) / x
	       + evaluate(cf.tyy, x, y))
	out["delta_star_residual"] = float(np.max(np.abs(lhs - ((1 - cf.A) * x ** 2 + cf.A))))
	xt, yt = cf.high
	out["psi_above_high_point"] = float(cf.psi(xt, yt * (1 + 1e-3)))
	return out


if __name__ == "__main__":
	# C&F Table I, vacuum-B_phi column (A = 0): beta_p 1.07, beta_t 0.16,
	# beta 0.14, shift/a 0.34 -- at q* = 2, NSTX: eps 0.78, kappa 2, delta 0.35.
	for A in (0.0, -0.52):
		cf = CerfonFreidberg(0.78, 2.0, 0.35, A)
		s, _ = cf.mxh_sines(40)
		ph = physical(cf, 1.0, 1.0, 2.0, s)
		print(f"A = {A:+.2f}: beta_p {ph['beta_p']:.4f} beta_t {ph['beta_t']:.4f} "
		      f"beta {ph['beta']:.4f} shift/a {ph['shift_over_a']:.4f}  "
		      f"MXH distance {cf.mxh_distance(s):.2e}  {check(cf)}")
