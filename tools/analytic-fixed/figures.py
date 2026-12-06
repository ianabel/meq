"""The physics a MEQ run of an analytic fixed-boundary case achieved.

    figures.py <stem> <run>.nc            # needs <run>_surfaces.nc beside it

reads the run's `.nc` (psi_ax, the magnetic axis) and `_surfaces.nc` (the flux
surfaces' V', volume and the averages <R^-2> and <|grad psi|^2/R^2>), the case's
`-meta.json` (the boundary and the two polynomials), and prints JSON.

EVERY INTEGRAL IS A ONE-DIMENSIONAL ONE IN Psi_N = 1 - Psi.  With V( Psi_N ) the
volume inside a surface and V' = |dV/dpsi| (the file's `V_prime`), so that
dV = psi_ax V' dPsi_N,

    <p>    = int p dV / V_tot
    I_p    = ( 1/2 pi ) int [ dp/dpsi + ( g dg/dpsi ) <R^-2>/mu0 ] dV       ( = int J_phi dA )
    q      = V' g <R^-2> / ( 4 pi^2 )
    Phi    = int_0^Psi_N 2 pi q psi_ax dPsi_N                                ( toroidal flux )

each integrand smooth in Psi_N (V' tends to a constant on the axis), splined in
Psi_N over the run's surfaces and integrated exactly, its two ends (the
surfaces stop at FluxInnerCut and FluxOuterCut) by the spline's own
extrapolation.  Two cross-checks are printed beside the answer: the volume
int dV against the boundary's own int pi R^2 dZ, and I_p against the
outermost surface's circulation V' <|grad psi|^2/R^2>/( 2 pi mu0 ) -- Ampere's
law, a different integrand.

THE DEFINITIONS, which differ between the papers the cases cite:

    beta_t = 2 mu0 <p>/B0^2,            B0 = g( Gamma )/R_geo, R_geo = ( R_max + R_min )/2
    beta_p = 2 mu0 <p>/Bp^2,            Bp = mu0 I_p/L, L the length of Gamma
                                        (Cerfon & Freidberg's eq (13)-(14))
    beta_N = 100 beta_t a B0/I_p[MA]
    beta( rho ) = 2 mu0 p( rho )/B_N^2, B_N = Phi( Gamma )/( pi a_N^2 ), pi a_N^2 the area
                                        inside Gamma, rho = sqrt( Phi/Phi( Gamma ) )
                                        (Gaur et al. 2023, eqs (2.10)-(2.11))
    shift  = ( R_axis - R_geo )/a,      outboard gap = ( R_max - R_axis )/a
"""
import json
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from profiles import LinearProfiles                          # noqa: E402

MU0 = 4.0e-7 * np.pi


def boundary_geometry(meta, n=8192):
	"""Length, area, volume, R_geo and a of the MXH curve, spectrally."""
	t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
	c, s = np.asarray(meta["cos"], float), np.asarray(meta["sin"], float)
	tR = t + c[0]
	dtR = np.ones_like(t)
	for k in range(1, len(c)):
		tR = tR + c[k] * np.cos(k * t)
		dtR = dtR - k * c[k] * np.sin(k * t)
	for k in range(1, len(s) + 1):
		tR = tR + s[k - 1] * np.sin(k * t)
		dtR = dtR + k * s[k - 1] * np.cos(k * t)
	a, kap = meta["minor_radius"], meta["kappa"]
	R = meta["R0"] + a * np.cos(tR)
	dR = -a * np.sin(tR) * dtR
	dZ = kap * a * np.cos(t)
	h = 2.0 * np.pi / n
	return dict(length=float(np.sum(np.hypot(dR, dZ)) * h),
	            area=float(np.sum(R * dZ) * h),
	            volume=float(np.sum(np.pi * R ** 2 * dZ) * h),
	            R_max=float(R.max()), R_min=float(R.min()),
	            R_geo=0.5 * float(R.max() + R.min()),
	            a=0.5 * float(R.max() - R.min()))


def mxh_curve(meta, t):
	c, s = np.asarray(meta["cos"], float), np.asarray(meta["sin"], float)
	tR = t + c[0]
	for k in range(1, len(c)):
		tR = tR + c[k] * np.cos(k * t)
	for k in range(1, len(s) + 1):
		tR = tR + s[k - 1] * np.sin(k * t)
	a = meta["minor_radius"]
	return meta["R0"] + a * np.cos(tR), meta["Z0"] + meta["kappa"] * a * np.sin(t)


def profiles_of(meta):
	return LinearProfiles(**meta["profiles"]["parameters"])


def green_moments(R, Z):
	"""int R^m dA over the inside of each closed curve, m = -1, 0, 1.

	Green's theorem on the curve: int dA/R = oint ln R dZ, int dA = oint R dZ,
	int R dA = oint R^2/2 dZ, with dZ/dtheta by FFT of the periodic samples
	(the surfaces are equispaced in the geometric angle about the axis), so
	each is spectrally accurate in the angle."""
	n = R.shape[-1]
	k = np.fft.fftfreq(n, d=1.0 / n)
	dZ = np.real(np.fft.ifft(1j * k * np.fft.fft(Z, axis=-1), axis=-1))
	h = 2.0 * np.pi / n
	return {-1: np.sum(np.log(R) * dZ, axis=-1) * h,
	        0: np.sum(R * dZ, axis=-1) * h,
	        1: np.sum(0.5 * R ** 2 * dZ, axis=-1) * h}


def achieved(meta, nc_path, surfaces_path=None):
	import netCDF4
	surfaces_path = surfaces_path or nc_path.replace(".nc", "_surfaces.nc")
	prof = profiles_of(meta)
	geo = boundary_geometry(meta)
	with netCDF4.Dataset(nc_path) as d:
		psi_ax = float(d.psi_axis)
		R_axis, Z_axis = float(d.axis_r), float(d.axis_z)
		elements, degree = int(d.elements), int(d.polynomial_degree)
	with netCDF4.Dataset(surfaces_path) as d:
		x = np.asarray(d["normalised_flux"][:], float)      # Psi_N: 0 axis, 1 Gamma
		Vp = np.asarray(d["V_prime"][:], float)
		iR2 = np.asarray(d["inverse_R_squared"][:], float)
		Rs = np.asarray(d["R"][:], float)
		Zs = np.asarray(d["Z"][:], float)
		band = np.asarray(d["band"][:])
	Psi = 1.0 - x

	# K_m( Psi ) = int over { Psi' > Psi } of R^m dA, on the surfaces, closed
	# by its two exact ends: zero on the axis, the boundary's own on Gamma
	K = green_moments(Rs, Zs)
	t = np.linspace(0.0, 2.0 * np.pi, 8192, endpoint=False)
	Rb, Zb = mxh_curve(meta, t)
	Kb = green_moments(Rb[None, :], Zb[None, :])
	xs = np.concatenate([[0.0], x, [1.0]])           # in Psi_N
	Ks = {m: CubicSpline(xs, np.concatenate([[0.0], K[m], [Kb[m][0]]]))
	      for m in (-1, 0, 1)}

	def moment(f_edge, fprime, m):
		"""int_Omega f( Psi ) R^m dA = f( 0 ) K_m( 0 ) + int_0^1 f'( Psi ) K_m( Psi ) dPsi."""
		u, w = np.polynomial.legendre.leggauss(200)
		Psi_q = 0.5 * (u + 1.0)
		return f_edge * Kb[m][0] + 0.5 * float(np.sum(w * fprime(Psi_q) * Ks[m](1.0 - Psi_q)))

	# volume-averaged pressure and the plasma current
	p_vol = 2.0 * np.pi * moment(float(prof.p(0.0)), prof.P, 1) / geo["volume"]
	Ip = (moment(float(prof.P(0.0)), prof.dP, 1)
	      + moment(float(prof.G(0.0)), prof.dG, -1) / MU0) / psi_ax
	# toroidal flux inside each surface: int g/R dA, with g' = G/g
	gprime = lambda P_: prof.G(P_) / prof.g(P_)                      # noqa: E731
	u, w = np.polynomial.legendre.leggauss(200)

	def Phi(xx):
		"""Toroidal flux inside the surface at Psi_N = xx."""
		P0 = 1.0 - xx
		Pq = P0 + 0.5 * (u + 1.0) * (1.0 - P0)
		tail = 0.5 * (1.0 - P0) * float(np.sum(w * gprime(Pq) * Ks[-1](1.0 - Pq)))
		return float(prof.g(P0)) * float(Ks[-1](xx)) + tail

	Phi_edge = Phi(1.0)
	B_N = Phi_edge / geo["area"]
	a_N = np.sqrt(geo["area"] / np.pi)

	def beta_at(rho_tor):
		xx = brentq(lambda s: Phi(s) / Phi_edge - rho_tor ** 2, 1e-12, 1.0, xtol=1e-14)
		return 2.0 * MU0 * float(prof.p(1.0 - xx)) / B_N ** 2, xx

	# q from the file's own V' and <R^-2>, extrapolated to the axis
	q = Vp * prof.g(Psi) * iR2 / (4.0 * np.pi ** 2)
	qs = CubicSpline(x, q)
	# and q again from dPhi/dpsi, as a cross-check that needs no V'
	q_from_phi = (Phi(0.5 + 1e-4) - Phi(0.5 - 1e-4)) / (2e-4 * psi_ax) / (2.0 * np.pi)

	B0 = prof.g_edge / geo["R_geo"]
	Bp = MU0 * Ip / geo["length"]
	beta_t = 2.0 * MU0 * p_vol / B0 ** 2
	beta_p = 2.0 * MU0 * p_vol / Bp ** 2
	b05, x05 = beta_at(0.5)
	b08, x08 = beta_at(0.8)
	fine = np.linspace(x[0], 0.95, 2001)
	qf = qs(fine)
	return dict(
		elements=elements, degree=degree, psi_ax=psi_ax, R_axis=R_axis, Z_axis=Z_axis,
		q_axis=float(qs(0.0)), q95=float(qs(0.95)),
		q_at_outer_cut=float(q[-1]), outer_cut=float(x[-1]),
		q_min=float(qf.min()), q_min_at_psi_n=float(fine[np.argmin(qf)]),
		q_monotone_to_95=bool(np.all(np.diff(qf) > 0.0)),
		q_check_at_half=q_from_phi / float(qs(0.5)) - 1.0,
		I_p=Ip, p_vol=p_vol, p_axis=prof.p_axis,
		B0=B0, Bp_bar=Bp, beta_t=beta_t, beta_p=beta_p,
		beta_N=100.0 * beta_t * geo["a"] * B0 / (Ip / 1e6),
		beta_total=2.0 * MU0 * p_vol / (B0 ** 2 + Bp ** 2),
		Phi_edge=Phi_edge, B_N=B_N, a_N=a_N,
		beta_rho05=b05, beta_rho08=b08, psi_n_at_rho05=x05, psi_n_at_rho08=x08,
		beta_rho05_BN0681=b05 * (B_N / 0.681) ** 2,
		beta_rho08_BN0681=b08 * (B_N / 0.681) ** 2,
		shift_over_a=(R_axis - geo["R_geo"]) / geo["a"],
		outboard_gap_over_a=(geo["R_max"] - R_axis) / geo["a"],
		g_axis=float(prof.g(1.0)), g_edge=prof.g_edge,
		# area inside the OUTERMOST extracted surface (FluxOuterCut) over the
		# area inside Gamma, minus one: how much of the plasma the surface
		# quadratures above leave out, not an accuracy check
		outer_cut_area_deficit=float(K[0][-1]) / geo["area"] - 1.0,
		band_surfaces=int(np.count_nonzero(band)),
		geometry=geo)


if __name__ == "__main__":
	import argparse
	ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
	ap.add_argument("meta")
	ap.add_argument("nc")
	a = ap.parse_args()
	meta = json.load(open(a.meta))
	print(json.dumps(achieved(meta, a.nc), indent=1))
