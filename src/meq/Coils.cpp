#include "Coils.hpp"

#include <Eigen/Core>

#include <boost/math/policies/policy.hpp>
#include <boost/math/special_functions/ellint_rd.hpp>
#include <boost/math/special_functions/ellint_rf.hpp>
#include <boost/math/special_functions/legendre.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

/*
 * WHAT IS DECIDED IN THIS FILE, AND WHY EACH WAY
 *
 * Coils.hpp carries the physics -- the derivation of F = mu0 R j_phi, the
 * cross-section integral, and what the quadrature achieves. This comment is
 * about the three numerical choices underneath it, each of which was measured
 * before it was believed.
 *
 *
 * 1. THE KERNEL IS CARLSON'S, IN THE COMPLEMENTARY MODULUS
 *
 * The textbook filament flux is
 *
 *     psi = ( mu0 I / 2 pi ) d [ ( 1 - k^2/2 ) K( k ) - E( k ) ],
 *     d^2 = ( a + R )^2 + ( z - z0 )^2,    k^2 = 4 a R / d^2,
 *
 * and it is unusable here for one reason: the quadrature has to evaluate it at
 * points arbitrarily close to the source, where k -> 1. Formed as
 * 2 sqrt( a R )/d, k rounds to exactly 1.0 once the field point is within about
 * 1e-8 of a source filament -- at which std::comp_ellint_1( 1.0 ) is NaN and
 * std::comp_ellint_2( 1.0 ) is a perfectly ordinary 1.0, so the failure is a
 * NaN propagating out of an otherwise plausible calculation.
 *
 * The complementary modulus has NO cancellation at all:
 *
 *     k'^2 = 1 - k^2 = [ ( a + R )^2 + dz^2 - 4 a R ] / d^2
 *                    = [ ( a - R )^2 + dz^2 ] / d^2,
 *
 * which is the squared distance from the field point to the source, over d^2 --
 * nothing is subtracted from one anywhere. Carlson's symmetric forms take
 * exactly that argument (DLMF 19.25.1):
 *
 *     K = R_F( 0, k'^2, 1 ),      E = K - ( k^2/3 ) R_D( 0, k'^2, 1 ),
 *
 * and the bracket collapses to k^2 [ R_D/3 - R_F/2 ], which is what
 * geometricKernel() below evaluates.
 *
 * MEASURED. Against std::comp_ellint at k = 1e-8, 1e-3, 0.1, 0.5, 0.9, 0.99,
 * 0.999999 and 1 - 1e-12, the two routes agree to a worst 7.0e-13 in K and
 * 4.3e-13 in E, both at the k -> 1 end where the standard library is itself
 * losing digits. Beyond it Carlson simply keeps going: at k'^2 = 1e-16, 1e-24,
 * 1e-40 and 1e-300 it returns 19.807, 29.017, 47.438 and 346.774, agreeing with
 * ln( 4/k' ) to every digit printed, while the textbook form has been NaN since
 * 1e-16. Boost is the implementation for the reason CLAUDE.md gives under
 * *Prefer a maintained library to a hand-rolled algorithm*.
 *
 * PROMOTION IS TURNED OFF, and that is a measurement rather than a habit. Boost
 * evaluates a double-precision special function in long double by default. Over
 * k'^2 from 1e-30 to 1, promoted and unpromoted R_F and R_D agree to a worst
 * 4.9e-16 -- round-off -- and the unpromoted pair costs 40.9 ns against 88.7,
 * so promotion is buying nothing here and charging 2.2x for it. Since the
 * kernel is evaluated 4 n^2 times per point that factor is the whole cost of
 * this class.
 *
 *
 * 2. THE GAUSS NODES ARE COMPUTED, NOT TABULATED, AND THE REASON IS THE API
 *
 * Boost's boost::math::quadrature::gauss<Real, N> takes N as a TEMPLATE
 * parameter, so a runtime-selectable order cannot use it without a switch over
 * a handful of instantiations -- which is what ExteriorDtN.cpp does, and it
 * can, because its order is fixed at 30 by an argument about polynomial degree.
 * Here the order is the knob a caller turns to trade accuracy against time, and
 * the measured table in Coils.hpp is a sweep over it, so it has to be a
 * run-time value.
 *
 * So the nodes come from Newton on Boost's own legendre_p and legendre_p_prime
 * -- the special function is still the library's, and only the root finding is
 * local, which is the same division of labour ExteriorDtN.cpp makes when it
 * uses legendre_p_prime rather than a recurrence. Checked against Boost's
 * tabulated gauss<double, 30>: abscissae and weights agree to a worst 1.5e-16
 * in ABSOLUTE value, and the rule integrates x^m over [ -1, 1 ] to a worst
 * absolute error of 4.4e-16 for every m up to 2n - 1 = 59, which is exactness
 * at the round-off floor.
 *
 *
 * 3. PANELS AND GRADING
 *
 * See Coils.hpp for what these buy. The mechanics:
 *
 *   * The rectangle is cut at the field point's coordinates CLAMPED to it, so a
 *     point inside gives four panels, a point outside in one coordinate gives
 *     two, and a point outside in both gives one. The clamp is what makes the
 *     three cases one piece of code.
 *   * Each panel is graded toward the corner nearest the field point --
 *     t = corner +- L u^3 -- which for an interior point is the singularity and
 *     for an exterior one is the nearest approach.
 *
 * The grading exponent is a compile-time constant here, not a parameter.
 * Coils.hpp records why: at exponent 4 the innermost node's offset underflows
 * against the coordinate it is added to, the node lands on the field point, and
 * the kernel is infinite. Cubic keeps a margin at every accepted order, and the
 * order is capped so that it keeps it.
 *
 * THE UNDERFLOW GUARD IS KEPT ANYWAY. A node whose distance to the field point
 * rounds to exactly zero is DROPPED rather than evaluated -- Boost would
 * otherwise throw a domain error from inside a quadrature loop, which is a
 * confusing place to meet a geometry problem. It cannot happen at the shipped
 * exponent and accepted orders; it is there so that if it ever does, the answer
 * is slightly wrong rather than absent. What is dropped is one node whose
 * quadrature weight carries a factor L u^2 of order 1e-15, so the omission is
 * far below round-off in the integral.
 */

namespace meq
{
	namespace
	{
		/// pi, to the precision the rest of this tree uses.
		constexpr double pi = 3.14159265358979323846;

		/// The grading exponent: t = corner + L u^gradingExponent. Fixed at 3
		/// for the floating-point reason in Coils.hpp, not because 3 is
		/// mathematically special -- the observed convergence rate is about
		/// 4 * gradingExponent and 4 would be better if it worked.
		constexpr int gradingExponent = 3;

		/// Boost's elliptic integrals without long-double promotion. Measured
		/// at 4.9e-16 agreement and 2.2x the speed; see the file comment.
		using EllipticPolicy = boost::math::policies::policy<
			boost::math::policies::promote_double<false> >;

		/// A Gauss-Legendre rule on [ -1, 1 ].
		struct GaussRule
		{
			std::vector<double> abscissa;
			std::vector<double> weight;
		};

		/// The rule of a given order, computed once per order per thread.
		///
		/// thread_local rather than static, because meq threads over surfaces
		/// and rays elsewhere in this tree and a shared mutable cache is
		/// exactly the kind of thing CLAUDE.md records going wrong quietly. A
		/// rule is a few hundred bytes and there will be one or two orders in
		/// play.
		GaussRule const &gaussRule( int order )
		{
			static thread_local std::map<int, GaussRule> cache;

			auto const found = cache.find( order );
			if ( found != cache.end() )
				return found->second;

			GaussRule rule;
			rule.abscissa.assign( static_cast<std::size_t>( order ), 0.0 );
			rule.weight.assign( static_cast<std::size_t>( order ), 0.0 );

			for ( int i = 0; i < order; ++i )
			{
				// The standard Chebyshev-like starting guess; Newton on
				// P_n( t ) then converges in a handful of steps for every
				// order this class accepts.
				double t = std::cos( pi*( i + 0.75 )/( order + 0.5 ) );
				for ( int step = 0; step < 100; ++step )
				{
					double const value = boost::math::legendre_p( order, t );
					double const slope =
						boost::math::legendre_p_prime( order, t );
					double const correction = -value/slope;
					t += correction;
					if ( std::abs( correction ) <= 1.0e-16 )
						break;
				}

				double const slope = boost::math::legendre_p_prime( order, t );
				rule.abscissa[ static_cast<std::size_t>( i ) ] = t;
				rule.weight[ static_cast<std::size_t>( i ) ] =
					2.0/( ( 1.0 - t*t )*slope*slope );
			}

			return cache.emplace( order, std::move( rule ) ).first->second;
		}

		/// The three geometric quantities the filament kernel is built from:
		/// d, k^2 and the COMPLEMENTARY k'^2, the last computed as the squared
		/// distance to the source over d^2 so that nothing cancels.
		void loopGeometry( double radius, double z, double loopRadius,
		                   double loopHeight, double &d, double &kSquared,
		                   double &complementary )
		{
			double const dz = z - loopHeight;
			double const sum = loopRadius + radius;
			double const difference = loopRadius - radius;
			double const dSquared = sum*sum + dz*dz;

			d = std::sqrt( dSquared );
			kSquared = 4.0*loopRadius*radius/dSquared;
			complementary = ( difference*difference + dz*dz )/dSquared;
		}

		/// psi of a filament, per unit current and per unit mu0:
		///
		///     G = ( 1/2 pi ) d k^2 [ R_D( 0, k'^2, 1 )/3 - R_F( 0, k'^2, 1 )/2 ]
		///
		/// which is identically ( 1/2 pi ) d [ ( 1 - k^2/2 ) K - E ]. The
		/// caller supplies the geometry, because it also needs k'^2 to decide
		/// whether the point is on the loop at all.
		double geometricKernel( double d, double kSquared, double complementary )
		{
			double const rf =
				boost::math::ellint_rf( 0.0, complementary, 1.0,
				                        EllipticPolicy() );
			double const rd =
				boost::math::ellint_rd( 0.0, complementary, 1.0,
				                        EllipticPolicy() );
			return d*kSquared*( rd/3.0 - rf/2.0 )/( 2.0*pi );
		}

		/// The two pieces the derivative kernel is built from, per unit
		/// current and per unit mu0:
		///
		///     A = k^2 ( R_D/3 - R_F/2 )          the psi bracket itself
		///     B = k^2 ( R_F - R_D/3 ) / k'^2     which is E/k'^2 - K
		///
		/// BOTH CARRY k^2 AS AN EXPLICIT FACTOR, which is what makes them
		/// exactly 0.0 on the axis rather than a cancellation of two numbers
		/// near pi/2. B written as E/k'^2 - K loses its figures there and in
		/// the far field alike; the identity
		///
		///     E/k'^2 - K = [ R_F - ( k^2/3 )R_D - k'^2 R_F ]/k'^2
		///                = k^2( R_F - R_D/3 )/k'^2
		///
		/// uses k'^2 = 1 - k^2 once and never subtracts anything from one.
		void kernelBrackets( double kSquared, double complementary,
		                     double &a, double &b )
		{
			double const rf =
				boost::math::ellint_rf( 0.0, complementary, 1.0,
				                        EllipticPolicy() );
			double const rd =
				boost::math::ellint_rd( 0.0, complementary, 1.0,
				                        EllipticPolicy() );
			a = kSquared*( rd/3.0 - rf/2.0 );
			b = kSquared*( rf - rd/3.0 )/complementary;
		}

		/// grad_bar of the filament kernel, per unit current and per unit mu0.
		///
		///     d_r G = ( 1/2 pi )[ ( ( a + R )/d ) A
		///                         + ( a( a^2 - R^2 + dz^2 )/d^3 ) B ]
		///     d_z G = ( 1/2 pi )[ ( dz/d ) A - ( 2 a R dz/d^3 ) B ]
		///
		/// See Coils.hpp for the derivation and for why the coefficient of B is
		/// written a( a^2 - R^2 + dz^2 )/d^3 rather than the a/d - 2ar( a+R )/d^3
		/// the chain rule hands you: they are identical, and the second is a
		/// difference of products that cancels to zero AT the loop, which is
		/// exactly where B is largest.
		void filamentGradKernel( double radius, double z, double loopRadius,
		                         double loopHeight, double d, double kSquared,
		                         double complementary, double &dR, double &dZ )
		{
			double bracketA = 0.0;
			double bracketB = 0.0;
			kernelBrackets( kSquared, complementary, bracketA, bracketB );

			double const dz = z - loopHeight;
			double const sum = loopRadius + radius;
			double const dCubed = d*d*d;

			// a^2 - R^2 + dz^2, one subtraction rather than a difference of
			// products, and exactly zero at the loop.
			double const radial =
				loopRadius*( loopRadius*loopRadius - radius*radius + dz*dz )/dCubed;

			dR = ( ( sum/d )*bracketA + radial*bracketB )/( 2.0*pi );
			dZ = ( ( dz/d )*bracketA
			       - ( 2.0*loopRadius*radius*dz/dCubed )*bracketB )/( 2.0*pi );
		}

		/// The second derivatives of the filament kernel, per unit current
		/// and per unit mu0 (meq::filamentHessianPsi()).
		void filamentHessianKernel( double radius, double z, double loopRadius,
		                            double loopHeight, double d, double kSquared,
		                            double complementary, double &hRR, double &hRZ,
		                            double &hZZ )
		{
			double const m = kSquared, mc = complementary;
			double const rf = boost::math::ellint_rf( 0.0, mc, 1.0, EllipticPolicy() );
			double const rdA = boost::math::ellint_rd( 0.0, mc, 1.0, EllipticPolicy() );
			double const rdB = boost::math::ellint_rd( 0.0, 1.0, mc, EllipticPolicy() );
			double const bigK = rf;
			double const bigE = rf - m*rdA/3.0;
			double const a = m*( rdA/3.0 - rf/2.0 );
			double const b = m*( rf - rdA/3.0 )/mc;
			double const kPrime = rdB/6.0;
			double const ePrime = -rdA/6.0;
			double const aPrime = -bigK/2.0 + ( 1.0 - m/2.0 )*kPrime - ePrime;
			double const bPrime = ePrime/mc + bigE/( mc*mc ) - kPrime;

			double const loop = loopRadius;
			double const dz = z - loopHeight;
			double const sum = loop + radius;
			double const d2 = d*d, d3 = d2*d, d4 = d2*d2, d5 = d4*d;
			double const n = loop*loop - radius*radius + dz*dz;

			double const alpha = sum/d, beta = loop*n/d3, gamma = dz/d, delta = 2.0*loop*radius*dz/d3;
			double const alphaR = dz*dz/d3, alphaZ = -sum*dz/d3;
			double const betaR = loop*( -2.0*radius/d3 - 3.0*n*sum/d5 );
			double const betaZ = loop*( 2.0*dz/d3 - 3.0*n*dz/d5 );
			double const gammaZ = sum*sum/d3;
			double const deltaZ = 2.0*loop*radius*( 1.0/d3 - 3.0*dz*dz/d5 );
			double const mR = 4.0*loop*n/d4, mZ = -8.0*loop*radius*dz/d4;

			hRR = ( alphaR*a + alpha*aPrime*mR + betaR*b + beta*bPrime*mR )/( 2.0*pi );
			hRZ = ( alphaZ*a + alpha*aPrime*mZ + betaZ*b + beta*bPrime*mZ )/( 2.0*pi );
			hZZ = ( gammaZ*a + gamma*aPrime*mZ - deltaZ*b - delta*bPrime*mZ )/( 2.0*pi );
		}

		/// A value and its derivative along one direction: the Hessian
		/// kernel carried forward to the third derivatives.
		struct Forward
		{
			double v = 0.0, d = 0.0;
		};
		Forward operator+( Forward a, Forward b ) { return { a.v + b.v, a.d + b.d }; }
		Forward operator-( Forward a, Forward b ) { return { a.v - b.v, a.d - b.d }; }
		Forward operator*( Forward a, Forward b ) { return { a.v*b.v, a.d*b.v + a.v*b.d }; }
		Forward operator*( double a, Forward b ) { return { a*b.v, a*b.d }; }
		Forward operator/( Forward a, Forward b ) { return { a.v/b.v, ( a.d*b.v - a.v*b.d )/( b.v*b.v ) }; }
		Forward squareRoot( Forward a )
		{
			double const r = std::sqrt( a.v );
			return { r, 0.5*a.d/r };
		}

		/*
		 * THE HESSIAN KERNEL'S DERIVATIVE along ( dR, dZ ) of the field point:
		 * filamentHessianKernel()'s algebra carried forward, its functions of
		 * m = k^2 by their own m-derivatives. With a = ( 1 - m/2 ) K - E and
		 * b = E/m' - K, m' = 1 - m, and K' = ( E - m' K )/( 2 m m' ),
		 * E' = ( E - K )/( 2 m ) (the Carlson forms rd/6 for the first two):
		 *
		 *   a'' = -K' + ( 1 - m/2 ) K'' - E'',
		 *   b'' = E''/m' + 2 E'/m'^2 + 2 E/m'^3 - K'',
		 *   E'' = ( E' - K' )/( 2 m ) - E'/m,
		 *   K'' = [ ( E' + K - m' K' ) 2 m m' - ( E - m' K ) 2 ( m' - m ) ]/( 2 m m' )^2.
		 */
		void filamentThirdKernel( double radius, double z, double loopRadius, double loopHeight, double seedR,
		                          double seedZ, double &hRR, double &hRZ, double &hZZ )
		{
			Forward const r{ radius, seedR }, zz{ z, seedZ };
			double const loop = loopRadius;
			Forward const dz = zz - Forward{ loopHeight, 0.0 };
			Forward const sum = Forward{ loop, 0.0 } + r;
			Forward const difference = Forward{ loop, 0.0 } - r;
			Forward const dSquared = sum*sum + dz*dz;
			Forward const d = squareRoot( dSquared );
			Forward const m = ( 4.0*loop )*r/dSquared;
			Forward const mcF = ( difference*difference + dz*dz )/dSquared;
			double const mv = m.v, mc = mcF.v;
			double const rf = boost::math::ellint_rf( 0.0, mc, 1.0, EllipticPolicy() );
			double const rdA = boost::math::ellint_rd( 0.0, mc, 1.0, EllipticPolicy() );
			double const rdB = boost::math::ellint_rd( 0.0, 1.0, mc, EllipticPolicy() );
			double const bigK = rf, bigE = rf - mv*rdA/3.0;
			double const kPrime = rdB/6.0, ePrime = -rdA/6.0;
			double const ePrime2 = ( ePrime - kPrime )/( 2.0*mv ) - ePrime/mv;
			double const numerator = bigE - mc*bigK, denominator = 2.0*mv*mc;
			double const kPrime2 = ( ( ePrime + bigK - mc*kPrime )*denominator - numerator*2.0*( mc - mv ) )
			                       /( denominator*denominator );
			double const a = mv*( rdA/3.0 - rf/2.0 );
			double const b = mv*( rf - rdA/3.0 )/mc;
			double const aPrime = -bigK/2.0 + ( 1.0 - mv/2.0 )*kPrime - ePrime;
			double const bPrime = ePrime/mc + bigE/( mc*mc ) - kPrime;
			double const aPrime2 = -kPrime + ( 1.0 - mv/2.0 )*kPrime2 - ePrime2;
			double const bPrime2 = ePrime2/mc + 2.0*ePrime/( mc*mc ) + 2.0*bigE/( mc*mc*mc ) - kPrime2;
			Forward const fa{ a, aPrime*m.d }, fb{ b, bPrime*m.d };
			Forward const faPrime{ aPrime, aPrime2*m.d }, fbPrime{ bPrime, bPrime2*m.d };

			Forward const d2 = d*d, d3 = d2*d, d4 = d2*d2, d5 = d4*d;
			Forward const n = Forward{ loop*loop, 0.0 } - r*r + dz*dz;
			Forward const alpha = sum/d, beta = loop*n/d3, gamma = dz/d, delta = ( 2.0*loop )*r*dz/d3;
			Forward const alphaR = dz*dz/d3, alphaZ = Forward{ 0.0, 0.0 } - sum*dz/d3;
			Forward const betaR = loop*( Forward{ 0.0, 0.0 } - 2.0*r/d3 - 3.0*n*sum/d5 );
			Forward const betaZ = loop*( 2.0*dz/d3 - 3.0*n*dz/d5 );
			Forward const gammaZ = sum*sum/d3;
			Forward const deltaZ = ( 2.0*loop )*r*( Forward{ 1.0, 0.0 }/d3 - 3.0*dz*dz/d5 );
			Forward const mR = ( 4.0*loop )*n/d4, mZ = Forward{ 0.0, 0.0 } - ( 8.0*loop )*r*dz/d4;

			double const twoPi = 2.0*pi;
			hRR = ( alphaR*fa + alpha*faPrime*mR + betaR*fb + beta*fbPrime*mR ).d/twoPi;
			hRZ = ( alphaZ*fa + alpha*faPrime*mZ + betaZ*fb + beta*fbPrime*mZ ).d/twoPi;
			hZZ = ( gammaZ*fa + gamma*faPrime*mZ - deltaZ*fb - delta*fbPrime*mZ ).d/twoPi;
		}

		/// The third derivatives ( psi_RRR, psi_RRZ, psi_RZZ, psi_ZZZ ) of the
		/// kernel, per unit current and mu0: the Hessian kernel's R- and
		/// Z-derivatives, the mixed ones taken from the Z pass.
		void filamentThirdKernelAll( double radius, double z, double loopRadius, double loopHeight, double out[ 4 ] )
		{
			double rrR = 0.0, rzR = 0.0, zzR = 0.0, rrZ = 0.0, rzZ = 0.0, zzZ = 0.0;
			filamentThirdKernel( radius, z, loopRadius, loopHeight, 1.0, 0.0, rrR, rzR, zzR );
			filamentThirdKernel( radius, z, loopRadius, loopHeight, 0.0, 1.0, rrZ, rzZ, zzZ );
			out[ 0 ] = rrR;
			out[ 1 ] = rrZ;
			out[ 2 ] = rzZ;
			out[ 3 ] = zzZ;
		}

		void requireFinite( double value, char const *what, char const *where )
		{
			if ( !std::isfinite( value ) )
			{
				std::ostringstream message;
				message << where << ": " << what << " must be finite, but is "
				        << value;
				throw std::invalid_argument( message.str() );
			}
		}

		/// Whether every argument is finite, in line: the loop kernels ask it
		/// once a filament a point, and name the culprit only on a no.
		template <typename... Values>
		inline bool allFinite( Values... values )
		{
			return ( std::isfinite( values ) && ... );
		}

		/// The refusal for a field point off the half-plane, WITH THE POINT IN
		/// IT. A caller who reaches this has extrapolated an evaluation past
		/// the axis, and the one thing they need to know is by how much: a
		/// radius at round-off is a different defect from one at element
		/// scale, and a message naming neither sends the reader to a debugger
		/// to recover a number the throw site already had.
		[[noreturn]] void refuseNegativeRadius( char const *where, double radius,
		                                        double z )
		{
			std::ostringstream message;
			message << where << ": the field point radius must not be "
			           "negative; R = 0 is allowed and gives exactly zero. "
			           "The point is ( R, z ) = ( " << radius << ", " << z << " )";
			throw std::invalid_argument( message.str() );
		}

		void requireOrder( int order, char const *where )
		{
			if ( order < 2 || order > maximumCoilQuadratureOrder )
			{
				std::ostringstream message;
				message << where << ": the quadrature order must be between 2 "
				           "and " << maximumCoilQuadratureOrder << ", but is "
				        << order
				        << ". The upper bound is a floating-point limit and not "
				           "a taste: the cubically graded nodes cluster as "
				           "n^-6 on the field point, and past it the innermost "
				           "one lands exactly on it. The rule reaches round-off "
				           "at about 48, so nothing useful is refused";
				throw std::invalid_argument( message.str() );
			}
		}

		/// The cross-section integral of the unit kernel over one ellipse for
		/// a field point INSIDE it, swept as chords along rays from the field
		/// point itself.
		///
		/// The area element rho d rho d theta carries the factor rho that
		/// meets the kernel's log( 1/rho ); cubic grading from rho = 0 then
		/// leaves t^5 log t, which Gauss takes to round-off. No node can land
		/// on the field point, every one being at rho > 0.
		double ellipseChordSweep( double radius, double z, double centreR,
		                          double centreZ, double semiR, double semiZ,
		                          int order )
		{
			GaussRule const &rule = gaussRule( order );

			// Four angles per chord node. The theta rule is the accuracy
			// limit outside the ellipse and costs nothing on a ray that
			// misses, so it is the cheaper of the two axes to spend on.
			int const angles = 4*order;
			double const step = 2.0*pi/angles;

			// The field point in the ellipse's own coordinates. cSquared is
			// negative inside, zero on the boundary and positive outside, and
			// it is the constant term of the chord quadratic.
			double const u = ( radius - centreR )/semiR;
			double const v = ( z - centreZ )/semiZ;
			double const outside = u*u + v*v - 1.0;

			double total = 0.0;
			for ( int m = 0; m < angles; ++m )
			{
				// The MIDPOINT rule, which is the trapezoid for a periodic
				// integrand and puts no node on theta = 0, where a field
				// point level with the centre would have its chord endpoints.
				double const theta = ( m + 0.5 )*step;
				double const cosine = std::cos( theta );
				double const sine = std::sin( theta );

				// Where the ray meets the ellipse: substituting
				// ( R + rho cos, z + rho sin ) into ( . /semiR )^2 +
				// ( . /semiZ )^2 = 1 gives a quadratic in rho.
				double const quadratic = cosine*cosine/( semiR*semiR )
				                         + sine*sine/( semiZ*semiZ );
				double const linear = 2.0*( u*cosine/semiR + v*sine/semiZ );
				double const discriminant =
					linear*linear - 4.0*quadratic*outside;

				// The ray misses the ellipse entirely, which is most of them
				// for a distant field point and is why one is cheap.
				if ( !( discriminant > 0.0 ) )
					continue;

				double const root = std::sqrt( discriminant );
				double const far = ( -linear + root )/( 2.0*quadratic );
				if ( !( far > 0.0 ) )
					continue;

				double const nearRoot = ( -linear - root )/( 2.0*quadratic );
				// Clipped at the field point itself: inside the ellipse the
				// near root is behind the ray and the chord starts at rho = 0,
				// which is the singular case the grading below is for.
				double const near = std::max( 0.0, nearRoot );
				double const length = far - near;
				if ( !( length > 0.0 ) )
					continue;

				double chord = 0.0;
				for ( int i = 0; i < order; ++i )
				{
					std::size_t const iu = static_cast<std::size_t>( i );
					double const t = 0.5*( rule.abscissa[ iu ] + 1.0 );
					double const tCubed = t*t*t;
					double const jacobian = 3.0*t*t;

					// Graded toward the near end, which is the singularity
					// when the point is inside and the nearest approach when
					// it is not.
					double const rho = near + length*tCubed;
					double const weight =
						0.5*rule.weight[ iu ]*length*jacobian;

					double const source = radius + rho*cosine;
					double const height = z + rho*sine;

					double d = 0.0;
					double kSquared = 0.0;
					double complementary = 0.0;
					loopGeometry( radius, z, source, height, d, kSquared,
					              complementary );

					// rho > 0 at every node, so this cannot fire on the field
					// point. It guards the node rounding onto the SOURCE ring
					// through the axis, which the refusal in ellipsePsi()
					// already makes unreachable.
					if ( !( complementary > 0.0 ) )
						continue;

					chord += weight*rho
					         *geometricKernel( d, kSquared, complementary );
				}
				total += step*chord;
			}

			return total;
		}

		/// The same integral for a field point OUTSIDE the ellipse, swept in
		/// the ELLIPSE'S OWN polar coordinates: every node lands in the
		/// ellipse and none of them is near the field point.
		///
		/// **THE CHORD SWEEP CANNOT DO THIS AND THE FAILURE IS SEVERE RATHER
		/// THAN GRADUAL.** Seen from outside, the ellipse subtends a CONE, and
		/// a uniform rule in theta over the whole circle spends its nodes
		/// mostly on rays that miss. A distant or small ellipse subtends a few
		/// degrees, so a handful of nodes -- sometimes none -- carry the entire
		/// integral. Measured before this branch existed: the far field of a
		/// shrinking column stopped converging to its filament at 1e-04 and
		/// then went BACKWARDS, and Delta* outside the column read order the
		/// interior value with an erratic sign.
		///
		/// Here the integrand is analytic over the whole disc -- the field
		/// point is off it -- so Gauss in s and the midpoint rule in phi are
		/// both spectral, and the Jacobian s makes the polar origin ordinary.
		/// What is left is a field point CLOSE to the boundary, where the
		/// kernel is nearly singular just outside the domain of integration;
		/// that is the one place this is three figures rather than machine
		/// precision, and it is a guess's worth. See Coils.hpp.
		double ellipseDiscSweep( double radius, double z, double centreR,
		                         double centreZ, double semiR, double semiZ,
		                         int order )
		{
			GaussRule const &rule = gaussRule( order );

			// FOUR PER CHORD NODE RATHER THAN TWO, AND IT IS THE BOUNDARY
			// BAND THAT PAYS FOR IT. Halving this halves the cost -- 66 us a
			// point to 34 -- and leaves the far field and Delta* where they
			// were, because both are spectral out there. What it costs is the
			// one place this rule is weakest: the step across the boundary
			// between the two sweeps goes from 9.2e-04 to 3.5e-03, which
			// the_two_elliptical_sweeps_agree_across_their_own_seam refuses.
			int const angles = 4*order;
			double const step = 2.0*pi/angles;

			double total = 0.0;
			for ( int m = 0; m < angles; ++m )
			{
				double const phi = ( m + 0.5 )*step;
				double const cosine = std::cos( phi );
				double const sine = std::sin( phi );

				double ray = 0.0;
				for ( int i = 0; i < order; ++i )
				{
					std::size_t const iu = static_cast<std::size_t>( i );
					double const s = 0.5*( rule.abscissa[ iu ] + 1.0 );
					double const weight = 0.5*rule.weight[ iu ];

					double const source = centreR + semiR*s*cosine;
					double const height = centreZ + semiZ*s*sine;

					double d = 0.0;
					double kSquared = 0.0;
					double complementary = 0.0;
					loopGeometry( radius, z, source, height, d, kSquared,
					              complementary );

					if ( !( complementary > 0.0 ) )
						continue;

					ray += weight*s
					       *geometricKernel( d, kSquared, complementary );
				}
				total += step*semiR*semiZ*ray;
			}

			return total;
		}

		/// The cross-section integral of the unit kernel over one ellipse.
		/// Multiply by mu0 and by the current density to get psi.
		///
		/// TWO RULES, SPLIT ON WHERE THE FIELD POINT IS, because the
		/// singularity is in the domain for one of them and outside it for the
		/// other and no single rule is good at both. See each sweep for what
		/// it is for and what it is bad at.
		double ellipseIntegral( double radius, double z, double centreR,
		                        double centreZ, double semiR, double semiZ,
		                        int order )
		{
			double const u = ( radius - centreR )/semiR;
			double const v = ( z - centreZ )/semiZ;

			// The boundary itself goes to the chord sweep, which grades onto
			// it; the disc sweep would have the singularity ON its own edge.
			if ( u*u + v*v <= 1.0 )
				return ellipseChordSweep( radius, z, centreR, centreZ, semiR,
				                          semiZ, order );

			return ellipseDiscSweep( radius, z, centreR, centreZ, semiR, semiZ,
			                         order );
		}

		/// The cross-section integral of the unit kernel over one coil, panelled
		/// and graded as the file comment describes. Multiply by mu0 and by the
		/// current density to get psi.
		double crossSectionIntegral( Coil const &coil, double radius, double z,
		                             int order )
		{
			GaussRule const &rule = gaussRule( order );

			double const lowRadius = coil.minRadius();
			double const highRadius = coil.maxRadius();
			double const zLow = coil.zMin();
			double const zHigh = coil.zMax();

			// The field point clamped into the rectangle. This one line is what
			// makes the interior, edge-on and exterior cases one piece of code:
			// it is the singularity when the point is inside and the nearest
			// point of the coil when it is not.
			double const splitRadius = std::min( std::max( radius, lowRadius ), highRadius );
			double const zSplit = std::min( std::max( z, zLow ), zHigh );

			double edgeRadius[ 3 ] = { lowRadius, highRadius, highRadius };
			int rPanels = 1;
			if ( splitRadius > lowRadius && splitRadius < highRadius )
			{
				edgeRadius[ 1 ] = splitRadius;
				edgeRadius[ 2 ] = highRadius;
				rPanels = 2;
			}

			double zEdge[ 3 ] = { zLow, zHigh, zHigh };
			int zPanels = 1;
			if ( zSplit > zLow && zSplit < zHigh )
			{
				zEdge[ 1 ] = zSplit;
				zEdge[ 2 ] = zHigh;
				zPanels = 2;
			}

			double total = 0.0;
			for ( int pr = 0; pr < rPanels; ++pr )
			{
				double const radiusA = edgeRadius[ pr ];
				double const radiusB = edgeRadius[ pr + 1 ];
				double const radiusLength = radiusB - radiusA;
				// Grade toward whichever end of this panel is nearer the field
				// point. For a split panel that is the shared corner; for an
				// unsplit one it is the nearer edge of the coil.
				bool const rFromLow =
					( std::abs( radiusA - splitRadius ) <= std::abs( radiusB - splitRadius ) );

				for ( int pz = 0; pz < zPanels; ++pz )
				{
					double const zA = zEdge[ pz ];
					double const zB = zEdge[ pz + 1 ];
					double const zLength = zB - zA;
					bool const zFromLow =
						( std::abs( zA - zSplit ) <= std::abs( zB - zSplit ) );

					double panel = 0.0;
					for ( int i = 0; i < order; ++i )
					{
						std::size_t const iu = static_cast<std::size_t>( i );
						double const u = 0.5*( rule.abscissa[ iu ] + 1.0 );
						double const uCubed = u*u*u;
						double const uJacobian = 3.0*u*u;

						double const source = rFromLow
							? radiusA + radiusLength*uCubed
							: radiusB - radiusLength*uCubed;
						double const rWeight =
							0.5*rule.weight[ iu ]*radiusLength*uJacobian;

						for ( int j = 0; j < order; ++j )
						{
							std::size_t const jv =
								static_cast<std::size_t>( j );
							double const v =
								0.5*( rule.abscissa[ jv ] + 1.0 );
							double const vCubed = v*v*v;
							double const vJacobian = 3.0*v*v;

							double const height = zFromLow
								? zA + zLength*vCubed
								: zB - zLength*vCubed;
							double const zWeight =
								0.5*rule.weight[ jv ]*zLength*vJacobian;

							double d = 0.0;
							double kSquared = 0.0;
							double complementary = 0.0;
							loopGeometry( radius, z, source, height, d, kSquared,
							              complementary );

							// The node has rounded onto the field point. See
							// the file comment: dropped, not evaluated, and
							// unreachable at the shipped grading exponent.
							if ( !( complementary > 0.0 ) )
								continue;

							panel += rWeight*zWeight
							         *geometricKernel( d, kSquared,
							                           complementary );
						}
					}
					total += panel;
				}
			}

			return total;
		}

		/// The cross-section integral of the GRADIENT kernel, panelled and
		/// graded exactly as crossSectionIntegral() is. Differentiation under
		/// the integral sign: the coil is fixed and the field point is the
		/// variable, so d/dr passes through.
		///
		/// The integrand is 1/distance where psi's is a logarithm, so inside
		/// the coil this is harder for the graded rule than psi is. Outside it
		/// -- FB-7's case, the conductor being beyond Gamma -- both are
		/// analytic and both are spectral.
		void crossSectionGradient( Coil const &coil, double radius, double z,
		                           int order, double &outR, double &outZ )
		{
			GaussRule const &rule = gaussRule( order );

			double const lowRadius = coil.minRadius();
			double const highRadius = coil.maxRadius();
			double const zLow = coil.zMin();
			double const zHigh = coil.zMax();

			double const splitRadius = std::min( std::max( radius, lowRadius ), highRadius );
			double const zSplit = std::min( std::max( z, zLow ), zHigh );

			double edgeRadius[ 3 ] = { lowRadius, highRadius, highRadius };
			int rPanels = 1;
			if ( splitRadius > lowRadius && splitRadius < highRadius )
			{
				edgeRadius[ 1 ] = splitRadius;
				edgeRadius[ 2 ] = highRadius;
				rPanels = 2;
			}

			double zEdge[ 3 ] = { zLow, zHigh, zHigh };
			int zPanels = 1;
			if ( zSplit > zLow && zSplit < zHigh )
			{
				zEdge[ 1 ] = zSplit;
				zEdge[ 2 ] = zHigh;
				zPanels = 2;
			}

			double totalR = 0.0;
			double totalZ = 0.0;
			for ( int pr = 0; pr < rPanels; ++pr )
			{
				double const radiusA = edgeRadius[ pr ];
				double const radiusB = edgeRadius[ pr + 1 ];
				double const radiusLength = radiusB - radiusA;
				bool const rFromLow =
					( std::abs( radiusA - splitRadius ) <= std::abs( radiusB - splitRadius ) );

				for ( int pz = 0; pz < zPanels; ++pz )
				{
					double const zA = zEdge[ pz ];
					double const zB = zEdge[ pz + 1 ];
					double const zLength = zB - zA;
					bool const zFromLow =
						( std::abs( zA - zSplit ) <= std::abs( zB - zSplit ) );

					for ( int i = 0; i < order; ++i )
					{
						std::size_t const iu = static_cast<std::size_t>( i );
						double const u = 0.5*( rule.abscissa[ iu ] + 1.0 );
						double const uCubed = u*u*u;
						double const uJacobian = 3.0*u*u;

						double const source = rFromLow
							? radiusA + radiusLength*uCubed
							: radiusB - radiusLength*uCubed;
						double const rWeight =
							0.5*rule.weight[ iu ]*radiusLength*uJacobian;

						for ( int j = 0; j < order; ++j )
						{
							std::size_t const jv =
								static_cast<std::size_t>( j );
							double const v =
								0.5*( rule.abscissa[ jv ] + 1.0 );
							double const vCubed = v*v*v;
							double const vJacobian = 3.0*v*v;

							double const height = zFromLow
								? zA + zLength*vCubed
								: zB - zLength*vCubed;
							double const zWeight =
								0.5*rule.weight[ jv ]*zLength*vJacobian;

							double d = 0.0;
							double kSquared = 0.0;
							double complementary = 0.0;
							loopGeometry( radius, z, source, height, d, kSquared,
							              complementary );

							// The same underflow guard crossSectionIntegral
							// carries, and for the same reason.
							if ( !( complementary > 0.0 ) )
								continue;

							double gradR = 0.0;
							double gradZ = 0.0;
							filamentGradKernel( radius, z, source, height, d,
							                    kSquared, complementary,
							                    gradR, gradZ );

							double const weight = rWeight*zWeight;
							totalR += weight*gradR;
							totalZ += weight*gradZ;
						}
					}
				}
			}

			outR = totalR;
			outZ = totalZ;
		}
	}

	namespace
	{
		/// The cross-section integral of the Hessian kernel at a point
		/// outside the coil: the graded, panelled rule crossSectionGradient()
		/// uses, the split points being the nearest point of the coil, where
		/// the integrand is largest.
		template<int N, typename Kernel>
		void crossSectionSum( Coil const &coil, double radius, double z, int order, Kernel const &kernel,
		                      double out[ N ] )
		{
			GaussRule const &rule = gaussRule( order );
			double const lowRadius = coil.minRadius(), highRadius = coil.maxRadius();
			double const zLow = coil.zMin(), zHigh = coil.zMax();
			double const splitRadius = std::min( std::max( radius, lowRadius ), highRadius );
			double const zSplit = std::min( std::max( z, zLow ), zHigh );
			double edgeRadius[ 3 ] = { lowRadius, highRadius, highRadius };
			int rPanels = 1;
			if ( splitRadius > lowRadius && splitRadius < highRadius )
			{
				edgeRadius[ 1 ] = splitRadius;
				rPanels = 2;
			}
			double zEdge[ 3 ] = { zLow, zHigh, zHigh };
			int zPanels = 1;
			if ( zSplit > zLow && zSplit < zHigh )
			{
				zEdge[ 1 ] = zSplit;
				zPanels = 2;
			}
			double total[ N ] = {};
			for ( int pr = 0; pr < rPanels; ++pr )
			{
				double const radiusA = edgeRadius[ pr ], radiusB = edgeRadius[ pr + 1 ];
				double const radiusLength = radiusB - radiusA;
				bool const rFromLow = std::abs( radiusA - splitRadius ) <= std::abs( radiusB - splitRadius );
				for ( int pz = 0; pz < zPanels; ++pz )
				{
					double const zA = zEdge[ pz ], zB = zEdge[ pz + 1 ];
					double const zLength = zB - zA;
					bool const zFromLow = std::abs( zA - zSplit ) <= std::abs( zB - zSplit );
					for ( int i = 0; i < order; ++i )
					{
						std::size_t const iu = static_cast<std::size_t>( i );
						double const u = 0.5*( rule.abscissa[ iu ] + 1.0 );
						double const source = rFromLow ? radiusA + radiusLength*u*u*u : radiusB - radiusLength*u*u*u;
						double const rWeight = 0.5*rule.weight[ iu ]*radiusLength*3.0*u*u;
						for ( int j = 0; j < order; ++j )
						{
							std::size_t const jv = static_cast<std::size_t>( j );
							double const v = 0.5*( rule.abscissa[ jv ] + 1.0 );
							double const height = zFromLow ? zA + zLength*v*v*v : zB - zLength*v*v*v;
							double const zWeight = 0.5*rule.weight[ jv ]*zLength*3.0*v*v;
							double d = 0.0, kSquared = 0.0, complementary = 0.0;
							loopGeometry( radius, z, source, height, d, kSquared, complementary );
							if ( !( complementary > 0.0 ) )
								continue;
							double h[ N ] = {};
							kernel( radius, z, source, height, d, kSquared, complementary, h );
							double const weight = rWeight*zWeight;
							for ( int c = 0; c < N; ++c )
								total[ c ] += weight*h[ c ];
						}
					}
				}
			}
			for ( int c = 0; c < N; ++c )
				out[ c ] = total[ c ];
		}

		void crossSectionHessian( Coil const &coil, double radius, double z, int order, double &outRR,
		                          double &outRZ, double &outZZ )
		{
			double h[ 3 ] = {};
			crossSectionSum<3>( coil, radius, z, order,
				[]( double r, double zz, double source, double height, double d, double kSquared,
				    double complementary, double *out )
				{
					filamentHessianKernel( r, zz, source, height, d, kSquared, complementary, out[ 0 ], out[ 1 ],
					                       out[ 2 ] );
				}, h );
			outRR = h[ 0 ];
			outRZ = h[ 1 ];
			outZZ = h[ 2 ];
		}
	}

	void filamentHessianPsi( double radius, double z, double loopRadius, double loopHeight, double current,
	                         double &psiRR, double &psiRZ, double &psiZZ, double mu0 )
	{
		requireFinite( radius, "the field point radius", "meq::filamentHessianPsi" );
		requireFinite( z, "the field point height", "meq::filamentHessianPsi" );
		requireFinite( loopRadius, "the loop radius", "meq::filamentHessianPsi" );
		requireFinite( loopHeight, "the loop height", "meq::filamentHessianPsi" );
		requireFinite( current, "the current", "meq::filamentHessianPsi" );
		requireFinite( mu0, "mu0", "meq::filamentHessianPsi" );
		if ( !( loopRadius > 0.0 ) )
			throw std::invalid_argument( "meq::filamentHessianPsi: the loop radius must be positive" );
		if ( radius < 0.0 )
			refuseNegativeRadius( "meq::filamentHessianPsi", radius, z );
		double d = 0.0, kSquared = 0.0, complementary = 0.0;
		loopGeometry( radius, z, loopRadius, loopHeight, d, kSquared, complementary );
		if ( !( complementary > 0.0 ) )
			throw std::invalid_argument( "meq::filamentHessianPsi: the field point is ON the loop, where the "
			                             "second derivatives are infinite" );
		double hRR = 0.0, hRZ = 0.0, hZZ = 0.0;
		filamentHessianKernel( radius, z, loopRadius, loopHeight, d, kSquared, complementary, hRR, hRZ, hZZ );
		psiRR = mu0*current*hRR;
		psiRZ = mu0*current*hRZ;
		psiZZ = mu0*current*hZZ;
	}

	void coilHessianPsi( Coil const &coil, double radius, double z, double &psiRR, double &psiRZ,
	                     double &psiZZ, int order, double mu0 )
	{
		requireFinite( radius, "the field point radius", "meq::coilHessianPsi" );
		requireFinite( z, "the field point height", "meq::coilHessianPsi" );
		requireFinite( mu0, "mu0", "meq::coilHessianPsi" );
		requireOrder( order, "meq::coilHessianPsi" );
		if ( radius < 0.0 )
			refuseNegativeRadius( "meq::coilHessianPsi", radius, z );
		if ( radius >= coil.minRadius() && radius <= coil.maxRadius() && z >= coil.zMin() && z <= coil.zMax() )
		{
			std::ostringstream message;
			message << "meq::coilHessianPsi: ( R, z ) = ( " << radius << ", " << z
			        << " ) is in or on the coil, where the kernel's second derivatives are not integrable";
			throw std::invalid_argument( message.str() );
		}
		double hRR = 0.0, hRZ = 0.0, hZZ = 0.0;
		crossSectionHessian( coil, radius, z, order, hRR, hRZ, hZZ );
		double const scale = mu0*coil.currentDensity();
		psiRR = scale*hRR;
		psiRZ = scale*hRZ;
		psiZZ = scale*hZZ;
	}

	void filamentThirdPsi( double radius, double z, double loopRadius, double loopHeight, double current,
	                       double &psiRRR, double &psiRRZ, double &psiRZZ, double &psiZZZ, double mu0 )
	{
		requireFinite( radius, "the field point radius", "meq::filamentThirdPsi" );
		requireFinite( z, "the field point height", "meq::filamentThirdPsi" );
		requireFinite( loopRadius, "the loop radius", "meq::filamentThirdPsi" );
		requireFinite( loopHeight, "the loop height", "meq::filamentThirdPsi" );
		requireFinite( current, "the current", "meq::filamentThirdPsi" );
		requireFinite( mu0, "mu0", "meq::filamentThirdPsi" );
		if ( !( loopRadius > 0.0 ) )
			throw std::invalid_argument( "meq::filamentThirdPsi: the loop radius must be positive" );
		if ( !( radius > 0.0 ) )
			throw std::invalid_argument( "meq::filamentThirdPsi: the field point radius must be positive, and is "
			                             + std::to_string( radius ) );
		double d = 0.0, kSquared = 0.0, complementary = 0.0;
		loopGeometry( radius, z, loopRadius, loopHeight, d, kSquared, complementary );
		if ( !( complementary > 0.0 ) )
			throw std::invalid_argument( "meq::filamentThirdPsi: the field point is ON the loop, where the "
			                             "third derivatives are infinite" );
		double h[ 4 ] = {};
		filamentThirdKernelAll( radius, z, loopRadius, loopHeight, h );
		psiRRR = mu0*current*h[ 0 ];
		psiRRZ = mu0*current*h[ 1 ];
		psiRZZ = mu0*current*h[ 2 ];
		psiZZZ = mu0*current*h[ 3 ];
	}

	void filamentThirdPsi( CurrentFilament const &filament, double radius, double z, double &psiRRR,
	                       double &psiRRZ, double &psiRZZ, double &psiZZZ, double mu0 )
	{
		filamentThirdPsi( radius, z, filament.radius(), filament.height(), filament.current(), psiRRR, psiRRZ,
		                  psiRZZ, psiZZZ, mu0 );
	}

	void coilThirdPsi( Coil const &coil, double radius, double z, double &psiRRR, double &psiRRZ, double &psiRZZ,
	                   double &psiZZZ, int order, double mu0 )
	{
		requireFinite( radius, "the field point radius", "meq::coilThirdPsi" );
		requireFinite( z, "the field point height", "meq::coilThirdPsi" );
		requireFinite( mu0, "mu0", "meq::coilThirdPsi" );
		requireOrder( order, "meq::coilThirdPsi" );
		if ( !( radius > 0.0 ) )
			throw std::invalid_argument( "meq::coilThirdPsi: the field point radius must be positive, and is "
			                             + std::to_string( radius ) );
		if ( radius >= coil.minRadius() && radius <= coil.maxRadius() && z >= coil.zMin() && z <= coil.zMax() )
		{
			std::ostringstream message;
			message << "meq::coilThirdPsi: ( R, z ) = ( " << radius << ", " << z
			        << " ) is in or on the coil, where the kernel's third derivatives are not integrable";
			throw std::invalid_argument( message.str() );
		}
		double h[ 4 ] = {};
		crossSectionSum<4>( coil, radius, z, order,
			[]( double r, double zz, double source, double height, double d, double kSquared, double complementary,
			    double *out )
			{
				static_cast<void>( d );
				static_cast<void>( kSquared );
				static_cast<void>( complementary );
				filamentThirdKernelAll( r, zz, source, height, out );
			}, h );
		double const scale = mu0*coil.currentDensity();
		psiRRR = scale*h[ 0 ];
		psiRRZ = scale*h[ 1 ];
		psiRZZ = scale*h[ 2 ];
		psiZZZ = scale*h[ 3 ];
	}

	Coil::Coil( double centreRIn, double centreZIn, double halfWidthIn,
	            double halfHeightIn, double currentIn )
		: centreRValue( centreRIn ),
		  centreZValue( centreZIn ),
		  halfWidthValue( halfWidthIn ),
		  halfHeightValue( halfHeightIn ),
		  currentValue( currentIn )
	{
		requireFinite( centreRIn, "the centre radius", "meq::Coil" );
		requireFinite( centreZIn, "the centre height", "meq::Coil" );
		requireFinite( halfWidthIn, "the half-width", "meq::Coil" );
		requireFinite( halfHeightIn, "the half-height", "meq::Coil" );
		requireFinite( currentIn, "the current", "meq::Coil" );

		if ( !( halfWidthIn > 0.0 ) )
			throw std::invalid_argument(
				"meq::Coil: the half-width must be positive. A coil of zero "
				"radial extent is a filament, which has an infinite current "
				"density and no cross-section integral; filamentPsi() is the "
				"function for that case" );
		if ( !( halfHeightIn > 0.0 ) )
			throw std::invalid_argument(
				"meq::Coil: the half-height must be positive, for the reason "
				"the half-width must be" );

		// The same refusal meq::BoundaryShape makes, and for the same reason:
		// the Grad-Shafranov operator carries a 1/R which is not integrable
		// through the axis, so a coil reaching it is not merely unusual, it is
		// unsolvable. The filament kernel would give out there too -- psi is
		// exactly zero on the axis, so a coil straddling it would be
		// integrating through its own zero.
		if ( !( centreRIn - halfWidthIn > 0.0 ) )
		{
			std::ostringstream message;
			message << "meq::Coil: the coil reaches R = "
			        << centreRIn - halfWidthIn
			        << ", which is on or beyond the axis; the Grad-Shafranov "
			           "operator's 1/R is not integrable there";
			throw std::invalid_argument( message.str() );
		}
	}

	double Coil::centreR() const
	{
		return centreRValue;
	}

	double Coil::centreZ() const
	{
		return centreZValue;
	}

	double Coil::halfWidth() const
	{
		return halfWidthValue;
	}

	double Coil::halfHeight() const
	{
		return halfHeightValue;
	}

	double Coil::current() const
	{
		return currentValue;
	}

	void Coil::setCurrent( double currentIn )
	{
		requireFinite( currentIn, "the current", "meq::Coil::setCurrent" );
		currentValue = currentIn;
	}

	double Coil::minRadius() const
	{
		return centreRValue - halfWidthValue;
	}

	double Coil::maxRadius() const
	{
		return centreRValue + halfWidthValue;
	}

	double Coil::zMin() const
	{
		return centreZValue - halfHeightValue;
	}

	double Coil::zMax() const
	{
		return centreZValue + halfHeightValue;
	}

	double Coil::area() const
	{
		return 4.0*halfWidthValue*halfHeightValue;
	}

	double Coil::currentDensity() const
	{
		return currentValue/area();
	}

	bool Coil::contains( double radius, double z ) const
	{
		// Closed, edges included; see the header for why that is stated rather
		// than merely chosen.
		return radius >= minRadius() && radius <= maxRadius() && z >= zMin() && z <= zMax();
	}

	double filamentPsi( double radius, double z, double loopRadius,
	                    double loopHeight, double current, double mu0 )
	{
		if ( !allFinite( radius, z, loopRadius, loopHeight, current, mu0 ) )
		{
			requireFinite( radius, "the field point radius", "meq::filamentPsi" );
			requireFinite( z, "the field point height", "meq::filamentPsi" );
			requireFinite( loopRadius, "the loop radius", "meq::filamentPsi" );
			requireFinite( loopHeight, "the loop height", "meq::filamentPsi" );
			requireFinite( current, "the current", "meq::filamentPsi" );
			requireFinite( mu0, "mu0", "meq::filamentPsi" );
		}

		if ( !( loopRadius > 0.0 ) )
			throw std::invalid_argument(
				"meq::filamentPsi: the loop radius must be positive" );
		if ( radius < 0.0 )
			refuseNegativeRadius( "meq::filamentPsi", radius, z );

		double d = 0.0;
		double kSquared = 0.0;
		double complementary = 0.0;
		loopGeometry( radius, z, loopRadius, loopHeight, d, kSquared, complementary );

		if ( !( complementary > 0.0 ) )
			throw std::invalid_argument(
				"meq::filamentPsi: the field point is ON the loop, where psi "
				"is genuinely infinite -- this is a line current and the flux "
				"diverges logarithmically at it. A caller who has reached here "
				"has a geometry error rather than a large number" );

		// k^2 is an EXACT factor, so this is bit-exactly 0.0 on the axis, which
		// is the boundary condition the free-boundary problem imposes there.
		return mu0*current*geometricKernel( d, kSquared, complementary );
	}

	void filamentGradPsi( double radius, double z, double loopRadius,
	                      double loopHeight, double current,
	                      double &dPsiDr, double &dPsiDz, double mu0 )
	{
		if ( !allFinite( radius, z, loopRadius, loopHeight, current, mu0 ) )
		{
			requireFinite( radius, "the field point radius", "meq::filamentGradPsi" );
			requireFinite( z, "the field point height", "meq::filamentGradPsi" );
			requireFinite( loopRadius, "the loop radius", "meq::filamentGradPsi" );
			requireFinite( loopHeight, "the loop height", "meq::filamentGradPsi" );
			requireFinite( current, "the current", "meq::filamentGradPsi" );
			requireFinite( mu0, "mu0", "meq::filamentGradPsi" );
		}

		if ( !( loopRadius > 0.0 ) )
			throw std::invalid_argument(
				"meq::filamentGradPsi: the loop radius must be positive" );
		if ( radius < 0.0 )
			throw std::invalid_argument(
				"meq::filamentGradPsi: the field point radius must not be "
				"negative; R = 0 is allowed and gives exactly zero" );

		double d = 0.0;
		double kSquared = 0.0;
		double complementary = 0.0;
		loopGeometry( radius, z, loopRadius, loopHeight, d, kSquared, complementary );

		if ( !( complementary > 0.0 ) )
			throw std::invalid_argument(
				"meq::filamentGradPsi: the field point is ON the loop, where "
				"the gradient is genuinely infinite -- this is a line current "
				"and grad psi diverges like 1/distance at it. There is no "
				"self-field and no self-force for a filament; meq::Coil, which "
				"has a finite cross-section, is the class for that" );

		double gradR = 0.0;
		double gradZ = 0.0;
		filamentGradKernel( radius, z, loopRadius, loopHeight, d, kSquared,
		                    complementary, gradR, gradZ );

		// Both brackets carry k^2 as an explicit factor and k^2 is exactly zero
		// on the axis, so this is bit-exactly ( 0, 0 ) there -- the limit the
		// literal chain-rule form cannot reach.
		dPsiDr = mu0*current*gradR;
		dPsiDz = mu0*current*gradZ;
	}

	void filamentsPsiAndGradPsi( std::vector<CurrentFilament> const &filaments, double radius, double z,
	                             double &psi, double &dPsiDr, double &dPsiDz, double mu0 )
	{
		/*
		 * GAUSS'S MEAN, FOR BOTH BRACKETS AT ONCE. With a_0 = 1, g_0 = k' and
		 * c_n^2 = a_n^2 - g_n^2 (DLMF 19.8.4 to 19.8.7), K = pi/( 2 a_oo ) and
		 * K - E = K sum_{n >= 0} 2^(n-1) c_n^2, whose first term is k^2 K/2. So
		 *
		 *     A = ( 1 - k^2/2 ) K - E = K S,       S = sum_{n >= 1} 2^(n-1) c_n^2,
		 *     B = E/k'^2 - K          = K ( k^2/2 - S )/k'^2,
		 *
		 * kernelBrackets()'s pair. A is a sum of positive terms, where
		 * Carlson's form of it is a difference that loses 1/k^2 near the axis.
		 * No c_n is formed as a difference either: c_1 = k^2/( 2 ( 1 + k' ) )
		 * and c_{n+1} = c_n^2/( 4 a_{n+1} ), so k^2 = 0 gives exact zeros.
		 *
		 * The mean converges quadratically: once c_n <= 2^-27 a_n the next step
		 * moves a_n by less than 2^-56 of itself and S by less, and a lane that
		 * has met that is held, so its bits are its own whatever its
		 * neighbours need.
		 */
		constexpr int laneCount = 8;
		using Lanes = Eigen::Array<double, laneCount, 1>;
		psi = 0.0;
		dPsiDr = 0.0;
		dPsiDz = 0.0;

		// The scalar call names what is wrong, or does not refuse and answers.
		auto refuse = [ & ]()
		{
			for ( CurrentFilament const &f : filaments )
			{
				double a = 0.0, b = 0.0;
				filamentGradPsi( f, radius, z, a, b, mu0 );
			}
			throw std::invalid_argument( "meq::filamentsPsiAndGradPsi: the field point is refused" );
		};
		if ( !allFinite( radius, z, mu0, 0.0, 0.0, 0.0 ) || radius < 0.0 )
		{
			requireFinite( radius, "the field point radius", "meq::filamentsPsiAndGradPsi" );
			requireFinite( z, "the field point height", "meq::filamentsPsiAndGradPsi" );
			requireFinite( mu0, "mu0", "meq::filamentsPsiAndGradPsi" );
			throw std::invalid_argument( "meq::filamentsPsiAndGradPsi: the field point radius must not be "
			                             "negative; R = 0 is allowed and gives exactly zero" );
		}

		std::size_t const count = filaments.size();
		for ( std::size_t first = 0; first < count; first += laneCount )
		{
			// A short last block repeats its last filament, at no current.
			Lanes loop, height, current;
			for ( std::size_t lane = 0; lane < laneCount; ++lane )
			{
				CurrentFilament const &f = filaments[ std::min( first + lane, count - 1 ) ];
				Eigen::Index const at = static_cast<Eigen::Index>( lane );
				loop( at ) = f.radius();
				height( at ) = f.height();
				current( at ) = first + lane < count ? f.current() : 0.0;
			}

			Lanes const dz = z - height;
			Lanes const sum = loop + radius;
			Lanes const difference = loop - radius;
			Lanes const dSquared = sum*sum + dz*dz;
			Lanes const d = dSquared.sqrt();
			Lanes const kSquared = 4.0*loop*radius/dSquared;
			Lanes const complementary = ( difference*difference + dz*dz )/dSquared;
			if ( !( complementary > 0.0 ).all() )
				refuse();

			Lanes const kPrime = complementary.sqrt();
			Lanes a = 0.5*( 1.0 + kPrime );
			Lanes g = kPrime.sqrt();
			Lanes c = kSquared/( 2.0*( 1.0 + kPrime ) );
			Lanes series = c*c;
			double power = 1.0;
			constexpr double settled = 0x1p-27;
			for ( int n = 0; n < 64; ++n )
			{
				auto const moving = ( c > settled*a ).eval();
				if ( !moving.any() )
					break;
				power *= 2.0;
				Lanes const mean = 0.5*( a + g );
				Lanes const root = ( a*g ).sqrt();
				Lanes const next = c*c/( 4.0*mean );
				series = moving.select( series + power*next*next, series );
				a = moving.select( mean, a );
				g = moving.select( root, g );
				c = moving.select( next, c );
			}
			Lanes const bigK = 0.5*pi/a;
			Lanes const bracketA = bigK*series;
			Lanes const bracketB = bigK*( 0.5*kSquared - series )/complementary;

			// filamentGradKernel()'s combinations.
			Lanes const dCubed = d*dSquared;
			Lanes const scale = mu0*current/( 2.0*pi );
			Lanes const flux = scale*d*bracketA;
			Lanes const slopeR = scale*( sum/d*bracketA
			                             + loop*( loop*loop - radius*radius + dz*dz )/dCubed*bracketB );
			Lanes const slopeZ = scale*( dz/d*bracketA - 2.0*loop*radius*dz/dCubed*bracketB );
			for ( Eigen::Index lane = 0; lane < laneCount; ++lane )
			{
				psi += flux( lane );
				dPsiDr += slopeR( lane );
				dPsiDz += slopeZ( lane );
			}
		}
	}

	void filamentFlux( double radius, double z, double loopRadius,
	                   double loopHeight, double current,
	                   double &qR, double &qZ, double mu0 )
	{
		filamentGradPsi( radius, z, loopRadius, loopHeight, current, qR, qZ, mu0 );
		// 0/0 on the axis, deliberately not special-cased: the limit is finite
		// but this expression does not reach it, and a caller reading NaN has
		// learned something a quietly substituted limit would have hidden.
		qR /= radius;
		qZ /= radius;
	}

	double coilPsi( Coil const &coil, double radius, double z, int order,
	                double mu0 )
	{
		requireFinite( radius, "the field point radius", "meq::coilPsi" );
		requireFinite( z, "the field point height", "meq::coilPsi" );
		requireFinite( mu0, "mu0", "meq::coilPsi" );
		requireOrder( order, "meq::coilPsi" );

		if ( radius < 0.0 )
			refuseNegativeRadius( "meq::coilPsi", radius, z );

		return mu0*coil.currentDensity()
		       *crossSectionIntegral( coil, radius, z, order );
	}

	void coilGradPsi( Coil const &coil, double radius, double z,
	                  double &dPsiDr, double &dPsiDz, int order, double mu0 )
	{
		requireFinite( radius, "the field point radius", "meq::coilGradPsi" );
		requireFinite( z, "the field point height", "meq::coilGradPsi" );
		requireFinite( mu0, "mu0", "meq::coilGradPsi" );
		requireOrder( order, "meq::coilGradPsi" );

		if ( radius < 0.0 )
			refuseNegativeRadius( "meq::coilGradPsi", radius, z );

		double gradR = 0.0;
		double gradZ = 0.0;
		crossSectionGradient( coil, radius, z, order, gradR, gradZ );

		double const scale = mu0*coil.currentDensity();
		dPsiDr = scale*gradR;
		dPsiDz = scale*gradZ;
	}

	void coilQuadratureRule( int order, std::vector<double> &abscissa, std::vector<double> &weight )
	{
		requireOrder( order, "meq::coilQuadratureRule" );
		GaussRule const &rule = gaussRule( order );
		abscissa = rule.abscissa;
		weight = rule.weight;
	}

	void coilFlux( Coil const &coil, double radius, double z,
	               double &qR, double &qZ, int order, double mu0 )
	{
		coilGradPsi( coil, radius, z, qR, qZ, order, mu0 );
		qR /= radius;
		qZ /= radius;
	}

	double filamentAxisFlux( double z, double loopRadius, double loopHeight,
	                         double current, double mu0 )
	{
		requireFinite( z, "the field point height", "meq::filamentAxisFlux" );
		requireFinite( loopRadius, "the loop radius", "meq::filamentAxisFlux" );
		requireFinite( loopHeight, "the loop height", "meq::filamentAxisFlux" );
		requireFinite( current, "the current", "meq::filamentAxisFlux" );
		requireFinite( mu0, "mu0", "meq::filamentAxisFlux" );

		if ( !( loopRadius > 0.0 ) )
			throw std::invalid_argument(
				"meq::filamentAxisFlux: the loop radius must be positive" );

		// d is the distance from the field point to the ring, which on the axis
		// is the same for every point of it -- that is the whole reason this
		// case is closed form where the general one needs elliptic integrals.
		// It is strictly positive because the ring never meets the axis.
		double const d = std::hypot( loopRadius, z - loopHeight );
		return 0.5*mu0*current*loopRadius*loopRadius/( d*d*d );
	}

	double coilAxisFlux( Coil const &coil, double z, int order, double mu0 )
	{
		requireFinite( z, "the field point height", "meq::coilAxisFlux" );
		requireFinite( mu0, "mu0", "meq::coilAxisFlux" );
		requireOrder( order, "meq::coilAxisFlux" );

		// A PLAIN TENSOR RULE, and the header says why: the axis is outside
		// every meq::Coil by that class's own refusal, so nothing here is
		// singular and the panelling and cubic grading crossSectionIntegral()
		// carries would buy nothing.
		GaussRule const &rule = gaussRule( order );

		double const lowRadius = coil.minRadius();
		double const highRadius = coil.maxRadius();
		double const zLow = coil.zMin();
		double const zHigh = coil.zMax();
		double const radiusLength = highRadius - lowRadius;
		double const zLength = zHigh - zLow;

		double total = 0.0;
		for ( int i = 0; i < order; ++i )
		{
			std::size_t const iu = static_cast<std::size_t>( i );
			double const source = lowRadius + radiusLength*0.5*( rule.abscissa[ iu ] + 1.0 );
			double const rWeight = 0.5*rule.weight[ iu ]*radiusLength;

			for ( int j = 0; j < order; ++j )
			{
				std::size_t const jv = static_cast<std::size_t>( j );
				double const height =
					zLow + zLength*0.5*( rule.abscissa[ jv ] + 1.0 );
				double const zWeight = 0.5*rule.weight[ jv ]*zLength;

				double const d = std::hypot( source, z - height );
				total += rWeight*zWeight
				         *0.5*source*source/( d*d*d );
			}
		}

		// The current DENSITY, as every other coil kernel in this file does it:
		// the cross-section integral above carries the geometry and the density
		// carries the amperes.
		return mu0*coil.currentDensity()*total;
	}

	double ellipsePsi( double radius, double z, double centreR, double centreZ,
	                   double semiR, double semiZ, double current, int order,
	                   double mu0 )
	{
		requireFinite( radius, "the field point radius", "meq::ellipsePsi" );
		requireFinite( z, "the field point height", "meq::ellipsePsi" );
		requireFinite( centreR, "the centre radius", "meq::ellipsePsi" );
		requireFinite( centreZ, "the centre height", "meq::ellipsePsi" );
		requireFinite( semiR, "the radial semi-axis", "meq::ellipsePsi" );
		requireFinite( semiZ, "the vertical semi-axis", "meq::ellipsePsi" );
		requireFinite( current, "the current", "meq::ellipsePsi" );
		requireFinite( mu0, "mu0", "meq::ellipsePsi" );
		requireOrder( order, "meq::ellipsePsi" );

		if ( radius < 0.0 )
			throw std::invalid_argument(
				"meq::ellipsePsi: the field point radius must not be "
				"negative" );

		if ( !( semiR > 0.0 ) || !( semiZ > 0.0 ) )
			throw std::invalid_argument(
				"meq::ellipsePsi: both semi-axes must be positive" );

		// The same refusal meq::Coil and meq::CurrentFilament make, and for
		// the same reason: the operator's 1/R is not integrable through R = 0
		// and psi is identically zero there, so a conductor reaching the axis
		// would be sitting in its own zero.
		if ( !( centreR - semiR > 0.0 ) )
		{
			std::ostringstream message;
			message << "meq::ellipsePsi: the ellipse reaches or crosses the "
			           "axis: centreR - semiR = " << centreR - semiR
			        << " and must be positive";
			throw std::invalid_argument( message.str() );
		}

		// The current density of a uniform ellipse, I/( pi a b ).
		double const density = current/( pi*semiR*semiZ );

		return mu0*density
		       *ellipseIntegral( radius, z, centreR, centreZ, semiR, semiZ, order );
	}

	CurrentFilament::CurrentFilament( double radiusIn, double heightIn,
	                                  double currentIn )
		: radiusValue( radiusIn ),
		  heightValue( heightIn ),
		  currentValue( currentIn )
	{
		requireFinite( radiusIn, "the radius", "meq::CurrentFilament" );
		requireFinite( heightIn, "the height", "meq::CurrentFilament" );
		requireFinite( currentIn, "the current", "meq::CurrentFilament" );

		// The same refusal meq::Coil makes for a coil reaching the axis, and
		// for the same reason: the operator's 1/R is not integrable through
		// R = 0, and psi is identically zero on the axis so a conductor there
		// would be sitting in its own zero.
		if ( !( radiusIn > 0.0 ) )
		{
			std::ostringstream message;
			message << "meq::CurrentFilament: the radius must be positive, but "
			           "is " << radiusIn
			        << ". A filament on or beyond the axis is the same refusal "
			           "meq::Coil makes for a coil reaching it: the "
			           "Grad-Shafranov operator's 1/R is not integrable there";
			throw std::invalid_argument( message.str() );
		}
	}

	double CurrentFilament::radius() const
	{
		return radiusValue;
	}

	double CurrentFilament::height() const
	{
		return heightValue;
	}

	double CurrentFilament::current() const
	{
		return currentValue;
	}

	double filamentPsi( CurrentFilament const &filament, double radius, double z,
	                    double mu0 )
	{
		return filamentPsi( radius, z, filament.radius(), filament.height(),
		                    filament.current(), mu0 );
	}

	void filamentGradPsi( CurrentFilament const &filament, double radius, double z,
	                      double &dPsiDr, double &dPsiDz, double mu0 )
	{
		filamentGradPsi( radius, z, filament.radius(), filament.height(),
		                 filament.current(), dPsiDr, dPsiDz, mu0 );
	}

	void filamentHessianPsi( CurrentFilament const &filament, double radius, double z, double &psiRR,
	                         double &psiRZ, double &psiZZ, double mu0 )
	{
		filamentHessianPsi( radius, z, filament.radius(), filament.height(), filament.current(), psiRR, psiRZ,
		                    psiZZ, mu0 );
	}

	void filamentFlux( CurrentFilament const &filament, double radius, double z,
	                   double &qR, double &qZ, double mu0 )
	{
		filamentFlux( radius, z, filament.radius(), filament.height(),
		              filament.current(), qR, qZ, mu0 );
	}

	double filamentAxisFlux( CurrentFilament const &filament, double z,
	                         double mu0 )
	{
		return filamentAxisFlux( z, filament.radius(), filament.height(),
		                         filament.current(), mu0 );
	}

	std::vector<CurrentFilament> filamentStack( Coil const &coil, int nR,
	                                            int nZ )
	{
		if ( nR < 1 || nZ < 1 )
		{
			std::ostringstream message;
			message << "meq::filamentStack: the stack counts must be at least "
			           "1 each, but are " << nR << " x " << nZ
			        << ". 1 x 1 is the single filament at the rectangle's "
			           "centre, which is the model's own default; there is no "
			           "reading of a count of zero that is a conductor";
			throw std::invalid_argument( message.str() );
		}

		// A CAP, AND IT IS ABOUT THE CACHE RATHER THAN THE ARITHMETIC. psi_c is
		// evaluated once per quadrature point and per dof and then cached, so
		// the stack's cost is paid once -- but it is paid over every conductor
		// of every block, and a cell size given in millimetres by mistake turns
		// a solenoid into ten million filaments and the build of the cache into
		// the run. Refused with the count in the message, which is the number
		// the author needs to see.
		long long const total = static_cast<long long>( nR )
		                        *static_cast<long long>( nZ );
		if ( total > maximumFilamentsPerCoil )
		{
			std::ostringstream message;
			message << "meq::filamentStack: " << nR << " x " << nZ << " = "
			        << total << " filaments for one rectangle, against a limit "
			           "of " << maximumFilamentsPerCoil
			        << ". A stack this fine is a cell size given in the wrong "
			           "units far more often than it is a modelling choice; if "
			           "it is the choice, the rectangle itself is cheaper -- "
			           "meq::coilPsi integrates it exactly at a fixed cost";
			throw std::invalid_argument( message.str() );
		}

		std::vector<CurrentFilament> stack;
		stack.reserve( static_cast<std::size_t>( total ) );

		double const widthStep = 2.0*coil.halfWidth()/nR;
		double const heightStep = 2.0*coil.halfHeight()/nZ;
		// EACH CELL'S SHARE OF THE CURRENT, not a density: the sum over the
		// stack is the block's own current to round-off, which is what
		// meq::ConductorField::totalCurrent() is checked against.
		double const share = coil.current()/( static_cast<double>( nR )
		                                      *static_cast<double>( nZ ) );

		for ( int i = 0; i < nR; ++i )
		{
			double const radius = coil.minRadius() + ( i + 0.5 )*widthStep;
			for ( int j = 0; j < nZ; ++j )
				stack.emplace_back( radius,
				                    coil.zMin() + ( j + 0.5 )*heightStep,
				                    share );
		}

		return stack;
	}

	void filamentStackSize( Coil const &coil, double cellSize, int &nR,
	                        int &nZ )
	{
		requireFinite( cellSize, "the filament cell size",
		               "meq::filamentStackSize" );
		if ( !( cellSize > 0.0 ) )
		{
			std::ostringstream message;
			message << "meq::filamentStackSize: the cell size must be strictly "
			           "positive, but is " << cellSize
			        << ". Zero or negative names no division; a caller who "
			           "wants the single filament at the centre asks for "
			           "1 x 1 rather than for a size";
			throw std::invalid_argument( message.str() );
		}

		auto count = [ cellSize ]( double extent, char const *direction )
		{
			// CEILING, so the cells are never COARSER than asked for. A block
			// narrower than one cell gets 1, which is the single filament and
			// is the right answer: the size is an upper bound on a cell and not
			// a target to subdivide down to.
			double const wanted = std::ceil( extent/cellSize );
			if ( !( wanted > 1.0 ) )
				return 1;

			// REFUSED AND NOT CLAMPED, which is the difference between a units
			// mistake that is reported and one that is answered. Clamping here
			// would hand back a stack the caller did not ask for, and on a thin
			// tall conductor -- exactly the shape this key exists for -- the
			// product cap in filamentStack() would then let it through: 65536
			// in one direction and 1 in the other is a legal product. A silent
			// substitution of one conductor model for another is the failure
			// this tree refuses everywhere else.
			if ( wanted > static_cast<double>( maximumFilamentsPerCoil ) )
			{
				std::ostringstream message;
				message << "meq::filamentStackSize: a cell size of " << cellSize
				        << " m divides this rectangle's " << extent << " m in "
				        << direction << " into " << wanted << " filaments, "
				           "against a limit of " << maximumFilamentsPerCoil
				        << ". A stack this fine is a size given in the wrong "
				           "units far more often than a modelling choice; if it "
				           "is the choice, Model = \"subtracted\" integrates the "
				           "same rectangle exactly at a fixed cost";
				throw std::invalid_argument( message.str() );
			}
			return static_cast<int>( wanted );
		};

		nR = count( 2.0*coil.halfWidth(), "R" );
		nZ = count( 2.0*coil.halfHeight(), "Z" );
	}

	CoilSet::CoilSet( double mu0In )
		: permeability( mu0In ),
		  quadratureOrderValue( defaultCoilQuadratureOrder )
	{
		requireFinite( mu0In, "mu0", "meq::CoilSet" );
		if ( !( mu0In > 0.0 ) )
			throw std::invalid_argument(
				"meq::CoilSet: mu0 must be positive. Zero would leave every "
				"coil silently inert -- f() would be identically zero and the "
				"solve would converge beautifully to a vacuum -- which is a "
				"worse outcome than an error. Normalised units want 1" );
	}

	void CoilSet::add( Coil const &coil )
	{
		coilList.push_back( coil );
	}

	std::size_t CoilSet::size() const
	{
		return coilList.size();
	}

	bool CoilSet::empty() const
	{
		return coilList.empty();
	}

	Coil const &CoilSet::coil( std::size_t index ) const
	{
		if ( index >= coilList.size() )
			throw std::out_of_range(
				"meq::CoilSet::coil: index " + std::to_string( index )
				+ " is outside a set of " + std::to_string( coilList.size() )
				+ " coils" );
		return coilList[ index ];
	}

	std::vector<Coil> const &CoilSet::coils() const
	{
		return coilList;
	}

	void setCircuitCurrents( CoilSet &coils,
	                         std::vector< FreeCircuit > const &circuits,
	                         std::vector< double > const &currents )
	{
		if ( currents.size() != circuits.size() )
			throw std::invalid_argument(
				"meq::setCircuitCurrents: " + std::to_string( currents.size() )
				+ " currents for " + std::to_string( circuits.size() )
				+ " circuits" );
		for ( std::size_t k = 0; k < circuits.size(); ++k )
		{
			FreeCircuit const &circuit = circuits[ k ];
			if ( circuit.multipliers.size() != circuit.coils.size() )
				throw std::invalid_argument(
					"meq::setCircuitCurrents: circuit " + circuit.name + " has "
					+ std::to_string( circuit.coils.size() ) + " coils and "
					+ std::to_string( circuit.multipliers.size() ) + " multipliers" );
			for ( std::size_t m = 0; m < circuit.coils.size(); ++m )
				coils.setCurrent( circuit.coils[ m ],
				                  circuit.multipliers[ m ]*currents[ k ] );
		}
	}

	void CoilSet::setCurrent( std::size_t index, double current )
	{
		if ( index >= coilList.size() )
			throw std::out_of_range(
				"meq::CoilSet::setCurrent: index " + std::to_string( index )
				+ " is outside a set of " + std::to_string( coilList.size() )
				+ " coils" );
		coilList[ index ].setCurrent( current );
	}

	double CoilSet::f( double radius, double z ) const
	{
		// F = mu0 R j_phi, derived in the header. Summed rather than
		// short-circuited on the first hit, because overlapping coils really do
		// add their current densities.
		double density = 0.0;
		for ( Coil const &c : coilList )
			if ( c.contains( radius, z ) )
				density += c.currentDensity();

		return permeability*radius*density;
	}

	void CoilSet::fSlopes( double radius, double z, double &dFdR, double &dFdZ ) const
	{
		double density = 0.0;
		for ( Coil const &c : coilList )
			if ( c.contains( radius, z ) )
				density += c.currentDensity();
		dFdR = permeability*density;
		dFdZ = 0.0;
	}

	double CoilSet::totalCurrent() const
	{
		double sum = 0.0;
		for ( Coil const &c : coilList )
			sum += c.current();
		return sum;
	}

	int CoilSet::indexContaining( double radius, double z ) const
	{
		for ( std::size_t i = 0; i < coilList.size(); ++i )
			if ( coilList[ i ].contains( radius, z ) )
				return static_cast<int>( i );
		return -1;
	}

	double CoilSet::psi( double radius, double z ) const
	{
		double sum = 0.0;
		for ( Coil const &c : coilList )
			sum += coilPsi( c, radius, z, quadratureOrderValue, permeability );
		return sum;
	}

	double CoilSet::psiOf( std::size_t index, double radius, double z ) const
	{
		return coilPsi( coil( index ), radius, z, quadratureOrderValue,
		                permeability );
	}

	void CoilSet::gradPsi( double radius, double z,
	                       double &dPsiDr, double &dPsiDz ) const
	{
		// Delta* is linear, so the gradient of the sum is the sum of the
		// gradients, exactly as psi() sums the fields. An empty set gives
		// ( 0, 0 ) without evaluating anything.
		double totalR = 0.0;
		double totalZ = 0.0;
		for ( Coil const &one : coilList )
		{
			double gradR = 0.0;
			double gradZ = 0.0;
			coilGradPsi( one, radius, z, gradR, gradZ, quadratureOrderValue,
			             permeability );
			totalR += gradR;
			totalZ += gradZ;
		}
		dPsiDr = totalR;
		dPsiDz = totalZ;
	}

	void CoilSet::hessianPsi( double radius, double z, double &psiRR, double &psiRZ, double &psiZZ ) const
	{
		psiRR = 0.0;
		psiRZ = 0.0;
		psiZZ = 0.0;
		for ( Coil const &one : coilList )
		{
			double rr = 0.0, rz = 0.0, zz = 0.0;
			coilHessianPsi( one, radius, z, rr, rz, zz, quadratureOrderValue, permeability );
			psiRR += rr;
			psiRZ += rz;
			psiZZ += zz;
		}
	}

	void CoilSet::thirdPsi( double radius, double z, double &psiRRR, double &psiRRZ, double &psiRZZ,
	                        double &psiZZZ ) const
	{
		psiRRR = psiRRZ = psiRZZ = psiZZZ = 0.0;
		for ( Coil const &one : coilList )
		{
			double a = 0.0, b = 0.0, c = 0.0, d = 0.0;
			coilThirdPsi( one, radius, z, a, b, c, d, quadratureOrderValue, permeability );
			psiRRR += a;
			psiRRZ += b;
			psiRZZ += c;
			psiZZZ += d;
		}
	}

	void CoilSet::gradPsiOf( std::size_t index, double radius, double z,
	                         double &dPsiDr, double &dPsiDz ) const
	{
		coilGradPsi( coil( index ), radius, z, dPsiDr, dPsiDz, quadratureOrderValue,
		             permeability );
	}

	void CoilSet::flux( double radius, double z, double &qR, double &qZ ) const
	{
		gradPsi( radius, z, qR, qZ );
		// NaN on the axis in both components. gradPsi() is exactly zero there
		// and this divides it by zero; the limit is finite and is not reached.
		// See the header -- a semicircle centred on the axis MEETS it.
		qR /= radius;
		qZ /= radius;
	}

	void CoilSet::setQuadratureOrder( int order )
	{
		requireOrder( order, "meq::CoilSet::setQuadratureOrder" );
		quadratureOrderValue = order;
	}

	int CoilSet::quadratureOrder() const
	{
		return quadratureOrderValue;
	}

	double CoilSet::mu0() const
	{
		return permeability;
	}

	ExteriorCoilSet::ExteriorCoilSet( double mu0In )
		: permeability( mu0In ),
		  quadratureOrderValue( defaultCoilQuadratureOrder )
	{
		requireFinite( mu0In, "mu0", "meq::ExteriorCoilSet" );
		if ( !( mu0In > 0.0 ) )
			throw std::invalid_argument(
				"meq::ExteriorCoilSet: mu0 must be positive. Zero would leave "
				"every conductor silently inert -- psi() would be identically "
				"zero on Gamma and the coupled solve would converge beautifully "
				"to a machine with no conductors in it -- which is a worse "
				"outcome than an error. Normalised units want 1" );
	}

	void ExteriorCoilSet::add( Coil const &coil )
	{
		coilList.push_back( coil );
	}

	void ExteriorCoilSet::add( CurrentFilament const &filament )
	{
		filamentList.push_back( filament );
	}

	std::size_t ExteriorCoilSet::size() const
	{
		return coilList.size() + filamentList.size();
	}

	bool ExteriorCoilSet::empty() const
	{
		return coilList.empty() && filamentList.empty();
	}

	std::size_t ExteriorCoilSet::coilCount() const
	{
		return coilList.size();
	}

	std::size_t ExteriorCoilSet::filamentCount() const
	{
		return filamentList.size();
	}

	Coil const &ExteriorCoilSet::coil( std::size_t index ) const
	{
		if ( index >= coilList.size() )
			throw std::out_of_range(
				"meq::ExteriorCoilSet::coil: index " + std::to_string( index )
				+ " is outside a set of " + std::to_string( coilList.size() )
				+ " rectangular coils. The filaments have an index space of "
				"their own -- see filament()" );
		return coilList[ index ];
	}

	CurrentFilament const &ExteriorCoilSet::filament( std::size_t index ) const
	{
		if ( index >= filamentList.size() )
			throw std::out_of_range(
				"meq::ExteriorCoilSet::filament: index "
				+ std::to_string( index ) + " is outside a set of "
				+ std::to_string( filamentList.size() )
				+ " filaments. The rectangular coils have an index space of "
				"their own -- see coil()" );
		return filamentList[ index ];
	}

	std::vector<Coil> const &ExteriorCoilSet::coils() const
	{
		return coilList;
	}

	std::vector<CurrentFilament> const &ExteriorCoilSet::filaments() const
	{
		return filamentList;
	}

	double ExteriorCoilSet::totalCurrent() const
	{
		double sum = 0.0;
		for ( Coil const &c : coilList )
			sum += c.current();
		for ( CurrentFilament const &one : filamentList )
			sum += one.current();
		return sum;
	}

	double ExteriorCoilSet::psi( double radius, double z ) const
	{
		double sum = 0.0;
		for ( Coil const &c : coilList )
			sum += coilPsi( c, radius, z, quadratureOrderValue, permeability );
		for ( CurrentFilament const &one : filamentList )
			sum += filamentPsi( one, radius, z, permeability );
		return sum;
	}

	void ExteriorCoilSet::gradPsi( double radius, double z,
	                               double &dPsiDr, double &dPsiDz ) const
	{
		// Delta* is linear, so the gradient of the sum is the sum of the
		// gradients, exactly as psi() sums the fields. An empty set gives
		// ( 0, 0 ) without evaluating anything.
		double totalR = 0.0;
		double totalZ = 0.0;

		for ( Coil const &one : coilList )
		{
			double gradR = 0.0;
			double gradZ = 0.0;
			coilGradPsi( one, radius, z, gradR, gradZ, quadratureOrderValue,
			             permeability );
			totalR += gradR;
			totalZ += gradZ;
		}

		for ( CurrentFilament const &one : filamentList )
		{
			double gradR = 0.0;
			double gradZ = 0.0;
			filamentGradPsi( one, radius, z, gradR, gradZ, permeability );
			totalR += gradR;
			totalZ += gradZ;
		}

		dPsiDr = totalR;
		dPsiDz = totalZ;
	}

	void ExteriorCoilSet::flux( double radius, double z,
	                            double &qR, double &qZ ) const
	{
		gradPsi( radius, z, qR, qZ );
		// NaN on the axis in both components. gradPsi() is exactly zero there
		// and this divides it by zero; the limit is finite and is not reached.
		// See the header -- a semicircle centred on the axis MEETS it, and
		// GradShafranovSolver::conductorNormalFlux() is where the rule lives.
		qR /= radius;
		qZ /= radius;
	}

	double ExteriorCoilSet::clearance( double centreZ, double rhoGamma ) const
	{
		requireFinite( centreZ, "the centre height",
		               "meq::ExteriorCoilSet::clearance" );
		requireFinite( rhoGamma, "the radius of Gamma",
		               "meq::ExteriorCoilSet::clearance" );
		if ( !( rhoGamma > 0.0 ) )
			throw std::invalid_argument(
				"meq::ExteriorCoilSet::clearance: the radius of Gamma must be "
				"positive; got " + std::to_string( rhoGamma ) );

		// An empty set clears everything, and says so with an infinity rather
		// than with a large number a caller might mistake for a measurement.
		double least = std::numeric_limits<double>::infinity();

		for ( Coil const &one : coilList )
		{
			// The nearest point of the CLOSED rectangle to ( 0, centreZ ). The
			// centre is on the axis and Coil refuses R_min <= 0, so the nearest
			// radius is always R_min; only the height needs clamping. Taking the
			// nearest point rather than the centre is what makes a coil
			// straddling Gamma report a negative clearance.
			double const nearZ = std::min( std::max( centreZ, one.zMin() ),
			                               one.zMax() );
			least = std::min( least,
			                  std::hypot( one.minRadius(), nearZ - centreZ ) );
		}

		for ( CurrentFilament const &one : filamentList )
			least = std::min( least, std::hypot( one.radius(),
			                                     one.height() - centreZ ) );

		return least - rhoGamma;
	}

	void ExteriorCoilSet::setQuadratureOrder( int order )
	{
		requireOrder( order, "meq::ExteriorCoilSet::setQuadratureOrder" );
		quadratureOrderValue = order;
	}

	int ExteriorCoilSet::quadratureOrder() const
	{
		return quadratureOrderValue;
	}

	double ExteriorCoilSet::mu0() const
	{
		return permeability;
	}



	CoilAugmentedSource::CoilAugmentedSource( std::shared_ptr<Source const> plasmaIn,
	                                          std::shared_ptr<CoilSet const> coilsIn )
		: plasmaSource( std::move( plasmaIn ) ), coilSet( std::move( coilsIn ) )
	{
		if ( !plasmaSource )
			throw std::invalid_argument( "meq::CoilAugmentedSource: the plasma source is null" );
		if ( !coilSet )
			throw std::invalid_argument( "meq::CoilAugmentedSource: the coil set is null" );
	}

	double CoilAugmentedSource::f( double radius, double z, double psi ) const
	{
		return plasmaSource->f( radius, z, psi ) + coilSet->f( radius, z );
	}

	double CoilAugmentedSource::dFdPsi( double radius, double z, double psi ) const
	{
		// The coils contribute nothing: their current is data, not a function
		// of psi. Adding a zero here would be harmless and is left out so that
		// the asymmetry with f() is visible rather than buried.
		return plasmaSource->dFdPsi( radius, z, psi );
	}

	bool CoilAugmentedSource::d2FdPsi2( double radius, double z, double psi, double &out ) const
	{
		return plasmaSource->d2FdPsi2( radius, z, psi, out );
	}

	Source const & CoilAugmentedSource::plasma() const { return *plasmaSource; }
	CoilSet const & CoilAugmentedSource::coils() const { return *coilSet; }

	CoilSet const * CoilAugmentedSource::conductors() const
	{
		return coilSet.get();
	}

	CoilAugmentedNormalisedSource::CoilAugmentedNormalisedSource(
		std::shared_ptr<NormalisedSource> plasmaIn,
		std::shared_ptr<CoilSet const> coilsIn )
		: plasmaSource( std::move( plasmaIn ) ), coilSet( std::move( coilsIn ) )
	{
		if ( !plasmaSource )
			throw std::invalid_argument( "meq::CoilAugmentedNormalisedSource: the plasma source is null" );
		if ( !coilSet )
			throw std::invalid_argument( "meq::CoilAugmentedNormalisedSource: the coil set is null" );
	}

	double CoilAugmentedNormalisedSource::f( double radius, double z, double psi ) const
	{
		return plasmaSource->f( radius, z, psi ) + coilSet->f( radius, z );
	}

	double CoilAugmentedNormalisedSource::dFdPsi( double radius, double z, double psi ) const
	{
		return plasmaSource->dFdPsi( radius, z, psi );
	}

	void CoilAugmentedNormalisedSource::setNormalisation( double psiAxis, double psiBoundary )
	{
		plasmaSource->setNormalisation( psiAxis, psiBoundary );
	}

	double CoilAugmentedNormalisedSource::normalisation() const
	{
		return plasmaSource->normalisation();
	}

	PressureSource const *CoilAugmentedNormalisedSource::pressureSource() const
	{
		return plasmaSource->pressureSource();
	}

	double CoilAugmentedNormalisedSource::boundaryNormalisation() const
	{
		return plasmaSource->boundaryNormalisation();
	}

	void CoilAugmentedNormalisedSource::setCurrentScale( double scale )
	{
		plasmaSource->setCurrentScale( scale );
		NormalisedSource::setCurrentScale( scale );
	}

	double CoilAugmentedNormalisedSource::currentScale() const
	{
		return plasmaSource->currentScale();
	}

	double CoilAugmentedNormalisedSource::scaledF( double radius, double z,
	                                               double psi ) const
	{
		return plasmaSource->scaledF( radius, z, psi );
	}

	double CoilAugmentedNormalisedSource::scaledDFdPsi( double radius, double z,
	                                                    double psi ) const
	{
		return plasmaSource->scaledDFdPsi( radius, z, psi );
	}

	bool CoilAugmentedNormalisedSource::normalisationDerivatives(
		double radius, double z, double psi, double &dFdAxis,
		double &dFdBoundary ) const
	{
		// The coil term is independent of both normalisations, so the wrapped
		// source's answer IS the sum's answer.
		return plasmaSource->normalisationDerivatives( radius, z, psi, dFdAxis,
		                                               dFdBoundary );
	}

	bool CoilAugmentedNormalisedSource::d2FdPsi2( double radius, double z, double psi, double &out ) const
	{
		return plasmaSource->d2FdPsi2( radius, z, psi, out );
	}

	bool CoilAugmentedNormalisedSource::d2FdPsi2InsidePlasma( double radius, double z, double psi,
	                                                          double &out ) const
	{
		return plasmaSource->d2FdPsi2InsidePlasma( radius, z, psi, out );
	}

	bool CoilAugmentedNormalisedSource::normalisationDerivativesOfDFdPsi( double radius, double z, double psi,
	                                                                      double &dAxis, double &dBoundary ) const
	{
		return plasmaSource->normalisationDerivativesOfDFdPsi( radius, z, psi, dAxis, dBoundary );
	}

	bool CoilAugmentedNormalisedSource::normalisationDerivativesOfDFdPsiInsidePlasma( double radius, double z,
	                                                                                  double psi, double &dAxis,
	                                                                                  double &dBoundary ) const
	{
		return plasmaSource->normalisationDerivativesOfDFdPsiInsidePlasma( radius, z, psi, dAxis, dBoundary );
	}

	bool CoilAugmentedNormalisedSource::crossingDerivativesOfDFdPsi( double radius, double z, double psi, double &dW,
	                                                                 double &dWPrime, double &dWDoublePrime ) const
	{
		return plasmaSource->crossingDerivativesOfDFdPsi( radius, z, psi, dW, dWPrime, dWDoublePrime );
	}

	bool CoilAugmentedNormalisedSource::crossingDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi,
	                                                                             double &dW, double &dWPrime,
	                                                                             double &dWDoublePrime ) const
	{
		return plasmaSource->crossingDerivativesOfDFdPsiInsidePlasma( radius, z, psi, dW, dWPrime, dWDoublePrime );
	}

	bool CoilAugmentedNormalisedSource::tableDerivativesOfDFdPsi( double radius, double z, double psi,
	                                                              std::vector<SplineProfile const *> const &tables,
	                                                              std::vector<TableDerivative> &out ) const
	{
		return plasmaSource->tableDerivativesOfDFdPsi( radius, z, psi, tables, out );
	}

	bool CoilAugmentedNormalisedSource::tableDerivativesOfDFdPsiInsidePlasma(
		double radius, double z, double psi, std::vector<SplineProfile const *> const &tables,
		std::vector<TableDerivative> &out ) const
	{
		return plasmaSource->tableDerivativesOfDFdPsiInsidePlasma( radius, z, psi, tables, out );
	}

	void CoilAugmentedNormalisedSource::setPlasmaSupport( bool confined )
	{
		// ON THE WRAPPED SOURCE, not on this one. NormalisedSource::insidePlasma
		// reads whichever object's flag, and the plasma term is evaluated
		// through plasmaSource -- so setting it here would leave the source that
		// actually computes F unconfined, and the support would silently do
		// nothing.
		plasmaSource->setPlasmaSupport( confined );
		NormalisedSource::setPlasmaSupport( confined );
	}

	void CoilAugmentedNormalisedSource::setAxialBoundByElement( bool byElement )
	{
		plasmaSource->setAxialBoundByElement( byElement );
		NormalisedSource::setAxialBoundByElement( byElement );
	}

	void CoilAugmentedNormalisedSource::setPlasmaSupportRange( double lower, double upper )
	{
		plasmaSource->setPlasmaSupportRange( lower, upper );
		NormalisedSource::setPlasmaSupportRange( lower, upper );
	}

	void CoilAugmentedNormalisedSource::setPlasmaSupportShape(
		PlasmaSupportShape shape, double axialEdge )
	{
		// ON THE WRAPPED SOURCE FIRST, for setPlasmaSupport()'s reason -- and
		// first also because it validates: a refused edge throws before this
		// wrapper's own shape has been touched, so the two cannot disagree.
		plasmaSource->setPlasmaSupportShape( shape, axialEdge );
		NormalisedSource::setPlasmaSupportShape( shape, axialEdge );
	}

	double CoilAugmentedNormalisedSource::fOutsidePlasma( double radius, double z ) const
	{
		// The coil term and nothing else, and it is the SAME expression f() adds
		// -- so on an element the fill did not reach this class contributes
		// exactly what it would have contributed with the plasma term absent,
		// bit for bit rather than to round-off.
		return coilSet->f( radius, z );
	}

	bool CoilAugmentedNormalisedSource::admitsCutEdge() const
	{
		return plasmaSource->admitsCutEdge();
	}

	double CoilAugmentedNormalisedSource::fInsidePlasma( double radius, double z, double psi ) const
	{
		return plasmaSource->fInsidePlasma( radius, z, psi ) + coilSet->f( radius, z );
	}

	double CoilAugmentedNormalisedSource::dFdPsiInsidePlasma( double radius, double z, double psi ) const
	{
		return plasmaSource->dFdPsiInsidePlasma( radius, z, psi );
	}

	double CoilAugmentedNormalisedSource::edgeJump( double radius, double z ) const
	{
		return plasmaSource->edgeJump( radius, z );
	}

	double CoilAugmentedNormalisedSource::innerEdgeJump( double radius, double z ) const
	{
		return plasmaSource->innerEdgeJump( radius, z );
	}

	double CoilAugmentedNormalisedSource::scaledFInsidePlasma( double radius, double z, double psi ) const
	{
		return plasmaSource->scaledFInsidePlasma( radius, z, psi );
	}

	double CoilAugmentedNormalisedSource::scaledDFdPsiInsidePlasma( double radius, double z, double psi ) const
	{
		return plasmaSource->scaledDFdPsiInsidePlasma( radius, z, psi );
	}

	void CoilAugmentedNormalisedSource::normalisationDerivativesInsidePlasma( double radius, double z, double psi,
	                                                                         double &dFdAxis,
	                                                                         double &dFdBoundary ) const
	{
		plasmaSource->normalisationDerivativesInsidePlasma( radius, z, psi, dFdAxis, dFdBoundary );
	}

	void CoilAugmentedNormalisedSource::fInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR,
	                                                         double &dFdZ ) const
	{
		double coilR = 0.0, coilZ = 0.0;
		plasmaSource->fInsidePlasmaSlopes( radius, z, psi, dFdR, dFdZ );
		coilSet->fSlopes( radius, z, coilR, coilZ );
		dFdR += coilR;
		dFdZ += coilZ;
	}

	void CoilAugmentedNormalisedSource::scaledFInsidePlasmaSlopes( double radius, double z, double psi,
	                                                               double &dFdR, double &dFdZ ) const
	{
		plasmaSource->scaledFInsidePlasmaSlopes( radius, z, psi, dFdR, dFdZ );
	}

	void CoilAugmentedNormalisedSource::fOutsidePlasmaSlopes( double radius, double z, double &dFdR,
	                                                          double &dFdZ ) const
	{
		coilSet->fSlopes( radius, z, dFdR, dFdZ );
	}

	CoilSet const * CoilAugmentedNormalisedSource::conductors() const
	{
		return coilSet.get();
	}

	bool CoilAugmentedNormalisedSource::readsMidplane() const
	{
		return plasmaSource->readsMidplane();
	}

	bool CoilAugmentedNormalisedSource::readsVacuumMidplane() const
	{
		return plasmaSource->readsVacuumMidplane();
	}

	void CoilAugmentedNormalisedSource::setVacuumMidplaneField( MidplaneField const &field,
	                                                             double rMin, double rMax,
	                                                             double psiAxis,
	                                                             double psiBoundary, bool labelEdgeTerms )
	{
		plasmaSource->setVacuumMidplaneField( field, rMin, rMax, psiAxis, psiBoundary, labelEdgeTerms );
	}

	void CoilAugmentedNormalisedSource::setMidplaneCrossing( std::shared_ptr<Profile const> crossing )
	{
		plasmaSource->setMidplaneCrossing( std::move( crossing ) );
	}

	bool CoilAugmentedNormalisedSource::crossingDerivatives( double radius, double z, double psi,
	                                                         double &dFdW, double &dFdWPrime ) const
	{
		return plasmaSource->crossingDerivatives( radius, z, psi, dFdW, dFdWPrime );
	}

	bool CoilAugmentedNormalisedSource::tableDerivatives( double radius, double z, double psi,
	                                                      std::vector<SplineProfile const *> const &tables,
	                                                      std::vector<TableDerivative> &out ) const
	{
		return plasmaSource->tableDerivatives( radius, z, psi, tables, out );
	}

	bool CoilAugmentedNormalisedSource::tableDerivativesInsidePlasma( double radius, double z, double psi,
	                                                                  std::vector<SplineProfile const *> const &tables,
	                                                                  std::vector<TableDerivative> &out ) const
	{
		return plasmaSource->tableDerivativesInsidePlasma( radius, z, psi, tables, out );
	}

	void CoilAugmentedNormalisedSource::profileTables( std::vector<SplineProfile const *> &out ) const
	{
		plasmaSource->profileTables( out );
	}

	bool CoilAugmentedNormalisedSource::crossingDerivativesInsidePlasma( double radius, double z, double psi,
	                                                                     double &dFdW, double &dFdWPrime ) const
	{
		return plasmaSource->crossingDerivativesInsidePlasma( radius, z, psi, dFdW, dFdWPrime );
	}

	void CoilAugmentedNormalisedSource::tableReach( double psiLow, double psiHigh, TableReach &out ) const
	{
		plasmaSource->tableReach( psiLow, psiHigh, out );
	}

	NormalisedSource & CoilAugmentedNormalisedSource::plasma() const { return *plasmaSource; }
	CoilSet const & CoilAugmentedNormalisedSource::coils() const { return *coilSet; }

}
