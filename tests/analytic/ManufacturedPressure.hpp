#ifndef MEQ_TESTS_MANUFACTUREDPRESSURE_HPP
#define MEQ_TESTS_MANUFACTUREDPRESSURE_HPP

/*
 * An equilibrium posed by one pressure function P( psi_N, R, z, B ) whose
 * solution is known, ANISOTROPY-PLAN.md AN-7c.
 *
 * THE PRESSURE is
 *
 *     P = A( psi_N, R, z ) - ( c( psi_N, R, z )/mu0 ) ln B,
 *
 * so that |q| = B - mu0 dP/dB = B + c/B and Delta = -c/B^2: the root is
 * B = ( |q| + sqrt( |q|^2 - 4 c ) )/2 on the branch from Delta = 0, the
 * mirror limit is |q|^2 = 4 c, and either sign of c is a case. Both cross
 * blocks are there, c moving with psi_N.
 *
 * THE SOLUTION is psi = R^2 b( z )/2 + sin( 2R ) z/10, b = 1 + 3 cos( 1.7 z )/10,
 * whose B is about 1.3 on the box and vanishes nowhere on it. With
 * q = ( 1 + c/B^2 ) grad psi/R = grad psi/R + c R grad psi/|grad psi|^2,
 *
 *     div q = Delta* psi/R + grad( c R ).grad psi/|grad psi|^2
 *             + c R ( lap psi/|grad psi|^2 - 2 grad psi.H grad psi/|grad psi|^4 ),
 *
 * lap and div the plane's, grad( c R ) the total one. F = -R div q, and the
 * part of A linear in psi_N is what makes mu0 R^2 dP/dpsi that.
 *
 * MFEM-free.
 */

#include <cmath>

#include "meq/PressureFunction.hpp"

namespace meq
{
	namespace tests
	{
		/// B of |q| = B + c/B on the branch from Delta = 0, for a @a pressure
		/// that is -( c/mu0 ) ln B and what does not read B.
		inline FieldStrength logarithmicStrength( PressureFunction const &pressure, double c, double psiN, double r, double z,
		                                          double flux, double permeability )
		{
			double const discriminant = flux*flux - 4.0*c;
			FieldStrength out;
			if ( !( discriminant > 0.0 ) )
			{
				// Where the branch ends, B = sqrt( c ).
				out.field = std::sqrt( c );
				out.pressure = pressure.at( psiN, r, z, out.field );
				return out;
			}
			out.field = 0.5*( flux + std::sqrt( discriminant ) );
			out.pressure = pressure.at( psiN, r, z, out.field );
			out.stiffness = 1.0 - permeability*out.pressure.fieldField;
			out.byFlux = 1.0/out.stiffness;
			out.byPsi = permeability*out.pressure.psiField/out.stiffness;
			out.found = true;
			return out;
		}

		class ManufacturedPressure : public PressureFunction
		{
			public:
				/// psi_N is 0 at @a inner and 1 at @a outer.
				explicit ManufacturedPressure( double strengthIn, double inner = 0.1, double outer = 1.0, double mu0In = 1.0 )
					: strength( strengthIn ), innerFlux( inner ), outerFlux( outer ), mu0( mu0In )
				{
				}

				struct Solution
				{
					double psi, byR, byZ, byRR, byRZ, byZZ;
				};

				static Solution solution( double r, double z )
				{
					double const b = 1.0 + 0.3*std::cos( 1.7*z );
					double const bPrime = -0.51*std::sin( 1.7*z );
					double const bDouble = -0.867*std::cos( 1.7*z );
					return { 0.5*r*r*b + 0.1*std::sin( 2.0*r )*z,
					         r*b + 0.2*std::cos( 2.0*r )*z,
					         0.5*r*r*bPrime + 0.1*std::sin( 2.0*r ),
					         b - 0.4*std::sin( 2.0*r )*z,
					         r*bPrime + 0.2*std::cos( 2.0*r ),
					         0.5*r*r*bDouble };
				}

				/// q = ( 1 - Delta ) grad psi/R at the solution.
				void flux( double r, double z, double &qR, double &qZ ) const
				{
					Solution const s = solution( r, z );
					double const square = ( s.byR*s.byR + s.byZ*s.byZ )/( r*r );
					double const tension = 1.0 + coefficient( label( s.psi ), r, z ).value/square;
					qR = tension*s.byR/r;
					qZ = tension*s.byZ/r;
				}

				/// F = -R div q at the solution.
				double source( double r, double z ) const
				{
					Solution const s = solution( r, z );
					double const square = s.byR*s.byR + s.byZ*s.byZ;
					Coefficient const c = coefficient( label( s.psi ), r, z );
					double const span = outerFlux - innerFlux;
					double const byR = c.value + r*( c.byLabel*s.byR/span + c.byR );
					double const byZ = r*( c.byLabel*s.byZ/span + c.byZ );
					double const curvature = s.byR*( s.byRR*s.byR + s.byRZ*s.byZ ) + s.byZ*( s.byRZ*s.byR + s.byZZ*s.byZ );
					double const divergence = ( s.byRR - s.byR/r + s.byZZ )/r + ( byR*s.byR + byZ*s.byZ )/square
					                          + c.value*r*( ( s.byRR + s.byZZ )/square - 2.0*curvature/( square*square ) );
					return -r*divergence;
				}

				PressureValue at( double psiN, double r, double z, double field ) const override
				{
					Coefficient const c = coefficient( psiN, r, z );
					Solution const s = solution( r, z );
					double const exactLabel = label( s.psi );
					double const exactField = std::hypot( s.byR, s.byZ )/r;
					double const forcing = source( r, z )*( outerFlux - innerFlux )/( mu0*r*r ) - profilePrime( exactLabel )
					                       + coefficient( exactLabel, r, z ).byLabel*std::log( exactField )/mu0;
					double const logarithm = std::log( field );
					PressureValue out;
					out.value = 0.3*psiN*psiN + 0.2*std::sin( 2.0*psiN ) + psiN*forcing - c.value*logarithm/mu0;
					out.byPsi = profilePrime( psiN ) + forcing - c.byLabel*logarithm/mu0;
					out.psiPsi = 0.6 - 0.8*std::sin( 2.0*psiN ) - c.byLabelTwice*logarithm/mu0;
					out.byField = -c.value/( mu0*field );
					out.psiField = -c.byLabel/( mu0*field );
					out.fieldField = c.value/( mu0*field*field );
					return out;
				}

				FieldStrength fieldStrength( double psiN, double r, double z, double flux, double permeability ) const override
				{
					return logarithmicStrength( *this, coefficient( psiN, r, z ).value*permeability/mu0, psiN, r, z, flux, permeability );
				}

				double label( double psi ) const
				{
					return ( psi - innerFlux )/( outerFlux - innerFlux );
				}

				double inner() const { return innerFlux; }
				double outer() const { return outerFlux; }
				double permeability() const { return mu0; }

			private:
				struct Coefficient
				{
					double value, byLabel, byLabelTwice, byR, byZ;
				};

				Coefficient coefficient( double n, double r, double z ) const
				{
					return { strength*( 1.0 + 0.4*n + 0.3*n*n + 0.2*r*z ), strength*( 0.4 + 0.6*n ), 0.6*strength,
					         0.2*strength*z, 0.2*strength*r };
				}

				static double profilePrime( double n )
				{
					return 0.6*n + 0.4*std::cos( 2.0*n );
				}

				double strength;
				double innerFlux;
				double outerFlux;
				double mu0;
		};
	}
}

#endif // MEQ_TESTS_MANUFACTUREDPRESSURE_HPP
