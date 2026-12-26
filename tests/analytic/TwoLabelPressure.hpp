#ifndef MEQ_TESTS_TWOLABELPRESSURE_HPP
#define MEQ_TESTS_TWOLABELPRESSURE_HPP

/*
 * AN EQUILIBRIUM POSED BY ONE PRESSURE FUNCTION WHOSE Delta AND F BOTH JUMP
 * AT TWO LABELS, a mirror's box support (ANISOTROPY-PLAN.md AN-7c on the
 * exact cut rule). meq::analytic::TwoLabelEdge's circles,
 *
 *     phi = a_o^2 - ( R - R_0 )^2 - ( z - z_0 )^2 ,   T = a_o^2 - a_i^2 ,
 *
 * the plasma where 0 < phi < T, and everything a function of phi and position:
 *
 *     q = h( phi ) grad phi/R ,       h = 1 + kappa phi( T - phi ) inside, 1 outside,
 *     grad psi/R = w( phi ) q ,       w = w_0 + w_1 phi inside, 1 outside,
 *
 * so that psi is the quartic integral of h w inside and linear in phi outside:
 * psi is continuous with a KINK at each label, its slope there up by w, as q
 * is continuous and grad psi/R = q/( 1 - Delta ) is not. Outside, F is
 * -Delta* phi, one function of position on both sides; the plasma's own is
 *
 *     F = -( h - 1 ) Delta* phi - h' |grad phi|^2 ,   h' = -+ kappa T at the labels.
 *
 * THE PRESSURE is ManufacturedPressure's kind,
 *
 *     mu0 P = -c ln B + ... ,   c = -Delta B_e^2 ( 1 + beta( psi_N - N_e ) ) ,
 *
 * B_e and N_e the solution's, so |q| = B + c/B is the solution's q at the
 * solution's B, P_psiB and P_psipsi are there, and the part of P linear in
 * psi_N is what makes mu0 R^2 dP/dpsi the F above.
 *
 * In orientation @a sigma the solution is sigma psi: -1 is a mirror's, the
 * inner label the smaller flux. MFEM-free.
 */

#include <cmath>

#include "analytic/ManufacturedPressure.hpp"
#include "meq/PressureFunction.hpp"

namespace meq
{
	namespace tests
	{
		class TwoLabelPressure : public PressureFunction
		{
			public:
				/// 1/( 1 - Delta ) at the outer and at the inner label.
				struct Tension
				{
					double outer = 1.0;
					double inner = 1.0;
				};

				/// @a kappaT is kappa T, h' at the outer label: the jump of F.
				TwoLabelPressure( Tension tensionIn, double sigmaIn, double kappaT = 3.0, double outerRadiusIn = 0.3,
				                  double innerRadiusIn = 0.15 )
					: tension( tensionIn ), sigma( sigmaIn ), outerRadius( outerRadiusIn ), innerRadius( innerRadiusIn ),
					  width( outerRadiusIn*outerRadiusIn - innerRadiusIn*innerRadiusIn ), kappa( kappaT/width )
				{
				}

				double centre( int component ) const { return component == 0 ? 1.01 : 0.013; }
				double outer() const { return outerRadius; }
				double inner() const { return innerRadius; }
				double permeability() const { return 1.0; }
				/// The labels, psi_N = 1 and psi_N = 0.
				double outerLabel() const { return 0.0; }
				double innerLabel() const { return sigma*integral( width ); }

				double levelSet( double r, double z ) const
				{
					double const x = r - centre( 0 ), y = z - centre( 1 );
					return outerRadius*outerRadius - x*x - y*y;
				}

				bool plasmaAt( double r, double z ) const
				{
					double const phi = levelSet( r, z );
					return phi > 0.0 && phi < width;
				}

				double psi( double r, double z ) const
				{
					double const phi = levelSet( r, z );
					if ( phi <= 0.0 )
						return sigma*phi;
					return sigma*( phi < width ? integral( phi ) : integral( width ) + phi - width );
				}

				/// q = ( 1 - Delta ) grad psi/R.
				void flux( double r, double z, double &qR, double &qZ ) const
				{
					double const phi = levelSet( r, z );
					double const h = plasmaAt( r, z ) ? current( phi ) : 1.0;
					qR = -2.0*sigma*h*( r - centre( 0 ) )/r;
					qZ = -2.0*sigma*h*( z - centre( 1 ) )/r;
				}

				/// F outside the plasma, on both sides.
				double background( double r ) const
				{
					return -sigma*deltaStar( r );
				}

				/// The plasma's F at the solution, by the plasma's own formula
				/// wherever it is asked.
				double source( double r, double z ) const
				{
					double const phi = levelSet( r, z );
					return -sigma*( ( current( phi ) - 1.0 )*deltaStar( r )
					                + kappa*( width - 2.0*phi )*4.0*( outerRadius*outerRadius - phi ) );
				}

				PressureValue at( double n, double r, double z, double field ) const override
				{
					Point const s = point( r, z );
					double const offset = n - s.label;
					double const c = s.c*( 1.0 + slope*offset );
					double const byLabel = s.c*slope;
					double const forcing = source( r, z )*( outerLabel() - innerLabel() )/( r*r ) + logarithm( byLabel, s.field );
					PressureValue out;
					out.value = offset*forcing + 0.5*bend*offset*offset - logarithm( c, field );
					out.byPsi = forcing + bend*offset - logarithm( byLabel, field );
					out.psiPsi = bend;
					if ( s.c != 0.0 )
					{
						out.byField = -c/field;
						out.psiField = -byLabel/field;
						out.fieldField = c/( field*field );
					}
					return out;
				}

				FieldStrength fieldStrength( double n, double r, double z, double flux, double ) const override
				{
					Point const s = point( r, z );
					return logarithmicStrength( *this, s.c*( 1.0 + slope*( n - s.label ) ), n, r, z, flux, 1.0 );
				}

			private:
				/// The solution's psi_N, B and c, continued past the labels by
				/// the plasma's own formulae.
				struct Point
				{
					double label, field, c;
				};

				Point point( double r, double z ) const
				{
					double const phi = levelSet( r, z );
					double const w = weight( phi );
					double const field = 2.0*std::sqrt( outerRadius*outerRadius - phi )*std::abs( current( phi )*w )/r;
					return { 1.0 - integral( phi )/integral( width ), field, ( 1.0/w - 1.0 )*field*field };
				}

				/// c ln B, none of it at B = 0 where c is none.
				static double logarithm( double c, double field )
				{
					return c == 0.0 ? 0.0 : c*std::log( field );
				}

				static double deltaStar( double r )
				{
					return -4.0 + 2.0*( r - 1.01 )/r;
				}

				double current( double phi ) const
				{
					return 1.0 + kappa*phi*( width - phi );
				}

				double weight( double phi ) const
				{
					return tension.outer + ( tension.inner - tension.outer )*phi/width;
				}

				/// int_0^phi h w.
				double integral( double phi ) const
				{
					double const w0 = tension.outer, w1 = ( tension.inner - tension.outer )/width;
					double const phi2 = phi*phi;
					return w0*phi + 0.5*w1*phi2
					       + kappa*phi2*( w0*( 0.5*width - phi/3.0 ) + w1*phi*( width/3.0 - 0.25*phi ) );
				}

				/// beta, and P_psipsi: small, so that no eigenvalue is near.
				static constexpr double slope = 0.3;
				static constexpr double bend = 0.02;

				Tension tension;
				double sigma;
				double outerRadius;
				double innerRadius;
				double width;
				double kappa;
		};
	}
}

#endif // MEQ_TESTS_TWOLABELPRESSURE_HPP
