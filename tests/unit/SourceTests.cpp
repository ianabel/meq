// Unit tests for meq::Source and its implementations.
//
// The Grad-Shafranov right hand side
//
//     F( R, z, psi ) = mu0 R^2 p'( psi ) + ( g g' )( psi )
//
// is where a sign or a factor goes wrong silently: with a consistent-but-wrong F
// the solver still converges, to the wrong equilibrium, and nothing complains.
// Two families of test guard against that here.
//
//   * The Solov'ev source is checked against the closed form of HDG-GS-1 eq (10)
//     term by term, and against an MHDSource built from the constant profiles
//     that eq (10) comes from. If MHDSource's convention -- which of p' and g g'
//     carries the mu0, and which the R^2 -- were wrong, those two would disagree.
//   * dFdPsi is checked against a central difference of f(). meq closes the
//     nonlinearity with Newton rather than the papers' Picard iteration, so the
//     derivative is load-bearing, and it is exactly the quantity that can be
//     wrong without changing the converged answer. That test is deliberately the
//     longest thing in this file.

#define BOOST_TEST_MODULE SourceTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "meq/Source.hpp"

#include "SlopeLadder.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace
{

	// A profile given by a pair of closed-form functions, so that a test can hand
	// a Source a derivative that is exactly right by construction. Also the
	// smallest possible check that Profile really is usable as an interface.
	class AnalyticProfile : public meq::Profile
	{
		public:
			// The second derivative is optional because meq::MHDSource never asks
			// for one -- it stores the pre-multiplied products, so F costs one
			// evaluation and dF/dpsi one prime(). A caller that does ask and did
			// not supply it gets a throw rather than a plausible zero.
			AnalyticProfile( std::function<double( double )> value, std::function<double( double )> derivative,
				std::function<double( double )> secondDerivative = {} )
				: valueFunction( std::move( value ) ), derivativeFunction( std::move( derivative ) ),
				  secondDerivativeFunction( std::move( secondDerivative ) )
			{
			}

			double operator()( double psi ) const override
			{
				return valueFunction( psi );
			}

			double prime( double psi ) const override
			{
				return derivativeFunction( psi );
			}

			double doublePrime( double psi ) const override
			{
				if ( !secondDerivativeFunction )
					throw std::logic_error( "AnalyticProfile: this profile was built without a second derivative" );

				return secondDerivativeFunction( psi );
			}

		private:
			std::function<double( double )> valueFunction;
			std::function<double( double )> derivativeFunction;
			std::function<double( double )> secondDerivativeFunction;
	};

	// p'( psi ) and p''( psi ): non-polynomial, non-monotonic, and with a
	// derivative that changes sign inside [ 0, 1 ], so that a dropped or
	// mis-scaled term cannot hide.
	double pressureDerivative( double psi )
	{
		return 1.0 + 0.8*std::sin( 4.0*psi ) - 0.5*psi*psi;
	}

	double pressureSecondDerivative( double psi )
	{
		return 3.2*std::cos( 4.0*psi ) - psi;
	}

	// ( g g' )( psi ) and its derivative, deliberately a different shape again.
	double ggPrimeValue( double psi )
	{
		return 0.4*std::exp( -2.0*psi ) + 0.25*std::tanh( 3.0*psi - 1.0 );
	}

	double ggPrimeDerivative( double psi )
	{
		double const coshTerm = std::cosh( 3.0*psi - 1.0 );
		return -0.8*std::exp( -2.0*psi ) + 0.75/( coshTerm*coshTerm );
	}

	std::shared_ptr<meq::Profile const> analyticPressureProfile( double scale = 1.0 )
	{
		return std::make_shared<AnalyticProfile>(
			[ scale ]( double psi ) { return scale*pressureDerivative( psi ); },
			[ scale ]( double psi ) { return scale*pressureSecondDerivative( psi ); } );
	}

	std::shared_ptr<meq::Profile const> analyticGGPrimeProfile()
	{
		return std::make_shared<AnalyticProfile>( ggPrimeValue, ggPrimeDerivative );
	}

	std::shared_ptr<meq::Profile const> constantProfile( double value )
	{
		return std::make_shared<meq::ConstantProfile>( value );
	}

	// Absolute comparison with a floor of one, so a quantity passing through zero
	// does not make a relative tolerance meaningless.
	void checkClose( double actual, double expected, double tolerance, char const * what, double where )
	{
		double const scale = std::max( 1.0, std::fabs( expected ) );
		BOOST_CHECK_MESSAGE( std::fabs( actual - expected ) <= tolerance*scale,
			what << " at " << where << ": got " << actual << ", expected " << expected
			<< " (difference " << actual - expected << ", allowed " << tolerance*scale << ")" );
	}

	// dF/dpsi by central differences of f() at fixed ( R, z ).
	double differenceDFdPsi( meq::Source const & source, double radius, double z, double psi, double h )
	{
		return ( source.f( radius, z, psi + h ) - source.f( radius, z, psi - h ) )/( 2.0*h );
	}

	// The check that protects the Newton solve: the analytic derivative against a
	// difference of the residual's own source term, over a range of radii and
	// fluxes.
	void checkDerivativeAgainstDifferences( meq::Source const & source, std::vector<double> const & radii,
		double psiLower, double psiUpper, int samples, double h, double tolerance, char const * what )
	{
		for ( double radius : radii )
		{
			for ( int i = 0; i <= samples; ++i )
			{
				double const psi = psiLower + ( psiUpper - psiLower )*i/samples;
				double const analytic = source.dFdPsi( radius, 0.0, psi );
				double const difference = differenceDFdPsi( source, radius, 0.0, psi, h );

				BOOST_CHECK_MESSAGE( std::fabs( analytic - difference ) <= tolerance*std::max( 1.0, std::fabs( difference ) ),
					what << ": dFdPsi disagrees with a central difference at R = " << radius << ", psi = " << psi
					<< ": analytic " << analytic << ", difference " << difference
					<< " (error " << analytic - difference << ")" );
			}
		}
	}

	std::vector<double> const testRadii{ 0.25, 0.6, 1.0, 2.5, 6.2 };

}

BOOST_AUTO_TEST_SUITE( soloviev_source_tests )

BOOST_AUTO_TEST_CASE( f_matches_the_closed_form )
{
	// HDG-GS-1 eq (10): with mu0 p' = -C, g g' = -A and the flux normalised so
	// that A + C = 1, F = -( ( 1 - A ) R^2 + A ).
	for ( double a : { -0.52, -0.115, 0.0, 0.25, 1.0, 2.0 } )
	{
		meq::SolovievSource const source( a );

		BOOST_CHECK_EQUAL( source.a(), a );
		checkClose( source.a() + source.c(), 1.0, 1e-15, "A + C", a );

		for ( double radius : testRadii )
		{
			for ( double z : { -1.7, 0.0, 0.9 } )
			{
				for ( double psi : { -0.5, 0.0, 0.37, 1.0, 2.0 } )
				{
					double const expected = -( ( 1.0 - a )*radius*radius + a );
					checkClose( source.f( radius, z, psi ), expected, 1e-14, "Solov'ev F", radius );
				}
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( f_does_not_depend_on_z_or_psi )
{
	meq::SolovievSource const source( -0.115 );
	double const reference = source.f( 1.3, 0.0, 0.0 );

	for ( double z : { -3.0, -0.4, 0.0, 2.2 } )
		for ( double psi : { -2.0, 0.0, 0.5, 11.0 } )
			BOOST_CHECK_EQUAL( source.f( 1.3, z, psi ), reference );
}

BOOST_AUTO_TEST_CASE( dfdpsi_is_identically_zero )
{
	// Not "small": exactly zero. The Solov'ev problem is linear in psi, and a
	// Newton solve on it has to converge in a single step.
	for ( double a : { -0.52, 0.0, 0.5, 1.0 } )
	{
		meq::SolovievSource const source( a );

		for ( double radius : testRadii )
			for ( double z : { -1.0, 0.0, 1.0 } )
				for ( double psi : { -1.0, 0.0, 0.5, 1.0, 4.0 } )
					BOOST_CHECK_EQUAL( source.dFdPsi( radius, z, psi ), 0.0 );
	}
}

BOOST_AUTO_TEST_CASE( agrees_with_the_equivalent_mhd_source )
{
	// The Solov'ev profiles are mu0 p' = -C and g g' = -A with C = 1 - A. Building
	// an MHDSource from exactly those constants and getting the same F is a check
	// on MHDSource's convention: which profile carries the mu0 R^2, and which
	// stands alone.
	for ( double a : { -0.52, 0.0, 0.3, 1.0 } )
	{
		meq::SolovievSource const soloviev( a );
		double const c = 1.0 - a;

		// In normalised units, mu0 = 1, so p' = -C directly.
		meq::MHDSource const normalised( constantProfile( -c ), constantProfile( -a ), 1.0 );

		// And in SI, where p' = -C/mu0 and the g g' profile is untouched.
		meq::MHDSource const si( constantProfile( -c/meq::vacuumPermeability ), constantProfile( -a ) );

		for ( double radius : testRadii )
		{
			checkClose( normalised.f( radius, 0.4, 0.7 ), soloviev.f( radius, 0.4, 0.7 ), 1e-14, "normalised MHDSource against Solov'ev", radius );
			checkClose( si.f( radius, 0.4, 0.7 ), soloviev.f( radius, 0.4, 0.7 ), 1e-13, "SI MHDSource against Solov'ev", radius );
			BOOST_CHECK_EQUAL( normalised.dFdPsi( radius, 0.4, 0.7 ), 0.0 );
			BOOST_CHECK_EQUAL( si.dFdPsi( radius, 0.4, 0.7 ), 0.0 );
		}
	}
}

BOOST_AUTO_TEST_CASE( rejects_a_non_finite_parameter )
{
	BOOST_CHECK_THROW( meq::SolovievSource( std::nan( "" ) ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::SolovievSource( std::numeric_limits<double>::infinity() ), std::invalid_argument );
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE( mhd_source_tests )

BOOST_AUTO_TEST_CASE( f_is_mu0_r_squared_pprime_plus_ggprime )
{
	// Isolate the two terms. The pressure term, and only the pressure term,
	// carries mu0 R^2; the g g' term is added as it stands. Getting this backwards
	// is the single most likely way to produce a converged, wrong equilibrium.
	{
		meq::MHDSource const pressureOnly( constantProfile( 2.0 ), constantProfile( 0.0 ), 3.0 );
		for ( double radius : testRadii )
			checkClose( pressureOnly.f( radius, 0.0, 0.5 ), 3.0*radius*radius*2.0, 1e-14, "pressure term", radius );
	}

	{
		meq::MHDSource const currentOnly( constantProfile( 0.0 ), constantProfile( -1.25 ), 3.0 );
		for ( double radius : testRadii )
		{
			// No mu0 and no R^2 on this one, at any radius.
			BOOST_CHECK_EQUAL( currentOnly.f( radius, 0.0, 0.5 ), -1.25 );
		}
	}

	// Both together, with profiles that actually vary.
	meq::MHDSource const source( analyticPressureProfile(), analyticGGPrimeProfile(), 1.0 );
	for ( double radius : testRadii )
	{
		for ( double psi : { 0.0, 0.15, 0.5, 0.9, 1.0 } )
		{
			double const expected = radius*radius*pressureDerivative( psi ) + ggPrimeValue( psi );
			checkClose( source.f( radius, -0.3, psi ), expected, 1e-14, "F against its definition", psi );
		}
	}
}

BOOST_AUTO_TEST_CASE( mu0_defaults_to_the_si_value_and_can_be_overridden )
{
	meq::MHDSource const standard( constantProfile( 1.0 ), constantProfile( 0.0 ) );
	meq::MHDSource const normalised( constantProfile( 1.0 ), constantProfile( 0.0 ), 1.0 );

	// Written out rather than taken from the header, so that a change to the
	// constant has to be made deliberately in two places.
	double const siPermeability = 4.0e-7*3.14159265358979323846;

	checkClose( standard.mu0(), siPermeability, 1e-15, "default mu0", 0.0 );
	BOOST_CHECK_EQUAL( normalised.mu0(), 1.0 );
	checkClose( standard.f( 2.0, 0.0, 0.5 ), siPermeability*4.0, 1e-14, "F with the default mu0", 2.0 );
	BOOST_CHECK_EQUAL( normalised.f( 2.0, 0.0, 0.5 ), 4.0 );
}

BOOST_AUTO_TEST_CASE( dfdpsi_matches_the_profile_derivatives_term_by_term )
{
	// With one profile constant, dFdPsi must be exactly the other profile's
	// derivative, scaled the same way its value is scaled in F.
	{
		meq::MHDSource const pressureOnly( analyticPressureProfile(), constantProfile( 7.0 ), 2.5 );
		for ( double radius : testRadii )
			for ( double psi : { 0.0, 0.2, 0.55, 1.0 } )
				checkClose( pressureOnly.dFdPsi( radius, 0.0, psi ), 2.5*radius*radius*pressureSecondDerivative( psi ), 1e-14, "pressure contribution to dFdPsi", psi );
	}

	{
		meq::MHDSource const currentOnly( constantProfile( 7.0 ), analyticGGPrimeProfile(), 2.5 );
		for ( double radius : testRadii )
			for ( double psi : { 0.0, 0.2, 0.55, 1.0 } )
				checkClose( currentOnly.dFdPsi( radius, 0.0, psi ), ggPrimeDerivative( psi ), 1e-14, "g g' contribution to dFdPsi", psi );
	}

	// And the pressure contribution scales as R^2 while the other does not.
	meq::MHDSource const source( analyticPressureProfile(), analyticGGPrimeProfile(), 1.0 );
	double const psi = 0.42;
	double const atOne = source.dFdPsi( 1.0, 0.0, psi );
	double const atTwo = source.dFdPsi( 2.0, 0.0, psi );
	double const ggContribution = ggPrimeDerivative( psi );
	checkClose( atTwo - ggContribution, 4.0*( atOne - ggContribution ), 1e-13, "R^2 scaling of the pressure term", 2.0 );
}

BOOST_AUTO_TEST_CASE( dfdpsi_agrees_with_a_central_difference )
{
	// The test that protects the Newton solve. Both terms of F vary with psi here,
	// and mu0 = 1 so that neither term is numerically negligible against the
	// other: with the SI mu0 and an O(1) pressure profile the pressure term is
	// 1e-6 of the total, and an error in it would hide inside the tolerance.
	meq::MHDSource const source( analyticPressureProfile(), analyticGGPrimeProfile(), 1.0 );

	checkDerivativeAgainstDifferences( source, testRadii, 0.0, 1.0, 200, 1e-5, 1e-6, "analytic profiles, mu0 = 1" );

	// Again with a smaller step, to show the agreement is limited by the
	// difference formula rather than by a discrepancy that would survive h -> 0.
	checkDerivativeAgainstDifferences( source, testRadii, 0.0, 1.0, 50, 1e-4, 1e-6, "analytic profiles, h = 1e-4" );

	// And beyond the nominal [ 0, 1 ], where a Newton iterate can stray.
	checkDerivativeAgainstDifferences( source, testRadii, -0.5, 1.5, 100, 1e-5, 1e-6, "analytic profiles, psi outside [0,1]" );
}

BOOST_AUTO_TEST_CASE( dfdpsi_agrees_with_a_central_difference_in_si_units )
{
	// The same check with the real mu0, and a pressure profile of a realistic
	// size ( p' ~ 1/mu0 ) so that both terms of F are of comparable magnitude and
	// the pressure term is genuinely being tested.
	meq::MHDSource const source( analyticPressureProfile( 1.0/meq::vacuumPermeability ), analyticGGPrimeProfile() );

	checkDerivativeAgainstDifferences( source, testRadii, 0.0, 1.0, 200, 1e-5, 1e-6, "SI units" );
}

BOOST_AUTO_TEST_CASE( dfdpsi_agrees_with_a_central_difference_for_spline_profiles )
{
	// The configuration-file path: both profiles tabulated and interpolated. Here
	// dFdPsi is a derivative of the interpolants, so the difference is taken away
	// from the knots, where the interpolant is only C^1.
	unsigned int const intervals = 32;
	auto const pPrimeSpline = std::make_shared<meq::SplineProfile>( pressureDerivative, pressureSecondDerivative, intervals );
	auto const ggPrimeSpline = std::make_shared<meq::SplineProfile>( ggPrimeValue, ggPrimeDerivative, intervals );

	meq::MHDSource const source( pPrimeSpline, ggPrimeSpline, 1.0 );

	for ( double radius : testRadii )
	{
		for ( unsigned int i = 0; i < intervals; ++i )
		{
			double const psi = ( i + 0.5 )/intervals;
			double const analytic = source.dFdPsi( radius, 0.0, psi );
			double const difference = differenceDFdPsi( source, radius, 0.0, psi, 1e-6 );
			checkClose( analytic, difference, 1e-6, "spline dFdPsi against a central difference", psi );
		}
	}

	// The spline source should also be close to the analytic one it was sampled
	// from -- a much weaker statement than the derivative check above, but it
	// catches a profile wired into the wrong slot.
	meq::MHDSource const exact( analyticPressureProfile(), analyticGGPrimeProfile(), 1.0 );
	for ( double radius : testRadii )
	{
		for ( int i = 0; i <= 40; ++i )
		{
			double const psi = i/40.0;
			checkClose( source.f( radius, 0.0, psi ), exact.f( radius, 0.0, psi ), 1e-4, "spline F against analytic F", psi );
		}
	}
}

BOOST_AUTO_TEST_CASE( an_out_of_range_flux_is_continued_rather_than_thrown )
{
	// A Newton iterate overshoots; the profiles continue and then flatten, so F
	// stays finite and bounded, nothing escapes into the quadrature loop, and
	// dF/dpsi is continuous across each end -- which is what the table
	// derivative's rate needs (M-360).
	auto const pPrimeSpline = std::make_shared<meq::SplineProfile>( pressureDerivative, pressureSecondDerivative, 8 );
	auto const ggPrimeSpline = std::make_shared<meq::SplineProfile>( ggPrimeValue, ggPrimeDerivative, 8 );
	meq::MHDSource const source( pPrimeSpline, ggPrimeSpline, 1.0 );

	for ( double psi : { -12.0, -1.0, 2.0, 40.0 } )
	{
		BOOST_CHECK_NO_THROW( source.f( 1.5, 0.0, psi ) );
		BOOST_CHECK( std::isfinite( source.f( 1.5, 0.0, psi ) ) );
		// Far out the continuation is flat, so the source adds nothing to the
		// Jacobian there.
		BOOST_CHECK_EQUAL( source.dFdPsi( 1.5, 0.0, psi ), 0.0 );
	}

	// And continuous across each end.
	for ( double const end : { 0.0, 1.0 } )
		checkClose( source.dFdPsi( 1.5, 0.0, end - 1e-10 ), source.dFdPsi( 1.5, 0.0, end + 1e-10 ), 1e-7,
		            "dF/dpsi across an end", end );

	// Bounded: F at 5 is F at 1 plus the taper's whole reach, w/2 of the slope.
	double const w = meq::tableContinuationWidth;
	double const slope = source.dFdPsi( 1.5, 0.0, 1.0 );
	checkClose( source.f( 1.5, 0.0, 5.0 ), source.f( 1.5, 0.0, 1.0 ) + 0.5*w*slope, 1e-12,
	            "F continued above the table", 5.0 );
}

BOOST_AUTO_TEST_CASE( rejects_null_profiles_and_a_non_finite_mu0 )
{
	std::shared_ptr<meq::Profile const> const good = constantProfile( 1.0 );
	std::shared_ptr<meq::Profile const> const none;

	BOOST_CHECK_THROW( meq::MHDSource( none, good ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::MHDSource( good, none ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::MHDSource( none, none ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::MHDSource( good, good, std::nan( "" ) ), std::invalid_argument );
	BOOST_CHECK_NO_THROW( meq::MHDSource( good, good ) );
}

BOOST_AUTO_TEST_CASE( shares_ownership_of_its_profiles )
{
	auto pressure = std::make_shared<meq::ConstantProfile>( 3.0 );
	auto current = std::make_shared<meq::ConstantProfile>( -1.0 );

	meq::MHDSource const source( pressure, current, 1.0 );
	BOOST_CHECK_EQUAL( pressure.use_count(), 2 );

	pressure.reset();
	current.reset();

	// The source keeps them alive.
	BOOST_CHECK_EQUAL( source.f( 2.0, 0.0, 0.5 ), 4.0*3.0 - 1.0 );
	BOOST_CHECK_EQUAL( source.pPrime()( 0.5 ), 3.0 );
	BOOST_CHECK_EQUAL( source.ggPrime()( 0.5 ), -1.0 );
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE( normalised_mhd_source_tests )

/*
 * THE NORMALISATION IS ONE FACTOR IN f() AND TWO IN dFdPsi(), and getting the
 * second one wrong is the classic error: it leaves the converged answer exactly
 * where it was and costs only the order of the Newton convergence to it. See
 * CLAUDE.md, "A wrong Jacobian is invisible to a convergence table".
 */
BOOST_AUTO_TEST_CASE( f_carries_one_factor_of_the_normalisation )
{
	double const psiAxis = 0.37;
	meq::NormalisedMHDSource source( analyticPressureProfile(), analyticGGPrimeProfile(),
	                                 psiAxis, 1.0 );

	for ( double radius : testRadii )
	{
		for ( int i = 0; i <= 10; ++i )
		{
			double const psi = psiAxis*i/10.0;
			double const psiN = psi/psiAxis;
			double const expected = ( radius*radius*pressureDerivative( psiN ) + ggPrimeValue( psiN ) )
			                        /psiAxis;
			checkClose( source.f( radius, 0.0, psi ), expected, 1e-14, "normalised F", psi );
		}
	}
}

BOOST_AUTO_TEST_CASE( dfdpsi_carries_two )
{
	double const psiAxis = 0.37;
	meq::NormalisedMHDSource source( analyticPressureProfile(), analyticGGPrimeProfile(),
	                                 psiAxis, 1.0 );

	for ( double radius : testRadii )
	{
		for ( int i = 0; i <= 10; ++i )
		{
			double const psi = psiAxis*i/10.0;
			double const psiN = psi/psiAxis;
			double const expected = ( radius*radius*pressureSecondDerivative( psiN )
			                          + ggPrimeDerivative( psiN ) )/( psiAxis*psiAxis );
			checkClose( source.dFdPsi( radius, 0.0, psi ), expected, 1e-14,
			            "normalised dF/dpsi", psi );
		}
	}
}

/*
 * AND THE FINITE DIFFERENCE, AT SEVERAL NORMALISATIONS -- because this check is
 * the one that CANNOT see the thing the bordered Newton exists for. f() and
 * dFdPsi() are both evaluated at whatever normalisation is currently set, so
 * they agree with each other however wrong that normalisation is. What a
 * difference of f() in psi cannot detect is a missing dF/dpsi_ax, and nothing in
 * a unit test can: only a difference of the ASSEMBLED residual can, which is
 * what tests/convergence/HighBetaConvergence.cpp measures.
 */
BOOST_AUTO_TEST_CASE( dfdpsi_agrees_with_a_central_difference_at_every_normalisation )
{
	meq::NormalisedMHDSource source( analyticPressureProfile(), analyticGGPrimeProfile(),
	                                 1.0, 1.0 );

	for ( double psiAxis : { 0.05, 0.5, 1.0, 4.0, 40.0 } )
	{
		source.setNormalisation( psiAxis );
		BOOST_CHECK_EQUAL( source.normalisation(), psiAxis );
		checkDerivativeAgainstDifferences( source, testRadii, 0.05*psiAxis, 0.95*psiAxis,
		                                   20, 1e-7*psiAxis, 1e-6,
		                                   "NormalisedMHDSource" );
	}
}

/*
 * A NORMALISATION OF ZERO IS A THROW AND NOT AN INFINITY. The degenerate fixed
 * point the outer iteration used to find is psi_ax running to zero with psi
 * shrinking beside it, so an iterate that reaches it must say so rather than
 * quietly returning 1/0 -- the bordered Newton's line search catches this throw
 * and rejects the step that caused it.
 */
BOOST_AUTO_TEST_CASE( rejects_a_normalisation_of_zero )
{
	BOOST_CHECK_THROW( meq::NormalisedMHDSource( analyticPressureProfile(),
	                                             analyticGGPrimeProfile(), 0.0, 1.0 ),
	                   std::invalid_argument );

	meq::NormalisedMHDSource source( analyticPressureProfile(), analyticGGPrimeProfile(),
	                                 1.0, 1.0 );
	BOOST_CHECK_THROW( source.setNormalisation( 0.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( source.setNormalisation( std::numeric_limits<double>::quiet_NaN() ),
	                   std::invalid_argument );

	// And it is unchanged by a rejected attempt, so a caught throw leaves a
	// usable source behind.
	BOOST_CHECK_EQUAL( source.normalisation(), 1.0 );
}

BOOST_AUTO_TEST_CASE( rejects_null_profiles )
{
	BOOST_CHECK_THROW( meq::NormalisedMHDSource( nullptr, analyticGGPrimeProfile(), 1.0, 1.0 ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( meq::NormalisedMHDSource( analyticPressureProfile(), nullptr, 1.0, 1.0 ),
	                   std::invalid_argument );
}

/*
 * THE SAME SOURCE AS MHDSource WHEN THE NORMALISATION IS ONE, which is the
 * cross-check that no sign or factor drifted between the two classes. At
 * psi_ax = 1 the chain rule contributes nothing and the two must agree exactly.
 */
BOOST_AUTO_TEST_CASE( agrees_with_the_unnormalised_source_at_unit_normalisation )
{
	meq::MHDSource plain( analyticPressureProfile(), analyticGGPrimeProfile(), 1.0 );
	meq::NormalisedMHDSource normalised( analyticPressureProfile(), analyticGGPrimeProfile(),
	                                     1.0, 1.0 );

	for ( double radius : testRadii )
	{
		for ( int i = 0; i <= 10; ++i )
		{
			double const psi = i/10.0;
			BOOST_CHECK_EQUAL( normalised.f( radius, 0.0, psi ), plain.f( radius, 0.0, psi ) );
			BOOST_CHECK_EQUAL( normalised.dFdPsi( radius, 0.0, psi ), plain.dFdPsi( radius, 0.0, psi ) );
		}
	}
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE( source_interface_tests )

BOOST_AUTO_TEST_CASE( implementations_are_usable_polymorphically )
{
	// The class this replaces inherited *privately* from its abstract base, so it
	// could never be held or called as one -- which is why the plasma model was
	// never wired up. These conversions are the regression test: they do not
	// compile under private inheritance.
	static_assert( std::is_base_of_v<meq::Source, meq::MHDSource>, "MHDSource must be a Source" );
	static_assert( std::is_base_of_v<meq::Source, meq::SolovievSource>, "SolovievSource must be a Source" );
	static_assert( std::is_base_of_v<meq::Source, meq::NormalisedSource>, "NormalisedSource must be a Source" );
	static_assert( std::is_base_of_v<meq::NormalisedSource, meq::NormalisedMHDSource>, "NormalisedMHDSource must be a NormalisedSource" );
	static_assert( std::is_convertible_v<meq::MHDSource *, meq::Source *>, "MHDSource must convert to its base" );
	static_assert( std::is_convertible_v<meq::SolovievSource *, meq::Source *>, "SolovievSource must convert to its base" );
	static_assert( std::has_virtual_destructor_v<meq::Source>, "a Source is deleted through a base pointer" );

	std::vector<std::unique_ptr<meq::Source>> sources;
	sources.push_back( std::make_unique<meq::SolovievSource>( -0.115 ) );
	sources.push_back( std::make_unique<meq::MHDSource>( analyticPressureProfile(), analyticGGPrimeProfile(), 1.0 ) );
	sources.push_back( std::make_unique<meq::NormalisedMHDSource>( analyticPressureProfile(), analyticGGPrimeProfile(), 0.8, 1.0 ) );

	for ( auto const & source : sources )
	{
		BOOST_CHECK( std::isfinite( source->f( 1.4, 0.2, 0.6 ) ) );
		BOOST_CHECK( std::isfinite( source->dFdPsi( 1.4, 0.2, 0.6 ) ) );

		// Every Source, whatever it is, must have a derivative consistent with its
		// own value: this is the loop the Newton solve will run inside.
		checkDerivativeAgainstDifferences( *source, { 1.4 }, 0.05, 0.95, 20, 1e-5, 1e-6, "through Source&" );
	}
}

BOOST_AUTO_TEST_SUITE_END()

/*
 * THE BOUNDARY FLUX, WHICH USED TO BE ASSUMED ZERO.
 *
 * meq::NormalisedSource's profiles are functions of
 * Psi = ( psi - psi_bnd )/( psi_ax - psi_bnd ). MEQ's fixed-boundary problem has
 * psi = 0 on Gamma, so psi_bnd vanished and the class was written as
 * Psi = psi/psi_ax. FB-3 makes it an unknown -- the flux
 * at the limiter contact or the X-point -- so it has to be settable first.
 *
 * THE PROPERTY IS A TRANSLATION, AND IT IS EXACT RATHER THAN APPROXIMATE.
 * Psi depends on psi and psi_bnd only through their difference, so
 *
 *     F( psi ; psi_ax, psi_bnd )  ==  F( psi - psi_bnd ; psi_ax - psi_bnd, 0 )
 *
 * identically -- the SAME arithmetic, not merely the same value -- and asserting
 * it bit for bit is what catches a span written as psi_ax where it should be
 * psi_ax - psi_bnd. A tolerance would let that through wherever psi_bnd happens
 * to be small.
 */
BOOST_AUTO_TEST_CASE( the_boundary_flux_enters_only_through_the_span )
{
	double const psiAxis = 0.37;
	double const psiBoundary = -0.11;      // deliberately of the other sign

	meq::NormalisedMHDSource shifted( analyticPressureProfile(),
	                                  analyticGGPrimeProfile(), psiAxis, 1.0 );
	shifted.setNormalisation( psiAxis, psiBoundary );

	meq::NormalisedMHDSource translated( analyticPressureProfile(),
	                                     analyticGGPrimeProfile(), psiAxis, 1.0 );
	translated.setNormalisation( psiAxis - psiBoundary, 0.0 );

	BOOST_TEST( shifted.boundaryNormalisation() == psiBoundary );
	BOOST_TEST( translated.boundaryNormalisation() == 0.0 );

	double worstF = 0.0;
	double worstD = 0.0;
	for ( double radius : testRadii )
	{
		for ( int i = -3; i <= 13; ++i )
		{
			double const psi = psiBoundary + ( psiAxis - psiBoundary )*i/10.0;
			worstF = std::max( worstF, std::abs(
				shifted.f( radius, 0.0, psi )
				- translated.f( radius, 0.0, psi - psiBoundary ) ) );
			worstD = std::max( worstD, std::abs(
				shifted.dFdPsi( radius, 0.0, psi )
				- translated.dFdPsi( radius, 0.0, psi - psiBoundary ) ) );
		}
	}
	BOOST_TEST( worstF == 0.0,
	            "F does not depend on psi and psi_bnd through their difference "
	            "alone: worst " << worstF << ". The span is psi_ax - psi_bnd, "
	            "and a psi_ax left somewhere in its place shows up here" );
	BOOST_TEST( worstD == 0.0,
	            "dF/dpsi does not translate: worst " << worstD << ". It carries "
	            "TWO factors of the span, so a missed one shows here and not in "
	            "F -- and it would cost only the convergence, not the answer" );

	// THE CONTROL. If a non-zero psi_bnd made no difference at all, the check
	// above would pass on a class that ignored it outright.
	meq::NormalisedMHDSource ignored( analyticPressureProfile(),
	                                  analyticGGPrimeProfile(), psiAxis, 1.0 );
	ignored.setNormalisation( psiAxis, 0.0 );
	double separation = 0.0;
	for ( double radius : testRadii )
		separation = std::max( separation, std::abs(
			shifted.f( radius, 0.0, 0.5*psiAxis ) - ignored.f( radius, 0.0, 0.5*psiAxis ) ) );
	BOOST_TEST( separation > 1.0e-6,
	            "setting psi_bnd changes nothing, so the translation check above "
	            "is vacuous" );

	// AND THE SPAN IS WHAT MUST NOT VANISH, NOT psi_ax. With a boundary flux in
	// hand, psi_ax = 0 is perfectly admissible; psi_ax = psi_bnd is not.
	BOOST_CHECK_THROW( shifted.setNormalisation( 0.25, 0.25 ),
	                   std::invalid_argument );
	BOOST_CHECK_NO_THROW( shifted.setNormalisation( 0.0, -0.3 ) );
}

/*
 * ============================================================================
 * THE MOVING PLASMA SUPPORT
 * ============================================================================
 *
 * FB-4. Free boundary multiplies the source by chi_{Omega_p( psi )}, and the
 * whole of what a SOURCE has to do about that is return zero outside the range
 * of psi the plasma occupies. Nothing here knows where the boundary is; the
 * boundary is wherever psi currently puts it, so the support moves as Newton
 * moves and converges as psi converges.
 */
BOOST_AUTO_TEST_CASE( the_plasma_support_switches_the_source_off_outside_it )
{
	// A CONSTANT profile, deliberately: it does NOT vanish at the edge, so
	// every zero below is the support switching the source off and not the
	// profile happening to be small there. A vanishing profile would make the
	// test pass whether the guard worked or not.
	double const psiAx = 0.8, psiBnd = 0.1;
	meq::NormalisedMHDSource source( std::make_shared<meq::ConstantProfile>( 3.0 ),
	                                 std::make_shared<meq::ConstantProfile>( -1.0 ),
	                                 psiAx );
	source.setNormalisation( psiAx, psiBnd );

	double const radius = 1.2, z = 0.0;

	// OFF BY DEFAULT: every fixed-boundary caller is untouched, and the source
	// is whatever the profiles say at any psi at all.
	BOOST_TEST( source.plasmaSupport() == false );
	double const outsideBefore = source.f( radius, z, psiBnd - 0.3 );
	BOOST_TEST( outsideBefore != 0.0 );

	source.setPlasmaSupport( true );
	BOOST_TEST( source.plasmaSupport() == true );

	// INSIDE, nothing changed -- bit for bit, because the guard is a branch and
	// not a factor. A tolerance here would let a stray multiplication through.
	for ( double psi : { 0.15, 0.4, 0.8, 1.2 } )
	{
		source.setPlasmaSupport( false );
		double const bare = source.f( radius, z, psi );
		double const bareD = source.dFdPsi( radius, z, psi );
		source.setPlasmaSupport( true );
		BOOST_TEST( source.f( radius, z, psi ) == bare );
		BOOST_TEST( source.dFdPsi( radius, z, psi ) == bareD );
	}

	// OUTSIDE, exactly zero -- both the source and its derivative.
	for ( double psi : { psiBnd - 1.0e-12, psiBnd - 0.3, -5.0 } )
	{
		BOOST_TEST( source.f( radius, z, psi ) == 0.0 );
		BOOST_TEST( source.dFdPsi( radius, z, psi ) == 0.0 );
	}

	// AND ON THE EDGE ITSELF the source is off, which is the right side of the
	// half-open interval to take: Psi = 0 IS the boundary and the plasma is
	// Psi > 0. It shows here only because this profile is constant; with the
	// vanishing profile setPlasmaSupport() requires, both sides give zero and
	// the choice of side stops mattering.
	BOOST_TEST( source.f( radius, z, psiBnd ) == 0.0 );
}

/// THE SIGN OF THE SPAN IS NOT ASSUMED, and it must not be: every Solov'ev
/// fixture in this tree has F single-signed NEGATIVE, so psi is a subsolution
/// and the magnetic axis is an interior MINIMUM -- psi_ax < psi_bnd.
/// CriticalPoints.hpp records the same thing as the reason findAxis() seeds
/// from both nodal extremes. A support written as psi > psi_bnd would be
/// exactly inverted there, switching the source off inside the plasma and on
/// outside it.
BOOST_AUTO_TEST_CASE( the_plasma_support_does_not_assume_which_way_psi_runs )
{
	meq::NormalisedMHDSource source( std::make_shared<meq::ConstantProfile>( 3.0 ),
	                                 std::make_shared<meq::ConstantProfile>( -1.0 ), 0.8 );
	source.setPlasmaSupport( true );

	double const radius = 1.2, z = 0.0;

	// Axis ABOVE the boundary, the ordinary orientation.
	source.setNormalisation( 0.8, 0.1 );
	BOOST_TEST( source.f( radius, z, 0.4 ) != 0.0 );    // between them: plasma
	BOOST_TEST( source.f( radius, z, -0.2 ) == 0.0 );   // beyond the boundary: not

	// Axis BELOW the boundary, which is what a negative F gives.
	source.setNormalisation( -0.8, -0.1 );
	BOOST_TEST( source.f( radius, z, -0.4 ) != 0.0 );   // between them: plasma
	BOOST_TEST( source.f( radius, z, 0.2 ) == 0.0 );    // beyond the boundary: not
}

/*
 * THE BORDERED NEWTON'S COLUMNS, ANALYTICALLY.
 *
 * solveWithNormalisation() obtains dR/d(psi_ax) and dR/d(psi_bnd) by a CENTRAL
 * DIFFERENCE of two full residual evaluations. The rows are exact under NPC, so
 * the columns are the only differenced thing in the border -- and they are what
 * floors the iteration: a coupled solve on the half-disc descends to about
 * 3e-09 and then sits there, which is the difference's own accuracy rather than
 * the discretisation's.
 *
 * normalisationDerivatives() supplies them in closed form instead. This case is
 * what says the algebra is right, and it checks against a central difference of
 * f() ITSELF -- one level below the assembly -- so a failure here is the
 * formula and cannot be anything else.
 */
BOOST_AUTO_TEST_CASE( the_normalisation_derivatives_are_analytic )
{
	double const radius = 1.3;
	double const z = 0.2;

	meq::NormalisedMHDSource source( analyticPressureProfile(),
	                                 analyticGGPrimeProfile(), 1.0, 1.0 );

	// Richardson-extrapolated, because a plain central difference carries its
	// own O( h^2 ) truncation and would floor the comparison at the instrument
	// rather than at the derivative. CLAUDE.md records that trap three times.
	auto difference = [ & ]( double psi, bool axis )
	{
		auto at = [ & ]( double step )
		{
			double const a = axis ? 0.9 + step : 0.9;
			double const b = axis ? -0.2 : -0.2 + step;
			source.setNormalisation( a, b );
			double const plus = source.f( radius, z, psi );
			double const a2 = axis ? 0.9 - step : 0.9;
			double const b2 = axis ? -0.2 : -0.2 - step;
			source.setNormalisation( a2, b2 );
			double const minus = source.f( radius, z, psi );
			return ( plus - minus )/( 2.0*step );
		};
		double const h = 1.0e-4;
		return ( 4.0*at( h/2.0 ) - at( h ) )/3.0;
	};

	std::printf( "\n  THE BORDER COLUMNS IN CLOSED FORM\n" );
	std::printf( "    %8s %16s %16s %12s %16s %16s %12s\n",
	             "psi", "dF/dpsi_ax", "difference", "rel",
	             "dF/dpsi_bnd", "difference", "rel" );

	for ( double psi : { -0.1, 0.1, 0.4, 0.7 } )
	{
		source.setNormalisation( 0.9, -0.2 );
		double analyticAxis = 0.0, analyticBoundary = 0.0;
		BOOST_TEST_REQUIRE( source.normalisationDerivatives(
			radius, z, psi, analyticAxis, analyticBoundary ),
			"NormalisedMHDSource must supply its normalisation derivatives" );

		double const numericAxis = difference( psi, true );
		double const numericBoundary = difference( psi, false );

		double const scaleA = std::max( std::abs( numericAxis ), 1.0 );
		double const scaleB = std::max( std::abs( numericBoundary ), 1.0 );
		double const relA = std::abs( analyticAxis - numericAxis )/scaleA;
		double const relB = std::abs( analyticBoundary - numericBoundary )/scaleB;

		std::printf( "    %8.2f %16.8e %16.8e %12.2e %16.8e %16.8e %12.2e\n",
		             psi, analyticAxis, numericAxis, relA,
		             analyticBoundary, numericBoundary, relB );

		BOOST_TEST( relA < 1.0e-8,
		            "dF/dpsi_ax at psi = " << psi << " reads " << analyticAxis
		            << " against a differenced " << numericAxis );
		BOOST_TEST( relB < 1.0e-8,
		            "dF/dpsi_bnd at psi = " << psi << " reads " << analyticBoundary
		            << " against a differenced " << numericBoundary );
	}
	std::fflush( stdout );

	/*
	 * AND OUTSIDE THE PLASMA BOTH ARE EXACTLY ZERO, WHICH IS THE WHOLE POINT.
	 *
	 * A differenced column cannot reproduce this. Perturbing the normalisation
	 * MOVES THE EDGE, so a point just outside is inside for one of the two
	 * evaluations, and the difference reports a spurious derivative of size
	 * F/( 2 step ) -- which diverges as the step is refined. The analytic value
	 * knows the point is outside and returns zero.
	 */
	source.setPlasmaSupport( true );
	source.setNormalisation( 0.9, -0.2 );
	double outsideAxis = 1.0, outsideBoundary = 1.0;
	BOOST_TEST_REQUIRE( source.normalisationDerivatives( radius, z, -0.5,
	                                                     outsideAxis,
	                                                     outsideBoundary ) );
	BOOST_TEST( outsideAxis == 0.0 );
	BOOST_TEST( outsideBoundary == 0.0 );
}

/*
 * THE CUT RULE'S THREE (EDGE-NEWTON-PLAN.md section 5.1): F and dF/dpsi as if
 * inside, with no gate, and the jump [F] across the edge.
 *
 * The inside values are f() and dFdPsi() behind the gate, so inside the
 * support they agree to the bit, and outside they go on being the profiles'
 * formula where f() gives zero. The jump is pinned against a ONE-SIDED LIMIT
 * of f() from inside, which is what it is the value of: a constant profile,
 * so the limit is the profile's value and not zero, at both orientations of
 * the span.
 */
BOOST_AUTO_TEST_CASE( the_edge_jump_is_the_one_sided_limit_of_f_from_inside )
{
	double const radius = 1.2, z = 0.3;
	meq::NormalisedMHDSource source( std::make_shared<meq::ConstantProfile>( 3.0 ),
	                                 std::make_shared<meq::ConstantProfile>( -1.0 ), 0.8, 1.0 );
	source.setPlasmaSupport( true );
	source.setCurrentScale( 1.7 );
	BOOST_TEST( source.admitsCutEdge() );

	for ( auto const &[ axis, boundary ] : { std::pair<double, double>{ 0.8, 0.1 },
	                                          std::pair<double, double>{ -0.8, -0.1 } } )
	{
		source.setNormalisation( axis, boundary );
		double const inward = axis > boundary ? 1.0 : -1.0;

		// Inside: the gated and the ungated values are one expression.
		for ( double fraction : { 0.1, 0.5, 0.9 } )
		{
			double const psi = boundary + fraction*( axis - boundary );
			BOOST_TEST( source.fInsidePlasma( radius, z, psi ) == source.f( radius, z, psi ) );
			BOOST_TEST( source.dFdPsiInsidePlasma( radius, z, psi ) == source.dFdPsi( radius, z, psi ) );
		}
		// Outside: f() is off and the inside value is the formula.
		double const beyond = boundary - inward*0.05;
		BOOST_TEST( source.f( radius, z, beyond ) == 0.0 );
		BOOST_TEST( source.fInsidePlasma( radius, z, beyond ) != 0.0 );

		// The one-sided limit from inside.
		double const jump = source.edgeJump( radius, z );
		for ( double distance : { 1e-4, 1e-8, 1e-12 } )
			BOOST_TEST( std::abs( source.f( radius, z, boundary + inward*distance ) - jump )
			            <= 1e-10*std::abs( jump ) + 10.0*distance*std::abs( source.dFdPsi( radius, z, boundary + inward*distance ) ) );
		// And it is lambda P( R, 0 )/sigma.
		double const expected = 1.7*( radius*radius*3.0 - 1.0 )/( axis - boundary );
		BOOST_TEST( jump == expected, boost::test_tools::tolerance( 1e-14 ) );
	}
}

/// At j >= 1 the jump is exactly zero, which is what makes the edge term add
/// nothing there; a source that does not implement the three says so.
BOOST_AUTO_TEST_CASE( the_edge_jump_is_zero_where_the_profiles_vanish_at_the_edge )
{
	struct Linear : meq::Profile
	{
		double operator()( double psi ) const override { return 2.0*psi; }
		double prime( double ) const override { return 2.0; }
		double doublePrime( double ) const override { return 0.0; }
	};
	auto const linear = std::make_shared<Linear>();
	meq::NormalisedMHDSource source( linear, linear, 0.8, 1.0 );
	source.setNormalisation( 0.8, 0.1 );
	source.setPlasmaSupport( true );
	BOOST_TEST( source.edgeJump( 1.2, 0.0 ) == 0.0 );

	struct Bare : meq::NormalisedSource
	{
		double f( double, double, double ) const override { return 0.0; }
		double dFdPsi( double, double, double ) const override { return 0.0; }
		void setNormalisation( double, double ) override {}
		double normalisation() const override { return 1.0; }
		double boundaryNormalisation() const override { return 0.0; }
	} bare;
	BOOST_TEST( !bare.admitsCutEdge() );
	BOOST_CHECK_THROW( bare.fInsidePlasma( 1.0, 0.0, 0.5 ), std::logic_error );
	BOOST_CHECK_THROW( bare.edgeJump( 1.0, 0.0 ), std::logic_error );
	double dR = 0.0, dZ = 0.0;
	BOOST_CHECK_THROW( bare.fInsidePlasmaSlopes( 1.0, 0.0, 0.5, dR, dZ ), std::logic_error );
}

/// F's slopes in R and z at fixed psi are exact (fInsidePlasmaSlopes(),
/// what the cut rule's own derivative reads), against a ladder of
/// fourth-order differences whose spread is the bound
/// (tests/unit/SlopeLadder.hpp), in physical psi with a current scale and a
/// boundary flux; the plasma term's are the same, and nothing survives
/// outside.
BOOST_AUTO_TEST_CASE( the_slopes_in_radius_and_z_are_fs_derivatives )
{
	meq::NormalisedMHDSource source( analyticPressureProfile(), analyticGGPrimeProfile(), 0.37, 1.3 );
	source.setNormalisation( 0.37, -0.05 );
	source.setCurrentScale( 1.7 );
	for ( double radius : testRadii )
		for ( int i = 0; i <= 10; ++i )
		{
			double const psi = -0.05 + 0.42*i/10.0;
			double dR = 0.0, dZ = 0.0;
			source.fInsidePlasmaSlopes( radius, 0.3, psi, dR, dZ );
			meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( dR,
				[ & ]( double d ) { return source.fInsidePlasma( radius + d, 0.3, psi ); }, radius );
			BOOST_CHECK_MESSAGE( r.miss <= r.spread, "dF/dR at R = " << radius << ", psi = " << psi << " is " << dR
			                     << ", " << r.miss << " from the ladder against its spread " << r.spread );
			BOOST_TEST( dZ == 0.0 );
			double scaledR = 0.0, scaledZ = 0.0;
			source.scaledFInsidePlasmaSlopes( radius, 0.3, psi, scaledR, scaledZ );
			BOOST_TEST( scaledR == dR );
			BOOST_TEST( scaledZ == dZ );
			double outR = 1.0, outZ = 1.0;
			source.fOutsidePlasmaSlopes( radius, 0.3, outR, outZ );
			BOOST_TEST( ( outR == 0.0 && outZ == 0.0 ) );
		}
}

/*
 * THE BORDER INTEGRANDS' psi-DERIVATIVES ARE EXACT: what a reaction-following
 * tau's face term reads of each column (GradShafranovSolver::
 * addReactionFaceColumns()), and d2F/dpsi2, the slope of the reaction it
 * follows. Each against a ladder of fourth-order differences in psi
 * (tests/unit/SlopeLadder.hpp) of the integrand it is the slope of --
 * dFdPsi(), normalisationDerivatives(), ggPrimeDerivative() and every entry of
 * tableDerivatives() -- in physical psi with a current scale and a boundary
 * flux, on spline profiles at points away from their knots; the unnormalised
 * source's two the same way; and every one zero outside the plasma.
 */
BOOST_AUTO_TEST_CASE( the_border_integrands_psi_derivatives_are_exact )
{
	auto sampled = []( std::function<double( double )> f, std::function<double( double )> fPrime )
	{
		return std::make_shared<meq::SplineProfile const>( std::move( f ), std::move( fPrime ), 5 );
	};
	auto const pPrime = sampled( pressureDerivative, pressureSecondDerivative );
	auto const ggPrime = sampled( ggPrimeValue, ggPrimeDerivative );
	auto const direction = sampled( []( double x ) { return std::cos( 2.0*x ); },
	                                []( double x ) { return -2.0*std::sin( 2.0*x ); } );
	double const axis = 0.37, boundary = -0.05, span = axis - boundary;
	meq::NormalisedMHDSource source( pPrime, ggPrime, axis, 1.3 );
	source.setNormalisation( axis, boundary );
	source.setCurrentScale( 1.7 );
	source.setPlasmaSupport( true );
	std::vector<meq::SplineProfile const *> const tables{ pPrime.get(), ggPrime.get() };

	auto check = [ & ]( double exact, std::function<double( double )> const &f, double scale, char const *what,
	                    double radius, double psi )
	{
		meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( exact, f, scale );
		BOOST_CHECK_MESSAGE( r.miss <= r.spread, what << " at R = " << radius << ", psi = " << psi << " is " << exact
		                     << ", " << r.miss << " from the ladder against its spread " << r.spread );
	};
	/// The summed entry ( t, e ) of @a out.
	auto entry = []( std::vector<meq::TableDerivative> const &out, std::size_t t, std::size_t e )
	{
		double sum = 0.0;
		for ( meq::TableDerivative const &one : out )
			if ( one.table == t && one.entry == e )
				sum += one.value;
		return sum;
	};

	// Psi away from the tables' knots at 0.2 apart.
	for ( double radius : testRadii )
		for ( double psiN : { 0.1, 0.3, 0.5, 0.7, 0.9 } )
		{
			double const psi = boundary + psiN*span;
			double d2 = 0.0;
			BOOST_TEST_REQUIRE( source.d2FdPsi2( radius, 0.3, psi, d2 ) );
			check( d2, [ & ]( double d ) { return source.dFdPsi( radius, 0.3, psi + d ); }, span, "d2F/dpsi2",
			       radius, psi );

			double dAxis = 0.0, dBoundary = 0.0;
			BOOST_TEST_REQUIRE( source.normalisationDerivativesOfDFdPsi( radius, 0.3, psi, dAxis, dBoundary ) );
			auto label = [ & ]( bool axisLabel )
			{
				return [ &, axisLabel ]( double d )
				{
					double a = 0.0, b = 0.0;
					source.normalisationDerivatives( radius, 0.3, psi + d, a, b );
					return axisLabel ? a : b;
				};
			};
			check( dAxis, label( true ), span, "d( dF/dpsi )/d psi_ax", radius, psi );
			check( dBoundary, label( false ), span, "d( dF/dpsi )/d psi_bnd", radius, psi );

			check( source.ggPrimeDerivativeOfDFdPsi( radius, 0.3, psi, *direction ),
			       [ & ]( double d ) { return source.ggPrimeDerivative( radius, 0.3, psi + d, *direction ); }, span,
			       "d( dF/dpsi )/d gg'", radius, psi );

			std::vector<meq::TableDerivative> slope;
			BOOST_TEST_REQUIRE( source.tableDerivativesOfDFdPsi( radius, 0.3, psi, tables, slope ) );
			for ( std::size_t t = 0; t < tables.size(); ++t )
				for ( std::size_t e = 0; e < tables[ t ]->entryCount(); ++e )
					check( entry( slope, t, e ),
					       [ & ]( double d )
					       {
						       std::vector<meq::TableDerivative> out;
						       source.tableDerivatives( radius, 0.3, psi + d, tables, out );
						       return entry( out, t, e );
					       }, span, "d( dF/dpsi )/dT", radius, psi );
		}

	// The unnormalised source, in Psi itself.
	meq::MHDSource plain( pPrime, ggPrime, 1.3 );
	for ( double radius : testRadii )
		for ( double psi : { 0.1, 0.5, 0.9 } )
		{
			double d2 = 0.0;
			BOOST_TEST_REQUIRE( plain.d2FdPsi2( radius, 0.0, psi, d2 ) );
			check( d2, [ & ]( double d ) { return plain.dFdPsi( radius, 0.0, psi + d ); }, 1.0, "MHDSource d2F/dpsi2",
			       radius, psi );
			std::vector<meq::TableDerivative> slope;
			BOOST_TEST_REQUIRE( plain.tableDerivativesOfDFdPsi( radius, 0.0, psi, tables, slope ) );
			for ( std::size_t t = 0; t < tables.size(); ++t )
				for ( std::size_t e = 0; e < tables[ t ]->entryCount(); ++e )
					check( entry( slope, t, e ),
					       [ & ]( double d )
					       {
						       std::vector<meq::TableDerivative> out;
						       plain.tableDerivatives( radius, 0.0, psi + d, tables, out );
						       return entry( out, t, e );
					       }, 1.0, "MHDSource d( dF/dpsi )/dT", radius, psi );
		}

	// Outside the plasma, nothing.
	double const outside = boundary - 0.1;
	double d2 = 1.0, dAxis = 1.0, dBoundary = 1.0;
	BOOST_TEST( source.d2FdPsi2( 1.0, 0.3, outside, d2 ) );
	BOOST_TEST( source.normalisationDerivativesOfDFdPsi( 1.0, 0.3, outside, dAxis, dBoundary ) );
	std::vector<meq::TableDerivative> none;
	BOOST_TEST( source.tableDerivativesOfDFdPsi( 1.0, 0.3, outside, tables, none ) );
	BOOST_TEST( ( d2 == 0.0 && dAxis == 0.0 && dBoundary == 0.0 && none.empty() ) );
	BOOST_TEST( source.ggPrimeDerivativeOfDFdPsi( 1.0, 0.3, outside, *direction ) == 0.0 );
}
