#define BOOST_TEST_MODULE MeqRotatingSourceTests

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cstdio>
#include <limits>
#include <string>
#include <cmath>
#include <cstddef>
#include <functional>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "meq/BandTable.hpp"
#include "meq/RotatingSource.hpp"
#include "meq/Source.hpp"

#include "SlopeLadder.hpp"

/*
 * Everything about the rotating source that can be asserted without a solver.
 *
 * The order below is the order the pieces were built in, and it is also the
 * order of blame:
 * if the charge-neutrality helpers are wrong then the closed form for phi_0 is
 * derived from a false premise, if phi_0 is wrong then the pressure is, and if
 * the pressure is wrong then so is F. Each group therefore assumes the one above
 * it has passed.
 */

namespace
{

	// Deuterium and electrons, in SI. Real masses rather than round numbers,
	// because the ratio m_e/m_i is what decides whether keeping the electron mass
	// in the closed form was worth the term it costs.
	double const deuteronMass = 3.3435837768e-27;
	double const electronMass = 9.1093837015e-31;
	double const keV = 1.602176634e-16;
	double const referenceRadius = 1.0;

	// omega0 chosen so that the exponent reaches about 1 at the outboard edge of
	// the benchmark box: m_i omega^2 ( R^2 - R_ref^2 )/2( T_i + T_e ) with
	// R = 1.4, R_ref = 1 and T_i + T_e = 3.7 keV.
	double const sonicOmega = 6.0e5;

	// A profile given by three closed forms, so a test can hand the source
	// derivatives that are exactly right by construction rather than differenced.
	class AnalyticProfile : public meq::Profile
	{
		public:
			AnalyticProfile( std::function<double( double )> value,
				std::function<double( double )> derivative,
				std::function<double( double )> secondDerivative )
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
				return secondDerivativeFunction( psi );
			}

		private:
			std::function<double( double )> valueFunction;
			std::function<double( double )> derivativeFunction;
			std::function<double( double )> secondDerivativeFunction;
	};

	std::shared_ptr<meq::Profile const> analytic( std::function<double( double )> f,
		std::function<double( double )> fPrime, std::function<double( double )> fDoublePrime )
	{
		return std::make_shared<AnalyticProfile const>( std::move( f ), std::move( fPrime ), std::move( fDoublePrime ) );
	}

	// The profiles. Non-polynomial, non-monotonic and all different shapes, so
	// that a dropped or mis-scaled term cannot hide behind another. Every one is
	// positive on [ 0, 1 ]: a species with a non-positive temperature has no
	// Maxwellian, and a negative density is not a plasma.

	double ionTemperature( double psi ) { return keV*( 2.0 - psi + 0.3*std::sin( 3.0*psi ) ); }
	double ionTemperaturePrime( double psi ) { return keV*( -1.0 + 0.9*std::cos( 3.0*psi ) ); }
	double ionTemperatureDoublePrime( double psi ) { return keV*( -2.7*std::sin( 3.0*psi ) ); }

	double electronTemperature( double psi ) { return keV*( 1.5 - 0.8*psi + 0.2*std::cos( 2.0*psi ) ); }
	double electronTemperaturePrime( double psi ) { return keV*( -0.8 - 0.4*std::sin( 2.0*psi ) ); }
	double electronTemperatureDoublePrime( double psi ) { return keV*( -0.8*std::cos( 2.0*psi ) ); }

	double ionDensity( double psi ) { return 1.0e19*( 1.2 - 0.5*psi*psi + 0.1*std::exp( -psi ) ); }
	double ionDensityPrime( double psi ) { return 1.0e19*( -psi - 0.1*std::exp( -psi ) ); }
	double ionDensityDoublePrime( double psi ) { return 1.0e19*( -1.0 + 0.1*std::exp( -psi ) ); }

	double rotation( double psi ) { return sonicOmega*( 1.0 - 0.4*psi + 0.15*std::sin( 2.0*psi ) ); }
	double rotationPrime( double psi ) { return sonicOmega*( -0.4 + 0.3*std::cos( 2.0*psi ) ); }
	double rotationDoublePrime( double psi ) { return sonicOmega*( -0.6*std::sin( 2.0*psi ) ); }

	double ggPrimeValue( double psi ) { return 0.4*std::exp( -2.0*psi ) + 0.25*std::tanh( 3.0*psi - 1.0 ); }
	double ggPrimeDerivative( double psi )
	{
		double const coshTerm = std::cosh( 3.0*psi - 1.0 );
		return -0.8*std::exp( -2.0*psi ) + 0.75/( coshTerm*coshTerm );
	}
	double ggPrimeSecondDerivative( double psi )
	{
		double const coshTerm = std::cosh( 3.0*psi - 1.0 );
		return 1.6*std::exp( -2.0*psi ) - 4.5*std::tanh( 3.0*psi - 1.0 )/( coshTerm*coshTerm );
	}

	std::shared_ptr<meq::Profile const> ionTemperatureProfile()
	{
		return analytic( ionTemperature, ionTemperaturePrime, ionTemperatureDoublePrime );
	}

	std::shared_ptr<meq::Profile const> electronTemperatureProfile()
	{
		return analytic( electronTemperature, electronTemperaturePrime, electronTemperatureDoublePrime );
	}

	std::shared_ptr<meq::Profile const> ionDensityProfile( double scale = 1.0 )
	{
		return analytic( [ scale ]( double psi ) { return scale*ionDensity( psi ); },
			[ scale ]( double psi ) { return scale*ionDensityPrime( psi ); },
			[ scale ]( double psi ) { return scale*ionDensityDoublePrime( psi ); } );
	}

	std::shared_ptr<meq::Profile const> rotationProfile( double scale = 1.0 )
	{
		return analytic( [ scale ]( double psi ) { return scale*rotation( psi ); },
			[ scale ]( double psi ) { return scale*rotationPrime( psi ); },
			[ scale ]( double psi ) { return scale*rotationDoublePrime( psi ); } );
	}

	std::shared_ptr<meq::Profile const> ggPrimeProfile()
	{
		return analytic( ggPrimeValue, ggPrimeDerivative, ggPrimeSecondDerivative );
	}

	/// Deuterium and electrons with Z_i = 1, so charge neutrality on the
	/// reference curve makes the electron density equal to the ion one. Built
	/// through neutralisingDensity() rather than by hand, which is the point of
	/// that helper.
	std::vector<meq::Species> hydrogenicSpecies( double densityScale = 1.0 )
	{
		std::vector<meq::Species> species( 2 );

		species[ 0 ].mass = deuteronMass;
		species[ 0 ].charge = 1.0;
		species[ 0 ].temperature = ionTemperatureProfile();
		species[ 0 ].density = ionDensityProfile( densityScale );

		species[ 1 ].mass = electronMass;
		species[ 1 ].charge = -1.0;
		species[ 1 ].temperature = electronTemperatureProfile();
		species[ 1 ].density = meq::neutralisingDensity( species, 1 );

		return species;
	}

	double carbonTemperature( double psi ) { return keV*( 1.9 - 0.7*psi + 0.25*std::sin( 2.5*psi ) ); }
	double carbonTemperaturePrime( double psi ) { return keV*( -0.7 + 0.625*std::cos( 2.5*psi ) ); }
	double carbonTemperatureDoublePrime( double psi ) { return keV*( -1.5625*std::sin( 2.5*psi ) ); }

	double carbonDensity( double psi ) { return 1.0e17*( 4.0 - 1.5*psi*psi + 0.5*std::cos( psi ) ); }
	double carbonDensityPrime( double psi ) { return 1.0e17*( -3.0*psi - 0.5*std::sin( psi ) ); }
	double carbonDensityDoublePrime( double psi ) { return 1.0e17*( -3.0 - 0.5*std::cos( psi ) ); }

	/// Deuterium, fully stripped carbon and electrons, with the electron density
	/// closed by neutrality. Three species, so (97) is transcendental and the
	/// general root find is the only route.
	std::vector<meq::Species> impuritySpecies()
	{
		std::vector<meq::Species> species( 3 );

		species[ 0 ].mass = deuteronMass;
		species[ 0 ].charge = 1.0;
		species[ 0 ].temperature = ionTemperatureProfile();
		species[ 0 ].density = ionDensityProfile();

		species[ 1 ].mass = 6.0*deuteronMass;
		species[ 1 ].charge = 6.0;
		species[ 1 ].temperature = analytic( carbonTemperature, carbonTemperaturePrime, carbonTemperatureDoublePrime );
		species[ 1 ].density = analytic( carbonDensity, carbonDensityPrime, carbonDensityDoublePrime );

		species[ 2 ].mass = electronMass;
		species[ 2 ].charge = -1.0;
		species[ 2 ].temperature = electronTemperatureProfile();
		species[ 2 ].density = meq::neutralisingDensity( species, 2 );

		return species;
	}

	meq::RotatingSource makeImpuritySource( double omegaScale = 1.0 )
	{
		return meq::RotatingSource( impuritySpecies(),
			omegaScale == 0.0 ? nullptr : rotationProfile( omegaScale ),
			ggPrimeProfile(), referenceRadius );
	}

	meq::RotatingSource makeSource( double omegaScale = 1.0 )
	{
		return meq::RotatingSource( hydrogenicSpecies(),
			omegaScale == 0.0 ? nullptr : rotationProfile( omegaScale ),
			ggPrimeProfile(), referenceRadius );
	}

	std::vector<double> const testRadii{ 0.6, 0.85, 1.0, 1.2, 1.4 };
	std::vector<double> const testFluxes{ 0.0, 0.15, 0.4, 0.62, 0.85, 1.0 };

	void checkClose( double actual, double expected, double tolerance, char const * what, double where )
	{
		double const scale = std::max( 1.0, std::fabs( expected ) );
		BOOST_CHECK_MESSAGE( std::fabs( actual - expected ) <= tolerance*scale,
			what << " at " << where << ": got " << actual << ", expected " << expected
			<< " (difference " << actual - expected << ", allowed " << tolerance*scale << ")" );
	}

	// A relative comparison, for quantities whose natural size is nowhere near
	// one -- a pressure in Pa, a density in m^-3.
	//
	// THE FLOOR IS NOT OPTIONAL FOR A QUANTITY THAT VANISHES SOMEWHERE. phi_0 is
	// identically zero on R = R_ref, so at that radius both sides are round-off
	// and a purely relative comparison asks whether one 1e-33 equals another --
	// which is always false and never interesting. Callers pass the quantity's
	// own scale on this problem, so the test reads "agree to `tolerance`
	// relatively, or to `tolerance` of the scale, whichever is looser".
	void checkRelative( double actual, double expected, double tolerance, char const * what, double radius, double psi,
		double floor = 0.0 )
	{
		double const scale = std::max( std::max( std::fabs( expected ), std::fabs( actual ) ), std::fabs( floor ) );
		double const allowed = tolerance*std::max( scale, 1.0e-300 );
		BOOST_CHECK_MESSAGE( std::fabs( actual - expected ) <= allowed,
			what << " at R = " << radius << ", psi = " << psi << ": got " << actual
			<< ", expected " << expected << " (relative error "
			<< std::fabs( actual - expected )/scale << ")" );
	}

}

BOOST_AUTO_TEST_SUITE( rotating_source_tests )

/*
 * FL-0: THE SPECIES CONTAINER AND THE CHARGE-NEUTRALITY SOLVE.
 *
 * Fixing the gauge phi_0( R_ref ) = 0 removes exactly one function's worth of
 * freedom from the densities, so for n species there are n - 1 independent
 * density flux functions. neutralisingDensity() is how that last one is
 * obtained rather than guessed.
 */

BOOST_AUTO_TEST_CASE( theNeutralityResidualIsTheChargeWeightedSum )
{
	std::vector<meq::Species> const species = hydrogenicSpecies();

	for ( double psi : testFluxes )
	{
		double const byHand = 1.0*( *species[ 0 ].density )( psi ) - 1.0*( *species[ 1 ].density )( psi );
		checkClose( meq::chargeNeutralityResidual( species, psi ), byHand, 1.0e-14, "the neutrality residual", psi );
	}
}

BOOST_AUTO_TEST_CASE( aNeutralisingDensityClosesTheConstraint )
{
	std::vector<meq::Species> const species = hydrogenicSpecies();

	for ( double psi : testFluxes )
	{
		double const scale = std::fabs( ( *species[ 0 ].density )( psi ) );
		BOOST_CHECK_MESSAGE( std::fabs( meq::chargeNeutralityResidual( species, psi ) ) <= 1.0e-14*scale,
			"charge neutrality is violated at psi = " << psi << ": sum of Z_s n_s0 is "
			<< meq::chargeNeutralityResidual( species, psi ) << " against a species density of " << scale );
	}
}

BOOST_AUTO_TEST_CASE( aNeutralisingDensityIsExactAtEveryDerivativeLevel )
{
	// A combination differenced rather than combined would pass the value check
	// above and fail here, and the Jacobian is built on doublePrime().
	std::vector<meq::Species> const species = hydrogenicSpecies();
	meq::Profile const & electrons = *species[ 1 ].density;

	for ( double psi : testFluxes )
	{
		checkRelative( electrons.prime( psi ), ionDensityPrime( psi ), 1.0e-14, "the neutralising density's prime", 0.0, psi );
		checkRelative( electrons.doublePrime( psi ), ionDensityDoublePrime( psi ), 1.0e-14,
			"the neutralising density's doublePrime", 0.0, psi );
	}
}

BOOST_AUTO_TEST_CASE( aSpeciesSetThatViolatesNeutralityIsRefused )
{
	// The closed form for phi_0 is DERIVED from Z_1 n_10 = -Z_2 n_20. Without it
	// the answer is not approximate, it is wrong, so this has to throw rather
	// than warn.
	std::vector<meq::Species> species = hydrogenicSpecies();
	species[ 1 ].density = ionDensityProfile( 1.05 );

	BOOST_CHECK_THROW( meq::RotatingSource( species, rotationProfile(), ggPrimeProfile(), referenceRadius ),
		std::invalid_argument );
}

BOOST_AUTO_TEST_CASE( aZeroChargeSpeciesCannotBeNeutralised )
{
	std::vector<meq::Species> species = hydrogenicSpecies();
	species[ 1 ].charge = 0.0;

	BOOST_CHECK_THROW( meq::neutralisingDensity( species, 1 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::neutralisingDensity( species, 5 ), std::out_of_range );
}

BOOST_AUTO_TEST_CASE( theConstructorRefusesWhatItCannotSolve )
{
	std::vector<meq::Species> const good = hydrogenicSpecies();

	// Three species: the general phi_0 root find is FL-6 and is not written, so
	// refusing is the honest behaviour rather than silently using two of them.
	std::vector<meq::Species> three = good;
	three.push_back( good[ 0 ] );
	BOOST_CHECK_THROW( meq::RotatingSource( three, rotationProfile(), ggPrimeProfile(), referenceRadius ),
		std::invalid_argument );

	// Same-sign charges: quasineutrality then has no root at all.
	std::vector<meq::Species> sameSign = good;
	sameSign[ 1 ].charge = 1.0;
	BOOST_CHECK_THROW( meq::RotatingSource( sameSign, rotationProfile(), ggPrimeProfile(), referenceRadius ),
		std::invalid_argument );

	std::vector<meq::Species> badMass = good;
	badMass[ 0 ].mass = -1.0;
	BOOST_CHECK_THROW( meq::RotatingSource( badMass, rotationProfile(), ggPrimeProfile(), referenceRadius ),
		std::invalid_argument );

	std::vector<meq::Species> noTemperature = good;
	noTemperature[ 0 ].temperature = nullptr;
	BOOST_CHECK_THROW( meq::RotatingSource( noTemperature, rotationProfile(), ggPrimeProfile(), referenceRadius ),
		std::invalid_argument );

	BOOST_CHECK_THROW( meq::RotatingSource( good, rotationProfile(), nullptr, referenceRadius ),
		std::invalid_argument );
	BOOST_CHECK_THROW( meq::RotatingSource( good, rotationProfile(), ggPrimeProfile(), 0.0 ),
		std::invalid_argument );
	BOOST_CHECK_NO_THROW( meq::RotatingSource( good, rotationProfile(), ggPrimeProfile(), referenceRadius ) );
}

/*
 * FL-1: phi_0 AND THE PRESSURE.
 *
 * With two species (97) is linear in phi_0 after taking logarithms, so there is
 * no root find and no inner tolerance. These are the properties that says the
 * closed form is the solution of (97) rather than merely a plausible formula.
 */

BOOST_AUTO_TEST_CASE( thePotentialVanishesOnTheReferenceCurve )
{
	// Not "small": exactly zero. This is the gauge, and it is imposed by
	// construction rather than converged to.
	meq::RotatingSource const source = makeSource();

	for ( double psi : testFluxes )
		BOOST_CHECK_EQUAL( source.potential( referenceRadius, psi ), 0.0 );
}

BOOST_AUTO_TEST_CASE( quasineutralityHoldsAtEveryRadius )
{
	// THE CENTRAL PROPERTY OF THE CLOSURE. Charge neutrality is imposed on
	// R = R_ref by construction; (97) is the statement that it survives to every
	// other radius, and it does because both species carry the same exponent.
	for ( double omegaScale : { 0.0, 0.5, 1.0, 2.0 } )
	{
		meq::RotatingSource const source = makeSource( omegaScale );

		for ( double radius : testRadii )
		{
			for ( double psi : testFluxes )
			{
				double const ions = source.density( 0, radius, psi );
				double const electrons = source.density( 1, radius, psi );
				double const residual = ions - electrons;

				BOOST_CHECK_MESSAGE( std::fabs( residual ) <= 1.0e-13*ions,
					"quasineutrality fails at R = " << radius << ", psi = " << psi
					<< ", omega scale " << omegaScale << ": n_i = " << ions
					<< ", n_e = " << electrons << ", relative residual " << residual/ions );
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( theDensitiesReduceToTheirReferenceValuesOnTheReferenceCurve )
{
	meq::RotatingSource const source = makeSource();
	std::vector<meq::Species> const species = hydrogenicSpecies();

	for ( double psi : testFluxes )
	{
		checkRelative( source.density( 0, referenceRadius, psi ), ( *species[ 0 ].density )( psi ),
			1.0e-15, "the ion density on the reference curve", referenceRadius, psi );
		checkRelative( source.density( 1, referenceRadius, psi ), ( *species[ 1 ].density )( psi ),
			1.0e-15, "the electron density on the reference curve", referenceRadius, psi );
	}
}

BOOST_AUTO_TEST_CASE( thePressureMatchesTheIsothermalClosedForm )
{
	// Li & Zhu, Comput. Phys. Commun. 260 (2021) 107264, eq (8):
	// P = P0( psi ) exp[ m_i omega^2 ( R^2 - R_ref^2 )/2T ] with T = T_i + T_e.
	// Written out here with the electron mass kept, which is the exact two
	// species answer rather than the m_e -> 0 one their paper quotes.
	meq::RotatingSource const source = makeSource();

	for ( double radius : testRadii )
	{
		for ( double psi : testFluxes )
		{
			double const tSum = ionTemperature( psi ) + electronTemperature( psi );
			double const p0 = ionDensity( psi )*tSum;
			double const w = rotation( psi );
			double const exponent = ( deuteronMass + electronMass )*w*w
				*( radius*radius - referenceRadius*referenceRadius )/( 2.0*tSum );

			checkRelative( source.pressure( radius, psi ), p0*std::exp( exponent ), 1.0e-14,
				"the pressure against the isothermal closed form", radius, psi );
			checkRelative( source.densityExponent( 0, radius, psi ), exponent, 1.0e-14,
				"the ion density exponent", radius, psi );

			// AND THE TWO SPECIES SHARE IT. That is the property, not an
			// implementation detail: it is what makes Sum_s Z_s n_s vanish at
			// every R once it vanishes at R_ref.
			checkRelative( source.densityExponent( 1, radius, psi ), source.densityExponent( 0, radius, psi ),
				1.0e-15, "the electron exponent against the ion one", radius, psi );
		}
	}
}

BOOST_AUTO_TEST_CASE( thePotentialIsTheOneThatBalancesTheCentrifugalDrift )
{
	// e phi_0 = omega^2 ( R^2 - R_ref^2 )( m_1 T_2 - m_2 T_1 )/2( Z_1 T_2 - Z_2 T_1 ),
	// and substituting it back into (96) for each species separately must give
	// the same density this source reports. That is the check that the potential
	// and the densities are solutions of the SAME equation.
	meq::RotatingSource const source = makeSource();
	std::vector<meq::Species> const species = hydrogenicSpecies();

	for ( double radius : testRadii )
	{
		for ( double psi : testFluxes )
		{
			double const y = source.potential( radius, psi );
			double const delta = radius*radius - referenceRadius*referenceRadius;
			double const w = rotation( psi );

			for ( std::size_t s = 0; s < species.size(); ++s )
			{
				double const t = ( *species[ s ].temperature )( psi );
				double const exponent = species[ s ].mass*w*w*delta/( 2.0*t ) - species[ s ].charge*y/t;

				checkRelative( source.density( s, radius, psi ),
					( *species[ s ].density )( psi )*std::exp( exponent ), 1.0e-13,
					"eq (96) rebuilt from the reported potential", radius, psi );
			}
		}
	}
}

/*
 * FL-2: THE omega -> 0 COLLAPSE.
 *
 * The stage to protect. It exercises the species container, the chain rule,
 * phi_0, the Gaussian-to-SI conversion and the sign of Delta* against an answer
 * meq already has, and it is the reason a sign or a factor of 4 pi cannot hide.
 */

BOOST_AUTO_TEST_CASE( withoutRotationItReproducesTheMhdSource )
{
	// At omega = 0 every exponential is one, the densities become flux functions
	// again and p collapses to P0 = sum_s n_s0 T_s. So this source must equal
	// meq::MHDSource built on p' = P0', to round-off.
	auto const p0Prime = analytic(
		[]( double psi )
		{
			return ionDensityPrime( psi )*( ionTemperature( psi ) + electronTemperature( psi ) )
				+ ionDensity( psi )*( ionTemperaturePrime( psi ) + electronTemperaturePrime( psi ) );
		},
		[]( double psi )
		{
			return ionDensityDoublePrime( psi )*( ionTemperature( psi ) + electronTemperature( psi ) )
				+ 2.0*ionDensityPrime( psi )*( ionTemperaturePrime( psi ) + electronTemperaturePrime( psi ) )
				+ ionDensity( psi )*( ionTemperatureDoublePrime( psi ) + electronTemperatureDoublePrime( psi ) );
		},
		[]( double ) { return 0.0; } );

	meq::MHDSource const mhd( p0Prime, ggPrimeProfile() );

	// Both routes to "no rotation": a null omega profile, and one that is
	// identically zero. They must agree with each other as well as with MHDSource.
	meq::RotatingSource const noProfile( hydrogenicSpecies(), nullptr, ggPrimeProfile(), referenceRadius );
	meq::RotatingSource const zeroProfile( hydrogenicSpecies(), rotationProfile( 0.0 ), ggPrimeProfile(), referenceRadius );

	for ( double radius : testRadii )
	{
		for ( double psi : testFluxes )
		{
			checkRelative( noProfile.f( radius, 0.0, psi ), mhd.f( radius, 0.0, psi ), 1.0e-13,
				"F with no rotation against MHDSource", radius, psi );
			checkRelative( noProfile.dFdPsi( radius, 0.0, psi ), mhd.dFdPsi( radius, 0.0, psi ), 1.0e-13,
				"dF/dpsi with no rotation against MHDSource", radius, psi );
			checkRelative( zeroProfile.f( radius, 0.0, psi ), mhd.f( radius, 0.0, psi ), 1.0e-13,
				"F with omega identically zero against MHDSource", radius, psi );
			checkRelative( zeroProfile.dFdPsi( radius, 0.0, psi ), mhd.dFdPsi( radius, 0.0, psi ), 1.0e-13,
				"dF/dpsi with omega identically zero against MHDSource", radius, psi );
		}
	}
}

BOOST_AUTO_TEST_CASE( theSourceIsTheRadialPressureGradientPlusGgPrime )
{
	// F = mu0 R^2 dp/dpsi|_r + g g', which is the collapsed form of RoPP (136).
	// Checking f() against its own two pieces is what localises a failure to one
	// of them rather than to "the source".
	meq::RotatingSource const source = makeSource();

	for ( double radius : testRadii )
	{
		for ( double psi : testFluxes )
		{
			double const expected = meq::vacuumPermeability*radius*radius*source.dPressureDPsi( radius, psi )
				+ ggPrimeValue( psi );

			checkRelative( source.f( radius, 0.0, psi ), expected, 1.0e-14, "F against its two pieces", radius, psi );
		}
	}
}

/*
 * FL-3: THE JACOBIAN.
 *
 * The load-bearing test of this whole stage. CLAUDE.md's standing finding is
 * that a wrong dF/dpsi leaves every error and every convergence rate unchanged
 * and moves only Newton's observed order -- so a rate table cannot see this and
 * a central difference is what can. Swept over Mach number, because the terms
 * being checked are exactly the ones that vanish at omega = 0.
 */

BOOST_AUTO_TEST_CASE( dPressureDPsiAgreesWithACentralDifference )
{
	for ( double omegaScale : { 0.0, 0.5, 1.0, 1.5, 2.0 } )
	{
		meq::RotatingSource const source = makeSource( omegaScale );
		double const h = 1.0e-6;

		for ( double radius : testRadii )
		{
			for ( double psi : testFluxes )
			{
				double const difference = ( source.pressure( radius, psi + h ) - source.pressure( radius, psi - h ) )/( 2.0*h );

				checkRelative( source.dPressureDPsi( radius, psi ), difference, 1.0e-7,
					"dp/dpsi against a central difference", radius, psi );
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( dFdPsiAgreesWithACentralDifference )
{
	// The step and tolerance are the O( h^2 ) floor of the difference formula,
	// as in SourceTests: agreement at two steps is what says the residual is the
	// difference formula's error rather than a discrepancy that survives h -> 0.
	for ( double omegaScale : { 0.0, 0.5, 1.0, 1.5, 2.0 } )
	{
		meq::RotatingSource const source = makeSource( omegaScale );

		for ( double h : { 1.0e-5, 1.0e-4 } )
		{
			for ( double radius : testRadii )
			{
				for ( double psi : testFluxes )
				{
					double const difference = ( source.f( radius, 0.0, psi + h ) - source.f( radius, 0.0, psi - h ) )/( 2.0*h );

					BOOST_CHECK_MESSAGE(
						std::fabs( source.dFdPsi( radius, 0.0, psi ) - difference )
							<= 1.0e-6*std::max( 1.0, std::fabs( difference ) ),
						"omega scale " << omegaScale << ", h = " << h << ": dFdPsi disagrees with a central "
						"difference at R = " << radius << ", psi = " << psi << ": analytic "
						<< source.dFdPsi( radius, 0.0, psi ) << ", difference " << difference
						<< " (error " << source.dFdPsi( radius, 0.0, psi ) - difference << ")" );
				}
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( theMachNumberReachesOrderOneOnTheBenchmarkBox )
{
	// A guard on the fixture rather than on the code: if the profiles above were
	// to drift to a Mach number of 0.01 then every test in this file would still
	// pass and none of them would be testing rotation. The exponent is M^2/2 in
	// the usual sense, so this asks for a real centrifugal effect at the
	// outboard edge.
	meq::RotatingSource const source = makeSource();
	double const exponent = source.densityExponent( 0, 1.4, 0.0 );

	BOOST_CHECK_MESSAGE( exponent > 0.5,
		"the density exponent at the outboard edge is only " << exponent
		<< ", so these profiles are barely rotating and this file is not testing what it claims" );
	BOOST_CHECK_MESSAGE( source.density( 0, 1.4, 0.0 ) > 1.5*source.density( 0, 0.6, 0.0 ),
		"the centrifugal density asymmetry is negligible, so these profiles test nothing" );
}

/*
 * FL-6: n SPECIES.
 *
 * Above two, (97) is transcendental and phi_0 comes from a safeguarded scalar
 * Newton, with its two psi-derivatives by implicit differentiation. The first
 * test below is the one that matters: at two species the general path and the
 * closed form are the same problem solved twice, so they must agree, and if they
 * do not then one of them is wrong and nothing else here can say which.
 */

BOOST_AUTO_TEST_CASE( theRootFindReproducesTheClosedFormAtTwoSpecies )
{
	for ( double omegaScale : { 0.0, 0.5, 1.0, 2.0 } )
	{
		meq::RotatingSource const closed( hydrogenicSpecies(),
			omegaScale == 0.0 ? nullptr : rotationProfile( omegaScale ),
			ggPrimeProfile(), referenceRadius, meq::vacuumPermeability,
			meq::RotatingSource::Closure::ClosedForm );
		meq::RotatingSource const found( hydrogenicSpecies(),
			omegaScale == 0.0 ? nullptr : rotationProfile( omegaScale ),
			ggPrimeProfile(), referenceRadius, meq::vacuumPermeability,
			meq::RotatingSource::Closure::RootFind );

		// phi_0 vanishes identically at R_ref, and identically everywhere when
		// omega is zero, so the floor has to be the problem's own energy scale
		// rather than anything read off this configuration. e phi_0 is in Joules,
		// so a keV is the scale, and 1e-12 of a keV is not a potential.

		for ( double radius : testRadii )
		{
			for ( double psi : testFluxes )
			{
				checkRelative( found.potential( radius, psi ), closed.potential( radius, psi ), 1.0e-12,
					"phi_0 by root find against the closed form", radius, psi, keV );
				checkRelative( found.dPotentialDPsi( radius, psi ), closed.dPotentialDPsi( radius, psi ), 1.0e-11,
					"dphi_0/dpsi by implicit differentiation against the closed form", radius, psi, keV );
				checkRelative( found.f( radius, 0.0, psi ), closed.f( radius, 0.0, psi ), 1.0e-11,
					"F by root find against the closed form", radius, psi );
				checkRelative( found.dFdPsi( radius, 0.0, psi ), closed.dFdPsi( radius, 0.0, psi ), 1.0e-9,
					"dF/dpsi by root find against the closed form", radius, psi );
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( quasineutralityHoldsForThreeSpecies )
{
	// D, C6+ and electrons. The carbon is what makes this a real test: it is six
	// times as charged and six times as heavy as the deuterium, so it feels the
	// centrifugal force hardest and is held back by the field hardest.
	meq::RotatingSource const source = makeImpuritySource();

	for ( double radius : testRadii )
	{
		for ( double psi : testFluxes )
		{
			double charge = 0.0;
			double magnitude = 0.0;
			for ( std::size_t sp = 0; sp < 3; ++sp )
			{
				double const n = source.density( sp, radius, psi );
				charge += source.species()[ sp ].charge*n;
				magnitude += std::fabs( source.species()[ sp ].charge*n );
			}

			BOOST_CHECK_MESSAGE( std::fabs( charge ) <= 1.0e-12*magnitude,
				"three-species quasineutrality fails at R = " << radius << ", psi = " << psi
				<< ": sum of Z_s n_s is " << charge << " against " << magnitude );
		}
	}
}

BOOST_AUTO_TEST_CASE( dPotentialDPsiAgreesWithACentralDifference )
{
	// The inner analogue of the dFdPsi check, and the thing that catches an
	// implicit-differentiation slip. Differencing the root find from outside is
	// what this must NOT be doing, so a disagreement here means the closed-form
	// derivative and the numerical one have parted company.
	meq::RotatingSource const source = makeImpuritySource();
	double const h = 1.0e-7;

	for ( double radius : testRadii )
	{
		for ( double psi : testFluxes )
		{
			double const difference = ( source.potential( radius, psi + h ) - source.potential( radius, psi - h ) )/( 2.0*h );

			checkRelative( source.dPotentialDPsi( radius, psi ), difference, 1.0e-6,
				"dphi_0/dpsi against a central difference", radius, psi, keV );
		}
	}
}

BOOST_AUTO_TEST_CASE( dFdPsiAgreesWithACentralDifferenceForThreeSpecies )
{
	// The load-bearing test of the general path: dF/dpsi runs the chain rule
	// twice through the profiles AND through phi_0's two implicit derivatives.
	meq::RotatingSource const source = makeImpuritySource();

	for ( double h : { 1.0e-5, 1.0e-4 } )
	{
		for ( double radius : testRadii )
		{
			for ( double psi : testFluxes )
			{
				double const difference = ( source.f( radius, 0.0, psi + h ) - source.f( radius, 0.0, psi - h ) )/( 2.0*h );

				BOOST_CHECK_MESSAGE(
					std::fabs( source.dFdPsi( radius, 0.0, psi ) - difference )
						<= 1.0e-6*std::max( 1.0, std::fabs( difference ) ),
					"three species, h = " << h << ": dFdPsi disagrees with a central difference at R = "
					<< radius << ", psi = " << psi << ": analytic " << source.dFdPsi( radius, 0.0, psi )
					<< ", difference " << difference );
			}
		}
	}
}

/// EVERY DENSITY ZERO AT ONCE, as at a label where a user's profile set
/// vanishes -- the box's precondition. Three
/// species, the general closure, each density c_s psi^q g_s( psi ): at psi = 0
/// (97) is 0 = 0, and the closure takes its limit, the root of the leading
/// coefficients, up to their common sign. F and dF/dpsi there are finite and
/// the limits of their values beside it, at a label at psi = 0 and at one at
/// psi = 1, at q = 1, where F stands at the label, at q = 2, where it
/// vanishes, and at q = 3, where every term of the plasma's is zero.
BOOST_AUTO_TEST_CASE( theClosureTakesItsLimitWhereEveryDensityVanishes )
{
	for ( int side : { 0, 1 } )
	for ( int q : { 1, 2, 3 } )
	{
		// c u^q ( 1 + a u ), u = psi at the label psi = 0 and 1 - psi at
		// psi = 1, with its two derivatives in psi.
		double const sign = side == 0 ? 1.0 : -1.0;
		auto power = [ q, side, sign ]( double c, double a )
		{
			auto u = [ side ]( double psi ) { return side == 0 ? psi : 1.0 - psi; };
			return analytic(
				[ = ]( double psi ) { return c*std::pow( u( psi ), q )*( 1.0 + a*u( psi ) ); },
				[ = ]( double psi )
				{ return sign*c*( q*std::pow( u( psi ), q - 1 )*( 1.0 + a*u( psi ) ) + a*std::pow( u( psi ), q ) ); },
				[ = ]( double psi )
				{
					double const x = u( psi );
					return c*( q*( q - 1.0 )*( q >= 2 ? std::pow( x, q - 2 ) : 0.0 )*( 1.0 + a*x )
					           + 2.0*q*a*std::pow( x, q - 1 ) );
				} );
		};
		std::vector<meq::Species> species( 3 );
		species[ 0 ].mass = deuteronMass;
		species[ 0 ].charge = 1.0;
		species[ 0 ].temperature = ionTemperatureProfile();
		species[ 0 ].density = power( 4.0e19, 0.7 );
		species[ 1 ].mass = 6.0*deuteronMass;
		species[ 1 ].charge = 6.0;
		species[ 1 ].temperature = analytic( carbonTemperature, carbonTemperaturePrime, carbonTemperatureDoublePrime );
		species[ 1 ].density = power( 2.0e18, -0.4 );
		species[ 2 ].mass = electronMass;
		species[ 2 ].charge = -1.0;
		species[ 2 ].temperature = electronTemperatureProfile();
		species[ 2 ].density = meq::neutralisingDensity( species, 2 );
		meq::RotatingSource const source( species, rotationProfile(), ggPrimeProfile(), referenceRadius );

		double const label = side, h = 1.0e-6*sign, in = label + 0.05*sign;
		for ( double radius : testRadii )
		{
			double const f0 = source.f( radius, 0.0, label );
			double const d0 = source.dFdPsi( radius, 0.0, label );
			BOOST_TEST_REQUIRE( ( std::isfinite( f0 ) && std::isfinite( d0 ) ),
				"label " << label << ", q = " << q << ", R = " << radius << ": F " << f0 << ", dF/dpsi " << d0 );
			// The scale: F and its slope a little way in.
			double const scale = std::fabs( source.f( radius, 0.0, in ) ) + 0.05*std::fabs( source.dFdPsi( radius, 0.0, in ) );
			// Continuity of F and of dF/dpsi onto the label, to O( h ).
			BOOST_TEST( std::fabs( f0 - source.f( radius, 0.0, label + h ) ) <= 1.0e-4*scale,
				"label " << label << ", q = " << q << ", R = " << radius << ": F " << f0 << " against "
				<< source.f( radius, 0.0, label + h ) << " beside it" );
			BOOST_TEST( std::fabs( d0 - source.dFdPsi( radius, 0.0, label + h ) )*0.05 <= 1.0e-4*scale,
				"label " << label << ", q = " << q << ", R = " << radius << ": dF/dpsi " << d0 << " against "
				<< source.dFdPsi( radius, 0.0, label + h ) << " beside it" );
			// The plasma's part vanishes with the densities' first
			// derivatives, and g g' is what is left.
			if ( q >= 2 )
				BOOST_TEST( f0 == ( *ggPrimeProfile() )( label ) );
			if ( q == 1 )
				BOOST_TEST( std::fabs( source.potential( radius, label ) - source.potential( radius, label + h ) )
				            <= 1.0e-4*std::max( keV, std::fabs( source.potential( radius, in ) ) ) );
		}
	}
}

BOOST_AUTO_TEST_CASE( theHeavyImpurityIsCentrifugallyEnriched )
{
	// The physics the whole exercise is for, and a control on the sign of phi_0:
	// carbon is twelve times as heavy as deuterium, so it is flung outboard
	// harder, and its density ratio to the bulk must RISE with radius. If phi_0
	// carried the wrong sign this would fall instead, and every algebraic test
	// above would still pass.
	meq::RotatingSource const source = makeImpuritySource();

	double const inboard = source.density( 1, 0.6, 0.0 )/source.density( 0, 0.6, 0.0 );
	double const outboard = source.density( 1, 1.4, 0.0 )/source.density( 0, 1.4, 0.0 );

	BOOST_CHECK_MESSAGE( outboard > 1.2*inboard,
		"the carbon-to-deuterium ratio is " << outboard << " outboard against " << inboard
		<< " inboard, so the impurity is not being centrifugally enriched" );
}

BOOST_AUTO_TEST_CASE( theClosedFormIsRefusedWhereItDoesNotApply )
{
	std::vector<meq::Species> const three = impuritySpecies();

	BOOST_CHECK_THROW( meq::RotatingSource( three, rotationProfile(), ggPrimeProfile(), referenceRadius,
		meq::vacuumPermeability, meq::RotatingSource::Closure::ClosedForm ), std::invalid_argument );

	// And Automatic picks the general path for three, the cheap one for two.
	meq::RotatingSource const auto3( three, rotationProfile(), ggPrimeProfile(), referenceRadius );
	meq::RotatingSource const auto2 = makeSource();
	BOOST_CHECK( auto3.closure() == meq::RotatingSource::Closure::RootFind );
	BOOST_CHECK( auto2.closure() == meq::RotatingSource::Closure::ClosedForm );
}

/*
 * FL-7: NORMALISED FLUX.
 *
 * The normalised source is a wrapper, so what needs testing is the SCALING and
 * nothing else -- and the scaling is asymmetric, one factor of 1/psi_ax in f()
 * and two in dFdPsi(). Getting that wrong gives a source that is perfectly
 * self-consistent and a Jacobian that is off by psi_ax, which is exactly the
 * defect a rate table cannot see.
 */

BOOST_AUTO_TEST_CASE( theNormalisedSourceCarriesOneFactorInFAndTwoInTheJacobian )
{
	for ( double psiAxis : { 0.35, 1.0, -0.8, 2.4 } )
	{
		meq::NormalisedRotatingSource const normalised( hydrogenicSpecies(), rotationProfile(),
			ggPrimeProfile(), referenceRadius, psiAxis );
		meq::RotatingSource const plain = makeSource();

		for ( double radius : testRadii )
		{
			for ( double psiN : testFluxes )
			{
				double const psi = psiN*psiAxis;

				checkRelative( normalised.f( radius, 0.0, psi ), plain.f( radius, 0.0, psiN )/psiAxis,
					1.0e-14, "the normalised F against the plain one rescaled", radius, psi );
				checkRelative( normalised.dFdPsi( radius, 0.0, psi ),
					plain.dFdPsi( radius, 0.0, psiN )/( psiAxis*psiAxis ),
					1.0e-14, "the normalised dF/dpsi against the plain one rescaled", radius, psi );
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( theNormalisedJacobianAgreesWithACentralDifferenceInPhysicalFlux )
{
	// THE CHECK THAT DOES NOT ASSUME THE ANSWER. The test above compares the
	// wrapper against the formula it was written from, which cannot see a wrong
	// number of factors if the same wrong number is in both. This differences
	// f() in PHYSICAL psi, so it is the derivative the solver actually needs.
	for ( double psiAxis : { 0.35, 1.0, -0.8 } )
	{
		meq::NormalisedRotatingSource const source( hydrogenicSpecies(), rotationProfile(),
			ggPrimeProfile(), referenceRadius, psiAxis );

		double const h = 1.0e-5*std::fabs( psiAxis );

		for ( double radius : testRadii )
		{
			for ( double psiN : testFluxes )
			{
				double const psi = psiN*psiAxis;
				double const difference = ( source.f( radius, 0.0, psi + h ) - source.f( radius, 0.0, psi - h ) )/( 2.0*h );

				BOOST_CHECK_MESSAGE(
					std::fabs( source.dFdPsi( radius, 0.0, psi ) - difference )
						<= 1.0e-6*std::max( 1.0, std::fabs( difference ) ),
					"psi_ax = " << psiAxis << ": dFdPsi disagrees with a central difference in physical psi at R = "
					<< radius << ", psi = " << psi << ": analytic " << source.dFdPsi( radius, 0.0, psi )
					<< ", difference " << difference << " -- a wrong number of factors of psi_ax presents "
					"exactly like this" );
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( theNormalisationCanBeMovedAndIsRefusedAtZero )
{
	meq::NormalisedRotatingSource source( hydrogenicSpecies(), rotationProfile(),
		ggPrimeProfile(), referenceRadius, 0.5 );

	BOOST_CHECK_EQUAL( source.normalisation(), 0.5 );

	// The solver moves it once per residual evaluation, so it has to answer for
	// the new value immediately.
	double const before = source.f( 1.2, 0.0, 0.25 );
	source.setNormalisation( 0.25 );
	BOOST_CHECK_EQUAL( source.normalisation(), 0.25 );
	BOOST_CHECK( source.f( 1.2, 0.0, 0.25 ) != before );

	BOOST_CHECK_THROW( source.setNormalisation( 0.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( source.setNormalisation( std::nan( "" ) ), std::invalid_argument );

	// A refused value must not have been half-applied.
	BOOST_CHECK_EQUAL( source.normalisation(), 0.25 );
}

/**
 * `ConfineToPlasma` IS SILENTLY INERT ON A ROTATING SOURCE, AND THIS CASE
 * ASSERTS THE BEHAVIOUR THAT IS WANTED RATHER THAN THE ONE THAT IS THERE.
 *
 * meq::NormalisedSource::setPlasmaSupport() switches `F` off wherever `Psi <= 0`
 * and both normalised sources honour it at all three gates -- f(), dFdPsi() and
 * normalisationDerivatives(). This case is what keeps the rotating one there.
 *
 * IT IS REACHABLE FROM A FILE, which is what made the omission a defect rather
 * than an unimplemented corner. Config.cpp's Rotating branch lists
 * "ConfineToPlasma" among its accepted keys and calls readPlasmaSupport(), and
 * src/meq/Run.cpp calls setPlasmaSupport( true ) on whatever normalised source it
 * built -- so `[source] Type = "rotating"` with `Normalised = true` and
 * `ConfineToPlasma = true` parses, reports nothing, and would solve the
 * unconfined problem.
 *
 * WORSE THAN A MISSING ZERO, BECAUSE THE PROFILES CONTINUE. A meq::SplineProfile
 * carries its endpoint value and slope on outside the knot range and then
 * flattens, so at `Psi < 0` the source does not tail off: it sits near its
 * plasma-edge value out to the wall, which is a current density filling the vacuum region. And the element-level half of the
 * support DOES run -- GradShafranovSolver::plasmaComponentWanted() reads
 * plasmaSupport(), which is true -- so XP-1's flood fill masks whole elements
 * while the pointwise test inside them does nothing. Half a confinement is a
 * harder thing to recognise in an answer than none.
 *
 * THIS IS THE SHAPE CLAUDE.md ALREADY RECORDS UNDER "A RESERVED KEY IS ONLY
 * RESERVED ON THE PATHS THAT CALL THE REFUSAL": one source type reads a key
 * directly where another goes through a shared helper, and nothing tested the
 * pairing. **AND IT HAS NOW HAPPENED THREE TIMES ON THIS ONE PAIR OF SOURCE
 * TYPES** -- `ConfineToPlasma` here, `PlasmaCurrent` in
 * theCurrentScaleMultipliesTheRotatingPlasmaTerm, and
 * normalisationDerivatives() in theRotatingNormalisationDerivativesAreAnalytic.
 * Every accepted key on the rotating branch of Config.cpp is worth checking
 * against what meq::NormalisedRotatingSource actually reads; a fourth is more
 * likely than not.
 */
BOOST_AUTO_TEST_CASE( aConfinedRotatingSourceVanishesOutsideThePlasma )
{
	// psi_ax = 1, psi_bnd = 0, so Psi = psi and psi < 0 is outside the plasma.
	meq::NormalisedRotatingSource source( hydrogenicSpecies(), rotationProfile(),
		ggPrimeProfile(), referenceRadius, 1.0 );
	source.setPlasmaSupport( true );

	BOOST_TEST_REQUIRE( source.plasmaSupport() );
	// The base class's own test agrees the point is outside; it is only f() and
	// dFdPsi() that do not ask it.
	BOOST_TEST_REQUIRE( !source.insidePlasma( testRadii[ 0 ], 0.0, -0.5 ) );

	for ( double radius : testRadii )
		for ( double psi : { -0.5, -0.1, -1.0e-6 } )
		{
			BOOST_TEST( source.f( radius, 0.0, psi ) == 0.0,
			            "F = " << source.f( radius, 0.0, psi ) << " at R = " << radius
			            << ", Psi = " << psi << ", outside the plasma of a source "
			            "with setPlasmaSupport() on. ConfineToPlasma is reachable "
			            "for Type = \"rotating\" from a TOML file and is inert: "
			            "NormalisedRotatingSource::f() never calls insidePlasma()" );
			BOOST_TEST( source.dFdPsi( radius, 0.0, psi ) == 0.0,
			            "dF/dpsi = " << source.dFdPsi( radius, 0.0, psi ) << " at R = "
			            << radius << ", Psi = " << psi << ", outside the plasma; see above" );
		}

	// And the confinement must not have switched anything off INSIDE, which is
	// the half a bare "return 0" would break.
	for ( double radius : testRadii )
	{
		meq::NormalisedRotatingSource unconfined( hydrogenicSpecies(), rotationProfile(),
			ggPrimeProfile(), referenceRadius, 1.0 );
		BOOST_TEST( source.f( radius, 0.0, 0.5 ) == unconfined.f( radius, 0.0, 0.5 ) );
	}
}

BOOST_AUTO_TEST_SUITE_END()

/*
 * setCurrentScale() MULTIPLIES THE ROTATING PLASMA TERM, AND IT IS REACHABLE
 * FROM A FILE THAT DID NOT GET IT.
 *
 * meq::NormalisedSource::setCurrentScale()'s contract is "SCALE THE PLASMA
 * TERM, so that the TOTAL PLASMA CURRENT can be prescribed instead of the
 * profile amplitude", and the bordered Newton makes that scale an unknown.
 * meq::NormalisedMHDSource applies it in f() and in dFdPsi(); this class did
 * not apply it anywhere.
 *
 * WHAT THAT COSTS IS NOT A MISSING FEATURE BUT A JACOBIAN DESCRIBING A
 * DIFFERENT PROBLEM FROM THE RESIDUAL. With `F` independent of lambda:
 *
 *   - assemblePlasmaCurrent() returns an `int F/R` that does not respond to
 *     lambda at all, so the constraint cannot be satisfied by the unknown that
 *     exists to satisfy it;
 *   - assembleCurrentColumn() computes dR/dlambda as scaledF/lambda, which is
 *     not zero -- so the column is a fabrication;
 *   - cornerEntry( I, I ) returns ( int F/R )/lambda, likewise.
 *
 * Newton is then driven towards a current it can never deliver by a
 * sensitivity that does not exist.
 *
 * AND IT IS REACHABLE: Config.cpp's Rotating branch lists "PlasmaCurrent"
 * among its accepted keys, readPlasmaCurrent() refuses it only when
 * Normalised is false, and src/meq/Run.cpp calls setPlasmaCurrent() with no
 * source-type guard. THE SAME SHAPE CLAUDE.md RECORDS UNDER "A RESERVED KEY IS
 * ONLY RESERVED ON THE PATHS THAT CALL THE REFUSAL", and the second time this
 * exact pair of source types has produced it.
 *
 * THE ASSERTION IS TO A FEW ULP AND NOT TO EXACT EQUALITY, and the reason is
 * arithmetic rather than a concession. f() evaluates `( lambda H )/span` where
 * this case computes `lambda ( H/span )` -- the division sits between the two
 * multiplications, so they genuinely reassociate and differ in the last bit.
 * The grouping matches meq::NormalisedMHDSource::f()'s, which is worth more
 * than making one test's arithmetic exact. The property being asserted is
 * `f( lambda ) = lambda f( 1 )`, and four ulp is the right tolerance for it.
 */
BOOST_AUTO_TEST_CASE( theCurrentScaleMultipliesTheRotatingPlasmaTerm )
{
	meq::NormalisedRotatingSource source( hydrogenicSpecies(), rotationProfile(),
		ggPrimeProfile(), referenceRadius, 1.0 );
	source.setNormalisation( 0.9, -0.2 );

	BOOST_TEST_REQUIRE( source.currentScale() == 1.0,
	                    "the scale must default to one, or every solve that "
	                    "does not prescribe a current changes" );

	for ( double const lambda : { 0.5, 1.0, 2.5 } )
		for ( double const radius : testRadii )
			for ( double const psi : { 0.1, 0.4, 0.7 } )
			{
				source.setCurrentScale( 1.0 );
				double const bareF = source.f( radius, 0.0, psi );
				double const bareD = source.dFdPsi( radius, 0.0, psi );

				source.setCurrentScale( lambda );
				double const scaledFValue = source.f( radius, 0.0, psi );
				double const scaledDValue = source.dFdPsi( radius, 0.0, psi );

				auto closeEnough = []( double got, double want )
				{
					return std::abs( got - want )
					       <= 4.0*std::numeric_limits<double>::epsilon()
					          *std::max( std::abs( want ), 1.0e-300 );
				};

				BOOST_TEST( closeEnough( scaledFValue, lambda*bareF ),
				            "f() at lambda = " << lambda << ", R = " << radius
				            << ", psi = " << psi << " reads " << scaledFValue
				            << " against " << lambda*bareF );
				BOOST_TEST( closeEnough( scaledDValue, lambda*bareD ),
				            "dFdPsi() at lambda = " << lambda << ", R = " << radius
				            << ", psi = " << psi << " reads " << scaledDValue
				            << " against " << lambda*bareD );
			}

	// AND scaledF() IS THE SAME THING HERE, because this is the plasma source
	// itself and not a wrapper around one. A coil-augmented source overrides
	// these to forward to what it holds; an unwrapped one must not, or the
	// current border would count the scale twice.
	//
	// THIS PAIR IS EXACT, and legitimately so: the base implementation forwards
	// the same call with the same arguments, so there is no arithmetic between
	// them to reassociate.
	source.setCurrentScale( 2.5 );
	for ( double const radius : testRadii )
	{
		BOOST_TEST( source.scaledF( radius, 0.0, 0.4 ) == source.f( radius, 0.0, 0.4 ) );
		BOOST_TEST( source.scaledDFdPsi( radius, 0.0, 0.4 )
		            == source.dFdPsi( radius, 0.0, 0.4 ) );
	}
}

/*
 * THE ROTATING SOURCE'S NORMALISATION DERIVATIVES ARE ANALYTIC, AND THE SPECIES
 * CLOSURE NEVER HAS TO BE DIFFERENTIATED AGAIN TO GET THEM.
 *
 * The mirror of SourceTests.cpp's the_normalisation_derivatives_are_analytic,
 * and it exists for a stronger reason than symmetry: without an override the
 * base returns false, and TWO callers degrade rather than one.
 * solveWithNormalisation()'s psi_ax column falls back to a central difference
 * -- which perturbs the normalisation, which moves the plasma edge, so it
 * straddles a kink rather than measuring a derivative -- and
 * assembleCurrentNormalisationCorner() used to fall back to a silent ZERO,
 * which CLAUDE_FB.md measures turning the current-bordered Newton from
 * quadratic into a clean geometric contraction of about 0.8 a step.
 *
 * WHY IT IS SIX LINES AND NOT A DERIVATION. This class is a pure wrapper:
 * F = S H( Psi )/span with H := inner.f, and inner.dFdPsi IS dH/dPsi. So the
 * normalisation enters only through the argument and the overall 1/span, and
 * meq::NormalisedMHDSource's algebra applies verbatim. The header said this
 * was not written because "the rotating closure's version" would have to be;
 * it does not.
 *
 * Checked against a difference of f() ITSELF, one level below any assembly, so
 * a failure here is the formula and can be nothing else -- and Richardson
 * extrapolated, because a plain central difference would floor the comparison
 * at its own O( h^2 ) truncation rather than at the derivative.
 */
BOOST_AUTO_TEST_CASE( theRotatingNormalisationDerivativesAreAnalytic )
{
	double const z = 0.0;

	meq::NormalisedRotatingSource source( hydrogenicSpecies(), rotationProfile(),
		ggPrimeProfile(), referenceRadius, 1.0 );

	// A SCALE OTHER THAN ONE, deliberately: the scale multiplies F and so
	// multiplies both derivatives, and at lambda = 1 a formula that dropped it
	// would pass.
	source.setCurrentScale( 1.7 );

	auto difference = [ & ]( double radius, double psi, bool axis )
	{
		auto at = [ & ]( double step )
		{
			source.setNormalisation( axis ? 0.9 + step : 0.9,
			                         axis ? -0.2 : -0.2 + step );
			double const plus = source.f( radius, z, psi );
			source.setNormalisation( axis ? 0.9 - step : 0.9,
			                         axis ? -0.2 : -0.2 - step );
			double const minus = source.f( radius, z, psi );
			return ( plus - minus )/( 2.0*step );
		};
		double const h = 1.0e-4;
		return ( 4.0*at( h/2.0 ) - at( h ) )/3.0;
	};

	std::printf( "\n  THE ROTATING BORDER COLUMNS IN CLOSED FORM\n" );
	std::printf( "    %6s %8s %16s %16s %12s %16s %16s %12s\n",
	             "R", "psi", "dF/dpsi_ax", "difference", "rel",
	             "dF/dpsi_bnd", "difference", "rel" );

	for ( double const radius : testRadii )
		for ( double const psi : { 0.1, 0.4, 0.7 } )
		{
			source.setNormalisation( 0.9, -0.2 );
			double analyticAxis = 0.0, analyticBoundary = 0.0;
			BOOST_TEST_REQUIRE( source.normalisationDerivatives(
				radius, z, psi, analyticAxis, analyticBoundary ),
				"NormalisedRotatingSource must supply its normalisation "
				"derivatives" );

			double const numericAxis = difference( radius, psi, true );
			double const numericBoundary = difference( radius, psi, false );

			double const relA = std::abs( analyticAxis - numericAxis )
			                    /std::max( std::abs( numericAxis ), 1.0 );
			double const relB = std::abs( analyticBoundary - numericBoundary )
			                    /std::max( std::abs( numericBoundary ), 1.0 );

			std::printf( "    %6.2f %8.2f %16.8e %16.8e %12.2e %16.8e %16.8e "
			             "%12.2e\n", radius, psi, analyticAxis, numericAxis, relA,
			             analyticBoundary, numericBoundary, relB );

			BOOST_TEST( relA < 1.0e-8,
			            "dF/dpsi_ax at R = " << radius << ", psi = " << psi
			            << " reads " << analyticAxis << " against a differenced "
			            << numericAxis );
			BOOST_TEST( relB < 1.0e-8,
			            "dF/dpsi_bnd at R = " << radius << ", psi = " << psi
			            << " reads " << analyticBoundary
			            << " against a differenced " << numericBoundary );
		}
	std::fflush( stdout );

	/*
	 * AND OUTSIDE THE PLASMA BOTH ARE EXACTLY ZERO, which is the half a
	 * difference structurally cannot reproduce: perturbing the normalisation
	 * moves the edge, so a point just outside is INSIDE for one of the two
	 * evaluations and the difference reports a spurious F/( 2 step ) -- which
	 * diverges as the step is refined rather than converging to anything.
	 */
	source.setPlasmaSupport( true );
	source.setNormalisation( 0.9, -0.2 );
	double outsideAxis = 1.0, outsideBoundary = 1.0;
	BOOST_TEST_REQUIRE( source.normalisationDerivatives( testRadii[ 0 ], z, -0.5,
	                                                     outsideAxis,
	                                                     outsideBoundary ) );
	BOOST_TEST( outsideAxis == 0.0 );
	BOOST_TEST( outsideBoundary == 0.0 );
}

/*
 * A MIRROR'S SUPPORT IS A BOX IN ( Psi, z ), AND THE SOURCE MUST VANISH ON ALL
 * THREE OF ITS SIDES. MR-1.
 *
 * A mirror has no magnetic axis. Its plasma is an ANNULUS labelled by two
 * prescribed flux surfaces -- psi_ax the INNER one and psi_bnd the OUTER -- so
 * the span psi_ax - psi_bnd is NEGATIVE, and the one-sided `Psi > 0` a tokamak
 * needs excludes only the radially-outer side. Two more are owed:
 *
 *   inside the inner surface   Psi > 1, toward R = 0, where there is no plasma
 *                              at all -- and the profiles CONTINUE, so ungated
 *                              the source runs on from its inner-edge value down
 *                              to the axis;
 *   beyond the throat          |z| > z_edge, where the tube flares into the
 *                              expander and the same Psi recurs. M-168
 *                              measured geq's flux-only mask putting the
 *                              end-plane current five orders above the
 *                              midplane's.
 *
 * ALL THREE QUANTITIES THE SOLVER ASSEMBLES ARE CHECKED AT EVERY PROBE -- f(),
 * dFdPsi() and normalisationDerivatives() -- because CLAUDE_FLOW.md records
 * ConfineToPlasma reaching one of a pair of evaluations and not the other, and
 * half a confinement is harder to see in an answer than none.
 *
 * EVERY PROBE IS FIRST SHOWN TO CARRY A NON-ZERO UNCONFINED SOURCE, so each
 * zero asserted below is one the gate produced and not one the profiles
 * happened to give. Without that this case could not fail.
 *
 * The edges are CLOSED: Psi = 1 (the inner label itself) and |z| = z_edge are
 * inside, which is what lets GradShafranovSolver::checkAxialCutoff() evaluate
 * the source AT the cutoff and read the interior limit of the jump.
 */
BOOST_AUTO_TEST_CASE( aMirrorSourceVanishesOnAllThreeSidesOfItsBox )
{
	double const innerLabel = 0.2;   // psi_ax: the inner surface
	double const outerLabel = 1.0;   // psi_bnd: the outer surface
	double const zEdge = 0.8;

	auto mirror = [ & ]()
	{
		meq::NormalisedRotatingSource source( hydrogenicSpecies(), rotationProfile(),
			ggPrimeProfile(), referenceRadius, 1.0 );
		source.setNormalisation( innerLabel, outerLabel );
		return source;
	};

	meq::NormalisedRotatingSource boxed = mirror();
	meq::NormalisedRotatingSource const unconfined = mirror();

	// THE SPAN IS NEGATIVE, which is the orientation the bound has to survive.
	BOOST_TEST_REQUIRE( innerLabel - outerLabel < 0.0 );

	boxed.setPlasmaSupportShape( meq::PlasmaSupportShape::Box, zEdge );
	BOOST_TEST_REQUIRE( ( boxed.plasmaSupportShape() == meq::PlasmaSupportShape::Box ) );
	BOOST_TEST_REQUIRE( boxed.plasmaSupportAxialEdge() == zEdge );
	BOOST_TEST_REQUIRE( boxed.plasmaSupport(),
	                    "asking for a box must switch the support on" );

	// The three sides, as ( psi, z ) probes. Psi = ( psi - 1 )/( -0.8 ).
	struct Probe
	{
		double psi;
		double z;
	};
	std::vector<Probe> const innerSide{    // Psi > 1
		{ 0.19, 0.0 }, { 0.1, 0.0 }, { 0.0, 0.3 }, { -0.1, -0.5 } };
	std::vector<Probe> const outerSide{    // Psi < 0
		{ 1.01, 0.0 }, { 1.2, 0.0 }, { 1.5, 0.4 }, { 2.0, -0.7 } };
	std::vector<Probe> const beyondThroat{ // 0 < Psi <= 1, |z| > z_edge
		{ 0.6, 0.81 }, { 0.6, -0.81 }, { 0.3, 1.5 }, { 0.9, -3.0 } };
	std::vector<Probe> const insideBox{    // 0 < Psi <= 1, |z| <= z_edge
		{ 0.3, 0.0 }, { 0.6, 0.5 }, { 0.9, -0.5 },
		{ innerLabel, 0.0 },               // Psi = 1 exactly: closed
		{ 0.6, zEdge }, { 0.6, -zEdge } }; // |z| = z_edge: closed

	auto vanishes = [ & ]( std::vector<Probe> const &side, char const *name )
	{
		for ( double const radius : testRadii )
			for ( Probe const &p : side )
			{
				BOOST_TEST_REQUIRE( unconfined.f( radius, p.z, p.psi ) != 0.0,
				                    "the unconfined source is already zero at R = "
				                    << radius << ", psi = " << p.psi << ", z = "
				                    << p.z << ", so a zero there proves nothing" );

				BOOST_TEST( boxed.f( radius, p.z, p.psi ) == 0.0,
				            "F = " << boxed.f( radius, p.z, p.psi ) << " " << name
				            << " at R = " << radius << ", psi = " << p.psi
				            << ", z = " << p.z );
				BOOST_TEST( boxed.dFdPsi( radius, p.z, p.psi ) == 0.0,
				            "dF/dpsi = " << boxed.dFdPsi( radius, p.z, p.psi ) << " "
				            << name << " at R = " << radius << ", psi = " << p.psi
				            << ", z = " << p.z );

				double againstAxis = 1.0, againstBoundary = 1.0;
				BOOST_TEST_REQUIRE( boxed.normalisationDerivatives(
					radius, p.z, p.psi, againstAxis, againstBoundary ) );
				BOOST_TEST( againstAxis == 0.0,
				            "dF/dpsi_ax = " << againstAxis << " " << name
				            << " at R = " << radius << ", psi = " << p.psi
				            << ", z = " << p.z );
				BOOST_TEST( againstBoundary == 0.0,
				            "dF/dpsi_bnd = " << againstBoundary << " " << name
				            << " at R = " << radius << ", psi = " << p.psi
				            << ", z = " << p.z );
			}
	};

	vanishes( innerSide, "inside the inner surface (Psi > 1)" );
	vanishes( outerSide, "outside the outer surface (Psi < 0)" );
	vanishes( beyondThroat, "beyond the throat (|z| > z_edge)" );

	// AND NOTHING INSIDE IS SWITCHED OFF OR CHANGED, which is the half a bare
	// "return 0" would break: every quantity is the unconfined one, to the bit.
	for ( double const radius : testRadii )
		for ( Probe const &p : insideBox )
		{
			double const want = unconfined.f( radius, p.z, p.psi );
			BOOST_TEST_REQUIRE( want != 0.0 );
			BOOST_TEST( boxed.f( radius, p.z, p.psi ) == want,
			            "F inside the box at R = " << radius << ", psi = " << p.psi
			            << ", z = " << p.z << " reads "
			            << boxed.f( radius, p.z, p.psi ) << " against " << want );
			BOOST_TEST( boxed.dFdPsi( radius, p.z, p.psi )
			            == unconfined.dFdPsi( radius, p.z, p.psi ) );

			double boxAxis = 0.0, boxBoundary = 0.0, freeAxis = 0.0, freeBoundary = 0.0;
			BOOST_TEST_REQUIRE( boxed.normalisationDerivatives(
				radius, p.z, p.psi, boxAxis, boxBoundary ) );
			BOOST_TEST_REQUIRE( unconfined.normalisationDerivatives(
				radius, p.z, p.psi, freeAxis, freeBoundary ) );
			BOOST_TEST( boxAxis == freeAxis );
			BOOST_TEST( boxBoundary == freeBoundary );
			BOOST_TEST( boxAxis != 0.0 );
		}

	// setPlasmaSupport( false ) still switches the whole gate off, which is how
	// a caller runs the same source unconfined.
	boxed.setPlasmaSupport( false );
	BOOST_TEST( boxed.f( testRadii[ 0 ], 0.0, 0.1 )
	            == unconfined.f( testRadii[ 0 ], 0.0, 0.1 ) );
}

/*
 * THE TOKAMAK'S SUPPORT IS UNCHANGED BY THE BOX EXISTING, AND IN PARTICULAR IT
 * DOES NOT IMPOSE Psi <= 1.
 *
 * In a tokamak psi_ax is the EXTREMUM of psi, so Psi <= 1 holds by
 * construction -- except that psi_h can overshoot the LOCATED psi_ax by a
 * discretisation error, and a Psi <= 1 bound there would cut a hole round the
 * magnetic axis. Nor is there any |z| bound. So under the default shape a point
 * at Psi = 1.05, or at any z, must carry exactly the unconfined source, and the
 * default must BE the one-sided shape without anybody asking for it.
 */
BOOST_AUTO_TEST_CASE( theTokamakSupportIsOneSidedAndUnchanged )
{
	meq::NormalisedRotatingSource confined( hydrogenicSpecies(), rotationProfile(),
		ggPrimeProfile(), referenceRadius, 1.0 );
	meq::NormalisedRotatingSource const unconfined( hydrogenicSpecies(),
		rotationProfile(), ggPrimeProfile(), referenceRadius, 1.0 );
	confined.setPlasmaSupport( true );

	BOOST_TEST_REQUIRE( ( confined.plasmaSupportShape()
	                      == meq::PlasmaSupportShape::OneSided ),
	                    "the default support shape must be the tokamak's" );
	BOOST_TEST( std::isinf( confined.plasmaSupportAxialEdge() ) );

	for ( double const radius : testRadii )
		for ( double const z : { 0.0, 2.0, -50.0 } )
			for ( double const psi : { 0.3, 1.0, 1.05, 1.5 } )
			{
				BOOST_TEST_REQUIRE( unconfined.f( radius, z, psi ) != 0.0 );
				BOOST_TEST( confined.f( radius, z, psi ) == unconfined.f( radius, z, psi ),
				            "a one-sided support changed F at R = " << radius
				            << ", z = " << z << ", Psi = " << psi );
				BOOST_TEST( confined.dFdPsi( radius, z, psi )
				            == unconfined.dFdPsi( radius, z, psi ) );
			}

	// Outside, Psi <= 0, it is zero -- the one bound a tokamak has.
	BOOST_TEST( confined.f( testRadii[ 0 ], 0.0, -0.1 ) == 0.0 );

	// AND THE BOX IS REVERSIBLE: asking for the one-sided shape back puts the
	// source exactly where it started.
	confined.setPlasmaSupportShape( meq::PlasmaSupportShape::Box, 0.5 );
	BOOST_TEST( confined.f( testRadii[ 0 ], 0.0, 1.05 ) == 0.0 );
	confined.setPlasmaSupportShape( meq::PlasmaSupportShape::OneSided );
	BOOST_TEST( ( confined.plasmaSupportShape() == meq::PlasmaSupportShape::OneSided ) );
	BOOST_TEST( confined.f( testRadii[ 0 ], 2.0, 1.05 )
	            == unconfined.f( testRadii[ 0 ], 2.0, 1.05 ) );
}

/*
 * THE AXIAL EDGE IS PRESCRIBED, AND A BOX WITHOUT ONE IS REFUSED.
 *
 * An infinite edge would be a mirror support with no axial bound -- geq's
 * flux-only mask, which M-168 measured enrolling the expander as plasma -- so
 * it takes more than a default to ask for it. A refused call must leave the
 * source as it was.
 */
BOOST_AUTO_TEST_CASE( aBoxWithoutAFinitePositiveEdgeIsRefused )
{
	meq::NormalisedRotatingSource source( hydrogenicSpecies(), rotationProfile(),
		ggPrimeProfile(), referenceRadius, 1.0 );

	for ( double const bad : { 0.0, -0.5, std::numeric_limits<double>::infinity(),
	                           std::numeric_limits<double>::quiet_NaN() } )
	{
		BOOST_CHECK_THROW( source.setPlasmaSupportShape( meq::PlasmaSupportShape::Box,
		                                                 bad ),
		                   std::invalid_argument );
		BOOST_TEST( ( source.plasmaSupportShape() == meq::PlasmaSupportShape::OneSided ) );
		BOOST_TEST( source.plasmaSupport() == false,
		            "a refused box must not have switched the support on" );
	}
	BOOST_CHECK_THROW( source.setPlasmaSupportShape( meq::PlasmaSupportShape::Box ),
	                   std::invalid_argument );
}

// ---------------------------------------------------------------------------
// THE MIDPLANE GAUGE: phi_0 pinned where each flux
// surface crosses z = 0, R_0( psi ), rather than at a constant R_ref.
// ---------------------------------------------------------------------------

namespace
{
	/*
	 * A CROSSING IN CLOSED FORM: R_0^2 = a + b psi + c psi^2, falling from 1.4
	 * at psi = 0 to 0.6 at psi = 1 across testRadii, as a mirror's does from
	 * its outer label to its inner. QUADRATIC IN R_0^2 ON PURPOSE: the midplane
	 * gauge's half-delta is ( R^2 - R_0^2 )/2, and with R_0^2 linear in psi its
	 * SECOND derivative would vanish identically and the h'' term of the
	 * Jacobian would be checked against nothing.
	 */
	double const crossingA = 1.96;
	double const crossingB = -1.2;
	double const crossingC = -0.4;

	double crossingSquared( double psi ) { return crossingA + crossingB*psi + crossingC*psi*psi; }
	double crossingSquaredPrime( double psi ) { return crossingB + 2.0*crossingC*psi; }

	double crossing( double psi ) { return std::sqrt( crossingSquared( psi ) ); }
	double crossingPrime( double psi ) { return crossingSquaredPrime( psi )/( 2.0*crossing( psi ) ); }
	double crossingDoublePrime( double psi )
	{
		double const r = crossing( psi );
		double const q = crossingSquaredPrime( psi );
		return crossingC/r - q*q/( 4.0*r*r*r );
	}

	std::shared_ptr<meq::Profile const> crossingProfile()
	{
		return analytic( crossing, crossingPrime, crossingDoublePrime );
	}

	/// The control: R_0 right, its slope and curvature dropped -- the
	/// midplane gauge as it would be with the new Jacobian terms missing.
	std::shared_ptr<meq::Profile const> crossingWithoutSlope()
	{
		return analytic( crossing, []( double ) { return 0.0; }, []( double ) { return 0.0; } );
	}

	meq::RotatingSource midplaneSource( std::vector<meq::Species> species, double omegaScale,
	                                    std::shared_ptr<meq::Profile const> table )
	{
		meq::RotatingSource source( std::move( species ),
			omegaScale == 0.0 ? nullptr : rotationProfile( omegaScale ),
			ggPrimeProfile(), 0.0, meq::vacuumPermeability,
			meq::RotatingSource::Closure::Automatic, meq::RotatingSource::Gauge::Midplane );
		source.setMidplaneCrossing( std::move( table ) );
		return source;
	}

	/// The midplane of a mirror in closed form: psi( R, 0 ) = B R^2 ( 1 + k R )/2,
	/// which rises monotonically from the axis, normalised between an inner
	/// label at 0.1 and an outer at 0.35 so that Psi = 1 inside and 0 outside,
	/// as MR-4's.
	double const mirrorField = 4.0;
	double const mirrorBend = 0.3;
	double const mirrorInner = 0.1;
	double const mirrorOuter = 0.35;

	double mirrorPsi( double radius )
	{
		return mirrorField*radius*radius*( 1.0 + mirrorBend*radius )/2.0;
	}

	double mirrorPsiPrime( double radius )
	{
		return mirrorField*radius*( 1.0 + 1.5*mirrorBend*radius );
	}

	meq::MidplaneField mirrorNormalised()
	{
		return []( double radius, double &x, double &dXdR )
		{
			double const span = mirrorPsi( mirrorInner ) - mirrorPsi( mirrorOuter );
			x = ( mirrorPsi( radius ) - mirrorPsi( mirrorOuter ) )/span;
			dXdR = mirrorPsiPrime( radius )/span;
			return true;
		};
	}

	/// R with Psi( R ) = x, by bisection on the closed form -- the
	/// independent inverse a tabulated crossing is held to.
	double mirrorCrossing( double x )
	{
		double lo = 0.05, hi = 0.5;
		double const span = mirrorPsi( mirrorInner ) - mirrorPsi( mirrorOuter );
		for ( int i = 0; i < 200; ++i )
		{
			double const mid = 0.5*( lo + hi );
			double const value = ( mirrorPsi( mid ) - mirrorPsi( mirrorOuter ) )/span;
			( value > x ? lo : hi ) = mid;
		}
		return 0.5*( lo + hi );
	}

	/// The message a refusal carries, or "" when there was none.
	template<typename Call>
	std::string refusal( Call call )
	{
		try
		{
			call();
		}
		catch ( std::exception const &e )
		{
			return e.what();
		}
		return "";
	}
}

BOOST_AUTO_TEST_SUITE( midplane_gauge )

/*
 * THE GAUGE IS WHAT IT SAYS: phi_0 vanishes and every density is its table's
 * value WHERE THE SURFACE CROSSES THE MIDPLANE, and nowhere else in general.
 */
BOOST_AUTO_TEST_CASE( theMidplaneGaugePinsThePotentialAtEachCrossing )
{
	for ( bool three : { false, true } )
	{
		std::vector<meq::Species> const species = three ? impuritySpecies() : hydrogenicSpecies();
		meq::RotatingSource const source = midplaneSource( species, 1.0, crossingProfile() );
		BOOST_TEST( ( source.gauge() == meq::RotatingSource::Gauge::Midplane ) );
		BOOST_TEST( source.referenceRadius() == 0.0 );

		for ( double psi : testFluxes )
		{
			double const r0 = crossing( psi );
			checkClose( source.potential( r0, psi )/keV, 0.0, 1.0e-12,
				three ? "e phi_0 at the crossing, three species" : "e phi_0 at the crossing", psi );
			for ( std::size_t s = 0; s < species.size(); ++s )
				checkRelative( source.density( s, r0, psi ), ( *species[ s ].density )( psi ), 1.0e-13,
					"n_s at the crossing against n_s0", r0, psi );
			// Off the crossing it is not pinned: a source that ignored R_0 and
			// pinned nothing would pass the two checks above at phi_0 = 0
			// everywhere, and fails this.
			BOOST_TEST( std::fabs( source.potential( r0 + 0.2, psi ) ) > 1.0e-6*keV,
				"phi_0 vanishes off the crossing at psi = " << psi );
		}
	}
}

/*
 * ACCEPTANCE 1: THE NEW JACOBIAN TERM AGAINST A CENTRAL DIFFERENCE.
 *
 * Under the midplane gauge dA_s/dpsi gains -m_s omega^2 R_0 R_0'/T_s, and
 * d2A_s/dpsi2 the term below it, -( R_0'^2 + R_0 R_0'' ) times the same. F is
 * mu0 R^2 dp/dpsi, so the first enters the RESIDUAL and the second the
 * Jacobian. Both closures, over a Mach sweep, against a central difference of
 * pressure(), f() and potential() -- exactly as the fixed-radius gauge's FD
 * checks above, and at their tolerances.
 *
 * AND THE CHECK IS SHOWN TO SEE THE TERM: the same source handed R_0 with its
 * slope and curvature zeroed -- the gauge with the new terms missing -- is
 * asserted to FAIL the pressure comparison by orders of magnitude.
 */
BOOST_AUTO_TEST_CASE( theMidplaneJacobianAgreesWithACentralDifference )
{
	double worstControl = 0.0;
	std::printf( "\n  THE MIDPLANE GAUGE'S DERIVATIVES AGAINST CENTRAL DIFFERENCES\n" );

	for ( bool three : { false, true } )
		for ( double omegaScale : { 0.5, 1.0, 2.0 } )
		{
			std::vector<meq::Species> const species = three ? impuritySpecies() : hydrogenicSpecies();
			meq::RotatingSource const source = midplaneSource( species, omegaScale, crossingProfile() );
			meq::RotatingSource const control = midplaneSource( species, omegaScale, crossingWithoutSlope() );
			BOOST_TEST_REQUIRE( ( source.closure() == ( three ? meq::RotatingSource::Closure::RootFind
			                                                  : meq::RotatingSource::Closure::ClosedForm ) ) );

			double worstHere = 0.0;
			for ( double radius : testRadii )
				for ( double psi : testFluxes )
				{
					double const hp = 1.0e-6;
					double const dp = ( source.pressure( radius, psi + hp ) - source.pressure( radius, psi - hp ) )/( 2.0*hp );
					checkRelative( source.dPressureDPsi( radius, psi ), dp, 1.0e-7,
						"midplane gauge, dp/dpsi against a central difference", radius, psi );

					double const dphi = ( source.potential( radius, psi + hp ) - source.potential( radius, psi - hp ) )/( 2.0*hp );
					checkRelative( source.dPotentialDPsi( radius, psi ), dphi, 1.0e-6,
						"midplane gauge, dphi_0/dpsi against a central difference", radius, psi, keV );

					double const dpControl = ( control.pressure( radius, psi + hp ) - control.pressure( radius, psi - hp ) )/( 2.0*hp );
					worstControl = std::max( worstControl, std::fabs( control.dPressureDPsi( radius, psi ) - dpControl )
						/std::max( std::fabs( dpControl ), 1.0e-300 ) );

					for ( double h : { 1.0e-5, 1.0e-4 } )
					{
						double const difference = ( source.f( radius, 0.0, psi + h ) - source.f( radius, 0.0, psi - h ) )/( 2.0*h );
						double const analyticValue = source.dFdPsi( radius, 0.0, psi );
						double const error = std::fabs( analyticValue - difference )/std::max( 1.0, std::fabs( difference ) );
						worstHere = std::max( worstHere, error );
						BOOST_CHECK_MESSAGE( error <= 1.0e-6,
							( three ? "three species" : "two species" ) << ", omega scale " << omegaScale
							<< ", h = " << h << ": the midplane gauge's dFdPsi disagrees with a central "
							"difference at R = " << radius << ", psi = " << psi << ": analytic "
							<< analyticValue << ", difference " << difference );
					}
				}
			std::printf( "    %-13s omega x %.1f: worst | dF/dpsi - difference |/max( 1, |difference| ) %.3e\n",
			             three ? "three species" : "two species", omegaScale, worstHere );
		}

	std::printf( "    control, R_0' and R_0'' dropped: worst relative dp/dpsi error %.3e\n", worstControl );
	std::fflush( stdout );
	BOOST_TEST( worstControl > 1.0e-2,
		"dropping R_0' and R_0'' moves dp/dpsi by only " << worstControl << " relative, so the "
		"central-difference check above cannot see the midplane gauge's Jacobian term" );
}

/*
 * THE TWO GAUGES DESCRIBE ONE PLASMA. Two species with constant T and omega,
 * so the shared exponent is C( R^2 - R_*^2 )/2 with C constant and the gauge
 * transfer is closed form:
 *
 *     n_s0^mid( psi ) = n_s0^fixed( psi ) exp( C ( R_0( psi )^2 - R_ref^2 )/2 ),
 *
 * which with R_0^2 quadratic in psi has both derivatives in closed form too. So
 * every PHYSICAL quantity -- n_s, p, F and dF/dpsi -- must agree between the two
 * at every ( R, psi ), and phi_0 must differ by a function of psi alone, which
 * is what a gauge is.
 *
 * It tests the R_0 chain rule against a second route that does not go through
 * it: the fixed-radius source has no R_0 anywhere.
 */
BOOST_AUTO_TEST_CASE( theTwoGaugesDescribeOnePlasma )
{
	double const tIon = 1.8*keV;
	double const tElectron = 1.3*keV;
	double const omega = 1.3*sonicOmega;
	double const c = omega*omega*( electronMass + deuteronMass )/( tElectron + tIon );

	auto transfer = [ c ]( double psi )
	{
		return std::exp( c*( crossingSquared( psi ) - referenceRadius*referenceRadius )/2.0 );
	};
	auto midplaneDensity = analytic(
		[ transfer ]( double psi ) { return ionDensity( psi )*transfer( psi ); },
		[ transfer, c ]( double psi )
		{
			double const g = c*crossingSquaredPrime( psi )/2.0;
			return ( ionDensityPrime( psi ) + ionDensity( psi )*g )*transfer( psi );
		},
		[ transfer, c ]( double psi )
		{
			double const g = c*crossingSquaredPrime( psi )/2.0;
			double const gPrime = c*crossingC;
			return ( ionDensityDoublePrime( psi ) + 2.0*ionDensityPrime( psi )*g
			         + ionDensity( psi )*( g*g + gPrime ) )*transfer( psi );
		} );

	auto pair = [ & ]( std::shared_ptr<meq::Profile const> ionDensityTable )
	{
		std::vector<meq::Species> species( 2 );
		species[ 0 ].mass = deuteronMass;
		species[ 0 ].charge = 1.0;
		species[ 0 ].temperature = std::make_shared<meq::ConstantProfile const>( tIon );
		species[ 0 ].density = std::move( ionDensityTable );
		species[ 1 ].mass = electronMass;
		species[ 1 ].charge = -1.0;
		species[ 1 ].temperature = std::make_shared<meq::ConstantProfile const>( tElectron );
		species[ 1 ].density = meq::neutralisingDensity( species, 1 );
		return species;
	};

	auto rotationConstant = std::make_shared<meq::ConstantProfile const>( omega );
	meq::RotatingSource const fixed( pair( ionDensityProfile() ), rotationConstant, ggPrimeProfile(),
	                                 referenceRadius );
	meq::RotatingSource midplane( pair( midplaneDensity ), rotationConstant, ggPrimeProfile(), 0.0,
	                              meq::vacuumPermeability, meq::RotatingSource::Closure::Automatic,
	                              meq::RotatingSource::Gauge::Midplane );
	midplane.setMidplaneCrossing( crossingProfile() );

	double worst = 0.0;
	for ( double psi : testFluxes )
	{
		double const offset = fixed.potential( testRadii[ 0 ], psi ) - midplane.potential( testRadii[ 0 ], psi );
		for ( double radius : testRadii )
		{
			for ( std::size_t s = 0; s < 2; ++s )
				checkRelative( midplane.density( s, radius, psi ), fixed.density( s, radius, psi ), 1.0e-13,
					"n_s, midplane against fixed-radius gauge", radius, psi );
			checkRelative( midplane.pressure( radius, psi ), fixed.pressure( radius, psi ), 1.0e-13,
				"p, midplane against fixed-radius gauge", radius, psi );
			checkRelative( midplane.f( radius, 0.0, psi ), fixed.f( radius, 0.0, psi ), 1.0e-12,
				"F, midplane against fixed-radius gauge", radius, psi );
			checkRelative( midplane.dFdPsi( radius, 0.0, psi ), fixed.dFdPsi( radius, 0.0, psi ), 1.0e-11,
				"dF/dpsi, midplane against fixed-radius gauge", radius, psi );
			checkRelative( fixed.potential( radius, psi ) - midplane.potential( radius, psi ), offset, 1.0e-12,
				"phi_0's gauge offset, which must not depend on R", radius, psi, keV );
			worst = std::max( worst, std::fabs( midplane.dFdPsi( radius, 0.0, psi ) - fixed.dFdPsi( radius, 0.0, psi ) )
				/std::max( std::fabs( fixed.dFdPsi( radius, 0.0, psi ) ), 1.0e-300 ) );
		}
	}
	std::printf( "\n  ONE PLASMA IN TWO GAUGES: worst relative dF/dpsi difference %.3e\n", worst );
}

/*
 * tabulateMidplaneCrossing() ON A MIRROR'S MIDPLANE IN CLOSED FORM: every knot
 * on the root to round-off, its slope the inverse function theorem's, and the
 * Hermite interpolant between knots against an independent bisection.
 */
BOOST_AUTO_TEST_CASE( theCrossingIsTabulatedOnAMirrorsMidplane )
{
	std::shared_ptr<meq::SplineProfile const> const table =
		meq::tabulateMidplaneCrossing( mirrorNormalised(), 0.0, 3.0, 0.0, 1.0 );
	BOOST_TEST_REQUIRE( table->knots().size() == 1025u );
	BOOST_TEST( table->uniformKnots() );

	double const span = mirrorPsi( mirrorInner ) - mirrorPsi( mirrorOuter );
	double worstKnot = 0.0, worstSlope = 0.0, worstBetween = 0.0, worstBetweenSlope = 0.0;
	for ( meq::Knot const &k : table->knots() )
	{
		double const x = ( mirrorPsi( k.value ) - mirrorPsi( mirrorOuter ) )/span;
		worstKnot = std::max( worstKnot, std::fabs( x - k.psi ) );
		double const slope = span/mirrorPsiPrime( k.value );
		worstSlope = std::max( worstSlope, std::fabs( k.derivative - slope )/std::fabs( slope ) );
	}
	for ( std::size_t i = 0; i + 1 < table->knots().size(); ++i )
	{
		double const x = 0.5*( table->knots()[ i ].psi + table->knots()[ i + 1 ].psi );
		double const r = mirrorCrossing( x );
		worstBetween = std::max( worstBetween, std::fabs( ( *table )( x ) - r ) );
		double const slope = span/mirrorPsiPrime( r );
		worstBetweenSlope = std::max( worstBetweenSlope, std::fabs( table->prime( x ) - slope )/std::fabs( slope ) );
	}
	std::printf( "\n  THE MIDPLANE CROSSING, 1024 INTERVALS: knot residual in Psi %.3e, knot slope %.3e "
	             "relative; between knots R_0 %.3e m and its slope %.3e relative\n",
	             worstKnot, worstSlope, worstBetween, worstBetweenSlope );

	BOOST_TEST( worstKnot < 1.0e-14 );
	BOOST_TEST( worstSlope < 1.0e-13 );
	BOOST_TEST( worstBetween < 1.0e-11 );
	BOOST_TEST( worstBetweenSlope < 1.0e-7 );
	BOOST_TEST( ( *table )( 1.0 ) == mirrorInner, boost::test_tools::tolerance( 1.0e-14 ) );
	BOOST_TEST( ( *table )( 0.0 ) == mirrorOuter, boost::test_tools::tolerance( 1.0e-14 ) );
}

/*
 * THE PRECONDITION IS CHECKED, AND EACH WAY IT FAILS IS REFUSED BY NAME.
 *
 * A tokamak's midplane, Psi = 1 - ( ( R - 1 )/0.4 )^2: every surface crosses
 * z = 0 twice, inboard and outboard, so R_0 is not a function. A slope of the
 * wrong sign -- what a q read with the wrong orientation gives. A midplane that
 * stops short of a label, and one with a hole in it.
 */
BOOST_AUTO_TEST_CASE( aMidplaneThatIsNotMonotoneIsRefused )
{
	meq::MidplaneField const tokamak = []( double radius, double &x, double &dXdR )
	{
		x = 1.0 - ( radius - 1.0 )*( radius - 1.0 )/0.16;
		dXdR = -2.0*( radius - 1.0 )/0.16;
		return true;
	};
	std::string const folded = refusal( [ & ]
		{ meq::tabulateMidplaneCrossing( tokamak, 0.3, 1.8, 0.0, 1.0 ); } );
	BOOST_TEST( folded.find( "NOT MONOTONE" ) != std::string::npos, folded );

	meq::MidplaneField const mirror = mirrorNormalised();
	meq::MidplaneField const wrongSign = [ & ]( double radius, double &x, double &dXdR )
	{
		mirror( radius, x, dXdR );
		dXdR = -dXdR;
		return true;
	};
	std::string const sense = refusal( [ & ]
		{ meq::tabulateMidplaneCrossing( wrongSign, 0.0, 3.0, 0.0, 1.0 ); } );
	BOOST_TEST( sense.find( "against the sense" ) != std::string::npos, sense );

	std::string const shortOf = refusal( [ & ]
		{ meq::tabulateMidplaneCrossing( mirror, 0.0, 0.3, 0.0, 1.0 ); } );
	BOOST_TEST( shortOf.find( "not the whole of" ) != std::string::npos, shortOf );

	meq::MidplaneField const holed = [ & ]( double radius, double &x, double &dXdR )
	{
		mirror( radius, x, dXdR );
		return !( radius > 0.2 && radius < 0.21 );
	};
	std::string const hole = refusal( [ & ]
		{ meq::tabulateMidplaneCrossing( holed, 0.0, 3.0, 0.0, 1.0 ); } );
	BOOST_TEST( hole.find( "leaves the domain" ) != std::string::npos, hole );

	// And the one that is right, so the four above are refusals of their own
	// defects and not of the mirror.
	BOOST_TEST( refusal( [ & ] { meq::tabulateMidplaneCrossing( mirror, 0.0, 3.0, 0.0, 1.0 ); } ).empty() );
}

/*
 * WHAT THE GAUGE REFUSES, AND THAT THE FIXED RADIUS IS UNTOUCHED.
 */
BOOST_AUTO_TEST_CASE( theMidplaneGaugeRefusesWhatItCannotMean )
{
	// A radius beside the midplane gauge would be accepted and not read.
	BOOST_CHECK_THROW( meq::RotatingSource( hydrogenicSpecies(), rotationProfile(), ggPrimeProfile(), 1.0,
		meq::vacuumPermeability, meq::RotatingSource::Closure::Automatic,
		meq::RotatingSource::Gauge::Midplane ), std::invalid_argument );

	// No crossing yet: it says so rather than evaluating at some radius.
	meq::RotatingSource bare( hydrogenicSpecies(), rotationProfile(), ggPrimeProfile(), 0.0,
		meq::vacuumPermeability, meq::RotatingSource::Closure::Automatic,
		meq::RotatingSource::Gauge::Midplane );
	BOOST_TEST( bare.midplaneCrossing() == nullptr );
	BOOST_CHECK_THROW( bare.f( 1.0, 0.0, 0.5 ), std::logic_error );
	BOOST_CHECK_THROW( bare.setMidplaneCrossing( nullptr ), std::invalid_argument );

	// The fixed radius has no crossing to be given, and is the default.
	meq::RotatingSource fixed = makeSource();
	BOOST_TEST( ( fixed.gauge() == meq::RotatingSource::Gauge::FixedRadius ) );
	BOOST_CHECK_THROW( fixed.setMidplaneCrossing( crossingProfile() ), std::logic_error );

	meq::NormalisedRotatingSource normalised( hydrogenicSpecies(), rotationProfile(), ggPrimeProfile(),
		referenceRadius, 1.0 );
	BOOST_TEST( !normalised.readsMidplane() );
	BOOST_CHECK_THROW( normalised.setMidplaneField( mirrorNormalised(), 0.0, 3.0 ), std::logic_error );
}

/*
 * THE NORMALISED SOURCE TABULATES IN Psi, AT THE NORMALISATION IN FORCE, from a
 * field in PHYSICAL psi -- and its normalisation derivatives stay analytic for
 * the frozen table, which is the property the table being in Psi buys.
 */
BOOST_AUTO_TEST_CASE( theNormalisedSourceTabulatesInPsiAndKeepsItsColumnsAnalytic )
{
	double const psiInner = mirrorPsi( mirrorInner );
	double const psiOuter = mirrorPsi( mirrorOuter );

	meq::NormalisedRotatingSource source( hydrogenicSpecies(), rotationProfile(), ggPrimeProfile(),
		0.0, psiInner, meq::vacuumPermeability, meq::RotatingSource::Closure::Automatic,
		meq::RotatingSource::Gauge::Midplane );
	BOOST_TEST_REQUIRE( source.readsMidplane() );
	source.setNormalisation( psiInner, psiOuter );

	meq::MidplaneField const physical = []( double radius, double &psi, double &dPsiDR )
	{
		psi = mirrorPsi( radius );
		dPsiDR = mirrorPsiPrime( radius );
		return true;
	};
	source.setMidplaneField( physical, 0.0, 3.0 );
	meq::Profile const *table = source.unnormalised().midplaneCrossing();
	BOOST_TEST_REQUIRE( table != nullptr );
	for ( double x : { 0.0, 0.25, 0.5, 0.75, 1.0 } )
		BOOST_TEST( ( *table )( x ) == mirrorCrossing( x ), boost::test_tools::tolerance( 1.0e-11 ) );

	// phi_0 vanishes at each surface's crossing, read in physical psi.
	for ( double x : { 0.1, 0.5, 0.9 } )
	{
		double const psi = psiOuter + x*( psiInner - psiOuter );
		checkClose( source.potential( mirrorCrossing( x ), psi )/keV, 0.0, 1.0e-10,
			"normalised midplane source, e phi_0 at the crossing", x );
	}

	// The border columns, against a Richardson difference over the
	// normalisation with the table held -- the freeze.
	double const z = 0.0;
	double worst = 0.0;
	for ( double radius : { 0.15, 0.22, 0.3 } )
		for ( double x : { 0.2, 0.5, 0.8 } )
		{
			double const psi = psiOuter + x*( psiInner - psiOuter );
			source.setNormalisation( psiInner, psiOuter );
			double dAxis = 0.0, dBoundary = 0.0;
			BOOST_TEST_REQUIRE( source.normalisationDerivatives( radius, z, psi, dAxis, dBoundary ) );
			auto at = [ & ]( double step, bool axis )
			{
				double const scale = psiInner - psiOuter;
				source.setNormalisation( psiInner + ( axis ? step*scale : 0.0 ), psiOuter + ( axis ? 0.0 : step*scale ) );
				double const plus = source.f( radius, z, psi );
				source.setNormalisation( psiInner - ( axis ? step*scale : 0.0 ), psiOuter - ( axis ? 0.0 : step*scale ) );
				double const minus = source.f( radius, z, psi );
				return ( plus - minus )/( 2.0*step*scale );
			};
			double const h = 1.0e-4;
			double const numericAxis = ( 4.0*at( h/2.0, true ) - at( h, true ) )/3.0;
			double const numericBoundary = ( 4.0*at( h/2.0, false ) - at( h, false ) )/3.0;
			worst = std::max( { worst, std::fabs( dAxis - numericAxis )/std::fabs( numericAxis ),
			                    std::fabs( dBoundary - numericBoundary )/std::fabs( numericBoundary ) } );
		}
	source.setNormalisation( psiInner, psiOuter );
	std::printf( "\n  MIDPLANE GAUGE, THE BORDER COLUMNS FOR THE FROZEN TABLE: worst relative %.3e\n", worst );
	BOOST_TEST( worst < 1.0e-7 );
}

/*
 * THE BORDERED GAUGE'S COLUMNS, POINTWISE: dF/dW AND dF/dW' AGAINST CENTRAL
 * DIFFERENCES OF f(), W = R_0^2/2. [M-283](MEASUREMENTS.md#m-283).
 *
 * The table is moved by a constant in W -- which moves W and not W' -- and by a
 * slope through the evaluation point -- which moves W' and not W there -- so
 * each difference measures one derivative. Both closures, the root find forced
 * at two species as the cross-check it is elsewhere, over the Mach sweep. AND
 * THE CHECK IS SHOWN TO SEE THE SLOPE TERM: dropping dF/dW' misses the
 * difference by orders of magnitude.
 */
BOOST_AUTO_TEST_CASE( theCrossingDerivativesAgreeWithACentralDifference )
{
	// R_0 for W = crossingSquared/2 + value + slope ( psi - at ).
	auto moved = []( double value, double slope, double at )
	{
		auto w = [ = ]( double psi ) { return 0.5*crossingSquared( psi ) + value + slope*( psi - at ); };
		auto wPrime = [ = ]( double psi ) { return 0.5*crossingSquaredPrime( psi ) + slope; };
		return analytic( [ = ]( double psi ) { return std::sqrt( 2.0*w( psi ) ); },
			[ = ]( double psi ) { return wPrime( psi )/std::sqrt( 2.0*w( psi ) ); },
			[ = ]( double psi )
			{
				double const r = std::sqrt( 2.0*w( psi ) );
				double const s = wPrime( psi )/r;
				return ( crossingC - s*s )/r;
			} );
	};

	std::printf( "\n  THE BORDERED GAUGE'S dF/dW AND dF/dW' AGAINST CENTRAL DIFFERENCES\n" );
	double worstControl = 0.0;
	struct Arm
	{
		bool three;
		meq::RotatingSource::Closure closure;
		char const *name;
	};
	for ( Arm const arm : { Arm{ false, meq::RotatingSource::Closure::ClosedForm, "two, closed form" },
	                        Arm{ false, meq::RotatingSource::Closure::RootFind, "two, root find" },
	                        Arm{ true, meq::RotatingSource::Closure::RootFind, "three, root find" } } )
		for ( double omegaScale : { 0.5, 1.0, 2.0 } )
		{
			auto make = [ & ]( std::shared_ptr<meq::Profile const> table )
			{
				meq::RotatingSource source( arm.three ? impuritySpecies() : hydrogenicSpecies(),
					rotationProfile( omegaScale ), ggPrimeProfile(), 0.0, meq::vacuumPermeability,
					arm.closure, meq::RotatingSource::Gauge::Midplane );
				source.setMidplaneCrossing( std::move( table ) );
				return source;
			};
			meq::RotatingSource const source = make( crossingProfile() );
			double worst = 0.0;
			for ( double radius : testRadii )
				for ( double psi : testFluxes )
				{
					double dFdW = 0.0, dFdWPrime = 0.0;
					source.crossingDerivatives( radius, psi, dFdW, dFdWPrime );
					for ( double h : { 1.0e-5, 1.0e-4 } )
					{
						double const byValue = ( make( moved( h, 0.0, psi ) ).f( radius, 0.0, psi )
							- make( moved( -h, 0.0, psi ) ).f( radius, 0.0, psi ) )/( 2.0*h );
						double const bySlope = ( make( moved( 0.0, h, psi ) ).f( radius, 0.0, psi )
							- make( moved( 0.0, -h, psi ) ).f( radius, 0.0, psi ) )/( 2.0*h );
						double const errorValue = std::fabs( dFdW - byValue )/std::max( 1.0, std::fabs( byValue ) );
						double const errorSlope = std::fabs( dFdWPrime - bySlope )/std::max( 1.0, std::fabs( bySlope ) );
						worst = std::max( { worst, errorValue, errorSlope } );
						BOOST_CHECK_MESSAGE( errorValue <= 1.0e-6 && errorSlope <= 1.0e-6,
							arm.name << ", omega x " << omegaScale << ", h = " << h << ", R = " << radius
							<< ", psi = " << psi << ": dF/dW " << dFdW << " against " << byValue
							<< ", dF/dW' " << dFdWPrime << " against " << bySlope );
						worstControl = std::max( worstControl,
							std::fabs( bySlope )/std::max( 1.0, std::fabs( bySlope ) ) );
					}
				}
			std::printf( "    %-17s omega x %.1f: worst | analytic - difference |/max( 1, |difference| ) %.3e\n",
			             arm.name, omegaScale, worst );
		}
	std::printf( "    control, dF/dW' dropped: worst relative miss %.3e\n", worstControl );
	std::fflush( stdout );
	BOOST_TEST( worstControl > 1.0e-2,
		"dropping dF/dW' misses the slope difference by only " << worstControl
		<< ", so the check above cannot see it" );

	// THE NORMALISED SOURCE: the inner one's at Psi, times the scale over the
	// span, as f() is -- and zero outside the plasma.
	double const axis = 2.0, boundary = 0.5, scale = 1.7;
	auto normalised = [ & ]( std::shared_ptr<meq::Profile const> table )
	{
		meq::NormalisedRotatingSource source( hydrogenicSpecies(), rotationProfile(), ggPrimeProfile(),
			0.0, axis, meq::vacuumPermeability, meq::RotatingSource::Closure::Automatic,
			meq::RotatingSource::Gauge::Midplane );
		source.setNormalisation( axis, boundary );
		source.setCurrentScale( scale );
		source.setPlasmaSupport( true );
		source.setMidplaneCrossing( std::move( table ) );
		return source;
	};
	meq::NormalisedRotatingSource const wrapped = normalised( crossingProfile() );
	for ( double radius : { 0.85, 1.2 } )
		for ( double x : { 0.15, 0.62 } )
		{
			double const psi = boundary + x*( axis - boundary );
			double dFdW = 0.0, dFdWPrime = 0.0;
			BOOST_TEST_REQUIRE( wrapped.crossingDerivatives( radius, 0.0, psi, dFdW, dFdWPrime ) );
			double const h = 1.0e-5;
			double const byValue = ( normalised( moved( h, 0.0, x ) ).f( radius, 0.0, psi )
				- normalised( moved( -h, 0.0, x ) ).f( radius, 0.0, psi ) )/( 2.0*h );
			double const bySlope = ( normalised( moved( 0.0, h, x ) ).f( radius, 0.0, psi )
				- normalised( moved( 0.0, -h, x ) ).f( radius, 0.0, psi ) )/( 2.0*h );
			checkRelative( dFdW, byValue, 1.0e-6, "normalised dF/dW", radius, x );
			checkRelative( dFdWPrime, bySlope, 1.0e-6, "normalised dF/dW'", radius, x );
		}
	double outW = 1.0, outWPrime = 1.0;
	BOOST_TEST( wrapped.crossingDerivatives( 1.0, 0.0, boundary - 0.1, outW, outWPrime ) );
	BOOST_TEST( outW == 0.0 );
	BOOST_TEST( outWPrime == 0.0 );
}

/*
 * crossingThroughKnots() IS THE SPLINE OF W READ BACK AS R_0: the three
 * combinations the half-delta reads -- R_0^2/2, R_0 R_0' and
 * R_0'^2 + R_0 R_0'' -- are W, W' and W'' to round-off, so the source sees the
 * C^2 interpolant of W and nothing of the square root.
 */
BOOST_AUTO_TEST_CASE( theCrossingThroughKnotsIsTheSplineOfItsHalfSquare )
{
	auto const basis = std::make_shared<meq::CardinalSpline const>( 0.0, 1.0, std::size_t( 12 ) );
	std::vector<double> radii( basis->size() ), half( basis->size() );
	for ( std::size_t k = 0; k < radii.size(); ++k )
	{
		radii[ k ] = crossing( basis->knot( k ) );
		half[ k ] = 0.5*radii[ k ]*radii[ k ];
	}
	std::shared_ptr<meq::Profile const> const table = meq::crossingThroughKnots( basis, radii );
	meq::CardinalSplineProfile const w( basis, half );
	for ( double x = 0.0; x <= 1.0; x += 0.0371 )
	{
		double const r = ( *table )( x ), rp = table->prime( x ), rpp = table->doublePrime( x );
		BOOST_TEST( std::fabs( 0.5*r*r - w( x ) ) < 1.0e-14 );
		BOOST_TEST( std::fabs( r*rp - w.prime( x ) ) < 1.0e-13 );
		BOOST_TEST( std::fabs( rp*rp + r*rpp - w.doublePrime( x ) ) < 1.0e-12 );
	}
	// W is quadratic in psi here, so the not-a-knot spline is exact for it.
	for ( double x : { 0.05, 0.5, 0.95 } )
		BOOST_TEST( std::fabs( ( *table )( x ) - crossing( x ) ) < 1.0e-13 );

	BOOST_CHECK_THROW( meq::crossingThroughKnots( nullptr, radii ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::crossingThroughKnots( basis, std::vector<double>( 5, 1.0 ) ),
	                   std::invalid_argument );
	std::vector<double> bad = radii;
	bad[ 3 ] = 0.0;
	BOOST_CHECK_THROW( meq::crossingThroughKnots( basis, bad ), std::invalid_argument );
	bad[ 3 ] = std::numeric_limits<double>::quiet_NaN();
	BOOST_CHECK_THROW( meq::crossingThroughKnots( basis, bad ), std::invalid_argument );
}

/*
 * AND THE BORDERED GAUGE'S TWO ENTRY POINTS REFUSE WHERE THEY MEAN NOTHING: a
 * fixed-radius source has no crossing to be handed or differentiated, and a
 * source that reads no midplane at all -- the static MHD one -- refuses the
 * table and answers false for the derivatives, which the solver turns into a
 * refusal of its own.
 */
BOOST_AUTO_TEST_CASE( theCrossingEntryPointsRefuseWhereTheyMeanNothing )
{
	meq::RotatingSource const fixed = makeSource();
	double dFdW = 0.0, dFdWPrime = 0.0;
	BOOST_CHECK_THROW( fixed.crossingDerivatives( 1.0, 0.5, dFdW, dFdWPrime ), std::logic_error );

	meq::NormalisedRotatingSource normalisedFixed( hydrogenicSpecies(), rotationProfile(), ggPrimeProfile(),
		referenceRadius, 1.0 );
	BOOST_CHECK_THROW( normalisedFixed.setMidplaneCrossing( crossingProfile() ), std::logic_error );
	BOOST_CHECK_THROW( normalisedFixed.crossingDerivatives( 1.0, 0.0, 0.5, dFdW, dFdWPrime ),
	                   std::logic_error );

	meq::NormalisedMHDSource mhd( std::make_shared<meq::ConstantProfile const>( 1.0 ),
		std::make_shared<meq::ConstantProfile const>( 0.0 ), 1.0 );
	BOOST_TEST( !mhd.readsMidplane() );
	BOOST_CHECK_THROW( mhd.setMidplaneCrossing( crossingProfile() ), std::logic_error );
	BOOST_TEST( !mhd.crossingDerivatives( 1.0, 0.0, 0.5, dFdW, dFdWPrime ) );
}

/// A MIRROR'S BAND TABLES, the whole plasma psi_N in [ 0, 1 ] (meq::
/// bandTable(), MIRROR-BAND-PLAN.md MB-0): three species' bell-shaped
/// densities and temperatures, positive at both labels, and omega, as
/// Hermite tables in psi_N. F, dF/dpsi and the midplane columns at both
/// labels and between are finite, F at a label is the plasma's (nonzero: F
/// jumps there), and no band table is read off the band.
BOOST_AUTO_TEST_CASE( theBandTablesAreReadOnTheBandAlone )
{
	auto table = [ & ]( std::string const &slot, std::function<double( double )> f,
	                    std::function<double( double )> df )
	{
		meq::BandProfile b;
		for ( int i = 0; i <= 64; ++i )
		{
			double const x = i/64.0;
			b.x.push_back( x );
			b.value.push_back( f( x ) );
			b.derivative.push_back( df( x ) );
		}
		return meq::profileFromTable( meq::bandTable( b, slot ) );
	};
	// Bell shapes in psi_N, each species its own width.
	auto bell = [ & ]( double peak, double width )
	{
		return std::make_pair( std::function<double( double )>( [ = ]( double x )
		                       { return peak*std::exp( -( x - 0.5 )*( x - 0.5 )/width ); } ),
		                       std::function<double( double )>( [ = ]( double x )
		                       { return -2.0*( x - 0.5 )/width*peak*std::exp( -( x - 0.5 )*( x - 0.5 )/width ); } ) );
	};
	auto nD = bell( 4.0e19, 0.08 ), nC = bell( 2.0e18, 0.06 ), tI = bell( 5.0*keV, 0.1 ), tE = bell( 3.0*keV, 0.12 );
	meq::BandSplineProfile::resetOutsideReads();
	std::vector<meq::Species> species( 3 );
	species[ 0 ].mass = deuteronMass;
	species[ 0 ].charge = 1.0;
	species[ 0 ].temperature = table( "species.D.Temperature", tI.first, tI.second );
	species[ 0 ].density = table( "species.D.Density", nD.first, nD.second );
	species[ 1 ].mass = 6.0*deuteronMass;
	species[ 1 ].charge = 6.0;
	species[ 1 ].temperature = table( "species.C.Temperature", tI.first, tI.second );
	species[ 1 ].density = table( "species.C.Density", nC.first, nC.second );
	species[ 2 ].mass = electronMass;
	species[ 2 ].charge = -1.0;
	species[ 2 ].temperature = table( "species.e.Temperature", tE.first, tE.second );
	species[ 2 ].density = meq::neutralisingDensity( species, 2 );
	meq::RotatingSource const source = midplaneSource( species, 1.0, crossingProfile() );
	for ( double psi : { 0.0, 0.25, 0.5, 1.0 } )
		for ( double radius : testRadii )
		{
			double dFdW = 0.0, dFdWPrime = 0.0;
			source.crossingDerivatives( radius, psi, dFdW, dFdWPrime );
			double const f = source.f( radius, 0.0, psi ), d = source.dFdPsi( radius, 0.0, psi );
			BOOST_TEST( ( std::isfinite( f ) && std::isfinite( d ) && std::isfinite( dFdW )
			              && std::isfinite( dFdWPrime ) ),
				"Psi = " << psi << ", R = " << radius << ": F " << f << ", dF/dpsi " << d << ", dF/dW " << dFdW
				<< ", dF/dW' " << dFdWPrime );
			BOOST_TEST( f != ( *ggPrimeProfile() )( psi ), "the plasma's F at Psi = " << psi );
		}
	BOOST_TEST( meq::BandSplineProfile::outsideReads() == 0u,
	            meq::BandSplineProfile::outsideReads() << " reads off the band, reaching "
	                << meq::BandSplineProfile::outsideReach() );
}

/// THE MIDPLANE GAUGE'S COLUMNS WHERE EVERY DENSITY VANISHES AT ONCE: dF/dW
/// and dF/dW' at psi = 0 for three species whose densities are c_s psi^q,
/// the root find's limit as rootFindState() takes it, finite and the limits
/// of their values beside it, at q = 1, 2 and 3.
BOOST_AUTO_TEST_CASE( theColumnsTakeTheirLimitWhereEveryDensityVanishes )
{
	for ( int q : { 1, 2, 3 } )
	{
		auto power = [ q ]( double c, double a )
		{
			return analytic(
				[ = ]( double psi ) { return c*std::pow( psi, q )*( 1.0 + a*psi ); },
				[ = ]( double psi ) { return c*( q*std::pow( psi, q - 1 )*( 1.0 + a*psi ) + a*std::pow( psi, q ) ); },
				[ = ]( double psi )
				{
					return c*( q*( q - 1.0 )*( q >= 2 ? std::pow( psi, q - 2 ) : 0.0 )*( 1.0 + a*psi )
					           + 2.0*q*a*std::pow( psi, q - 1 ) );
				} );
		};
		std::vector<meq::Species> species( 3 );
		species[ 0 ].mass = deuteronMass;
		species[ 0 ].charge = 1.0;
		species[ 0 ].temperature = ionTemperatureProfile();
		species[ 0 ].density = power( 4.0e19, 0.7 );
		species[ 1 ].mass = 6.0*deuteronMass;
		species[ 1 ].charge = 6.0;
		species[ 1 ].temperature = analytic( carbonTemperature, carbonTemperaturePrime, carbonTemperatureDoublePrime );
		species[ 1 ].density = power( 2.0e18, -0.4 );
		species[ 2 ].mass = electronMass;
		species[ 2 ].charge = -1.0;
		species[ 2 ].temperature = electronTemperatureProfile();
		species[ 2 ].density = meq::neutralisingDensity( species, 2 );
		meq::RotatingSource const source = midplaneSource( species, 1.0, crossingProfile() );
		for ( double radius : testRadii )
		{
			double w0 = 0.0, wp0 = 0.0, wh = 0.0, wph = 0.0, wIn = 0.0, wpIn = 0.0;
			double const h = 1.0e-6;
			source.crossingDerivatives( radius, 0.0, w0, wp0 );
			source.crossingDerivatives( radius, h, wh, wph );
			source.crossingDerivatives( radius, 0.05, wIn, wpIn );
			BOOST_TEST_REQUIRE( ( std::isfinite( w0 ) && std::isfinite( wp0 )
			                      && std::isfinite( source.f( radius, 0.0, 0.0 ) )
			                      && std::isfinite( source.dFdPsi( radius, 0.0, 0.0 ) ) ),
				"q = " << q << ", R = " << radius << ": dF/dW " << w0 << ", dF/dW' " << wp0 );
			double const scale = std::fabs( wIn ) + std::fabs( wpIn );
			BOOST_TEST( std::fabs( w0 - wh ) + std::fabs( wp0 - wph ) <= 1.0e-4*scale,
				"q = " << q << ", R = " << radius << ": ( " << w0 << ", " << wp0 << " ) at 0 against ( "
				<< wh << ", " << wph << " ) at " << h );
		}
	}
}

BOOST_AUTO_TEST_SUITE_END()

/*
 * THE FIXED-CURVE GAUGE, meq::RotatingSource::Gauge::FixedCurve: phi_0 pinned on
 * a curve R_g( Psi ) given once and never replaced -- the vacuum's crossing, in
 * the solver. [M-281](MEASUREMENTS.md#m-281).
 */
namespace
{
	/// Densities that vanish with their slope at both labels, so F does too
	/// whatever omega is: n = 16 n_peak Psi^2 ( 1 - Psi )^2.
	std::shared_ptr<meq::Profile const> vanishingDensity( double peak )
	{
		return analytic(
			[ peak ]( double x ) { return 16.0*peak*x*x*( 1.0 - x )*( 1.0 - x ); },
			[ peak ]( double x ) { return 32.0*peak*x*( 1.0 - x )*( 1.0 - 2.0*x ); },
			[ peak ]( double x ) { return 32.0*peak*( ( 1.0 - 2.0*x )*( 1.0 - 2.0*x ) - 2.0*x*( 1.0 - x ) ); } );
	}

	/// Densities FLAT at both labels and not vanishing there: n' = 0 at
	/// Psi = 0 and 1, n = n_peak there and 1.5 n_peak between.
	std::shared_ptr<meq::Profile const> flatDensity( double peak )
	{
		return analytic(
			[ peak ]( double x ) { return peak*( 1.0 + 0.5*x*x*( 3.0 - 2.0*x ) ); },
			[ peak ]( double x ) { return peak*3.0*x*( 1.0 - x ); },
			[ peak ]( double x ) { return peak*3.0*( 1.0 - 2.0*x ); } );
	}

	/// Two species at constant temperatures on @a ionDensity.
	std::vector<meq::Species> labelledPair( std::shared_ptr<meq::Profile const> ionDensity )
	{
		std::vector<meq::Species> species( 2 );
		species[ 0 ].mass = deuteronMass;
		species[ 0 ].charge = 1.0;
		species[ 0 ].temperature = std::make_shared<meq::ConstantProfile const>( 1.8*keV );
		species[ 0 ].density = std::move( ionDensity );
		species[ 1 ].mass = electronMass;
		species[ 1 ].charge = -1.0;
		species[ 1 ].temperature = std::make_shared<meq::ConstantProfile const>( 1.3*keV );
		species[ 1 ].density = meq::neutralisingDensity( species, 1 );
		return species;
	}

	/// The closed-form mirror's midplane in PHYSICAL psi.
	meq::MidplaneField mirrorPhysical()
	{
		return []( double radius, double &psi, double &dPsiDR )
		{
			psi = mirrorPsi( radius );
			dPsiDR = mirrorPsiPrime( radius );
			return true;
		};
	}

	/// A normalised fixed-curve source, g g' = 0 as on a mirror, at a STARTING
	/// normalisation that is not the vacuum's -- what the solve may start from.
	meq::NormalisedRotatingSource fixedCurveSource( std::vector<meq::Species> species,
	                                                std::shared_ptr<meq::Profile const> omega )
	{
		double const psiInner = mirrorPsi( mirrorInner );
		double const psiOuter = mirrorPsi( mirrorOuter );
		meq::NormalisedRotatingSource source( std::move( species ), std::move( omega ),
			std::make_shared<meq::ConstantProfile const>( 0.0 ), 0.0, 1.3*psiInner,
			meq::vacuumPermeability, meq::RotatingSource::Closure::Automatic,
			meq::RotatingSource::Gauge::FixedCurve );
		source.setNormalisation( 1.3*psiInner, 0.7*psiOuter );
		return source;
	}
}

BOOST_AUTO_TEST_SUITE( fixed_curve_gauge )

/*
 * ON THE SAME TABLE THE FIXED CURVE IS THE MIDPLANE GAUGE'S ALGEBRA, VALUE FOR
 * VALUE -- so theMidplaneJacobianAgreesWithACentralDifference covers its
 * derivatives -- and what differs is who may replace the table: nobody.
 */
BOOST_AUTO_TEST_CASE( theFixedCurveIsTheMidplaneAlgebraOnATableNobodyReplaces )
{
	for ( bool three : { false, true } )
	{
		std::vector<meq::Species> const species = three ? impuritySpecies() : hydrogenicSpecies();
		meq::RotatingSource const midplane = midplaneSource( species, 1.0, crossingProfile() );
		meq::RotatingSource curve( species, rotationProfile(), ggPrimeProfile(), 0.0,
			meq::vacuumPermeability, meq::RotatingSource::Closure::Automatic,
			meq::RotatingSource::Gauge::FixedCurve );
		BOOST_CHECK_THROW( curve.f( 1.0, 0.0, 0.5 ), std::logic_error );
		curve.setMidplaneCrossing( crossingProfile() );
		for ( double radius : testRadii )
			for ( double psi : testFluxes )
			{
				BOOST_TEST( curve.f( radius, 0.0, psi ) == midplane.f( radius, 0.0, psi ) );
				BOOST_TEST( curve.dFdPsi( radius, 0.0, psi ) == midplane.dFdPsi( radius, 0.0, psi ) );
			}
		for ( double psi : testFluxes )
			checkClose( curve.potential( crossing( psi ), psi )/keV, 0.0, 1.0e-12,
				"e phi_0 on the fixed curve", psi );
	}

	// A radius beside a curve would be accepted and not read.
	BOOST_CHECK_THROW( meq::RotatingSource( hydrogenicSpecies(), rotationProfile(), ggPrimeProfile(), 1.0,
		meq::vacuumPermeability, meq::RotatingSource::Closure::Automatic,
		meq::RotatingSource::Gauge::FixedCurve ), std::invalid_argument );
	// The fixed radius reads F pointwise: the curve gives the radii alone,
	// so its peak is sourceAlong()'s on the same samples.
	{
		meq::RotatingSource::LabelCheck const fixed = makeSource().labelCheck( crossingProfile() );
		BOOST_TEST( fixed.peak == makeSource().sourceAlong( crossingProfile(), {}, 256 ).peak );
		BOOST_TEST( fixed.worst == std::max( fixed.worstAt[ 0 ], fixed.worstAt[ 1 ] ) );
	}
}

/*
 * THE VACUUM'S CURVE IS TABULATED AGAINST THE VACUUM'S LABELS, NOT THE
 * NORMALISATION THE SOLVE STARTS FROM, AND IS NEVER REPLACED. And with the curve
 * fixed, the border columns -- where moving psi_ax or psi_bnd moves Psi and so
 * R_g( Psi ) -- are EXACT, against Richardson differences over the labels at
 * two normalisations, with nothing frozen; so is dF/dpsi in physical psi.
 */
BOOST_AUTO_TEST_CASE( theVacuumCurveIsTheVacuumsAndItsColumnsAreExact )
{
	double const psiInner = mirrorPsi( mirrorInner );
	double const psiOuter = mirrorPsi( mirrorOuter );
	meq::NormalisedRotatingSource source = fixedCurveSource( labelledPair( vanishingDensity( 1.0e19 ) ),
	                                                         rotationProfile( 2.0 ) );
	BOOST_TEST( source.readsVacuumMidplane() );
	BOOST_TEST( !source.readsMidplane() );
	BOOST_CHECK_THROW( source.setMidplaneField( mirrorPhysical(), 0.0, 3.0 ), std::logic_error );

	source.setVacuumMidplaneField( mirrorPhysical(), 0.0, 3.0, psiInner, psiOuter, false );
	BOOST_TEST( !source.readsVacuumMidplane() );
	meq::Profile const *table = source.unnormalised().midplaneCrossing();
	BOOST_TEST_REQUIRE( table != nullptr );
	for ( double x : { 0.0, 0.25, 0.5, 0.75, 1.0 } )
		BOOST_TEST( ( *table )( x ) == mirrorCrossing( x ), boost::test_tools::tolerance( 1.0e-11 ) );
	BOOST_TEST( ( *table )( 1.0 ) == mirrorInner, boost::test_tools::tolerance( 1.0e-14 ) );
	BOOST_TEST( ( *table )( 0.0 ) == mirrorOuter, boost::test_tools::tolerance( 1.0e-14 ) );
	BOOST_CHECK_THROW( source.setVacuumMidplaneField( mirrorPhysical(), 0.0, 3.0, psiInner, psiOuter, true ),
	                   std::logic_error );
	BOOST_TEST( table == source.unnormalised().midplaneCrossing() );

	double const z = 0.0;
	double worstColumn = 0.0, worstField = 0.0;
	for ( double scale : { 1.0, 1.1 } )
	{
		double const axis = scale*psiInner;
		double const boundary = psiOuter/scale;
		double const span = axis - boundary;
		for ( double radius : { 0.15, 0.22, 0.3 } )
			for ( double x : { 0.2, 0.5, 0.8 } )
			{
				double const psi = boundary + x*span;
				source.setNormalisation( axis, boundary );
				double dAxis = 0.0, dBoundary = 0.0;
				BOOST_TEST_REQUIRE( source.normalisationDerivatives( radius, z, psi, dAxis, dBoundary ) );
				double const dField = source.dFdPsi( radius, z, psi );
				auto labels = [ & ]( double step, bool onAxis )
				{
					source.setNormalisation( axis + ( onAxis ? step*span : 0.0 ), boundary + ( onAxis ? 0.0 : step*span ) );
					double const plus = source.f( radius, z, psi );
					source.setNormalisation( axis - ( onAxis ? step*span : 0.0 ), boundary - ( onAxis ? 0.0 : step*span ) );
					double const minus = source.f( radius, z, psi );
					source.setNormalisation( axis, boundary );
					return ( plus - minus )/( 2.0*step*span );
				};
				auto field = [ & ]( double step )
				{
					return ( source.f( radius, z, psi + step*span ) - source.f( radius, z, psi - step*span ) )/( 2.0*step*span );
				};
				double const h = 1.0e-4;
				double const numericAxis = ( 4.0*labels( h/2.0, true ) - labels( h, true ) )/3.0;
				double const numericBoundary = ( 4.0*labels( h/2.0, false ) - labels( h, false ) )/3.0;
				double const numericField = ( 4.0*field( h/2.0 ) - field( h ) )/3.0;
				worstColumn = std::max( { worstColumn, std::fabs( dAxis - numericAxis )/std::fabs( numericAxis ),
				                          std::fabs( dBoundary - numericBoundary )/std::fabs( numericBoundary ) } );
				worstField = std::max( worstField, std::fabs( dField - numericField )/std::fabs( numericField ) );
			}
	}
	std::printf( "\n  FIXED CURVE, THE BORDER COLUMNS AND dF/dpsi WITH NOTHING FROZEN: worst relative %.3e and %.3e\n",
	             worstColumn, worstField );
	BOOST_TEST( worstColumn < 1.0e-7 );
	BOOST_TEST( worstField < 1.0e-7 );
}

/*
 * F AT A LABEL ON THE VACUUM'S CURVE, REFUSED ONLY WHERE THE SOLVE WOULD MISS
 * ITS EDGE TERM. On the vacuum's curve a density FLAT at a label still carries
 * -n m omega^2 R_g R_g'/T in dn/dpsi where omega does not vanish, so F stands
 * at the label. With the cut rule off (labelEdgeTerms false) the flat set is
 * refused at rotation, naming the cut rule, and accepted without rotation --
 * which is exactly the claim -- and refused WITHOUT the curve going in. On the
 * exact cut rule, which integrates the jump and carries its edge term (CE-8),
 * the same set is accepted and the curve goes in. Densities vanishing with
 * their slope pass at any rotation either way.
 */
BOOST_AUTO_TEST_CASE( aDensityFlatAtALabelIsRefusedOnTheVacuumCurveOnlyOffTheCutRule )
{
	double const psiInner = mirrorPsi( mirrorInner );
	double const psiOuter = mirrorPsi( mirrorOuter );
	auto rotationConstant = std::make_shared<meq::ConstantProfile const>( sonicOmega );

	meq::NormalisedRotatingSource flat = fixedCurveSource( labelledPair( flatDensity( 1.0e19 ) ), rotationConstant );
	std::string const refused = refusal( [ & ]
		{ flat.setVacuumMidplaneField( mirrorPhysical(), 0.0, 3.0, psiInner, psiOuter, false ); } );
	std::printf( "\n  A DENSITY FLAT AT A LABEL, ROTATING, OFF THE CUT RULE: %s\n", refused.c_str() );
	BOOST_TEST( refused.find( "label" ) != std::string::npos, refused );
	BOOST_TEST( refused.find( "CutRule" ) != std::string::npos, refused );
	BOOST_TEST( flat.readsVacuumMidplane(), "a refused curve must not be installed" );

	meq::NormalisedRotatingSource onTheCutRule = fixedCurveSource( labelledPair( flatDensity( 1.0e19 ) ),
	                                                               rotationConstant );
	BOOST_TEST( refusal( [ & ] { onTheCutRule.setVacuumMidplaneField( mirrorPhysical(), 0.0, 3.0, psiInner, psiOuter,
	                                                                  true ); } ).empty() );
	BOOST_TEST( !onTheCutRule.readsVacuumMidplane(), "on the cut rule the curve goes in" );

	meq::NormalisedRotatingSource still = fixedCurveSource( labelledPair( flatDensity( 1.0e19 ) ), nullptr );
	BOOST_TEST( refusal( [ & ] { still.setVacuumMidplaneField( mirrorPhysical(), 0.0, 3.0, psiInner, psiOuter,
	                                                           false ); } ).empty() );

	for ( bool cut : { false, true } )
	{
		meq::NormalisedRotatingSource vanishing = fixedCurveSource( labelledPair( vanishingDensity( 1.0e19 ) ),
		                                                            rotationProfile( 2.0 ) );
		BOOST_TEST( refusal( [ & ] { vanishing.setVacuumMidplaneField( mirrorPhysical(), 0.0, 3.0, psiInner, psiOuter,
		                                                               cut ); } ).empty() );
	}

	// What the check measured, on the curve the solver would have installed.
	meq::NormalisedRotatingSource probe = fixedCurveSource( labelledPair( flatDensity( 1.0e19 ) ), rotationConstant );
	meq::RotatingSource::LabelCheck const c = probe.unnormalised().labelCheck(
		meq::tabulateMidplaneCrossing( mirrorNormalised(), 0.0, 3.0, 0.0, 1.0 ) );
	std::printf( "    flat and rotating: F at the label %.3e of the peak, at Psi = %g, R = %.4f\n",
	             c.relative, c.label, c.radius );
	BOOST_TEST( c.relative > 1.0e3*meq::labelTolerance );
	BOOST_TEST( c.radius <= ( c.label == 1.0 ? mirrorInner : mirrorOuter )*( 1.0 + 1.0e-12 ),
		"a label must be swept only over the radii its surface reaches" );
}

/*
 * dn_s/dR AND dn_s/dpsi AGAINST CENTRAL DIFFERENCES, both closures and the two
 * gauges with a radius dependence of their own: the partials densityOnCurve()
 * builds a table's slopes from.
 */
BOOST_AUTO_TEST_CASE( theDensityDerivativesAgreeWithCentralDifferences )
{
	std::vector<meq::RotatingSource> sources;
	sources.push_back( makeSource() );
	sources.push_back( makeImpuritySource() );
	sources.push_back( midplaneSource( hydrogenicSpecies(), 1.0, crossingProfile() ) );
	sources.push_back( midplaneSource( impuritySpecies(), 1.0, crossingProfile() ) );
	double worst = 0.0;
	for ( meq::RotatingSource const &source : sources )
		for ( std::size_t s = 0; s < source.species().size(); ++s )
			for ( double radius : testRadii )
				for ( double psi : { 0.15, 0.4, 0.62, 0.85 } )
				{
					double value = 0.0, dRadius = 0.0, dPsi = 0.0;
					source.densityDerivatives( s, radius, psi, value, dRadius, dPsi );
					checkRelative( value, source.density( s, radius, psi ), 1.0e-14, "n_s", radius, psi );
					double const h = 1.0e-5;
					double const byR = ( source.density( s, radius + h, psi ) - source.density( s, radius - h, psi ) )/( 2.0*h );
					double const byPsi = ( source.density( s, radius, psi + h ) - source.density( s, radius, psi - h ) )/( 2.0*h );
					checkRelative( dRadius, byR, 1.0e-7, "dn_s/dR against a central difference", radius, psi, value );
					checkRelative( dPsi, byPsi, 1.0e-7, "dn_s/dpsi against a central difference", radius, psi, value );
					worst = std::max( { worst, std::fabs( dRadius - byR )/std::max( std::fabs( byR ), value ),
					                    std::fabs( dPsi - byPsi )/std::max( std::fabs( byPsi ), value ) } );
				}
	std::printf( "\n  dn_s/dR AND dn_s/dpsi AGAINST CENTRAL DIFFERENCES: worst relative %.3e\n", worst );
}

/*
 * A DENSITY RELABELLED ONTO ITS OWN GAUGE'S CURVE IS ITS TABLE: the exponent is
 * zero along the curve, so the value at each knot is n_s0 and the slope -- the
 * chain rule dn/dpsi + ( dn/dR ) R_c' -- is n_s0', the two partials cancelling
 * against each other to what their own accuracy allows. And the fixed-radius
 * plasma relabelled onto the same curve is the closed-form transfer.
 */
BOOST_AUTO_TEST_CASE( aDensityRelabelledOntoItsOwnCurveIsItsTable )
{
	std::vector<meq::Knot> knots;
	for ( int i = 0; i <= 64; ++i )
	{
		double const x = i/64.0;
		knots.push_back( meq::Knot{ x, crossing( x ), crossingPrime( x ) } );
	}
	meq::SplineProfile const curve( knots );

	double worstValue = 0.0, worstSlope = 0.0;
	for ( bool three : { false, true } )
	{
		std::vector<meq::Species> const species = three ? impuritySpecies() : hydrogenicSpecies();
		meq::RotatingSource const source = midplaneSource( species, 1.0, crossingProfile() );
		for ( std::size_t s = 0; s < species.size(); ++s )
		{
			std::shared_ptr<meq::SplineProfile const> const table = meq::densityOnCurve( source, s, curve );
			BOOST_TEST_REQUIRE( table->knots().size() == knots.size() );
			for ( meq::Knot const &k : table->knots() )
			{
				double const n = ( *species[ s ].density )( k.psi );
				double const nPrime = species[ s ].density->prime( k.psi );
				worstValue = std::max( worstValue, std::fabs( k.value - n )/n );
				worstSlope = std::max( worstSlope, std::fabs( k.derivative - nPrime )/std::max( std::fabs( nPrime ), n ) );
			}
		}
	}

	// The fixed-radius plasma at constant T and omega, onto the curve: the
	// transfer exp( C ( R_0^2 - R_ref^2 )/2 ) of theTwoGaugesDescribeOnePlasma.
	double const tIon = 1.8*keV, tElectron = 1.3*keV, omega = 1.3*sonicOmega;
	double const c = omega*omega*( electronMass + deuteronMass )/( tElectron + tIon );
	std::vector<meq::Species> pair = labelledPair( ionDensityProfile() );
	meq::RotatingSource const fixed( pair, std::make_shared<meq::ConstantProfile const>( omega ),
	                                 ggPrimeProfile(), referenceRadius );
	std::shared_ptr<meq::SplineProfile const> const transferred = meq::densityOnCurve( fixed, 0, curve );
	double worstTransfer = 0.0;
	for ( meq::Knot const &k : transferred->knots() )
	{
		double const factor = std::exp( c*( crossingSquared( k.psi ) - referenceRadius*referenceRadius )/2.0 );
		double const g = c*crossingSquaredPrime( k.psi )/2.0;
		worstTransfer = std::max( { worstTransfer,
			std::fabs( k.value - ionDensity( k.psi )*factor )/( ionDensity( k.psi )*factor ),
			std::fabs( k.derivative - ( ionDensityPrime( k.psi ) + ionDensity( k.psi )*g )*factor )
				/( ionDensity( k.psi )*factor ) } );
	}
	std::printf( "\n  RELABELLED ONTO ITS OWN CURVE: value %.3e, slope %.3e relative; the fixed radius onto "
	             "it against the closed-form transfer %.3e\n", worstValue, worstSlope, worstTransfer );
	BOOST_TEST( worstValue < 1.0e-13 );
	BOOST_TEST( worstSlope < 1.0e-12 );
	BOOST_TEST( worstTransfer < 1.0e-13 );
}

BOOST_AUTO_TEST_SUITE_END()

/*
 * THE ROOT FIND ENDS WHEN ITS BRACKET DOES. Far from a plasma's crossings at
 * high Mach the potential that balances (97) is so large against T that one
 * ulp of it moves Sum_s Z_s n_s by more than the relative tolerance the
 * residual test asks for, so the residual can never pass and the bracket
 * collapses onto two adjacent doubles first. MEASURED on
 * examples/mirror-three-species.toml, whose output pass evaluates the
 * densities at every grid node and threw at the first node far enough out.
 * The root is then known to the last bit, which is the answer.
 */
BOOST_AUTO_TEST_CASE( theRootFindEndsWhenItsBracketDoes )
{
	meq::RotatingSource const source = makeImpuritySource( 12.0 );
	int balanced = 0;
	for ( double radius : { 0.6, 1.4, 2.0, 2.6 } )
		for ( double psi : testFluxes )
		{
			double phi = 0.0;
			BOOST_CHECK_NO_THROW( phi = source.potential( radius, psi ) );
			BOOST_TEST( std::isfinite( phi ), "R = " << radius << ", psi = " << psi );
			// Where the densities themselves still fit a double, they balance.
			// Out at R = 2 at this Mach they do not -- exp( A_s ) passes
			// exp( 709.8 ) -- and only the potential is asked for.
			double sum = 0.0, scale = 0.0;
			for ( std::size_t s = 0; s < 3; ++s )
			{
				double const n = source.density( s, radius, psi );
				sum += source.species()[ s ].charge*n;
				scale += std::fabs( source.species()[ s ].charge*n );
			}
			if ( std::isfinite( scale ) )
			{
				++balanced;
				BOOST_TEST( std::fabs( sum ) <= 1.0e-10*scale,
					"quasineutrality at R = " << radius << ", psi = " << psi << ": " << sum/scale );
			}
		}
	BOOST_TEST( balanced >= 6 );
}

/*
 * F'S SLOPES IN R AND z AT FIXED psi ARE EXACT (RotatingSource::fSlopes(),
 * NormalisedSource::fInsidePlasmaSlopes()): what the cut rule's own
 * derivative reads at its moving points, where an error returns amplified
 * about 4e6 times (MEASUREMENTS.md M-574). Against a ladder of fourth-order
 * differences (tests/unit/SlopeLadder.hpp), whose spread is the bound: two
 * species on the closed form and three on the root find, each at a fixed
 * radius and on a midplane crossing, and the normalised wrapper in physical
 * psi with a current scale. F has no z, and dF/dz is zero exactly.
 */
BOOST_AUTO_TEST_CASE( theSlopesInRadiusAndZAreFsDerivatives )
{
	struct Case
	{
		char const *name;
		meq::RotatingSource source;
	};
	std::vector<Case> cases;
	cases.push_back( { "two species, fixed radius", makeSource() } );
	cases.push_back( { "three species, fixed radius", makeImpuritySource() } );
	cases.push_back( { "two species, midplane", midplaneSource( hydrogenicSpecies(), 1.0, crossingProfile() ) } );
	cases.push_back( { "three species, midplane", midplaneSource( impuritySpecies(), 2.0, crossingProfile() ) } );
	std::printf( "\n  F'S SLOPES IN R AGAINST A LADDER OF FOURTH-ORDER DIFFERENCES\n" );
	for ( Case const &c : cases )
	{
		double worst = 0.0, widest = 0.0;
		for ( double radius : testRadii )
			for ( double psi : testFluxes )
			{
				double dR = 0.0, dZ = 0.0;
				c.source.fSlopes( radius, 0.0, psi, dR, dZ );
				meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( dR,
					[ & ]( double d ) { return c.source.f( radius + d, 0.0, psi ); }, radius );
				meq::tests::SlopeMiss const z = meq::tests::slopeAgainstLadder( dZ,
					[ & ]( double d ) { return c.source.f( radius, d, psi ); }, radius );
				double const scale = std::max( std::fabs( dR ), std::fabs( c.source.f( radius, 0.0, psi ) )/radius );
				worst = std::max( worst, r.miss/scale );
				widest = std::max( widest, r.spread/scale );
				BOOST_CHECK_MESSAGE( r.miss <= r.spread, c.name << ": dF/dR at R = " << radius << ", psi = " << psi
				                     << " is " << dR << ", " << r.miss << " from the ladder against its spread "
				                     << r.spread );
				BOOST_TEST( dZ == 0.0 );
				BOOST_TEST( z.miss <= z.spread );
			}
		std::printf( "    %-28s worst miss %.3e, widest spread %.3e, of max( |dF/dR|, |F|/R )\n", c.name, worst,
		             widest );
	}

	// The normalised wrapper, in physical psi, scaled.
	for ( double psiAxis : { 0.35, -0.8 } )
	{
		meq::NormalisedRotatingSource source( hydrogenicSpecies(), rotationProfile(), ggPrimeProfile(),
		                                      referenceRadius, psiAxis );
		source.setCurrentScale( 1.7 );
		for ( double radius : testRadii )
			for ( double psiN : testFluxes )
			{
				double const psi = psiN*psiAxis;
				double dR = 0.0, dZ = 0.0;
				source.fInsidePlasmaSlopes( radius, 0.0, psi, dR, dZ );
				meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( dR,
					[ & ]( double d ) { return source.fInsidePlasma( radius + d, 0.0, psi ); }, radius );
				BOOST_CHECK_MESSAGE( r.miss <= r.spread, "the normalised source at psi_ax = " << psiAxis << ": dF/dR at R = "
				                     << radius << ", psi = " << psi << " is " << dR << ", " << r.miss
				                     << " from the ladder against its spread " << r.spread );
				BOOST_TEST( dZ == 0.0 );
			}
	}
	std::fflush( stdout );
}

/*
 * dF/d( TABLE ENTRY ), MANTA-EQUILIBRIUM-PLAN.md section 4.2, POINTWISE.
 *
 * profileDerivatives() is a forward-mode pass through the same closure code
 * f() runs, so the thing to rule out is that the dual instantiation and the
 * double one have parted -- a seed on the wrong slot, a tangent dropped where
 * a branch reads the value, the root's implicit tangent with the wrong sign.
 * Each is checked against a central difference of f() itself: per profile,
 * by adding a + b( x - x0 ) to one profile and nothing else, which moves its
 * value at x0 by a and its slope by b; and per table entry, by rebuilding the
 * source on a table with that one entry moved -- which is the quantity the
 * solver assembles, the neutralising density following its parts.
 */
namespace
{
	/// @a base plus a + b( x - x0 ).
	class ShiftedProfile : public meq::Profile
	{
		public:
			ShiftedProfile( std::shared_ptr<meq::Profile const> baseIn, double aIn, double bIn, double x0In )
				: base( std::move( baseIn ) ), a( aIn ), b( bIn ), x0( x0In ) {}
			double operator()( double x ) const override { return ( *base )( x ) + a + b*( x - x0 ); }
			double prime( double x ) const override { return base->prime( x ) + b; }
			double doublePrime( double x ) const override { return base->doublePrime( x ); }
		private:
			std::shared_ptr<meq::Profile const> base;
			double a, b, x0;
	};

	std::shared_ptr<meq::SplineProfile const> sampled( std::function<double( double )> f,
	                                                   std::function<double( double )> fPrime )
	{
		return std::make_shared<meq::SplineProfile const>( f, fPrime, 5 );
	}

	/// The tables of a rotating source in normalised units, in the order
	/// tableSource() reads them: every temperature, then every density but
	/// the neutralising (last) species', then omega and g g'.
	std::vector<std::shared_ptr<meq::SplineProfile const>> rotatingTables( std::size_t species )
	{
		std::vector<std::shared_ptr<meq::SplineProfile const>> tables;
		for ( std::size_t s = 0; s < species; ++s )
		{
			double const t0 = 0.5 + 0.1*s, t1 = 0.3 - 0.05*s;
			tables.push_back( sampled( [ = ]( double x ) { return t0*( 1.0 + t1*x*x ); },
			                           [ = ]( double x ) { return 2.0*t0*t1*x; } ) );
		}
		for ( std::size_t s = 0; s + 1 < species; ++s )
		{
			double const n0 = 0.1/( 1.0 + s ), n1 = 1.0 - 0.3*s;
			tables.push_back( sampled( [ = ]( double x ) { return n0*( 1.0 + n1*x + 0.2*x*x ); },
			                           [ = ]( double x ) { return n0*( n1 + 0.4*x ); } ) );
		}
		tables.push_back( sampled( []( double x ) { return 1.2*( 1.0 + 0.2*x ); },
		                           []( double ) { return 0.24; } ) );
		tables.push_back( sampled( []( double x ) { return 0.05*( 1.0 - 0.3*x ); },
		                           []( double ) { return -0.015; } ) );
		return tables;
	}

	std::vector<meq::Species> tableSpecies( std::vector<std::shared_ptr<meq::Profile const>> const &tables,
	                                        std::size_t count )
	{
		// Ions of charge +1, +6 ... and electrons last, neutralising.
		std::vector<meq::Species> species( count );
		for ( std::size_t s = 0; s < count; ++s )
		{
			bool const electron = s + 1 == count;
			species[ s ].mass = electron ? 1.0e-4 : ( s == 0 ? 1.0 : 6.0 );
			species[ s ].charge = electron ? -1.0 : ( s == 0 ? 1.0 : 6.0 );
			species[ s ].temperature = tables[ s ];
			if ( !electron )
				species[ s ].density = tables[ count + s ];
		}
		species[ count - 1 ].density = meq::neutralisingDensity( species, count - 1 );
		return species;
	}

	std::shared_ptr<meq::RotatingSource> tableSource( std::vector<std::shared_ptr<meq::Profile const>> const &tables,
	                                                  std::size_t count, meq::RotatingSource::Closure closure )
	{
		return std::make_shared<meq::RotatingSource>( tableSpecies( tables, count ),
			tables[ 2*count - 1 ], tables[ 2*count ], 1.0, 1.0, closure );
	}

	std::vector<std::shared_ptr<meq::Profile const>> asProfiles(
		std::vector<std::shared_ptr<meq::SplineProfile const>> const &tables )
	{
		return std::vector<std::shared_ptr<meq::Profile const>>( tables.begin(), tables.end() );
	}

	struct ClosureCase
	{
		char const *name;
		std::size_t species;
		meq::RotatingSource::Closure closure;
	};

	std::vector<ClosureCase> const closureCases = {
		{ "closed form", 2, meq::RotatingSource::Closure::ClosedForm },
		{ "root find, two species", 2, meq::RotatingSource::Closure::RootFind },
		{ "root find, three species", 3, meq::RotatingSource::Closure::RootFind } };
}

BOOST_AUTO_TEST_SUITE( table_derivative )

BOOST_AUTO_TEST_CASE( eachProfilesValueAndSlopeDerivativeIsTheDifferenceOfF )
{
	double worst = 0.0;
	for ( ClosureCase const &c : closureCases )
	{
		auto const tables = asProfiles( rotatingTables( c.species ) );
		auto const source = tableSource( tables, c.species, c.closure );
		for ( double radius : { 0.7, 1.3, 1.9 } )
			for ( double x : { 0.05, 0.37, 0.8 } )
			{
				meq::RotatingSource::ProfileSensitivity const d = source->profileDerivatives( radius, x );
				// Temperatures (every species), omega and g g' each moved alone;
				// a density alone would break the neutrality the source refuses,
				// so densities are the table case's below.
				std::vector<std::size_t> moved;
				for ( std::size_t s = 0; s < c.species; ++s )
					moved.push_back( s );
				moved.push_back( 2*c.species - 1 );
				moved.push_back( 2*c.species );
				for ( std::size_t which : moved )
					for ( int level : { 0, 1 } )
					{
						double const h = 1.0e-6;
						auto shifted = [ & ]( double sign )
						{
							auto copy = tables;
							copy[ which ] = std::make_shared<ShiftedProfile const>(
								tables[ which ], level == 0 ? sign*h : 0.0, level == 1 ? sign*h : 0.0, x );
							return tableSource( copy, c.species, c.closure )->f( radius, 0.0, x );
						};
						double const difference = ( shifted( 1.0 ) - shifted( -1.0 ) )/( 2.0*h );
						double analytic = 0.0;
						if ( which < c.species )
							analytic = level == 0 ? d.temperatureValue[ which ] : d.temperatureSlope[ which ];
						else if ( which == 2*c.species - 1 )
							analytic = level == 0 ? d.omegaValue : d.omegaSlope;
						else
							analytic = level == 0 ? d.ggPrimeValue : 0.0;
						double const error = std::abs( difference - analytic )/( std::abs( analytic ) + 1.0e-3 );
						worst = std::max( worst, error );
						BOOST_TEST( error < 1.0e-7, c.name << ", profile " << which << ( level ? " slope" : " value" )
						            << " at R = " << radius << ", x = " << x << ": " << analytic
						            << " against a difference of " << difference );
					}
			}
	}
	std::printf( "  profileDerivatives() against differences of f(): worst %.2e relative\n", worst );
}

BOOST_AUTO_TEST_CASE( eachTableEntrysDerivativeIsTheDifferenceOfF )
{
	double worst = 0.0;
	for ( ClosureCase const &c : closureCases )
		for ( bool normalised : { false, true } )
		{
			auto const tables = rotatingTables( c.species );
			auto build = [ & ]( std::vector<std::shared_ptr<meq::SplineProfile const>> const &held )
				-> std::shared_ptr<meq::Source>
			{
				auto const profiles = asProfiles( held );
				if ( !normalised )
					return tableSource( profiles, c.species, c.closure );
				auto source = std::make_shared<meq::NormalisedRotatingSource>(
					tableSpecies( profiles, c.species ), profiles[ 2*c.species - 1 ],
					profiles[ 2*c.species ], 1.0, 0.4, 1.0, c.closure );
				source->setNormalisation( 0.4, -0.05 );
				source->setCurrentScale( 1.7 );
				return source;
			};
			auto const source = build( tables );

			std::vector<meq::SplineProfile const *> listed;
			source->profileTables( listed );
			std::vector<meq::SplineProfile const *> handed;
			for ( auto const &table : tables )
				handed.push_back( table.get() );
			// Every table is listed; the ion density twice, once through the
			// neutralising combination.
			for ( auto const *table : handed )
				BOOST_TEST( std::count( listed.begin(), listed.end(), table ) >= 1 );

			for ( double radius : { 0.7, 1.9 } )
				for ( double psi : { 0.02, 0.17, 0.33 } )
				{
					std::vector<meq::TableDerivative> out;
					BOOST_REQUIRE( source->tableDerivatives( radius, 0.0, psi, handed, out ) );
					for ( std::size_t t = 0; t < tables.size(); ++t )
						for ( std::size_t e = 0; e < tables[ t ]->entryCount(); ++e )
						{
							double analytic = 0.0;
							for ( meq::TableDerivative const &one : out )
								if ( one.table == t && one.entry == e )
									analytic += one.value;
							std::vector<double> const entries = tables[ t ]->entries();
							/*
							 * THE ROOT FIND STOPS AT A RELATIVE 1e-14 OF THE SUM
							 * IT CANCELS, so f() carries that noise and a
							 * difference at 1e-6 reads it back: measured, 3.5e-07
							 * relative on the three-species case, and at 1e-4 the
							 * truncation reads 2.1e-06 where carbon's exponent is
							 * steep. The analytic side has neither -- the dual is
							 * the root's own implicit tangent -- so the control
							 * there is Richardson's, ( 4 D( h/2 ) - D( h ) )/3,
							 * at 1e-4: h^4 truncation under a noise of 1e-10.
							 */
							bool const rootFind = c.closure == meq::RotatingSource::Closure::RootFind;
							double const h = ( rootFind ? 1.0e-4 : 1.0e-6 )*( 1.0 + std::abs( entries[ e ] ) );
							auto moved = [ & ]( double by )
							{
								std::vector<double> shifted = entries;
								shifted[ e ] += by;
								auto copy = tables;
								copy[ t ] = tables[ t ]->withEntries( shifted );
								return build( copy )->f( radius, 0.0, psi );
							};
							auto central = [ & ]( double step )
							{
								return ( moved( step ) - moved( -step ) )/( 2.0*step );
							};
							double const difference = rootFind
								? ( 4.0*central( h/2.0 ) - central( h ) )/3.0
								: central( h );
							double const error = std::abs( difference - analytic )
							                     /( std::abs( analytic ) + 1.0e-3 );
							worst = std::max( worst, error );
							BOOST_TEST( error < 1.0e-7, c.name << ( normalised ? ", normalised" : "" )
							            << ", table " << t << " entry " << e << " at R = " << radius
							            << ", psi = " << psi << ": " << analytic
							            << " against a difference of " << difference );
						}
				}
		}
	std::printf( "  tableDerivatives() against differences of f(): worst %.2e relative\n", worst );
}

/*
 * OUTSIDE THE PLASMA THE DERIVATIVE IS ZERO EXACTLY, as F is: the support's
 * gate reads psi and the labels, which a table does not move.
 */
BOOST_AUTO_TEST_CASE( tableDerivativesVanishOutsideTheSupport )
{
	auto const tables = rotatingTables( 2 );
	auto const profiles = asProfiles( tables );
	meq::NormalisedRotatingSource source( tableSpecies( profiles, 2 ), profiles[ 3 ], profiles[ 4 ],
	                                      1.0, 0.4, 1.0 );
	source.setPlasmaSupport( true );
	std::vector<meq::SplineProfile const *> handed;
	for ( auto const &table : tables )
		handed.push_back( table.get() );
	std::vector<meq::TableDerivative> out;
	BOOST_REQUIRE( source.tableDerivatives( 1.2, 0.0, -0.01, handed, out ) );
	BOOST_TEST( out.empty() );
	BOOST_REQUIRE( source.tableDerivatives( 1.2, 0.0, 0.01, handed, out ) );
	BOOST_TEST( !out.empty() );
}

/*
 * EVERY DENSITY ZERO AT ONCE, the closure's label limit
 * (theClosureTakesItsLimitWhereEveryDensityVanishes' profiles): the dual
 * pass takes it on its own samples, each leading coefficient carrying the
 * tangent of the entry it is. At a first-order zero the closure is the root
 * for the densities' slopes, and F is smooth in a slope moved with the
 * values left at zero -- the one direction it is differentiable in there, a
 * moved value or a slope at a higher-order zero changing the limit's
 * direction -- so densitySlope is checked against a central difference of
 * f() in it, the neutralising density following. At every order the pass is
 * finite, where without the limit it is 0/0.
 */
BOOST_AUTO_TEST_CASE( theDualPassTakesTheLabelLimit )
{
	for ( int side : { 0, 1 } )
	for ( int q : { 1, 2, 3 } )
	{
		double const sign = side == 0 ? 1.0 : -1.0;
		auto power = [ q, side, sign ]( double c, double a )
		{
			auto u = [ side ]( double psi ) { return side == 0 ? psi : 1.0 - psi; };
			return analytic(
				[ = ]( double psi ) { return c*std::pow( u( psi ), q )*( 1.0 + a*u( psi ) ); },
				[ = ]( double psi )
				{ return sign*c*( q*std::pow( u( psi ), q - 1 )*( 1.0 + a*u( psi ) ) + a*std::pow( u( psi ), q ) ); },
				[ = ]( double psi )
				{
					double const x = u( psi );
					return c*( q*( q - 1.0 )*( q >= 2 ? std::pow( x, q - 2 ) : 0.0 )*( 1.0 + a*x )
					           + 2.0*q*a*std::pow( x, q - 1 ) );
				} );
		};
		double const label = side;
		std::array<double, 2> const scale{ 4.0e19, 2.0e18 };
		std::array<std::shared_ptr<meq::Profile const>, 2> const ion{ power( scale[ 0 ], 0.7 ),
		                                                                power( scale[ 1 ], -0.4 ) };
		// The source with ion @a moved's slope at the label moved by b.
		auto make = [ & ]( std::size_t moved, double b )
		{
			std::vector<meq::Species> species( 3 );
			species[ 0 ].mass = deuteronMass;
			species[ 0 ].charge = 1.0;
			species[ 0 ].temperature = ionTemperatureProfile();
			species[ 1 ].mass = 6.0*deuteronMass;
			species[ 1 ].charge = 6.0;
			species[ 1 ].temperature = analytic( carbonTemperature, carbonTemperaturePrime, carbonTemperatureDoublePrime );
			for ( std::size_t s = 0; s < 2; ++s )
				species[ s ].density = s == moved ? std::make_shared<ShiftedProfile const>( ion[ s ], 0.0, b, label )
				                                  : ion[ s ];
			species[ 2 ].mass = electronMass;
			species[ 2 ].charge = -1.0;
			species[ 2 ].temperature = electronTemperatureProfile();
			species[ 2 ].density = meq::neutralisingDensity( species, 2 );
			return meq::RotatingSource( species, rotationProfile(), ggPrimeProfile(), referenceRadius );
		};
		meq::RotatingSource const source = make( 2, 0.0 );
		for ( double radius : testRadii )
		{
			meq::RotatingSource::ProfileSensitivity const d = source.profileDerivatives( radius, label );
			for ( std::size_t s = 0; s < 3; ++s )
				BOOST_TEST_REQUIRE( ( std::isfinite( d.densityValue[ s ] ) && std::isfinite( d.densitySlope[ s ] )
				                      && std::isfinite( d.temperatureValue[ s ] )
				                      && std::isfinite( d.temperatureSlope[ s ] ) ),
					"label " << label << ", q = " << q << ", R = " << radius << ", species " << s );
			BOOST_TEST_REQUIRE( ( std::isfinite( d.omegaValue ) && std::isfinite( d.omegaSlope ) ) );
			if ( q != 1 )
				continue;
			for ( std::size_t s = 0; s < 2; ++s )
			{
				// The electrons' density is Sum_i Z_i n_i, so its slope moves by Z_s b.
				double const z = s == 0 ? 1.0 : 6.0;
				double const dual = d.densitySlope[ s ] + z*d.densitySlope[ 2 ];
				double const b = 1.0e-4*scale[ s ];
				double const difference = ( make( s, b ).f( radius, 0.0, label )
				                            - make( s, -b ).f( radius, 0.0, label ) )/( 2.0*b );
				double const plasma = std::fabs( source.f( radius, 0.0, label ) - ( *ggPrimeProfile() )( label ) );
				BOOST_TEST( std::fabs( dual - difference )*scale[ s ] <= 1.0e-6*plasma,
					"label " << label << ", R = " << radius << ", ion " << s << ": dF/dn_s' " << dual
					<< " against a difference of " << difference << ", F's plasma part " << plasma );
			}
		}
	}
}

BOOST_AUTO_TEST_SUITE_END()

/*
 * dF/dpsi's OWN DERIVATIVES, the second level: d2FdPsi2(), the slope of the
 * reaction a following tau reads, and what that tau's face term reads of each
 * border's column -- tableDerivativesOfDFdPsi(), normalisationDerivativesOfDFdPsi()
 * and crossingDerivativesOfDFdPsi(). Each by a forward-mode pass through
 * dFdPsi()'s own closure (dFdPsiDual()), so what is ruled out is a seed on the
 * wrong slot, a level dropped, the root's implicit tangent wrong. Each against
 * a ladder of fourth-order differences in psi (tests/unit/SlopeLadder.hpp) of
 * the integrand it is the slope of, by the symmetry of the mixed derivative:
 * dFdPsi(), every entry of tableDerivatives(), normalisationDerivatives(), and
 * knot k's gauge column ( dF/dW phi_k + dF/dW' phi_k' ) as the solver composes
 * it from a CardinalSpline. On spline tables (thirdPrime() piecewise
 * constant) at points away from every knot; both closures, two and three
 * species, a fixed radius and the midplane gauge through crossingThroughKnots(),
 * unnormalised and normalised with a boundary flux and a current scale.
 */
namespace
{
	/// S( x, |z| ), a bicubic, so the table is it exactly; @a size its scale.
	double const bracketEdge = 2.0;
	std::shared_ptr<meq::ClosureTable const> bracketTable( double size )
	{
		std::vector<double> x, z, values;
		for ( int i = 0; i <= 8; ++i )
			x.push_back( -0.1 + 1.2*i/8.0 );
		for ( int j = 0; j <= 6; ++j )
			z.push_back( bracketEdge*j/6.0 );
		for ( double a : x )
			for ( double b : z )
				values.push_back( size*( 1.0 + a - 2.0*a*a + 0.7*a*a*a )*( 1.0 - 0.3*b - 0.05*b*b*b ) );
		return std::make_shared<meq::ClosureTable const>( x, z, values );
	}
}

BOOST_AUTO_TEST_SUITE( dfdpsi_derivatives )

namespace
{
	std::vector<double> const gaugeCrossings{ 1.5, 1.42, 1.3, 1.16, 1.05, 0.98 };

	struct SecondLevelCase
	{
		std::string name;
		std::vector<std::shared_ptr<meq::SplineProfile const>> tables;
		std::shared_ptr<meq::Source> source;
		meq::NormalisedSource *normalised = nullptr;
		meq::RotatingSource const *plain = nullptr;
		std::shared_ptr<meq::CardinalSpline const> basis;
		double boundary = 0.0, span = 1.0;
	};

	/// Each closure's cases, and each again with the first ion's bracket
	/// read from a table (meq::SpeciesClosure).
	std::vector<SecondLevelCase> secondLevelCases()
	{
		std::vector<SecondLevelCase> out;
		for ( ClosureCase const &c : closureCases )
			for ( int const kind : { 0, 1, 2, 3, 4, 5, 6, 7 } )
				{
					bool const midplane = ( kind & 2 ) != 0, normalised = ( kind & 1 ) != 0, kinetic = kind >= 4;
					meq::SpeciesClosure const kineticClosure{ 0, c.species - 1, 0.8, bracketTable( 0.1 ) };
					SecondLevelCase one;
					one.name = std::string( c.name ) + ( midplane ? ", midplane" : ", fixed radius" )
					           + ( normalised ? ", normalised" : "" ) + ( kinetic ? ", kinetic" : "" );
					one.tables = rotatingTables( c.species );
					auto const profiles = asProfiles( one.tables );
					auto const gauge = midplane ? meq::RotatingSource::Gauge::Midplane
					                            : meq::RotatingSource::Gauge::FixedRadius;
					double const reference = midplane ? 0.0 : 1.0;
					if ( midplane )
						one.basis = std::make_shared<meq::CardinalSpline const>( 0.0, 1.0, gaugeCrossings.size() );
					auto const crossing = midplane ? meq::crossingThroughKnots( one.basis, gaugeCrossings ) : nullptr;
					if ( normalised )
					{
						auto source = std::make_shared<meq::NormalisedRotatingSource>(
							tableSpecies( profiles, c.species ), profiles[ 2*c.species - 1 ], profiles[ 2*c.species ],
							reference, 0.4, 1.0, c.closure, gauge );
						source->setNormalisation( 0.4, -0.05 );
						source->setCurrentScale( 1.7 );
						source->setPlasmaSupport( true );
						if ( crossing )
							source->setMidplaneCrossing( crossing );
						if ( kinetic )
							source->setSpeciesClosure( kineticClosure );
						one.normalised = source.get();
						one.boundary = -0.05;
						one.span = 0.45;
						one.source = source;
					}
					else
					{
						auto source = std::make_shared<meq::RotatingSource>( tableSpecies( profiles, c.species ),
							profiles[ 2*c.species - 1 ], profiles[ 2*c.species ], reference, 1.0, c.closure, gauge );
						if ( crossing )
							source->setMidplaneCrossing( crossing );
						if ( kinetic )
							source->setSpeciesClosure( kineticClosure );
						one.plain = source.get();
						one.source = source;
					}
					out.push_back( std::move( one ) );
				}
		return out;
	}

	/// The summed entry ( t, e ) of @a out.
	double entryOf( std::vector<meq::TableDerivative> const &out, std::size_t t, std::size_t e )
	{
		double sum = 0.0;
		for ( meq::TableDerivative const &one : out )
			if ( one.table == t && one.entry == e )
				sum += one.value;
		return sum;
	}

	/// Worst miss over spread, and whether every check held.
	struct LadderTally
	{
		double worst = 0.0;
		bool held = true;
		void add( meq::tests::SlopeMiss const &r )
		{
			worst = std::max( worst, r.spread > 0.0 ? r.miss/r.spread : ( r.miss > 0.0 ? 1.0e300 : 0.0 ) );
			held = held && r.miss <= r.spread;
		}
	};

	/// Psi away from the tables' and the crossing's knots, 0.2 apart.
	std::vector<double> const ladderPoints{ 0.1, 0.3, 0.5, 0.7, 0.9 };
	std::vector<double> const ladderRadii{ 0.7, 1.3, 1.9 };

	/*
	 * THE LADDER'S SCALE, four spans: these tables are quadratics over the
	 * span, so F varies on a length longer than it, and at one span the
	 * coarse rung's truncation falls under the closure's own rounding of a
	 * few ulps per evaluation -- MEASURED at R = 0.7, Psi = 0.5 on the fixed
	 * radius: the rungs scatter +-1.2e-13 about d2F/dpsi2 = 0.105 for h from
	 * 1e-4 to 2e-3, and the h^4 truncation reads 1.1e-12 at 4e-3 and 1.8e-11
	 * at 8e-3, so the ladder read the floor. At four spans the truncation
	 * carries the spread, as SlopeLadder.hpp's rule intends; the coarse
	 * rung's reach, 4 h = 0.02 of the span, stays clear of every knot.
	 */
	double const ladderScale = 4.0;
}

BOOST_AUTO_TEST_CASE( theSecondDerivativeInPsiIsDFdPsisSlope )
{
	std::printf( "\n  dF/dpsi's DERIVATIVES AGAINST LADDERS IN psi (worst miss/spread)\n" );
	for ( SecondLevelCase const &c : secondLevelCases() )
	{
		LadderTally tally;
		for ( double radius : ladderRadii )
			for ( double x : ladderPoints )
			{
				double const psi = c.boundary + x*c.span;
				double exact = 0.0;
				BOOST_TEST_REQUIRE( c.source->d2FdPsi2( radius, 0.0, psi, exact ) );
				meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( exact,
					[ & ]( double d ) { return c.source->dFdPsi( radius, 0.0, psi + d ); }, ladderScale*c.span );
				tally.add( r );
				BOOST_CHECK_MESSAGE( r.miss <= r.spread, c.name << ": d2F/dpsi2 at R = " << radius << ", psi = " << psi
				                     << " is " << exact << ", " << r.miss << " from the ladder against its spread "
				                     << r.spread );
			}
		std::printf( "    %-44s d2F/dpsi2 %.2e\n", c.name.c_str(), tally.worst );
	}
	std::fflush( stdout );
}

BOOST_AUTO_TEST_CASE( theTableDerivativesOfDFdPsiAreTheTableColumnsSlope )
{
	for ( SecondLevelCase const &c : secondLevelCases() )
	{
		std::vector<meq::SplineProfile const *> handed;
		for ( auto const &table : c.tables )
			handed.push_back( table.get() );
		LadderTally tally;
		for ( double radius : { 0.7, 1.9 } )
			for ( double x : { 0.1, 0.5, 0.9 } )
			{
				double const psi = c.boundary + x*c.span;
				std::vector<meq::TableDerivative> slope;
				BOOST_TEST_REQUIRE( c.source->tableDerivativesOfDFdPsi( radius, 0.0, psi, handed, slope ) );
				for ( std::size_t t = 0; t < c.tables.size(); ++t )
					for ( std::size_t e = 0; e < c.tables[ t ]->entryCount(); ++e )
					{
						double const exact = entryOf( slope, t, e );
						meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( exact,
							[ & ]( double d )
							{
								std::vector<meq::TableDerivative> out;
								c.source->tableDerivatives( radius, 0.0, psi + d, handed, out );
								return entryOf( out, t, e );
							}, ladderScale*c.span );
						tally.add( r );
						BOOST_CHECK_MESSAGE( r.miss <= r.spread, c.name << ": d( dF/dpsi )/dT, table " << t << " entry "
						                     << e << " at R = " << radius << ", psi = " << psi << " is " << exact
						                     << ", " << r.miss << " from the ladder against its spread " << r.spread );
					}
			}
		std::printf( "    %-44s d( dF/dpsi )/dT %.2e\n", c.name.c_str(), tally.worst );
	}
	std::fflush( stdout );
}

BOOST_AUTO_TEST_CASE( theLabelsAndTheGaugesDerivativesOfDFdPsiAreTheirColumnsSlopes )
{
	for ( SecondLevelCase const &c : secondLevelCases() )
	{
		LadderTally labels, gauge;
		std::size_t const knots = gaugeCrossings.size();
		std::vector<double> phi( knots ), phiPrime( knots ), phiCurvature( knots );
		for ( double radius : ladderRadii )
			for ( double x : ladderPoints )
			{
				double const psi = c.boundary + x*c.span;
				if ( c.normalised )
				{
					double dAxis = 0.0, dBoundary = 0.0;
					BOOST_TEST_REQUIRE( c.normalised->normalisationDerivativesOfDFdPsi( radius, 0.0, psi, dAxis,
					                                                                     dBoundary ) );
					for ( bool axis : { true, false } )
					{
						meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( axis ? dAxis : dBoundary,
							[ & ]( double d )
							{
								double a = 0.0, b = 0.0;
								c.normalised->normalisationDerivatives( radius, 0.0, psi + d, a, b );
								return axis ? a : b;
							}, ladderScale*c.span );
						labels.add( r );
						BOOST_CHECK_MESSAGE( r.miss <= r.spread, c.name << ": d( dF/dpsi )/d"
						                     << ( axis ? "psi_ax" : "psi_bnd" ) << " at R = " << radius << ", psi = "
						                     << psi << ", " << r.miss << " from the ladder against its spread "
						                     << r.spread );
					}
				}
				if ( !c.basis )
					continue;
				// Knot k's column as the solver composes it, at Psi( psi ).
				double dW = 0.0, dWPrime = 0.0, dWDouble = 0.0;
				if ( c.normalised )
					BOOST_TEST_REQUIRE( c.normalised->crossingDerivativesOfDFdPsi( radius, 0.0, psi, dW, dWPrime,
					                                                               dWDouble ) );
				else
					c.plain->crossingDerivativesOfDFdPsi( radius, psi, dW, dWPrime, dWDouble );
				c.basis->basis( x, phi.data(), phiPrime.data(), phiCurvature.data() );
				for ( std::size_t k = 0; k < knots; ++k )
				{
					double const exact = dW*phi[ k ] + dWPrime*phiPrime[ k ] + dWDouble*phiCurvature[ k ];
					meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( exact,
						[ & ]( double d )
						{
							double w = 0.0, wPrime = 0.0;
							if ( c.normalised )
								c.normalised->crossingDerivatives( radius, 0.0, psi + d, w, wPrime );
							else
								c.plain->crossingDerivatives( radius, psi + d, w, wPrime );
							std::vector<double> p( knots ), q( knots );
							c.basis->basis( ( psi + d - c.boundary )/c.span, p.data(), q.data(), nullptr );
							return w*p[ k ] + wPrime*q[ k ];
						}, ladderScale*c.span );
					gauge.add( r );
					BOOST_CHECK_MESSAGE( r.miss <= r.spread, c.name << ": knot " << k << "'s d( dF/dpsi )/dW at R = "
					                     << radius << ", psi = " << psi << " is " << exact << ", " << r.miss
					                     << " from the ladder against its spread " << r.spread );
				}
			}
		std::printf( "    %-44s labels %.2e, gauge %.2e\n", c.name.c_str(), labels.worst, gauge.worst );
	}
	std::fflush( stdout );
}

/*
 * OUTSIDE THE PLASMA EVERY ONE IS ZERO, as F is; and a profile that gives no
 * third derivative is refused by name where d2FdPsi2() reads it.
 */
BOOST_AUTO_TEST_CASE( theSecondLevelVanishesOutsideAndRefusesWhatItCannotRead )
{
	auto const tables = rotatingTables( 2 );
	auto const profiles = asProfiles( tables );
	meq::NormalisedRotatingSource source( tableSpecies( profiles, 2 ), profiles[ 3 ], profiles[ 4 ], 1.0, 0.4, 1.0 );
	source.setPlasmaSupport( true );
	std::vector<meq::SplineProfile const *> handed;
	for ( auto const &table : tables )
		handed.push_back( table.get() );
	double d2 = 1.0, dAxis = 1.0, dBoundary = 1.0;
	std::vector<meq::TableDerivative> out;
	BOOST_TEST( source.d2FdPsi2( 1.2, 0.0, -0.01, d2 ) );
	BOOST_TEST( source.normalisationDerivativesOfDFdPsi( 1.2, 0.0, -0.01, dAxis, dBoundary ) );
	BOOST_TEST( source.tableDerivativesOfDFdPsi( 1.2, 0.0, -0.01, handed, out ) );
	BOOST_TEST( ( d2 == 0.0 && dAxis == 0.0 && dBoundary == 0.0 && out.empty() ) );

	// The closed-form test profiles here give no third derivative.
	meq::RotatingSource const analyticSource = makeSource();
	BOOST_CHECK_THROW( analyticSource.d2FdPsi2( 1.2, 0.0, 0.3, d2 ), std::logic_error );
}

BOOST_AUTO_TEST_SUITE_END()

/*
 * ONE EVALUATION FOR F, dF/dpsi, ITS SLOPES AND ITS LABEL DERIVATIVES, AND
 * THE SAME DOUBLES AS THE SEPARATE CALLS. The cut rule reads all of them at
 * each inside point through NormalisedSource::evaluateInsidePlasma(); the
 * rotating source answers from one read of its profiles, one closure and one
 * pressure, and must be, to the bit, what the base class's default -- the
 * separate calls -- gives, in both closures, both gauges, with a current
 * scale and with each part asked for alone.
 */
BOOST_AUTO_TEST_CASE( theFusedEvaluationIsTheSeparateCallsToTheBit )
{
	struct Case
	{
		char const *name;
		std::vector<meq::Species> species;
		meq::RotatingSource::Gauge gauge;
	};
	std::vector<Case> const cases = {
		{ "two species, fixed radius", hydrogenicSpecies(), meq::RotatingSource::Gauge::FixedRadius },
		{ "three species, fixed radius", impuritySpecies(), meq::RotatingSource::Gauge::FixedRadius },
		{ "two species, midplane", hydrogenicSpecies(), meq::RotatingSource::Gauge::Midplane },
		{ "three species, midplane", impuritySpecies(), meq::RotatingSource::Gauge::Midplane } };
	unsigned const all = meq::NormalisedSource::InsideValue | meq::NormalisedSource::InsideReaction
	                     | meq::NormalisedSource::InsideSlopes | meq::NormalisedSource::InsideLabels;
	for ( Case const &c : cases )
	{
		bool const midplane = c.gauge == meq::RotatingSource::Gauge::Midplane;
		meq::NormalisedRotatingSource source( c.species, rotationProfile(), ggPrimeProfile(),
		                                      midplane ? 0.0 : referenceRadius, 0.35, meq::vacuumPermeability,
		                                      meq::RotatingSource::Closure::Automatic, c.gauge );
		source.setNormalisation( 0.35, -0.05 );
		if ( midplane )
			source.setMidplaneCrossing( crossingProfile() );
		source.setCurrentScale( 1.7 );
		std::size_t mismatches = 0, points = 0;
		for ( double radius : testRadii )
			for ( double psiN : testFluxes )
			{
				double const psi = -0.05 + psiN*0.4;
				// The inner source: evaluate() against f(), dFdPsi(), fSlopes().
				meq::RotatingSource::PointEvaluation inner;
				source.unnormalised().evaluate( radius, 0.0, psiN, inner );
				double dR = 0.0, dZ = 0.0;
				source.unnormalised().fSlopes( radius, 0.0, psiN, dR, dZ );
				if ( !( inner.f == source.unnormalised().f( radius, 0.0, psiN )
				        && inner.dFdPsi == source.unnormalised().dFdPsi( radius, 0.0, psiN ) && inner.dFdR == dR
				        && inner.dFdZ == dZ ) )
					++mismatches;
				// The wrapper's override against the base class's default.
				meq::NormalisedSource::InsideEvaluation fused, separate;
				source.evaluateInsidePlasma( radius, 0.0, psi, all, fused );
				source.meq::NormalisedSource::evaluateInsidePlasma( radius, 0.0, psi, all, separate );
				if ( !( fused.f == separate.f && fused.dFdPsi == separate.dFdPsi && fused.dFdR == separate.dFdR
				        && fused.dFdZ == separate.dFdZ && fused.dFdAxis == separate.dFdAxis
				        && fused.dFdBoundary == separate.dFdBoundary ) )
					++mismatches;
				// Each part alone, the rest untouched.
				for ( unsigned part : { meq::NormalisedSource::InsideValue, meq::NormalisedSource::InsideReaction,
				                        meq::NormalisedSource::InsideSlopes, meq::NormalisedSource::InsideLabels } )
				{
					meq::NormalisedSource::InsideEvaluation one;
					one.f = one.dFdPsi = one.dFdR = one.dFdZ = one.dFdAxis = one.dFdBoundary = -7.0;
					source.evaluateInsidePlasma( radius, 0.0, psi, part, one );
					bool const value = part == meq::NormalisedSource::InsideValue;
					bool const reaction = part == meq::NormalisedSource::InsideReaction;
					bool const slopes = part == meq::NormalisedSource::InsideSlopes;
					bool const labels = part == meq::NormalisedSource::InsideLabels;
					if ( !( ( value ? one.f == separate.f : one.f == -7.0 )
					        && ( reaction ? one.dFdPsi == separate.dFdPsi : one.dFdPsi == -7.0 )
					        && ( slopes ? one.dFdR == separate.dFdR && one.dFdZ == separate.dFdZ
					                    : one.dFdR == -7.0 && one.dFdZ == -7.0 )
					        && ( labels ? one.dFdAxis == separate.dFdAxis && one.dFdBoundary == separate.dFdBoundary
					                    : one.dFdAxis == -7.0 && one.dFdBoundary == -7.0 ) ) )
						++mismatches;
				}
				++points;
			}
		BOOST_TEST_MESSAGE( c.name << ": " << points << " points" );
		BOOST_CHECK_MESSAGE( mismatches == 0u, c.name << ": " << mismatches << " points where the fused evaluation "
		                                              "is not the separate calls to the bit" );
	}
}

/// The two profiles this source builds for itself -- a neutralising density
/// and the bordered gauge's crossing -- read all three levels at once
/// (Profile::valueAndDerivatives()) as their separate calls do, to the bit.
BOOST_AUTO_TEST_CASE( theSourcesOwnProfilesReadAllThreeLevelsAsTheirSeparateCalls )
{
	auto const basis = std::make_shared<meq::CardinalSpline const>( 0.0, 1.0, std::size_t( 12 ) );
	std::vector<double> radii( basis->size() );
	for ( std::size_t k = 0; k < radii.size(); ++k )
		radii[ k ] = crossing( basis->knot( k ) );
	std::vector<std::shared_ptr<meq::Profile const>> const profiles = {
		meq::crossingThroughKnots( basis, radii ),
		impuritySpecies()[ 2 ].density,
		hydrogenicSpecies()[ 1 ].density };
	std::size_t mismatches = 0, points = 0;
	for ( auto const &profile : profiles )
		for ( double x = -0.3; x <= 1.3; x += 0.00731 )
		{
			double v = 0.0, s = 0.0, c = 0.0;
			profile->valueAndDerivatives( x, v, s, c );
			if ( !( v == ( *profile )( x ) && s == profile->prime( x ) && c == profile->doublePrime( x ) ) )
				++mismatches;
			++points;
		}
	BOOST_TEST( points > 600u );
	BOOST_TEST( mismatches == 0u );
}


/*
 * UNDER A meq::ContinuousCurvature -- the scope a reaction-following tau
 * reads c = ( 1/R ) dF/dpsi in -- dF/dpsi IS CONTINUOUS ACROSS EVERY KNOT,
 * and every derivative of it the solver assembles is that continuous
 * dF/dpsi's own (MEASUREMENTS.md M-634). On tables that are not
 * polynomials of degree two, so their curvature jumps at each knot: both
 * closures, the fixed radius and the midplane gauge -- a C^1 table crossing,
 * whose own curvature jumps too, and the bordered gauge's C^2 crossing
 * through knots -- unnormalised and normalised with a current scale.
 */
BOOST_AUTO_TEST_SUITE( continuous_reaction )

namespace
{
	using dfdpsi_derivatives::LadderTally;
	using dfdpsi_derivatives::entryOf;

	/// sampled() on the table's knots 0, 0.2, ..., 1: a wave on top, so
	/// the Hermite cubic's curvature jumps at every knot.
	std::vector<std::shared_ptr<meq::SplineProfile const>> wavyTables( std::size_t species )
	{
		std::vector<std::shared_ptr<meq::SplineProfile const>> tables;
		for ( std::size_t s = 0; s < species; ++s )
		{
			double const t0 = 0.5 + 0.1*s, phase = static_cast<double>( s );
			tables.push_back( sampled( [ = ]( double x ) { return t0*( 1.0 + 0.3*x*x + 0.05*std::sin( 5.0*x + phase ) ); },
			                           [ = ]( double x ) { return t0*( 0.6*x + 0.25*std::cos( 5.0*x + phase ) ); } ) );
		}
		for ( std::size_t s = 0; s + 1 < species; ++s )
		{
			double const n0 = 0.1/( 1.0 + s ), n1 = 1.0 - 0.3*s, phase = static_cast<double>( s );
			tables.push_back( sampled(
				[ = ]( double x ) { return n0*( 1.0 + n1*x + 0.2*x*x + 0.05*std::cos( 4.0*x + phase ) ); },
				[ = ]( double x ) { return n0*( n1 + 0.4*x - 0.2*std::sin( 4.0*x + phase ) ); } ) );
		}
		tables.push_back( sampled( []( double x ) { return 1.2*( 1.0 + 0.2*x + 0.04*std::sin( 6.0*x ) ); },
		                           []( double x ) { return 1.2*( 0.2 + 0.24*std::cos( 6.0*x ) ); } ) );
		tables.push_back( sampled( []( double x ) { return 0.05*( 1.0 - 0.3*x ); },
		                           []( double ) { return -0.015; } ) );
		return tables;
	}

	/// A midplane crossing that is a C^1 table, its curvature jumping at
	/// the same knots.
	std::shared_ptr<meq::Profile const> wavyCrossing()
	{
		return sampled( []( double x ) { return crossing( x ) + 0.01*std::sin( 7.0*x ); },
		                []( double x ) { return crossingPrime( x ) + 0.07*std::cos( 7.0*x ); } );
	}

	std::vector<double> const crossingKnots{ 1.5, 1.42, 1.3, 1.16, 1.05, 0.98 };

	enum class Crossing { None, Table, Knots };

	struct ReactionCase
	{
		std::string name;
		std::size_t species = 2;
		meq::RotatingSource::Closure closure = meq::RotatingSource::Closure::ClosedForm;
		Crossing crossing = Crossing::None;
		bool normalised = false;
	};

	std::vector<ReactionCase> reactionCases()
	{
		std::vector<ReactionCase> out;
		for ( ClosureCase const &c : closureCases )
			for ( Crossing crossing : { Crossing::None, Crossing::Table, Crossing::Knots } )
				for ( bool normalised : { false, true } )
				{
					ReactionCase one;
					one.name = std::string( c.name )
					           + ( crossing == Crossing::None ? ", fixed radius"
					               : crossing == Crossing::Table ? ", midplane on a C^1 table"
					                                             : ", midplane through knots" )
					           + ( normalised ? ", normalised" : "" );
					one.species = c.species;
					one.closure = c.closure;
					one.crossing = crossing;
					one.normalised = normalised;
					out.push_back( one );
				}
		return out;
	}

	/// The case's source on @a tables, its crossing through @a knots where
	/// it is the bordered gauge's; @a axis and @a boundary its labels where
	/// normalised (then the table argument is ( psi - boundary )/span).
	struct Built
	{
		std::shared_ptr<meq::Source> source;
		meq::NormalisedSource *normalised = nullptr;
		double boundary = 0.0, span = 1.0;
	};

	Built build( ReactionCase const &c, std::vector<std::shared_ptr<meq::SplineProfile const>> const &tables,
	             std::vector<double> const &knots = crossingKnots, double axis = 0.4, double boundary = -0.05 )
	{
		auto const profiles = asProfiles( tables );
		auto const gauge = c.crossing == Crossing::None ? meq::RotatingSource::Gauge::FixedRadius
		                                                : meq::RotatingSource::Gauge::Midplane;
		double const reference = c.crossing == Crossing::None ? 1.0 : 0.0;
		std::shared_ptr<meq::Profile const> crossingTable;
		if ( c.crossing == Crossing::Table )
			crossingTable = wavyCrossing();
		else if ( c.crossing == Crossing::Knots )
			crossingTable = meq::crossingThroughKnots(
				std::make_shared<meq::CardinalSpline const>( 0.0, 1.0, knots.size() ), knots );
		Built out;
		if ( c.normalised )
		{
			auto source = std::make_shared<meq::NormalisedRotatingSource>(
				tableSpecies( profiles, c.species ), profiles[ 2*c.species - 1 ], profiles[ 2*c.species ],
				reference, axis, 1.0, c.closure, gauge );
			source->setNormalisation( axis, boundary );
			source->setCurrentScale( 1.7 );
			source->setPlasmaSupport( true );
			if ( crossingTable )
				source->setMidplaneCrossing( crossingTable );
			out.normalised = source.get();
			out.boundary = boundary;
			out.span = axis - boundary;
			out.source = source;
		}
		else
		{
			auto source = std::make_shared<meq::RotatingSource>( tableSpecies( profiles, c.species ),
				profiles[ 2*c.species - 1 ], profiles[ 2*c.species ], reference, 1.0, c.closure, gauge );
			if ( crossingTable )
				source->setMidplaneCrossing( crossingTable );
			out.source = source;
		}
		return out;
	}

	/// dF/dpsi and d2F/dpsi2 under the scope, the inside forms where the
	/// source is normalised -- what reactionAtCut() reads.
	struct Reaction
	{
		double value = 0.0, slope = 0.0, insideValue = 0.0, insideSlope = 0.0;
	};

	Reaction continuousReaction( Built const &b, double radius, double psi )
	{
		meq::ContinuousCurvature const scope;
		Reaction out;
		out.value = b.source->dFdPsi( radius, 0.0, psi );
		BOOST_TEST_REQUIRE( b.source->d2FdPsi2( radius, 0.0, psi, out.slope ) );
		if ( b.normalised )
		{
			out.insideValue = b.normalised->dFdPsiInsidePlasma( radius, 0.0, psi );
			BOOST_TEST_REQUIRE( b.normalised->d2FdPsi2InsidePlasma( radius, 0.0, psi, out.insideSlope ) );
		}
		return out;
	}

	std::vector<double> const interiorKnots{ 0.2, 0.4, 0.6, 0.8 };
	/// sampled()'s five intervals on [ 0, 1 ].
	double const intervalsPerUnit = 5.0;
	std::vector<double> const reactionRadii{ 0.7, 1.3, 1.9 };

	/*
	 * THE LADDERS' SCALE IN AN ENTRY OR A KNOT'S W, four: the entries and
	 * W are order one, and at one the coarse rung's truncation falls under
	 * the closure's rounding of a few ulps per evaluation (miss/spread read
	 * 1.06 on a column of 1e-13) -- dfdpsi_derivatives' ladderScale, for the
	 * same reason.
	 */
	double const entryScale = 4.0;
}

/*
 * CONTINUOUS ACROSS EVERY KNOT UNDER THE SCOPE, AND NOT WITHOUT IT. Either
 * side of each interior knot by d (a millionth of the span): the scoped
 * dF/dpsi -- and the inside form the cut rule reads -- moves by no more than
 * twice what its one-sided slopes carry it, 2 d ( |S_-| + |S_+| ), and the
 * closure's rounding; the control, the same reads outside the scope, jumps
 * by more than that bound at every knot, so the check can see a jump.
 */
BOOST_AUTO_TEST_CASE( theReactionIsContinuousAcrossEveryKnotUnderTheScope )
{
	double const eps = std::numeric_limits<double>::epsilon();
	for ( ReactionCase const &c : reactionCases() )
	{
		Built const b = build( c, wavyTables( c.species ) );
		double const d = 1.0e-6*b.span;
		double worst = 0.0, control = std::numeric_limits<double>::infinity();
		for ( double radius : reactionRadii )
			for ( double x : interiorKnots )
			{
				double const psi = b.boundary + x*b.span;
				Reaction const below = continuousReaction( b, radius, psi - d );
				Reaction const above = continuousReaction( b, radius, psi + d );
				auto check = [ & ]( double lo, double hi, double slopeLo, double slopeHi, char const *what )
				{
					double const bound = 2.0*d*( std::abs( slopeLo ) + std::abs( slopeHi ) )
					                     + 1024.0*eps*( std::abs( lo ) + std::abs( hi ) );
					worst = std::max( worst, std::abs( hi - lo )/bound );
					BOOST_TEST( std::abs( hi - lo ) <= bound, c.name << ": " << what << " at R = " << radius
					            << ", the knot " << x << " moves by " << std::abs( hi - lo ) << " across 2 d, "
					            "against " << bound );
					return bound;
				};
				double const bound = check( below.value, above.value, below.slope, above.slope, "dF/dpsi" );
				if ( b.normalised )
					check( below.insideValue, above.insideValue, below.insideSlope, above.insideSlope,
					       "dF/dpsi from inside" );
				double const jump = std::abs( b.source->dFdPsi( radius, 0.0, psi + d )
				                              - b.source->dFdPsi( radius, 0.0, psi - d ) );
				control = std::min( control, jump/bound );
				BOOST_TEST( jump > bound, c.name << ": outside the scope dF/dpsi at R = " << radius << ", the knot "
				            << x << " moves by " << jump << ", under the bound " << bound << ": the check could not "
				            "see a jump there" );
			}
		std::printf( "    %-56s step/bound %.2e; unscoped jump/bound >= %.2e\n", c.name.c_str(), worst, control );
	}
	std::fflush( stdout );
}

/*
 * d2F/dpsi2 UNDER THE SCOPE IS THE SCOPED dF/dpsi's SLOPE, as EvalGrad()'s
 * d tau/d psi must be the slope of the tau Eval() reads: against a ladder in
 * psi at the midpoints between knots, the inside forms too.
 */
BOOST_AUTO_TEST_CASE( theScopedSecondDerivativeIsTheScopedReactionsSlope )
{
	for ( ReactionCase const &c : reactionCases() )
	{
		Built const b = build( c, wavyTables( c.species ) );
		double worst = 0.0;
		for ( double radius : reactionRadii )
			for ( double x : { 0.1, 0.3, 0.5, 0.7, 0.9 } )
			{
				double const psi = b.boundary + x*b.span;
				Reaction const at = continuousReaction( b, radius, psi );
				for ( bool inside : { false, true } )
				{
					if ( inside && !b.normalised )
						continue;
					meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( inside ? at.insideSlope : at.slope,
						[ & ]( double d )
						{
							Reaction const moved = continuousReaction( b, radius, psi + d );
							return inside ? moved.insideValue : moved.value;
						}, b.span );
					worst = std::max( worst, r.spread > 0.0 ? r.miss/r.spread : r.miss );
					BOOST_CHECK_MESSAGE( r.miss <= r.spread, c.name << ": d2F/dpsi2 " << ( inside ? "from inside " : "" )
					                     << "under the scope at R = " << radius << ", psi = " << psi << " is "
					                     << r.miss << " from the ladder against its spread " << r.spread );
				}
			}
		std::printf( "    %-56s d2F/dpsi2 worst miss/spread %.2e\n", c.name.c_str(), worst );
	}
	std::fflush( stdout );
}

/*
 * THE COLUMNS THE FACE TERM READS ARE THE SCOPED dF/dpsi's DERIVATIVES:
 * tableDerivativesOfDFdPsi() under the scope against a ladder of the scoped
 * dF/dpsi in each table entry, the table moved and the source rebuilt on it;
 * normalisationDerivativesOfDFdPsi() against a ladder in each label, off the
 * knots, where moving a label moves psi_N across a kink; and the
 * bordered gauge's crossingDerivativesOfDFdPsi(), composed as the solver
 * composes knot k's column, against a ladder in that knot's W = R_0^2/2. On
 * a knot, and inside an interval near one.
 */
BOOST_AUTO_TEST_CASE( theScopedColumnsAreTheScopedReactionsDerivatives )
{
	for ( ReactionCase const &c : reactionCases() )
	{
		auto const tables = wavyTables( c.species );
		Built const b = build( c, tables );
		std::vector<meq::SplineProfile const *> handed;
		for ( auto const &table : tables )
			handed.push_back( table.get() );
		LadderTally entries, labels, knots;
		for ( double radius : { 0.7, 1.9 } )
			for ( double x : { 0.4, 0.43, 0.93 } )
			{
				double const psi = b.boundary + x*b.span;
				std::vector<meq::TableDerivative> slope;
				{
					meq::ContinuousCurvature const scope;
					BOOST_TEST_REQUIRE( b.source->tableDerivativesOfDFdPsi( radius, 0.0, psi, handed, slope ) );
				}
				for ( std::size_t t = 0; t < tables.size(); ++t )
					for ( std::size_t e = 0; e < tables[ t ]->entryCount(); ++e )
					{
						meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( entryOf( slope, t, e ),
							[ & ]( double d )
							{
								auto moved = tables;
								std::vector<double> shifted = tables[ t ]->entries();
								shifted[ e ] += d;
								moved[ t ] = tables[ t ]->withEntries( shifted );
								return continuousReaction( build( c, moved ), radius, psi ).value;
							}, entryScale );
						entries.add( r );
						BOOST_CHECK_MESSAGE( r.miss <= r.spread, c.name << ": table " << t << " entry " << e
						                     << " at R = " << radius << ", x = " << x << ": the scoped column is "
						                     << r.miss << " from the ladder against its spread " << r.spread );
					}
				// The labels move psi_N at fixed psi, and the scoped dF/dpsi has
				// a kink at a knot, so their ladder is off the knots.
				bool const onKnot = std::abs( x*intervalsPerUnit - std::round( x*intervalsPerUnit ) ) < 1.0e-12;
				if ( b.normalised && !onKnot )
				{
					double dAxis = 0.0, dBoundary = 0.0;
					{
						meq::ContinuousCurvature const scope;
						BOOST_TEST_REQUIRE( b.normalised->normalisationDerivativesOfDFdPsi( radius, 0.0, psi, dAxis,
						                                                                     dBoundary ) );
					}
					for ( bool axis : { true, false } )
					{
						meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( axis ? dAxis : dBoundary,
							[ & ]( double d )
							{
								Built const moved = build( c, tables, crossingKnots, 0.4 + ( axis ? d : 0.0 ),
								                           -0.05 + ( axis ? 0.0 : d ) );
								return continuousReaction( moved, radius, psi ).value;
							}, b.span );
						labels.add( r );
						BOOST_CHECK_MESSAGE( r.miss <= r.spread, c.name << ": d( dF/dpsi )/d"
						                     << ( axis ? "psi_ax" : "psi_bnd" ) << " under the scope at R = " << radius
						                     << ", x = " << x << " is " << r.miss << " from the ladder against its "
						                     "spread " << r.spread );
					}
				}
				if ( c.crossing != Crossing::Knots )
					continue;
				double dW = 0.0, dWPrime = 0.0, dWDouble = 0.0;
				{
					meq::ContinuousCurvature const scope;
					if ( b.normalised )
						BOOST_TEST_REQUIRE( b.normalised->crossingDerivativesOfDFdPsi( radius, 0.0, psi, dW, dWPrime,
						                                                               dWDouble ) );
					else
						static_cast<meq::RotatingSource const &>( *b.source ).crossingDerivativesOfDFdPsi(
							radius, psi, dW, dWPrime, dWDouble );
				}
				meq::CardinalSpline const basis( 0.0, 1.0, crossingKnots.size() );
				std::vector<double> phi( crossingKnots.size() ), phiPrime( crossingKnots.size() ),
				                    phiCurvature( crossingKnots.size() );
				basis.basis( x, phi.data(), phiPrime.data(), phiCurvature.data() );
				for ( std::size_t k = 0; k < crossingKnots.size(); ++k )
				{
					// Knot k's column in W_k, composed as the solver composes it.
					double const exact = dW*phi[ k ] + dWPrime*phiPrime[ k ] + dWDouble*phiCurvature[ k ];
					meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( exact,
						[ & ]( double d )
						{
							std::vector<double> moved = crossingKnots;
							moved[ k ] = std::sqrt( moved[ k ]*moved[ k ] + 2.0*d );
							return continuousReaction( build( c, tables, moved ), radius, psi ).value;
						}, entryScale );
					knots.add( r );
					BOOST_CHECK_MESSAGE( r.miss <= r.spread, c.name << ": knot " << k << "'s scoped column at R = "
					                     << radius << ", x = " << x << " is " << r.miss << " from the ladder against "
					                     "its spread " << r.spread );
				}
			}
		std::printf( "    %-56s entries %.2e, labels %.2e, crossing knots %.2e\n", c.name.c_str(), entries.worst,
		             labels.worst, knots.worst );
	}
	std::fflush( stdout );
}

/*
 * A SOURCE WHOSE dF/dpsi READS ITS TABLES THROUGH THEIR SLOPES ALONE IS NOT
 * MOVED BY THE SCOPE: the MHD source's p' and g g' tables, to the bit -- so
 * the device's FaceTau, which has no scope, still matches the host's.
 */
BOOST_AUTO_TEST_CASE( theScopeLeavesTheMhdReactionToTheBit )
{
	auto const tables = wavyTables( 2 );
	meq::NormalisedMHDSource source( tables[ 0 ], tables[ 1 ], 0.4, 1.0 );
	source.setNormalisation( 0.4, -0.05 );
	source.setPlasmaSupport( true );
	std::size_t points = 0, moved = 0;
	for ( double radius : reactionRadii )
		for ( double x = 0.0; x <= 1.0; x += 0.0173 )
		{
			double const psi = -0.05 + 0.45*x;
			double plainSlope = 0.0, scopedSlope = 0.0;
			double const plain = source.dFdPsi( radius, 0.0, psi );
			BOOST_TEST_REQUIRE( source.d2FdPsi2( radius, 0.0, psi, plainSlope ) );
			meq::ContinuousCurvature const scope;
			double const scoped = source.dFdPsi( radius, 0.0, psi );
			BOOST_TEST_REQUIRE( source.d2FdPsi2( radius, 0.0, psi, scopedSlope ) );
			moved += ( plain != scoped || plainSlope != scopedSlope ) ? 1 : 0;
			++points;
		}
	BOOST_TEST( points > 150u );
	BOOST_TEST( moved == 0u );
}

BOOST_AUTO_TEST_SUITE_END()

/*
 * ONE SPECIES' BRACKET FROM A CLOSURE (meq::SpeciesClosure, AN-6e).
 *
 * F/( mu0 R^2 ) loses w b and gains w S, b that species' Maxwellian bracket in
 * the closure's own gauge. b is written here a second time, from the source's
 * density() and potential() and the definition N = n exp( chi ) -- geq's form,
 * n T [ N'/N + ( 1 + chi ) T'/T ] -- with N'/N by differences, so nothing of
 * the closure's own algebra is in the control.
 */
namespace
{
	/// R_*( psi ): the gauge's radius.
	double gaugeRadius( meq::RotatingSource const &source, double psi )
	{
		return source.gauge() == meq::RotatingSource::Gauge::Midplane ? crossing( psi ) : source.referenceRadius();
	}

	/// chi of @a species in the gauge where @a pinned's vanishes on R_*.
	double gaugedChi( meq::RotatingSource const &source, std::size_t species, std::size_t pinned, double radius,
	                  double psi )
	{
		double const w = source.omega() ? ( *source.omega() )( psi ) : 0.0;
		meq::Species const &s = source.species()[ species ], &p = source.species()[ pinned ];
		double const r = gaugeRadius( source, psi );
		double const energy = source.potential( radius, psi ) + p.mass*w*w*r*r/( 2.0*p.charge );
		return ( s.charge*energy - 0.5*s.mass*w*w*radius*radius )/( *s.temperature )( psi );
	}

	double maxwellianBracket( meq::RotatingSource const &source, std::size_t species, std::size_t pinned, double radius,
	                          double psi )
	{
		auto const logFlux = [ & ]( double d )
		{
			return std::log( source.density( species, radius, psi + d ) )
			       + gaugedChi( source, species, pinned, radius, psi + d );
		};
		double const slope = meq::tests::fourthOrderDifference( logFlux, 1.0e-3 );
		meq::Species const &s = source.species()[ species ];
		double const t = ( *s.temperature )( psi ), tPrime = s.temperature->prime( psi );
		return source.density( species, radius, psi )
		       *( t*slope + ( 1.0 + gaugedChi( source, species, pinned, radius, psi ) )*tPrime );
	}

	struct ClosureSource
	{
		char const *name;
		meq::RotatingSource source;
		std::size_t species, pinned;
	};
	std::vector<ClosureSource> closureSources()
	{
		std::vector<ClosureSource> out;
		out.push_back( { "two species, fixed radius", makeSource(), 0, 1 } );
		out.push_back( { "two species, static", makeSource( 0.0 ), 0, 1 } );
		out.push_back( { "three species, fixed radius", makeImpuritySource(), 0, 2 } );
		out.push_back( { "two species, midplane", midplaneSource( hydrogenicSpecies(), 1.0, crossingProfile() ), 0, 1 } );
		out.push_back( { "three species, midplane", midplaneSource( impuritySpecies(), 1.0, crossingProfile() ), 0, 2 } );
		out.push_back( { "three species, midplane, carbon in deuterium's gauge",
		                 midplaneSource( impuritySpecies(), 0.7, crossingProfile() ), 1, 0 } );
		return out;
	}

	/// The size of p': what the table is scaled to, so that both parts show.
	double slopeSize( meq::RotatingSource const &source )
	{
		double size = 0.0;
		for ( double psi : testFluxes )
			size = std::max( size, std::fabs( source.dPressureDPsi( 1.0, psi ) ) );
		return size;
	}
}

BOOST_AUTO_TEST_SUITE( species_closure )

BOOST_AUTO_TEST_CASE( theClosureTakesTheMaxwellianBracketOutAndPutsItsTableIn )
{
	for ( ClosureSource const &c : closureSources() )
		for ( double fraction : { 1.0, 0.4 } )
		{
			std::shared_ptr<meq::ClosureTable const> const table = bracketTable( slopeSize( c.source ) );
			meq::RotatingSource closed = c.source;
			closed.setSpeciesClosure( { c.species, c.pinned, fraction, table } );
			double worst = 0.0;
			for ( double radius : testRadii )
				for ( double psi : testFluxes )
					for ( double z : { 0.0, 0.7, -1.3 } )
					{
						double const factor = meq::vacuumPermeability*radius*radius;
						double const bracket = maxwellianBracket( c.source, c.species, c.pinned, radius, psi );
						double const expected = c.source.f( radius, z, psi )
							+ factor*fraction*( table->at( psi, z ).value - bracket );
						double const size = factor*std::max( { std::fabs( bracket ), slopeSize( c.source ) } );
						worst = std::max( worst, std::fabs( closed.f( radius, z, psi ) - expected )/size );
					}
			// The control's log N is differenced at a step of 1e-3: fourth
			// order, 1e-12 of its fifth derivative, and eps/h of its own size.
			BOOST_TEST( worst < 1.0e-9, c.name << ", w = " << fraction << ": F misses by " << worst );
		}
}

/// w = 0 is the source without one, to the bit, in every reading.
BOOST_AUTO_TEST_CASE( noneOfTheClosureIsTheSourceToTheBit )
{
	for ( ClosureSource const &c : closureSources() )
	{
		meq::RotatingSource closed = c.source;
		closed.setSpeciesClosure( { c.species, c.pinned, 0.0, bracketTable( slopeSize( c.source ) ) } );
		for ( double radius : testRadii )
			for ( double psi : testFluxes )
			{
				meq::RotatingSource::PointEvaluation with, without;
				closed.evaluate( radius, 0.7, psi, with );
				c.source.evaluate( radius, 0.7, psi, without );
				BOOST_TEST( with.f == without.f );
				BOOST_TEST( with.dFdPsi == without.dFdPsi );
				BOOST_TEST( with.dFdR == without.dFdR );
				BOOST_TEST( with.dFdZ == without.dFdZ );
			}
	}
}

/// dF/dpsi and the slopes in R and z, each against a ladder of fourth-order
/// differences of F. d2F/dpsi2 is dfdpsi_derivatives'.
BOOST_AUTO_TEST_CASE( everyDerivativeOfTheClosureIsFs )
{
	for ( ClosureSource const &c : closureSources() )
	{
		meq::RotatingSource closed = c.source;
		closed.setSpeciesClosure( { c.species, c.pinned, 0.8, bracketTable( slopeSize( c.source ) ) } );
		auto const hold = [ & ]( char const *what, double exact, std::function<double( double )> const &f, double scale,
		                         double radius, double psi )
		{
			meq::tests::SlopeMiss const miss = meq::tests::slopeAgainstLadder( exact, f, scale );
			BOOST_CHECK_MESSAGE( miss.miss <= miss.spread, c.name << ": " << what << " at R = " << radius << ", psi = "
			                     << psi << " is " << exact << ", " << miss.miss << " from the ladder against its spread "
			                     << miss.spread );
		};
		for ( double radius : testRadii )
			for ( double psi : { 0.15, 0.4, 0.62, 0.85 } )
				for ( double z : { 0.7, -1.3 } )
				{
					double dR = 0.0, dZ = 0.0;
					closed.fSlopes( radius, z, psi, dR, dZ );
					hold( "dF/dR", dR, [ & ]( double d ) { return closed.f( radius + d, z, psi ); }, radius, radius, psi );
					hold( "dF/dz", dZ, [ & ]( double d ) { return closed.f( radius, z + d, psi ); }, std::fabs( z ), radius, psi );
					hold( "dF/dpsi", closed.dFdPsi( radius, z, psi ),
					      [ & ]( double d ) { return closed.f( radius, z, psi + d ); }, 1.0, radius, psi );
				}
	}
}

/// The crossing's columns, F's and dF/dpsi's, and each profile's: against
/// differences of a source whose crossing, or whose profile, is moved.
BOOST_AUTO_TEST_CASE( theColumnsOfTheClosureAreFs )
{
	for ( bool three : { false, true } )
	{
		std::vector<meq::Species> const species = three ? impuritySpecies() : hydrogenicSpecies();
		std::size_t const pinned = species.size() - 1;
		meq::SpeciesClosure const closure{ 0, pinned, 0.8,
			bracketTable( slopeSize( midplaneSource( species, 1.0, crossingProfile() ) ) ) };
		for ( double radius : { 0.85, 1.2 } )
			for ( double psi : { 0.15, 0.62 } )
			{
				double const z = 0.7;
				// W = A + B x + C x^2 moved by a + b( x - psi ) + c( x - psi )^2/2:
				// its value, slope and curvature at psi, one at a time.
				auto const moved = [ & ]( int level, double d )
				{
					auto const w = [ = ]( double x )
					{
						double const s = x - psi;
						return 0.5*crossingSquared( x ) + d*( level == 0 ? 1.0 : level == 1 ? s : 0.5*s*s );
					};
					auto const wPrime = [ = ]( double x )
					{
						double const s = x - psi;
						return 0.5*crossingSquaredPrime( x ) + d*( level == 0 ? 0.0 : level == 1 ? 1.0 : s );
					};
					double const wDoublePrime = crossingC + ( level == 2 ? d : 0.0 );
					meq::RotatingSource source = midplaneSource( species, 1.0, analytic(
						[ = ]( double x ) { return std::sqrt( 2.0*w( x ) ); },
						[ = ]( double x ) { return wPrime( x )/std::sqrt( 2.0*w( x ) ); },
						[ = ]( double x )
						{
							double const r = std::sqrt( 2.0*w( x ) );
							return wDoublePrime/r - wPrime( x )*wPrime( x )/( r*r*r );
						} ) );
					source.setSpeciesClosure( closure );
					return source;
				};
				meq::RotatingSource const source = moved( 0, 0.0 );
				double column[ 2 ] = { 0.0, 0.0 }, second[ 3 ] = { 0.0, 0.0, 0.0 };
				source.crossingDerivatives( radius, psi, column[ 0 ], column[ 1 ] );
				source.crossingDerivativesOfDFdPsi( radius, psi, second[ 0 ], second[ 1 ], second[ 2 ] );
				for ( int level = 0; level < 3; ++level )
				{
					meq::tests::SlopeMiss const reaction = meq::tests::slopeAgainstLadder( second[ level ],
						[ & ]( double d ) { return moved( level, d ).dFdPsi( radius, z, psi ); }, 1.0 );
					BOOST_TEST( reaction.miss <= reaction.spread, "d( dF/dpsi )/dW level " << level << ", " << species.size()
					            << " species: " << reaction.miss << " against " << reaction.spread );
					if ( level == 2 )
						continue;
					meq::tests::SlopeMiss const value = meq::tests::slopeAgainstLadder( column[ level ],
						[ & ]( double d ) { return moved( level, d ).f( radius, z, psi ); }, 1.0 );
					BOOST_TEST( value.miss <= value.spread, "dF/dW level " << level << ", " << species.size()
					            << " species: " << value.miss << " against " << value.spread );
				}

				// Omega's value and slope, through every term the bracket has.
				meq::RotatingSource::ProfileSensitivity const d = source.profileDerivatives( radius, psi );
				for ( int level = 0; level < 2; ++level )
				{
					double const size = std::fabs( ( *source.omega() )( psi ) );
					meq::tests::SlopeMiss const miss = meq::tests::slopeAgainstLadder( level == 0 ? d.omegaValue : d.omegaSlope,
						[ & ]( double shift )
						{
							meq::RotatingSource other( species, std::make_shared<ShiftedProfile const>( rotationProfile(),
								level == 0 ? shift : 0.0, level == 1 ? shift : 0.0, psi ), ggPrimeProfile(), 0.0,
								meq::vacuumPermeability, meq::RotatingSource::Closure::Automatic,
								meq::RotatingSource::Gauge::Midplane );
							other.setMidplaneCrossing( crossingProfile() );
							other.setSpeciesClosure( closure );
							return other.f( radius, z, psi );
						}, size );
					BOOST_TEST( miss.miss <= miss.spread, "dF/d( omega ) level " << level << ", " << species.size()
					            << " species: " << miss.miss << " against " << miss.spread );
				}
			}
	}
}

/// The wrapper: S is per unit Psi, so F carries one 1/span and the label
/// columns are F's; and what cannot be meant is refused.
BOOST_AUTO_TEST_CASE( theNormalisedClosureCarriesTheLabelsAndRefusesProfilesInFlux )
{
	double const axis = 0.35, boundary = -0.2;
	meq::NormalisedRotatingSource source( hydrogenicSpecies(), rotationProfile(), ggPrimeProfile(), referenceRadius, axis );
	meq::SpeciesClosure const closure{ 0, 1, 1.0, bracketTable( slopeSize( makeSource() ) ) };
	source.setSpeciesClosure( closure );
	source.setNormalisation( axis, boundary );
	double const psi = boundary + 0.4*( axis - boundary ), radius = 1.2, z = 0.7;
	BOOST_TEST( source.f( radius, z, psi ) == source.unnormalised().f( radius, z, ( psi - boundary )/( axis - boundary ) )
	                                          /( axis - boundary ) );
	double dAxis = 0.0, dBoundary = 0.0;
	BOOST_TEST_REQUIRE( source.normalisationDerivatives( radius, z, psi, dAxis, dBoundary ) );
	auto const at = [ & ]( double a, double b )
	{
		meq::NormalisedRotatingSource other = source;
		other.setNormalisation( axis + a, boundary + b );
		return other.f( radius, z, psi );
	};
	meq::tests::SlopeMiss const inner = meq::tests::slopeAgainstLadder( dAxis, [ & ]( double d ) { return at( d, 0.0 ); }, 0.5 );
	meq::tests::SlopeMiss const outer = meq::tests::slopeAgainstLadder( dBoundary, [ & ]( double d ) { return at( 0.0, d ); }, 0.5 );
	BOOST_TEST( inner.miss <= inner.spread );
	BOOST_TEST( outer.miss <= outer.spread );

	BOOST_CHECK_THROW( source.setProfilesInFlux( std::make_shared<meq::FluxLabels>() ), std::logic_error );
	BOOST_CHECK_THROW( source.setSpeciesClosure( { 2, 1, 1.0, closure.bracket } ), std::invalid_argument );
	BOOST_CHECK_THROW( source.setSpeciesClosure( { 0, 2, 1.0, closure.bracket } ), std::invalid_argument );
	BOOST_CHECK_THROW( source.setSpeciesClosure( { 0, 1, 1.0, nullptr } ), std::invalid_argument );
	BOOST_CHECK_THROW( source.setSpeciesClosure( { 0, 1, std::nan( "" ), closure.bracket } ), std::invalid_argument );
	meq::NormalisedRotatingSource inFlux( hydrogenicSpecies(), rotationProfile(), ggPrimeProfile(), referenceRadius, axis );
	inFlux.setProfilesInFlux( std::make_shared<meq::FluxLabels>() );
	BOOST_CHECK_THROW( inFlux.setSpeciesClosure( closure ), std::logic_error );
}

BOOST_AUTO_TEST_SUITE_END()
