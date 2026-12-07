#define BOOST_TEST_MODULE MeqSourceFactoryTests

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "meq/Coils.hpp"
#include "meq/ConductorField.hpp"
#include "meq/Config.hpp"
#include "meq/RotatingSource.hpp"
#include "meq/SourceFactory.hpp"
#include "meq/ThroatPolygon.hpp"

#include "analytic/ManufacturedNonlinear.hpp"
#include "SourceTree.hpp"

namespace
{
	/// A configuration built from a TOML string, so the fixtures are visible
	/// beside the assertions rather than living in a file somewhere.
	meq::Configuration configure( std::string const &body )
	{
		std::string const preamble =
			"[mesh]\n"
			"RMin = 0.6\nRMax = 1.4\nZMin = -0.6\nZMax = 0.6\n"
			"NR = 4\nNZ = 6\n"
			"\n[discretisation]\nPolynomialDegree = 2\n\n";
		return meq::Configuration::fromString( preamble + body, "<SourceFactoryTests>" );
	}

	/// A scratch file removed when the test leaves scope, whatever happens.
	class ScratchFile
	{
		public:
			explicit ScratchFile( std::string const &nameIn, std::string const &contents )
				: name( nameIn )
			{
				std::ofstream out( name );
				out << contents;
			}

			~ScratchFile()
			{
				std::remove( name.c_str() );
			}

			std::string const &fileName() const
			{
				return name;
			}

		private:
			std::string name;
	};

	/// A two-knot spline table in the format SplineProfile::fromStream reads.
	std::string const constantProfileTable =
		"# psi\tf\tf'\n"
		"0.0\t2.5\t0.0\n"
		"1.0\t2.5\t0.0\n"
		"\n";

	/// n( psi ) = 1 + 2 psi. A Hermite cubic through two knots carrying the
	/// exact end slopes IS the linear function -- its cubic and quadratic
	/// coefficients cancel to zero in floating point, not merely to round-off
	/// -- so n'' is exactly zero and the rotating fixtures below have a
	/// derivative that can be written down.
	std::string const linearDensityTable =
		"# psi\tn\tn'\n"
		"0.0\t1.0\t2.0\n"
		"1.0\t3.0\t2.0\n"
		"\n";

	/// T( psi ) = 4, as a file rather than a constant, so that the same profile
	/// can be read both ways and the two required to agree.
	std::string const constantTemperatureTable =
		"# psi\tT\tT'\n"
		"0.0\t4.0\t0.0\n"
		"1.0\t4.0\t0.0\n"
		"\n";

	/// g g'( psi ) = 0.5 + psi, which varies with its argument -- which is what
	/// makes a change of normalisation visible as more than a scale factor.
	std::string const linearGGPrimeTable =
		"# psi\tgg'\td(gg')/dpsi\n"
		"0.0\t0.5\t1.0\n"
		"1.0\t1.5\t1.0\n"
		"\n";
}

BOOST_AUTO_TEST_SUITE( source_factory_tests )

BOOST_AUTO_TEST_CASE( soloviev_matches_a_directly_constructed_source )
{
	meq::Configuration const config = configure(
		"[source]\nType = \"soloviev\"\nA = -0.52\n" );

	auto const built = meq::makeSource( config.getSource(), config.getFileName() );
	meq::SolovievSource const direct( -0.52 );

	for ( double radius = 0.7; radius < 1.35; radius += 0.13 )
	{
		for ( double z = -0.5; z < 0.55; z += 0.21 )
		{
			BOOST_TEST( built->f( radius, z, 0.3 ) == direct.f( radius, z, 0.3 ),
			            boost::test_tools::tolerance( 1.0e-15 ) );
			BOOST_TEST( built->dFdPsi( radius, z, 0.3 ) == direct.dFdPsi( radius, z, 0.3 ),
			            boost::test_tools::tolerance( 1.0e-15 ) );
		}
	}
}

/*
 * THE DRIFT TEST, and the reason SourceFactory.cpp is allowed to restate the
 * Example 5 formula that tests/analytic/ManufacturedNonlinear.hpp also carries.
 *
 * The library must not depend on a test fixture, and the fixture carries the
 * exact solution and its gradient, which the library has no use for. So the
 * source term exists twice. That is only safe while something checks the two
 * agree -- if it did not, one could be corrected and the other left, and a
 * convergence study would quietly measure a different problem from the one the
 * driver runs.
 */
BOOST_AUTO_TEST_CASE( manufactured_agrees_with_the_analytic_fixture )
{
	double const radius0 = -0.5;
	double const kr = 1.15*3.14159265358979323846;
	double const kz = 1.15;

	meq::Configuration const config = configure(
		"[source]\nType = \"manufactured\"\n"
		"R0 = -0.5\nKr = 3.6128315516282616\nKz = 1.15\n"
		"\n[boundary]\nType = \"exact\"\n" );

	auto const built = meq::makeSource( config.getSource(), config.getFileName() );
	meq::analytic::ManufacturedNonlinear const fixture( radius0, kr, kz );

	double worstF = 0.0;
	double worstDerivative = 0.0;

	for ( double radius = 0.65; radius < 1.36; radius += 0.07 )
	{
		for ( double z = -0.55; z < 0.56; z += 0.11 )
		{
			// Probed away from the exact solution as well as on it: the two
			// implementations must agree as functions of psi, not merely at
			// the value that solves the problem.
			for ( double psi : { -0.4, 0.0, fixture.psi( radius, z ), 0.9 } )
			{
				double const scale = 1.0 + std::fabs( fixture.f( radius, z, psi ) );
				worstF = std::max( worstF,
					std::fabs( built->f( radius, z, psi ) - fixture.f( radius, z, psi ) )/scale );
				worstDerivative = std::max( worstDerivative,
					std::fabs( built->dFdPsi( radius, z, psi ) - fixture.dFdPsi( radius, z, psi ) )
					/( 1.0 + std::fabs( fixture.dFdPsi( radius, z, psi ) ) ) );
			}
		}
	}

	BOOST_TEST_MESSAGE( "  factory vs analytic fixture: worst relative difference "
	                    << "in F " << worstF << ", in dF/dpsi " << worstDerivative );
	BOOST_TEST( worstF < 1.0e-14 );
	BOOST_TEST( worstDerivative < 1.0e-14 );
}

BOOST_AUTO_TEST_CASE( manufactured_derivative_matches_a_finite_difference )
{
	meq::Configuration const config = configure(
		"[source]\nType = \"manufactured\"\n"
		"R0 = -0.5\nKr = 3.6128315516282616\nKz = 1.15\n"
		"\n[boundary]\nType = \"exact\"\n" );

	auto const built = meq::makeSource( config.getSource(), config.getFileName() );

	double const step = 1.0e-6;
	for ( double radius = 0.7; radius < 1.35; radius += 0.17 )
	{
		for ( double psi = -0.5; psi < 0.6; psi += 0.25 )
		{
			double const difference =
				( built->f( radius, 0.13, psi + step ) - built->f( radius, 0.13, psi - step ) )
				/( 2.0*step );
			BOOST_TEST( built->dFdPsi( radius, 0.13, psi ) == difference,
			            boost::test_tools::tolerance( 1.0e-6 ) );
		}
	}
}

BOOST_AUTO_TEST_CASE( mhd_reads_its_profile_files )
{
	ScratchFile const pPrime( "meq_test_pprime.dat", constantProfileTable );
	ScratchFile const ggPrime( "meq_test_ggprime.dat", constantProfileTable );

	meq::Configuration const config = configure(
		"[source]\nType = \"mhd\"\n"
		"PPrimeFile = \"" + pPrime.fileName() + "\"\n"
		"GGPrimeFile = \"" + ggPrime.fileName() + "\"\n"
		"Mu0 = 1.0\n" );

	auto const built = meq::makeSource( config.getSource(), config.getFileName() );

	// F = mu0 R^2 p' + gg' = R^2 * 2.5 + 2.5 with mu0 = 1 and both profiles
	// constant at 2.5. Constant in psi, so the derivative vanishes.
	double const radius = 1.2;
	BOOST_TEST( built->f( radius, 0.0, 0.4 ) == radius*radius*2.5 + 2.5,
	            boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST( built->dFdPsi( radius, 0.0, 0.4 ) == 0.0,
	            boost::test_tools::tolerance( 1.0e-12 ) );
}

BOOST_AUTO_TEST_CASE( a_missing_profile_file_names_itself )
{
	meq::Configuration const config = configure(
		"[source]\nType = \"mhd\"\n"
		"PPrimeFile = \"meq_test_no_such_profile.dat\"\n"
		"GGPrimeFile = \"meq_test_no_such_profile.dat\"\n" );

	BOOST_CHECK_EXCEPTION( meq::makeSource( config.getSource(), config.getFileName() ),
		meq::ConfigError,
		[]( meq::ConfigError const &error )
		{
			// The failure is a configuration error, reported as one, naming
			// both the key at fault and the file it could not open -- rather
			// than an I/O error surfacing from somewhere inside the numerics.
			std::string const message( error.what() );
			return error.getKey() == "source.PPrimeFile"
			    && message.find( "meq_test_no_such_profile.dat" ) != std::string::npos;
		} );
}


/*
 * ROTATING SOURCES, from the file to the object.
 *
 * The fixtures below are not a plasma. The masses are kilogrammes of order one
 * and the temperatures Joules of order one, chosen so that the exponent of (96)
 * comes out at exactly 1.25 and the whole answer can be written down; a
 * physical set would put e^(m omega^2 R^2 / 2T) at the mercy of round-off in
 * the twentieth significant figure of the input, which tests the arithmetic of
 * the fixture rather than the arithmetic of the factory. Every physical claim
 * about meq::RotatingSource is made in RotatingSourceTests and in the
 * Rotating*Convergence studies; what is tested here is that the TOML reaches
 * the constructor intact.
 */

BOOST_AUTO_TEST_CASE( rotating_matches_a_hand_computed_value )
{
	ScratchFile const density( "meq_test_rot_density.dat", linearDensityTable );

	meq::Configuration const config = configure(
		"[source]\nType = \"rotating\"\n"
		"Omega = 2.0\n"
		"GGPrime = 0.5\n"
		"ReferenceRadius = 1.0\n"
		"Mu0 = 1.0\n"
		"\n[[source.species]]\n"
		"Name = \"ion\"\n"
		"Mass = 3.0\nCharge = 1.0\nTemperature = 4.0\n"
		"DensityFile = \"" + density.fileName() + "\"\n"
		"\n[[source.species]]\n"
		"Name = \"electron\"\n"
		"Mass = 1.0\nCharge = -1.0\nTemperature = 4.0\n"
		"Neutralising = true\n" );

	auto const built = meq::makeSource( config.getSource(), config.getFileName() );

	/*
	 * THE ARITHMETIC, from docs/rotation.rst's two-species closed form. With
	 * both temperatures
	 * constant and equal, omega constant, and Z = +1 / -1, the two species
	 * share one exponent and the pressure is P0( psi ) exp[ C ( R^2 - R_ref^2 )
	 * / 2 ] with
	 *
	 *     C  = omega^2 ( Z_1 m_2 - Z_2 m_1 )/( Z_1 T_2 - Z_2 T_1 )
	 *        = omega^2 ( m_1 + m_2 )/( T_1 + T_2 )
	 *        = 4 * ( 3 + 1 )/( 4 + 4 )                              = 2
	 *     P0 = n_i0 ( T_i + T_e )                                   = 8 n_i0
	 *
	 * the second line using n_e0 = n_i0, which is what Neutralising asked the
	 * factory to derive. The table gives n_i0 = 1 + 2 psi, so P0' = 16, exactly
	 * and at every psi. At R = 1.5 and R_ref = 1,
	 *
	 *     ( R^2 - R_ref^2 )/2 = ( 2.25 - 1 )/2                       = 0.625
	 *     exponent           = C * 0.625                            = 1.25
	 *     F = mu0 R^2 P0' e^1.25 + g g'
	 *       = 1 * 2.25 * 16 * 3.4903429574597902 + 0.5
	 *       = 125.65234646862629 + 0.5                    = 126.15234646862629
	 *
	 * and dF/dpsi vanishes: P0 is linear, so P0'' = 0, and C is constant, so
	 * the exponent contributes nothing either. That the derivative of a
	 * deliberately affine case is exactly zero is worth asserting -- it is the
	 * Solov'ev rung of the ladder in CLAUDE.md's Testing stance, one step down
	 * from RotatingSourceTests' finite-difference sweep.
	 */
	double const radius = 1.5;
	BOOST_TEST( built->f( radius, 0.1, 0.4 ) == 126.15234646862629,
	            boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST( built->dFdPsi( radius, 0.1, 0.4 ) == 0.0,
	            boost::test_tools::tolerance( 1.0e-12 ) );

	// P0' is constant here, so F is too -- which says the density table was
	// read as the linear profile it is rather than clamped or defaulted.
	BOOST_TEST( built->f( radius, -0.2, 0.9 ) == 126.15234646862629,
	            boost::test_tools::tolerance( 1.0e-12 ) );

	// At R = R_ref the exponent vanishes by the gauge, so F is the static
	// answer: mu0 R_ref^2 P0' + g g' = 16 + 0.5.
	BOOST_TEST( built->f( 1.0, 0.0, 0.4 ) == 16.5,
	            boost::test_tools::tolerance( 1.0e-12 ) );

	// The Neutralising species got the density charge neutrality implies,
	// rather than none: n_e0 = -( Z_i/Z_e ) n_i0 = n_i0.
	auto const *rotating = dynamic_cast<meq::RotatingSource const *>( built.get() );
	BOOST_TEST_REQUIRE( rotating != nullptr );
	BOOST_TEST_REQUIRE( rotating->species().size() == 2u );
	BOOST_TEST( rotating->referenceRadius() == 1.0 );
	BOOST_TEST( ( *rotating->species()[ 1 ].density )( 0.4 ) == 1.8,
	            boost::test_tools::tolerance( 1.0e-14 ) );
	BOOST_TEST( ( *rotating->species()[ 0 ].density )( 0.4 ) == 1.8,
	            boost::test_tools::tolerance( 1.0e-14 ) );
}

/*
 * A SCALE ACTUALLY SCALES, measured through the answer rather than through the
 * profile alone.
 *
 * The same file read twice, once at TemperatureScale = 1 and once at 2. A table
 * arrives in whatever units its author wrote it in -- keV is the usual one --
 * and editing the file to suit meq would make the file a function of which code
 * reads it, so the conversion belongs in the configuration. If it went missing
 * the run would still converge, to an equilibrium of the wrong plasma.
 *
 * Doubling T moves the answer twice over, in opposite directions, which is what
 * makes this a check on the profile rather than on one multiplication:
 *
 *     C  = omega^2 ( m_1 + m_2 )/( T_1 + T_2 )  HALVES,  2    -> 1
 *     P0'= n_i0' ( T_i + T_e )                  DOUBLES, 16   -> 32
 *     F  = 2.25 * 32 * e^0.625 + 0.5
 *        = 134.51370893512 + 0.5                       = 135.01370893512
 */
BOOST_AUTO_TEST_CASE( a_temperature_scale_scales_the_temperature )
{
	ScratchFile const density( "meq_test_scale_density.dat", linearDensityTable );
	ScratchFile const temperature( "meq_test_scale_temperature.dat", constantTemperatureTable );

	auto const source = [ & ]( std::string const &scale )
	{
		return
			"[source]\nType = \"rotating\"\n"
			"Omega = 2.0\nGGPrime = 0.5\nReferenceRadius = 1.0\nMu0 = 1.0\n"
			"\n[[source.species]]\n"
			"Mass = 3.0\nCharge = 1.0\n"
			"TemperatureFile = \"" + temperature.fileName() + "\"\n"
			"TemperatureScale = " + scale + "\n"
			"DensityFile = \"" + density.fileName() + "\"\n"
			"\n[[source.species]]\n"
			"Mass = 1.0\nCharge = -1.0\n"
			"TemperatureFile = \"" + temperature.fileName() + "\"\n"
			"TemperatureScale = " + scale + "\n"
			"Neutralising = true\n";
	};

	meq::Configuration const plain = configure( source( "1.0" ) );
	meq::Configuration const scaled = configure( source( "2.0" ) );

	auto const plainSource = meq::makeSource( plain.getSource(), plain.getFileName() );
	auto const scaledSource = meq::makeSource( scaled.getSource(), scaled.getFileName() );

	// At scale 1 the file reproduces the constant-key fixture above to the last
	// bit, which is what says the two spellings of a profile are one profile.
	BOOST_TEST( plainSource->f( 1.5, 0.1, 0.4 ) == 126.15234646862629,
	            boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST( scaledSource->f( 1.5, 0.1, 0.4 ) == 135.01370893512,
	            boost::test_tools::tolerance( 1.0e-12 ) );

	// And directly: the scale reached the profile, at the value and not merely
	// somewhere in the answer.
	auto const *rotating = dynamic_cast<meq::RotatingSource const *>( scaledSource.get() );
	BOOST_TEST_REQUIRE( rotating != nullptr );
	BOOST_TEST( ( *rotating->species()[ 0 ].temperature )( 0.4 ) == 8.0,
	            boost::test_tools::tolerance( 1.0e-14 ) );
	BOOST_TEST( rotating->species()[ 0 ].temperature->prime( 0.4 ) == 0.0,
	            boost::test_tools::tolerance( 1.0e-14 ) );
}

/*
 * makeNormalisedSource, and what setNormalisation does to the answer.
 *
 * A normalised source has the form F( R, z, psi ) = H( R, z, psi/psi_ax )/psi_ax,
 * so psi_ax enters TWICE -- once as the profile argument and once as the
 * chain-rule factor. The g g' table below is deliberately linear rather than
 * constant so that both are visible: were only the factor moving, halving
 * psi_ax would exactly double the answer, and 632.76/2 = 316.38 is not the
 * 315.88 measured.
 *
 *     psi = 0.08, psi_ax = 0.2  ->  Psi = 0.4, g g' = 0.9
 *         F = ( 125.65234646862629 + 0.9 )/0.2      = 632.7617323431315
 *     psi = 0.08, psi_ax = 0.4  ->  Psi = 0.2, g g' = 0.7
 *         F = ( 125.65234646862629 + 0.7 )/0.4      = 315.88086617156574
 *
 * with 125.652... the mu0 R^2 P0' e^1.25 of the case above, unchanged because
 * P0' is constant in Psi.
 */
BOOST_AUTO_TEST_CASE( a_normalised_rotating_source_answers_for_its_normalisation )
{
	ScratchFile const density( "meq_test_norm_density.dat", linearDensityTable );
	ScratchFile const ggPrime( "meq_test_norm_ggprime.dat", linearGGPrimeTable );

	meq::Configuration const config = configure(
		"[source]\nType = \"rotating\"\n"
		"Omega = 2.0\n"
		"GGPrimeFile = \"" + ggPrime.fileName() + "\"\n"
		"ReferenceRadius = 1.0\nMu0 = 1.0\n"
		"Normalised = true\nPsiAxis = 0.2\n"
		"\n[[source.species]]\n"
		"Mass = 3.0\nCharge = 1.0\nTemperature = 4.0\n"
		"DensityFile = \"" + density.fileName() + "\"\n"
		"\n[[source.species]]\n"
		"Mass = 1.0\nCharge = -1.0\nTemperature = 4.0\n"
		"Neutralising = true\n" );

	BOOST_TEST( config.getSource().isNormalised() == true );
	BOOST_TEST( config.getSource().psiAxisGuess() == 0.2 );

	std::shared_ptr<meq::NormalisedSource> built =
		meq::makeNormalisedSource( config.getSource(), config.getFileName() );
	BOOST_TEST_REQUIRE( built != nullptr );

	// The guess out of the file is where it starts.
	BOOST_TEST( built->normalisation() == 0.2, boost::test_tools::tolerance( 1.0e-14 ) );
	BOOST_TEST( built->f( 1.5, 0.1, 0.08 ) == 632.7617323431315,
	            boost::test_tools::tolerance( 1.0e-12 ) );

	// And the solver moves it, which is what the non-const return is for: this
	// is the call GradShafranovSolver makes before every residual evaluation.
	built->setNormalisation( 0.4 );
	BOOST_TEST( built->normalisation() == 0.4, boost::test_tools::tolerance( 1.0e-14 ) );
	BOOST_TEST( built->f( 1.5, 0.1, 0.08 ) == 315.88086617156574,
	            boost::test_tools::tolerance( 1.0e-12 ) );
}

/// The other normalised source out of the same factory, which is the half that
/// says the normalised plumbing is not rotation's alone. With both tables
/// constant at 2.5 and mu0 = 1, H = R^2 2.5 + 2.5 whatever Psi is, so the whole
/// psi_ax dependence is the chain-rule factor and can be read off.
BOOST_AUTO_TEST_CASE( a_normalised_mhd_source_comes_out_of_the_same_factory )
{
	ScratchFile const pPrime( "meq_test_norm_pprime.dat", constantProfileTable );
	ScratchFile const ggPrime( "meq_test_norm_mhd_ggprime.dat", constantProfileTable );

	meq::Configuration const config = configure(
		"[source]\nType = \"mhd\"\n"
		"PPrimeFile = \"" + pPrime.fileName() + "\"\n"
		"GGPrimeFile = \"" + ggPrime.fileName() + "\"\n"
		"Mu0 = 1.0\n"
		"Normalised = true\nPsiAxis = 0.5\n" );

	std::shared_ptr<meq::NormalisedSource> built =
		meq::makeNormalisedSource( config.getSource(), config.getFileName() );
	BOOST_TEST_REQUIRE( built != nullptr );

	double const radius = 1.2;
	BOOST_TEST( built->f( radius, 0.0, 0.1 ) == ( radius*radius*2.5 + 2.5 )/0.5,
	            boost::test_tools::tolerance( 1.0e-12 ) );

	built->setNormalisation( 0.25 );
	BOOST_TEST( built->f( radius, 0.0, 0.1 ) == ( radius*radius*2.5 + 2.5 )/0.25,
	            boost::test_tools::tolerance( 1.0e-12 ) );
}

/*
 * THE TWO FACTORIES REFUSE EACH OTHER'S CONFIGURATIONS, and the first of the
 * two refusals is the one that matters.
 *
 * meq::NormalisedRotatingSource IS-A meq::Source, so returning one from
 * makeSource would compile and would solve -- with psi_ax frozen at the guess
 * for ever, because nothing would ever call setNormalisation() on it. The run
 * would converge, print rates, and answer a problem the file did not describe.
 * That is the failure mode this project keeps meeting and it is why the guard
 * is a throw rather than a cast.
 *
 * Both messages name the function to use instead, because the reader of this
 * error is holding a file that is right and calling the wrong entry point.
 */
BOOST_AUTO_TEST_CASE( a_normalised_source_must_not_come_out_of_makeSource )
{
	ScratchFile const density( "meq_test_refuse_density.dat", linearDensityTable );

	meq::Configuration const config = configure(
		"[source]\nType = \"rotating\"\n"
		"Omega = 2.0\nGGPrime = 0.5\nReferenceRadius = 1.0\nMu0 = 1.0\n"
		"Normalised = true\nPsiAxis = 0.2\n"
		"\n[[source.species]]\n"
		"Mass = 3.0\nCharge = 1.0\nTemperature = 4.0\n"
		"DensityFile = \"" + density.fileName() + "\"\n"
		"\n[[source.species]]\n"
		"Mass = 1.0\nCharge = -1.0\nTemperature = 4.0\n"
		"Neutralising = true\n" );

	BOOST_CHECK_EXCEPTION( meq::makeSource( config.getSource(), config.getFileName() ),
		meq::ConfigError,
		[]( meq::ConfigError const &error )
		{
			std::string const message( error.what() );
			return error.getKey() == "source.Normalised"
			    && message.find( "makeNormalisedSource" ) != std::string::npos
			    && message.find( "setSource( NormalisedSource &, double )" ) != std::string::npos;
		} );
}

BOOST_AUTO_TEST_CASE( makeNormalisedSource_refuses_an_unnormalised_configuration )
{
	meq::Configuration const config = configure(
		"[source]\nType = \"soloviev\"\nA = -0.52\n" );

	BOOST_CHECK_EXCEPTION( meq::makeNormalisedSource( config.getSource(), config.getFileName() ),
		meq::ConfigError,
		[]( meq::ConfigError const &error )
		{
			std::string const message( error.what() );
			return error.getKey() == "source.Normalised"
			    && message.find( "makeSource" ) != std::string::npos;
		} );
}

/*
 * THE SPECIES CAP, AND WHERE IT ACTUALLY FIRES TODAY.
 *
 * meq::RotatingSource refuses more than meq::maxSpecies = 8, so that the
 * per-quadrature-point work allocates nothing; the factory translates that
 * std::invalid_argument into a ConfigError naming source.species, which is
 * what makes a library rule read as the configuration error it is.
 *
 * ConfigTests asserts the same refusal at PARSE time, which is what Config.hpp
 * documents ("Between two and meq::maxSpecies"). This case is kept beside it
 * rather than instead of it, because the factory is still entitled to refuse a
 * set nobody parsed.
 */
BOOST_AUTO_TEST_CASE( the_factory_refuses_more_species_than_maxSpecies )
{
	// BUILT BY HAND RATHER THAN PARSED, DELIBERATELY. The parser refuses an
	// over-long species list itself now, so this configuration cannot be
	// reached through configure() at all -- ConfigTests owns that half. What is
	// left to test here is the factory's OWN guard, which is not redundant: a
	// SourceConfig is a plain struct with public members, so a caller that
	// builds one directly (a driver assembling a scan, a future GUI) bypasses
	// the parser entirely and would otherwise reach meq::RotatingSource's
	// std::invalid_argument instead of a ConfigError naming the key.
	meq::SourceConfig config;
	config.type = meq::SourceType::Rotating;

	meq::RotatingParameters parameters;
	parameters.referenceRadius = 1.0;
	parameters.mu0 = 1.0;
	parameters.ggPrime = 0.5;

	meq::SpeciesParameters electrons;
	electrons.mass = 1.0;
	electrons.charge = -8.0;
	electrons.temperature = 4.0;
	electrons.neutralising = true;
	parameters.species.push_back( electrons );

	for ( int i = 0; i < 8; ++i )
	{
		meq::SpeciesParameters ion;
		ion.mass = 3.0;
		ion.charge = 1.0;
		ion.temperature = 4.0;
		ion.density = 1.0;
		parameters.species.push_back( ion );
	}

	config.parameters = parameters;
	BOOST_TEST_REQUIRE( config.getRotating().species.size() == 9u );

	BOOST_CHECK_EXCEPTION( meq::makeSource( config, "hand-built.toml" ),
		meq::ConfigError,
		[]( meq::ConfigError const &error )
		{
			std::string const message( error.what() );
			return error.getKey() == "source.species"
			    && message.find( "maxSpecies" ) != std::string::npos;
		} );
}

/*
 * makeCoilSet -- the one door from a [[coils]] block to a meq::CoilSet.
 *
 * NULL WHEN THERE ARE NO COILS, AND THAT IS THE ORDINARY CASE. A caller can
 * then skip the augmentation entirely rather than wrapping its source around a
 * set that adds zero, which is what keeps every existing example bit-identical
 * -- an empty wrapper is cheap but it is not free of the risk of being wrong.
 */
BOOST_AUTO_TEST_CASE( the_coil_factory_builds_what_the_blocks_describe )
{
	std::string const plasma =
		"[source]\nType = \"soloviev\"\nA = 0.5\n\n[boundary]\nType = \"zero\"\n";

	// No blocks at all.
	BOOST_TEST( meq::makeCoilSet( configure( plasma ).getCoils() ) == nullptr );

	meq::Configuration const config = configure(
		plasma +
		"\n[[coils]]\nName = \"PF1\"\n"
		"CentreR = 1.6\nCentreZ = 0.8\nHalfWidth = 0.1\nHalfHeight = 0.05\n"
		"Current = 1.25e6\n"
		"\n[[coils]]\nName = \"PF2\"\n"
		"CentreR = 1.6\nCentreZ = -0.8\nHalfWidth = 0.1\nHalfHeight = 0.05\n"
		"CurrentDensity = -6.25e7\n" );

	auto coils = meq::makeCoilSet( config.getCoils() );
	BOOST_TEST_REQUIRE( coils != nullptr );
	BOOST_TEST_REQUIRE( coils->size() == 2u );

	BOOST_TEST( coils->coil( 0 ).centreR() == 1.6 );
	BOOST_TEST( coils->coil( 0 ).centreZ() == 0.8 );
	BOOST_TEST( coils->coil( 0 ).current() == 1.25e6 );

	// CurrentDensity resolved through the area 4 * 0.1 * 0.05 = 0.02 m^2, so
	// -6.25e7 A/m^2 is -1.25e6 A. NOT an exact comparison: the parse forms the
	// product and floating-point multiplication does not associate, so 1.25e6
	// written directly and 6.25e7 * 0.02 need not be the same double.
	BOOST_TEST( coils->coil( 1 ).current() == -1.25e6,
	            boost::test_tools::tolerance( 1.0e-12 ) );

	// The two together, which is what the driver prints and what Ampere's law
	// over the whole domain is checked against.
	BOOST_TEST( coils->totalCurrent() == 0.0,
	            boost::test_tools::tolerance( 1.0e-9 ) );

	// mu0 is the argument's, not a default buried in CoilSet: a normalised-unit
	// run hands it 1 and every coil term scales with it.
	BOOST_TEST( meq::makeCoilSet( config.getCoils(), 1.0 )->mu0() == 1.0 );
	BOOST_TEST( coils->mu0() == meq::vacuumPermeability );
}

/// A geometry meq::Coil refuses is refused here too, and the message NAMES THE
/// BLOCK -- which the library exception cannot do, since meq::Coil does not
/// know it came from a file. Config catches this one first today; the factory
/// carries the translation because Config's checks and Coil's are separate
/// lists and the day they diverge the diagnostic should still read as a
/// configuration error rather than as a library exception from three layers
/// down.
BOOST_AUTO_TEST_CASE( the_coil_factory_names_the_block_it_refuses )
{
	meq::CoilConfig bad;
	meq::CoilParameters one;
	one.name = "PF-inboard";
	one.centreR = 0.05;          // reaches the axis
	one.halfWidth = 0.10;
	one.halfHeight = 0.05;
	one.current = 1.0e6;
	bad.coils.push_back( one );

	BOOST_CHECK_EXCEPTION( meq::makeCoilSet( bad, meq::vacuumPermeability, "<test>" ),
		meq::ConfigError,
		[]( meq::ConfigError const &error )
		{
			return error.getKey() == "coils[0] (PF-inboard)";
		} );
}

/// makeConductorField() -- THE FACTORY THAT TURNS `[conductors]` INTO psi_c.
///
/// THE NULL RETURN IS THE ASSERTION THAT MATTERS, and it is the one a reader
/// skips. Every shift inside the solver is guarded on a null
/// meq::ConductorField, so a null here is what keeps the meshed route
/// bit-identical, which is a standing requirement on the split. Returning an
/// EMPTY field instead would be a non-null pointer the solver takes, a
/// per-quadrature-point cache built and filled, and every consumer shifted by
/// exactly nought.
BOOST_AUTO_TEST_CASE( the_conductor_factory_builds_only_what_was_asked_for )
{
	meq::CoilConfig coils;
	meq::CoilParameters one;
	one.name = "PF-upper";
	one.centreR = 2.10;
	one.centreZ = 0.60;
	one.halfWidth = 0.05;
	one.halfHeight = 0.05;
	one.current = 1.5e5;
	coils.coils.push_back( one );

	meq::ConductorConfig meshed;
	BOOST_TEST( ( meq::ConductorModel::Meshed == meshed.model ) );
	BOOST_TEST( !meq::makeConductorField( coils, meshed ) );

	// AND NO COILS IS ALSO NULL, whatever the model says -- Config refuses that
	// pair, and the factory must not depend on Config having run.
	meq::ConductorConfig subtracted;
	subtracted.model = meq::ConductorModel::Subtracted;
	meq::CoilConfig const none;
	BOOST_TEST( !meq::makeConductorField( none, subtracted ) );

	auto const rectangles = meq::makeConductorField( coils, subtracted );
	BOOST_REQUIRE( rectangles );
	BOOST_TEST( rectangles->coilCount() == 1u );
	BOOST_TEST( rectangles->filamentCount() == 0u );
	BOOST_TEST( rectangles->totalCurrent() == 1.5e5 );

	// THE FILAMENT MODEL IS A DIFFERENT MACHINE AND NOT A COARSER RECTANGLE.
	// The half-extents are DROPPED rather than averaged into anything, and the
	// current is conserved -- which is the only collapse of a rectangle to a
	// point that leaves the far field alone.
	meq::ConductorConfig filaments;
	filaments.model = meq::ConductorModel::Filament;
	auto const points = meq::makeConductorField( coils, filaments );
	BOOST_REQUIRE( points );
	BOOST_TEST( points->filamentCount() == 1u );
	BOOST_TEST( points->coilCount() == 0u );
	BOOST_TEST( points->totalCurrent() == 1.5e5 );
	BOOST_TEST( points->filament( 0 ).radius() == one.centreR );
	BOOST_TEST( points->filament( 0 ).height() == one.centreZ );

	// AND THE TWO DISAGREE, or the filament mode is a relabelling rather than
	// the per-cent-level different conductor model CS-0 measures. Read
	// well away from the conductor, where both are smooth and the difference is
	// the model rather than a quadrature.
	BOOST_TEST( rectangles->psi( 1.70, 0.0 ) != points->psi( 1.70, 0.0 ),
	            boost::test_tools::tolerance( 0.0 ) );

	// THE QUADRATURE KEY REACHES THE RECTANGLES. Config refuses it on the other
	// two models; here it must actually arrive.
	meq::ConductorConfig graded;
	graded.model = meq::ConductorModel::Subtracted;
	graded.quadratureOrder = 6;
	auto const coarse = meq::makeConductorField( coils, graded );
	BOOST_REQUIRE( coarse );
	BOOST_TEST( coarse->quadratureOrder() == 6 );
	BOOST_TEST( coarse->quadratureOrder() != rectangles->quadratureOrder() );

	// AND A BAD BLOCK IS NAMED, exactly as makeCoilSet() names it: meq::Coil
	// and meq::CurrentFilament do not know they came from a file.
	meq::CoilConfig bad;
	meq::CoilParameters axis;
	axis.name = "PF-inboard";
	axis.centreR = 0.05;
	axis.halfWidth = 0.10;
	axis.halfHeight = 0.05;
	axis.current = 1.0e6;
	bad.coils.push_back( axis );

	BOOST_CHECK_EXCEPTION(
		meq::makeConductorField( bad, subtracted, meq::vacuumPermeability,
		                         "<test>" ),
		meq::ConfigError,
		[]( meq::ConfigError const &error )
		{
			return error.getKey() == "coils[0] (PF-inboard)";
		} );
}

/*
 * PROFILES AS TABLES (PYTHON-PLAN.md, PY-2): A TABLE OF A FILE'S OWN KNOTS IS
 * THE FILE, TO THE BIT.
 *
 * The configuration names the density file and a table of that file's own
 * knots is handed in for the slot; the two sources must agree exactly, value
 * and derivative, at every point asked, because the table path builds the same
 * SplineProfile from the same knots and nothing else. Then the same profile in
 * psi_n, its knots reversed at 1 - Psi with their slopes negated, agrees to the
 * rounding of 1 - x -- it is re-knotted exactly, not resampled.
 */
namespace
{
	/// A normalised two-species rotating source, the density from `densityKeys`.
	std::string rotatingTablesFixture( std::string const &densityKeys,
	                                   std::string const &extra = "" )
	{
		return "[source]\nType = \"rotating\"\n"
		       "Omega = 2.0\nGGPrime = 0.5\nReferenceRadius = 1.0\nMu0 = 1.0\n"
		       "Normalised = true\nPsiAxis = 0.2\n" + extra +
		       "\n[[source.species]]\n"
		       "Name = \"ion\"\n"
		       "Mass = 3.0\nCharge = 1.0\nTemperature = 4.0\n" + densityKeys +
		       "\n[[source.species]]\n"
		       "Name = \"electron\"\n"
		       "Mass = 1.0\nCharge = -1.0\nTemperature = 4.0\n"
		       "Neutralising = true\n";
	}

	/// n( Psi ) = 1 + 2 Psi + Psi^2 - Psi^3 on four knots, as a file's text and
	/// as the knots that text reads back as.
	std::vector<meq::Knot> const cubicDensityKnots = {
		{ 0.0, 1.0, 2.0 },
		{ 0.25, 1.546875, 2.3125 },
		{ 0.75, 2.640625, 1.8125 },
		{ 1.0, 3.0, 1.0 } };

	std::string cubicDensityText()
	{
		std::string text = "# Psi\tn\tn'\n";
		for ( meq::Knot const &k : cubicDensityKnots )
			text += std::to_string( k.psi ) + "\t" + std::to_string( k.value ) + "\t"
			        + std::to_string( k.derivative ) + "\n";
		return text + "\n";
	}

	meq::ProfileTables oneTable( std::string const &slot, meq::ProfileAbscissa abscissa,
	                             std::vector<meq::Knot> knots )
	{
		meq::ProfileTables tables;
		tables[ slot ] = meq::ProfileTable{ abscissa, std::move( knots ) };
		return tables;
	}

	/// The ConfigError `build` throws, by key, or a failure saying none was.
	template < typename Build >
	std::string refusedKey( Build build )
	{
		try
		{
			build();
		}
		catch ( meq::ConfigError const &error )
		{
			return error.getKey();
		}
		return "<not refused>";
	}
}

BOOST_AUTO_TEST_CASE( a_table_of_a_files_own_knots_is_the_file )
{
	// The knots print exactly at std::to_string's six digits, so the file
	// reads back as cubicDensityKnots bit for bit.
	ScratchFile const density( "meq_test_table_density.dat", cubicDensityText() );
	meq::Configuration const config = configure( rotatingTablesFixture(
		"DensityFile = \"" + density.fileName() + "\"\n" ) );

	auto const fromFile = meq::makeNormalisedSource( config.getSource(), config.getFileName() );
	auto const fromTable = meq::makeNormalisedSource( config.getSource(), config.getFileName(),
		oneTable( "species.ion.Density", meq::ProfileAbscissa::Psi, cubicDensityKnots ) );

	// psi, not Psi: a normalised source divides by its axis flux, 0.2 here,
	// so these are Psi = 0.003 to 0.97, inside the table rather than past it.
	for ( double const psi : { 0.0006, 0.022, 0.04, 0.074, 0.1, 0.162, 0.194 } )
		for ( double const radius : { 0.7, 1.0, 1.3 } )
		{
			BOOST_TEST( fromTable->f( radius, 0.1, psi ) == fromFile->f( radius, 0.1, psi ) );
			BOOST_TEST( fromTable->dFdPsi( radius, 0.1, psi )
			            == fromFile->dFdPsi( radius, 0.1, psi ) );
		}

	// AND IN psi_n, THE SAME PROFILE: knots reversed at 1 - Psi, slopes negated.
	std::vector<meq::Knot> inPsiN;
	for ( auto k = cubicDensityKnots.rbegin(); k != cubicDensityKnots.rend(); ++k )
		inPsiN.push_back( meq::Knot{ 1.0 - k->psi, k->value, -k->derivative } );
	auto const fromPsiN = meq::makeNormalisedSource( config.getSource(), config.getFileName(),
		oneTable( "species.ion.Density", meq::ProfileAbscissa::PsiN, inPsiN ) );
	for ( double const psi : { 0.0006, 0.022, 0.074, 0.1, 0.162, 0.194 } )
	{
		BOOST_TEST( fromPsiN->f( 1.1, 0.1, psi ) == fromFile->f( 1.1, 0.1, psi ),
		            boost::test_tools::tolerance( 1.0e-14 ) );
		BOOST_TEST( fromPsiN->dFdPsi( 1.1, 0.1, psi ) == fromFile->dFdPsi( 1.1, 0.1, psi ),
		            boost::test_tools::tolerance( 1.0e-13 ) );
	}
}

/*
 * AND WHAT A TABLE CANNOT DO IS REFUSED BY NAME, each against the key a reader
 * would edit. A table no slot takes, a slot the configuration does not give, a
 * scaled slot, a normalised abscissa for a source in psi itself, a table the
 * spline refuses, and any table at all for a source that is not "rotating".
 */
BOOST_AUTO_TEST_CASE( what_a_table_cannot_do_is_refused_by_name )
{
	std::vector<meq::Knot> const flat = { { 0.0, 1.0, 0.0 }, { 1.0, 1.0, 0.0 } };
	auto const normalised = [ & ]( std::string const &fixture, meq::ProfileTables const &tables )
	{
		meq::Configuration const config = configure( fixture );
		return [ config, tables ]()
		{
			meq::makeNormalisedSource( config.getSource(), config.getFileName(), tables );
		};
	};
	std::string const plain = rotatingTablesFixture( "Density = 1.0\n" );

	// A misspelt slot, and the Neutralising species' density: neither is a
	// profile of this source.
	BOOST_TEST( refusedKey( normalised( plain,
		oneTable( "species.ion.Densty", meq::ProfileAbscissa::Psi, flat ) ) ) == "source" );
	BOOST_TEST( refusedKey( normalised( plain,
		oneTable( "species.electron.Density", meq::ProfileAbscissa::Psi, flat ) ) ) == "source" );

	// Omega is a slot only where the file gives it.
	std::string const still = "[source]\nType = \"rotating\"\n"
		"GGPrime = 0.5\nReferenceRadius = 1.0\nMu0 = 1.0\n"
		"Normalised = true\nPsiAxis = 0.2\n"
		"\n[[source.species]]\nName = \"ion\"\n"
		"Mass = 3.0\nCharge = 1.0\nTemperature = 4.0\nDensity = 1.0\n"
		"\n[[source.species]]\nName = \"electron\"\n"
		"Mass = 1.0\nCharge = -1.0\nTemperature = 4.0\nNeutralising = true\n";
	BOOST_TEST( refusedKey( normalised( still,
		oneTable( "Omega", meq::ProfileAbscissa::Psi, flat ) ) ) == "source.Omega" );

	// A scaled slot: the table and the scale cannot both be meant.
	BOOST_TEST( refusedKey( normalised(
		rotatingTablesFixture( "Density = 1.0\nDensityScale = 2.0\n" ),
		oneTable( "species.ion.Density", meq::ProfileAbscissa::Psi, flat ) ) )
		== "source.species[0].DensityScale" );

	// Knots the spline refuses, named by the key the slot replaces.
	BOOST_TEST( refusedKey( normalised( plain,
		oneTable( "species.ion.Temperature", meq::ProfileAbscissa::Psi,
		          { { 0.5, 1.0, 0.0 }, { 0.5, 2.0, 0.0 } } ) ) )
		== "source.species[0].Temperature" );

	// A normalised abscissa where the profiles are functions of psi itself.
	{
		meq::Configuration const config = configure(
			"[source]\nType = \"rotating\"\n"
			"Omega = 2.0\nGGPrime = 0.5\nReferenceRadius = 1.0\nMu0 = 1.0\n"
			"\n[[source.species]]\nName = \"ion\"\n"
			"Mass = 3.0\nCharge = 1.0\nTemperature = 4.0\nDensity = 1.0\n"
			"\n[[source.species]]\nName = \"electron\"\n"
			"Mass = 1.0\nCharge = -1.0\nTemperature = 4.0\nNeutralising = true\n" );
		for ( meq::ProfileAbscissa const normalisedName : { meq::ProfileAbscissa::Psi,
		                                                    meq::ProfileAbscissa::PsiN,
		                                                    meq::ProfileAbscissa::SqrtPsiN } )
			BOOST_TEST( refusedKey( [ & ]()
			{
				meq::makeSource( config.getSource(), config.getFileName(),
					oneTable( "species.ion.Density", normalisedName, flat ) );
			} ) == "source.Normalised" );
		// "psi" names a profile of psi there, and is taken.
		BOOST_CHECK_NO_THROW( meq::makeSource( config.getSource(), config.getFileName(),
			oneTable( "species.ion.Density", meq::ProfileAbscissa::PoloidalFlux, flat ) ) );
	}

	// Any table for a source whose profiles are not species.
	{
		ScratchFile const pPrime( "meq_test_table_pprime.dat", constantProfileTable );
		meq::Configuration const config = configure(
			"[source]\nType = \"mhd\"\n"
			"PPrimeFile = \"" + pPrime.fileName() + "\"\n"
			"GGPrimeFile = \"" + pPrime.fileName() + "\"\n"
			"Mu0 = 1.0\nNormalised = true\nPsiAxis = 0.5\n" );
		BOOST_TEST( refusedKey( [ & ]()
		{
			meq::makeNormalisedSource( config.getSource(), config.getFileName(),
				oneTable( "PPrime", meq::ProfileAbscissa::Psi, flat ) );
		} ) == "source.Type" );
	}
}

/*
 * THE SPECIES ROUTE WITHOUT ROTATION IS THE STATIC EQUATION, so a tokamak can
 * take profiles as species too (PYTHON-PLAN.md, PY-2). Two species at T = 4,
 * Omega absent, and n( Psi ) = 1 + 2 Psi handed in as a table: p = n ( T_i +
 * T_e ), so p' = 16 everywhere, and an "mhd" source reading p' = 16 and the
 * same g g' from files must give the same F at every point -- the rotating
 * source's exponent is exactly zero without omega.
 */
BOOST_AUTO_TEST_CASE( species_without_rotation_are_the_static_source )
{
	ScratchFile const pPrime( "meq_test_static_pprime.dat",
	                          "0.0 16.0 0.0\n1.0 16.0 0.0\n\n" );
	ScratchFile const ggPrime( "meq_test_static_ggprime.dat",
	                           "0.0 0.5 0.0\n1.0 0.5 0.0\n\n" );
	meq::Configuration const mhd = configure(
		"[source]\nType = \"mhd\"\n"
		"PPrimeFile = \"" + pPrime.fileName() + "\"\n"
		"GGPrimeFile = \"" + ggPrime.fileName() + "\"\n"
		"Mu0 = 1.0\nNormalised = true\nPsiAxis = 0.2\n" );
	meq::Configuration const species = configure(
		"[source]\nType = \"rotating\"\n"
		"GGPrime = 0.5\nReferenceRadius = 1.0\nMu0 = 1.0\n"
		"Normalised = true\nPsiAxis = 0.2\n"
		"\n[[source.species]]\nName = \"ion\"\n"
		"Mass = 3.0\nCharge = 1.0\nTemperature = 4.0\nDensity = 1.0\n"
		"\n[[source.species]]\nName = \"electron\"\n"
		"Mass = 1.0\nCharge = -1.0\nTemperature = 4.0\nNeutralising = true\n" );

	auto const fromFiles = meq::makeNormalisedSource( mhd.getSource(), mhd.getFileName() );
	auto const fromSpecies = meq::makeNormalisedSource( species.getSource(), species.getFileName(),
		oneTable( "species.ion.Density", meq::ProfileAbscissa::Psi,
		          { { 0.0, 1.0, 2.0 }, { 1.0, 3.0, 2.0 } } ) );

	// psi inside the axis flux, 0.2, so Psi = 0.05 to 0.95, inside both
	// tables.
	for ( double const psi : { 0.01, 0.06, 0.12, 0.19 } )
		for ( double const radius : { 0.7, 1.0, 1.35 } )
		{
			BOOST_TEST( fromSpecies->f( radius, 0.2, psi ) == fromFiles->f( radius, 0.2, psi ),
			            boost::test_tools::tolerance( 1.0e-13 ) );
			BOOST_TEST( fromSpecies->dFdPsi( radius, 0.2, psi )
			            == fromFiles->dFdPsi( radius, 0.2, psi ),
			            boost::test_tools::tolerance( 1.0e-12 ) );
		}
}

/*
 * TABLES IN psi ITSELF FOR A NORMALISED SOURCE (PYTHON-PLAN.md, PY-2b): AT ITS
 * LABELS THE SOURCE IS THE SAME SOURCE IN Psi, AND THE LABELS ARE NOT IN IT.
 *
 * The same density, omega and g g' twice: as tables in Psi, and as the tables
 * in psi they map to at psi_ax = 0.25, psi_bnd = 0.02 -- psi = psi_bnd +
 * span Psi, a value's slope divided by the span, and GGPrime, a derivative in
 * the flux, divided by it once more. F and dF/dpsi agree to round-off at those
 * labels. Then the labels move: the Psi source's F moves with them and the
 * psi source's does not, so its label derivatives are zero -- checked against
 * a central difference of F itself, not only read off normalisationDerivatives().
 */
namespace
{
	/// Knots of a table in Psi mapped to psi at the labels; `derivativePower`
	/// 1 for a value, 2 for a derivative in the flux.
	std::vector<meq::Knot> mappedToPsi( std::vector<meq::Knot> const &inPsi, double axis,
	                                    double boundary, int derivativePower )
	{
		double const span = axis - boundary;
		std::vector<meq::Knot> out;
		for ( meq::Knot const &k : inPsi )
		{
			double const valueScale = derivativePower == 2 ? 1.0/span : 1.0;
			out.push_back( meq::Knot{ boundary + span*k.psi, valueScale*k.value,
			                          valueScale*k.derivative/span } );
		}
		if ( span < 0.0 )
			std::reverse( out.begin(), out.end() );
		return out;
	}

	std::string const fluxFixture =
		"[source]\nType = \"rotating\"\n"
		"Omega = 1.0\nGGPrime = 1.0\nReferenceRadius = 1.0\nMu0 = 1.0\n"
		"Normalised = true\nPsiAxis = 0.25\n"
		"\n[[source.species]]\nName = \"ion\"\n"
		"Mass = 3.0\nCharge = 1.0\nTemperature = 4.0\nDensity = 1.0\n"
		"\n[[source.species]]\nName = \"electron\"\n"
		"Mass = 1.0\nCharge = -1.0\nTemperature = 4.0\nNeutralising = true\n";
}

BOOST_AUTO_TEST_CASE( tables_in_psi_are_the_source_in_Psi_at_its_labels )
{
	double const axis = 0.25;
	double const boundary = 0.02;
	std::vector<meq::Knot> const omega = { { 0.0, 0.5, 1.0 }, { 0.5, 1.2, 1.4 }, { 1.0, 2.0, 0.6 } };
	std::vector<meq::Knot> const ggPrime = { { 0.0, 0.3, -0.2 }, { 1.0, 0.1, -0.2 } };

	meq::ProfileTables inPsiTables;
	inPsiTables[ "species.ion.Density" ] = { meq::ProfileAbscissa::Psi, cubicDensityKnots };
	inPsiTables[ "Omega" ] = { meq::ProfileAbscissa::Psi, omega };
	inPsiTables[ "GGPrime" ] = { meq::ProfileAbscissa::Psi, ggPrime };
	meq::ProfileTables inFluxTables;
	inFluxTables[ "species.ion.Density" ] = { meq::ProfileAbscissa::PoloidalFlux,
	                                          mappedToPsi( cubicDensityKnots, axis, boundary, 1 ) };
	inFluxTables[ "Omega" ] = { meq::ProfileAbscissa::PoloidalFlux,
	                            mappedToPsi( omega, axis, boundary, 1 ) };
	inFluxTables[ "GGPrime" ] = { meq::ProfileAbscissa::PoloidalFlux,
	                              mappedToPsi( ggPrime, axis, boundary, 2 ) };

	meq::Configuration const config = configure( fluxFixture );
	auto const inPsi = meq::makeNormalisedSource( config.getSource(), config.getFileName(), inPsiTables );
	auto const inFlux = meq::makeNormalisedSource( config.getSource(), config.getFileName(), inFluxTables );
	inPsi->setNormalisation( axis, boundary );
	inFlux->setNormalisation( axis, boundary );

	for ( double const psi : { 0.03, 0.08, 0.135, 0.2, 0.245 } )
		for ( double const radius : { 0.7, 1.0, 1.3 } )
		{
			BOOST_TEST( inFlux->f( radius, 0.1, psi ) == inPsi->f( radius, 0.1, psi ),
			            boost::test_tools::tolerance( 1.0e-12 ) );
			BOOST_TEST( inFlux->dFdPsi( radius, 0.1, psi ) == inPsi->dFdPsi( radius, 0.1, psi ),
			            boost::test_tools::tolerance( 1.0e-11 ) );

			double dAxis = 1.0, dBoundary = 1.0;
			BOOST_TEST_REQUIRE( inFlux->normalisationDerivatives( radius, 0.1, psi, dAxis, dBoundary ) );
			BOOST_TEST( dAxis == 0.0 );
			BOOST_TEST( dBoundary == 0.0 );
		}

	// AND F ITSELF DOES NOT MOVE WITH THE LABELS, where the Psi source's does.
	double const h = 1.0e-6;
	double const radius = 1.1, psi = 0.12;
	auto const at = [ & ]( std::shared_ptr<meq::NormalisedSource> const &source,
	                       double a, double b )
	{
		source->setNormalisation( a, b );
		return source->f( radius, 0.1, psi );
	};
	double const fluxAxis = ( at( inFlux, axis + h, boundary ) - at( inFlux, axis - h, boundary ) )/( 2.0*h );
	double const fluxBoundary = ( at( inFlux, axis, boundary + h ) - at( inFlux, axis, boundary - h ) )/( 2.0*h );
	double const psiAxis = ( at( inPsi, axis + h, boundary ) - at( inPsi, axis - h, boundary ) )/( 2.0*h );
	double const scale = std::fabs( at( inFlux, axis, boundary ) );
	BOOST_TEST( std::fabs( fluxAxis ) < 1.0e-6*scale );
	BOOST_TEST( std::fabs( fluxBoundary ) < 1.0e-6*scale );
	BOOST_TEST( std::fabs( psiAxis ) > 1.0e-2*scale,
	            "the Psi source does not move with its labels either, so the case cannot tell" );
}

BOOST_AUTO_TEST_CASE( tables_in_psi_take_nothing_in_Psi )
{
	std::vector<meq::Knot> const flatFlux = { { 0.0, 1.0, 0.0 }, { 0.3, 1.0, 0.0 } };
	auto const flux = [ & ]( std::string const &fixture, meq::ProfileTables const &tables )
	{
		meq::Configuration const config = configure( fixture );
		return [ config, tables ]()
		{
			meq::makeNormalisedSource( config.getSource(), config.getFileName(), tables );
		};
	};
	meq::ProfileTables const densityInFlux
		= oneTable( "species.ion.Density", meq::ProfileAbscissa::PoloidalFlux, flatFlux );

	// A density in psi, and GGPrime = 1 as a constant: a d( g^2/2 )/dPsi that
	// moves with the span.
	BOOST_TEST( refusedKey( flux( fluxFixture, densityInFlux ) ) == "source.GGPrime" );

	// GGPrime = 0 is label-free, and with Omega a table in psi too, accepted.
	std::string zeroGG = fluxFixture;
	zeroGG.replace( zeroGG.find( "GGPrime = 1.0" ), 13, "GGPrime = 0.0" );
	meq::ProfileTables both = densityInFlux;
	both[ "Omega" ] = { meq::ProfileAbscissa::PoloidalFlux, flatFlux };
	BOOST_CHECK_NO_THROW( flux( zeroGG, both )() );

	// A table in Psi beside one in psi.
	meq::ProfileTables mixed = both;
	mixed[ "Omega" ] = { meq::ProfileAbscissa::Psi, flatFlux };
	BOOST_TEST( refusedKey( flux( zeroGG, mixed ) ) == "source" );

	// A file in Psi beside a table in psi.
	ScratchFile const density( "meq_test_flux_omega.dat", "0.0 1.0 0.0\n1.0 1.0 0.0\n\n" );
	std::string withFile = zeroGG;
	withFile.replace( withFile.find( "Omega = 1.0" ), 11,
	                  "OmegaFile = \"" + density.fileName() + "\"" );
	BOOST_TEST( refusedKey( flux( withFile, densityInFlux ) ) == "source" );

	// A midplane gauge is refused too, before anything else; it needs a
	// mirror's box to parse at all, so PythonProfiles asks it of the shipped
	// three-species mirror.
}

namespace
{
	/// fluxFixture's source as a mirror's: confined to a box, its inner label
	/// the flux at the electrode, so no PsiAxis.
	std::string const boxFixture =
		"[source]\nType = \"rotating\"\n"
		"Omega = 1.0\nGGPrime = 0.0\nReferenceRadius = 1.0\nMu0 = 1.0\n"
		"Normalised = true\nConfineToPlasma = true\n"
		"SupportShape = \"box\"\nAxialEdge = 0.5\n"
		"\n[[source.species]]\nName = \"ion\"\n"
		"Mass = 3.0\nCharge = 1.0\nTemperature = 4.0\nDensity = 1.0\n"
		"\n[[source.species]]\nName = \"electron\"\n"
		"Mass = 1.0\nCharge = -1.0\nTemperature = 4.0\nNeutralising = true\n"
		"\n[boundary.electrode]\nR = 0.7\nZ = 0.0\n"
		"\n[boundary.limiter]\nR = 1.3\nZ = 0.0\n";
}

/*
 * A TABLE IN R_midplane IS THE TABLE IN Psi IT CAME FROM, through the crossing
 * held for the solve. The crossing here is affine, R_0 = 1.3 - 0.6 Psi, so the
 * cubic in R composed with it is the cubic in Psi on the mapped knots and the
 * two sources agree to rounding; RMidplane's refusals beside it.
 */
BOOST_AUTO_TEST_CASE( a_table_in_R_midplane_is_the_table_in_Psi_through_the_crossing )
{
	double const outerR = 1.3, slope = -0.6;
	auto const crossing = std::make_shared<meq::SplineProfile const>( std::vector<meq::Knot>{
		{ 0.0, outerR, slope }, { 1.0, outerR + slope, slope } } );
	std::vector<meq::Knot> inR;
	for ( auto k = cubicDensityKnots.rbegin(); k != cubicDensityKnots.rend(); ++k )
		inR.push_back( meq::Knot{ outerR + slope*k->psi, k->value, k->derivative/slope } );

	meq::Configuration const config = configure( boxFixture );
	auto const inPsi = meq::makeNormalisedSource( config.getSource(), config.getFileName(),
		oneTable( "species.ion.Density", meq::ProfileAbscissa::Psi, cubicDensityKnots ) );
	auto const throughCrossing = meq::makeNormalisedSource( config.getSource(),
		config.getFileName(),
		oneTable( "species.ion.Density", meq::ProfileAbscissa::RMidplane, inR ), crossing );
	double const axis = 0.25, boundary = 0.02;
	inPsi->setNormalisation( axis, boundary );
	throughCrossing->setNormalisation( axis, boundary );
	for ( double const psi : { 0.03, 0.08, 0.135, 0.2, 0.245 } )
		for ( double const radius : { 0.7, 1.0, 1.3 } )
		{
			BOOST_TEST( throughCrossing->f( radius, 0.1, psi ) == inPsi->f( radius, 0.1, psi ),
			            boost::test_tools::tolerance( 1.0e-13 ) );
			BOOST_TEST( throughCrossing->dFdPsi( radius, 0.1, psi )
			            == inPsi->dFdPsi( radius, 0.1, psi ),
			            boost::test_tools::tolerance( 1.0e-12 ) );
		}

	// No crossing to hold: before the first solve there is no answer.
	BOOST_TEST( refusedKey( [ & ]()
	{
		meq::makeNormalisedSource( config.getSource(), config.getFileName(),
			oneTable( "species.ion.Density", meq::ProfileAbscissa::RMidplane, inR ) );
	} ) == "source" );

	// Not a box: beside an axis each surface crosses z = 0 twice.
	meq::Configuration const tokamak = configure( fluxFixture );
	BOOST_TEST( refusedKey( [ & ]()
	{
		meq::makeNormalisedSource( tokamak.getSource(), tokamak.getFileName(),
			oneTable( "species.ion.Density", meq::ProfileAbscissa::RMidplane, inR ), crossing );
	} ) == "source.SupportShape" );
}

/*
 * THE SLOT TABLES A CALLER ASKS FOR ARE THE OBJECTS THE SOURCE READS. A front
 * end that differentiates with respect to a table's entries tells the tables
 * apart by identity (meq::Source::tableDerivatives()), so the map
 * makeNormalisedSource() fills must hold the very SplineProfile the source
 * holds, under the slot's name, and only this call's tables: a map left over
 * from an earlier call is cleared, and a profile the configuration's own keys
 * supplied is not a table.
 */
BOOST_AUTO_TEST_CASE( the_slot_tables_are_the_profiles_the_source_reads )
{
	meq::Configuration const config = configure( fluxFixture );
	meq::SlotTables slots;
	slots[ "species.ion.Temperature" ] = std::make_shared<meq::SplineProfile const>( cubicDensityKnots );

	auto const source = meq::makeNormalisedSource( config.getSource(), config.getFileName(),
		oneTable( "species.ion.Density", meq::ProfileAbscissa::Psi, cubicDensityKnots ), nullptr, &slots );

	BOOST_TEST_REQUIRE( slots.size() == 1u, "the earlier call's slot is still listed, or a constant is" );
	auto const found = slots.find( "species.ion.Density" );
	BOOST_TEST_REQUIRE( ( found != slots.end() && found->second != nullptr ) );

	std::vector<meq::SplineProfile const *> read;
	source->profileTables( read );
	// Listed at least once: the neutralising species' density is
	// quasineutrality's, read through the ion's, so it may list it again.
	BOOST_TEST( std::count( read.begin(), read.end(), found->second.get() ) >= 1,
	            "the slot's table is not the object the source reads" );

	// And it is the table handed in: its knots, read back at the knots. A
	// wrong table -- another slot's, or the configuration's constant 1 --
	// is off by O( 1 ) at some knot (the values run 1 to 3, the slopes 1 to
	// 2.3), so MEQ's accuracy target, 5e-7 relative, separates the two with
	// the round-off of a Hermite read far below it.
	double const target = 5.0e-7;
	for ( meq::Knot const &k : cubicDensityKnots )
	{
		BOOST_TEST( std::fabs( ( *found->second )( k.psi ) - k.value ) <= target*std::fabs( k.value ) );
		BOOST_TEST( std::fabs( found->second->prime( k.psi ) - k.derivative )
		            <= target*std::fabs( k.derivative ) );
	}
}

/*
 * A TABLE IN psi BESIDE A MIDPLANE GAUGE IS REFUSED: the gauge tabulates the
 * surfaces' midplane crossings in Psi, which would bring the labels back into
 * an F the table in psi made label-free. The same source with the table in
 * Psi is the control.
 */
BOOST_AUTO_TEST_CASE( a_table_in_psi_refuses_the_midplane_gauge )
{
	std::string midplane = boxFixture;
	midplane.replace( midplane.find( "ReferenceRadius = 1.0\n" ), 22, "Gauge = \"midplane\"\n" );
	meq::Configuration const config = configure( midplane );
	BOOST_TEST_REQUIRE( ( config.getSource().getRotating().gauge == meq::RotatingGaugeType::Midplane ) );

	std::vector<meq::Knot> const flatFlux = { { 0.0, 1.0, 0.0 }, { 0.3, 1.0, 0.0 } };
	BOOST_CHECK_NO_THROW( meq::makeNormalisedSource( config.getSource(), config.getFileName(),
		oneTable( "species.ion.Density", meq::ProfileAbscissa::Psi, cubicDensityKnots ) ) );
	BOOST_TEST( refusedKey( [ & ]()
	{
		meq::makeNormalisedSource( config.getSource(), config.getFileName(),
			oneTable( "species.ion.Density", meq::ProfileAbscissa::PoloidalFlux, flatFlux ) );
	} ) == "source.Gauge" );
}

/*
 * THE MANUFACTURED SOURCE'S SECOND DERIVATIVE, which a reaction-following tau
 * reads: it answers, and it is dFdPsi()'s own derivative. Checked against a
 * central difference of dFdPsi(), whose truncation error is h^2/6 times the
 * third derivative, R e^( -psi ) here, so h^2 R e^( -psi ) bounds it with
 * room for the difference's own rounding, eps |dF/dpsi|/h.
 */
BOOST_AUTO_TEST_CASE( manufactured_second_derivative_is_the_derivative_of_dfdpsi )
{
	meq::Configuration const config = configure(
		"[source]\nType = \"manufactured\"\n"
		"R0 = -0.5\nKr = 3.6128315516282616\nKz = 1.15\n"
		"\n[boundary]\nType = \"exact\"\n" );
	auto const built = meq::makeSource( config.getSource(), config.getFileName() );

	double const step = 1.0e-3;
	for ( double radius = 0.7; radius < 1.35; radius += 0.17 )
	{
		for ( double psi = -0.5; psi < 0.6; psi += 0.25 )
		{
			double second = 0.0;
			BOOST_TEST_REQUIRE( built->d2FdPsi2( radius, 0.13, psi, second ) );
			double const difference =
				( built->dFdPsi( radius, 0.13, psi + step ) - built->dFdPsi( radius, 0.13, psi - step ) )
				/( 2.0*step );
			double const bound = step*step*radius*std::exp( -( psi - step ) )
			                     + 8.0*std::numeric_limits<double>::epsilon()
			                       *std::fabs( built->dFdPsi( radius, 0.13, psi ) )/step;
			BOOST_TEST( std::fabs( second - difference ) <= bound,
			            "d2F/dpsi2 at R = " << radius << ", psi = " << psi << " is " << second
			            << " against the difference " << difference );
		}
	}
}

/*
 * A FILAMENT STACK IS THE BLOCK'S OWN, THEN [conductors] FilamentSize'S, in
 * that order (makeConductorField()). The size gives
 * ceil( 2 HalfWidth/FilamentSize ) by ceil( 2 HalfHeight/FilamentSize ) cells,
 * the extents chosen so neither ratio is near an integer; either way the
 * block's current is conserved and its centroid stays at its centre.
 */
BOOST_AUTO_TEST_CASE( a_filament_stack_is_the_blocks_own_before_the_sized_one )
{
	meq::CoilConfig coils;
	meq::CoilParameters block;
	block.name = "PF";
	block.centreR = 1.5;
	block.centreZ = 0.25;
	block.halfWidth = 0.0625;
	block.halfHeight = 0.1875;
	block.current = 2.4e5;
	coils.coils.push_back( block );

	meq::ConductorConfig sized;
	sized.model = meq::ConductorModel::Filament;
	sized.filamentSize = 0.05;

	auto const check = [ & ]( meq::ConductorField const &field, std::size_t expected, char const *what )
	{
		BOOST_TEST_REQUIRE( field.filamentCount() == expected, what );
		double current = 0.0, momentR = 0.0, momentZ = 0.0;
		for ( std::size_t i = 0; i < field.filamentCount(); ++i )
		{
			meq::CurrentFilament const &one = field.filament( i );
			BOOST_TEST( std::fabs( one.radius() - block.centreR ) < block.halfWidth, what );
			BOOST_TEST( std::fabs( one.height() - block.centreZ ) < block.halfHeight, what );
			current += one.current();
			momentR += one.current()*one.radius();
			momentZ += one.current()*one.height();
		}
		// A filament lost or counted twice moves the current by 1/expected,
		// and a stack off centre by a cell; MEQ's accuracy target, 5e-7
		// relative, is far below both and far above the sum's round-off.
		double const target = 5.0e-7;
		BOOST_TEST( std::fabs( current - block.current ) <= target*block.current, what );
		BOOST_TEST( std::fabs( momentR/current - block.centreR ) <= target*block.centreR, what );
		BOOST_TEST( std::fabs( momentZ/current - block.centreZ ) <= target*block.centreR, what );
	};

	// ceil( 0.125/0.05 ) = ceil( 2.5 ) = 3 by ceil( 0.375/0.05 ) = ceil( 7.5 ) = 8.
	auto const bySize = meq::makeConductorField( coils, sized );
	BOOST_TEST_REQUIRE( bySize );
	check( *bySize, 24u, "the stack FilamentSize gives" );

	// The block's own stack overrides the size.
	coils.coils.front().filamentsR = 2;
	coils.coils.front().filamentsZ = 5;
	auto const own = meq::makeConductorField( coils, sized );
	BOOST_TEST_REQUIRE( own );
	check( *own, 10u, "the block's own stack" );
}

/*
 * THE UNKNOWN CURRENTS OF AN INVERSE SOLVE (makeFreeCircuits()): every free
 * coil outside a circuit as its own one-member circuit, in file order, then
 * every free circuit, its members in the order the circuit lists them and
 * each with its signed multiplier. A circuit that is not free is data and is
 * not an unknown; nor is a fixed coil.
 */
BOOST_AUTO_TEST_CASE( the_free_circuits_are_the_free_coils_then_the_free_circuits )
{
	auto const coil = []( std::string const &name, double centreR, double centreZ,
	                      std::string const &extra )
	{
		return "[[coils]]\nName = \"" + name + "\"\nCentreR = " + std::to_string( centreR )
		       + "\nCentreZ = " + std::to_string( centreZ )
		       + "\nHalfWidth = 0.05\nHalfHeight = 0.04\n" + extra + "\n";
	};
	meq::Configuration const config = configure(
		"[source]\nType = \"mhd\"\nPPrimeFile = \"pprime.dat\"\nGGPrimeFile = \"ggprime.dat\"\n"
		"Normalised = true\nPsiAxis = 0.1\n\n[boundary]\nType = \"zero\"\n\n"
		+ coil( "PU", 1.2, 0.5, "" )
		+ coil( "F1", 1.2, 0.3, "Current = 1.0e5\nFree = true\n" )
		+ coil( "PL", 1.2, -0.5, "" )
		+ coil( "Fixed", 1.2, 0.1, "Current = 3.0e5\n" )
		+ coil( "F2", 1.2, -0.3, "Current = -2.0e5\nFree = true\n" )
		+ coil( "QU", 0.9, 0.5, "" )
		+ coil( "QL", 0.9, -0.5, "" )
		+ "[[circuits]]\nName = \"Q\"\nCurrent = 5.0e4\n"
		  "Coils = [ { Name = \"QU\", Multiplier = 1.0 }, { Name = \"QL\", Multiplier = 1.0 } ]\n"
		  "\n[[circuits]]\nName = \"P\"\nCurrent = 1.0e5\nFree = true\n"
		  "Coils = [ { Name = \"PL\", Multiplier = -2.0 }, { Name = \"PU\", Multiplier = 2.0 } ]\n"
		  "\n[inverse]\n[[inverse.isoflux]]\nR1 = 1.0\nZ1 = 0.2\nR2 = 1.0\nZ2 = -0.2\n" );

	std::vector<meq::FreeCircuit> const unknowns = meq::makeFreeCircuits( config.getCoils() );
	BOOST_TEST_REQUIRE( unknowns.size() == 3u );

	BOOST_TEST( unknowns[ 0 ].name == "F1" );
	BOOST_TEST( ( unknowns[ 0 ].coils == std::vector<std::size_t>{ 1 } ) );
	BOOST_TEST( ( unknowns[ 0 ].multipliers == std::vector<double>{ 1.0 } ) );

	BOOST_TEST( unknowns[ 1 ].name == "F2" );
	BOOST_TEST( ( unknowns[ 1 ].coils == std::vector<std::size_t>{ 4 } ) );
	BOOST_TEST( ( unknowns[ 1 ].multipliers == std::vector<double>{ 1.0 } ) );

	BOOST_TEST( unknowns[ 2 ].name == "P" );
	BOOST_TEST( ( unknowns[ 2 ].coils == std::vector<std::size_t>{ 2, 0 } ) );
	BOOST_TEST( ( unknowns[ 2 ].multipliers == std::vector<double>{ -2.0, 2.0 } ) );

	// Nothing free, nothing unknown.
	meq::CoilConfig fixed;
	fixed.coils.push_back( config.getCoils().coils[ 3 ] );
	BOOST_TEST( meq::makeFreeCircuits( fixed ).empty() );
}

/*
 * A MIRROR'S BOX ENDS, FITTED TO THE FIELD (throatPolygonsOf()), on the
 * suite's mirror, tests/data/mirror-rotating.toml: two equal coil packs at
 * z = -1.5 and +1.5, AxialEdge = 1.5, the plasma box out to PlasmaRMax = 0.75
 * and the generator's arc at Radius = 3.4. What a caller relies on:
 *
 *   * the lower end first, each starting at its throat ( 0, -+AxialEdge )
 *     exactly and ending on the arc;
 *   * each followed along the field to the plasma box's outer radius and
 *     straight beyond it, unless the caller says how far;
 *   * the upper end the lower reflected, the coils being an equal pair about
 *     z = 0. Each end's vertices lie on its curve and a face is off the curve
 *     by at most its length times the face angle, so the reflection agrees
 *     to the largest mesh size times the face angle;
 *   * the geometry the same whether the conductors are meshed or subtracted as
 *     rectangles: meshed conductors are evaluated as their rectangles.
 */
namespace
{
	std::string mirrorText()
	{
		return meq::test::shippedConfig( "tests/data/mirror-rotating.toml" );
	}

	/// @a text with every occurrence of @a from replaced by @a to; there must
	/// be @a count of them, so an edit that misses fails here and not later.
	std::string replaced( std::string text, std::string const &from, std::string const &to, int count = 1 )
	{
		int seen = 0;
		for ( std::size_t at = text.find( from ); at != std::string::npos; at = text.find( from, at + to.size() ) )
		{
			text.replace( at, from.size(), to );
			++seen;
		}
		BOOST_TEST_REQUIRE( seen == count, "'" << from << "' occurs " << seen << " times, not " << count );
		return text;
	}

	meq::Configuration mirrorConfiguration( std::string const &text )
	{
		return meq::Configuration::fromString( text, "<mirror-rotating>" );
	}
}

BOOST_AUTO_TEST_CASE( a_mirrors_box_ends_start_at_its_throats_and_end_on_the_arc )
{
	double const edge = 1.5, arc = 3.4, plasmaRMax = 0.75, size = 0.4;
	meq::Configuration const config = mirrorConfiguration( mirrorText() );
	BOOST_TEST_REQUIRE( meq::boxEndsFitted( config ) );

	std::vector<meq::ThroatPolygon> const ends = meq::throatPolygonsOf( config );
	BOOST_TEST_REQUIRE( ends.size() == 2u );
	// An end that stops short of the arc, or overshoots it, is off by a
	// step, O( size ); MEQ's accuracy target, 5e-7 of the arc, is far below
	// that and far above the projection's round-off.
	double const onArc = 5.0e-7*arc;
	for ( std::size_t side = 0; side < 2; ++side )
	{
		meq::ThroatPolygon const &end = ends[ side ];
		BOOST_TEST_REQUIRE( end.radius.size() >= 3u );
		BOOST_TEST( end.radius.front() == 0.0 );
		BOOST_TEST( end.z.front() == ( side == 0 ? -edge : edge ) );
		BOOST_TEST( std::fabs( std::hypot( end.radius.back(), end.z.back() ) - arc ) <= onArc );
		// Followed to the plasma box's outer radius, then one straight face.
		BOOST_TEST( end.followedTo + 2 == end.radius.size() );
		BOOST_TEST( end.radius[ end.followedTo ] >= plasmaRMax );
		BOOST_TEST( end.radius[ end.followedTo - 1 ] < plasmaRMax );
	}

	double worst = 0.0;
	for ( std::size_t i = 0; i < ends[ 1 ].radius.size(); ++i )
		worst = std::max( worst, std::fabs( meq::aboveThroatPolygon( ends[ 0 ], ends[ 1 ].radius[ i ],
		                                                             -ends[ 1 ].z[ i ] ) ) );
	double const faceAngle = std::max( ends[ 0 ].faceAngle, ends[ 1 ].faceAngle );
	BOOST_TEST_MESSAGE( "  the upper end reflected is off the lower by " << worst << " against "
	                    << size*faceAngle );
	BOOST_TEST( worst <= size*faceAngle );

	// A reach the caller gives is the one followed.
	meq::ThroatPolygonOptions shorter;
	shorter.followTo = 0.5;
	std::vector<meq::ThroatPolygon> const shortReach = meq::throatPolygonsOf( config, shorter );
	BOOST_TEST_REQUIRE( shortReach.size() == 2u );
	for ( meq::ThroatPolygon const &end : shortReach )
	{
		BOOST_TEST( end.radius[ end.followedTo ] >= 0.5 );
		BOOST_TEST( end.radius[ end.followedTo - 1 ] < 0.5 );
	}
}

BOOST_AUTO_TEST_CASE( meshed_conductors_fit_the_ends_as_their_rectangles )
{
	std::string const rectangles = replaced( mirrorText(), "FilamentsR = 1\nFilamentsZ = 10\n", "", 2 );
	auto const ends = [ & ]( std::string const &model )
	{
		return meq::throatPolygonsOf( mirrorConfiguration(
			replaced( rectangles, "Model = \"filament\"", "Model = \"" + model + "\"" ) ) );
	};
	std::vector<meq::ThroatPolygon> const meshed = ends( "meshed" );
	std::vector<meq::ThroatPolygon> const subtracted = ends( "subtracted" );
	// The same Coil rectangles into the same ConductorField either way, so the
	// same arithmetic, and the ends agree to the bit.
	BOOST_TEST_REQUIRE( meshed.size() == 2u );
	BOOST_TEST_REQUIRE( subtracted.size() == 2u );
	for ( std::size_t side = 0; side < 2; ++side )
	{
		BOOST_TEST( meshed[ side ].radius == subtracted[ side ].radius, boost::test_tools::per_element() );
		BOOST_TEST( meshed[ side ].z == subtracted[ side ].z, boost::test_tools::per_element() );
	}
}

BOOST_AUTO_TEST_CASE( box_ends_are_refused_where_there_is_nothing_to_fit )
{
	auto const message = []( meq::Configuration const &config )
	{
		try
		{
			meq::throatPolygonsOf( config );
		}
		catch ( std::invalid_argument const &error )
		{
			return std::string( error.what() );
		}
		return std::string( "<not refused>" );
	};

	// A box on a rectangle mesh: no generator, so no ends to fit.
	meq::Configuration const rectangle = configure( boxFixture );
	BOOST_TEST( rectangle.getSource().supportIsBox() );
	BOOST_TEST( !meq::boxEndsFitted( rectangle ) );
	BOOST_TEST( message( rectangle ).find( "not fitted" ) != std::string::npos, message( rectangle ) );

	// Not a box at all.
	BOOST_TEST( !meq::boxEndsFitted( configure( fluxFixture ) ) );

	// A fitted box with no conductors: no field to fit them to.
	std::string text = mirrorText();
	std::size_t const from = text.find( "\n[conductors]\n" );
	std::size_t const to = text.find( "\n[output]\n" );
	BOOST_TEST_REQUIRE( ( from != std::string::npos && to != std::string::npos && from < to ) );
	text.erase( from, to - from );
	meq::Configuration const bare = mirrorConfiguration( text );
	BOOST_TEST_REQUIRE( bare.getCoils().coils.empty() );
	BOOST_TEST( meq::boxEndsFitted( bare ) );
	BOOST_TEST( message( bare ).find( "[[coils]]" ) != std::string::npos, message( bare ) );
}

BOOST_AUTO_TEST_SUITE_END()
