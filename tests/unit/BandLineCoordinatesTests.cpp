#define BOOST_TEST_MODULE MeqBandLineCoordinatesTests

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "meq/Accuracy.hpp"
#include "meq/BandLineCoordinates.hpp"
#include "meq/InverseBand.hpp"

#include "analytic/CircleBand.hpp"

/*
 * THE LINE MAP'S PRODUCTION IMPLEMENTATION AGAINST THE CIRCLE'S CLOSED FORM
 * (MANTA-EQUILIBRIUM-PLAN.md section 8.5.2). On meq::test::CircleBand every
 * line is a circular arc, theta from theta_-( r ) to theta_+( r ), with its
 * ends tilted so that no line is up-down symmetric: the midplane is theta = 0,
 * and MaNTA's s is theta/theta_+ above it and theta/|theta_-| below. So the
 * conversion from the band's whole-line sigma to s, with sigma_0 off zero on
 * every line, is pinned by a closed form, and its slopes by the closed
 * form's. The tangent along a data direction is held to the central
 * difference of two re-solved bands.
 */

namespace
{
	using meq::test::CircleBand;

	meq::InverseBandOptions options()
	{
		meq::InverseBandOptions o;
		o.psiNodes = 17;
		o.sigmaNodes = 13;
		o.sigmaDomains = 2;
		return o;
	}

	meq::InverseBandSolution solve( meq::InverseBandProblem const &problem )
	{
		meq::BandWarmStartOptions rays;
		rays.radiusLow = 0.25;
		rays.radiusHigh = 1.5;
		std::vector<double> radius, z;
		meq::inverseBandWarmStart( problem, meq::inverseBandPsiAxis( problem, options() ),
		                           meq::inverseBandSigmaAxis( options() ), rays, radius, z );
		return meq::solveInverseBand( problem, options(), radius, z );
	}

	/// The closed form's s at ( R, z ).
	double exactS( CircleBand const &band, double radius, double z )
	{
		double const u = radius - band.centre;
		double const r = std::hypot( u, z );
		double const theta = std::atan2( z, u );
		double const upper = band.endAngle( r, band.upperHeight, band.upperSlope );
		double const lower = band.endAngle( r, band.lowerHeight, band.lowerSlope );
		return theta >= 0.0 ? theta/upper : theta/( -lower );
	}

	struct Points
	{
		std::vector<double> radius, z;
	};

	/// Points well inside the band, above and below the midplane.
	Points points( CircleBand const &band )
	{
		Points out;
		for ( double r : { 0.6, 0.7, 0.82 } )
			for ( double fraction : { -0.7, -0.2, 0.15, 0.6 } )
			{
				double const upper = band.endAngle( r, band.upperHeight, band.upperSlope );
				double const lower = band.endAngle( r, band.lowerHeight, band.lowerSlope );
				double const theta = fraction >= 0.0 ? fraction*upper : -fraction*lower;
				out.radius.push_back( band.centre + r*std::cos( theta ) );
				out.z.push_back( r*std::sin( theta ) );
			}
		return out;
	}
}

BOOST_AUTO_TEST_CASE( sIsTheClosedFormsOnEachHalf )
{
	CircleBand band;
	band.upperHeight = 0.34;
	meq::InverseBandProblem const problem = band.problem();
	meq::InverseBandSolution const s = solve( problem );
	meq::BandLineCoordinates const map( problem, s );
	Points const at = points( band );
	double const target = meq::defaultAccuracyTarget;
	double worst = 0.0, worstSlope = 0.0, sigma0Off = 0.0;
	for ( std::size_t p = 0; p < at.radius.size(); ++p )
	{
		double value = 0.0, dR = 0.0, dZ = 0.0;
		map.at( at.radius[ p ], at.z[ p ], 0.0, value, dR, dZ );
		worst = std::max( worst, std::abs( value - exactS( band, at.radius[ p ], at.z[ p ] ) ) );
		// The closed form's slopes by a central difference of the closed form
		// itself, whose truncation at 1e-6 is 1e-12.
		double const h = 1.0e-6;
		double const eR = ( exactS( band, at.radius[ p ] + h, at.z[ p ] )
		                    - exactS( band, at.radius[ p ] - h, at.z[ p ] ) )/( 2.0*h );
		double const eZ = ( exactS( band, at.radius[ p ], at.z[ p ] + h )
		                    - exactS( band, at.radius[ p ], at.z[ p ] - h ) )/( 2.0*h );
		worstSlope = std::max( worstSlope, std::max( std::abs( dR - eR ), std::abs( dZ - eZ ) )
		                                     /std::max( std::abs( eR ), std::abs( eZ ) ) );
	}
	for ( double psi : { 0.2, 0.3, 0.4 } )
	{
		double sigma0 = 0.0, slope = 0.0;
		map.midplane( psi, sigma0, slope );
		sigma0Off = std::max( sigma0Off, std::abs( sigma0 ) );
	}
	BOOST_TEST_MESSAGE( "s against the closed form " << worst << ", its slopes " << worstSlope
	                                                 << " relative; sigma_0 reaches " << sigma0Off );
	BOOST_TEST( sigma0Off > 0.01, "the fixture's lines are up-down symmetric, so sigma_0 is not exercised" );
	// The band's truncation at these counts, and the slopes one derivative of
	// the collocation polynomial further: a hundred times it.
	BOOST_TEST( worst <= target );
	BOOST_TEST( worstSlope <= 100.0*target );
}

namespace
{
	/// A flux perturbation, smooth and not a function of the circle's psi.
	double perturbation( double radius, double z )
	{
		return 1.0e-2*( std::sin( 3.0*radius ) + radius*z );
	}

	meq::InverseBandProblem moved( meq::InverseBandProblem problem, double by )
	{
		auto const flux = problem.flux;
		problem.flux = [ flux, by ]( std::vector<double> const &radius, std::vector<double> const &z,
		                             std::vector<double> &psi, std::vector<double> &dR, std::vector<double> &dZ )
		{
			flux( radius, z, psi, dR, dZ );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				psi[ m ] += by*perturbation( radius[ m ], z[ m ] );
				dR[ m ] += by*1.0e-2*( 3.0*std::cos( 3.0*radius[ m ] ) + z[ m ] );
				dZ[ m ] += by*1.0e-2*radius[ m ];
			}
		};
		return problem;
	}
}

BOOST_AUTO_TEST_CASE( sMovesWithTheBandAsItsTangentSays )
{
	CircleBand band;
	band.upperHeight = 0.34;
	meq::InverseBandProblem const problem = band.problem();
	meq::InverseBandSolution const s = solve( problem );
	meq::BandLineCoordinates const map( problem, s );
	Points const at = points( band );

	meq::BandDataDirection direction;
	for ( std::size_t node : meq::inverseBandFluxNodes( s ) )
		direction.flux.push_back( perturbation( s.radius[ node ], s.z[ node ] ) );
	direction.source.assign( meq::inverseBandSourceNodes( s ).size(), 0.0 );
	std::vector<double> const exact = map.tangent( at.radius, at.z, direction );

	auto sAt = [ & ]( double by )
	{
		meq::InverseBandProblem const p = moved( problem, by );
		meq::InverseBandSolution const solved = meq::solveInverseBand( p, options(), s.radius, s.z );
		meq::BandLineCoordinates const m( p, solved );
		std::vector<double> out;
		for ( std::size_t q = 0; q < at.radius.size(); ++q )
		{
			double value = 0.0, dR = 0.0, dZ = 0.0;
			m.at( at.radius[ q ], at.z[ q ], 0.0, value, dR, dZ );
			out.push_back( value );
		}
		return out;
	};
	double const e = 1.0e-3;
	std::vector<double> const plus2 = sAt( 2.0*e ), minus2 = sAt( -2.0*e ), plus = sAt( e ), minus = sAt( -e );
	double scale = 0.0, miss = 0.0, spread = 0.0;
	for ( std::size_t q = 0; q < exact.size(); ++q )
	{
		double const fine = ( plus[ q ] - minus[ q ] )/( 2.0*e );
		double const coarse = ( plus2[ q ] - minus2[ q ] )/( 4.0*e );
		double const richardson = ( 4.0*fine - coarse )/3.0;
		scale = std::max( scale, std::abs( exact[ q ] ) );
		miss = std::max( miss, std::abs( richardson - exact[ q ] ) );
		spread = std::max( spread, std::abs( fine - coarse ) );
	}
	BOOST_TEST_MESSAGE( "ds against the Richardson difference " << miss/scale << " of its largest, the rungs "
	                                                              << spread/scale );
	BOOST_TEST_REQUIRE( scale > 0.0 );
	// The rungs' spread holds the difference's truncation; the band's kept
	// LU lags its answer by a Newton step, the step tolerance, read through
	// the tangent -- the band's own coordinates' bound.
	BOOST_TEST( miss <= spread + 4.0*meq::bandStepToleranceFor( meq::bandAccuracyTarget )*scale );
}

/*
 * F READING EACH HALF'S s (InverseBandProblem::sourceHalfSlope, MANTA-
 * EQUILIBRIUM-PLAN.md section 8.5.2): the circle's F plus epsilon s R, s MaNTA's
 * per-half arc length through each line's midplane sigma_0, found from the
 * iterate at every evaluation. The Jacobian carries d sigma_0/d Z exactly:
 * against a central difference of the residual, column by column, at a
 * state off the answer. The band's Newton converges on it, and the kink s
 * has at sigma_0 /= 0 -- the domains split at sigma = 0 -- is measured
 * against the same F reading the whole line's sigma, which has none.
 */
namespace
{
	meq::InverseBandProblem halfArcProblem( CircleBand const &band, double epsilon, bool readsHalfArc )
	{
		meq::InverseBandProblem p = band.problem();
		auto const base = p.source;
		p.source = [ base, epsilon ]( std::vector<double> const &psi, std::vector<double> const &sigma,
		                              std::vector<double> const &radius, std::vector<double> const &z,
		                              std::vector<double> &value, std::vector<double> &dFdR, std::vector<double> &dFdZ )
		{
			base( psi, sigma, radius, z, value, dFdR, dFdZ );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				value[ m ] += epsilon*sigma[ m ]*radius[ m ];
				dFdR[ m ] += epsilon*sigma[ m ];
			}
		};
		if ( readsHalfArc )
			p.sourceHalfSlope = [ epsilon ]( std::vector<double> const &, std::vector<double> const &,
			                                 std::vector<double> const &radius, std::vector<double> const &,
			                                 std::vector<double> &out )
			{
				out.resize( radius.size() );
				for ( std::size_t m = 0; m < radius.size(); ++m )
					out[ m ] = epsilon*radius[ m ];
			};
		return p;
	}

	meq::InverseBandOptions halfArcOptions( std::size_t sigmaNodes )
	{
		meq::InverseBandOptions o = options();
		o.sigmaNodes = sigmaNodes;
		return o;
	}
}

BOOST_AUTO_TEST_CASE( theHalfArcSourcesJacobianIsTheResidualsDerivative )
{
	CircleBand band;
	band.upperHeight = 0.34;
	meq::InverseBandProblem const problem = halfArcProblem( band, 0.3, true );
	meq::InverseBandOptions const o = options();
	meq::BandAxis const psiAxis = meq::inverseBandPsiAxis( problem, o );
	meq::BandAxis const sigmaAxis = meq::inverseBandSigmaAxis( o );
	std::vector<double> radius, z;
	band.exactAt( psiAxis, sigmaAxis, radius, z );
	// Off the answer, smoothly, so that no row is at its root.
	for ( std::size_t m = 0; m < radius.size(); ++m )
	{
		radius[ m ] += 1.0e-3*std::sin( 7.0*radius[ m ] + 3.0*z[ m ] );
		z[ m ] += 1.0e-3*std::cos( 5.0*radius[ m ] - 2.0*z[ m ] );
	}
	std::vector<double> residual, jacobian;
	meq::inverseBandResidual( problem, psiAxis, sigmaAxis, radius, z, residual, &jacobian );
	std::size_t const n = radius.size(), size = 2*n;
	std::vector<double> rowScale( size, 0.0 );
	for ( std::size_t row = 0; row < size; ++row )
		for ( std::size_t c = 0; c < size; ++c )
			rowScale[ row ] = std::max( rowScale[ row ], std::abs( jacobian[ row*size + c ] ) );
	// A LADDER, as InverseBandTests' own: the difference meets each column at
	// second order, so a decade of h takes a hundredth off the gap until
	// round-off, where a wrong entry -- a d sigma_0/d Z missing or wrong --
	// would hold the gap at its own size.
	std::vector<double> gaps, alongZ;
	for ( double const h : { 1.0e-4, 1.0e-5, 1.0e-6 } )
	{
		double worst = 0.0, worstZ = 0.0;
		std::vector<double> plus, minus;
		for ( std::size_t c = 0; c < size; ++c )
		{
			std::vector<double> r = radius, zz = z;
			double &x = c < n ? r[ c ] : zz[ c - n ];
			double const saved = x;
			x = saved + h;
			meq::inverseBandResidual( problem, psiAxis, sigmaAxis, r, zz, plus );
			x = saved - h;
			meq::inverseBandResidual( problem, psiAxis, sigmaAxis, r, zz, minus );
			for ( std::size_t row = 0; row < size; ++row )
			{
				double const difference = ( plus[ row ] - minus[ row ] )/( 2.0*h );
				double const miss = std::abs( difference - jacobian[ row*size + c ] )/rowScale[ row ];
				worst = std::max( worst, miss );
				if ( c >= n )
					worstZ = std::max( worstZ, miss );
			}
		}
		BOOST_TEST_MESSAGE( "the half-arc band's Jacobian at h = " << h << ": worst entry against its central "
		                    "difference, relative to its row, " << worst << "; in the Z columns " << worstZ );
		gaps.push_back( worst );
		alongZ.push_back( worstZ );
	}
	BOOST_TEST( gaps[ 0 ]/gaps[ 1 ] >= 50.0 );
	BOOST_TEST( gaps[ 1 ]/gaps[ 2 ] >= 50.0 );
	BOOST_TEST( alongZ[ 0 ]/alongZ[ 1 ] >= 50.0 );
	BOOST_TEST( gaps[ 2 ] <= 1.0e-6 );
}

BOOST_AUTO_TEST_CASE( theHalfArcBandSolvesAndItsKinkIsMeasured )
{
	CircleBand band;
	band.upperHeight = 0.34;
	std::vector<double> gaps;
	for ( bool readsHalfArc : { true, false } )
	{
		meq::InverseBandProblem const problem = halfArcProblem( band, 0.3, readsHalfArc );
		std::vector<std::vector<double>> at;
		for ( std::size_t sigmaNodes : { std::size_t( 13 ), std::size_t( 25 ) } )
		{
			meq::InverseBandOptions const o = halfArcOptions( sigmaNodes );
			meq::BandWarmStartOptions rays;
			rays.radiusLow = 0.25;
			rays.radiusHigh = 1.5;
			std::vector<double> radius, z;
			meq::inverseBandWarmStart( problem, meq::inverseBandPsiAxis( problem, o ), meq::inverseBandSigmaAxis( o ),
			                           rays, radius, z );
			meq::InverseBandSolution const s = meq::solveInverseBand( problem, o, radius, z );
			std::printf( "  F reading %s, %zu sigma nodes a domain: %zu Newton steps, residuals",
			             readsHalfArc ? "each half's s" : "the whole line's sigma", sigmaNodes, s.steps.size() );
			for ( meq::InverseBandStep const &step : s.steps )
				std::printf( " %.2e", step.residual );
			std::printf( "\n" );
			std::vector<double> positions;
			for ( double psi : { 0.15, 0.25, 0.35 } )
				for ( double sigma : { -0.8, -0.3, 0.05, 0.4, 0.9 } )
				{
					double r = 0.0, zz = 0.0;
					s.at( psi, sigma, r, zz );
					positions.push_back( r );
					positions.push_back( zz );
				}
			at.push_back( positions );
		}
		double gap = 0.0;
		for ( std::size_t q = 0; q < at[ 0 ].size(); ++q )
			gap = std::max( gap, std::abs( at[ 0 ][ q ] - at[ 1 ][ q ] ) );
		std::printf( "  F reading %s: 13 against 25 sigma nodes a domain, %.3e\n",
		             readsHalfArc ? "each half's s" : "the whole line's sigma", gap );
		gaps.push_back( gap );
	}
	// THE KINK'S COST, a stated limit (InverseBandProblem::sourceHalfSlope):
	// s is C^0 at sigma_0 /= 0 and the domains split at 0, so the half-arc
	// band converges algebraically in the sigma count where the smooth one
	// converges spectrally. Asserted only finite and printed; TODO carries
	// domains split at sigma_0 as its fix.
	BOOST_TEST( std::isfinite( gaps[ 0 ] ) );
	BOOST_TEST( std::isfinite( gaps[ 1 ] ) );
}
