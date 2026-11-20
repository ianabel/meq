/*
 * meq::NaturalMonotonicity -- the bordered Newton's step acceptance, tested on
 * small dense systems before any solver is attached to it.
 *
 * Each case drives a dense error-oriented Newton written here from the
 * reference's algorithm (Deuflhard 2004, section 3.3, NLEQ-ERR), with the
 * acceptance, predictor and corrector taken from the unit under test, so a
 * rule that is wrong shows as a solve that diverges, crawls or loses the
 * property that is the reason for the test.
 *
 * WHAT EACH CASE WOULD CATCH: a corrector with the wrong power of lambda or a
 * predictor with a ratio inverted crawls on arctan from 10, where undamped
 * Newton diverges (the control); a test on a residual norm loses AFFINE
 * COVARIANCE, so the same solve with its equations rescaled takes different
 * dampings (the Armijo control does, by construction); and an off-default
 * constant that is read nowhere passes the default's case unchanged.
 */
#define BOOST_TEST_MODULE MeqNaturalMonotonicityTests
#include <boost/test/unit_test.hpp>

#include "NaturalMonotonicity.hpp"

#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <vector>

namespace
{
	using Vec = std::array<double, 2>;
	using Mat = std::array<double, 4>;   // row-major 2 x 2

	double norm( Vec const &v ) { return std::hypot( v[ 0 ], v[ 1 ] ); }

	Vec solve( Mat const &a, Vec const &b )
	{
		double const det = a[ 0 ]*a[ 3 ] - a[ 1 ]*a[ 2 ];
		return { ( a[ 3 ]*b[ 0 ] - a[ 1 ]*b[ 1 ] )/det, ( a[ 0 ]*b[ 1 ] - a[ 2 ]*b[ 0 ] )/det };
	}

	struct Problem
	{
		std::function<Vec( Vec const & )> f;
		std::function<Mat( Vec const & )> jacobian;
	};

	struct Run
	{
		bool converged = false;
		int steps = 0;
		Vec x{};
		std::vector<double> dampings;
		int trials = 0;
	};

	enum class Acceptance { Natural, ArmijoOnResidual };

	/// A dense damped Newton: the bordered loop's acceptance on a 2 x 2.
	Run newton( Problem const &p, Vec x, meq::MonotonicityControl const &control,
	            Acceptance acceptance = Acceptance::Natural, int maxSteps = 60, double tolerance = 1.0e-12 )
	{
		Run run;
		double previousCorrection = 0.0, previousDamping = 1.0;
		Vec accepted{};
		bool havePrevious = false;
		for ( int k = 0; k < maxSteps; ++k )
		{
			Mat const j = p.jacobian( x );
			Vec const fx = p.f( x );
			Vec dx = solve( j, fx );
			dx = { -dx[ 0 ], -dx[ 1 ] };
			double const correction = norm( dx );
			if ( correction <= tolerance )
			{
				x = { x[ 0 ] + dx[ 0 ], x[ 1 ] + dx[ 1 ] };
				run.converged = true;
				run.steps = k;
				run.x = x;
				return run;
			}
			double lambda = 1.0;
			if ( havePrevious && acceptance == Acceptance::Natural )
			{
				Vec const d{ accepted[ 0 ] - dx[ 0 ], accepted[ 1 ] - dx[ 1 ] };
				lambda = meq::predictedDamping( meq::monotonicityPredictor( previousCorrection, norm( accepted ),
				                                                            norm( d ), correction, previousDamping ),
				                                control );
			}
			bool reduced = false, taken = false;
			Vec simplified{};
			while ( lambda >= control.minimumDamping && run.trials < 100000 )
			{
				++run.trials;
				Vec const trial{ x[ 0 ] + lambda*dx[ 0 ], x[ 1 ] + lambda*dx[ 1 ] };
				Vec const ft = p.f( trial );
				bool pass = false;
				double mu = 0.0;
				if ( acceptance == Acceptance::Natural )
				{
					Vec bar = solve( j, ft );
					bar = { -bar[ 0 ], -bar[ 1 ] };
					double const theta = norm( bar )/correction;
					Vec const dev{ bar[ 0 ] - ( 1.0 - lambda )*dx[ 0 ], bar[ 1 ] - ( 1.0 - lambda )*dx[ 1 ] };
					mu = meq::monotonicityCorrector( correction, lambda, norm( dev ) );
					pass = meq::monotonicityPasses( theta, lambda, control );
					simplified = bar;
				}
				else
					pass = norm( ft ) < ( 1.0 - 1.0e-4*lambda )*norm( fx );
				if ( !pass )
				{
					reduced = true;
					lambda = acceptance == Acceptance::Natural ? meq::rejectedDamping( mu, lambda, control )
					                                           : 0.5*lambda;
					continue;
				}
				if ( acceptance == Acceptance::Natural )
				{
					double const longer = meq::increasedDamping( mu, lambda, reduced, control );
					if ( longer > 0.0 )
					{
						lambda = longer;
						continue;
					}
				}
				x = trial;
				taken = true;
				break;
			}
			if ( !taken )
			{
				run.steps = k;
				run.x = x;
				return run;
			}
			run.dampings.push_back( lambda );
			previousCorrection = correction;
			previousDamping = lambda;
			accepted = simplified;
			havePrevious = true;
		}
		run.steps = maxSteps;
		run.x = x;
		return run;
	}

	/// atan( x ) = 0 in the first component, the second linear and decoupled.
	Problem arctan()
	{
		return { []( Vec const &x ) { return Vec{ std::atan( x[ 0 ] ), x[ 1 ] - 1.0 }; },
		         []( Vec const &x ) { return Mat{ 1.0/( 1.0 + x[ 0 ]*x[ 0 ] ), 0.0, 0.0, 1.0 }; } };
	}

	/// Rosenbrock's equations, 10( x_2 - x_1^2 ) = 0 and 1 - x_1 = 0, the
	/// rows mixed and scaled by @a a, which leaves the root and the Newton
	/// direction where they are and moves every residual norm.
	Problem rosenbrock( Mat const &a )
	{
		auto raw = []( Vec const &x ) { return Vec{ 10.0*( x[ 1 ] - x[ 0 ]*x[ 0 ] ), 1.0 - x[ 0 ] }; };
		auto rawJ = []( Vec const &x ) { return Mat{ -20.0*x[ 0 ], 10.0, -1.0, 0.0 }; };
		return { [ = ]( Vec const &x )
		         {
			         Vec const r = raw( x );
			         return Vec{ a[ 0 ]*r[ 0 ] + a[ 1 ]*r[ 1 ], a[ 2 ]*r[ 0 ] + a[ 3 ]*r[ 1 ] };
		         },
		         [ = ]( Vec const &x )
		         {
			         Mat const m = rawJ( x );
			         return Mat{ a[ 0 ]*m[ 0 ] + a[ 1 ]*m[ 2 ], a[ 0 ]*m[ 1 ] + a[ 1 ]*m[ 3 ],
			                     a[ 2 ]*m[ 0 ] + a[ 3 ]*m[ 2 ], a[ 2 ]*m[ 1 ] + a[ 3 ]*m[ 3 ] };
		         } };
	}
}

BOOST_AUTO_TEST_CASE( theDefaultsAreTheReferencesConstants )
{
	meq::MonotonicityControl const control;
	BOOST_TEST( control.restriction == 0.25 );
	BOOST_TEST( control.minimumDamping == 1.0e-4 );
	BOOST_TEST( control.reduction == 0.5 );
	BOOST_TEST( control.increase == 4.0 );
	BOOST_CHECK_NO_THROW( meq::validateMonotonicityControl( control ) );
}

BOOST_AUTO_TEST_CASE( aControlOutsideItsRangeIsRefused )
{
	auto refused = []( auto change )
	{
		meq::MonotonicityControl control;
		change( control );
		BOOST_CHECK_THROW( meq::validateMonotonicityControl( control ), std::invalid_argument );
	};
	refused( []( meq::MonotonicityControl &c ) { c.restriction = 1.0; } );
	refused( []( meq::MonotonicityControl &c ) { c.restriction = -0.1; } );
	refused( []( meq::MonotonicityControl &c ) { c.minimumDamping = 0.0; } );
	refused( []( meq::MonotonicityControl &c ) { c.minimumDamping = 1.5; } );
	refused( []( meq::MonotonicityControl &c ) { c.reduction = 1.0; } );
	refused( []( meq::MonotonicityControl &c ) { c.increase = 1.0; } );
	refused( []( meq::MonotonicityControl &c ) { c.increase = std::numeric_limits<double>::quiet_NaN(); } );
}

/// The two tests and the rules, read against their formulas.
BOOST_AUTO_TEST_CASE( theRulesAreTheReferencesFormulas )
{
	meq::MonotonicityControl standard;
	standard.restriction = 0.0;
	meq::MonotonicityControl const restricted;
	BOOST_TEST( meq::monotonicityPasses( 0.999, 1.0, standard ) );
	BOOST_TEST( !meq::monotonicityPasses( 1.0, 1.0, standard ) );
	BOOST_TEST( meq::monotonicityPasses( 0.75, 1.0, restricted ) );
	BOOST_TEST( !meq::monotonicityPasses( 0.76, 1.0, restricted ) );
	BOOST_TEST( meq::monotonicityPasses( 0.296, 0.25, restricted ) );   // the j = 0 box's quarter step (M-530)
	BOOST_TEST( !meq::monotonicityPasses( std::numeric_limits<double>::infinity(), 0.1, restricted ) );
	BOOST_TEST( !meq::monotonicityPasses( std::numeric_limits<double>::quiet_NaN(), 0.1, restricted ) );

	BOOST_TEST( meq::monotonicityCorrector( 2.0, 0.5, 0.25 ) == 0.5*2.0*0.25/0.25 );
	BOOST_TEST( std::isinf( meq::monotonicityCorrector( 2.0, 0.5, 0.0 ) ) );
	BOOST_TEST( meq::monotonicityPredictor( 3.0, 2.0, 4.0, 5.0, 0.5 ) == 3.0*2.0/( 4.0*5.0 )*0.5 );

	BOOST_TEST( meq::predictedDamping( 7.0, restricted ) == 1.0 );
	BOOST_TEST( meq::predictedDamping( 0.3, restricted ) == 0.3 );
	BOOST_TEST( meq::predictedDamping( 1.0e-9, restricted ) == restricted.minimumDamping );
	BOOST_TEST( meq::predictedDamping( std::numeric_limits<double>::quiet_NaN(), restricted ) == 1.0 );

	BOOST_TEST( meq::rejectedDamping( 0.9, 0.5, restricted ) == 0.25 );
	BOOST_TEST( meq::rejectedDamping( 0.1, 0.5, restricted ) == 0.1 );
	BOOST_TEST( meq::rejectedDamping( 1.0e-9, 0.5, restricted ) == restricted.minimumDamping );
	// At the floor already: falls through it, and the caller stops.
	BOOST_TEST( meq::rejectedDamping( 1.0, restricted.minimumDamping, restricted ) < restricted.minimumDamping );
	BOOST_TEST( meq::failedDamping( 0.75, 0.5, restricted ) == 0.375 );

	BOOST_TEST( meq::increasedDamping( 0.9, 0.2, false, restricted ) == 0.9 );
	BOOST_TEST( meq::increasedDamping( 5.0, 0.2, false, restricted ) == 1.0 );
	BOOST_TEST( meq::increasedDamping( 0.7, 0.2, false, restricted ) == 0.0 );
	BOOST_TEST( meq::increasedDamping( 0.9, 0.2, true, restricted ) == 0.0 );
	BOOST_TEST( meq::increasedDamping( 9.0, 1.0, false, restricted ) == 0.0 );
}

/// arctan from 10: undamped Newton diverges, the damped one converges to the
/// root and ends on full steps -- quadratic, not crawling.
BOOST_AUTO_TEST_CASE( arctanFromTenConvergesWhereUndampedNewtonDiverges )
{
	Problem const p = arctan();
	{
		Vec x{ 10.0, 0.0 };
		for ( int k = 0; k < 6; ++k )
			x[ 0 ] -= std::atan( x[ 0 ] )*( 1.0 + x[ 0 ]*x[ 0 ] );
		BOOST_TEST( !( std::abs( x[ 0 ] ) < 1.0e3 ), "the control: undamped Newton from 10 should diverge, at " << x[ 0 ] );
	}
	meq::MonotonicityControl const control;
	Run const run = newton( p, { 10.0, 0.0 }, control );
	BOOST_TEST( run.converged );
	BOOST_TEST( std::abs( run.x[ 0 ] ) < 1.0e-12 );
	BOOST_TEST( std::abs( run.x[ 1 ] - 1.0 ) < 1.0e-12 );
	BOOST_TEST( run.steps <= 12, "arctan from 10 took " << run.steps << " steps" );
	BOOST_REQUIRE( run.dampings.size() >= 3 );
	BOOST_TEST( run.dampings.front() < 1.0 );
	for ( std::size_t i = run.dampings.size() - 3; i < run.dampings.size(); ++i )
		BOOST_TEST( run.dampings[ i ] == 1.0 );
}

/// The reason for the test: rescaling and mixing the equations moves no
/// damping. The Armijo test on || F || does move, which is the control.
BOOST_AUTO_TEST_CASE( theDampingsAreInvariantUnderAnAffineMapOfTheEquations )
{
	meq::MonotonicityControl const control;
	Mat const identity{ 1.0, 0.0, 0.0, 1.0 };
	Mat const skewed{ 1.0e-3, 0.0, 7.0, 4.0e3 };
	Run const plain = newton( rosenbrock( identity ), { -1.2, 1.0 }, control );
	Run const mapped = newton( rosenbrock( skewed ), { -1.2, 1.0 }, control );
	BOOST_TEST( plain.converged );
	BOOST_TEST( mapped.converged );
	BOOST_REQUIRE( plain.dampings.size() == mapped.dampings.size() );
	for ( std::size_t i = 0; i < plain.dampings.size(); ++i )
		BOOST_TEST( std::abs( plain.dampings[ i ] - mapped.dampings[ i ] ) <= 1.0e-10*plain.dampings[ i ],
		            "step " << i << ": " << plain.dampings[ i ] << " against " << mapped.dampings[ i ] );

	Run const armijoPlain = newton( rosenbrock( identity ), { -1.2, 1.0 }, control, Acceptance::ArmijoOnResidual );
	Run const armijoMapped = newton( rosenbrock( skewed ), { -1.2, 1.0 }, control, Acceptance::ArmijoOnResidual );
	bool differ = armijoPlain.dampings.size() != armijoMapped.dampings.size();
	for ( std::size_t i = 0; !differ && i < armijoPlain.dampings.size(); ++i )
		differ = armijoPlain.dampings[ i ] != armijoMapped.dampings[ i ];
	BOOST_TEST( differ, "the control: Armijo on || F || should see the equations' scaling" );
}

/// Off the defaults: the standard test, a stricter restriction and a slower
/// reduction each converge, and each is read -- the dampings move. arctan
/// from 30, whose first steps are cut to a few thousandths.
BOOST_AUTO_TEST_CASE( theConstantsAreReadOffTheirDefaults )
{
	meq::MonotonicityControl const defaults;
	Run const reference = newton( arctan(), { 30.0, 0.0 }, defaults );
	BOOST_TEST( reference.converged );
	for ( auto change : { std::function<void( meq::MonotonicityControl & )>(
	                          []( meq::MonotonicityControl &c ) { c.restriction = 0.0; } ),
	                      std::function<void( meq::MonotonicityControl & )>(
	                          []( meq::MonotonicityControl &c ) { c.restriction = 0.5; } ),
	                      std::function<void( meq::MonotonicityControl & )>(
	                          []( meq::MonotonicityControl &c ) { c.reduction = 0.25; c.increase = 2.0; } ) } )
	{
		meq::MonotonicityControl control;
		change( control );
		Run const run = newton( arctan(), { 30.0, 0.0 }, control );
		BOOST_TEST( run.converged );
		BOOST_TEST( std::abs( run.x[ 0 ] ) < 1.0e-12 );
		bool moved = run.trials != reference.trials || run.dampings.size() != reference.dampings.size();
		for ( std::size_t i = 0; !moved && i < run.dampings.size(); ++i )
			moved = run.dampings[ i ] != reference.dampings[ i ];
		BOOST_TEST( moved, "a constant off its default changed nothing: restriction " << control.restriction
		                   << ", reduction " << control.reduction << ", increase " << control.increase );
	}
}

/// lambda_min ends a step that no trial can pass, rather than spinning.
BOOST_AUTO_TEST_CASE( theFloorEndsAStepNoTrialPasses )
{
	// F( x ) = x^2 + 1 has no root; at x = 0 the Jacobian is singular, and at
	// x = 0.5 every Newton trial moves away and comes back worse.
	Problem const p{ []( Vec const &x ) { return Vec{ x[ 0 ]*x[ 0 ] + 1.0, x[ 1 ] }; },
	                 []( Vec const &x ) { return Mat{ 2.0*x[ 0 ], 0.0, 0.0, 1.0 }; } };
	meq::MonotonicityControl const control;
	Run const run = newton( p, { 0.5, 0.0 }, control, Acceptance::Natural, 200 );
	BOOST_TEST( !run.converged );
	BOOST_TEST( run.trials < 2000, "the floor did not bound the trials: " << run.trials );
}
