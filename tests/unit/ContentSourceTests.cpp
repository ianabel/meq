#define BOOST_TEST_MODULE MeqContentSourceTests

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "meq/BandEdge.hpp"
#include "meq/ContentSource.hpp"
#include "meq/Profiles.hpp"
#include "meq/RotatingSource.hpp"

#include "SlopeLadder.hpp"

/*
 * ROUTE A's CONTENT-DRIVEN SOURCE WITHOUT A SOLVER (MANTA-EQUILIBRIUM-PLAN.md
 * section 8.5, MC-7): the face-knot basis, the rows' algebra, and the source's
 * point reading -- phi the quasineutrality root, each species' exponent and
 * every derivative the solver reads -- each against meq::tests::
 * slopeAgainstLadder(), whose bound is the ladder's own spread, and
 * quasineutrality and the gauge against their definitions.
 */

namespace
{
	double const deuteronMass = 3.3435837768e-27;
	double const carbonMass = 1.99264687992e-26;
	double const electronMass = 9.1093837015e-31;
	double const eV = 1.602176634e-19;

	class AnalyticProfile : public meq::Profile
	{
		public:
			AnalyticProfile( std::function<double( double )> v, std::function<double( double )> d,
			                 std::function<double( double )> dd, std::function<double( double )> ddd )
				: value( std::move( v ) ), slope( std::move( d ) ), curvature( std::move( dd ) ),
				  third( std::move( ddd ) )
			{
			}
			double operator()( double x ) const override { return value( x ); }
			double prime( double x ) const override { return slope( x ); }
			double doublePrime( double x ) const override { return curvature( x ); }
			double thirdPrime( double x ) const override { return third( x ); }

		private:
			std::function<double( double )> value, slope, curvature, third;
	};

	/// a + b x + c sin( k x ): non-polynomial, so no term hides.
	std::shared_ptr<meq::Profile const> wave( double a, double b, double c, double k )
	{
		return std::make_shared<AnalyticProfile const>(
			[ = ]( double x ) { return a + b*x + c*std::sin( k*x ); },
			[ = ]( double x ) { return b + c*k*std::cos( k*x ); },
			[ = ]( double x ) { return -c*k*k*std::sin( k*x ); },
			[ = ]( double x ) { return -c*k*k*k*std::cos( k*x ); } );
	}

	/// p + d ( x - x0 )^level/level!: a direction in one of a profile's three
	/// levels at x0, the others held there.
	std::shared_ptr<meq::Profile const> moved( std::shared_ptr<meq::Profile const> p, double d, int level,
	                                           double x0 )
	{
		auto bump = [ = ]( double x, int derivative )
		{
			int const power = level - derivative;
			if ( power < 0 )
				return 0.0;
			double f = 1.0;
			for ( int i = 2; i <= power; ++i )
				f *= i;
			return d*std::pow( x - x0, power )/f;
		};
		return std::make_shared<AnalyticProfile const>(
			[ = ]( double x ) { return ( *p )( x ) + bump( x, 0 ); },
			[ = ]( double x ) { return p->prime( x ) + bump( x, 1 ); },
			[ = ]( double x ) { return p->doublePrime( x ) + bump( x, 2 ); },
			[ = ]( double x ) { return p->thirdPrime( x ) + bump( x, 3 ); } );
	}

	/// Electrons, deuterium and, with @a carbon, fully stripped carbon.
	struct Fixture
	{
		std::vector<meq::ContentSpecies> species;
		std::shared_ptr<meq::Profile const> omega = wave( 2.0e5, 1.5e5, 3.0e4, 2.0 );
		std::shared_ptr<meq::Profile const> crossing = wave( 0.12, 0.10, 0.01, 1.5 );
		std::vector<std::shared_ptr<meq::Profile const>> prefactors;
		double psiAxis = 0.021;
		double psiBoundary = 0.004;
		bool threeSpecies;

		explicit Fixture( bool carbon ) : threeSpecies( carbon )
		{
			auto const te = wave( 400.0*eV, 300.0*eV, 40.0*eV, 2.5 );
			auto const ti = wave( 600.0*eV, 500.0*eV, 60.0*eV, 1.7 );
			species.push_back( { "electron", electronMass, -1.0, te } );
			species.push_back( { "deuterium", deuteronMass, 1.0, ti } );
			prefactors.push_back( wave( 3.0e18, 2.0e18, 4.0e17, 3.0 ) );
			if ( carbon )
			{
				species.push_back( { "carbon", carbonMass, 6.0, ti } );
				prefactors.push_back( wave( 1.0e17, 5.0e16, 2.0e16, 2.2 ) );
			}
		}

		std::unique_ptr<meq::ContentSource> source( std::vector<std::shared_ptr<meq::Profile const>> const &n,
		                                            std::shared_ptr<meq::Profile const> const &w,
		                                            std::shared_ptr<meq::Profile const> const &r0 ) const
		{
			auto out = std::make_unique<meq::ContentSource>( species, psiAxis );
			out->setNormalisation( psiAxis, psiBoundary );
			out->setMidplaneCrossing( r0 );
			out->setUnknowns( n, w );
			return out;
		}

		std::unique_ptr<meq::ContentSource> source() const
		{
			return source( prefactors, omega, crossing );
		}

		double psiOf( double x ) const { return psiBoundary + x*( psiAxis - psiBoundary ); }
	};

	/// The points read: across the plasma's Psi and either side of each crossing.
	std::vector<std::array<double, 2>> points( Fixture const &f )
	{
		std::vector<std::array<double, 2>> out;
		for ( double x : { 0.17, 0.43, 0.71, 0.92 } )
			for ( double factor : { 0.7, 1.0, 1.35 } )
				out.push_back( { ( *f.crossing )( x )*factor, x } );
		return out;
	}

	/// @a terms: the size of the terms f's value cancels down from, where it
	/// is a difference of larger ones -- A_s = ( m_s omega^2 h - Z_s y )/T_s
	/// near the crossing, where h and y vanish and their rounding does not --
	/// whose rounding over the ladder's step joins the ladder's own bound.
	///
	/// @a relative: the terms' relative rounding, eps for a closed form and
	/// the root find's stopping test (meq::quasineutralityRootTolerance) where
	/// phi is a root found to it.
	void check( double exact, std::function<double( double )> const &f, double scale, char const *what,
	            double terms = 0.0, double relative = std::numeric_limits<double>::epsilon() )
	{
		meq::tests::SlopeMiss const m = meq::tests::slopeAgainstLadder( exact, f, scale );
		double const h = std::pow( 16.0*std::numeric_limits<double>::epsilon(), 0.2 )*scale;
		double const rounding = 18.0*relative*terms/( 12.0*h );
		BOOST_TEST( m.miss <= m.spread + rounding,
		            what << ": exact " << exact << ", miss " << m.miss << ", spread " << m.spread
		                 << ", the terms' rounding " << rounding );
	}
}

BOOST_AUTO_TEST_CASE( theBasisIsHermiteOnTheBandAndExtendsByItsKind )
{
	meq::BandEdgeOptions edge;
	edge.alpha = 0.08;
	edge.edgeOrder = 2;
	std::vector<double> const knots{ 0.08, 0.2, 0.37, 0.55, 0.71, 0.92 };
	meq::ContentBasis const basis( knots, edge );
	BOOST_TEST( basis.size() == 2*knots.size() );
	std::vector<std::size_t> index;
	std::vector<double> value, slope;
	// At each knot (Psi = 1 - psi_N): the value function one and slope zero,
	// the slope function zero and its psi_N-slope one, so its Psi-slope -1.
	for ( std::size_t i = 0; i < knots.size(); ++i )
		for ( meq::BandEdgeKind kind : { meq::BandEdgeKind::Vanishing, meq::BandEdgeKind::Held } )
		{
			basis.basisAt( 1.0 - knots[ i ], kind, index, value, slope );
			for ( std::size_t j = 0; j < index.size(); ++j )
			{
				double const v = index[ j ] == 2*i ? 1.0 : 0.0;
				double const s = index[ j ] == 2*i + 1 ? -1.0 : 0.0;
				BOOST_TEST( std::abs( value[ j ] - v ) <= 1.0e-14 );
				BOOST_TEST( std::abs( slope[ j ] - s ) <= 1.0e-14 );
			}
		}
	// A profile from entries equals the basis summed with them, and beyond the
	// band the vanishing kind goes to zero at both labels, the held kind not.
	std::vector<double> entries;
	for ( std::size_t i = 0; i < knots.size(); ++i )
	{
		entries.push_back( 1.0 + knots[ i ] );
		entries.push_back( 0.5 );
	}
	for ( meq::BandEdgeKind kind : { meq::BandEdgeKind::Vanishing, meq::BandEdgeKind::Held } )
	{
		auto const p = basis.profile( entries, kind );
		for ( double x : { 0.01, 0.05, 0.3, 0.66, 0.95, 0.99 } )
		{
			basis.basisAt( x, kind, index, value, slope );
			double v = 0.0, s = 0.0;
			for ( std::size_t j = 0; j < index.size(); ++j )
			{
				v += entries[ index[ j ] ]*value[ j ];
				s += entries[ index[ j ] ]*slope[ j ];
			}
			BOOST_TEST( std::abs( v - ( *p )( x ) ) <= 1.0e-13 );
			BOOST_TEST( std::abs( s - p->prime( x ) ) <= 1.0e-12 );
		}
		if ( kind == meq::BandEdgeKind::Vanishing )
		{
			BOOST_TEST( std::abs( ( *p )( 0.0 ) ) <= 1.0e-14 );
			BOOST_TEST( std::abs( ( *p )( 1.0 ) ) <= 1.0e-14 );
		}
		else
			BOOST_TEST( std::abs( ( *p )( 1.0 ) - ( 1.0 + knots.front() ) ) > 1.0e-3 );
	}
	// contentOf() inverts momentsOf(): a content in the basis's space back as
	// itself, to the mass matrix's conditioning times round-off -- its
	// infinity-norm condition number on these knots is 9.4e4 (measured by
	// building it from meq.content_moments), and |f| reaches 3.
	meq::BandProfile content;
	content.x = knots;
	for ( double x : knots )
	{
		content.value.push_back( 2.0 + std::sin( 3.0*x ) );
		content.derivative.push_back( 3.0*std::cos( 3.0*x ) );
	}
	meq::BandProfile const back = basis.contentOf( basis.momentsOf( content ) );
	double worst = 0.0;
	for ( std::size_t i = 0; i < knots.size(); ++i )
		worst = std::max( { worst, std::abs( back.value[ i ] - content.value[ i ] ),
		                    std::abs( back.derivative[ i ] - content.derivative[ i ] )/3.0 } );
	std::printf( "  contentOf( momentsOf( f ) ) against f: %.3e\n", worst );
	BOOST_TEST( worst <= 9.4e4*3.0*std::numeric_limits<double>::epsilon() );
	meq::BandProfile wide = content;
	wide.x.back() = 0.9;
	BOOST_CHECK_THROW( basis.contentOf( wide ), std::invalid_argument );
}

/*
 * ROUTE A REPORTS, AND DOES NOT REFUSE, A DENSITY WHOSE EXTENSION CHANGES SIGN
 * (ContentSystem::densitySigns()). Two ions and the electrons on eight knots,
 * p = 3 at C^1, so the extension keeps its sign while w <= 4 v. A gentle state
 * reports none; one whose deuterons fall into the outer band edge at w = 8 v,
 * and rise into the inner one at the same ratio, reports both sides, the
 * electrons' outer side with them -- carbon is a trace, so N_e follows N_D
 * there -- and no other. Each reported minimum is pinned to the C^1 closed
 * form, t* = p ( c1 - v )/( ( p + 1 ) c1 ) = 0.6 and f( t* ) = -0.216 v at
 * c1 = 5 v, within the extension's tabulation tolerance, and is no higher
 * than the density the source reads (prefactor()), sampled.
 */
BOOST_AUTO_TEST_CASE( aDensityExtensionThatChangesSignIsReportedNotRefused )
{
	meq::BandEdgeOptions edge;
	edge.alpha = 0.08;
	edge.edgeOrder = 2;
	std::vector<double> knots;
	for ( int i = 0; i <= 7; ++i )
		knots.push_back( 0.08 + 0.84*i/7.0 );
	meq::ContentSystem const system( meq::ContentBasis( knots, edge ), { electronMass, deuteronMass, carbonMass },
	                                 { -1.0, 1.0, 6.0 }, 6 );
	std::size_t const k = system.blockSize(), last = knots.size() - 1;
	// Entries: value then psi_N-slope a knot; a bump, gentle at both edges
	// (w/v = 0.08 x 0.84/0.8236 = 0.082 on each side).
	auto gentle = [ & ]( double scale )
	{
		std::vector<double> e( k );
		for ( std::size_t i = 0; i < knots.size(); ++i )
		{
			double const x = knots[ i ] - 0.5;
			e[ 2*i ] = scale*( 1.0 - x*x );
			e[ 2*i + 1 ] = -scale*2.0*x;
		}
		return e;
	};
	std::vector<double> unknowns;
	auto build = [ & ]( std::vector<double> const &deuterium )
	{
		unknowns = deuterium;
		std::vector<double> const carbon = gentle( 1.0e14 );
		unknowns.insert( unknowns.end(), carbon.begin(), carbon.end() );
		std::vector<double> const omega = gentle( 1.0e5 );
		unknowns.insert( unknowns.end(), omega.begin(), omega.end() );
	};
	build( gentle( 1.0e19 ) );
	std::vector<meq::ContentSystem::DensitySign> const calm = system.densitySigns( unknowns );
	BOOST_TEST( calm.size() == 6u );
	for ( auto const &d : calm )
	{
		BOOST_TEST( !d.sign.changesSign, "species " << d.species << ", side " << d.sign.side );
		BOOST_TEST( d.sign.minimum <= 0.0 );
		BOOST_TEST( d.sign.minimum >= -64.0*std::numeric_limits<double>::epsilon()*d.sign.value );
	}

	// Steep: the deuterons' edges at v = 1e18 with w = 8 v on both sides,
	// w = D f', D = -0.08 at the outer edge and 0.08 at the inner.
	double const v = 1.0e18;
	std::vector<double> steep = gentle( 1.0e19 );
	steep[ 2*last ] = v;
	steep[ 2*last + 1 ] = -8.0*v/0.08;
	steep[ 0 ] = v;
	steep[ 1 ] = 8.0*v/0.08;
	build( steep );
	BOOST_REQUIRE_NO_THROW( system.densitySigns( unknowns ) );
	std::vector<meq::ContentSystem::DensitySign> const signs = system.densitySigns( unknowns );
	BOOST_TEST_REQUIRE( signs.size() == 6u );
	double const exact = std::pow( 0.6, 3.0 )*( v + 5.0*v*( 0.6 - 1.0 ) );
	BOOST_TEST( std::abs( exact + 0.216*v ) <= 1.0e-12*v );
	for ( auto const &d : signs )
	{
		// The deuterons on both sides, and the electrons with them, N_e =
		// N_D + 6 N_C following N_D where carbon is a trace; carbon not.
		bool const deuterium = d.species == 1;
		BOOST_TEST( d.sign.changesSign == ( d.species != 2 ), "species " << d.species << ", side " << d.sign.side );
		BOOST_TEST( d.sign.power == 3 );
		if ( !deuterium )
			continue;
		BOOST_TEST( std::abs( d.sign.value - v ) <= 1.0e-14*v );
		BOOST_TEST( std::abs( d.sign.slopeAcross - 8.0*v ) <= 1.0e-13*v );
		double const tolerance = meq::bandEdgeTolerance*( v + 8.0*v );
		BOOST_TEST( d.sign.minimum <= exact + 1.0e-12*v );
		BOOST_TEST( d.sign.minimum >= exact - tolerance, d.sign.minimum << " against the closed form " << exact );
		// The density the source reads, in Psi = 1 - psi_N, sampled across
		// the gap: never below the reported minimum.
		auto const read = system.prefactor( 0, unknowns );
		double lowest = 0.0;
		for ( int i = 0; i <= 4000; ++i )
		{
			double const psiN = d.sign.side == 0 ? 0.08*i/4000.0 : 1.0 - 0.08*i/4000.0;
			lowest = std::min( lowest, ( *read )( 1.0 - psiN ) );
		}
		std::printf( "  deuterium, %s side: minimum %.6e, closed form %.6e, the source's sampled %.6e\n",
		             d.sign.side == 0 ? "inner" : "outer", d.sign.minimum, exact, lowest );
		BOOST_TEST( d.sign.minimum <= lowest + 1.0e-12*v );
		BOOST_TEST( lowest <= exact + tolerance );
	}
	// The electrons' edge value is N_D + 6 N_C there, quasineutrality's.
	for ( auto const &d : signs )
		if ( d.species == 0 )
			BOOST_TEST( std::abs( d.sign.value - ( v + 6.0*1.0e14*( 1.0 - 0.42*0.42 ) ) ) <= 1.0e-14*v );
}

/*
 * THE ROWS' ALGEBRA: d( rows )/du and d( rows )/d( moments ) against the rows
 * differenced, and the total content -- the value functions sum to one on the
 * band -- against Sum_i N_i W over the band directly.
 */
BOOST_AUTO_TEST_CASE( theRowsDerivativesMeetTheirLadders )
{
	meq::BandEdgeOptions edge;
	edge.alpha = 0.08;
	edge.edgeOrder = 2;
	std::vector<double> knots;
	for ( int i = 0; i <= 7; ++i )
		knots.push_back( 0.08 + 0.84*i/7.0 );
	meq::ContentSystem system( meq::ContentBasis( knots, edge ), { electronMass, deuteronMass, carbonMass },
	                           { -1.0, 1.0, 6.0 }, 6 );
	BOOST_TEST( system.electron() == 0u );
	BOOST_TEST( system.ions().size() == 2u );
	std::size_t const k = system.size(), mm = system.moments();
	std::vector<double> u( k ), moments( mm );
	for ( std::size_t i = 0; i < k; ++i )
		u[ i ] = 1.0 + 0.3*std::sin( 1.7*double( i ) );
	for ( std::size_t i = 0; i < mm; ++i )
		moments[ i ] = 0.2 + 0.1*std::cos( 0.9*double( i ) );
	// The moments of a positive content, 1 + psi_N with slope 1.
	meq::BandProfile content;
	content.x = knots;
	for ( double x : knots )
	{
		content.value.push_back( 1.0 + x );
		content.derivative.push_back( 1.0 );
	}
	meq::BandProfile const stated = system.basis().momentsOf( content );
	std::vector<double> b;
	for ( std::size_t i = 0; i < knots.size(); ++i )
	{
		b.push_back( stated.value[ i ] );
		b.push_back( stated.derivative[ i ] );
	}
	system.setMoments( { b, b }, b );
	meq::ContentSystem::Evaluation e;
	system.evaluate( moments, u, e );
	std::vector<double> du( k ), dm( mm );
	for ( std::size_t i = 0; i < k; ++i )
		du[ i ] = std::cos( 0.7*double( i ) );
	for ( std::size_t i = 0; i < mm; ++i )
		dm[ i ] = std::sin( 1.3*double( i ) );
	for ( std::size_t row = 0; row < k; ++row )
	{
		double exactU = 0.0, exactM = 0.0;
		for ( std::size_t i = 0; i < k; ++i )
			exactU += e.dUnknowns[ row*k + i ]*du[ i ];
		for ( std::size_t i = 0; i < mm; ++i )
			exactM += e.dMoments[ row*mm + i ]*dm[ i ];
		check( exactU, [ & ]( double d )
		{
			std::vector<double> v( u );
			for ( std::size_t i = 0; i < k; ++i )
				v[ i ] += d*du[ i ];
			meq::ContentSystem::Evaluation o;
			system.evaluate( moments, v, o, false );
			return o.residual[ row ];
		}, 1.0, "d( rows )/du" );
		check( exactM, [ & ]( double d )
		{
			std::vector<double> v( moments );
			for ( std::size_t i = 0; i < mm; ++i )
				v[ i ] += d*dm[ i ];
			meq::ContentSystem::Evaluation o;
			system.evaluate( v, u, o, false );
			return o.residual[ row ];
		}, 1.0, "d( rows )/d( moments )" );
	}
	// The electrons' moments, an output: the same algebra in N_e and W_e.
	for ( std::size_t row = 0; row < system.blockSize(); ++row )
	{
		double exactU = 0.0, exactM = 0.0;
		for ( std::size_t i = 0; i < k; ++i )
			exactU += e.dElectronUnknowns[ row*k + i ]*du[ i ];
		for ( std::size_t i = 0; i < mm; ++i )
			exactM += e.dElectronMoments[ row*mm + i ]*dm[ i ];
		check( exactU, [ & ]( double d )
		{
			std::vector<double> v( u );
			for ( std::size_t i = 0; i < k; ++i )
				v[ i ] += d*du[ i ];
			meq::ContentSystem::Evaluation o;
			system.evaluate( moments, v, o, false );
			return o.electronMoments[ row ];
		}, 1.0, "d( electron moments )/du" );
		check( exactM, [ & ]( double d )
		{
			std::vector<double> v( moments );
			for ( std::size_t i = 0; i < mm; ++i )
				v[ i ] += d*dm[ i ];
			meq::ContentSystem::Evaluation o;
			system.evaluate( v, u, o, false );
			return o.electronMoments[ row ];
		}, 1.0, "d( electron moments )/d( moments )" );
	}
}

/*
 * QUASINEUTRALITY AND THE GAUGE: at every point Sum_s Z_s n_s = 0 to
 * round-off, and phi = 0 on the crossing, by the closed form at two species
 * and the root find at three.
 */
BOOST_AUTO_TEST_CASE( quasineutralityHoldsAndPhiVanishesOnTheCrossing )
{
	for ( bool carbon : { false, true } )
	{
		Fixture const f( carbon );
		auto const source = f.source();
		meq::ContentSource::PointReading r;
		for ( auto const &p : points( f ) )
		{
			source->read( p[ 0 ], p[ 1 ], r );
			double net = 0.0, scale = 0.0;
			for ( std::size_t s = 0; s < r.count; ++s )
			{
				net += f.species[ s ].charge*r.n[ s ];
				scale += std::abs( f.species[ s ].charge*r.n[ s ] );
			}
			// The closed form to round-off; the root find to its own stopping
			// test, meq::quasineutralityRootTolerance.
			double const bound = carbon ? meq::quasineutralityRootTolerance
			                            : 32.0*std::numeric_limits<double>::epsilon();
			BOOST_TEST( std::abs( net ) <= bound*scale,
			            ( carbon ? "three" : "two" ) << " species at ( " << p[ 0 ] << ", " << p[ 1 ] << " ): "
			            << net/scale );
			// The densities are the source's own.
			for ( std::size_t s = 0; s < r.count; ++s )
				BOOST_TEST( std::abs( r.n[ s ] - source->density( s, p[ 0 ], 0.0, f.psiOf( p[ 1 ] ) ) )
				            <= 1.0e-12*r.n[ s ] );
			source->read( ( *f.crossing )( p[ 1 ] ), p[ 1 ], r );
			double const te = ( *f.species[ 0 ].temperature )( p[ 1 ] );
			BOOST_TEST( std::abs( r.y ) <= 32.0*std::numeric_limits<double>::epsilon()*te );
		}
	}
}

/*
 * THE IMPLICIT STEP: every derivative read() gives, against the reading
 * differenced along its input -- Psi at fixed R, R at fixed Psi, an ion's N,
 * omega, the crossing's W and each temperature -- with phi re-found by the
 * closure at each rung.
 */
BOOST_AUTO_TEST_CASE( theExponentsDerivativesMeetTheirLadders )
{
	for ( bool carbon : { false, true } )
	{
		Fixture const f( carbon );
		auto const source = f.source();
		for ( auto const &p : points( f ) )
		{
			double const radius = p[ 0 ], x = p[ 1 ];
			meq::ContentSource::PointReading r;
			source->read( radius, x, r );
			for ( std::size_t t = 0; t < r.count; ++t )
			{
				double const omega = ( *f.omega )( x ), r0 = ( *f.crossing )( x );
				// A enters only through e^A, so its rounding is at least an
				// absolute eps -- the density's relative rounding -- however
				// small A itself is.
				double const noise = carbon ? meq::quasineutralityRootTolerance : std::numeric_limits<double>::epsilon();
				double const terms = std::max( 1.0, ( f.species[ t ].mass*omega*omega*0.5*( radius*radius + r0*r0 )
				                                      + std::abs( f.species[ t ].charge*r.y ) )
				                                    /( *f.species[ t ].temperature )( x ) );
				auto exponentOf = [ t ]( meq::ContentSource const &s, double rr, double xx )
				{
					meq::ContentSource::PointReading o;
					s.read( rr, xx, o );
					return o.a[ t ];
				};
				check( r.dAdPsi[ t ], [ & ]( double d ) { return exponentOf( *source, radius, x + d ); }, 1.0,
				       "dA/dPsi", terms, noise );
				check( r.dAdR[ t ], [ & ]( double d ) { return exponentOf( *source, radius + d, x ); }, radius,
				       "dA/dR", terms, noise );
				// omega's value at x moved, its slope held there.
				check( r.dAdOmega[ t ], [ & ]( double d )
				{
					auto const s = f.source( f.prefactors, moved( f.omega, d, 0, x ), f.crossing );
					return exponentOf( *s, radius, x );
				}, ( *f.omega )( x ), "dA/domega", terms, noise );
				// W = R_0^2/2 moved by d: R_0 by d/R_0.
				check( r.dAdW[ t ], [ & ]( double d )
				{
					auto const s = f.source( f.prefactors, f.omega, moved( f.crossing, d/r0, 0, x ) );
					return exponentOf( *s, radius, x );
				}, 0.5*r0*r0, "dA/dW", terms, noise );
				for ( std::size_t b = 0; b < f.prefactors.size(); ++b )
				{
					std::size_t const ion = source->ions()[ b ];
					check( r.dAdN[ t ][ ion ], [ & ]( double d )
					{
						auto n = f.prefactors;
						n[ b ] = moved( n[ b ], d, 0, x );
						auto const s = f.source( n, f.omega, f.crossing );
						return exponentOf( *s, radius, x );
					}, ( *f.prefactors[ b ] )( x ), "dA/dN", terms, noise );
				}
			}
		}
	}
}

/*
 * dF/d( UNKNOWN ) AND d( dF/dpsi )/d( UNKNOWN ): unknownDerivatives() and
 * unknownDerivativesOfDFdPsi() against fInsidePlasma() and
 * dFdPsiInsidePlasma() differenced along each level of each ion's N and of
 * omega at the point, the electrons' density following by quasineutrality.
 */
BOOST_AUTO_TEST_CASE( theUnknownsColumnsMeetTheirLadders )
{
	for ( bool carbon : { false, true } )
	{
		Fixture const f( carbon );
		auto const source = f.source();
		std::size_t const ions = f.prefactors.size();
		for ( auto const &p : points( f ) )
		{
			double const radius = p[ 0 ], x = p[ 1 ], psi = f.psiOf( x );
			std::array<double, 2*meq::maxSpecies> dN{};
			std::array<double, 2> dOmega{};
			std::array<double, 3*meq::maxSpecies> eN{};
			std::array<double, 3> eOmega{};
			source->unknownDerivatives( radius, 0.0, psi, dN.data(), dOmega.data() );
			source->unknownDerivativesOfDFdPsi( radius, 0.0, psi, eN.data(), eOmega.data() );
			for ( int level = 0; level < 3; ++level )
			{
				for ( std::size_t b = 0; b <= ions; ++b )
				{
					bool const isOmega = b == ions;
					auto build = [ & ]( double d )
					{
						auto n = f.prefactors;
						auto w = f.omega;
						if ( isOmega )
							w = moved( w, d, level, x );
						else
							n[ b ] = moved( n[ b ], d, level, x );
						return f.source( n, w, f.crossing );
					};
					double const scale = isOmega ? ( *f.omega )( x ) : ( *f.prefactors[ b ] )( x );
					if ( level < 2 )
						check( isOmega ? dOmega[ static_cast<std::size_t>( level ) ] : dN[ 2*b + static_cast<std::size_t>( level ) ],
						       [ & ]( double d ) { return build( d )->fInsidePlasma( radius, 0.0, psi ); }, scale,
						       isOmega ? "dF/domega" : "dF/dN" );
					check( isOmega ? eOmega[ static_cast<std::size_t>( level ) ] : eN[ 3*b + static_cast<std::size_t>( level ) ],
					       [ & ]( double d ) { return build( d )->dFdPsiInsidePlasma( radius, 0.0, psi ); }, scale,
					       isOmega ? "d( dF/dpsi )/domega" : "d( dF/dpsi )/dN" );
				}
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( theSourceRefusesWhatRouteADoesNotPose )
{
	Fixture const f( true );
	std::vector<meq::ContentSpecies> twoNegative = f.species;
	twoNegative[ 1 ].charge = -1.0;
	BOOST_CHECK_THROW( meq::ContentSource( twoNegative, f.psiAxis ), std::invalid_argument );
	auto const source = f.source();
	BOOST_CHECK_THROW( source->setUnknowns( { f.prefactors[ 0 ] }, f.omega ), std::invalid_argument );
	meq::BandEdgeOptions edge;
	edge.alpha = 0.08;
	edge.edgeOrder = 2;
	meq::ContentSystem system( meq::ContentBasis( { 0.08, 0.5, 0.92 }, edge ), { electronMass, deuteronMass },
	                           { -1.0, 1.0 } );
	BOOST_CHECK_THROW( system.setMoments( { { 1.0, 2.0 } }, { 1.0 } ), std::invalid_argument );
	// Moments stating a content negative at a knot are refused, the ion named.
	meq::BandProfile content;
	content.x = { 0.08, 0.5, 0.92 };
	content.value = { 1.0, -0.1, 1.0 };
	content.derivative = { 0.0, 0.0, 0.0 };
	meq::BandProfile const moments = system.basis().momentsOf( content );
	std::vector<double> b;
	for ( std::size_t i = 0; i < 3; ++i )
	{
		b.push_back( moments.value[ i ] );
		b.push_back( moments.derivative[ i ] );
	}
	try
	{
		system.setMoments( { b }, b, { "deuterium" } );
		BOOST_ERROR( "a negative content was taken" );
	}
	catch ( std::invalid_argument const &e )
	{
		std::string const what = e.what();
		BOOST_TEST( what.find( "\"deuterium\"" ) != std::string::npos, what );
		BOOST_TEST( what.find( "psi_N = 0.5" ) != std::string::npos, what );
	}
	content.value[ 1 ] = 0.1;
	meq::BandProfile const positive = system.basis().momentsOf( content );
	for ( std::size_t i = 0; i < 3; ++i )
	{
		b[ 2*i ] = positive.value[ i ];
		b[ 2*i + 1 ] = positive.derivative[ i ];
	}
	BOOST_CHECK_NO_THROW( system.setMoments( { b }, b, { "deuterium" } ) );
}

/*
 * THE BAND EDGE'S VANISHING TEMPERATURES AND ROTATION: where every density
 * and a temperature vanish together, as at a label, the point carries no
 * plasma, phi is not read and F is finite; a temperature at zero where a density is not is
 * refused by name; and an infinite Mach number -- omega^2/T growing without
 * bound -- is refused by name at a point outside its midplane crossing,
 * where the Boltzmann factor would overflow, and read inside it, where the
 * density falls to nothing.
 */
BOOST_AUTO_TEST_CASE( aVanishingTemperatureAndAnInfiniteMachNumberAreReadOrRefusedByName )
{
	Fixture const f( false );
	// T_e and both densities vanish together at x = 0.
	auto const vanishing = []( std::shared_ptr<meq::Profile const> p )
	{
		return std::make_shared<AnalyticProfile const>(
			[ p ]( double x ) { return x*( *p )( x ); },
			[ p ]( double x ) { return ( *p )( x ) + x*p->prime( x ); },
			[ p ]( double x ) { return 2.0*p->prime( x ) + x*p->doublePrime( x ); },
			[ p ]( double x ) { return 3.0*p->doublePrime( x ) + x*p->thirdPrime( x ); } );
	};
	std::vector<meq::ContentSpecies> species = f.species;
	species[ 0 ].temperature = vanishing( species[ 0 ].temperature );
	meq::ContentSource cold( species, f.psiAxis );
	cold.setNormalisation( f.psiAxis, f.psiBoundary );
	cold.setMidplaneCrossing( f.crossing );
	cold.setUnknowns( { vanishing( f.prefactors[ 0 ] ) }, f.omega );
	double const r0 = ( *f.crossing )( 0.0 );
	BOOST_TEST( std::isfinite( cold.fInsidePlasma( 0.9*r0, 0.0, f.psiOf( 0.0 ) ) ) );
	meq::ContentSource::PointReading r;
	cold.read( 0.9*r0, 0.0, r );
	BOOST_TEST( r.y == 0.0 );
	// T_e at zero where the density is not.
	meq::ContentSource refused( species, f.psiAxis );
	refused.setNormalisation( f.psiAxis, f.psiBoundary );
	refused.setMidplaneCrossing( f.crossing );
	refused.setUnknowns( f.prefactors, f.omega );
	BOOST_CHECK_THROW( refused.fInsidePlasma( 0.9*r0, 0.0, f.psiOf( 0.0 ) ), std::invalid_argument );
	// omega 1e4 times faster: m omega^2 ( R^2 - R_0^2 )/2T far past
	// maxBoltzmannExponent outside the crossing, minus it inside.
	auto const fast = wave( 2.0e9, 1.5e9, 3.0e8, 2.0 );
	auto const source = f.source( f.prefactors, fast, f.crossing );
	double const x = 0.5, inside = 0.8*( *f.crossing )( x ), outside = 1.2*( *f.crossing )( x );
	BOOST_CHECK_THROW( source->fInsidePlasma( outside, 0.0, f.psiOf( x ) ), std::invalid_argument );
	double const fIn = source->fInsidePlasma( inside, 0.0, f.psiOf( x ) );
	BOOST_TEST( std::isfinite( fIn ) );
	source->read( inside, x, r );
	for ( std::size_t s = 0; s < r.count; ++s )
		BOOST_TEST( r.a[ s ] < 0.0 );
}

namespace
{
	/// One input of a reading moved: which, and the direction it is moved
	/// along at the point x0 (a value, or a Psi-slope about x0).
	struct SecondKind
	{
		char const *name;
		meq::ContentSource::ReadingDirection direction;
	};

	/// The source with every input moved by d along @a dir about x0: each
	/// profile's value by d dv and its slope by d ds there.
	std::unique_ptr<meq::ContentSource> movedSource( Fixture const &f, meq::ContentSource::ReadingDirection const &dir,
	                                                 double d, double x0 )
	{
		auto along = [ & ]( std::shared_ptr<meq::Profile const> p, double value, double slope )
		{
			return moved( moved( p, d*value, 0, x0 ), d*slope, 1, x0 );
		};
		Fixture g = f;
		for ( std::size_t s = 0; s < g.species.size(); ++s )
			g.species[ s ].temperature = along( g.species[ s ].temperature, dir.dT[ s ], dir.dTPrime[ s ] );
		std::vector<std::shared_ptr<meq::Profile const>> n = g.prefactors;
		for ( std::size_t b = 0; b < n.size(); ++b )
			n[ b ] = along( n[ b ], dir.dN[ b + 1 ], dir.dNPrime[ b + 1 ] );
		auto const w = along( g.omega, dir.dOmega, dir.dOmegaPrime );
		// R_0 = sqrt( 2 W ), W moved by d ( dW + dW' ( x - x0 ) ).
		auto const r0 = f.crossing;
		double const dw = d*dir.dW, dwp = d*dir.dWPrime;
		auto const crossing = std::make_shared<AnalyticProfile const>(
			[ = ]( double x ) { double const v = ( *r0 )( x ); return std::sqrt( v*v + 2.0*( dw + dwp*( x - x0 ) ) ); },
			[ = ]( double x )
			{
				double const v = ( *r0 )( x );
				return ( v*r0->prime( x ) + dwp )/std::sqrt( v*v + 2.0*( dw + dwp*( x - x0 ) ) );
			},
			[]( double ) { return 0.0; }, []( double ) { return 0.0; } );
		return g.source( n, w, crossing );
	}
}

/*
 * THE READING'S SECOND DERIVATIVES (ContentSource::readSecond(), route A's
 * dphi_j/dx and dn_j/dx responses): y_Psi, y_R and each species' A_Psi and
 * A_R, with y and A themselves, differentiated along each input of the
 * reading -- each ion's N and dN/dPsi, omega's and W's value and slope, each
 * temperature's value and slope, and the point's R -- and along all at once,
 * against read() on the moved source differenced, phi re-found by the
 * closure at each rung: the closed form at two species, the root find at
 * three, whose stopping test (meq::quasineutralityRootTolerance) is the
 * readings' relative rounding.
 */
BOOST_AUTO_TEST_CASE( theReadingsSecondDerivativesMeetTheirLadders )
{
	for ( bool carbon : { false, true } )
	{
		Fixture const f( carbon );
		auto const source = f.source();
		std::size_t const n = f.species.size();
		double const noise = carbon ? meq::quasineutralityRootTolerance : std::numeric_limits<double>::epsilon();
		for ( auto const &p : points( f ) )
		{
			double const radius = p[ 0 ], x = p[ 1 ];
			std::vector<SecondKind> kinds;
			auto add = [ & ]( char const *name, auto set )
			{
				SecondKind k{ name, {} };
				set( k.direction );
				kinds.push_back( k );
			};
			for ( std::size_t b = 1; b < n; ++b )
			{
				double const v = ( *f.prefactors[ b - 1 ] )( x );
				add( "N", [ & ]( auto &d ) { d.dN[ b ] = 0.1*v; } );
				add( "dN/dPsi", [ & ]( auto &d ) { d.dNPrime[ b ] = 0.3*v; } );
			}
			double const omega = ( *f.omega )( x ), w = 0.5*( *f.crossing )( x )*( *f.crossing )( x );
			add( "omega", [ & ]( auto &d ) { d.dOmega = 0.1*omega; } );
			add( "domega/dPsi", [ & ]( auto &d ) { d.dOmegaPrime = 0.3*omega; } );
			add( "W", [ & ]( auto &d ) { d.dW = 0.1*w; } );
			add( "dW/dPsi", [ & ]( auto &d ) { d.dWPrime = 0.3*w; } );
			for ( std::size_t s = 0; s < n; ++s )
			{
				double const t = ( *f.species[ s ].temperature )( x );
				add( "T", [ & ]( auto &d ) { d.dT[ s ] = 0.1*t; } );
				add( "dT/dPsi", [ & ]( auto &d ) { d.dTPrime[ s ] = 0.3*t; } );
			}
			add( "R", [ & ]( auto &d ) { d.dR = 0.1*radius; } );
			SecondKind all{ "all at once", {} };
			for ( SecondKind const &k : kinds )
			{
				meq::ContentSource::ReadingDirection &a = all.direction;
				meq::ContentSource::ReadingDirection const &b = k.direction;
				for ( std::size_t s = 0; s < meq::maxSpecies; ++s )
				{
					a.dN[ s ] += b.dN[ s ];
					a.dNPrime[ s ] += b.dNPrime[ s ];
					a.dT[ s ] += b.dT[ s ];
					a.dTPrime[ s ] += b.dTPrime[ s ];
				}
				a.dOmega += b.dOmega;
				a.dOmegaPrime += b.dOmegaPrime;
				a.dW += b.dW;
				a.dWPrime += b.dWPrime;
				a.dR += b.dR;
			}
			kinds.push_back( all );
			meq::ContentSource::PointReading base;
			source->read( radius, x, base );
			for ( SecondKind const &k : kinds )
			{
				meq::ContentSource::SecondReading second;
				source->readSecond( radius, x, k.direction, second );
				auto reading = [ & ]( double d )
				{
					meq::ContentSource::PointReading o;
					movedSource( f, k.direction, d, x )->read( radius + d*k.direction.dR, x, o );
					return o;
				};
				// The terms each reading's rounding scales with: y's against T_e,
				// and A's own exponent's terms (theExponentsDerivativesMeetTheirLadders).
				double const te = ( *f.species[ 0 ].temperature )( x );
				auto exponentTerms = [ & ]( std::size_t t )
				{
					double const r0 = ( *f.crossing )( x );
					return std::max( 1.0, ( f.species[ t ].mass*omega*omega*0.5*( radius*radius + r0*r0 )
					                        + std::abs( f.species[ t ].charge*base.y ) )
					                      /( *f.species[ t ].temperature )( x ) );
				};
				std::string const what = std::string( k.name ) + ( carbon ? ", three species" : ", two species" );
				check( second.dY, [ & ]( double d ) { return reading( d ).y; }, 1.0, ( what + ": dy" ).c_str(),
				       std::abs( base.y ) + te, noise );
				check( second.dYPsi, [ & ]( double d ) { return reading( d ).dYdPsi; }, 1.0,
				       ( what + ": d( y_Psi )" ).c_str(), std::abs( base.dYdPsi ) + te, noise );
				check( second.dYR, [ & ]( double d ) { return reading( d ).dYdR; }, 1.0,
				       ( what + ": d( y_R )" ).c_str(), std::abs( base.dYdR )*radius + te, noise );
				for ( std::size_t t = 0; t < n; ++t )
				{
					double const terms = exponentTerms( t );
					check( second.dA[ t ], [ & ]( double d ) { return reading( d ).a[ t ]; }, 1.0,
					       ( what + ": dA" ).c_str(), terms, noise );
					check( second.dAPsi[ t ], [ & ]( double d ) { return reading( d ).dAdPsi[ t ]; }, 1.0,
					       ( what + ": d( A_Psi )" ).c_str(), terms + std::abs( base.dAdPsi[ t ] ), noise );
					check( second.dAR[ t ], [ & ]( double d ) { return reading( d ).dAdR[ t ]; }, 1.0,
					       ( what + ": d( A_R )" ).c_str(), ( terms + std::abs( base.dAdR[ t ] )*radius )/radius, noise );
				}
			}
		}
	}
}
