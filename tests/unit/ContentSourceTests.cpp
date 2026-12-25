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

#include "meq/BandTable.hpp"
#include "meq/Accuracy.hpp"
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

BOOST_AUTO_TEST_CASE( theBasisIsHermiteOnTheWholeBand )
{
	std::vector<double> const knots{ 0.0, 0.2, 0.37, 0.55, 0.71, 1.0 };
	meq::ContentBasis const basis( knots );
	BOOST_TEST( basis.size() == 2*knots.size() );
	std::vector<std::size_t> index;
	std::vector<double> value, slope;
	// At each knot (Psi = 1 - psi_N): the value function one and slope zero,
	// the slope function zero and its psi_N-slope one, so its Psi-slope -1.
	for ( std::size_t i = 0; i < knots.size(); ++i )
	{
		basis.basisAt( 1.0 - knots[ i ], index, value, slope );
		for ( std::size_t j = 0; j < index.size(); ++j )
		{
			double const v = index[ j ] == 2*i ? 1.0 : 0.0;
			double const s = index[ j ] == 2*i + 1 ? -1.0 : 0.0;
			BOOST_TEST( std::abs( value[ j ] - v ) <= 1.0e-14 );
			BOOST_TEST( std::abs( slope[ j ] - s ) <= 1.0e-14 );
		}
	}
	// A profile from entries equals the basis summed with them, at the labels
	// too, and is a band table's: read on the band alone.
	std::vector<double> entries;
	for ( std::size_t i = 0; i < knots.size(); ++i )
	{
		entries.push_back( 1.0 + knots[ i ] );
		entries.push_back( 0.5 );
	}
	auto const p = basis.profile( entries );
	BOOST_TEST( dynamic_cast<meq::BandSplineProfile const *>( p.get() ) != nullptr );
	meq::BandSplineProfile::resetOutsideReads();
	for ( double x : { 0.0, 0.01, 0.05, 0.3, 0.66, 0.95, 0.99, 1.0 } )
	{
		basis.basisAt( x, index, value, slope );
		double v = 0.0, s = 0.0;
		for ( std::size_t j = 0; j < index.size(); ++j )
		{
			v += entries[ index[ j ] ]*value[ j ];
			s += entries[ index[ j ] ]*slope[ j ];
		}
		BOOST_TEST( std::abs( v - ( *p )( x ) ) <= 1.0e-13 );
		BOOST_TEST( std::abs( s - p->prime( x ) ) <= 1.0e-12 );
	}
	BOOST_TEST( meq::BandSplineProfile::outsideReads() == 0u );
	// The labels' values are the end knots' entries, exactly: nothing between
	// a band edge and a label, since there is no gap.
	BOOST_TEST( ( *p )( 1.0 ) == entries[ 0 ] );
	BOOST_TEST( ( *p )( 0.0 ) == entries[ 2*( knots.size() - 1 ) ] );
	// Knots that do not span the whole plasma are refused.
	BOOST_CHECK_THROW( meq::ContentBasis( { 0.08, 0.5, 0.92 } ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::ContentBasis( { 0.0, 0.5, 0.92 } ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::ContentBasis( { 0.08, 0.5, 1.0 } ), std::invalid_argument );
	// contentOf() inverts momentsOf(): a content in the basis's space back as
	// itself, to the mass matrix's conditioning times round-off -- its
	// infinity-norm condition number on these knots is below 9.4e4, and |f|
	// reaches 3.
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
 * ONE PIECE EXTENDED, AND THE JUMP AT A KNOT (the moments' element-and-
 * crossing form, GradShafranovSolver::momentPoints()). On its own interval a
 * piece is basisAt() itself, value and Psi-slope; read past it, it is the
 * same cubic, so four of its values at Chebyshev points inside the interval
 * extrapolate to it; the jump at an inner knot is the piece above less the
 * piece below, and with its slope vanishes at the knot (the basis is C^1),
 * and the jump at either end is the one piece there, the band's edge, with
 * nothing past it; a piece off the band reads nothing. Uneven knots, so a wrong width or a reversed knot
 * shows.
 */
BOOST_AUTO_TEST_CASE( aPieceReadPastItsIntervalIsItsCubic )
{
	std::vector<double> const knots{ 0.0, 0.2, 0.37, 0.55, 0.71, 1.0 };
	meq::ContentBasis const basis( knots );
	std::vector<double> const y = basis.knotsPsi();
	BOOST_TEST( y.size() == knots.size() );
	for ( std::size_t j = 0; j < y.size(); ++j )
		BOOST_TEST( std::abs( y[ j ] - ( 1.0 - knots[ knots.size() - 1 - j ] ) ) <= 1.0e-15 );
	std::size_t const size = basis.size();
	std::vector<std::size_t> index;
	std::vector<double> value, slope;
	auto dense = [ & ]( auto const &read, double x, std::vector<double> &v, std::vector<double> &d )
	{
		read( x, index, value, slope );
		v.assign( size, 0.0 );
		d.assign( size, 0.0 );
		for ( std::size_t a = 0; a < index.size(); ++a )
		{
			v[ index[ a ] ] += value[ a ];
			d[ index[ a ] ] += slope[ a ];
		}
	};
	std::vector<double> v, d, w, e;
	auto const shipped = [ & ]( double x, auto &i, auto &a, auto &b ) { basis.basisAt( x, i, a, b ); };
	for ( int piece = 0; piece + 1 < static_cast<int>( y.size() ); ++piece )
	{
		auto const extended = [ & ]( double x, auto &i, auto &a, auto &b ) { basis.pieceAt( x, piece, i, a, b ); };
		double const low = y[ static_cast<std::size_t>( piece ) ], high = y[ static_cast<std::size_t>( piece ) + 1 ];
		// On the interval, basisAt()'s.
		for ( double t : { 0.0, 0.13, 0.5, 0.91, 1.0 } )
		{
			double const x = low + t*( high - low );
			dense( shipped, x, v, d );
			dense( extended, x, w, e );
			for ( std::size_t k = 0; k < size; ++k )
			{
				BOOST_TEST( std::abs( w[ k ] - v[ k ] ) <= 1.0e-13 );
				BOOST_TEST( std::abs( e[ k ] - d[ k ] )*( high - low ) <= 1.0e-12 );
			}
		}
		// Past it, the Lagrange cubic through four of its own values.
		double nodes[ 4 ];
		std::vector<double> at[ 4 ];
		for ( int c = 0; c < 4; ++c )
		{
			nodes[ c ] = 0.5*( low + high ) + 0.5*( high - low )*std::cos( ( 2*c + 1 )*M_PI/8.0 );
			std::vector<double> unused;
			dense( shipped, nodes[ c ], at[ c ], unused );
		}
		for ( double x : { -0.3, 0.05, 0.6, 1.4 } )
		{
			dense( extended, x, w, e );
			for ( std::size_t k = 0; k < size; ++k )
			{
				double lagrange = 0.0;
				for ( int c = 0; c < 4; ++c )
				{
					double l = 1.0;
					for ( int o = 0; o < 4; ++o )
						if ( o != c )
							l *= ( x - nodes[ o ] )/( nodes[ c ] - nodes[ o ] );
					lagrange += l*at[ c ][ k ];
				}
				BOOST_TEST( std::abs( w[ k ] - lagrange ) <= 1.0e-9*( 1.0 + std::abs( lagrange ) ) );
			}
		}
	}
	// Off the band, nothing.
	basis.pieceAt( 0.3, -1, index, value, slope );
	BOOST_TEST( index.empty() );
	basis.pieceAt( 0.3, static_cast<int>( y.size() ) - 1, index, value, slope );
	BOOST_TEST( index.empty() );
	// The jumps: zero with their slopes at the knot; past it on either side,
	// the piece above less the piece below.
	for ( int knot = 0; knot < static_cast<int>( y.size() ); ++knot )
	{
		auto const jump = [ & ]( double x, auto &i, auto &a, auto &b ) { basis.jumpAt( x, knot, i, a, b ); };
		auto const above = [ & ]( double x, auto &i, auto &a, auto &b ) { basis.pieceAt( x, knot, i, a, b ); };
		auto const below = [ & ]( double x, auto &i, auto &a, auto &b ) { basis.pieceAt( x, knot - 1, i, a, b ); };
		// At an inner knot; at an end the band's edge, which q's double
		// zero carries in the moments.
		if ( knot > 0 && knot + 1 < static_cast<int>( y.size() ) )
		{
			dense( jump, y[ static_cast<std::size_t>( knot ) ], w, e );
			for ( std::size_t k = 0; k < size; ++k )
			{
				BOOST_TEST( std::abs( w[ k ] ) <= 1.0e-13 );
				BOOST_TEST( std::abs( e[ k ] ) <= 1.0e-11 );
			}
		}
		for ( double x : { 0.1, 0.45, 0.8 } )
		{
			std::vector<double> va, da, vb, db;
			dense( jump, x, w, e );
			dense( above, x, va, da );
			dense( below, x, vb, db );
			for ( std::size_t k = 0; k < size; ++k )
				BOOST_TEST( std::abs( w[ k ] - ( va[ k ] - vb[ k ] ) ) <= 1.0e-13 );
		}
	}
}

/*
 * A DENSITY IS NEVER NEGATIVE OR ZERO ON THE BAND (MIRROR-BAND-PLAN.md MB-0):
 * ContentSystem::requirePositiveDensities() refuses a state whose ion
 * density's Hermite cubic reaches zero anywhere on [ 0, 1 ], naming the
 * species and where, and passes one that stays positive. Two ions and the
 * electrons on eight knots: a gentle bump passes; the deuterons positive at
 * every knot but steep enough at the inner label to dip below zero between
 * the first two knots are refused, the minimum hermiteMinimum()'s closed form
 * on that piece and no higher than the density the source reads
 * (prefactor()), sampled. The electrons, N_e = N_D + 6 N_C, are positive
 * wherever every ion is, so no electron check is needed.
 */
BOOST_AUTO_TEST_CASE( aNonPositiveDensityIsRefusedByName )
{
	std::vector<double> knots;
	for ( int i = 0; i <= 7; ++i )
		knots.push_back( i/7.0 );
	meq::ContentSystem const system( meq::ContentBasis( knots ), { electronMass, deuteronMass, carbonMass },
	                                 { -1.0, 1.0, 6.0 }, 2 );
	std::size_t const k = system.blockSize();
	std::vector<std::string> const names{ "electron", "deuterium", "carbon" };
	// Entries: value then psi_N-slope a knot; a bump, positive throughout.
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
	BOOST_CHECK_NO_THROW( system.requirePositiveDensities( unknowns, names ) );

	// Steep: the deuterons at the inner label v = 1e18, falling at 200 v per
	// psi_N into the first piece, positive at every knot.
	double const v = 1.0e18;
	std::vector<double> steep = gentle( 1.0e19 );
	steep[ 0 ] = v;
	steep[ 1 ] = -200.0*v;
	for ( std::size_t i = 0; i < knots.size(); ++i )
		BOOST_TEST_REQUIRE( steep[ 2*i ] > 0.0 );
	double const exact = meq::hermiteMinimum( knots[ 0 ], steep[ 0 ], steep[ 1 ], knots[ 1 ], steep[ 2 ], steep[ 3 ] );
	BOOST_TEST_REQUIRE( exact < 0.0 );
	build( steep );
	meq::BandMinimum const low = system.basis().minimum( steep );
	BOOST_TEST( low.value == exact );
	BOOST_TEST( low.at > knots[ 0 ] );
	BOOST_TEST( low.at < knots[ 1 ] );
	bool named = false;
	try
	{
		system.requirePositiveDensities( unknowns, names );
	}
	catch ( meq::NonPositiveDensityError const &e )
	{
		named = std::string( e.what() ).find( "deuterium" ) != std::string::npos;
		std::printf( "  refused: %s\n", e.what() );
	}
	BOOST_TEST( named, "a deuterium density reaching " << exact << " is refused, by name" );
	// The density the source reads (Psi = 1 - psi_N), sampled across the
	// first piece: never below the exact minimum, and reaching it.
	auto const read = system.prefactor( 0, unknowns );
	double lowest = v;
	for ( int i = 0; i <= 4000; ++i )
		lowest = std::min( lowest, ( *read )( 1.0 - knots[ 1 ]*i/4000.0 ) );
	std::printf( "  deuterium: exact minimum %.6e, the source's sampled %.6e\n", exact, lowest );
	BOOST_TEST( lowest >= exact - 1.0e-12*v );
	BOOST_TEST( lowest <= exact + 1.0e-6*v );
}

namespace
{
	/// int_0^1 f dPsi on 512 panels of 10-point Gauss: far below any fit here.
	double fine( std::function<double( double )> const &f )
	{
		static std::array<double, 10> const x{ -0.973906528517171720078, -0.865063366688984510732,
		                                       -0.679409568299024406234, -0.433395394129247190799,
		                                       -0.148874338981631210885, 0.148874338981631210885,
		                                       0.433395394129247190799, 0.679409568299024406234,
		                                       0.865063366688984510732, 0.973906528517171720078 };
		static std::array<double, 10> const w{ 0.066671344308688137594, 0.149451349150580593146,
		                                       0.219086362515982043996, 0.269266719309996355091,
		                                       0.295524224714752870174, 0.295524224714752870174,
		                                       0.269266719309996355091, 0.219086362515982043996,
		                                       0.149451349150580593146, 0.066671344308688137594 };
		int const panels = 512;
		double sum = 0.0;
		for ( int p = 0; p < panels; ++p )
		{
			double const a = double( p )/panels, h = 0.5/panels;
			for ( std::size_t g = 0; g < x.size(); ++g )
				sum += h*w[ g ]*f( a + h*( 1.0 + x[ g ] ) );
		}
		return sum;
	}

	/// Each ion row's relative miss of int l_j W dPsi, by basis entry, at
	/// N = 1, omega = 0, every species' moments W's; zero for a tied row,
	/// which is no moment (ContentSystem::innerSlopeTie()).
	std::vector<double> fitRowMisses( std::size_t intervals, int refinement,
	                                  std::function<double( double )> const &weight )
	{
		std::vector<double> knots;
		for ( std::size_t i = 0; i <= intervals; ++i )
			knots.push_back( double( i )/double( intervals ) );
		meq::ContentSystem const system( meq::ContentBasis( knots ), { electronMass, deuteronMass }, { -1.0, 1.0 },
		                                 refinement );
		std::size_t const count = system.momentCount(), k = system.blockSize();
		std::vector<double> moments( system.moments(), 0.0 );
		for ( std::size_t m = 0; m < count; ++m )
		{
			double const mu = fine( [ & ]( double psi )
			{
				std::vector<double> value( count ), slope( count );
				system.momentWeightsAt( psi, value.data(), slope.data() );
				return value[ m ]*weight( psi );
			} );
			for ( std::size_t set = 0; set < system.momentSets(); ++set )
				moments[ set*count + m ] = mu;
		}
		std::vector<double> unknowns( system.size(), 0.0 );
		for ( std::size_t i = 0; i < knots.size(); ++i )
			unknowns[ 2*i ] = 1.0;   // the ion's N = 1, slope 0; omega 0
		meq::ContentSystem::Evaluation e;
		system.evaluate( moments, unknowns, e, false );
		std::vector<double> miss( k );
		for ( std::size_t j = 0; j < k; ++j )
		{
			if ( system.tiedRow( j ) )
				continue;
			double const exact = fine( [ & ]( double psi )
			{
				std::vector<std::size_t> index;
				std::vector<double> value, slope;
				system.basis().basisAt( psi, index, value, slope );
				for ( std::size_t a = 0; a < index.size(); ++a )
					if ( index[ a ] == j )
						return value[ a ]*weight( psi );
				return 0.0;
			} );
			miss[ j ] = std::abs( e.residual[ j ] - exact )/std::abs( exact );
		}
		return miss;
	}
}

/*
 * THE ROWS' ALGEBRA: d( rows )/du and d( rows )/d( moments ) against the rows
 * differenced, and the total content -- the value functions sum to one on the
 * band -- against Sum_i N_i W over the band directly.
 */
BOOST_AUTO_TEST_CASE( theRowsDerivativesMeetTheirLadders )
{
	std::vector<double> knots;
	for ( int i = 0; i <= 7; ++i )
		knots.push_back( i/7.0 );
	meq::ContentSystem system( meq::ContentBasis( knots ), { electronMass, deuteronMass, carbonMass },
	                           { -1.0, 1.0, 6.0 }, 2 );
	BOOST_TEST( system.electron() == 0u );
	BOOST_TEST( system.ions().size() == 2u );
	std::size_t const k = system.size(), mm = system.moments();
	std::vector<double> u( k ), moments( mm );
	for ( std::size_t i = 0; i < k; ++i )
		u[ i ] = 1.0 + 0.3*std::sin( 1.7*double( i ) );
	// The moments of a smooth positive weight, another a set: what a plasma's
	// shells give. Moments drawn at random would state a W that swings by
	// orders of magnitude between the fit's functions, whose rows then
	// cancel from terms far larger than themselves.
	std::size_t const count = system.momentCount();
	for ( std::size_t set = 0; set < system.momentSets(); ++set )
		for ( std::size_t m = 0; m < count; ++m )
			moments[ set*count + m ] = fine( [ & ]( double psi )
			{
				std::vector<double> value( count ), slope( count );
				system.momentWeightsAt( psi, value.data(), slope.data() );
				return value[ m ]*( 0.2 + 0.1*std::cos( 0.9*double( set ) + 2.0*psi ) );
			} );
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
	// A direction of the moments a plasma's change gives, smooth as they are.
	for ( std::size_t set = 0; set < system.momentSets(); ++set )
		for ( std::size_t m = 0; m < count; ++m )
			dm[ set*count + m ] = fine( [ & ]( double psi )
			{
				std::vector<double> value( count ), slope( count );
				system.momentWeightsAt( psi, value.data(), slope.data() );
				return value[ m ]*std::sin( 1.3*double( set ) + 3.0*psi );
			} );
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
 * THE INNER LABEL'S END SLOPES ARE TIED (ContentSystem::innerSlopeTie()):
 * the tie row of each block vanishes on every cubic, on knots of unequal
 * spacing, and on no Hermite data that is not one cubic over the first two
 * intervals; its right-hand side is zero; with two knots nothing is tied.
 */
BOOST_AUTO_TEST_CASE( theInnerLabelsEndSlopeIsTiedNotAKnot )
{
	std::vector<double> const knots{ 0.0, 0.13, 0.4, 0.7, 1.0 };
	meq::ContentSystem system( meq::ContentBasis( knots ), { electronMass, deuteronMass }, { -1.0, 1.0 } );
	std::size_t const n = system.blockSize();
	std::vector<double> const &w = system.innerSlopeTie();
	BOOST_TEST_REQUIRE( w.size() == 6u );
	BOOST_TEST( w[ 1 ] == 1.0 );
	auto tieOf = [ & ]( std::function<double( double )> const &f, std::function<double( double )> const &df )
	{
		double tie = 0.0, scale = 0.0;
		for ( std::size_t e = 0; e < 6; ++e )
		{
			double const x = knots[ e/2 ];
			double const term = w[ e ]*( e%2 == 0 ? f( x ) : df( x ) );
			tie += term;
			scale = std::max( scale, std::abs( term ) );
		}
		return std::abs( tie )/scale;
	};
	BOOST_TEST( tieOf( []( double ) { return 1.0; }, []( double ) { return 0.0; } ) < 1e-14 );
	BOOST_TEST( tieOf( []( double x ) { return 2.0 - x; }, []( double ) { return -1.0; } ) < 1e-14 );
	BOOST_TEST( tieOf( []( double x ) { return 0.5 + 3.0*x*x; }, []( double x ) { return 6.0*x; } ) < 1e-14 );
	BOOST_TEST( tieOf( []( double x ) { return 1.0 + x - 4.0*x*x*x; }, []( double x ) { return 1.0 - 12.0*x*x; } )
	            < 1e-14 );
	// A quartic is not one cubic: the tie reads it.
	BOOST_TEST( tieOf( []( double x ) { return x*x*x*x; }, []( double x ) { return 4.0*x*x*x; } ) > 1e-3 );

	// The rows: the tie's residual and its derivatives, every block.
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
	system.setMoments( { b }, b );
	for ( std::size_t i = 0; i < system.size(); ++i )
		BOOST_TEST( system.tiedRow( i ) == ( i%n == 1 ), "row " << i );
	for ( std::size_t block = 0; block < system.blocks(); ++block )
		BOOST_TEST( system.rightHandSide()[ block*n + 1 ] == 0.0 );
	std::vector<double> u( system.size() ), moments( system.moments(), 0.5 );
	for ( std::size_t i = 0; i < u.size(); ++i )
		u[ i ] = 1.0 + 0.3*std::sin( 1.7*double( i ) );
	meq::ContentSystem::Evaluation e;
	system.evaluate( moments, u, e );
	for ( std::size_t block = 0; block < system.blocks(); ++block )
	{
		std::size_t const row = block*n + 1;
		double tie = 0.0;
		for ( std::size_t i = 0; i < 6; ++i )
			tie += w[ i ]*u[ block*n + i ];
		BOOST_TEST( e.residual[ row ] == tie );
		for ( std::size_t i = 0; i < system.size(); ++i )
		{
			bool const inTie = i >= block*n && i < block*n + 6;
			BOOST_TEST( e.dUnknowns[ row*system.size() + i ] == ( inTie ? w[ i - block*n ] : 0.0 ) );
		}
		for ( std::size_t m = 0; m < system.moments(); ++m )
			BOOST_TEST( e.dMoments[ row*system.moments() + m ] == 0.0 );
	}

	meq::ContentSystem const two( meq::ContentBasis( { 0.0, 1.0 } ), { electronMass, deuteronMass }, { -1.0, 1.0 } );
	BOOST_TEST( two.innerSlopeTie().empty() );
	BOOST_TEST( !two.tiedRow( 1 ) );
}

/*
 * THE FIT OF W, AT THE LABELS AS INSIDE (MEASUREMENTS.md M-635). The rows read the
 * shell's weight W( Psi ) through its moments int q f_m W dPsi, q vanishing
 * at both labels, and integrate each basis function against the fit. Here
 * W is given in closed form -- smooth and non-polynomial, and a variant whose
 * second derivative jumps at every knot as a table's does -- its moments are
 * computed by a composite rule far finer than the fit, N = 1, and each ion
 * row, int l_j W_fit dPsi, is read against int l_j W dPsi:
 *
 *  - a W in the fit's own space comes back to round-off, at the default
 *    refinement and off it;
 *  - otherwise every row's error falls as the knots double, at the
 *    Hermite cubic's order, the END rows' -- the value functions of the
 *    knots on the labels -- with the inside's;
 *  - and the refinement off its default reads the same W closer.
 */
BOOST_AUTO_TEST_CASE( theFitConvergesAsTheKnotsRefine )
{
	// A W in the fit's space at refinement 1 and 2: the Hermite cubic
	// through a smooth function's values and slopes at eight intervals.
	std::vector<double> const hermiteKnots{ 0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0 };
	auto const smooth = []( double psi ) { return 0.3 + 0.25*std::cos( 3.0*psi ) + 0.1*std::exp( 2.0*psi ); };
	auto const smoothSlope = []( double psi ) { return -0.75*std::sin( 3.0*psi ) + 0.2*std::exp( 2.0*psi ); };
	auto const hermite = [ & ]( double psi )
	{
		std::size_t i = std::min<std::size_t>( static_cast<std::size_t>( psi*8.0 ), 7 );
		double const a = hermiteKnots[ i ], b = hermiteKnots[ i + 1 ], h = b - a, t = ( psi - a )/h;
		return ( 2*t*t*t - 3*t*t + 1 )*smooth( a ) + ( t*t*t - 2*t*t + t )*h*smoothSlope( a )
		       + ( -2*t*t*t + 3*t*t )*smooth( b ) + ( t*t*t - t*t )*h*smoothSlope( b );
	};
	for ( int refinement : { 1, 2 } )
	{
		std::vector<double> const miss = fitRowMisses( 8, refinement, hermite );
		double const worst = *std::max_element( miss.begin(), miss.end() );
		std::printf( "  a W in the fit's space, refinement %d: worst row %.3e\n", refinement, worst );
		// Reproduced to the fit's rounding: Q^-1's entries at the labels
		// are large where q is small, and the rows sum them against moments
		// of the opposite sign (3.6e-12 and 1.4e-11 here), so the bound is
		// two decades under the first rung below and far above round-off.
		BOOST_TEST( worst <= 1.0e-9, "refinement " << refinement << ": a W in the fit's space is not "
		            "reproduced: " << worst );
	}

	// Smooth, and with its second derivative jumping at every knot of 16, as
	// W's does where a table's or omega's does: the smooth one plus the
	// Hermite cubic through cos( 9 Psi )'s values and slopes on sixteen
	// intervals, C^1 at its knots.
	auto const kinked = [ & ]( double psi )
	{
		std::size_t const i = std::min<std::size_t>( static_cast<std::size_t>( psi*16.0 ), 15 );
		double const a = double( i )/16.0, b = double( i + 1 )/16.0, h = b - a, t = ( psi - a )/h;
		auto const f = []( double x ) { return std::cos( 9.0*x ); };
		auto const df = []( double x ) { return -9.0*std::sin( 9.0*x ); };
		double const piece = ( 2*t*t*t - 3*t*t + 1 )*f( a ) + ( t*t*t - 2*t*t + t )*h*df( a )
		                     + ( -2*t*t*t + 3*t*t )*f( b ) + ( t*t*t - t*t )*h*df( b );
		return smooth( psi ) + 0.05*piece;
	};
	for ( auto const &[ name, weight ] : { std::pair<char const *, std::function<double( double )>>{ "smooth", smooth },
	                                       std::pair<char const *, std::function<double( double )>>{ "kinked", kinked } } )
	{
		std::vector<std::size_t> const counts{ 4, 8, 16, 32 };
		std::vector<double> ends, inside;
		for ( std::size_t n : counts )
		{
			std::vector<double> const miss = fitRowMisses( n, 1, weight );
			// Entries 0 and 2n: the value functions of the knots on the labels.
			double const end = std::max( miss[ 0 ], miss[ 2*n ] );
			double in = 0.0;
			for ( std::size_t i = 1; i < n; ++i )
				in = std::max( in, miss[ 2*i ] );
			ends.push_back( end );
			inside.push_back( in );
			std::printf( "  %s W, %2zu intervals: the end rows %.3e, inside %.3e\n", name, n, end, in );
		}
		for ( std::size_t r = 1; r < counts.size(); ++r )
		{
			double const endOrder = std::log2( ends[ r - 1 ]/ends[ r ] );
			double const insideOrder = std::log2( inside[ r - 1 ]/inside[ r ] );
			std::printf( "  %s W, %zu -> %zu: order %.2f at the ends, %.2f inside\n", name, counts[ r - 1 ],
			             counts[ r ], endOrder, insideOrder );
		}
		// The ends at the Hermite cubic's order, as the inside: q makes the
		// fit's value at a label an extrapolation from its interval, which
		// costs the end rows a constant factor over the inside's (some 250
		// here) and not their order. Read where every kink is a knot.
		double const endOrder = std::log2( ends[ ends.size() - 2 ]/ends.back() );
		double const insideOrder = std::log2( inside[ inside.size() - 2 ]/inside.back() );
		BOOST_TEST( endOrder >= 3.5, name << " W: the end rows converge at " << endOrder
		            << " as the knots double, below the Hermite cubic's 4" );
		BOOST_TEST( insideOrder >= 3.5, name << " W: the inside rows converge at " << insideOrder
		            << " as the knots double, below the Hermite cubic's 4" );
		// Off the default: the same knots, the fit refined, closer.
		std::vector<double> const refined = fitRowMisses( 8, 2, weight );
		double const refinedEnd = std::max( refined[ 0 ], refined[ 16 ] );
		std::printf( "  %s W, 8 intervals, refinement 2: the end rows %.3e against %.3e\n", name, refinedEnd,
		             ends[ 1 ] );
		BOOST_TEST( refinedEnd < ends[ 1 ], name << " W: refinement 2 does not read the ends closer" );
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
	meq::ContentSystem system( meq::ContentBasis( { 0.0, 0.5, 1.0 } ), { electronMass, deuteronMass },
	                           { -1.0, 1.0 } );
	BOOST_CHECK_THROW( system.setMoments( { { 1.0, 2.0 } }, { 1.0 } ), std::invalid_argument );
	// Moments stating a content negative at a knot are refused, the ion named.
	meq::BandProfile content;
	content.x = { 0.0, 0.5, 1.0 };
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
 * VANISHING TEMPERATURES AND ROTATION, as a user's table may give them:
 * where every density and a temperature vanish together, the point carries no
 * plasma, phi is not read and F is finite, and read() refuses it as a state no
 * band installs; a temperature at zero where a density is not is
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
	// read(), route A's Jacobian reading, has no early return: on a band
	// every density and temperature is positive (MIRROR-BAND-PLAN.md MB-0),
	// so a vanishing one there was installed unchecked, a logic error.
	meq::ContentSource::PointReading r;
	BOOST_CHECK_THROW( cold.read( 0.9*r0, 0.0, r ), std::logic_error );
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

/*
 * THE MOMENTS' RULE FROM THE TARGET (contentMomentOrderFor(),
 * contentMomentInterfaceOrderFor(), MEASUREMENTS.md M-664): the base order
 * is 8 at the default target and 6 at every looser one; below the default
 * it is the least whose modelled error, 1.5 decades for two orders from the
 * default order's, keeps the default's margin over the target, up to the
 * cap; it never falls as the target tightens. The interface order is the
 * least whose error, the chord's 1.6e-5 times 1.8e-3 a further order, meets
 * contentMomentShare of the target, and never the chord. A target outside
 * ( 0, 1 ) is refused. At targets off the default on both sides.
 */
BOOST_AUTO_TEST_CASE( theMomentRuleIsTheLeastThatMeetsTheTargetsShare )
{
	double const atDefault = 2.83e-8; // M-664: the rows' error at order 8, k = 3, 25 knots
	auto modelled = [ & ]( int order )
	{
		return atDefault*std::pow( 10.0, meq::contentMomentDecadesPerOrder*( meq::contentMomentOrderAtDefault - order ) );
	};
	int last = meq::contentMomentRuleCap;
	for ( double target : { 1.0e-12, 1.0e-9, 5.0e-8, 5.0e-7, 1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3, 1.0e-2 } )
	{
		int const order = meq::contentMomentOrderFor( target );
		BOOST_TEST_MESSAGE( "target " << target << ": order " << order << ", interface "
		                    << meq::contentMomentInterfaceOrderFor( target ) );
		BOOST_TEST( order <= meq::contentMomentRuleCap );
		BOOST_TEST( order <= last );
		last = order;
		if ( target > meq::defaultAccuracyTarget )
			BOOST_TEST( order == meq::contentMomentOrderLoose, "target " << target );
		else if ( order < meq::contentMomentRuleCap )
		{
			// What the order must reach: the default order's error scaled
			// with the target, the default's margin over its share kept.
			double const share = atDefault*target/meq::defaultAccuracyTarget;
			BOOST_TEST( modelled( order ) <= share*( 1.0 + 1e-9 ), "target " << target );
			if ( order > meq::contentMomentOrderAtDefault )
				BOOST_TEST( modelled( order - 1 ) > share, "target " << target << ": order " << order - 1
				            << " would do" );
		}
		int const m = meq::contentMomentInterfaceOrderFor( target );
		BOOST_TEST( m >= 2 );
		double const interfaceError = meq::contentChordError*std::pow( meq::contentInterfaceFactor, m - 1 );
		BOOST_TEST( ( m == 2 || interfaceError <= meq::contentMomentShare*target ), "target " << target );
		if ( m > 2 )
			BOOST_TEST( meq::contentChordError*std::pow( meq::contentInterfaceFactor, m - 2 )
			            > meq::contentMomentShare*target );
	}
	BOOST_TEST( meq::contentMomentOrderFor( meq::defaultAccuracyTarget ) == meq::contentMomentOrderAtDefault );
	BOOST_TEST( meq::contentMomentOrderFor( 1.0e-30 ) == meq::contentMomentRuleCap );
	BOOST_TEST( meq::contentMomentInterfaceOrderFor( meq::defaultAccuracyTarget ) == 2 );
	for ( double bad : { 0.0, -1.0e-4, 1.0, 2.0 } )
	{
		BOOST_CHECK_THROW( meq::contentMomentOrderFor( bad ), std::invalid_argument );
		BOOST_CHECK_THROW( meq::contentMomentInterfaceOrderFor( bad ), std::invalid_argument );
	}
}

/*
 * THE SELECTION'S CHOICE OF ORDERS (meq::chooseMomentOrders(), behind
 * GradShafranovSolver::MomentOrderSelection), on each interval's moves of the
 * delivered profiles at the floor and at the order asked:
 *   - within the budget at the floor, nothing is raised;
 *   - above it, the greatest gains are raised first until the estimate, the
 *     largest of the moves summed interval by interval, is within it;
 *   - where no choice meets the budget, every interval runs the order asked.
 *     An interval whose order asked estimates no better than its floor is
 *     then unresolved against the reference, and its floor estimate is no
 *     evidence the floor is harmless: GF1 on the runner image's mesh left
 *     its inner interval at 3 on such an estimate (0.0058 at the floor,
 *     0.0107 at 6), and the next solve moved the state by 3.4e-4.
 */
BOOST_AUTO_TEST_CASE( theSelectionRaisesTheGreatestGainsAndKeepsTheOrderAskedWhereNoChoiceMeetsTheBudget )
{
	// Two profile entries; three intervals.
	std::vector<std::vector<double>> const floorMoves = { { 4.0e-6, 1.0e-6 }, { 1.0e-6, 3.0e-6 }, { 2.0e-7, 1.0e-7 } };
	std::vector<std::vector<double>> const topMoves = { { 1.0e-8, 1.0e-8 }, { 1.0e-8, 2.0e-8 }, { 1.0e-8, 1.0e-8 } };

	auto near = []( double a, double b ) { return std::abs( a - b ) <= 1.0e-12*std::abs( b ); };
	// At the floor the entries sum to 5.2e-6 and 4.1e-6.
	meq::MomentOrderChoice const loose = meq::chooseMomentOrders( floorMoves, topMoves, 1.0e-5 );
	BOOST_TEST( ( loose.raised == std::vector<bool>{ false, false, false } ) );
	BOOST_TEST( near( loose.estimateAtFloor, 5.2e-6 ) );
	BOOST_TEST( loose.estimateSelected == loose.estimateAtFloor );

	// The first interval's gain the greatest: raised, it leaves
	// max( 1.21e-6, 3.11e-6 ), still above 2e-6; the second raised next
	// leaves 2.2e-7.
	meq::MomentOrderChoice const some = meq::chooseMomentOrders( floorMoves, topMoves, 2.0e-6 );
	BOOST_TEST( ( some.raised == std::vector<bool>{ true, true, false } ) );
	BOOST_TEST( near( some.estimateSelected, 2.2e-7 ) );

	// A budget no choice meets, the third interval estimating worse at the
	// order asked than at the floor: the greatest gains raised leave 2.2e-7,
	// and every interval runs the order asked, 5.2e-7.
	std::vector<std::vector<double>> worse = topMoves;
	worse[ 2 ] = { 5.0e-7, 4.0e-7 };
	meq::MomentOrderChoice const none = meq::chooseMomentOrders( floorMoves, worse, 1.0e-9 );
	BOOST_TEST( ( none.raised == std::vector<bool>{ true, true, true } ) );
	BOOST_TEST( near( none.estimateSelected, 5.2e-7 ), "the estimate with every interval raised" );

	BOOST_CHECK_THROW( meq::chooseMomentOrders( floorMoves, { { 1.0, 1.0 } }, 1.0 ), std::invalid_argument );
}
