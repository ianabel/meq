#include "ContentSource.hpp"

#include "Accuracy.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <cstdio>
#include <cstdlib> // PROBE
#include <string>
#include <utility>

namespace meq
{
	namespace
	{
		void requireTarget( double target, char const *who )
		{
			if ( !( target > 0.0 && target < 1.0 ) )
				throw std::invalid_argument( std::string( who ) + ": the accuracy target " + std::to_string( target )
				                             + " is not in ( 0, 1 )" );
		}
	}

	int contentMomentOrderFor( double target )
	{
		requireTarget( target, "meq::contentMomentOrderFor()" );
		if ( target > defaultAccuracyTarget )
			return contentMomentOrderLoose;
		// Decades below the default, rounded up towards the more accurate rule.
		double const decades = std::log10( defaultAccuracyTarget/target );
		int const shift = static_cast<int>( std::ceil( decades/contentMomentDecadesPerOrder - 1e-9 ) );
		return std::min( contentMomentOrderAtDefault + shift, contentMomentRuleCap );
	}

	int contentMomentInterfaceOrderFor( double target )
	{
		requireTarget( target, "meq::contentMomentInterfaceOrderFor()" );
		double const asked = contentMomentShare*target;
		if ( asked >= contentChordError*contentInterfaceFactor )
			return 2;
		double const factors = std::log10( asked/contentChordError )/std::log10( contentInterfaceFactor );
		return 1 + static_cast<int>( std::ceil( factors - 1e-9 ) );
	}

	MomentOrderChoice chooseMomentOrders( std::vector<std::vector<double>> const &floorMoves,
	                                      std::vector<std::vector<double>> const &topMoves, double budget )
	{
		std::size_t const intervals = floorMoves.size();
		std::size_t const entries = intervals == 0 ? 0 : floorMoves.front().size();
		if ( topMoves.size() != intervals )
			throw std::invalid_argument( "meq::chooseMomentOrders(): the floor's and the top's moves have "
			                             "different intervals" );
		for ( std::size_t j = 0; j < intervals; ++j )
			if ( floorMoves[ j ].size() != entries || topMoves[ j ].size() != entries )
				throw std::invalid_argument( "meq::chooseMomentOrders(): an interval's moves have another "
				                             "number of entries" );
		auto largest = []( std::vector<double> const &v )
		{
			double out = 0.0;
			for ( double x : v )
				out = std::max( out, std::abs( x ) );
			return out;
		};
		MomentOrderChoice out;
		out.raised.assign( intervals, false );
		auto estimate = [ & ]()
		{
			std::vector<double> sum( entries, 0.0 );
			for ( std::size_t j = 0; j < intervals; ++j )
			{
				std::vector<double> const &m = out.raised[ j ] ? topMoves[ j ] : floorMoves[ j ];
				for ( std::size_t r = 0; r < entries; ++r )
					sum[ r ] += m[ r ];
			}
			return largest( sum );
		};
		out.estimateAtFloor = estimate();
		double now = out.estimateAtFloor;
		while ( now > budget )
		{
			std::size_t best = intervals;
			double gain = 0.0;
			for ( std::size_t j = 0; j < intervals; ++j )
				if ( !out.raised[ j ] && largest( floorMoves[ j ] ) - largest( topMoves[ j ] ) > gain )
				{
					gain = largest( floorMoves[ j ] ) - largest( topMoves[ j ] );
					best = j;
				}
			if ( best == intervals )
				break;
			out.raised[ best ] = true;
			now = estimate();
		}
		if ( now > budget )
		{
			out.raised.assign( intervals, true );
			now = estimate();
		}
		out.estimateSelected = now;
		return out;
	}

	namespace
	{
		/// Legendre's P_m( y ) and P_m'( y ), m = 0 .. degree.
		void legendre( double y, int degree, double *value, double *slope )
		{
			value[ 0 ] = 1.0;
			slope[ 0 ] = 0.0;
			if ( degree == 0 )
				return;
			value[ 1 ] = y;
			slope[ 1 ] = 1.0;
			for ( int m = 1; m < degree; ++m )
			{
				value[ m + 1 ] = ( ( 2.0*m + 1.0 )*y*value[ m ] - m*value[ m - 1 ] )/( m + 1.0 );
				slope[ m + 1 ] = slope[ m - 1 ] + ( 2.0*m + 1.0 )*value[ m ];
			}
		}

		/// Gauss-Legendre's @a n nodes and weights on [ -1, 1 ], by Newton on
		/// P_n from Chebyshev's guesses, to round-off.
		void gaussLegendre( int n, std::vector<double> &nodes, std::vector<double> &weights )
		{
			nodes.assign( static_cast<std::size_t>( n ), 0.0 );
			weights.assign( static_cast<std::size_t>( n ), 0.0 );
			std::vector<double> p( static_cast<std::size_t>( n + 1 ) ), dp( static_cast<std::size_t>( n + 1 ) );
			double const pi = 3.14159265358979323846;
			for ( int i = 0; i < n; ++i )
			{
				double x = std::cos( pi*( i + 0.75 )/( n + 0.5 ) );
				for ( int iteration = 0; iteration < 100; ++iteration )
				{
					legendre( x, n, p.data(), dp.data() );
					double const step = p[ static_cast<std::size_t>( n ) ]/dp[ static_cast<std::size_t>( n ) ];
					x -= step;
					if ( std::abs( step ) < 1.0e-16 )
						break;
				}
				legendre( x, n, p.data(), dp.data() );
				double const d = dp[ static_cast<std::size_t>( n ) ];
				nodes[ static_cast<std::size_t>( i ) ] = x;
				weights[ static_cast<std::size_t>( i ) ] = 2.0/( ( 1.0 - x*x )*d*d );
			}
		}

		/// Ten-point Gauss-Legendre on [ -1, 1 ], for Q.
		constexpr std::array<double, 10> fineNodes{ -0.973906528517171720078, -0.865063366688984510732,
		                                            -0.679409568299024406234, -0.433395394129247190799,
		                                            -0.148874338981631210885, 0.148874338981631210885,
		                                            0.433395394129247190799, 0.679409568299024406234,
		                                            0.865063366688984510732, 0.973906528517171720078 };
		constexpr std::array<double, 10> fineWeights{ 0.066671344308688137594, 0.149451349150580593146,
		                                              0.219086362515982043996, 0.269266719309996355091,
		                                              0.295524224714752870174, 0.295524224714752870174,
		                                              0.269266719309996355091, 0.219086362515982043996,
		                                              0.149451349150580593146, 0.066671344308688137594 };

		/// A band profile of width one: the Hermite cubic through @a band's
		/// values and slopes, re-knotted in Psi = 1 - psi_N.
		std::vector<Knot> knotsInPsi( BandProfile const &band )
		{
			std::size_t const n = band.size();
			std::vector<Knot> knots( n );
			for ( std::size_t i = 0; i < n; ++i )
			{
				std::size_t const from = n - 1 - i;
				knots[ i ] = Knot{ 1.0 - band.x[ from ], band.value[ from ], -band.derivative[ from ] };
			}
			return knots;
		}

		/// Dense LU with partial pivoting, in place, and its solve: for Q.
		void denseSolve( std::vector<double> a, std::size_t n, std::vector<double> &b )
		{
			std::vector<std::size_t> pivot( n );
			for ( std::size_t i = 0; i < n; ++i )
				pivot[ i ] = i;
			for ( std::size_t k = 0; k < n; ++k )
			{
				std::size_t best = k;
				for ( std::size_t i = k + 1; i < n; ++i )
					if ( std::abs( a[ i*n + k ] ) > std::abs( a[ best*n + k ] ) )
						best = i;
				if ( a[ best*n + k ] == 0.0 )
					throw std::runtime_error( "meq::ContentSystem: the band's mass matrix is singular" );
				if ( best != k )
				{
					for ( std::size_t j = 0; j < n; ++j )
						std::swap( a[ k*n + j ], a[ best*n + j ] );
					std::swap( b[ k ], b[ best ] );
				}
				for ( std::size_t i = k + 1; i < n; ++i )
				{
					double const f = a[ i*n + k ]/a[ k*n + k ];
					for ( std::size_t j = k; j < n; ++j )
						a[ i*n + j ] -= f*a[ k*n + j ];
					b[ i ] -= f*b[ k ];
				}
			}
			for ( std::size_t i = n; i-- > 0; )
			{
				for ( std::size_t j = i + 1; j < n; ++j )
					b[ i ] -= a[ i*n + j ]*b[ j ];
				b[ i ] /= a[ i*n + i ];
			}
		}

		/// Q X = B for @a columns' n columns, row-major n x n, in place, by
		/// Gauss-Jordan with partial pivoting: for Q^-1 once.
		void denseSolveColumns( std::vector<double> a, std::size_t n, std::vector<double> &columns )
		{
			for ( std::size_t k = 0; k < n; ++k )
			{
				std::size_t best = k;
				for ( std::size_t i = k + 1; i < n; ++i )
					if ( std::abs( a[ i*n + k ] ) > std::abs( a[ best*n + k ] ) )
						best = i;
				if ( a[ best*n + k ] == 0.0 )
					throw std::runtime_error( "meq::ContentSystem: the fit's Gram matrix is singular" );
				if ( best != k )
					for ( std::size_t j = 0; j < n; ++j )
					{
						std::swap( a[ k*n + j ], a[ best*n + j ] );
						std::swap( columns[ k*n + j ], columns[ best*n + j ] );
					}
				double const pivot = a[ k*n + k ];
				for ( std::size_t j = 0; j < n; ++j )
				{
					a[ k*n + j ] /= pivot;
					columns[ k*n + j ] /= pivot;
				}
				for ( std::size_t i = 0; i < n; ++i )
				{
					double const f = a[ i*n + k ];
					if ( i == k || f == 0.0 )
						continue;
					for ( std::size_t j = 0; j < n; ++j )
					{
						a[ i*n + j ] -= f*a[ k*n + j ];
						columns[ i*n + j ] -= f*columns[ k*n + j ];
					}
				}
			}
		}

		/// The one negative charge's index; throws unless there is exactly one.
		std::size_t electronOf( std::vector<double> const &charges, char const *who )
		{
			std::size_t found = charges.size(), count = 0;
			for ( std::size_t s = 0; s < charges.size(); ++s )
				if ( charges[ s ] < 0.0 )
				{
					found = s;
					++count;
				}
			if ( count != 1 )
				throw std::invalid_argument( std::string( who ) + ": route A's species are ions and one negative "
				                             "species, the electrons, whose density quasineutrality gives; "
				                             + std::to_string( count ) + " species are negative here" );
			return found;
		}
	}

	// ------------------------------------------------------------------
	// ContentBasis
	// ------------------------------------------------------------------

	ContentBasis::ContentBasis( std::vector<double> knots )
		: knotsPsiN( std::move( knots ) )
	{
		BandProfile unit;
		unit.x = knotsPsiN;
		unit.width = 1;
		std::size_t const n = knotsPsiN.size();
		unit.value.assign( n, 1.0 );
		unit.derivative.assign( n, 0.0 );
		unit.check( "meq::ContentBasis" );
		if ( !( std::abs( knotsPsiN.front() ) <= bandEdgeAbscissaTolerance
		        && std::abs( knotsPsiN.back() - 1.0 ) <= bandEdgeAbscissaTolerance ) )
			throw std::invalid_argument( "meq::ContentBasis: the knots span the whole plasma, psi_N from 0 at the "
			                             "inner label to 1 at the outer, and these run from "
			                             + std::to_string( knotsPsiN.front() ) + " to "
			                             + std::to_string( knotsPsiN.back() ) );
		knotsPsiN.front() = 0.0;
		knotsPsiN.back() = 1.0;
		unit.x = knotsPsiN;
		// In Psi = 1 - psi_N the knots reverse and each slope changes sign,
		// so entry 2i ( 2i + 1 ) of knot i in psi_N is the value (slope)
		// entry of knot n - 1 - i in Psi, the slope's with its sign changed.
		knotsInPsiValue = knotsInPsi( unit );
		shapeValue = std::make_shared<BandSplineProfile const>( knotsInPsiValue );
		entryMap.assign( 2*n, {} );
		for ( std::size_t i = 0; i < n; ++i )
		{
			std::size_t const from = n - 1 - i;
			entryMap[ 2*i ].emplace_back( 2*from, 1.0 );
			entryMap[ 2*i + 1 ].emplace_back( 2*from + 1, -1.0 );
		}
	}

	std::vector<double> ContentBasis::knotsPsi() const
	{
		std::vector<double> out( knotsPsiN.rbegin(), knotsPsiN.rend() );
		for ( double &knot : out )
			knot = 1.0 - knot;
		// The ends exactly: knotsPsiN's are 0 and 1.
		out.front() = 0.0;
		out.back() = 1.0;
		return out;
	}

	/*
	 * THE HERMITE CUBIC ON ONE INTERVAL, in Psi: on [ y_s, y_s+1 ], width d,
	 * t = ( Psi - y_s )/d, Psi-knot j's value function is h00 ( h01 at the
	 * right end) and its Psi-slope function d h10 ( d h11 ), the standard
	 * cubic Hermite functions, read at any t. Psi-knot j is psi_N's knot
	 * n - 1 - j: its value function is basis entry 2( n - 1 - j ), and its
	 * psi_N-slope function, basis entry 2( n - 1 - j ) + 1, is minus its
	 * Psi-slope function (the constructor's entry map). ContentSourceTests
	 * holds this to basisAt() on every interval.
	 */
	void ContentBasis::pieceAt( double psiNormalised, int piece, std::vector<std::size_t> &index,
	                            std::vector<double> &value, std::vector<double> &slope ) const
	{
		index.clear();
		value.clear();
		slope.clear();
		std::size_t const n = knotsPsiN.size();
		if ( piece < 0 || static_cast<std::size_t>( piece ) + 1 >= n )
			return;
		std::size_t const j = static_cast<std::size_t>( piece );
		// Psi-knot j is psi_N-knot n - 1 - j.
		double const low = 1.0 - knotsPsiN[ n - 1 - j ], high = 1.0 - knotsPsiN[ n - 2 - j ];
		double const d = high - low;
		double const t = ( psiNormalised - low )/d;
		double const t2 = t*t, t3 = t2*t;
		std::size_t const left = 2*( n - 1 - j ), right = 2*( n - 2 - j );
		index.assign( { left, left + 1, right, right + 1 } );
		value.assign( { 2.0*t3 - 3.0*t2 + 1.0, -d*( t3 - 2.0*t2 + t ), -2.0*t3 + 3.0*t2, -d*( t3 - t2 ) } );
		slope.assign( { ( 6.0*t2 - 6.0*t )/d, -( 3.0*t2 - 4.0*t + 1.0 ), ( -6.0*t2 + 6.0*t )/d, -( 3.0*t2 - 2.0*t ) } );
	}

	void ContentBasis::jumpAt( double psiNormalised, int knot, std::vector<std::size_t> &index,
	                           std::vector<double> &value, std::vector<double> &slope ) const
	{
		pieceAt( psiNormalised, knot, index, value, slope );
		thread_local std::vector<std::size_t> belowIndex;
		thread_local std::vector<double> belowValue, belowSlope;
		pieceAt( psiNormalised, knot - 1, belowIndex, belowValue, belowSlope );
		for ( std::size_t b = 0; b < belowIndex.size(); ++b )
		{
			auto const at = std::find( index.begin(), index.end(), belowIndex[ b ] );
			if ( at == index.end() )
			{
				index.push_back( belowIndex[ b ] );
				value.push_back( -belowValue[ b ] );
				slope.push_back( -belowSlope[ b ] );
			}
			else
			{
				std::size_t const a = static_cast<std::size_t>( at - index.begin() );
				value[ a ] -= belowValue[ b ];
				slope[ a ] -= belowSlope[ b ];
			}
		}
	}

	void ContentBasis::basisAt( double psiNormalised, std::vector<std::size_t> &index, std::vector<double> &value,
	                            std::vector<double> &slope, std::vector<double> *curvature ) const
	{
		index.clear();
		value.clear();
		slope.clear();
		if ( curvature != nullptr )
			curvature->clear();
		auto positionOf = [ & ]( std::size_t entry )
		{
			auto const at = std::find( index.begin(), index.end(), entry );
			std::size_t const position = static_cast<std::size_t>( at - index.begin() );
			if ( at == index.end() )
			{
				index.push_back( entry );
				value.push_back( 0.0 );
				slope.push_back( 0.0 );
				if ( curvature != nullptr )
					curvature->push_back( 0.0 );
			}
			return position;
		};
		TableWeights weights;
		shapeValue->tableWeights( psiNormalised, *shapeValue, 1.0, 1.0, weights );
		for ( std::size_t w = 0; w < weights.size(); ++w )
			for ( auto const &term : entryMap[ weights[ w ].entry ] )
			{
				std::size_t const position = positionOf( term.first );
				value[ position ] += weights[ w ].value*term.second;
				slope[ position ] += weights[ w ].slope*term.second;
			}
		if ( curvature == nullptr )
			return;
		// The third level: each weight's value + slope is d( l'' )/d( entry ),
		// l'' the curvature dF/dpsi reads as a level -- the continuous one
		// under a meq::ContinuousCurvature (curvatureLevelWeights()).
		weights.clear();
		curvatureLevelWeights( *shapeValue, psiNormalised, *shapeValue, 1.0, weights );
		for ( std::size_t w = 0; w < weights.size(); ++w )
			for ( auto const &term : entryMap[ weights[ w ].entry ] )
			{
				std::size_t const position = positionOf( term.first );
				( *curvature )[ position ] += ( weights[ w ].value + weights[ w ].slope )*term.second;
			}
	}

	void ContentBasis::basisThrough( Profile const &readAs, SplineProfile const &table, double psiNormalised,
	                                 std::vector<std::size_t> &index, std::vector<double> &value,
	                                 std::vector<double> &slope, std::vector<double> *curvature ) const
	{
		if ( table.knots().size() != knotsInPsiValue.size() )
			throw std::invalid_argument( "meq::ContentBasis::basisThrough: the table is not one of this basis's "
			                             "profiles" );
		index.clear();
		value.clear();
		slope.clear();
		if ( curvature != nullptr )
			curvature->clear();
		auto positionOf = [ & ]( std::size_t entry )
		{
			auto const at = std::find( index.begin(), index.end(), entry );
			std::size_t const position = static_cast<std::size_t>( at - index.begin() );
			if ( at == index.end() )
			{
				index.push_back( entry );
				value.push_back( 0.0 );
				slope.push_back( 0.0 );
				if ( curvature != nullptr )
					curvature->push_back( 0.0 );
			}
			return position;
		};
		// Each level by itself: a weight's value + slope is the level's
		// derivative in the entry (Profile::tableWeights()), and a wrapper
		// that is not linear in its table -- the extension -- puts both its
		// data's shares into one level only when asked for that level alone.
		auto level = [ & ]( TableWeights const &weights, std::vector<double> &into )
		{
			for ( std::size_t w = 0; w < weights.size(); ++w )
				for ( auto const &term : entryMap[ weights[ w ].entry ] )
				{
					std::size_t const position = positionOf( term.first );
					into[ position ] += ( weights[ w ].value + weights[ w ].slope )*term.second;
				}
		};
		TableWeights weights;
		readAs.tableWeights( psiNormalised, table, 1.0, 0.0, weights );
		level( weights, value );
		weights.clear();
		readAs.tableWeights( psiNormalised, table, 0.0, 1.0, weights );
		level( weights, slope );
		if ( curvature == nullptr )
			return;
		weights.clear();
		curvatureLevelWeights( readAs, psiNormalised, table, 1.0, weights );
		level( weights, *curvature );
	}

	std::shared_ptr<SplineProfile const> ContentBasis::profile( std::vector<double> const &entries ) const
	{
		if ( entries.size() != size() )
			throw std::invalid_argument( "meq::ContentBasis::profile: one entry is needed per basis function" );
		std::vector<Knot> knots = knotsInPsiValue;
		for ( std::size_t i = 0; i < knots.size(); ++i )
		{
			double v = 0.0, d = 0.0;
			for ( auto const &term : entryMap[ 2*i ] )
				v += term.second*entries[ term.first ];
			for ( auto const &term : entryMap[ 2*i + 1 ] )
				d += term.second*entries[ term.first ];
			knots[ i ].value = v;
			knots[ i ].derivative = d;
		}
		return std::make_shared<BandSplineProfile const>( std::move( knots ) );
	}

	BandMinimum ContentBasis::minimum( std::vector<double> const &entries ) const
	{
		if ( entries.size() != size() )
			throw std::invalid_argument( "meq::ContentBasis::minimum: one entry is needed per basis function" );
		BandProfile band;
		band.x = knotsPsiN;
		band.width = 1;
		for ( std::size_t i = 0; i < knotsPsiN.size(); ++i )
		{
			band.value.push_back( entries[ 2*i ] );
			band.derivative.push_back( entries[ 2*i + 1 ] );
		}
		return bandProfileMinimum( band );
	}

	BandProfile ContentBasis::momentsOf( BandProfile const &profile ) const
	{
		if ( profile.x != knotsPsiN || profile.width != 1 )
			throw std::invalid_argument( "meq::ContentBasis::momentsOf: a profile on the basis's own knots, width one" );
		profile.check( "meq::ContentBasis::momentsOf" );
		SplineProfile const f( knotsInPsi( profile ) );
		// l_j f is a polynomial of degree six on each interval: four Gauss
		// points are exact.
		std::vector<double> nodes, weights;
		gaussLegendre( 4, nodes, weights );
		std::vector<double> out( size(), 0.0 );
		std::vector<std::size_t> index;
		std::vector<double> value, slope;
		for ( auto const &interval : bandIntervals() )
		{
			double const half = 0.5*( interval.second - interval.first );
			double const middle = 0.5*( interval.second + interval.first );
			for ( std::size_t g = 0; g < nodes.size(); ++g )
			{
				double const at = middle + half*nodes[ g ];
				double const w = half*weights[ g ]*f( at );
				basisAt( at, index, value, slope );
				for ( std::size_t j = 0; j < index.size(); ++j )
					out[ index[ j ] ] += w*value[ j ];
			}
		}
		BandProfile moments;
		moments.x = knotsPsiN;
		for ( std::size_t i = 0; i < knotsPsiN.size(); ++i )
		{
			moments.value.push_back( out[ 2*i ] );
			moments.derivative.push_back( out[ 2*i + 1 ] );
		}
		return moments;
	}

	BandProfile ContentBasis::contentOf( BandProfile const &moments ) const
	{
		if ( moments.x != knotsPsiN || moments.width != 1 )
			throw std::invalid_argument( "meq::ContentBasis::contentOf: moments on the basis's own knots, width one" );
		moments.check( "meq::ContentBasis::contentOf" );
		// THE BAND'S MASS MATRIX, int_band l_j l_k dPsi: degree six on each
		// interval, so four Gauss points are exact, as in momentsOf().
		std::size_t const n = size();
		std::vector<double> mass( n*n, 0.0 );
		std::vector<double> nodes, weights;
		gaussLegendre( 4, nodes, weights );
		std::vector<std::size_t> index;
		std::vector<double> value, slope;
		for ( auto const &interval : bandIntervals() )
		{
			double const half = 0.5*( interval.second - interval.first );
			double const middle = 0.5*( interval.second + interval.first );
			for ( std::size_t g = 0; g < nodes.size(); ++g )
			{
				double const at = middle + half*nodes[ g ];
				basisAt( at, index, value, slope );
				for ( std::size_t a = 0; a < index.size(); ++a )
					for ( std::size_t b = 0; b < index.size(); ++b )
						mass[ index[ a ]*n + index[ b ] ] += half*weights[ g ]*value[ a ]*value[ b ];
			}
		}
		std::vector<double> c( n );
		for ( std::size_t i = 0; i < knotsPsiN.size(); ++i )
		{
			c[ 2*i ] = moments.value[ i ];
			c[ 2*i + 1 ] = moments.derivative[ i ];
		}
		denseSolve( std::move( mass ), n, c );
		BandProfile out;
		out.x = knotsPsiN;
		for ( std::size_t i = 0; i < knotsPsiN.size(); ++i )
		{
			out.value.push_back( c[ 2*i ] );
			out.derivative.push_back( c[ 2*i + 1 ] );
		}
		return out;
	}

	std::vector<std::pair<double, double>> ContentBasis::bandIntervals() const
	{
		std::vector<std::pair<double, double>> out;
		for ( std::size_t i = knotsPsiN.size() - 1; i-- > 0; )
			out.emplace_back( 1.0 - knotsPsiN[ i + 1 ], 1.0 - knotsPsiN[ i ] );
		return out;
	}

	// ------------------------------------------------------------------
	// ContentSystem
	// ------------------------------------------------------------------

	namespace
	{
		/// The band's knots with each interval split into @a parts equal parts.
		std::vector<double> refinedKnots( std::vector<double> const &knots, int parts )
		{
			if ( parts < 1 )
				throw std::invalid_argument( "meq::ContentSystem: the fit's refinement is one part a knot interval "
				                             "or more, and is " + std::to_string( parts ) );
			std::vector<double> out{ knots.front() };
			for ( std::size_t i = 0; i + 1 < knots.size(); ++i )
			{
				for ( int p = 1; p < parts; ++p )
					out.push_back( knots[ i ] + ( knots[ i + 1 ] - knots[ i ] )*double( p )/double( parts ) );
				out.push_back( knots[ i + 1 ] );
			}
			return out;
		}

		/// q = Psi^2 ( 1 - Psi )^2 and its Psi-derivative.
		void labelWeight( double x, double &q, double &dq )
		{
			q = x*x*( 1.0 - x )*( 1.0 - x );
			dq = 2.0*x*( 1.0 - x )*( 1.0 - 2.0*x );
		}
	}

	ContentSystem::ContentSystem( ContentBasis basis, std::vector<double> masses, std::vector<double> charges,
	                              int fitRefinement )
		: basisValue( std::move( basis ) ), massValues( std::move( masses ) ), chargeValues( std::move( charges ) ),
		  fitBasisValue( refinedKnots( basisValue.knots(), fitRefinement ) )
	{
		if ( massValues.size() != chargeValues.size() || massValues.size() < 2 || massValues.size() > maxSpecies )
			throw std::invalid_argument( "meq::ContentSystem: one mass and one charge a species, two to "
			                             "meq::maxSpecies of them" );
		electronIndex = electronOf( chargeValues, "meq::ContentSystem" );
		for ( std::size_t s = 0; s < massValues.size(); ++s )
			if ( s != electronIndex )
				ionIndices.push_back( s );
		rhs.assign( size(), 0.0 );
		// The inner label's not-a-knot tie (innerSlopeTie()): s_0 less its
		// value from v_0, v_1, s_1, v_2, s_2.
		std::vector<double> const &x = basisValue.knots();
		if ( x.size() >= 3 )
		{
			double const h0 = x[ 1 ] - x[ 0 ], h1 = x[ 2 ] - x[ 1 ], r = h0/h1;
			tieWeights = { 3.0/h0, 1.0, -3.0/h0 + 3.0*r/h1, 2.0*r + 2.0, -3.0*r/h1, r };
		}

		// Q_mn = int_0^1 q f_m f_n dPsi, of degree 10 on each of the fit's
		// intervals: ten Gauss points are exact. Banded, and inverted once
		// by Gauss-Jordan (a few hundred functions at most).
		std::size_t const count = momentCount();
		std::vector<double> q( count*count, 0.0 );
		std::vector<std::size_t> index;
		std::vector<double> value, slope;
		std::vector<std::pair<double, double>> const intervals = fitBasisValue.bandIntervals();
		for ( auto const &interval : intervals )
		{
			double const half = 0.5*( interval.second - interval.first );
			double const middle = 0.5*( interval.second + interval.first );
			for ( std::size_t g = 0; g < fineNodes.size(); ++g )
			{
				double const x = middle + half*fineNodes[ g ];
				double weight, unused;
				labelWeight( x, weight, unused );
				weight *= half*fineWeights[ g ];
				fitBasisValue.basisAt( x, index, value, slope );
				for ( std::size_t a = 0; a < index.size(); ++a )
					for ( std::size_t b = 0; b < index.size(); ++b )
						q[ index[ a ]*count + index[ b ] ] += weight*value[ a ]*value[ b ];
			}
		}
		std::vector<double> qInverse( count*count, 0.0 );   // ( Q^-1 )_nm at n*count + m, Q symmetric
		for ( std::size_t m = 0; m < count; ++m )
			qInverse[ m*count + m ] = 1.0;
		denseSolveColumns( std::move( q ), count, qInverse );

		// THE BAND'S RULE, on each of the fit's intervals, which nest in the
		// basis's: l_j omega N_t f_n is of degree 12 there, so seven Gauss
		// points are exact for it.
		std::vector<double> nodes, weights;
		gaussLegendre( ( 9 + contentFitDegree )/2 + 1, nodes, weights );
		std::vector<std::size_t> fitIndex;
		std::vector<double> fitValue;
		for ( auto const &interval : intervals )
		{
			double const half = 0.5*( interval.second - interval.first );
			double const middle = 0.5*( interval.second + interval.first );
			for ( std::size_t g = 0; g < nodes.size(); ++g )
			{
				BandPoint point;
				point.psi = middle + half*nodes[ g ];
				point.weight = half*weights[ g ];
				basisValue.basisAt( point.psi, point.index, point.value, slope );
				fitBasisValue.basisAt( point.psi, fitIndex, fitValue, slope );
				point.fit.assign( count, 0.0 );
				for ( std::size_t a = 0; a < fitIndex.size(); ++a )
					for ( std::size_t m = 0; m < count; ++m )
						point.fit[ m ] += qInverse[ fitIndex[ a ]*count + m ]*fitValue[ a ];
				points.push_back( std::move( point ) );
			}
		}
	}

	void ContentSystem::momentWeightsAt( double psiNormalised, double *value, double *slope ) const
	{
		std::size_t const count = momentCount();
		std::fill( value, value + count, 0.0 );
		std::fill( slope, slope + count, 0.0 );
		thread_local std::vector<std::size_t> index;
		thread_local std::vector<double> f, df;
		momentWeightsAt( psiNormalised, index, f, df );
		for ( std::size_t a = 0; a < index.size(); ++a )
		{
			value[ index[ a ] ] = f[ a ];
			slope[ index[ a ] ] = df[ a ];
		}
	}

	void ContentSystem::momentWeightsAt( double psiNormalised, std::vector<std::size_t> &index,
	                                     std::vector<double> &value, std::vector<double> &slope ) const
	{
		double q, dq;
		labelWeight( psiNormalised, q, dq );
		fitBasisValue.basisAt( psiNormalised, index, value, slope );
		for ( std::size_t a = 0; a < index.size(); ++a )
		{
			double const f = value[ a ], df = slope[ a ];
			value[ a ] = q*f;
			slope[ a ] = dq*f + q*df;
		}
	}

	void ContentSystem::momentWeightsAt( double psiNormalised, Piece piece, std::vector<std::size_t> &index,
	                                     std::vector<double> &value, std::vector<double> &slope ) const
	{
		if ( piece.jump < 0 && piece.extended < 0 )
		{
			momentWeightsAt( psiNormalised, index, value, slope );
			return;
		}
		double q, dq;
		labelWeight( psiNormalised, q, dq );
		if ( piece.jump >= 0 )
			fitBasisValue.jumpAt( psiNormalised, piece.jump, index, value, slope );
		else
			fitBasisValue.pieceAt( psiNormalised, piece.extended, index, value, slope );
		double const sign = piece.negate ? -1.0 : 1.0;
		for ( std::size_t a = 0; a < index.size(); ++a )
		{
			double const f = value[ a ], df = slope[ a ];
			value[ a ] = sign*q*f;
			slope[ a ] = sign*( dq*f + q*df );
		}
	}

	void ContentSystem::momentWeightsAt( double psiNormalised, Piece piece, double *value, double *slope ) const
	{
		std::size_t const count = momentCount();
		std::fill( value, value + count, 0.0 );
		std::fill( slope, slope + count, 0.0 );
		thread_local std::vector<std::size_t> index;
		thread_local std::vector<double> f, df;
		momentWeightsAt( psiNormalised, piece, index, f, df );
		for ( std::size_t a = 0; a < index.size(); ++a )
		{
			value[ index[ a ] ] += f[ a ];
			slope[ index[ a ] ] += df[ a ];
		}
	}

	void ContentSystem::setMoments( std::vector<std::vector<double>> contents, std::vector<double> angularMomentum,
	                                std::vector<std::string> const &names )
	{
		if ( contents.size() != ionIndices.size() )
			throw std::invalid_argument( "meq::ContentSystem::setMoments: one content a ion species, "
			                             + std::to_string( ionIndices.size() ) + " here" );
		std::size_t const k = blockSize();
		std::vector<double> out( size(), 0.0 );
		auto take = [ & ]( std::vector<double> const &from, std::size_t block, char const *what )
		{
			if ( from.size() != k )
				throw std::invalid_argument( std::string( "meq::ContentSystem::setMoments: " ) + what + "'s moments are "
				                             + std::to_string( from.size() ) + ", and the basis has "
				                             + std::to_string( k ) + " functions" );
			for ( std::size_t j = 0; j < k; ++j )
			{
				if ( !std::isfinite( from[ j ] ) )
					throw std::invalid_argument( std::string( "meq::ContentSystem::setMoments: a non-finite " ) + what
					                             + " moment" );
				out[ block*k + j ] = from[ j ];
			}
		};
		for ( std::size_t b = 0; b < contents.size(); ++b )
			take( contents[ b ], b, "content" );
		take( angularMomentum, omegaBlock(), "angular momentum" );
		// EACH ION'S CONTENT POSITIVE AT EVERY KNOT: the content the moments
		// state, exactly MaNTA's where MaNTA's lies in the basis's space.
		std::vector<double> const &knots = basisValue.knots();
		for ( std::size_t b = 0; b < contents.size(); ++b )
		{
			BandProfile moments;
			moments.x = knots;
			for ( std::size_t i = 0; i < knots.size(); ++i )
			{
				moments.value.push_back( contents[ b ][ 2*i ] );
				moments.derivative.push_back( contents[ b ][ 2*i + 1 ] );
			}
			BandProfile const content = basisValue.contentOf( moments );
			for ( std::size_t i = 0; i < knots.size(); ++i )
				if ( !( content.value[ i ] > 0.0 ) )
				{
					std::string const who = b < names.size() ? "\"" + names[ b ] + "\""
					                                          : "ion " + std::to_string( ionIndices[ b ] );
					char at[ 128 ];
					std::snprintf( at, sizeof at, "psi_N = %.6g (%.6e per unit psi_N there)", knots[ i ],
					               content.value[ i ] );
					throw std::invalid_argument( "meq::ContentSystem::setMoments: the moments of " + who + "'s "
					                             "content state a content that is not positive at " + std::string( at )
					                             + ": no density reaches it" );
				}
		}
		rhs = std::move( out );
		for ( std::size_t i = 0; i < rhs.size(); ++i )
			if ( tiedRow( i ) )
				rhs[ i ] = 0.0;
		if ( probeLRows() ) // PROBE
		{
			probeL = probeHermite( angularMomentum );
			probeScale = 0.0;
		}
	}

	bool ContentSystem::probeLRows() // PROBE
	{
		static bool const on = std::getenv( "MEQ_PROBE_L_ROWS" ) != nullptr;
		return on;
	}

	std::vector<double> ContentSystem::probeHermite( std::vector<double> const &moments ) const // PROBE
	{
		// The band rule's own mass matrix, so int l_j L_h over the rule is
		// the moment exactly; partial-pivoting elimination, k small.
		std::size_t const k = blockSize();
		std::vector<double> m( k*k, 0.0 ), x = moments;
		for ( BandPoint const &point : points )
			for ( std::size_t r = 0; r < point.index.size(); ++r )
				for ( std::size_t c = 0; c < point.index.size(); ++c )
					m[ point.index[ r ]*k + point.index[ c ] ] += point.weight*point.value[ r ]*point.value[ c ];
		for ( std::size_t c = 0; c < k; ++c )
		{
			std::size_t pivot = c;
			for ( std::size_t r = c + 1; r < k; ++r )
				if ( std::abs( m[ r*k + c ] ) > std::abs( m[ pivot*k + c ] ) )
					pivot = r;
			if ( m[ pivot*k + c ] == 0.0 )
				throw std::runtime_error( "meq::ContentSystem: PROBE the band's mass matrix is singular" );
			if ( pivot != c )
			{
				for ( std::size_t j = 0; j < k; ++j )
					std::swap( m[ c*k + j ], m[ pivot*k + j ] );
				std::swap( x[ c ], x[ pivot ] );
			}
			for ( std::size_t r = c + 1; r < k; ++r )
			{
				double const f = m[ r*k + c ]/m[ c*k + c ];
				if ( f == 0.0 )
					continue;
				for ( std::size_t j = c; j < k; ++j )
					m[ r*k + j ] -= f*m[ c*k + j ];
				x[ r ] -= f*x[ c ];
			}
		}
		for ( std::size_t c = k; c-- > 0; )
		{
			for ( std::size_t j = c + 1; j < k; ++j )
				x[ c ] -= m[ c*k + j ]*x[ j ];
			x[ c ] /= m[ c*k + c ];
		}
		return x;
	}

	std::vector<double> ContentSystem::angularMomentumRows( std::vector<double> const &dL ) const // PROBE
	{
		std::vector<double> out( dL.size(), 0.0 );
		if ( !probeLRows() )
		{
			for ( std::size_t j = 0; j < dL.size(); ++j )
				out[ j ] = -dL[ j ];
			return out;
		}
		if ( probeLambda.size() != points.size() )
			throw std::logic_error( "meq::ContentSystem::angularMomentumRows: PROBE no evaluation yet" );
		std::vector<double> const h = probeHermite( dL );
		for ( std::size_t p = 0; p < points.size(); ++p )
		{
			BandPoint const &point = points[ p ];
			if ( !( probeLambda[ p ] > 0.0 ) )
				continue;
			double lh = 0.0;
			for ( std::size_t i = 0; i < point.index.size(); ++i )
				lh += point.value[ i ]*h[ point.index[ i ] ];
			for ( std::size_t r = 0; r < point.index.size(); ++r )
				out[ point.index[ r ] ] -= probeScale*point.weight*point.value[ r ]*lh/probeLambda[ p ];
		}
		return out;
	}

	std::shared_ptr<SplineProfile const> ContentSystem::prefactor( std::size_t block,
	                                                               std::vector<double> const &unknowns ) const
	{
		std::size_t const k = blockSize();
		if ( block >= ionIndices.size() || unknowns.size() != size() )
			throw std::invalid_argument( "meq::ContentSystem::prefactor: no such ion, or not size() unknowns" );
		return basisValue.profile( std::vector<double>( unknowns.begin() + static_cast<long>( block*k ),
		                                                unknowns.begin() + static_cast<long>( ( block + 1 )*k ) ) );
	}

	std::shared_ptr<SplineProfile const> ContentSystem::rotation( std::vector<double> const &unknowns ) const
	{
		std::size_t const k = blockSize();
		if ( unknowns.size() != size() )
			throw std::invalid_argument( "meq::ContentSystem::rotation: not size() unknowns" );
		return basisValue.profile( std::vector<double>( unknowns.begin() + static_cast<long>( omegaBlock()*k ),
		                                                unknowns.end() ) );
	}

	void ContentSystem::requirePositiveDensities( std::vector<double> const &unknowns,
	                                              std::vector<std::string> const &names ) const
	{
		std::size_t const k = blockSize();
		if ( unknowns.size() != size() )
			throw std::invalid_argument( "meq::ContentSystem::requirePositiveDensities: not size() unknowns" );
		// Every ion's; the electrons' N_e = -( 1/Z_e ) Sum_i Z_i N_i is then
		// positive too, every ion's charge being positive and theirs negative.
		for ( std::size_t b = 0; b < ionIndices.size(); ++b )
		{
			BandMinimum const low = basisValue.minimum(
				std::vector<double>( unknowns.begin() + static_cast<long>( b*k ),
				                     unknowns.begin() + static_cast<long>( ( b + 1 )*k ) ) );
			if ( !( low.value > 0.0 ) )
			{
				std::size_t const s = ionIndices[ b ];
				std::string const who = s < names.size() ? names[ s ] : "species " + std::to_string( s );
				throw NonPositiveDensityError( "meq::ContentSystem: " + who + "'s midplane density N reaches "
				                               + std::to_string( low.value ) + " m^-3 at psi_N = "
				                               + std::to_string( low.at ) + " on the band: a density is never "
				                               "negative or zero there (MIRROR-BAND-PLAN.md MB-0)" );
			}
		}
	}

	void ContentSystem::evaluate( std::vector<double> const &momentValues, std::vector<double> const &unknowns,
	                              Evaluation &out, bool derivatives ) const
	{
		std::size_t const k = blockSize(), total = size(), count = momentCount(), species = speciesCount();
		std::size_t const width = moments();
		if ( momentValues.size() != width || unknowns.size() != total )
			throw std::invalid_argument( "meq::ContentSystem::evaluate: moments() moments and size() unknowns" );
		out.residual.assign( total, 0.0 );
		out.electronMoments.assign( k, 0.0 );
		out.dUnknowns.assign( derivatives ? total*total : 0, 0.0 );
		out.dMoments.assign( derivatives ? total*width : 0, 0.0 );
		out.dElectronUnknowns.assign( derivatives ? k*total : 0, 0.0 );
		out.dElectronMoments.assign( derivatives ? k*width : 0, 0.0 );
		double const ze = chargeValues[ electronIndex ];
		std::size_t const ions = ionIndices.size();
		std::size_t const omegaRow = omegaBlock()*k;
		std::array<double, maxSpecies> weight{}, inertia{}, prefactorAt{};
		bool const probe = probeLRows(); // PROBE
		if ( probe )
			probeLambda.assign( points.size(), 0.0 );
		for ( std::size_t pass = probe && probeScale == 0.0 ? 0 : 1; pass < 2; ++pass ) // PROBE: pass 0 sets S
		for ( BandPoint const &point : points )
		{
			// The fits W_t, V_t at the point, N_t and omega there.
			for ( std::size_t t = 0; t < species; ++t )
			{
				double w = 0.0, v = 0.0;
				for ( std::size_t m = 0; m < count; ++m )
				{
					w += point.fit[ m ]*momentValues[ ( 2*t )*count + m ];
					v += point.fit[ m ]*momentValues[ ( 2*t + 1 )*count + m ];
				}
				weight[ t ] = w;
				inertia[ t ] = v;
				prefactorAt[ t ] = 0.0;
			}
			double omega = 0.0;
			for ( std::size_t i = 0; i < point.index.size(); ++i )
			{
				std::size_t const e = point.index[ i ];
				for ( std::size_t b = 0; b < ions; ++b )
					prefactorAt[ ionIndices[ b ] ] += point.value[ i ]*unknowns[ b*k + e ];
				omega += point.value[ i ]*unknowns[ omegaRow + e ];
			}
			for ( std::size_t b = 0; b < ions; ++b )
				prefactorAt[ electronIndex ] -= chargeValues[ ionIndices[ b ] ]*prefactorAt[ ionIndices[ b ] ]/ze;
			double lambda = 0.0;
			for ( std::size_t t = 0; t < species; ++t )
				lambda += massValues[ t ]*prefactorAt[ t ]*inertia[ t ];
			// PROBE (MEQ_PROBE_L_ROWS): omega's row is S ( omega - L_h/lambda ).
			double lh = 0.0, lOverLambda2 = 0.0;
			if ( probe )
			{
				if ( pass == 0 )
				{
					probeScale = std::max( probeScale, lambda );
					continue;
				}
				probeLambda[ static_cast<std::size_t>( &point - points.data() ) ] = lambda;
				for ( std::size_t i = 0; i < point.index.size(); ++i )
					lh += point.value[ i ]*probeL[ point.index[ i ] ];
				lOverLambda2 = lambda > 0.0 ? lh/( lambda*lambda ) : 0.0;
			}

			for ( std::size_t r = 0; r < point.index.size(); ++r )
			{
				std::size_t const j = point.index[ r ];
				double const lw = point.weight*point.value[ r ];
				for ( std::size_t b = 0; b < ions; ++b )
				{
					std::size_t const s = ionIndices[ b ];
					out.residual[ b*k + j ] += lw*prefactorAt[ s ]*weight[ s ];
				}
				if ( probe ) // PROBE
					out.residual[ omegaRow + j ] += lw*probeScale*( omega - ( lambda > 0.0 ? lh/lambda : 0.0 ) );
				else
					out.residual[ omegaRow + j ] += lw*omega*lambda;
				out.electronMoments[ j ] += lw*prefactorAt[ electronIndex ]*weight[ electronIndex ];
				if ( !derivatives )
					continue;
				for ( std::size_t c = 0; c < point.index.size(); ++c )
				{
					std::size_t const kk = point.index[ c ];
					double const lwl = lw*point.value[ c ];
					for ( std::size_t b = 0; b < ions; ++b )
					{
						std::size_t const s = ionIndices[ b ];
						out.dUnknowns[ ( b*k + j )*total + b*k + kk ] += lwl*weight[ s ];
						// omega's row in N_s: m_s V_s, and the electrons'
						// share through N_e = -Sum Z_i N_i/Z_e.
						double const share = massValues[ s ]*inertia[ s ]
						                     - massValues[ electronIndex ]*inertia[ electronIndex ]*chargeValues[ s ]/ze;
						out.dUnknowns[ ( omegaRow + j )*total + b*k + kk ] +=
							probe ? lwl*probeScale*lOverLambda2*share : lwl*omega*share; // PROBE
						out.dElectronUnknowns[ j*total + b*k + kk ] -= lwl*weight[ electronIndex ]*chargeValues[ s ]/ze;
					}
					out.dUnknowns[ ( omegaRow + j )*total + omegaRow + kk ] += probe ? lwl*probeScale : lwl*lambda; // PROBE
				}
				for ( std::size_t m = 0; m < count; ++m )
				{
					double const a = lw*point.fit[ m ];
					for ( std::size_t b = 0; b < ions; ++b )
					{
						std::size_t const s = ionIndices[ b ];
						out.dMoments[ ( b*k + j )*width + ( 2*s )*count + m ] += a*prefactorAt[ s ];
					}
					for ( std::size_t t = 0; t < species; ++t )
						out.dMoments[ ( omegaRow + j )*width + ( 2*t + 1 )*count + m ] +=
							probe ? probeScale*lOverLambda2*massValues[ t ]*prefactorAt[ t ]*a // PROBE
							      : a*omega*massValues[ t ]*prefactorAt[ t ];
					out.dElectronMoments[ j*width + ( 2*electronIndex )*count + m ] += a*prefactorAt[ electronIndex ];
				}
			}
		}
		out.moments = out.residual;
		for ( std::size_t i = 0; i < ( probe ? omegaRow : total ); ++i ) // PROBE: omega's rows carry L_h
			out.residual[ i ] -= rhs[ i ];

		// The tie rows replace l_1's moment in every block (innerSlopeTie()).
		if ( tieWeights.empty() )
			return;
		for ( std::size_t b = 0; b < blocks(); ++b )
		{
			std::size_t const row = b*k + 1;
			double tie = 0.0;
			for ( std::size_t e = 0; e < tieWeights.size(); ++e )
				tie += tieWeights[ e ]*unknowns[ b*k + e ];
			out.residual[ row ] = tie;
			if ( !derivatives )
				continue;
			std::fill_n( out.dUnknowns.begin() + static_cast<std::ptrdiff_t>( row*total ), total, 0.0 );
			for ( std::size_t e = 0; e < tieWeights.size(); ++e )
				out.dUnknowns[ row*total + b*k + e ] = tieWeights[ e ];
			std::fill_n( out.dMoments.begin() + static_cast<std::ptrdiff_t>( row*width ), width, 0.0 );
		}
	}

	void ContentSystem::tie( std::vector<double> &unknowns ) const
	{
		if ( unknowns.size() != size() )
			throw std::invalid_argument( "meq::ContentSystem::tie: size() unknowns" );
		if ( tieWeights.empty() )
			return;
		std::size_t const k = blockSize();
		for ( std::size_t b = 0; b < blocks(); ++b )
		{
			double rest = 0.0;
			for ( std::size_t e = 0; e < tieWeights.size(); ++e )
				if ( e != 1 )
					rest += tieWeights[ e ]*unknowns[ b*k + e ];
			unknowns[ b*k + 1 ] = -rest;
		}
	}

	double ContentSystem::tieScale( std::size_t block, std::vector<double> const &unknowns ) const
	{
		std::size_t const k = blockSize();
		double largest = 0.0;
		for ( std::size_t i = 0; i < k; i += 2 )
			largest = std::max( largest, std::abs( unknowns[ block*k + i ] ) );
		std::vector<double> const &x = basisValue.knots();
		return largest > 0.0 ? largest/( x[ 1 ] - x[ 0 ] ) : 1.0;
	}

	// ------------------------------------------------------------------
	// ContentSource
	// ------------------------------------------------------------------

	namespace
	{
		std::vector<Species> placeholderSpecies( std::vector<ContentSpecies> const &species, std::size_t electron )
		{
			// Unit ion densities, the electrons' neutralising them, until the
			// solver installs its unknowns.
			std::vector<Species> out;
			for ( ContentSpecies const &s : species )
				out.push_back( { s.mass, s.charge, s.temperature, std::make_shared<ConstantProfile const>( 1.0 ) } );
			out[ electron ].density = nullptr;
			out[ electron ].density = neutralisingDensity( out, electron );
			return out;
		}

		std::vector<double> chargesOf( std::vector<ContentSpecies> const &species )
		{
			std::vector<double> out;
			for ( ContentSpecies const &s : species )
				out.push_back( s.charge );
			return out;
		}
	}

	ContentSource::ContentSource( std::vector<ContentSpecies> species, double psiAxis, double mu0,
	                              RotatingSource::Closure closure )
		: NormalisedRotatingSource( placeholderSpecies( species, electronOf( chargesOf( species ), "meq::ContentSource" ) ),
		                            std::make_shared<ConstantProfile const>( 0.0 ),
		                            std::make_shared<ConstantProfile const>( 0.0 ), 0.0, psiAxis, mu0, closure,
		                            RotatingSource::Gauge::Midplane ),
		  speciesData( std::move( species ) )
	{
		electronIndex = electronOf( chargesOf( speciesData ), "meq::ContentSource" );
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
			if ( s != electronIndex )
				ionIndices.push_back( s );
	}

	void ContentSource::setUnknowns( std::vector<std::shared_ptr<Profile const>> ionPrefactors,
	                                 std::shared_ptr<Profile const> omega )
	{
		if ( ionPrefactors.size() != ionIndices.size() || !omega )
			throw std::invalid_argument( "meq::ContentSource::setUnknowns: one prefactor an ion, and omega" );
		for ( auto const &p : ionPrefactors )
			if ( !p )
				throw std::invalid_argument( "meq::ContentSource::setUnknowns: a null prefactor" );
		/*
		 * THE EXTENSION, where set: each unknown profile wrapped past the
		 * labels its sides give, and every N_s's zero inside the support's
		 * range, or the iterate is refused before anything is installed.
		 */
		std::vector<std::shared_ptr<Profile const>> profiles( ionPrefactors );
		profiles.push_back( omega );
		std::vector<std::shared_ptr<SplineProfile const>> tables;
		if ( extension )
		{
			for ( std::size_t b = 0; b < profiles.size(); ++b )
			{
				auto table = std::dynamic_pointer_cast<SplineProfile const>( profiles[ b ] );
				if ( !table )
					throw std::invalid_argument( "meq::ContentSource::setUnknowns: beside the label extension each "
					                             "unknown profile is one of the content basis's tables" );
				tables.push_back( table );
				std::array<bool, 2> const sides = extension->sides[ b ];
				if ( !sides[ 0 ] && !sides[ 1 ] )
					continue;
				bool const isOmega = b == ionIndices.size();
				auto extended = std::make_shared<LabelExtensionProfile const>( table,
					isOmega ? LabelExtensionKind::Free : LabelExtensionKind::Density, extension->options, sides );
				if ( !isOmega )
				{
					double const lower = -extended->reach( false ), upper = 1.0 + extended->reach( true );
					if ( lower < plasmaSupportLower() || upper > plasmaSupportUpper() )
						throw ExtensionBeyondSupportError( "meq::ContentSource::setUnknowns: "
							+ speciesData[ ionIndices[ b ] ].name + "'s extended density ends at Psi = "
							+ std::to_string( sides[ 0 ] && lower < plasmaSupportLower() ? lower : upper )
							+ ", past the support's range ( " + std::to_string( plasmaSupportLower() ) + ", "
							+ std::to_string( plasmaSupportUpper() ) + " ], contentExtensionHeadroom times the "
							"backstop's width ([source.extension] Width outside, InnerWidthFraction's inside): a "
							"density rising past its label that far" );
				}
				profiles[ b ] = extended;
			}
		}
		std::vector<Species> species = unnormalised().species();
		for ( std::size_t b = 0; b < ionIndices.size(); ++b )
			species[ ionIndices[ b ] ].density = profiles[ b ];
		omega = profiles.back();
		species[ electronIndex ].density = nullptr;
		std::shared_ptr<Profile const> const electrons = neutralisingDensity( species, electronIndex );
		std::vector<std::shared_ptr<Profile const>> densities;
		for ( std::size_t s = 0; s < species.size(); ++s )
			densities.push_back( s == electronIndex ? electrons : species[ s ].density );
		unnormalised().replaceProfiles( densities, omega );
		prefactors = std::move( densities );
		omegaProfile = std::move( omega );
		unknownProfiles = std::move( profiles );
		unknownTables = std::move( tables );
		installed = true;
	}

	void ContentSource::setLabelExtension( LabelExtensionOptions const &options,
	                                       std::vector<std::array<bool, 2>> sides )
	{
		if ( sides.size() != ionIndices.size() + 1 )
			throw std::invalid_argument( "meq::ContentSource::setLabelExtension: one pair of sides an ion's N_s, "
			                             "then omega's" );
		// The options checked as the extension checks them, on a unit table.
		LabelExtensionProfile const probe( std::make_shared<ConstantProfile const>( 1.0 ), LabelExtensionKind::Density,
		                                   options );
		( void )probe;
		extension = Extension{ options, std::move( sides ) };
		installed = false;
		unknownProfiles.clear();
		unknownTables.clear();
	}

	Profile const &ContentSource::unknownProfile( std::size_t block ) const
	{
		if ( !installed )
			throw std::logic_error( "meq::ContentSource::unknownProfile: no unknowns are installed" );
		return *unknownProfiles.at( block );
	}

	SplineProfile const &ContentSource::unknownTable( std::size_t block ) const
	{
		if ( !installed || unknownTables.empty() )
			throw std::logic_error( "meq::ContentSource::unknownTable: no extended unknowns are installed" );
		return *unknownTables.at( block );
	}

	bool ContentSource::readsTableAt( std::size_t block, double psiNormalised ) const
	{
		if ( !extension || ( psiNormalised >= 0.0 && psiNormalised <= 1.0 ) )
			return true;
		return !extension->sides.at( block )[ psiNormalised > 1.0 ? 1 : 0 ];
	}

	Profile const &ContentSource::prefactor( std::size_t s ) const
	{
		if ( !installed )
			throw std::logic_error( "meq::ContentSource::prefactor: no unknowns are installed" );
		return *prefactors.at( s );
	}

	Profile const &ContentSource::rotation() const
	{
		if ( !installed )
			throw std::logic_error( "meq::ContentSource::rotation: no unknowns are installed" );
		return *omegaProfile;
	}

	void ContentSource::read( double radius, double psiNormalised, PointReading &out ) const
	{
		RotatingSource const &inner = unnormalised();
		std::size_t const n = speciesData.size();
		out = PointReading{};
		out.count = n;
		Profile const *const crossing = inner.midplaneCrossing();
		if ( crossing == nullptr )
			throw std::logic_error( "meq::ContentSource::read: no midplane crossing is installed" );
		double const x = psiNormalised;
		double const r0 = ( *crossing )( x );
		double const h = 0.5*( radius*radius - r0*r0 );
		double const hPrime = -r0*crossing->prime( x );
		double const omega = ( *omegaProfile )( x );
		double const omegaPrime = omegaProfile->prime( x );
		std::array<double, maxSpecies> t{}, tPrime{}, nRef{}, nPrime{}, z{}, m{};
		for ( std::size_t s = 0; s < n; ++s )
		{
			t[ s ] = ( *speciesData[ s ].temperature )( x );
			nRef[ s ] = ( *prefactors[ s ] )( x );
			// EVERY DENSITY AND TEMPERATURE IS POSITIVE ON THE BAND, which is
			// the whole plasma (MIRROR-BAND-PLAN.md MB-0): the ions' N_s by
			// ContentSystem::requirePositiveDensities() before they are
			// installed, the electrons' by quasineutrality, the tables by
			// meq::bandTable(), and a band profile is read nowhere else
			// (meq::BandSplineProfile). PAST A LABEL, where only the
			// extension reads (setLabelExtension()), a density falls to zero
			// at its zero and stays there, and with every density zero the
			// reading is the vacuum's: no species, so no phi to move.
			bool const band = x >= 0.0 && x <= 1.0;
			if ( !( t[ s ] > 0.0 ) || !( band ? nRef[ s ] > 0.0 : nRef[ s ] >= 0.0 ) )
				throw std::logic_error( "meq::ContentSource::read: species " + std::to_string( s ) + " reads N = "
				                        + std::to_string( nRef[ s ] ) + " and T = " + std::to_string( t[ s ] )
				                        + " at Psi = " + std::to_string( x ) + ": a temperature is positive "
				                        "everywhere, a density on the band and not negative past it, and this "
				                        "one was installed unchecked" );
		}
		double const y = inner.potential( radius, x );
		out.y = y;

		double d = 0.0;
		for ( std::size_t s = 0; s < n; ++s )
		{
			z[ s ] = speciesData[ s ].charge;
			m[ s ] = speciesData[ s ].mass;
			tPrime[ s ] = speciesData[ s ].temperature->prime( x );
			nPrime[ s ] = prefactors[ s ]->prime( x );
			out.a[ s ] = ( m[ s ]*omega*omega*h - z[ s ]*y )/t[ s ];
			out.n[ s ] = nRef[ s ]*std::exp( out.a[ s ] );
			d += z[ s ]*z[ s ]*out.n[ s ]/t[ s ];
		}

		// dy by the implicit step through (97), per input at fixed ( R, Psi ).
		std::array<double, maxSpecies> dYdNSpecies{};
		double dYdOmega = 0.0, dYdH = 0.0;
		// D = 0 only past every zero, where phi has no species to answer to.
		double const inverseD = d > 0.0 ? 1.0/d : 0.0;
		for ( std::size_t s = 0; s < n; ++s )
		{
			dYdNSpecies[ s ] = z[ s ]*std::exp( out.a[ s ] )*inverseD;
			dYdOmega += z[ s ]*out.n[ s ]*2.0*m[ s ]*omega*h/t[ s ];
			dYdH += z[ s ]*out.n[ s ]*m[ s ]*omega*omega/t[ s ];
			out.dYdT[ s ] = -z[ s ]*out.n[ s ]*out.a[ s ]*inverseD/t[ s ];
		}
		dYdOmega *= inverseD;
		dYdH *= inverseD;
		double const ze = z[ electronIndex ];
		for ( std::size_t i : ionIndices )
			out.dYdN[ i ] = dYdNSpecies[ i ] - dYdNSpecies[ electronIndex ]*z[ i ]/ze;
		out.dYdOmega = dYdOmega;
		out.dYdW = -dYdH;
		double dYdPsi = dYdOmega*omegaPrime + dYdH*hPrime;
		for ( std::size_t s = 0; s < n; ++s )
			dYdPsi += dYdNSpecies[ s ]*nPrime[ s ] + out.dYdT[ s ]*tPrime[ s ];
		out.dYdPsi = dYdPsi;
		out.dYdR = dYdH*radius;

		for ( std::size_t s = 0; s < n; ++s )
		{
			double const c = z[ s ]/t[ s ];
			double const aH = m[ s ]*omega*omega/t[ s ];
			out.dAdOmega[ s ] = 2.0*m[ s ]*omega*h/t[ s ] - c*dYdOmega;
			out.dAdW[ s ] = -( aH - c*dYdH );
			out.dAdR[ s ] = ( aH - c*dYdH )*radius;
			for ( std::size_t i : ionIndices )
				out.dAdN[ s ][ i ] = -c*out.dYdN[ i ];
			for ( std::size_t r = 0; r < n; ++r )
				out.dAdT[ s ][ r ] = -c*out.dYdT[ r ] + ( r == s ? -out.a[ s ]/t[ s ] : 0.0 );
			out.dAdPsi[ s ] = ( 2.0*m[ s ]*omega*h/t[ s ] )*omegaPrime + aH*hPrime - out.a[ s ]*tPrime[ s ]/t[ s ]
			                  - c*dYdPsi;
		}
	}

	namespace
	{
		/// A value and its derivative along one direction: readSecond()'s
		/// forward tangent.
		struct Tangent
		{
			double v = 0.0, d = 0.0;
		};
		Tangent operator+( Tangent a, Tangent b ) { return { a.v + b.v, a.d + b.d }; }
		Tangent operator-( Tangent a, Tangent b ) { return { a.v - b.v, a.d - b.d }; }
		Tangent operator-( Tangent a ) { return { -a.v, -a.d }; }
		Tangent operator*( Tangent a, Tangent b ) { return { a.v*b.v, a.d*b.v + a.v*b.d }; }
		Tangent operator*( double a, Tangent b ) { return { a*b.v, a*b.d }; }
		Tangent operator/( Tangent a, Tangent b ) { return { a.v/b.v, ( a.d*b.v - a.v*b.d )/( b.v*b.v ) }; }
		Tangent exp( Tangent a )
		{
			double const e = std::exp( a.v );
			return { e, e*a.d };
		}
	}

	void ContentSource::readSecond( double radius, double psiNormalised, ReadingDirection const &direction,
	                                SecondReading &out ) const
	{
		out = SecondReading{};
		PointReading first;
		read( radius, psiNormalised, first );
		std::size_t const n = speciesData.size();
		double const x = psiNormalised;
		Profile const &crossing = *unnormalised().midplaneCrossing();
		double const r0 = crossing( x );
		std::array<double, maxSpecies> dN = direction.dN, dNPrime = direction.dNPrime;
		double const ze = speciesData[ electronIndex ].charge;
		dN[ electronIndex ] = 0.0;
		dNPrime[ electronIndex ] = 0.0;
		for ( std::size_t i : ionIndices )
		{
			dN[ electronIndex ] -= speciesData[ i ].charge*direction.dN[ i ]/ze;
			dNPrime[ electronIndex ] -= speciesData[ i ].charge*direction.dNPrime[ i ]/ze;
		}
		// dy, the first derivative at the root (read()'s implicit step).
		double dy = first.dYdOmega*direction.dOmega + first.dYdR*direction.dR + first.dYdW*direction.dW;
		for ( std::size_t i : ionIndices )
			dy += first.dYdN[ i ]*direction.dN[ i ];
		for ( std::size_t s = 0; s < n; ++s )
			dy += first.dYdT[ s ]*direction.dT[ s ];
		out.dY = dy;

		// read()'s first derivatives, explicit in the inputs and y, carried
		// forward in the tangent.
		Tangent const r{ radius, direction.dR };
		Tangent const omega{ ( *omegaProfile )( x ), direction.dOmega };
		Tangent const omegaPrime{ omegaProfile->prime( x ), direction.dOmegaPrime };
		Tangent const w{ 0.5*r0*r0, direction.dW };
		Tangent const wPrime{ r0*crossing.prime( x ), direction.dWPrime };
		Tangent const y{ first.y, dy };
		Tangent const h = 0.5*( r*r ) - w;
		Tangent const hPrime = -wPrime;
		std::array<Tangent, maxSpecies> t{}, tPrime{}, nRef{}, nPrime{}, a{}, dens{};
		Tangent d{};
		for ( std::size_t s = 0; s < n; ++s )
		{
			double const z = speciesData[ s ].charge, m = speciesData[ s ].mass;
			t[ s ] = { ( *speciesData[ s ].temperature )( x ), direction.dT[ s ] };
			tPrime[ s ] = { speciesData[ s ].temperature->prime( x ), direction.dTPrime[ s ] };
			nRef[ s ] = { ( *prefactors[ s ] )( x ), dN[ s ] };
			nPrime[ s ] = { prefactors[ s ]->prime( x ), dNPrime[ s ] };
			a[ s ] = ( m*( omega*omega*h ) - z*y )/t[ s ];
			dens[ s ] = nRef[ s ]*exp( a[ s ] );
			d = d + ( z*z )*( dens[ s ]/t[ s ] );
		}
		Tangent dYdOmega{}, dYdH{}, yPsi{};
		for ( std::size_t s = 0; s < n; ++s )
		{
			double const z = speciesData[ s ].charge, m = speciesData[ s ].mass;
			dYdOmega = dYdOmega + ( 2.0*z*m )*( dens[ s ]*omega*h/t[ s ] );
			dYdH = dYdH + ( z*m )*( dens[ s ]*omega*omega/t[ s ] );
		}
		dYdOmega = dYdOmega/d;
		dYdH = dYdH/d;
		yPsi = dYdOmega*omegaPrime + dYdH*hPrime;
		for ( std::size_t s = 0; s < n; ++s )
		{
			double const z = speciesData[ s ].charge;
			Tangent const dYdNs = z*( exp( a[ s ] )/d );
			Tangent const dYdTs = -z*( dens[ s ]*a[ s ]/( t[ s ]*d ) );
			yPsi = yPsi + dYdNs*nPrime[ s ] + dYdTs*tPrime[ s ];
		}
		Tangent const yR = dYdH*r;
		out.dYPsi = yPsi.d;
		out.dYR = yR.d;
		for ( std::size_t s = 0; s < n; ++s )
		{
			double const z = speciesData[ s ].charge, m = speciesData[ s ].mass;
			Tangent const c = Tangent{ z, 0.0 }/t[ s ];
			Tangent const aH = m*( omega*omega/t[ s ] );
			Tangent const aPsi = ( 2.0*m )*( omega*h/t[ s ] )*omegaPrime + aH*hPrime - a[ s ]*tPrime[ s ]/t[ s ] - c*yPsi;
			Tangent const aR = ( aH - c*dYdH )*r;
			out.dA[ s ] = a[ s ].d;
			out.dAPsi[ s ] = aPsi.d;
			out.dAR[ s ] = aR.d;
		}
	}

	double ContentSource::potentialVolts( double radius, double psi ) const
	{
		return potential( radius, psi )/elementaryCharge;
	}

	double ContentSource::density( std::size_t s, double radius, double, double psi ) const
	{
		return NormalisedRotatingSource::density( s, radius, psi );
	}

	void ContentSource::unknownDerivatives( double radius, double, double psi, double *dN, double *dOmega ) const
	{
		double const x = ( psi - boundaryNormalisation() )/span();
		double const scale = currentScale()/span();
		RotatingSource::ProfileSensitivity const p = unnormalised().profileDerivatives( radius, x );
		double const ze = speciesData[ electronIndex ].charge;
		for ( std::size_t b = 0; b < ionIndices.size(); ++b )
		{
			std::size_t const i = ionIndices[ b ];
			double const chain = -speciesData[ i ].charge/ze;
			dN[ 2*b ] = scale*( p.densityValue[ i ] + chain*p.densityValue[ electronIndex ] );
			dN[ 2*b + 1 ] = scale*( p.densitySlope[ i ] + chain*p.densitySlope[ electronIndex ] );
		}
		dOmega[ 0 ] = scale*p.omegaValue;
		dOmega[ 1 ] = scale*p.omegaSlope;
	}

	void ContentSource::unknownDerivativesOfDFdPsi( double radius, double, double psi, double *dN,
	                                                double *dOmega ) const
	{
		double const x = ( psi - boundaryNormalisation() )/span();
		double const scale = currentScale()/( span()*span() );
		std::array<double, RotatingSource::sensitivityOfDFdPsiWidth> const d =
			unnormalised().profileDerivativesOfDFdPsi( radius, x );
		double const ze = speciesData[ electronIndex ].charge;
		std::size_t const e = 6*electronIndex + 3;
		for ( std::size_t b = 0; b < ionIndices.size(); ++b )
		{
			std::size_t const i = ionIndices[ b ];
			std::size_t const at = 6*i + 3;
			double const chain = -speciesData[ i ].charge/ze;
			for ( std::size_t level = 0; level < 3; ++level )
				dN[ 3*b + level ] = scale*( d[ at + level ] + chain*d[ e + level ] );
		}
		std::size_t const omegaAt = 6*maxSpecies;
		for ( std::size_t level = 0; level < 3; ++level )
			dOmega[ level ] = scale*d[ omegaAt + level ];
	}

	void ContentSource::profileTables( std::vector<SplineProfile const *> &out ) const
	{
		out.clear();
		for ( ContentSpecies const &s : speciesData )
		{
			auto const *table = dynamic_cast<SplineProfile const *>( s.temperature.get() );
			if ( table != nullptr && std::find( out.begin(), out.end(), table ) == out.end() )
				out.push_back( table );
		}
	}
}
