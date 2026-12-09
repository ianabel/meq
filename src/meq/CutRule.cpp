#include "meq/CutRule.hpp"
#include "meq/Accuracy.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

/*
 * Fries & Omerovic's construction on one reference triangle. CutRule.hpp says
 * what is the paper's and what is EDGE-NEWTON-PLAN.md's; this file is the
 * arithmetic, and every table that does not depend on the polynomial is built
 * once, in the constructor, in long double and rounded to Real once. Every
 * leaf of every element reads the same tables, so their rounding adds up
 * across leaves instead of averaging out, and the node maps' sums cancel; built
 * wide, each table is within about one rounding of exact on any target, with
 * or without FMA. CutRuleTests' tiling of the weights' motion reads it.
 *
 * Bernstein coefficients of degree d are stored by ( j, l ), the powers of
 * lambda_2 = x and lambda_3 = y, with i = d - j - l the power of
 * lambda_1 = 1 - x - y: index( d, j, l ) = l( d + 1 ) - l( l - 1 )/2 + j, so
 * the lattice point of an index is ( j/d, l/d ). Vertex 0 is ( 0, 0 ), vertex 1
 * ( 1, 0 ), vertex 2 ( 0, 1 ).
 */

namespace meq
{
	namespace
	{
		constexpr int maximumDegree = 12;
		constexpr int maximumCoefficients = ( maximumDegree + 1 )*( maximumDegree + 2 )/2;
		constexpr int maximumOrder = 16;

		int indexOf( int d, int j, int l )
		{
			return l*( d + 1 ) - l*( l - 1 )/2 + j;
		}

		int countOf( int d )
		{
			return ( d + 1 )*( d + 2 )/2;
		}

		/// Gauss-Legendre on [ -1, 1 ], by Newton on P_n from Tricomi's guess.
		template< typename Wide >
		void gaussLegendre( int points, std::vector< Wide > &x, std::vector< Wide > &w )
		{
			x.assign( static_cast< std::size_t >( points ), 0.0 );
			w.assign( static_cast< std::size_t >( points ), 0.0 );
			Wide const pi = 3.14159265358979323846264338327950288L;
			for ( int i = 0; i < points; ++i )
			{
				Wide t = std::cos( pi*( i + 0.75 )/( points + 0.5 ) );
				Wide derivative = 1.0;
				for ( int iteration = 0; iteration < 100; ++iteration )
				{
					Wide p0 = 1.0;
					Wide p1 = t;
					for ( int k = 2; k <= points; ++k )
					{
						Wide const p2 = ( ( 2.0*k - 1.0 )*t*p1 - ( k - 1.0 )*p0 )/k;
						p0 = p1;
						p1 = p2;
					}
					if ( points == 1 )
					{
						p1 = t;
						p0 = 1.0;
					}
					derivative = points*( t*p1 - p0 )/( t*t - 1.0 );
					Wide const step = p1/derivative;
					t -= step;
					if ( std::abs( step ) < 1.0e-16 )
						break;
				}
				// Recompute the derivative at the converged node.
				Wide p0 = 1.0;
				Wide p1 = t;
				for ( int k = 2; k <= points; ++k )
				{
					Wide const p2 = ( ( 2.0*k - 1.0 )*t*p1 - ( k - 1.0 )*p0 )/k;
					p0 = p1;
					p1 = p2;
				}
				derivative = points*( t*p1 - p0 )/( t*t - 1.0 );
				x[ static_cast< std::size_t >( i ) ] = -t;
				w[ static_cast< std::size_t >( i ) ] = 2.0/( ( 1.0 - t*t )*derivative*derivative );
			}
		}

		/// The equally spaced Lagrange basis of order m on [ -1, 1 ], node
		/// s at -1 + 2s/m, and its derivative.
		template< typename Wide >
		void lagrangeLine( int m, Wide u, Wide *value, Wide *derivative )
		{
			for ( int i = 0; i <= m; ++i )
			{
				Wide const ui = -1.0 + Wide( 2*i )/m;
				Wide product = 1.0;
				Wide sum = 0.0;
				for ( int r = 0; r <= m; ++r )
				{
					if ( r == i )
						continue;
					Wide const ur = -1.0 + Wide( 2*r )/m;
					Wide term = 1.0/( ui - ur );
					for ( int s = 0; s <= m; ++s )
					{
						if ( s == i || s == r )
							continue;
						Wide const us = -1.0 + Wide( 2*s )/m;
						term *= ( u - us )/( ui - us );
					}
					sum += term;
					product *= ( u - ur )/( ui - ur );
				}
				value[ i ] = product;
				if ( derivative )
					derivative[ i ] = sum;
			}
		}

		/// Silvester's factor P_a( t ) = prod_{s < a} ( t - s )/( s + 1 ) and
		/// its derivative.
		template< typename Wide >
		void silvester( int a, Wide t, Wide &value, Wide &derivative )
		{
			value = 1.0;
			derivative = 0.0;
			for ( int s = 0; s < a; ++s )
			{
				derivative = derivative*( t - s )/( s + 1.0 ) + value/( s + 1.0 );
				value *= ( t - s )/( s + 1.0 );
			}
		}

		/// The Bernstein basis function ( j, l ) of degree d at ( x, y ).
		double bernsteinBasis( int d, int j, int l, double x, double y )
		{
			int const i = d - j - l;
			double coefficient = 1.0;
			for ( int k = 1; k <= d; ++k )
				coefficient *= k;
			for ( int k = 1; k <= i; ++k )
				coefficient /= k;
			for ( int k = 1; k <= j; ++k )
				coefficient /= k;
			for ( int k = 1; k <= l; ++k )
				coefficient /= k;
			return coefficient*std::pow( 1.0 - x - y, i )*std::pow( x, j )*std::pow( y, l );
		}

		/// One de Casteljau reduction in place, degree d to d - 1, at
		/// barycentric weights ( w0, w1, w2 ).
		template< typename Real >
		void reduce( Real *c, int d, Real w0, Real w1, Real w2 )
		{
			for ( int l = 0; l < d; ++l )
				for ( int j = 0; j + l < d; ++j )
					c[ indexOf( d - 1, j, l ) ] = w0*c[ indexOf( d, j, l ) ]
					                              + w1*c[ indexOf( d, j + 1, l ) ]
					                              + w2*c[ indexOf( d, j, l + 1 ) ];
		}

		/// Value and reference gradient by de Casteljau.
		template< typename Real >
		Real casteljau( Real const *coefficients, int d, Real x, Real y, Real *dx, Real *dy )
		{
			std::array< Real, maximumCoefficients > c;
			std::copy( coefficients, coefficients + countOf( d ), c.begin() );
			Real const w0 = Real( 1 ) - x - y;
			for ( int level = d; level > 1; --level )
				reduce( c.data(), level, w0, x, y );
			Real const c0 = c[ static_cast< std::size_t >( indexOf( 1, 0, 0 ) ) ];
			Real const c1 = c[ static_cast< std::size_t >( indexOf( 1, 1, 0 ) ) ];
			Real const c2 = c[ static_cast< std::size_t >( indexOf( 1, 0, 1 ) ) ];
			if ( dx )
				*dx = Real( d )*( c1 - c0 );
			if ( dy )
				*dy = Real( d )*( c2 - c0 );
			return w0*c0 + x*c1 + y*c2;
		}

		/// Every Bernstein basis function of degree @a d at ( x, y ), by
		/// index( d, j, l ): each coefficient's derivative of the
		/// polynomial's value there.
		template< typename Real >
		void bernsteinValues( int d, Real x, Real y, Real *values )
		{
			std::array< Real, maximumDegree + 1 > powersW;
			std::array< Real, maximumDegree + 1 > powersX;
			std::array< Real, maximumDegree + 1 > powersY;
			std::array< Real, maximumDegree + 1 > factorial;
			Real const w = Real( 1 ) - x - y;
			powersW[ 0 ] = powersX[ 0 ] = powersY[ 0 ] = factorial[ 0 ] = Real( 1 );
			for ( int k = 1; k <= d; ++k )
			{
				std::size_t const at = static_cast< std::size_t >( k );
				powersW[ at ] = powersW[ at - 1 ]*w;
				powersX[ at ] = powersX[ at - 1 ]*x;
				powersY[ at ] = powersY[ at - 1 ]*y;
				factorial[ at ] = factorial[ at - 1 ]*Real( k );
			}
			for ( int l = 0; l <= d; ++l )
				for ( int j = 0; j + l <= d; ++j )
				{
					std::size_t const i = static_cast< std::size_t >( d - j - l );
					std::size_t const jj = static_cast< std::size_t >( j );
					std::size_t const ll = static_cast< std::size_t >( l );
					values[ indexOf( d, j, l ) ] = factorial[ static_cast< std::size_t >( d ) ]
					                               /( factorial[ i ]*factorial[ jj ]*factorial[ ll ] )
					                               *powersW[ i ]*powersX[ jj ]*powersY[ ll ];
				}
		}

		/// The coefficients along the edge from vertex @a from to vertex
		/// @a to, from's end first.
		template< typename Real >
		void edgeOf( Real const *c, int d, int from, int to, Real *edge )
		{
			for ( int q = 0; q <= d; ++q )
			{
				int power[ 3 ] = { 0, 0, 0 };
				power[ from ] = d - q;
				power[ to ] = q;
				edge[ q ] = c[ indexOf( d, power[ 1 ], power[ 2 ] ) ];
			}
		}

		/// Sign changes in a strictly signed sequence; -1 if any entry is zero
		/// or not finite.
		template< typename Real >
		int signChanges( Real const *values, int size )
		{
			int changes = 0;
			for ( int q = 0; q < size; ++q )
			{
				if ( !( values[ q ] > Real( 0 ) || values[ q ] < Real( 0 ) ) )
					return -1;
				if ( q > 0 && ( values[ q ] > Real( 0 ) ) != ( values[ q - 1 ] > Real( 0 ) ) )
					++changes;
			}
			return changes;
		}

		/// A univariate Bernstein polynomial and its derivative at t.
		template< typename Real >
		Real univariate( Real const *edge, int d, Real t, Real &derivative )
		{
			std::array< Real, maximumDegree + 1 > c{};
			std::copy( edge, edge + d + 1, c.begin() );
			for ( int level = d; level > 1; --level )
				for ( int q = 0; q < level; ++q )
					c[ static_cast< std::size_t >( q ) ] = ( Real( 1 ) - t )*c[ static_cast< std::size_t >( q ) ]
					                                       + t*c[ static_cast< std::size_t >( q + 1 ) ];
			derivative = Real( d )*( c[ 1 ] - c[ 0 ] );
			return ( Real( 1 ) - t )*c[ 0 ] + t*c[ 1 ];
		}

		/// A root of a function bracketed by [ lo, hi ], f( lo ) and f( hi )
		/// of opposite signs: Newton from @a start, bisection wherever Newton
		/// leaves the bracket. False if it does not settle.
		template< typename Real, typename Function >
		bool bracketedRoot( Function const &f, Real lo, Real hi, Real start, Real &root,
		                    int &evaluations )
		{
			Real derivative = 0;
			Real flo = f( lo, derivative );
			++evaluations;
			bool const positiveAtLo = flo > Real( 0 );
			Real t = start;
			Real const epsilon = std::numeric_limits< Real >::epsilon();
			for ( int iteration = 0; iteration < 200; ++iteration )
			{
				Real const value = f( t, derivative );
				++evaluations;
				if ( value == Real( 0 ) )
				{
					root = t;
					return true;
				}
				if ( ( value > Real( 0 ) ) == positiveAtLo )
					lo = t;
				else
					hi = t;
				Real next = t - value/derivative;
				if ( !( next > std::min( lo, hi ) && next < std::max( lo, hi ) ) || !std::isfinite( next ) )
					next = Real( 0.5 )*( lo + hi );
				Real const tolerance = Real( 4 )*epsilon*std::max( Real( 1 ), std::abs( next ) );
				if ( std::abs( next - t ) <= tolerance || std::abs( hi - lo ) <= tolerance )
				{
					root = next;
					return true;
				}
				t = next;
			}
			return false;
		}
	}

	int cutGaussPoints( int volumeDegree, int interfaceOrder )
	{
		if ( volumeDegree < 0 || interfaceOrder < 1 )
			throw std::invalid_argument( "meq::cutGaussPoints: the volume degree must not be negative and the "
			                             "interface order must be at least 1" );
		// q m + 2m - 1 <= 2p - 1.
		return ( volumeDegree*interfaceOrder + 2*interfaceOrder + 1 )/2;
	}

	double cutInterfaceToleranceFor( double target, double floor )
	{
		if ( !( target > 0.0 && target < 1.0 ) )
			throw std::invalid_argument( "meq::cutInterfaceToleranceFor: the accuracy target must be in ( 0, 1 )" );
		return std::max( floor, cutQuadratureShare*target/( 2.0*std::sqrt( 2.0 ) ) );
	}

	int cutVolumeDegreeFor( int uncutDegree, double target )
	{
		if ( !( target > 0.0 && target < 1.0 ) )
			throw std::invalid_argument( "meq::cutVolumeDegreeFor: the accuracy target must be in ( 0, 1 )" );
		double const decades = std::log10( defaultAccuracyTarget/target );
		return uncutDegree + 2*std::max( 0, static_cast< int >( std::ceil( decades - 1.0e-9 ) ) );
	}

	int cutInterfaceOrderFor( int degree, double tolerance, int referenceOrder )
	{
		if ( degree < 1 || referenceOrder < degree || !( tolerance > 0.0 ) )
			throw std::invalid_argument( "meq::cutInterfaceOrderFor: the degree must be at least 1, the reference "
			                             "order at least the degree, and the tolerance positive" );
		if ( degree == 1 )
			return 1;
		double const digits = std::log( tolerance )/std::log( cutReferenceTolerance );
		int const order = static_cast< int >( std::ceil( referenceOrder*digits - 1.0e-9 ) );
		return std::min( referenceOrder, std::max( degree, order ) );
	}

	double cutInterfaceToleranceReached( int degree, int interfaceOrder, int referenceOrder )
	{
		if ( degree < 1 || interfaceOrder < 1 || referenceOrder < 1 )
			throw std::invalid_argument( "meq::cutInterfaceToleranceReached: the degree, the order and the reference "
			                             "order must be at least 1" );
		if ( degree == 1 )
			return 0.0;
		return std::pow( cutReferenceTolerance, static_cast< double >( interfaceOrder )/referenceOrder );
	}

	int cutCappedBound( int requested, int maximumDepth )
	{
		if ( requested < 0 )
			throw std::invalid_argument( "meq::cutCappedBound: R3's bound on capped children must not be negative" );
		if ( requested > 0 )
			return requested;
		return 36*std::max( 1, maximumDepth );
	}

	template< typename Real >
	CutRuleOptions< Real > CutRuleOptions< Real >::defaults()
	{
		Real const epsilon = std::numeric_limits< Real >::epsilon();
		CutRuleOptions< Real > options;
		options.vertexSnap = Real( 45 )*epsilon;
		options.chordFloor = std::sqrt( epsilon )/Real( 100 );
		options.interfaceTolerance = std::max( Real( 1.0e-12 ), Real( 64 )*epsilon );
		// R3: the deepest child whose area, 4^-depth of the element's, is
		// still 16 epsilon of it. 24 in double exactly; 9 in single, where a
		// tangency's band of round-off is wide enough that refining further
		// only multiplies children that can never be certified.
		int depth = 0;
		while ( std::pow( Real( 4 ), -Real( depth + 1 ) ) >= Real( 16 )*epsilon )
			++depth;
		options.maximumDepth = depth;
		return options;
	}

	template< typename Real >
	CutRule< Real >::CutRule( int degreeIn, CutRuleOptions< Real > const &optionsIn )
		: n( degreeIn ), count( countOf( degreeIn ) ), settings( optionsIn ),
		  m( optionsIn.interfaceOrder ), p( optionsIn.gaussPoints ),
		  triangleRows( optionsIn.gaussPoints*optionsIn.gaussPoints ),
		  quadRows( optionsIn.gaussPoints*optionsIn.gaussPoints )
	{
		if ( n < 1 || n > maximumDegree )
			throw std::invalid_argument( "meq::CutRule: the degree must be in [ 1, 12 ]" );
		if ( m < 1 || m > maximumOrder )
			throw std::invalid_argument( "meq::CutRule: the interface order must be in [ 1, 16 ]" );
		// NO UPPER BOUND: gaussLegendre() builds any count, and the derived
		// count, cutGaussPoints() of the volume degree and the interface
		// order, grows with both -- past 160 already at k = 4 on Duffy's
		// polar rule beside a mirror's box.
		if ( p < 1 )
			throw std::invalid_argument( "meq::CutRule: the Gauss count must be at least 1" );
		if ( settings.maximumDepth < 0 )
			throw std::invalid_argument( "meq::CutRule: the depth cap must not be negative" );
		settings.maximumCapped = cutCappedBound( settings.maximumCapped, settings.maximumDepth );

		// The Bernstein Vandermonde on the lattice, inverted in double by
		// Gauss-Jordan with partial pivoting.
		{
			std::vector< double > a( static_cast< std::size_t >( count*count ) );
			std::vector< double > inverse( static_cast< std::size_t >( count*count ), 0.0 );
			for ( int l = 0; l <= n; ++l )
				for ( int j = 0; j + l <= n; ++j )
				{
					int const row = indexOf( n, j, l );
					for ( int ll = 0; ll <= n; ++ll )
						for ( int jj = 0; jj + ll <= n; ++jj )
							a[ static_cast< std::size_t >( row*count + indexOf( n, jj, ll ) ) ]
								= bernsteinBasis( n, jj, ll, double( j )/n, double( l )/n );
				}
			for ( int i = 0; i < count; ++i )
				inverse[ static_cast< std::size_t >( i*count + i ) ] = 1.0;
			for ( int column = 0; column < count; ++column )
			{
				int pivot = column;
				for ( int row = column + 1; row < count; ++row )
					if ( std::abs( a[ static_cast< std::size_t >( row*count + column ) ] )
					     > std::abs( a[ static_cast< std::size_t >( pivot*count + column ) ] ) )
						pivot = row;
				for ( int k = 0; k < count; ++k )
				{
					std::swap( a[ static_cast< std::size_t >( pivot*count + k ) ], a[ static_cast< std::size_t >( column*count + k ) ] );
					std::swap( inverse[ static_cast< std::size_t >( pivot*count + k ) ], inverse[ static_cast< std::size_t >( column*count + k ) ] );
				}
				double const diagonal = a[ static_cast< std::size_t >( column*count + column ) ];
				for ( int k = 0; k < count; ++k )
				{
					a[ static_cast< std::size_t >( column*count + k ) ] /= diagonal;
					inverse[ static_cast< std::size_t >( column*count + k ) ] /= diagonal;
				}
				for ( int row = 0; row < count; ++row )
				{
					if ( row == column )
						continue;
					double const factor = a[ static_cast< std::size_t >( row*count + column ) ];
					if ( factor == 0.0 )
						continue;
					for ( int k = 0; k < count; ++k )
					{
						a[ static_cast< std::size_t >( row*count + k ) ] -= factor*a[ static_cast< std::size_t >( column*count + k ) ];
						inverse[ static_cast< std::size_t >( row*count + k ) ] -= factor*inverse[ static_cast< std::size_t >( column*count + k ) ];
					}
				}
			}
			latticeInverse.assign( inverse.begin(), inverse.end() );
		}

		using Wide = long double;
		std::vector< Wide > gx;
		std::vector< Wide > gw;
		gaussLegendre( p, gx, gw );

		// The surface rule: p Gauss points on the interface element.
		curveValue.resize( static_cast< std::size_t >( p*( m + 1 ) ) );
		curveDerivative.resize( static_cast< std::size_t >( p*( m + 1 ) ) );
		curveWeight.resize( static_cast< std::size_t >( p ) );
		{
			std::vector< Wide > value( static_cast< std::size_t >( m + 1 ) );
			std::vector< Wide > derivative( static_cast< std::size_t >( m + 1 ) );
			for ( int g = 0; g < p; ++g )
			{
				lagrangeLine( m, gx[ static_cast< std::size_t >( g ) ], value.data(), derivative.data() );
				for ( int i = 0; i <= m; ++i )
				{
					curveValue[ static_cast< std::size_t >( g*( m + 1 ) + i ) ] = Real( value[ static_cast< std::size_t >( i ) ] );
					curveDerivative[ static_cast< std::size_t >( g*( m + 1 ) + i ) ] = Real( derivative[ static_cast< std::size_t >( i ) ] );
				}
				curveWeight[ static_cast< std::size_t >( g ) ] = Real( gw[ static_cast< std::size_t >( g ) ] );
			}
		}

		// The sub-triangle. Its reference rule is Gauss-Legendre collapsed at
		// corner 1, which is also the rule an uncut child gets.
		std::vector< Wide > ta;
		std::vector< Wide > tb;
		std::vector< Wide > tw;
		for ( int gu = 0; gu < p; ++gu )
			for ( int gv = 0; gv < p; ++gv )
			{
				Wide const u = 0.5*( gx[ static_cast< std::size_t >( gu ) ] + 1.0 );
				Wide const v = 0.5*( gx[ static_cast< std::size_t >( gv ) ] + 1.0 );
				ta.push_back( v*( 1.0 - u ) );
				tb.push_back( v*u );
				tw.push_back( 0.25*gw[ static_cast< std::size_t >( gu ) ]*gw[ static_cast< std::size_t >( gv ) ]*v );
			}

		int const triangleNodes = countOf( m );
		int const triangleControls = m + 2;
		// The node map of Fries et al. 2017, appendix 7.1, with edge 2 (corner
		// 2 to corner 3) the only curved one: control [ L, X_0 .. X_m ].
		std::vector< Wide > nodeMap( static_cast< std::size_t >( triangleNodes*triangleControls ), 0.0 );
		{
			std::vector< Wide > line( static_cast< std::size_t >( m + 1 ) );
			for ( int l = 0; l <= m; ++l )
				for ( int j = 0; j + l <= m; ++j )
				{
					Wide *row = &nodeMap[ static_cast< std::size_t >( indexOf( m, j, l )*triangleControls ) ];
					Wide const a = Wide( j )/m;
					Wide const b = Wide( l )/m;
					row[ 0 ] += 1.0 - a - b;
					row[ 1 ] += a;
					row[ 1 + m ] += b;
					Wide const u = b - a;
					Wide const n1 = 0.5*( 1.0 - u );
					Wide const n2 = 0.5*( 1.0 + u );
					Wide const denominator = n1*n2;
					if ( denominator > 0.0 )
					{
						Wide const ramp = a*b/denominator;
						lagrangeLine< Wide >( m, u, line.data(), nullptr );
						for ( int i = 0; i <= m; ++i )
							row[ 1 + i ] += ramp*line[ static_cast< std::size_t >( i ) ];
						row[ 1 ] -= ramp*n1;
						row[ 1 + m ] -= ramp*n2;
					}
				}
		}
		trianglePosition.assign( static_cast< std::size_t >( triangleRows*triangleControls ), Real( 0 ) );
		triangleDa.assign( static_cast< std::size_t >( triangleRows*triangleControls ), Real( 0 ) );
		triangleDb.assign( static_cast< std::size_t >( triangleRows*triangleControls ), Real( 0 ) );
		triangleWeight.resize( static_cast< std::size_t >( triangleRows ) );
		fullA.resize( static_cast< std::size_t >( triangleRows ) );
		fullB.resize( static_cast< std::size_t >( triangleRows ) );
		// One row per Gauss point, independent of every other: threaded.
		#pragma omp parallel for schedule( static )
		for ( int g = 0; g < triangleRows; ++g )
		{
			Wide const a = ta[ static_cast< std::size_t >( g ) ];
			Wide const b = tb[ static_cast< std::size_t >( g ) ];
			std::vector< Wide > position( static_cast< std::size_t >( triangleControls ), 0.0 );
			std::vector< Wide > da( static_cast< std::size_t >( triangleControls ), 0.0 );
			std::vector< Wide > db( static_cast< std::size_t >( triangleControls ), 0.0 );
			for ( int l = 0; l <= m; ++l )
				for ( int j = 0; j + l <= m; ++j )
				{
					int const i = m - j - l;
					Wide p1 = 0.0, d1 = 0.0, p2 = 0.0, d2 = 0.0, p3 = 0.0, d3 = 0.0;
					silvester( i, m*( 1.0 - a - b ), p1, d1 );
					silvester( j, m*a, p2, d2 );
					silvester( l, m*b, p3, d3 );
					Wide const value = p1*p2*p3;
					Wide const ddA = m*( -d1*p2*p3 + p1*d2*p3 );
					Wide const ddB = m*( -d1*p2*p3 + p1*p2*d3 );
					Wide const *row = &nodeMap[ static_cast< std::size_t >( indexOf( m, j, l )*triangleControls ) ];
					for ( int c = 0; c < triangleControls; ++c )
					{
						position[ static_cast< std::size_t >( c ) ] += value*row[ c ];
						da[ static_cast< std::size_t >( c ) ] += ddA*row[ c ];
						db[ static_cast< std::size_t >( c ) ] += ddB*row[ c ];
					}
				}
			for ( int c = 0; c < triangleControls; ++c )
			{
				std::size_t const at = static_cast< std::size_t >( g*triangleControls + c );
				trianglePosition[ at ] = Real( position[ static_cast< std::size_t >( c ) ] );
				triangleDa[ at ] = Real( da[ static_cast< std::size_t >( c ) ] );
				triangleDb[ at ] = Real( db[ static_cast< std::size_t >( c ) ] );
			}
			triangleWeight[ static_cast< std::size_t >( g ) ] = Real( tw[ static_cast< std::size_t >( g ) ] );
			fullA[ static_cast< std::size_t >( g ) ] = Real( a );
			fullB[ static_cast< std::size_t >( g ) ] = Real( b );
		}

		// The sub-quadrilateral: Gordon and Hall's blending with edge 3
		// (corner 3 to corner 4) the only curved one. Control
		// [ P1, P2, Y_0 .. Y_m ], Y_0 = P3 and Y_m = P4.
		int const quadControls = m + 3;
		int const quadNodes = ( m + 1 )*( m + 1 );
		std::vector< Wide > quadMap( static_cast< std::size_t >( quadNodes*quadControls ), 0.0 );
		{
			std::vector< Wide > line( static_cast< std::size_t >( m + 1 ) );
			for ( int t = 0; t <= m; ++t )
				for ( int s = 0; s <= m; ++s )
				{
					Wide *row = &quadMap[ static_cast< std::size_t >( ( t*( m + 1 ) + s )*quadControls ) ];
					Wide const a = -1.0 + Wide( 2*s )/m;
					Wide const b = -1.0 + Wide( 2*t )/m;
					row[ 0 ] += 0.25*( 1.0 - a )*( 1.0 - b );
					row[ 1 ] += 0.25*( 1.0 + a )*( 1.0 - b );
					row[ 2 ] += 0.25*( 1.0 + a )*( 1.0 + b );
					row[ 2 + m ] += 0.25*( 1.0 - a )*( 1.0 + b );
					Wide const u = -a;
					Wide const ramp = 0.5*( 1.0 + b );
					lagrangeLine< Wide >( m, u, line.data(), nullptr );
					for ( int i = 0; i <= m; ++i )
						row[ 2 + i ] += ramp*line[ static_cast< std::size_t >( i ) ];
					row[ 2 ] -= ramp*0.5*( 1.0 - u );
					row[ 2 + m ] -= ramp*0.5*( 1.0 + u );
				}
		}
		quadPosition.assign( static_cast< std::size_t >( quadRows*quadControls ), Real( 0 ) );
		quadDa.assign( static_cast< std::size_t >( quadRows*quadControls ), Real( 0 ) );
		quadDb.assign( static_cast< std::size_t >( quadRows*quadControls ), Real( 0 ) );
		quadWeight.resize( static_cast< std::size_t >( quadRows ) );
		// One row per Gauss point, independent of every other: threaded.
		#pragma omp parallel for schedule( static )
		for ( int g = 0; g < quadRows; ++g )
		{
			int const ga = g % p;
			int const gb = g / p;
			std::vector< Wide > la( static_cast< std::size_t >( m + 1 ) );
			std::vector< Wide > dla( static_cast< std::size_t >( m + 1 ) );
			std::vector< Wide > lb( static_cast< std::size_t >( m + 1 ) );
			std::vector< Wide > dlb( static_cast< std::size_t >( m + 1 ) );
			lagrangeLine( m, gx[ static_cast< std::size_t >( ga ) ], la.data(), dla.data() );
			lagrangeLine( m, gx[ static_cast< std::size_t >( gb ) ], lb.data(), dlb.data() );
			std::vector< Wide > position( static_cast< std::size_t >( quadControls ), 0.0 );
			std::vector< Wide > da( static_cast< std::size_t >( quadControls ), 0.0 );
			std::vector< Wide > db( static_cast< std::size_t >( quadControls ), 0.0 );
			for ( int t = 0; t <= m; ++t )
				for ( int s = 0; s <= m; ++s )
				{
					Wide const value = la[ static_cast< std::size_t >( s ) ]*lb[ static_cast< std::size_t >( t ) ];
					Wide const ddA = dla[ static_cast< std::size_t >( s ) ]*lb[ static_cast< std::size_t >( t ) ];
					Wide const ddB = la[ static_cast< std::size_t >( s ) ]*dlb[ static_cast< std::size_t >( t ) ];
					Wide const *row = &quadMap[ static_cast< std::size_t >( ( t*( m + 1 ) + s )*quadControls ) ];
					for ( int c = 0; c < quadControls; ++c )
					{
						position[ static_cast< std::size_t >( c ) ] += value*row[ c ];
						da[ static_cast< std::size_t >( c ) ] += ddA*row[ c ];
						db[ static_cast< std::size_t >( c ) ] += ddB*row[ c ];
					}
				}
			for ( int c = 0; c < quadControls; ++c )
			{
				std::size_t const at = static_cast< std::size_t >( g*quadControls + c );
				quadPosition[ at ] = Real( position[ static_cast< std::size_t >( c ) ] );
				quadDa[ at ] = Real( da[ static_cast< std::size_t >( c ) ] );
				quadDb[ at ] = Real( db[ static_cast< std::size_t >( c ) ] );
			}
			quadWeight[ static_cast< std::size_t >( g ) ]
				= Real( gw[ static_cast< std::size_t >( ga ) ]*gw[ static_cast< std::size_t >( gb ) ] );
		}
	}

	template< typename Real >
	int CutRule< Real >::degree() const
	{
		return n;
	}

	template< typename Real >
	CutRuleOptions< Real > const &CutRule< Real >::options() const
	{
		return settings;
	}

	template< typename Real >
	int CutRule< Real >::coefficientCount() const
	{
		return count;
	}

	template< typename Real >
	void CutRule< Real >::latticePoint( int index, Real &x, Real &y ) const
	{
		for ( int l = 0; l <= n; ++l )
			for ( int j = 0; j + l <= n; ++j )
				if ( indexOf( n, j, l ) == index )
				{
					x = Real( j )/Real( n );
					y = Real( l )/Real( n );
					return;
				}
		throw std::out_of_range( "meq::CutRule::latticePoint: no such index" );
	}

	template< typename Real >
	void CutRule< Real >::bernsteinFromLattice( Real const *values, Real *coefficients ) const
	{
		for ( int row = 0; row < count; ++row )
		{
			Real sum = 0;
			for ( int k = 0; k < count; ++k )
				sum += latticeInverse[ static_cast< std::size_t >( row*count + k ) ]*values[ k ];
			coefficients[ row ] = sum;
		}
	}

	template< typename Real >
	Real CutRule< Real >::evaluate( Real const *coefficients, Real x, Real y, Real *dx, Real *dy ) const
	{
		return casteljau( coefficients, n, x, y, dx, dy );
	}

	template< typename Real >
	void CutRule< Real >::childCoefficients( Real const *root, Child const &child, Real *into ) const
	{
		/*
		 * BLOSSOMING: the child's coefficient ( a0, a1, a2 ) is the root's
		 * blossom at a0 copies of its vertex 0, a1 of vertex 1 and a2 of
		 * vertex 2, each a point in the root's barycentric coordinates. Every
		 * reduction is a convex combination for a child inside the root, so
		 * this is as stable as de Casteljau itself.
		 */
		Real weights[ 3 ][ 3 ];
		for ( int v = 0; v < 3; ++v )
		{
			weights[ v ][ 0 ] = Real( 1 ) - child.x[ v ] - child.y[ v ];
			weights[ v ][ 1 ] = child.x[ v ];
			weights[ v ][ 2 ] = child.y[ v ];
		}
		std::array< Real, maximumCoefficients > work;
		for ( int a2 = 0; a2 <= n; ++a2 )
			for ( int a1 = 0; a1 + a2 <= n; ++a1 )
			{
				int const a0 = n - a1 - a2;
				std::copy( root, root + count, work.begin() );
				int d = n;
				for ( int k = 0; k < a0; ++k, --d )
					reduce( work.data(), d, weights[ 0 ][ 0 ], weights[ 0 ][ 1 ], weights[ 0 ][ 2 ] );
				for ( int k = 0; k < a1; ++k, --d )
					reduce( work.data(), d, weights[ 1 ][ 0 ], weights[ 1 ][ 1 ], weights[ 1 ][ 2 ] );
				for ( int k = 0; k < a2; ++k, --d )
					reduce( work.data(), d, weights[ 2 ][ 0 ], weights[ 2 ][ 1 ], weights[ 2 ][ 2 ] );
				into[ indexOf( n, a1, a2 ) ] = work[ 0 ];
			}
	}

	template< typename Real >
	void CutRule< Real >::uncutLeaf( Child const &child, bool inside, CutQuadrature< Real > &out ) const
	{
		Real const ax = child.x[ 1 ] - child.x[ 0 ];
		Real const ay = child.y[ 1 ] - child.y[ 0 ];
		Real const bx = child.x[ 2 ] - child.x[ 0 ];
		Real const by = child.y[ 2 ] - child.y[ 0 ];
		Real const determinant = ax*by - ay*bx;
		auto &into = inside ? out.inside : out.outside;
		for ( int g = 0; g < triangleRows; ++g )
		{
			Real const a = fullA[ static_cast< std::size_t >( g ) ];
			Real const b = fullB[ static_cast< std::size_t >( g ) ];
			into.push_back( { child.x[ 0 ] + ax*a + bx*b, child.y[ 0 ] + ay*a + by*b,
			                  triangleWeight[ static_cast< std::size_t >( g ) ]*determinant } );
		}
		// A child certified one-signed does not move with the polynomial.
		if ( out.motionCount > 0 )
		{
			auto &motion = inside ? out.insideMotion : out.outsideMotion;
			motion.resize( motion.size() + static_cast< std::size_t >( 3*out.motionCount*triangleRows ), Real( 0 ) );
		}
	}

	template< typename Real >
	bool CutRule< Real >::construct( Real const *root, Real const *local, Child const &child,
	                                 CutQuadrature< Real > &out ) const
	{
		/*
		 * ONE VALID CHILD: certify, reconstruct, decompose. False sends the
		 * child back to be refined, with nothing appended.
		 */
		int const corner[ 3 ] = { indexOf( n, 0, 0 ), indexOf( n, n, 0 ), indexOf( n, 0, n ) };
		bool const positive[ 3 ] = { local[ corner[ 0 ] ] > Real( 0 ),
		                             local[ corner[ 1 ] ] > Real( 0 ),
		                             local[ corner[ 2 ] ] > Real( 0 ) };
		int lone = -1;
		if ( positive[ 0 ] != positive[ 1 ] && positive[ 0 ] != positive[ 2 ] )
			lone = 0;
		else if ( positive[ 1 ] != positive[ 0 ] && positive[ 1 ] != positive[ 2 ] )
			lone = 1;
		else if ( positive[ 2 ] != positive[ 0 ] && positive[ 2 ] != positive[ 1 ] )
			lone = 2;
		if ( lone < 0 )
			return false;
		int const i1 = ( lone + 1 )%3;
		int const i2 = ( lone + 2 )%3;

		// Each edge at the lone corner cut exactly once, the third not at all.
		std::array< Real, maximumDegree + 1 > edge1;
		std::array< Real, maximumDegree + 1 > edge2;
		std::array< Real, maximumDegree + 1 > edge3;
		edgeOf( local, n, lone, i1, edge1.data() );
		edgeOf( local, n, lone, i2, edge2.data() );
		edgeOf( local, n, i1, i2, edge3.data() );
		if ( signChanges( edge1.data(), n + 1 ) != 1 || signChanges( edge2.data(), n + 1 ) != 1
		     || signChanges( edge3.data(), n + 1 ) != 0 )
			return false;

		// The local vertices.
		Real const vx[ 3 ] = { 0, 1, 0 };
		Real const vy[ 3 ] = { 0, 0, 1 };

		// The crossings, by the iteration on each edge's own polynomial.
		auto crossing = [ & ]( Real const *coefficientsOnEdge, Real &t ) -> bool
		{
			auto f = [ & ]( Real at, Real &derivative ) -> Real
			{
				return univariate( coefficientsOnEdge, n, at, derivative );
			};
			// Start from the linear interpolant's root.
			Real const f0 = coefficientsOnEdge[ 0 ];
			Real const f1 = coefficientsOnEdge[ n ];
			Real const start = f0/( f0 - f1 );
			return bracketedRoot< Real >( f, Real( 0 ), Real( 1 ), start, t, out.counts.levelSetEvaluations );
		};
		Real t1 = 0;
		Real t2 = 0;
		if ( !crossing( edge1.data(), t1 ) || !crossing( edge2.data(), t2 ) )
			return false;
		Real const ax = vx[ lone ] + t1*( vx[ i1 ] - vx[ lone ] );
		Real const ay = vy[ lone ] + t1*( vy[ i1 ] - vy[ lone ] );
		Real const bx = vx[ lone ] + t2*( vx[ i2 ] - vx[ lone ] );
		Real const by = vy[ lone ] + t2*( vy[ i2 ] - vy[ lone ] );

		// The map from this child's local frame to the root's.
		Real const mapAx = child.x[ 1 ] - child.x[ 0 ];
		Real const mapAy = child.y[ 1 ] - child.y[ 0 ];
		Real const mapBx = child.x[ 2 ] - child.x[ 0 ];
		Real const mapBy = child.y[ 2 ] - child.y[ 0 ];
		auto toRootX = [ & ]( Real x, Real y ) { return child.x[ 0 ] + mapAx*x + mapBx*y; };
		auto toRootY = [ & ]( Real x, Real y ) { return child.y[ 0 ] + mapAy*x + mapBy*y; };

		bool const loneInside = positive[ lone ];

		// R1: crossings closer than the floor are no cut; the child is the
		// other two corners' side, and the sliver at the lone corner is
		// dropped. Counted as a cut leaf, since the certificate says cut.
		{
			Real const dx = toRootX( bx, by ) - toRootX( ax, ay );
			Real const dy = toRootY( bx, by ) - toRootY( ax, ay );
			if ( std::sqrt( dx*dx + dy*dy ) < settings.chordFloor )
			{
				uncutLeaf( child, !loneInside, out );
				++out.counts.cutLeaves;
				return true;
			}
		}

		// The search direction: the chord's normal, as variant 13.
		Real const chordX = bx - ax;
		Real const chordY = by - ay;
		Real const chordLength = std::sqrt( chordX*chordX + chordY*chordY );
		Real const normalX = -chordY/chordLength;
		Real const normalY = chordX/chordLength;

		// The search lines meet the zero set once each if the derivative along
		// the normal is one-signed: its Bernstein coefficients, degree n - 1.
		{
			Real const w0 = -normalX - normalY;
			Real const w1 = normalX;
			Real const w2 = normalY;
			int sign = 0;
			for ( int l = 0; l < n; ++l )
				for ( int j = 0; j + l < n; ++j )
				{
					Real const value = w0*local[ indexOf( n, j, l ) ]
					                   + w1*local[ indexOf( n, j + 1, l ) ]
					                   + w2*local[ indexOf( n, j, l + 1 ) ];
					int const s = value > Real( 0 ) ? 1 : ( value < Real( 0 ) ? -1 : 0 );
					if ( s == 0 || ( sign != 0 && s != sign ) )
						return false;
					sign = s;
				}
		}

		// The interface nodes: equally spaced on the chord, then along the
		// normal to the zero set by eq. (3.1), bracketed by the triangle.
		std::array< Real, maximumOrder + 1 > nodeX;
		std::array< Real, maximumOrder + 1 > nodeY;
		nodeX[ 0 ] = ax;
		nodeY[ 0 ] = ay;
		nodeX[ static_cast< std::size_t >( m ) ] = bx;
		nodeY[ static_cast< std::size_t >( m ) ] = by;
		for ( int i = 1; i < m; ++i )
		{
			Real const fraction = Real( i )/Real( m );
			Real const cx = ax + fraction*chordX;
			Real const cy = ay + fraction*chordY;
			// The line cx + s N inside x >= 0, y >= 0, x + y <= 1.
			Real lo = -std::numeric_limits< Real >::infinity();
			Real hi = std::numeric_limits< Real >::infinity();
			auto clip = [ & ]( Real value, Real rate )
			{
				// value + s rate >= 0
				if ( rate > Real( 0 ) )
					lo = std::max( lo, -value/rate );
				else if ( rate < Real( 0 ) )
					hi = std::min( hi, -value/rate );
			};
			clip( cx, normalX );
			clip( cy, normalY );
			clip( Real( 1 ) - cx - cy, -normalX - normalY );
			if ( !( lo <= Real( 0 ) && hi >= Real( 0 ) ) )
				return false;
			auto f = [ & ]( Real s, Real &derivative ) -> Real
			{
				Real gx = 0;
				Real gy = 0;
				Real const value = casteljau( local, n, cx + s*normalX, cy + s*normalY, &gx, &gy );
				derivative = gx*normalX + gy*normalY;
				return value;
			};
			Real derivative = 0;
			Real const atLo = f( lo, derivative );
			Real const atHi = f( hi, derivative );
			out.counts.levelSetEvaluations += 2;
			if ( !( ( atLo > Real( 0 ) && atHi < Real( 0 ) ) || ( atLo < Real( 0 ) && atHi > Real( 0 ) ) ) )
				return false;
			Real s = 0;
			if ( !bracketedRoot< Real >( f, lo, hi, Real( 0 ), s, out.counts.levelSetEvaluations ) )
				return false;
			nodeX[ static_cast< std::size_t >( i ) ] = cx + s*normalX;
			nodeY[ static_cast< std::size_t >( i ) ] = cy + s*normalY;
		}

		// Everything from here is in the root's frame.
		std::array< Real, maximumOrder + 1 > curveX;
		std::array< Real, maximumOrder + 1 > curveY;
		for ( int i = 0; i <= m; ++i )
		{
			curveX[ static_cast< std::size_t >( i ) ] = toRootX( nodeX[ static_cast< std::size_t >( i ) ], nodeY[ static_cast< std::size_t >( i ) ] );
			curveY[ static_cast< std::size_t >( i ) ] = toRootY( nodeX[ static_cast< std::size_t >( i ) ], nodeY[ static_cast< std::size_t >( i ) ] );
		}
		Real const loneX = child.x[ lone ];
		Real const loneY = child.y[ lone ];

		std::size_t const insideBefore = out.inside.size();
		std::size_t const outsideBefore = out.outside.size();
		std::size_t const surfaceBefore = out.surface.size();
		std::size_t const insideMotionBefore = out.insideMotion.size();
		std::size_t const outsideMotionBefore = out.outsideMotion.size();
		std::size_t const surfaceMotionBefore = out.surfaceMotion.size();
		auto undo = [ & ]()
		{
			out.inside.resize( insideBefore );
			out.outside.resize( outsideBefore );
			out.surface.resize( surfaceBefore );
			out.insideMotion.resize( insideMotionBefore );
			out.outsideMotion.resize( outsideMotionBefore );
			out.surfaceMotion.resize( surfaceMotionBefore );
			++out.counts.interfaceRefinements;
			return false;
		};

		/*
		 * THE RULE'S OWN DERIVATIVE (CutQuadrature::motionCount): each
		 * interface node's motion against each coefficient c_k of the root
		 * polynomial phi, by the implicit function theorem on the equation
		 * that placed it. phi is linear in c, d phi/d c_k = B_k, the
		 * Bernstein basis function, so
		 *
		 *   a crossing A = L + t e on the edge e from the lone corner L,
		 *   phi( A ) = 0:
		 *       d t = - B( A ) . d c/( grad phi . e );
		 *   an inner node X = C + s N, C = A + ( i/m ) D, D = B - A, N = perp( D )/|D|
		 *   the chord's unit normal, phi( X ) = 0:
		 *       d s = - ( B( X ) . d c + grad phi . ( d C + s d N ) )/( grad phi . N ),
		 *       d N = ( perp( d D ) - N ( D . d D )/|D| )/|D|,
		 *
		 * all in the child's frame, where the gradient is M^T grad phi, M
		 * the child's map, and each node's motion M d X in the root's. Every
		 * point and weight of the sub-elements is then a polynomial in the
		 * nodes, differentiated through the same tables that place it.
		 */
		int const motionCount = out.motionCount;
		std::array< Real, ( maximumOrder + 1 )*maximumCoefficients > curveMotionX{};
		std::array< Real, ( maximumOrder + 1 )*maximumCoefficients > curveMotionY{};
		if ( motionCount > 0 )
		{
			std::array< Real, maximumCoefficients > basis;
			// The root polynomial's gradient in the child's frame at a local point.
			auto localGradient = [ & ]( Real lx, Real ly, Real &gx, Real &gy )
			{
				Real rx = 0;
				Real ry = 0;
				casteljau( root, n, toRootX( lx, ly ), toRootY( lx, ly ), &rx, &ry );
				gx = mapAx*rx + mapAy*ry;
				gy = mapBx*rx + mapBy*ry;
			};
			std::array< std::array< Real, maximumCoefficients >, 2 > crossingX{};
			std::array< std::array< Real, maximumCoefficients >, 2 > crossingY{};
			auto crossingMotion = [ & ]( Real lx, Real ly, Real ex, Real ey, std::size_t which )
			{
				bernsteinValues( n, toRootX( lx, ly ), toRootY( lx, ly ), basis.data() );
				Real gx = 0;
				Real gy = 0;
				localGradient( lx, ly, gx, gy );
				Real const slope = gx*ex + gy*ey;
				for ( int k = 0; k < motionCount; ++k )
				{
					std::size_t const kk = static_cast< std::size_t >( k );
					Real const dt = -basis[ kk ]/slope;
					crossingX[ which ][ kk ] = dt*ex;
					crossingY[ which ][ kk ] = dt*ey;
				}
			};
			crossingMotion( ax, ay, vx[ i1 ] - vx[ lone ], vy[ i1 ] - vy[ lone ], 0 );
			crossingMotion( bx, by, vx[ i2 ] - vx[ lone ], vy[ i2 ] - vy[ lone ], 1 );
			auto store = [ & ]( int node, int k, Real dx, Real dy )
			{
				std::size_t const at = static_cast< std::size_t >( node*motionCount + k );
				curveMotionX[ at ] = mapAx*dx + mapBx*dy;
				curveMotionY[ at ] = mapAy*dx + mapBy*dy;
			};
			for ( int k = 0; k < motionCount; ++k )
			{
				std::size_t const kk = static_cast< std::size_t >( k );
				store( 0, k, crossingX[ 0 ][ kk ], crossingY[ 0 ][ kk ] );
				store( m, k, crossingX[ 1 ][ kk ], crossingY[ 1 ][ kk ] );
			}
			for ( int i = 1; i < m; ++i )
			{
				std::size_t const node = static_cast< std::size_t >( i );
				Real const fraction = Real( i )/Real( m );
				Real const cx = ax + fraction*chordX;
				Real const cy = ay + fraction*chordY;
				Real const s = ( nodeX[ node ] - cx )*normalX + ( nodeY[ node ] - cy )*normalY;
				bernsteinValues( n, toRootX( nodeX[ node ], nodeY[ node ] ), toRootY( nodeX[ node ], nodeY[ node ] ),
				                 basis.data() );
				Real gx = 0;
				Real gy = 0;
				localGradient( nodeX[ node ], nodeY[ node ], gx, gy );
				Real const across = gx*normalX + gy*normalY;
				for ( int k = 0; k < motionCount; ++k )
				{
					std::size_t const kk = static_cast< std::size_t >( k );
					Real const dDx = crossingX[ 1 ][ kk ] - crossingX[ 0 ][ kk ];
					Real const dDy = crossingY[ 1 ][ kk ] - crossingY[ 0 ][ kk ];
					Real const along = ( chordX*dDx + chordY*dDy )/chordLength;
					Real const dNx = ( -dDy - normalX*along )/chordLength;
					Real const dNy = ( dDx - normalY*along )/chordLength;
					Real const dCx = crossingX[ 0 ][ kk ] + fraction*dDx;
					Real const dCy = crossingY[ 0 ][ kk ] + fraction*dDy;
					Real const ds = -( basis[ kk ] + gx*( dCx + s*dNx ) + gy*( dCy + s*dNy ) )/across;
					store( i, k, dCx + ds*normalX + s*dNx, dCy + ds*normalY + s*dNy );
				}
			}
		}
		// One point's motion from its map's controls: @a position, @a da and
		// @a db the map's rows at the point, @a control( c ) the interface
		// node control c is, or -1 for a fixed corner; appended to @a motion.
		auto pointMotion = [ & ]( Real const *position, Real const *da, Real const *db, int controls,
		                          auto const &control, Real xa, Real ya, Real xb, Real yb, Real weight,
		                          std::vector< Real > &motion )
		{
			std::size_t const base = motion.size();
			motion.resize( base + static_cast< std::size_t >( 3*motionCount ), Real( 0 ) );
			Real *const dx = motion.data() + base;
			Real *const dy = dx + motionCount;
			Real *const dw = dy + motionCount;
			for ( int k = 0; k < motionCount; ++k )
			{
				Real px = 0, py = 0, pxa = 0, pya = 0, pxb = 0, pyb = 0;
				for ( int c = 0; c < controls; ++c )
				{
					int const node = control( c );
					if ( node < 0 )
						continue;
					std::size_t const at = static_cast< std::size_t >( node*motionCount + k );
					Real const mx = curveMotionX[ at ];
					Real const my = curveMotionY[ at ];
					px += position[ c ]*mx;
					py += position[ c ]*my;
					pxa += da[ c ]*mx;
					pya += da[ c ]*my;
					pxb += db[ c ]*mx;
					pyb += db[ c ]*my;
				}
				dx[ k ] = px;
				dy[ k ] = py;
				dw[ k ] = weight*( pxa*yb + xa*pyb - pxb*ya - xb*pya );
			}
		};


		// The surface rule, and R5 on it.
		bool const checkInterface = std::isfinite( settings.interfaceTolerance );
		for ( int g = 0; g < p; ++g )
		{
			Real x = 0, y = 0, tx = 0, ty = 0;
			for ( int i = 0; i <= m; ++i )
			{
				Real const value = curveValue[ static_cast< std::size_t >( g*( m + 1 ) + i ) ];
				Real const derivative = curveDerivative[ static_cast< std::size_t >( g*( m + 1 ) + i ) ];
				x += value*curveX[ static_cast< std::size_t >( i ) ];
				y += value*curveY[ static_cast< std::size_t >( i ) ];
				tx += derivative*curveX[ static_cast< std::size_t >( i ) ];
				ty += derivative*curveY[ static_cast< std::size_t >( i ) ];
			}
			Real const speed = std::sqrt( tx*tx + ty*ty );
			if ( !( speed > Real( 0 ) ) )
				return undo();
			if ( checkInterface )
			{
				Real gx = 0, gy = 0;
				Real const value = casteljau( root, n, x, y, &gx, &gy );
				++out.counts.levelSetEvaluations;
				Real const gradient = std::sqrt( gx*gx + gy*gy );
				if ( !( std::abs( value ) <= settings.interfaceTolerance*gradient ) )
					return undo();
			}
			// Along A to B the lone corner is on the left (the sub-triangle
			// L, A, B is counter-clockwise), so ( -ty, tx ) points at it.
			Real nx = -ty/speed;
			Real ny = tx/speed;
			if ( !loneInside )
			{
				nx = -nx;
				ny = -ny;
			}
			out.surface.push_back( { x, y, curveWeight[ static_cast< std::size_t >( g ) ]*speed, nx, ny } );
			// The point moves with the curve's nodes, and its weight with the
			// curve's speed there: d w = w_g ( t . d t )/|t|.
			if ( motionCount > 0 )
			{
				std::size_t const base = out.surfaceMotion.size();
				out.surfaceMotion.resize( base + static_cast< std::size_t >( 3*motionCount ), Real( 0 ) );
				Real *const dx = out.surfaceMotion.data() + base;
				Real *const dy = dx + motionCount;
				Real *const dw = dy + motionCount;
				for ( int k = 0; k < motionCount; ++k )
				{
					Real px = 0, py = 0, ptx = 0, pty = 0;
					for ( int i = 0; i <= m; ++i )
					{
						std::size_t const at = static_cast< std::size_t >( i*motionCount + k );
						Real const value = curveValue[ static_cast< std::size_t >( g*( m + 1 ) + i ) ];
						Real const derivative = curveDerivative[ static_cast< std::size_t >( g*( m + 1 ) + i ) ];
						px += value*curveMotionX[ at ];
						py += value*curveMotionY[ at ];
						ptx += derivative*curveMotionX[ at ];
						pty += derivative*curveMotionY[ at ];
					}
					dx[ k ] = px;
					dy[ k ] = py;
					dw[ k ] = curveWeight[ static_cast< std::size_t >( g ) ]*( tx*ptx + ty*pty )/speed;
				}
			}
		}

		// The sub-triangle L, A, B: control [ L, X_0 .. X_m ].
		{
			int const controls = m + 2;
			auto &into = loneInside ? out.inside : out.outside;
			for ( int g = 0; g < triangleRows; ++g )
			{
				Real x = 0, y = 0, xa = 0, ya = 0, xb = 0, yb = 0;
				for ( int c = 0; c < controls; ++c )
				{
					Real const px = c == 0 ? loneX : curveX[ static_cast< std::size_t >( c - 1 ) ];
					Real const py = c == 0 ? loneY : curveY[ static_cast< std::size_t >( c - 1 ) ];
					std::size_t const at = static_cast< std::size_t >( g*controls + c );
					x += trianglePosition[ at ]*px;
					y += trianglePosition[ at ]*py;
					xa += triangleDa[ at ]*px;
					ya += triangleDa[ at ]*py;
					xb += triangleDb[ at ]*px;
					yb += triangleDb[ at ]*py;
				}
				Real const determinant = xa*yb - xb*ya;
				if ( !( determinant > Real( 0 ) ) )
					return undo();
				into.push_back( { x, y, triangleWeight[ static_cast< std::size_t >( g ) ]*determinant } );
				if ( motionCount > 0 )
				{
					std::size_t const at = static_cast< std::size_t >( g*controls );
					pointMotion( &trianglePosition[ at ], &triangleDa[ at ], &triangleDb[ at ], controls,
					             []( int c ) { return c - 1; }, xa, ya, xb, yb,
					             triangleWeight[ static_cast< std::size_t >( g ) ],
					             loneInside ? out.insideMotion : out.outsideMotion );
				}
			}
		}

		// The sub-quadrilateral i1, i2, B, A: control [ P1, P2, Y_0 .. Y_m ]
		// with Y the curve from B back to A.
		{
			int const controls = m + 3;
			auto &into = loneInside ? out.outside : out.inside;
			Real const p1x = child.x[ i1 ];
			Real const p1y = child.y[ i1 ];
			Real const p2x = child.x[ i2 ];
			Real const p2y = child.y[ i2 ];
			for ( int g = 0; g < quadRows; ++g )
			{
				Real x = 0, y = 0, xa = 0, ya = 0, xb = 0, yb = 0;
				for ( int c = 0; c < controls; ++c )
				{
					Real px = 0;
					Real py = 0;
					if ( c == 0 )
					{
						px = p1x;
						py = p1y;
					}
					else if ( c == 1 )
					{
						px = p2x;
						py = p2y;
					}
					else
					{
						px = curveX[ static_cast< std::size_t >( m - ( c - 2 ) ) ];
						py = curveY[ static_cast< std::size_t >( m - ( c - 2 ) ) ];
					}
					std::size_t const at = static_cast< std::size_t >( g*controls + c );
					x += quadPosition[ at ]*px;
					y += quadPosition[ at ]*py;
					xa += quadDa[ at ]*px;
					ya += quadDa[ at ]*py;
					xb += quadDb[ at ]*px;
					yb += quadDb[ at ]*py;
				}
				Real const determinant = xa*yb - xb*ya;
				if ( !( determinant > Real( 0 ) ) )
					return undo();
				into.push_back( { x, y, quadWeight[ static_cast< std::size_t >( g ) ]*determinant } );
				if ( motionCount > 0 )
				{
					std::size_t const at = static_cast< std::size_t >( g*controls );
					pointMotion( &quadPosition[ at ], &quadDa[ at ], &quadDb[ at ], controls,
					             [ this ]( int c ) { return c < 2 ? -1 : m - ( c - 2 ); }, xa, ya, xb, yb,
					             quadWeight[ static_cast< std::size_t >( g ) ],
					             loneInside ? out.outsideMotion : out.insideMotion );
				}
			}
		}

		++out.counts.cutLeaves;
		return true;
	}

	template< typename Real >
	void CutRule< Real >::snapLevelSet( Real *c, Real snap, CutRuleCounts &counts ) const
	{
		int const corners[ 3 ] = { indexOf( n, 0, 0 ), indexOf( n, n, 0 ), indexOf( n, 0, n ) };
		// Against the child's own scale: deep in a refinement every
		// coefficient is small against the root's, and a small closed curve
		// there is R2's, not an edge on the level set.
		Real local = 0;
		for ( int k = 0; k < count; ++k )
			local = std::max( local, std::abs( c[ k ] ) );
		Real const edgeSnap = settings.vertexSnap*local;
		auto edgeIndex = [ & ]( int side, int t )
		{
			return side == 0 ? indexOf( n, n - t, t ) : ( side == 1 ? indexOf( n, 0, n - t ) : indexOf( n, t, 0 ) );
		};
		std::array< bool, 3 > whole{ false, false, false };
		for ( int side = 0; side < 3; ++side )
		{
			whole[ static_cast< std::size_t >( side ) ] = true;
			for ( int t = 0; t <= n && whole[ static_cast< std::size_t >( side ) ]; ++t )
				whole[ static_cast< std::size_t >( side ) ] = std::abs( c[ edgeIndex( side, t ) ] ) <= edgeSnap;
		}
		if ( whole[ 0 ] || whole[ 1 ] || whole[ 2 ] )
		{
			// The edge has no area: it takes the sign the rest of the child
			// has where that is one sign, so the child is one-signed and not
			// a sliver; outside where the rest is mixed.
			std::vector< bool > onEdge( static_cast< std::size_t >( count ), false );
			for ( int side = 0; side < 3; ++side )
				if ( whole[ static_cast< std::size_t >( side ) ] )
					for ( int t = 0; t <= n; ++t )
						onEdge[ static_cast< std::size_t >( edgeIndex( side, t ) ) ] = true;
			bool restPositive = true;
			bool any = false;
			for ( int k = 0; k < count; ++k )
				if ( !onEdge[ static_cast< std::size_t >( k ) ] )
				{
					any = true;
					restPositive = restPositive && c[ k ] > Real( 0 );
				}
			Real const value = any && restPositive ? Real( 2 )*std::max( snap, edgeSnap ) : -snap;
			for ( int k = 0; k < count; ++k )
				if ( onEdge[ static_cast< std::size_t >( k ) ] )
					c[ k ] = value;
			++counts.snappedEdges;
		}
		for ( int corner : corners )
			if ( std::abs( c[ corner ] ) <= snap )
			{
				c[ corner ] = -snap;
				++counts.snappedCorners;
			}
	}

	template< typename Real >
	CutClass CutRule< Real >::run( Real const *coefficients, CutQuadrature< Real > *out,
	                               bool stopAtRefinement ) const
	{
		std::array< Real, maximumCoefficients > root;
		std::copy( coefficients, coefficients + count, root.begin() );

		CutRuleCounts counts;
		Real scale = 0;
		bool finite = true;
		for ( int k = 0; k < count; ++k )
		{
			if ( !std::isfinite( root[ static_cast< std::size_t >( k ) ] ) )
				finite = false;
			scale = std::max( scale, std::abs( root[ static_cast< std::size_t >( k ) ] ) );
		}

		Child const whole{ { 0, 1, 0 }, { 0, 0, 1 }, 0 };
		if ( !finite || !( scale > Real( 0 ) ) )
		{
			// No level set to speak of: nothing is strictly positive.
			if ( out )
				uncutLeaf( whole, false, *out );
			return CutClass::Outside;
		}

		int const corners[ 3 ] = { indexOf( n, 0, 0 ), indexOf( n, n, 0 ), indexOf( n, 0, n ) };
		Real const snap = settings.vertexSnap*scale;
		/*
		 * R1: A CORNER WITHIN THE SNAP IS OUTSIDE, AND AN EDGE WITHIN IT WHOLE
		 * IS NOT A CUT. A level set that vanishes along an edge -- psi_h =
		 * psi_b on a Dirichlet edge, from a projected start whose nodal values
		 * there are exactly the boundary's -- has every coefficient of that
		 * edge zero in every child touching it, so no child along it is ever
		 * one-signed and the refinement follows the edge to the depth cap:
		 * 2^24 children, which exhausts memory; and snapped outside alone, the
		 * child is a sliver of width 45 epsilon along it, which the
		 * construction refuses all the way down. An edge has no area, so it
		 * takes the sign of the rest of the child where that is one sign,
		 * and is outside otherwise -- measured against the child's own
		 * coefficients, since a small closed curve deep in a refinement is
		 * small against the root's everywhere. An edge with any coefficient
		 * off zero is left alone: a tangency is R3's. snapLevelSet().
		 */
		auto snapCorners = [ & ]( Real *c ) { snapLevelSet( c, snap, counts ); };
		snapCorners( root.data() );

		bool anyInside = false;
		bool anyOutside = false;
		bool anyCut = false;

		std::vector< Child > stack;
		stack.reserve( 64 );
		stack.push_back( whole );
		std::array< Real, maximumCoefficients > local;

		while ( !stack.empty() )
		{
			Child const child = stack.back();
			stack.pop_back();
			counts.deepest = std::max( counts.deepest, child.depth );

			if ( child.depth == 0 )
				local = root;
			else
			{
				childCoefficients( root.data(), child, local.data() );
				snapCorners( local.data() );
			}

			bool allPositive = true;
			bool allNegative = true;
			Real sum = 0;
			for ( int k = 0; k < count; ++k )
			{
				Real const value = local[ static_cast< std::size_t >( k ) ];
				allPositive = allPositive && value > Real( 0 );
				allNegative = allNegative && value < Real( 0 );
				sum += value;
			}

			if ( allPositive || allNegative )
			{
				anyInside = anyInside || allPositive;
				anyOutside = anyOutside || allNegative;
				++counts.uncutLeaves;
				if ( out )
					uncutLeaf( child, allPositive, *out );
				continue;
			}

			bool const cornersDiffer
				= ( local[ static_cast< std::size_t >( corners[ 0 ] ) ] > Real( 0 ) )
				      != ( local[ static_cast< std::size_t >( corners[ 1 ] ) ] > Real( 0 ) )
				  || ( local[ static_cast< std::size_t >( corners[ 0 ] ) ] > Real( 0 ) )
				      != ( local[ static_cast< std::size_t >( corners[ 2 ] ) ] > Real( 0 ) );

			if ( !out && cornersDiffer )
			{
				// The certificate alone: a sign change between corners is a cut.
				anyCut = true;
				break;
			}

			if ( out && cornersDiffer && construct( root.data(), local.data(), child, *out ) )
			{
				anyCut = true;
				continue;
			}
			// The ladder's trial: the interface wants refining, so this order
			// is not the element's.
			if ( stopAtRefinement && out && out->counts.interfaceRefinements > 0 )
				return CutClass::Cut;

			if ( child.depth >= settings.maximumDepth )
			{
				// R3: the mean's sign, and the child counts as cut -- at a
				// point. Past the bound the cap is following a curve.
				if ( ++counts.capped > settings.maximumCapped )
					throw CutRuleRefusal(
						"meq::CutRule: R3 stopped more than " + std::to_string( settings.maximumCapped )
						+ " children at the depth cap " + std::to_string( settings.maximumDepth )
						+ ": the level set touches zero along a curve (a double root: psi_h - psi_b one-signed with "
						"a ridge at zero along an arc), which the refinement would follow with 2^depth children and "
						"which has no zero set to integrate to. A label tangent to psi_h along a curve has no cut "
						"rule; the iterate that put it there is a start or a step to change (CutRuleOptions::"
						"maximumCapped)" );
				anyCut = true;
				if ( out )
					uncutLeaf( child, sum > Real( 0 ), *out );
				continue;
			}

			// Refine: the four midpoint children, each counter-clockwise.
			++counts.subdivisions;
			Real const mx[ 3 ] = { Real( 0.5 )*( child.x[ 0 ] + child.x[ 1 ] ),
			                       Real( 0.5 )*( child.x[ 1 ] + child.x[ 2 ] ),
			                       Real( 0.5 )*( child.x[ 2 ] + child.x[ 0 ] ) };
			Real const my[ 3 ] = { Real( 0.5 )*( child.y[ 0 ] + child.y[ 1 ] ),
			                       Real( 0.5 )*( child.y[ 1 ] + child.y[ 2 ] ),
			                       Real( 0.5 )*( child.y[ 2 ] + child.y[ 0 ] ) };
			int const depth = child.depth + 1;
			stack.push_back( { { child.x[ 0 ], mx[ 0 ], mx[ 2 ] }, { child.y[ 0 ], my[ 0 ], my[ 2 ] }, depth } );
			stack.push_back( { { mx[ 0 ], child.x[ 1 ], mx[ 1 ] }, { my[ 0 ], child.y[ 1 ], my[ 1 ] }, depth } );
			stack.push_back( { { mx[ 2 ], mx[ 1 ], child.x[ 2 ] }, { my[ 2 ], my[ 1 ], child.y[ 2 ] }, depth } );
			stack.push_back( { { mx[ 0 ], mx[ 1 ], mx[ 2 ] }, { my[ 0 ], my[ 1 ], my[ 2 ] }, depth } );
		}

		CutClass classification = CutClass::Outside;
		if ( anyCut || ( anyInside && anyOutside ) )
			classification = CutClass::Cut;
		else if ( anyInside )
			classification = CutClass::Inside;

		if ( out )
		{
			int const evaluations = out->counts.levelSetEvaluations;
			int const refinements = out->counts.interfaceRefinements;
			int const cutLeaves = out->counts.cutLeaves;
			out->counts = counts;
			out->counts.levelSetEvaluations = evaluations;
			out->counts.interfaceRefinements = refinements;
			out->counts.cutLeaves = cutLeaves;
			out->classification = classification;
		}
		return classification;
	}

	template< typename Real >
	int CutRule< Real >::boundaryCrossings( Real const *coefficients ) const
	{
		/*
		 * THE SIGN CHANGES ALONG EACH EDGE, from the edge's own Bernstein
		 * coefficients after R1, as run() sees the element: Descartes' rule
		 * in Bernstein form bounds the roots in ( 0, 1 ) by the coefficients'
		 * sign changes with the same parity, so none is none and one is
		 * exactly one; more is halved by de Casteljau until each piece says
		 * none or one, or is shorter than chordFloor, where the change between
		 * its ends decides (two crossings closer than the floor are no cut,
		 * R1). "Positive" is > 0 throughout, so a zero is outside, as a
		 * snapped corner is.
		 */
		std::array< Real, maximumCoefficients > root;
		std::copy( coefficients, coefficients + count, root.begin() );
		Real scale = 0;
		for ( int k = 0; k < count; ++k )
		{
			if ( !std::isfinite( root[ static_cast< std::size_t >( k ) ] ) )
				return 0;
			scale = std::max( scale, std::abs( root[ static_cast< std::size_t >( k ) ] ) );
		}
		if ( !( scale > Real( 0 ) ) )
			return 0;
		CutRuleCounts unused;
		snapLevelSet( root.data(), settings.vertexSnap*scale, unused );

		struct Piece
		{
			std::array< Real, maximumDegree + 1 > c;
			Real length;
		};
		auto changes = [ & ]( Real const *c )
		{
			int v = 0;
			for ( int q = 1; q <= n; ++q )
				if ( ( c[ q ] > Real( 0 ) ) != ( c[ q - 1 ] > Real( 0 ) ) )
					++v;
			return v;
		};
		int total = 0;
		int const from[ 3 ] = { 0, 1, 2 };
		int const to[ 3 ] = { 1, 2, 0 };
		std::vector< Piece > stack;
		for ( int side = 0; side < 3; ++side )
		{
			Piece whole;
			whole.length = Real( 1 );
			edgeOf( root.data(), n, from[ side ], to[ side ], whole.c.data() );
			stack.assign( 1, whole );
			while ( !stack.empty() )
			{
				Piece const piece = stack.back();
				stack.pop_back();
				int const v = changes( piece.c.data() );
				if ( v <= 1 )
				{
					total += v;
					continue;
				}
				if ( piece.length < settings.chordFloor )
				{
					total += ( piece.c[ 0 ] > Real( 0 ) ) != ( piece.c[ static_cast< std::size_t >( n ) ] > Real( 0 ) )
					         ? 1 : 0;
					continue;
				}
				// de Casteljau at one half: the left half's coefficients are
				// the triangle's left side, the right half's its right side.
				Piece left;
				Piece right;
				left.length = right.length = Real( 0.5 )*piece.length;
				std::array< Real, maximumDegree + 1 > work = piece.c;
				left.c[ 0 ] = work[ 0 ];
				right.c[ static_cast< std::size_t >( n ) ] = work[ static_cast< std::size_t >( n ) ];
				for ( int level = 1; level <= n; ++level )
				{
					for ( int q = 0; q + level <= n; ++q )
						work[ static_cast< std::size_t >( q ) ]
							= Real( 0.5 )*( work[ static_cast< std::size_t >( q ) ]
							                + work[ static_cast< std::size_t >( q + 1 ) ] );
					left.c[ static_cast< std::size_t >( level ) ] = work[ 0 ];
					right.c[ static_cast< std::size_t >( n - level ) ] = work[ static_cast< std::size_t >( n - level ) ];
				}
				stack.push_back( left );
				stack.push_back( right );
			}
		}
		return total;
	}

	template< typename Real >
	CutClass CutRule< Real >::classify( Real const *coefficients ) const
	{
		return run( coefficients, nullptr );
	}

	template< typename Real >
	CutClass CutRule< Real >::build( Real const *coefficients, CutQuadrature< Real > &out, bool motion ) const
	{
		out.inside.clear();
		out.outside.clear();
		out.surface.clear();
		out.insideMotion.clear();
		out.outsideMotion.clear();
		out.surfaceMotion.clear();
		out.motionCount = motion ? count : 0;
		out.counts = CutRuleCounts();
		return run( coefficients, &out );
	}

	template< typename Real >
	bool CutRule< Real >::buildUnrefined( Real const *coefficients, CutQuadrature< Real > &out, bool motion ) const
	{
		out.inside.clear();
		out.outside.clear();
		out.surface.clear();
		out.insideMotion.clear();
		out.outsideMotion.clear();
		out.surfaceMotion.clear();
		out.motionCount = motion ? count : 0;
		out.counts = CutRuleCounts();
		run( coefficients, &out, true );
		return out.counts.interfaceRefinements == 0;
	}

	template< typename Real >
	CutTables< Real > CutRule< Real >::tables() const
	{
		CutTables< Real > t{};
		t.degree = n;
		t.count = count;
		t.order = m;
		t.gauss = p;
		t.rows = triangleRows;
		t.maximumDepth = settings.maximumDepth;
		t.vertexSnap = settings.vertexSnap;
		t.chordFloor = settings.chordFloor;
		t.interfaceTolerance = settings.interfaceTolerance;
		t.checkInterface = std::isfinite( settings.interfaceTolerance ) ? 1 : 0;
		t.stopAtRefinement = 0;
		t.latticeInverse = latticeInverse.data();
		t.curveValue = curveValue.data();
		t.curveDerivative = curveDerivative.data();
		t.curveWeight = curveWeight.data();
		t.trianglePosition = trianglePosition.data();
		t.triangleDa = triangleDa.data();
		t.triangleDb = triangleDb.data();
		t.triangleWeight = triangleWeight.data();
		t.quadPosition = quadPosition.data();
		t.quadDa = quadDa.data();
		t.quadDb = quadDb.data();
		t.quadWeight = quadWeight.data();
		t.fullA = fullA.data();
		t.fullB = fullB.data();
		return t;
	}

	template struct CutRuleOptions< double >;
	template struct CutRuleOptions< float >;
	template class CutRule< double >;
	template class CutRule< float >;
}
