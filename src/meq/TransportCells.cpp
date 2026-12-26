#include "TransportCells.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>

namespace meq
{
	namespace
	{
		using Chebyshev = std::array<double, transportMaxNodes + 1>;

		/// T_m( t ), m = 0 .. count - 1.
		void chebyshev( double t, std::size_t count, double *value )
		{
			for ( std::size_t m = 0; m < count; ++m )
				value[ m ] = m == 0 ? 1.0 : m == 1 ? t : 2.0*t*value[ m - 1 ] - value[ m - 2 ];
		}

		/// T_m'( t ) = m U_{m-1}( t ), m = 0 .. count - 1.
		void chebyshevSlope( double t, std::size_t count, double *slope )
		{
			double before = 0.0, second = 1.0;
			for ( std::size_t m = 0; m < count; ++m )
			{
				slope[ m ] = static_cast<double>( m )*before;
				if ( m > 0 )
				{
					double const next = 2.0*t*second - before;
					before = second;
					second = next;
				}
				else
				{
					before = 1.0;
					second = 2.0*t;
				}
			}
		}
	}

	TransportCells::TransportCells( std::vector<double> faces, int degree )
		: faceList( std::move( faces ) )
	{
		if ( faceList.size() < 2 )
			throw std::invalid_argument( "meq::TransportCells: at least two faces are needed" );
		for ( std::size_t i = 0; i < faceList.size(); ++i )
			if ( !std::isfinite( faceList[ i ] ) || ( i > 0 && !( faceList[ i ] > faceList[ i - 1 ] ) ) )
				throw std::invalid_argument( "meq::TransportCells: the faces must be finite and increasing, and face "
				                             + std::to_string( i ) + " is not" );
		if ( degree < 0 || static_cast<std::size_t>( degree ) >= transportMaxNodes )
			throw std::invalid_argument( "meq::TransportCells: the degree must be 0 to " + std::to_string( transportMaxNodes - 1 ) );

		std::size_t const count = static_cast<std::size_t>( degree ) + 1;
		std::vector<double> reference( count );
		for ( std::size_t j = 0; j < count; ++j )
			reference[ j ] = -std::cos( ( static_cast<double>( j ) + 0.5 )*std::numbers::pi/static_cast<double>( count ) );
		if ( count%2 == 1 )
			reference[ count/2 ] = 0.0;
		for ( std::size_t c = 0; c + 1 < faceList.size(); ++c )
			for ( double const t : reference )
				nodeList.push_back( 0.5*( faceList[ c ] + faceList[ c + 1 ] ) + 0.5*( faceList[ c + 1 ] - faceList[ c ] )*t );

		// The nodes are T_count's zeros, on which the T_m are orthogonal: l_i =
		// ( 1/count ) sum_m ( 2 - delta_m0 ) T_m( t_i ) T_m.
		lagrange.assign( count*count, 0.0 );
		antiderivative.assign( count*( count + 1 ), 0.0 );
		meanWeights.assign( count, 0.0 );
		std::vector<double> atNode( count );
		for ( std::size_t i = 0; i < count; ++i )
		{
			chebyshev( reference[ i ], count, atNode.data() );
			double *const row = lagrange.data() + i*count;
			double *const integral = antiderivative.data() + i*( count + 1 );
			for ( std::size_t m = 0; m < count; ++m )
			{
				double const order = static_cast<double>( m );
				row[ m ] = ( m == 0 ? 1.0 : 2.0 )/static_cast<double>( count )*atNode[ m ];
				// int T_0 = T_1, int T_1 = T_2/4, and beyond
				// int T_m = T_{m+1}/( 2( m + 1 ) ) - T_{m-1}/( 2( m - 1 ) ).
				integral[ m + 1 ] += row[ m ]*( m == 0 ? 1.0 : 0.5/( order + 1.0 ) );
				if ( m > 1 )
					integral[ m - 1 ] -= row[ m ]*0.5/( order - 1.0 );
				// Half of int T_m over [ -1, 1 ]: 1/( 1 - m^2 ) for m even.
				if ( m%2 == 0 )
					meanWeights[ i ] += row[ m ]/( 1.0 - order*order );
			}
		}
		std::vector<double> up( count + 1 );
		for ( std::size_t i = 0; i < count; ++i )
		{
			double *const integral = antiderivative.data() + i*( count + 1 );
			integral[ 0 ] = 0.0;
			double sum = 0.0;
			for ( std::size_t j = 0; j < count; ++j )
			{
				chebyshev( reference[ j ], count + 1, up.data() );
				for ( std::size_t m = 0; m <= count; ++m )
					sum += meanWeights[ j ]*integral[ m ]*up[ m ];
			}
			integral[ 0 ] = -sum;
		}
	}

	std::size_t TransportCells::cell( double psiN ) const
	{
		auto const above = std::upper_bound( faceList.begin() + 1, faceList.end() - 1, psiN );
		return static_cast<std::size_t>( above - faceList.begin() ) - 1;
	}

	TransportCells::Weights TransportCells::weights( std::size_t cell, double psiN ) const
	{
		std::size_t const count = meanWeights.size();
		double const half = 0.5*( faceList[ cell + 1 ] - faceList[ cell ] );
		double const t = ( psiN - 0.5*( faceList[ cell ] + faceList[ cell + 1 ] ) )/half;
		Chebyshev value, slope;
		chebyshev( t, count + 1, value.data() );
		chebyshevSlope( t, count, slope.data() );
		Weights out{};
		for ( std::size_t i = 0; i < count; ++i )
		{
			double const *const row = lagrange.data() + i*count;
			double const *const integral = antiderivative.data() + i*( count + 1 );
			double a = integral[ count ]*value[ count ], b = 0.0, c = 0.0;
			for ( std::size_t m = 0; m < count; ++m )
			{
				a += integral[ m ]*value[ m ];
				b += row[ m ]*value[ m ];
				c += row[ m ]*slope[ m ];
			}
			out.value[ i ] = half*a;
			out.slope[ i ] = b;
			out.curvature[ i ] = c/half;
		}
		return out;
	}

	CellwiseValue TransportCells::evaluate( NodalProfile const &profile, double psiN ) const
	{
		if ( profile.value.size() != nodeCount() || profile.slope.size() != nodeCount() )
			throw std::invalid_argument( "meq::TransportCells::evaluate: one value and one slope a node are needed" );
		std::size_t const count = meanWeights.size(), where = cell( psiN );
		Weights const at = weights( where, psiN );
		double const *const v = profile.value.data() + where*count, *const s = profile.slope.data() + where*count;
		CellwiseValue out;
		for ( std::size_t j = 0; j < count; ++j )
		{
			out.value += meanWeights[ j ]*v[ j ] + at.value[ j ]*s[ j ];
			out.slope += at.slope[ j ]*s[ j ];
			out.curvature += at.curvature[ j ]*s[ j ];
		}
		return out;
	}

	void TransportCells::misses( std::size_t cell, double const *values, double const *slopes, double *miss ) const
	{
		std::size_t const count = meanWeights.size();
		double mean = 0.0;
		for ( std::size_t j = 0; j < count; ++j )
			mean += meanWeights[ j ]*values[ j ];
		for ( std::size_t j = 0; j < count; ++j )
		{
			Weights const at = weights( cell, nodeList[ cell*count + j ] );
			miss[ j ] = mean - values[ j ];
			for ( std::size_t i = 0; i < count; ++i )
				miss[ j ] += at.value[ i ]*slopes[ i ];
		}
	}

	TransportCells::Disagreement TransportCells::disagreement( NodalProfile const &profile ) const
	{
		if ( profile.value.size() != nodeCount() || profile.slope.size() != nodeCount() )
			throw std::invalid_argument( "meq::TransportCells::disagreement: one value and one slope a node are needed" );
		std::size_t const count = meanWeights.size();
		Disagreement worst;
		std::array<double, transportMaxNodes> miss;
		for ( std::size_t c = 0; c < cellCount(); ++c )
		{
			double const *const v = profile.value.data() + c*count;
			misses( c, v, profile.slope.data() + c*count, miss.data() );
			double size = 0.0, largest = 0.0;
			for ( std::size_t j = 0; j < count; ++j )
			{
				size = std::max( size, std::abs( v[ j ] ) );
				largest = std::max( largest, std::abs( miss[ j ] ) );
			}
			if ( largest > worst.relative*size )
				worst = { size > 0.0 ? largest/size : std::numeric_limits<double>::infinity(), c };
		}
		return worst;
	}

	void TransportCells::check( NodalProfile const &profile, char const *what ) const
	{
		if ( profile.value.size() != nodeCount() || profile.slope.size() != nodeCount() )
			throw std::invalid_argument( std::string( "meq::TransportCells: " ) + what + " needs one value and one slope a node, "
			                             + std::to_string( nodeCount() ) );
		for ( std::vector<double> const *list : { &profile.value, &profile.slope } )
			for ( double const entry : *list )
				if ( !std::isfinite( entry ) )
					throw std::invalid_argument( std::string( "meq::TransportCells: " ) + what + " has an entry that is not finite" );
	}
}
