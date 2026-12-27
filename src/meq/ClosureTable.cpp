#include "ClosureTable.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <istream>
#include <sstream>
#include <stdexcept>

namespace meq
{
	namespace
	{
		void requireKnots( std::vector<double> const &x, char const *what )
		{
			if ( x.size() < 4 )
				throw std::invalid_argument( std::string( "meq::ClosureTable: not-a-knot needs at least four knots in " ) + what );
			for ( std::size_t i = 0; i < x.size(); ++i )
				if ( !std::isfinite( x[ i ] ) || ( i > 0 && !( x[ i ] > x[ i - 1 ] ) ) )
					throw std::invalid_argument( std::string( "meq::ClosureTable: the knots must be finite and increasing in " ) + what );
		}

		/*
		 * THE KNOT CURVATURES M OF THE NOT-A-KNOT CUBIC THROUGH f AT x, in
		 * place of nothing else: with h_i = x_{i+1} - x_i and d_i the secants,
		 * C^2 continuity is
		 *
		 *     h_{i-1} M_{i-1} + 2( h_{i-1} + h_i ) M_i + h_i M_{i+1} = 6( d_i - d_{i-1} )
		 *
		 * at each interior knot, and f''' continuous across the second knot
		 * is M_0 = M_1 + ( M_1 - M_2 ) h_0/h_1, its mirror at the other end.
		 * Substituted into the first and last rows they leave a tridiagonal
		 * system whose elimination needs no pivoting: the first diagonal is
		 * ( h_0 + h_1 )( h_0 + 2 h_1 )/h_1 against ( h_1^2 - h_0^2 )/h_1 beside it.
		 */
		std::vector<double> knotCurvatures( std::vector<double> const &x, std::vector<double> const &f )
		{
			std::size_t const n = x.size();
			std::vector<double> h( n - 1 ), secant( n - 1 );
			for ( std::size_t i = 0; i + 1 < n; ++i )
			{
				h[ i ] = x[ i + 1 ] - x[ i ];
				secant[ i ] = ( f[ i + 1 ] - f[ i ] )/h[ i ];
			}
			std::vector<double> lower( n, 0.0 ), diagonal( n, 0.0 ), upper( n, 0.0 ), m( n, 0.0 );
			for ( std::size_t i = 1; i + 1 < n; ++i )
			{
				lower[ i ] = h[ i - 1 ];
				diagonal[ i ] = 2.0*( h[ i - 1 ] + h[ i ] );
				upper[ i ] = h[ i ];
				m[ i ] = 6.0*( secant[ i ] - secant[ i - 1 ] );
			}
			double const first = h[ 0 ]/h[ 1 ];
			double const last = h[ n - 2 ]/h[ n - 3 ];
			diagonal[ 1 ] += h[ 0 ]*( 1.0 + first );
			upper[ 1 ] -= h[ 0 ]*first;
			diagonal[ n - 2 ] += h[ n - 2 ]*( 1.0 + last );
			lower[ n - 2 ] -= h[ n - 2 ]*last;
			for ( std::size_t i = 2; i + 1 < n; ++i )
			{
				double const factor = lower[ i ]/diagonal[ i - 1 ];
				diagonal[ i ] -= factor*upper[ i - 1 ];
				m[ i ] -= factor*m[ i - 1 ];
			}
			m[ n - 2 ] /= diagonal[ n - 2 ];
			for ( std::size_t i = n - 2; i-- > 1; )
				m[ i ] = ( m[ i ] - upper[ i ]*m[ i + 1 ] )/diagonal[ i ];
			m[ 0 ] = m[ 1 ] + ( m[ 1 ] - m[ 2 ] )*first;
			m[ n - 1 ] = m[ n - 2 ] + ( m[ n - 2 ] - m[ n - 3 ] )*last;
			return m;
		}

		std::size_t intervalOf( std::vector<double> const &x, double at )
		{
			std::size_t const above = static_cast<std::size_t>( std::upper_bound( x.begin(), x.end(), at ) - x.begin() );
			return std::min( above == 0 ? 0 : above - 1, x.size() - 2 );
		}

		/// One interval's weights: f = a f0 + b f1 + c M0 + d M1, and the
		/// slope's and curvature's.
		struct Weights
		{
			double value[ 4 ];
			double slope[ 4 ];
			double curvature[ 4 ];
		};

		Weights weightsAt( std::vector<double> const &x, std::size_t i, double at )
		{
			double const h = x[ i + 1 ] - x[ i ];
			double const b = ( at - x[ i ] )/h;
			double const a = 1.0 - b;
			Weights w;
			w.value[ 0 ] = a;
			w.value[ 1 ] = b;
			w.value[ 2 ] = ( a*a*a - a )*h*h/6.0;
			w.value[ 3 ] = ( b*b*b - b )*h*h/6.0;
			w.slope[ 0 ] = -1.0/h;
			w.slope[ 1 ] = 1.0/h;
			w.slope[ 2 ] = -( 3.0*a*a - 1.0 )*h/6.0;
			w.slope[ 3 ] = ( 3.0*b*b - 1.0 )*h/6.0;
			w.curvature[ 0 ] = 0.0;
			w.curvature[ 1 ] = 0.0;
			w.curvature[ 2 ] = a;
			w.curvature[ 3 ] = b;
			return w;
		}
	}

	ClosureTable::ClosureTable( std::vector<double> psi, std::vector<double> height, std::vector<double> values )
		: psiKnots( std::move( psi ) ), heightKnots( std::move( height ) )
	{
		requireKnots( psiKnots, "Psi" );
		requireKnots( heightKnots, "z" );
		if ( heightKnots.front() != 0.0 )
			throw std::invalid_argument( "meq::ClosureTable: the table is in | z |, so its first z knot must be 0" );
		std::size_t const rows = psiKnots.size(), columns = heightKnots.size();
		if ( values.size() != rows*columns )
			throw std::invalid_argument( "meq::ClosureTable: " + std::to_string( values.size() ) + " values on "
			                             + std::to_string( rows ) + " by " + std::to_string( columns ) + " knots" );
		for ( double v : values )
			if ( !std::isfinite( v ) )
				throw std::invalid_argument( "meq::ClosureTable: a value is not finite" );

		nodes.resize( rows*columns );
		std::vector<double> row( columns ), column( rows ), columnOfCurvatures( rows );
		for ( std::size_t i = 0; i < rows; ++i )
		{
			for ( std::size_t j = 0; j < columns; ++j )
				row[ j ] = values[ i*columns + j ];
			std::vector<double> const z2 = knotCurvatures( heightKnots, row );
			for ( std::size_t j = 0; j < columns; ++j )
			{
				nodes[ i*columns + j ].f = row[ j ];
				nodes[ i*columns + j ].z2 = z2[ j ];
			}
		}
		for ( std::size_t j = 0; j < columns; ++j )
		{
			for ( std::size_t i = 0; i < rows; ++i )
			{
				column[ i ] = nodes[ i*columns + j ].f;
				columnOfCurvatures[ i ] = nodes[ i*columns + j ].z2;
			}
			std::vector<double> const psi2 = knotCurvatures( psiKnots, column );
			std::vector<double> const psi2z2 = knotCurvatures( psiKnots, columnOfCurvatures );
			for ( std::size_t i = 0; i < rows; ++i )
			{
				nodes[ i*columns + j ].psi2 = psi2[ i ];
				nodes[ i*columns + j ].psi2z2 = psi2z2[ i ];
			}
		}
	}

	ClosureTable ClosureTable::fromStream( std::istream &is )
	{
		std::string numbers, line;
		while ( std::getline( is, line ) )
		{
			std::size_t const start = line.find_first_not_of( " \t\r" );
			if ( start == std::string::npos || line[ start ] == '#' )
				continue;
			numbers += line;
			numbers += '\n';
		}
		std::istringstream in( numbers );
		long rows = 0, columns = 0;
		// 2^20 knots a side is far past any table; it stops a stray first
		// number from asking for the machine's memory.
		long const most = 1L << 20;
		if ( !( in >> rows >> columns ) || rows < 4 || columns < 4 || rows > most || columns > most )
			throw std::runtime_error( "meq::ClosureTable: the table must begin with its two knot counts, each at least four" );
		auto read = [ & ]( std::vector<double> &to, std::size_t count, char const *what )
		{
			double value = 0.0;
			for ( std::size_t i = 0; i < count; ++i )
			{
				if ( !( in >> value ) )
					throw std::runtime_error( std::string( "meq::ClosureTable: the table ends, or holds something that is not a number, among its " ) + what );
				to.push_back( value );
			}
		};
		std::vector<double> psi, height, values;
		read( psi, static_cast<std::size_t>( rows ), "Psi knots" );
		read( height, static_cast<std::size_t>( columns ), "z knots" );
		read( values, static_cast<std::size_t>( rows )*static_cast<std::size_t>( columns ), "values" );
		std::string more;
		if ( in >> more )
			throw std::runtime_error( "meq::ClosureTable: the table goes on past its last value, at '" + more + "'" );
		return ClosureTable( std::move( psi ), std::move( height ), std::move( values ) );
	}

	ClosureTable ClosureTable::fromFile( std::string const &path )
	{
		std::ifstream in( path );
		if ( !in )
			throw std::runtime_error( "meq::ClosureTable: cannot open '" + path + "'" );
		try
		{
			return fromStream( in );
		}
		catch ( std::exception const &error )
		{
			throw std::runtime_error( std::string( error.what() ) + " (" + path + ")" );
		}
	}

	ClosureTable::Point ClosureTable::at( double psi, double z ) const
	{
		Point out;
		double const height = std::fabs( z );
		if ( height > heightKnots.back() )
			return out;
		bool const outside = psi < psiKnots.front() || psi > psiKnots.back();
		double const x = std::clamp( psi, psiKnots.front(), psiKnots.back() );
		std::size_t const i = intervalOf( psiKnots, x );
		std::size_t const j = intervalOf( heightKnots, height );
		std::size_t const columns = heightKnots.size();
		Weights const wPsi = weightsAt( psiKnots, i, x );
		Weights const wZ = weightsAt( heightKnots, j, height );
		// The spline in z at each of the interval's two Psi knots, of f and of
		// f_PsiPsi: the four numbers the spline in Psi is made of.
		double value[ 4 ], axial[ 4 ];
		for ( std::size_t side = 0; side < 2; ++side )
		{
			Node const &near = nodes[ ( i + side )*columns + j ];
			Node const &far = nodes[ ( i + side )*columns + j + 1 ];
			auto along = [ & ]( double const *w, double a, double b, double c, double d )
			{
				return w[ 0 ]*a + w[ 1 ]*b + w[ 2 ]*c + w[ 3 ]*d;
			};
			value[ side ] = along( wZ.value, near.f, far.f, near.z2, far.z2 );
			value[ side + 2 ] = along( wZ.value, near.psi2, far.psi2, near.psi2z2, far.psi2z2 );
			axial[ side ] = along( wZ.slope, near.f, far.f, near.z2, far.z2 );
			axial[ side + 2 ] = along( wZ.slope, near.psi2, far.psi2, near.psi2z2, far.psi2z2 );
		}
		for ( std::size_t k = 0; k < 4; ++k )
		{
			out.value += wPsi.value[ k ]*value[ k ];
			out.axialSlope += wPsi.value[ k ]*axial[ k ];
			if ( !outside )
			{
				out.slope += wPsi.slope[ k ]*value[ k ];
				out.curvature += wPsi.curvature[ k ]*value[ k ];
			}
		}
		if ( z < 0.0 )
			out.axialSlope = -out.axialSlope;
		return out;
	}

	std::pair<double, double> ClosureTable::psiRange() const
	{
		return { psiKnots.front(), psiKnots.back() };
	}

	double ClosureTable::axialEdge() const
	{
		return heightKnots.back();
	}

	TabulatedFieldAnisotropy::TabulatedFieldAnisotropy( std::shared_ptr<ClosureTable const> table, double fraction )
		: data( std::move( table ) ), share( fraction )
	{
		if ( !data )
			throw std::invalid_argument( "meq::TabulatedFieldAnisotropy: no table" );
		if ( !std::isfinite( share ) )
			throw std::invalid_argument( "meq::TabulatedFieldAnisotropy: the fraction must be finite" );
	}

	double TabulatedFieldAnisotropy::pressure( double, double z, double psi ) const
	{
		if ( !( psi > 0.0 && psi < 1.0 ) )
			return 0.0;
		return share*data->at( psi, z ).value;
	}

	double TabulatedFieldAnisotropy::dPressureDPsi( double, double z, double psi ) const
	{
		if ( !( psi > 0.0 && psi < 1.0 ) )
			return 0.0;
		return share*data->at( psi, z ).slope;
	}

	AnisotropySlopes TabulatedFieldAnisotropy::positionSlopes( double, double z, double psi ) const
	{
		if ( !( psi > 0.0 && psi < 1.0 ) )
			return {};
		return { 0.0, share*data->at( psi, z ).axialSlope };
	}

	Anisotropy::Argument TabulatedFieldAnisotropy::argument() const
	{
		return Argument::NormalisedFlux;
	}
}
