#include "LabelExtension.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace meq
{
	namespace
	{
		/// C's coefficients on ( 0, 1 ) by power, for m = 2 to 5
		/// (SMOOTH-LABEL-EXTENSION-PLAN.md section 1's table).
		std::vector<double> const &blendCoefficients( int order )
		{
			static std::vector<double> const two = { 0.0, 0.0, 2.0, -1.0 };
			static std::vector<double> const three = { 0.0, 0.0, 0.0, 6.0, -8.0, 3.0 };
			static std::vector<double> const four = { 0.0, 0.0, 0.0, 0.0, 20.0, -45.0, 36.0, -10.0 };
			static std::vector<double> const five = { 0.0, 0.0, 0.0, 0.0, 0.0, 70.0, -224.0, 280.0, -160.0, 35.0 };
			switch ( order )
			{
				case 2: return two;
				case 3: return three;
				case 4: return four;
				case 5: return five;
				default:
					throw std::invalid_argument( "meq::labelBlend: ZeroOrder must be 2 to 5, not "
					                             + std::to_string( order ) );
			}
		}

		double power( double x, int n )
		{
			double out = 1.0;
			for ( int i = 0; i < n; ++i )
				out *= x;
			return out;
		}

		double factorial( int n )
		{
			double out = 1.0;
			for ( int i = 2; i <= n; ++i )
				out *= i;
			return out;
		}
	}

	void labelBlend( int order, double x, std::array<double, 4> &out )
	{
		std::vector<double> const &c = blendCoefficients( order );
		if ( !( x > 0.0 ) )
		{
			out = { 0.0, 0.0, 0.0, 0.0 };
			return;
		}
		if ( x >= 1.0 )
		{
			out = { x, 1.0, 0.0, 0.0 };
			return;
		}
		out = { 0.0, 0.0, 0.0, 0.0 };
		for ( int p = static_cast<int>( c.size() ) - 1; p >= 0; --p )
		{
			double const a = c[ static_cast<std::size_t>( p ) ];
			if ( a == 0.0 )
				continue;
			out[ 0 ] += a*power( x, p );
			if ( p >= 1 )
				out[ 1 ] += a*p*power( x, p - 1 );
			if ( p >= 2 )
				out[ 2 ] += a*p*( p - 1 )*power( x, p - 2 );
			if ( p >= 3 )
				out[ 3 ] += a*p*( p - 1 )*( p - 2 )*power( x, p - 3 );
		}
	}

	LabelExtensionProfile::LabelExtensionProfile( std::shared_ptr<Profile const> inner, LabelExtensionKind kind,
	                                              LabelExtensionOptions const &options, std::array<bool, 2> active )
		: innerProfile( std::move( inner ) ), kindValue( kind ), optionsValue( options ), activeSides( active )
	{
		if ( !innerProfile )
			throw std::invalid_argument( "meq::LabelExtensionProfile: no profile to extend" );
		if ( options.zeroOrder < labelBlendMinimumOrder || options.zeroOrder > labelBlendMaximumOrder )
			throw std::invalid_argument( "meq::LabelExtensionProfile: ZeroOrder must be 2 to 5" );
		if ( options.labelOrder < 1 || options.labelOrder > labelExtensionMaximumMatch )
			throw std::invalid_argument( "meq::LabelExtensionProfile: LabelOrder must be 1 to 3" );
		if ( !( options.blend > 0.0 && options.blend <= 1.0 ) )
			throw std::invalid_argument( "meq::LabelExtensionProfile: Blend must be in ( 0, 1 ]" );
		if ( !( options.width > 0.0 ) || !std::isfinite( options.width ) )
			throw std::invalid_argument( "meq::LabelExtensionProfile: Width must be positive and finite" );
		if ( !( options.temperatureFloor > 0.0 && options.temperatureFloor < 1.0 ) )
			throw std::invalid_argument( "meq::LabelExtensionProfile: TemperatureFloor must be in ( 0, 1 )" );

		for ( int upper = 0; upper < 2; ++upper )
		{
			Side &side = sides[ static_cast<std::size_t>( upper ) ];
			if ( !activeSides[ static_cast<std::size_t>( upper ) ] )
				continue;
			double const x = upper ? 1.0 : 0.0;
			double const sense = upper ? 1.0 : -1.0;
			double v = 0.0, d1 = 0.0, d2 = 0.0;
			innerProfile->valueAndDerivatives( x, v, d1, d2 );
			double const d3 = innerProfile->thirdPrime( x );
			side.taylor = { v, sense*d1, d2, sense*d3 };
			double continuous = 0.0, continuousSlope = 0.0;
			innerProfile->continuousCurvature( x, continuous, continuousSlope );
			side.curvatureGap = continuous - ( options.labelOrder >= 2 ? d2 : 0.0 );
			if ( kind == LabelExtensionKind::Free )
			{
				side.zero = std::numeric_limits<double>::infinity();
				continue;
			}
			side.floor = kind == LabelExtensionKind::Temperature ? options.temperatureFloor*v : 0.0;
			if ( !( v - side.floor > 0.0 ) || !std::isfinite( v ) )
				throw std::invalid_argument( std::string( "meq::LabelExtensionProfile: a " )
					+ ( kind == LabelExtensionKind::Density ? "density" : "temperature" )
					+ " is " + std::to_string( v ) + " at the label Psi = " + std::to_string( x )
					+ ", not positive, so it has nothing to fall from" );
			side.delta = options.blend*( v - side.floor );

			// s0, A - f's first root: A - f is v - f > 0 at s = 0 and the
			// quartic backstop takes it below zero by s = w ( 1 + ... ); find
			// a negative end by doubling, the first sign change on a fine
			// scan, and bisect it.
			std::array<double, 4> a{};
			double end = options.width;
			for ( int i = 0; i < 64; ++i )
			{
				argument( side, end, a );
				if ( a[ 0 ] <= 0.0 )
					break;
				end *= 2.0;
			}
			argument( side, end, a );
			if ( !( a[ 0 ] <= 0.0 ) )
				throw std::logic_error( "meq::LabelExtensionProfile: the backstop found no zero" );
			int const steps = 8192;
			double low = 0.0, high = end;
			for ( int i = 1; i <= steps; ++i )
			{
				double const s = end*i/steps;
				argument( side, s, a );
				if ( a[ 0 ] <= 0.0 )
				{
					low = end*( i - 1 )/steps;
					high = s;
					break;
				}
			}
			for ( int i = 0; i < 200 && high - low > 1.0e-16*high; ++i )
			{
				double const mid = 0.5*( low + high );
				argument( side, mid, a );
				( a[ 0 ] > 0.0 ? low : high ) = mid;
			}
			side.zero = high;
		}
	}

	void LabelExtensionProfile::argument( Side const &side, double s, std::array<double, 4> &out ) const
	{
		out = { 0.0, 0.0, 0.0, 0.0 };
		int const order = optionsValue.labelOrder;
		for ( int i = 0; i <= order; ++i )
			for ( int d = 0; d <= std::min( i, 3 ); ++d )
				out[ static_cast<std::size_t>( d ) ] += side.taylor[ static_cast<std::size_t>( i ) ]
				                                        *power( s, i - d )/factorial( i - d );
		out[ 0 ] -= side.floor;
		if ( kindValue == LabelExtensionKind::Free )
			return;
		double const w4 = power( optionsValue.width, 4 );
		double const height = side.taylor[ 0 ] - side.floor;
		out[ 0 ] -= height*power( s, 4 )/w4;
		out[ 1 ] -= 4.0*height*power( s, 3 )/w4;
		out[ 2 ] -= 12.0*height*s*s/w4;
		out[ 3 ] -= 24.0*height*s/w4;
	}

	void LabelExtensionProfile::extension( double psi, std::array<double, 4> &out ) const
	{
		bool const upper = psi > 0.5;
		Side const &side = sides[ upper ? 1 : 0 ];
		double const sense = upper ? 1.0 : -1.0;
		double const s = upper ? psi - 1.0 : -psi;
		std::array<double, 4> e{};
		if ( kindValue == LabelExtensionKind::Free )
			argument( side, s, e );
		else if ( s >= side.zero )
			e = { side.floor, 0.0, 0.0, 0.0 };
		else
		{
			std::array<double, 4> a{}, c{};
			argument( side, s, a );
			double const delta = side.delta;
			labelBlend( optionsValue.zeroOrder, a[ 0 ]/delta, c );
			e[ 0 ] = side.floor + delta*c[ 0 ];
			e[ 1 ] = c[ 1 ]*a[ 1 ];
			e[ 2 ] = c[ 2 ]*a[ 1 ]*a[ 1 ]/delta + c[ 1 ]*a[ 2 ];
			e[ 3 ] = c[ 3 ]*a[ 1 ]*a[ 1 ]*a[ 1 ]/( delta*delta ) + 3.0*c[ 2 ]*a[ 1 ]*a[ 2 ]/delta + c[ 1 ]*a[ 3 ];
		}
		out = { e[ 0 ], sense*e[ 1 ], e[ 2 ], sense*e[ 3 ] };
	}

	double LabelExtensionProfile::reach( bool upper ) const
	{
		return activeSides[ upper ? 1 : 0 ] ? sides[ upper ? 1 : 0 ].zero : 0.0;
	}

	namespace
	{
		bool onBand( double psi )
		{
			// A NaN is read by the wrapped profile, as it would be unwrapped.
			return !( psi < 0.0 || psi > 1.0 );
		}
	}

	bool LabelExtensionProfile::wrapped( double psi ) const
	{
		return onBand( psi ) || ( psi < 0.0 && !activeSides[ 0 ] ) || ( psi > 1.0 && !activeSides[ 1 ] );
	}

	double LabelExtensionProfile::operator()( double psi ) const
	{
		if ( wrapped( psi ) )
			return ( *innerProfile )( psi );
		std::array<double, 4> e{};
		extension( psi, e );
		return e[ 0 ];
	}

	double LabelExtensionProfile::prime( double psi ) const
	{
		if ( wrapped( psi ) )
			return innerProfile->prime( psi );
		std::array<double, 4> e{};
		extension( psi, e );
		return e[ 1 ];
	}

	double LabelExtensionProfile::doublePrime( double psi ) const
	{
		if ( wrapped( psi ) )
			return innerProfile->doublePrime( psi );
		std::array<double, 4> e{};
		extension( psi, e );
		return e[ 2 ];
	}

	double LabelExtensionProfile::thirdPrime( double psi ) const
	{
		if ( wrapped( psi ) )
			return innerProfile->thirdPrime( psi );
		std::array<double, 4> e{};
		extension( psi, e );
		return e[ 3 ];
	}

	void LabelExtensionProfile::continuousCurvature( double psi, double &curvature, double &slope ) const
	{
		if ( wrapped( psi ) )
		{
			innerProfile->continuousCurvature( psi, curvature, slope );
			return;
		}
		/*
		 * THE EXTENSION'S CURVATURE, plus the gap to the table's continuous
		 * curvature at the label carried linearly to zero over the extension
		 * (its zero, or Width where it has none): continuous at the label and
		 * at the zero, so a following tau's c never jumps (M-634). Its slope
		 * is that sum's derivative.
		 */
		std::array<double, 4> e{};
		extension( psi, e );
		bool const upper = psi > 0.5;
		Side const &side = sides[ upper ? 1 : 0 ];
		double const s = upper ? psi - 1.0 : -psi;
		double const span = std::isfinite( side.zero ) ? side.zero : optionsValue.width;
		curvature = e[ 2 ];
		slope = e[ 3 ];
		if ( s < span )
		{
			curvature += side.curvatureGap*( 1.0 - s/span );
			slope -= ( upper ? 1.0 : -1.0 )*side.curvatureGap/span;
		}
	}

	void LabelExtensionProfile::valueAndDerivatives( double psi, double &value, double &slope,
	                                                 double &curvature ) const
	{
		if ( wrapped( psi ) )
		{
			innerProfile->valueAndDerivatives( psi, value, slope, curvature );
			return;
		}
		std::array<double, 4> e{};
		extension( psi, e );
		value = e[ 0 ];
		slope = e[ 1 ];
		curvature = e[ 2 ];
	}

	void LabelExtensionProfile::tableReach( double low, double high, TableReach &out ) const
	{
		// The extension reads the table at its ends alone; past an inactive
		// label the table is read as it stands.
		double const a = activeSides[ 0 ] ? std::max( low, 0.0 ) : low;
		double const b = activeSides[ 1 ] ? std::min( high, 1.0 ) : high;
		if ( a <= b )
			innerProfile->tableReach( a, b, out );
	}

	LabelPiecewiseProfile::LabelPiecewiseProfile( std::shared_ptr<Profile const> inside,
	                                              std::shared_ptr<Profile const> outside,
	                                              std::array<bool, 2> outsideAt )
		: insideProfile( std::move( inside ) ), outsideProfile( std::move( outside ) ), outsideSides( outsideAt )
	{
		if ( !insideProfile || !outsideProfile )
			throw std::invalid_argument( "meq::LabelPiecewiseProfile: a piece is null" );
	}

	Profile const &LabelPiecewiseProfile::at( double psi ) const
	{
		bool const outside = ( psi < 0.0 && outsideSides[ 0 ] ) || ( psi > 1.0 && outsideSides[ 1 ] );
		return outside ? *outsideProfile : *insideProfile;
	}

	double LabelPiecewiseProfile::operator()( double psi ) const
	{
		return at( psi )( psi );
	}

	double LabelPiecewiseProfile::prime( double psi ) const
	{
		return at( psi ).prime( psi );
	}

	double LabelPiecewiseProfile::doublePrime( double psi ) const
	{
		return at( psi ).doublePrime( psi );
	}

	double LabelPiecewiseProfile::thirdPrime( double psi ) const
	{
		return at( psi ).thirdPrime( psi );
	}

	void LabelPiecewiseProfile::continuousCurvature( double psi, double &curvature, double &slope ) const
	{
		at( psi ).continuousCurvature( psi, curvature, slope );
	}

	void LabelPiecewiseProfile::valueAndDerivatives( double psi, double &value, double &slope,
	                                                 double &curvature ) const
	{
		at( psi ).valueAndDerivatives( psi, value, slope, curvature );
	}

	void LabelPiecewiseProfile::tableReach( double low, double high, TableReach &out ) const
	{
		double const a = outsideSides[ 0 ] ? std::max( low, 0.0 ) : low;
		double const b = outsideSides[ 1 ] ? std::min( high, 1.0 ) : high;
		if ( a <= b )
			insideProfile->tableReach( a, b, out );
		if ( ( low < 0.0 && outsideSides[ 0 ] ) || ( high > 1.0 && outsideSides[ 1 ] ) )
			outsideProfile->tableReach( low, high, out );
	}
}
