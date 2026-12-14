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

		/// A number and its partials in the label's v and v'.
		struct Partial
		{
			double x = 0.0, v = 0.0, slope = 0.0;
		};
		Partial operator+( Partial a, Partial b ) { return { a.x + b.x, a.v + b.v, a.slope + b.slope }; }
		Partial operator-( Partial a, Partial b ) { return { a.x - b.x, a.v - b.v, a.slope - b.slope }; }
		Partial operator*( Partial a, Partial b )
		{
			return { a.x*b.x, a.v*b.x + a.x*b.v, a.slope*b.x + a.x*b.slope };
		}
		Partial operator/( Partial a, Partial b )
		{
			double const q = a.x/b.x;
			return { q, ( a.v - q*b.v )/b.x, ( a.slope - q*b.slope )/b.x };
		}
		Partial constant( double x ) { return { x, 0.0, 0.0 }; }

		/*
		 * THE MINIMUM WIDTH'S RAMP at s past the label, the Taylor line's
		 * replacement: T = v + s_min s + p ( 1 - e^{-s/lambda} ) lambda,
		 * p = v' - s_min, so T' = s_min + p e^{-s/lambda} starts at v' and
		 * relaxes to s_min; a = -v/v' is the slope's width, lambda = a/2 and
		 * s_min = -v/( 2 w_min - a ). T and its three s-derivatives, each
		 * with its partials in v and v'.
		 */
		std::array<Partial, 4> minimumWidthRamp( double v, double outwardSlope, double minimumWidth, double s )
		{
			Partial const value{ v, 1.0, 0.0 }, slope{ outwardSlope, 0.0, 1.0 };
			Partial const width = constant( 0.0 ) - value/slope;
			Partial const decay = width*constant( 0.5 );
			Partial const floorSlope = constant( 0.0 ) - value/( constant( 2.0*minimumWidth ) - width );
			Partial const excess = slope - floorSlope;
			// e = e^{-s/lambda}: de = e s/lambda^2 d lambda.
			double const e = std::exp( -s/decay.x );
			double const de = e*s/( decay.x*decay.x );
			Partial const relax{ e, de*decay.v, de*decay.slope };
			Partial const sAt = constant( s );
			return { value + floorSlope*sAt + excess*( constant( 1.0 ) - relax )*decay,
			         floorSlope + excess*relax,
			         constant( 0.0 ) - excess*relax/decay,
			         excess*relax/( decay*decay ) };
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
		if ( options.innerWidth && ( !( *options.innerWidth > 0.0 ) || !std::isfinite( *options.innerWidth ) ) )
			throw std::invalid_argument( "meq::LabelExtensionProfile: the inner label's width must be positive and "
			                             "finite" );
		if ( !( options.temperatureFloor > 0.0 && options.temperatureFloor < 1.0 ) )
			throw std::invalid_argument( "meq::LabelExtensionProfile: TemperatureFloor must be in ( 0, 1 )" );
		if ( options.minimumWidth )
		{
			if ( !( *options.minimumWidth > 0.0 ) || !std::isfinite( *options.minimumWidth ) )
				throw std::invalid_argument( "meq::LabelExtensionProfile: MinimumWidth must be positive and finite" );
			if ( options.labelOrder != 1 )
				throw std::invalid_argument( "meq::LabelExtensionProfile: MinimumWidth is built at LabelOrder 1" );
		}

		for ( int upper = 0; upper < 2; ++upper )
		{
			Side &side = sides[ static_cast<std::size_t>( upper ) ];
			side.width = upper && options.innerWidth ? *options.innerWidth : options.width;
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
			// THE MINIMUM WIDTH, where the density falls faster than v/w_min:
			// at a = w_min the ramp is the Taylor line itself, so it switches
			// on continuously and never steepens a ramp.
			if ( kind == LabelExtensionKind::Density && options.minimumWidth
			     && side.taylor[ 1 ] < -v/ *options.minimumWidth )
			{
				side.ramp = true;
				side.curvatureGap = continuous
				                    - minimumWidthRamp( v, side.taylor[ 1 ], *options.minimumWidth, 0.0 )[ 2 ].x;
			}

			// s0, A - f's first root: A - f is v - f > 0 at s = 0 and the
			// quartic backstop takes it below zero by s = w ( 1 + ... ); find
			// a negative end by doubling, the first sign change on a fine
			// scan, and bisect it.
			std::array<double, 4> a{};
			double end = side.width;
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
		if ( side.ramp )
		{
			std::array<Partial, 4> const t
				= minimumWidthRamp( side.taylor[ 0 ], side.taylor[ 1 ], *optionsValue.minimumWidth, s );
			for ( std::size_t d = 0; d < 4; ++d )
				out[ d ] = t[ d ].x;
		}
		int const order = side.ramp ? -1 : optionsValue.labelOrder;
		for ( int i = 0; i <= order; ++i )
			for ( int d = 0; d <= std::min( i, 3 ); ++d )
				out[ static_cast<std::size_t>( d ) ] += side.taylor[ static_cast<std::size_t>( i ) ]
				                                        *power( s, i - d )/factorial( i - d );
		out[ 0 ] -= side.floor;
		if ( kindValue == LabelExtensionKind::Free )
			return;
		double const w4 = power( side.width, 4 );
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
		double const span = std::isfinite( side.zero ) ? side.zero : side.width;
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

	void LabelExtensionProfile::argumentPartials( Side const &side, double s,
	                                              std::array<std::array<double, 4>, 3> &out ) const
	{
		for ( auto &level : out )
			level = { 0.0, 0.0, 0.0, 0.0 };
		if ( side.ramp )
		{
			std::array<Partial, 4> const t
				= minimumWidthRamp( side.taylor[ 0 ], side.taylor[ 1 ], *optionsValue.minimumWidth, s );
			for ( std::size_t d = 0; d < 3; ++d )
			{
				out[ d ][ 0 ] = t[ d ].v;
				out[ d ][ 1 ] = t[ d ].slope;
			}
		}
		int const order = side.ramp ? -1 : optionsValue.labelOrder;
		for ( int i = 0; i <= order; ++i )
			for ( int d = 0; d <= std::min( i, 2 ); ++d )
				out[ static_cast<std::size_t>( d ) ][ static_cast<std::size_t>( i ) ]
					+= power( s, i - d )/factorial( i - d );
		if ( kindValue == LabelExtensionKind::Free )
			return;
		// f = phi v and the backstop's height ( 1 - phi ) v.
		double const phi = kindValue == LabelExtensionKind::Temperature ? optionsValue.temperatureFloor : 0.0;
		double const w4 = power( side.width, 4 );
		out[ 0 ][ 0 ] -= phi + ( 1.0 - phi )*power( s, 4 )/w4;
		out[ 1 ][ 0 ] -= ( 1.0 - phi )*4.0*power( s, 3 )/w4;
		out[ 2 ][ 0 ] -= ( 1.0 - phi )*12.0*s*s/w4;
	}

	void LabelExtensionProfile::extensionPartials( double psi, std::array<std::array<double, 4>, 3> &out ) const
	{
		bool const upper = psi > 0.5;
		Side const &side = sides[ upper ? 1 : 0 ];
		double const sense = upper ? 1.0 : -1.0;
		double const s = upper ? psi - 1.0 : -psi;
		std::array<std::array<double, 4>, 3> dg{};
		argumentPartials( side, s, dg );
		if ( kindValue == LabelExtensionKind::Free )
			out = dg;
		else if ( s >= side.zero )
		{
			for ( auto &level : out )
				level = { 0.0, 0.0, 0.0, 0.0 };
			out[ 0 ][ 0 ] = kindValue == LabelExtensionKind::Temperature ? optionsValue.temperatureFloor : 0.0;
		}
		else
		{
			/*
			 * E = f + delta C( y ), y = g/delta, g = A - f: so
			 *   dE    = df + d delta ( C - y C' ) + C' dg,
			 *   dE_s  = C'' dy g_s + C' dg_s,
			 *   dE_ss = C''' dy g_s^2/delta + C'' ( 2 g_s dg_s/delta - g_s^2 d delta/delta^2 )
			 *           + C'' dy g_ss + C' dg_ss,
			 * dy = ( dg - y d delta )/delta, each d in one datum.
			 */
			double const phi = kindValue == LabelExtensionKind::Temperature ? optionsValue.temperatureFloor : 0.0;
			std::array<double, 4> a{}, c{};
			argument( side, s, a );
			double const delta = side.delta;
			double const y = a[ 0 ]/delta;
			labelBlend( optionsValue.zeroOrder, y, c );
			for ( std::size_t p = 0; p < 4; ++p )
			{
				double const dDelta = p == 0 ? optionsValue.blend*( 1.0 - phi ) : 0.0;
				double const df = p == 0 ? phi : 0.0;
				double const dy = ( dg[ 0 ][ p ] - y*dDelta )/delta;
				out[ 0 ][ p ] = df + dDelta*( c[ 0 ] - y*c[ 1 ] ) + c[ 1 ]*dg[ 0 ][ p ];
				out[ 1 ][ p ] = c[ 2 ]*dy*a[ 1 ] + c[ 1 ]*dg[ 1 ][ p ];
				out[ 2 ][ p ] = c[ 3 ]*dy*a[ 1 ]*a[ 1 ]/delta
				                + c[ 2 ]*( 2.0*a[ 1 ]*dg[ 1 ][ p ]/delta - a[ 1 ]*a[ 1 ]*dDelta/( delta*delta ) )
				                + c[ 2 ]*dy*a[ 2 ] + c[ 1 ]*dg[ 2 ][ p ];
			}
		}
		for ( double &d : out[ 1 ] )
			d *= sense;
	}

	void LabelExtensionProfile::chain( double psi, std::array<double, 4> const &weights, SplineProfile const &table,
	                                   TableWeights &out ) const
	{
		bool const upper = psi > 0.5;
		double const x = upper ? 1.0 : 0.0;
		double const sense = upper ? 1.0 : -1.0;
		// The data are v, sense v', v'' and sense v''' of the wrapped profile.
		innerProfile->tableWeights( x, table, weights[ 0 ], sense*weights[ 1 ], out );
		if ( optionsValue.labelOrder >= 2 && weights[ 2 ] != 0.0 )
			innerProfile->curvatureWeights( x, table, weights[ 2 ], out );
		if ( optionsValue.labelOrder >= 3 && weights[ 3 ] != 0.0 )
		{
			std::vector<SplineProfile const *> held;
			innerProfile->tables( held );
			for ( SplineProfile const *one : held )
				if ( one == &table )
					throw std::logic_error( "meq::LabelExtensionProfile: at LabelOrder 3 the extension reads the "
					                        "table's third derivative at the label, which no profile gives "
					                        "weights for; a derivative in the table needs LabelOrder 1 or 2" );
		}
	}

	void LabelExtensionProfile::tableWeights( double psi, SplineProfile const &table, double valueScale,
	                                          double slopeScale, TableWeights &out ) const
	{
		if ( wrapped( psi ) )
		{
			innerProfile->tableWeights( psi, table, valueScale, slopeScale, out );
			return;
		}
		std::array<std::array<double, 4>, 3> d{};
		extensionPartials( psi, d );
		std::array<double, 4> weights{};
		for ( std::size_t p = 0; p < 4; ++p )
			weights[ p ] = valueScale*d[ 0 ][ p ] + slopeScale*d[ 1 ][ p ];
		chain( psi, weights, table, out );
	}

	void LabelExtensionProfile::curvatureWeights( double psi, SplineProfile const &table, double scale,
	                                              TableWeights &out ) const
	{
		if ( wrapped( psi ) )
		{
			innerProfile->curvatureWeights( psi, table, scale, out );
			return;
		}
		std::array<std::array<double, 4>, 3> d{};
		extensionPartials( psi, d );
		std::array<double, 4> weights{};
		for ( std::size_t p = 0; p < 4; ++p )
			weights[ p ] = scale*d[ 2 ][ p ];
		chain( psi, weights, table, out );
	}

	void LabelExtensionProfile::continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
	                                                        TableWeights &out ) const
	{
		if ( wrapped( psi ) )
		{
			innerProfile->continuousCurvatureWeights( psi, table, scale, out );
			return;
		}
		curvatureWeights( psi, table, scale, out );
		bool const upper = psi > 0.5;
		Side const &side = sides[ upper ? 1 : 0 ];
		double const s = upper ? psi - 1.0 : -psi;
		bool const hasZero = std::isfinite( side.zero );
		double const span = hasZero ? side.zero : side.width;
		if ( !( s < span ) )
			return;
		/*
		 * continuousCurvature()'s ramp, gap ( 1 - s/span ): the gap's own
		 * weights -- the continuous curvature at the label, less v'' where the
		 * extension matches it -- and the span's, the zero moving with the
		 * data, d s0 = -dg( s0 )/g_s( s0 ).
		 */
		double const x = upper ? 1.0 : 0.0;
		double const k = scale*( 1.0 - s/span );
		innerProfile->continuousCurvatureWeights( x, table, k, out );
		if ( side.ramp )
		{
			// The gap less the ramp's own curvature at the label, which moves
			// with v and v'.
			std::array<std::array<double, 4>, 3> atLabel{};
			argumentPartials( side, 0.0, atLabel );
			std::array<double, 4> weights{};
			for ( std::size_t p = 0; p < 4; ++p )
				weights[ p ] = -k*atLabel[ 2 ][ p ];
			chain( psi, weights, table, out );
		}
		else if ( optionsValue.labelOrder >= 2 )
			innerProfile->curvatureWeights( x, table, -k, out );
		if ( hasZero && side.curvatureGap != 0.0 )
		{
			std::array<std::array<double, 4>, 3> dg{};
			argumentPartials( side, span, dg );
			std::array<double, 4> a{};
			argument( side, span, a );
			std::array<double, 4> weights{};
			for ( std::size_t p = 0; p < 4; ++p )
				weights[ p ] = scale*side.curvatureGap*s/( span*span )*( -dg[ 0 ][ p ]/a[ 1 ] );
			chain( psi, weights, table, out );
		}
	}

	void LabelExtensionProfile::tables( std::vector<SplineProfile const *> &out ) const
	{
		innerProfile->tables( out );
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

	void LabelPiecewiseProfile::tableWeights( double psi, SplineProfile const &table, double valueScale,
	                                          double slopeScale, TableWeights &out ) const
	{
		at( psi ).tableWeights( psi, table, valueScale, slopeScale, out );
	}

	void LabelPiecewiseProfile::curvatureWeights( double psi, SplineProfile const &table, double scale,
	                                              TableWeights &out ) const
	{
		at( psi ).curvatureWeights( psi, table, scale, out );
	}

	void LabelPiecewiseProfile::continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
	                                                        TableWeights &out ) const
	{
		at( psi ).continuousCurvatureWeights( psi, table, scale, out );
	}

	void LabelPiecewiseProfile::tables( std::vector<SplineProfile const *> &out ) const
	{
		insideProfile->tables( out );
		if ( outsideSides[ 0 ] || outsideSides[ 1 ] )
			outsideProfile->tables( out );
	}
}
