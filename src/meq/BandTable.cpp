#include "BandTable.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>

namespace
{
	double hermite( double s, double f0, double m0, double f1, double m1 )
	{
		double const s2 = s*s, s3 = s2*s;
		return f0*( 2.0*s3 - 3.0*s2 + 1.0 ) + m0*( s3 - 2.0*s2 + s ) + f1*( -2.0*s3 + 3.0*s2 )
		       + m1*( s3 - s2 );
	}

	std::string number( double x )
	{
		char text[ 32 ];
		std::snprintf( text, sizeof text, "%.6g", x );
		return text;
	}

	/// Where the Hermite cubic through ( x0, f0, d0 ), ( x1, f1, d1 ) takes
	/// its least value on [ x0, x1 ], and that value.
	std::pair<double, double> hermiteLow( double x0, double f0, double d0, double x1, double f1, double d1 )
	{
		double const h = x1 - x0;
		double const m0 = d0*h;
		double const m1 = d1*h;
		// H( s ) = f0 + m0 s + c2 s^2 + c3 s^3 on s in [ 0, 1 ].
		double const c2 = 3.0*( f1 - f0 ) - 2.0*m0 - m1;
		double const c3 = 2.0*( f0 - f1 ) + m0 + m1;
		double low = f0, at = 0.0;
		if ( f1 < low )
		{
			low = f1;
			at = 1.0;
		}
		auto consider = [ & ]( double s )
		{
			if ( s > 0.0 && s < 1.0 )
			{
				double const v = hermite( s, f0, m0, f1, m1 );
				if ( v < low )
				{
					low = v;
					at = s;
				}
			}
		};
		double const qa = 3.0*c3, qb = 2.0*c2, qc = m0;
		if ( qa == 0.0 )
		{
			if ( qb != 0.0 )
				consider( -qc/qb );
		}
		else
		{
			double const disc = qb*qb - 4.0*qa*qc;
			if ( disc >= 0.0 )
			{
				double const root = std::sqrt( disc );
				consider( ( -qb - root )/( 2.0*qa ) );
				consider( ( -qb + root )/( 2.0*qa ) );
			}
		}
		return { x0 + at*h, low };
	}

	bool endsWith( std::string const &slot, std::string const &tail )
	{
		std::string const species = "species.";
		return slot.size() > species.size() + tail.size() && slot.rfind( species, 0 ) == 0
		       && slot.compare( slot.size() - tail.size(), tail.size(), tail ) == 0;
	}
}

namespace meq
{
	bool bandSlotIsPositive( std::string const &slot )
	{
		if ( endsWith( slot, ".Density" ) || endsWith( slot, ".Distribution" ) || endsWith( slot, ".Temperature" ) )
			return true;
		if ( slot == "Omega" )
			return false;
		throw std::invalid_argument(
			"meq: no band table fills the slot \"" + slot + "\": a band table fills "
			"\"species.<Name>.Density\", \"species.<Name>.Distribution\", "
			"\"species.<Name>.Temperature\" or \"Omega\"; a mirror has no GGPrime, and MEQ "
			"computes the potential itself" );
	}

	bool bandSlotIsRead( std::string const &slot )
	{
		static_cast<void>( bandSlotIsPositive( slot ) );
		return !endsWith( slot, ".Distribution" );
	}

	double hermiteMinimum( double x0, double f0, double d0, double x1, double f1, double d1 )
	{
		return hermiteLow( x0, f0, d0, x1, f1, d1 ).second;
	}

	BandMinimum bandProfileMinimum( BandProfile const &band )
	{
		band.check( "meq::bandProfileMinimum" );
		BandMinimum out;
		bool first = true;
		std::size_t const w = band.width;
		for ( std::size_t c = 0; c < w; ++c )
			for ( std::size_t i = 0; i + 1 < band.size(); ++i )
			{
				std::pair<double, double> const low =
					hermiteLow( band.x[ i ], band.value[ i*w + c ], band.derivative[ i*w + c ], band.x[ i + 1 ],
					            band.value[ ( i + 1 )*w + c ], band.derivative[ ( i + 1 )*w + c ] );
				if ( first || low.second < out.value )
				{
					out.value = low.second;
					out.at = low.first;
					out.component = c;
					first = false;
				}
			}
		return out;
	}

	void BandProfile::check( char const *who ) const
	{
		std::string const name( who );
		if ( width == 0 )
			throw std::invalid_argument( name + ": a band profile needs at least one component per knot" );
		if ( x.size() < 2 )
			throw std::invalid_argument( name + ": a band profile needs at least two knots, the band's two edges" );
		if ( value.size() != x.size()*width || derivative.size() != x.size()*width )
			throw std::invalid_argument( name + ": " + std::to_string( x.size() ) + " knots of "
			                             + std::to_string( width ) + " components need "
			                             + std::to_string( x.size()*width ) + " values and derivatives, not "
			                             + std::to_string( value.size() ) + " and "
			                             + std::to_string( derivative.size() ) );
		for ( std::size_t i = 0; i < x.size(); ++i )
			if ( !std::isfinite( x[ i ] ) || ( i > 0 && !( x[ i ] > x[ i - 1 ] ) ) )
				throw std::invalid_argument( name + ": the knots must be finite and strictly increasing in psi_N" );
		for ( std::size_t i = 0; i < value.size(); ++i )
			if ( !std::isfinite( value[ i ] ) || !std::isfinite( derivative[ i ] ) )
				throw std::invalid_argument( name + ": a value or derivative is not finite" );
	}

	ProfileTable bandTable( BandProfile const &band, std::string const &slot )
	{
		band.check( "meq::bandTable" );
		if ( band.width != 1 )
			throw std::invalid_argument( "meq::bandTable: a profile table has one component per knot, and this "
			                             "band has " + std::to_string( band.width ) );
		if ( !( std::abs( band.x.front() ) <= bandEdgeAbscissaTolerance
		        && std::abs( band.x.back() - 1.0 ) <= bandEdgeAbscissaTolerance ) )
			throw std::invalid_argument( "meq::bandTable: a band table spans the whole plasma, psi_N from 0 at the "
			                             "inner label to 1 at the outer, and this one runs from "
			                             + number( band.x.front() ) + " to " + number( band.x.back() ) );
		if ( bandSlotIsPositive( slot ) )
		{
			BandMinimum const low = bandProfileMinimum( band );
			if ( !( low.value > 0.0 ) )
				throw std::invalid_argument( "meq::bandTable: \"" + slot + "\" is a density or a temperature, "
				                             "positive everywhere on the band, and its Hermite cubic reaches "
				                             + number( low.value ) + " at psi_N = " + number( low.at )
				                             + ": raise the boundary value, or the slope that overshoots there" );
		}
		ProfileTable out;
		out.abscissa = ProfileAbscissa::PsiN;
		out.band = true;
		for ( std::size_t i = 0; i < band.size(); ++i )
			out.knots.push_back( Knot{ band.x[ i ], band.value[ i ], band.derivative[ i ] } );
		out.knots.front().psi = 0.0;
		out.knots.back().psi = 1.0;
		return out;
	}
}
