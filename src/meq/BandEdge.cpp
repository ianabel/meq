#include "BandEdge.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>

namespace
{
	/// The extension's polynomial degree: a density's p + smoothness, a held
	/// profile's 2 at C^1 and 3 at C^2.
	int degreeOf( meq::BandEdgeKind kind, int order, int smoothness )
	{
		return kind == meq::BandEdgeKind::Held ? smoothness + 1 : order + 1 + smoothness;
	}

	/// f( t ) and df/dt for the edge's three data, one at a time: shape( datum )
	/// with datum 0 the value v, 1 the slope in t, w, and 2 the curvature in t,
	/// kappa (BandEdge.hpp's closed forms).
	void shape( meq::BandEdgeKind kind, int order, int smoothness, int datum, double t,
	            double &value, double &slope )
	{
		double const u = t - 1.0;
		if ( kind == meq::BandEdgeKind::Held )
		{
			if ( datum == 0 )
			{
				value = 1.0;
				slope = 0.0;
			}
			else if ( smoothness == 1 )
			{
				value = datum == 1 ? u + 0.5*u*u : 0.0;
				slope = datum == 1 ? 1.0 + u : 0.0;
			}
			else if ( datum == 1 )
			{
				value = u - u*u*u/3.0;
				slope = 1.0 - u*u;
			}
			else
			{
				value = 0.5*u*u + u*u*u/3.0;
				slope = u + u*u;
			}
			return;
		}

		// f = t^p g( u ), g = v + ( w - p v ) u + c2 u^2 at C^2 (c2 = 0 at
		// C^1), c2 = ( kappa - p ( p - 1 ) v - 2 p ( w - p v ) )/2. g and g'
		// per datum:
		int const p = order + 1;
		double const pp = static_cast<double>( p );
		double c2 = 0.0;  // c2's coefficient of this datum
		if ( smoothness == 2 )
			c2 = datum == 0 ? 0.5*( -pp*( pp - 1.0 ) + 2.0*pp*pp ) : ( datum == 1 ? -pp : 0.5 );
		double g = 0.0, gPrime = 0.0;
		if ( datum == 0 )
		{
			g = 1.0 - pp*u + c2*u*u;
			gPrime = -pp + 2.0*c2*u;
		}
		else if ( datum == 1 )
		{
			g = u + c2*u*u;
			gPrime = 1.0 + 2.0*c2*u;
		}
		else
		{
			g = c2*u*u;
			gPrime = 2.0*c2*u;
		}
		double const tp = std::pow( t, p );
		double const tpm1 = p == 1 ? 1.0 : std::pow( t, p - 1 );
		value = tp*g;
		slope = pp*tpm1*g + tp*gPrime;
	}

	/// Whether the first knot off the label carries the slope 3 f/t: a
	/// density vanishing as t^p, p >= 3, whose own Hermite cubic on the first
	/// interval, h^p tau^2 ( ( 3 - p ) + ( p - 2 ) tau ) for t^p, can go
	/// negative. At p <= 2 that cubic is t^p's own and the knot keeps its
	/// slope.
	bool firstKnotCubic( meq::BandEdgeKind kind, int order, int n )
	{
		return kind == meq::BandEdgeKind::Vanishing && order + 1 >= 3 && n >= 2;
	}

	/// The knots' weights at n intervals, six to a knot: value from ( v, w,
	/// kappa ), then slope in t from the same, at t = i/n, i < n, the first
	/// knot off the label as firstKnotCubic() says.
	std::vector<double> knotWeights( meq::BandEdgeKind kind, int order, int smoothness, int n )
	{
		bool const cubicFirst = firstKnotCubic( kind, order, n );
		std::vector<double> out;
		for ( int i = 0; i < n; ++i )
		{
			double const t = static_cast<double>( i )/n;
			std::array<double, 3> value{}, slope{};
			for ( int datum = 0; datum < 3; ++datum )
			{
				if ( datum == 2 && smoothness < 2 )
					continue;
				shape( kind, order, smoothness, datum, t, value[ datum ], slope[ datum ] );
				if ( cubicFirst && i == 1 )
					slope[ datum ] = 3.0*value[ datum ]/t;
			}
			out.insert( out.end(), value.begin(), value.end() );
			out.insert( out.end(), slope.begin(), slope.end() );
		}
		return out;
	}

	double hermite( double s, double f0, double m0, double f1, double m1 )
	{
		double const s2 = s*s, s3 = s2*s;
		return f0*( 2.0*s3 - 3.0*s2 + 1.0 ) + m0*( s3 - 2.0*s2 + s ) + f1*( -2.0*s3 + 3.0*s2 )
		       + m1*( s3 - s2 );
	}

	/// The minimum of the Hermite cubic through ( x0, f0, d0 ), ( x1, f1, d1 )
	/// on [ x0, x1 ]: at an end or at a root of its derivative inside.
	double hermiteMinimum( double x0, double f0, double d0, double x1, double f1, double d1 )
	{
		double const h = x1 - x0;
		double const m0 = d0*h;
		double const m1 = d1*h;
		// H( s ) = f0 + m0 s + c2 s^2 + c3 s^3 on s in [ 0, 1 ].
		double const c2 = 3.0*( f1 - f0 ) - 2.0*m0 - m1;
		double const c3 = 2.0*( f0 - f1 ) + m0 + m1;
		double low = std::min( f0, f1 );
		auto consider = [ & ]( double s )
		{
			if ( s > 0.0 && s < 1.0 )
				low = std::min( low, hermite( s, f0, m0, f1, m1 ) );
		};
		double const qa = 3.0*c3, qb = 2.0*c2, qc = m0;
		if ( qa == 0.0 )
		{
			if ( qb != 0.0 )
				consider( -qc/qb );
			return low;
		}
		double const disc = qb*qb - 4.0*qa*qc;
		if ( disc >= 0.0 )
		{
			double const root = std::sqrt( disc );
			consider( ( -qb - root )/( 2.0*qa ) );
			consider( ( -qb + root )/( 2.0*qa ) );
		}
		return low;
	}

	std::string number( double x )
	{
		char text[ 32 ];
		std::snprintf( text, sizeof text, "%.6g", x );
		return text;
	}
}

namespace meq
{
	BandEdgeKind bandEdgeKindOfSlot( std::string const &slot )
	{
		std::string const species = "species.";
		auto named = [ & ]( std::string const &tail )
		{
			return slot.size() > species.size() + tail.size() && slot.rfind( species, 0 ) == 0
			       && slot.compare( slot.size() - tail.size(), tail.size(), tail ) == 0;
		};
		if ( named( ".Density" ) || named( ".Distribution" ) )
			return BandEdgeKind::Vanishing;
		if ( named( ".Temperature" ) || slot == "Omega" )
			return BandEdgeKind::Held;
		throw std::invalid_argument(
			"meq: no band-edge extension for the slot \"" + slot + "\": a band table "
			"fills \"species.<Name>.Density\" or \"species.<Name>.Distribution\", which "
			"vanish at the labels, or \"species.<Name>.Temperature\" or \"Omega\", "
			"which are held; a mirror has no GGPrime, and MEQ computes the potential itself" );
	}

	namespace
	{
		bool orderable( std::string const &slot )
		{
			std::string const tail = ".Temperature";
			return slot == "Omega"
			       || ( slot.rfind( "species.", 0 ) == 0 && slot.size() > 8 + tail.size()
			            && slot.compare( slot.size() - tail.size(), tail.size(), tail ) == 0 );
		}

		int slotOrder( BandEdgeOptions const &options, std::string const &slot )
		{
			auto const found = options.slotOrders.find( slot );
			if ( found == options.slotOrders.end() )
				return 0;
			if ( !orderable( slot ) )
				throw std::invalid_argument( "meq: a vanishing order for the slot \"" + slot + "\": only a "
				                             "temperature or omega, held by default, takes one; a density's is the "
				                             "edge order" );
			if ( found->second < 1 )
				throw std::invalid_argument( "meq: the slot \"" + slot + "\"'s vanishing order is "
				                             + std::to_string( found->second ) + ": at least 1, t^q at the label, "
				                             "or leave it out to hold the profile" );
			return found->second;
		}
	}

	BandEdgeKind bandEdgeKindOfSlot( std::string const &slot, BandEdgeOptions const &options )
	{
		BandEdgeKind const kind = bandEdgeKindOfSlot( slot );
		return slotOrder( options, slot ) > 0 ? BandEdgeKind::Vanishing : kind;
	}

	BandEdgeExtension bandEdgeExtensionOf( BandEdgeOptions const &options, std::string const &slot )
	{
		BandEdgeKind const kind = bandEdgeKindOfSlot( slot );
		int const order = slotOrder( options, slot );
		if ( order == 0 )
			return BandEdgeExtension( options, kind );
		BandEdgeOptions at = options;
		at.edgeOrder = order - 1;
		return BandEdgeExtension( at, BandEdgeKind::Vanishing );
	}

	bool bandEdgeSignFree( std::string const &slot )
	{
		return slot == "Omega";
	}

	bool bandEdgeSlotIsRead( std::string const &slot )
	{
		return bandEdgeKindOfSlot( slot ) == BandEdgeKind::Vanishing
		       ? slot.size() > 8 && slot.compare( slot.size() - 8, 8, ".Density" ) == 0
		       : true;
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

	int bandEdgeIntervals( BandEdgeKind kind, int edgeOrder, int smoothness, double tolerance )
	{
		if ( !( tolerance > 0.0 ) )
			throw std::invalid_argument( "meq::bandEdgeIntervals: the tolerance must be positive" );
		if ( edgeOrder < 0 || ( smoothness != 1 && smoothness != 2 ) )
			throw std::invalid_argument( "meq::bandEdgeIntervals: the edge order must be at least 0 and "
			                             "the smoothness 1 or 2" );
		if ( degreeOf( kind, edgeOrder, smoothness ) <= 3 )
			return 1;

		// Measured: each datum's shape against its knots' Hermite cubics,
		// the last interval ending on the band edge's own ( value, slope ),
		// which the shape matches there.
		int const samples = 64;
		for ( int n = 2; n <= 100000; ++n )
		{
			std::vector<double> const w = knotWeights( kind, edgeOrder, smoothness, n );
			double worst = 0.0;
			for ( int datum = 0; datum < ( smoothness == 2 ? 3 : 2 ); ++datum )
			{
				double const edgeValue = datum == 0 ? 1.0 : 0.0;
				double const edgeSlope = datum == 1 ? 1.0 : 0.0;
				double const h = 1.0/n;
				for ( int i = 0; i < n; ++i )
				{
					double const f0 = w[ 6*i + datum ], m0 = w[ 6*i + 3 + datum ]*h;
					double const f1 = i + 1 < n ? w[ 6*( i + 1 ) + datum ] : edgeValue;
					double const m1 = ( i + 1 < n ? w[ 6*( i + 1 ) + 3 + datum ] : edgeSlope )*h;
					for ( int k = 1; k < samples; ++k )
					{
						double const s = static_cast<double>( k )/samples;
						double exact = 0.0, ignored = 0.0;
						shape( kind, edgeOrder, smoothness, datum, ( i + s )*h, exact, ignored );
						worst = std::max( worst, std::fabs( hermite( s, f0, m0, f1, m1 ) - exact ) );
					}
				}
			}
			if ( worst <= tolerance )
				return n;
		}
		throw std::logic_error( "meq::bandEdgeIntervals: no interval count up to 100000 holds the "
		                        "extension within " + number( tolerance ) );
	}

	BandEdgeExtension::BandEdgeExtension( BandEdgeOptions const &options, BandEdgeKind kindIn )
		: given( options ), profileKind( kindIn ), steps( 0 )
	{
		if ( !( options.alpha > 0.0 && options.alpha < 0.5 ) )
			throw std::invalid_argument( "meq::BandEdgeExtension: alpha must be in ( 0, 1/2 ), the band "
			                             "being [ alpha, 1 - alpha ]; it is " + number( options.alpha ) );
		if ( options.edgeOrder < 0 )
			throw std::invalid_argument( "meq::BandEdgeExtension: the edge order j must be at least 0 "
			                             "(F ~ t^j at the label, each density ~ t^( j + 1 ))" );
		if ( options.smoothness != 1 && options.smoothness != 2 )
			throw std::invalid_argument( "meq::BandEdgeExtension: the smoothness must be 1 or 2: every "
			                             "table is a C^1 Hermite cubic, so a C^0 join could not be what "
			                             "the source reads" );
		if ( !( options.tolerance >= 0.0 ) )
			throw std::invalid_argument( "meq::BandEdgeExtension: the tolerance must be positive, "
			                             "or 0 for the accuracy target's default" );
		if ( options.intervals < 0 )
			throw std::invalid_argument( "meq::BandEdgeExtension: the interval count must be at least 1, "
			                             "or 0 to derive it" );

		steps = options.intervals > 0
		        ? options.intervals
		        : bandEdgeIntervals( kindIn, options.edgeOrder, options.smoothness,
		                             options.tolerance > 0.0 ? options.tolerance : bandEdgeTolerance );
		weights = knotWeights( kindIn, options.edgeOrder, options.smoothness, steps );
	}

	void BandEdgeExtension::checkEnds( BandProfile const &band, char const *who ) const
	{
		band.check( who );
		double const alpha = given.alpha;
		if ( !( std::fabs( band.x.front() - alpha ) <= bandEdgeAbscissaTolerance
		        && std::fabs( band.x.back() - ( 1.0 - alpha ) ) <= bandEdgeAbscissaTolerance ) )
			throw std::invalid_argument(
				std::string( who ) + ": a band table runs from psi_N = alpha to 1 - alpha, here "
				+ number( alpha ) + " to " + number( 1.0 - alpha ) + " ([output] MirrorBandEdge), and "
				"this one runs from " + number( band.x.front() ) + " to " + number( band.x.back() )
				+ ": one alpha, which both codes read" );
	}

	namespace
	{
		/// One side's geometry: the label, the edge knot and its neighbour,
		/// D, and the weights that take the two knots' data to kappa =
		/// D^2 f''( edge ), f'' the band's own Hermite cubic's on the edge
		/// interval: kappa = kEdgeValue f_e + kEdgeSlope d_e + kNextValue f_n
		/// + kNextSlope d_n.
		struct Side
		{
			double label;
			std::size_t edge, next;
			double distance;
			double kEdgeValue, kEdgeSlope, kNextValue, kNextSlope;
		};

		Side sideOf( BandProfile const &band, int side )
		{
			std::size_t const n = band.size();
			Side s;
			s.label = side == 0 ? 0.0 : 1.0;
			s.edge = side == 0 ? 0 : n - 1;
			s.next = side == 0 ? 1 : n - 2;
			s.distance = band.x[ s.edge ] - s.label;
			// f''( edge ) on the interval from the edge towards the band,
			// with h signed from the edge to its neighbour:
			// f'' = 6 ( f_n - f_e )/h^2 - ( 4 d_e + 2 d_n )/h.
			double const h = band.x[ s.next ] - band.x[ s.edge ];
			double const d2 = s.distance*s.distance;
			s.kEdgeValue = -6.0/( h*h )*d2;
			s.kNextValue = 6.0/( h*h )*d2;
			s.kEdgeSlope = -4.0/h*d2;
			s.kNextSlope = -2.0/h*d2;
			return s;
		}
	}

	BandProfile BandEdgeExtension::apply( BandProfile const &band ) const
	{
		checkEnds( band, "meq::BandEdgeExtension::apply" );
		std::size_t const width = band.width;
		std::size_t const n = band.size();
		std::size_t const extra = static_cast<std::size_t>( steps );

		BandProfile out;
		out.width = width;
		out.x.resize( n + 2*extra );
		out.value.assign( out.x.size()*width, 0.0 );
		out.derivative.assign( out.x.size()*width, 0.0 );

		for ( std::size_t i = 0; i < n; ++i )
		{
			out.x[ extra + i ] = band.x[ i ];
			for ( std::size_t c = 0; c < width; ++c )
			{
				out.value[ ( extra + i )*width + c ] = band.value[ i*width + c ];
				out.derivative[ ( extra + i )*width + c ] = band.derivative[ i*width + c ];
			}
		}

		// Inner: rows 0 .. extra - 1, ascending in t. Outer: from the last
		// row down, ascending in t.
		for ( int side = 0; side < 2; ++side )
		{
			Side const s = sideOf( band, side );
			for ( std::size_t i = 0; i < extra; ++i )
			{
				double const *w = &weights[ 6*i ];
				double const t = static_cast<double>( i )/steps;
				std::size_t const row = side == 0 ? i : out.x.size() - 1 - i;
				out.x[ row ] = i == 0 ? s.label : s.label + s.distance*t;
				for ( std::size_t c = 0; c < width; ++c )
				{
					double const v = band.value[ s.edge*width + c ];
					double const slope = band.derivative[ s.edge*width + c ];
					double const inT = s.distance*slope;
					double const kappa = given.smoothness == 2
						? s.kEdgeValue*v + s.kEdgeSlope*slope + s.kNextValue*band.value[ s.next*width + c ]
						  + s.kNextSlope*band.derivative[ s.next*width + c ]
						: 0.0;
					out.value[ row*width + c ] = w[ 0 ]*v + w[ 1 ]*inT + w[ 2 ]*kappa;
					out.derivative[ row*width + c ] = ( w[ 3 ]*v + w[ 4 ]*inT + w[ 5 ]*kappa )/s.distance;
				}
			}
		}
		return out;
	}

	BandProfile BandEdgeExtension::extend( BandProfile const &band, bool signFree ) const
	{
		BandProfile out = apply( band );
		if ( signFree )
			return out;

		std::size_t const width = out.width;
		std::size_t const extra = static_cast<std::size_t>( steps );
		std::size_t const last = out.size() - 1;
		bool const vanishing = profileKind == BandEdgeKind::Vanishing;
		for ( int side = 0; side < 2; ++side )
			for ( std::size_t c = 0; c < width; ++c )
			{
				std::size_t const edgeRow = side == 0 ? extra : last - extra;
				double const v = out.value[ edgeRow*width + c ];
				double const s = out.derivative[ edgeRow*width + c ];
				char const *where = side == 0 ? "inner" : "outer";
				if ( vanishing ? v < 0.0 : !( v != 0.0 ) )
					throw std::invalid_argument(
						std::string( "meq::BandEdgeExtension: the " ) + where + " band edge's value of "
						"component " + std::to_string( c ) + " is " + number( v )
						+ ( vanishing ? ", and a density, or a vanishing temperature, is not negative"
						              : ", and a temperature is not zero" ) );

				// Every interval from the label to the band edge, the one
				// ending on the edge's own knot included, as the source reads
				// them.
				double low = std::numeric_limits<double>::infinity();
				for ( std::size_t i = 0; i < extra; ++i )
				{
					std::size_t const a = side == 0 ? i : last - i - 1;
					std::size_t const b = a + 1;
					low = std::min( low, hermiteMinimum( out.x[ a ], out.value[ a*width + c ],
					                                     out.derivative[ a*width + c ], out.x[ b ],
					                                     out.value[ b*width + c ],
					                                     out.derivative[ b*width + c ] ) );
				}
				// And the polynomial itself, which the first knot's cubic can
				// hide in a sliver beside the label: a density's t^p g( u ),
				// g( u ) = v + ( w - p v ) u + c2 u^2 on u in [ -1, 0 ].
				if ( vanishing )
				{
					double const p = given.edgeOrder + 1.0;
					Side const sd = sideOf( band, side );
					double const slopeT = sd.distance*band.derivative[ sd.edge*width + c ];
					double const kappa = given.smoothness == 2
						? sd.kEdgeValue*v + sd.kEdgeSlope*band.derivative[ sd.edge*width + c ]
						  + sd.kNextValue*band.value[ sd.next*width + c ]
						  + sd.kNextSlope*band.derivative[ sd.next*width + c ]
						: 0.0;
					double const c1 = slopeT - p*v;
					double const c2 = given.smoothness == 2 ? 0.5*( kappa - p*( p - 1.0 )*v - 2.0*p*c1 ) : 0.0;
					double g = std::min( v, v - c1 + c2 );
					if ( c2 != 0.0 )
					{
						double const u = -c1/( 2.0*c2 );
						if ( u > -1.0 && u < 0.0 )
							g = std::min( g, v + c1*u + c2*u*u );
					}
					low = std::min( low, g );
				}
				double const signedLow = v >= 0.0 ? low : -low;
				// A density's zero at its label is reached by a cubic whose
				// rounding may sit a few ulps of the edge value below it.
				double const floor = -64.0*std::numeric_limits<double>::epsilon()*std::fabs( v );
				if ( vanishing ? signedLow < floor : !( signedLow > 0.0 ) )
				{
					double const w = s*( out.x[ edgeRow ] - ( side == 0 ? 0.0 : 1.0 ) );
					throw std::invalid_argument(
						std::string( "meq::BandEdgeExtension: the " ) + where + " extension of component "
						+ std::to_string( c ) + ( vanishing ? " goes negative" : " changes sign" )
						+ ", reaching " + number( low ) + ", from the band edge's value " + number( v )
						+ " and slope " + number( s ) + " in psi_N, " + number( w )
						+ " across the gap to the label. "
						+ ( vanishing
						    ? "At C^1 a density extended at edge order j stays non-negative while that "
						      "product is at most ( j + 2 ) times the value: raise BandEdgeOrder, or let "
						      "the profile fall less steeply into the band edge"
						    : "At C^1 a held profile keeps its sign while that product is less than "
						      "twice the value: let the profile reach the band edge less steeply" ) );
				}
			}
		return out;
	}

	BandProfile BandEdgeExtension::derivative( BandProfile const &band, BandProfile const &direction ) const
	{
		band.check( "meq::BandEdgeExtension::derivative" );
		if ( direction.x != band.x || direction.width != band.width )
			throw std::invalid_argument( "meq::BandEdgeExtension::derivative: the direction must be on "
			                             "the band's own knots, at its width" );
		return apply( direction );
	}

	BandProfile BandEdgeExtension::transpose( BandProfile const &band, BandProfile const &cotangent ) const
	{
		checkEnds( band, "meq::BandEdgeExtension::transpose" );
		std::size_t const width = band.width;
		std::size_t const n = band.size();
		std::size_t const extra = static_cast<std::size_t>( steps );
		if ( cotangent.width != width || cotangent.size() != n + 2*extra
		     || cotangent.value.size() != cotangent.size()*width
		     || cotangent.derivative.size() != cotangent.size()*width )
			throw std::invalid_argument( "meq::BandEdgeExtension::transpose: the cotangent must be on "
			                             "apply( band )'s knots, " + std::to_string( n + 2*extra )
			                             + " of them, at the band's width" );

		BandProfile out;
		out.x = band.x;
		out.width = width;
		out.value.assign( n*width, 0.0 );
		out.derivative.assign( n*width, 0.0 );

		for ( std::size_t i = 0; i < n; ++i )
			for ( std::size_t c = 0; c < width; ++c )
			{
				out.value[ i*width + c ] = cotangent.value[ ( extra + i )*width + c ];
				out.derivative[ i*width + c ] = cotangent.derivative[ ( extra + i )*width + c ];
			}

		for ( int side = 0; side < 2; ++side )
		{
			Side const s = sideOf( band, side );
			for ( std::size_t c = 0; c < width; ++c )
			{
				// The cotangents of v, of w = D slope and of kappa, summed over
				// the side's knots, then carried back to the band's data.
				double barV = 0.0, barW = 0.0, barKappa = 0.0;
				for ( std::size_t i = 0; i < extra; ++i )
				{
					double const *w = &weights[ 6*i ];
					std::size_t const row = side == 0 ? i : cotangent.size() - 1 - i;
					double const barValue = cotangent.value[ row*width + c ];
					double const barSlope = cotangent.derivative[ row*width + c ]/s.distance;
					barV += w[ 0 ]*barValue + w[ 3 ]*barSlope;
					barW += w[ 1 ]*barValue + w[ 4 ]*barSlope;
					barKappa += w[ 2 ]*barValue + w[ 5 ]*barSlope;
				}
				out.value[ s.edge*width + c ] += barV;
				out.derivative[ s.edge*width + c ] += s.distance*barW;
				if ( given.smoothness == 2 )
				{
					out.value[ s.edge*width + c ] += s.kEdgeValue*barKappa;
					out.derivative[ s.edge*width + c ] += s.kEdgeSlope*barKappa;
					out.value[ s.next*width + c ] += s.kNextValue*barKappa;
					out.derivative[ s.next*width + c ] += s.kNextSlope*barKappa;
				}
			}
		}
		return out;
	}

	ProfileTable BandEdgeExtension::table( BandProfile const &band, bool signFree ) const
	{
		if ( band.width != 1 )
			throw std::invalid_argument( "meq::BandEdgeExtension::table: a profile table has one component "
			                             "per knot, and this band has " + std::to_string( band.width ) );
		BandProfile const full = extend( band, signFree );
		ProfileTable out;
		out.abscissa = ProfileAbscissa::PsiN;
		for ( std::size_t i = 0; i < full.size(); ++i )
			out.knots.push_back( Knot{ full.x[ i ], full.value[ i ], full.derivative[ i ] } );
		return out;
	}
}
