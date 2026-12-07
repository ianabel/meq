#include "Profiles.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <fstream>
#include <istream>
#include <limits>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace
{

	// The Hermite basis on the unit interval, and its derivatives with respect to
	// the local coordinate t = ( x - x_l )/delta.
	//
	//   h00 = 2t^3 - 3t^2 + 1   h10 = t^3 - 2t^2 + t
	//   h01 = -2t^3 + 3t^2      h11 = t^3 - t^2

	inline double h00( double t )
	{
		return ( 1.0 + 2.0*t )*( 1.0 - t )*( 1.0 - t );
	}

	inline double h10( double t )
	{
		return t*( 1.0 - t )*( 1.0 - t );
	}

	inline double h01( double t )
	{
		return t*t*( 3.0 - 2.0*t );
	}

	inline double h11( double t )
	{
		return t*t*( t - 1.0 );
	}

	inline double h00Prime( double t )
	{
		return 6.0*t*( t - 1.0 );
	}

	inline double h10Prime( double t )
	{
		return 3.0*t*t - 4.0*t + 1.0;
	}

	inline double h01Prime( double t )
	{
		return 6.0*t*( 1.0 - t );
	}

	inline double h11Prime( double t )
	{
		return t*( 3.0*t - 2.0 );
	}

	// ... and the second derivatives, which a source whose F is itself a
	// psi-derivative needs. Linear in t, hence the jump at a shared knot.

	inline double h00DoublePrime( double t )
	{
		return 12.0*t - 6.0;
	}

	inline double h10DoublePrime( double t )
	{
		return 6.0*t - 4.0;
	}

	inline double h01DoublePrime( double t )
	{
		return 6.0 - 12.0*t;
	}

	inline double h11DoublePrime( double t )
	{
		return 6.0*t - 2.0;
	}

	// ... and the third, constant on an interval: what a source's d2F/dpsi2
	// reads where its dF/dpsi already reads a second derivative.
	constexpr double h00ThirdPrime = 12.0;
	constexpr double h10ThirdPrime = 6.0;
	constexpr double h01ThirdPrime = -12.0;
	constexpr double h11ThirdPrime = 6.0;

	/*
	 * THE CONTINUATION PAST A TABLE'S END, at signed distance d from it and
	 * width w: value f_e + f_e' g, slope f_e' g', curvature f_e' g''. A
	 * quadratic taper, g = d ( 1 - |d|/2w ) out to |d| = w and flat at
	 * +-w/2 beyond, so value and slope are continuous at the end (g' = 1
	 * there) and at w (g' = 0 there), and the continuation is bounded.
	 * meq::SourceView's profileContinuation() is this, to the operation.
	 */
	void continuation( double d, double width, double &g, double &gPrime, double &gDouble )
	{
		double const sign = d < 0.0 ? -1.0 : 1.0;
		double const u = std::abs( d )/width;
		if ( u >= 1.0 )
		{
			g = 0.5*sign*width;
			gPrime = 0.0;
			gDouble = 0.0;
			return;
		}
		g = sign*width*( u - 0.5*u*u );
		gPrime = 1.0 - u;
		gDouble = -sign/width;
	}

	// Reject the values that would turn into a silently wrong interpolant later.
	void checkTable( std::vector<meq::Knot> const & data )
	{
		if ( data.size() < 2 )
			throw std::invalid_argument( "meq::SplineProfile: a spline needs at least two knots" );

		for ( std::size_t i = 0; i < data.size(); ++i )
		{
			if ( !std::isfinite( data[ i ].psi ) || !std::isfinite( data[ i ].value ) || !std::isfinite( data[ i ].derivative ) )
				throw std::invalid_argument( "meq::SplineProfile: knot data must be finite" );

			if ( i > 0 && !( data[ i - 1 ].psi < data[ i ].psi ) )
				throw std::invalid_argument( "meq::SplineProfile: knots must be strictly increasing in psi" );
		}
	}

}

namespace meq
{

	void TableWeights::add( std::size_t entry, double value, double slope )
	{
		if ( count == capacity )
			throw std::length_error( "meq::TableWeights: more table entries at one point than "
			                         "the capacity; a profile reading one table this many "
			                         "times over is not one this tree builds" );
		data[ count ] = TableWeight{ entry, value, slope };
		++count;
	}

	double Profile::thirdPrime( double ) const
	{
		throw std::logic_error( "meq::Profile::thirdPrime: this profile gives no third derivative, which "
		                        "a source differentiating its profiles twice reads for the exact slope of "
		                        "its reaction (Source::d2FdPsi2()) and its labels' face term" );
	}

	void Profile::curvatureWeights( double, SplineProfile const &table, double, TableWeights & ) const
	{
		std::vector<SplineProfile const *> held;
		tables( held );
		for ( SplineProfile const *one : held )
			if ( one == &table )
				throw std::logic_error( "meq::Profile::curvatureWeights: this profile reads the table and "
				                        "gives no weights for its curvature, which a source's dF/dpsi reads "
				                        "(Source::tableDerivativesOfDFdPsi())" );
	}

	void Profile::continuousCurvature( double psi, double &curvature, double &slope ) const
	{
		curvature = doublePrime( psi );
		slope = thirdPrime( psi );
	}

	void Profile::continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
	                                          TableWeights &out ) const
	{
		curvatureWeights( psi, table, scale, out );
	}

	namespace
	{
		thread_local bool continuousCurvatureActive = false;
	}

	ContinuousCurvature::ContinuousCurvature()
		: previous( continuousCurvatureActive )
	{
		continuousCurvatureActive = true;
	}

	ContinuousCurvature::~ContinuousCurvature()
	{
		continuousCurvatureActive = previous;
	}

	bool ContinuousCurvature::inForce()
	{
		return continuousCurvatureActive;
	}

	void curvatureLevel( Profile const &profile, double psi, double &curvature, double &slope )
	{
		if ( continuousCurvatureActive )
		{
			profile.continuousCurvature( psi, curvature, slope );
			return;
		}
		curvature = profile.doublePrime( psi );
		slope = profile.thirdPrime( psi );
	}

	double curvatureLevel( Profile const &profile, double psi )
	{
		if ( !continuousCurvatureActive )
			return profile.doublePrime( psi );
		double curvature = 0.0, slope = 0.0;
		profile.continuousCurvature( psi, curvature, slope );
		return curvature;
	}

	void curvatureLevelWeights( Profile const &profile, double psi, SplineProfile const &table, double scale,
	                            TableWeights &out )
	{
		if ( continuousCurvatureActive )
			profile.continuousCurvatureWeights( psi, table, scale, out );
		else
			profile.curvatureWeights( psi, table, scale, out );
	}

	ConstantProfile::ConstantProfile( double value )
		: constantValue( value )
	{
	}

	double ConstantProfile::operator()( double ) const
	{
		return constantValue;
	}

	double ConstantProfile::prime( double ) const
	{
		return 0.0;
	}

	double ConstantProfile::doublePrime( double ) const
	{
		return 0.0;
	}

	double ConstantProfile::thirdPrime( double ) const
	{
		return 0.0;
	}

	double ConstantProfile::value() const
	{
		return constantValue;
	}

	ScaledProfile::ScaledProfile( std::shared_ptr<Profile const> inner, double scale )
		: innerProfile( std::move( inner ) ), scaleFactor( scale )
	{
		if ( !innerProfile )
			throw std::invalid_argument( "meq::ScaledProfile: the profile to scale must not be null" );
		if ( !std::isfinite( scaleFactor ) )
			throw std::invalid_argument( "meq::ScaledProfile: the scale must be finite" );
	}

	double ScaledProfile::operator()( double psi ) const
	{
		return scaleFactor*( *innerProfile )( psi );
	}

	double ScaledProfile::prime( double psi ) const
	{
		return scaleFactor*innerProfile->prime( psi );
	}

	double ScaledProfile::doublePrime( double psi ) const
	{
		return scaleFactor*innerProfile->doublePrime( psi );
	}

	double ScaledProfile::thirdPrime( double psi ) const
	{
		return scaleFactor*innerProfile->thirdPrime( psi );
	}

	void ScaledProfile::curvatureWeights( double psi, SplineProfile const &table, double scale,
	                                      TableWeights &out ) const
	{
		innerProfile->curvatureWeights( psi, table, scaleFactor*scale, out );
	}

	void ScaledProfile::continuousCurvature( double psi, double &curvature, double &slope ) const
	{
		innerProfile->continuousCurvature( psi, curvature, slope );
		curvature *= scaleFactor;
		slope *= scaleFactor;
	}

	void ScaledProfile::continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
	                                                TableWeights &out ) const
	{
		innerProfile->continuousCurvatureWeights( psi, table, scaleFactor*scale, out );
	}

	void ScaledProfile::tableWeights( double psi, SplineProfile const &table,
	                                  double valueScale, double slopeScale,
	                                  TableWeights &out ) const
	{
		innerProfile->tableWeights( psi, table, scaleFactor*valueScale,
		                            scaleFactor*slopeScale, out );
	}

	void ScaledProfile::tables( std::vector<SplineProfile const *> &out ) const
	{
		innerProfile->tables( out );
	}

	void ScaledProfile::valueAndDerivatives( double psi, double &value, double &slope, double &curvature ) const
	{
		innerProfile->valueAndDerivatives( psi, value, slope, curvature );
		value *= scaleFactor;
		slope *= scaleFactor;
		curvature *= scaleFactor;
	}

	void ScaledProfile::tableReach( double low, double high, TableReach &out ) const
	{
		innerProfile->tableReach( low, high, out );
	}

	Profile const & ScaledProfile::unscaled() const
	{
		return *innerProfile;
	}

	double ScaledProfile::scale() const
	{
		return scaleFactor;
	}

	HermiteCubicSpline::HermiteCubicSpline( double lower, double upper, double fLower, double fUpper, double fPrimeLower, double fPrimeUpper )
		: xLower( lower ), xUpper( upper ), delta( upper - lower ),
		  fLower( fLower ), fUpper( fUpper ),
		  fPrimeLower( fPrimeLower ), fPrimeUpper( fPrimeUpper )
	{
		if ( !( lower < upper ) )
			throw std::invalid_argument( "meq::HermiteCubicSpline: the interval must have positive width" );
	}

	HermiteCubicSpline::HermiteCubicSpline( Knot const & lower, Knot const & upper )
		: HermiteCubicSpline( lower.psi, upper.psi, lower.value, upper.value, lower.derivative, upper.derivative )
	{
	}

	double HermiteCubicSpline::operator()( double x ) const
	{
		if ( x <= xLower )
			return fLower;
		if ( x >= xUpper )
			return fUpper;

		double const t = ( x - xLower )/delta;

		return fLower*h00( t ) + fPrimeLower*delta*h10( t ) + fUpper*h01( t ) + fPrimeUpper*delta*h11( t );
	}

	double HermiteCubicSpline::prime( double x ) const
	{
		// Strictly outside the interval the interpolant is extended by a constant,
		// whose derivative is zero. At the endpoints themselves the tabulated
		// one-sided derivative is the right answer, so the comparisons here are
		// strict where operator()'s are not.
		if ( x < xLower || x > xUpper )
			return 0.0;

		double const t = ( x - xLower )/delta;

		return ( fLower*h00Prime( t ) + fPrimeLower*delta*h10Prime( t ) + fUpper*h01Prime( t ) + fPrimeUpper*delta*h11Prime( t ) )/delta;
	}

	double HermiteCubicSpline::doublePrime( double x ) const
	{
		// Same convention as prime(): the constant extension outside the interval
		// has a zero second derivative, and the comparisons are strict so that an
		// endpoint gets this interval's answer rather than the extension's.
		if ( x < xLower || x > xUpper )
			return 0.0;

		double const t = ( x - xLower )/delta;

		return ( fLower*h00DoublePrime( t ) + fPrimeLower*delta*h10DoublePrime( t )
		         + fUpper*h01DoublePrime( t ) + fPrimeUpper*delta*h11DoublePrime( t ) )/( delta*delta );
	}

	double HermiteCubicSpline::thirdPrime( double x ) const
	{
		if ( x < xLower || x > xUpper )
			return 0.0;

		return ( fLower*h00ThirdPrime + fPrimeLower*delta*h10ThirdPrime
		         + fUpper*h01ThirdPrime + fPrimeUpper*delta*h11ThirdPrime )/( delta*delta*delta );
	}

	std::pair<double,double> HermiteCubicSpline::interval() const
	{
		return std::make_pair( xLower, xUpper );
	}

	std::pair<double,double> HermiteCubicSpline::values() const
	{
		return std::make_pair( fLower, fUpper );
	}

	std::pair<double,double> HermiteCubicSpline::derivatives() const
	{
		return std::make_pair( fPrimeLower, fPrimeUpper );
	}

	SplineProfile::SplineProfile( std::vector<Knot> data )
		: knotData( std::move( data ) )
	{
		checkTable( knotData );
		indexKnots();
	}

	void SplineProfile::indexKnots()
	{
		equallySpaced = uniformKnots();
		firstKnot = knotData.front().psi;
		double const span = knotData.back().psi - knotData.front().psi;
		inverseSpacing = static_cast<double>( numIntervals() )/span;
		bucketStart.clear();
		if ( equallySpaced )
			return;

		/*
		 * UNEQUAL KNOTS: buckets no wider than the narrowest interval, each
		 * holding the interval its left edge lies in (std::upper_bound's, as
		 * findInterval() would give it), so the guess for any psi is its
		 * bucket's interval and off by at most a knot, rounding aside. The
		 * guess decides nothing: findInterval() walks to the interval that
		 * holds psi, which is unique. More than maxBucketsPerInterval
		 * buckets an interval keeps the binary search.
		 */
		double narrowest = span;
		for ( std::size_t i = 0; i + 1 < knotData.size(); ++i )
			narrowest = std::min( narrowest, knotData[ i + 1 ].psi - knotData[ i ].psi );
		double const wanted = std::ceil( span/narrowest );
		if ( !( wanted <= maxBucketsPerInterval*static_cast<double>( numIntervals() ) ) )
			return;
		std::size_t const buckets = static_cast<std::size_t>( wanted );
		inverseSpacing = static_cast<double>( buckets )/span;
		bucketStart.resize( buckets );
		for ( std::size_t b = 0; b < buckets; ++b )
		{
			double const edge = firstKnot + static_cast<double>( b )/inverseSpacing;
			auto const above = std::upper_bound( knotData.begin(), knotData.end(), edge,
				[]( double x, Knot const & knot ) { return x < knot.psi; } );
			std::size_t const index = above == knotData.begin()
				? 0 : static_cast<std::size_t>( above - knotData.begin() ) - 1;
			bucketStart[ b ] = static_cast<std::uint32_t>( std::min( index, numIntervals() - 1 ) );
		}
	}

	SplineProfile::SplineProfile( RealFunction f, RealFunction fPrime, unsigned int intervals )
	{
		if ( intervals == 0 )
			throw std::invalid_argument( "meq::SplineProfile: need at least one interval" );
		if ( !f || !fPrime )
			throw std::invalid_argument( "meq::SplineProfile: both the function and its derivative must be supplied" );

		double const deltaPsi = 1.0/intervals;

		knotData.reserve( intervals + 1 );
		for ( unsigned int i = 0; i <= intervals; ++i )
		{
			// The last knot is set to exactly 1.0 rather than intervals*deltaPsi so
			// that domain() is exactly [ 0, 1 ].
			double const psi = ( i == intervals ) ? 1.0 : i*deltaPsi;
			knotData.push_back( Knot{ psi, f( psi ), fPrime( psi ) } );
		}

		checkTable( knotData );
		indexKnots();
	}

	SplineProfile SplineProfile::fromStream( std::istream & is )
	{
		std::vector<Knot> data;
		std::string line;

		while ( std::getline( is, line ) )
		{
			std::size_t const firstNonBlank = line.find_first_not_of( " \t\r\f\v" );

			// A blank line marks the end of the table, so that several profiles can
			// live in one stream.
			if ( firstNonBlank == std::string::npos )
				break;

			if ( line[ firstNonBlank ] == '#' )
				continue;

			std::istringstream lineStream( line );
			Knot knot{ 0.0, 0.0, 0.0 };
			if ( !( lineStream >> knot.psi >> knot.value >> knot.derivative ) )
				throw std::runtime_error( "meq::SplineProfile: cannot parse 'psi f(psi) f'(psi)' from line: " + line );

			data.push_back( knot );
		}

		if ( data.size() < 2 )
			throw std::runtime_error( "meq::SplineProfile: fewer than two knots read from stream" );

		return SplineProfile( std::move( data ) );
	}

	SplineProfile SplineProfile::fromFile( std::string const & fileName )
	{
		std::ifstream file( fileName );

		if ( !file )
			throw std::runtime_error( "meq::SplineProfile::fromFile: cannot open '" + fileName + "'" );

		try
		{
			return fromStream( file );
		}
		catch ( std::exception const & e )
		{
			throw std::runtime_error( "meq::SplineProfile::fromFile: error reading '" + fileName + "': " + e.what() );
		}
	}

	std::size_t SplineProfile::findInterval( double psi ) const
	{
		/*
		 * ON EQUALLY SPACED KNOTS, ONE MULTIPLY: the guess ( psi - psi_0 )/h,
		 * then moved until knot i is at or below psi and knot i + 1 above it,
		 * clamped as below -- which is std::upper_bound's answer exactly, the
		 * guess being off by at most a knot where rounding puts psi beside
		 * one.
		 */
		if ( equallySpaced )
		{
			std::size_t const last = numIntervals() - 1;
			double const guess = ( psi - firstKnot )*inverseSpacing;
			std::size_t i = 0;
			if ( guess >= static_cast<double>( last ) || std::isnan( guess ) )
				i = last;
			else if ( guess > 0.0 )
				i = static_cast<std::size_t>( guess );
			while ( i > 0 && knotData[ i ].psi > psi )
				--i;
			while ( i < last && knotData[ i + 1 ].psi <= psi )
				++i;
			return i;
		}

		/*
		 * ON UNEQUAL KNOTS, THE BUCKET'S INTERVAL, moved as above to the one
		 * interval with knot i at or below psi and knot i + 1 above it --
		 * std::upper_bound's answer, clamped as below -- so the lattice
		 * changes how the interval is found and never which.
		 */
		if ( !bucketStart.empty() )
		{
			std::size_t const last = numIntervals() - 1;
			double const guess = ( psi - firstKnot )*inverseSpacing;
			std::size_t i = 0;
			if ( guess >= static_cast<double>( bucketStart.size() ) || std::isnan( guess ) )
				i = last;
			else if ( guess > 0.0 )
				i = bucketStart[ static_cast<std::size_t>( guess ) ];
			while ( i > 0 && knotData[ i ].psi > psi )
				--i;
			while ( i < last && knotData[ i + 1 ].psi <= psi )
				++i;
			return i;
		}

		// First knot strictly beyond psi; the interval we want starts at the knot
		// before it. A psi sitting exactly on an interior knot lands on the
		// interval starting there, and since the interpolant matches both value and
		// derivative at every knot, the neighbouring interval would have answered
		// identically.
		auto const above = std::upper_bound( knotData.begin(), knotData.end(), psi,
			[]( double x, Knot const & knot ) { return x < knot.psi; } );

		if ( above == knotData.begin() )
			return 0;

		std::size_t const index = static_cast<std::size_t>( above - knotData.begin() ) - 1;

		return std::min( index, numIntervals() - 1 );
	}

	double SplineProfile::operator()( double psi ) const
	{
		// THE CONTINUATION past either end: the end knot's value and slope
		// carried on and tapered flat, so value and slope are continuous --
		// and with them dF/dpsi of a source reading the value. See the class.
		Knot const &first = knotData.front();
		Knot const &last = knotData.back();
		double const width = tableContinuationWidth*( last.psi - first.psi );
		double g = 0.0, gPrime = 0.0, gDouble = 0.0;
		if ( psi <= first.psi )
		{
			continuation( psi - first.psi, width, g, gPrime, gDouble );
			return first.value + first.derivative*g;
		}
		if ( psi >= last.psi )
		{
			continuation( psi - last.psi, width, g, gPrime, gDouble );
			return last.value + last.derivative*g;
		}

		return intervalValue( findInterval( psi ), psi );
	}

	double SplineProfile::prime( double psi ) const
	{
		Knot const &first = knotData.front();
		Knot const &last = knotData.back();
		double const width = tableContinuationWidth*( last.psi - first.psi );
		double g = 0.0, gPrime = 0.0, gDouble = 0.0;
		if ( psi < first.psi )
		{
			continuation( psi - first.psi, width, g, gPrime, gDouble );
			return first.derivative*gPrime;
		}
		if ( psi > last.psi )
		{
			continuation( psi - last.psi, width, g, gPrime, gDouble );
			return last.derivative*gPrime;
		}

		return intervalSlope( findInterval( psi ), psi );
	}

	double SplineProfile::doublePrime( double psi ) const
	{
		Knot const &first = knotData.front();
		Knot const &last = knotData.back();
		double const width = tableContinuationWidth*( last.psi - first.psi );
		double g = 0.0, gPrime = 0.0, gDouble = 0.0;
		if ( psi < first.psi )
		{
			continuation( psi - first.psi, width, g, gPrime, gDouble );
			return first.derivative*gDouble;
		}
		if ( psi > last.psi )
		{
			continuation( psi - last.psi, width, g, gPrime, gDouble );
			return last.derivative*gDouble;
		}

		return intervalCurvature( findInterval( psi ), psi );
	}

	void SplineProfile::intervalValues( std::size_t i, double psi, double &value, double &slope,
	                                    double &curvature ) const
	{
		value = intervalValue( i, psi );
		slope = intervalSlope( i, psi );
		curvature = intervalCurvature( i, psi );
	}

	/*
	 * HermiteCubicSpline's operator(), prime() and doublePrime() on
	 * [ knot i, knot i + 1 ], to the operation: the clamp in value() at
	 * either end and the derivatives' zero strictly outside, which inside
	 * the table only the value's clamp ever takes.
	 */
	double SplineProfile::intervalValue( std::size_t i, double psi ) const
	{
		Knot const &lower = knotData[ i ];
		Knot const &upper = knotData[ i + 1 ];
		if ( psi <= lower.psi )
			return lower.value;
		if ( psi >= upper.psi )
			return upper.value;
		double const delta = upper.psi - lower.psi;
		double const t = ( psi - lower.psi )/delta;
		return lower.value*h00( t ) + lower.derivative*delta*h10( t ) + upper.value*h01( t )
		       + upper.derivative*delta*h11( t );
	}

	double SplineProfile::intervalSlope( std::size_t i, double psi ) const
	{
		Knot const &lower = knotData[ i ];
		Knot const &upper = knotData[ i + 1 ];
		if ( psi < lower.psi || psi > upper.psi )
			return 0.0;
		double const delta = upper.psi - lower.psi;
		double const t = ( psi - lower.psi )/delta;
		return ( lower.value*h00Prime( t ) + lower.derivative*delta*h10Prime( t ) + upper.value*h01Prime( t )
		         + upper.derivative*delta*h11Prime( t ) )/delta;
	}

	double SplineProfile::intervalCurvature( std::size_t i, double psi ) const
	{
		Knot const &lower = knotData[ i ];
		Knot const &upper = knotData[ i + 1 ];
		if ( psi < lower.psi || psi > upper.psi )
			return 0.0;
		double const delta = upper.psi - lower.psi;
		double const t = ( psi - lower.psi )/delta;
		return ( lower.value*h00DoublePrime( t ) + lower.derivative*delta*h10DoublePrime( t )
		         + upper.value*h01DoublePrime( t ) + upper.derivative*delta*h11DoublePrime( t ) )
		       /( delta*delta );
	}

	void SplineProfile::valueAndDerivatives( double psi, double &value, double &slope, double &curvature ) const
	{
		/*
		 * operator(), prime() and doublePrime() above, each branch as its
		 * own: the value continues from an end AT the end knot (<=, >=), the
		 * derivatives only strictly past it, where at the knot they are the
		 * end interval's.
		 */
		Knot const &first = knotData.front();
		Knot const &last = knotData.back();
		double const width = tableContinuationWidth*( last.psi - first.psi );
		double g = 0.0, gPrime = 0.0, gDouble = 0.0;
		if ( psi < first.psi )
		{
			continuation( psi - first.psi, width, g, gPrime, gDouble );
			value = first.value + first.derivative*g;
			slope = first.derivative*gPrime;
			curvature = first.derivative*gDouble;
			return;
		}
		if ( psi > last.psi )
		{
			continuation( psi - last.psi, width, g, gPrime, gDouble );
			value = last.value + last.derivative*g;
			slope = last.derivative*gPrime;
			curvature = last.derivative*gDouble;
			return;
		}
		intervalValues( findInterval( psi ), psi, value, slope, curvature );
		if ( psi == first.psi )
		{
			continuation( psi - first.psi, width, g, gPrime, gDouble );
			value = first.value + first.derivative*g;
		}
		else if ( psi == last.psi )
		{
			continuation( psi - last.psi, width, g, gPrime, gDouble );
			value = last.value + last.derivative*g;
		}
	}

	double SplineProfile::thirdPrime( double psi ) const
	{
		// doublePrime()'s branches: past an end f_e' g''', and the taper g is
		// quadratic.
		if ( psi < knotData.front().psi || psi > knotData.back().psi )
			return 0.0;

		return intervalAt( findInterval( psi ) ).thirdPrime( psi );
	}

	void SplineProfile::tableWeights( double psi, SplineProfile const &table,
	                                  double valueScale, double slopeScale,
	                                  TableWeights &out ) const
	{
		if ( &table != this )
			return;

		/*
		 * operator()'s and prime()'s own branches, so the weights are the
		 * derivative of what is evaluated. Past an end the continuation
		 * f_e + f_e' g, slope f_e' g' (continuation()); at the end itself the
		 * interval's, whose cubic there IS that knot's value and slope, so the
		 * branches agree.
		 */
		std::size_t const last = knotData.size() - 1;
		double const width = tableContinuationWidth*( knotData.back().psi - knotData.front().psi );
		double g = 0.0, gPrime = 0.0, gDouble = 0.0;
		if ( psi < knotData.front().psi )
		{
			continuation( psi - knotData.front().psi, width, g, gPrime, gDouble );
			out.add( 0, valueScale, 0.0 );
			out.add( 1, valueScale*g, slopeScale*gPrime );
			return;
		}
		if ( psi > knotData.back().psi )
		{
			continuation( psi - knotData.back().psi, width, g, gPrime, gDouble );
			out.add( 2*last, valueScale, 0.0 );
			out.add( 2*last + 1, valueScale*g, slopeScale*gPrime );
			return;
		}

		/*
		 * HermiteCubicSpline's f = f_l h00 + f_l' delta h10 + f_u h01
		 * + f_u' delta h11, and f' = ( the same with h' )/delta, read off by
		 * entry. Inside the range operator() takes the same interval
		 * findInterval() gives prime().
		 */
		std::size_t const i = findInterval( psi );
		double const lower = knotData[ i ].psi;
		double const delta = knotData[ i + 1 ].psi - lower;
		double const t = ( psi - lower )/delta;

		out.add( 2*i, valueScale*h00( t ), slopeScale*h00Prime( t )/delta );
		out.add( 2*i + 1, valueScale*delta*h10( t ), slopeScale*h10Prime( t ) );
		out.add( 2*i + 2, valueScale*h01( t ), slopeScale*h01Prime( t )/delta );
		out.add( 2*i + 3, valueScale*delta*h11( t ), slopeScale*h11Prime( t ) );
	}

	void SplineProfile::curvatureWeights( double psi, SplineProfile const &table, double scale,
	                                      TableWeights &out ) const
	{
		if ( &table != this )
			return;

		// doublePrime()'s branches: past an end f_e' g'', inside the
		// interval's f'' = ( the Hermite sum with h'' )/delta^2.
		std::size_t const last = knotData.size() - 1;
		double const width = tableContinuationWidth*( knotData.back().psi - knotData.front().psi );
		double g = 0.0, gPrime = 0.0, gDouble = 0.0;
		if ( psi < knotData.front().psi )
		{
			continuation( psi - knotData.front().psi, width, g, gPrime, gDouble );
			out.add( 1, scale*gDouble, 0.0 );
			return;
		}
		if ( psi > knotData.back().psi )
		{
			continuation( psi - knotData.back().psi, width, g, gPrime, gDouble );
			out.add( 2*last + 1, scale*gDouble, 0.0 );
			return;
		}

		std::size_t const i = findInterval( psi );
		double const lower = knotData[ i ].psi;
		double const delta = knotData[ i + 1 ].psi - lower;
		double const t = ( psi - lower )/delta;
		double const s = scale/( delta*delta );
		out.add( 2*i, s*h00DoublePrime( t ), 0.0 );
		out.add( 2*i + 1, s*delta*h10DoublePrime( t ), 0.0 );
		out.add( 2*i + 2, s*h01DoublePrime( t ), 0.0 );
		out.add( 2*i + 3, s*delta*h11DoublePrime( t ), 0.0 );
	}

	void SplineProfile::tables( std::vector<SplineProfile const *> &out ) const
	{
		out.push_back( this );
	}

	std::size_t SplineProfile::entryCount() const
	{
		return 2*knotData.size();
	}

	std::vector<double> SplineProfile::entries() const
	{
		std::vector<double> out;
		out.reserve( entryCount() );
		for ( Knot const &knot : knotData )
		{
			out.push_back( knot.value );
			out.push_back( knot.derivative );
		}
		return out;
	}

	std::vector<Knot> SplineProfile::knotsWithEntries( std::vector<double> const &entries ) const
	{
		if ( entries.size() != entryCount() )
			throw std::invalid_argument( "meq::SplineProfile::withEntries: "
			                             + std::to_string( entries.size() ) + " entries for a table of "
			                             + std::to_string( entryCount() ) );
		std::vector<Knot> data( knotData );
		for ( std::size_t i = 0; i < data.size(); ++i )
		{
			data[ i ].value = entries[ 2*i ];
			data[ i ].derivative = entries[ 2*i + 1 ];
		}
		return data;
	}

	std::shared_ptr<SplineProfile const> SplineProfile::withEntries( std::vector<double> const &entries ) const
	{
		return std::make_shared<SplineProfile const>( knotsWithEntries( entries ) );
	}

	void endPieceCurvature( Knot const &a, Knot const &b, bool atRight, double &second, double &third )
	{
		double const delta = b.psi - a.psi;
		double const slope = ( b.value - a.value )/delta;
		if ( atRight )
			second = ( 2.0*a.derivative + 4.0*b.derivative - 6.0*slope )/delta;
		else
			second = ( 6.0*slope - 4.0*a.derivative - 2.0*b.derivative )/delta;
		third = 6.0*( a.derivative + b.derivative - 2.0*slope )/( delta*delta );
	}

	EndPieceSplineProfile::EndPieceSplineProfile( std::vector<Knot> data, double rightLimitIn )
		: SplineProfile( std::move( data ) ), rightLimitValue( rightLimitIn )
	{
		if ( !( rightLimitValue >= knots().back().psi ) )
			throw std::invalid_argument( "meq::EndPieceSplineProfile: the right limit is inside the table" );
	}

	void EndPieceSplineProfile::rightPiece( double psi, double &value, double &slope, double &curvature ) const
	{
		std::vector<Knot> const &k = knots();
		std::size_t const n = k.size();
		double second = 0.0, third = 0.0;
		endPieceCurvature( k[ n - 2 ], k[ n - 1 ], true, second, third );
		double const d = psi - k[ n - 1 ].psi;
		value = k[ n - 1 ].value + d*( k[ n - 1 ].derivative + d*( 0.5*second + d*third/6.0 ) );
		slope = k[ n - 1 ].derivative + d*( second + 0.5*d*third );
		curvature = second + d*third;
	}

	/*
	 * PAST AN END, the end piece's Taylor polynomial about the end knot:
	 * f_e + d ( f_e' + d ( c/2 + d j/6 ) ), c and j its curvature and third
	 * derivative there. Inside, SplineProfile's own interpolant. Past the
	 * right limit, the right end piece's tangent line there.
	 */
	double EndPieceSplineProfile::operator()( double psi ) const
	{
		std::vector<Knot> const &k = knots();
		std::size_t const n = k.size();
		double second = 0.0, third = 0.0;
		if ( psi < k[ 0 ].psi )
		{
			endPieceCurvature( k[ 0 ], k[ 1 ], false, second, third );
			double const d = psi - k[ 0 ].psi;
			return k[ 0 ].value + d*( k[ 0 ].derivative + d*( 0.5*second + d*third/6.0 ) );
		}
		if ( psi > rightLimitValue )
		{
			double value = 0.0, slope = 0.0, curvature = 0.0;
			rightPiece( rightLimitValue, value, slope, curvature );
			return value + slope*( psi - rightLimitValue );
		}
		if ( psi > k[ n - 1 ].psi )
		{
			double value = 0.0, slope = 0.0, curvature = 0.0;
			rightPiece( psi, value, slope, curvature );
			return value;
		}
		return SplineProfile::operator()( psi );
	}

	double EndPieceSplineProfile::prime( double psi ) const
	{
		std::vector<Knot> const &k = knots();
		std::size_t const n = k.size();
		double second = 0.0, third = 0.0;
		if ( psi < k[ 0 ].psi )
		{
			endPieceCurvature( k[ 0 ], k[ 1 ], false, second, third );
			double const d = psi - k[ 0 ].psi;
			return k[ 0 ].derivative + d*( second + 0.5*d*third );
		}
		if ( psi > rightLimitValue )
		{
			double value = 0.0, slope = 0.0, curvature = 0.0;
			rightPiece( rightLimitValue, value, slope, curvature );
			return slope;
		}
		if ( psi > k[ n - 1 ].psi )
		{
			double value = 0.0, slope = 0.0, curvature = 0.0;
			rightPiece( psi, value, slope, curvature );
			return slope;
		}
		return SplineProfile::prime( psi );
	}

	double EndPieceSplineProfile::doublePrime( double psi ) const
	{
		std::vector<Knot> const &k = knots();
		std::size_t const n = k.size();
		double second = 0.0, third = 0.0;
		if ( psi < k[ 0 ].psi )
		{
			endPieceCurvature( k[ 0 ], k[ 1 ], false, second, third );
			return second + ( psi - k[ 0 ].psi )*third;
		}
		if ( psi > rightLimitValue )
		{
			return 0.0;
		}
		if ( psi > k[ n - 1 ].psi )
		{
			double value = 0.0, slope = 0.0, curvature = 0.0;
			rightPiece( psi, value, slope, curvature );
			return curvature;
		}
		return SplineProfile::doublePrime( psi );
	}

	double EndPieceSplineProfile::thirdPrime( double psi ) const
	{
		std::vector<Knot> const &k = knots();
		std::size_t const n = k.size();
		double second = 0.0, third = 0.0;
		if ( psi < k[ 0 ].psi )
		{
			endPieceCurvature( k[ 0 ], k[ 1 ], false, second, third );
			return third;
		}
		if ( psi > rightLimitValue )
			return 0.0;
		if ( psi > k[ n - 1 ].psi )
		{
			endPieceCurvature( k[ n - 2 ], k[ n - 1 ], true, second, third );
			return third;
		}
		return SplineProfile::thirdPrime( psi );
	}

	void EndPieceSplineProfile::valueAndDerivatives( double psi, double &value, double &slope,
	                                                 double &curvature ) const
	{
		// operator(), prime() and doublePrime() above, branch for branch.
		std::vector<Knot> const &k = knots();
		std::size_t const n = k.size();
		double second = 0.0, third = 0.0;
		if ( psi < k[ 0 ].psi )
		{
			endPieceCurvature( k[ 0 ], k[ 1 ], false, second, third );
			double const d = psi - k[ 0 ].psi;
			value = k[ 0 ].value + d*( k[ 0 ].derivative + d*( 0.5*second + d*third/6.0 ) );
			slope = k[ 0 ].derivative + d*( second + 0.5*d*third );
			curvature = second + ( psi - k[ 0 ].psi )*third;
			return;
		}
		if ( psi > rightLimitValue )
		{
			double end = 0.0, endSlope = 0.0, endCurvature = 0.0;
			rightPiece( rightLimitValue, end, endSlope, endCurvature );
			value = end + endSlope*( psi - rightLimitValue );
			slope = endSlope;
			curvature = 0.0;
			return;
		}
		if ( psi > k[ n - 1 ].psi )
		{
			rightPiece( psi, value, slope, curvature );
			return;
		}
		SplineProfile::valueAndDerivatives( psi, value, slope, curvature );
	}

	void EndPieceSplineProfile::tableReach( double, double, TableReach & ) const
	{
	}

	namespace
	{
		/*
		 * endPieceCurvature()'s second and third derivatives as linear
		 * functions of the end interval's entries ( a, a', b, b' ): their
		 * coefficients, with s = ( b - a )/delta read through.
		 */
		void endPieceCurvatureWeights( double delta, bool atRight, double ( &second )[ 4 ],
		                               double ( &third )[ 4 ] )
		{
			double const d2 = delta*delta;
			if ( atRight )
			{
				// ( 2 a' + 4 b' - 6 s )/delta
				second[ 0 ] = 6.0/d2;
				second[ 1 ] = 2.0/delta;
				second[ 2 ] = -6.0/d2;
				second[ 3 ] = 4.0/delta;
			}
			else
			{
				// ( 6 s - 4 a' - 2 b' )/delta
				second[ 0 ] = -6.0/d2;
				second[ 1 ] = -4.0/delta;
				second[ 2 ] = 6.0/d2;
				second[ 3 ] = -2.0/delta;
			}
			// 6 ( a' + b' - 2 s )/delta^2
			third[ 0 ] = 12.0/( d2*delta );
			third[ 1 ] = 6.0/d2;
			third[ 2 ] = -12.0/( d2*delta );
			third[ 3 ] = 6.0/d2;
		}
	}

	void EndPieceSplineProfile::tableWeights( double psi, SplineProfile const &table,
	                                          double valueScale, double slopeScale,
	                                          TableWeights &out ) const
	{
		if ( &table != this )
			return;

		/*
		 * operator()'s and prime()'s branches, in their order. Past an end the
		 * Taylor polynomial about the end knot e,
		 *   value f_e + d ( f_e' + d ( c/2 + d j/6 ) ),  slope f_e' + d ( c + d j/2 ),
		 * c and j endPieceCurvature()'s, each linear in the end interval's four
		 * entries; past the right limit L, value( L ) + ( psi - L ) slope( L )
		 * and slope( L ).
		 */
		std::vector<Knot> const &k = knots();
		std::size_t const n = k.size();
		bool const left = psi < k[ 0 ].psi;
		bool const beyond = !left && psi > rightLimitValue;
		if ( !left && !beyond && !( psi > k[ n - 1 ].psi ) )
		{
			SplineProfile::tableWeights( psi, table, valueScale, slopeScale, out );
			return;
		}

		// The end interval's first entry, and which of its knots is the end.
		std::size_t const first = left ? 0 : 2*( n - 2 );
		std::size_t const end = left ? 0 : 2;
		Knot const &e = left ? k[ 0 ] : k[ n - 1 ];
		double const delta = k[ left ? 1 : n - 1 ].psi - k[ left ? 0 : n - 2 ].psi;
		double second[ 4 ], third[ 4 ];
		endPieceCurvatureWeights( delta, !left, second, third );

		double const d = ( beyond ? rightLimitValue : psi ) - e.psi;
		double const past = beyond ? psi - rightLimitValue : 0.0;
		for ( std::size_t i = 0; i < 4; ++i )
		{
			double const isValue = i == end ? 1.0 : 0.0;
			double const isSlope = i == end + 1 ? 1.0 : 0.0;
			double const slope = isSlope + d*( second[ i ] + 0.5*d*third[ i ] );
			double const value = isValue + d*( isSlope + d*( 0.5*second[ i ] + d*third[ i ]/6.0 ) )
			                     + past*slope;
			out.add( first + i, valueScale*value, slopeScale*slope );
		}
	}

	void EndPieceSplineProfile::curvatureWeights( double psi, SplineProfile const &table, double scale,
	                                              TableWeights &out ) const
	{
		if ( &table != this )
			return;

		// doublePrime()'s branches, as tableWeights() takes operator()'s: past
		// an end knot c + d j, past the right limit zero.
		std::vector<Knot> const &k = knots();
		std::size_t const n = k.size();
		bool const left = psi < k[ 0 ].psi;
		bool const beyond = !left && psi > rightLimitValue;
		if ( beyond )
			return;
		if ( !left && !( psi > k[ n - 1 ].psi ) )
		{
			SplineProfile::curvatureWeights( psi, table, scale, out );
			return;
		}
		std::size_t const first = left ? 0 : 2*( n - 2 );
		Knot const &e = left ? k[ 0 ] : k[ n - 1 ];
		double const delta = k[ left ? 1 : n - 1 ].psi - k[ left ? 0 : n - 2 ].psi;
		double second[ 4 ], third[ 4 ];
		endPieceCurvatureWeights( delta, !left, second, third );
		double const d = psi - e.psi;
		for ( std::size_t i = 0; i < 4; ++i )
			out.add( first + i, scale*( second[ i ] + d*third[ i ] ), 0.0 );
	}

	void EndPieceSplineProfile::continuousCurvature( double, double &, double & ) const
	{
		throw std::logic_error( "meq::EndPieceSplineProfile::continuousCurvature: no source reads an end-piece "
		                        "table's curvature as a level of dF/dpsi, and SplineProfile's continuation past "
		                        "the ends is not this profile's" );
	}

	void EndPieceSplineProfile::continuousCurvatureWeights( double, SplineProfile const &, double,
	                                                        TableWeights & ) const
	{
		throw std::logic_error( "meq::EndPieceSplineProfile::continuousCurvatureWeights: no source reads an "
		                        "end-piece table's curvature as a level of dF/dpsi" );
	}

	double SplineProfile::meetingCurvature( std::size_t knot ) const
	{
		// endPieceCurvature()'s one-sided curvatures: an end knot's from its
		// one interval, an interior knot's the mean of its two.
		std::size_t const n = numIntervals();
		double second = 0.0, third = 0.0;
		if ( knot == 0 )
		{
			endPieceCurvature( knotData[ 0 ], knotData[ 1 ], false, second, third );
			return second;
		}
		if ( knot == n )
		{
			endPieceCurvature( knotData[ n - 1 ], knotData[ n ], true, second, third );
			return second;
		}
		double left = 0.0, right = 0.0;
		endPieceCurvature( knotData[ knot - 1 ], knotData[ knot ], true, left, third );
		endPieceCurvature( knotData[ knot ], knotData[ knot + 1 ], false, right, third );
		return 0.5*( left + right );
	}

	void SplineProfile::meetingCurvatureWeights( std::size_t knot, double scale, TableWeights &out ) const
	{
		// meetingCurvature()'s terms by entry: interval j's end curvature is
		// linear in its four entries, 2j to 2j + 3 (endPieceCurvatureWeights()).
		std::size_t const n = numIntervals();
		auto add = [ & ]( std::size_t interval, bool atRight, double share )
		{
			double second[ 4 ], third[ 4 ];
			endPieceCurvatureWeights( knotData[ interval + 1 ].psi - knotData[ interval ].psi, atRight, second,
			                          third );
			for ( std::size_t i = 0; i < 4; ++i )
				out.add( 2*interval + i, share*second[ i ], 0.0 );
		};
		if ( knot == 0 )
			add( 0, false, scale );
		else if ( knot == n )
			add( n - 1, true, scale );
		else
		{
			add( knot - 1, true, 0.5*scale );
			add( knot, false, 0.5*scale );
		}
	}

	void SplineProfile::continuousCurvature( double psi, double &curvature, double &slope ) const
	{
		Knot const &first = knotData.front();
		Knot const &last = knotData.back();
		double const width = tableContinuationWidth*( last.psi - first.psi );
		std::size_t const n = numIntervals();
		curvature = 0.0;
		slope = 0.0;
		if ( psi < first.psi || psi > last.psi )
		{
			// Past an end: the end's meeting value carried linearly to zero
			// across the continuation, zero beyond it.
			bool const below = psi < first.psi;
			double const d = below ? first.psi - psi : psi - last.psi;
			if ( !( d < width ) )
				return;
			double const meeting = meetingCurvature( below ? 0 : n );
			curvature = meeting*( 1.0 - d/width );
			slope = below ? meeting/width : -meeting/width;
			return;
		}
		std::size_t const i = findInterval( psi );
		double const delta = knotData[ i + 1 ].psi - knotData[ i ].psi;
		double const t = ( psi - knotData[ i ].psi )/delta;
		double const lower = meetingCurvature( i );
		double const upper = meetingCurvature( i + 1 );
		curvature = ( 1.0 - t )*lower + t*upper;
		slope = ( upper - lower )/delta;
	}

	void SplineProfile::continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
	                                                TableWeights &out ) const
	{
		if ( &table != this )
			return;
		/*
		 * continuousCurvature()'s branches. The two meeting values of an
		 * interval read at most four knots' eight entries between them, some
		 * twice: they are summed here by entry and appended once each, so a
		 * point costs out no more than eight entries.
		 */
		Knot const &first = knotData.front();
		Knot const &last = knotData.back();
		double const width = tableContinuationWidth*( last.psi - first.psi );
		std::size_t const n = numIntervals();
		TableWeights local;
		if ( psi < first.psi || psi > last.psi )
		{
			bool const below = psi < first.psi;
			double const d = below ? first.psi - psi : psi - last.psi;
			if ( !( d < width ) )
				return;
			meetingCurvatureWeights( below ? 0 : n, scale*( 1.0 - d/width ), local );
		}
		else
		{
			std::size_t const i = findInterval( psi );
			double const delta = knotData[ i + 1 ].psi - knotData[ i ].psi;
			double const t = ( psi - knotData[ i ].psi )/delta;
			meetingCurvatureWeights( i, scale*( 1.0 - t ), local );
			meetingCurvatureWeights( i + 1, scale*t, local );
		}
		std::array<std::size_t, TableWeights::capacity> entry{};
		std::array<double, TableWeights::capacity> weight{};
		std::size_t distinct = 0;
		for ( std::size_t w = 0; w < local.size(); ++w )
		{
			std::size_t at = 0;
			while ( at < distinct && entry[ at ] != local[ w ].entry )
				++at;
			if ( at == distinct )
			{
				entry[ distinct ] = local[ w ].entry;
				weight[ distinct ] = 0.0;
				++distinct;
			}
			weight[ at ] += local[ w ].value;
		}
		for ( std::size_t at = 0; at < distinct; ++at )
			out.add( entry[ at ], weight[ at ], 0.0 );
	}

	std::shared_ptr<SplineProfile const> EndPieceSplineProfile::withEntries(
		std::vector<double> const &entries ) const
	{
		return std::make_shared<EndPieceSplineProfile const>( knotsWithEntries( entries ), rightLimitValue );
	}

	namespace
	{
		std::atomic<std::size_t> bandOutsideReads{ 0 };
		std::atomic<double> bandOutsideReach{ 0.0 };
	}

	BandSplineProfile::BandSplineProfile( std::vector<Knot> data )
		: SplineProfile( std::move( data ) )
	{
	}

	double BandSplineProfile::clamped( double psi ) const
	{
		std::vector<Knot> const &k = knots();
		double const first = k.front().psi;
		double const last = k.back().psi;
		if ( psi >= first && psi <= last )
			return psi;
		double const reach = psi < first ? first - psi : psi - last;
		bandOutsideReads.fetch_add( 1, std::memory_order_relaxed );
		double seen = bandOutsideReach.load( std::memory_order_relaxed );
		while ( reach > seen && !bandOutsideReach.compare_exchange_weak( seen, reach, std::memory_order_relaxed ) )
		{
		}
		return psi < first ? first : last;
	}

	double BandSplineProfile::operator()( double psi ) const
	{
		return SplineProfile::operator()( clamped( psi ) );
	}

	double BandSplineProfile::prime( double psi ) const
	{
		return SplineProfile::prime( clamped( psi ) );
	}

	double BandSplineProfile::doublePrime( double psi ) const
	{
		return SplineProfile::doublePrime( clamped( psi ) );
	}

	double BandSplineProfile::thirdPrime( double psi ) const
	{
		return SplineProfile::thirdPrime( clamped( psi ) );
	}

	void BandSplineProfile::valueAndDerivatives( double psi, double &value, double &slope,
	                                             double &curvature ) const
	{
		SplineProfile::valueAndDerivatives( clamped( psi ), value, slope, curvature );
	}

	void BandSplineProfile::tableWeights( double psi, SplineProfile const &table, double valueScale,
	                                      double slopeScale, TableWeights &out ) const
	{
		SplineProfile::tableWeights( clamped( psi ), table, valueScale, slopeScale, out );
	}

	void BandSplineProfile::curvatureWeights( double psi, SplineProfile const &table, double scale,
	                                          TableWeights &out ) const
	{
		SplineProfile::curvatureWeights( clamped( psi ), table, scale, out );
	}

	void BandSplineProfile::continuousCurvature( double psi, double &curvature, double &slope ) const
	{
		SplineProfile::continuousCurvature( clamped( psi ), curvature, slope );
	}

	void BandSplineProfile::continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
	                                                    TableWeights &out ) const
	{
		SplineProfile::continuousCurvatureWeights( clamped( psi ), table, scale, out );
	}

	std::shared_ptr<SplineProfile const> BandSplineProfile::withEntries( std::vector<double> const &entries ) const
	{
		return std::make_shared<BandSplineProfile const>( knotsWithEntries( entries ) );
	}

	std::size_t BandSplineProfile::outsideReads()
	{
		return bandOutsideReads.load();
	}

	double BandSplineProfile::outsideReach()
	{
		return bandOutsideReach.load();
	}

	void BandSplineProfile::resetOutsideReads()
	{
		bandOutsideReads.store( 0 );
		bandOutsideReach.store( 0.0 );
	}

	void SplineProfile::tableReach( double low, double high, TableReach &out ) const
	{
		double const first = knotData.front().psi;
		double const last = knotData.back().psi;
		double const below = std::max( 0.0, first - low );
		double const above = std::max( 0.0, high - last );
		out.below = std::max( out.below, below );
		out.above = std::max( out.above, above );
		out.relative = std::max( out.relative, std::max( below, above )/( last - first ) );
	}

	bool SplineProfile::uniformKnots() const
	{
		if ( knotData.size() < 3 )
			return true;

		double const h = knotData[ 1 ].psi - knotData[ 0 ].psi;
		if ( !( h > 0.0 ) )
			return false;

		for ( std::size_t i = 1; i + 1 < knotData.size(); ++i )
			if ( std::abs( ( knotData[ i + 1 ].psi - knotData[ i ].psi ) - h )
			     > 1.0e-9*std::abs( h ) )
				return false;

		return true;
	}

	SplineProfile SplineProfile::resampledUniform( unsigned int intervals ) const
	{
		if ( intervals == 0 )
			throw std::invalid_argument(
				"meq::SplineProfile::resampledUniform: need at least one interval" );

		double const lower = knotData.front().psi;
		double const upper = knotData.back().psi;
		double const delta = ( upper - lower )/intervals;

		std::vector<Knot> data;
		data.reserve( intervals + 1 );
		for ( unsigned int i = 0; i <= intervals; ++i )
		{
			// The last abscissa is written as the endpoint rather than
			// accumulated, so the resampled range ENDS where this one does --
			// lower + intervals*delta is the same number only in exact
			// arithmetic, and a last knot a few ulps short moves the constant
			// extension that operator() applies beyond it.
			double const psi = ( i == intervals ) ? upper : lower + i*delta;
			data.push_back( Knot{ psi, ( *this )( psi ), prime( psi ) } );
		}

		return SplineProfile( std::move( data ) );
	}

	void SplineProfile::write( std::ostream & os ) const
	{
		// max_digits10 so that write() followed by fromStream() is the identity.
		std::streamsize const oldPrecision = os.precision( std::numeric_limits<double>::max_digits10 );

		os << "# MEQ spline profile: " << knotData.size() << " knots\n";
		os << "# psi\tf(psi)\tf'(psi)\n";

		for ( auto const & knot : knotData )
			os << knot.psi << "\t" << knot.value << "\t" << knot.derivative << "\n";

		// Blank line marks end-of-data.
		os << std::endl;

		os.precision( oldPrecision );
	}

	std::vector<Knot> const & SplineProfile::knots() const
	{
		return knotData;
	}

	std::pair<double,double> SplineProfile::domain() const
	{
		return std::make_pair( knotData.front().psi, knotData.back().psi );
	}

	std::size_t SplineProfile::numIntervals() const
	{
		return knotData.size() - 1;
	}

	HermiteCubicSpline SplineProfile::intervalAt( std::size_t i ) const
	{
		if ( i >= numIntervals() )
			throw std::out_of_range( "meq::SplineProfile::intervalAt: no such interval" );

		return HermiteCubicSpline( knotData[ i ], knotData[ i + 1 ] );
	}

	std::ostream & operator<<( std::ostream & os, SplineProfile const & profile )
	{
		profile.write( os );
		return os;
	}


	CardinalSpline::CardinalSpline( double lower, double upper, std::size_t knots )
		: xLower( lower ), xUpper( upper ), spacing( 0.0 ), count( knots )
	{
		if ( knots < 4 )
			throw std::invalid_argument( "meq::CardinalSpline: not-a-knot needs at least four knots" );
		if ( !std::isfinite( lower ) || !std::isfinite( upper ) || !( lower < upper ) )
			throw std::invalid_argument( "meq::CardinalSpline: the range must be finite and increasing" );
		spacing = ( upper - lower )/static_cast<double>( knots - 1 );

		/*
		 * THE CURVATURE MAP, BY ONE DENSE ELIMINATION ON THE SPLINE'S OWN SYSTEM.
		 *
		 * Interior rows are C^2 continuity on uniform knots,
		 *
		 *     M_{i-1} + 4 M_i + M_{i+1} = 6( f_{i-1} - 2 f_i + f_{i+1} )/h^2,
		 *
		 * and the end rows not-a-knot -- f''' continuous across knots 1 and
		 * K - 2, so M_0 - 2 M_1 + M_2 = 0 and its mirror. Solved once for the
		 * identity right hand side, which is every phi_j's curvatures at once.
		 * Partial pivoting: the end rows are not diagonally dominant.
		 */
		std::size_t const n = count;
		std::vector<double> system( n*n, 0.0 ), right( n*n, 0.0 );
		auto at = [ n ]( std::vector<double> &m, std::size_t i, std::size_t j ) -> double &
		{
			return m[ i*n + j ];
		};
		double const scale = 6.0/( spacing*spacing );
		at( system, 0, 0 ) = 1.0;
		at( system, 0, 1 ) = -2.0;
		at( system, 0, 2 ) = 1.0;
		at( system, n - 1, n - 3 ) = 1.0;
		at( system, n - 1, n - 2 ) = -2.0;
		at( system, n - 1, n - 1 ) = 1.0;
		for ( std::size_t i = 1; i + 1 < n; ++i )
		{
			at( system, i, i - 1 ) = 1.0;
			at( system, i, i ) = 4.0;
			at( system, i, i + 1 ) = 1.0;
			at( right, i, i - 1 ) = scale;
			at( right, i, i ) = -2.0*scale;
			at( right, i, i + 1 ) = scale;
		}
		for ( std::size_t c = 0; c < n; ++c )
		{
			std::size_t pivot = c;
			for ( std::size_t r = c + 1; r < n; ++r )
				if ( std::fabs( at( system, r, c ) ) > std::fabs( at( system, pivot, c ) ) )
					pivot = r;
			if ( pivot != c )
				for ( std::size_t j = 0; j < n; ++j )
				{
					std::swap( at( system, c, j ), at( system, pivot, j ) );
					std::swap( at( right, c, j ), at( right, pivot, j ) );
				}
			double const d = at( system, c, c );
			for ( std::size_t r = c + 1; r < n; ++r )
			{
				double const factor = at( system, r, c )/d;
				if ( factor == 0.0 )
					continue;
				for ( std::size_t j = c; j < n; ++j )
					at( system, r, j ) -= factor*at( system, c, j );
				for ( std::size_t j = 0; j < n; ++j )
					at( right, r, j ) -= factor*at( right, c, j );
			}
		}
		for ( std::size_t c = n; c-- > 0; )
			for ( std::size_t j = 0; j < n; ++j )
			{
				double value = at( right, c, j );
				for ( std::size_t k = c + 1; k < n; ++k )
					value -= at( system, c, k )*at( right, k, j );
				at( right, c, j ) = value/at( system, c, c );
			}
		curvatureMap = std::move( right );
	}

	std::size_t CardinalSpline::size() const
	{
		return count;
	}

	double CardinalSpline::lower() const
	{
		return xLower;
	}

	double CardinalSpline::upper() const
	{
		return xUpper;
	}

	double CardinalSpline::knot( std::size_t k ) const
	{
		return k + 1 == count ? xUpper : xLower + spacing*static_cast<double>( k );
	}

	std::size_t CardinalSpline::interval( double x ) const
	{
		double const t = ( x - xLower )/spacing;
		if ( !( t > 0.0 ) )
			return 0;
		return std::min( static_cast<std::size_t>( t ), count - 2 );
	}

	void CardinalSpline::basis( double x, double *value, double *slope, double *curvature ) const
	{
		// Clamped outside, with the derivatives of the constant extension.
		bool const outside = x < xLower || x > xUpper;
		double const xc = std::min( xUpper, std::max( xLower, x ) );
		std::size_t const i = interval( xc );
		double const h = spacing;
		double const b = ( xc - knot( i ) )/h;
		double const a = 1.0 - b;

		/*
		 * S( x ) = a f_i + b f_{i+1} + ( a^3 - a ) h^2 M_i/6 + ( b^3 - b ) h^2 M_{i+1}/6
		 *
		 * on [ x_i, x_{i+1} ], with M = A f, so phi_k reads rows i and i + 1 of
		 * A and the two unit values.
		 */
		double const cA = ( a*a*a - a )*h*h/6.0, cB = ( b*b*b - b )*h*h/6.0;
		double const sA = -( 3.0*a*a - 1.0 )*h/6.0, sB = ( 3.0*b*b - 1.0 )*h/6.0;
		double const *rowA = &curvatureMap[ i*count ];
		double const *rowB = &curvatureMap[ ( i + 1 )*count ];
		for ( std::size_t k = 0; k < count; ++k )
		{
			if ( value )
				value[ k ] = cA*rowA[ k ] + cB*rowB[ k ];
			if ( slope )
				slope[ k ] = outside ? 0.0 : sA*rowA[ k ] + sB*rowB[ k ];
			if ( curvature )
				curvature[ k ] = outside ? 0.0 : a*rowA[ k ] + b*rowB[ k ];
		}
		if ( value )
		{
			value[ i ] += a;
			value[ i + 1 ] += b;
		}
		if ( slope && !outside )
		{
			slope[ i ] -= 1.0/h;
			slope[ i + 1 ] += 1.0/h;
		}
	}

	std::vector<double> CardinalSpline::curvatures( std::vector<double> const &values ) const
	{
		if ( values.size() != count )
			throw std::invalid_argument( "meq::CardinalSpline::curvatures: one value per knot" );
		std::vector<double> out( count, 0.0 );
		for ( std::size_t k = 0; k < count; ++k )
		{
			double total = 0.0;
			for ( std::size_t j = 0; j < count; ++j )
				total += curvatureMap[ k*count + j ]*values[ j ];
			out[ k ] = total;
		}
		return out;
	}

	void CardinalSpline::evaluate( std::vector<double> const &values,
	                               std::vector<double> const &curvatures, double x,
	                               double &value, double &slope, double &curvature ) const
	{
		bool const outside = x < xLower || x > xUpper;
		double const xc = std::min( xUpper, std::max( xLower, x ) );
		std::size_t const i = interval( xc );
		double const h = spacing;
		double const b = ( xc - knot( i ) )/h;
		double const a = 1.0 - b;
		double const mA = curvatures[ i ], mB = curvatures[ i + 1 ];
		value = a*values[ i ] + b*values[ i + 1 ]
		        + ( ( a*a*a - a )*mA + ( b*b*b - b )*mB )*h*h/6.0;
		if ( outside )
		{
			slope = 0.0;
			curvature = 0.0;
			return;
		}
		slope = ( values[ i + 1 ] - values[ i ] )/h
		        + ( -( 3.0*a*a - 1.0 )*mA + ( 3.0*b*b - 1.0 )*mB )*h/6.0;
		curvature = a*mA + b*mB;
	}

	double CardinalSpline::thirdDerivative( std::vector<double> const &curvatures, double x ) const
	{
		if ( x < xLower || x > xUpper )
			return 0.0;
		std::size_t const i = interval( x );
		return ( curvatures[ i + 1 ] - curvatures[ i ] )/spacing;
	}

	CardinalSplineProfile::CardinalSplineProfile( std::shared_ptr<CardinalSpline const> basis,
	                                              std::vector<double> values )
		: splineBasis( std::move( basis ) ), valueData( std::move( values ) )
	{
		if ( !splineBasis )
			throw std::invalid_argument( "meq::CardinalSplineProfile: the basis must not be null" );
		if ( valueData.size() != splineBasis->size() )
			throw std::invalid_argument( "meq::CardinalSplineProfile: one value per knot" );
		curvatureData = splineBasis->curvatures( valueData );
	}

	double CardinalSplineProfile::operator()( double psi ) const
	{
		double v = 0.0, s = 0.0, c = 0.0;
		splineBasis->evaluate( valueData, curvatureData, psi, v, s, c );
		return v;
	}

	double CardinalSplineProfile::prime( double psi ) const
	{
		double v = 0.0, s = 0.0, c = 0.0;
		splineBasis->evaluate( valueData, curvatureData, psi, v, s, c );
		return s;
	}

	double CardinalSplineProfile::doublePrime( double psi ) const
	{
		double v = 0.0, s = 0.0, c = 0.0;
		splineBasis->evaluate( valueData, curvatureData, psi, v, s, c );
		return c;
	}

	double CardinalSplineProfile::thirdPrime( double psi ) const
	{
		return splineBasis->thirdDerivative( curvatureData, psi );
	}

	void CardinalSplineProfile::valueAndDerivatives( double psi, double &value, double &slope,
	                                                 double &curvature ) const
	{
		splineBasis->evaluate( valueData, curvatureData, psi, value, slope, curvature );
	}

	CardinalSpline const & CardinalSplineProfile::basis() const
	{
		return *splineBasis;
	}

	std::vector<double> const & CardinalSplineProfile::values() const
	{
		return valueData;
	}

	FluxTableProfile::FluxTableProfile( std::shared_ptr<Profile const> tableIn,
	                                    std::shared_ptr<FluxLabels const> labelsIn,
	                                    int spanPower )
		: inPsi( std::move( tableIn ) ), labels( std::move( labelsIn ) ), power( spanPower )
	{
		if ( !inPsi || !labels )
			throw std::invalid_argument( "meq::FluxTableProfile: no table, or no labels" );
		if ( power != 0 && power != 1 )
			throw std::invalid_argument( "meq::FluxTableProfile: the span power is 0 or 1" );
	}

	double FluxTableProfile::operator()( double psi ) const
	{
		double const span = labels->axis - labels->boundary;
		double const scale = power == 1 ? span : 1.0;
		return scale*( *inPsi )( labels->boundary + span*psi );
	}

	double FluxTableProfile::prime( double psi ) const
	{
		double const span = labels->axis - labels->boundary;
		double const scale = power == 1 ? span : 1.0;
		return scale*span*inPsi->prime( labels->boundary + span*psi );
	}

	double FluxTableProfile::doublePrime( double psi ) const
	{
		double const span = labels->axis - labels->boundary;
		double const scale = power == 1 ? span : 1.0;
		return scale*span*span*inPsi->doublePrime( labels->boundary + span*psi );
	}

	double FluxTableProfile::thirdPrime( double psi ) const
	{
		double const span = labels->axis - labels->boundary;
		double const scale = power == 1 ? span : 1.0;
		return scale*span*span*span*inPsi->thirdPrime( labels->boundary + span*psi );
	}

	void FluxTableProfile::curvatureWeights( double psi, SplineProfile const &table, double scale,
	                                         TableWeights &out ) const
	{
		double const span = labels->axis - labels->boundary;
		double const factor = power == 1 ? span : 1.0;
		inPsi->curvatureWeights( labels->boundary + span*psi, table, factor*span*span*scale, out );
	}

	void FluxTableProfile::continuousCurvature( double psi, double &curvature, double &slope ) const
	{
		double const span = labels->axis - labels->boundary;
		double const scale = power == 1 ? span : 1.0;
		inPsi->continuousCurvature( labels->boundary + span*psi, curvature, slope );
		curvature *= scale*span*span;
		slope *= scale*span*span*span;
	}

	void FluxTableProfile::continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
	                                                   TableWeights &out ) const
	{
		double const span = labels->axis - labels->boundary;
		double const factor = power == 1 ? span : 1.0;
		inPsi->continuousCurvatureWeights( labels->boundary + span*psi, table, factor*span*span*scale, out );
	}

	void FluxTableProfile::tableWeights( double psi, SplineProfile const &table,
	                                     double valueScale, double slopeScale,
	                                     TableWeights &out ) const
	{
		// operator()'s scale and prime()'s scale*span, with the table read at
		// the same argument.
		double const span = labels->axis - labels->boundary;
		double const scale = power == 1 ? span : 1.0;
		inPsi->tableWeights( labels->boundary + span*psi, table, scale*valueScale,
		                     scale*span*slopeScale, out );
	}

	void FluxTableProfile::tables( std::vector<SplineProfile const *> &out ) const
	{
		inPsi->tables( out );
	}

	void FluxTableProfile::tableReach( double low, double high, TableReach &out ) const
	{
		double const span = labels->axis - labels->boundary;
		double const a = labels->boundary + span*low;
		double const b = labels->boundary + span*high;
		inPsi->tableReach( std::min( a, b ), std::max( a, b ), out );
	}

	CompositeProfile::CompositeProfile( std::shared_ptr<Profile const> outerIn,
	                                    std::shared_ptr<Profile const> innerIn )
		: outer( std::move( outerIn ) ), inner( std::move( innerIn ) )
	{
		if ( !outer || !inner )
			throw std::invalid_argument( "meq::CompositeProfile: a null profile" );
	}

	double CompositeProfile::operator()( double psi ) const
	{
		return ( *outer )( ( *inner )( psi ) );
	}

	double CompositeProfile::prime( double psi ) const
	{
		return outer->prime( ( *inner )( psi ) )*inner->prime( psi );
	}

	double CompositeProfile::doublePrime( double psi ) const
	{
		double const x = ( *inner )( psi );
		double const slope = inner->prime( psi );
		return outer->doublePrime( x )*slope*slope + outer->prime( x )*inner->doublePrime( psi );
	}

	double CompositeProfile::thirdPrime( double psi ) const
	{
		double const x = ( *inner )( psi );
		double const slope = inner->prime( psi );
		double const curvature = inner->doublePrime( psi );
		return outer->thirdPrime( x )*slope*slope*slope + 3.0*outer->doublePrime( x )*slope*curvature
		       + outer->prime( x )*inner->thirdPrime( psi );
	}

	void CompositeProfile::curvatureWeights( double psi, SplineProfile const &table, double scale,
	                                         TableWeights &out ) const
	{
		std::vector<SplineProfile const *> held;
		inner->tables( held );
		for ( SplineProfile const *one : held )
			if ( one == &table )
				throw std::logic_error( "meq::CompositeProfile::curvatureWeights: the table is the "
				                        "inner map's, and outer( inner( x ) ) is not linear in it" );
		double const x = ( *inner )( psi );
		double const slope = inner->prime( psi );
		outer->curvatureWeights( x, table, scale*slope*slope, out );
		outer->tableWeights( x, table, 0.0, scale*inner->doublePrime( psi ), out );
	}

	void CompositeProfile::continuousCurvature( double psi, double &curvature, double &slope ) const
	{
		double const x = ( *inner )( psi );
		double const innerSlope = inner->prime( psi );
		double const innerCurvature = inner->doublePrime( psi );
		double innerLevel = 0.0, innerLevelSlope = 0.0, outerLevel = 0.0, outerLevelSlope = 0.0;
		inner->continuousCurvature( psi, innerLevel, innerLevelSlope );
		outer->continuousCurvature( x, outerLevel, outerLevelSlope );
		double const outerSlope = outer->prime( x );
		curvature = outerLevel*innerSlope*innerSlope + outerSlope*innerLevel;
		slope = outerLevelSlope*innerSlope*innerSlope*innerSlope + 2.0*outerLevel*innerSlope*innerCurvature
		        + outer->doublePrime( x )*innerSlope*innerLevel + outerSlope*innerLevelSlope;
	}

	void CompositeProfile::continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
	                                                   TableWeights &out ) const
	{
		std::vector<SplineProfile const *> held;
		inner->tables( held );
		for ( SplineProfile const *one : held )
			if ( one == &table )
				throw std::logic_error( "meq::CompositeProfile::continuousCurvatureWeights: the table is the "
				                        "inner map's, and outer( inner( x ) ) is not linear in it" );
		double const x = ( *inner )( psi );
		double const innerSlope = inner->prime( psi );
		double innerLevel = 0.0, innerLevelSlope = 0.0;
		inner->continuousCurvature( psi, innerLevel, innerLevelSlope );
		outer->continuousCurvatureWeights( x, table, scale*innerSlope*innerSlope, out );
		outer->tableWeights( x, table, 0.0, scale*innerLevel, out );
	}

	void CompositeProfile::tableWeights( double psi, SplineProfile const &table,
	                                     double valueScale, double slopeScale,
	                                     TableWeights &out ) const
	{
		std::vector<SplineProfile const *> held;
		inner->tables( held );
		for ( SplineProfile const *one : held )
			if ( one == &table )
				throw std::logic_error( "meq::CompositeProfile::tableWeights: the table is the "
				                        "inner map's, and outer( inner( x ) ) is not linear in it" );
		outer->tableWeights( ( *inner )( psi ), table, valueScale,
		                     slopeScale*inner->prime( psi ), out );
	}

	void CompositeProfile::tables( std::vector<SplineProfile const *> &out ) const
	{
		outer->tables( out );
	}

	std::vector<double> TableEntryMap::apply( std::vector<double> const &tableDelta ) const
	{
		if ( tableDelta.size() != tableEntries )
			throw std::invalid_argument( "meq::TableEntryMap::apply: "
			                             + std::to_string( tableDelta.size() ) + " entries for a table of "
			                             + std::to_string( tableEntries ) );
		std::vector<double> out( profileEntries, 0.0 );
		for ( Term const &term : terms )
			out[ term.profileEntry ] += term.coefficient*tableDelta[ term.tableEntry ];
		return out;
	}

	std::vector<double> TableEntryMap::applyTranspose( std::vector<double> const &profileWeights ) const
	{
		if ( profileWeights.size() != profileEntries )
			throw std::invalid_argument( "meq::TableEntryMap::applyTranspose: "
			                             + std::to_string( profileWeights.size() ) + " entries for a profile of "
			                             + std::to_string( profileEntries ) );
		std::vector<double> out( tableEntries, 0.0 );
		for ( Term const &term : terms )
			out[ term.tableEntry ] += term.coefficient*profileWeights[ term.profileEntry ];
		return out;
	}

	TableEntryMap tableEntryMap( ProfileTable const &table )
	{
		/*
		 * profileFromTable()'s refusals first, by calling it: the map is of
		 * the tables it accepts, and a second copy of its checks here would be
		 * a second policy. Then each case below is that function's own
		 * arithmetic read as coefficients.
		 */
		auto const made = profileFromTable( table );
		auto const *spline = dynamic_cast<SplineProfile const *>( made.get() );
		if ( !spline )
			throw std::logic_error( "meq::tableEntryMap: profileFromTable() made no SplineProfile" );

		std::size_t const n = table.knots.size();
		TableEntryMap map;
		map.tableEntries = 2*n;
		map.profileEntries = spline->entryCount();
		auto term = [ &map ]( std::size_t row, std::size_t column, double coefficient )
		{
			map.terms.push_back( TableEntryMap::Term{ row, column, coefficient } );
		};

		switch ( table.abscissa )
		{
			case ProfileAbscissa::Psi:
			case ProfileAbscissa::PoloidalFlux:
			case ProfileAbscissa::RMidplane:
				for ( std::size_t e = 0; e < 2*n; ++e )
					term( e, e, 1.0 );
				return map;

			case ProfileAbscissa::PsiN:
				// Knot k of the table is knot n - 1 - k of the profile, the
				// slope negated.
				for ( std::size_t k = 0; k < n; ++k )
				{
					std::size_t const i = n - 1 - k;
					term( 2*i, 2*k, 1.0 );
					term( 2*i + 1, 2*k + 1, -1.0 );
				}
				return map;

			case ProfileAbscissa::SqrtPsiN:
			{
				std::vector<Knot> const &knots = table.knots;
				for ( std::size_t k = 0; k < n; ++k )
				{
					std::size_t const i = n - 1 - k;
					term( 2*i, 2*k, 1.0 );
					double const x = knots[ k ].psi;
					if ( x > 0.0 )
						term( 2*i + 1, 2*k + 1, 1.0/( -2.0*x ) );
					else
					{
						// slope = -a, a = 2( f1 - f0 )/h^2 - f1'/( 2h ).
						double const h = knots[ 1 ].psi;
						term( 2*i + 1, 2, -2.0/( h*h ) );
						term( 2*i + 1, 0, 2.0/( h*h ) );
						term( 2*i + 1, 3, 1.0/( 2.0*h ) );
					}
				}
				if ( knots.front().psi == 0.0 )
				{
					// The continuation knot past the axis: value = axis value
					// + reach * axis slope, slope = axis slope, the axis being
					// profile knot n - 1, whose two entries are the terms
					// above with i = n - 1.
					std::size_t const continuation = n;
					double const reach = sqrtPsiNBeyondAxis - 1.0;
					std::vector<TableEntryMap::Term> axis;
					for ( TableEntryMap::Term const &t : map.terms )
						if ( t.profileEntry == 2*( n - 1 ) || t.profileEntry == 2*( n - 1 ) + 1 )
							axis.push_back( t );
					for ( TableEntryMap::Term const &t : axis )
					{
						bool const isValue = t.profileEntry == 2*( n - 1 );
						term( 2*continuation, t.tableEntry,
						      isValue ? t.coefficient : reach*t.coefficient );
						if ( !isValue )
							term( 2*continuation + 1, t.tableEntry, t.coefficient );
					}
				}
				return map;
			}
		}
		throw std::logic_error( "meq::tableEntryMap: no case for this abscissa" );
	}

	void CompositeProfile::tableReach( double low, double high, TableReach &out ) const
	{
		// The held crossing is monotone across a support, so its image of the
		// interval is the interval of its ends' images.
		double const a = ( *inner )( low );
		double const b = ( *inner )( high );
		outer->tableReach( std::min( a, b ), std::max( a, b ), out );
	}

	std::shared_ptr<Profile const> profileFromTable( ProfileTable const & table )
	{
		switch ( table.abscissa )
		{
			case ProfileAbscissa::Psi:
			case ProfileAbscissa::PoloidalFlux:
			case ProfileAbscissa::RMidplane:
				return std::make_shared<SplineProfile const>( table.knots );

			case ProfileAbscissa::PsiN:
			{
				checkTable( table.knots );
				std::vector<Knot> inPsi;
				inPsi.reserve( table.knots.size() );
				for ( auto k = table.knots.rbegin(); k != table.knots.rend(); ++k )
					inPsi.push_back( Knot{ 1.0 - k->psi, k->value, -k->derivative } );
				if ( table.band )
					return std::make_shared<BandSplineProfile const>( std::move( inPsi ) );
				return std::make_shared<SplineProfile const>( std::move( inPsi ) );
			}

			case ProfileAbscissa::SqrtPsiN:
			{
				checkTable( table.knots );
				Knot const &first = table.knots.front();
				if ( first.psi < 0.0 )
					throw std::invalid_argument(
						"meq::profileFromTable: a sqrt( psi_n ) table starts at "
						+ std::to_string( first.psi ) + ", below zero, where no flux is" );
				/*
				 * THE SLOPE AT THE AXIS. A profile smooth in the flux is a
				 * smooth function of x^2, so its slope in x vanishes at x = 0;
				 * one that does not has g' = -f'( x )/( 2x ), unbounded there,
				 * which is a current-density spike on the axis and not a
				 * profile. RELATIVE, because a slope computed by a transport
				 * code at a symmetry boundary is round-off rather than zero.
				 */
				if ( first.psi == 0.0 )
				{
					double steepest = 0.0;
					for ( Knot const &k : table.knots )
						steepest = std::max( steepest, std::fabs( k.derivative ) );
					if ( std::fabs( first.derivative ) > 1.0e-8*steepest )
						throw std::invalid_argument(
							"meq::profileFromTable: a sqrt( psi_n ) table has slope "
							+ std::to_string( first.derivative ) + " at sqrt( psi_n ) = 0, "
							"so its derivative in the flux is unbounded at the axis. A "
							"profile smooth in the flux has zero slope in rho there; "
							"give 0, or tabulate in psi_n" );
				}
				/*
				 * THE KNOTS IN Psi. The slope at the axis is the limit of
				 * f'( x )/( -2x ), -f''( 0 )/2, and f''( 0 ) is read off the
				 * first interval AS AN EVEN FUNCTION, which the slope check
				 * above already requires the profile to be: f0 + a x^2 + c x^4
				 * through ( h, f1 ) and ( h, f1' ) gives
				 * a = 2( f1 - f0 )/h^2 - f1'/( 2h ), exact through x^4, and
				 * the slope in Psi is -a. NOT THE FIRST HERMITE CUBIC'S f'',
				 * 6( f1 - f0 )/h^2 - ( 4 f0' + 2 f1' )/h: that cubic does not
				 * know the profile is even, its f'' is O( h^2 ), and the
				 * re-knotted slope -- which is what F carries -- converged at
				 * second order where its values converge at fourth (measured,
				 * a ratio of 4.0 a halving from 8 to 128 intervals).
				 */
				std::vector<Knot> inPsi;
				inPsi.reserve( table.knots.size() );
				for ( auto k = table.knots.rbegin(); k != table.knots.rend(); ++k )
				{
					double slope = 0.0;
					if ( k->psi > 0.0 )
						slope = k->derivative/( -2.0*k->psi );
					else
					{
						Knot const &next = table.knots[ 1 ];
						double const h = next.psi;
						double const a = 2.0*( next.value - k->value )/( h*h )
						                 - next.derivative/( 2.0*h );
						slope = -a;
					}
					inPsi.push_back( Knot{ 1.0 - k->psi*k->psi, k->value, slope } );
				}
				/*
				 * AND PAST THE AXIS, WHICH NO TABLE IN rho CAN REACH: Psi > 1
				 * has no real rho. An iterate overshoots there, and a profile
				 * clamped at Psi = 1 puts a kink in F's slope at the axis
				 * that the bordered Newton stalls on -- measured on
				 * rotating-normalised, whose own table reaches 1.5 for this
				 * reason, and whose profile cut at 1 stalls at 6e-3 of the
				 * first residual. So a table that reaches the axis is
				 * continued past it linearly, with the axis value and slope,
				 * to sqrtPsiNBeyondAxis: C^1 through the axis, and nothing an
				 * equilibrium reads, since its Psi stops at 1.
				 */
				if ( first.psi == 0.0 )
				{
					Knot const axis = inPsi.back();
					double const reach = sqrtPsiNBeyondAxis - 1.0;
					inPsi.push_back( Knot{ sqrtPsiNBeyondAxis,
					                       axis.value + reach*axis.derivative,
					                       axis.derivative } );
				}
				return std::make_shared<SplineProfile const>( std::move( inPsi ) );
			}
		}
		throw std::logic_error( "meq::profileFromTable: no case for this abscissa" );
	}

	ProfileAbscissa profileAbscissaNamed( std::string const & name )
	{
		if ( name == "Psi" )
			return ProfileAbscissa::Psi;
		if ( name == "psi_n" )
			return ProfileAbscissa::PsiN;
		if ( name == "sqrt_psi_n" )
			return ProfileAbscissa::SqrtPsiN;
		if ( name == "psi" )
			return ProfileAbscissa::PoloidalFlux;
		if ( name == "R_midplane" )
			return ProfileAbscissa::RMidplane;
		throw std::invalid_argument(
			"meq: no abscissa \"" + name + "\": a table is in \"Psi\" (MEQ's "
			"normalised flux, 1 at the axis), \"psi_n\" (1 - Psi, 0 at the axis), "
			"\"sqrt_psi_n\", \"psi\" (the poloidal flux itself, Wb/rad), or "
			"\"R_midplane\" (m, where a mirror's surface crosses z = 0)" );
	}

	char const * profileAbscissaName( ProfileAbscissa abscissa )
	{
		switch ( abscissa )
		{
			case ProfileAbscissa::Psi:
				return "Psi";
			case ProfileAbscissa::PsiN:
				return "psi_n";
			case ProfileAbscissa::SqrtPsiN:
				return "sqrt_psi_n";
			case ProfileAbscissa::PoloidalFlux:
				return "psi";
			case ProfileAbscissa::RMidplane:
				return "R_midplane";
		}
		return "?";
	}

	std::vector<Knot> hermiteKnots( Profile const &profile, std::vector<double> const &at )
	{
		if ( at.size() < 2 )
			throw std::invalid_argument( "meq::hermiteKnots: at least two points are needed" );
		for ( std::size_t i = 1; i < at.size(); ++i )
			if ( !( at[ i ] > at[ i - 1 ] ) )
				throw std::invalid_argument( "meq::hermiteKnots: the points must be strictly ascending" );
		std::vector<Knot> knots;
		knots.reserve( at.size() );
		for ( double x : at )
			knots.push_back( Knot{ x, profile( x ), profile.prime( x ) } );
		return knots;
	}

}
