#include "DistributionMoments.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>

#include <boost/math/special_functions/legendre.hpp>

namespace meq
{
	namespace
	{
		constexpr std::size_t maxCount = distributionMaxDegree + 1;

		/// Points in mu beyond f's own degree. On a panel where every limit
		/// stays within a factor of two the nearest branch point is a panel's
		/// length away, and Gauss gains a factor of 34 a point; on one that
		/// ends on a zero, where the integrand is of twice the degree in the
		/// variable, at least 11.
		constexpr int plainExtra = 7;
		constexpr int rootExtra = 11;

		/// The halvings towards a zero end when another function vanishes at
		/// that end to this fraction of its size: the two zeros are then one.
		constexpr double coincident = 1.0e-15;

		/// With the factor exp( -E/T ): the most a panel's limits in E move
		/// across it, over T. On the ellipse that gains a factor of 34 a point
		/// the exponential then grows by e^2.
		constexpr double steadyExponent = 2.0;

		/// Points in t beyond those that take f's polynomial, the most. Below
		/// it, exp( -h y^2 ) on [ 0, 1 ] is taken to 1e-16 by m of them for h
		/// up to exponentReach( m ), Gauss's error on an entire function of
		/// order two, ( e h/( 16 m ) )^m.
		constexpr std::size_t exponentPoints = 13;

		double exponentReach( std::size_t points )
		{
			double const m = static_cast<double>( points );
			return points == 0 ? 0.0 : 16.0*m/std::numbers::e*std::pow( 1.0e-16, 1.0/m );
		}

		/// @a count Gauss-Legendre nodes, ascending, and weights on [ 0, 1 ].
		void unitGauss( int count, std::vector<double> &nodes, std::vector<double> &weights )
		{
			std::vector<std::pair<double, double>> rule;
			for ( double const zero : boost::math::legendre_p_zeros<double>( count ) )
			{
				double const slope = boost::math::legendre_p_prime( count, zero );
				double const weight = 1.0/( ( 1.0 - zero*zero )*slope*slope );
				rule.emplace_back( 0.5 + 0.5*zero, weight );
				if ( zero != 0.0 )
					rule.emplace_back( 0.5 - 0.5*zero, weight );
			}
			std::sort( rule.begin(), rule.end() );
			nodes.clear();
			weights.clear();
			for ( auto const &[ node, weight ] : rule )
			{
				nodes.push_back( node );
				weights.push_back( weight );
			}
		}

		/// P_m( y ), m = 0 .. count - 1, and into @a slope, if any, P_m'( y ).
		void legendre( double y, std::size_t count, double *value, double *slope )
		{
			value[ 0 ] = 1.0;
			if ( slope != nullptr )
				slope[ 0 ] = 0.0;
			if ( count == 1 )
				return;
			value[ 1 ] = y;
			if ( slope != nullptr )
				slope[ 1 ] = 1.0;
			for ( std::size_t m = 1; m + 1 < count; ++m )
			{
				double const order = static_cast<double>( m );
				value[ m + 1 ] = ( ( 2.0*order + 1.0 )*y*value[ m ] - order*value[ m - 1 ] )/( order + 1.0 );
				if ( slope != nullptr )
					slope[ m + 1 ] = slope[ m - 1 ] + ( 2.0*order + 1.0 )*value[ m ];
			}
		}

		/// A function linear in mu on a panel, by its values at the two ends:
		/// a value between them is a sum of two terms of one sign, so nothing
		/// cancels however near a zero the panel is.
		struct Linear
		{
			double low = 0.0;
			double high = 0.0;

			double at( double x ) const
			{
				return low*( 1.0 - x ) + high*x;
			}
		};

		/// The six integrals over mu every moment and derivative is made of:
		/// of I_0, I_1, mu I_0, and K = dI_0/dU times 1, mu and mu^2, where
		/// I_m( mu ) = int f W^{m - 1/2} dE.
		struct Sums
		{
			double zeroth = 0.0;
			double first = 0.0;
			double momentZeroth = 0.0;
			double slope = 0.0;
			double momentSlope = 0.0;
			double momentSquaredSlope = 0.0;
		};


		/// One cell's integrals, panel by panel.
		struct CellIntegral
		{
			std::size_t count;
			std::size_t sets;
			/// Each set's Legendre coefficients on the cell.
			std::array<double const *, 2> coefficients;
			/// 1/T, zero without the factor.
			double rate;
			/// In t, by the points beyond the polynomial's.
			std::vector<QuadratureRule> const &inner;
			QuadratureRule const &plain;
			QuadratureRule const &root;
			std::array<Sums, 2> &sums;

			/// A stretch of the cell in mu: eta, mu, E on the cell's lower
			/// edge, its height in E, and W on its upper edge and on its lower
			/// one. @a fromTurning is E's lower limit: the turning surface, or
			/// the lower edge. From the edge, @a continued adds the stretch
			/// under it, down to the turning surface, at the edge's value.
			struct Panel
			{
				Linear eta;
				Linear moment;
				Linear energy;
				Linear height;
				Linear upper;
				Linear lower;
				bool fromTurning = true;
				bool continued = false;
				/// Under a barrier: W on it, zero elsewhere; and where E's lower
				/// limit is the barrier, the stretch from it to the upper edge.
				Linear floor;
				Linear gap;
				bool fromBarrier = false;

				Panel part( double from, double to ) const
				{
					auto const cut = [ from, to ]( Linear const &g )
					{
						return Linear{ from == 0.0 ? g.low : g.at( from ), to == 1.0 ? g.high : g.at( to ) };
					};
					return Panel{ cut( eta ), cut( moment ), cut( energy ), cut( height ), cut( upper ), cut( lower ), fromTurning, continued,
					              cut( floor ), cut( gap ), fromBarrier };
				}

				/// The most either limit in E moves across the panel.
				double sweep() const
				{
					double const top = energy.high - energy.low + height.high - height.low;
					double const turning = top - ( upper.high - upper.low ), edge = energy.high - energy.low;
					if ( fromBarrier )
						return std::max( std::abs( top ), std::abs( top - ( gap.high - gap.low ) ) );
					return std::max( { std::abs( top ), fromTurning || continued ? std::abs( turning ) : 0.0,
					                   fromTurning ? 0.0 : std::abs( edge ) } );
				}
			};

			/// Call @a at( y, weight ) at the points that take the polynomial
			/// times exp( -h y^2 ), h = range^2/T, over y on [ 0, 1 ]: the least
			/// rule that does, or the last one on equal pieces it does.
			template <class At>
			void along( double range, At const &at ) const
			{
				double const reach = rate*range*range;
				std::size_t extra = 0;
				while ( extra + 1 < inner.size() && reach > exponentReach( extra ) )
					++extra;
				int const pieces = std::max( 1, static_cast<int>( std::ceil( std::sqrt( reach/exponentReach( exponentPoints ) ) ) ) );
				QuadratureRule const &rule = inner[ extra ];
				for ( int piece = 0; piece < pieces; ++piece )
					for ( std::size_t p = 0; p < rule.nodes.size(); ++p )
						at( ( piece + rule.nodes[ p ] )/pieces, rule.weights[ p ]/pieces );
			}

			/// The integrand at @a x of the panel, times @a weight in mu.
			void add( Panel const &panel, double x, double weight ) const
			{
				double const moment = panel.moment.at( x );
				double const energy = panel.energy.at( x );
				double const height = panel.height.at( x );
				double const upper = std::sqrt( panel.upper.at( x ) );
				double const floor = std::sqrt( std::max( 0.0, panel.floor.at( x ) ) );
				double const lower = panel.fromTurning ? 0.0 : panel.fromBarrier ? floor : std::sqrt( panel.lower.at( x ) );

				std::array<double, maxCount> row, polynomial, polynomialSlope;
				legendre( 2.0*panel.eta.at( x ) - 1.0, count, row.data(), nullptr );
				// f on this line, a Legendre series in xi.
				std::array<std::array<double, maxCount>, 2> line;
				for ( std::size_t s = 0; s < sets; ++s )
					for ( std::size_t j = 0; j < count; ++j )
					{
						double sum = 0.0;
						for ( std::size_t i = 0; i < count; ++i )
							sum += row[ i ]*coefficients[ s ][ i*count + j ];
						line[ s ][ j ] = sum;
					}

				// t from lower to upper. With both limits on the cell's edges
				// xi and dt/height are written without the height, which may
				// vanish at a triangle's apex.
				double const span = upper + lower;
				double const gap = panel.fromBarrier ? panel.gap.at( x ) : 0.0;
				double const range = panel.fromTurning ? upper : panel.fromBarrier ? gap/span : height/span;
				double const rangeOverHeight = panel.fromTurning ? upper/height : panel.fromBarrier ? gap/height/span : 1.0/span;
				std::array<double, 2> zeroth{}, first{}, slope{};
				along( range, [ & ]( double y, double share )
				{
					double const t = lower + range*y;
					double const xi = panel.fromTurning ? 1.0 - panel.upper.at( x )*( 1.0 - y )*( 1.0 + y )/height
					                  : panel.fromBarrier ? 1.0 - gap/height*( 1.0 - y )*( upper + t )/span
					                                      : y*( t + lower )/span;
					double const part = share*std::exp( -rate*( energy + height*xi ) );
					legendre( 2.0*xi - 1.0, count, polynomial.data(), polynomialSlope.data() );
					for ( std::size_t s = 0; s < sets; ++s )
					{
						double value = 0.0, derivative = 0.0;
						for ( std::size_t j = 0; j < count; ++j )
						{
							value += line[ s ][ j ]*polynomial[ j ];
							derivative += line[ s ][ j ]*polynomialSlope[ j ];
						}
						zeroth[ s ] += part*value;
						first[ s ] += part*value*t*t;
						slope[ s ] += part*2.0*derivative;
					}
				} );
				// Under the edge the polynomial is one number, and only the
				// factor turns.
				double underZeroth = 0.0, underFirst = 0.0;
				bool const floored = panel.continued && floor > 0.0;
				double const under = floored ? lower - floor : lower;
				if ( floored )
					along( under, [ & ]( double y, double share )
					{
						double const t = floor + under*y;
						double const part = share*std::exp( -rate*( energy - ( lower - t )*( lower + t ) ) );
						underZeroth += part;
						underFirst += part*t*t;
					} );
				else if ( panel.continued )
					along( lower, [ & ]( double y, double share )
					{
						double const part = share*std::exp( -rate*( energy - panel.lower.at( x )*( 1.0 - y )*( 1.0 + y ) ) );
						underZeroth += part;
						underFirst += part*panel.lower.at( x )*y*y;
					} );
				double const atTop = std::exp( -rate*( energy + height ) );
				double const atBottom = std::exp( -rate*( panel.fromBarrier ? energy + height - gap : energy ) );
				// f on the barrier.
				double const onBarrier = panel.fromBarrier ? std::clamp( 1.0 - gap/height, 0.0, 1.0 ) : 0.0;
				if ( panel.fromBarrier )
					legendre( 2.0*onBarrier - 1.0, count, polynomial.data(), nullptr );
				for ( std::size_t s = 0; s < sets; ++s )
				{
					// f on the two edges, xi = 1 and 0.
					double top = 0.0, bottom = 0.0;
					for ( std::size_t j = 0; j < count; ++j )
					{
						top += line[ s ][ j ];
						bottom += panel.fromBarrier ? line[ s ][ j ]*polynomial[ j ] : j%2 == 0 ? line[ s ][ j ] : -line[ s ][ j ];
					}
					// f is continuous across a continued edge, which then adds
					// nothing to the derivative.
					double const integral = 2.0*range*zeroth[ s ] + 2.0*under*bottom*underZeroth;
					double const change = 2.0*rangeOverHeight*slope[ s ] - rate*integral - atTop*top/upper
					                      + ( floored ? std::exp( -rate*( energy - ( lower - floor )*( lower + floor ) ) )*bottom/floor
					                          : panel.fromTurning || panel.continued ? 0.0 : atBottom*bottom/lower );
					Sums &sum = sums[ s ];
					sum.zeroth += weight*integral;
					sum.first += weight*2.0*( range*first[ s ] + under*bottom*underFirst );
					sum.momentZeroth += weight*moment*integral;
					sum.slope += weight*change;
					sum.momentSlope += weight*moment*change;
					sum.momentSquaredSlope += weight*moment*moment*change;
				}
			}

			/// @a panel, halved until each part is one a rule takes. The
			/// functions whose zeros matter are W at the upper limit, and W at
			/// the lower one or, from the turning surface, the height xi is
			/// over.
			void integrate( Panel const &panel ) const
			{
				// Under a barrier, W on it and, from it, the height too.
				bool const floored = panel.fromBarrier || ( panel.continued && ( panel.floor.low > 0.0 || panel.floor.high > 0.0 ) );
				std::array<Linear, 3> const three = { panel.upper, panel.fromTurning || panel.fromBarrier ? panel.height : panel.lower, panel.floor };
				std::span<Linear const> const watched( three.data(), floored ? 3 : 2 );
				bool within = true, fromLow = false, fromHigh = false;
				for ( Linear const &g : watched )
				{
					within = within && 2.0*std::min( g.low, g.high ) >= std::max( g.low, g.high );
					fromLow = fromLow || g.low <= coincident*g.high;
					fromHigh = fromHigh || g.high <= coincident*g.low;
				}
				double const width = panel.moment.high - panel.moment.low;
				bool const steady = rate*panel.sweep() <= steadyExponent;
				if ( within && steady )
				{
					for ( std::size_t p = 0; p < plain.nodes.size(); ++p )
						add( panel, plain.nodes[ p ], width*plain.weights[ p ] );
					return;
				}
				if ( steady && fromLow != fromHigh )
				{
					bool ready = true;
					for ( Linear const &g : watched )
					{
						double const near = fromLow ? g.low : g.high, far = fromLow ? g.high : g.low;
						ready = ready && ( near <= coincident*far || 2.0*std::min( near, far ) >= std::max( near, far ) );
					}
					if ( ready )
					{
						for ( std::size_t p = 0; p < root.nodes.size(); ++p )
						{
							double const s = root.nodes[ p ];
							add( panel, fromLow ? s*s : ( 1.0 - s )*( 1.0 + s ), width*2.0*s*root.weights[ p ] );
						}
						return;
					}
				}
				integrate( panel.part( 0.0, 0.5 ) );
				integrate( panel.part( 0.5, 1.0 ) );
			}
		};

		[[noreturn]] void refuse( std::string const &what )
		{
			throw std::invalid_argument( "meq::DistributionSurface: " + what );
		}

		/// From @a from in mu up to the next one's: E's least is the place's,
		/// or, where that is no barrier, the turning surface's.
		struct Stretch
		{
			double from = 0.0;
			bool barrier = false;
			PassedPlace place;
		};

		/// The upper envelope over mu >= 0 of the turning surface and the
		/// places passed: one stretch, the turning surface's, where none rises
		/// over it.
		std::vector<Stretch> envelope( double field, double potentialEnergy, std::span<PassedPlace const> passed )
		{
			std::vector<Stretch> out = { { 0.0, false, { potentialEnergy, field } } };
			for ( PassedPlace const &place : passed )
			{
				if ( !std::isfinite( place.potentialEnergy ) || !std::isfinite( place.field ) )
					refuse( "a place passed is not finite" );
				PassedPlace const &best = out.front().place;
				if ( place.potentialEnergy > best.potentialEnergy
				     || ( place.potentialEnergy == best.potentialEnergy && place.field > best.field ) )
					out.front() = { 0.0, true, place };
			}
			// Each corner is the nearest crossing with a steeper line; the
			// turning surface wins a tie.
			while ( true )
			{
				Stretch const last = out.back();
				Stretch next;
				next.from = std::numeric_limits<double>::infinity();
				auto const consider = [ & ]( PassedPlace const &place, bool barrier )
				{
					if ( !( place.field > last.place.field ) )
						return;
					double const at = std::max( last.from, ( last.place.potentialEnergy - place.potentialEnergy )/( place.field - last.place.field ) );
					if ( at < next.from || ( at == next.from && place.field > next.place.field ) )
						next = { at, barrier, place };
				};
				if ( last.barrier )
					consider( { potentialEnergy, field }, false );
				for ( PassedPlace const &place : passed )
					consider( place, true );
				if ( !std::isfinite( next.from ) )
					return out;
				if ( next.from == last.from )
					out.back() = next;
				else
					out.push_back( next );
			}
		}
	}

	std::vector<double> distributionNodes( int degree )
	{
		if ( degree < 0 )
			throw std::invalid_argument( "meq::distributionNodes: the degree is negative" );
		std::vector<double> nodes, weights;
		unitGauss( degree + 1, nodes, weights );
		return nodes;
	}

	DistributionSurface::DistributionSurface( double mass, int degree, std::vector<DistributionCell> cells,
	                                          std::vector<double> const &values, std::vector<double> const &slopes,
	                                          double temperature )
		: rate( 1.0/temperature ), degreeValue( degree ), withSlopes( !slopes.empty() ), cellList( std::move( cells ) )
	{
		if ( !( temperature > 0.0 ) )
			refuse( "the temperature must be positive, infinite for no factor" );
		if ( !( mass > 0.0 ) || !std::isfinite( mass ) )
			refuse( "the mass must be positive" );
		if ( degree < 0 || degree > distributionMaxDegree )
			refuse( "the degree must be 0 to " + std::to_string( distributionMaxDegree ) );
		if ( cellList.empty() )
			refuse( "no cells" );
		std::size_t const count = static_cast<std::size_t>( degree ) + 1;
		std::size_t const expected = cellList.size()*count*count;
		if ( values.size() != expected || ( withSlopes && slopes.size() != expected ) )
			refuse( "each array must hold ( degree + 1 )^2 entries a cell, " + std::to_string( expected ) );
		for ( std::size_t c = 0; c < cellList.size(); ++c )
		{
			DistributionCell const &cell = cellList[ c ];
			std::string const name = "cell " + std::to_string( c );
			for ( double const entry : { cell.momentLow, cell.momentHigh, cell.lowerAtLow, cell.lowerAtHigh,
			                             cell.upperAtLow, cell.upperAtHigh } )
				if ( !std::isfinite( entry ) )
					refuse( name + " has a vertex that is not finite" );
			if ( cell.momentLow < 0.0 || !( cell.momentHigh > cell.momentLow ) )
				refuse( name + " needs 0 <= momentLow < momentHigh" );
			highestEnergy = std::max( { highestEnergy, cell.upperAtLow, cell.upperAtHigh } );
			double const low = cell.upperAtLow - cell.lowerAtLow, high = cell.upperAtHigh - cell.lowerAtHigh;
			if ( low < 0.0 || high < 0.0 || !( low + high > 0.0 ) )
				refuse( name + "'s upper edge must be above its lower one, meeting it at one side at most" );
		}

		constant = 4.0*std::numbers::pi/( std::numbers::sqrt2*mass*std::sqrt( mass ) );

		// Nodal values to Legendre coefficients, exact on the nodes' own rule:
		// c_m = ( 2m + 1 ) sum_q w_q P_m( y_q ) f( y_q ), w on [ 0, 1 ].
		std::vector<double> nodes, weights;
		unitGauss( degree + 1, nodes, weights );
		std::vector<double> transform( count*count );
		for ( std::size_t q = 0; q < count; ++q )
		{
			std::array<double, maxCount> polynomial;
			legendre( 2.0*nodes[ q ] - 1.0, count, polynomial.data(), nullptr );
			for ( std::size_t m = 0; m < count; ++m )
				transform[ m*count + q ] = ( 2.0*static_cast<double>( m ) + 1.0 )*weights[ q ]*polynomial[ m ];
		}
		coefficients.assign( withSlopes ? 2*expected : expected, 0.0 );
		for ( std::size_t s = 0; s < ( withSlopes ? 2u : 1u ); ++s )
		{
			std::vector<double> const &from = s == 0 ? values : slopes;
			for ( double const entry : from )
				if ( !std::isfinite( entry ) )
					refuse( "a coefficient is not finite" );
			for ( std::size_t c = 0; c < cellList.size(); ++c )
			{
				double const *const nodal = from.data() + c*count*count;
				double *const modal = coefficients.data() + s*expected + c*count*count;
				for ( std::size_t i = 0; i < count; ++i )
					for ( std::size_t j = 0; j < count; ++j )
						for ( std::size_t p = 0; p < count; ++p )
							for ( std::size_t q = 0; q < count; ++q )
								modal[ i*count + j ] += transform[ i*count + p ]*transform[ j*count + q ]*nodal[ p*count + q ];
			}
		}

		setExtraPoints( 0 );
	}

	void DistributionSurface::setExtraPoints( int points )
	{
		if ( points < 0 )
			refuse( "a negative number of extra points" );
		// The polynomial part of t's integrand is of degree 2 degree + 2.
		inner.assign( rate > 0.0 ? exponentPoints + 1 : 1, {} );
		for ( std::size_t m = 0; m < inner.size(); ++m )
			unitGauss( degreeValue + 2 + static_cast<int>( m ) + points, inner[ m ].nodes, inner[ m ].weights );
		unitGauss( degreeValue + plainExtra + points, plain.nodes, plain.weights );
		unitGauss( degreeValue + rootExtra + points, root.nodes, root.weights );
	}

	void DistributionSurface::moments( double field, double potentialEnergy, DistributionMoments &value,
	                                   DistributionMoments &slope, std::span<PassedPlace const> passed ) const
	{
		if ( !( field > 0.0 ) || !std::isfinite( field ) || !std::isfinite( potentialEnergy ) )
			refuse( "the field must be positive and the potential energy finite" );
		std::vector<Stretch> const floor = envelope( field, potentialEnergy, passed );

		std::size_t const count = static_cast<std::size_t>( degreeValue ) + 1;
		std::size_t const perSet = cellList.size()*count*count;
		std::array<Sums, 2> sums;
		CellIntegral integral{ count, withSlopes ? 2u : 1u, {}, rate, inner, plain, root, sums };
		for ( std::size_t c = 0; c < cellList.size(); ++c )
		{
			DistributionCell const &cell = cellList[ c ];
			double const turningLow = potentialEnergy + field*cell.momentLow;
			double const turningHigh = potentialEnergy + field*cell.momentHigh;
			CellIntegral::Panel whole;
			whole.eta = { 0.0, 1.0 };
			whole.moment = { cell.momentLow, cell.momentHigh };
			whole.energy = { cell.lowerAtLow, cell.lowerAtHigh };
			whole.height = { cell.upperAtLow - cell.lowerAtLow, cell.upperAtHigh - cell.lowerAtHigh };
			whole.upper = { cell.upperAtLow - turningLow, cell.upperAtHigh - turningHigh };
			whole.lower = { cell.lowerAtLow - turningLow, cell.lowerAtHigh - turningHigh };
			if ( whole.upper.low <= 0.0 && whole.upper.high <= 0.0 )
				continue;
			CellIntegral::Panel const cellPanel = whole;
			integral.coefficients = { coefficients.data() + c*count*count,
			                          withSlopes ? coefficients.data() + perSet + c*count*count : nullptr };

			// Above the turning surface alone.
			auto const open = [ & ]( CellIntegral::Panel whole )
			{
				if ( whole.upper.low <= 0.0 && whole.upper.high <= 0.0 )
					return;
				// The part above the turning surface: up to the upper edge's zero.
				if ( whole.upper.low < 0.0 )
				{
					whole = whole.part( whole.upper.low/( whole.upper.low - whole.upper.high ), 1.0 );
					whole.upper.low = 0.0;
				}
				else if ( whole.upper.high < 0.0 )
				{
					whole = whole.part( 0.0, whole.upper.low/( whole.upper.low - whole.upper.high ) );
					whole.upper.high = 0.0;
				}

				auto const take = [ & ]( CellIntegral::Panel part, bool fromTurning )
				{
					part.fromTurning = fromTurning;
					part.continued = cell.openBelow && !fromTurning;
					if ( part.moment.high > part.moment.low )
						integral.integrate( part );
				};
				Linear const lower = whole.lower;
				if ( lower.low <= 0.0 && lower.high <= 0.0 )
					take( whole, true );
				else if ( lower.low >= 0.0 && lower.high >= 0.0 )
					take( whole, false );
				else
				{
					double const zero = lower.low/( lower.low - lower.high );
					CellIntegral::Panel below = whole.part( 0.0, zero ), above = whole.part( zero, 1.0 );
					below.lower.high = above.lower.low = 0.0;
					take( below, lower.low < 0.0 );
					take( above, lower.high < 0.0 );
				}
			};
			// Above a barrier, which is over the turning surface.
			auto const behind = [ & ]( CellIntegral::Panel part, PassedPlace const &place )
			{
				// Where the barrier meets the turning surface W is zero, and
				// not the round-off of two energies.
				auto const above = [ & ]( double moment )
				{
					double const size = std::abs( place.potentialEnergy ) + std::abs( potentialEnergy ) + ( place.field + field )*moment;
					double const w = place.potentialEnergy - potentialEnergy + ( place.field - field )*moment;
					return w > 4.0*std::numeric_limits<double>::epsilon()*size ? w : 0.0;
				};
				part.floor = { above( part.moment.low ), above( part.moment.high ) };
				part.gap = { part.upper.low - part.floor.low, part.upper.high - part.floor.high };
				part.fromTurning = false;
				if ( part.gap.low <= 0.0 && part.gap.high <= 0.0 )
					return;
				if ( part.gap.low < 0.0 )
				{
					part = part.part( part.gap.low/( part.gap.low - part.gap.high ), 1.0 );
					part.gap.low = 0.0;
				}
				else if ( part.gap.high < 0.0 )
				{
					part = part.part( 0.0, part.gap.low/( part.gap.low - part.gap.high ) );
					part.gap.high = 0.0;
				}
				auto const take = [ & ]( CellIntegral::Panel piece, bool fromBarrier )
				{
					piece.fromBarrier = fromBarrier;
					piece.continued = cell.openBelow && !fromBarrier;
					if ( piece.moment.high > piece.moment.low )
						integral.integrate( piece );
				};
				// The cell's lower edge over the barrier.
				Linear const over = { part.lower.low - part.floor.low, part.lower.high - part.floor.high };
				if ( over.low <= 0.0 && over.high <= 0.0 )
					take( part, true );
				else if ( over.low >= 0.0 && over.high >= 0.0 )
					take( part, false );
				else
				{
					double const zero = over.low/( over.low - over.high );
					take( part.part( 0.0, zero ), over.low < 0.0 );
					take( part.part( zero, 1.0 ), over.high < 0.0 );
				}
			};
			if ( floor.size() == 1 && !floor.front().barrier )
			{
				open( cellPanel );
				continue;
			}
			double const width = cell.momentHigh - cell.momentLow;
			for ( std::size_t i = 0; i < floor.size(); ++i )
			{
				double const from = std::max( floor[ i ].from, cell.momentLow );
				double const to = i + 1 < floor.size() ? std::min( floor[ i + 1 ].from, cell.momentHigh ) : cell.momentHigh;
				if ( !( to > from ) )
					continue;
				CellIntegral::Panel const part = cellPanel.part( ( from - cell.momentLow )/width,
				                                                 to == cell.momentHigh ? 1.0 : ( to - cell.momentLow )/width );
				if ( floor[ i ].barrier )
					behind( part, floor[ i ].place );
				else
					open( part );
			}
		}

		auto const assemble = [ & ]( Sums const &sum, DistributionMoments &out )
		{
			double const scale = constant*field;
			out.density = scale*sum.zeroth;
			out.pressureParallel = 2.0*scale*sum.first;
			out.pressurePerpendicular = scale*field*sum.momentZeroth;
			out.densityByPotential = scale*sum.slope;
			out.densityByField = constant*sum.zeroth + scale*sum.momentSlope;
			out.perpendicularByPotential = scale*field*sum.momentSlope;
			out.perpendicularByField = 2.0*scale*sum.momentZeroth + scale*field*sum.momentSquaredSlope;
		};
		assemble( sums[ 0 ], value );
		assemble( sums[ 1 ], slope );
	}

	double DistributionSurface::continuation( double field, double potentialEnergy ) const
	{
		double largest = 0.0;
		for ( DistributionCell const &cell : cellList )
			if ( cell.openBelow )
			{
				double const height = std::max( cell.upperAtLow - cell.lowerAtLow, cell.upperAtHigh - cell.lowerAtHigh );
				double const gap = std::max( cell.lowerAtLow - potentialEnergy - field*cell.momentLow,
				                             cell.lowerAtHigh - potentialEnergy - field*cell.momentHigh );
				largest = std::max( largest, gap/height );
			}
		return largest;
	}
}
