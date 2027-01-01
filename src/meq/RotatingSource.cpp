#include "RotatingSource.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include <Eigen/Core>
#include <unsupported/Eigen/AutoDiff>

namespace
{

	// RotatingSource::profileDerivatives()'s tangents: a value and a slope
	// for each species' temperature and density, then omega's two.
	constexpr int dualWidth = 4*static_cast<int>( meq::maxSpecies ) + 2;

	// The value of a scalar the closures are templated on, for the branches
	// they take on it: a double is its own, a dual its value part.
	inline double valueOf( double x )
	{
		return x;
	}

	template <typename D>
	double valueOf( Eigen::AutoDiffScalar<D> const &x )
	{
		return x.value();
	}

	// Charge neutrality on R = R_ref is checked by sampling, because the densities
	// are profiles and the constraint has to hold at every psi. meq::Profile
	// documents itself on [ 0, 1 ], so that is where the samples go.
	int const neutralitySamples = 21;
	double const neutralityTolerance = 1.0e-10;

	// The root find for (97). The residual is compared against the sum of the
	// magnitudes it cancels, so the test is relative and does not care what units
	// the densities are in.
	int const potentialIterations = 300;
	double const potentialTolerance = meq::quasineutralityRootTolerance;

	void requireProfile( std::shared_ptr<meq::Profile const> const & profile, char const * what )
	{
		if ( !profile )
			throw std::invalid_argument( std::string( "meq::RotatingSource: " ) + what + " must not be null" );
	}

	// A profile that is a fixed linear combination of others, exact at all three
	// derivative levels rather than differenced. Private to this file: nothing
	// outside neutralisingDensity() should be able to build one.
	class CombinationProfile : public meq::Profile
	{
		public:
			CombinationProfile( std::vector<double> weights, std::vector<std::shared_ptr<meq::Profile const>> parts )
				: weightData( std::move( weights ) ), partData( std::move( parts ) )
			{
			}

			double operator()( double psi ) const override
			{
				double sum = 0.0;
				for ( std::size_t i = 0; i < partData.size(); ++i )
					sum += weightData[ i ]*( *partData[ i ] )( psi );

				return sum;
			}

			double prime( double psi ) const override
			{
				double sum = 0.0;
				for ( std::size_t i = 0; i < partData.size(); ++i )
					sum += weightData[ i ]*partData[ i ]->prime( psi );

				return sum;
			}

			double doublePrime( double psi ) const override
			{
				double sum = 0.0;
				for ( std::size_t i = 0; i < partData.size(); ++i )
					sum += weightData[ i ]*partData[ i ]->doublePrime( psi );

				return sum;
			}

			double thirdPrime( double psi ) const override
			{
				double sum = 0.0;
				for ( std::size_t i = 0; i < partData.size(); ++i )
					sum += weightData[ i ]*partData[ i ]->thirdPrime( psi );

				return sum;
			}

			void tableWeights( double psi, meq::SplineProfile const &table,
			                   double valueScale, double slopeScale,
			                   meq::TableWeights &out ) const override
			{
				for ( std::size_t i = 0; i < partData.size(); ++i )
					partData[ i ]->tableWeights( psi, table, weightData[ i ]*valueScale,
					                             weightData[ i ]*slopeScale, out );
			}

			void curvatureWeights( double psi, meq::SplineProfile const &table, double scale,
			                       meq::TableWeights &out ) const override
			{
				for ( std::size_t i = 0; i < partData.size(); ++i )
					partData[ i ]->curvatureWeights( psi, table, weightData[ i ]*scale, out );
			}

			void continuousCurvature( double psi, double &curvature, double &slope ) const override
			{
				curvature = 0.0;
				slope = 0.0;
				for ( std::size_t i = 0; i < partData.size(); ++i )
				{
					double c = 0.0, s = 0.0;
					partData[ i ]->continuousCurvature( psi, c, s );
					curvature += weightData[ i ]*c;
					slope += weightData[ i ]*s;
				}
			}

			void continuousCurvatureWeights( double psi, meq::SplineProfile const &table, double scale,
			                                 meq::TableWeights &out ) const override
			{
				for ( std::size_t i = 0; i < partData.size(); ++i )
					partData[ i ]->continuousCurvatureWeights( psi, table, weightData[ i ]*scale, out );
			}

			void tables( std::vector<meq::SplineProfile const *> &out ) const override
			{
				for ( auto const &part : partData )
					part->tables( out );
			}

			// The three sums above, in their order, each part read once.
			void valueAndDerivatives( double psi, double &value, double &slope, double &curvature ) const override
			{
				value = 0.0;
				slope = 0.0;
				curvature = 0.0;
				for ( std::size_t i = 0; i < partData.size(); ++i )
				{
					double v = 0.0, s = 0.0, c = 0.0;
					partData[ i ]->valueAndDerivatives( psi, v, s, c );
					value += weightData[ i ]*v;
					slope += weightData[ i ]*s;
					curvature += weightData[ i ]*c;
				}
			}

			void tableReach( double low, double high, meq::TableReach &out ) const override
			{
				for ( auto const &part : partData )
					part->tableReach( low, high, out );
			}

		private:
			std::vector<double> weightData;
			std::vector<std::shared_ptr<meq::Profile const>> partData;
	};

	// R_0 = sqrt( 2W ) over a CardinalSplineProfile of W; see
	// meq::crossingThroughKnots().
	class SquaredCrossingProfile : public meq::Profile
	{
		public:
			explicit SquaredCrossingProfile( meq::CardinalSplineProfile half )
				: halfSquare( std::move( half ) )
			{
			}

			double operator()( double psi ) const override
			{
				return std::sqrt( 2.0*halfSquare( psi ) );
			}

			double prime( double psi ) const override
			{
				return halfSquare.prime( psi )/( *this )( psi );
			}

			double doublePrime( double psi ) const override
			{
				double const r = ( *this )( psi );
				double const slope = halfSquare.prime( psi )/r;
				return ( halfSquare.doublePrime( psi ) - slope*slope )/r;
			}

			// W = R_0^2/2, so W''' = 3 R_0' R_0'' + R_0 R_0'''.
			double thirdPrime( double psi ) const override
			{
				double const r = ( *this )( psi );
				double const slope = halfSquare.prime( psi )/r;
				double const curvature = ( halfSquare.doublePrime( psi ) - slope*slope )/r;
				return ( halfSquare.thirdPrime( psi ) - 3.0*slope*curvature )/r;
			}

			// The three above from one read of the half square.
			void valueAndDerivatives( double psi, double &value, double &slope, double &curvature ) const override
			{
				double half = 0.0, halfSlope = 0.0, halfCurvature = 0.0;
				halfSquare.valueAndDerivatives( psi, half, halfSlope, halfCurvature );
				value = std::sqrt( 2.0*half );
				slope = halfSlope/value;
				curvature = ( halfCurvature - slope*slope )/value;
			}

		private:
			meq::CardinalSplineProfile halfSquare;
	};

}

namespace meq
{

	double chargeNeutralityResidual( std::vector<Species> const & species, double psi )
	{
		double sum = 0.0;
		for ( Species const & s : species )
		{
			if ( !s.density )
				throw std::invalid_argument( "meq::chargeNeutralityResidual: a density profile is null" );

			sum += s.charge*( *s.density )( psi );
		}

		return sum;
	}

	std::shared_ptr<Profile const> neutralisingDensity( std::vector<Species> const & species, std::size_t index )
	{
		if ( index >= species.size() )
			throw std::out_of_range( "meq::neutralisingDensity: no such species" );
		if ( species.size() < 2 )
			throw std::invalid_argument( "meq::neutralisingDensity: charge neutrality needs at least two species" );
		if ( species[ index ].charge == 0.0 )
			throw std::invalid_argument( "meq::neutralisingDensity: the nominated species has zero charge, so its density is not determined by neutrality" );

		std::vector<double> weights;
		std::vector<std::shared_ptr<Profile const>> parts;
		for ( std::size_t i = 0; i < species.size(); ++i )
		{
			if ( i == index )
				continue;

			requireProfile( species[ i ].density, "a density profile" );
			weights.push_back( -species[ i ].charge/species[ index ].charge );
			parts.push_back( species[ i ].density );
		}

		return std::make_shared<CombinationProfile const>( std::move( weights ), std::move( parts ) );
	}

	std::shared_ptr<Profile const> crossingThroughKnots(
		std::shared_ptr<CardinalSpline const> basis, std::vector<double> const &crossings )
	{
		if ( !basis )
			throw std::invalid_argument( "meq::crossingThroughKnots: the basis must not be null" );
		if ( crossings.size() != basis->size() )
			throw std::invalid_argument( "meq::crossingThroughKnots: one crossing per knot" );
		std::vector<double> half( crossings.size() );
		for ( std::size_t k = 0; k < crossings.size(); ++k )
		{
			if ( !std::isfinite( crossings[ k ] ) || !( crossings[ k ] > 0.0 ) )
				throw std::invalid_argument( "meq::crossingThroughKnots: a crossing radius must be finite and positive, and knot "
					+ std::to_string( k ) + "'s is " + std::to_string( crossings[ k ] ) );
			half[ k ] = 0.5*crossings[ k ]*crossings[ k ];
		}
		return std::make_shared<SquaredCrossingProfile const>(
			CardinalSplineProfile( std::move( basis ), std::move( half ) ) );
	}

	std::shared_ptr<SplineProfile const> tabulateMidplaneCrossing(
		MidplaneField const &field, double rMin, double rMax,
		double lower, double upper, unsigned int intervals, unsigned int samples, bool threaded )
	{
		if ( !field )
			throw std::invalid_argument( "meq::tabulateMidplaneCrossing: the field is empty" );
		if ( !std::isfinite( rMin ) || !std::isfinite( rMax ) || !( rMin < rMax ) )
			throw std::invalid_argument( "meq::tabulateMidplaneCrossing: [ rMin, rMax ] must be finite and non-empty" );
		if ( !std::isfinite( lower ) || !std::isfinite( upper ) || !( lower < upper ) )
			throw std::invalid_argument( "meq::tabulateMidplaneCrossing: [ lower, upper ] must be finite and non-empty" );
		if ( intervals < 2 || samples < 2 )
			throw std::invalid_argument( "meq::tabulateMidplaneCrossing: at least two intervals and two samples" );

		// THE SAMPLES, which bracket every root and are what monotonicity is
		// judged on.
		std::size_t const count = static_cast<std::size_t>( samples ) + 1;
		std::vector<double> radius( count ), x( count ), slope( count );
		std::vector<char> found( count, 0 );
		static_cast<void>( threaded );
#ifdef _OPENMP
		#pragma omp parallel for schedule( static ) if ( threaded )
#endif
		for ( long sample = 0; sample < static_cast<long>( count ); ++sample )
		{
			std::size_t const j = static_cast<std::size_t>( sample );
			radius[ j ] = rMin + ( rMax - rMin )*static_cast<double>( j )/samples;
			found[ j ] = field( radius[ j ], x[ j ], slope[ j ] )
			             && std::isfinite( x[ j ] ) && std::isfinite( slope[ j ] );
		}

		// The run carrying x in [ lower, upper ], first to last.
		std::size_t first = count, last = 0;
		for ( std::size_t j = 0; j < count; ++j )
			if ( found[ j ] && x[ j ] >= lower && x[ j ] <= upper )
			{
				first = std::min( first, j );
				last = std::max( last, j );
			}
		if ( first == count )
			throw std::runtime_error( "meq::tabulateMidplaneCrossing: no point of the midplane in [ "
				+ std::to_string( rMin ) + ", " + std::to_string( rMax ) + " ] carries a flux in [ "
				+ std::to_string( lower ) + ", " + std::to_string( upper ) + " ], so no flux surface of the support crosses z = 0" );

		// One sample beyond each end, where there is one in the domain, so the
		// end surfaces are bracketed.
		std::size_t const a = ( first > 0 && found[ first - 1 ] ) ? first - 1 : first;
		std::size_t const b = ( last + 1 < count && found[ last + 1 ] ) ? last + 1 : last;

		/*
		 * THE PRECONDITION. Strictly monotone across the run, without a gap, and
		 * with the field's own slope agreeing in sense at every sample inside --
		 * the second test is what catches a fold the samples straddle, and a
		 * slope of the wrong SIGN, which is what a q read with the wrong
		 * orientation would give.
		 */
		double const sense = x[ b ] > x[ a ] ? 1.0 : -1.0;
		for ( std::size_t j = a; j < b; ++j )
		{
			if ( !found[ j + 1 ] )
				throw std::runtime_error( "meq::tabulateMidplaneCrossing: the midplane leaves the domain at R = "
					+ std::to_string( radius[ j + 1 ] ) + " inside the support, so a flux surface's crossing is not defined there" );
			if ( !( sense*( x[ j + 1 ] - x[ j ] ) > 0.0 ) )
				throw std::runtime_error( "meq::tabulateMidplaneCrossing: psi is NOT MONOTONE along z = 0 across the support -- it turns between R = "
					+ std::to_string( radius[ j ] ) + " and " + std::to_string( radius[ j + 1 ] )
					+ " -- so z = 0 crosses a flux surface more than once and the midplane gauge is not one condition per surface. That is a tokamak's midplane, or a mirror whose midplane flux has folded; use the fixed-radius gauge" );
		}
		for ( std::size_t j = first; j <= last; ++j )
			if ( !( sense*slope[ j ] > 0.0 ) )
				throw std::runtime_error( "meq::tabulateMidplaneCrossing: dpsi/dR read off the field at R = "
					+ std::to_string( radius[ j ] ) + " is " + std::to_string( slope[ j ] )
					+ ", against the sense of psi along the midplane, so the crossing's slope 1/( dpsi/dR ) is not defined there" );

		double const xLo = std::min( x[ a ], x[ b ] );
		double const xHi = std::max( x[ a ], x[ b ] );
		if ( xLo > lower || xHi < upper )
			throw std::runtime_error( "meq::tabulateMidplaneCrossing: the midplane inside the domain reaches fluxes [ "
				+ std::to_string( xLo ) + ", " + std::to_string( xHi ) + " ] and not the whole of [ "
				+ std::to_string( lower ) + ", " + std::to_string( upper ) + " ], so some surface of the support does not cross z = 0 in the domain" );

		/*
		 * EACH KNOT BY A SAFEGUARDED NEWTON on its bracketing samples. Newton
		 * takes the field's slope, which is q's and not exactly the derivative
		 * of psi_h, so it converges fast rather than quadratically; the bracket
		 * is what makes it certain. psi_h is discontinuous across element faces
		 * at its own discretisation error, so the end condition is the bracket's
		 * width as well as the residual's size.
		 */
		std::vector<Knot> knots( static_cast<std::size_t>( intervals ) + 1 );
		std::vector<std::exception_ptr> failures( knots.size() );
#ifdef _OPENMP
		#pragma omp parallel for schedule( dynamic, 16 ) if ( threaded )
#endif
		for ( long knot = 0; knot <= static_cast<long>( intervals ); ++knot )
		{
			try
			{
				unsigned int const i = static_cast<unsigned int>( knot );
				double const target = lower + ( upper - lower )*static_cast<double>( i )/intervals;

				// The bracket: the samples either side of target, by bisection over
				// a run that is monotone in the sense found above.
				std::size_t lo = a, hi = b;
				while ( hi - lo > 1 )
				{
					std::size_t const mid = lo + ( hi - lo )/2;
					if ( sense*( x[ mid ] - target ) <= 0.0 )
						lo = mid;
					else
						hi = mid;
				}

				double rLo = radius[ lo ], rHi = radius[ hi ];
				double r = 0.0, value = 0.0, d = 0.0;
				bool done = false;
				if ( x[ lo ] == target )
				{
					r = radius[ lo ];
					d = slope[ lo ];
					done = true;
				}
				else if ( x[ hi ] == target )
				{
					r = radius[ hi ];
					d = slope[ hi ];
					done = true;
				}
				else
				{
					r = rLo + ( rHi - rLo )*( target - x[ lo ] )/( x[ hi ] - x[ lo ] );
				}

				for ( int k = 0; k < 100 && !done; ++k )
				{
					if ( !field( r, value, d ) )
						throw std::runtime_error( "meq::tabulateMidplaneCrossing: the field was not found at R = "
							+ std::to_string( r ) + ", between two samples it was found at" );

					double const residual = value - target;
					if ( std::fabs( residual ) <= 4.0*std::numeric_limits<double>::epsilon()*std::max( 1.0, std::fabs( target ) ) )
						break;

					if ( sense*residual < 0.0 )
						rLo = r;
					else
						rHi = r;
					if ( rHi - rLo <= 4.0*std::numeric_limits<double>::epsilon()*rHi )
						break;

					double next = r - residual/d;
					if ( !( next > rLo && next < rHi ) )
						next = 0.5*( rLo + rHi );
					r = next;
				}

				if ( !done && !field( r, value, d ) )
					throw std::runtime_error( "meq::tabulateMidplaneCrossing: the field was not found at R = " + std::to_string( r ) );
				if ( !( sense*d > 0.0 ) )
					throw std::runtime_error( "meq::tabulateMidplaneCrossing: dpsi/dR at the crossing R = " + std::to_string( r )
						+ " has the wrong sense, so 1/( dpsi/dR ) is not the crossing's slope" );

				knots[ i ] = Knot{ target, r, 1.0/d };
			}
			catch ( ... )
			{
				failures[ static_cast<std::size_t>( knot ) ] = std::current_exception();
			}
		}
		// The first knot's failure in the serial order, whatever thread met it.
		for ( std::exception_ptr const &failure : failures )
			if ( failure )
				std::rethrow_exception( failure );

		return std::make_shared<SplineProfile const>( std::move( knots ) );
	}

	RotatingSource::RotatingSource( std::vector<Species> species,
		std::shared_ptr<Profile const> omega,
		std::shared_ptr<Profile const> ggPrime,
		double referenceRadius,
		double mu0,
		Closure closure,
		Gauge gauge )
		: speciesData( std::move( species ) ), omegaProfile( std::move( omega ) ),
		  ggPrimeProfile( std::move( ggPrime ) ), refRadius( referenceRadius ), permeability( mu0 ),
		  closureChoice( closure ), gaugeChoice( gauge )
	{
		if ( speciesData.size() < 2 )
			throw std::invalid_argument( "meq::RotatingSource: quasineutrality needs at least two species" );
		if ( speciesData.size() > maxSpecies )
			throw std::invalid_argument( "meq::RotatingSource: more species than meq::maxSpecies; raise that constant rather than allocating per evaluation" );

		if ( closureChoice == Closure::Automatic )
			closureChoice = speciesData.size() == 2 ? Closure::ClosedForm : Closure::RootFind;
		if ( closureChoice == Closure::ClosedForm && speciesData.size() != 2 )
			throw std::invalid_argument( "meq::RotatingSource: the closed-form closure exists only for two species; use Closure::RootFind" );

		requireProfile( ggPrimeProfile, "the g dg/dpsi profile" );

		if ( gaugeChoice == Gauge::Midplane )
		{
			if ( refRadius != 0.0 )
				throw std::invalid_argument( "meq::RotatingSource: Gauge::Midplane pins phi_0 at each flux surface's own midplane crossing and has no reference radius; pass 0 rather than a radius it would not read" );
		}
		else if ( gaugeChoice == Gauge::FixedCurve )
		{
			if ( refRadius != 0.0 )
				throw std::invalid_argument( "meq::RotatingSource: Gauge::FixedCurve pins phi_0 on a curve R_g( psi ) and has no reference radius; pass 0 rather than a radius it would not read" );
		}
		else if ( !std::isfinite( refRadius ) || refRadius <= 0.0 )
			throw std::invalid_argument( "meq::RotatingSource: the reference radius must be finite and positive" );
		if ( !std::isfinite( permeability ) )
			throw std::invalid_argument( "meq::RotatingSource: mu0 must be finite" );

		bool anyPositive = false;
		bool anyNegative = false;
		for ( Species const & s : speciesData )
		{
			requireProfile( s.temperature, "a temperature profile" );
			requireProfile( s.density, "a density profile" );

			if ( !std::isfinite( s.mass ) || s.mass <= 0.0 )
				throw std::invalid_argument( "meq::RotatingSource: every species mass must be finite and positive" );
			if ( !std::isfinite( s.charge ) || s.charge == 0.0 )
				throw std::invalid_argument( "meq::RotatingSource: every species charge must be finite and non-zero" );

			anyPositive = anyPositive || s.charge > 0.0;
			anyNegative = anyNegative || s.charge < 0.0;
		}

		// Charges of both signs. At two species this is what makes the closed
		// form's denominator Z_1 T_2 - Z_2 T_1 positive; at any number it is what
		// gives (97) a root at all, since the left hand side has to change sign.
		if ( !anyPositive || !anyNegative )
			throw std::invalid_argument( "meq::RotatingSource: the species must carry charges of both signs, or quasineutrality has no solution" );

		checkNeutrality();
	}

	void RotatingSource::checkNeutrality() const
	{
		// The closures are derived from Sum_s Z_s n_s0 = 0 and are simply wrong
		// without it -- not inaccurate, wrong -- so this is a throw and not a
		// warning. neutralisingDensity() is how a caller builds a conforming set.
		for ( int i = 0; i <= neutralitySamples; ++i )
		{
			double const psi = static_cast<double>( i )/neutralitySamples;

			double scale = 0.0;
			for ( Species const & s : speciesData )
				scale += std::fabs( s.charge*( *s.density )( psi ) );

			double const residual = chargeNeutralityResidual( speciesData, psi );

			if ( std::fabs( residual ) > neutralityTolerance*std::max( 1.0, scale ) )
				throw std::invalid_argument( "meq::RotatingSource: the species violate charge neutrality on the reference curve at psi = "
					+ std::to_string( psi ) + "; sum of Z_s n_s0 is " + std::to_string( residual ) );
		}
	}

	void RotatingSource::replaceProfiles( std::vector<std::shared_ptr<Profile const>> densities,
	                                      std::shared_ptr<Profile const> omega )
	{
		if ( densities.size() != speciesData.size() )
			throw std::invalid_argument( "meq::RotatingSource::replaceProfiles: one density a species" );
		for ( auto const &d : densities )
			requireProfile( d, "a density profile" );
		std::vector<std::shared_ptr<Profile const>> saved;
		for ( Species &s : speciesData )
			saved.push_back( s.density );
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
			speciesData[ s ].density = densities[ s ];
		try
		{
			checkNeutrality();
		}
		catch ( ... )
		{
			for ( std::size_t s = 0; s < speciesData.size(); ++s )
				speciesData[ s ].density = saved[ s ];
			throw;
		}
		omegaProfile = std::move( omega );
	}

	template <typename T>
	struct RotatingSource::Samples
	{
		std::array<T, maxSpecies> t;
		std::array<T, maxSpecies> tPrime;
		std::array<T, maxSpecies> tDoublePrime;
		std::array<T, maxSpecies> n;
		std::array<T, maxSpecies> nPrime;
		std::array<T, maxSpecies> nDoublePrime;
		// omega and its two derivatives, zero without rotation.
		T w0;
		T wPrime0;
		T wDoublePrime0;
	};

	RotatingSource::Samples<double> RotatingSource::sampleAt( double psi ) const
	{
		// Every profile's three levels through one valueAndDerivatives()
		// each: one interval search a table, each level the separate call's
		// to the bit.
		// Under a meq::ContinuousCurvature each curvature is then the
		// profile's continuous one: the level dF/dpsi reads.
		Samples<double> x{};
		bool const continuous = ContinuousCurvature::inForce();
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
		{
			speciesData[ s ].temperature->valueAndDerivatives( psi, x.t[ s ], x.tPrime[ s ], x.tDoublePrime[ s ] );
			speciesData[ s ].density->valueAndDerivatives( psi, x.n[ s ], x.nPrime[ s ], x.nDoublePrime[ s ] );
			if ( continuous )
			{
				x.tDoublePrime[ s ] = curvatureLevel( *speciesData[ s ].temperature, psi );
				x.nDoublePrime[ s ] = curvatureLevel( *speciesData[ s ].density, psi );
			}
		}
		if ( omegaProfile )
		{
			omegaProfile->valueAndDerivatives( psi, x.w0, x.wPrime0, x.wDoublePrime0 );
			if ( continuous )
				x.wDoublePrime0 = curvatureLevel( *omegaProfile, psi );
		}
		return x;
	}

	RotatingSource::State RotatingSource::closedFormState( Samples<double> const & x, double radius,
	                                                       double psi ) const
	{
		// rootFindSamples()' temperature test: a cold point carries no plasma
		// where both densities vanish, and is refused where not.
		bool const cold = !( x.t[ 0 ] > 0.0 ) || !( x.t[ 1 ] > 0.0 );
		if ( cold && x.n[ 0 ] == 0.0 && x.n[ 1 ] == 0.0 )
			return State{};
		if ( cold )
			throw std::invalid_argument( "meq::RotatingSource: a species temperature is not positive at psi = "
				+ std::to_string( psi ) + " where a density is not zero, so (97) has no Maxwellian: a "
				"temperature that vanishes at a label must vanish where every density does" );
		if ( !omegaProfile )
		{
			State state{};
			state.potential = 0.0;
			state.potentialPrime = 0.0;
			state.potentialDoublePrime = 0.0;
			for ( std::size_t s = 0; s < 2; ++s )
			{
				state.exponent[ s ] = 0.0;
				state.exponentPrime[ s ] = 0.0;
				state.exponentDoublePrime[ s ] = 0.0;
			}
			return state;
		}
		return closedFormFrom( x, radius, psi );
	}

	template <typename T>
	RotatingSource::StateOf<T> RotatingSource::closedFormFrom( Samples<T> const & x, double radius,
	                                                           double psi ) const
	{
		// ( R^2 - R_*^2 )/2 and its derivatives: constant in psi under the
		// fixed-radius gauge, so the h' and h'' terms in closedFormWith() are
		// exactly zero there and every fixed-radius answer is the product it
		// always was.
		double h = 0.0, hPrime = 0.0, hDoublePrime = 0.0;
		halfDelta( radius, psi, h, hPrime, hDoublePrime );
		return closedFormWith( x, h, hPrime, hDoublePrime );
	}

	template <typename T, typename H>
	RotatingSource::StateOf<T> RotatingSource::closedFormWith( Samples<T> const & x, H const & h,
	                                                           H const & hPrime, H const & hDoublePrime ) const
	{
		// Two species. Taking logarithms of (97) makes it linear in phi_0, and
		// the two exponents come out EQUAL:
		//
		//     C( psi ) = omega^2 ( Z_1 m_2 - Z_2 m_1 )/( Z_1 T_2 - Z_2 T_1 )
		//     e phi_0  = omega^2 ( R^2 - R_ref^2 )( m_1 T_2 - m_2 T_1 )/2( Z_1 T_2 - Z_2 T_1 )
		//
		// which for ions and electrons ( Z_2 = -1 ) is the familiar
		// omega^2 ( m_i + Z_i m_e )/( T_i + Z_i T_e ). The electron mass is kept
		// rather than dropped: it costs one term and removes a question. That the
		// exponents are equal is what makes Sum_s Z_s n_s vanish at every R once
		// it vanishes at R_ref. With rotation: closedFormState() answers the
		// static case before reaching here.
		StateOf<T> state{};

		Species const & one = speciesData[ 0 ];
		Species const & two = speciesData[ 1 ];

		double const k = one.charge*two.mass - two.charge*one.mass;

		T const t1 = x.t[ 0 ];
		T const t2 = x.t[ 1 ];
		T const d = one.charge*t2 - two.charge*t1;

		if ( valueOf( d ) == 0.0 )
			throw std::invalid_argument( "meq::RotatingSource: Z_1 T_2 - Z_2 T_1 vanishes, so the quasineutrality closure is singular; with opposite charges this needs a temperature to have gone non-positive" );

		T const t1Prime = x.tPrime[ 0 ];
		T const t2Prime = x.tPrime[ 1 ];
		T const dPrime = one.charge*t2Prime - two.charge*t1Prime;
		T const dDoublePrime = one.charge*x.tDoublePrime[ 1 ]
			- two.charge*x.tDoublePrime[ 0 ];

		// W = omega^2, so the chain rule below is in one variable rather than two.
		T const w0 = x.w0;
		T const wPrime0 = x.wPrime0;
		T const wDoublePrime0 = x.wDoublePrime0;

		T const w = w0*w0;
		T const wPrime = 2.0*w0*wPrime0;
		T const wDoublePrime = 2.0*( wPrime0*wPrime0 + w0*wDoublePrime0 );

		T const c = k*w/d;
		T const cPrime = k*( wPrime/d - w*dPrime/( d*d ) );
		T const cDoublePrime = k*( wDoublePrime/d - 2.0*wPrime*dPrime/( d*d ) - w*dDoublePrime/( d*d )
			+ 2.0*w*dPrime*dPrime/( d*d*d ) );

		for ( std::size_t s = 0; s < 2; ++s )
		{
			state.exponent[ s ] = c*h;
			state.exponentPrime[ s ] = cPrime*h + c*hPrime;
			state.exponentDoublePrime[ s ] = cDoublePrime*h + 2.0*cPrime*hPrime + c*hDoublePrime;
		}

		// e phi_0 and its derivatives, from the same denominator. The numerator is
		// a mass-weighted temperature difference: two species with equal m/T leave
		// nothing for the field to separate and phi_0 vanishes identically.
		T const num = one.mass*t2 - two.mass*t1;
		T const numPrime = one.mass*t2Prime - two.mass*t1Prime;
		T const numDoublePrime = one.mass*x.tDoublePrime[ 1 ]
			- two.mass*x.tDoublePrime[ 0 ];

		T const ratio = num/d;
		T const ratioPrime = numPrime/d - num*dPrime/( d*d );
		T const ratioDoublePrime = numDoublePrime/d - 2.0*numPrime*dPrime/( d*d )
			- num*dDoublePrime/( d*d ) + 2.0*num*dPrime*dPrime/( d*d*d );

		// e phi_0 = u h with u = omega^2 num/d, differentiated as a product.
		T const u = w*ratio;
		T const uPrime = wPrime*ratio + w*ratioPrime;
		T const uDoublePrime = wDoublePrime*ratio + 2.0*wPrime*ratioPrime + w*ratioDoublePrime;

		state.potential = u*h;
		state.potentialPrime = uPrime*h + u*hPrime;
		state.potentialDoublePrime = uDoublePrime*h + 2.0*uPrime*hPrime + u*hDoublePrime;

		return state;
	}

	namespace
	{
		/*
		 * EVERY DENSITY ZERO AT ONCE: a plasma edge where the profiles vanish
		 * together -- a box's tables that vanish at its labels, which the cut
		 * rule reads exactly on the label. (97) is then 0 = 0 and the root find 0/0. Its
		 * limit is the root for the LEADING TAYLOR COEFFICIENTS: with n_s0 ~
		 * c_s t^q, (97) divided by t^q is Sum_s Z_s ( n_s0/t^q ) e^A_s = 0, so
		 * the closure runs on n_s0/t^q, whose value and slope are n^( q )/q!
		 * and n^( q + 1 )/( q + 1 )!. A profile carries two derivatives, so at
		 * q = 1 the root and its slope are exact and the curvature drops n''',
		 * and at q = 2 the root is exact; both enter F and its derivatives only
		 * beside a zero density, the slope at q = 1 aside.
		 *
		 * Replaces @a value and @a slope by the leading coefficients, up to a
		 * common sign, and zeroes @a curvature, and returns true, where they
		 * are a plasma: one sign, and some nonzero of each charge sign, which
		 * is what the root find needs. False otherwise -- vanishing to third order, or a
		 * second derivative that is only a table's rounding (a Hermite cubic
		 * from a double zero has a curvature there of rounding size and either
		 * sign) -- and then every term of F and its derivatives carries a zero
		 * density, so the potential is not read.
		 */
		template <typename T>
		bool leadingCoefficients( std::vector<Species> const &species, std::array<T, maxSpecies> &value,
		                          std::array<T, maxSpecies> &slope, std::array<T, maxSpecies> &curvature )
		{
			// A template on the scalar, so that profileDerivatives()'s dual
			// samples take the same branches on their values and carry each
			// coefficient's tangent along with it: the leading coefficient is
			// the slope's entry, or half the curvature's, sign and all.
			std::size_t const n = species.size();
			bool firstZero = true;
			for ( std::size_t s = 0; s < n; ++s )
				firstZero = firstZero && valueOf( slope[ s ] ) == 0.0;
			std::array<T, maxSpecies> lead, next;
			for ( std::size_t s = 0; s < n; ++s )
			{
				if ( firstZero )
				{
					lead[ s ] = 0.5*curvature[ s ];
					next[ s ] = 0.0*curvature[ s ];
				}
				else
				{
					lead[ s ] = slope[ s ];
					next[ s ] = 0.5*curvature[ s ];
				}
			}
			// The root reads only their ratios, so a common sign is free: on
			// the side of decreasing psi, Psi = 1's, odd orders' are negative.
			bool nonPositive = true;
			for ( std::size_t s = 0; s < n; ++s )
				nonPositive = nonPositive && valueOf( lead[ s ] ) <= 0.0;
			if ( nonPositive )
				for ( std::size_t s = 0; s < n; ++s )
				{
					lead[ s ] = -lead[ s ];
					next[ s ] = -next[ s ];
				}
			bool positive = false, negative = false;
			for ( std::size_t s = 0; s < n; ++s )
			{
				double const l = valueOf( lead[ s ] );
				if ( l < 0.0 )
					return false;
				positive = positive || ( l > 0.0 && species[ s ].charge > 0.0 );
				negative = negative || ( l > 0.0 && species[ s ].charge < 0.0 );
			}
			if ( !positive || !negative )
				return false;
			for ( std::size_t s = 0; s < n; ++s )
			{
				value[ s ] = lead[ s ];
				slope[ s ] = next[ s ];
				curvature[ s ] = 0.0*curvature[ s ];
			}
			return true;
		}

		/*
		 * THE SAMPLES THE ROOT FIND SOLVES ON, from the profiles' own: every
		 * temperature positive, or (97) has no Maxwellian, and where every
		 * density is zero at once the densities' three levels replaced by
		 * leadingCoefficients()'. False where they cannot be, and then the
		 * potential is not read. Only the closure reads the replacement: the
		 * pressure is the profiles' own samples, whose densities are zero.
		 */
		template <typename X>
		bool rootFindSamples( std::vector<Species> const &species, X &x, double psi )
		{
			std::size_t const n = species.size();
			bool allZero = true;
			bool cold = false;
			for ( std::size_t s = 0; s < n; ++s )
				allZero = allZero && valueOf( x.n[ s ] ) == 0.0;
			for ( std::size_t s = 0; s < n; ++s )
				cold = cold || !( valueOf( x.t[ s ] ) > 0.0 );
			// A TEMPERATURE THAT VANISHES AT A LABEL, in a table that
			// vanishes there with every density, reaches zero where every
			// density does: the point carries no plasma, and no potential is
			// read.
			if ( cold && allZero )
				return false;
			for ( std::size_t s = 0; s < n; ++s )
			{
				if ( !( valueOf( x.t[ s ] ) > 0.0 ) )
					throw std::invalid_argument( "meq::RotatingSource: a species temperature is not positive at psi = "
						+ std::to_string( psi ) + " where a density is not zero, so (97) has no Maxwellian to solve "
						"for: a temperature that vanishes at a label must vanish where every density does" );
			}
			return !allZero || leadingCoefficients( species, x.n, x.nPrime, x.nDoublePrime );
		}
	}

	RotatingSource::State RotatingSource::rootFindState( Samples<double> const & samples, double radius,
	                                                     double psi ) const
	{
		double h = 0.0, hPrime = 0.0, hDoublePrime = 0.0;
		halfDelta( radius, psi, h, hPrime, hDoublePrime );

		// rootFindSamples() may take the leading coefficients in place.
		Samples<double> x = samples;
		if ( !rootFindSamples( speciesData, x, psi ) )
		{
			// EVERY DENSITY ZERO AT ONCE, vanishing to third order or more,
			// or to a second order that is a table's rounding: every term of
			// F carries a zero density and the potential is not read. Zero
			// exponents, so that a centrifugal one cannot overflow into
			// infinity times zero.
			return State{};
		}
		std::array<double, maxSpecies> v{};
		double top = 0.0;
		double const y = rootFindPotential( x, h, psi, v, top );
		return rootFindFrom( x, y, v, h, hPrime, hDoublePrime );
	}

	double RotatingSource::rootFindPotential( Samples<double> const & x, double h, double psi,
	                                          std::array<double, maxSpecies> & v,
	                                          double & lastTop ) const
	{
		// The general closure. (97) is transcendental for three or more species,
		// but as well behaved as such a thing gets: its derivative in phi_0 is
		//
		//     -e Sum_s ( Z_s^2/T_s ) n_s  <  0   strictly,
		//
		// every term carrying Z_s^2, so the left hand side is strictly decreasing
		// for positive densities and temperatures. With charges of both signs it
		// runs from +infinity to -infinity, so the root exists, is unique, and can
		// be bracketed -- a safeguarded Newton cannot fail.
		std::size_t const n = speciesData.size();
		std::array<double, maxSpecies> const &t = x.t;
		std::array<double, maxSpecies> const &nRef = x.n;
		double scale = 0.0;

		// @a x is rootFindSamples()': temperatures positive, and the
		// densities' leading coefficients where every density is zero.
		for ( std::size_t s = 0; s < n; ++s )
			scale = std::max( scale, t[ s ] );

		double const w0 = x.w0;
		double const w = w0*w0;

		// The centrifugal half of the exponent, which does not move during the
		// solve, and the value of Sum_s Z_s n_s at a trial potential. Evaluated
		// with the largest exponent factored out, so that a high Mach number
		// cannot overflow the residual: every shifted exponent is at most one, and
		// the common factor cancels out of both the sign test and the Newton step.
		// The factor is kept, so the dual pass can shift by the same one.
		auto shifted = [ & ]( double y, std::array<double, maxSpecies> & value )
		{
			double top = -std::numeric_limits<double>::infinity();
			for ( std::size_t s = 0; s < n; ++s )
			{
				value[ s ] = speciesData[ s ].mass*w*h/t[ s ] - speciesData[ s ].charge*y/t[ s ];
				top = std::max( top, value[ s ] );
			}
			for ( std::size_t s = 0; s < n; ++s )
				value[ s ] = nRef[ s ]*std::exp( value[ s ] - top );
			lastTop = top;
		};

		auto residual = [ & ]( double y )
		{
			shifted( y, v );
			double sum = 0.0;
			for ( std::size_t s = 0; s < n; ++s )
				sum += speciesData[ s ].charge*v[ s ];

			return sum;
		};

		// Bracket. G is decreasing, so the low end is where it is positive.
		double step = std::max( scale, 1.0e-300 );
		double lo = 0.0, hi = 0.0;
		double const atZero = residual( 0.0 );

		if ( atZero > 0.0 )
		{
			lo = 0.0;
			hi = step;
			for ( int i = 0; i < 200 && residual( hi ) > 0.0; ++i )
			{
				lo = hi;
				hi *= 2.0;
			}
		}
		else
		{
			hi = 0.0;
			lo = -step;
			for ( int i = 0; i < 200 && residual( lo ) < 0.0; ++i )
			{
				hi = lo;
				lo *= 2.0;
			}
		}

		double y = 0.5*( lo + hi );
		bool converged = false;
		double previousStep = hi - lo;

		for ( int i = 0; i < potentialIterations; ++i )
		{
			shifted( y, v );

			double numer = 0.0;
			double denom = 0.0;
			double magnitude = 0.0;
			for ( std::size_t s = 0; s < n; ++s )
			{
				double const z = speciesData[ s ].charge;
				numer += z*v[ s ];
				denom += z*z*v[ s ]/t[ s ];
				magnitude += std::fabs( z*v[ s ] );
			}

			if ( std::fabs( numer ) <= potentialTolerance*magnitude )
			{
				converged = true;
				break;
			}

			if ( numer > 0.0 )
				lo = y;
			else
				hi = y;

			// THE BRACKET HAS CLOSED: the root lies between two adjacent
			// doubles. Far from a plasma's reference curve at high Mach, y/T_s is
			// so large that one ulp of y moves the residual by more than the
			// relative tolerance above, which then cannot pass -- MEASURED on
			// examples/mirror-three-species.toml's output grid, with
			// RotatingSourceTests' theRootFindEndsWhenItsBracketDoes the
			// regression. The root is known to the last bit, which is the answer.
			if ( hi - lo <= 4.0*std::numeric_limits<double>::epsilon()*std::max( std::fabs( lo ), std::fabs( hi ) ) )
			{
				converged = true;
				break;
			}

			// Newton on G, which is y + numer/denom because G' = -denom. Bisect
			// whenever that leaves the bracket, which is what makes it safeguarded
			// rather than merely fast -- AND whenever it has not halved the step
			// before it. Where one species' exponential dominates the sum, G'/G
			// is that species' Z/T and Newton walks by T a step across a bracket
			// of thousands of T: inside the bracket every time, and never there.
			double next = y + numer/denom;
			if ( !( next > lo && next < hi ) || 2.0*std::fabs( next - y ) > std::fabs( previousStep ) )
				next = 0.5*( lo + hi );
			previousStep = next - y;

			if ( next == y )
			{
				converged = true;
				break;
			}
			y = next;
		}

		if ( !converged )
			throw std::runtime_error( "meq::RotatingSource: the quasineutrality root find did not converge at psi = "
				+ std::to_string( psi ) + "; the closure is strictly monotone, so this means a profile has gone non-physical" );

		return y;
	}

	template <typename T, typename H>
	RotatingSource::StateOf<T> RotatingSource::rootFindFrom( Samples<T> const & x, T const & y,
	                                                         std::array<T, maxSpecies> const & v,
	                                                         H const & h, H const & hPrime,
	                                                         H const & hDoublePrime ) const
	{
		using std::exp;
		std::size_t const n = speciesData.size();
		std::array<T, maxSpecies> const &t = x.t;
		std::array<T, maxSpecies> const &tPrime = x.tPrime;
		std::array<T, maxSpecies> const &tDoublePrime = x.tDoublePrime;
		std::array<T, maxSpecies> const &nRef = x.n;
		std::array<T, maxSpecies> const &nRefPrime = x.nPrime;
		std::array<T, maxSpecies> const &nRefDoublePrime = x.nDoublePrime;

		T const w0 = x.w0;
		T const wPrime0 = x.wPrime0;
		T const wDoublePrime0 = x.wDoublePrime0;

		T const w = w0*w0;
		T const wPrime = 2.0*w0*wPrime0;
		T const wDoublePrime = 2.0*( wPrime0*wPrime0 + w0*wDoublePrime0 );

		// phi_0's psi-derivatives, by IMPLICIT differentiation of (97). Sum_s Z_s
		// n_s vanishes identically in psi, so its first and second derivatives do
		// too, and each gives one linear equation for one derivative of y against
		// the same denominator the Newton step used. Differencing the root find
		// from outside would instead give a derivative whose accuracy is the inner
		// tolerance -- see the class documentation.
		StateOf<T> state{};
		state.potential = y;

		std::array<T, maxSpecies> b{}, bPrime{};
		T denom = 0.0;
		for ( std::size_t s = 0; s < n; ++s )
			denom += speciesData[ s ].charge*speciesData[ s ].charge*v[ s ]/t[ s ];

		// v[ s ] is n_s0 exp( A_s - max A ), so dividing it by n_s0 recovers the
		// shifted exponential alone -- which is what the numerator wants, since
		// n_s0 appears there explicitly. Guarded because a density may
		// legitimately pass through zero, where the whole term does too.
		T firstNumer = 0.0;
		for ( std::size_t s = 0; s < n; ++s )
		{
			double const z = speciesData[ s ].charge;
			double const m = speciesData[ s ].mass;
			T const ti = t[ s ], tp = tPrime[ s ];

			// B_s = dA_s/dpsi at FIXED y. The centrifugal half is m u_s h with
			// u_s = omega^2/T_s, so its derivative is m( u_s' h + u_s h' ), and
			// h' is the midplane gauge's -R_0 R_0' -- zero under a fixed radius.
			b[ s ] = m*( h*( wPrime/ti - w*tp/( ti*ti ) ) + hPrime*w/ti ) + z*y*tp/( ti*ti );

			T const e = valueOf( nRef[ s ] ) == 0.0 ? T( 0.0 ) : T( v[ s ]/nRef[ s ] );
			firstNumer += z*( nRefPrime[ s ] + nRef[ s ]*b[ s ] )*e;
		}

		T const yPrime = firstNumer/denom;
		state.potentialPrime = yPrime;

		T secondNumer = 0.0;
		std::array<T, maxSpecies> l{};
		for ( std::size_t s = 0; s < n; ++s )
		{
			double const z = speciesData[ s ].charge;
			double const m = speciesData[ s ].mass;
			T const ti = t[ s ], tp = tPrime[ s ], tpp = tDoublePrime[ s ];

			l[ s ] = b[ s ] - z*yPrime/ti;

			bPrime[ s ] = m*( h*( wDoublePrime/ti - 2.0*wPrime*tp/( ti*ti )
					- w*tpp/( ti*ti ) + 2.0*w*tp*tp/( ti*ti*ti ) )
					+ 2.0*hPrime*( wPrime/ti - w*tp/( ti*ti ) ) + hDoublePrime*w/ti )
				+ z*yPrime*tp/( ti*ti ) + z*y*( tpp/( ti*ti ) - 2.0*tp*tp/( ti*ti*ti ) );

			T const e = valueOf( nRef[ s ] ) == 0.0 ? T( 0.0 ) : T( v[ s ]/nRef[ s ] );
			secondNumer += z*( nRefDoublePrime[ s ] + 2.0*nRefPrime[ s ]*l[ s ]
				+ nRef[ s ]*( l[ s ]*l[ s ] + bPrime[ s ] ) + nRef[ s ]*z*yPrime*tp/( ti*ti ) )*e;
		}

		T const yDoublePrime = secondNumer/denom;
		state.potentialDoublePrime = yDoublePrime;

		for ( std::size_t s = 0; s < n; ++s )
		{
			double const z = speciesData[ s ].charge;
			T const ti = t[ s ], tp = tPrime[ s ];

			state.exponent[ s ] = speciesData[ s ].mass*w*h/ti - z*y/ti;
			state.exponentPrime[ s ] = l[ s ];
			state.exponentDoublePrime[ s ] = bPrime[ s ] - z*yDoublePrime/ti + z*yPrime*tp/( ti*ti );
		}

		return state;
	}

	void RotatingSource::halfDelta( double radius, double psi, double & value,
		double & prime, double & doublePrime ) const
	{
		if ( gaugeChoice == Gauge::FixedRadius )
		{
			value = ( radius*radius - refRadius*refRadius )/2.0;
			prime = 0.0;
			doublePrime = 0.0;
			return;
		}

		// THE MIDPLANE GAUGE, AND THE FIXED CURVE, WHICH IS THE SAME
		// ALGEBRA ON A TABLE NOBODY REPLACES. h = ( R^2 - R_0^2 )/2 at fixed R, so
		//
		//     h'  = -R_0 R_0'
		//     h'' = -( R_0'^2 + R_0 R_0'' )
		//
		// with R_0', R_0'' the table's own derivatives -- the knots' C^2
		// spline, or a Hermite table whose R_0'' is piecewise linear and jumps
		// at its knots -- exactly the derivatives of the R_0 that h uses, so
		// dFdPsi() is the derivative of f() for the table in hand.
		if ( !midplaneTable && gaugeChoice == Gauge::FixedCurve )
			throw std::logic_error( "meq::RotatingSource: Gauge::FixedCurve has no curve R_g( psi ) yet. GradShafranovSolver supplies the vacuum's midplane crossing through NormalisedSource::setVacuumMidplaneField() before the first residual of a normalised solve; elsewhere call setMidplaneCrossing() first" );
		if ( !midplaneTable )
			throw std::logic_error( "meq::RotatingSource: Gauge::Midplane has no midplane crossing R_0( psi ) yet. GradShafranovSolver supplies it at every residual of the bordered solve, as the interpolant through its crossings' knots, so a midplane-gauged source is solved as a meq::NormalisedRotatingSource; elsewhere call setMidplaneCrossing() first" );

		// Under a meq::ContinuousCurvature, h'' is a level dF/dpsi reads and
		// takes R_0's continuous curvature (curvatureLevel()).
		double r0 = 0.0, r0Prime = 0.0, r0DoublePrime = 0.0;
		midplaneTable->valueAndDerivatives( psi, r0, r0Prime, r0DoublePrime );
		if ( ContinuousCurvature::inForce() )
			r0DoublePrime = curvatureLevel( *midplaneTable, psi );

		value = ( radius*radius - r0*r0 )/2.0;
		prime = -r0*r0Prime;
		doublePrime = -( r0Prime*r0Prime + r0*r0DoublePrime );
	}

	void RotatingSource::setMidplaneCrossing( std::shared_ptr<Profile const> table )
	{
		if ( gaugeChoice == Gauge::FixedRadius )
			throw std::logic_error( "meq::RotatingSource::setMidplaneCrossing: this source is in Gauge::FixedRadius, which pins phi_0 at a constant radius and reads no crossing" );
		if ( !table )
			throw std::invalid_argument( "meq::RotatingSource::setMidplaneCrossing: the table must not be null" );

		midplaneTable = std::move( table );
	}

	Profile const * RotatingSource::midplaneCrossing() const
	{
		return midplaneTable.get();
	}

	RotatingSource::LabelCheck RotatingSource::labelCheck( std::shared_ptr<Profile const> curve ) const
	{
		if ( !curve )
			throw std::invalid_argument( "meq::RotatingSource::labelCheck: the curve must not be null" );

		/*
		 * ON A COPY CARRYING THE CURVE, so this source's own table is neither
		 * read nor replaced. The peak is taken ALONG the curve, where on a
		 * mirror every surface is widest and its centrifugal density largest.
		 * Each label is swept over every radius it can reach, ( 0, R_g( label ) ]
		 * -- a mirror's surface is widest where it crosses z = 0, and the
		 * solved label surface passes through the label point -- because the
		 * solved surface does not lie on the vacuum's off the midplane, and a
		 * profile set meeting the precondition makes F vanish there at EVERY
		 * radius: at two species F's bracket is linear in ( R^2 - R_g^2 )/2,
		 * and both its coefficients must vanish. NOT beyond R_g( label ),
		 * which no label surface reaches and where the centrifugal factor of
		 * a heavy species is astronomical -- MEASURED, 3e+68 of the peak at the
		 * inner label read at the outer one's radius, for profiles whose
		 * densities fall to 1e-6 there.
		 */
		RotatingSource probe( *this );
		if ( gaugeChoice != Gauge::FixedRadius )
			probe.midplaneTable = curve;

		int const along = 256;
		int const across = 128;
		LabelCheck out;
		for ( int i = 0; i <= along; ++i )
		{
			double const x = static_cast<double>( i )/along;
			double const radius = ( *curve )( x );
			if ( !( radius > 0.0 ) )
				continue;
			out.peak = std::max( out.peak, std::fabs( probe.f( radius, 0.0, x ) )/radius );
		}
		for ( double label : { 0.0, 1.0 } )
			for ( int k = 1; k <= across; ++k )
			{
				double const radius = ( *curve )( label )*static_cast<double>( k )/across;
				double const value = std::fabs( probe.f( radius, 0.0, label ) )/radius;
				double &atLabel = out.worstAt[ label == 0.0 ? 0 : 1 ];
				atLabel = std::max( atLabel, value );
				if ( value > out.worst )
				{
					out.worst = value;
					out.label = label;
					out.radius = radius;
				}
			}
		out.relative = out.peak > 0.0 ? out.worst/out.peak
		                              : ( out.worst > 0.0 ? std::numeric_limits<double>::infinity() : 0.0 );
		return out;
	}

	RotatingSource::CurveReading RotatingSource::sourceAlong( std::shared_ptr<Profile const> curve,
	                                                          std::vector<double> const &at, int samples ) const
	{
		if ( !curve )
			throw std::invalid_argument( "meq::RotatingSource::sourceAlong: the curve must not be null" );
		if ( samples < 2 )
			throw std::invalid_argument( "meq::RotatingSource::sourceAlong: the peak needs at least two samples" );

		RotatingSource probe( *this );
		if ( gaugeChoice != Gauge::FixedRadius )
			probe.midplaneTable = curve;
		auto reading = [ & ]( double x )
		{
			double const radius = ( *curve )( x );
			return radius > 0.0 ? std::fabs( probe.f( radius, 0.0, x ) )/radius : 0.0;
		};

		CurveReading out;
		for ( int i = 0; i <= samples; ++i )
			out.peak = std::max( out.peak, reading( static_cast<double>( i )/samples ) );
		for ( double x : at )
		{
			out.values.push_back( reading( x ) );
			out.peak = std::max( out.peak, out.values.back() );
		}
		return out;
	}

	void RotatingSource::crossingDerivatives( double radius, double psi, double &dFdW,
	                                          double &dFdWPrime ) const
	{
		if ( gaugeChoice != Gauge::Midplane )
			throw std::logic_error( "meq::RotatingSource::crossingDerivatives: this source is in Gauge::FixedRadius, whose F reads no crossing" );

		dFdW = 0.0;
		dFdWPrime = 0.0;
		if ( !omegaProfile )
			return;

		/*
		 * dp'/dh AND dp'/dh' AT FIXED ( R, psi ), h = R^2/2 - W.
		 *
		 * p' = Sum_s e^A_s [ ( n_s0' + n_s0 A_s' ) T_s + n_s0 T_s' ], so with
		 * alpha_s = dA_s/dh, and A_s independent of h' -- (97) holds at each
		 * point and h' is not in it --
		 *
		 *     dp'/dh  = Sum_s e^A_s [ alpha_s ( ( n_s0' + n_s0 A_s' ) T_s + n_s0 T_s' )
		 *                             + n_s0 T_s dA_s'/dh ]
		 *     dp'/dh' = Sum_s e^A_s n_s0 T_s dA_s'/dh'
		 *
		 * and the closures differ only in alpha_s, dA_s'/dh and dA_s'/dh'.
		 * W = R_0^2/2 enters as -h, so both derivatives change sign at the end.
		 * dy'/dh and dy'/dh' are the potential's, which a closure's bracket reads.
		 */
		Samples<double> const x = sampleAt( psi );
		State const state = stateFrom( x, radius, psi );
		std::size_t const n = speciesData.size();
		std::array<double, maxSpecies> alpha{}, lH{}, lHPrime{};
		double yPrimeH = 0.0, yPrimeHPrime = 0.0;

		double const w0 = x.w0;
		double const wPrime0 = x.wPrime0;
		double const w = w0*w0;
		double const wPrime = 2.0*w0*wPrime0;

		if ( closureChoice == Closure::ClosedForm )
		{
			// A = C h and A' = C' h + C h', so alpha = C, dA'/dh = C' and
			// dA'/dh' = C -- closedFormState()'s C, rebuilt here.
			Species const & one = speciesData[ 0 ];
			Species const & two = speciesData[ 1 ];
			double const k = one.charge*two.mass - two.charge*one.mass;
			double const d = one.charge*x.t[ 1 ] - two.charge*x.t[ 0 ];
			double const dPrime = one.charge*x.tPrime[ 1 ] - two.charge*x.tPrime[ 0 ];
			double const c = k*w/d;
			double const cPrime = k*( wPrime/d - w*dPrime/( d*d ) );
			for ( std::size_t s = 0; s < 2; ++s )
			{
				alpha[ s ] = c;
				lH[ s ] = cPrime;
				lHPrime[ s ] = c;
			}
			// A_1 = ( m_1 omega^2 h - Z_1 y )/T_1, solved for y.
			yPrimeH = ( one.mass*wPrime - x.tPrime[ 0 ]*c - x.t[ 0 ]*cPrime )/one.charge;
			yPrimeHPrime = ( one.mass*w - x.t[ 0 ]*c )/one.charge;
		}
		else
		{
			/*
			 * THE ROOT FIND, DIFFERENTIATED IMPLICITLY AS rootFindState() IS.
			 *
			 * y = e phi_0 solves G = Sum_s Z_s n_s0 e^A_s = 0 with
			 * A_s = m_s W_s h - Z_s y/T_s, W_s = omega^2/T_s, so at fixed psi
			 *
			 *     dy/dh = Sum_s Z_s n_s m_s W_s / D,   D = Sum_s Z_s^2 n_s/T_s
			 *
			 * and alpha_s = m_s W_s - Z_s y_h/T_s. The exponent's slope is
			 * A_s' = b_s - Z_s y'/T_s with y' = N/D, N = Sum_s Z_s ( n_s0' + n_s0 b_s ) e^A_s
			 * and b_s rootFindState()'s B_s, whose h- and y-dependence is
			 * m_s beta_s h + m_s W_s h' + Z_s y T_s'/T_s^2. Every sum is over
			 * n_s = n_s0 e^A_s, so a common factor cancels from every ratio.
			 */
			std::array<double, maxSpecies> e{}, b{}, nRef{}, nRefPrime{}, t{}, tPrime{}, beta{};
			for ( std::size_t s = 0; s < n; ++s )
			{
				nRef[ s ] = x.n[ s ];
				nRefPrime[ s ] = x.nPrime[ s ];
			}
			// EVERY DENSITY ZERO AT ONCE, rootFindState()'s limit: every ratio
			// below is taken on the leading Taylor coefficients, n_s0/t^q, and
			// where the densities vanish to third order every term of p_h
			// carries a zero and the ratios are not read.
			bool allZero = true;
			for ( std::size_t s = 0; s < n; ++s )
				allZero = allZero && nRef[ s ] == 0.0;
			if ( allZero )
			{
				std::array<double, maxSpecies> second{};
				for ( std::size_t s = 0; s < n; ++s )
					second[ s ] = x.nDoublePrime[ s ];
				if ( !leadingCoefficients( speciesData, nRef, nRefPrime, second ) )
				{
					dFdW = 0.0;
					dFdWPrime = 0.0;
					return;
				}
			}
			double denom = 0.0, yH = 0.0;
			for ( std::size_t s = 0; s < n; ++s )
			{
				double const z = speciesData[ s ].charge;
				double const m = speciesData[ s ].mass;
				t[ s ] = x.t[ s ];
				tPrime[ s ] = x.tPrime[ s ];
				e[ s ] = std::exp( state.exponent[ s ] );
				beta[ s ] = wPrime/t[ s ] - w*tPrime[ s ]/( t[ s ]*t[ s ] );
				b[ s ] = state.exponentPrime[ s ] + z*state.potentialPrime/t[ s ];
				double const ns = nRef[ s ]*e[ s ];
				denom += z*z*ns/t[ s ];
				yH += z*ns*m*w/t[ s ];
			}
			yH /= denom;

			double dNdH = 0.0, dDdH = 0.0, dNdHPrime = 0.0;
			for ( std::size_t s = 0; s < n; ++s )
			{
				double const z = speciesData[ s ].charge;
				double const m = speciesData[ s ].mass;
				alpha[ s ] = m*w/t[ s ] - z*yH/t[ s ];
				double const bH = m*beta[ s ] + z*tPrime[ s ]*yH/( t[ s ]*t[ s ] );
				dNdH += z*( nRef[ s ]*bH + ( nRefPrime[ s ] + nRef[ s ]*b[ s ] )*alpha[ s ] )*e[ s ];
				dDdH += z*z*nRef[ s ]*e[ s ]*alpha[ s ]/t[ s ];
				dNdHPrime += z*nRef[ s ]*e[ s ]*m*w/t[ s ];
			}
			yPrimeH = ( dNdH - state.potentialPrime*dDdH )/denom;
			yPrimeHPrime = dNdHPrime/denom;
			for ( std::size_t s = 0; s < n; ++s )
			{
				double const z = speciesData[ s ].charge;
				double const m = speciesData[ s ].mass;
				lH[ s ] = m*beta[ s ] + z*tPrime[ s ]*yH/( t[ s ]*t[ s ] ) - z*yPrimeH/t[ s ];
				lHPrime[ s ] = m*w/t[ s ] - z*yPrimeHPrime/t[ s ];
			}
		}

		double pH = 0.0, pHPrime = 0.0;
		for ( std::size_t s = 0; s < n; ++s )
		{
			double const nRef = x.n[ s ];
			double const nRefPrime = x.nPrime[ s ];
			double const t = x.t[ s ];
			double const tPrime = x.tPrime[ s ];
			double const e = std::exp( state.exponent[ s ] );
			double const l = state.exponentPrime[ s ];

			pH += e*( alpha[ s ]*( ( nRefPrime + nRef*l )*t + nRef*tPrime ) + nRef*t*lH[ s ] );
			pHPrime += e*nRef*t*lHPrime[ s ];
		}

		if ( closureSpecies.bracket )
		{
			/*
			 * LESS w TIMES THE BRACKET'S, removeBracket()'s
			 *
			 *     b = n' T + n T' + Z n Y' - m n R^2 omega omega',
			 *     Y' = y' + ( m_p/Z_p )( W_omega' ( R^2/2 - h ) - W_omega h' ),
			 *
			 * W_omega = omega^2, with dn/dh = alpha n, dn/dh' = 0 and n' =
			 * ( n_s0' + n_s0 A_s' ) e^A_s as above. The table's part reads no h.
			 */
			std::size_t const s = closureSpecies.species;
			double const m = speciesData[ s ].mass;
			double const z = speciesData[ s ].charge;
			double const pin = speciesData[ closureSpecies.pinned ].mass/speciesData[ closureSpecies.pinned ].charge;
			double h = 0.0, hPrime = 0.0, hDoublePrime = 0.0;
			halfDelta( radius, psi, h, hPrime, hDoublePrime );
			double const e = std::exp( state.exponent[ s ] );
			double const ns = x.n[ s ]*e;
			double const nsPrime = ( x.nPrime[ s ] + x.n[ s ]*state.exponentPrime[ s ] )*e;
			double const yPrime = state.potentialPrime + pin*( wPrime*( 0.5*radius*radius - h ) - w*hPrime );
			double const over = x.tPrime[ s ] + z*yPrime - 0.5*m*radius*radius*wPrime;
			double const bH = ( nsPrime*alpha[ s ] + ns*lH[ s ] )*x.t[ s ] + ns*alpha[ s ]*over
			                  + z*ns*( yPrimeH - pin*wPrime );
			double const bHPrime = ns*lHPrime[ s ]*x.t[ s ] + z*ns*( yPrimeHPrime - pin*w );
			pH -= closureSpecies.fraction*bH;
			pHPrime -= closureSpecies.fraction*bHPrime;
		}

		dFdW = -permeability*radius*radius*pH;
		dFdWPrime = -permeability*radius*radius*pHPrime;
	}

	RotatingSource::State RotatingSource::stateAt( double radius, double psi ) const
	{
		return stateFrom( sampleAt( psi ), radius, psi );
	}

	RotatingSource::State RotatingSource::stateFrom( Samples<double> const & x, double radius, double psi ) const
	{
		State const state = closureAt( x, radius, psi );
		requireBoltzmannFinite( state, radius, psi );
		return state;
	}

	RotatingSource::State RotatingSource::closureAt( Samples<double> const & x, double radius, double psi ) const
	{
		return closureChoice == Closure::ClosedForm ? closedFormState( x, radius, psi )
		                                            : rootFindState( x, radius, psi );
	}

	void RotatingSource::requireBoltzmannFinite( State const & state, double radius, double psi ) const
	{
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
			if ( !( state.exponent[ s ] <= maxBoltzmannExponent ) )
				throw std::invalid_argument(
					"meq::RotatingSource: species " + std::to_string( s ) + "'s Boltzmann exponent is "
					+ std::to_string( state.exponent[ s ] ) + " at R = " + std::to_string( radius ) + ", psi = "
					+ std::to_string( psi ) + ", beyond meq::maxBoltzmannExponent: the Mach number m omega^2 R^2/2T "
					"grows without bound where omega^2/T does, at a label where a table's T vanishes faster "
					"than omega^2, and a point outside its surface's midplane crossing, R > R_0, is pushed out by "
					"it, so no density holds it. Let omega vanish at least half as fast as T, or keep the plasma "
					"inside its midplane crossings near the labels" );
	}

	void RotatingSource::setSpeciesClosure( SpeciesClosure closureIn )
	{
		if ( closureIn.species >= speciesData.size() || closureIn.pinned >= speciesData.size() )
			throw std::invalid_argument( "meq::RotatingSource::setSpeciesClosure: no such species" );
		if ( !closureIn.bracket )
			throw std::invalid_argument( "meq::RotatingSource::setSpeciesClosure: no table" );
		if ( !std::isfinite( closureIn.fraction ) )
			throw std::invalid_argument( "meq::RotatingSource::setSpeciesClosure: the fraction must be finite" );
		closureSpecies = std::move( closureIn );
	}

	SpeciesClosure const & RotatingSource::speciesClosure() const
	{
		return closureSpecies;
	}

	template <typename T, typename H>
	void RotatingSource::removeBracket( StateOf<T> const & state, Samples<T> const & x, double radius,
		H const & h, H const & hPrime, H const & hDoublePrime, T & pPrime, T & pDoublePrime ) const
	{
		if ( !closureSpecies.bracket )
			return;
		/*
		 * b = ( n T )' + Z n Y' - m n R^2 omega omega' (SpeciesClosure), with
		 * Y = e phi_0 + ( m_p/Z_p ) omega^2 R_*^2/2 and R_*^2/2 = R^2/2 - h, so
		 * that Y' and Y'' read h' and h'' alone of the gauge; and b' beside it.
		 */
		using std::exp;
		std::size_t const s = closureSpecies.species;
		double const m = speciesData[ s ].mass;
		double const z = speciesData[ s ].charge;
		double const pin = speciesData[ closureSpecies.pinned ].mass/speciesData[ closureSpecies.pinned ].charge;
		double const w = closureSpecies.fraction;
		double const square = radius*radius;

		T const e = exp( state.exponent[ s ] );
		T const l = state.exponentPrime[ s ];
		T const n = x.n[ s ]*e;
		T const nPrime = ( x.nPrime[ s ] + x.n[ s ]*l )*e;
		T const nDoublePrime = ( x.nDoublePrime[ s ] + 2.0*x.nPrime[ s ]*l
			+ x.n[ s ]*( l*l + state.exponentDoublePrime[ s ] ) )*e;

		// omega^2 and its derivatives; omega omega' is half the first.
		T const turn = x.w0*x.w0;
		T const turnPrime = 2.0*x.w0*x.wPrime0;
		T const turnDoublePrime = 2.0*( x.wPrime0*x.wPrime0 + x.w0*x.wDoublePrime0 );
		T const half = 0.5*square - h;
		T const yPrime = state.potentialPrime + pin*( turnPrime*half - turn*hPrime );
		T const yDoublePrime = state.potentialDoublePrime
			+ pin*( turnDoublePrime*half - 2.0*turnPrime*hPrime - turn*hDoublePrime );

		pPrime -= w*( nPrime*x.t[ s ] + n*x.tPrime[ s ] + z*n*yPrime - 0.5*m*square*n*turnPrime );
		pDoublePrime -= w*( nDoublePrime*x.t[ s ] + 2.0*nPrime*x.tPrime[ s ] + n*x.tDoublePrime[ s ]
			+ z*( nPrime*yPrime + n*yDoublePrime )
			- 0.5*m*square*( nPrime*turnPrime + n*turnDoublePrime ) );
	}

	double RotatingSource::bracketSlope( State const & state, Samples<double> const & x, double radius,
		double psi ) const
	{
		/*
		 * AT FIXED psi, with n_R = n g/T, g = m omega^2 R - Z y_R, and
		 * ( n T )'_R = ( n g )' = n' g + n( m ( omega^2 )' R - Z y_R' ): the y_R'
		 * goes against ( Z n Y' )_R's, R_* having no R, and m ( omega^2 )' R n
		 * against the rotation term's own R, which leaves
		 *
		 *     b_R = n' g + n_R ( Z Y' - m R^2 omega omega' ).
		 *
		 * y_R = R omega^2 ( Sum_s Z_s m_s n_s/T_s )/( Sum_s Z_s^2 n_s/T_s ), a
		 * ratio of densities, read on the leading coefficients where every
		 * density is zero at once. There n is zero and n' may not be; where
		 * they are not a plasma either, n' is zero too and so is b_R.
		 */
		if ( !omegaProfile )
			return 0.0;
		Samples<double> ratio = x;
		if ( !rootFindSamples( speciesData, ratio, psi ) )
			return 0.0;
		double drive = 0.0, screen = 0.0;
		for ( std::size_t i = 0; i < speciesData.size(); ++i )
		{
			double const over = ratio.n[ i ]*std::exp( state.exponent[ i ] )/x.t[ i ];
			drive += speciesData[ i ].charge*speciesData[ i ].mass*over;
			screen += speciesData[ i ].charge*speciesData[ i ].charge*over;
		}
		std::size_t const s = closureSpecies.species;
		double const m = speciesData[ s ].mass;
		double const z = speciesData[ s ].charge;
		double const pin = speciesData[ closureSpecies.pinned ].mass/speciesData[ closureSpecies.pinned ].charge;
		double const turn = x.w0*x.w0;
		double const turnPrime = 2.0*x.w0*x.wPrime0;
		double const g = radius*turn*( m - z*drive/screen );
		double h = 0.0, hPrime = 0.0, hDoublePrime = 0.0;
		halfDelta( radius, psi, h, hPrime, hDoublePrime );
		double const yPrime = state.potentialPrime
			+ pin*( turnPrime*( 0.5*radius*radius - h ) - turn*hPrime );
		double const e = std::exp( state.exponent[ s ] );
		double const n = x.n[ s ]*e;
		double const nPrime = ( x.nPrime[ s ] + x.n[ s ]*state.exponentPrime[ s ] )*e;
		return closureSpecies.fraction*( nPrime*g
			+ n*g/x.t[ s ]*( z*yPrime - 0.5*m*radius*radius*turnPrime ) );
	}

	void RotatingSource::pressureFrom( State const & state, double psi,
		double & p, double & pPrime, double & pDoublePrime ) const
	{
		pressureFromSamples( state, sampleAt( psi ), p, pPrime, pDoublePrime );
	}

	template <typename T>
	void RotatingSource::pressureFromSamples( StateOf<T> const & state, Samples<T> const & x,
		T & p, T & pPrime, T & pDoublePrime ) const
	{
		using std::exp;
		// p = Sum_s n_s0 exp( A_s ) T_s, differentiated twice. Written through
		// n_s0 and its derivatives rather than through ( ln n_s0 )', so that a
		// density passing through zero is not a division.
		p = 0.0;
		pPrime = 0.0;
		pDoublePrime = 0.0;

		for ( std::size_t s = 0; s < speciesData.size(); ++s )
		{
			T const nRef = x.n[ s ];
			T const nRefPrime = x.nPrime[ s ];
			T const nRefDoublePrime = x.nDoublePrime[ s ];

			T const t = x.t[ s ];
			T const tPrime = x.tPrime[ s ];
			T const tDoublePrime = x.tDoublePrime[ s ];

			T const e = exp( state.exponent[ s ] );
			T const l = state.exponentPrime[ s ];
			T const lPrime = state.exponentDoublePrime[ s ];

			T const nS = nRef*e;
			T const nSPrime = ( nRefPrime + nRef*l )*e;
			T const nSDoublePrime = ( nRefDoublePrime + 2.0*nRefPrime*l + nRef*( l*l + lPrime ) )*e;

			p += nS*t;
			pPrime += nSPrime*t + nS*tPrime;
			pDoublePrime += nSDoublePrime*t + 2.0*nSPrime*tPrime + nS*tDoublePrime;
		}
	}

	RotatingSource::ProfileSensitivity RotatingSource::profileDerivatives( double radius,
	                                                                       double psi ) const
	{
		/*
		 * ONE FORWARD-MODE PASS WITH A TANGENT PER PROFILE VALUE AND SLOPE:
		 * species s's temperature at 4s and 4s + 1, its density at 4s + 2 and
		 * 4s + 3, omega at 4 maxSpecies and the one after. The second
		 * derivatives ride along as constants -- F does not read them, and
		 * the closures' second-derivative outputs feed dFdPsi() only.
		 */
		using Dual = Eigen::AutoDiffScalar<Eigen::Matrix<double, dualWidth, 1>>;
		auto seeded = []( double value, int index )
		{
			return Dual( value, dualWidth, index );
		};
		auto constant = []( double value )
		{
			return Dual( value );
		};

		Samples<double> const base = sampleAt( psi );
		Samples<Dual> x;
		std::size_t const n = speciesData.size();
		for ( std::size_t s = 0; s < maxSpecies; ++s )
		{
			int const at = static_cast<int>( 4*s );
			x.t[ s ] = seeded( base.t[ s ], at );
			x.tPrime[ s ] = seeded( base.tPrime[ s ], at + 1 );
			x.tDoublePrime[ s ] = constant( base.tDoublePrime[ s ] );
			x.n[ s ] = seeded( base.n[ s ], at + 2 );
			x.nPrime[ s ] = seeded( base.nPrime[ s ], at + 3 );
			x.nDoublePrime[ s ] = constant( base.nDoublePrime[ s ] );
		}
		int const omegaAt = static_cast<int>( 4*maxSpecies );
		x.w0 = seeded( base.w0, omegaAt );
		x.wPrime0 = seeded( base.wPrime0, omegaAt + 1 );
		x.wDoublePrime0 = constant( base.wDoublePrime0 );

		using std::exp;
		StateOf<Dual> state{};
		if ( closureChoice == Closure::ClosedForm )
		{
			if ( omegaProfile )
				state = closedFormFrom( x, radius, psi );
			else
				for ( std::size_t s = 0; s < 2; ++s )
				{
					state.potential = constant( 0.0 );
					state.potentialPrime = constant( 0.0 );
					state.potentialDoublePrime = constant( 0.0 );
					state.exponent[ s ] = constant( 0.0 );
					state.exponentPrime[ s ] = constant( 0.0 );
					state.exponentDoublePrime[ s ] = constant( 0.0 );
				}
		}
		else
		{
			/*
			 * THE ROOT, IN DOUBLE, AND ITS TANGENT BY (97) HELD: with
			 * G( y; x ) = Sum_s Z_s n_s0 exp( A_s - top ), dG/dy = -D and
			 * D = Sum_s Z_s^2 n_s/T_s the Newton step's own denominator, so
			 * dy/dx = ( dG/dx )/D at the root. `top` is the root find's
			 * shift held constant, which scales G and not its zero.
			 */
			double h = 0.0, hPrime = 0.0, hDoublePrime = 0.0;
			halfDelta( radius, psi, h, hPrime, hDoublePrime );

			/*
			 * EVERY DENSITY ZERO AT ONCE: rootFindState()'s limit, taken on
			 * the dual samples by the same branches on the same values, so
			 * each leading coefficient carries the tangent of the entry it
			 * is -- the density's slope seed at a first-order zero, none at
			 * a second (curvatures are not seeded), the common sign flipped
			 * with it. The limit closure reads no density value, so a value
			 * seed reaches F through the pressure's explicit n_s0 alone.
			 * The pressure below reads x, the profiles' own samples.
			 *
			 * What that is a derivative OF: at a first-order zero F is
			 * smooth in the densities' slopes with their values held at
			 * zero, and this is its derivative there (theDualPassTakesTheLabelLimit).
			 * The closure's own tangent drops out of it, F's first variation
			 * through the potential being -Sum_s Z_s n_s0' e^A_s dy, zero at
			 * the limit's root. In a density's value F has no derivative at
			 * the label -- a moved value moves the root to that value's, a
			 * jump -- nor in any density entry at a higher-order zero, where
			 * F is homogeneous of degree one along each direction but not
			 * linear across them; there this is the partial with the
			 * limit's exponents held.
			 */
			Samples<Dual> closure = x;
			Samples<double> closureBase = base;
			bool const read = rootFindSamples( speciesData, closure, psi );
			if ( read != rootFindSamples( speciesData, closureBase, psi ) )
				throw std::logic_error( "meq::RotatingSource::profileDerivatives: the dual samples took another branch of the label limit than their values" );
			if ( !read )
			{
				// rootFindState()'s State{}, every part a constant.
				state.potential = constant( 0.0 );
				state.potentialPrime = constant( 0.0 );
				state.potentialDoublePrime = constant( 0.0 );
				for ( std::size_t s = 0; s < maxSpecies; ++s )
				{
					state.exponent[ s ] = constant( 0.0 );
					state.exponentPrime[ s ] = constant( 0.0 );
					state.exponentDoublePrime[ s ] = constant( 0.0 );
				}
			}
			else
			{
				std::array<double, maxSpecies> v{};
				double top = 0.0;
				double const y = rootFindPotential( closureBase, h, psi, v, top );

				Dual const w = closure.w0*closure.w0;
				Dual numer = constant( 0.0 );
				double denom = 0.0;
				for ( std::size_t s = 0; s < n; ++s )
				{
					double const z = speciesData[ s ].charge;
					double const m = speciesData[ s ].mass;
					numer += z*closure.n[ s ]*exp( m*w*h/closure.t[ s ] - z*y/closure.t[ s ] - top );
					denom += z*z*v[ s ]/closureBase.t[ s ];
				}
				Dual yDual( y, Eigen::Matrix<double, dualWidth, 1>( numer.derivatives()/denom ) );

				std::array<Dual, maxSpecies> shifted;
				for ( std::size_t s = 0; s < n; ++s )
				{
					double const z = speciesData[ s ].charge;
					double const m = speciesData[ s ].mass;
					shifted[ s ] = closure.n[ s ]*exp( m*w*h/closure.t[ s ] - z*yDual/closure.t[ s ] - top );
				}
				state = rootFindFrom( closure, yDual, shifted, h, hPrime, hDoublePrime );
			}
		}

		Dual p = constant( 0.0 ), pPrime = constant( 0.0 ), pDoublePrime = constant( 0.0 );
		pressureFromSamples( state, x, p, pPrime, pDoublePrime );
		if ( closureSpecies.bracket )
		{
			double h = 0.0, hPrime = 0.0, hDoublePrime = 0.0;
			halfDelta( radius, psi, h, hPrime, hDoublePrime );
			removeBracket( state, x, radius, h, hPrime, hDoublePrime, pPrime, pDoublePrime );
		}
		Eigen::Matrix<double, dualWidth, 1> const dF = permeability*radius*radius*pPrime.derivatives();

		ProfileSensitivity out;
		for ( std::size_t s = 0; s < n; ++s )
		{
			out.temperatureValue[ s ] = dF( static_cast<int>( 4*s ) );
			out.temperatureSlope[ s ] = dF( static_cast<int>( 4*s + 1 ) );
			out.densityValue[ s ] = dF( static_cast<int>( 4*s + 2 ) );
			out.densitySlope[ s ] = dF( static_cast<int>( 4*s + 3 ) );
		}
		out.omegaValue = dF( omegaAt );
		out.omegaSlope = dF( omegaAt + 1 );
		out.ggPrimeValue = 1.0;
		return out;
	}

	void RotatingSource::appendTableDerivativesAt( double radius, double psi, double scale,
	                                               std::vector<SplineProfile const *> const &tables,
	                                               std::vector<TableDerivative> &out ) const
	{
		ProfileSensitivity const d = profileDerivatives( radius, psi );
		TableWeights scratch;
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
		{
			appendTableDerivatives( *speciesData[ s ].temperature, psi, scale*d.temperatureValue[ s ],
			                        scale*d.temperatureSlope[ s ], tables, out, scratch );
			appendTableDerivatives( *speciesData[ s ].density, psi, scale*d.densityValue[ s ],
			                        scale*d.densitySlope[ s ], tables, out, scratch );
		}
		if ( omegaProfile )
			appendTableDerivatives( *omegaProfile, psi, scale*d.omegaValue, scale*d.omegaSlope,
			                        tables, out, scratch );
		appendTableDerivatives( *ggPrimeProfile, psi, scale*d.ggPrimeValue, 0.0, tables, out, scratch );
	}

	bool RotatingSource::tableDerivatives( double radius, double, double psi,
	                                       std::vector<SplineProfile const *> const &tables,
	                                       std::vector<TableDerivative> &out ) const
	{
		out.clear();
		appendTableDerivativesAt( radius, psi, 1.0, tables, out );
		return true;
	}

	double RotatingSource::halfDeltaThird( double radius, double psi ) const
	{
		if ( gaugeChoice == Gauge::FixedRadius )
			return 0.0;
		// halfDelta()'s refusals: the same table, read once more.
		double h = 0.0, hPrime = 0.0, hDoublePrime = 0.0;
		halfDelta( radius, psi, h, hPrime, hDoublePrime );
		// h'' = -( R_0'^2 + R_0 R_0'' ), so h''' = -( 3 R_0' R_0'' + R_0 R_0''' ).
		// Under a meq::ContinuousCurvature h'' reads C, R_0's continuous
		// curvature, as its level, and h''' = -( 2 R_0' R_0'' + R_0' C + R_0 C' ):
		// R_0'^2's derivative still reads the table's own R_0''.
		double const r0 = ( *midplaneTable )( psi );
		double const r0Prime = midplaneTable->prime( psi );
		double const r0DoublePrime = midplaneTable->doublePrime( psi );
		if ( ContinuousCurvature::inForce() )
		{
			double level = 0.0, levelSlope = 0.0;
			curvatureLevel( *midplaneTable, psi, level, levelSlope );
			return -( 2.0*r0Prime*r0DoublePrime + r0Prime*level + r0*levelSlope );
		}
		double const r0Third = midplaneTable->thirdPrime( psi );
		return -( 3.0*r0Prime*r0DoublePrime + r0*r0Third );
	}

	template <typename D>
	D RotatingSource::dFdPsiDual( double radius, double psi, Samples<D> const & x, Samples<double> const & base,
	                              D const & h, D const & hPrime, D const & hDoublePrime, double hValue ) const
	{
		/*
		 * dFdPsi()'S CLOSURE IN THE DUAL TYPE, profileDerivatives()'s pass
		 * with the half-delta a dual too: the closed form as it is; the root
		 * found in double and its tangent by (97) held, dy = ( dG )/D at the
		 * root with G = Sum_s Z_s n_s0 exp( A_s - top ) and D its Newton
		 * denominator, `top` the shift held. The label limit takes the same
		 * branches on the dual samples as on their values. The pressure reads
		 * @a x, the profiles' own samples.
		 */
		using std::exp;
		auto constant = []( double value ) { return D( value ); };
		std::size_t const n = speciesData.size();
		StateOf<D> state{};
		auto zero = [ & ]()
		{
			state.potential = constant( 0.0 );
			state.potentialPrime = constant( 0.0 );
			state.potentialDoublePrime = constant( 0.0 );
			for ( std::size_t s = 0; s < maxSpecies; ++s )
			{
				state.exponent[ s ] = constant( 0.0 );
				state.exponentPrime[ s ] = constant( 0.0 );
				state.exponentDoublePrime[ s ] = constant( 0.0 );
			}
		};
		if ( closureChoice == Closure::ClosedForm )
		{
			if ( omegaProfile )
				state = closedFormWith( x, h, hPrime, hDoublePrime );
			else
				zero();
		}
		else
		{
			Samples<D> closure = x;
			Samples<double> closureBase = base;
			bool const read = rootFindSamples( speciesData, closure, psi );
			if ( read != rootFindSamples( speciesData, closureBase, psi ) )
				throw std::logic_error( "meq::RotatingSource::dFdPsiDual: the dual samples took another branch of the label limit than their values" );
			if ( !read )
				zero();
			else
			{
				std::array<double, maxSpecies> v{};
				double top = 0.0;
				double const y = rootFindPotential( closureBase, hValue, psi, v, top );

				D const w = closure.w0*closure.w0;
				D numer = constant( 0.0 );
				double denom = 0.0;
				for ( std::size_t s = 0; s < n; ++s )
				{
					double const z = speciesData[ s ].charge;
					double const m = speciesData[ s ].mass;
					numer += z*closure.n[ s ]*exp( m*w*h/closure.t[ s ] - z*y/closure.t[ s ] - top );
					denom += z*z*v[ s ]/closureBase.t[ s ];
				}
				D const yDual( y, typename D::DerType( numer.derivatives()/denom ) );

				std::array<D, maxSpecies> shifted;
				for ( std::size_t s = 0; s < n; ++s )
				{
					double const z = speciesData[ s ].charge;
					double const m = speciesData[ s ].mass;
					shifted[ s ] = closure.n[ s ]*exp( m*w*h/closure.t[ s ] - z*yDual/closure.t[ s ] - top );
				}
				state = rootFindFrom( closure, yDual, shifted, h, hPrime, hDoublePrime );
			}
		}

		D p = constant( 0.0 ), pPrime = constant( 0.0 ), pDoublePrime = constant( 0.0 );
		pressureFromSamples( state, x, p, pPrime, pDoublePrime );
		removeBracket( state, x, radius, h, hPrime, hDoublePrime, pPrime, pDoublePrime );
		return permeability*radius*radius*pDoublePrime;
	}

	bool RotatingSource::d2FdPsi2( double radius, double z, double psi, double &out ) const
	{
		/*
		 * ONE DIRECTION, psi ITSELF: every input of dFdPsi()'s closure seeded
		 * with its own psi-derivative -- a profile's value with its slope, its
		 * slope with its curvature, its curvature with its thirdPrime(), and
		 * h, h', h'' with h', h'', h''' -- so the dual's tangent is
		 * d( mu0 R^2 p'' )/dpsi by the chain rule through the same code.
		 *
		 * UNDER A meq::ContinuousCurvature the curvature level is the
		 * profile's continuous curvature, seeded with that curvature's own
		 * slope (curvatureLevel()), while a SLOPE is still seeded with the
		 * profile's own curvature, its exact derivative -- and h' with the
		 * table's own h'' -- so the tangent is the exact derivative of the
		 * dF/dpsi read under the scope.
		 */
		using D = Eigen::AutoDiffScalar<Eigen::Matrix<double, 1, 1>>;
		auto seeded = []( double value, double slope )
		{
			return D( value, Eigen::Matrix<double, 1, 1>( slope ) );
		};
		bool const continuous = ContinuousCurvature::inForce();
		// The slope's own derivative @a curvature, and the curvature level's.
		auto tangents = [ & ]( Profile const &profile, double &curvature, double &levelSlope )
		{
			if ( !continuous )
			{
				levelSlope = profile.thirdPrime( psi );
				return;
			}
			double level = 0.0;
			curvatureLevel( profile, psi, level, levelSlope );
			curvature = profile.doublePrime( psi );
		};
		Samples<double> const base = sampleAt( psi );
		Samples<D> x;
		for ( std::size_t s = 0; s < maxSpecies; ++s )
		{
			bool const live = s < speciesData.size();
			double tCurvature = base.tDoublePrime[ s ], nCurvature = base.nDoublePrime[ s ];
			double tThird = 0.0, nThird = 0.0;
			if ( live )
			{
				tangents( *speciesData[ s ].temperature, tCurvature, tThird );
				tangents( *speciesData[ s ].density, nCurvature, nThird );
			}
			x.t[ s ] = seeded( base.t[ s ], base.tPrime[ s ] );
			x.tPrime[ s ] = seeded( base.tPrime[ s ], tCurvature );
			x.tDoublePrime[ s ] = seeded( base.tDoublePrime[ s ], tThird );
			x.n[ s ] = seeded( base.n[ s ], base.nPrime[ s ] );
			x.nPrime[ s ] = seeded( base.nPrime[ s ], nCurvature );
			x.nDoublePrime[ s ] = seeded( base.nDoublePrime[ s ], nThird );
		}
		double wCurvature = base.wDoublePrime0, wThird = 0.0;
		if ( omegaProfile )
			tangents( *omegaProfile, wCurvature, wThird );
		x.w0 = seeded( base.w0, base.wPrime0 );
		x.wPrime0 = seeded( base.wPrime0, wCurvature );
		x.wDoublePrime0 = seeded( base.wDoublePrime0, wThird );
		double h = 0.0, hPrime = 0.0, hDoublePrime = 0.0;
		halfDelta( radius, psi, h, hPrime, hDoublePrime );
		double const hThird = halfDeltaThird( radius, psi );
		// h' = -R_0 R_0', whose derivative reads the table's own R_0''.
		double hCurvature = hDoublePrime;
		if ( continuous && gaugeChoice != Gauge::FixedRadius )
		{
			double const r0Prime = midplaneTable->prime( psi );
			hCurvature = -( r0Prime*r0Prime + ( *midplaneTable )( psi )*midplaneTable->doublePrime( psi ) );
		}
		D const reaction = dFdPsiDual( radius, psi, x, base, seeded( h, hPrime ), seeded( hPrime, hCurvature ),
		                               seeded( hDoublePrime, hThird ), h );
		out = reaction.derivatives()( 0 ) + ggPrimeProfile->doublePrime( psi );
		if ( closureSpecies.bracket )
			out += permeability*radius*radius*closureSpecies.fraction*closureSpecies.bracket->at( psi, z ).curvature;
		return true;
	}

	std::array<double, RotatingSource::sensitivityOfDFdPsiWidth> RotatingSource::profileDerivativesOfDFdPsi(
		double radius, double psi ) const
	{
		/*
		 * A TANGENT PER PROFILE VALUE, SLOPE AND CURVATURE: species s's
		 * temperature at 6s to 6s + 2, its density at 6s + 3 to 6s + 5, omega
		 * at 6 maxSpecies and the two after. The half-delta is held: a
		 * crossing is no table here.
		 */
		constexpr int width = static_cast<int>( sensitivityOfDFdPsiWidth );
		using D = Eigen::AutoDiffScalar<Eigen::Matrix<double, width, 1>>;
		auto seeded = []( double value, int index ) { return D( value, width, index ); };
		Samples<double> const base = sampleAt( psi );
		Samples<D> x;
		for ( std::size_t s = 0; s < maxSpecies; ++s )
		{
			int const at = static_cast<int>( 6*s );
			x.t[ s ] = seeded( base.t[ s ], at );
			x.tPrime[ s ] = seeded( base.tPrime[ s ], at + 1 );
			x.tDoublePrime[ s ] = seeded( base.tDoublePrime[ s ], at + 2 );
			x.n[ s ] = seeded( base.n[ s ], at + 3 );
			x.nPrime[ s ] = seeded( base.nPrime[ s ], at + 4 );
			x.nDoublePrime[ s ] = seeded( base.nDoublePrime[ s ], at + 5 );
		}
		int const omegaAt = static_cast<int>( 6*maxSpecies );
		x.w0 = seeded( base.w0, omegaAt );
		x.wPrime0 = seeded( base.wPrime0, omegaAt + 1 );
		x.wDoublePrime0 = seeded( base.wDoublePrime0, omegaAt + 2 );
		double h = 0.0, hPrime = 0.0, hDoublePrime = 0.0;
		halfDelta( radius, psi, h, hPrime, hDoublePrime );
		Eigen::Matrix<double, width, 1> const d =
			dFdPsiDual( radius, psi, x, base, D( h ), D( hPrime ), D( hDoublePrime ), h ).derivatives();
		std::array<double, sensitivityOfDFdPsiWidth> out{};
		for ( int i = 0; i < width; ++i )
			out[ static_cast<std::size_t>( i ) ] = d( i );
		return out;
	}

	void RotatingSource::appendTableDerivativesOfDFdPsiAt( double radius, double psi, double scale,
	                                                       std::vector<SplineProfile const *> const &tables,
	                                                       std::vector<TableDerivative> &out ) const
	{
		std::array<double, sensitivityOfDFdPsiWidth> d = profileDerivativesOfDFdPsi( radius, psi );
		for ( double &v : d )
			v *= scale;
		int const omegaAt = static_cast<int>( 6*maxSpecies );
		TableWeights scratch;
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
		{
			int const at = static_cast<int>( 6*s );
			appendTableDerivatives( *speciesData[ s ].temperature, psi, d[ static_cast<std::size_t>( at ) ], d[ static_cast<std::size_t>( at + 1 ) ], d[ static_cast<std::size_t>( at + 2 ) ], tables, out,
			                        scratch );
			appendTableDerivatives( *speciesData[ s ].density, psi, d[ static_cast<std::size_t>( at + 3 ) ], d[ static_cast<std::size_t>( at + 4 ) ], d[ static_cast<std::size_t>( at + 5 ) ], tables, out,
			                        scratch );
		}
		if ( omegaProfile )
			appendTableDerivatives( *omegaProfile, psi, d[ static_cast<std::size_t>( omegaAt ) ], d[ static_cast<std::size_t>( omegaAt + 1 ) ], d[ static_cast<std::size_t>( omegaAt + 2 ) ], tables, out,
			                        scratch );
		// dFdPsi() reads g g' through its slope.
		appendTableDerivatives( *ggPrimeProfile, psi, 0.0, scale, tables, out, scratch );
	}

	bool RotatingSource::tableDerivativesOfDFdPsi( double radius, double, double psi,
	                                               std::vector<SplineProfile const *> const &tables,
	                                               std::vector<TableDerivative> &out ) const
	{
		out.clear();
		appendTableDerivativesOfDFdPsiAt( radius, psi, 1.0, tables, out );
		return true;
	}

	template <typename D>
	D RotatingSource::crossingPass( double radius, double psi ) const
	{
		Samples<double> const base = sampleAt( psi );
		Samples<D> x;
		for ( std::size_t s = 0; s < maxSpecies; ++s )
		{
			x.t[ s ] = D( base.t[ s ] );
			x.tPrime[ s ] = D( base.tPrime[ s ] );
			x.tDoublePrime[ s ] = D( base.tDoublePrime[ s ] );
			x.n[ s ] = D( base.n[ s ] );
			x.nPrime[ s ] = D( base.nPrime[ s ] );
			x.nDoublePrime[ s ] = D( base.nDoublePrime[ s ] );
		}
		x.w0 = D( base.w0 );
		x.wPrime0 = D( base.wPrime0 );
		x.wDoublePrime0 = D( base.wDoublePrime0 );
		double h = 0.0, hPrime = 0.0, hDoublePrime = 0.0;
		halfDelta( radius, psi, h, hPrime, hDoublePrime );
		return dFdPsiDual( radius, psi, x, base, D( h, 3, 0 ), D( hPrime, 3, 1 ), D( hDoublePrime, 3, 2 ), h );
	}

	void RotatingSource::crossingDerivativesOfDFdPsi( double radius, double psi, double &dW, double &dWPrime,
	                                                  double &dWDoublePrime ) const
	{
		if ( gaugeChoice != Gauge::Midplane )
			throw std::logic_error( "meq::RotatingSource::crossingDerivativesOfDFdPsi: this source is in Gauge::FixedRadius, whose F reads no crossing" );

		// Three tangents, h, h' and h'', the profiles held; W enters as -h,
		// W' as -h' and W'' as -h''.
		using D = Eigen::AutoDiffScalar<Eigen::Matrix<double, 3, 1>>;
		Eigen::Matrix<double, 3, 1> const d = crossingPass<D>( radius, psi ).derivatives();
		dW = -d( 0 );
		dWPrime = -d( 1 );
		dWDoublePrime = -d( 2 );
	}

	void RotatingSource::profileTables( std::vector<SplineProfile const *> &out ) const
	{
		for ( Species const &species : speciesData )
		{
			species.temperature->tables( out );
			species.density->tables( out );
		}
		if ( omegaProfile )
			omegaProfile->tables( out );
		ggPrimeProfile->tables( out );
	}

	double RotatingSource::densityExponent( std::size_t index, double radius, double psi ) const
	{
		if ( index >= speciesData.size() )
			throw std::out_of_range( "meq::RotatingSource::densityExponent: no such species" );

		return closureAt( sampleAt( psi ), radius, psi ).exponent[ index ];
	}

	double RotatingSource::potential( double radius, double psi ) const
	{
		return closureAt( sampleAt( psi ), radius, psi ).potential;
	}

	double RotatingSource::dPotentialDPsi( double radius, double psi ) const
	{
		return closureAt( sampleAt( psi ), radius, psi ).potentialPrime;
	}

	double RotatingSource::density( std::size_t index, double radius, double psi ) const
	{
		if ( index >= speciesData.size() )
			throw std::out_of_range( "meq::RotatingSource::density: no such species" );

		// A diagnostic: where e^A passes a double's range the density reads
		// infinite rather than refusing, as F refuses (requireBoltzmannFinite()).
		return ( *speciesData[ index ].density )( psi )*std::exp( closureAt( sampleAt( psi ), radius, psi )
		                                                              .exponent[ index ] );
	}

	void RotatingSource::densityDerivatives( std::size_t index, double radius, double psi,
	                                         double &value, double &dRadius, double &dPsi ) const
	{
		if ( index >= speciesData.size() )
			throw std::out_of_range( "meq::RotatingSource::densityDerivatives: no such species" );

		State const state = stateAt( radius, psi );
		Species const &species = speciesData[ index ];
		double const nRef = ( *species.density )( psi );
		double const e = std::exp( state.exponent[ index ] );
		value = nRef*e;
		dPsi = ( species.density->prime( psi ) + nRef*state.exponentPrime[ index ] )*e;

		/*
		 * d/dR AT FIXED psi. The centrifugal half of A_s is m_s omega^2 h/T_s
		 * with dh/dR = R in every gauge, and the potential's half is
		 * -Z_s y/T_s, so dA_s/dR = ( m_s omega^2 R - Z_s y_R )/T_s with y_R
		 * from (97) held along R:
		 *
		 *     Sum_s Z_s n_s ( m_s omega^2 R - Z_s y_R )/T_s = 0,
		 *
		 * the same denominator Sum_s Z_s^2 n_s/T_s the root find's Newton
		 * step uses. At two species it is the closed form's omega^2 R num/d.
		 * The n_s enter only as ratios, so they are taken with the largest
		 * exponent factored out, which a high Mach number cannot overflow.
		 */
		double const w0 = omegaProfile ? ( *omegaProfile )( psi ) : 0.0;
		double const w = w0*w0;
		double top = -std::numeric_limits<double>::infinity();
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
			top = std::max( top, state.exponent[ s ] );
		double numer = 0.0, denom = 0.0;
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
		{
			Species const &other = speciesData[ s ];
			double const t = ( *other.temperature )( psi );
			double const v = ( *other.density )( psi )*std::exp( state.exponent[ s ] - top );
			numer += other.charge*v*other.mass*w*radius/t;
			denom += other.charge*other.charge*v/t;
		}
		double const yR = denom > 0.0 ? numer/denom : 0.0;
		double const t = ( *species.temperature )( psi );
		dRadius = value*( species.mass*w*radius - species.charge*yR )/t;
	}

	double RotatingSource::pressure( double radius, double psi ) const
	{
		double p = 0.0, pPrime = 0.0, pDoublePrime = 0.0;
		pressureFrom( stateAt( radius, psi ), psi, p, pPrime, pDoublePrime );

		return p;
	}

	double RotatingSource::dPressureDPsi( double radius, double psi ) const
	{
		double p = 0.0, pPrime = 0.0, pDoublePrime = 0.0;
		pressureFrom( stateAt( radius, psi ), psi, p, pPrime, pDoublePrime );

		return pPrime;
	}

	void RotatingSource::evaluate( double radius, double z, double psi, PointEvaluation &out, bool slopes ) const
	{
		/*
		 * f(), dFdPsi() and fSlopes() from one Samples, one closure and one
		 * pressure; those three delegate here, so each is this to the bit.
		 *
		 * THE SLOPES: dp/dR = R omega^2 rho at fixed psi, so
		 * dp'/dR = R ( W' rho + W rho' ), W = omega^2, rho' = Sum_s m_s n_s'
		 * with n_s' = ( n_s0' + n_s0 A_s' ) e^A_s at fixed R -- pressureFrom()'s
		 * own n_s'. Beside every density zero at once the state is the
		 * leading coefficients', on which (97) holds as it does here, so the
		 * same identity reads it.
		 */
		Samples<double> const x = sampleAt( psi );
		State const state = stateFrom( x, radius, psi );
		double p = 0.0, pPrime = 0.0, pDoublePrime = 0.0;
		pressureFromSamples( state, x, p, pPrime, pDoublePrime );
		// p' before a closure, whose own slope in R is taken apart below.
		double const pPrimeOwn = pPrime;
		ClosureTable::Point table;
		if ( closureSpecies.bracket )
		{
			double h = 0.0, hPrime = 0.0, hDoublePrime = 0.0;
			halfDelta( radius, psi, h, hPrime, hDoublePrime );
			removeBracket( state, x, radius, h, hPrime, hDoublePrime, pPrime, pDoublePrime );
			table = closureSpecies.bracket->at( psi, z );
			pPrime += closureSpecies.fraction*table.value;
			pDoublePrime += closureSpecies.fraction*table.slope;
		}
		double gg = 0.0, ggSlope = 0.0, ggCurvature = 0.0;
		ggPrimeProfile->valueAndDerivatives( psi, gg, ggSlope, ggCurvature );
		out.f = permeability*radius*radius*pPrime + gg;
		out.dFdPsi = permeability*radius*radius*pDoublePrime + ggSlope;
		out.dFdR = 0.0;
		out.dFdZ = 0.0;
		if ( !slopes )
			return;
		double rho = 0.0, rhoPrime = 0.0;
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
		{
			double const nRef = x.n[ s ];
			double const nRefPrime = x.nPrime[ s ];
			double const e = std::exp( state.exponent[ s ] );
			rho += speciesData[ s ].mass*nRef*e;
			rhoPrime += speciesData[ s ].mass*( nRefPrime + nRef*state.exponentPrime[ s ] )*e;
		}
		double const w0 = x.w0;
		double const wPrime0 = x.wPrime0;
		double const w = w0*w0;
		double const wPrime = 2.0*w0*wPrime0;
		double const pPrimeR = radius*( wPrime*rho + w*rhoPrime );
		out.dFdR = permeability*( 2.0*radius*pPrimeOwn + radius*radius*pPrimeR );
		if ( closureSpecies.bracket )
		{
			out.dFdR += permeability*( 2.0*radius*( pPrime - pPrimeOwn )
				- radius*radius*bracketSlope( state, x, radius, psi ) );
			out.dFdZ = permeability*radius*radius*closureSpecies.fraction*table.axialSlope;
		}
	}

	double RotatingSource::f( double radius, double z, double psi ) const
	{
		PointEvaluation out;
		evaluate( radius, z, psi, out, false );
		return out.f;
	}

	double RotatingSource::dFdPsi( double radius, double z, double psi ) const
	{
		PointEvaluation out;
		evaluate( radius, z, psi, out, false );
		return out.dFdPsi;
	}

	void RotatingSource::fSlopes( double radius, double z, double psi, double &dFdR, double &dFdZ ) const
	{
		PointEvaluation out;
		evaluate( radius, z, psi, out, true );
		dFdR = out.dFdR;
		dFdZ = out.dFdZ;
	}

	void RotatingSource::tableReach( double psiLow, double psiHigh, TableReach &out ) const
	{
		for ( Species const &species : speciesData )
		{
			species.temperature->tableReach( psiLow, psiHigh, out );
			species.density->tableReach( psiLow, psiHigh, out );
		}
		if ( omegaProfile )
			omegaProfile->tableReach( psiLow, psiHigh, out );
		ggPrimeProfile->tableReach( psiLow, psiHigh, out );
	}

	std::vector<Species> const & RotatingSource::species() const
	{
		return speciesData;
	}

	RotatingSource::Closure RotatingSource::closure() const
	{
		return closureChoice;
	}

	Profile const * RotatingSource::omega() const
	{
		return omegaProfile.get();
	}

	Profile const & RotatingSource::ggPrime() const
	{
		return *ggPrimeProfile;
	}

	RotatingSource::Gauge RotatingSource::gauge() const
	{
		return gaugeChoice;
	}

	double RotatingSource::referenceRadius() const
	{
		return refRadius;
	}

	double RotatingSource::mu0() const
	{
		return permeability;
	}

	NormalisedRotatingSource::NormalisedRotatingSource( std::vector<Species> species,
		std::shared_ptr<Profile const> omega,
		std::shared_ptr<Profile const> ggPrime,
		double referenceRadius,
		double psiAxis,
		double mu0,
		RotatingSource::Closure closure,
		RotatingSource::Gauge gauge )
		: inner( std::move( species ), std::move( omega ), std::move( ggPrime ), referenceRadius, mu0,
		         closure, gauge ),
		  psiAxisValue( 1.0 )
	{
		// Validation lives in setNormalisation, in one place, exactly as
		// meq::NormalisedMHDSource does it.
		setNormalisation( psiAxis );
	}

	void NormalisedRotatingSource::setNormalisation( double psiAxis,
	                                                 double psiBoundary )
	{
		// The SPAN is what must not vanish, not psi_ax; see
		// meq::NormalisedSource for why that generalisation is FB-3's.
		if ( !std::isfinite( psiAxis ) || !std::isfinite( psiBoundary )
		     || psiAxis == psiBoundary )
			throw std::invalid_argument( "meq::NormalisedRotatingSource::setNormalisation: psi_ax and psi_bnd must be finite and must differ" );

		psiAxisValue = psiAxis;
		psiBoundaryValue = psiBoundary;
		if ( fluxLabels )
		{
			fluxLabels->axis = psiAxis;
			fluxLabels->boundary = psiBoundary;
		}
	}

	void NormalisedRotatingSource::setProfilesInFlux( std::shared_ptr<FluxLabels> labels )
	{
		if ( !labels )
			throw std::invalid_argument( "meq::NormalisedRotatingSource::setProfilesInFlux: no labels" );
		if ( inner.speciesClosure().bracket )
			throw std::logic_error( "meq::NormalisedRotatingSource::setProfilesInFlux: this source reads a closure's table, "
			                        "which is in Psi and would put the labels in F" );
		fluxLabels = std::move( labels );
		fluxLabels->axis = psiAxisValue;
		fluxLabels->boundary = psiBoundaryValue;
	}

	double NormalisedRotatingSource::boundaryNormalisation() const
	{
		return psiBoundaryValue;
	}

	double NormalisedRotatingSource::normalisation() const
	{
		return psiAxisValue;
	}

	double NormalisedRotatingSource::f( double radius, double z, double psi ) const
	{
		// OUTSIDE THE PLASMA THERE IS NO SOURCE, exactly as for
		// meq::NormalisedMHDSource, and the flag reaching here is the whole of
		// what setPlasmaSupport() means. Off unless it was asked for, and then
		// this is one comparison.
		//
		// AND IT MATTERS MORE HERE THAN A MISSING ZERO USUALLY WOULD, because
		// the profiles CONTINUE: meq::SplineProfile carries its endpoint value
		// and slope on outside the knot range and then flattens, so an ungated
		// source does not tail off out here -- it sits near its plasma-edge
		// value all the way to the wall, which is a current density filling the
		// vacuum region.
		if ( !insidePlasma( radius, z, psi ) )
			return 0.0;
		return NormalisedRotatingSource::fInsidePlasma( radius, z, psi );
	}

	bool NormalisedRotatingSource::admitsCutEdge() const
	{
		return true;
	}

	double NormalisedRotatingSource::fInsidePlasma( double radius, double z, double psi ) const
	{
		// One factor of 1/psi_ax, because the profiles are functions of Psi and
		// F is a psi-derivative of what they build.
		//
		// AND currentScale() MULTIPLIES IT, exactly as it multiplies
		// meq::NormalisedMHDSource::f(). Leaving it off is not a missing
		// convenience: `[source] Type = "rotating"` accepts `PlasmaCurrent`
		// (Config.cpp's rotating key list) and src/meq/Run.cpp calls
		// setPlasmaCurrent() with no source-type guard, so an unscaled f() gives
		// a current border whose constraint cannot respond to the unknown it is
		// solving for -- while assembleCurrentColumn() and cornerEntry( I, I )
		// both compute their entries as scaledF/lambda and so report a
		// sensitivity that does not exist. The Newton is then driven by a
		// Jacobian describing a different problem from the residual.
		double const span = psiAxisValue - psiBoundaryValue;
		return currentScale()
		       *inner.f( radius, z, ( psi - psiBoundaryValue )/span )/span;
	}

	double NormalisedRotatingSource::dFdPsi( double radius, double z, double psi ) const
	{
		// The derivative of a source that is identically zero out here is zero.
		// NOT the one-sided limit from inside: at the edge itself dF/dpsi picks
		// up a surface term F delta( Psi ), which this interface structurally
		// cannot carry -- and which vanishes exactly when the profiles vanish at
		// the edge, the condition setPlasmaSupport() documents as its
		// precondition. Word for word meq::NormalisedMHDSource's position, and
		// for the same reason.
		if ( !insidePlasma( radius, z, psi ) )
			return 0.0;
		return NormalisedRotatingSource::dFdPsiInsidePlasma( radius, z, psi );
	}

	void NormalisedRotatingSource::fInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR,
	                                                    double &dFdZ ) const
	{
		double const span = psiAxisValue - psiBoundaryValue;
		inner.fSlopes( radius, z, ( psi - psiBoundaryValue )/span, dFdR, dFdZ );
		dFdR *= currentScale()/span;
		dFdZ *= currentScale()/span;
	}

	double NormalisedRotatingSource::dFdPsiInsidePlasma( double radius, double z, double psi ) const
	{
		// TWO factors, not one: the chain rule supplies a second whenever another
		// psi-derivative is taken. meq::NormalisedMHDSource carries the same
		// asymmetry, and RotatingSourceTests checks it against a difference.
		// The scale multiplies F, so it multiplies every psi-derivative of F.
		double const span = psiAxisValue - psiBoundaryValue;
		return currentScale()
		       *inner.dFdPsi( radius, z, ( psi - psiBoundaryValue )/span )/( span*span );
	}

	bool NormalisedRotatingSource::normalisationDerivatives( double radius, double z,
	                                                         double psi,
	                                                         double &dFdAxis,
	                                                         double &dFdBoundary ) const
	{
		// Outside the plasma F is identically zero however the normalisation
		// moves, so both derivatives are too -- and this branch is the whole
		// reason an analytic column beats a differenced one rather than merely
		// costing less: a difference perturbs the normalisation, which MOVES THE
		// EDGE, and then straddles it. Word for word
		// meq::NormalisedMHDSource's position.
		if ( !insidePlasma( radius, z, psi ) )
		{
			dFdAxis = 0.0;
			dFdBoundary = 0.0;
			return true;
		}
		NormalisedRotatingSource::normalisationDerivativesInsidePlasma( radius, z, psi, dFdAxis, dFdBoundary );
		return true;
	}

	void NormalisedRotatingSource::normalisationDerivativesInsidePlasma( double radius, double z, double psi,
	                                                                     double &dFdAxis,
	                                                                     double &dFdBoundary ) const
	{
		/*
		 * PROFILES IN psi ITSELF, AND THE LABELS ARE NOT IN F. Every profile
		 * is g( Psi ) = f( psi_bnd + span Psi ) or a constant, so inner.f() at
		 * the Psi of this psi is f's own pressure derivative times span, and
		 * the 1/span below cancels it: F is mu0 R^2 dp/dpsi from tables of
		 * psi, which no label enters.
		 */
		if ( fluxLabels )
		{
			dFdAxis = 0.0;
			dFdBoundary = 0.0;
			return;
		}

		/*
		 * THE CLOSURE IS NOT DIFFERENTIATED AGAIN, WHICH IS WHY THIS IS SIX
		 * LINES AND NOT A DERIVATION.
		 *
		 * This class is a pure wrapper: F = S H( Psi )/span with
		 * H( Psi ) := inner.f( R, z, Psi ), and inner.dFdPsi( R, z, Psi ) is
		 * exactly dH/dPsi -- RotatingSource::f() and ::dFdPsi() differ by one
		 * level of pressureFrom()'s output and nothing else. So the
		 * normalisation enters ONLY through the argument Psi and the overall
		 * 1/span, and whatever the species root find cost to differentiate once
		 * has already been paid inside inner.dFdPsi(). The two-species closed
		 * form and the n-species root find are both invisible here.
		 *
		 * That leaves meq::NormalisedMHDSource's algebra verbatim under
		 * g -> H, g' -> H':
		 *
		 *   dPsi/dpsi_ax  = -Psi/span,        dspan/dpsi_ax  = +1
		 *   dPsi/dpsi_bnd = ( Psi - 1 )/span, dspan/dpsi_bnd = -1
		 */
		double const span = psiAxisValue - psiBoundaryValue;
		double const psiN = ( psi - psiBoundaryValue )/span;
		RotatingSource::PointEvaluation inside;
		inner.evaluate( radius, z, psiN, inside, false );
		double const h = inside.f;
		double const hPrime = inside.dFdPsi;

		dFdAxis = -currentScale()*( hPrime*psiN + h )/( span*span );
		dFdBoundary = currentScale()*( hPrime*( psiN - 1.0 ) + h )/( span*span );
	}

	bool NormalisedRotatingSource::d2FdPsi2( double radius, double z, double psi, double &out ) const
	{
		if ( !insidePlasma( radius, z, psi ) )
		{
			out = 0.0;
			return true;
		}
		return NormalisedRotatingSource::d2FdPsi2InsidePlasma( radius, z, psi, out );
	}

	bool NormalisedRotatingSource::d2FdPsi2InsidePlasma( double radius, double z, double psi, double &out ) const
	{
		// dFdPsiInsidePlasma()'s chain rule once more: a third 1/span.
		double const span = psiAxisValue - psiBoundaryValue;
		double inner2 = 0.0;
		inner.d2FdPsi2( radius, z, ( psi - psiBoundaryValue )/span, inner2 );
		out = currentScale()*inner2/( span*span*span );
		return true;
	}

	bool NormalisedRotatingSource::normalisationDerivativesOfDFdPsi( double radius, double z, double psi,
	                                                                 double &dAxis, double &dBoundary ) const
	{
		if ( !insidePlasma( radius, z, psi ) )
		{
			dAxis = 0.0;
			dBoundary = 0.0;
			return true;
		}
		return NormalisedRotatingSource::normalisationDerivativesOfDFdPsiInsidePlasma( radius, z, psi, dAxis,
		                                                                               dBoundary );
	}

	bool NormalisedRotatingSource::normalisationDerivativesOfDFdPsiInsidePlasma( double radius, double z,
	                                                                             double psi, double &dAxis,
	                                                                             double &dBoundary ) const
	{
		// Profiles in psi: F reads no label, nor does its slope.
		if ( fluxLabels )
		{
			dAxis = 0.0;
			dBoundary = 0.0;
			return true;
		}
		/*
		 * dF/dpsi = S H'( Psi )/span^2, and each label moves Psi as
		 * normalisationDerivativesInsidePlasma() has it and the span squared:
		 * H'' through the argument, 2 H' through the span.
		 */
		double const span = psiAxisValue - psiBoundaryValue;
		double const psiN = ( psi - psiBoundaryValue )/span;
		double const hPrime = inner.dFdPsi( radius, z, psiN );
		double hDouble = 0.0;
		inner.d2FdPsi2( radius, z, psiN, hDouble );
		double const cube = span*span*span;
		dAxis = -currentScale()*( hDouble*psiN + 2.0*hPrime )/cube;
		dBoundary = currentScale()*( hDouble*( psiN - 1.0 ) + 2.0*hPrime )/cube;
		return true;
	}

	void NormalisedRotatingSource::evaluateInsidePlasma( double radius, double z, double psi, unsigned parts,
	                                                     InsideEvaluation &out ) const
	{
		/*
		 * fInsidePlasma(), dFdPsiInsidePlasma(), fInsidePlasmaSlopes() and
		 * normalisationDerivativesInsidePlasma(), expression for expression,
		 * on one RotatingSource::evaluate() at Psi: each of those reads
		 * inner.f(), inner.dFdPsi() or inner.fSlopes() there, and those three
		 * are that evaluation's.
		 */
		double const span = psiAxisValue - psiBoundaryValue;
		double const psiN = ( psi - psiBoundaryValue )/span;
		RotatingSource::PointEvaluation inside;
		inner.evaluate( radius, z, psiN, inside, ( parts & InsideSlopes ) != 0u );
		if ( parts & InsideValue )
			out.f = currentScale()*inside.f/span;
		if ( parts & InsideReaction )
			out.dFdPsi = currentScale()*inside.dFdPsi/( span*span );
		if ( parts & InsideSlopes )
		{
			out.dFdR = inside.dFdR*( currentScale()/span );
			out.dFdZ = inside.dFdZ*( currentScale()/span );
		}
		if ( parts & InsideLabels )
		{
			if ( fluxLabels )
			{
				out.dFdAxis = 0.0;
				out.dFdBoundary = 0.0;
			}
			else
			{
				double const h = inside.f;
				double const hPrime = inside.dFdPsi;
				out.dFdAxis = -currentScale()*( hPrime*psiN + h )/( span*span );
				out.dFdBoundary = currentScale()*( hPrime*( psiN - 1.0 ) + h )/( span*span );
			}
		}
	}

	double NormalisedRotatingSource::potential( double radius, double psi ) const
	{
		return inner.potential( radius, ( psi - psiBoundaryValue )/( psiAxisValue - psiBoundaryValue ) );
	}

	double NormalisedRotatingSource::density( std::size_t index, double radius, double psi ) const
	{
		return inner.density( index, radius,
		                      ( psi - psiBoundaryValue )/( psiAxisValue - psiBoundaryValue ) );
	}

	double NormalisedRotatingSource::pressure( double radius, double psi ) const
	{
		return inner.pressure( radius, ( psi - psiBoundaryValue )/( psiAxisValue - psiBoundaryValue ) );
	}

	RotatingSource const & NormalisedRotatingSource::unnormalised() const
	{
		return inner;
	}

	void NormalisedRotatingSource::setSpeciesClosure( SpeciesClosure closure )
	{
		if ( fluxLabels )
			throw std::logic_error( "meq::NormalisedRotatingSource::setSpeciesClosure: this source's profiles are in psi, "
			                        "and a closure's table is in Psi, which would put the labels in F" );
		inner.setSpeciesClosure( std::move( closure ) );
	}

	RotatingSource & NormalisedRotatingSource::unnormalised()
	{
		return inner;
	}

	bool NormalisedRotatingSource::readsMidplane() const
	{
		return inner.gauge() == RotatingSource::Gauge::Midplane;
	}

	void NormalisedRotatingSource::setMidplaneField( MidplaneField const &field,
	                                                 double rMin, double rMax )
	{
		if ( !readsMidplane() )
			throw std::logic_error( "meq::NormalisedRotatingSource::setMidplaneField: this source is not in Gauge::Midplane and reads no midplane" );

		// The field is in PHYSICAL psi; the inner source's argument is Psi, so
		// the table is taken in Psi at the normalisation in force -- see the
		// declaration for why that keeps this class a pure wrapper.
		double const base = psiBoundaryValue;
		double const span = psiAxisValue - psiBoundaryValue;
		MidplaneField const normalised = [ & ]( double radius, double &x, double &dXdR )
		{
			double psi = 0.0, dPsiDR = 0.0;
			if ( !field( radius, psi, dPsiDR ) )
				return false;
			x = ( psi - base )/span;
			dXdR = dPsiDR/span;
			return true;
		};

		inner.setMidplaneCrossing( tabulateMidplaneCrossing( normalised, rMin, rMax, plasmaSupportLower(),
		                                                        plasmaSupportUpper() ) );
	}

	bool NormalisedRotatingSource::readsVacuumMidplane() const
	{
		return inner.gauge() == RotatingSource::Gauge::FixedCurve && !inner.midplaneCrossing();
	}

	void NormalisedRotatingSource::setVacuumMidplaneField( MidplaneField const &field,
	                                                       double rMin, double rMax,
	                                                       double psiAxis, double psiBoundary,
	                                                       bool labelEdgeTerms )
	{
		if ( inner.gauge() != RotatingSource::Gauge::FixedCurve )
			throw std::logic_error( "meq::NormalisedRotatingSource::setVacuumMidplaneField: this source is not in Gauge::FixedCurve and has no fixed curve to be given" );
		if ( inner.midplaneCrossing() )
			throw std::logic_error( "meq::NormalisedRotatingSource::setVacuumMidplaneField: the fixed curve is already in, and a fixed curve is never replaced -- replacing it would change what every Density means" );
		if ( !std::isfinite( psiAxis ) || !std::isfinite( psiBoundary ) || psiAxis == psiBoundary )
			throw std::invalid_argument( "meq::NormalisedRotatingSource::setVacuumMidplaneField: the vacuum's labels must be finite and must differ" );

		// In Psi, against the VACUUM's labels and not the normalisation in
		// force: the solve's starting labels are a guess, and the curve says
		// what the profiles mean.
		double const span = psiAxis - psiBoundary;
		MidplaneField const normalised = [ & ]( double radius, double &x, double &dXdR )
		{
			double psi = 0.0, dPsiDR = 0.0;
			if ( !field( radius, psi, dPsiDR ) )
				return false;
			x = ( psi - psiBoundary )/span;
			dXdR = dPsiDR/span;
			return true;
		};
		std::shared_ptr<SplineProfile const> const curve =
			tabulateMidplaneCrossing( normalised, rMin, rMax, plasmaSupportLower(), plasmaSupportUpper() );

		/*
		 * F AT A LABEL WHERE THE SOLVE WOULD MISS ITS EDGE TERM. On the exact
		 * cut rule a jump of F at a label is integrated exactly and the
		 * Jacobian carries the label's edge term (CE-8), so the jump costs
		 * only the order and nothing is refused. With the cut rule off the
		 * Jacobian misses it, and on a fixed curve whether F vanishes there
		 * is a property of the profiles and R_g alone, so a set that does
		 * not is refused before the solve. See meq::labelTolerance --
		 * [M-281](MEASUREMENTS.md#m-281).
		 */
		RotatingSource::LabelCheck const check = inner.labelCheck( curve );
		// Under a smooth extension past the labels (a support wider than
		// [ 0, 1 ]) F is continuous across them and there is no jump to miss.
		bool const extended = plasmaSupportLower() < 0.0 || plasmaSupportUpper() > 1.0;
		if ( !labelEdgeTerms && !extended && !( check.relative <= labelTolerance ) )
		{
			char buffer[ 768 ];
			std::snprintf( buffer, sizeof buffer,
				"F at the %s label, Psi = %g, is %.3e of its peak at R = %.4g m on the "
				"vacuum's midplane crossing, above %.0e, and with [discretisation] "
				"CutRule = false the Newton Jacobian has no edge term for a jump of F at "
				"a label. Solve on the exact cut rule (CutRule = true, the box's default "
				"on the host), which integrates the jump and carries its edge term, or "
				"let F vanish at the labels: on this gauge's curve R_g a Density flat "
				"at a label still carries -n m omega^2 R_g R_g'/T in its psi-derivative "
				"wherever omega does not vanish there, so let the densities or the "
				"rotation fall away there, or give each Density the slope that cancels it",
				check.label == 1.0 ? "inner" : "outer", check.label, check.relative,
				check.radius, labelTolerance );
			throw std::invalid_argument( buffer );
		}
		inner.setMidplaneCrossing( curve );
	}

	std::shared_ptr<SplineProfile const> densityOnCurve( RotatingSource const &source,
		std::size_t index, SplineProfile const &curve )
	{
		std::vector<Knot> knots;
		knots.reserve( curve.knots().size() );
		for ( Knot const &k : curve.knots() )
		{
			double value = 0.0, dRadius = 0.0, dPsi = 0.0;
			source.densityDerivatives( index, k.value, k.psi, value, dRadius, dPsi );
			knots.push_back( Knot{ k.psi, value, dPsi + dRadius*k.derivative } );
		}
		return std::make_shared<SplineProfile const>( std::move( knots ) );
	}

	bool NormalisedRotatingSource::tableDerivatives( double radius, double z, double psi,
	                                                 std::vector<SplineProfile const *> const &tables,
	                                                 std::vector<TableDerivative> &out ) const
	{
		out.clear();
		if ( !insidePlasma( radius, z, psi ) )
			return true;
		return tableDerivativesInsidePlasma( radius, z, psi, tables, out );
	}

	bool NormalisedRotatingSource::tableDerivativesInsidePlasma( double radius, double, double psi,
	                                                             std::vector<SplineProfile const *> const &tables,
	                                                             std::vector<TableDerivative> &out ) const
	{
		out.clear();

		// f()'s S H( Psi )/span: the inner source's derivatives at Psi, times
		// the same factor.
		double const span = psiAxisValue - psiBoundaryValue;
		inner.appendTableDerivativesAt( radius, ( psi - psiBoundaryValue )/span,
		                                currentScale()/span, tables, out );
		return true;
	}

	bool NormalisedRotatingSource::tableDerivativesOfDFdPsi( double radius, double z, double psi,
	                                                         std::vector<SplineProfile const *> const &tables,
	                                                         std::vector<TableDerivative> &out ) const
	{
		out.clear();
		if ( !insidePlasma( radius, z, psi ) )
			return true;
		return tableDerivativesOfDFdPsiInsidePlasma( radius, z, psi, tables, out );
	}

	bool NormalisedRotatingSource::tableDerivativesOfDFdPsiInsidePlasma( double radius, double, double psi,
	                                                                     std::vector<SplineProfile const *> const &tables,
	                                                                     std::vector<TableDerivative> &out ) const
	{
		out.clear();
		// dFdPsi()'s S H'( Psi )/span^2: the inner source's at Psi, times the
		// same factor.
		double const span = psiAxisValue - psiBoundaryValue;
		inner.appendTableDerivativesOfDFdPsiAt( radius, ( psi - psiBoundaryValue )/span,
		                                        currentScale()/( span*span ), tables, out );
		return true;
	}

	void NormalisedRotatingSource::profileTables( std::vector<SplineProfile const *> &out ) const
	{
		inner.profileTables( out );
	}

	void NormalisedRotatingSource::tableReach( double psiLow, double psiHigh, TableReach &out ) const
	{
		double const span = psiAxisValue - psiBoundaryValue;
		double const a = ( psiLow - psiBoundaryValue )/span;
		double const b = ( psiHigh - psiBoundaryValue )/span;
		inner.tableReach( std::min( a, b ), std::max( a, b ), out );
	}

	void NormalisedRotatingSource::setMidplaneCrossing( std::shared_ptr<Profile const> crossing )
	{
		inner.setMidplaneCrossing( std::move( crossing ) );
	}

	bool NormalisedRotatingSource::crossingDerivatives( double radius, double z, double psi,
	                                                    double &dFdW, double &dFdWPrime ) const
	{
		if ( !readsMidplane() )
			throw std::logic_error( "meq::NormalisedRotatingSource::crossingDerivatives: this source is in Gauge::FixedRadius, whose F reads no crossing" );
		dFdW = 0.0;
		dFdWPrime = 0.0;
		if ( !insidePlasma( radius, z, psi ) )
			return true;
		return NormalisedRotatingSource::crossingDerivativesInsidePlasma( radius, z, psi, dFdW, dFdWPrime );
	}

	bool NormalisedRotatingSource::crossingDerivativesInsidePlasma( double radius, double z, double psi,
	                                                                double &dFdW, double &dFdWPrime ) const
	{
		(void)z;
		if ( !readsMidplane() )
			throw std::logic_error( "meq::NormalisedRotatingSource::crossingDerivativesInsidePlasma: this source is in "
			                        "Gauge::FixedRadius, whose F reads no crossing" );
		// F = S H( Psi )/span with W a function of Psi, so the span enters
		// once, as it does in f(): W and W' are the table's at Psi and are
		// held while they move.
		double const span = psiAxisValue - psiBoundaryValue;
		inner.crossingDerivatives( radius, ( psi - psiBoundaryValue )/span, dFdW, dFdWPrime );
		dFdW *= currentScale()/span;
		dFdWPrime *= currentScale()/span;
		return true;
	}

	bool NormalisedRotatingSource::crossingDerivativesOfDFdPsi( double radius, double z, double psi, double &dW,
	                                                            double &dWPrime, double &dWDoublePrime ) const
	{
		if ( !readsMidplane() )
			throw std::logic_error( "meq::NormalisedRotatingSource::crossingDerivativesOfDFdPsi: this source is in "
			                        "Gauge::FixedRadius, whose F reads no crossing" );
		dW = 0.0;
		dWPrime = 0.0;
		dWDoublePrime = 0.0;
		if ( !insidePlasma( radius, z, psi ) )
			return true;
		return NormalisedRotatingSource::crossingDerivativesOfDFdPsiInsidePlasma( radius, z, psi, dW, dWPrime,
		                                                                          dWDoublePrime );
	}

	bool NormalisedRotatingSource::crossingDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi,
	                                                                        double &dW, double &dWPrime,
	                                                                        double &dWDoublePrime ) const
	{
		(void)z;
		if ( !readsMidplane() )
			throw std::logic_error( "meq::NormalisedRotatingSource::crossingDerivativesOfDFdPsiInsidePlasma: this "
			                        "source is in Gauge::FixedRadius, whose F reads no crossing" );
		// dF/dpsi = S H'( Psi )/span^2 with W, W' and W'' the table's at Psi,
		// held while they move.
		double const span = psiAxisValue - psiBoundaryValue;
		inner.crossingDerivativesOfDFdPsi( radius, ( psi - psiBoundaryValue )/span, dW, dWPrime, dWDoublePrime );
		double const factor = currentScale()/( span*span );
		dW *= factor;
		dWPrime *= factor;
		dWDoublePrime *= factor;
		return true;
	}

}
