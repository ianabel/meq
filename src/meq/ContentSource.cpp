#include "ContentSource.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <cstdio>
#include <string>
#include <utility>

namespace meq
{
	namespace
	{
		/// Legendre's P_m( y ) and P_m'( y ), m = 0 .. degree.
		void legendre( double y, int degree, double *value, double *slope )
		{
			value[ 0 ] = 1.0;
			slope[ 0 ] = 0.0;
			if ( degree == 0 )
				return;
			value[ 1 ] = y;
			slope[ 1 ] = 1.0;
			for ( int m = 1; m < degree; ++m )
			{
				value[ m + 1 ] = ( ( 2.0*m + 1.0 )*y*value[ m ] - m*value[ m - 1 ] )/( m + 1.0 );
				slope[ m + 1 ] = slope[ m - 1 ] + ( 2.0*m + 1.0 )*value[ m ];
			}
		}

		/// Gauss-Legendre's @a n nodes and weights on [ -1, 1 ], by Newton on
		/// P_n from Chebyshev's guesses, to round-off.
		void gaussLegendre( int n, std::vector<double> &nodes, std::vector<double> &weights )
		{
			nodes.assign( static_cast<std::size_t>( n ), 0.0 );
			weights.assign( static_cast<std::size_t>( n ), 0.0 );
			std::vector<double> p( static_cast<std::size_t>( n + 1 ) ), dp( static_cast<std::size_t>( n + 1 ) );
			double const pi = 3.14159265358979323846;
			for ( int i = 0; i < n; ++i )
			{
				double x = std::cos( pi*( i + 0.75 )/( n + 0.5 ) );
				for ( int iteration = 0; iteration < 100; ++iteration )
				{
					legendre( x, n, p.data(), dp.data() );
					double const step = p[ static_cast<std::size_t>( n ) ]/dp[ static_cast<std::size_t>( n ) ];
					x -= step;
					if ( std::abs( step ) < 1.0e-16 )
						break;
				}
				legendre( x, n, p.data(), dp.data() );
				double const d = dp[ static_cast<std::size_t>( n ) ];
				nodes[ static_cast<std::size_t>( i ) ] = x;
				weights[ static_cast<std::size_t>( i ) ] = 2.0/( ( 1.0 - x*x )*d*d );
			}
		}

		/// Ten-point Gauss-Legendre on [ -1, 1 ], for Q.
		constexpr std::array<double, 10> fineNodes{ -0.973906528517171720078, -0.865063366688984510732,
		                                            -0.679409568299024406234, -0.433395394129247190799,
		                                            -0.148874338981631210885, 0.148874338981631210885,
		                                            0.433395394129247190799, 0.679409568299024406234,
		                                            0.865063366688984510732, 0.973906528517171720078 };
		constexpr std::array<double, 10> fineWeights{ 0.066671344308688137594, 0.149451349150580593146,
		                                              0.219086362515982043996, 0.269266719309996355091,
		                                              0.295524224714752870174, 0.295524224714752870174,
		                                              0.269266719309996355091, 0.219086362515982043996,
		                                              0.149451349150580593146, 0.066671344308688137594 };

		/// A band profile of width one: the Hermite cubic through @a band's
		/// values and slopes, re-knotted in Psi = 1 - psi_N.
		std::vector<Knot> knotsInPsi( BandProfile const &band )
		{
			std::size_t const n = band.size();
			std::vector<Knot> knots( n );
			for ( std::size_t i = 0; i < n; ++i )
			{
				std::size_t const from = n - 1 - i;
				knots[ i ] = Knot{ 1.0 - band.x[ from ], band.value[ from ], -band.derivative[ from ] };
			}
			return knots;
		}

		/// Dense LU with partial pivoting, in place, and its solve: for Q.
		void denseSolve( std::vector<double> a, std::size_t n, std::vector<double> &b )
		{
			std::vector<std::size_t> pivot( n );
			for ( std::size_t i = 0; i < n; ++i )
				pivot[ i ] = i;
			for ( std::size_t k = 0; k < n; ++k )
			{
				std::size_t best = k;
				for ( std::size_t i = k + 1; i < n; ++i )
					if ( std::abs( a[ i*n + k ] ) > std::abs( a[ best*n + k ] ) )
						best = i;
				if ( a[ best*n + k ] == 0.0 )
					throw std::runtime_error( "meq::ContentSystem: the Legendre weights' Gram matrix is singular" );
				if ( best != k )
				{
					for ( std::size_t j = 0; j < n; ++j )
						std::swap( a[ k*n + j ], a[ best*n + j ] );
					std::swap( b[ k ], b[ best ] );
				}
				for ( std::size_t i = k + 1; i < n; ++i )
				{
					double const f = a[ i*n + k ]/a[ k*n + k ];
					for ( std::size_t j = k; j < n; ++j )
						a[ i*n + j ] -= f*a[ k*n + j ];
					b[ i ] -= f*b[ k ];
				}
			}
			for ( std::size_t i = n; i-- > 0; )
			{
				for ( std::size_t j = i + 1; j < n; ++j )
					b[ i ] -= a[ i*n + j ]*b[ j ];
				b[ i ] /= a[ i*n + i ];
			}
		}

		/// The one negative charge's index; throws unless there is exactly one.
		std::size_t electronOf( std::vector<double> const &charges, char const *who )
		{
			std::size_t found = charges.size(), count = 0;
			for ( std::size_t s = 0; s < charges.size(); ++s )
				if ( charges[ s ] < 0.0 )
				{
					found = s;
					++count;
				}
			if ( count != 1 )
				throw std::invalid_argument( std::string( who ) + ": route A's species are ions and one negative "
				                             "species, the electrons, whose density quasineutrality gives; "
				                             + std::to_string( count ) + " species are negative here" );
			return found;
		}
	}

	// ------------------------------------------------------------------
	// ContentBasis
	// ------------------------------------------------------------------

	ContentBasis::ContentBasis( std::vector<double> knots, BandEdgeOptions const &edge )
		: knotsPsiN( std::move( knots ) ), edgeOptions( edge ), densityExtension( edge, BandEdgeKind::Vanishing )
	{
		BandProfile unit;
		unit.x = knotsPsiN;
		unit.width = 1;
		std::size_t const n = knotsPsiN.size();
		unit.value.assign( n, 1.0 );
		unit.derivative.assign( n, 0.0 );
		unit.check( "meq::ContentBasis" );
		for ( BandEdgeKind kind : { BandEdgeKind::Vanishing, BandEdgeKind::Held } )
		{
			// The density's extension, and omega's: held, or vanishing at the
			// order [source] BandEdgeOmegaOrder gives it.
			BandEdgeExtension const extension = kind == BandEdgeKind::Vanishing
				? densityExtension : bandEdgeExtensionOf( edge, "Omega" );
			Extended &out = kind == BandEdgeKind::Vanishing ? vanishing : held;
			// The columns below are the map's own only where it is linear:
			// the density's and omega's polynomials, and not a temperature's
			// knee, which never enters this basis.
			if ( extension.bounded() )
				throw std::logic_error( "meq::ContentBasis: the basis needs a linear band-edge map, and this "
				                        "one is the knee" );
			out.knots = knotsInPsi( extension.apply( unit ) );
			out.shape = std::make_shared<SplineProfile const>( out.knots );
			out.entryMap.assign( 2*out.knots.size(), {} );
			// Each basis entry's image: the map is linear, so a unit vector's
			// extension is its column.
			BandProfile e = unit;
			for ( std::size_t k = 0; k < size(); ++k )
			{
				std::fill( e.value.begin(), e.value.end(), 0.0 );
				std::fill( e.derivative.begin(), e.derivative.end(), 0.0 );
				if ( k % 2 == 0 )
					e.value[ k/2 ] = 1.0;
				else
					e.derivative[ k/2 ] = 1.0;
				std::vector<Knot> const image = knotsInPsi( extension.apply( e ) );
				if ( image.size() != out.knots.size() )
					throw std::logic_error( "meq::ContentBasis: the extension's knots moved with the data" );
				for ( std::size_t i = 0; i < image.size(); ++i )
				{
					if ( image[ i ].value != 0.0 )
						out.entryMap[ 2*i ].emplace_back( k, image[ i ].value );
					if ( image[ i ].derivative != 0.0 )
						out.entryMap[ 2*i + 1 ].emplace_back( k, image[ i ].derivative );
				}
			}
		}
	}

	void ContentBasis::basisAt( double psiNormalised, BandEdgeKind kind, std::vector<std::size_t> &index,
	                            std::vector<double> &value, std::vector<double> &slope,
	                            std::vector<double> *curvature ) const
	{
		index.clear();
		value.clear();
		slope.clear();
		if ( curvature != nullptr )
			curvature->clear();
		Extended const &ext = extended( kind );
		auto positionOf = [ & ]( std::size_t entry )
		{
			auto const at = std::find( index.begin(), index.end(), entry );
			std::size_t const position = static_cast<std::size_t>( at - index.begin() );
			if ( at == index.end() )
			{
				index.push_back( entry );
				value.push_back( 0.0 );
				slope.push_back( 0.0 );
				if ( curvature != nullptr )
					curvature->push_back( 0.0 );
			}
			return position;
		};
		TableWeights weights;
		ext.shape->tableWeights( psiNormalised, *ext.shape, 1.0, 1.0, weights );
		for ( std::size_t w = 0; w < weights.size(); ++w )
			for ( auto const &term : ext.entryMap[ weights[ w ].entry ] )
			{
				std::size_t const position = positionOf( term.first );
				value[ position ] += weights[ w ].value*term.second;
				slope[ position ] += weights[ w ].slope*term.second;
			}
		if ( curvature == nullptr )
			return;
		// The third level: each weight's value + slope is d( l'' )/d( entry ),
		// l'' the curvature dF/dpsi reads as a level -- the continuous one
		// under a meq::ContinuousCurvature (curvatureLevelWeights()).
		weights.clear();
		curvatureLevelWeights( *ext.shape, psiNormalised, *ext.shape, 1.0, weights );
		for ( std::size_t w = 0; w < weights.size(); ++w )
			for ( auto const &term : ext.entryMap[ weights[ w ].entry ] )
			{
				std::size_t const position = positionOf( term.first );
				( *curvature )[ position ] += ( weights[ w ].value + weights[ w ].slope )*term.second;
			}
	}

	std::shared_ptr<SplineProfile const> ContentBasis::profile( std::vector<double> const &entries,
	                                                            BandEdgeKind kind ) const
	{
		if ( entries.size() != size() )
			throw std::invalid_argument( "meq::ContentBasis::profile: one entry is needed per basis function" );
		Extended const &ext = extended( kind );
		std::vector<Knot> knots = ext.knots;
		for ( std::size_t i = 0; i < knots.size(); ++i )
		{
			double v = 0.0, d = 0.0;
			for ( auto const &term : ext.entryMap[ 2*i ] )
				v += term.second*entries[ term.first ];
			for ( auto const &term : ext.entryMap[ 2*i + 1 ] )
				d += term.second*entries[ term.first ];
			knots[ i ].value = v;
			knots[ i ].derivative = d;
		}
		return std::make_shared<SplineProfile const>( std::move( knots ) );
	}

	std::vector<BandEdgeSign> ContentBasis::densitySigns( std::vector<double> const &entries ) const
	{
		if ( entries.size() != size() )
			throw std::invalid_argument( "meq::ContentBasis::densitySigns: one entry is needed per basis function" );
		BandProfile band;
		band.x = knotsPsiN;
		band.width = 1;
		for ( std::size_t i = 0; i < knotsPsiN.size(); ++i )
		{
			band.value.push_back( entries[ 2*i ] );
			band.derivative.push_back( entries[ 2*i + 1 ] );
		}
		return densityExtension.signs( band );
	}

	BandProfile ContentBasis::momentsOf( BandProfile const &profile ) const
	{
		if ( profile.x != knotsPsiN || profile.width != 1 )
			throw std::invalid_argument( "meq::ContentBasis::momentsOf: a profile on the basis's own knots, width one" );
		profile.check( "meq::ContentBasis::momentsOf" );
		SplineProfile const f( knotsInPsi( profile ) );
		// l_j f is a polynomial of degree six on each interval: four Gauss
		// points are exact.
		std::vector<double> nodes, weights;
		gaussLegendre( 4, nodes, weights );
		std::vector<double> out( size(), 0.0 );
		std::vector<std::size_t> index;
		std::vector<double> value, slope;
		for ( auto const &interval : bandIntervals() )
		{
			double const half = 0.5*( interval.second - interval.first );
			double const middle = 0.5*( interval.second + interval.first );
			for ( std::size_t g = 0; g < nodes.size(); ++g )
			{
				double const at = middle + half*nodes[ g ];
				double const w = half*weights[ g ]*f( at );
				basisAt( at, BandEdgeKind::Vanishing, index, value, slope );
				for ( std::size_t j = 0; j < index.size(); ++j )
					out[ index[ j ] ] += w*value[ j ];
			}
		}
		BandProfile moments;
		moments.x = knotsPsiN;
		for ( std::size_t i = 0; i < knotsPsiN.size(); ++i )
		{
			moments.value.push_back( out[ 2*i ] );
			moments.derivative.push_back( out[ 2*i + 1 ] );
		}
		return moments;
	}

	BandProfile ContentBasis::contentOf( BandProfile const &moments ) const
	{
		if ( moments.x != knotsPsiN || moments.width != 1 )
			throw std::invalid_argument( "meq::ContentBasis::contentOf: moments on the basis's own knots, width one" );
		moments.check( "meq::ContentBasis::contentOf" );
		// THE BAND'S MASS MATRIX, int_band l_j l_k dPsi: degree six on each
		// interval, so four Gauss points are exact, as in momentsOf().
		std::size_t const n = size();
		std::vector<double> mass( n*n, 0.0 );
		std::vector<double> nodes, weights;
		gaussLegendre( 4, nodes, weights );
		std::vector<std::size_t> index;
		std::vector<double> value, slope;
		for ( auto const &interval : bandIntervals() )
		{
			double const half = 0.5*( interval.second - interval.first );
			double const middle = 0.5*( interval.second + interval.first );
			for ( std::size_t g = 0; g < nodes.size(); ++g )
			{
				double const at = middle + half*nodes[ g ];
				basisAt( at, BandEdgeKind::Vanishing, index, value, slope );
				for ( std::size_t a = 0; a < index.size(); ++a )
					for ( std::size_t b = 0; b < index.size(); ++b )
						mass[ index[ a ]*n + index[ b ] ] += half*weights[ g ]*value[ a ]*value[ b ];
			}
		}
		std::vector<double> c( n );
		for ( std::size_t i = 0; i < knotsPsiN.size(); ++i )
		{
			c[ 2*i ] = moments.value[ i ];
			c[ 2*i + 1 ] = moments.derivative[ i ];
		}
		denseSolve( std::move( mass ), n, c );
		BandProfile out;
		out.x = knotsPsiN;
		for ( std::size_t i = 0; i < knotsPsiN.size(); ++i )
		{
			out.value.push_back( c[ 2*i ] );
			out.derivative.push_back( c[ 2*i + 1 ] );
		}
		return out;
	}

	std::vector<std::pair<double, double>> ContentBasis::bandIntervals() const
	{
		std::vector<std::pair<double, double>> out;
		for ( std::size_t i = knotsPsiN.size() - 1; i-- > 0; )
			out.emplace_back( 1.0 - knotsPsiN[ i + 1 ], 1.0 - knotsPsiN[ i ] );
		return out;
	}

	// ------------------------------------------------------------------
	// ContentSystem
	// ------------------------------------------------------------------

	ContentSystem::ContentSystem( ContentBasis basis, std::vector<double> masses, std::vector<double> charges,
	                              int momentDegree )
		: basisValue( std::move( basis ) ), massValues( std::move( masses ) ), chargeValues( std::move( charges ) ),
		  degree( momentDegree )
	{
		if ( momentDegree < 0 )
			throw std::invalid_argument( "meq::ContentSystem: the Legendre weights' degree is at least 0" );
		if ( massValues.size() != chargeValues.size() || massValues.size() < 2 || massValues.size() > maxSpecies )
			throw std::invalid_argument( "meq::ContentSystem: one mass and one charge a species, two to "
			                             "meq::maxSpecies of them" );
		electronIndex = electronOf( chargeValues, "meq::ContentSystem" );
		for ( std::size_t s = 0; s < massValues.size(); ++s )
			if ( s != electronIndex )
				ionIndices.push_back( s );
		rhs.assign( size(), 0.0 );

		// Q_mn = int_0^1 q P_m P_n dPsi in 64 parts, and Q^-1 by columns.
		std::size_t const count = momentCount();
		std::vector<double> p( count ), dp( count );
		std::vector<double> q( count*count, 0.0 );
		int const parts = 64;
		for ( int part = 0; part < parts; ++part )
		{
			double const from = double( part )/parts, to = double( part + 1 )/parts;
			double const half = 0.5*( to - from );
			for ( std::size_t g = 0; g < fineNodes.size(); ++g )
			{
				double const x = 0.5*( from + to ) + half*fineNodes[ g ];
				double const weight = half*fineWeights[ g ]*x*x*( 1.0 - x )*( 1.0 - x );
				legendre( 2.0*x - 1.0, degree, p.data(), dp.data() );
				for ( std::size_t m = 0; m < count; ++m )
					for ( std::size_t n = 0; n < count; ++n )
						q[ m*count + n ] += weight*p[ m ]*p[ n ];
			}
		}
		std::vector<double> qInverse( count*count, 0.0 );   // ( Q^-1 )_nm at n*count + m
		for ( std::size_t m = 0; m < count; ++m )
		{
			std::vector<double> column( count, 0.0 );
			column[ m ] = 1.0;
			denseSolve( q, count, column );
			for ( std::size_t n = 0; n < count; ++n )
				qInverse[ n*count + m ] = column[ n ];
		}

		// THE BAND'S RULE: l_j omega N_t P_n is of degree 9 + p on each knot
		// interval, so ( 10 + p )/2 + 1 Gauss points are exact for it.
		std::vector<double> nodes, weights;
		gaussLegendre( ( 10 + degree )/2 + 1, nodes, weights );
		std::vector<double> slope, unused;
		for ( auto const &interval : basisValue.bandIntervals() )
		{
			double const half = 0.5*( interval.second - interval.first );
			double const middle = 0.5*( interval.second + interval.first );
			for ( std::size_t g = 0; g < nodes.size(); ++g )
			{
				BandPoint point;
				point.psi = middle + half*nodes[ g ];
				point.weight = half*weights[ g ];
				basisValue.basisAt( point.psi, BandEdgeKind::Vanishing, point.index, point.value, slope );
				legendre( 2.0*point.psi - 1.0, degree, p.data(), dp.data() );
				point.fit.assign( count, 0.0 );
				for ( std::size_t m = 0; m < count; ++m )
					for ( std::size_t n = 0; n < count; ++n )
						point.fit[ m ] += qInverse[ n*count + m ]*p[ n ];
				points.push_back( std::move( point ) );
			}
		}
	}

	void ContentSystem::momentWeightsAt( double psiNormalised, double *value, double *slope ) const
	{
		double const x = psiNormalised;
		double const q = x*x*( 1.0 - x )*( 1.0 - x );
		double const dq = 2.0*x*( 1.0 - x )*( 1.0 - 2.0*x );
		std::size_t const count = momentCount();
		std::vector<double> p( count ), dp( count );
		legendre( 2.0*x - 1.0, degree, p.data(), dp.data() );
		for ( std::size_t m = 0; m < count; ++m )
		{
			value[ m ] = q*p[ m ];
			slope[ m ] = dq*p[ m ] + q*2.0*dp[ m ];
		}
	}

	void ContentSystem::setMoments( std::vector<std::vector<double>> contents, std::vector<double> angularMomentum,
	                                std::vector<std::string> const &names )
	{
		if ( contents.size() != ionIndices.size() )
			throw std::invalid_argument( "meq::ContentSystem::setMoments: one content a ion species, "
			                             + std::to_string( ionIndices.size() ) + " here" );
		std::size_t const k = blockSize();
		std::vector<double> out( size(), 0.0 );
		auto take = [ & ]( std::vector<double> const &from, std::size_t block, char const *what )
		{
			if ( from.size() != k )
				throw std::invalid_argument( std::string( "meq::ContentSystem::setMoments: " ) + what + "'s moments are "
				                             + std::to_string( from.size() ) + ", and the basis has "
				                             + std::to_string( k ) + " functions" );
			for ( std::size_t j = 0; j < k; ++j )
			{
				if ( !std::isfinite( from[ j ] ) )
					throw std::invalid_argument( std::string( "meq::ContentSystem::setMoments: a non-finite " ) + what
					                             + " moment" );
				out[ block*k + j ] = from[ j ];
			}
		};
		for ( std::size_t b = 0; b < contents.size(); ++b )
			take( contents[ b ], b, "content" );
		take( angularMomentum, omegaBlock(), "angular momentum" );
		// EACH ION'S CONTENT POSITIVE AT EVERY KNOT: the content the moments
		// state, exactly MaNTA's where MaNTA's lies in the basis's space.
		std::vector<double> const &knots = basisValue.knots();
		for ( std::size_t b = 0; b < contents.size(); ++b )
		{
			BandProfile moments;
			moments.x = knots;
			for ( std::size_t i = 0; i < knots.size(); ++i )
			{
				moments.value.push_back( contents[ b ][ 2*i ] );
				moments.derivative.push_back( contents[ b ][ 2*i + 1 ] );
			}
			BandProfile const content = basisValue.contentOf( moments );
			for ( std::size_t i = 0; i < knots.size(); ++i )
				if ( !( content.value[ i ] > 0.0 ) )
				{
					std::string const who = b < names.size() ? "\"" + names[ b ] + "\""
					                                          : "ion " + std::to_string( ionIndices[ b ] );
					char at[ 128 ];
					std::snprintf( at, sizeof at, "psi_N = %.6g (%.6e per unit psi_N there)", knots[ i ],
					               content.value[ i ] );
					throw std::invalid_argument( "meq::ContentSystem::setMoments: the moments of " + who + "'s "
					                             "content state a content that is not positive at " + std::string( at )
					                             + ": no density reaches it" );
				}
		}
		rhs = std::move( out );
	}

	std::shared_ptr<SplineProfile const> ContentSystem::prefactor( std::size_t block,
	                                                               std::vector<double> const &unknowns ) const
	{
		std::size_t const k = blockSize();
		if ( block >= ionIndices.size() || unknowns.size() != size() )
			throw std::invalid_argument( "meq::ContentSystem::prefactor: no such ion, or not size() unknowns" );
		return basisValue.profile( std::vector<double>( unknowns.begin() + static_cast<long>( block*k ),
		                                                unknowns.begin() + static_cast<long>( ( block + 1 )*k ) ),
		                           BandEdgeKind::Vanishing );
	}

	std::shared_ptr<SplineProfile const> ContentSystem::rotation( std::vector<double> const &unknowns ) const
	{
		std::size_t const k = blockSize();
		if ( unknowns.size() != size() )
			throw std::invalid_argument( "meq::ContentSystem::rotation: not size() unknowns" );
		return basisValue.profile( std::vector<double>( unknowns.begin() + static_cast<long>( omegaBlock()*k ),
		                                                unknowns.end() ),
		                           BandEdgeKind::Held );
	}

	std::vector<ContentSystem::DensitySign> ContentSystem::densitySigns( std::vector<double> const &unknowns ) const
	{
		std::size_t const k = blockSize();
		if ( unknowns.size() != size() )
			throw std::invalid_argument( "meq::ContentSystem::densitySigns: not size() unknowns" );
		double const ze = chargeValues[ electronIndex ];
		std::vector<DensitySign> out;
		for ( std::size_t s = 0; s < speciesCount(); ++s )
		{
			// The species' entries: an ion's block, or the electrons'
			// quasineutral combination of every ion's, as evaluate() forms it.
			std::vector<double> entries( k, 0.0 );
			for ( std::size_t b = 0; b < ionIndices.size(); ++b )
			{
				double const share = s == electronIndex ? -chargeValues[ ionIndices[ b ] ]/ze
				                                        : ( ionIndices[ b ] == s ? 1.0 : 0.0 );
				if ( share != 0.0 )
					for ( std::size_t i = 0; i < k; ++i )
						entries[ i ] += share*unknowns[ b*k + i ];
			}
			for ( BandEdgeSign const &sign : basisValue.densitySigns( entries ) )
				out.push_back( { s, sign } );
		}
		return out;
	}

	void ContentSystem::evaluate( std::vector<double> const &momentValues, std::vector<double> const &unknowns,
	                              Evaluation &out, bool derivatives ) const
	{
		std::size_t const k = blockSize(), total = size(), count = momentCount(), species = speciesCount();
		std::size_t const width = moments();
		if ( momentValues.size() != width || unknowns.size() != total )
			throw std::invalid_argument( "meq::ContentSystem::evaluate: moments() moments and size() unknowns" );
		out.residual.assign( total, 0.0 );
		out.electronMoments.assign( k, 0.0 );
		out.dUnknowns.assign( derivatives ? total*total : 0, 0.0 );
		out.dMoments.assign( derivatives ? total*width : 0, 0.0 );
		out.dElectronUnknowns.assign( derivatives ? k*total : 0, 0.0 );
		out.dElectronMoments.assign( derivatives ? k*width : 0, 0.0 );
		double const ze = chargeValues[ electronIndex ];
		std::size_t const ions = ionIndices.size();
		std::size_t const omegaRow = omegaBlock()*k;
		std::array<double, maxSpecies> weight{}, inertia{}, prefactorAt{};
		for ( BandPoint const &point : points )
		{
			// The fits W_t, V_t at the point, N_t and omega there.
			for ( std::size_t t = 0; t < species; ++t )
			{
				double w = 0.0, v = 0.0;
				for ( std::size_t m = 0; m < count; ++m )
				{
					w += point.fit[ m ]*momentValues[ ( 2*t )*count + m ];
					v += point.fit[ m ]*momentValues[ ( 2*t + 1 )*count + m ];
				}
				weight[ t ] = w;
				inertia[ t ] = v;
				prefactorAt[ t ] = 0.0;
			}
			double omega = 0.0;
			for ( std::size_t i = 0; i < point.index.size(); ++i )
			{
				std::size_t const e = point.index[ i ];
				for ( std::size_t b = 0; b < ions; ++b )
					prefactorAt[ ionIndices[ b ] ] += point.value[ i ]*unknowns[ b*k + e ];
				omega += point.value[ i ]*unknowns[ omegaRow + e ];
			}
			for ( std::size_t b = 0; b < ions; ++b )
				prefactorAt[ electronIndex ] -= chargeValues[ ionIndices[ b ] ]*prefactorAt[ ionIndices[ b ] ]/ze;
			double lambda = 0.0;
			for ( std::size_t t = 0; t < species; ++t )
				lambda += massValues[ t ]*prefactorAt[ t ]*inertia[ t ];

			for ( std::size_t r = 0; r < point.index.size(); ++r )
			{
				std::size_t const j = point.index[ r ];
				double const lw = point.weight*point.value[ r ];
				for ( std::size_t b = 0; b < ions; ++b )
				{
					std::size_t const s = ionIndices[ b ];
					out.residual[ b*k + j ] += lw*prefactorAt[ s ]*weight[ s ];
				}
				out.residual[ omegaRow + j ] += lw*omega*lambda;
				out.electronMoments[ j ] += lw*prefactorAt[ electronIndex ]*weight[ electronIndex ];
				if ( !derivatives )
					continue;
				for ( std::size_t c = 0; c < point.index.size(); ++c )
				{
					std::size_t const kk = point.index[ c ];
					double const lwl = lw*point.value[ c ];
					for ( std::size_t b = 0; b < ions; ++b )
					{
						std::size_t const s = ionIndices[ b ];
						out.dUnknowns[ ( b*k + j )*total + b*k + kk ] += lwl*weight[ s ];
						// omega's row in N_s: m_s V_s, and the electrons'
						// share through N_e = -Sum Z_i N_i/Z_e.
						double const share = massValues[ s ]*inertia[ s ]
						                     - massValues[ electronIndex ]*inertia[ electronIndex ]*chargeValues[ s ]/ze;
						out.dUnknowns[ ( omegaRow + j )*total + b*k + kk ] += lwl*omega*share;
						out.dElectronUnknowns[ j*total + b*k + kk ] -= lwl*weight[ electronIndex ]*chargeValues[ s ]/ze;
					}
					out.dUnknowns[ ( omegaRow + j )*total + omegaRow + kk ] += lwl*lambda;
				}
				for ( std::size_t m = 0; m < count; ++m )
				{
					double const a = lw*point.fit[ m ];
					for ( std::size_t b = 0; b < ions; ++b )
					{
						std::size_t const s = ionIndices[ b ];
						out.dMoments[ ( b*k + j )*width + ( 2*s )*count + m ] += a*prefactorAt[ s ];
					}
					for ( std::size_t t = 0; t < species; ++t )
						out.dMoments[ ( omegaRow + j )*width + ( 2*t + 1 )*count + m ] +=
							a*omega*massValues[ t ]*prefactorAt[ t ];
					out.dElectronMoments[ j*width + ( 2*electronIndex )*count + m ] += a*prefactorAt[ electronIndex ];
				}
			}
		}
		for ( std::size_t i = 0; i < total; ++i )
			out.residual[ i ] -= rhs[ i ];
	}

	// ------------------------------------------------------------------
	// ContentSource
	// ------------------------------------------------------------------

	namespace
	{
		std::vector<Species> placeholderSpecies( std::vector<ContentSpecies> const &species, std::size_t electron )
		{
			// Unit ion densities, the electrons' neutralising them, until the
			// solver installs its unknowns.
			std::vector<Species> out;
			for ( ContentSpecies const &s : species )
				out.push_back( { s.mass, s.charge, s.temperature, std::make_shared<ConstantProfile const>( 1.0 ) } );
			out[ electron ].density = nullptr;
			out[ electron ].density = neutralisingDensity( out, electron );
			return out;
		}

		std::vector<double> chargesOf( std::vector<ContentSpecies> const &species )
		{
			std::vector<double> out;
			for ( ContentSpecies const &s : species )
				out.push_back( s.charge );
			return out;
		}
	}

	ContentSource::ContentSource( std::vector<ContentSpecies> species, double psiAxis, double mu0,
	                              RotatingSource::Closure closure )
		: NormalisedRotatingSource( placeholderSpecies( species, electronOf( chargesOf( species ), "meq::ContentSource" ) ),
		                            std::make_shared<ConstantProfile const>( 0.0 ),
		                            std::make_shared<ConstantProfile const>( 0.0 ), 0.0, psiAxis, mu0, closure,
		                            RotatingSource::Gauge::Midplane ),
		  speciesData( std::move( species ) )
	{
		electronIndex = electronOf( chargesOf( speciesData ), "meq::ContentSource" );
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
			if ( s != electronIndex )
				ionIndices.push_back( s );
	}

	void ContentSource::setUnknowns( std::vector<std::shared_ptr<Profile const>> ionPrefactors,
	                                 std::shared_ptr<Profile const> omega )
	{
		if ( ionPrefactors.size() != ionIndices.size() || !omega )
			throw std::invalid_argument( "meq::ContentSource::setUnknowns: one prefactor an ion, and omega" );
		std::vector<Species> species = unnormalised().species();
		for ( std::size_t b = 0; b < ionIndices.size(); ++b )
		{
			if ( !ionPrefactors[ b ] )
				throw std::invalid_argument( "meq::ContentSource::setUnknowns: a null prefactor" );
			species[ ionIndices[ b ] ].density = ionPrefactors[ b ];
		}
		species[ electronIndex ].density = nullptr;
		std::shared_ptr<Profile const> const electrons = neutralisingDensity( species, electronIndex );
		std::vector<std::shared_ptr<Profile const>> densities;
		for ( std::size_t s = 0; s < species.size(); ++s )
			densities.push_back( s == electronIndex ? electrons : species[ s ].density );
		unnormalised().replaceProfiles( densities, omega );
		prefactors = std::move( densities );
		omegaProfile = std::move( omega );
		installed = true;
	}

	Profile const &ContentSource::prefactor( std::size_t s ) const
	{
		if ( !installed )
			throw std::logic_error( "meq::ContentSource::prefactor: no unknowns are installed" );
		return *prefactors.at( s );
	}

	Profile const &ContentSource::rotation() const
	{
		if ( !installed )
			throw std::logic_error( "meq::ContentSource::rotation: no unknowns are installed" );
		return *omegaProfile;
	}

	void ContentSource::read( double radius, double psiNormalised, PointReading &out ) const
	{
		RotatingSource const &inner = unnormalised();
		std::size_t const n = speciesData.size();
		out = PointReading{};
		out.count = n;
		Profile const *const crossing = inner.midplaneCrossing();
		if ( crossing == nullptr )
			throw std::logic_error( "meq::ContentSource::read: no midplane crossing is installed" );
		double const x = psiNormalised;
		double const r0 = ( *crossing )( x );
		double const h = 0.5*( radius*radius - r0*r0 );
		double const hPrime = -r0*crossing->prime( x );
		double const omega = ( *omegaProfile )( x );
		double const omegaPrime = omegaProfile->prime( x );
		std::array<double, maxSpecies> t{}, tPrime{}, nRef{}, nPrime{}, z{}, m{};
		bool cold = false, empty = true;
		for ( std::size_t s = 0; s < n; ++s )
		{
			t[ s ] = ( *speciesData[ s ].temperature )( x );
			nRef[ s ] = ( *prefactors[ s ] )( x );
			cold = cold || !( t[ s ] > 0.0 );
			empty = empty && nRef[ s ] == 0.0;
		}
		// A temperature vanishing at a label (BandEdgeOptions::slotOrders)
		// reaches zero only where every density does: no plasma, nothing read.
		if ( cold && empty )
			return;
		double const y = inner.potential( radius, x );
		out.y = y;

		double d = 0.0;
		for ( std::size_t s = 0; s < n; ++s )
		{
			z[ s ] = speciesData[ s ].charge;
			m[ s ] = speciesData[ s ].mass;
			tPrime[ s ] = speciesData[ s ].temperature->prime( x );
			nPrime[ s ] = prefactors[ s ]->prime( x );
			out.a[ s ] = ( m[ s ]*omega*omega*h - z[ s ]*y )/t[ s ];
			out.n[ s ] = nRef[ s ]*std::exp( out.a[ s ] );
			d += z[ s ]*z[ s ]*out.n[ s ]/t[ s ];
		}
		if ( !( d > 0.0 ) )
			return;   // every density zero: no potential is read, and none moves

		// dy by the implicit step through (97), per input at fixed ( R, Psi ).
		std::array<double, maxSpecies> dYdNSpecies{};
		double dYdOmega = 0.0, dYdH = 0.0;
		for ( std::size_t s = 0; s < n; ++s )
		{
			dYdNSpecies[ s ] = z[ s ]*std::exp( out.a[ s ] )/d;
			dYdOmega += z[ s ]*out.n[ s ]*2.0*m[ s ]*omega*h/t[ s ];
			dYdH += z[ s ]*out.n[ s ]*m[ s ]*omega*omega/t[ s ];
			out.dYdT[ s ] = -z[ s ]*out.n[ s ]*out.a[ s ]/( t[ s ]*d );
		}
		dYdOmega /= d;
		dYdH /= d;
		double const ze = z[ electronIndex ];
		for ( std::size_t i : ionIndices )
			out.dYdN[ i ] = dYdNSpecies[ i ] - dYdNSpecies[ electronIndex ]*z[ i ]/ze;
		out.dYdOmega = dYdOmega;
		out.dYdW = -dYdH;
		double dYdPsi = dYdOmega*omegaPrime + dYdH*hPrime;
		for ( std::size_t s = 0; s < n; ++s )
			dYdPsi += dYdNSpecies[ s ]*nPrime[ s ] + out.dYdT[ s ]*tPrime[ s ];
		out.dYdPsi = dYdPsi;
		out.dYdR = dYdH*radius;

		for ( std::size_t s = 0; s < n; ++s )
		{
			double const c = z[ s ]/t[ s ];
			double const aH = m[ s ]*omega*omega/t[ s ];
			out.dAdOmega[ s ] = 2.0*m[ s ]*omega*h/t[ s ] - c*dYdOmega;
			out.dAdW[ s ] = -( aH - c*dYdH );
			out.dAdR[ s ] = ( aH - c*dYdH )*radius;
			for ( std::size_t i : ionIndices )
				out.dAdN[ s ][ i ] = -c*out.dYdN[ i ];
			for ( std::size_t r = 0; r < n; ++r )
				out.dAdT[ s ][ r ] = -c*out.dYdT[ r ] + ( r == s ? -out.a[ s ]/t[ s ] : 0.0 );
			out.dAdPsi[ s ] = ( 2.0*m[ s ]*omega*h/t[ s ] )*omegaPrime + aH*hPrime - out.a[ s ]*tPrime[ s ]/t[ s ]
			                  - c*dYdPsi;
		}
	}

	namespace
	{
		/// A value and its derivative along one direction: readSecond()'s
		/// forward tangent.
		struct Tangent
		{
			double v = 0.0, d = 0.0;
		};
		Tangent operator+( Tangent a, Tangent b ) { return { a.v + b.v, a.d + b.d }; }
		Tangent operator-( Tangent a, Tangent b ) { return { a.v - b.v, a.d - b.d }; }
		Tangent operator-( Tangent a ) { return { -a.v, -a.d }; }
		Tangent operator*( Tangent a, Tangent b ) { return { a.v*b.v, a.d*b.v + a.v*b.d }; }
		Tangent operator*( double a, Tangent b ) { return { a*b.v, a*b.d }; }
		Tangent operator/( Tangent a, Tangent b ) { return { a.v/b.v, ( a.d*b.v - a.v*b.d )/( b.v*b.v ) }; }
		Tangent exp( Tangent a )
		{
			double const e = std::exp( a.v );
			return { e, e*a.d };
		}
	}

	void ContentSource::readSecond( double radius, double psiNormalised, ReadingDirection const &direction,
	                                SecondReading &out ) const
	{
		out = SecondReading{};
		PointReading first;
		read( radius, psiNormalised, first );
		std::size_t const n = speciesData.size();
		double const x = psiNormalised;
		Profile const &crossing = *unnormalised().midplaneCrossing();
		double const r0 = crossing( x );
		bool empty = true;
		std::array<double, maxSpecies> dN = direction.dN, dNPrime = direction.dNPrime;
		double const ze = speciesData[ electronIndex ].charge;
		dN[ electronIndex ] = 0.0;
		dNPrime[ electronIndex ] = 0.0;
		for ( std::size_t i : ionIndices )
		{
			dN[ electronIndex ] -= speciesData[ i ].charge*direction.dN[ i ]/ze;
			dNPrime[ electronIndex ] -= speciesData[ i ].charge*direction.dNPrime[ i ]/ze;
		}
		for ( std::size_t s = 0; s < n; ++s )
			empty = empty && first.n[ s ] == 0.0;
		if ( empty )
			return;   // nothing read: no potential, and none moves

		// dy, the first derivative at the root (read()'s implicit step).
		double dy = first.dYdOmega*direction.dOmega + first.dYdR*direction.dR + first.dYdW*direction.dW;
		for ( std::size_t i : ionIndices )
			dy += first.dYdN[ i ]*direction.dN[ i ];
		for ( std::size_t s = 0; s < n; ++s )
			dy += first.dYdT[ s ]*direction.dT[ s ];
		out.dY = dy;

		// read()'s first derivatives, explicit in the inputs and y, carried
		// forward in the tangent.
		Tangent const r{ radius, direction.dR };
		Tangent const omega{ ( *omegaProfile )( x ), direction.dOmega };
		Tangent const omegaPrime{ omegaProfile->prime( x ), direction.dOmegaPrime };
		Tangent const w{ 0.5*r0*r0, direction.dW };
		Tangent const wPrime{ r0*crossing.prime( x ), direction.dWPrime };
		Tangent const y{ first.y, dy };
		Tangent const h = 0.5*( r*r ) - w;
		Tangent const hPrime = -wPrime;
		std::array<Tangent, maxSpecies> t{}, tPrime{}, nRef{}, nPrime{}, a{}, dens{};
		Tangent d{};
		for ( std::size_t s = 0; s < n; ++s )
		{
			double const z = speciesData[ s ].charge, m = speciesData[ s ].mass;
			t[ s ] = { ( *speciesData[ s ].temperature )( x ), direction.dT[ s ] };
			tPrime[ s ] = { speciesData[ s ].temperature->prime( x ), direction.dTPrime[ s ] };
			nRef[ s ] = { ( *prefactors[ s ] )( x ), dN[ s ] };
			nPrime[ s ] = { prefactors[ s ]->prime( x ), dNPrime[ s ] };
			a[ s ] = ( m*( omega*omega*h ) - z*y )/t[ s ];
			dens[ s ] = nRef[ s ]*exp( a[ s ] );
			d = d + ( z*z )*( dens[ s ]/t[ s ] );
		}
		Tangent dYdOmega{}, dYdH{}, yPsi{};
		for ( std::size_t s = 0; s < n; ++s )
		{
			double const z = speciesData[ s ].charge, m = speciesData[ s ].mass;
			dYdOmega = dYdOmega + ( 2.0*z*m )*( dens[ s ]*omega*h/t[ s ] );
			dYdH = dYdH + ( z*m )*( dens[ s ]*omega*omega/t[ s ] );
		}
		dYdOmega = dYdOmega/d;
		dYdH = dYdH/d;
		yPsi = dYdOmega*omegaPrime + dYdH*hPrime;
		for ( std::size_t s = 0; s < n; ++s )
		{
			double const z = speciesData[ s ].charge;
			Tangent const dYdNs = z*( exp( a[ s ] )/d );
			Tangent const dYdTs = -z*( dens[ s ]*a[ s ]/( t[ s ]*d ) );
			yPsi = yPsi + dYdNs*nPrime[ s ] + dYdTs*tPrime[ s ];
		}
		Tangent const yR = dYdH*r;
		out.dYPsi = yPsi.d;
		out.dYR = yR.d;
		for ( std::size_t s = 0; s < n; ++s )
		{
			double const z = speciesData[ s ].charge, m = speciesData[ s ].mass;
			Tangent const c = Tangent{ z, 0.0 }/t[ s ];
			Tangent const aH = m*( omega*omega/t[ s ] );
			Tangent const aPsi = ( 2.0*m )*( omega*h/t[ s ] )*omegaPrime + aH*hPrime - a[ s ]*tPrime[ s ]/t[ s ] - c*yPsi;
			Tangent const aR = ( aH - c*dYdH )*r;
			out.dA[ s ] = a[ s ].d;
			out.dAPsi[ s ] = aPsi.d;
			out.dAR[ s ] = aR.d;
		}
	}

	double ContentSource::potentialVolts( double radius, double psi ) const
	{
		return potential( radius, psi )/elementaryCharge;
	}

	double ContentSource::density( std::size_t s, double radius, double, double psi ) const
	{
		return NormalisedRotatingSource::density( s, radius, psi );
	}

	void ContentSource::unknownDerivatives( double radius, double, double psi, double *dN, double *dOmega ) const
	{
		double const x = ( psi - boundaryNormalisation() )/span();
		double const scale = currentScale()/span();
		RotatingSource::ProfileSensitivity const p = unnormalised().profileDerivatives( radius, x );
		double const ze = speciesData[ electronIndex ].charge;
		for ( std::size_t b = 0; b < ionIndices.size(); ++b )
		{
			std::size_t const i = ionIndices[ b ];
			double const chain = -speciesData[ i ].charge/ze;
			dN[ 2*b ] = scale*( p.densityValue[ i ] + chain*p.densityValue[ electronIndex ] );
			dN[ 2*b + 1 ] = scale*( p.densitySlope[ i ] + chain*p.densitySlope[ electronIndex ] );
		}
		dOmega[ 0 ] = scale*p.omegaValue;
		dOmega[ 1 ] = scale*p.omegaSlope;
	}

	void ContentSource::unknownDerivativesOfDFdPsi( double radius, double, double psi, double *dN,
	                                                double *dOmega ) const
	{
		double const x = ( psi - boundaryNormalisation() )/span();
		double const scale = currentScale()/( span()*span() );
		std::array<double, RotatingSource::sensitivityOfDFdPsiWidth> const d =
			unnormalised().profileDerivativesOfDFdPsi( radius, x );
		double const ze = speciesData[ electronIndex ].charge;
		std::size_t const e = 6*electronIndex + 3;
		for ( std::size_t b = 0; b < ionIndices.size(); ++b )
		{
			std::size_t const i = ionIndices[ b ];
			std::size_t const at = 6*i + 3;
			double const chain = -speciesData[ i ].charge/ze;
			for ( std::size_t level = 0; level < 3; ++level )
				dN[ 3*b + level ] = scale*( d[ at + level ] + chain*d[ e + level ] );
		}
		std::size_t const omegaAt = 6*maxSpecies;
		for ( std::size_t level = 0; level < 3; ++level )
			dOmega[ level ] = scale*d[ omegaAt + level ];
	}

	void ContentSource::profileTables( std::vector<SplineProfile const *> &out ) const
	{
		out.clear();
		for ( ContentSpecies const &s : speciesData )
		{
			auto const *table = dynamic_cast<SplineProfile const *>( s.temperature.get() );
			if ( table != nullptr && std::find( out.begin(), out.end(), table ) == out.end() )
				out.push_back( table );
		}
	}
}
