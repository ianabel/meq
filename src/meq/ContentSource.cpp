#include "ContentSource.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#include <Eigen/Core>
#include <unsupported/Eigen/AutoDiff>

namespace meq
{
	namespace
	{
		/// The species one point carries on the stack: the rotating source's cap.
		constexpr std::size_t contentSpeciesCapacity = 8;

		/*
		 * THE INPUTS H AND H' READ AT A POINT, for the forward-mode pass
		 * (ContentSource::inputDerivatives(), d2FdPsi2()): the crossing's W,
		 * W', W''; omega's three levels; phi_0's three; phi's value and Psi
		 * slope at the point, at fixed sigma; g g' and its slope; then each
		 * species' T, T', T'', N, N', N''.
		 */
		constexpr int slotW = 0, slotWPrime = 1, slotWCurvature = 2;
		constexpr int slotOmega = 3, slotOmegaPrime = 4, slotOmegaCurvature = 5;
		constexpr int slotPhiMid = 6, slotPhiMidPrime = 7, slotPhiMidCurvature = 8;
		constexpr int slotPhi = 9, slotPhiPsi = 10;
		constexpr int slotGG = 11, slotGGPrime = 12;
		constexpr int slotSpecies = 13;
		constexpr int slotsPerSpecies = 6;
		constexpr int slotT = 0, slotN = 3;
		constexpr int inputWidth = slotSpecies + slotsPerSpecies*static_cast<int>( contentSpeciesCapacity );

		/*
		 * H AND H' FROM THE INPUTS, in any scalar: ContentSource::evaluate()'s
		 * algebra (the block comment above PointState), written once more on
		 * the inputs so a dual reads every one. With h = R^2/2 - W, per
		 * species:
		 *   A  = [ m w^2 h - Z e ( phi - phi_0 ) ]/T
		 *   c  = 2 m w w' h - m w^2 W' + Z e phi_0'
		 *   Q  = N' T + N T' ( 1 - A ) + N c
		 *   At = c/T - A T'/T - Z e phi_Psi/T
		 *   c' = 2 m ( w'^2 + w w'' ) h - 4 m w w' W' - m w^2 W'' + Z e phi_0''
		 *   Qt = N'' T + N' T' + N' T' ( 1 - A ) + N T'' ( 1 - A ) - N T' At + N' c + N c'
		 * H = mu0 R^2 Sum e^A Q + g g', H' = mu0 R^2 Sum e^A ( At Q + Qt ) + ( g g' )'.
		 */
		template <typename S>
		void contentH( double radius, double mu0, std::vector<ContentSpecies> const &species, S const *in, S &total,
		               S &totalPrime )
		{
			using std::exp;
			S const h = 0.5*radius*radius - in[ slotW ];
			S const w = in[ slotOmega ], wp = in[ slotOmegaPrime ], wpp = in[ slotOmegaCurvature ];
			S const &wPrime = in[ slotWPrime ];
			S const &wCurvature = in[ slotWCurvature ];
			S sumQ( 0.0 ), sumT( 0.0 );
			for ( std::size_t s = 0; s < species.size(); ++s )
			{
				double const m = species[ s ].mass;
				double const ze = species[ s ].charge*elementaryCharge;
				S const *const x = in + slotSpecies + slotsPerSpecies*static_cast<int>( s );
				S const &t = x[ slotT ], &tp = x[ slotT + 1 ], &tpp = x[ slotT + 2 ];
				S const &n = x[ slotN ], &np = x[ slotN + 1 ], &npp = x[ slotN + 2 ];
				S const a = ( m*w*w*h - ze*( in[ slotPhi ] - in[ slotPhiMid ] ) )/t;
				S const c = 2.0*m*w*wp*h - m*w*w*wPrime + ze*in[ slotPhiMidPrime ];
				S const q = np*t + n*tp*( 1.0 - a ) + n*c;
				S const at = c/t - a*tp/t - ze*in[ slotPhiPsi ]/t;
				S const cp = 2.0*m*( wp*wp + w*wpp )*h - 4.0*m*w*wp*wPrime - m*w*w*wCurvature
				             + ze*in[ slotPhiMidCurvature ];
				S const qt = npp*t + np*tp + np*tp*( 1.0 - a ) + n*tpp*( 1.0 - a ) - n*tp*at + np*c + n*cp;
				S const e = exp( a );
				sumQ += e*q;
				sumT += e*( at*q + qt );
			}
			double const mu0R2 = mu0*radius*radius;
			total = mu0R2*sumQ + in[ slotGG ];
			totalPrime = mu0R2*sumT + in[ slotGGPrime ];
		}

		/// Barycentric weights of @a nodes[ first, last ].
		void barycentricWeights( std::vector<double> const &nodes, std::size_t first, std::size_t last,
		                         std::vector<double> &out )
		{
			for ( std::size_t j = first; j <= last; ++j )
			{
				double product = 1.0;
				for ( std::size_t k = first; k <= last; ++k )
					if ( k != j )
						product *= nodes[ j ] - nodes[ k ];
				out[ j ] = 1.0/product;
			}
		}

		/// A band profile of width one: the Hermite cubic through @a band's
		/// values and slopes, re-knotted in Psi = 1 - psi_N.
		std::vector<Knot> knotsInPsi( BandProfile const &band, std::size_t component )
		{
			std::size_t const n = band.size();
			std::vector<Knot> knots( n );
			for ( std::size_t i = 0; i < n; ++i )
			{
				std::size_t const from = n - 1 - i;
				knots[ i ] = Knot{ 1.0 - band.x[ from ], band.value[ from*band.width + component ],
				                   -band.derivative[ from*band.width + component ] };
			}
			return knots;
		}

		/// Five-point Gauss-Legendre on [ -1, 1 ]: exact to degree nine.
		constexpr std::array<double, 5> gaussNodes{ -0.906179845938663992797627, -0.538469310105683091036314,
		                                            0.0, 0.538469310105683091036314,
		                                            0.906179845938663992797627 };
		constexpr std::array<double, 5> gaussWeights{ 0.236926885056189087514264, 0.478628670499366468041292,
		                                              0.568888888888888888888889, 0.478628670499366468041292,
		                                              0.236926885056189087514264 };
	}

	// ------------------------------------------------------------------
	// LinePotentialTable
	// ------------------------------------------------------------------

	LinePotentialTable::LinePotentialTable( std::vector<double> sigma,
	                                        std::vector<std::shared_ptr<Profile const>> columns )
		: sigmaNodes( std::move( sigma ) ), profiles( std::move( columns ) )
	{
		if ( sigmaNodes.empty() || sigmaNodes.size() != profiles.size() )
			throw std::invalid_argument( "meq::LinePotentialTable: one column of phi is needed at each sigma node" );
		for ( auto const &column : profiles )
			if ( !column )
				throw std::invalid_argument( "meq::LinePotentialTable: a null column" );
		for ( std::size_t i = 1; i < sigmaNodes.size(); ++i )
			if ( !( sigmaNodes[ i ] > sigmaNodes[ i - 1 ] ) )
				throw std::invalid_argument( "meq::LinePotentialTable: the sigma nodes must be strictly ascending" );
		if ( sigmaNodes.size() == 1 )
		{
			if ( sigmaNodes.front() != 0.0 )
				throw std::invalid_argument( "meq::LinePotentialTable: a single node is the midplane, sigma = 0" );
			uniform = true;
			midplaneNode = 0;
			return;
		}
		auto const zero = std::find( sigmaNodes.begin(), sigmaNodes.end(), 0.0 );
		if ( sigmaNodes.front() != -1.0 || sigmaNodes.back() != 1.0 || zero == sigmaNodes.end() )
			throw std::invalid_argument( "meq::LinePotentialTable: the sigma nodes must hold -1, 0 and 1: "
			                             "each half runs from its throat to the midplane" );
		midplaneNode = static_cast<std::size_t>( zero - sigmaNodes.begin() );
		barycentric.assign( sigmaNodes.size(), 0.0 );
		barycentricWeights( sigmaNodes, 0, midplaneNode, barycentric );
		std::vector<double> upper( sigmaNodes.size(), 0.0 );
		barycentricWeights( sigmaNodes, midplaneNode, sigmaNodes.size() - 1, upper );
		// The midplane node belongs to both halves; each half reads its own
		// weight there, so the upper half's is kept apart.
		for ( std::size_t j = midplaneNode + 1; j < sigmaNodes.size(); ++j )
			barycentric[ j ] = upper[ j ];
		upperMidplaneWeight = upper[ midplaneNode ];
		uniform = std::all_of( profiles.begin(), profiles.end(),
		                       [ & ]( std::shared_ptr<Profile const> const &c ) { return c == profiles.front(); } );
	}

	void LinePotentialTable::weights( double sigma, std::vector<double> &value, std::vector<double> &slope ) const
	{
		std::size_t const n = sigmaNodes.size();
		value.assign( n, 0.0 );
		slope.assign( n, 0.0 );
		if ( n == 1 )
		{
			value[ 0 ] = 1.0;
			return;
		}
		bool const lowerHalf = sigma < 0.0;
		std::size_t const first = lowerHalf ? 0 : midplaneNode;
		std::size_t const last = lowerHalf ? midplaneNode : n - 1;
		auto weightOf = [ & ]( std::size_t j )
		{
			return ( !lowerHalf && j == midplaneNode ) ? upperMidplaneWeight : barycentric[ j ];
		};
		// The Lagrange weights by the barycentric formula, Kronecker on a node.
		bool onNode = false;
		for ( std::size_t i = first; i <= last; ++i )
			if ( sigma == sigmaNodes[ i ] )
			{
				value[ i ] = 1.0;
				onNode = true;
			}
		if ( !onNode )
		{
			double sum = 0.0;
			for ( std::size_t j = first; j <= last; ++j )
			{
				value[ j ] = weightOf( j )/( sigma - sigmaNodes[ j ] );
				sum += value[ j ];
			}
			for ( std::size_t j = first; j <= last; ++j )
				value[ j ] /= sum;
		}
		// THE SLOPES THROUGH THE DIFFERENTIATION MATRIX: p' is a polynomial of
		// one degree less, so its interpolant through ( D p )_i at the nodes is
		// itself, and L_j' = Sum_i L_i D_ij with no cancellation near a node,
		// where the barycentric formula's own derivative loses digits as
		// 1/( sigma - x_i ).
		for ( std::size_t i = first; i <= last; ++i )
		{
			if ( value[ i ] == 0.0 )
				continue;
			double diagonal = 0.0;
			for ( std::size_t j = first; j <= last; ++j )
				if ( j != i )
				{
					double const d = ( weightOf( j )/weightOf( i ) )/( sigmaNodes[ i ] - sigmaNodes[ j ] );
					slope[ j ] += value[ i ]*d;
					diagonal -= d;
				}
			slope[ i ] += value[ i ]*diagonal;
		}
	}

	void LinePotentialTable::at( double psiNormalised, double sigma, double &value, double &dPsi,
	                             double &dSigma ) const
	{
		value = 0.0;
		dPsi = 0.0;
		dSigma = 0.0;
		if ( uniform )
		{
			value = ( *profiles.front() )( psiNormalised );
			dPsi = profiles.front()->prime( psiNormalised );
			return;
		}
		std::vector<double> l, lPrime;
		weights( sigma, l, lPrime );
		for ( std::size_t j = 0; j < sigmaNodes.size(); ++j )
		{
			if ( l[ j ] == 0.0 && lPrime[ j ] == 0.0 )
				continue;
			double const v = ( *profiles[ j ] )( psiNormalised );
			value += l[ j ]*v;
			dPsi += l[ j ]*profiles[ j ]->prime( psiNormalised );
			dSigma += lPrime[ j ]*v;
		}
	}

	void LinePotentialTable::midplane( double psiNormalised, double &value, double &prime,
	                                   double &doublePrime ) const
	{
		Profile const &column = *profiles[ midplaneNode ];
		value = column( psiNormalised );
		prime = column.prime( psiNormalised );
		doublePrime = column.doublePrime( psiNormalised );
	}

	double LinePotentialTable::midplaneThird( double psiNormalised ) const
	{
		return profiles[ midplaneNode ]->thirdPrime( psiNormalised );
	}

	void LinePotentialTable::psiDerivatives( double psiNormalised, double sigma, double out[ 4 ] ) const
	{
		out[ 0 ] = out[ 1 ] = out[ 2 ] = out[ 3 ] = 0.0;
		auto add = [ & ]( Profile const &column, double weight )
		{
			out[ 0 ] += weight*column( psiNormalised );
			out[ 1 ] += weight*column.prime( psiNormalised );
			out[ 2 ] += weight*column.doublePrime( psiNormalised );
			out[ 3 ] += weight*column.thirdPrime( psiNormalised );
		};
		if ( uniform )
		{
			add( *profiles.front(), 1.0 );
			return;
		}
		std::vector<double> l, lPrime;
		weights( sigma, l, lPrime );
		for ( std::size_t j = 0; j < sigmaNodes.size(); ++j )
			if ( l[ j ] != 0.0 )
				add( *profiles[ j ], l[ j ] );
	}

	bool LinePotentialTable::uniformAlongLines() const
	{
		return uniform;
	}

	std::shared_ptr<LinePotentialTable const> linePotentialFromBand( std::vector<double> sigma,
	                                                                 BandProfile const &band,
	                                                                 BandEdgeOptions const &edge )
	{
		if ( band.width != sigma.size() )
			throw std::invalid_argument( "meq::linePotentialFromBand: the band's width is not the sigma node count" );
		BandEdgeExtension const extension( edge, BandEdgeKind::Held );
		BandProfile const extended = extension.extend( band, true );
		std::vector<std::shared_ptr<Profile const>> columns;
		for ( std::size_t c = 0; c < sigma.size(); ++c )
			columns.push_back( std::make_shared<SplineProfile const>( knotsInPsi( extended, c ) ) );
		return std::make_shared<LinePotentialTable const>( std::move( sigma ), std::move( columns ) );
	}

	// ------------------------------------------------------------------
	// ContentRows
	// ------------------------------------------------------------------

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

		/// Ten-point Gauss-Legendre on [ -1, 1 ].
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
	}

	ContentRows::ContentRows( BandProfile const &content, BandEdgeOptions const &edge, int momentDegree )
		: extension( edge, BandEdgeKind::Vanishing ), band( content ), degree( momentDegree )
	{
		if ( momentDegree < 0 )
			throw std::invalid_argument( "meq::ContentRows: the Legendre weights' degree is at least 0" );
		if ( band.width != 1 )
			throw std::invalid_argument( "meq::ContentRows: a content is one number a knot" );
		band.check( "meq::ContentRows" );
		std::size_t const nb = band.size();
		unknowns = 2*nb;

		// The extended profile's knots, from the content itself, whose sign the
		// vanishing map checks.
		BandProfile const extended = extension.extend( band );
		knotsInPsi = meq::knotsInPsi( extended, 0 );
		shape = std::make_shared<SplineProfile const>( knotsInPsi );
		std::size_t const profileEntries = 2*knotsInPsi.size();
		entryMap.assign( profileEntries, {} );

		// Each band entry's image: the map is linear, so a unit vector's
		// extension is its column.
		BandProfile unit = band;
		for ( std::size_t k = 0; k < unknowns; ++k )
		{
			std::fill( unit.value.begin(), unit.value.end(), 0.0 );
			std::fill( unit.derivative.begin(), unit.derivative.end(), 0.0 );
			if ( k % 2 == 0 )
				unit.value[ k/2 ] = 1.0;
			else
				unit.derivative[ k/2 ] = 1.0;
			std::vector<Knot> const image = meq::knotsInPsi( extension.apply( unit ), 0 );
			if ( image.size() != knotsInPsi.size() )
				throw std::logic_error( "meq::ContentRows: the extension's knots moved with the data" );
			for ( std::size_t i = 0; i < image.size(); ++i )
			{
				if ( image[ i ].value != 0.0 )
					entryMap[ 2*i ].emplace_back( k, image[ i ].value );
				if ( image[ i ].derivative != 0.0 )
					entryMap[ 2*i + 1 ].emplace_back( k, image[ i ].derivative );
			}
		}
		rhs = momentsOf( band );

		/*
		 * M = Sum_m mu_m G^m. W is the q-weighted least-squares Legendre fit
		 * to the moments, Sum_n c_n P_n with Sum_n Q_mn c_n = mu_m and
		 * Q_mn = int q P_m P_n dPsi, so that no 1/q amplifies its error near a
		 * label; then M_jk = int l_j l_k W dPsi = Sum_n c_n H^n_jk, H^n_jk =
		 * int l_j l_k P_n dPsi, and G^m = Sum_n ( Q^-1 )_nm H^n.
		 */
		std::size_t const k = unknowns;
		std::size_t const count = momentCount();
		std::vector<double> p( count ), dp( count );
		std::vector<double> h( count*k*k, 0.0 );
		std::vector<std::size_t> index;
		std::vector<double> value, slope;
		for ( std::size_t i = 0; i + 1 < knotsInPsi.size(); ++i )
		{
			double const a = knotsInPsi[ i ].psi;
			double const b = knotsInPsi[ i + 1 ].psi;
			// Each knot interval split in four, ten Gauss points on each:
			// l_j l_k P_n is a polynomial there, of degree 6 + n.
			for ( int part = 0; part < 4; ++part )
			{
				double const from = a + ( b - a )*part/4.0;
				double const to = a + ( b - a )*( part + 1 )/4.0;
				double const half = 0.5*( to - from );
				for ( std::size_t g = 0; g < fineNodes.size(); ++g )
				{
					double const x = 0.5*( from + to ) + half*fineNodes[ g ];
					basisAt( x, index, value, slope );
					legendre( 2.0*x - 1.0, degree, p.data(), dp.data() );
					for ( std::size_t n = 0; n < count; ++n )
					{
						double const w = half*fineWeights[ g ]*p[ n ];
						double *const hn = h.data() + n*k*k;
						for ( std::size_t r = 0; r < index.size(); ++r )
							for ( std::size_t c = 0; c < index.size(); ++c )
								hn[ index[ r ]*k + index[ c ] ] += w*value[ r ]*value[ c ];
					}
				}
			}
		}
		// Q, on [ 0, 1 ] in 64 parts: q P_m P_n is a polynomial of degree
		// 2 degree + 4.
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
		// G^m = Sum_n ( Q^-1 )_nm H^n: Q's columns solved for each unit moment.
		legendreMatrices.assign( count*k*k, 0.0 );
		for ( std::size_t m = 0; m < count; ++m )
		{
			std::vector<double> unit( count, 0.0 ), c;
			unit[ m ] = 1.0;
			solve( q, unit, c );
			double *const gm = legendreMatrices.data() + m*k*k;
			for ( std::size_t n = 0; n < count; ++n )
			{
				double const *const hn = h.data() + n*k*k;
				for ( std::size_t e = 0; e < k*k; ++e )
					gm[ e ] += c[ n ]*hn[ e ];
			}
		}
	}

	void ContentRows::momentWeightsAt( double psiNormalised, double *value, double *slope ) const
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

	std::vector<double> ContentRows::matrix( std::vector<double> const &moments ) const
	{
		std::size_t const k = unknowns;
		if ( moments.size() != momentCount() )
			throw std::invalid_argument( "meq::ContentRows::matrix: one moment a Legendre weight" );
		std::vector<double> m( k*k, 0.0 );
		for ( std::size_t i = 0; i < moments.size(); ++i )
		{
			double const *const gm = legendreMatrices.data() + i*k*k;
			for ( std::size_t e = 0; e < k*k; ++e )
				m[ e ] += moments[ i ]*gm[ e ];
		}
		return m;
	}

	std::vector<double> ContentRows::momentColumns( std::vector<double> const &n ) const
	{
		std::size_t const k = unknowns;
		std::size_t const count = momentCount();
		std::vector<double> out( k*count, 0.0 );
		for ( std::size_t m = 0; m < count; ++m )
		{
			double const *const gm = legendreMatrices.data() + m*k*k;
			for ( std::size_t j = 0; j < k; ++j )
			{
				double total = 0.0;
				for ( std::size_t i = 0; i < k; ++i )
					total += gm[ j*k + i ]*n[ i ];
				out[ j*count + m ] = total;
			}
		}
		return out;
	}

	void ContentRows::basisAt( double psiNormalised, std::vector<std::size_t> &index,
	                           std::vector<double> &value, std::vector<double> &slope,
	                           std::vector<double> *curvature ) const
	{
		index.clear();
		value.clear();
		slope.clear();
		if ( curvature != nullptr )
			curvature->clear();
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
		shape->tableWeights( psiNormalised, *shape, 1.0, 1.0, weights );
		for ( std::size_t w = 0; w < weights.size(); ++w )
			for ( auto const &term : entryMap[ weights[ w ].entry ] )
			{
				std::size_t const position = positionOf( term.first );
				value[ position ] += weights[ w ].value*term.second;
				slope[ position ] += weights[ w ].slope*term.second;
			}
		if ( curvature == nullptr )
			return;
		// The third level: each weight's value + slope is d( l'' )/d( entry ).
		weights.clear();
		shape->curvatureWeights( psiNormalised, *shape, 1.0, weights );
		for ( std::size_t w = 0; w < weights.size(); ++w )
			for ( auto const &term : entryMap[ weights[ w ].entry ] )
			{
				std::size_t const position = positionOf( term.first );
				( *curvature )[ position ] += ( weights[ w ].value + weights[ w ].slope )*term.second;
			}
	}

	std::shared_ptr<SplineProfile const> ContentRows::prefactor( std::vector<double> const &n ) const
	{
		if ( n.size() != unknowns )
			throw std::invalid_argument( "meq::ContentRows::prefactor: one entry is needed per unknown" );
		std::vector<Knot> knots = knotsInPsi;
		for ( std::size_t i = 0; i < knots.size(); ++i )
		{
			double v = 0.0, d = 0.0;
			for ( auto const &term : entryMap[ 2*i ] )
				v += term.second*n[ term.first ];
			for ( auto const &term : entryMap[ 2*i + 1 ] )
				d += term.second*n[ term.first ];
			knots[ i ].value = v;
			knots[ i ].derivative = d;
		}
		return std::make_shared<SplineProfile const>( std::move( knots ) );
	}

	std::vector<double> ContentRows::momentsOf( BandProfile const &content ) const
	{
		SplineProfile const profile( meq::knotsInPsi( extension.apply( content ), 0 ) );
		std::vector<double> out( unknowns, 0.0 );
		std::vector<std::size_t> index;
		std::vector<double> value, slope;
		for ( std::size_t i = 0; i + 1 < knotsInPsi.size(); ++i )
		{
			double const a = knotsInPsi[ i ].psi;
			double const b = knotsInPsi[ i + 1 ].psi;
			double const half = 0.5*( b - a );
			for ( std::size_t q = 0; q < gaussNodes.size(); ++q )
			{
				double const at = 0.5*( a + b ) + half*gaussNodes[ q ];
				double const weight = half*gaussWeights[ q ]*profile( at );
				basisAt( at, index, value, slope );
				for ( std::size_t j = 0; j < index.size(); ++j )
					out[ index[ j ] ] += weight*value[ j ];
			}
		}
		return out;
	}

	std::vector<double> ContentRows::moments( BandProfile const &contentDirection ) const
	{
		if ( contentDirection.size() != band.size() || contentDirection.width != 1 )
			throw std::invalid_argument( "meq::ContentRows::moments: a direction is on the content's own knots" );
		return momentsOf( contentDirection );
	}

	void ContentRows::solve( std::vector<double> const &matrix, std::vector<double> const &rhs,
	                         std::vector<double> &n )
	{
		std::size_t const size = rhs.size();
		if ( matrix.size() != size*size )
			throw std::invalid_argument( "meq::ContentRows::solve: the matrix is not square in the moments' count" );
		std::vector<double> l( matrix );
		for ( std::size_t j = 0; j < size; ++j )
		{
			double diagonal = l[ j*size + j ];
			for ( std::size_t k = 0; k < j; ++k )
				diagonal -= l[ j*size + k ]*l[ j*size + k ];
			if ( !( diagonal > 0.0 ) )
				throw std::runtime_error( "meq::ContentRows::solve: the content rows' matrix is not positive "
				                          "definite at pivot " + std::to_string( j ) + " of " + std::to_string( size )
				                          + ": a basis function the plasma does not reach" );
			double const root = std::sqrt( diagonal );
			l[ j*size + j ] = root;
			for ( std::size_t i = j + 1; i < size; ++i )
			{
				double s = l[ i*size + j ];
				for ( std::size_t k = 0; k < j; ++k )
					s -= l[ i*size + k ]*l[ j*size + k ];
				l[ i*size + j ] = s/root;
			}
		}
		n.assign( size, 0.0 );
		for ( std::size_t i = 0; i < size; ++i )
		{
			double s = rhs[ i ];
			for ( std::size_t k = 0; k < i; ++k )
				s -= l[ i*size + k ]*n[ k ];
			n[ i ] = s/l[ i*size + i ];
		}
		for ( std::size_t i = size; i-- > 0; )
		{
			double s = n[ i ];
			for ( std::size_t k = i + 1; k < size; ++k )
				s -= l[ k*size + i ]*n[ k ];
			n[ i ] = s/l[ i*size + i ];
		}
	}

	// ------------------------------------------------------------------
	// ContentSource
	// ------------------------------------------------------------------

	/*
	 * ONE POINT, ALL SPECIES. Per species, with primes in Psi, h = R^2/2 - W:
	 *
	 *   A  = [ m w^2 h - Z e ( phi - phi_0 ) ]/T
	 *   c  = 2 m w w' h - m w^2 W' + Z e phi_0'          d( m w^2 h + Z e phi_0 )/dPsi at fixed R
	 *   Q  = N' T + N T' ( 1 - A ) + N c                 e^-A dp/dPsi at fixed R and phi
	 *   At = c/T - A T'/T - Z e phi_Psi/T                dA/dPsi at fixed ( R, z ): phi at fixed sigma
	 *   Qt = N'' T + N' T' + N' T' ( 1 - A ) + N T'' ( 1 - A ) - N T' At + N' c + N c'
	 *   c' = 2 m ( w'^2 + w w'' ) h - 4 m w w' W' - m w^2 W'' + Z e phi_0''
	 *
	 * H = mu0 R^2 Sum e^A Q + g g', H' = mu0 R^2 Sum e^A ( At Q + Qt ) + ( g g' )',
	 * and F = S H/span, dF/dpsi = S H'/span^2.
	 */
	struct ContentSource::PointState
	{
		std::size_t count = 0;
		double h = 0.0;
		double total = 0.0;
		double totalPrime = 0.0;
		double dHdR = 0.0;
		double dHdZ = 0.0;
		std::array<double, contentSpeciesCapacity> eA{}, exponentValue{}, exponentTotal{}, reduced{}, prefactorValue{}, temperature{}, temperaturePrime{}, c{}, mw2{}, mww{};
		double phiPoint = 0.0, phiSigma = 0.0;
	};

	ContentSource::ContentSource( std::vector<ContentSpecies> species, std::shared_ptr<Profile const> omega,
	                              std::shared_ptr<Profile const> ggPrime,
	                              std::shared_ptr<LinePotentialTable const> potential,
	                              std::shared_ptr<LineCoordinateMap const> lines, double psiAxis, double mu0 )
		: speciesData( std::move( species ) ), omegaProfile( std::move( omega ) ),
		  ggPrimeProfile( std::move( ggPrime ) ), potentialTable( std::move( potential ) ),
		  lineMap( std::move( lines ) ), permeability( mu0 )
	{
		if ( speciesData.empty() || speciesData.size() > contentSpeciesCapacity )
			throw std::invalid_argument( "meq::ContentSource: between one and "
			                             + std::to_string( contentSpeciesCapacity ) + " species" );
		for ( ContentSpecies const &s : speciesData )
		{
			if ( !s.temperature )
				throw std::invalid_argument( "meq::ContentSource: species \"" + s.name + "\" has no temperature" );
			if ( !( s.mass > 0.0 ) || !std::isfinite( s.mass ) )
				throw std::invalid_argument( "meq::ContentSource: species \"" + s.name + "\" needs a positive mass" );
			if ( s.charge == 0.0 || !std::isfinite( s.charge ) )
				throw std::invalid_argument( "meq::ContentSource: species \"" + s.name + "\" needs a non-zero charge" );
		}
		if ( !potentialTable )
			throw std::invalid_argument( "meq::ContentSource: no potential; a uniform zero is one sigma node at 0" );
		if ( !potentialTable->uniformAlongLines() && !lineMap )
			throw std::invalid_argument( "meq::ContentSource: phi varies along the lines and there is no line "
			                             "map to read each point's sigma from" );
		if ( !( mu0 > 0.0 ) )
			throw std::invalid_argument( "meq::ContentSource: mu0 must be positive" );
		setNormalisation( psiAxis );
	}

	void ContentSource::setPotential( std::shared_ptr<LinePotentialTable const> potential )
	{
		if ( !potential )
			throw std::invalid_argument( "meq::ContentSource::setPotential: no potential" );
		if ( !potential->uniformAlongLines() && !lineMap )
			throw std::invalid_argument( "meq::ContentSource::setPotential: phi varies along the lines and there "
			                             "is no line map to read each point's sigma from" );
		potentialTable = std::move( potential );
	}

	void ContentSource::setLineMap( std::shared_ptr<LineCoordinateMap const> lines )
	{
		if ( !lines && !potentialTable->uniformAlongLines() )
			throw std::invalid_argument( "meq::ContentSource::setLineMap: phi varies along the lines and needs a map" );
		lineMap = std::move( lines );
	}

	double ContentSource::sigmaAt( double radius, double z, double psiNormalised ) const
	{
		if ( !lineMap )
			return 0.0;
		double sigma = 0.0, dR = 0.0, dZ = 0.0;
		lineMap->at( radius, z, psiNormalised, sigma, dR, dZ );
		return sigma;
	}

	void ContentSource::setPrefactors( std::vector<std::shared_ptr<Profile const>> prefactors )
	{
		if ( prefactors.size() != speciesData.size() )
			throw std::invalid_argument( "meq::ContentSource::setPrefactors: one N_s is needed per species" );
		for ( auto const &p : prefactors )
			if ( !p )
				throw std::invalid_argument( "meq::ContentSource::setPrefactors: a null N_s" );
		prefactorProfiles = std::move( prefactors );
	}

	void ContentSource::evaluate( double radius, double z, double psiNormalised, PointState &out,
	                              bool wantSlope, double const *givenSigma ) const
	{
		if ( prefactorProfiles.empty() )
			throw std::logic_error( "meq::ContentSource: no N_s yet; the solver's content rows install them "
			                        "before the first residual" );
		if ( !crossingProfile )
			throw std::logic_error( "meq::ContentSource: no midplane crossing yet; the bordered gauge installs it "
			                        "before the first residual" );
		double const x = psiNormalised;
		double const r0 = ( *crossingProfile )( x );
		double const r0p = crossingProfile->prime( x );
		double const r0pp = crossingProfile->doublePrime( x );
		double const halfSquare = 0.5*r0*r0;
		double const halfSquarePrime = r0*r0p;
		double const halfSquareCurvature = r0p*r0p + r0*r0pp;
		double const w = omegaProfile ? ( *omegaProfile )( x ) : 0.0;
		double const wp = omegaProfile ? omegaProfile->prime( x ) : 0.0;
		double const wpp = omegaProfile ? omegaProfile->doublePrime( x ) : 0.0;

		double phi0 = 0.0, phi0p = 0.0, phi0pp = 0.0;
		potentialTable->midplane( x, phi0, phi0p, phi0pp );
		double phi = phi0, phiPsi = phi0p, phiSigma = 0.0;
		double sigmaR = 0.0, sigmaZ = 0.0;
		if ( !potentialTable->uniformAlongLines() )
		{
			double sigma = 0.0;
			if ( givenSigma != nullptr )
				sigma = *givenSigma;
			else
				lineMap->at( radius, z, x, sigma, sigmaR, sigmaZ );
			potentialTable->at( x, sigma, phi, phiPsi, phiSigma );
		}

		double const h = 0.5*radius*radius - halfSquare;
		double const mu0R2 = permeability*radius*radius;
		out.count = speciesData.size();
		out.h = h;
		out.phiPoint = phi;
		out.phiSigma = phiSigma;
		double sumQ = 0.0, sumT = 0.0, sumR = 0.0, sumZ = 0.0;
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
		{
			ContentSpecies const &sp = speciesData[ s ];
			double const m = sp.mass;
			double const ze = sp.charge*elementaryCharge;
			double const temperature = ( *sp.temperature )( x );
			double const temperaturePrime = sp.temperature->prime( x );
			double const temperatureCurvature = sp.temperature->doublePrime( x );
			if ( !( temperature > 0.0 ) )
				throw std::runtime_error( "meq::ContentSource: species \"" + sp.name + "\" has a non-positive "
				                          "temperature at Psi = " + std::to_string( x ) );
			Profile const &prefactorProfile = *prefactorProfiles[ s ];
			double const prefactorValue = prefactorProfile( x );
			double const prefactorSlope = prefactorProfile.prime( x );
			double const prefactorCurvature = prefactorProfile.doublePrime( x );

			double const exponentValue = ( m*w*w*h - ze*( phi - phi0 ) )/temperature;
			double const c = 2.0*m*w*wp*h - m*w*w*halfSquarePrime + ze*phi0p;
			double const reduced = prefactorSlope*temperature + prefactorValue*temperaturePrime*( 1.0 - exponentValue ) + prefactorValue*c;
			double const exponentTotal = c/temperature - exponentValue*temperaturePrime/temperature - ze*phiPsi/temperature;
			double const cp = 2.0*m*( wp*wp + w*wpp )*h - 4.0*m*w*wp*halfSquarePrime - m*w*w*halfSquareCurvature + ze*phi0pp;
			double const reducedTotal = prefactorCurvature*temperature + prefactorSlope*temperaturePrime + prefactorSlope*temperaturePrime*( 1.0 - exponentValue ) + prefactorValue*temperatureCurvature*( 1.0 - exponentValue ) - prefactorValue*temperaturePrime*exponentTotal + prefactorSlope*c + prefactorValue*cp;
			double const eA = std::exp( exponentValue );

			out.eA[ s ] = eA;
			out.exponentValue[ s ] = exponentValue;
			out.exponentTotal[ s ] = exponentTotal;
			out.reduced[ s ] = reduced;
			out.prefactorValue[ s ] = prefactorValue;
			out.temperature[ s ] = temperature;
			out.temperaturePrime[ s ] = temperaturePrime;
			out.c[ s ] = c;
			out.mw2[ s ] = m*w*w;
			out.mww[ s ] = m*w*wp;
			sumQ += eA*reduced;
			sumT += eA*( exponentTotal*reduced + reducedTotal );
			if ( wantSlope )
			{
				double const aR = ( m*w*w*radius - ze*phiSigma*sigmaR )/temperature;
				double const aZ = -ze*phiSigma*sigmaZ/temperature;
				double const qR = -prefactorValue*temperaturePrime*aR + prefactorValue*2.0*m*w*wp*radius;
				double const qZ = -prefactorValue*temperaturePrime*aZ;
				sumR += eA*( aR*reduced + qR );
				sumZ += eA*( aZ*reduced + qZ );
			}
		}
		double const gg = ggPrimeProfile ? ( *ggPrimeProfile )( x ) : 0.0;
		double const ggp = ggPrimeProfile ? ggPrimeProfile->prime( x ) : 0.0;
		out.total = mu0R2*sumQ + gg;
		out.totalPrime = mu0R2*sumT + ggp;
		if ( wantSlope )
		{
			out.dHdR = 2.0*permeability*radius*sumQ + mu0R2*sumR;
			out.dHdZ = mu0R2*sumZ;
		}
	}

	void ContentSource::exponent( std::size_t s, double radius, double z, double psiNormalised, double &a,
	                              double &dAdPsi, double &dAdW ) const
	{
		if ( !crossingProfile )
			throw std::logic_error( "meq::ContentSource::exponent: no midplane crossing yet" );
		ContentSpecies const &sp = speciesData.at( s );
		double const x = psiNormalised;
		double const r0 = ( *crossingProfile )( x );
		double const halfSquare = 0.5*r0*r0;
		double const halfSquarePrime = r0*crossingProfile->prime( x );
		double const w = omegaProfile ? ( *omegaProfile )( x ) : 0.0;
		double const wp = omegaProfile ? omegaProfile->prime( x ) : 0.0;
		double phi0 = 0.0, phi0p = 0.0, phi0pp = 0.0;
		potentialTable->midplane( x, phi0, phi0p, phi0pp );
		double phi = phi0, phiPsi = phi0p, phiSigma = 0.0;
		if ( !potentialTable->uniformAlongLines() )
		{
			double sigma = 0.0, sigmaR = 0.0, sigmaZ = 0.0;
			lineMap->at( radius, z, x, sigma, sigmaR, sigmaZ );
			potentialTable->at( x, sigma, phi, phiPsi, phiSigma );
		}
		double const m = sp.mass;
		double const ze = sp.charge*elementaryCharge;
		double const temperature = ( *sp.temperature )( x );
		double const temperaturePrime = sp.temperature->prime( x );
		double const h = 0.5*radius*radius - halfSquare;
		a = ( m*w*w*h - ze*( phi - phi0 ) )/temperature;
		double const c = 2.0*m*w*wp*h - m*w*w*halfSquarePrime + ze*phi0p;
		dAdPsi = c/temperature - a*temperaturePrime/temperature - ze*phiPsi/temperature;
		dAdW = -m*w*w/temperature;
	}

	void ContentSource::exponentSlopes( std::size_t s, double radius, double z, double psiNormalised, double &dAdR,
	                                    double &dAdZ ) const
	{
		ContentSpecies const &sp = speciesData.at( s );
		double const x = psiNormalised;
		double const w = omegaProfile ? ( *omegaProfile )( x ) : 0.0;
		double const temperature = ( *sp.temperature )( x );
		double const ze = sp.charge*elementaryCharge;
		double phiSigma = 0.0, sigmaR = 0.0, sigmaZ = 0.0;
		if ( !potentialTable->uniformAlongLines() )
		{
			double sigma = 0.0, phi = 0.0, phiPsi = 0.0;
			lineMap->at( radius, z, x, sigma, sigmaR, sigmaZ );
			potentialTable->at( x, sigma, phi, phiPsi, phiSigma );
		}
		dAdR = ( sp.mass*w*w*radius - ze*phiSigma*sigmaR )/temperature;
		dAdZ = -ze*phiSigma*sigmaZ/temperature;
	}

	double ContentSource::density( std::size_t s, double radius, double z, double psi ) const
	{
		double const x = ( psi - psiBoundaryValue )/span();
		double a = 0.0, dA = 0.0, dW = 0.0;
		exponent( s, radius, z, x, a, dA, dW );
		return prefactor( s )( x )*std::exp( a );
	}

	void ContentSource::prefactorDerivatives( std::size_t s, double radius, double z, double psi, double &dFdN,
	                                          double &dFdNPrime ) const
	{
		PointState p;
		evaluate( radius, z, ( psi - psiBoundaryValue )/span(), p, false );
		double const scale = currentScale()*permeability*radius*radius/span();
		dFdN = scale*p.eA.at( s )*( p.temperaturePrime[ s ]*( 1.0 - p.exponentValue[ s ] ) + p.c[ s ] );
		dFdNPrime = scale*p.eA[ s ]*p.temperature[ s ];
	}

	double ContentSource::potentialDerivative( double radius, double z, double psi,
	                                           LinePotentialTable const &direction ) const
	{
		double const x = ( psi - psiBoundaryValue )/span();
		PointState p;
		evaluate( radius, z, x, p, false );
		double d0 = 0.0, d0p = 0.0, d0pp = 0.0;
		direction.midplane( x, d0, d0p, d0pp );
		double dp = d0;
		if ( !direction.uniformAlongLines() || !potentialTable->uniformAlongLines() )
		{
			if ( !lineMap )
				throw std::logic_error( "meq::ContentSource::potentialDerivative: a direction varying along "
				                        "the lines needs a line map" );
			double sigma = 0.0, sR = 0.0, sZ = 0.0, dPsi = 0.0, dSigma = 0.0;
			lineMap->at( radius, z, x, sigma, sR, sZ );
			direction.at( x, sigma, dp, dPsi, dSigma );
		}
		double sum = 0.0;
		for ( std::size_t s = 0; s < p.count; ++s )
		{
			double const ze = speciesData[ s ].charge*elementaryCharge;
			double const dA = ze*( d0 - dp )/p.temperature[ s ];
			sum += p.eA[ s ]*( ( p.reduced[ s ] - p.prefactorValue[ s ]*p.temperaturePrime[ s ] )*dA + p.prefactorValue[ s ]*ze*d0p );
		}
		return currentScale()*permeability*radius*radius*sum/span();
	}

	double ContentSource::halfArcDerivative( double radius, double z, double psi, double const *givenSigma ) const
	{
		// s moves phi at the point alone: dA = -Z e phi_s ds/T, and F's
		// algebra is potentialDerivative()'s with the midplane held.
		double const x = ( psi - psiBoundaryValue )/span();
		PointState p;
		evaluate( radius, z, x, p, false, givenSigma );
		if ( p.phiSigma == 0.0 )
			return 0.0;
		double sum = 0.0;
		for ( std::size_t s = 0; s < p.count; ++s )
		{
			double const ze = speciesData[ s ].charge*elementaryCharge;
			double const dA = -ze*p.phiSigma/p.temperature[ s ];
			sum += p.eA[ s ]*( p.reduced[ s ] - p.prefactorValue[ s ]*p.temperaturePrime[ s ] )*dA;
		}
		return currentScale()*permeability*radius*radius*sum/span();
	}

	double ContentSource::exponentHalfArcSlope( std::size_t s, double radius, double z, double psiNormalised ) const
	{
		if ( potentialTable->uniformAlongLines() )
			return 0.0;
		double sigma = 0.0, sigmaR = 0.0, sigmaZ = 0.0, phi = 0.0, phiPsi = 0.0, phiSigma = 0.0;
		lineMap->at( radius, z, psiNormalised, sigma, sigmaR, sigmaZ );
		potentialTable->at( psiNormalised, sigma, phi, phiPsi, phiSigma );
		ContentSpecies const &sp = speciesData.at( s );
		return -sp.charge*elementaryCharge*phiSigma/( *sp.temperature )( psiNormalised );
	}

	void ContentSource::readAtHalfArc( double radius, double z, double psi, double sigma, HalfArcReading &out ) const
	{
		double const sp = span();
		double const x = ( psi - psiBoundaryValue )/sp;
		double const scale = currentScale();
		PointState p;
		evaluate( radius, z, x, p, true, &sigma );
		out.value = scale*p.total/sp;
		out.dFdR = scale*p.dHdR/sp;
		out.dFdZ = scale*p.dHdZ/sp;
		out.dFdPsi = scale*p.totalPrime/( sp*sp );
		out.dFdAxis = -scale*( p.totalPrime*x + p.total )/( sp*sp );
		out.dFdBoundary = scale*( p.totalPrime*( x - 1.0 ) + p.total )/( sp*sp );
		double const r2 = scale*permeability*radius*radius/sp;
		double sumW = 0.0, sumWPrime = 0.0, sumS = 0.0;
		out.dFdN.assign( p.count, 0.0 );
		out.dFdNPrime.assign( p.count, 0.0 );
		for ( std::size_t s = 0; s < p.count; ++s )
		{
			double const aW = -p.mw2[ s ]/p.temperature[ s ];
			double const qW = -p.prefactorValue[ s ]*p.temperaturePrime[ s ]*aW - 2.0*p.prefactorValue[ s ]*p.mww[ s ];
			sumW += p.eA[ s ]*( aW*p.reduced[ s ] + qW );
			sumWPrime += -p.eA[ s ]*p.prefactorValue[ s ]*p.mw2[ s ];
			double const ze = speciesData[ s ].charge*elementaryCharge;
			double const dA = -ze*p.phiSigma/p.temperature[ s ];
			sumS += p.eA[ s ]*( p.reduced[ s ] - p.prefactorValue[ s ]*p.temperaturePrime[ s ] )*dA;
			out.dFdN[ s ] = r2*p.eA[ s ]*( p.temperaturePrime[ s ]*( 1.0 - p.exponentValue[ s ] ) + p.c[ s ] );
			out.dFdNPrime[ s ] = r2*p.eA[ s ]*p.temperature[ s ];
		}
		out.dFdW = r2*sumW;
		out.dFdWPrime = r2*sumWPrime;
		out.dFdS = r2*sumS;
	}

	double ContentSource::f( double radius, double z, double psi ) const
	{
		if ( !insidePlasma( radius, z, psi ) )
			return 0.0;
		return ContentSource::fInsidePlasma( radius, z, psi );
	}

	double ContentSource::dFdPsi( double radius, double z, double psi ) const
	{
		if ( !insidePlasma( radius, z, psi ) )
			return 0.0;
		return ContentSource::dFdPsiInsidePlasma( radius, z, psi );
	}

	bool ContentSource::admitsCutEdge() const
	{
		return true;
	}

	double ContentSource::fInsidePlasma( double radius, double z, double psi ) const
	{
		PointState p;
		evaluate( radius, z, ( psi - psiBoundaryValue )/span(), p, false );
		return currentScale()*p.total/span();
	}

	double ContentSource::dFdPsiInsidePlasma( double radius, double z, double psi ) const
	{
		PointState p;
		evaluate( radius, z, ( psi - psiBoundaryValue )/span(), p, false );
		double const sp = span();
		return currentScale()*p.totalPrime/( sp*sp );
	}

	void ContentSource::fInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR,
	                                         double &dFdZ ) const
	{
		PointState p;
		evaluate( radius, z, ( psi - psiBoundaryValue )/span(), p, true );
		dFdR = currentScale()*p.dHdR/span();
		dFdZ = currentScale()*p.dHdZ/span();
	}

	bool ContentSource::normalisationDerivatives( double radius, double z, double psi, double &dFdAxis,
	                                              double &dFdBoundary ) const
	{
		if ( !insidePlasma( radius, z, psi ) )
		{
			dFdAxis = 0.0;
			dFdBoundary = 0.0;
			return true;
		}
		ContentSource::normalisationDerivativesInsidePlasma( radius, z, psi, dFdAxis, dFdBoundary );
		return true;
	}

	void ContentSource::normalisationDerivativesInsidePlasma( double radius, double z, double psi,
	                                                          double &dFdAxis, double &dFdBoundary ) const
	{
		// F = S H( Psi )/span, H reading the labels only through Psi at fixed
		// ( R, z ): NormalisedMHDSource's algebra under g -> H.
		double const sp = span();
		double const x = ( psi - psiBoundaryValue )/sp;
		PointState p;
		evaluate( radius, z, x, p, false );
		dFdAxis = -currentScale()*( p.totalPrime*x + p.total )/( sp*sp );
		dFdBoundary = currentScale()*( p.totalPrime*( x - 1.0 ) + p.total )/( sp*sp );
	}

	void ContentSource::setNormalisation( double psiAxis, double psiBoundary )
	{
		if ( !std::isfinite( psiAxis ) || !std::isfinite( psiBoundary ) || psiAxis == psiBoundary )
			throw std::invalid_argument( "meq::ContentSource::setNormalisation: the labels must be finite and "
			                             "must differ" );
		psiAxisValue = psiAxis;
		psiBoundaryValue = psiBoundary;
	}

	double ContentSource::normalisation() const
	{
		return psiAxisValue;
	}

	double ContentSource::boundaryNormalisation() const
	{
		return psiBoundaryValue;
	}

	bool ContentSource::readsMidplane() const
	{
		return true;
	}

	void ContentSource::setMidplaneCrossing( std::shared_ptr<Profile const> crossing )
	{
		if ( !crossing )
			throw std::invalid_argument( "meq::ContentSource::setMidplaneCrossing: a null crossing" );
		crossingProfile = std::move( crossing );
	}

	bool ContentSource::crossingDerivatives( double radius, double z, double psi, double &dFdW,
	                                         double &dFdWPrime ) const
	{
		dFdW = 0.0;
		dFdWPrime = 0.0;
		if ( !insidePlasma( radius, z, psi ) )
			return true;
		return ContentSource::crossingDerivativesInsidePlasma( radius, z, psi, dFdW, dFdWPrime );
	}

	bool ContentSource::crossingDerivativesInsidePlasma( double radius, double z, double psi, double &dFdW,
	                                                     double &dFdWPrime ) const
	{
		// W enters A through h = R^2/2 - W and c through h and W'.
		PointState p;
		evaluate( radius, z, ( psi - psiBoundaryValue )/span(), p, false );
		double sumW = 0.0, sumWPrime = 0.0;
		for ( std::size_t s = 0; s < p.count; ++s )
		{
			double const aW = -p.mw2[ s ]/p.temperature[ s ];
			double const qW = -p.prefactorValue[ s ]*p.temperaturePrime[ s ]*aW - 2.0*p.prefactorValue[ s ]*p.mww[ s ];
			sumW += p.eA[ s ]*( aW*p.reduced[ s ] + qW );
			sumWPrime += -p.eA[ s ]*p.prefactorValue[ s ]*p.mw2[ s ];
		}
		double const scale = currentScale()*permeability*radius*radius/span();
		dFdW = scale*sumW;
		dFdWPrime = scale*sumWPrime;
		return true;
	}
	// ---- dF/dpsi's own derivatives ----

	void ContentSource::sampleInputs( double radius, double z, double psiNormalised, double *value,
	                                  double *slope ) const
	{
		if ( prefactorProfiles.empty() )
			throw std::logic_error( "meq::ContentSource: no N_s yet; the solver's content rows install them "
			                        "before the first residual" );
		if ( !crossingProfile )
			throw std::logic_error( "meq::ContentSource: no midplane crossing yet; the bordered gauge installs it "
			                        "before the first residual" );
		double const x = psiNormalised;
		std::fill( value, value + inputWidth, 0.0 );
		if ( slope != nullptr )
			std::fill( slope, slope + inputWidth, 0.0 );
		// A profile's levels into consecutive slots from @a at, @a count of
		// them; with the slopes, each slot's next level.
		auto levels = [ & ]( Profile const &p, int at, int count )
		{
			double v[ 4 ] = { p( x ), p.prime( x ), count > 2 || slope ? p.doublePrime( x ) : 0.0, 0.0 };
			if ( slope != nullptr && count > 2 )
				v[ 3 ] = p.thirdPrime( x );
			for ( int i = 0; i < count; ++i )
			{
				value[ at + i ] = v[ i ];
				if ( slope != nullptr )
					slope[ at + i ] = v[ i + 1 ];
			}
		};
		// W = R_0^2/2 and its three Psi-derivatives from R_0's.
		Profile const &crossing = *crossingProfile;
		double const r0 = crossing( x ), r1 = crossing.prime( x ), r2 = crossing.doublePrime( x );
		value[ slotW ] = 0.5*r0*r0;
		value[ slotWPrime ] = r0*r1;
		value[ slotWCurvature ] = r1*r1 + r0*r2;
		if ( slope != nullptr )
		{
			slope[ slotW ] = value[ slotWPrime ];
			slope[ slotWPrime ] = value[ slotWCurvature ];
			slope[ slotWCurvature ] = 3.0*r1*r2 + r0*crossing.thirdPrime( x );
		}
		if ( omegaProfile )
			levels( *omegaProfile, slotOmega, 3 );
		levels( potentialTable->column( potentialTable->midplaneIndex() ), slotPhiMid, 3 );
		if ( potentialTable->uniformAlongLines() )
		{
			value[ slotPhi ] = value[ slotPhiMid ];
			value[ slotPhiPsi ] = value[ slotPhiMidPrime ];
			if ( slope != nullptr )
			{
				slope[ slotPhi ] = value[ slotPhiMidPrime ];
				slope[ slotPhiPsi ] = value[ slotPhiMidCurvature ];
			}
		}
		else
		{
			// phi at the point's sigma, held at fixed ( R, z ).
			double sigma = 0.0, sR = 0.0, sZ = 0.0, phi[ 4 ];
			lineMap->at( radius, z, x, sigma, sR, sZ );
			potentialTable->psiDerivatives( x, sigma, phi );
			value[ slotPhi ] = phi[ 0 ];
			value[ slotPhiPsi ] = phi[ 1 ];
			if ( slope != nullptr )
			{
				slope[ slotPhi ] = phi[ 1 ];
				slope[ slotPhiPsi ] = phi[ 2 ];
			}
		}
		if ( ggPrimeProfile )
			levels( *ggPrimeProfile, slotGG, 2 );
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
		{
			int const at = slotSpecies + slotsPerSpecies*static_cast<int>( s );
			levels( *speciesData[ s ].temperature, at + slotT, 3 );
			levels( *prefactorProfiles[ s ], at + slotN, 3 );
		}
	}

	void ContentSource::inputDerivatives( double radius, double z, double psiNormalised, double *dH,
	                                      double *dHPrime ) const
	{
		using Wide = Eigen::AutoDiffScalar<Eigen::Matrix<double, inputWidth, 1>>;
		std::array<double, inputWidth> value{};
		sampleInputs( radius, z, psiNormalised, value.data(), nullptr );
		std::array<Wide, inputWidth> in;
		for ( int i = 0; i < inputWidth; ++i )
			in[ static_cast<std::size_t>( i ) ] = Wide( value[ static_cast<std::size_t>( i ) ], inputWidth, i );
		Wide total, totalPrime;
		contentH( radius, permeability, speciesData, in.data(), total, totalPrime );
		for ( int i = 0; i < inputWidth; ++i )
		{
			dH[ i ] = total.derivatives()( i );
			dHPrime[ i ] = totalPrime.derivatives()( i );
		}
	}

	void ContentSource::slopeAndCurvature( double radius, double z, double psiNormalised, double &hPrime,
	                                       double &hCurvature ) const
	{
		// ONE DIRECTION, Psi ITSELF: each input seeded with its own
		// Psi-derivative, so the dual's tangent of H' is H''.
		using One = Eigen::AutoDiffScalar<Eigen::Matrix<double, 1, 1>>;
		std::array<double, inputWidth> value{}, slope{};
		sampleInputs( radius, z, psiNormalised, value.data(), slope.data() );
		std::array<One, inputWidth> in;
		for ( std::size_t i = 0; i < in.size(); ++i )
			in[ i ] = One( value[ i ], Eigen::Matrix<double, 1, 1>( slope[ i ] ) );
		One total, totalPrime;
		contentH( radius, permeability, speciesData, in.data(), total, totalPrime );
		hPrime = totalPrime.value();
		hCurvature = totalPrime.derivatives()( 0 );
	}

	bool ContentSource::d2FdPsi2( double radius, double z, double psi, double &out ) const
	{
		out = 0.0;
		if ( !insidePlasma( radius, z, psi ) )
			return true;
		return ContentSource::d2FdPsi2InsidePlasma( radius, z, psi, out );
	}

	bool ContentSource::d2FdPsi2InsidePlasma( double radius, double z, double psi, double &out ) const
	{
		// dF/dpsi = S H'/span^2, so d2F/dpsi2 = S H''/span^3.
		double const sp = span();
		double hPrime = 0.0, hCurvature = 0.0;
		slopeAndCurvature( radius, z, ( psi - psiBoundaryValue )/sp, hPrime, hCurvature );
		out = currentScale()*hCurvature/( sp*sp*sp );
		return true;
	}

	bool ContentSource::normalisationDerivativesOfDFdPsi( double radius, double z, double psi, double &dAxis,
	                                                      double &dBoundary ) const
	{
		dAxis = 0.0;
		dBoundary = 0.0;
		if ( !insidePlasma( radius, z, psi ) )
			return true;
		return ContentSource::normalisationDerivativesOfDFdPsiInsidePlasma( radius, z, psi, dAxis, dBoundary );
	}

	bool ContentSource::normalisationDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi,
	                                                                  double &dAxis, double &dBoundary ) const
	{
		// dF/dpsi = S H'( Psi )/span^2, the labels reading Psi and the span:
		// -S ( H'' Psi + 2 H' )/span^3 and S ( H'' ( Psi - 1 ) + 2 H' )/span^3.
		double const sp = span();
		double const x = ( psi - psiBoundaryValue )/sp;
		double hPrime = 0.0, hCurvature = 0.0;
		slopeAndCurvature( radius, z, x, hPrime, hCurvature );
		double const scale = currentScale()/( sp*sp*sp );
		dAxis = -scale*( hCurvature*x + 2.0*hPrime );
		dBoundary = scale*( hCurvature*( x - 1.0 ) + 2.0*hPrime );
		return true;
	}

	bool ContentSource::crossingDerivativesOfDFdPsi( double radius, double z, double psi, double &dW,
	                                                 double &dWPrime, double &dWDoublePrime ) const
	{
		dW = dWPrime = dWDoublePrime = 0.0;
		if ( !insidePlasma( radius, z, psi ) )
			return true;
		return ContentSource::crossingDerivativesOfDFdPsiInsidePlasma( radius, z, psi, dW, dWPrime,
		                                                               dWDoublePrime );
	}

	bool ContentSource::crossingDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi, double &dW,
	                                                             double &dWPrime, double &dWDoublePrime ) const
	{
		double const sp = span();
		std::array<double, inputWidth> dH{}, dHPrime{};
		inputDerivatives( radius, z, ( psi - psiBoundaryValue )/sp, dH.data(), dHPrime.data() );
		double const scale = currentScale()/( sp*sp );
		dW = scale*dHPrime[ slotW ];
		dWPrime = scale*dHPrime[ slotWPrime ];
		dWDoublePrime = scale*dHPrime[ slotWCurvature ];
		return true;
	}

	void ContentSource::appendInputTables( double psiNormalised, double const *d, double scale,
	                                       std::vector<SplineProfile const *> const &tables,
	                                       std::vector<TableDerivative> &out ) const
	{
		TableWeights scratch;
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
		{
			int const at = slotSpecies + slotsPerSpecies*static_cast<int>( s ) + slotT;
			appendTableDerivatives( *speciesData[ s ].temperature, psiNormalised, scale*d[ at ],
			                        scale*d[ at + 1 ], scale*d[ at + 2 ], tables, out, scratch );
		}
		if ( omegaProfile )
			appendTableDerivatives( *omegaProfile, psiNormalised, scale*d[ slotOmega ], scale*d[ slotOmegaPrime ],
			                        scale*d[ slotOmegaCurvature ], tables, out, scratch );
		if ( ggPrimeProfile )
			appendTableDerivatives( *ggPrimeProfile, psiNormalised, scale*d[ slotGG ], scale*d[ slotGGPrime ], tables,
			                        out, scratch );
	}

	bool ContentSource::tableDerivatives( double radius, double z, double psi,
	                                      std::vector<SplineProfile const *> const &tables,
	                                      std::vector<TableDerivative> &out ) const
	{
		out.clear();
		if ( tables.empty() || !insidePlasma( radius, z, psi ) )
			return true;
		return ContentSource::tableDerivativesInsidePlasma( radius, z, psi, tables, out );
	}

	bool ContentSource::tableDerivativesInsidePlasma( double radius, double z, double psi,
	                                                  std::vector<SplineProfile const *> const &tables,
	                                                  std::vector<TableDerivative> &out ) const
	{
		// F = S H/span: H's input derivatives, each profile's chain to its
		// table by Profile::tableWeights() (H reads T and omega to their
		// slopes; the curvature level is zero and asks nothing).
		out.clear();
		if ( tables.empty() )
			return true;
		double const sp = span();
		double const x = ( psi - psiBoundaryValue )/sp;
		std::array<double, inputWidth> dH{}, dHPrime{};
		inputDerivatives( radius, z, x, dH.data(), dHPrime.data() );
		appendInputTables( x, dH.data(), currentScale()/sp, tables, out );
		return true;
	}

	bool ContentSource::tableDerivativesOfDFdPsi( double radius, double z, double psi,
	                                              std::vector<SplineProfile const *> const &tables,
	                                              std::vector<TableDerivative> &out ) const
	{
		out.clear();
		if ( tables.empty() || !insidePlasma( radius, z, psi ) )
			return true;
		return ContentSource::tableDerivativesOfDFdPsiInsidePlasma( radius, z, psi, tables, out );
	}

	bool ContentSource::tableDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi,
	                                                          std::vector<SplineProfile const *> const &tables,
	                                                          std::vector<TableDerivative> &out ) const
	{
		// dF/dpsi = S H'/span^2: H' reads T and omega to their curvatures.
		out.clear();
		if ( tables.empty() )
			return true;
		double const sp = span();
		double const x = ( psi - psiBoundaryValue )/sp;
		std::array<double, inputWidth> dH{}, dHPrime{};
		inputDerivatives( radius, z, x, dH.data(), dHPrime.data() );
		appendInputTables( x, dHPrime.data(), currentScale()/( sp*sp ), tables, out );
		return true;
	}

	void ContentSource::profileTables( std::vector<SplineProfile const *> &out ) const
	{
		for ( ContentSpecies const &s : speciesData )
			s.temperature->tables( out );
		if ( omegaProfile )
			omegaProfile->tables( out );
		if ( ggPrimeProfile )
			ggPrimeProfile->tables( out );
	}

	void ContentSource::prefactorDerivativesOfDFdPsi( std::size_t s, double radius, double z, double psi,
	                                                  double &dN, double &dNPrime, double &dNCurvature ) const
	{
		if ( s >= speciesData.size() )
			throw std::out_of_range( "meq::ContentSource::prefactorDerivativesOfDFdPsi: no such species" );
		double const sp = span();
		std::array<double, inputWidth> dH{}, dHPrime{};
		inputDerivatives( radius, z, ( psi - psiBoundaryValue )/sp, dH.data(), dHPrime.data() );
		double const scale = currentScale()/( sp*sp );
		int const at = slotSpecies + slotsPerSpecies*static_cast<int>( s ) + slotN;
		dN = scale*dHPrime[ at ];
		dNPrime = scale*dHPrime[ at + 1 ];
		dNCurvature = scale*dHPrime[ at + 2 ];
	}

	void ContentSource::prefactorDerivativesOfDFdPsi( double radius, double z, double psi,
	                                                  std::vector<double> &out ) const
	{
		double const sp = span();
		std::array<double, inputWidth> dH{}, dHPrime{};
		inputDerivatives( radius, z, ( psi - psiBoundaryValue )/sp, dH.data(), dHPrime.data() );
		double const scale = currentScale()/( sp*sp );
		out.assign( 3*speciesData.size(), 0.0 );
		for ( std::size_t s = 0; s < speciesData.size(); ++s )
		{
			int const at = slotSpecies + slotsPerSpecies*static_cast<int>( s ) + slotN;
			for ( int level = 0; level < 3; ++level )
				out[ 3*s + static_cast<std::size_t>( level ) ] = scale*dHPrime[ at + level ];
		}
	}

	double ContentSource::potentialDerivativeOfDFdPsi( double radius, double z, double psi,
	                                                   LinePotentialTable const &direction ) const
	{
		double const sp = span();
		double const x = ( psi - psiBoundaryValue )/sp;
		std::array<double, inputWidth> dH{}, dHPrime{};
		inputDerivatives( radius, z, x, dH.data(), dHPrime.data() );
		// The direction's phi_0 to its curvature, and its phi at the point
		// with its Psi-slope, at the point's sigma.
		double d0 = 0.0, d0p = 0.0, d0pp = 0.0;
		direction.midplane( x, d0, d0p, d0pp );
		double dp = d0, dpPsi = d0p;
		if ( !direction.uniformAlongLines() || !potentialTable->uniformAlongLines() )
		{
			if ( !lineMap )
				throw std::logic_error( "meq::ContentSource::potentialDerivativeOfDFdPsi: a direction varying "
				                        "along the lines needs a line map" );
			double sigma = 0.0, sR = 0.0, sZ = 0.0, dSigma = 0.0;
			lineMap->at( radius, z, x, sigma, sR, sZ );
			direction.at( x, sigma, dp, dpPsi, dSigma );
		}
		double const change = dHPrime[ slotPhiMid ]*d0 + dHPrime[ slotPhiMidPrime ]*d0p
		                      + dHPrime[ slotPhiMidCurvature ]*d0pp + dHPrime[ slotPhi ]*dp
		                      + dHPrime[ slotPhiPsi ]*dpPsi;
		return currentScale()*change/( sp*sp );
	}

	void ContentSource::exponentTableDerivatives( std::size_t s, double radius, double z, double psiNormalised,
	                                              std::vector<SplineProfile const *> const &tables,
	                                              std::vector<TableDerivative> &out ) const
	{
		// A_s = [ m w^2 h - Z e ( phi - phi_0 ) ]/T reads T and omega through
		// their values: dA/dT = -A/T, dA/domega = 2 m omega h/T.
		out.clear();
		if ( tables.empty() )
			return;
		ContentSpecies const &sp = speciesData.at( s );
		double a = 0.0, dA = 0.0, dW = 0.0;
		exponent( s, radius, z, psiNormalised, a, dA, dW );
		double const temperature = ( *sp.temperature )( psiNormalised );
		TableWeights scratch;
		appendTableDerivatives( *sp.temperature, psiNormalised, -a/temperature, 0.0, tables, out, scratch );
		if ( omegaProfile )
		{
			double const r0 = ( *crossingProfile )( psiNormalised );
			double const h = 0.5*radius*radius - 0.5*r0*r0;
			double const w = ( *omegaProfile )( psiNormalised );
			appendTableDerivatives( *omegaProfile, psiNormalised, 2.0*sp.mass*w*h/temperature, 0.0, tables, out,
			                        scratch );
		}
	}
}
