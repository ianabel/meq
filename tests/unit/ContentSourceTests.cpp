#define BOOST_TEST_MODULE MeqContentSourceTests

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <cstddef>
#include <functional>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "meq/BandEdge.hpp"
#include "meq/ContentSource.hpp"
#include "meq/Profiles.hpp"
#include "meq/RotatingSource.hpp"

#include "SlopeLadder.hpp"

/*
 * THE CONTENT-DRIVEN SOURCE WITHOUT A SOLVER (MANTA-EQUILIBRIUM-PLAN.md
 * section 8.5, MC-7): the potential's interpolant, the content rows' basis and
 * moments, and F with every derivative the solver reads.
 *
 * F is checked against force balance computed independently -- the pressure
 * Sum_s N_s T_s exp A_s written out from its definition and differenced in psi
 * at fixed R and fixed phi -- and every derivative against meq::tests::
 * slopeAgainstLadder(), whose bound is the ladder's own spread.
 */

namespace
{
	double const deuteronMass = 3.3435837768e-27;
	double const electronMass = 9.1093837015e-31;
	double const eV = 1.602176634e-19;

	class AnalyticProfile : public meq::Profile
	{
		public:
			AnalyticProfile( std::function<double( double )> v, std::function<double( double )> d,
			                 std::function<double( double )> dd, std::function<double( double )> ddd = {} )
				: value( std::move( v ) ), slope( std::move( d ) ), curvature( std::move( dd ) ),
				  third( std::move( ddd ) )
			{
			}
			double operator()( double x ) const override { return value( x ); }
			double prime( double x ) const override { return slope( x ); }
			double doublePrime( double x ) const override { return curvature( x ); }
			double thirdPrime( double x ) const override
			{
				return third ? third( x ) : meq::Profile::thirdPrime( x );
			}

		private:
			std::function<double( double )> value, slope, curvature, third;
	};

	std::shared_ptr<meq::Profile const> analytic( std::function<double( double )> v,
	                                              std::function<double( double )> d,
	                                              std::function<double( double )> dd,
	                                              std::function<double( double )> ddd = {} )
	{
		return std::make_shared<AnalyticProfile const>( std::move( v ), std::move( d ), std::move( dd ),
		                                                std::move( ddd ) );
	}

	/// a + b x + c sin( k x ): non-polynomial, so no term hides.
	std::shared_ptr<meq::Profile const> wave( double a, double b, double c, double k )
	{
		return analytic( [ = ]( double x ) { return a + b*x + c*std::sin( k*x ); },
		                 [ = ]( double x ) { return b + c*k*std::cos( k*x ); },
		                 [ = ]( double x ) { return -c*k*k*std::sin( k*x ); },
		                 [ = ]( double x ) { return -c*k*k*k*std::cos( k*x ); } );
	}

	/// sigma = z/L: a closed-form line map, reentrant.
	class AxialLines : public meq::LineCoordinateMap
	{
		public:
			explicit AxialLines( double length ) : half( length ) {}
			void at( double, double z, double, double &sigma, double &dR, double &dZ ) const override
			{
				sigma = z/half;
				dR = 0.0;
				dZ = 1.0/half;
			}

		private:
			double half;
	};

	/// phi( Psi, sigma ) = ( a + b Psi + c sin 2 Psi )( 1 + d sigma^2 + e sigma^3 ) on five nodes a half:
	/// a polynomial of degree three in sigma, which each half's five nodes hold exactly.
	std::vector<double> sigmaNodes()
	{
		// CGL nodes on each half, sharing 0.
		std::vector<double> s;
		int const n = 4;
		for ( int j = 0; j <= n; ++j )
			s.push_back( -0.5*( 1.0 + std::cos( M_PI*j/n ) ) );
		for ( int j = n - 1; j >= 0; --j )
			s.push_back( 0.5*( 1.0 + std::cos( M_PI*j/n ) ) );
		s.front() = -1.0;
		s[ n ] = 0.0;
		s.back() = 1.0;
		return s;
	}

	double potentialShape( double sigma ) { return 1.0 + 0.3*sigma*sigma - 0.2*sigma*sigma*sigma; }
	double potentialShapeSlope( double sigma ) { return 0.6*sigma - 0.6*sigma*sigma; }

	std::shared_ptr<meq::LinePotentialTable const> potentialTable( double scale )
	{
		std::vector<double> const s = sigmaNodes();
		std::vector<std::shared_ptr<meq::Profile const>> columns;
		for ( double sigma : s )
		{
			double const shape = scale*potentialShape( sigma );
			columns.push_back( analytic( [ = ]( double x ) { return shape*( 40.0 + 120.0*x + 15.0*std::sin( 2.0*x ) ); },
			                             [ = ]( double x ) { return shape*( 120.0 + 30.0*std::cos( 2.0*x ) ); },
			                             [ = ]( double x ) { return -shape*60.0*std::sin( 2.0*x ); },
			                             [ = ]( double x ) { return -shape*120.0*std::cos( 2.0*x ); } ) );
		}
		return std::make_shared<meq::LinePotentialTable const>( s, columns );
	}

	struct Fixture
	{
		std::vector<meq::ContentSpecies> species;
		std::shared_ptr<meq::Profile const> omega = wave( 2.0e5, 1.5e5, 3.0e4, 2.0 );
		std::shared_ptr<meq::Profile const> crossing = wave( 0.12, 0.10, 0.01, 1.5 );
		std::shared_ptr<meq::LinePotentialTable const> potential = potentialTable( 1.0 );
		std::shared_ptr<meq::LineCoordinateMap const> lines = std::make_shared<AxialLines const>( 1.3 );
		std::vector<std::shared_ptr<meq::Profile const>> prefactors;
		double psiAxis = 0.021;
		double psiBoundary = 0.004;

		Fixture()
		{
			species.push_back( { "e", electronMass, -1.0, wave( 300.0*eV, -150.0*eV, 20.0*eV, 3.0 ) } );
			species.push_back( { "D", deuteronMass, 1.0, wave( 500.0*eV, -250.0*eV, 40.0*eV, 2.0 ) } );
			prefactors.push_back( wave( 2.0e19, 1.0e19, 3.0e18, 2.5 ) );
			prefactors.push_back( wave( 2.0e19, 1.0e19, 3.0e18, 2.5 ) );
		}

		meq::ContentSource source() const
		{
			meq::ContentSource out( species, omega, nullptr, potential, lines, psiAxis );
			out.setNormalisation( psiAxis, psiBoundary );
			out.setMidplaneCrossing( crossing );
			out.setPrefactors( prefactors );
			return out;
		}
	};

	// A point well inside the plasma: Psi near 0.4, sigma near 0.3.
	double const pointR = 0.2;
	double const pointZ = 0.4;

	double psiAt( Fixture const &f, double psiNormalised )
	{
		return f.psiBoundary + psiNormalised*( f.psiAxis - f.psiBoundary );
	}

	void requireSlope( double exact, std::function<double( double )> const &shifted, double scale )
	{
		meq::tests::SlopeMiss const m = meq::tests::slopeAgainstLadder( exact, shifted, scale );
		BOOST_TEST_INFO( "exact " << exact << ", miss " << m.miss << ", ladder spread " << m.spread );
		BOOST_TEST( m.miss <= m.spread );
	}
}

BOOST_AUTO_TEST_CASE( thePotentialHoldsACubicInSigmaOnEachHalf )
{
	auto const table = potentialTable( 1.0 );
	BOOST_TEST( !table->uniformAlongLines() );
	for ( double sigma : { -0.93, -0.41, -1.0e-3, 0.0, 0.27, 0.66, 1.0 } )
	{
		double v = 0.0, dPsi = 0.0, dSigma = 0.0;
		table->at( 0.37, sigma, v, dPsi, dSigma );
		double const base = 40.0 + 120.0*0.37 + 15.0*std::sin( 0.74 );
		BOOST_TEST( v == base*potentialShape( sigma ), boost::test_tools::tolerance( 1.0e-13 ) );
		BOOST_TEST( dSigma == base*potentialShapeSlope( sigma ), boost::test_tools::tolerance( 1.0e-11 ) );
		BOOST_TEST( dPsi == ( 120.0 + 30.0*std::cos( 0.74 ) )*potentialShape( sigma ),
		            boost::test_tools::tolerance( 1.0e-13 ) );
	}
}

BOOST_AUTO_TEST_CASE( aSingleMidplaneNodeIsUniformAlongLines )
{
	auto const column = wave( 10.0, 2.0, 1.0, 1.0 );
	meq::LinePotentialTable const table( { 0.0 }, { column } );
	BOOST_TEST( table.uniformAlongLines() );
	double v = 0.0, dPsi = 0.0, dSigma = 0.0;
	table.at( 0.5, 0.7, v, dPsi, dSigma );
	BOOST_TEST( v == ( *column )( 0.5 ) );
	BOOST_TEST( dSigma == 0.0 );
	BOOST_CHECK_THROW( meq::LinePotentialTable( { -1.0, 0.5, 1.0 }, { column, column, column } ),
	                   std::invalid_argument );
}

namespace
{
	meq::BandEdgeOptions edgeOptions()
	{
		meq::BandEdgeOptions o;
		o.alpha = 0.08;
		o.edgeOrder = 3;
		o.smoothness = 1;
		return o;
	}

	/// A content on the band: a C^1 table on @a knots knots, positive.
	meq::BandProfile bandContent( std::size_t knots )
	{
		meq::BandProfile band;
		double const alpha = 0.08;
		for ( std::size_t i = 0; i < knots; ++i )
		{
			double const x = alpha + ( 1.0 - 2.0*alpha )*double( i )/double( knots - 1 );
			band.x.push_back( x );
			band.value.push_back( 1.0e20*( 1.2 + std::sin( 3.0*x ) ) );
			band.derivative.push_back( 1.0e20*3.0*std::cos( 3.0*x ) );
		}
		return band;
	}

	/// M_jk = int l_j l_k w( Psi ) dPsi over [ 0, 1 ], five Gauss points on
	/// each of @a split equal parts of every interval between the basis's
	/// knots: exact for a polynomial w of degree three or less.
	std::vector<double> massMatrix( meq::ContentRows const &rows, std::function<double( double )> const &w,
	                                int split )
	{
		std::size_t const k = rows.size();
		std::vector<double> m( k*k, 0.0 );
		double const g[ 5 ] = { -0.906179845938663992797627, -0.538469310105683091036314, 0.0,
		                        0.538469310105683091036314, 0.906179845938663992797627 };
		double const gw[ 5 ] = { 0.236926885056189087514264, 0.478628670499366468041292,
		                         0.568888888888888888888889, 0.478628670499366468041292,
		                         0.236926885056189087514264 };
		std::vector<std::size_t> index;
		std::vector<double> value, slope;
		std::vector<meq::Knot> const &knots = rows.knots();
		for ( std::size_t piece = 0; piece + 1 < knots.size(); ++piece )
		{
			for ( int i = 0; i < split; ++i )
			{
				double const from = knots[ piece ].psi, to = knots[ piece + 1 ].psi;
				double const a = from + ( to - from )*double( i )/split;
				double const b = from + ( to - from )*double( i + 1 )/split;
				for ( int q = 0; q < 5; ++q )
				{
					double const x = 0.5*( a + b ) + 0.5*( b - a )*g[ q ];
					double const weight = 0.5*( b - a )*gw[ q ]*w( x );
					rows.basisAt( x, index, value, slope );
					for ( std::size_t p = 0; p < index.size(); ++p )
						for ( std::size_t r = 0; r < index.size(); ++r )
							m[ index[ p ]*k + index[ r ] ] += weight*value[ p ]*value[ r ];
				}
			}
		}
		return m;
	}
}

BOOST_AUTO_TEST_CASE( aContentInTheBasisIsItsOwnGalerkinSolution )
{
	// With unit weight, M is the basis's mass matrix and b the content's
	// moments, both exact on the Hermite pieces, so a content that IS a member
	// of the basis -- the extension of its own band entries -- comes back entry
	// for entry, to the solve's rounding.
	meq::BandProfile const content = bandContent( 9 );
	meq::ContentRows const rows( content, edgeOptions() );
	BOOST_TEST( rows.size() == 18u );
	std::vector<double> n;
	meq::ContentRows::solve( massMatrix( rows, []( double ) { return 1.0; }, 1 ), rows.rightHandSide(), n );
	for ( std::size_t i = 0; i < content.size(); ++i )
	{
		BOOST_TEST_INFO( "knot " << i );
		BOOST_TEST( n[ 2*i ] == content.value[ i ], boost::test_tools::tolerance( 1.0e-10 ) );
		BOOST_TEST( n[ 2*i + 1 ] == content.derivative[ i ], boost::test_tools::tolerance( 1.0e-9 ) );
	}
	// And the profile built from those entries is the content's own extension,
	// in Psi = 1 - psi_N.
	auto const profile = rows.prefactor( n );
	for ( std::size_t i = 0; i < content.size(); ++i )
		BOOST_TEST( ( *profile )( 1.0 - content.x[ i ] ) == content.value[ i ],
		            boost::test_tools::tolerance( 1.0e-10 ) );
	BOOST_TEST( std::abs( ( *profile )( 0.0 ) ) <= 1.0e-10*1.0e20 );
	BOOST_TEST( std::abs( ( *profile )( 1.0 ) ) <= 1.0e-10*1.0e20 );
}

BOOST_AUTO_TEST_CASE( theMomentsAreLinearAndTheCholeskySolveIsExact )
{
	meq::BandProfile const content = bandContent( 7 );
	meq::ContentRows const rows( content, edgeOptions() );
	meq::BandProfile twice = content;
	for ( double &v : twice.value )
		v *= 2.0;
	for ( double &v : twice.derivative )
		v *= 2.0;
	std::vector<double> const b = rows.rightHandSide();
	std::vector<double> const b2 = rows.moments( twice );
	for ( std::size_t j = 0; j < b.size(); ++j )
		BOOST_TEST( b2[ j ] == 2.0*b[ j ], boost::test_tools::tolerance( 1.0e-14 ) );

	std::vector<double> const m = massMatrix( rows, []( double x ) { return 1.0 + x*x; }, 1 );
	std::vector<double> n;
	meq::ContentRows::solve( m, b, n );
	std::size_t const k = rows.size();
	double largest = 0.0;
	for ( double v : b )
		largest = std::max( largest, std::abs( v ) );
	for ( std::size_t j = 0; j < k; ++j )
	{
		double r = -b[ j ];
		for ( std::size_t i = 0; i < k; ++i )
			r += m[ j*k + i ]*n[ i ];
		BOOST_TEST( std::abs( r ) <= 1.0e4*std::numeric_limits<double>::epsilon()*largest );
	}
}

BOOST_AUTO_TEST_CASE( theSourceIsForceBalanceAtFixedPhi )
{
	// F = mu0 R^2 Sum_s dp_s/dpsi at fixed R and fixed phi, the pressure written
	// out here from the definition with nothing of the source's in it.
	Fixture const fx;
	meq::ContentSource const source = fx.source();
	double const x0 = 0.43;
	double const psi0 = psiAt( fx, x0 );
	double phiPoint = 0.0, dPsi = 0.0, dSigma = 0.0;
	fx.potential->at( x0, pointZ/1.3, phiPoint, dPsi, dSigma );
	auto pressure = [ & ]( double d )
	{
		double const x = ( psi0 + d - fx.psiBoundary )/( fx.psiAxis - fx.psiBoundary );
		double const r0 = ( *fx.crossing )( x );
		double const w = ( *fx.omega )( x );
		double phi0 = 0.0, p1 = 0.0, p2 = 0.0;
		fx.potential->midplane( x, phi0, p1, p2 );
		double total = 0.0;
		for ( std::size_t s = 0; s < fx.species.size(); ++s )
		{
			double const T = ( *fx.species[ s ].temperature )( x );
			double const a = ( fx.species[ s ].mass*w*w*( pointR*pointR - r0*r0 )/2.0
			                   - fx.species[ s ].charge*meq::elementaryCharge*( phiPoint - phi0 ) )/T;
			total += ( *fx.prefactors[ s ] )( x )*T*std::exp( a );
		}
		return total;
	};
	double const span = fx.psiAxis - fx.psiBoundary;
	meq::tests::SlopeMiss const m = meq::tests::slopeAgainstLadder(
		source.f( pointR, pointZ, psi0 )/( meq::vacuumPermeability*pointR*pointR ), pressure, span );
	BOOST_TEST_INFO( "miss " << m.miss << ", spread " << m.spread );
	BOOST_TEST( m.miss <= m.spread );
}

BOOST_AUTO_TEST_CASE( everyDerivativeMeetsItsLadder )
{
	Fixture const fx;
	meq::ContentSource const source = fx.source();
	double const span = fx.psiAxis - fx.psiBoundary;
	for ( double x0 : { 0.18, 0.43, 0.81 } )
	{
		double const psi0 = psiAt( fx, x0 );

		// dF/dpsi at fixed ( R, z ): phi read at fixed sigma.
		requireSlope( source.dFdPsi( pointR, pointZ, psi0 ),
		              [ & ]( double d ) { return source.f( pointR, pointZ, psi0 + d ); }, span );

		// The labels at fixed psi.
		double dAxis = 0.0, dBoundary = 0.0;
		source.normalisationDerivatives( pointR, pointZ, psi0, dAxis, dBoundary );
		requireSlope( dAxis, [ & ]( double d )
		{
			meq::ContentSource moved = source;
			moved.setNormalisation( fx.psiAxis + d, fx.psiBoundary );
			return moved.f( pointR, pointZ, psi0 );
		}, span );
		requireSlope( dBoundary, [ & ]( double d )
		{
			meq::ContentSource moved = source;
			moved.setNormalisation( fx.psiAxis, fx.psiBoundary + d );
			return moved.f( pointR, pointZ, psi0 );
		}, span );

		// The slopes in R and z at fixed psi.
		double dR = 0.0, dZ = 0.0;
		source.fInsidePlasmaSlopes( pointR, pointZ, psi0, dR, dZ );
		requireSlope( dR, [ & ]( double d ) { return source.fInsidePlasma( pointR + d, pointZ, psi0 ); }, pointR );
		requireSlope( dZ, [ & ]( double d ) { return source.fInsidePlasma( pointR, pointZ + d, psi0 ); }, 1.0 );

		// The gauge's W and W' at fixed ( R, psi ): W moved by d u( Psi ).
		double dW = 0.0, dWPrime = 0.0;
		source.crossingDerivatives( pointR, pointZ, psi0, dW, dWPrime );
		auto movedW = [ & ]( std::function<double( double )> u, std::function<double( double )> uPrime )
		{
			return [ &, u, uPrime ]( double d )
			{
				auto const r0 = fx.crossing;
				meq::ContentSource moved = source;
				moved.setMidplaneCrossing( analytic(
					[ = ]( double x ) { return std::sqrt( ( *r0 )( x )*( *r0 )( x ) + 2.0*d*u( x ) ); },
					[ = ]( double x )
					{
						double const r = std::sqrt( ( *r0 )( x )*( *r0 )( x ) + 2.0*d*u( x ) );
						return ( ( *r0 )( x )*r0->prime( x ) + d*uPrime( x ) )/r;
					},
					[]( double ) { return 0.0; } ) );
				return moved.f( pointR, pointZ, psi0 );
			};
		};
		requireSlope( dW, movedW( []( double ) { return 1.0; }, []( double ) { return 0.0; } ), 1.0e-3 );
		requireSlope( dWPrime, movedW( [ = ]( double x ) { return x - x0; }, []( double ) { return 1.0; } ), 1.0e-3 );

		// N_s and N_s' at fixed ( R, z, psi ).
		for ( std::size_t s = 0; s < fx.species.size(); ++s )
		{
			double dN = 0.0, dNPrime = 0.0;
			source.prefactorDerivatives( s, pointR, pointZ, psi0, dN, dNPrime );
			auto movedN = [ & ]( std::function<double( double )> u, std::function<double( double )> uPrime )
			{
				return [ &, u, uPrime, s ]( double d )
				{
					std::vector<std::shared_ptr<meq::Profile const>> n = fx.prefactors;
					auto const base = n[ s ];
					n[ s ] = analytic( [ = ]( double x ) { return ( *base )( x ) + d*u( x ); },
					                   [ = ]( double x ) { return base->prime( x ) + d*uPrime( x ); },
					                   [ = ]( double x ) { return base->doublePrime( x ); } );
					meq::ContentSource moved = source;
					moved.setPrefactors( n );
					return moved.f( pointR, pointZ, psi0 );
				};
			};
			requireSlope( dN, movedN( []( double ) { return 1.0; }, []( double ) { return 0.0; } ), 1.0e19 );
			requireSlope( dNPrime, movedN( [ = ]( double x ) { return x - x0; }, []( double ) { return 1.0; } ),
			              1.0e19 );

			// The exponent's Psi-derivative at fixed ( R, z ).
			double a = 0.0, dA = 0.0, dAdW = 0.0;
			source.exponent( s, pointR, pointZ, x0, a, dA, dAdW );
			requireSlope( dA, [ & ]( double d )
			{
				double a1 = 0.0, d1 = 0.0, w1 = 0.0;
				source.exponent( s, pointR, pointZ, x0 + d, a1, d1, w1 );
				return a1;
			}, 1.0 );
			BOOST_TEST( source.density( s, pointR, pointZ, psi0 ) == ( *fx.prefactors[ s ] )( x0 )*std::exp( a ),
			            boost::test_tools::tolerance( 1.0e-14 ) );
		}

		// phi along a direction, N held.
		auto const direction = potentialTable( 1.0e-2 );
		double const dPhi = source.potentialDerivative( pointR, pointZ, psi0, *direction );
		requireSlope( dPhi, [ & ]( double d )
		{
			std::vector<std::shared_ptr<meq::Profile const>> columns;
			auto const base = fx.potential;
			for ( std::size_t i = 0; i < base->nodes().size(); ++i )
			{
				meq::Profile const *b = &base->column( i );
				meq::Profile const *v = &direction->column( i );
				columns.push_back( analytic( [ = ]( double x ) { return ( *b )( x ) + d*( *v )( x ); },
				                             [ = ]( double x ) { return b->prime( x ) + d*v->prime( x ); },
				                             [ = ]( double x ) { return b->doublePrime( x ) + d*v->doublePrime( x ); } ) );
			}
			meq::ContentSource moved( fx.species, fx.omega, nullptr,
			                          std::make_shared<meq::LinePotentialTable const>( base->nodes(), columns ),
			                          fx.lines, fx.psiAxis );
			moved.setNormalisation( fx.psiAxis, fx.psiBoundary );
			moved.setMidplaneCrossing( fx.crossing );
			moved.setPrefactors( fx.prefactors );
			return moved.f( pointR, pointZ, psi0 );
		}, 1.0 );
	}
}

BOOST_AUTO_TEST_CASE( aFluxFunctionShiftOfPhiMovesNoDensity )
{
	// phi + c( Psi ) cancels in every A_s; F moves only by the net charge's
	// electric force, mu0 R^2 c' Sum_s Z_s e n_s, over the span.
	Fixture const fx;
	meq::ContentSource const source = fx.source();
	auto const c = wave( 30.0, 50.0, 10.0, 1.7 );
	std::vector<std::shared_ptr<meq::Profile const>> columns;
	for ( std::size_t i = 0; i < fx.potential->nodes().size(); ++i )
	{
		meq::Profile const *b = &fx.potential->column( i );
		columns.push_back( analytic( [ = ]( double x ) { return ( *b )( x ) + ( *c )( x ); },
		                             [ = ]( double x ) { return b->prime( x ) + c->prime( x ); },
		                             [ = ]( double x ) { return b->doublePrime( x ) + c->doublePrime( x ); } ) );
	}
	meq::ContentSource shifted( fx.species, fx.omega, nullptr,
	                            std::make_shared<meq::LinePotentialTable const>( fx.potential->nodes(), columns ),
	                            fx.lines, fx.psiAxis );
	shifted.setNormalisation( fx.psiAxis, fx.psiBoundary );
	shifted.setMidplaneCrossing( fx.crossing );
	shifted.setPrefactors( fx.prefactors );
	double const x0 = 0.43;
	double const psi0 = psiAt( fx, x0 );
	double charge = 0.0;
	for ( std::size_t s = 0; s < fx.species.size(); ++s )
	{
		BOOST_TEST( shifted.density( s, pointR, pointZ, psi0 ) == source.density( s, pointR, pointZ, psi0 ),
		            boost::test_tools::tolerance( 1.0e-13 ) );
		charge += fx.species[ s ].charge*meq::elementaryCharge*source.density( s, pointR, pointZ, psi0 );
	}
	double const span = fx.psiAxis - fx.psiBoundary;
	double const expected = meq::vacuumPermeability*pointR*pointR*c->prime( x0 )*charge/span;
	double const moved = shifted.f( pointR, pointZ, psi0 ) - source.f( pointR, pointZ, psi0 );
	BOOST_TEST( moved == expected, boost::test_tools::tolerance( 1.0e-8 ) );
}

BOOST_AUTO_TEST_CASE( whatTheSourceRefuses )
{
	Fixture const fx;
	BOOST_CHECK_THROW( meq::ContentSource( fx.species, fx.omega, nullptr, fx.potential, nullptr, fx.psiAxis ),
	                   std::invalid_argument );
	meq::ContentSource bare( fx.species, fx.omega, nullptr, fx.potential, fx.lines, fx.psiAxis );
	bare.setNormalisation( fx.psiAxis, fx.psiBoundary );
	BOOST_CHECK_THROW( bare.f( pointR, pointZ, psiAt( fx, 0.4 ) ), std::logic_error );
	BOOST_CHECK_THROW( bare.setPrefactors( { fx.prefactors[ 0 ] } ), std::invalid_argument );
}

namespace
{
	/// sigma = ( R - R_0( Psi ) )/width: lines that are radial chords, so that
	/// a potential which is a function of ( R, Psi ) is one of ( Psi, sigma ).
	class ChordLines : public meq::LineCoordinateMap
	{
		public:
			ChordLines( std::shared_ptr<meq::Profile const> crossing, double width )
				: r0( std::move( crossing ) ), chord( width )
			{
			}
			void at( double radius, double, double psiNormalised, double &sigma, double &dR,
			         double &dZ ) const override
			{
				sigma = ( radius - ( *r0 )( psiNormalised ) )/chord;
				dR = 1.0/chord;
				dZ = 0.0;
			}

		private:
			std::shared_ptr<meq::Profile const> r0;
			double chord;
	};

	/// F of the content source handed RoPP's own quasineutral potential, on
	/// @a perHalf intervals a half.
	double contentSourceOnRoPPsPotential( meq::RotatingSource const &rotating, Fixture const &fx, int perHalf,
	                                      double radius, double z, double psi )
	{
		double const width = 0.1;
		std::vector<double> s;
		for ( int j = 0; j <= perHalf; ++j )
			s.push_back( -0.5*( 1.0 + std::cos( M_PI*j/perHalf ) ) );
		for ( int j = perHalf - 1; j >= 0; --j )
			s.push_back( 0.5*( 1.0 + std::cos( M_PI*j/perHalf ) ) );
		s.front() = -1.0;
		s[ static_cast<std::size_t>( perHalf ) ] = 0.0;
		s.back() = 1.0;
		std::vector<std::shared_ptr<meq::Profile const>> columns;
		auto const r0 = fx.crossing;
		for ( double sigma : s )
			columns.push_back( analytic(
				[ &rotating, r0, sigma, width ]( double x )
				{
					return rotating.potential( ( *r0 )( x ) + sigma*width, x )/meq::elementaryCharge;
				},
				[]( double ) { return 0.0; }, []( double ) { return 0.0; } ) );
		std::vector<std::shared_ptr<meq::Profile const>> densities;
		for ( meq::Species const &sp : rotating.species() )
			densities.push_back( sp.density );
		meq::ContentSource content( fx.species, fx.omega, nullptr,
		                            std::make_shared<meq::LinePotentialTable const>( s, columns ),
		                            std::make_shared<ChordLines const>( fx.crossing, width ), fx.psiAxis );
		content.setNormalisation( fx.psiAxis, fx.psiBoundary );
		content.setMidplaneCrossing( fx.crossing );
		content.setPrefactors( densities );
		return content.f( radius, z, psi );
	}
}

BOOST_AUTO_TEST_CASE( underQuasineutralityTheSourceIsRoPPs )
{
	// RoPP (136) in the midplane gauge, closed by quasineutrality: handed that
	// closure's own potential along chords through each surface, the content
	// source is the same F, since the net charge's force it keeps is zero
	// there. The only error is the potential's interpolant in sigma, which
	// falls spectrally: measured against a coarser one.
	Fixture const fx;
	std::vector<meq::Species> species;
	auto const n = fx.prefactors[ 0 ];
	for ( std::size_t s = 0; s < fx.species.size(); ++s )
		species.push_back( { fx.species[ s ].mass, fx.species[ s ].charge, fx.species[ s ].temperature, n } );
	meq::RotatingSource rotating( species, fx.omega, std::make_shared<meq::ConstantProfile const>( 0.0 ), 0.0,
	                              meq::vacuumPermeability, meq::RotatingSource::Closure::Automatic,
	                              meq::RotatingSource::Gauge::Midplane );
	rotating.setMidplaneCrossing( fx.crossing );
	double const span = fx.psiAxis - fx.psiBoundary;
	for ( double x0 : { 0.18, 0.43, 0.81 } )
		for ( double radius : { 0.15, 0.2, 0.24 } )
		{
			double const psi0 = psiAt( fx, x0 );
			double const ropp = rotating.f( radius, pointZ, x0 )/span;
			double const fine = contentSourceOnRoPPsPotential( rotating, fx, 16, radius, pointZ, psi0 );
			double const coarse = contentSourceOnRoPPsPotential( rotating, fx, 8, radius, pointZ, psi0 );
			BOOST_TEST_INFO( "Psi " << x0 << ", R " << radius << ": RoPP " << ropp << ", content " << fine
			                         << " ( coarse " << coarse << " )" );
			BOOST_TEST( std::abs( fine - ropp )
			            <= std::abs( coarse - fine ) + 1.0e3*std::numeric_limits<double>::epsilon()*std::abs( ropp ) );
		}
}

BOOST_AUTO_TEST_CASE( theLegendreMomentsRebuildTheWeightedMassMatrix )
{
	// M = Sum_m mu_m G^m from mu_m = int q P_m W dPsi is int l_j l_k W dPsi
	// exactly wherever q W is a polynomial of the weights' degree or less:
	// W = 1 + Psi^2 makes q W degree six, under the default eight.
	meq::BandProfile const content = bandContent( 9 );
	meq::ContentRows const rows( content, edgeOptions() );
	auto weight = []( double x ) { return 1.0 + x*x; };
	std::size_t const count = rows.momentCount();
	std::vector<double> moments( count, 0.0 ), value( count ), slope( count );
	double const g[ 5 ] = { -0.906179845938663992797627, -0.538469310105683091036314, 0.0,
	                        0.538469310105683091036314, 0.906179845938663992797627 };
	double const gw[ 5 ] = { 0.236926885056189087514264, 0.478628670499366468041292,
	                         0.568888888888888888888889, 0.478628670499366468041292,
	                         0.236926885056189087514264 };
	int const intervals = 64;
	for ( int i = 0; i < intervals; ++i )
		for ( int q = 0; q < 5; ++q )
		{
			double const x = ( i + 0.5 + 0.5*g[ q ] )/intervals;
			rows.momentWeightsAt( x, value.data(), slope.data() );
			for ( std::size_t m = 0; m < count; ++m )
				moments[ m ] += 0.5*gw[ q ]/intervals*value[ m ]*weight( x );
		}
	std::vector<double> const rebuilt = rows.matrix( moments );
	std::vector<double> const direct = massMatrix( rows, weight, 1 );
	double largest = 0.0, miss = 0.0;
	for ( std::size_t i = 0; i < direct.size(); ++i )
	{
		largest = std::max( largest, std::abs( direct[ i ] ) );
		miss = std::max( miss, std::abs( rebuilt[ i ] - direct[ i ] ) );
	}
	BOOST_TEST_INFO( "the rebuilt M against the direct, " << miss/largest << " of its largest entry" );
	BOOST_TEST( miss <= 1.0e3*std::numeric_limits<double>::epsilon()*largest );

	// And the weights' slopes are their values' Psi-derivatives.
	for ( double x : { 0.13, 0.5, 0.91 } )
	{
		rows.momentWeightsAt( x, value.data(), slope.data() );
		for ( std::size_t m = 0; m < count; ++m )
			requireSlope( slope[ m ], [ & ]( double d )
			{
				std::vector<double> v( count ), s( count );
				rows.momentWeightsAt( x + d, v.data(), s.data() );
				return v[ m ];
			}, 1.0 );
	}
}

/*
 * F AT A GIVEN s (ContentSource::readAtHalfArc(), the band's nodes' reading,
 * and halfArcDerivative()): at the line map's own s, F and its slopes are
 * the point's; at a given s, z moves F through s alone, and dF/ds, dF/dR
 * and dF/dpsi each meet a ladder of F read at shifted arguments; dF/dN is
 * prefactorDerivatives()'s.
 */
BOOST_AUTO_TEST_CASE( theReadingAtAGivenSMeetsItsLadders )
{
	Fixture const f;
	meq::ContentSource const source = f.source();
	double const psi = psiAt( f, 0.4 );
	double const sigma = pointZ/1.3;
	meq::ContentSource::HalfArcReading at;
	source.readAtHalfArc( pointR, pointZ, psi, sigma, at );
	BOOST_TEST( at.value == source.fInsidePlasma( pointR, pointZ, psi ),
	            "at the map's own s, F is the point's" );
	BOOST_TEST( at.dFdPsi == source.dFdPsiInsidePlasma( pointR, pointZ, psi ) );
	BOOST_TEST( at.dFdS == source.halfArcDerivative( pointR, pointZ, psi ) );
	double dN = 0.0, dNPrime = 0.0;
	source.prefactorDerivatives( 1, pointR, pointZ, psi, dN, dNPrime );
	BOOST_TEST( at.dFdN[ 1 ] == dN );
	BOOST_TEST( at.dFdNPrime[ 1 ] == dNPrime );

	auto valueAt = [ & ]( double r, double z, double p, double s )
	{
		meq::ContentSource::HalfArcReading out;
		source.readAtHalfArc( r, z, p, s, out );
		return out.value;
	};
	requireSlope( at.dFdS, [ & ]( double h ) { return valueAt( pointR, pointZ, psi, sigma + h ); }, 1.0 );
	requireSlope( at.dFdR, [ & ]( double h ) { return valueAt( pointR + h, pointZ, psi, sigma ); }, pointR );
	requireSlope( at.dFdPsi, [ & ]( double h ) { return valueAt( pointR, pointZ, psi + h, sigma ); },
	              f.psiAxis - f.psiBoundary );
	BOOST_TEST( at.dFdZ == 0.0, "at a given s, F reads z through s alone" );
	BOOST_TEST( at.dFdS != 0.0 );
}

namespace
{
	/// The crossing R_0 = sqrt( 2 W ) for W = W_0 + d u, W_0 = R_0^2/2 of
	/// @a base, to its second derivative: what dF/dpsi reads of it.
	std::shared_ptr<meq::Profile const> crossingMoved( std::shared_ptr<meq::Profile const> base, double d,
	                                                   std::function<double( double )> u,
	                                                   std::function<double( double )> uPrime,
	                                                   std::function<double( double )> uCurvature )
	{
		auto w = [ = ]( double x, double &value, double &slope, double &curvature )
		{
			double const r = ( *base )( x ), r1 = base->prime( x ), r2 = base->doublePrime( x );
			value = 0.5*r*r + d*u( x );
			slope = r*r1 + d*uPrime( x );
			curvature = r1*r1 + r*r2 + d*uCurvature( x );
		};
		return analytic( [ = ]( double x )
		                 {
			                 double v, s, c;
			                 w( x, v, s, c );
			                 return std::sqrt( 2.0*v );
		                 },
		                 [ = ]( double x )
		                 {
			                 double v, s, c;
			                 w( x, v, s, c );
			                 return s/std::sqrt( 2.0*v );
		                 },
		                 [ = ]( double x )
		                 {
			                 double v, s, c;
			                 w( x, v, s, c );
			                 double const r = std::sqrt( 2.0*v ), r1 = s/r;
			                 return ( c - r1*r1 )/r;
		                 } );
	}

	/// A uniform potential, the production case: one node at sigma = 0.
	std::shared_ptr<meq::LinePotentialTable const> uniformPotential( double scale )
	{
		return std::make_shared<meq::LinePotentialTable const>(
			std::vector<double>{ 0.0 },
			std::vector<std::shared_ptr<meq::Profile const>>{ analytic(
				[ = ]( double x ) { return scale*( 40.0 + 120.0*x + 15.0*std::sin( 2.0*x ) ); },
				[ = ]( double x ) { return scale*( 120.0 + 30.0*std::cos( 2.0*x ) ); },
				[ = ]( double x ) { return -scale*60.0*std::sin( 2.0*x ); },
				[ = ]( double x ) { return -scale*120.0*std::cos( 2.0*x ); } ) } );
	}

	/// A potential's direction added to its base, column by column.
	std::shared_ptr<meq::LinePotentialTable const> potentialMoved( meq::LinePotentialTable const &base,
	                                                               meq::LinePotentialTable const &direction, double d )
	{
		std::vector<std::shared_ptr<meq::Profile const>> columns;
		for ( std::size_t i = 0; i < base.nodes().size(); ++i )
		{
			meq::Profile const *b = &base.column( i );
			meq::Profile const *v = &direction.column( i );
			columns.push_back( analytic( [ = ]( double x ) { return ( *b )( x ) + d*( *v )( x ); },
			                             [ = ]( double x ) { return b->prime( x ) + d*v->prime( x ); },
			                             [ = ]( double x ) { return b->doublePrime( x ) + d*v->doublePrime( x ); } ) );
		}
		return std::make_shared<meq::LinePotentialTable const>( base.nodes(), columns );
	}
}

/*
 * dF/dpsi's OWN DERIVATIVES, what a reaction-following tau reads -- Newton's
 * face slope d2F/dpsi2, and the face term of the labels', the gauge's, N's and
 * phi's columns -- each against a ladder of dFdPsi() with the input moved:
 * with phi varying along the lines on the closed-form map, and uniform along
 * them, the production case. Exact by a forward-mode pass, so a term the pass
 * misses misses its ladder by the term.
 */
BOOST_AUTO_TEST_CASE( dFdPsisOwnDerivativesMeetTheirLadders )
{
	for ( bool const uniform : { false, true } )
	{
		Fixture fx;
		if ( uniform )
			fx.potential = uniformPotential( 1.0 );
		meq::ContentSource const source = fx.source();
		double const span = fx.psiAxis - fx.psiBoundary;
		auto rebuilt = [ & ]( std::shared_ptr<meq::Profile const> crossing,
		                      std::vector<std::shared_ptr<meq::Profile const>> const &prefactors,
		                      std::shared_ptr<meq::LinePotentialTable const> potential, double axis, double boundary )
		{
			meq::ContentSource moved( fx.species, fx.omega, nullptr, potential, fx.lines, fx.psiAxis );
			moved.setNormalisation( axis, boundary );
			moved.setMidplaneCrossing( crossing );
			moved.setPrefactors( prefactors );
			return moved;
		};
		for ( double const x0 : { 0.18, 0.43, 0.81 } )
		{
			BOOST_TEST_CONTEXT( ( uniform ? "phi uniform along lines" : "phi along lines" ) << ", Psi " << x0 )
			{
				double const psi0 = psiAt( fx, x0 );

				double curvature = 0.0, gated = 0.0;
				BOOST_TEST_REQUIRE( source.d2FdPsi2InsidePlasma( pointR, pointZ, psi0, curvature ) );
				BOOST_TEST_REQUIRE( source.d2FdPsi2( pointR, pointZ, psi0, gated ) );
				BOOST_TEST( gated == curvature );
				requireSlope( curvature, [ & ]( double d ) { return source.dFdPsi( pointR, pointZ, psi0 + d ); }, span );

				double dAxis = 0.0, dBoundary = 0.0;
				BOOST_TEST_REQUIRE( source.normalisationDerivativesOfDFdPsi( pointR, pointZ, psi0, dAxis, dBoundary ) );
				requireSlope( dAxis, [ & ]( double d )
				{
					return rebuilt( fx.crossing, fx.prefactors, fx.potential, fx.psiAxis + d, fx.psiBoundary )
						.dFdPsi( pointR, pointZ, psi0 );
				}, span );
				requireSlope( dBoundary, [ & ]( double d )
				{
					return rebuilt( fx.crossing, fx.prefactors, fx.potential, fx.psiAxis, fx.psiBoundary + d )
						.dFdPsi( pointR, pointZ, psi0 );
				}, span );

				// W moved by d u, u reading one level at x0 each.
				double dW = 0.0, dWPrime = 0.0, dWCurvature = 0.0;
				BOOST_TEST_REQUIRE( source.crossingDerivativesOfDFdPsi( pointR, pointZ, psi0, dW, dWPrime, dWCurvature ) );
				auto movedW = [ & ]( std::function<double( double )> u, std::function<double( double )> u1,
				                     std::function<double( double )> u2 )
				{
					return [ &, u, u1, u2 ]( double d )
					{
						return rebuilt( crossingMoved( fx.crossing, d, u, u1, u2 ), fx.prefactors, fx.potential,
						                fx.psiAxis, fx.psiBoundary ).dFdPsi( pointR, pointZ, psi0 );
					};
				};
				auto zero = []( double ) { return 0.0; };
				auto one = []( double ) { return 1.0; };
				requireSlope( dW, movedW( one, zero, zero ), 1.0e-3 );
				requireSlope( dWPrime, movedW( [ = ]( double x ) { return x - x0; }, one, zero ), 1.0e-3 );
				requireSlope( dWCurvature,
				              movedW( [ = ]( double x ) { return 0.5*( x - x0 )*( x - x0 ); },
				                      [ = ]( double x ) { return x - x0; }, one ), 1.0e-3 );

				// N's three levels, species by species, and the bulk form.
				std::vector<double> bulk;
				source.prefactorDerivativesOfDFdPsi( pointR, pointZ, psi0, bulk );
				BOOST_TEST_REQUIRE( bulk.size() == 3*fx.species.size() );
				for ( std::size_t s = 0; s < fx.species.size(); ++s )
				{
					double dN = 0.0, dN1 = 0.0, dN2 = 0.0;
					source.prefactorDerivativesOfDFdPsi( s, pointR, pointZ, psi0, dN, dN1, dN2 );
					BOOST_TEST( bulk[ 3*s ] == dN );
					BOOST_TEST( bulk[ 3*s + 1 ] == dN1 );
					BOOST_TEST( bulk[ 3*s + 2 ] == dN2 );
					auto movedN = [ &, s ]( std::function<double( double )> u, std::function<double( double )> u1,
					                        std::function<double( double )> u2 )
					{
						return [ &, s, u, u1, u2 ]( double d )
						{
							std::vector<std::shared_ptr<meq::Profile const>> n = fx.prefactors;
							auto const base = n[ s ];
							n[ s ] = analytic( [ = ]( double x ) { return ( *base )( x ) + d*u( x ); },
							                   [ = ]( double x ) { return base->prime( x ) + d*u1( x ); },
							                   [ = ]( double x ) { return base->doublePrime( x ) + d*u2( x ); } );
							return rebuilt( fx.crossing, n, fx.potential, fx.psiAxis, fx.psiBoundary )
								.dFdPsi( pointR, pointZ, psi0 );
						};
					};
					requireSlope( dN, movedN( one, zero, zero ), 1.0e19 );
					requireSlope( dN1, movedN( [ = ]( double x ) { return x - x0; }, one, zero ), 1.0e19 );
					requireSlope( dN2, movedN( [ = ]( double x ) { return 0.5*( x - x0 )*( x - x0 ); },
					                           [ = ]( double x ) { return x - x0; }, one ), 1.0e19 );
				}

				// phi along a direction of its own shape, N held.
				auto const direction = uniform ? uniformPotential( 1.0e-2 ) : potentialTable( 1.0e-2 );
				requireSlope( source.potentialDerivativeOfDFdPsi( pointR, pointZ, psi0, *direction ), [ & ]( double d )
				{
					return rebuilt( fx.crossing, fx.prefactors, potentialMoved( *fx.potential, *direction, d ),
					                fx.psiAxis, fx.psiBoundary ).dFdPsi( pointR, pointZ, psi0 );
				}, 1.0 );
			}
		}
	}
}

/*
 * THE TABLES THE SOURCE READS BY SLOT -- each species' temperature and omega,
 * as the session's SplineProfiles -- every entry against a ladder of the entry
 * moved: F (tableDerivatives()), dF/dpsi (tableDerivativesOfDFdPsi()) and the
 * exponent A_s that the content rows' M reads (exponentTableDerivatives()). An
 * entry the source does not read at the point must read zero.
 */
BOOST_AUTO_TEST_CASE( theTablesMoveFDFdPsiAndTheExponentExactly )
{
	Fixture fx;
	fx.potential = uniformPotential( 1.0 );
	auto spline = []( std::shared_ptr<meq::Profile const> const &p )
	{
		return std::make_shared<meq::SplineProfile const>( [ p ]( double x ) { return ( *p )( x ); },
		                                                   [ p ]( double x ) { return p->prime( x ); }, 8 );
	};
	std::vector<std::shared_ptr<meq::SplineProfile const>> tables{ spline( fx.species[ 0 ].temperature ),
		                                                            spline( fx.species[ 1 ].temperature ),
		                                                            spline( fx.omega ) };
	std::vector<meq::SplineProfile const *> pointers;
	for ( auto const &t : tables )
		pointers.push_back( t.get() );
	auto build = [ & ]( std::vector<std::shared_ptr<meq::SplineProfile const>> const &t )
	{
		std::vector<meq::ContentSpecies> species = fx.species;
		species[ 0 ].temperature = t[ 0 ];
		species[ 1 ].temperature = t[ 1 ];
		meq::ContentSource out( species, t[ 2 ], nullptr, fx.potential, nullptr, fx.psiAxis );
		out.setNormalisation( fx.psiAxis, fx.psiBoundary );
		out.setMidplaneCrossing( fx.crossing );
		out.setPrefactors( fx.prefactors );
		return out;
	};
	meq::ContentSource const source = build( tables );
	std::vector<meq::SplineProfile const *> listed;
	source.profileTables( listed );
	BOOST_TEST( listed == pointers, boost::test_tools::per_element() );

	for ( double const x0 : { 0.18, 0.43, 0.81 } )
	{
		double const psi0 = psiAt( fx, x0 );
		std::vector<meq::TableDerivative> dF, dSlope;
		BOOST_TEST_REQUIRE( source.tableDerivatives( pointR, pointZ, psi0, pointers, dF ) );
		BOOST_TEST_REQUIRE( source.tableDerivativesOfDFdPsi( pointR, pointZ, psi0, pointers, dSlope ) );
		std::vector<std::vector<meq::TableDerivative>> dA( fx.species.size() );
		for ( std::size_t s = 0; s < fx.species.size(); ++s )
			source.exponentTableDerivatives( s, pointR, pointZ, x0, pointers, dA[ s ] );
		auto share = []( std::vector<meq::TableDerivative> const &d, std::size_t table, std::size_t entry )
		{
			double out = 0.0;
			for ( meq::TableDerivative const &one : d )
				if ( one.table == table && one.entry == entry )
					out += one.value;
			return out;
		};
		for ( std::size_t t = 0; t < tables.size(); ++t )
		{
			std::vector<double> const entries = tables[ t ]->entries();
			double scale = 0.0;
			for ( double e : entries )
				scale = std::max( scale, std::abs( e ) );
			for ( std::size_t e = 0; e < entries.size(); ++e )
			{
				BOOST_TEST_CONTEXT( "Psi " << x0 << ", table " << t << ", entry " << e )
				{
					auto moved = [ &, t, e ]( double d )
					{
						std::vector<double> shifted = entries;
						shifted[ e ] += d;
						std::vector<std::shared_ptr<meq::SplineProfile const>> m = tables;
						m[ t ] = tables[ t ]->withEntries( shifted );
						return build( m );
					};
					requireSlope( share( dF, t, e ), [ & ]( double d ) { return moved( d ).f( pointR, pointZ, psi0 ); },
					              scale );
					requireSlope( share( dSlope, t, e ),
					              [ & ]( double d ) { return moved( d ).dFdPsi( pointR, pointZ, psi0 ); }, scale );
					for ( std::size_t s = 0; s < fx.species.size(); ++s )
						requireSlope( share( dA[ s ], t, e ), [ & ]( double d )
						{
							double a = 0.0, slope = 0.0, w = 0.0;
							moved( d ).exponent( s, pointR, pointZ, x0, a, slope, w );
							return a;
						}, scale );
				}
			}
		}
	}
}
