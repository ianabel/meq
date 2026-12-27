/*
 * MaNTA's TIER-1 RESPONSE, G' dp, ON A CONTENT-DRIVEN SESSION, ROUTE A
 * (MANTA-EQUILIBRIUM-PLAN.md section 8.5.9 and MC-8's row):
 * meq::Run::applyResponse() along one direction of each of MaNTA's inputs --
 * each ion's content moments, the angular momentum's, T_e and T_i on the
 * band, and both ions' temperature tables by slot in their own entries -- all through one
 * factorisation, against Richardson's extrapolation of central differences
 * of converged session resolves at p -+ eps dp and p -+ 2 eps dp, read at the
 * session's frozen decisions: the state's response (dx and the borders
 * psi_inner, psi_bnd and the gauge's knots), every DM4 slot, and route A's
 * outputs -- omega, phi at the nodes, each species' n-hat and its density at
 * the nodes, omega's and n-hat's x-derivatives, and the electrons' content
 * found, its moments, and the line's derivatives across lines -- dV'/dx,
 * each half's dL/dx, and at the nodes R's, B's, phi's and each density's
 * x-derivatives at fixed s -- and the gauge's crossing R_0( Psi ) on each
 * line with its x-derivative (MaNTA's R_midplane and dR_midplane_dx), each
 * kind to MEQ's accuracy target of its own scale.
 *
 * THE FIXTURE is GF1 (tests/data/mirror-three-species.toml: electrons,
 * deuterons and fully stripped carbon on the cut rule, SessionCases.hpp), at
 * k = 3, the coupled run's degree (D8), stated by gf1RouteAInput() from its
 * table state, under the host's following tau (theta = 10, the file setting
 * no Tau).
 *
 * theBandsAmplifierAcrossWarmStarts measures the session contract's kappa for
 * the band at its counts; run by name, it asserts nothing (M-674).
 * whereWarmStartsComeApart separates the GS state's gap from the band's
 * own; run by name, it asserts nothing (M-678).
 *
 * WHAT THIS DOES NOT COVER: the transpose
 * (deferred, section 4.4); single precision.
 *
 * theProbeForPython is the C++ half of PythonSession's bit-for-bit check:
 * run by name with MEQ_RESPONSE_DUMP set, it writes the session's inputs, the
 * directions and the responses, every number as a hex float.
 */

#define BOOST_TEST_MODULE ContentResponse
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "meq/Accuracy.hpp"
#include "meq/ContentSource.hpp"
#include "meq/EquilibriumSnapshot.hpp"
#include "meq/MirrorGeometry.hpp"
#include "meq/Run.hpp"

#include "SessionCases.hpp"
#include "SessionContract.hpp"

namespace
{
	using namespace meq::test::session;

	std::vector<std::string> const species{ "electron", "deuterium", "carbon" };
	std::vector<std::string> const ions{ "deuterium", "carbon" };

	/// a + e d, knot by knot; an empty a is zero.
	meq::BandProfile plus( meq::BandProfile const &a, meq::BandProfile const &d, double e )
	{
		meq::BandProfile out = d;
		for ( std::size_t i = 0; i < out.size(); ++i )
		{
			out.value[ i ] = ( a.x.empty() ? 0.0 : a.value[ i ] ) + e*d.value[ i ];
			out.derivative[ i ] = ( a.x.empty() ? 0.0 : a.derivative[ i ] ) + e*d.derivative[ i ];
		}
		return out;
	}

	/// @a band times a shape in psi_N, s( x ) = a + b sin( c x ), with its slope.
	meq::BandProfile shaped( meq::BandProfile const &band, double a, double b, double c )
	{
		meq::BandProfile out = band;
		for ( std::size_t i = 0; i < out.size(); ++i )
		{
			double const x = out.x[ i ];
			double const sv = a + b*std::sin( c*x ), sPrime = b*c*std::cos( c*x );
			out.value[ i ] = sv*band.value[ i ];
			out.derivative[ i ] = sPrime*band.value[ i ] + sv*band.derivative[ i ];
		}
		return out;
	}

	/// The moments of the content @a moments state, shaped as shaped()
	/// shapes a profile: a direction MaNTA could hand, the moments of a
	/// smooth content's change. (Shaping the moments themselves would move
	/// the slope functions' moments as though they were slopes, a content
	/// change ten times the content at the band's edges.)
	meq::BandProfile shapedContent( meq::BandProfile const &moments, double a, double b, double c )
	{
		meq::ContentBasis const basis( moments.x );
		return basis.momentsOf( shaped( basis.contentOf( moments ), a, b, c ) );
	}

	/// The session's inputs, at the base or moved: each ion's content
	/// moments, the angular momentum's, and the two temperatures.
	struct Inputs
	{
		std::map<std::string, meq::BandProfile> content;
		meq::BandProfile momentum, ionTemperature, electronTemperature;

		meq::SessionInput session() const
		{
			meq::SessionInput in;
			for ( std::string const &name : ions )
			{
				meq::AnalyticMaxwellian m;
				m.content = content.at( name );
				m.temperature = ionTemperature;
				in.species[ name ].maxwellians = { m };
			}
			meq::AnalyticMaxwellian e;
			e.temperature = electronTemperature;
			in.species[ "electron" ].maxwellians = { e };
			in.angularMomentum = momentum;
			return in;
		}
	};

	Inputs inputsOf( meq::EquilibriumSnapshot const &table )
	{
		meq::SessionInput const in = gf1RouteAInput( table );
		Inputs out;
		for ( std::string const &name : ions )
			out.content[ name ] = in.species.at( name ).maxwellians.front().content;
		out.ionTemperature = in.species.at( "deuterium" ).maxwellians.front().temperature;
		out.electronTemperature = in.species.at( "electron" ).maxwellians.front().temperature;
		out.momentum = in.angularMomentum;
		return out;
	}

	/// One direction of each kind, as the Run takes it and as the inputs
	/// move, and its name.
	struct Kind
	{
		std::string name;
		meq::Run::InputDirection direction;
		std::function<Inputs( Inputs const &, double )> moved;
	};

	std::vector<Kind> kinds( Inputs const &base, std::map<std::string, std::vector<double>> const &ionEntries )
	{
		std::vector<Kind> out;
		{
			Kind k;
			k.name = "the contents";
			k.direction.contents[ "deuterium" ] = shapedContent( base.content.at( "deuterium" ), 0.0, 0.1, 3.0 );
			k.direction.contents[ "carbon" ] = shapedContent( base.content.at( "carbon" ), 0.0, -0.1, 2.0 );
			k.moved = [ k ]( Inputs const &in, double e )
			{
				Inputs m = in;
				for ( std::string const &name : ions )
					m.content[ name ] = plus( in.content.at( name ), k.direction.contents.at( name ), e );
				return m;
			};
			out.push_back( k );
		}
		{
			Kind k;
			k.name = "the angular momentum";
			k.direction.angularMomentum = shapedContent( base.momentum, 0.0, 0.1, 2.0 );
			k.moved = [ k ]( Inputs const &in, double e )
			{
				Inputs m = in;
				m.momentum = plus( in.momentum, k.direction.angularMomentum, e );
				return m;
			};
			out.push_back( k );
		}
		{
			Kind k;
			k.name = "T_e";
			k.direction.electronTemperature = shaped( base.electronTemperature, 0.0, 0.1, 3.0 );
			k.moved = [ k ]( Inputs const &in, double e )
			{
				Inputs m = in;
				m.electronTemperature = plus( in.electronTemperature, k.direction.electronTemperature, e );
				return m;
			};
			out.push_back( k );
		}
		{
			Kind k;
			k.name = "T_i";
			k.direction.ionTemperature = shaped( base.ionTemperature, 0.0, 0.1, 2.5 );
			k.moved = [ k ]( Inputs const &in, double e )
			{
				Inputs m = in;
				m.ionTemperature = plus( in.ionTemperature, k.direction.ionTemperature, e );
				return m;
			};
			out.push_back( k );
		}
		{
			// The table route: both ions' temperature tables by slot in their
			// own entries, which the band's held extension maps linearly, so
			// a tenth of the tables' own entries is the direction of T_i
			// scaled by a tenth -- the size of the other kinds' directions.
			Kind k;
			k.name = "the T_i tables";
			for ( std::string const &name : ions )
			{
				std::vector<double> entries = ionEntries.at( name );
				for ( double &v : entries )
					v *= 0.1;
				k.direction.tables.push_back( { "species." + name + ".Temperature", entries } );
			}
			k.moved = []( Inputs const &in, double e )
			{
				Inputs m = in;
				m.ionTemperature = plus( {}, in.ionTemperature, 1.0 + 0.1*e );
				return m;
			};
			out.push_back( k );
		}
		return out;
	}

	std::size_t const slotCount = 30;
	/// The served slots of a snapshot, by kind: what MaNTA reads.
	std::vector<std::vector<double>> servedSlots( meq::EquilibriumSnapshot const &s )
	{
		std::vector<std::vector<double>> out( slotCount );
		double const dPsiDx = s.psiBoundary - s.psiInner;
		for ( meq::MirrorFieldLine const &line : s.mirror->lines )
		{
			out[ 0 ].push_back( line.psi );
			out[ 1 ].push_back( dPsiDx );
			out[ 2 ].push_back( line.rMidplane );
			out[ 3 ].push_back( line.rMidplanePrime*dPsiDx );
			out[ 4 ].push_back( line.bMidplane );
			out[ 5 ].push_back( line.vPrime );
			out[ 6 ].push_back( line.lengthLower );
			out[ 7 ].push_back( line.lengthUpper );
			out[ 8 ].push_back( line.radius.front() );
			out[ 8 ].push_back( line.radius.back() );
			out[ 9 ].push_back( line.field.front() );
			out[ 9 ].push_back( line.field.back() );
			out[ 10 ].insert( out[ 10 ].end(), line.radius.begin(), line.radius.end() );
			out[ 11 ].insert( out[ 11 ].end(), line.z.begin(), line.z.end() );
			out[ 12 ].insert( out[ 12 ].end(), line.field.begin(), line.field.end() );
		}
		out[ 13 ] = { s.psiInner, s.psiBoundary };
		out[ 13 ].insert( out[ 13 ].end(), s.midplaneGaugeCrossings.begin(), s.midplaneGaugeCrossings.end() );
		for ( meq::EquilibriumSnapshot::ContentLine const &line : s.contentLines )
		{
			out[ 14 ].push_back( line.omega );
			out[ 15 ].push_back( line.omegaX );
			out[ 16 ].insert( out[ 16 ].end(), line.phi.begin(), line.phi.end() );
			for ( std::string const &name : species )
			{
				out[ 17 ].push_back( line.prefactor.at( name ) );
				out[ 18 ].push_back( line.prefactorX.at( name ) );
				out[ 19 ].insert( out[ 19 ].end(), line.density.at( name ).begin(), line.density.at( name ).end() );
			}
		}
		out[ 20 ] = s.contentElectronMoments;
		for ( meq::MirrorFieldLine const &line : s.mirror->lines )
		{
			out[ 21 ].push_back( line.vPrimePrime*dPsiDx );
			out[ 22 ].push_back( line.lengthLowerPrime*dPsiDx );
			out[ 22 ].push_back( line.lengthUpperPrime*dPsiDx );
			for ( std::size_t j = 0; j < line.radiusPrime.size(); ++j )
			{
				out[ 23 ].push_back( line.radiusPrime[ j ]*dPsiDx );
				out[ 24 ].push_back( line.fieldPrime[ j ]*dPsiDx );
				out[ 29 ].push_back( line.zPrime[ j ]*dPsiDx );
			}
		}
		for ( meq::EquilibriumSnapshot::ContentLine const &line : s.contentLines )
		{
			out[ 25 ].insert( out[ 25 ].end(), line.phiX.begin(), line.phiX.end() );
			for ( std::string const &name : species )
				out[ 26 ].insert( out[ 26 ].end(), line.densityX.at( name ).begin(), line.densityX.at( name ).end() );
		}
		out[ 27 ] = s.gaugeCrossing;
		for ( double const slope : s.gaugeCrossingPrime )
			out[ 28 ].push_back( slope*dPsiDx );
		return out;
	}

	/// The same slots of a response.
	std::vector<std::vector<double>> responseSlots( meq::Run::Response const &r )
	{
		std::vector<std::vector<double>> out( slotCount );
		for ( meq::Run::ResponseLine const &line : r.lines )
		{
			out[ 0 ].push_back( line.psi );
			out[ 1 ].push_back( line.psiX );
			out[ 2 ].push_back( line.rMidplane );
			out[ 3 ].push_back( line.rMidplaneX );
			out[ 4 ].push_back( line.bMidplane );
			out[ 5 ].push_back( line.vPrime );
			out[ 6 ].push_back( line.lengthLower );
			out[ 7 ].push_back( line.lengthUpper );
			out[ 8 ].push_back( line.rThroatLower );
			out[ 8 ].push_back( line.rThroatUpper );
			out[ 9 ].push_back( line.bThroatLower );
			out[ 9 ].push_back( line.bThroatUpper );
			out[ 10 ].insert( out[ 10 ].end(), line.radius.begin(), line.radius.end() );
			out[ 11 ].insert( out[ 11 ].end(), line.z.begin(), line.z.end() );
			out[ 12 ].insert( out[ 12 ].end(), line.field.begin(), line.field.end() );
		}
		out[ 13 ] = { r.psiInner, r.psiBoundary };
		out[ 13 ].insert( out[ 13 ].end(), r.gaugeCrossings.begin(), r.gaugeCrossings.end() );
		for ( meq::Run::ResponseLine const &line : r.lines )
		{
			out[ 14 ].push_back( line.omega );
			out[ 15 ].push_back( line.omegaX );
			out[ 16 ].insert( out[ 16 ].end(), line.phi.begin(), line.phi.end() );
			for ( std::string const &name : species )
			{
				out[ 17 ].push_back( line.prefactor.at( name ) );
				out[ 18 ].push_back( line.prefactorX.at( name ) );
				out[ 19 ].insert( out[ 19 ].end(), line.density.at( name ).begin(), line.density.at( name ).end() );
			}
		}
		out[ 20 ] = r.electronMoments;
		for ( meq::Run::ResponseLine const &line : r.lines )
		{
			out[ 21 ].push_back( line.vPrimeX );
			out[ 22 ].push_back( line.lengthLowerX );
			out[ 22 ].push_back( line.lengthUpperX );
			out[ 23 ].insert( out[ 23 ].end(), line.radiusX.begin(), line.radiusX.end() );
			out[ 24 ].insert( out[ 24 ].end(), line.fieldX.begin(), line.fieldX.end() );
			out[ 29 ].insert( out[ 29 ].end(), line.zX.begin(), line.zX.end() );
		}
		for ( meq::Run::ResponseLine const &line : r.lines )
		{
			out[ 25 ].insert( out[ 25 ].end(), line.phiX.begin(), line.phiX.end() );
			for ( std::string const &name : species )
				out[ 26 ].insert( out[ 26 ].end(), line.densityX.at( name ).begin(), line.densityX.at( name ).end() );
		}
		for ( meq::Run::ResponseLine const &line : r.lines )
		{
			out[ 27 ].push_back( line.crossing );
			out[ 28 ].push_back( line.crossingX );
		}
		return out;
	}

	/*
	 * EACH ENTRY'S BOUND ON THE NOISE Richardson's extrapolation of the rungs
	 * at +2 eps, -2 eps, +eps and -eps carries. Under a noise of one size on
	 * every resolve, Richardson's coefficients ( -1/12, 2/3, -2/3, 1/12 )/eps
	 * have Sum c^2 = 0.9028/eps^2 and the fourth difference a2 - 4 a1 + 6 f0
	 * - 4 b1 + b2 has Sum c^2 = 70, so Richardson's standard deviation is
	 * sqrt( 0.9028/70 )/eps = 0.1136/eps times the fourth difference's; the
	 * two are odd and even in the step, so uncorrelated. The fourth
	 * difference's scale is the largest over eleven neighbouring entries (the
	 * window shifted inside the kind at its ends), and the bound is ten of
	 * those: with the noise's size one over the window and Gaussian, a draw
	 * beyond it has probability 2.1e-9 (MEASUREMENTS.md M-621).
	 */
	std::vector<double> noiseBound( std::vector<double> const &a2, std::vector<double> const &b2,
	                                std::vector<double> const &a1, std::vector<double> const &b1,
	                                std::vector<double> const &base, double eps )
	{
		std::size_t const n = base.size();
		std::size_t const window = std::min<std::size_t>( 11, n );
		double const perFourth = std::sqrt( ( 2.0/144.0 + 8.0/9.0 )/70.0 );
		std::vector<double> fourth( n ), out( n );
		for ( std::size_t m = 0; m < n; ++m )
			fourth[ m ] = std::abs( a2[ m ] - 4.0*a1[ m ] + 6.0*base[ m ] - 4.0*b1[ m ] + b2[ m ] );
		for ( std::size_t m = 0; m < n; ++m )
		{
			std::size_t const first = std::min( m - std::min( m, window/2 ), n - window );
			double largest = 0.0;
			for ( std::size_t i = first; i < first + window; ++i )
				largest = std::max( largest, fourth[ i ] );
			out[ m ] = 10.0*perFourth/eps*largest;
		}
		return out;
	}

	char const *const slotName[ slotCount ] = { "psi", "dpsi/dx", "R_mid", "dR_mid/dx", "B_mid", "V'", "L_lower",
		                                        "L_upper", "R_throat", "B_throat", "R_j", "Z_j", "B_j",
		                                        "psi_inner, psi_bnd, R_0k", "omega", "domega/dx", "phi_j",
		                                        "n-hat", "dn-hat/dx", "n_j", "the electrons' moments",
		                                        "dV'/dx", "dL_half/dx", "dR_j/dx", "dB_j/dx", "dphi_j/dx",
		                                        "dn_j/dx", "R_midplane (the gauge's crossing)", "dR_midplane/dx", "dZ_j/dx" };

	/// GF1 at k = 3: solved from its tables, its route-A inputs read off
	/// that state, then resolved by content. In PARDISO's reproducible mode:
	/// each applyResponse() call factorises the linearisation afresh, and the
	/// case compares one call's answer with a batched call's to the bit
	/// (ReproducibleTrace.hpp, M-620).
	std::unique_ptr<meq::Run> baseSession( Inputs &base )
	{
		std::unique_ptr<meq::Run> run = solvedMirror( reproducible( gf1Options( 3 ) ) );
		base = inputsOf( *run->snapshot() );
		BOOST_TEST_REQUIRE( run->resolve( base.session() ) == meq::Solved, "the base content resolve" );
		return run;
	}

	std::map<std::string, std::vector<double>> ionEntries( meq::Run const &run )
	{
		std::map<std::string, std::vector<double>> out;
		for ( std::string const &name : ions )
			out[ name ] = run.tableEntries( "species." + name + ".Temperature" );
		return out;
	}
}

BOOST_AUTO_TEST_CASE( theResponseIsTheResolvesDifferenced )
{
	Inputs base;
	std::unique_ptr<meq::Run> const run = baseSession( base );
	std::shared_ptr<meq::EquilibriumSnapshot const> const at = run->snapshot();
	std::vector<Kind> const directions = kinds( base, ionEntries( *run ) );

	// What a direction may name.
	meq::Run::ResponseInputs const inputs = run->responseInputs();
	BOOST_TEST( inputs.contents.size() == ions.size() );
	BOOST_TEST( inputs.angularMomentum.size() == base.momentum.size() );
	BOOST_TEST( inputs.bands.count( "species.electron.Temperature" ) == 1u );
	BOOST_TEST( inputs.tables.count( "species.deuterium.Temperature" ) == 1u );

	// Every direction through one factorisation.
	std::vector<meq::Run::InputDirection> asked;
	for ( Kind const &k : directions )
		asked.push_back( k.direction );
	std::vector<meq::Run::Response> const responses = run->applyResponse( asked );
	BOOST_TEST_REQUIRE( responses.size() == directions.size() );

	// One at a time is the same, to the bit: each call factorises the same
	// linearisation, in the reproducible mode one answer (baseSession()), and
	// nothing in a direction's answer reads another's.
	{
		std::vector<meq::Run::Response> const alone = run->applyResponse( { directions[ 1 ].direction } );
		std::vector<std::vector<double>> const a = responseSlots( alone.front() );
		std::vector<std::vector<double>> const b = responseSlots( responses[ 1 ] );
		for ( std::size_t k = 0; k < a.size(); ++k )
			BOOST_TEST( a[ k ] == b[ k ], boost::test_tools::per_element() );
	}

	// The refusals: a slot the run has no table for, an electron content, and
	// a content off the contents' knots.
	{
		meq::Run::InputDirection unknown;
		unknown.bands[ "species.boron.Temperature" ] = base.ionTemperature;
		BOOST_CHECK_THROW( run->applyResponse( { unknown } ), std::invalid_argument );
		meq::Run::InputDirection electrons;
		electrons.contents[ "electron" ] = base.content.at( "deuterium" );
		BOOST_CHECK_THROW( run->applyResponse( { electrons } ), std::invalid_argument );
		meq::Run::InputDirection off;
		off.contents[ "deuterium" ] = mirrorBand( "species.electron.Density", 0.06, 9 );
		meq::Run::InputDirection twoTemperatures;
		twoTemperatures.bands[ "species.carbon.Temperature" ] = base.ionTemperature;
		BOOST_CHECK_NO_THROW( run->applyResponse( { twoTemperatures } ) );
		BOOST_CHECK_THROW( run->applyResponse( { off } ), std::invalid_argument );
	}

	/*
	 * THE STEP: 5e-4 and 1e-3 of each direction. The content-driven state is
	 * not smooth everywhere near the base: along the contents' direction a
	 * central difference of the state meets dx to 1.4e-8 of its scale at
	 * 1e-3 and to 5.5e-9 at 5e-4, and misses it by 4.9e-6 at 2e-3, 8.9e-6
	 * at 4e-3 and 1.1e-5 at 8e-3, worst at one entry each time -- a kink
	 * between 1e-3 and 2e-3 of the direction away, not a truncation, which
	 * would fall fourfold a halving. Its source is not located (TODO). Every
	 * direction is about a tenth of its input, so 1e-3 of it stays inside.
	 */
	double const eps = 5.0e-4;
	auto richardson = [ & ]( double a2, double b2, double a1, double b1 )
	{
		return ( 4.0*( a1 - b1 )/( 2.0*eps ) - ( a2 - b2 )/( 4.0*eps ) )/3.0;
	};
	/*
	 * THE BOUNDS, entry by entry (MEASUREMENTS.md M-621): MEQ's accuracy
	 * target of each response's scale, beside
	 * - 4/3 of the ladder's spread, D1 - D2, the fine central difference's
	 *   departure from the coarse. Richardson is D2 + ( 4/3 )( D1 - D2 )
	 *   exactly, so whatever error the fine rungs carry beyond the coarse
	 *   reaches it at 4/3 of the spread, and at no more. On the slots that
	 *   barely move the miss reads 1.3 times the spread with its sign, line
	 *   by line: the fine rungs carry the error;
	 * - a served value's last bits over the step, 16 eps max |value|/eps;
	 * - a bound on the resolves' noise over the inputs, noiseBound(): the
	 *   fourth difference of the rungs and the base, which annihilates the
	 *   cubic the step leaves. The noise between resolves of one input from
	 *   different starts, which this sampled before, is ten times smaller
	 *   on the lines' lengths' x-derivatives and missed it.
	 * A kind whose noise bound is within the target of its response is
	 * resolved by the differences and held to the target; one whose bound is
	 * not can only be shown consistent with them within that bound, and the
	 * test prints which kinds those are.
	 */
	struct Check
	{
		double scale = 0.0, miss = 0.0, ratio = 0.0, noise = 0.0;
		std::size_t at = 0;
	};
	auto check = [ & ]( std::vector<double> const &exact, std::vector<std::vector<double>> const &rungs,
	                    std::vector<double> const &base )
	{
		Check out;
		std::size_t const n = exact.size();
		BOOST_TEST_REQUIRE( base.size() == n );
		for ( std::vector<double> const &r : rungs )
			BOOST_TEST_REQUIRE( r.size() == n );
		std::vector<double> const noise = noiseBound( rungs[ 0 ], rungs[ 1 ], rungs[ 2 ], rungs[ 3 ], base, eps );
		for ( std::size_t m = 0; m < n; ++m )
			out.scale = std::max( out.scale, std::abs( exact[ m ] ) );
		for ( std::size_t m = 0; m < n; ++m )
		{
			double const r = richardson( rungs[ 0 ][ m ], rungs[ 1 ][ m ], rungs[ 2 ][ m ], rungs[ 3 ][ m ] );
			double const fine = ( rungs[ 2 ][ m ] - rungs[ 3 ][ m ] )/( 2.0*eps );
			double const coarse = ( rungs[ 0 ][ m ] - rungs[ 1 ][ m ] )/( 4.0*eps );
			double size = 0.0;
			for ( std::vector<double> const &rung : rungs )
				size = std::max( size, std::abs( rung[ m ] ) );
			double const rounding = 16.0*std::numeric_limits<double>::epsilon()*size/eps;
			double const bound = meq::defaultAccuracyTarget*out.scale + 4.0/3.0*std::abs( fine - coarse ) + rounding
			                     + noise[ m ];
			double const miss = std::abs( r - exact[ m ] );
			out.miss = std::max( out.miss, miss );
			out.noise = std::max( out.noise, noise[ m ] );
			if ( miss/bound > out.ratio )
			{
				out.ratio = miss/bound;
				out.at = m;
			}
		}
		return out;
	};
	std::vector<std::vector<double>> const servedBase = servedSlots( *at );
	for ( std::size_t d = 0; d < directions.size(); ++d )
	{
		std::vector<std::vector<double>> states;
		std::vector<std::vector<std::vector<double>>> served;
		double const steps[ 4 ] = { 2.0*eps, -2.0*eps, eps, -eps };
		for ( double e : steps )
		{
			BOOST_TEST_REQUIRE( run->resolve( directions[ d ].moved( base, e ).session(), at ) == meq::Solved,
			                    directions[ d ].name << " at " << e );
			std::shared_ptr<meq::EquilibriumSnapshot const> const s = run->snapshot();
			states.push_back( s->state );
			served.push_back( servedSlots( *s ) );
		}

		// The state's response.
		Check const state = check( responses[ d ].state.state, states, at->state );
		std::printf( "  %s: dx against the resolves %.3e of its scale %.3e, %.2f of its bound (the noise bound "
		             "%.3e of the scale)\n", directions[ d ].name.c_str(), state.miss/state.scale, state.scale,
		             state.ratio, state.noise/state.scale );
		BOOST_TEST( state.ratio <= 1.0, directions[ d ].name << ": dx at entry " << state.at << ", "
		                                     << state.ratio << " of its bound" );

		// G' dp, slot by slot.
		std::vector<std::vector<double>> const exact = responseSlots( responses[ d ] );
		std::string unresolved;
		for ( std::size_t k = 0; k < exact.size(); ++k )
		{
			std::vector<std::vector<double>> rungs;
			for ( auto const &rung : served )
				rungs.push_back( rung[ k ] );
			Check const slot = check( exact[ k ], rungs, servedBase[ k ] );
			bool const resolved = slot.noise <= meq::defaultAccuracyTarget*slot.scale;
			if ( !resolved )
			{
				char text[ 96 ];
				std::snprintf( text, sizeof text, "%s%s %.1e", unresolved.empty() ? "" : ", ", slotName[ k ],
				               slot.noise/slot.scale );
				unresolved += text;
			}
			std::printf( "    G' dp %-24s %.3e of its scale %.3e, %.2f of its bound%s\n", slotName[ k ],
			             slot.miss/slot.scale, slot.scale, slot.ratio, resolved ? "" : " (not resolvable)" );
			BOOST_TEST( slot.ratio <= 1.0,
			            directions[ d ].name << ", " << slotName[ k ] << " at entry " << slot.at << ": "
			                                 << slot.ratio << " of its bound, "
			                                 << ( resolved ? "resolved by the differences and held to the target"
			                                               : "not resolvable at this step and held within its noise "
			                                                 "bound" ) );
		}
		std::printf( "  %s: not resolvable by differencing at eps = %.1e (the noise bound, of each kind's "
		             "scale): %s\n", directions[ d ].name.c_str(), eps, unresolved.empty() ? "none" : unresolved.c_str() );
	}
	// Back at the base inputs warm from the base's state: the base's answer,
	// to the bit, so nothing the differences solved is left in the session.
	BOOST_TEST_REQUIRE( run->resolve( base.session(), at ) == meq::Solved );
	BOOST_TEST( run->snapshot()->state == at->state, boost::test_tools::per_element() );
}

namespace
{
	void writeBand( std::FILE *f, char const *what, std::string const &name, meq::BandProfile const &b )
	{
		std::fprintf( f, "%s %s %zu\n", what, name.c_str(), b.x.size() );
		for ( std::size_t i = 0; i < b.x.size(); ++i )
			std::fprintf( f, "%a %a %a\n", b.x[ i ], b.value[ i ], b.derivative[ i ] );
	}

	void writeNumbers( std::FILE *f, std::string const &what, std::vector<double> const &v )
	{
		std::fprintf( f, "%s %zu\n", what.c_str(), v.size() );
		for ( double x : v )
			std::fprintf( f, "%a\n", x );
	}
}

/*
 * THE C++ HALF OF PythonSession's BIT-FOR-BIT CHECK, run by name with
 * MEQ_RESPONSE_DUMP set: the configuration the session read (written beside
 * its mesh), its tables, the content resolve's inputs, the directions, and
 * every number of meq::Run::applyResponse()'s answer, as hex floats.
 */
BOOST_AUTO_TEST_CASE( theProbeForPython, *boost::unit_test::disabled() )
{
	char const *const path = std::getenv( "MEQ_RESPONSE_DUMP" );
	BOOST_TEST_REQUIRE( path != nullptr, "MEQ_RESPONSE_DUMP names the file the probe writes" );
	// The configuration as a file beside the mesh, which its paths are read
	// from as the run reads its text's: the working directory. In PARDISO's
	// reproducible mode, written into the file the module's session reads,
	// since the two processes' answers are compared to the bit (M-620).
	meq::RunOptions options = gf1Options( 3 );
	std::size_t const at = options.configText.find( "\n[solver]\n" );
	BOOST_TEST_REQUIRE( at != std::string::npos );
	options.configText.insert( at + 10, "TraceSolverReproducible = "
	                                        + std::to_string( meq::tests::reproducibleTraceThreads ) + "\n" );
	std::string const written = "response-session.toml";
	std::ofstream( written ) << options.configText;
	std::unique_ptr<meq::Run> const run = solvedMirror( options );
	Inputs const base = inputsOf( *run->snapshot() );
	BOOST_TEST_REQUIRE( run->resolve( base.session() ) == meq::Solved );
	std::vector<Kind> const directions = kinds( base, ionEntries( *run ) );
	std::vector<meq::Run::InputDirection> asked;
	for ( Kind const &k : directions )
		asked.push_back( k.direction );
	std::vector<meq::Run::Response> const responses = run->applyResponse( asked );

	std::FILE *const f = std::fopen( path, "w" );
	BOOST_TEST_REQUIRE( f != nullptr );
	std::fprintf( f, "config %s\n", written.c_str() );
	for ( auto const &entry : options.profiles )
	{
		std::fprintf( f, "table %s %s %zu\n", entry.first.c_str(), meq::profileAbscissaName( entry.second.abscissa ),
		              entry.second.knots.size() );
		for ( meq::Knot const &k : entry.second.knots )
			std::fprintf( f, "%a %a %a\n", k.psi, k.value, k.derivative );
	}
	writeNumbers( f, "lines", options.mirrorDecisions.lines );
	for ( std::string const &name : ions )
		writeBand( f, "content", name, base.content.at( name ) );
	writeBand( f, "momentum", "all", base.momentum );
	for ( std::string const &name : ions )
		writeBand( f, "temperature", name, base.ionTemperature );
	writeBand( f, "temperature", "electron", base.electronTemperature );
	for ( std::size_t d = 0; d < directions.size(); ++d )
	{
		meq::Run::InputDirection const &dir = directions[ d ].direction;
		std::fprintf( f, "direction %zu\n", d );
		for ( auto const &entry : dir.contents )
			writeBand( f, "dcontent", entry.first, entry.second );
		for ( auto const &entry : dir.bands )
			writeBand( f, "dband", entry.first, entry.second );
		if ( !dir.angularMomentum.x.empty() )
			writeBand( f, "dmomentum", "all", dir.angularMomentum );
		if ( !dir.ionTemperature.x.empty() )
			writeBand( f, "dion", "all", dir.ionTemperature );
		if ( !dir.electronTemperature.x.empty() )
			writeBand( f, "delectron", "all", dir.electronTemperature );
		for ( meq::Run::TableDirection const &t : dir.tables )
			writeNumbers( f, "dtable " + t.slot, t.entries );
	}
	for ( std::size_t d = 0; d < responses.size(); ++d )
	{
		std::vector<std::vector<double>> const slots = responseSlots( responses[ d ] );
		static char const *const names[ slotCount ] = { "psi", "dpsi_dx", "R_mid", "dR_mid_dx", "B_mid", "Vprime",
		                                                "L_par_lower", "L_par_upper", "R_throat", "B_throat", "R_j",
		                                                "Z_j", "B_j", "labels", "omega", "domega_dx", "phi_j", "n_hat",
		                                                "dn_hat_dx", "n_j", "electron_moments",
		                                                "dVprime_dx", "dL_par_dx", "dR_j_dx", "dB_j_dx",
		                                                "dphi_j_dx", "dn_j_dx", "R_midplane", "dR_midplane_dx",
		                                                "dZ_j_dx" };
		for ( std::size_t k = 0; k < slots.size(); ++k )
			writeNumbers( f, "result " + std::to_string( d ) + " " + names[ k ], slots[ k ] );
		writeNumbers( f, "result " + std::to_string( d ) + " state", responses[ d ].state.state );
	}
	std::fclose( f );
}

namespace
{
	/// The lines of two families, to the bit: every node, the field, and
	/// the volumes.
	void sameLines( meq::MirrorGeometry const &a, meq::MirrorGeometry const &b )
	{
		BOOST_TEST_REQUIRE( a.lines.size() == b.lines.size() );
		for ( std::size_t i = 0; i < a.lines.size(); ++i )
		{
			BOOST_TEST_CONTEXT( "line " << i )
			{
				BOOST_TEST( a.lines[ i ].radius == b.lines[ i ].radius, boost::test_tools::per_element() );
				BOOST_TEST( a.lines[ i ].z == b.lines[ i ].z, boost::test_tools::per_element() );
				BOOST_TEST( a.lines[ i ].field == b.lines[ i ].field, boost::test_tools::per_element() );
				BOOST_TEST( a.lines[ i ].vPrime == b.lines[ i ].vPrime );
			}
		}
	}
}

namespace
{
	/*
	 * EACH SLOT'S BOUND BETWEEN TWO FACTORISATIONS OF ONE LINEARISATION, from
	 * the session contract (SessionContract.hpp): the value slots C kappa eps
	 * with kappa the band's; an across-line derivative slot that floor of
	 * what it differentiates -- the tangent's nodes, or its content
	 * profile's entries, which repeat as its value slots do -- times the
	 * amplification of the differentiation it applies, computed at @a state
	 * from its band and its profiles' knots. The amplification's scales are
	 * the served state's for the band (the tangent's nodes are not served)
	 * and @a tangent's own for the profiles: a tangent's profile can be
	 * nearly flat where the state's is steep, and its slope's noise is then
	 * the larger part of the slope. The band-read slots' bounds are worst
	 * cases and sit 1e-9 to 2e-6 above their gaps (MEASUREMENTS.md M-678).
	 */
	std::vector<double> routeBounds( meq::EquilibriumSnapshot const &state, Inputs const &inputs,
	                                 std::vector<std::vector<double>> const &tangent )
	{
		namespace contract = meq::test::session;
		double const floor = contract::noiseBound( contract::bandAmplification );
		std::vector<double> bound( slotCount, floor );
		auto const band = std::static_pointer_cast<meq::Run::InverseBandResult const>( state.band );
		BOOST_TEST_REQUIRE( band != nullptr );
		using contract::AcrossLines;
		double const psi = contract::acrossLineAmplification( band->solution, AcrossLines::Psi );
		double const psiPsi = contract::acrossLineAmplification( band->solution, AcrossLines::PsiPsi );
		double const sigmaPsi = contract::acrossLineAmplification( band->solution, AcrossLines::SigmaPsi );
		bound[ 3 ] = floor*psi;                    // dR_mid/dx
		bound[ 21 ] = floor*psiPsi;                // dV'/dx
		for ( std::size_t k : { 22, 23, 24, 25, 26, 29 } )
			bound[ k ] = floor*sigmaPsi;           // dL_half/dx, and the nodes' slots through s's motion
		auto largest = []( std::vector<double> const &v )
		{
			double m = 0.0;
			for ( double const x : v )
				m = std::max( m, std::abs( x ) );
			return m;
		};
		// The profiles' knots: every table's, together -- the finest gap any
		// of them can have, so the largest amplification.
		std::vector<double> knots = inputs.momentum.x;
		for ( auto const &named : inputs.content )
			knots.insert( knots.end(), named.second.x.begin(), named.second.x.end() );
		std::sort( knots.begin(), knots.end() );
		knots.erase( std::unique( knots.begin(), knots.end() ), knots.end() );
		// The profiles are in x = 1 - psi_N, the knots' coordinate, and the
		// slots' slopes d/dx of them (Run.cpp's content lines: dPsi/dx = -1).
		bound[ 15 ] = floor*contract::profileSlopeAmplification( knots, largest( tangent[ 14 ] ),
		                                                          largest( tangent[ 15 ] ) );
		bound[ 18 ] = floor*contract::profileSlopeAmplification( knots, largest( tangent[ 17 ] ),
		                                                          largest( tangent[ 18 ] ) );
		BOOST_TEST_MESSAGE( "the amplifications: D_psi " << psi << ", D_psi^2 " << psiPsi << ", D_sigma D_psi "
		                    << sigmaPsi << "; d omega/dx's " << bound[ 15 ]/floor << ", dn-hat/dx's "
		                    << bound[ 18 ]/floor << "; the value slots' floor " << floor );
		return bound;
	}
}

/*
 * ONE STATE, ONE BAND, WHATEVER THE ROUTE TO IT. A state is solved and its
 * tangent taken (applyResponse()), a neighbouring state solved after it, and
 * the first state again, warm from its snapshot: the exact restart, no
 * Newton step. Its lines are the first time's to the bit
 *  (A) since the snapshot carries its band and the restart serves it again,
 *      by default and under TraceSolverReproducible, and
 *  (B) under TraceSolverReproducible with the band taken away from the
 *      snapshot, since every band is then the dense Newton's from the rays.
 * The snapshot holds no LU, so the restart's tangent refactorises at the
 * answer. Under the reproducible mode every tangent does, and it is the
 * first time's to the bit.
 *
 * BY DEFAULT the two tangents are two factorisations of one linearisation,
 * PARDISO's sums following its threads: the session contract's case of two
 * solves of the same tables (SessionContract.hpp). Its value slots are held
 * to C kappa eps with kappa the band's, the largest the contract measures,
 * since the response's geometric slots are read through the band's map;
 * its across-line derivative slots to that floor times the amplification
 * of the differentiation each applies, computed from the band and the
 * content's knots (routeBounds()). Each is relative to the slot's largest
 * entry. It does not cover a first band whose kept LU is the dense Newton's
 * last iterate's rather than the answer's (a Newton-Krylov band whose last
 * step refactorised): that tangent differs from the answer's by the band's
 * last step through the tangent's conditioning, which the contract does not
 * bound. Where a bound fails, that is a finding, not a bound to raise
 * (MEASUREMENTS.md M-674, M-678).
 */
BOOST_AUTO_TEST_CASE( aStateServesOneBandWhateverTheRoute )
{
	namespace contract = meq::test::session;
	enum class Route { carried, carriedReproducible, rebuiltReproducible };
	for ( Route const route : { Route::carried, Route::carriedReproducible, Route::rebuiltReproducible } )
	{
		bool const reproducibleMode = route != Route::carried;
		BOOST_TEST_CONTEXT( ( route == Route::carried               ? "(A) by default"
		                      : route == Route::carriedReproducible ? "(A) reproducible"
		                                                            : "(B) reproducible, the band not carried" ) )
		{
			meq::RunOptions const options = reproducibleMode ? reproducible( gf1Options( 3 ) ) : gf1Options( 3 );
			std::unique_ptr<meq::Run> const run = solvedMirror( options );
			Inputs const base = inputsOf( *run->snapshot() );
			BOOST_TEST_REQUIRE( run->resolve( base.session() ) == meq::Solved );
			std::shared_ptr<meq::EquilibriumSnapshot const> const there = run->snapshot();
			BOOST_TEST_REQUIRE( there->mirror );
			std::vector<Kind> const directions = kinds( base, ionEntries( *run ) );
			std::vector<std::vector<double>> const tangent
				= responseSlots( run->applyResponse( { directions.front().direction } ).front() );

			// What the snapshot holds of its band, against the LU it leaves.
			if ( auto const band = std::static_pointer_cast<meq::Run::InverseBandResult const>( there->band ) )
			{
				std::size_t const unknowns = 2*band->solution.radius.size();
				BOOST_TEST( !band->solution.lastFactors );
				BOOST_TEST_MESSAGE( "the band's unknowns " << unknowns << ": its nodes "
				                    << 8*unknowns << " B, the LU left out " << 8*unknowns*unknowns << " B" );
			}
			else
				BOOST_TEST( false, "the snapshot carries its band" );

			// A neighbour, its band solved from this one's.
			Inputs const away = directions.front().moved( base, 1.0e-3 );
			BOOST_TEST_REQUIRE( run->resolve( away.session(), there ) == meq::Solved );
			BOOST_TEST_REQUIRE( run->snapshot()->mirror );
			run->applyResponse( { directions.front().direction } );

			// Back, by the exact restart.
			std::shared_ptr<meq::EquilibriumSnapshot const> from = there;
			if ( route == Route::rebuiltReproducible )
			{
				auto bare = std::make_shared<meq::EquilibriumSnapshot>( *there );
				bare->band.reset();
				from = bare;
			}
			BOOST_TEST_REQUIRE( run->resolve( base.session(), from ) == meq::Solved );
			std::shared_ptr<meq::EquilibriumSnapshot const> const back = run->snapshot();
			BOOST_TEST_REQUIRE( back->mirror );
			BOOST_TEST( back->state == there->state, boost::test_tools::per_element() );
			sameLines( *there->mirror, *back->mirror );

			std::vector<std::vector<double>> const again
				= responseSlots( run->applyResponse( { directions.front().direction } ).front() );
			BOOST_TEST_REQUIRE( again.size() == tangent.size() );
			std::vector<double> const bound = routeBounds( *there, base, tangent );
			double worst = 0.0;
			std::size_t worstSlot = 0;
			std::ostringstream bySlot;
			for ( std::size_t k = 0; k < tangent.size(); ++k )
			{
				BOOST_TEST_REQUIRE( again[ k ].size() == tangent[ k ].size() );
				double scale = 0.0, difference = 0.0;
				for ( std::size_t j = 0; j < tangent[ k ].size(); ++j )
				{
					scale = std::max( scale, std::abs( tangent[ k ][ j ] ) );
					difference = std::max( difference, std::abs( again[ k ][ j ] - tangent[ k ][ j ] ) );
				}
				if ( scale > 0.0 )
				{
					bySlot << " " << k << ":" << difference/scale << "/" << bound[ k ];
					if ( difference/scale/bound[ k ] > worst )
					{
						worst = difference/scale/bound[ k ];
						worstSlot = k;
					}
				}
				if ( reproducibleMode )
					BOOST_TEST( again[ k ] == tangent[ k ], boost::test_tools::per_element() );
			}
			BOOST_TEST_MESSAGE( "the restart's tangent against the first: at most " << worst << " of its bound, slot "
			                    << worstSlot << " (responseSlots()' order); by slot, relative/bound" << bySlot.str() );
			if ( !reproducibleMode )
				BOOST_TEST( worst <= 1.0, "slot " << slotName[ worstSlot ] << " moves " << worst << " of its bound" );
		}
	}
}

/*
 * THE BAND'S AMPLIFIER kappa, BY THE SESSION CONTRACT'S PROCEDURE
 * (SessionContract.hpp): the same tables solved from several warm starts,
 * each answer's served slots and its tangent along the contents' direction
 * read, and each slot's largest gap between two takes, relative to the
 * slot's largest entry, over the trace's own gap. Run by name; it asserts
 * nothing and prints the value slots and the x-derivative slots apart
 * (MEASUREMENTS.md M-674).
 */
BOOST_AUTO_TEST_CASE( theBandsAmplifierAcrossWarmStarts, *boost::unit_test::disabled() )
{
	namespace contract = meq::test::session;
	std::unique_ptr<meq::Run> const run = solvedMirror( gf1Options( 3 ) );
	Inputs const base = inputsOf( *run->snapshot() );
	BOOST_TEST_REQUIRE( run->resolve( base.session() ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const there = run->snapshot();
	BOOST_TEST_REQUIRE( there->mirror );
	std::vector<Kind> const directions = kinds( base, ionEntries( *run ) );
	Kind const &kind = directions.front();
	struct Take
	{
		std::vector<double> trace;
		std::vector<std::vector<double>> served, tangent;
	};
	std::vector<Take> takes;
	for ( double const e : { 1.0e-3, -1.0e-3, 2.0e-3, -2.0e-3 } )
	{
		BOOST_TEST_REQUIRE( run->resolve( kind.moved( base, e ).session(), there ) == meq::Solved );
		std::shared_ptr<meq::EquilibriumSnapshot const> const near = run->snapshot();
		BOOST_TEST_REQUIRE( run->resolve( base.session(), near ) == meq::Solved );
		std::shared_ptr<meq::EquilibriumSnapshot const> const back = run->snapshot();
		BOOST_TEST_REQUIRE( back->mirror );
		Take take;
		take.trace.assign( back->state.begin() + static_cast<std::ptrdiff_t>( back->potentialEnd ), back->state.end() );
		take.served = servedSlots( *back );
		take.tangent = responseSlots( run->applyResponse( { kind.direction } ).front() );
		takes.push_back( std::move( take ) );
	}
	auto gap = []( std::vector<double> const &a, std::vector<double> const &b )
	{
		double scale = 0.0, apart = 0.0;
		for ( std::size_t j = 0; j < a.size(); ++j )
		{
			scale = std::max( scale, std::abs( a[ j ] ) );
			apart = std::max( apart, std::abs( a[ j ] - b[ j ] ) );
		}
		return scale > 0.0 ? apart/scale : 0.0;
	};
	double trace = 0.0;
	std::vector<double> served( slotCount, 0.0 ), tangent( slotCount, 0.0 );
	for ( std::size_t i = 0; i < takes.size(); ++i )
		for ( std::size_t j = i + 1; j < takes.size(); ++j )
		{
			trace = std::max( trace, gap( takes[ i ].trace, takes[ j ].trace ) );
			for ( std::size_t k = 0; k < slotCount; ++k )
			{
				served[ k ] = std::max( served[ k ], gap( takes[ i ].served[ k ], takes[ j ].served[ k ] ) );
				tangent[ k ] = std::max( tangent[ k ], gap( takes[ i ].tangent[ k ], takes[ j ].tangent[ k ] ) );
			}
		}
	double const u = contract::unitRoundoff();
	BOOST_TEST_MESSAGE( "the trace's gap over " << takes.size() << " warm starts: " << trace << " ("
	                    << trace/u << " u; the contract's C is " << contract::noiseConstant << ")" );
	double value[ 2 ] = { 0.0, 0.0 }, derivative[ 2 ] = { 0.0, 0.0 };
	std::size_t valueSlot[ 2 ] = { 0, 0 }, derivativeSlot[ 2 ] = { 0, 0 };
	for ( std::size_t k = 0; k < slotCount; ++k )
	{
		bool const isDerivative = std::string( slotName[ k ] ).find( "/dx" ) != std::string::npos;
		BOOST_TEST_MESSAGE( "slot " << k << " (" << slotName[ k ] << ( isDerivative ? ", x-derivative" : ", value" )
		                    << "): served " << served[ k ] << " (kappa " << served[ k ]/trace << "), tangent "
		                    << tangent[ k ] << " (kappa " << tangent[ k ]/trace << ")" );
		for ( int which = 0; which < 2; ++which )
		{
			double const g = which == 0 ? served[ k ] : tangent[ k ];
			if ( isDerivative && g > derivative[ which ] )
			{
				derivative[ which ] = g;
				derivativeSlot[ which ] = k;
			}
			if ( !isDerivative && g > value[ which ] )
			{
				value[ which ] = g;
				valueSlot[ which ] = k;
			}
		}
	}
	for ( int which = 0; which < 2; ++which )
		BOOST_TEST_MESSAGE( ( which == 0 ? "served" : "tangent" ) << ": the value slots' largest gap " << value[ which ]
		                    << " (" << slotName[ valueSlot[ which ] ] << "), kappa " << value[ which ]/trace
		                    << ", C kappa u with the trace's gap at C u: " << value[ which ]/( contract::noiseConstant*u )
		                    << " as kappa; the x-derivative slots' " << derivative[ which ] << " ("
		                    << slotName[ derivativeSlot[ which ] ] << "), kappa " << derivative[ which ]/trace << ", "
		                    << derivative[ which ]/( contract::noiseConstant*u ) << " as kappa" );
}

/*
 * WHERE TWO WARM STARTS OF THE SAME TABLES COME APART (MEASUREMENTS.md
 * M-678): the GS state's blocks and labels, the band's nodes, the served
 * values and the served x-derivatives, and the nodes' difference's shape in
 * psi. (1) the four takes as theBandsAmplifierAcrossWarmStarts takes them;
 * (2) the band alone: take 0's state restored exactly from a copy of its
 * snapshot without its band, the band solved again warm from each take's
 * live band; (3) each take's state again with its fingerprint cleared: in
 * double a start under the request takes no Newton step (M-484), so its rows
 * measure band solves at an unchanged state. Run by name; it asserts
 * nothing.
 */
namespace
{
	struct ProbeRecord
	{
		std::vector<double> q, psi, trace, labels, radius, z;
		double extent = 0.0;
		std::vector<std::vector<double>> served;
		meq::BandAxis psiAxis;
		std::size_t sigmaCount = 0;
	};

	ProbeRecord probeRecordOf( meq::EquilibriumSnapshot const &s )
	{
		ProbeRecord p;
		auto const b = s.state.begin();
		p.q.assign( b, b + static_cast<std::ptrdiff_t>( s.fluxEnd ) );
		p.psi.assign( b + static_cast<std::ptrdiff_t>( s.fluxEnd ), b + static_cast<std::ptrdiff_t>( s.potentialEnd ) );
		p.trace.assign( b + static_cast<std::ptrdiff_t>( s.potentialEnd ), s.state.end() );
		p.labels = { s.psiInner, s.psiBoundary };
		p.labels.insert( p.labels.end(), s.midplaneGaugeCrossings.begin(), s.midplaneGaugeCrossings.end() );
		auto const band = std::static_pointer_cast<meq::Run::InverseBandResult const>( s.band );
		BOOST_TEST_REQUIRE( band != nullptr );
		p.radius = band->solution.radius;
		p.z = band->solution.z;
		p.extent = band->solution.extent;
		p.psiAxis = band->solution.psiAxis;
		p.sigmaCount = band->solution.sigmaAxis.size();
		p.served = servedSlots( s );
		return p;
	}

	double probeGap( std::vector<double> const &a, std::vector<double> const &b, double scale = 0.0 )
	{
		double largest = 0.0, apart = 0.0;
		for ( std::size_t j = 0; j < a.size(); ++j )
		{
			largest = std::max( largest, std::abs( a[ j ] ) );
			apart = std::max( apart, std::abs( a[ j ] - b[ j ] ) );
		}
		double const over = scale > 0.0 ? scale : largest;
		return over > 0.0 ? apart/over : 0.0;
	}

	/// delta X along psi at every sigma column: its max, and the max of its
	/// first and second psi-derivatives by the band's own matrix, and the
	/// share of its Chebyshev coefficients' max in the upper half of degrees.
	void probeShape( char const *what, ProbeRecord const &a, ProbeRecord const &b )
	{
		std::size_t const np = a.psiAxis.size(), ns = a.sigmaCount;
		double d0 = 0.0, d1 = 0.0, d2 = 0.0, lowMax = 0.0, highMax = 0.0;
		for ( int which = 0; which < 2; ++which )
		{
			std::vector<double> const &x = which == 0 ? a.radius : a.z;
			std::vector<double> const &y = which == 0 ? b.radius : b.z;
			for ( std::size_t j = 0; j < ns; ++j )
			{
				std::vector<double> col( np ), c1( np, 0.0 ), c2( np, 0.0 );
				for ( std::size_t i = 0; i < np; ++i )
					col[ i ] = ( x[ i*ns + j ] - y[ i*ns + j ] )/a.extent;
				for ( std::size_t i = 0; i < np; ++i )
					for ( std::size_t k = 0; k < np; ++k )
						c1[ i ] += a.psiAxis.derivative[ i*np + k ]*col[ k ];
				for ( std::size_t i = 0; i < np; ++i )
					for ( std::size_t k = 0; k < np; ++k )
						c2[ i ] += a.psiAxis.derivative[ i*np + k ]*c1[ k ];
				for ( std::size_t i = 0; i < np; ++i )
				{
					d0 = std::max( d0, std::abs( col[ i ] ) );
					d1 = std::max( d1, std::abs( c1[ i ] ) );
					d2 = std::max( d2, std::abs( c2[ i ] ) );
				}
				std::vector<double> const coefficients = meq::chebyshevCoefficients( col );
				for ( std::size_t k = 0; k < coefficients.size(); ++k )
					( 2*k < coefficients.size() ? lowMax : highMax )
						= std::max( 2*k < coefficients.size() ? lowMax : highMax, std::abs( coefficients[ k ] ) );
			}
		}
		std::printf( "PROBE678 %s: dX/extent %.3e, its psi-derivative %.3e, second %.3e; Chebyshev max low half %.3e, "
		             "high half %.3e\n", what, d0, d1, d2, lowMax, highMax );
	}

	void probeCompare( char const *what, std::vector<ProbeRecord> const &r )
	{
		double q = 0, psi = 0, trace = 0, labels = 0, x = 0;
		std::vector<double> slot( slotCount, 0.0 );
		for ( std::size_t i = 0; i < r.size(); ++i )
			for ( std::size_t j = i + 1; j < r.size(); ++j )
			{
				q = std::max( q, probeGap( r[ i ].q, r[ j ].q ) );
				psi = std::max( psi, probeGap( r[ i ].psi, r[ j ].psi ) );
				trace = std::max( trace, probeGap( r[ i ].trace, r[ j ].trace ) );
				labels = std::max( labels, probeGap( r[ i ].labels, r[ j ].labels ) );
				x = std::max( { x, probeGap( r[ i ].radius, r[ j ].radius, r[ i ].extent ),
				                probeGap( r[ i ].z, r[ j ].z, r[ i ].extent ) } );
				for ( std::size_t k = 0; k < slotCount; ++k )
					slot[ k ] = std::max( slot[ k ], probeGap( r[ i ].served[ k ], r[ j ].served[ k ] ) );
			}
		std::printf( "PROBE678 %s: q %.3e psi %.3e trace %.3e labels %.3e band X %.3e | R_mid %.3e dR_mid/dx %.3e V' %.3e "
		             "dV'/dx %.3e L_lower %.3e dL_half/dx %.3e R_j %.3e dR_j/dx %.3e B_j %.3e phi_j %.3e dphi_j/dx %.3e\n",
		             what, q, psi, trace, labels, x, slot[ 2 ], slot[ 3 ], slot[ 5 ], slot[ 21 ], slot[ 6 ], slot[ 22 ],
		             slot[ 10 ], slot[ 23 ], slot[ 12 ], slot[ 16 ], slot[ 25 ] );
		if ( r.size() >= 2 )
			probeShape( what, r[ 0 ], r[ 1 ] );
	}
}

BOOST_AUTO_TEST_CASE( whereWarmStartsComeApart, *boost::unit_test::disabled() )
{
	meq::RunOptions options = gf1Options( 3 );
	if ( std::getenv( "MEQ_PROBE_DENSE_BAND" ) )
		options.configText.insert( options.configText.find( "\n[output]\n" ) + 10, "MirrorBandNewtonKrylov = false\n" );
	std::unique_ptr<meq::Run> const run = solvedMirror( options );
	Inputs const base = inputsOf( *run->snapshot() );
	BOOST_TEST_REQUIRE( run->resolve( base.session() ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const there = run->snapshot();
	std::vector<Kind> const directions = kinds( base, ionEntries( *run ) );
	Kind const &kind = directions.front();
	std::vector<std::shared_ptr<meq::EquilibriumSnapshot const>> backs;
	std::vector<ProbeRecord> takes, bandAlone;
	for ( double const e : { 1.0e-3, -1.0e-3, 2.0e-3, -2.0e-3 } )
	{
		std::printf( "PROBE678 take e = %g\n", e );
		std::fflush( stdout );
		BOOST_TEST_REQUIRE( run->resolve( kind.moved( base, e ).session(), there ) == meq::Solved );
		std::shared_ptr<meq::EquilibriumSnapshot const> const near = run->snapshot();
		BOOST_TEST_REQUIRE( run->resolve( base.session(), near ) == meq::Solved );
		backs.push_back( run->snapshot() );
		takes.push_back( probeRecordOf( *backs.back() ) );
		// (2) take 0's state held, its band solved warm from this take's
		// live band (its factors kept: the Newton-Krylov route's start).
		// The exact restart (its fingerprint kept: no Newton step) from a
		// copy without its band, so the band is solved again.
		auto held = std::make_shared<meq::EquilibriumSnapshot>( *backs.front() );
		held->band.reset();
		std::printf( "PROBE678 band alone from take %zu\n", backs.size() - 1 );
		std::fflush( stdout );
		BOOST_TEST_REQUIRE( run->resolve( base.session(), held ) == meq::Solved );
		bandAlone.push_back( probeRecordOf( *run->snapshot() ) );
		std::vector<ProbeRecord> const one{ bandAlone.back(), takes.front() };
		probeCompare( "band at take 0's state from this take's band, against take 0's", one );
	}
	probeCompare( "(1) four takes", takes );
	probeCompare( "(2) band alone, take 0's state", bandAlone );
	// (3) each take's state with its fingerprint cleared.
	std::vector<ProbeRecord> stepped;
	for ( std::size_t i = 0; i < backs.size(); ++i )
	{
		auto start = std::make_shared<meq::EquilibriumSnapshot>( *backs[ i ] );
		start->band.reset();
		start->inputFingerprint.clear();
		std::printf( "PROBE678 one more GS step from take %zu\n", i );
		std::fflush( stdout );
		BOOST_TEST_REQUIRE( run->resolve( base.session(), start ) == meq::Solved );
		stepped.push_back( probeRecordOf( *run->snapshot() ) );
		std::vector<ProbeRecord> const pair{ stepped.back(), takes[ i ] };
		probeCompare( "the extra step's size (stepped against its take)", pair );
	}
	probeCompare( "(3) four takes, each one GS step on", stepped );
	// (3b) and a second step.
	std::vector<ProbeRecord> stepped2;
	std::shared_ptr<meq::EquilibriumSnapshot const> last;
	for ( std::size_t i = 0; i < backs.size(); ++i )
	{
		auto start = std::make_shared<meq::EquilibriumSnapshot>( *backs[ i ] );
		start->band.reset();
		start->inputFingerprint.clear();
		BOOST_TEST_REQUIRE( run->resolve( base.session(), start ) == meq::Solved );
		auto again = std::make_shared<meq::EquilibriumSnapshot>( *run->snapshot() );
		again->band.reset();
		again->inputFingerprint.clear();
		BOOST_TEST_REQUIRE( run->resolve( base.session(), again ) == meq::Solved );
		stepped2.push_back( probeRecordOf( *run->snapshot() ) );
		std::vector<ProbeRecord> const pair{ stepped2.back(), stepped[ i ] };
		probeCompare( "the second step's size", pair );
	}
	probeCompare( "(3b) four takes, each two GS steps on", stepped2 );
}
