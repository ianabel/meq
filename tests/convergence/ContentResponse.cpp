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
#include <string>
#include <utility>
#include <vector>

#include "meq/Accuracy.hpp"
#include "meq/ContentSource.hpp"
#include "meq/EquilibriumSnapshot.hpp"
#include "meq/MirrorGeometry.hpp"
#include "meq/Run.hpp"

#include "SessionCases.hpp"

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
		meq::BandEdgeOptions edge;
		edge.alpha = meq::mirrorBandEdgeDefault;
		edge.edgeOrder = 2;
		meq::ContentBasis const basis( moments.x, edge );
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

	std::size_t const slotCount = 29;
	/// The served slots of a snapshot, by kind: what MaNTA reads.
	std::vector<std::vector<double>> servedSlots( meq::EquilibriumSnapshot const &s, double alpha )
	{
		std::vector<std::vector<double>> out( slotCount );
		double const dPsiDx = ( 1.0 - 2.0*alpha )*( s.psiBoundary - s.psiInner );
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

	char const *const slotName[ slotCount ] = { "psi", "dpsi/dx", "R_mid", "dR_mid/dx", "B_mid", "V'", "L_lower",
		                                        "L_upper", "R_throat", "B_throat", "R_j", "Z_j", "B_j",
		                                        "psi_inner, psi_bnd, R_0k", "omega", "domega/dx", "phi_j",
		                                        "n-hat", "dn-hat/dx", "n_j", "the electrons' moments",
		                                        "dV'/dx", "dL_half/dx", "dR_j/dx", "dB_j/dx", "dphi_j/dx",
		                                        "dn_j/dx", "R_midplane (the gauge's crossing)", "dR_midplane/dx" };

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
	double const alpha = meq::mirrorBandEdgeDefault;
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
		off.contents[ "deuterium" ] = mirrorBand( "species.electron.Density", 0.06, meq::mirrorBandEdgeDefault, 9 );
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
	std::vector<std::pair<double, double>> dxMisses;
	struct SlotMiss
	{
		std::size_t direction, kind;
		double error, scale, guard;
	};
	std::vector<SlotMiss> slotMisses;
	// Each direction's differenced states, all four: the warm starts the
	// noise is sampled from; and each rung's own noise, measured below.
	std::vector<std::shared_ptr<meq::EquilibriumSnapshot const>> moved;
	double rungNoise = 0.0;
	std::vector<double> rungSlotNoise( slotCount, 0.0 );
	auto richardson = [ & ]( double a2, double b2, double a1, double b1 )
	{
		return ( 4.0*( a1 - b1 )/( 2.0*eps ) - ( a2 - b2 )/( 4.0*eps ) )/3.0;
	};
	for ( std::size_t d = 0; d < directions.size(); ++d )
	{
		std::vector<std::vector<double>> states;
		std::vector<std::vector<std::vector<double>>> served;
		double const steps[ 4 ] = { 2.0*eps, -2.0*eps, eps, -eps };
		std::vector<std::shared_ptr<meq::EquilibriumSnapshot const>> rungs;
		for ( double e : steps )
		{
			BOOST_TEST_REQUIRE( run->resolve( directions[ d ].moved( base, e ).session(), at ) == meq::Solved,
			                    directions[ d ].name << " at " << e );
			std::shared_ptr<meq::EquilibriumSnapshot const> const s = run->snapshot();
			states.push_back( s->state );
			served.push_back( servedSlots( *s, alpha ) );
			moved.push_back( s );
			rungs.push_back( s );
		}
		// Each rung's own noise: its inputs resolved again from its partner
		// on the same side (2 eps from eps, eps from 2 eps), the departure.
		for ( std::size_t r = 0; r < 4; ++r )
		{
			std::size_t const partner = ( r + 2 ) % 4;
			BOOST_TEST_REQUIRE( run->resolve( directions[ d ].moved( base, steps[ r ] ).session(), rungs[ partner ] )
			                    == meq::Solved );
			std::shared_ptr<meq::EquilibriumSnapshot const> const again = run->snapshot();
			for ( std::size_t i = 0; i < again->state.size(); ++i )
				rungNoise = std::max( rungNoise, std::abs( again->state[ i ] - states[ r ][ i ] ) );
			std::vector<std::vector<double>> const servedAgain = servedSlots( *again, alpha );
			for ( std::size_t k = 0; k < slotCount; ++k )
				for ( std::size_t m = 0; m < served[ r ][ k ].size(); ++m )
					rungSlotNoise[ k ] = std::max( rungSlotNoise[ k ],
					                               std::abs( servedAgain[ k ][ m ] - served[ r ][ k ][ m ] ) );
		}

		// The state's response.
		double scale = 0.0, error = 0.0;
		std::vector<double> const &dx = responses[ d ].state.state;
		BOOST_TEST_REQUIRE( dx.size() == states[ 0 ].size() );
		for ( std::size_t i = 0; i < dx.size(); ++i )
		{
			scale = std::max( scale, std::abs( dx[ i ] ) );
			error = std::max( error, std::abs( richardson( states[ 0 ][ i ], states[ 1 ][ i ], states[ 2 ][ i ],
			                                               states[ 3 ][ i ] ) - dx[ i ] ) );
		}
		std::printf( "  %s: dx against the resolves %.3e of its scale %.3e (%.3e absolute)\n",
		             directions[ d ].name.c_str(), error/scale, scale, error );
		dxMisses.push_back( { error, scale } );

		/*
		 * G' dp, SLOT BY SLOT, to MEQ's accuracy target of the slot's own
		 * response, beside a guard (checked below, with dx's): a served
		 * slot's last bits over the difference's step, 16 eps max |slot|/eps,
		 * its measured noise there, or the ladder's own spread, where a slot
		 * barely moves (the lines' lengths and Z_j respond by about 1e-6 of
		 * themselves along these directions) or carries more than round-off:
		 * V' from the band's family scatters by about 3e-14 of itself between
		 * resolves, which 1.5/eps carries past 5e-7 of a response as small as
		 * the T_i tables' (MEASUREMENTS.md M-597).
		 */
		std::vector<std::vector<double>> const exact = responseSlots( responses[ d ] );
		for ( std::size_t k = 0; k < exact.size(); ++k )
		{
			double kindScale = 0.0, kindError = 0.0, slotSize = 0.0, spread = 0.0;
			BOOST_TEST_REQUIRE( exact[ k ].size() == served[ 0 ][ k ].size() );
			for ( std::size_t m = 0; m < exact[ k ].size(); ++m )
			{
				double const r = richardson( served[ 0 ][ k ][ m ], served[ 1 ][ k ][ m ], served[ 2 ][ k ][ m ],
				                             served[ 3 ][ k ][ m ] );
				kindScale = std::max( kindScale, std::abs( exact[ k ][ m ] ) );
				kindError = std::max( kindError, std::abs( r - exact[ k ][ m ] ) );
				// The ladder's own spread, its two rungs' disagreement: what a
				// slot's noise over the step reads as.
				double const fine = ( served[ 2 ][ k ][ m ] - served[ 3 ][ k ][ m ] )/( 2.0*eps );
				double const coarse = ( served[ 0 ][ k ][ m ] - served[ 1 ][ k ][ m ] )/( 4.0*eps );
				spread = std::max( spread, std::abs( fine - coarse ) );
				for ( auto const &at : served )
					slotSize = std::max( slotSize, std::abs( at[ k ][ m ] ) );
			}
			double const guard = std::max( 16.0*std::numeric_limits<double>::epsilon()*slotSize/eps, spread );
			std::printf( "    G' dp %-24s %.3e of its scale %.3e (%.3e absolute, the round-off guard %.3e, the "
			             "rungs' spread %.3e)\n", slotName[ k ], kindError/kindScale, kindScale, kindError,
			             16.0*std::numeric_limits<double>::epsilon()*slotSize/eps, spread );
			slotMisses.push_back( { d, k, kindError, kindScale, guard } );
		}
	}
	/*
	 * THE BOUNDS: MEQ's accuracy target of each response's scale, beside the
	 * resolves' own noise over the difference's step. Each resolve lands on
	 * the discrete answer to its conditioning times round-off, not to the
	 * bit -- by a different amount from each start, and at each thread
	 * count, PARDISO threading its factorisation -- and Richardson's
	 * combination carries a quantity's noise times 1.5/eps into the
	 * difference, its four coefficients' magnitudes summed. The noise is
	 * measured at the thread count the test runs at, from the very states
	 * the differences read and from the base: each rung's inputs resolved
	 * again from its partner on the same side, and the base resolved again
	 * from each of the twenty differenced states, the worst departure, the
	 * state's and each served slot's (whose line extraction carries its own).
	 * Sampled from the base alone it read the noise of slots that barely
	 * move -- dL_half/dx at one thread, dR_j/dx along T_i at two, whose
	 * differences are their noise -- a little under what their Richardson
	 * misses need (MEASUREMENTS.md M-607, M-610).
	 */
	std::vector<std::vector<double>> const servedBase = servedSlots( *at, alpha );
	double noise = rungNoise;
	std::vector<double> slotNoise = rungSlotNoise;
	for ( std::shared_ptr<meq::EquilibriumSnapshot const> const &start : moved )
	{
		BOOST_TEST_REQUIRE( run->resolve( base.session(), start ) == meq::Solved );
		std::shared_ptr<meq::EquilibriumSnapshot const> const again = run->snapshot();
		for ( std::size_t i = 0; i < again->state.size(); ++i )
			noise = std::max( noise, std::abs( again->state[ i ] - at->state[ i ] ) );
		std::vector<std::vector<double>> const servedAgain = servedSlots( *again, alpha );
		for ( std::size_t k = 0; k < slotCount; ++k )
			for ( std::size_t m = 0; m < servedBase[ k ].size(); ++m )
				slotNoise[ k ] = std::max( slotNoise[ k ], std::abs( servedAgain[ k ][ m ] - servedBase[ k ][ m ] ) );
	}
	double const guard = 1.5*noise/eps;
	std::printf( "  each rung resolved again, and the base from %zu differenced states: %.3e, dx's noise guard %.3e\n",
	             moved.size(), noise, guard );
	for ( std::size_t d = 0; d < dxMisses.size(); ++d )
		BOOST_TEST( dxMisses[ d ].first <= meq::defaultAccuracyTarget*dxMisses[ d ].second + guard,
		            directions[ d ].name << ": dx, " << dxMisses[ d ].first/dxMisses[ d ].second << " of its scale" );
	for ( std::size_t k = 0; k < slotCount; ++k )
		std::printf( "    %-24s noise %.3e, its guard %.3e\n", slotName[ k ], slotNoise[ k ], 1.5*slotNoise[ k ]/eps );
	for ( SlotMiss const &miss : slotMisses )
		BOOST_TEST( miss.error <= meq::defaultAccuracyTarget*miss.scale
		                          + std::max( miss.guard, 1.5*slotNoise[ miss.kind ]/eps ),
		            directions[ miss.direction ].name << ", " << slotName[ miss.kind ] << ": "
		                << miss.error/miss.scale );
	BOOST_TEST_REQUIRE( run->resolve( base.session(), at ) == meq::Solved );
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
		                                                "dphi_j_dx", "dn_j_dx", "R_midplane", "dR_midplane_dx" };
		for ( std::size_t k = 0; k < slots.size(); ++k )
			writeNumbers( f, "result " + std::to_string( d ) + " " + names[ k ], slots[ k ] );
		writeNumbers( f, "result " + std::to_string( d ) + " state", responses[ d ].state.state );
	}
	std::fclose( f );
}



