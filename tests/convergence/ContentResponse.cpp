/*
 * MaNTA's TIER-1 RESPONSE, G' dp, ON A CONTENT-DRIVEN SESSION
 * (MANTA-EQUILIBRIUM-PLAN.md section 8.5.9 and MC-8's row):
 * meq::Run::applyResponse() along one direction of each of MaNTA's inputs --
 * the species' contents, the electron temperature and omega as band tables,
 * phi uniform along the lines, and a table by slot in its own entries -- all
 * through one factorisation, against Richardson's extrapolation of central
 * differences of converged session resolves at p -+ eps dp and p -+ 2 eps dp,
 * read at the session's frozen decisions: the state's response (dx and the
 * borders psi_inner, psi_bnd and the gauge's knots) and every DM4 slot, each
 * kind to MEQ's accuracy target of its own scale.
 *
 * THE FIXTURE is the session's mirror (tests/data/mirror-rotating.toml on the
 * cut rule, SessionCases.hpp), at k = 3, the coupled run's degree (D8), its
 * Maxwellians stated by content as RunSession's aContentDrivenSessionResolves
 * states them, under the host's following tau (theta = 10, the file setting
 * no Tau). GF1 is not this fixture: a content-driven GF1 is not posed yet.
 *
 * WHAT THIS DOES NOT COVER: a phi varying along the lines (refused, MC-7b);
 * the transpose (deferred, section 4.4); single precision; and whether the
 * following tau binds on this state, which a session does not say. On
 * ContentDrivenMirror's content-driven state theta = 10 sits at its floor
 * (M-595), so the face terms are held there at a binding theta, by their
 * ladders and the linearised tangent, and in ContentSourceTests; a session
 * resolve under a binding tau is not declared converged (TODO, *A binding
 * following tau*), which is why this fixture is not run at one.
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

	std::vector<std::string> const species{ "electron", "deuterium" };

	/// The session's inputs, at the base or moved: each species' content and
	/// temperature, omega, and phi uniform along the lines.
	struct Inputs
	{
		std::map<std::string, meq::BandProfile> content, temperature;
		meq::BandProfile rotation;
		meq::BandProfile potential;   ///< width one; empty is none

		meq::SessionInput session() const
		{
			meq::SessionInput in;
			for ( std::string const &name : species )
			{
				meq::AnalyticMaxwellian m;
				m.content = content.at( name );
				m.temperature = temperature.at( name );
				m.rotation = rotation;
				in.species[ name ].maxwellians = { m };
			}
			if ( !potential.x.empty() )
			{
				in.potential.s = { 0.0 };
				in.potential.values = potential;
			}
			return in;
		}
	};

	/// RunSession's content: the electron density's shape at 0.06 m^3, on 17 knots.
	Inputs baseInputs()
	{
		Inputs out;
		meq::BandProfile const content =
			mirrorBand( "species.electron.Density", 0.06, meq::mirrorBandEdgeDefault, 17 );
		for ( std::string const &name : species )
		{
			out.content[ name ] = content;
			out.temperature[ name ] = mirrorBand( "species." + name + ".Temperature" );
		}
		out.rotation = mirrorBand( "Omega" );
		return out;
	}

	/// @a band times a shape in psi_N, s( x ) = a + b sin( c x ), with its slope.
	meq::BandProfile shaped( meq::BandProfile const &band, double a, double b, double c )
	{
		meq::BandProfile out = band;
		for ( std::size_t i = 0; i < out.size(); ++i )
		{
			double const x = out.x[ i ];
			double const s = a + b*std::sin( c*x ), sPrime = b*c*std::cos( c*x );
			out.value[ i ] = s*band.value[ i ];
			out.derivative[ i ] = sPrime*band.value[ i ] + s*band.derivative[ i ];
		}
		return out;
	}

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

	/// phi's direction: 4 kV ( 1 + psi_N^2 ) on the band's knots. Uniform
	/// along the lines, phi moves F only through phi_0' times the net
	/// charge, which this nearly quasineutral plasma keeps small, so the
	/// direction is large enough that its response stands above the
	/// resolves' last bits (MEASUREMENTS.md M-595).
	meq::BandProfile potentialDirection( meq::BandProfile const &knots )
	{
		meq::BandProfile out;
		out.x = knots.x;
		for ( double x : knots.x )
		{
			out.value.push_back( 4.0e3*( 1.0 + x*x ) );
			out.derivative.push_back( 8.0e3*x );
		}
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

	std::vector<Kind> kinds( Inputs const &base, std::vector<double> const &deuteriumEntries )
	{
		std::vector<Kind> out;
		{
			Kind k;
			k.name = "the contents";
			for ( std::string const &name : species )
				k.direction.contents[ name ] = shaped( base.content.at( name ), 0.0, 0.1, 3.0 );
			k.moved = [ k ]( Inputs const &in, double e )
			{
				Inputs m = in;
				for ( std::string const &name : species )
					m.content[ name ] = plus( in.content.at( name ), k.direction.contents.at( name ), e );
				return m;
			};
			out.push_back( k );
		}
		{
			Kind k;
			k.name = "T_e";
			k.direction.bands[ "species.electron.Temperature" ] = shaped( base.temperature.at( "electron" ), 0.0, 0.1, 3.0 );
			k.moved = [ k ]( Inputs const &in, double e )
			{
				Inputs m = in;
				m.temperature[ "electron" ] = plus( in.temperature.at( "electron" ),
				                                    k.direction.bands.at( "species.electron.Temperature" ), e );
				return m;
			};
			out.push_back( k );
		}
		{
			Kind k;
			k.name = "omega";
			k.direction.bands[ "Omega" ] = shaped( base.rotation, 0.0, 0.1, 2.0 );
			k.moved = [ k ]( Inputs const &in, double e )
			{
				Inputs m = in;
				m.rotation = plus( in.rotation, k.direction.bands.at( "Omega" ), e );
				return m;
			};
			out.push_back( k );
		}
		{
			Kind k;
			k.name = "phi";
			k.direction.potential.s = { 0.0 };
			k.direction.potential.values = potentialDirection( base.rotation );
			k.moved = [ k ]( Inputs const &in, double e )
			{
				Inputs m = in;
				m.potential = plus( in.potential, k.direction.potential.values, e );
				return m;
			};
			out.push_back( k );
		}
		{
			// The table route: T_D's table by slot in its own entries, which
			// the band's held extension maps linearly, so the table's own
			// entries are the direction of T_D scaled.
			Kind k;
			k.name = "the T_D table";
			k.direction.tables = { { "species.deuterium.Temperature", deuteriumEntries } };
			k.moved = []( Inputs const &in, double e )
			{
				Inputs m = in;
				m.temperature[ "deuterium" ] = plus( {}, in.temperature.at( "deuterium" ), 1.0 + e );
				return m;
			};
			out.push_back( k );
		}
		return out;
	}

	/// The served slots of a snapshot, by kind: what MaNTA reads.
	std::vector<std::vector<double>> servedSlots( meq::EquilibriumSnapshot const &s, double alpha )
	{
		std::vector<std::vector<double>> out( 14 );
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
		return out;
	}

	/// The same slots of a response.
	std::vector<std::vector<double>> responseSlots( meq::Run::Response const &r )
	{
		std::vector<std::vector<double>> out( 14 );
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
		return out;
	}

	char const *const slotName[ 14 ] = { "psi", "dpsi/dx", "R_mid", "dR_mid/dx", "B_mid", "V'", "L_lower",
		                                 "L_upper", "R_throat", "B_throat", "R_j", "Z_j", "B_j",
		                                 "psi_inner, psi_bnd, R_0k" };

	/// The session at the base: solved, then resolved by content.
	std::unique_ptr<meq::Run> baseSession( Inputs const &base )
	{
		std::unique_ptr<meq::Run> run = solvedMirror( mirrorOptions( mirrorText( 3, true ) ) );
		BOOST_TEST_REQUIRE( run->resolve( base.session() ) == meq::Solved, "the base content resolve" );
		return run;
	}
}

BOOST_AUTO_TEST_CASE( theResponseIsTheResolvesDifferenced )
{
	Inputs const base = baseInputs();
	std::unique_ptr<meq::Run> const run = baseSession( base );
	std::shared_ptr<meq::EquilibriumSnapshot const> const at = run->snapshot();
	double const alpha = meq::mirrorBandEdgeDefault;
	std::vector<Kind> const directions = kinds( base, run->tableEntries( "species.deuterium.Temperature" ) );

	// What a direction may name.
	meq::Run::ResponseInputs const inputs = run->responseInputs();
	BOOST_TEST( inputs.contents.size() == species.size() );
	BOOST_TEST( inputs.bands.count( "Omega" ) == 1u );
	BOOST_TEST( inputs.bands.count( "species.electron.Temperature" ) == 1u );
	BOOST_TEST( inputs.tables.count( "species.deuterium.Temperature" ) == 1u );

	// Every direction through one factorisation.
	std::vector<meq::Run::InputDirection> asked;
	for ( Kind const &k : directions )
		asked.push_back( k.direction );
	std::vector<meq::Run::Response> const responses = run->applyResponse( asked );
	BOOST_TEST_REQUIRE( responses.size() == directions.size() );

	// One at a time is the same, to the bit: the factorisation is shared and
	// nothing in a direction's answer reads another's.
	{
		std::vector<meq::Run::Response> const alone = run->applyResponse( { directions[ 1 ].direction } );
		std::vector<std::vector<double>> const a = responseSlots( alone.front() );
		std::vector<std::vector<double>> const b = responseSlots( responses[ 1 ] );
		for ( std::size_t k = 0; k < a.size(); ++k )
			BOOST_TEST( a[ k ] == b[ k ], boost::test_tools::per_element() );
	}

	// The refusals: phi varying along the lines; a slot the run has no table for.
	{
		meq::Run::InputDirection varying;
		varying.potential.s = { -1.0, 0.0, 1.0 };
		meq::BandProfile const one = potentialDirection( base.rotation );
		varying.potential.values.x = one.x;
		varying.potential.values.width = 3;
		for ( std::size_t i = 0; i < one.size(); ++i )
			for ( double sigma : varying.potential.s )
			{
				varying.potential.values.value.push_back( one.value[ i ]*( 1.0 + sigma*sigma ) );
				varying.potential.values.derivative.push_back( one.derivative[ i ]*( 1.0 + sigma*sigma ) );
			}
		BOOST_CHECK_THROW( run->applyResponse( { varying } ), std::invalid_argument );
		meq::Run::InputDirection unknown;
		unknown.bands[ "species.carbon.Temperature" ] = base.rotation;
		BOOST_CHECK_THROW( run->applyResponse( { unknown } ), std::invalid_argument );
	}

	double const eps = 2.0e-3;
	auto richardson = [ & ]( double a2, double b2, double a1, double b1 )
	{
		return ( 4.0*( a1 - b1 )/( 2.0*eps ) - ( a2 - b2 )/( 4.0*eps ) )/3.0;
	};
	for ( std::size_t d = 0; d < directions.size(); ++d )
	{
		std::vector<std::vector<double>> states;
		std::vector<std::vector<std::vector<double>>> served;
		for ( double e : { 2.0*eps, -2.0*eps, eps, -eps } )
		{
			BOOST_TEST_REQUIRE( run->resolve( directions[ d ].moved( base, e ).session(), at ) == meq::Solved,
			                    directions[ d ].name << " at " << e );
			std::shared_ptr<meq::EquilibriumSnapshot const> const s = run->snapshot();
			states.push_back( s->state );
			served.push_back( servedSlots( *s, alpha ) );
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
		std::printf( "  %s: dx against the resolves %.3e of its scale %.3e\n", directions[ d ].name.c_str(),
		             error/scale, scale );
		BOOST_TEST( error <= meq::defaultAccuracyTarget*scale, directions[ d ].name << ": dx" );

		/*
		 * G' dp, SLOT BY SLOT, to MEQ's accuracy target of the slot's own
		 * response, beside a round-off guard: a served slot's last bits over
		 * the difference's step, 16 eps max |slot|/eps, where a slot barely
		 * moves (the lines' lengths and Z_j respond by about 1e-6 of
		 * themselves along these directions, and miss by the same 1e-12 m
		 * along each: MEASUREMENTS.md M-595).
		 */
		std::vector<std::vector<double>> const exact = responseSlots( responses[ d ] );
		for ( std::size_t k = 0; k < exact.size(); ++k )
		{
			double kindScale = 0.0, kindError = 0.0, slotSize = 0.0;
			BOOST_TEST_REQUIRE( exact[ k ].size() == served[ 0 ][ k ].size() );
			for ( std::size_t m = 0; m < exact[ k ].size(); ++m )
			{
				double const r = richardson( served[ 0 ][ k ][ m ], served[ 1 ][ k ][ m ], served[ 2 ][ k ][ m ],
				                             served[ 3 ][ k ][ m ] );
				kindScale = std::max( kindScale, std::abs( exact[ k ][ m ] ) );
				kindError = std::max( kindError, std::abs( r - exact[ k ][ m ] ) );
				for ( auto const &at : served )
					slotSize = std::max( slotSize, std::abs( at[ k ][ m ] ) );
			}
			double const guard = 16.0*std::numeric_limits<double>::epsilon()*slotSize/eps;
			std::printf( "    G' dp %-24s %.3e of its scale %.3e (%.3e absolute, the round-off guard %.3e)\n",
			             slotName[ k ], kindError/kindScale, kindScale, kindError, guard );
			BOOST_TEST( kindError <= meq::defaultAccuracyTarget*kindScale + guard,
			            directions[ d ].name << ", " << slotName[ k ] << ": " << kindError/kindScale );
		}
	}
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
	Inputs const base = baseInputs();
	// The configuration as a file beside the mesh, which its paths are read
	// from as the run reads its text's: the working directory.
	meq::RunOptions const options = mirrorOptions( mirrorText( 3, true ) );
	std::string const written = "response-session.toml";
	std::ofstream( written ) << options.configText;
	std::unique_ptr<meq::Run> const run = solvedMirror( options );
	BOOST_TEST_REQUIRE( run->resolve( base.session() ) == meq::Solved );
	std::vector<Kind> const directions = kinds( base, run->tableEntries( "species.deuterium.Temperature" ) );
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
	for ( std::string const &name : species )
	{
		writeBand( f, "content", name, base.content.at( name ) );
		writeBand( f, "temperature", name, base.temperature.at( name ) );
	}
	writeBand( f, "rotation", "all", base.rotation );
	for ( std::size_t d = 0; d < directions.size(); ++d )
	{
		meq::Run::InputDirection const &dir = directions[ d ].direction;
		std::fprintf( f, "direction %zu\n", d );
		for ( auto const &entry : dir.contents )
			writeBand( f, "dcontent", entry.first, entry.second );
		for ( auto const &entry : dir.bands )
			writeBand( f, "dband", entry.first, entry.second );
		if ( !dir.potential.empty() )
			writeBand( f, "dpotential", "uniform", dir.potential.values );
		for ( meq::Run::TableDirection const &t : dir.tables )
			writeNumbers( f, "dtable " + t.slot, t.entries );
	}
	for ( std::size_t d = 0; d < responses.size(); ++d )
	{
		std::vector<std::vector<double>> const slots = responseSlots( responses[ d ] );
		static char const *const names[ 14 ] = { "psi", "dpsi_dx", "R_mid", "dR_mid_dx", "B_mid", "Vprime",
		                                         "L_par_lower", "L_par_upper", "R_throat", "B_throat", "R_j", "Z_j",
		                                         "B_j", "labels" };
		for ( std::size_t k = 0; k < slots.size(); ++k )
			writeNumbers( f, "result " + std::to_string( d ) + " " + names[ k ], slots[ k ] );
		writeNumbers( f, "result " + std::to_string( d ) + " state", responses[ d ].state.state );
	}
	std::fclose( f );
}
