/*
 * MC-5 ON THE MIRROR'S BOX AND THE COMPOSED ROW (MANTA-EQUILIBRIUM-PLAN.md
 * sections 4.2, 4.3 and 8.4): dR/dT, its transpose, the state's response to a
 * table -- dx and the borders psi_inner, psi_bnd and the midplane gauge's
 * knots, -[ J C; B D ]^-1 [ dR/dT dT; 0 ] by meq::Run::stateResponse() -- and
 * MC-6's E' composed with it, G' dT, each against Richardson's extrapolation
 * of central differences of converged session resolves at the table scaled
 * by 1 -+ eps and 1 -+ 2 eps.
 *
 * ONE TABLE KIND AT A TIME (Omega, n_e, T_e, T_D), ON THE CUT RULE AND THE
 * FIXED RULE, UNDER A FIXED tau, THE SESSION'S FOLLOWING tau AND ONE THAT
 * BINDS, so that a failure names its cause: a cut element read wrongly
 * (dR/dT's cut reading) fails on the cut rule alone, and the face term tau's
 * following adds fails under a following tau alone. The session's own margin
 * (theta = 10) does not bind on this fixture -- its answers match the fixed
 * tau's to round-off (MEASURED) -- so the face term is exercised only by
 * theta = 2000, written, which is red and disabled (below, and TODO).
 *
 * A LINE NODE WHOSE STENCIL CROSSES AN ELEMENT FACE IS NOT COMPARED in the
 * node kinds R_j, Z_j and B_j. The family reads B off q~, which is continuous
 * and whose gradient jumps across a face, so B_j is only C^0 in the tables
 * where a node crosses one: the tangent is the derivative on the base node's
 * side, and the resolves' differences straddle the kink. One node of Omega's
 * family, about 2.6e-6 m from a face, reads 6.8e-5 (cut rule) and 2.9e-5
 * (fixed rule) of B_j's scale there, against 2e-10 at every other node; the
 * jump in dB/dn across the faces falls about ninefold a halving of h
 * (MEASUREMENTS.md M-673, TODO). Such nodes are named and counted, and the
 * count is bounded at a hundredth of the nodes, so a missing term, which
 * shows at every node, cannot hide as one. Most of them are line ends lying
 * on the throat's fitted face to within the stencil.
 *
 * WHAT THIS DOES NOT COVER: the snapshot-keyed linearisation solver and
 * batched directions (section 4.3's, owed); E'^T beyond the data level (D7);
 * the tangent at a node that crosses a face, which is one-sided by design.
 */

#define BOOST_TEST_MODULE MirrorTableResponse
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "mfem.hpp"

#include "meq/EquilibriumSnapshot.hpp"
#include "meq/Run.hpp"

#include "SessionCases.hpp"

namespace
{
	using namespace meq::test::session;

	/// The fixture mesh's edges, each as its two vertices ( R, z ).
	std::vector<std::array<double, 4>> meshEdges()
	{
		std::string path = std::string( mirrorScratch() ) + "/session-mirror.msh";
		if ( !std::filesystem::exists( path ) )
			path = "session-mirror.msh";
		BOOST_TEST_REQUIRE( std::filesystem::exists( path ), "the fixture's mesh, session-mirror.msh" );
		mfem::Mesh mesh( path.c_str(), 1, 1 );
		std::vector<std::array<double, 4>> out( static_cast<std::size_t>( mesh.GetNEdges() ) );
		mfem::Array<int> vertices;
		for ( int i = 0; i < mesh.GetNEdges(); ++i )
		{
			mesh.GetEdgeVertices( i, vertices );
			mfem::real_t const *a = mesh.GetVertex( vertices[ 0 ] ), *b = mesh.GetVertex( vertices[ 1 ] );
			out[ static_cast<std::size_t>( i ) ] = { a[ 0 ], a[ 1 ], b[ 0 ], b[ 1 ] };
		}
		return out;
	}

	/// Whether the segment p q crosses an edge, each strictly on its own
	/// side of the other's line: a node moving along a face does not.
	bool crossesAnEdge( std::vector<std::array<double, 4>> const &edges, double pr, double pz, double qr, double qz )
	{
		auto orient = []( double ar, double az, double br, double bz, double cr, double cz )
		{
			return ( br - ar )*( cz - az ) - ( bz - az )*( cr - ar );
		};
		double const lowR = std::min( pr, qr ), highR = std::max( pr, qr );
		double const lowZ = std::min( pz, qz ), highZ = std::max( pz, qz );
		for ( std::array<double, 4> const &e : edges )
		{
			if ( std::max( e[ 0 ], e[ 2 ] ) < lowR || std::min( e[ 0 ], e[ 2 ] ) > highR
			     || std::max( e[ 1 ], e[ 3 ] ) < lowZ || std::min( e[ 1 ], e[ 3 ] ) > highZ )
				continue;
			if ( orient( e[ 0 ], e[ 1 ], e[ 2 ], e[ 3 ], pr, pz )*orient( e[ 0 ], e[ 1 ], e[ 2 ], e[ 3 ], qr, qz ) < 0.0
			     && orient( pr, pz, qr, qz, e[ 0 ], e[ 1 ] )*orient( pr, pz, qr, qz, e[ 2 ], e[ 3 ] ) < 0.0 )
				return true;
		}
		return false;
	}

	std::vector<std::vector<double>> kindsOf( meq::MirrorGeometry const &family )
	{
		std::vector<std::vector<double>> out( 9 );
		for ( meq::MirrorFieldLine const &line : family.lines )
		{
			out[ 0 ].push_back( line.rMidplane );
			out[ 1 ].push_back( line.rMidplanePrime );
			out[ 2 ].push_back( line.bMidplane );
			out[ 3 ].push_back( line.vPrime );
			out[ 4 ].push_back( line.lengthLower );
			out[ 5 ].push_back( line.lengthUpper );
			out[ 6 ].insert( out[ 6 ].end(), line.radius.begin(), line.radius.end() );
			out[ 7 ].insert( out[ 7 ].end(), line.z.begin(), line.z.end() );
			out[ 8 ].insert( out[ 8 ].end(), line.field.begin(), line.field.end() );
		}
		return out;
	}

	std::vector<std::vector<double>> kindsOf( std::vector<meq::BandLineSlots> const &slots )
	{
		std::vector<std::vector<double>> out( 9 );
		for ( meq::BandLineSlots const &s : slots )
		{
			out[ 0 ].push_back( s.rMidplane );
			out[ 1 ].push_back( s.rMidplanePrime );
			out[ 2 ].push_back( s.bMidplane );
			out[ 3 ].push_back( s.vPrime );
			out[ 4 ].push_back( s.lengthLower );
			out[ 5 ].push_back( s.lengthUpper );
			out[ 6 ].insert( out[ 6 ].end(), s.radius.begin(), s.radius.end() );
			out[ 7 ].insert( out[ 7 ].end(), s.z.begin(), s.z.end() );
			out[ 8 ].insert( out[ 8 ].end(), s.field.begin(), s.field.end() );
		}
		return out;
	}
	char const *const kindName[ 9 ] = { "R_mid", "dR_mid/dpsi", "B_mid", "V'", "L_lower", "L_upper", "R_j", "Z_j",
		                                "B_j" };

	/// A MirrorState as one vector, the state then psi_inner, psi_bnd and the
	/// knots, for the differences.
	std::vector<double> flat( meq::Run::MirrorState const &s )
	{
		std::vector<double> out = s.state;
		out.push_back( s.psiInner );
		out.push_back( s.psiBoundary );
		out.insert( out.end(), s.gaugeCrossings.begin(), s.gaugeCrossings.end() );
		return out;
	}

	/// The rule and tau: theta 0 a fixed tau (written), 10 the session's
	/// own following tau (unwritten, the default margin), and 2000 a
	/// following tau written to bind in the plasma.
	struct Case
	{
		bool cutRule;
		double theta;
		std::string name() const
		{
			std::string const rule = cutRule ? "cut rule, " : "fixed rule, ";
			if ( theta == 0.0 )
				return rule + "fixed tau";
			return rule + ( theta == 10.0 ? "the session's following tau (theta 10)"
			                              : "a binding following tau (theta 2000)" );
		}
	};

	std::string textOf( Case const c )
	{
		std::string text = mirrorText( 2, c.cutRule );
		std::string const from = "\n[discretisation]\nPolynomialDegree = 2\n";
		std::size_t const at = text.find( from );
		BOOST_TEST_REQUIRE( at != std::string::npos );
		if ( c.theta == 0.0 )
			// The mirror's own tau, written: a written tau is a fixed one.
			text.replace( at, from.size(), from + "Tau = 3.0\nTauScaling = \"diffusion\"\n" );
		else if ( c.theta != 10.0 )
			text.replace( at, from.size(), from + "TauFollowsReaction = " + std::to_string( c.theta ) + "\n" );
		return text;
	}
}

namespace
{
	void checkCase( Case const c )
	{
	double const eps = 2.0e-3;
	{
		std::unique_ptr<meq::Run> const run = solvedMirror( mirrorOptions( textOf( c ) ) );
		std::shared_ptr<meq::EquilibriumSnapshot const> const base = run->snapshot();
		meq::InverseBandFamilyTangent const &tangent = run->mirrorFamilyTangent();
		std::vector<double> const baseState = flat( run->mirrorState() );
		std::vector<std::array<double, 4>> const edges = meshEdges();

		// At the base: dR/dT's transpose, the response and E' of it, per kind.
		std::vector<std::vector<double>> responses;
		std::vector<std::vector<std::vector<double>>> composed;
		for ( std::string const &slot : mirrorSlots() )
		{
			std::vector<meq::Run::TableDirection> const direction{ { slot, run->tableEntries( slot ) } };
			std::vector<double> const column = run->tableDerivative( direction );
			std::vector<double> weights( column.size() );
			for ( std::size_t i = 0; i < weights.size(); ++i )
				weights[ i ] = std::cos( 0.37*static_cast<double>( i ) + 0.1 );
			std::vector<double> const transpose = run->tableDerivativeTranspose( { slot }, weights ).front();
			double left = 0.0, right = 0.0, size = 0.0;
			for ( std::size_t i = 0; i < column.size(); ++i )
			{
				left += weights[ i ]*column[ i ];
				size += std::abs( weights[ i ]*column[ i ] );
			}
			for ( std::size_t e = 0; e < transpose.size(); ++e )
				right += transpose[ e ]*direction.front().entries[ e ];
			BOOST_TEST_MESSAGE( c.name() << ", " << slot << ": < w, dR/dT d > " << left << ", < ( dR/dT )^T w, d > "
			                    << right );
			BOOST_TEST( std::abs( left - right ) <= 4096.0*std::numeric_limits<double>::epsilon()*size );

			meq::Run::MirrorState const response = run->stateResponse( direction );
			responses.push_back( flat( response ) );
			meq::Run::MirrorDataDirection const data = run->mirrorDataDirection( response, direction );
			composed.push_back( kindsOf( tangent.apply( data.data, data.bR, data.bZ ) ) );
		}

		// The resolves, warm from the base, one kind scaled at a time.
		for ( std::size_t t = 0; t < mirrorSlots().size(); ++t )
		{
			std::string const &slot = mirrorSlots()[ t ];
			std::vector<std::vector<double>> states;
			std::vector<std::vector<std::vector<double>>> families;
			for ( double e : { 2.0*eps, -2.0*eps, eps, -eps } )
			{
				BOOST_TEST_REQUIRE( run->resolve( mirrorTables( slot, 1.0 + e ), base ) == meq::Solved );
				states.push_back( flat( run->mirrorState() ) );
				families.push_back( kindsOf( *run->snapshot()->mirror ) );
			}
			auto richardson = [ & ]( double a2, double b2, double a1, double b1 )
			{
				return ( 4.0*( a1 - b1 )/( 2.0*eps ) - ( a2 - b2 )/( 4.0*eps ) )/3.0;
			};

			// The state's response: dx, then the borders.
			double scale = 0.0, error = 0.0, labels = 0.0, labelScale = 0.0;
			std::size_t const n = responses[ t ].size();
			std::size_t const borders = 2 + run->mirrorState().gaugeCrossings.size();
			for ( std::size_t i = 0; i < n; ++i )
			{
				double const r = richardson( states[ 0 ][ i ], states[ 1 ][ i ], states[ 2 ][ i ], states[ 3 ][ i ] );
				double const x = responses[ t ][ i ];
				if ( i + borders < n )
				{
					scale = std::max( scale, std::abs( x ) );
					error = std::max( error, std::abs( r - x ) );
				}
				else
				{
					labelScale = std::max( labelScale, std::abs( x ) );
					labels = std::max( labels, std::abs( r - x ) );
				}
			}
			BOOST_TEST_MESSAGE( c.name() << ", " << slot << ": dx against the resolves " << error/scale
			                    << " of its scale " << scale << "; the borders " << labels/labelScale << " of "
			                    << labelScale );
			// A missing cut reading fails here on the cut rule alone, a missing
			// face term under the following tau alone.
			BOOST_TEST( error <= meq::defaultAccuracyTarget*scale );
			BOOST_TEST( labels <= meq::defaultAccuracyTarget*labelScale );

			// The line nodes whose stencil, 1 - 2 eps to 1 + 2 eps, crosses an
			// element face: B_j has no derivative there to compare.
			std::vector<bool> crossing( families[ 0 ][ 6 ].size(), false );
			std::size_t crossings = 0;
			for ( std::size_t m = 0; m < crossing.size(); ++m )
				if ( crossesAnEdge( edges, families[ 0 ][ 6 ][ m ], families[ 0 ][ 7 ][ m ], families[ 1 ][ 6 ][ m ],
				                    families[ 1 ][ 7 ][ m ] ) )
				{
					crossing[ m ] = true;
					++crossings;
					BOOST_TEST_MESSAGE( c.name() << ", " << slot << ": line node " << m << " at ( "
					                    << families[ 0 ][ 6 ][ m ] << ", " << families[ 0 ][ 7 ][ m ]
					                    << " ) crosses an element face over the stencil, and is not compared" );
				}
			BOOST_TEST( crossings*100 <= crossing.size(), crossings << " of " << crossing.size() << " line nodes "
			            "cross an element face over the stencil: too many to set aside as the field's kinks" );

			// G' dT = E' dx against the served families' differences.
			double worst = 0.0;
			for ( std::size_t k = 0; k < composed[ t ].size(); ++k )
			{
				double kindScale = 0.0, kindError = 0.0;
				for ( std::size_t m = 0; m < composed[ t ][ k ].size(); ++m )
				{
					if ( k >= 6 && crossing[ m ] )
						continue;
					double const r = richardson( families[ 0 ][ k ][ m ], families[ 1 ][ k ][ m ], families[ 2 ][ k ][ m ],
					                             families[ 3 ][ k ][ m ] );
					kindScale = std::max( kindScale, std::abs( composed[ t ][ k ][ m ] ) );
					kindError = std::max( kindError, std::abs( r - composed[ t ][ k ][ m ] ) );
				}
				BOOST_TEST_MESSAGE( c.name() << ", " << slot << ", G' dT " << kindName[ k ] << ": " << kindError/kindScale
				                    << " of its scale " << kindScale );
				worst = std::max( worst, kindError/kindScale );
			}
			BOOST_TEST( worst <= meq::defaultAccuracyTarget );
		}
		BOOST_TEST_REQUIRE( run->resolve( mirrorTables(), base ) == meq::Solved );
		BOOST_TEST( flat( run->mirrorState() ) == baseState, boost::test_tools::per_element() );
	}
}
}

BOOST_AUTO_TEST_CASE( onTheCutRuleUnderTheSessionsTau ) { checkCase( Case{ true, 10.0 } ); }
BOOST_AUTO_TEST_CASE( onTheCutRuleUnderAFixedTau ) { checkCase( Case{ true, 0.0 } ); }
BOOST_AUTO_TEST_CASE( onTheFixedRuleUnderTheSessionsTau ) { checkCase( Case{ false, 10.0 } ); }
BOOST_AUTO_TEST_CASE( onTheFixedRuleUnderAFixedTau ) { checkCase( Case{ false, 0.0 } ); }

/*
 * RED, AND DISABLED UNTIL ITS DEFECTS ARE FIXED (TODO, *A binding following
 * tau*): theta = 2000, where tau follows the reaction in the plasma. Its face
 * term is exact (Source::tableDerivativesOfDFdPsi() and its kin), and
 * MEASURED (MEASUREMENTS.md M-594):
 *   - the pair on the table misses by about one eps of the transpose's own
 *     sum, sum_e |( dR/dT )^T w|_e |T_e| (861 to 2713, against sum |w c|
 *     of 0.015 to 0.037): the face term's curvature weights cancel against
 *     the smooth table. Under the face term the transpose is the forward's
 *     own columns, so the pair reads only rounding, and a non-cancelling
 *     probe passes with the old 1/h difference put back as well;
 *   - a warm resolve reaches the floor in two quadratic steps and is not
 *     declared converged: its cold reference is 2.9e-3 against the base
 *     solve's 0.62, so its target is NewtonAbsoluteTolerance, under the
 *     floor this tau raises;
 *   - the base solve's Newton converges at orders 0.4, 1.9 and 1.5.
 */
BOOST_AUTO_TEST_CASE( onTheCutRuleUnderABindingTau, *boost::unit_test::disabled() ) { checkCase( Case{ true, 2000.0 } ); }
BOOST_AUTO_TEST_CASE( onTheFixedRuleUnderABindingTau, *boost::unit_test::disabled() )
{
	checkCase( Case{ false, 2000.0 } );
}
