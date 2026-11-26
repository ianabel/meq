#ifndef MEQ_TESTS_SESSION_CASES_HPP
#define MEQ_TESTS_SESSION_CASES_HPP

/*
 * THE SESSION'S CASES, shared by RunSession, SessionSmoothness (the
 * assertion) and SessionJumps (the instrument behind M-364), so that each
 * poses the same equilibria: rotating-normalised's rectangle and fixed-d-tcv's
 * MXH boundary with the same RotatingSource, the D density as a table, and
 * the Newton run to the tolerance asked for; and the rotating mirror,
 * tests/data/mirror-rotating.toml -- examples/mirror-rotating.toml at the
 * suite's resolution, the rotating source beside a box on the cut rule by
 * default -- with its four tables handed in, in psi_n, the session's label
 * (MANTA-EQUILIBRIUM-PLAN.md section 8.3, DM1), in the midplane gauge, a
 * mirror session's (DM3): the fixture's ReferenceRadius taken out, so the
 * box's default gauge reads its tables where each surface crosses z = 0 --
 * another plasma than the fixed radius's, as RotatingMirror's midplane
 * variant is, and one the bordered Newton solves quadratically (M-284).
 */

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <regex>
#include <string>
#include <utility>
#include <vector>

#include "mfem.hpp"

#include "meq/BandEdge.hpp"
#include "meq/EquilibriumSnapshot.hpp"
#include "meq/MirrorGeometry.hpp"
#include "meq/Profiles.hpp"
#include "meq/Run.hpp"

#include "SourceTree.hpp"

namespace meq::test::session
{
	inline meq::ProfileTable omega( double value )
	{
		meq::ProfileTable table;
		table.knots = { meq::Knot{ -0.5, value, 0.0 }, meq::Knot{ 1.5, value, 0.0 } };
		return table;
	}

	/// rotating-density-normalised.dat, with the knot at Psi = 0.5 moved by
	/// the relative step h.
	inline meq::ProfileTable density( double h )
	{
		double const scale = 1.0e20;
		meq::ProfileTable table;
		table.knots = { meq::Knot{ -0.2, 0.1*scale, 2.0*scale }, meq::Knot{ 0.0, 0.5*scale, 2.0*scale },
		                meq::Knot{ 0.5, 1.5*scale*( 1.0 + h ), 2.0*scale },
		                meq::Knot{ 1.0, 2.5*scale, 2.0*scale }, meq::Knot{ 1.5, 3.5*scale, 2.0*scale } };
		return table;
	}

	inline std::string tcvRotating()
	{
		// examples/fixed-d-tcv.toml's machine -- an MXH boundary, curved, so
		// the outer surfaces cross the band -- with rotating-normalised's
		// source: RotatingSource is the one MaNTA's tables feed.
		std::string text = meq::test::shippedConfig( "examples/fixed-d-tcv.toml" );
		std::string const density = meq::test::sourcePath( "examples/rotating-density-normalised.dat" );
		std::string const source =
			"[source]\n"
			"Type = \"rotating\"\n"
			"Normalised = true\n"
			"PsiAxis = 0.043\n"
			"ReferenceRadius = 0.9\n"
			"Omega = 4.0e5\n"
			"GGPrime = 0.02\n\n"
			"[[source.species]]\n"
			"Name = \"D\"\n"
			"Mass = 3.3435837768e-27\n"
			"Charge = 1.0\n"
			"Temperature = 1.0\n"
			"TemperatureScale = 1.602176634e-16\n"
			"DensityFile = \"" + density + "\"\n"
			"DensityScale = 1.0e20\n\n"
			"[[source.species]]\n"
			"Name = \"e\"\n"
			"Mass = 9.1093837015e-31\n"
			"Charge = -1.0\n"
			"Temperature = 0.8\n"
			"TemperatureScale = 1.602176634e-16\n"
			"Neutralising = true\n\n";
		text = std::regex_replace( text, std::regex( R"(\n\[source\]\n[\s\S]*?\n(?=\[solver\]))" ),
		                           "\n" + source );
		text = std::regex_replace( text, std::regex( R"(RefinementLevels = 2)" ),
		                           "RefinementLevels = 1" );
		text = std::regex_replace( text, std::regex( R"(\nAmplitude = [0-9.eE+-]+)" ),
		                           "\nAmplitude = 0.043" );
		return text;
	}

	/// The configuration with the D density's scale taken into its table, so
	/// the table can be handed in, and the Newton's relative tolerance set.
	inline std::string adapted( std::string text, double tolerance )
	{
		text = std::regex_replace( text, std::regex( R"(\nDensityScale = 1.0e20\n)" ), "\n" );
		char line[ 64 ];
		std::snprintf( line, sizeof line, "\nNewtonRelativeTolerance = %.1e\n", tolerance );
		return std::regex_replace( text, std::regex( R"(\nNewtonRelativeTolerance = [0-9.eE+-]+\n)" ),
		                           line );
	}

	inline std::unique_ptr<meq::Run> solvedRun( std::string const &path, std::string const &text )
	{
		meq::RunOptions options;
		options.configPath = path;
		options.configText = text;
		options.profiles = { { "species.D.Density", density( 0.0 ) } };
		options.version = "session";
		auto run = std::make_unique<meq::Run>( options );
		BOOST_TEST_REQUIRE( run->prepare() == meq::Solved );
		BOOST_TEST_REQUIRE( run->solve() == meq::Solved );
		return run;
	}

	// ---- the rotating mirror ------------------------------------------------

	/// The mirror's four tables, by slot: Omega, both temperatures and the
	/// electron density (the deuterium is the neutralising species).
	inline std::vector<std::string> const &mirrorSlots()
	{
		static std::vector<std::string> const slots = { "Omega", "species.electron.Density",
		                                                "species.electron.Temperature",
		                                                "species.deuterium.Temperature" };
		return slots;
	}

	/// The reference table behind @a slot, tools/geq-benchmark's, in Psi.
	inline std::string mirrorTableFile( std::string const &slot )
	{
		std::string const directory = "tools/geq-benchmark/reference/rotating/";
		if ( slot == "Omega" )
			return meq::test::sourcePath( directory + "omega.dat" );
		if ( slot == "species.electron.Density" )
			return meq::test::sourcePath( directory + "n_electron.dat" );
		if ( slot == "species.electron.Temperature" )
			return meq::test::sourcePath( directory + "T_electron.dat" );
		return meq::test::sourcePath( directory + "T_deuterium.dat" );
	}

	/// The table for @a slot scaled by @a factor, re-knotted in psi_n = 1 - Psi
	/// exactly (the knots reversed, each slope's sign changed): the label a
	/// session is handed its tables in.
	inline meq::ProfileTable mirrorTable( std::string const &slot, double factor = 1.0 )
	{
		std::vector<meq::Knot> const knots = meq::SplineProfile::fromFile( mirrorTableFile( slot ) ).knots();
		meq::ProfileTable table;
		table.abscissa = meq::ProfileAbscissa::PsiN;
		for ( auto knot = knots.rbegin(); knot != knots.rend(); ++knot )
			table.knots.push_back( meq::Knot{ 1.0 - knot->psi, factor*knot->value,
			                                  -factor*knot->derivative } );
		return table;
	}

	/// The table for @a slot scaled by @a factor ON THE BAND [ alpha,
	/// 1 - alpha ] alone, as MaNTA hands a profile over: its value and slope
	/// in psi_n at @a knots equal steps, the ends on the band's exactly.
	inline meq::BandProfile mirrorBand( std::string const &slot, double factor = 1.0,
	                                    double alpha = meq::mirrorBandEdgeDefault, int knots = 129 )
	{
		meq::SplineProfile const inPsi = meq::SplineProfile::fromFile( mirrorTableFile( slot ) );
		meq::BandProfile band;
		for ( int i = 0; i < knots; ++i )
		{
			double const x = i == knots - 1 ? 1.0 - alpha
			                                : alpha + ( 1.0 - 2.0*alpha )*i/static_cast<double>( knots - 1 );
			band.x.push_back( x );
			band.value.push_back( factor*inPsi( 1.0 - x ) );
			band.derivative.push_back( -factor*inPsi.prime( 1.0 - x ) );
		}
		return band;
	}

	/// All four tables, @a slot's scaled by @a factor.
	inline meq::ProfileTables mirrorTables( std::string const &slot = "", double factor = 1.0 )
	{
		meq::ProfileTables out;
		for ( std::string const &name : mirrorSlots() )
			out[ name ] = mirrorTable( name, name == slot ? factor : 1.0 );
		return out;
	}

	/// Where the mirror cases write, and the mesh they share: the fixture's
	/// own, made once by meq-run under a name no other suite uses.
	inline char const *mirrorScratch()
	{
		return "session-mirror";
	}

	/// The fixture at degree @a degree, on the cut rule or the fixed rule, its
	/// Newton to @a relative and @a absolute (unchanged where negative), its
	/// output under mirrorScratch().
	inline std::string mirrorText( int degree, bool cutRule, double relative = -1.0,
	                               double absolute = -1.0 )
	{
		std::string text = meq::test::shippedConfig( "tests/data/mirror-rotating.toml" );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "the mirror fixture has no " << from );
			text.replace( at, from.size(), to );
		};
		replace( "\nFile = \"mirror-rotating.msh\"\n", "\nFile = \"session-mirror.msh\"\n" );
		replace( "\nReferenceRadius = 0.213\n", "\n" );
		replace( "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( degree )
		                                      + ( cutRule ? "\n" : "\nCutRule = false\n" ) );
		replace( "\nDirectory = \".\"\n", "\nDirectory = \"" + std::string( mirrorScratch() ) + "\"\n" );
		// MEQ_SESSION_COMPENSATE, an instrument: MFEM's compensated residual
		// and assembly (M-SESSION-14).
		if ( std::getenv( "MEQ_SESSION_COMPENSATE" ) != nullptr )
			replace( "\nNewtonMaxIterations", "\nCompensatedResidual = true\nCompensatedAssembly = true\nNewtonMaxIterations" );
		char line[ 96 ];
		if ( relative > 0.0 )
		{
			std::snprintf( line, sizeof line, "\nNewtonRelativeTolerance = %.1e\n", relative );
			replace( "\nNewtonRelativeTolerance = 1.0e-12\n", line );
		}
		if ( absolute > 0.0 )
		{
			std::snprintf( line, sizeof line, "\nNewtonAbsoluteTolerance = %.1e\n", absolute );
			replace( "\nNewtonAbsoluteTolerance = 1.0e-14\n", line );
		}
		return text;
	}

	/**
	 * WHAT A RUN DELIVERS, AGAINST ANOTHER RUN OF THE SAME PROBLEM: the total
	 * flux psi = psi_h + psi_c and B on an n x n lattice over [ rMin, rMax ]
	 * x [ zMin, zMax ], at the nodes both runs call inside and not
	 * extrapolated (meq::Run::sampleAt(), the .nc grid's sampling), each
	 * against its own largest value over those nodes; B as the larger of its
	 * two components' gaps. Single is judged against double, and a warm
	 * resolve against a cold solve, on these and not on the remainder psi_h
	 * against its own largest (TODO: the DtN rows' conductor moments).
	 */
	struct DeliveredGap
	{
		double psi = 0.0, b = 0.0;
		int nodes = 0;
	};

	inline DeliveredGap deliveredGap( meq::Run &a, meq::Run &b, double rMin, double rMax, double zMin, double zMax,
	                                  int n = 41 )
	{
		std::vector<double> radius, z;
		for ( int i = 0; i < n; ++i )
			for ( int j = 0; j < n; ++j )
			{
				radius.push_back( rMin + ( rMax - rMin )*( i + 0.5 )/n );
				z.push_back( zMin + ( zMax - zMin )*( j + 0.5 )/n );
			}
		meq::Run::Samples const x = a.sampleAt( radius, z ), y = b.sampleAt( radius, z );
		double psiGap = 0.0, psiScale = 0.0, bGap = 0.0, bScale = 0.0;
		DeliveredGap out;
		for ( std::size_t k = 0; k < radius.size(); ++k )
		{
			if ( !x.inside[ k ] || !y.inside[ k ] || x.extrapolated[ k ] || y.extrapolated[ k ] )
				continue;
			++out.nodes;
			psiGap = std::max( psiGap, std::abs( x.psi[ k ] - y.psi[ k ] ) );
			psiScale = std::max( psiScale, std::abs( y.psi[ k ] ) );
			bGap = std::max( { bGap, std::abs( x.bR[ k ] - y.bR[ k ] ), std::abs( x.bZ[ k ] - y.bZ[ k ] ) } );
			bScale = std::max( { bScale, std::abs( y.bR[ k ] ), std::abs( y.bZ[ k ] ) } );
		}
		out.psi = psiScale > 0.0 ? psiGap/psiScale : 0.0;
		out.b = bScale > 0.0 ? bGap/bScale : 0.0;
		return out;
	}

	/// max | a - b | over max | b |, each vector against its own scale.
	inline double ownScaleGap( std::vector<double> const &a, std::vector<double> const &b )
	{
		BOOST_TEST_REQUIRE( a.size() == b.size() );
		double gap = 0.0, scale = 0.0;
		for ( std::size_t i = 0; i < a.size(); ++i )
		{
			gap = std::max( gap, std::abs( a[ i ] - b[ i ] ) );
			scale = std::max( scale, std::abs( b[ i ] ) );
		}
		return scale > 0.0 ? gap/scale : gap;
	}

	/// MEQ's accuracy target for a delivered quantity, 5e-7 of its own
	/// scale, in every build: the test-side reader of the default target,
	/// the one place the session's checks read it. It reads [accuracy]
	/// Target's default once that lands (feature/accuracy-target), in this
	/// one line.
	inline double accuracyTarget()
	{
		return 5.0e-7;
	}

	/// Whether an open-line column is the trace's own accuracy -- a residual
	/// or a tolerance, set by the trace's tolerances and not by the
	/// equilibrium -- and not a quantity of the field.
	inline bool isProvenanceColumn( std::string const &name )
	{
		return name == "status_tolerance" || name == "fit_distance" || name == "worst_residual"
		       || name == "field_fit_residual";
	}

	/// Every field column of the open lines, per-line and per-node, by name.
	inline std::vector<std::pair<std::string, std::vector<double>>> fieldColumns( meq::MirrorGeometry const &family )
	{
		std::vector<std::pair<std::string, std::vector<double>>> out;
		for ( meq::MirrorLineColumn const &column : meq::mirrorLineColumns() )
		{
			if ( isProvenanceColumn( column.name ) )
				continue;
			std::vector<double> values;
			for ( meq::MirrorFieldLine const &line : family.lines )
				values.push_back( column.of( line ) );
			out.emplace_back( column.name, values );
		}
		for ( meq::MirrorNodeColumn const &column : meq::mirrorNodeColumns() )
		{
			std::vector<double> values;
			for ( meq::MirrorFieldLine const &line : family.lines )
				values.insert( values.end(), ( line.*column.member ).begin(), ( line.*column.member ).end() );
			out.emplace_back( column.name, values );
		}
		return out;
	}

	/**
	 * WHAT A RUN DELIVERS, AS A RECORD: the total flux and B on an n x n
	 * lattice (Run::sampleAt(), each node valid where it is inside and not
	 * extrapolated), the labels, the midplane gauge's knots and the open
	 * lines' field columns. What a single run is judged by against double's
	 * answer to the same problem, which tests/data/session holds.
	 */
	struct Delivered
	{
		double rMin = 0.0, rMax = 0.0, zMin = 0.0, zMax = 0.0;
		int n = 0;
		std::vector<int> valid;
		std::vector<double> psi, bR, bZ;
		std::vector<double> labels;
		std::vector<double> knots;
		std::vector<std::pair<std::string, std::vector<double>>> columns;
	};

	inline Delivered deliveredOf( meq::Run &run, meq::EquilibriumSnapshot const &snapshot, double rMin, double rMax,
	                              double zMin, double zMax, int n = 41 )
	{
		Delivered out;
		out.rMin = rMin;
		out.rMax = rMax;
		out.zMin = zMin;
		out.zMax = zMax;
		out.n = n;
		std::vector<double> radius, z;
		for ( int i = 0; i < n; ++i )
			for ( int j = 0; j < n; ++j )
			{
				radius.push_back( rMin + ( rMax - rMin )*( i + 0.5 )/n );
				z.push_back( zMin + ( zMax - zMin )*( j + 0.5 )/n );
			}
		meq::Run::Samples const x = run.sampleAt( radius, z );
		for ( std::size_t k = 0; k < radius.size(); ++k )
		{
			out.valid.push_back( x.inside[ k ] && !x.extrapolated[ k ] ? 1 : 0 );
			out.psi.push_back( x.psi[ k ] );
			out.bR.push_back( x.bR[ k ] );
			out.bZ.push_back( x.bZ[ k ] );
		}
		if ( snapshot.hasPsiInner )
			out.labels = { snapshot.psiInner, snapshot.psiBoundary };
		else
			out.labels = { snapshot.psiAxis, snapshot.psiBoundary };
		out.knots = snapshot.midplaneGaugeCrossings;
		if ( snapshot.mirror )
			out.columns = fieldColumns( *snapshot.mirror );
		return out;
	}

	/// One record against another, each quantity against its own scale (the
	/// second's): psi and B over the nodes both call valid, B as the larger
	/// of its components' gaps; each label against the labels' largest; the
	/// knots; and each field column, the worst named.
	struct RecordGap
	{
		double psi = 0.0, b = 0.0, labels = 0.0, knots = 0.0, columns = 0.0;
		int nodes = 0;
		std::string worstColumn;

		double worst() const
		{
			return std::max( { psi, b, labels, knots, columns } );
		}
	};

	inline RecordGap recordGap( Delivered const &a, Delivered const &b )
	{
		BOOST_TEST_REQUIRE( ( a.n == b.n && a.rMin == b.rMin && a.rMax == b.rMax && a.zMin == b.zMin
		                      && a.zMax == b.zMax ), "two records on different lattices" );
		RecordGap out;
		double psiGap = 0.0, psiScale = 0.0, bGap = 0.0, bScale = 0.0;
		for ( std::size_t k = 0; k < a.valid.size(); ++k )
		{
			if ( !a.valid[ k ] || !b.valid[ k ] )
				continue;
			++out.nodes;
			psiGap = std::max( psiGap, std::abs( a.psi[ k ] - b.psi[ k ] ) );
			psiScale = std::max( psiScale, std::abs( b.psi[ k ] ) );
			bGap = std::max( { bGap, std::abs( a.bR[ k ] - b.bR[ k ] ), std::abs( a.bZ[ k ] - b.bZ[ k ] ) } );
			bScale = std::max( { bScale, std::abs( b.bR[ k ] ), std::abs( b.bZ[ k ] ) } );
		}
		out.psi = psiScale > 0.0 ? psiGap/psiScale : psiGap;
		out.b = bScale > 0.0 ? bGap/bScale : bGap;
		out.labels = ownScaleGap( a.labels, b.labels );
		BOOST_TEST_REQUIRE( a.knots.size() == b.knots.size() );
		out.knots = a.knots.empty() ? 0.0 : ownScaleGap( a.knots, b.knots );
		BOOST_TEST_REQUIRE( a.columns.size() == b.columns.size() );
		for ( std::size_t c = 0; c < a.columns.size(); ++c )
		{
			BOOST_TEST_REQUIRE( a.columns[ c ].first == b.columns[ c ].first );
			double const gap = ownScaleGap( a.columns[ c ].second, b.columns[ c ].second );
			if ( gap >= out.columns )
			{
				out.columns = gap;
				out.worstColumn = a.columns[ c ].first;
			}
		}
		return out;
	}

	/// Where double's records live, inputs to the session's checks:
	/// tests/data/session/<name>.txt.
	inline std::string referencePath( std::string const &name )
	{
		return meq::test::sourcePath( "tests/data/session/" + name + ".txt" );
	}

	/**
	 * THE TOOL THAT MAKES THE REFERENCES: the double build's own run of the
	 * same case with MEQ_SESSION_WRITE_REFERENCE naming a directory writes
	 * each cold solve's record there as <name>.txt, every value to 17
	 * digits (tests/data/session/README). Refused in single, whose answer is
	 * what the references judge.
	 */
	inline void writeReferenceIfAsked( std::string const &name, Delivered const &record )
	{
		char const *const directory = std::getenv( "MEQ_SESSION_WRITE_REFERENCE" );
		if ( directory == nullptr )
			return;
		BOOST_TEST_REQUIRE( sizeof( mfem::real_t ) == sizeof( double ),
			"MEQ_SESSION_WRITE_REFERENCE writes double's answer; this build is single" );
		std::filesystem::create_directories( directory );
		std::ofstream out( std::string( directory ) + "/" + name + ".txt" );
		out.precision( 17 );
		out << "lattice " << record.rMin << " " << record.rMax << " " << record.zMin << " " << record.zMax << " "
		    << record.n << "\n";
		for ( std::size_t k = 0; k < record.valid.size(); ++k )
			out << record.valid[ k ] << " " << record.psi[ k ] << " " << record.bR[ k ] << " " << record.bZ[ k ]
			    << "\n";
		auto list = [ & ]( char const *what, std::vector<double> const &values )
		{
			out << what << " " << values.size();
			for ( double const v : values )
				out << " " << v;
			out << "\n";
		};
		list( "labels", record.labels );
		list( "knots", record.knots );
		out << "columns " << record.columns.size() << "\n";
		for ( auto const &column : record.columns )
		{
			out << column.first << " ";
			list( "", column.second );
		}
		BOOST_TEST_REQUIRE( out.good(), "could not write " << directory << "/" << name << ".txt" );
	}

	inline Delivered readReference( std::string const &name )
	{
		std::string const path = referencePath( name );
		std::ifstream in( path );
		BOOST_TEST_REQUIRE( in.good(), "no double reference " << path << ": run this case in the double build "
			"with MEQ_SESSION_WRITE_REFERENCE=<source>/tests/data/session (tests/data/session/README)" );
		Delivered out;
		std::string word;
		in >> word >> out.rMin >> out.rMax >> out.zMin >> out.zMax >> out.n;
		BOOST_TEST_REQUIRE( word == "lattice" );
		std::size_t const nodes = static_cast<std::size_t>( out.n )*static_cast<std::size_t>( out.n );
		out.valid.resize( nodes );
		out.psi.resize( nodes );
		out.bR.resize( nodes );
		out.bZ.resize( nodes );
		for ( std::size_t k = 0; k < nodes; ++k )
			in >> out.valid[ k ] >> out.psi[ k ] >> out.bR[ k ] >> out.bZ[ k ];
		auto list = [ & ]( std::vector<double> &values )
		{
			std::size_t count = 0;
			in >> count;
			values.resize( count );
			for ( double &v : values )
				in >> v;
		};
		in >> word;
		BOOST_TEST_REQUIRE( word == "labels" );
		list( out.labels );
		in >> word;
		BOOST_TEST_REQUIRE( word == "knots" );
		list( out.knots );
		std::size_t columns = 0;
		in >> word >> columns;
		BOOST_TEST_REQUIRE( word == "columns" );
		out.columns.resize( columns );
		for ( auto &column : out.columns )
		{
			in >> column.first;
			list( column.second );
		}
		BOOST_TEST_REQUIRE( !in.fail(), "a malformed reference " << path );
		return out;
	}

	/**
	 * THE SESSION'S ACCURACY CHECK (the user's rule): a warm resolve and a
	 * cold solve of the same problem, each against double's answer to it
	 * within accuracyTarget() on every delivered quantity, and against each
	 * other within twice that, the consequence. In double the reference is
	 * this build's own answer, to its round-off. With
	 * MEQ_SESSION_WRITE_REFERENCE the cold record is written first.
	 */
	inline void judgeAgainstDouble( std::string const &name, Delivered const &warm, Delivered const &cold )
	{
		writeReferenceIfAsked( name, cold );
		Delivered const reference = readReference( name );
		RecordGap const w = recordGap( warm, reference ), c = recordGap( cold, reference ),
		                pair = recordGap( warm, cold );
		auto line = [ & ]( char const *what, RecordGap const &g )
		{
			std::printf( "    %-26s psi %.3e, B %.3e over %d nodes, labels %.3e, knots %.3e, lines %.3e%s%s%s\n",
			             what, g.psi, g.b, g.nodes, g.labels, g.knots, g.columns, g.worstColumn.empty() ? "" : " (",
			             g.worstColumn.c_str(), g.worstColumn.empty() ? "" : ")" );
		};
		std::printf( "  %s, each delivered quantity against its own scale:\n", name.c_str() );
		line( "warm against double", w );
		line( "cold against double", c );
		line( "warm against cold", pair );
		std::fflush( stdout );
		double const target = accuracyTarget();
		BOOST_TEST_REQUIRE( w.nodes > 0 );
		BOOST_TEST( w.worst() < target, name << ": the warm resolve is " << w.worst() << " from double's answer" );
		BOOST_TEST( c.worst() < target, name << ": the cold solve is " << c.worst() << " from double's answer" );
		BOOST_TEST( pair.worst() < 2.0*target, name << ": warm and cold are " << pair.worst() << " apart" );
	}

#ifdef MEQ_RUN_PATH
	/// The mirror's mesh, made by meq-run once per process.
	inline void makeMirrorMesh()
	{
		static bool made = false;
		if ( made )
			return;
		std::filesystem::create_directories( mirrorScratch() );
		std::string const config = std::string( mirrorScratch() ) + "/mesh.toml";
		std::ofstream( config ) << mirrorText( 2, true );
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " "
		                                  + config + " > " + mirrorScratch() + "/mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make the mirror's mesh; see "
		                    << mirrorScratch() << "/mesh.log" );
		made = true;
	}

	/// The mirror's options: @a text, its four tables (with @a tables over
	/// them), the mesh made.
	inline meq::RunOptions mirrorOptions( std::string const &text,
	                                      meq::ProfileTables const &tables = {} )
	{
		makeMirrorMesh();
		meq::RunOptions options;
		options.configPath = std::string( mirrorScratch() ) + "/session.toml";
		options.configText = text;
		options.profiles = mirrorTables();
		for ( auto const &entry : tables )
			options.profiles[ entry.first ] = entry.second;
		options.meshReady = true;
		options.version = "session";
		return options;
	}

	inline std::unique_ptr<meq::Run> solvedMirror( meq::RunOptions const &options )
	{
		auto run = std::make_unique<meq::Run>( options );
		BOOST_TEST_REQUIRE( run->prepare() == meq::Solved );
		BOOST_TEST_REQUIRE( run->solve() == meq::Solved );
		return run;
	}
#endif
}

#endif // MEQ_TESTS_SESSION_CASES_HPP
