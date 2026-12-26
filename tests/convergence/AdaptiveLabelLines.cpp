// ADAPTIVE-SESSION-PLAN.md AS-1: THE ADAPTIVE LOOP REFINES A MIRROR'S LABEL
// LINES WHERE F JUMPS THERE, AND THE FIELD ON THEM FOLLOWS ITS LABEL TERM.
//
// The case is `gf1-jump` (Gf1Jump.hpp, MIRROR-BAND-PLAN.md MB-1): F jumps
// at both labels, so q_h carries an O( h_K ) error in every element a label
// cuts, whatever the degree (M-636), and Doerfler on eta passes those
// elements by (M-641). The label term, meq::ResidualEstimator::
// labelIndicator(), e_K = c h_K max |[F]|/( k R |B| ), marks every cut
// element above SessionMargin times [accuracy] Target beside Doerfler's set
// (M-681, M-683). Through meq::Run at k = 2 and 3, PlasmaSize 0.1, the
// driver's loop stopped after n cycles for n = 1, 2, ..., each a run of its
// own (the loop is deterministic, so run n's answer is cycle n - 1's):
//
//   1. THE LABEL TERM HALVES WHERE IT MARKS, as O( h ) under bisection
//      asks: after a cycle it marked on, its largest is under 0.6 of what it
//      was or under its threshold, the largest of the elements it did not
//      mark (M-683: 0.497 to 0.525 where every largest was marked), and the
//      loop at Target 1e-3 stops marking by it within the cycles run.
//   2. THE FIELD OVER THE ELEMENT HOLDING EACH MIDPLANE LABEL POINT,
//      (0.1, 0) and (0.35, 0), where the electrode and the limiter put the
//      labels exactly, follows that element's term: true over e_K in one
//      band on every cycle after the opening mesh's, both labels, both
//      degrees, true being B's relative error in L2 over the element, as
//      e_K estimates it. The error AT the point is printed, not asserted: it
//      is a signed difference, and on some meshes the point sits beside its
//      zero (0.01 of e_K on the image's half-disc, M-782). The judge is the
//      same loop at Target 1e-4, run until its label term is under its own
//      threshold. The band is measured (MEASUREMENTS.md M-782, on two
//      half-discs), then asserted. On the opening mesh the field's error
//      away from the labels is larger than the label term (B_midplane 1.0e-2
//      to 1.6e-2 at psi_N 0.5 and 0.75 at k = 2, M-684), so its row is
//      printed, not asserted.
//   3. THE ELEMENTS A LABEL CUTS SHRINK WHEREVER THE TERM MARKED: their
//      median diameter falls on the cycle after one it marked on.
//   4. THE TERM IS THE SAME BITS AT ONE THREAD AND FOUR, element by
//      element, on the opening mesh (memcmp of element_label_estimate), the
//      two solves under PARDISO's reproducible mode so that the state they
//      estimate is the same bits.
//
// And where F is continuous at the labels, on `gf1` and the shipped
// `control`, the term never reaches its threshold: it adds nothing to
// Doerfler's set.
//
// WHAT IT DOES NOT COVER. The served lines (the band, `_surfaces.nc`): B
// and dR/dV along the label lines, V' and L, which the band reads off the
// whole line; M-684 measures B along the lines on the driver's runs, and the
// band itself stops at its cap on these meshes (M-683). The judge is the same
// estimator on a finer mesh, not an independent reference: M-682's line
// backs it at the two midplane points only. The stop on the target (AS-2).

#define BOOST_TEST_MODULE AdaptiveLabelLines
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "Gf1Jump.hpp"
#include "SourceTree.hpp"

#include "meq/Dataset.hpp"
#include "meq/Run.hpp"

#include <mfem.hpp>
#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#ifndef MEQ_RUN_PATH
#error "AdaptiveLabelLines makes its meshes with meq-run; tests/CMakeLists.txt defines MEQ_RUN_PATH"
#endif

namespace
{
	char const *const scratch = "adaptive-label-lines-scratch";
	char const *const writer = "tests/convergence/AdaptiveLabelLines.cpp";
	/// [adaptivity] SessionMargin's default, the threshold's share of Target.
	double const sessionMargin = 0.5;
	/// The loop's cycles at most, for a run that has not stopped marking.
	int const cycleCap = 12;
	/// The label points: the electrode's and the limiter's.
	std::array<double, 2> const labelR = { 0.1, 0.35 };

	enum class Case
	{
		Gf1Jump,
		Gf1,
		Control
	};

	char const *caseName( Case c )
	{
		return c == Case::Gf1Jump ? "gf1-jump" : c == Case::Gf1 ? "gf1" : "control";
	}

	void replace( std::string &text, std::string const &from, std::string const &to )
	{
		std::size_t const at = text.find( from );
		BOOST_TEST_REQUIRE( at != std::string::npos, "the configuration has no " << from );
		text.replace( at, from.size(), to );
	}

	/// @a c's configuration at degree @a degree, PlasmaSize 0.1, its own mesh
	/// @a mesh, the driver's loop for @a cycles cycles at Target @a target
	/// (Doerfler 0.6, TargetError 1e-9 so that the cycles run out first).
	std::string configText( Case c, int degree, std::string const &mesh, double target, int cycles )
	{
		std::string text;
		if ( c == Case::Control )
		{
			text = meq::test::shippedConfig( "examples/mirror-rotating.toml" );
			replace( text, "File = \"mirror-rotating.msh\"", "File = \"" + mesh + "\"" );
			replace( text, "PlasmaSize = 0.02\n", "PlasmaSize = 0.1\n" );
		}
		else
		{
			text = c == Case::Gf1Jump ? meq::test::gf1jump::configText( scratch, writer )
			                          : meq::test::shippedConfig( std::string( meq::test::gf1jump::caseDirectory )
			                                                      + "/meq.toml" );
			replace( text, "File = \"mirror-gf1.msh\"", "File = \"" + mesh + "\"" );
		}
		replace( text, "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( degree ) + "\n" );
		replace( text, "\nDirectory = \".\"\n", "\nDirectory = \"" + std::string( scratch ) + "\"\n" );
		char block[ 256 ];
		std::snprintf( block, sizeof block,
		               "\n[adaptivity]\nEnabled = true\nMaxIterations = %d\nStrategy = \"doerfler\"\nTheta = 0.6\n"
		               "TargetError = 1e-9\n\n[accuracy]\nTarget = %.17g\n", cycles, target );
		return text + block;
	}

	/// One run's answer: its last cycle's label term, per element and
	/// largest, its mesh, and |B| at the two label points.
	struct Answer
	{
		int elements = 0;
		double label = -1.0;
		std::vector<double> perElement;
		std::unique_ptr<mfem::Mesh> mesh;
		std::array<double, 2> field{};
		/// e_K of the element holding each label point.
		std::array<double, 2> pointLabel{};
		/// That element's quadrature points, physical, their weights times
		/// the Jacobian, and B_R, B_Z there: the field's error over the
		/// element, against the judge (elementError()).
		std::array<std::vector<double>, 2> quadR, quadZ, quadWeight, quadBR, quadBZ;
		/// The elements a label cuts with a nonzero term, and their median
		/// diameter.
		int cut = 0;
		double medianCut = 0.0;
	};

	double diameter( mfem::Mesh &mesh, int e )
	{
		mfem::Array<int> vertices;
		mesh.GetElementVertices( e, vertices );
		double out = 0.0;
		for ( int i = 0; i < vertices.Size(); ++i )
			for ( int j = i + 1; j < vertices.Size(); ++j )
			{
				double const *a = mesh.GetVertex( vertices[ i ] ), *b = mesh.GetVertex( vertices[ j ] );
				out = std::max( out, std::hypot( a[ 0 ] - b[ 0 ], a[ 1 ] - b[ 1 ] ) );
			}
		return out;
	}

	/// @a c at @a degree and Target @a target, the loop stopped after
	/// @a cycles cycles, on @a threads threads; with @a reproducible, PARDISO
	/// in its reproducible mode at that count.
	Answer solve( Case c, int degree, double target, int cycles, int threads = 0, int reproducible = 0,
	              std::unique_ptr<meq::Run> *keep = nullptr )
	{
		std::filesystem::create_directories( scratch );
		char tag[ 96 ];
		std::snprintf( tag, sizeof tag, "%s-k%d-T%g-n%d-t%d-r%d", caseName( c ), degree, target, cycles, threads,
		               reproducible );
		std::string const mesh = std::string( "adaptive-label-lines-" ) + caseName( c ) + ".msh";
		std::string text = configText( c, degree, mesh, target, cycles );
		if ( reproducible > 0 )
			replace( text, "\n[solver]\n", "\n[solver]\nTraceSolverReproducible = " + std::to_string( reproducible )
			                                   + "\n" );
		std::string const config = std::string( scratch ) + "/" + tag + ".toml";
		std::ofstream( config ) << text;
		if ( !std::filesystem::exists( mesh ) )
		{
			int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
			                                  + config + " > " + scratch + "/" + tag + "-mesh.log 2>&1" ).c_str() );
			BOOST_TEST_REQUIRE( status == 0, "meq-run did not make " << mesh << "; see " << scratch << "/" << tag
			                                 << "-mesh.log" );
		}
		meq::RunOptions options;
		options.configPath = config;
		options.configText = text;
		options.meshReady = true;
		options.version = "AdaptiveLabelLines";
		int const held = omp_get_max_threads();
		if ( threads > 0 )
			omp_set_num_threads( threads );
		auto owned = std::make_unique<meq::Run>( options );
		meq::Run &run = *owned;
		BOOST_TEST_REQUIRE( run.prepare() == 0, tag << " did not prepare" );
		BOOST_TEST_REQUIRE( run.solve() == 0, tag << " did not solve" );
		BOOST_TEST_REQUIRE( run.writeRestart( std::string( scratch ) + "/" + tag ) == 0, tag << " did not write" );
		omp_set_num_threads( held );

		meq::Dataset const &data = *run.dataset();
		Answer out;
		meq::DatasetAttribute const *label = data.attribute( "adaptive_label_estimate" );
		BOOST_TEST_REQUIRE( label != nullptr, tag << "'s file has no adaptive_label_estimate" );
		out.label = std::get<std::vector<double>>( label->value ).at( 0 );
		meq::DatasetVariable const *perElement = data.variable( "element_label_estimate" );
		BOOST_TEST_REQUIRE( perElement != nullptr, tag << "'s file has no element_label_estimate" );
		out.perElement = std::get<std::vector<double>>( perElement->values );
		meq::DatasetVariable const *meshText = data.variable( "mesh" );
		BOOST_TEST_REQUIRE( meshText != nullptr );
		std::istringstream in( std::get<std::vector<std::string>>( meshText->values ).at( 0 ) );
		out.mesh = std::make_unique<mfem::Mesh>( in );
		out.elements = out.mesh->GetNE();
		BOOST_TEST_REQUIRE( static_cast<int>( out.perElement.size() ) == out.elements );

		meq::Run::Samples const samples = run.sampleAt( { labelR[ 0 ], labelR[ 1 ] }, { 0.0, 0.0 } );
		mfem::DenseMatrix points( 2, 2 );
		for ( int i = 0; i < 2; ++i )
		{
			BOOST_TEST_REQUIRE( ( samples.inside[ static_cast<std::size_t>( i ) ] != 0 ) );
			out.field[ static_cast<std::size_t>( i ) ] = std::hypot( samples.bR[ static_cast<std::size_t>( i ) ],
			                                                          samples.bZ[ static_cast<std::size_t>( i ) ] );
			points( 0, i ) = labelR[ static_cast<std::size_t>( i ) ];
			points( 1, i ) = 0.0;
		}
		mfem::Array<int> elements;
		mfem::Array<mfem::IntegrationPoint> where;
		out.mesh->FindPoints( points, elements, where, false );
		for ( int i = 0; i < 2; ++i )
		{
			BOOST_TEST_REQUIRE( elements[ i ] >= 0, tag << ": no element holds the label point " << i );
			std::size_t const at = static_cast<std::size_t>( i );
			out.pointLabel[ at ] = out.perElement[ static_cast<std::size_t>( elements[ i ] ) ];
			mfem::IsoparametricTransformation transformation;
			out.mesh->GetElementTransformation( elements[ i ], &transformation );
			mfem::IntegrationRule const &rule
				= mfem::IntRules.Get( out.mesh->GetElementBaseGeometry( elements[ i ] ), 2*degree + 6 );
			for ( int q = 0; q < rule.GetNPoints(); ++q )
			{
				mfem::IntegrationPoint const &ip = rule.IntPoint( q );
				transformation.SetIntPoint( &ip );
				mfem::Vector x( 2 );
				transformation.Transform( ip, x );
				out.quadR[ at ].push_back( x( 0 ) );
				out.quadZ[ at ].push_back( x( 1 ) );
				out.quadWeight[ at ].push_back( ip.weight*transformation.Weight() );
			}
			meq::Run::Samples const own = run.sampleAt( out.quadR[ at ], out.quadZ[ at ] );
			for ( std::size_t q = 0; q < own.bR.size(); ++q )
				BOOST_TEST_REQUIRE( ( own.inside[ q ] != 0 ), tag << ": a quadrature point of the element holding "
				                                              "label point " << i << " is outside" );
			out.quadBR[ at ] = own.bR;
			out.quadBZ[ at ] = own.bZ;
		}
		std::vector<double> sizes;
		for ( int e = 0; e < out.elements; ++e )
			if ( out.perElement[ static_cast<std::size_t>( e ) ] > 0.0 )
				sizes.push_back( diameter( *out.mesh, e ) );
		out.cut = static_cast<int>( sizes.size() );
		if ( !sizes.empty() )
		{
			std::nth_element( sizes.begin(), sizes.begin() + static_cast<long>( sizes.size()/2 ), sizes.end() );
			out.medianCut = sizes[ sizes.size()/2 ];
		}
		if ( keep != nullptr )
			*keep = std::move( owned );
		return out;
	}

	/// THE FIELD'S ERROR OVER THE ELEMENT HOLDING LABEL POINT @a i, relative:
	/// || B_h - B_judge ||_{L2(K)}/|| B_judge ||_{L2(K)}, B as vectors, on
	/// @a a's mesh, the judge sampled at @a a's quadrature points. It is
	/// what e_K estimates, the error over K; the error AT one point is a
	/// signed difference that passes through zero as the mesh changes (M-782).
	double elementError( Answer const &a, std::size_t i, meq::Run &judge )
	{
		meq::Run::Samples const reference = judge.sampleAt( a.quadR[ i ], a.quadZ[ i ] );
		double error = 0.0, scale = 0.0;
		for ( std::size_t q = 0; q < a.quadWeight[ i ].size(); ++q )
		{
			BOOST_TEST_REQUIRE( ( reference.inside[ q ] != 0 ), "the judge has no field at a quadrature point" );
			double const dR = a.quadBR[ i ][ q ] - reference.bR[ q ], dZ = a.quadBZ[ i ][ q ] - reference.bZ[ q ];
			error += a.quadWeight[ i ][ q ]*( dR*dR + dZ*dZ );
			scale += a.quadWeight[ i ][ q ]*( reference.bR[ q ]*reference.bR[ q ] + reference.bZ[ q ]*reference.bZ[ q ] );
		}
		return std::sqrt( error/scale );
	}

	/// The midplane points' effectivity band, true over e_K, past the
	/// opening mesh: MEASURED at 0.16 to 0.88 over k = 2 and 3, both labels
	/// and two half-discs (M-782), asserted with at least a factor of two's
	/// margin at each end.
	double const lowestEffectivity = 0.04;
	double const highestEffectivity = 2.24;
}

/*
 * 1 TO 3 ABOVE, at k = 2 and 3 on gf1-jump.
 */
BOOST_AUTO_TEST_CASE( theLabelTermRefinesTheLabelsAndTheFieldFollowsIt )
{
	double const target = 1.0e-3, judgeTarget = 1.0e-4;
	for ( int degree : { 2, 3 } )
	{
		// The runs stopped after n cycles, until the term no longer marks.
		std::vector<Answer> runs;
		for ( int n = 1; n <= cycleCap; ++n )
		{
			runs.push_back( solve( Case::Gf1Jump, degree, target, n ) );
			if ( runs.back().label <= sessionMargin*target )
				break;
		}
		BOOST_TEST_REQUIRE( runs.back().label <= sessionMargin*target,
		                    "k = " << degree << ": the label term still marks after " << cycleCap << " cycles" );
		// The judge: the term halves on every cycle it marks (item 1), so
		// the cycles that take the opening mesh's term under the judge's
		// threshold, and one more to solve on the last refinement.
		int const judgeCycles = static_cast<int>( std::ceil(
			std::log2( runs.front().label/( sessionMargin*judgeTarget ) ) ) ) + 1;
		std::unique_ptr<meq::Run> judgeRun;
		Answer const judge = solve( Case::Gf1Jump, degree, judgeTarget, std::min( judgeCycles, cycleCap ), 0, 0,
		                            &judgeRun );

		std::printf( "\n  gf1-jump at k = %d, Target %g, the loop stopped after n cycles; the judge at Target %g "
		             "after %d (%d elements, its term %.3e). At each label point, true is B's relative error in L2 "
		             "over the element holding it, against that element's e_K; at the point itself, printed, not "
		             "asserted:\n"
		             "     n  elements  label term  ratio  cut  median cut (mm)  |  psi_N 0: true  e_K  ratio  at point"
		             "  |  psi_N 1: true  e_K  ratio  at point\n",
		             degree, target, judgeTarget, judgeCycles, judge.elements, judge.label );
		for ( std::size_t n = 0; n < runs.size(); ++n )
		{
			Answer const &a = runs[ n ];
			std::array<double, 2> truth{}, ratio{}, atPoint{};
			for ( std::size_t i = 0; i < 2; ++i )
			{
				truth[ i ] = elementError( a, i, *judgeRun );
				ratio[ i ] = a.pointLabel[ i ] > 0.0 ? truth[ i ]/a.pointLabel[ i ] : -1.0;
				atPoint[ i ] = a.pointLabel[ i ] > 0.0
				                   ? std::fabs( a.field[ i ] - judge.field[ i ] )/judge.field[ i ]/a.pointLabel[ i ]
				                   : -1.0;
			}
			double const halving = n > 0 ? a.label/runs[ n - 1 ].label : 0.0;
			std::printf( "    %2zu  %8d  %.3e  %5.3f  %4d  %8.2f  |  %.2e  %.2e  %5.2f  %5.2f  |  %.2e  %.2e  %5.2f  %5.2f\n",
			             n + 1, a.elements, a.label, halving, a.cut, 1e3*a.medianCut, truth[ 0 ], a.pointLabel[ 0 ],
			             ratio[ 0 ], atPoint[ 0 ], truth[ 1 ], a.pointLabel[ 1 ], ratio[ 1 ], atPoint[ 1 ] );
			for ( std::size_t i = 0; i < 2; ++i )
			{
				BOOST_TEST( a.pointLabel[ i ] > 0.0, "k = " << degree << ", n = " << n + 1 << ": the element holding "
				            "label point " << i << " carries no label term" );
				if ( n > 0 )
					BOOST_TEST( ( ratio[ i ] > lowestEffectivity && ratio[ i ] < highestEffectivity ),
					            "k = " << degree << ", n = " << n + 1 << ", psi_N " << i << ": true over e_K "
					            << ratio[ i ] << ", outside ( " << lowestEffectivity << ", " << highestEffectivity << " )" );
			}
			if ( n > 0 && runs[ n - 1 ].label > sessionMargin*target )
			{
				BOOST_TEST( ( a.label < 0.6*runs[ n - 1 ].label || a.label <= sessionMargin*target ),
				            "k = " << degree << ": the label term went from " << runs[ n - 1 ].label << " to " << a.label
				            << " over a cycle it marked on, and is over its threshold " << sessionMargin*target );
				BOOST_TEST( a.medianCut < runs[ n - 1 ].medianCut, "k = " << degree << ", n = " << n + 1 << ": the cut "
				            "elements' median diameter " << a.medianCut << " did not fall from " << runs[ n - 1 ].medianCut );
			}
		}
		std::fflush( stdout );
	}
}

/*
 * 4 ABOVE: the term element by element, at one thread and four.
 */
BOOST_AUTO_TEST_CASE( theLabelTermIsTheSameBitsAtEveryThreadCount )
{
	Answer const one = solve( Case::Gf1Jump, 3, 1.0e-3, 1, 1, 4 );
	Answer const four = solve( Case::Gf1Jump, 3, 1.0e-3, 1, 4, 4 );
	BOOST_TEST_REQUIRE( one.perElement.size() == four.perElement.size() );
	BOOST_TEST_REQUIRE( one.cut > 0 );
	BOOST_TEST( std::memcmp( one.perElement.data(), four.perElement.data(),
	                         one.perElement.size()*sizeof( double ) ) == 0,
	            "the label term differs between one thread and four" );
}

/*
 * WHERE F IS CONTINUOUS AT THE LABELS THE TERM ADDS NOTHING: on gf1 and the
 * shipped control, at k = 3 and Target 1e-4, its largest stays under the
 * threshold on every cycle of three.
 */
BOOST_AUTO_TEST_CASE( whereFIsContinuousTheLabelTermMarksNothing )
{
	double const target = 1.0e-4;
	for ( Case c : { Case::Gf1, Case::Control } )
		for ( int n = 1; n <= 3; ++n )
		{
			Answer const a = solve( c, 3, target, n );
			std::printf( "  %s, k = 3, after %d cycle(s): %d elements, the label term's largest %.3e\n", caseName( c ),
			             n, a.elements, a.label );
			BOOST_TEST( a.label <= sessionMargin*target, caseName( c ) << " after " << n << " cycle(s): the label "
			            "term " << a.label << " is over its threshold " << sessionMargin*target );
		}
}
