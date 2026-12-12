// The bordered columns and rows on the cut rule: stage CE-3 of
// EDGE-NEWTON-PLAN.md.
//
// A row that integrates over the plasma gains an edge part exactly as the
// residual does, with that integrand's jump in place of [F]; a column gains
// one where its unknown moves the edge (EDGE-NEWTON-PLAN.md section 1.5).
// What this file asserts, at j = 0, where the jump is not zero:
//
//   * THE COLUMNS AND ROWS against a central difference of the bordered
//     residual: psi_ax's column (no edge part: V_n has no d psi_ax), psi_bnd's
//     (its edge part c^Gamma), the prescribed current's column (none: the
//     scale moves no edge), the current row (its edge part on the cut
//     elements' dofs) and its corner (psi_bnd's edge part), each with no
//     element changing its cut within the step (asserted, as CE-1 does).
//   * THE CONTROL: the borders' edge parts switched off
//     (CutPlasmaEdge::borderEdgeWeight = 0) fails each check that has one. A
//     check that cannot see them would pass it.
//   * NEWTON, PER COMPONENT, on a bordered solve at j = 0: quadratic in the
//     field block and in every border row with the edge parts; with the
//     current row's left out, linear, at a contraction the corner's absence
//     once measured at about 0.8 a step (CLAUDE_FB.md, *The plasma current is
//     a border unknown*).
//   * THE X-POINT: the diverted machine on the cut rule with its element
//     split, at j >= 1 and, with a pedestal on its profiles, at j = 0; and
//     XP-3's two columns, the dividing line's motion with x_X, against a
//     difference on one element (EDGE-NEWTON-PLAN.md section 1.6).

#define BOOST_TEST_MODULE CutBorderJacobian
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "mfem.hpp"

#include "ConvergenceHarness.hpp"
#include "RoundOffFloor.hpp"
#include "DivertedMachine.hpp"
#include "BorderedEdgeSource.hpp"
#include "analytic/PlasmaEdge.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/Source.hpp"

namespace
{
	/// a Psi^j for Psi > 0, and its even extension below; j = 0 is a
	/// constant, so F( 0 ) = a and the source jumps across the edge.
	class PowerProfile : public meq::Profile
	{
		public:
			PowerProfile( double amplitudeIn, int powerIn )
				: amplitude( amplitudeIn ), power( powerIn )
			{
			}

			double operator()( double psi ) const override
			{
				return amplitude*std::pow( std::abs( psi ), power );
			}

			double prime( double psi ) const override
			{
				if ( power == 0 )
					return 0.0;
				return amplitude*power*std::pow( std::abs( psi ), power - 1 )*( psi < 0.0 ? -1.0 : 1.0 );
			}

			double doublePrime( double psi ) const override
			{
				if ( power < 2 )
					return 0.0;
				return amplitude*power*( power - 1 )*std::pow( std::abs( psi ), power - 2 );
			}

		private:
			double amplitude;
			int power;
	};

	/// A confined normalised source with p' = 0.8 a Psi^j and g g' = 0.5 a Psi^j,
	/// mu0 = 1 so the pressure term is not negligible.
	std::shared_ptr< meq::NormalisedMHDSource > makeSource( int j, double amplitude )
	{
		auto source = std::make_shared< meq::NormalisedMHDSource >(
			std::make_shared< PowerProfile >( 0.8*amplitude, j ), std::make_shared< PowerProfile >( 0.5*amplitude, j ),
			1.0, 1.0 );
		source->setPlasmaSupport( true );
		return source;
	}

	/// CutSourceJacobian's state: a tilted, off-centre bump whose level
	/// psi = 0 is a closed curve of radius about 0.3 inside the box, negative
	/// on the whole boundary.
	double bump( double radius, double z )
	{
		double const dr = radius - 1.03;
		double const dz = z - 0.02;
		return 1.0 - ( dr*dr + 1.3*dz*dz )/( 0.3*0.3 ) + 0.2*( radius - 1.0 )*z;
	}

	meq::tests::Rectangle const box{ 0.5, 1.5, -0.5, 0.5 };

	/// Where psi_bnd is read when it is free: inside the bump's own edge, at
	/// psi about 0.3, so the plasma is a closed curve about the axis.
	double const pointR = 1.28;
	double const pointZ = 0.02;

	/// Smooth, deterministic directions, normalised, zero where @a fixed.
	void directionOf( int trial, int size, int from, int to, mfem::Vector &d,
	                  std::vector< bool > const *fixed = nullptr )
	{
		d.SetSize( size );
		d = 0.0;
		for ( int i = from; i < to; ++i )
			d( i ) = ( fixed && ( *fixed )[ static_cast< std::size_t >( i ) ] )
			         ? 0.0 : std::cos( 2.3*i + 1.1*trial ) + 0.5*std::sin( 0.7*i - 0.3*trial );
		d /= d.Norml2();
	}

	/// Every element's certificate at a state, under the labels in force on
	/// the source: its class and its cut rule's volume point count. A
	/// difference whose step changes either reads the rule switching
	/// (CutSourceJacobian's theRuleSwitchJumpsByTheFixedRulesError) and not a
	/// derivative.
	class CutCertificates
	{
		public:
			using Classes = std::vector< std::pair< int, std::size_t > >;

			CutCertificates( meq::Source const &source, meq::GradShafranovSolver &solver )
				: integrator( source ), potential( solver.potentialSpace() ), offset( solver.fluxSpace().GetVSize() )
			{
				// The solver's own rule -- its orders, R5's tolerance and the
				// target they follow -- so that a change counted here is a
				// change in the rule the solver integrates on.
				classifier = solver.cutPlasmaEdge();
				classifier.enabled = true;
				integrator.setCutPlasmaEdge( &classifier );
				integrator.buildCutTables( potential );
			}

			Classes operator()( mfem::Vector const &x )
			{
				Classes out;
				mfem::Array< int > dofs;
				for ( int e = 0; e < potential.GetNE(); ++e )
				{
					potential.GetElementVDofs( e, dofs );
					mfem::Vector elfun( dofs.Size() );
					for ( int i = 0; i < dofs.Size(); ++i )
						elfun( i ) = x( offset + dofs[ i ] );
					meq::CutQuadrature< mfem::real_t > rule;
					int const c = static_cast< int >( integrator.cutElement( *potential.GetFE( e ), elfun, rule ) );
					out.emplace_back( c, rule.inside.size() + rule.outside.size() );
				}
				return out;
			}

			/// The elements whose certificate differs between @a a and @a b.
			static int changes( Classes const &a, Classes const &b )
			{
				int out = 0;
				for ( std::size_t e = 0; e < a.size(); ++e )
					out += a[ e ] != b[ e ] ? 1 : 0;
				return out;
			}

		private:
			meq::CutPlasmaEdge classifier;
			meq::SourceIntegrator integrator;
			mfem::FiniteElementSpace &potential;
			int offset;
	};

	/// Each border column and row against its difference, and the same with
	/// the borders' edge parts switched off.
	struct BorderCheck
	{
		int cutElements = 0;
		int classificationChanges = 0;
		double axisColumn = 0.0, boundaryColumn = 0.0, currentColumn = 0.0;
		double currentRow = 0.0, axisCorner = 0.0, boundaryCorner = 0.0;
		double boundaryColumnOff = 0.0, currentRowOff = 0.0, boundaryCornerOff = 0.0;
	};

	/*
	 * THE DIFFERENCES ARE TWO INSTRUMENTS, ONE PER KIND OF UNKNOWN, THE SAME
	 * IN BOTH BUILDS (M-543). A central difference of a working-precision
	 * residual carries a noise of about eps |F|/( h |J d| ): at h = 1e-5 that
	 * is 1e-2 in single, which no compensation removes, so the step is as
	 * large as each unknown allows.
	 *
	 *   psi_ax AND THE SCALE MOVE NO EDGE (V_n has no d psi_ax; the scale
	 *   multiplies the source), so no element changes its cut at any step.
	 *   They take Richardson's ( 4 D( h ) - D( 2 h ) )/3 at h = 1e-2, whose
	 *   remainder reads 1.7e-7 in both builds on psi_ax's column and corner,
	 *   and single's noise 3.4e-6 to 8.6e-6 on the columns.
	 *
	 *   psi_bnd AND A DIRECTION IN THE STATE MOVE THE EDGE, and the step is
	 *   capped by the cut: at psi_bnd = 0.3 double changes 1 to 4 elements'
	 *   cut at k = 2 from a step of 5e-5 up, where single's psi_bnd column
	 *   reads 1e-3. They take a central difference at 3e-4, on a label where
	 *   no element changes its cut within it (asserted), where single reads
	 *   7.4e-5 to 9.3e-5 and double's truncation is at most 1.3e-6;
	 *   Richardson at the same step reads more in single (9.8e-5 to 1.3e-4),
	 *   the noise doubled by the coarse step's weight. The direction is
	 *   differenced along the step actually taken, ( x_+ - x_- )/2 h, since in
	 *   single the rounding of x + h d is 10% of h d at h = 1e-5.
	 *
	 *   THE LABEL IS 0.3, AND 0.305 AT k = 2. Of psi_bnd = 0.28 to 0.32 in
	 *   steps of 0.005, none is clear of a change within +-3e-4 at every k in
	 *   double (2 to 4 elements at one k or another); 0.3 is clear at k = 1
	 *   and 3, and 0.305 at k = 1 and 2, in both builds.
	 */
	double const fixedEdgeStep = 1.0e-2;
	double const movingEdgeStep = 3.0e-4;

	BorderCheck checkBorders( int j, int k, int n )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, n );
		auto const source = makeSource( j, 25.0 );
		mfem::FunctionCoefficient state( []( mfem::Vector const &x ) { return bump( x( 0 ), x( 1 ) ); } );

		meq::GradShafranovSolver solver( mesh, k );
		solver.setSource( *source, 1.0 );
		solver.setBoundaryFluxPoint( pointR, pointZ );
		solver.setPlasmaCurrent( 1.0 );
		solver.setBoundaryData( state );
		solver.setInitialGuess( state );
		solver.setCutPlasmaEdge( true );
		solver.prepare();

		// The labels and scale the checks are taken at, set on the source each
		// time, since the solver's own iterate does not move here.
		double const axis = 1.0;
		double const boundary = k == 2 ? 0.305 : 0.3;
		double const scale = 1.0;
		auto labels = [ & ]( double a, double b, double c )
		{
			source->setNormalisation( a, b );
			source->setCurrentScale( c );
		};

		mfem::Vector at( solver.state() );
		int const size = at.Size();
		int const traceOffset = size - solver.reducedSolution().Size();
		int const potentialOffset = solver.fluxSpace().GetVSize();
		int const potentialEnd = potentialOffset + solver.potentialSpace().GetVSize();
		std::vector< bool > isEssential( static_cast< std::size_t >( size ), false );
		mfem::Array< int > const &essential = solver.essentialTraceDofs();
		for ( int i = 0; i < essential.Size(); ++i )
			isEssential[ static_cast< std::size_t >( traceOffset + essential[ i ] ) ] = true;
		for ( int i = 0; i < size; ++i )
			if ( !isEssential[ static_cast< std::size_t >( i ) ] )
				at( i ) += 0.01*std::sin( 1.7*i + 0.4 );

		CutCertificates classes( *source, solver );
		BorderCheck check;
		labels( axis, boundary, scale );
		auto const centre = classes( at );
		for ( auto const &c : centre )
			check.cutElements += c.first == static_cast< int >( meq::CutClass::Cut ) ? 1 : 0;
		auto changes = [ & ]( CutCertificates::Classes const &other )
		{
			check.classificationChanges += CutCertificates::changes( centre, other );
		};

		// The potential block's distance between two vectors, relative to the
		// first's.
		auto relative = [ & ]( mfem::Vector const &assembled, mfem::Vector const &differenced )
		{
			double error = 0.0;
			double norm = 0.0;
			for ( int i = potentialOffset; i < potentialEnd; ++i )
			{
				double const e = assembled( i ) - differenced( i );
				error += e*e;
				norm += assembled( i )*assembled( i );
			}
			return std::sqrt( error/norm );
		};

		// THE DIFFERENCES, once: of the residual in each label and in the
		// scale, and of the delivered current in the labels and along a
		// direction. psi_bnd moves the edge; psi_ax and the scale do not.
		mfem::Vector up, down;
		auto residualDifference = [ & ]( double ua, double ub, double uc )
		{
			auto central = [ & ]( double s )
			{
				labels( axis + s*ua, boundary + s*ub, scale + s*uc );
				changes( classes( at ) );
				solver.evaluateResidual( at, up );
				labels( axis - s*ua, boundary - s*ub, scale - s*uc );
				changes( classes( at ) );
				solver.evaluateResidual( at, down );
				labels( axis, boundary, scale );
				mfem::Vector difference( up );
				difference -= down;
				difference /= 2.0*s;
				return difference;
			};
			if ( ub != 0.0 )
				return central( movingEdgeStep );
			mfem::Vector out = central( fixedEdgeStep );
			out *= 4.0/3.0;
			out.Add( -1.0/3.0, central( 2.0*fixedEdgeStep ) );
			return out;
		};
		mfem::Vector const dAxis = residualDifference( 1.0, 0.0, 0.0 );
		mfem::Vector const dBoundary = residualDifference( 0.0, 1.0, 0.0 );
		mfem::Vector const dScale = residualDifference( 0.0, 0.0, 1.0 );

		auto currentDifference = [ & ]( double ua, double ub )
		{
			auto central = [ & ]( double s )
			{
				labels( axis + s*ua, boundary + s*ub, scale );
				changes( classes( at ) );
				double const plus = solver.assemblePlasmaCurrent( at );
				labels( axis - s*ua, boundary - s*ub, scale );
				changes( classes( at ) );
				double const minus = solver.assemblePlasmaCurrent( at );
				labels( axis, boundary, scale );
				return ( plus - minus )/( 2.0*s );
			};
			return ub != 0.0 ? central( movingEdgeStep )
			                 : ( 4.0*central( fixedEdgeStep ) - central( 2.0*fixedEdgeStep ) )/3.0;
		};
		double const currentAxis = currentDifference( 1.0, 0.0 );
		double const currentBoundary = currentDifference( 0.0, 1.0 );
		// Along a direction in the potential, d being the step actually taken.
		mfem::Vector d;
		directionOf( 0, size, potentialOffset, potentialEnd, d );
		double currentAlong = 0.0;
		{
			mfem::Vector plusState( at ), minusState( at );
			plusState.Add( movingEdgeStep, d );
			minusState.Add( -movingEdgeStep, d );
			changes( classes( plusState ) );
			changes( classes( minusState ) );
			currentAlong = ( solver.assemblePlasmaCurrent( plusState ) - solver.assemblePlasmaCurrent( minusState ) )
			               /( 2.0*movingEdgeStep );
			d = plusState;
			d -= minusState;
			d /= 2.0*movingEdgeStep;
		}

		// THE ASSEMBLED PIECES, with the borders' edge parts and without.
		double rowScale = 0.0;
		double axisCornerScale = 0.0;
		auto assembled = [ & ]( double borderWeight, bool all )
		{
			meq::CutPlasmaEdge settings = solver.cutPlasmaEdge();
			settings.borderEdgeWeight = borderWeight;
			solver.setCutPlasmaEdge( settings );
			labels( axis, boundary, scale );
			mfem::Vector column;
			if ( all )
			{
				BOOST_REQUIRE( solver.assembleNormalisationColumn( at, true, column ) );
				check.axisColumn = relative( column, dAxis );
				solver.assembleCurrentColumn( at, column );
				check.currentColumn = relative( column, dScale );
			}
			BOOST_REQUIRE( solver.assembleNormalisationColumn( at, false, column ) );
			double const boundaryColumn = relative( column, dBoundary );
			mfem::Vector row;
			solver.assembleCurrentRow( at, row );
			// Relative to the row with its edge part, which at j = 0 with
			// constant profiles is the whole of it (dF/dpsi = 0 inside).
			if ( all )
				rowScale = row.Norml2();
			double const rowError = std::abs( ( row*d ) - currentAlong )/rowScale;
			double againstAxis = 0.0, againstBoundary = 0.0;
			solver.assembleCurrentNormalisationCorner( at, againstAxis, againstBoundary );
			/*
			 * BOTH CORNERS RELATIVE TO psi_ax's. The psi_bnd corner is an
			 * interior part that is exactly minus the psi_ax corner, less an
			 * edge part of nearly the same size -- +11.652 against -11.630 at
			 * k = 3 -- so relative to itself a difference's noise is
			 * amplified by the cancellation, 500 times there. Against the
			 * psi_ax corner, the scale of its parts, the edge part's absence
			 * still reads 1.00 to 1.11.
			 */
			if ( all )
			{
				axisCornerScale = std::abs( againstAxis );
				check.axisCorner = std::abs( againstAxis - currentAxis )/axisCornerScale;
			}
			double const cornerError = std::abs( againstBoundary - currentBoundary )/axisCornerScale;
			return std::array< double, 3 >{ boundaryColumn, rowError, cornerError };
		};
		auto const on = assembled( 1.0, true );
		check.boundaryColumn = on[ 0 ];
		check.currentRow = on[ 1 ];
		check.boundaryCorner = on[ 2 ];
		auto const off = assembled( 0.0, false );
		check.boundaryColumnOff = off[ 0 ];
		check.currentRowOff = off[ 1 ];
		check.boundaryCornerOff = off[ 2 ];

		std::printf( "  j = %d, k = %d, n = %d, %d cut elements, %d changes within the step\n"
		             "    psi_ax column %.3e   psi_bnd column %.3e (edge parts off %.3e)   current column %.3e\n"
		             "    current row %.3e (off %.3e)   corner: psi_ax %.3e, psi_bnd %.3e (off %.3e)\n",
		             j, k, n, check.cutElements, check.classificationChanges, check.axisColumn, check.boundaryColumn,
		             check.boundaryColumnOff, check.currentColumn, check.currentRow, check.currentRowOff,
		             check.axisCorner, check.boundaryCorner, check.boundaryCornerOff );
		std::fflush( stdout );
		return check;
	}
}

/// EVERY BORDER COLUMN AND ROW THE CUT RULE REACHES IS THE DERIVATIVE OF THE
/// BORDERED RESIDUAL, at j = 0, k = 1, 2, 3; and the borders' edge parts
/// switched off fail each that has one.
BOOST_AUTO_TEST_CASE( theBorderColumnsAndRowsAreTheBorderedResidualsDerivatives )
{
	for ( int k : { 1, 2, 3 } )
	{
		BorderCheck const check = checkBorders( 0, k, 8 );
		BOOST_TEST_REQUIRE( check.cutElements > 0 );
		BOOST_TEST( check.classificationChanges == 0,
		            "k = " << k << ": " << check.classificationChanges << " elements change their cut within the "
		            "step, so the differences read a rule switch and not a derivative" );
		// ONE BOUND IN BOTH BUILDS, what the instrument resolves in single
		// (M-543): single reads 7.4e-5 to 9.3e-5 at worst, double 7.8e-7 to
		// 1.3e-6. The edge parts' absence reads 1.36 to 1.58 on psi_bnd's
		// column, 2.0e-2 to 4.7e-2 on the current row and 1.00 to 1.12 on the
		// psi_bnd corner in both builds, held to ten times the bound.
		double const bound = 1.0e-3;
		BOOST_TEST( check.axisColumn < bound, "k = " << k << ": psi_ax's column misses by " << check.axisColumn );
		BOOST_TEST( check.boundaryColumn < bound, "k = " << k << ": psi_bnd's column misses by " << check.boundaryColumn
		            << "; its edge part is c^Gamma = + s int [F] phi/( R |grad psi_h| )" );
		BOOST_TEST( check.currentColumn < bound, "k = " << k << ": the current's column misses by " << check.currentColumn );
		BOOST_TEST( check.currentRow < bound, "k = " << k << ": the current row misses by " << check.currentRow
		            << "; its edge part is + s int [F_p] phi/( R |grad psi_h| )" );
		BOOST_TEST( check.axisCorner < bound, "k = " << k << ": the current's psi_ax corner misses by " << check.axisCorner );
		BOOST_TEST( check.boundaryCorner < bound, "k = " << k << ": the current's psi_bnd corner misses by "
		            << check.boundaryCorner << "; its edge part is - s int [F_p]/( R |grad psi_h| )" );
		BOOST_TEST( check.boundaryColumnOff > 10.0*bound,
		            "k = " << k << ": psi_bnd's column without its edge part reads " << check.boundaryColumnOff
		            << ", so the check cannot see the edge part" );
		BOOST_TEST( check.currentRowOff > 10.0*bound,
		            "k = " << k << ": the current row without its edge part reads " << check.currentRowOff );
		BOOST_TEST( check.boundaryCornerOff > 10.0*bound,
		            "k = " << k << ": the psi_bnd corner without its edge part reads " << check.boundaryCornerOff );
	}
}

namespace
{
	/// One bordered solve at j = 0 on the cut rule; the history is the
	/// bordered loop's own, per component.
	struct BorderedRun
	{
		bool converged = false;
		std::string failure;
		std::vector< meq::GradShafranovSolver::BorderStep > steps;
	};

	/// The fixture's box, its edge strictly inside (PlasmaEdgeConvergence's).
	mfem::Mesh edgeMesh( int n )
	{
		mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D( n, n, mfem::Element::TRIANGLE, false, 0.8, 1.2 );
		mesh.Transform( []( mfem::Vector const &in, mfem::Vector &out )
		{
			out( 0 ) = in( 0 ) + 0.6;
			out( 1 ) = in( 1 ) - 0.6;
		} );
		return mesh;
	}

	/// The root: the bordered solve cold on the fixture, psi_ax located and
	/// psi_bnd read on the exact edge, at scale one; the current it delivers
	/// is what the steps below prescribe, so the root is theirs at scale one.
	struct Root
	{
		bool converged = false;
		std::string failure;
		mfem::Vector state;
		double axis = 0.0, boundary = 0.0, scale = 0.0, current = 0.0;
	};

	meq::analytic::MovingPlasmaEdge const borderedFixture( 0, 1.0, 0.0, 0.23456789, 1.0 );
	// On the exact edge, off the mesh's lines.
	double const edgeAngle = 0.3;
	double const edgeR = 1.0 + borderedFixture.edgeRadius()*std::cos( edgeAngle );
	double const edgeZ = borderedFixture.edgeRadius()*std::sin( edgeAngle );

	Root rootOf( mfem::Mesh &mesh, int k )
	{
		meq::analytic::MovingPlasmaEdge const &eq = borderedFixture;
		mfem::FunctionCoefficient exact( [ &eq ]( mfem::Vector const &x ) { return eq.psi( x( 0 ), x( 1 ) ); } );
		meq::tests::BorderedEdgeSource source( eq );
		meq::GradShafranovSolver root( mesh, k );
		root.setSource( source, eq.psi( 1.0, 0.0 ) );
		root.setBoundaryFluxPoint( edgeR, edgeZ );
		root.setBoundaryData( exact );
		root.setInitialGuess( exact );
		root.setCutPlasmaEdge( true );
		Root out;
		root.setNewtonControl( 1.0e-12, 1.0e-14, 40 );
		try
		{
			root.solve();
			out.converged = true;
		}
		catch ( std::exception const &failed )
		{
			out.failure = failed.what();
			for ( auto const &step : root.borderSteps() )
				std::printf( "      the root's step: field %.3e axis %.3e boundary %.3e current %.3e damping %.3g\n",
				             step.fieldNorm, step.axis, step.boundary, step.current, step.damping );
			return out;
		}
		out.state = root.state();
		out.axis = root.psiAxis();
		out.boundary = root.psiBoundary();
		out.scale = 1.0;
		out.current = root.assemblePlasmaCurrent( root.state() );
		return out;
	}

	/// ONE NEWTON STEP from the root moved by @a epsilon: its potential by
	/// epsilon of the plasma's flux along a fixed field, which moves the edge,
	/// and its scale by epsilon of itself. The history's first two rows.
	BorderedRun stepFrom( mfem::Mesh &mesh, int k, Root const &root, double epsilon, double borderWeight, int steps )
	{
		meq::analytic::MovingPlasmaEdge const &eq = borderedFixture;
		mfem::FunctionCoefficient exact( [ &eq ]( mfem::Vector const &x ) { return eq.psi( x( 0 ), x( 1 ) ); } );
		meq::tests::BorderedEdgeSource source( eq );
		meq::GradShafranovSolver solver( mesh, k );
		solver.setSource( source, root.axis );
		solver.setBoundaryFluxPoint( edgeR, edgeZ );
		solver.setBoundaryFluxInitial( root.boundary );
		solver.setBoundaryData( exact );
		mfem::Vector start( root.state );
		{
			int const from = solver.fluxSpace().GetVSize();
			int const to = from + solver.potentialSpace().GetVSize();
			for ( int i = from; i < to; ++i )
				start( i ) += epsilon*( root.axis - root.boundary )*std::cos( 0.37*i + 0.2 );
		}
		solver.setInitialState( start, {} );
		meq::CutPlasmaEdge settings;
		settings.enabled = true;
		settings.borderEdgeWeight = borderWeight;
		solver.setCutPlasmaEdge( settings );
		solver.setPlasmaCurrent( root.current );
		solver.setPlasmaCurrentScaleInitial( ( 1.0 + epsilon )*root.scale );
		solver.setAxisRow( meq::GradShafranovSolver::AxisRow::WithEnvelope );
		solver.setNewtonControl( 0.0, 0.0, steps );
		BorderedRun run;
		try
		{
			solver.solve();
			run.converged = true;
		}
		catch ( std::exception const &failed )
		{
			run.failure = failed.what();
		}
		run.steps = solver.borderSteps();
		return run;
	}

	/// One component's history: the field block's residual, or a border row's.
	std::vector< double > component( BorderedRun const &run, double meq::GradShafranovSolver::BorderStep::*field )
	{
		std::vector< double > out;
		for ( auto const &step : run.steps )
			out.push_back( std::abs( step.*field ) );
		return out;
	}

	void printHistory( char const *name, std::vector< double > const &history )
	{
		std::printf( "      %-9s", name );
		for ( double v : history )
			std::printf( " %9.2e", v );
		std::printf( "\n" );
	}
}

/// NEWTON PER COMPONENT AT j = 0 ON A BORDERED SOLVE: psi_ax located, psi_bnd
/// read on the edge, the current prescribed, on MovingPlasmaEdge. Read from a
/// sweep and not from a cold history, as M-433 reads CE-2's: the root is
/// moved by epsilon and ONE step taken, the field block's residual and the
/// current row's read apart (psi_bnd's row is linear in the state, and reads
/// round-off after any step). With the borders' edge parts, e_1/e_0^2 is
/// constant as epsilon falls -- quadratic -- in both; without them the
/// current row's e_1/e_0 is: linear.
///
/// THE PERTURBATIONS ARE ONE SET PER COMPONENT, THE SAME IN BOTH BUILDS
/// (M-543), every pair read. The field block's e_1 has a floor of 1.2e-7 in
/// single, the residual's evaluation round-off, which its e_1 meets near
/// epsilon = 3e-3 (orders 1.85 to 1.95 there against double's 1.99 to 2.02),
/// so it reads 3e-2, 1e-2, 6e-3: 1.96 to 2.08 in both builds. The current
/// row's floor is 5e-10 in single, and its first step is not yet quadratic
/// at 3e-2 (1.69 at k = 2, 2.26 at k = 3, in both builds), so it reads 1e-2
/// down to 1e-3: within 0.12 of 2 in both builds; without the edge parts
/// 0.90 to 1.25, 0.85 at the least from 2. Without the edge parts the field
/// block keeps its order in these windows -- its linear term, 6e-4 to 1e-3 of
/// e_0 in double, overtakes the quadratic one only where single's e_1 is at
/// its floor -- so the current row is the control.
BOOST_AUTO_TEST_CASE( newtonIsQuadraticInEachComponentWithTheBordersEdgeParts )
{
	using Step = meq::GradShafranovSolver::BorderStep;
	std::vector< double > const fieldSizes = { 3e-2, 1e-2, 6e-3 };
	std::vector< double > const currentSizes = { 1e-2, 6e-3, 3e-3, 2e-3, 1e-3 };
	double const bound = 0.2;
	for ( int k : { 1, 2, 3 } )
	{
		mfem::Mesh mesh = edgeMesh( 16 );
		Root const root = rootOf( mesh, k );
		std::printf( "    k = %d, the root: %s, psi_ax %.6e, psi_bnd %.6e, scale %.6e\n", k,
		             root.converged ? "converged" : root.failure.c_str(), root.axis, root.boundary, root.scale );
		BOOST_TEST_REQUIRE( root.converged, "k = " << k << ": the bordered root did not solve: " << root.failure );
		for ( double weight : { 1.0, 0.0 } )
			for ( auto const field : { &Step::fieldNorm, &Step::current } )
			{
				bool const isField = field == &Step::fieldNorm;
				// Without the edge parts the field block is not read (above).
				if ( weight == 0.0 && isField )
					continue;
				std::vector< std::pair< double, double > > pairs;
				for ( double epsilon : isField ? fieldSizes : currentSizes )
				{
					BorderedRun const run = stepFrom( mesh, k, root, epsilon, weight, 1 );
					if ( run.steps.size() >= 2 )
						pairs.emplace_back( std::abs( run.steps[ 0 ].*field ), std::abs( run.steps[ 1 ].*field ) );
				}
				std::printf( "    k = %d, borders' edge parts %s, %s: e_1/e_0", k, weight == 1.0 ? "on " : "off",
				             isField ? "field  " : "current" );
				for ( auto const &p : pairs )
					std::printf( " %.3e", p.second/p.first );
				std::printf( "; e_1/e_0^2" );
				for ( auto const &p : pairs )
					std::printf( " %.3e", p.second/( p.first*p.first ) );
				// From 2 over every pair; without the edge parts also from 1
				// over the last three, since at the largest perturbation the
				// linear term has not yet overtaken the quadratic one.
				double fromQuadratic = 0.0, fromLinear = 0.0;
				std::printf( "; orders" );
				for ( std::size_t i = 1; i < pairs.size(); ++i )
				{
					double const order = std::log( pairs[ i - 1 ].second/pairs[ i ].second )
					                     /std::log( pairs[ i - 1 ].first/pairs[ i ].first );
					std::printf( " %.2f", order );
					fromQuadratic = std::max( fromQuadratic, std::abs( order - 2.0 ) );
					if ( i + 3 >= pairs.size() )
						fromLinear = std::max( fromLinear, std::abs( order - 1.0 ) );
				}
				std::printf( "\n" );
				std::fflush( stdout );
				BOOST_TEST( pairs.size() == ( isField ? fieldSizes : currentSizes ).size(),
				            "k = " << k << ": a perturbation's step did not run" );
				if ( weight == 1.0 )
					BOOST_TEST( fromQuadratic < bound,
					            "k = " << k << ", the " << ( isField ? "field block" : "current row" )
					            << ": with the borders' edge parts on, Newton's order strays " << fromQuadratic
					            << " from 2. The borders' edge parts are the bordered residual's derivative (the "
					            "case above), so the step is Newton's" );
				else
				{
					BOOST_TEST( fromQuadratic > 2.0*bound,
					            "k = " << k << ": with the borders' edge parts off, the current row's order strays "
					            "only " << fromQuadratic << " from 2, so the sweep cannot see them" );
					BOOST_TEST( fromLinear < bound,
					            "k = " << k << ": with the borders' edge parts off, the current row's order strays "
					            << fromLinear << " from 1. Without the edge parts the bordered Jacobian is not the "
					            "residual's derivative, and Newton is linear" );
				}
			}
	}
}

namespace
{
	/// The edge's integrals over one element's surface rule at its state:
	/// int ds/( R |grad psi_h| ), and int ( d( x ) - d( x_X ) ) ds/( R |grad psi_h| )
	/// for M-422's direction d = 1 + 0.7 ( R - R_X ) - 0.4 ( z - z_X ), with the
	/// number of surface points.
	struct EdgeIntegrals
	{
		double measure = 0.0;
		double combined = 0.0;
		std::size_t points = 0;
	};

	EdgeIntegrals edgeIntegrals( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
	                             mfem::Vector const &elfun, meq::CutQuadrature< mfem::real_t > const &rule,
	                             double xR, double xZ )
	{
		EdgeIntegrals out;
		int const dof = el.GetDof();
		mfem::DenseMatrix dshape( dof, 2 );
		mfem::IntegrationPoint ip;
		mfem::Vector point;
		for ( auto const &p : rule.surface )
		{
			ip.Set2( p.x, p.y );
			tr.SetIntPoint( &ip );
			tr.Transform( ip, point );
			el.CalcDShape( ip, dshape );
			double gx = 0.0, gy = 0.0;
			for ( int i = 0; i < dof; ++i )
			{
				gx += dshape( i, 0 )*elfun( i );
				gy += dshape( i, 1 )*elfun( i );
			}
			double const measure = std::abs( tr.Weight() )*p.weight/( point( 0 )*std::hypot( gx, gy ) );
			out.measure += measure;
			out.combined += ( 0.7*( point( 0 ) - xR ) - 0.4*( point( 1 ) - xZ ) )*measure;
		}
		out.points = rule.surface.size();
		return out;
	}
}

namespace
{
	/// The X-point's two columns at a solved state, and psi_bnd's beside them.
	struct XPointColumns
	{
		double length = 0.0;
		double translation = 0.0;
		double rotation = 0.0;
		double boundary = 0.0;
	};

	/*
	 * THE X-POINT'S TWO COLUMNS, AND THE LINE'S ROTATION: the dividing line
	 * moves with x_X, so the residual gains int_seg ( F_in - F_out ) phi_i
	 * n . dx_X/R ds over the line's segment inside { Psi > 0 } and the X-point
	 * element; its rotation by dtheta gains the same with |x - x_X| dtheta.
	 * Measured against psi_bnd's column, which multiplies a border step of the
	 * same kind. @a elfun is the X-point element's potential.
	 */
	XPointColumns xPointColumns( meqtest::Machine &m, meq::XPointSplit const &split, mfem::GridFunction const &psi,
	                             mfem::Vector const &elfun )
	{
		mfem::FiniteElementSpace const &space = *psi.FESpace();
		mfem::Mesh &mesh = *space.GetMesh();
		mfem::IsoparametricTransformation tr;
		mesh.GetElementTransformation( split.element, &tr );
		mfem::IntegrationPoint at;
		at.Set2( split.x, split.y );
		mfem::Vector x;
		tr.Transform( at, x );
		XPointColumns out;
		mfem::FiniteElement const &el = *space.GetFE( split.element );
		int const dof = el.GetDof();
		mfem::Vector shape( dof );
		double const axisLabel = m.source->normalisation();
		double const edgeLabel = m.source->boundaryNormalisation();
		double const sign = axisLabel - edgeLabel > 0.0 ? 1.0 : -1.0;
		// The line in the reference: through ( x, y ) along the normal's
		// perpendicular, clipped to the triangle by sampling.
		double const tx = -split.normalY, ty = split.normalX;
		double const tn = std::hypot( tx, ty );
		int const samples = 20000;
		double length = 0.0;
		mfem::Vector translation( dof ), rotation( dof );
		translation = 0.0;
		rotation = 0.0;
		mfem::Vector point;
		for ( int i = 0; i < samples; ++i )
		{
			double const t = -1.5 + 3.0*( i + 0.5 )/samples;
			double const u = split.x + t*tx/tn, v = split.y + t*ty/tn;
			if ( u < 0.0 || v < 0.0 || u + v > 1.0 )
				continue;
			mfem::IntegrationPoint ip;
			ip.Set2( u, v );
			tr.SetIntPoint( &ip );
			tr.Transform( ip, point );
			el.CalcShape( ip, shape );
			double const psiH = shape*elfun;
			if ( !( sign*( psiH - edgeLabel ) > 0.0 ) )
				continue;
			// The physical arc length of the reference step.
			mfem::DenseMatrix const &jacobian = tr.Jacobian();
			double const step = 3.0/samples*std::hypot( jacobian( 0, 0 )*tx/tn + jacobian( 0, 1 )*ty/tn,
			                                            jacobian( 1, 0 )*tx/tn + jacobian( 1, 1 )*ty/tn );
			double const jump = m.source->fInsidePlasma( point( 0 ), point( 1 ), psiH )
			                    - m.source->fOutsidePlasma( point( 0 ), point( 1 ) );
			double const distance = std::hypot( point( 0 ) - x( 0 ), point( 1 ) - x( 1 ) );
			length += step;
			translation.Add( jump*step/point( 0 ), shape );
			rotation.Add( jump*distance*step/point( 0 ), shape );
		}
		mfem::Vector boundaryColumn;
		BOOST_TEST_REQUIRE( m.solver->assembleNormalisationColumn( m.solver->state(), false, boundaryColumn ) );
		out.length = length;
		out.translation = translation.Norml2();
		out.rotation = rotation.Norml2();
		out.boundary = boundaryColumn.Norml2();
		return out;
	}
}

namespace
{
	/// What every case that starts from the cold diverted solve says when it
	/// fails: the solve is meq::GradShafranovSolver::solveChoosingBranch().
	char const *const coldStartCause =
		"the cold diverted solve chooses its branch on the X-point element alone, on its own psi_h, and then "
		"solves under the patch warm from it (solveChoosingBranch(), EDGE-NEWTON-PLAN.md section 9; M-455, M-700)";

	/// The cold diverted solve's two stages, printed and asserted crawl-free:
	/// a crawl on the way is a defect (TODO, SECOND).
	void checkBranchStages( meqtest::Machine &m, char const *what )
	{
		std::printf( "    %s: the branch stage %s in %d steps, longest crawl %d; the answer in %zu, longest crawl %d\n",
		             what, m.solver->branchStageRan() ? "ran" : "did not run", m.solver->branchStageSteps(),
		             m.solver->branchStageCrawl(), m.solver->borderSteps().size(), m.solver->longestCrawl() );
		std::fflush( stdout );
		BOOST_TEST( m.solver->branchStageRan(), what << ": the patch is configured, so the branch stage runs" );
		BOOST_TEST( m.solver->branchStageCrawl() == 0, what << ": the branch stage crawled "
		            << m.solver->branchStageCrawl() << " steps" );
		BOOST_TEST( m.solver->longestCrawl() == 0, what << ": the answer's solve crawled " << m.solver->longestCrawl()
		            << " steps" );
	}
}

/// THE DIVERTED MACHINE ON THE CUT RULE, THE X-POINT ELEMENT SPLIT
/// (EDGE-NEWTON-PLAN.md section 1.6): it solves with the X-point in the
/// border and no freeze, Newton read per component; and at the solved state
/// the X-point element's edge integrals against a regular cut element's, and
/// the graded rule's convergence in its levels (M-422 on a solved state).
/// Cold, from psi_bnd = 0: the branch chosen on the X-point element alone and
/// the answer under the patch warm from it (solveChoosingBranch(), M-700).
BOOST_AUTO_TEST_CASE( theDivertedMachineSolvesOnTheCutRuleWithTheXPointElementSplit )
{
	using Step = meq::GradShafranovSolver::BorderStep;
	meqtest::Machine m = meqtest::buildMachine();
	meqtest::completeMachine( m );
	m.solver->setXPointBoundary( meqtest::referenceXPointR + 0.05, meqtest::referenceXPointZ + 0.05 );
	// freegs4e's branch: with no freeze and no cap the X-point walks to the
	// other null, ( 1.49, 0.65 ), the axis to R = 2.26 (M-440). The cap is
	// the driver's retry rung's (setXPointRelocationCap()), AND ITS LENGTH
	// CHOOSES THE BRANCH: in the driver 0.08 m reaches B and 0.11 m stops at
	// the cap (M-702). So this case is green at 0.1 m, not for any cap.
	m.solver->setXPointRelocationCap( 0.1 );
	m.solver->setCutPlasmaEdge( true );
	BorderedRun run;
	try
	{
		m.solver->solveChoosingBranch();
		run.converged = true;
	}
	catch ( std::exception const &failed )
	{
		run.failure = failed.what();
	}
	run.steps = m.solver->borderSteps();
	std::printf( "\n  the diverted machine on the cut rule: %s in %zu\n",
	             run.converged ? "converged" : run.failure.c_str(), run.steps.size() );
	printHistory( "field", component( run, &Step::fieldNorm ) );
	printHistory( "axis", component( run, &Step::axis ) );
	printHistory( "boundary", component( run, &Step::boundary ) );
	printHistory( "current", component( run, &Step::current ) );
	printHistory( "x-point", component( run, &Step::xPoint ) );
	printHistory( "exterior", component( run, &Step::exterior ) );
	std::fflush( stdout );
	BOOST_TEST_REQUIRE( run.converged, "the diverted machine on the cut rule: " << run.failure << ". Here "
	                    << coldStartCause );
	checkBranchStages( m, "the diverted machine on the cut rule" );

	// QUADRATIC IN EVERY COMPONENT, read on its best tail order: the orders
	// of its last three rows above the round-off floor, a thousand epsilon of
	// its first row. A component with fewer than three rows above it is not
	// asserted, and says so.
	for ( auto const field : { &Step::fieldNorm, &Step::axis, &Step::boundary, &Step::current, &Step::xPoint } )
	{
		std::vector< double > const history = component( run, field );
		double const floor = 1.0e3*std::numeric_limits< mfem::real_t >::epsilon()*history.front();
		std::vector< double > above;
		for ( double v : history )
			if ( v > floor )
				above.push_back( v );
		if ( above.size() < 3 )
		{
			std::printf( "    NOT ASSERTED IN THIS PRECISION: a component's tail is under its round-off floor\n" );
			continue;
		}
		double best = 0.0;
		for ( std::size_t i = std::max< std::size_t >( 2, above.size() - 3 ); i < above.size(); ++i )
			best = std::max( best, std::log( above[ i ]/above[ i - 1 ] )/std::log( above[ i - 1 ]/above[ i - 2 ] ) );
		BOOST_TEST( best > 1.8, "a component of the diverted machine's bordered Newton reads a best tail order of "
		            << best << ", not quadratic" );
	}

	// freegs4e's equilibrium, to the discretisation's distance from it: XP-3
	// with the freeze, on the fixed rule, reads 8.266088e-02 against its
	// 8.271751e-02.
	BOOST_TEST( std::abs( m.solver->psiAxis() - meqtest::referencePsiAxis ) < 1.0e-3*meqtest::referencePsiAxis,
	            "psi_ax " << m.solver->psiAxis() << " against freegs4e's " << meqtest::referencePsiAxis
	            << ": the live cut-rule solve reached another equilibrium" );

	meq::XPointSplit const split = m.solver->xPointSplit();
	BOOST_TEST_REQUIRE( split.element >= 0, "the bordered loop set no split" );
	std::printf( "    x_X ( %.6f, %.6f ) in element %d at ( %.4f, %.4f ) of its reference, normal ( %.3f, %.3f ), "
	             "%d levels; axis ( %.6f, %.6f ); psi_ax %.6e, psi_bnd %.6e (freegs4e: X ( %.6f, %.6f ), psi_ax "
	             "%.6e, psi_bnd %.6e)\n", m.solver->xPointR(), m.solver->xPointZ(), split.element, split.x, split.y,
	             split.normalX, split.normalY, split.levels, m.solver->axisR(), m.solver->axisZ(),
	             m.solver->psiAxis(), m.solver->psiBoundary(), meqtest::referenceXPointR,
	             meqtest::referenceXPointZ, meqtest::referencePsiAxis, meqtest::referencePsiBoundary );

	mfem::GridFunction const &psi = m.solver->potential();
	mfem::FiniteElementSpace const &space = *psi.FESpace();
	mfem::Mesh &mesh = *space.GetMesh();
	meq::CutPlasmaEdge classifier;
	classifier.enabled = true;
	meq::SourceIntegrator integrator( *m.source );
	integrator.setCutPlasmaEdge( &classifier );
	integrator.buildCutTables( space );
	mfem::IsoparametricTransformation tr;
	auto elementState = [ & ]( int e )
	{
		mfem::Array< int > dofs;
		space.GetElementVDofs( e, dofs );
		mfem::Vector elfun;
		psi.GetSubVector( dofs, elfun );
		return elfun;
	};

	// The physical x_X.
	mesh.GetElementTransformation( split.element, &tr );
	mfem::IntegrationPoint at;
	at.Set2( split.x, split.y );
	mfem::Vector x;
	tr.Transform( at, x );

	// A regular cut element's measure, the median over the others.
	std::vector< double > regular;
	for ( int e = 0; e < mesh.GetNE(); ++e )
	{
		if ( e == split.element )
			continue;
		mfem::Vector const elfun = elementState( e );
		meq::CutQuadrature< mfem::real_t > rule;
		if ( integrator.cutElement( *space.GetFE( e ), elfun, rule, e ) != meq::CutClass::Cut )
			continue;
		mesh.GetElementTransformation( e, &tr );
		regular.push_back( edgeIntegrals( *space.GetFE( e ), tr, elfun, rule, x( 0 ), x( 1 ) ).measure );
	}
	std::sort( regular.begin(), regular.end() );
	double const typical = regular.empty() ? 0.0 : regular[ regular.size()/2 ];
	std::printf( "    %zu other cut elements, their median int ds/( R |grad psi_h| ) %.4e\n", regular.size(), typical );

	mfem::Vector const elfun = elementState( split.element );
	mesh.GetElementTransformation( split.element, &tr );
	std::printf( "    levels   surface pts   int ds/( R |grad psi_h| )   x regular   int ( d - d_X ) ds/( R |grad psi_h| )\n" );
	for ( int levels = 0; levels <= split.levels + 8; levels += 2 )
	{
		meq::XPointSplit graded = split;
		graded.levels = levels;
		integrator.setXPointSplit( &graded );
		meq::CutQuadrature< mfem::real_t > rule;
		meq::CutClass const c = integrator.cutElement( *space.GetFE( split.element ), elfun, rule, split.element );
		EdgeIntegrals const edge = edgeIntegrals( *space.GetFE( split.element ), tr, elfun, rule, x( 0 ), x( 1 ) );
		std::printf( "    %6d %13zu %27.10e %11.2f %33.6e   %s\n", levels, edge.points, edge.measure,
		             typical > 0.0 ? edge.measure/typical : 0.0, edge.combined,
		             c == meq::CutClass::Cut ? "cut" : "not cut" );
	}
	integrator.setXPointSplit( nullptr );

	XPointColumns const columns = xPointColumns( m, split, psi, elfun );
	std::printf( "    the dividing line inside { Psi > 0 }: %.3e m of it; per unit dx_X its column %.3e, per unit "
	             "dtheta %.3e, against psi_bnd's column %.3e\n", columns.length, columns.translation,
	             columns.rotation, columns.boundary );
	std::fflush( stdout );
}

/// XP-3's TWO COLUMNS ON THE CUT RULE ARE THE RESIDUAL'S AND THE CURRENT'S
/// DERIVATIVES IN x_X (SourceIntegrator::xPointColumns()): on one element of
/// the j = 0 bump state, split by a line through a point inside the plasma,
/// the element's residual and its delivered current differenced in the line's
/// physical position against the assembled columns, at k = 1, 2, 3. The
/// segment's rule changes smoothly within the step (its classification
/// asserted unchanged); the difference is not small (the control: a check
/// that cannot see the columns would read a zero column as right).
BOOST_AUTO_TEST_CASE( theXPointColumnsAreTheDerivativesInTheDividingLine )
{
	for ( int k : { 1, 2, 3 } )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, 8 );
		auto const source = makeSource( 0, 25.0 );
		source->setNormalisation( 1.0, 0.3 );
		source->setCurrentScale( 1.0 );
		mfem::L2_FECollection collection( k, 2, mfem::BasisType::GaussLobatto );
		mfem::FiniteElementSpace space( &mesh, &collection );
		mfem::GridFunction state( &space );
		mfem::FunctionCoefficient bumpState( []( mfem::Vector const &x ) { return bump( x( 0 ), x( 1 ) ); } );
		state.ProjectCoefficient( bumpState );
		meq::CutPlasmaEdge classifier;
		classifier.enabled = true;
		meq::SourceIntegrator integrator( *source );
		integrator.setCutPlasmaEdge( &classifier );
		integrator.buildCutTables( space );

		// A cut element whose centroid is inside the plasma.
		int chosen = -1;
		mfem::Vector elfun;
		mfem::Array< int > dofs;
		for ( int e = 0; e < mesh.GetNE() && chosen < 0; ++e )
		{
			space.GetElementVDofs( e, dofs );
			state.GetSubVector( dofs, elfun );
			meq::CutQuadrature< mfem::real_t > rule;
			if ( integrator.cutElement( *space.GetFE( e ), elfun, rule, e ) != meq::CutClass::Cut )
				continue;
			mfem::IntegrationPoint centroid;
			centroid.Set2( 1.0/3.0, 1.0/3.0 );
			mfem::Vector shape( space.GetFE( e )->GetDof() );
			space.GetFE( e )->CalcShape( centroid, shape );
			if ( ( shape*elfun ) - 0.3 > 0.05 )
				chosen = e;
		}
		BOOST_TEST_REQUIRE( chosen >= 0, "k = " << k << ": no cut element has its centroid inside the plasma" );
		mfem::FiniteElement const &el = *space.GetFE( chosen );
		mfem::IsoparametricTransformation tr;
		mesh.GetElementTransformation( chosen, &tr );
		meq::XPointSplit split;
		split.element = chosen;
		split.x = 1.0/3.0;
		split.y = 1.0/3.0;
		split.normalX = std::cos( 0.4 );
		split.normalY = std::sin( 0.4 );
		integrator.setXPointSplit( &split );

		// The element's residual and delivered current at a split moved by
		// the physical displacement ( dR, dz ).
		mfem::IntegrationPoint at;
		at.Set2( split.x, split.y );
		tr.SetIntPoint( &at );
		mfem::DenseMatrix inverse( 2 );
		mfem::CalcInverse( tr.Jacobian(), inverse );
		meq::XPointSplit const base = split;
		auto evaluate = [ & ]( double dR, double dz, mfem::Vector &residual, double &current, int &points )
		{
			split = base;
			split.x += inverse( 0, 0 )*dR + inverse( 0, 1 )*dz;
			split.y += inverse( 1, 0 )*dR + inverse( 1, 1 )*dz;
			mesh.GetElementTransformation( chosen, &tr );
			integrator.AssembleElementVector( el, tr, elfun, residual );
			meq::CutQuadrature< mfem::real_t > rule;
			BOOST_TEST_REQUIRE( ( integrator.cutElement( el, elfun, rule, chosen ) == meq::CutClass::Cut ) );
			points = static_cast< int >( rule.inside.size() + rule.outside.size() + rule.surface.size() );
			current = 0.0;
			mfem::Vector point;
			for ( auto const &p : rule.inside )
			{
				mfem::IntegrationPoint ip;
				ip.Set2( p.x, p.y );
				tr.SetIntPoint( &ip );
				tr.Transform( ip, point );
				mfem::Vector shape( el.GetDof() );
				el.CalcShape( ip, shape );
				current += p.weight*tr.Weight()*source->scaledFInsidePlasma( point( 0 ), point( 1 ), shape*elfun )/point( 0 );
			}
			split = base;
		};
		/*
		 * RICHARDSON'S ( 4 D( h ) - D( 2 h ) )/3 AT h = 1e-3 m, AGAINST 1e-3, IN
		 * BOTH BUILDS (M-543). A central difference at 1e-6 reads 5.2e-10 in
		 * double and 5.7e-3 in single, the residual's rounding over the step;
		 * at 1e-3 the step^2 term is 5.1e-4 in both, and Richardson's
		 * remainder is 2.1e-7 in double, single's noise 5.9e-6. At 3e-3 the
		 * remainder is 1.7e-5 in both.
		 */
		double const h = 1.0e-3;
		double const bound = 1.0e-3;
		mfem::DenseMatrix columns;
		double assembledCurrent[ 2 ] = { 0.0, 0.0 };
		double length = 0.0;
		mesh.GetElementTransformation( chosen, &tr );
		integrator.xPointColumns( el, tr, elfun, base, columns, assembledCurrent, length );
		mfem::Vector centre;
		double centreCurrent = 0.0;
		int centrePoints = 0;
		evaluate( 0.0, 0.0, centre, centreCurrent, centrePoints );
		for ( int c = 0; c < 2; ++c )
		{
			int pointsPlus = centrePoints, pointsMinus = centrePoints;
			auto central = [ & ]( double s, mfem::Vector &out, double &currentOut )
			{
				mfem::Vector plus, minus;
				double currentPlus = 0.0, currentMinus = 0.0;
				int pp = 0, pm = 0;
				evaluate( c == 0 ? s : 0.0, c == 1 ? s : 0.0, plus, currentPlus, pp );
				evaluate( c == 0 ? -s : 0.0, c == 1 ? -s : 0.0, minus, currentMinus, pm );
				if ( pp != centrePoints )
					pointsPlus = pp;
				if ( pm != centrePoints )
					pointsMinus = pm;
				out = plus;
				out -= minus;
				out /= 2.0*s;
				currentOut = ( currentPlus - currentMinus )/( 2.0*s );
			};
			mfem::Vector differenced, coarse;
			double currentDifferenced = 0.0, currentCoarse = 0.0;
			central( h, differenced, currentDifferenced );
			central( 2.0*h, coarse, currentCoarse );
			differenced *= 4.0/3.0;
			differenced.Add( -1.0/3.0, coarse );
			currentDifferenced = ( 4.0*currentDifferenced - currentCoarse )/3.0;
			mfem::Vector column( el.GetDof() );
			columns.GetColumn( c, column );
			mfem::Vector error( column );
			error -= differenced;
			double const columnError = error.Norml2()/differenced.Norml2();
			double const currentError = std::abs( assembledCurrent[ c ] - currentDifferenced )/std::abs( currentDifferenced );
			std::printf( "  k = %d, element %d, d/d%s: the segment %.3e long; column %.3e (|difference| %.3e against "
			             "the residual's %.3e), current %.3e (%.6e)\n", k, chosen, c == 0 ? "R_X" : "z_X", length,
			             columnError, differenced.Norml2(), centre.Norml2(), currentError, currentDifferenced );
			std::fflush( stdout );
			BOOST_TEST( pointsPlus == centrePoints, "k = " << k << ": the split element's rule changed within the step" );
			BOOST_TEST( pointsMinus == centrePoints, "k = " << k << ": the split element's rule changed within the step" );
			BOOST_TEST( differenced.Norml2() > 1.0e-3*centre.Norml2(),
			            "k = " << k << ": the residual hardly moves with the line, so the check cannot see the column" );
			BOOST_TEST( columnError < bound, "k = " << k << ": XP-3's column in " << ( c == 0 ? "R_X" : "z_X" )
			            << " misses the residual's derivative by " << columnError );
			BOOST_TEST( currentError < bound, "k = " << k << ": the current row's entry against "
			            << ( c == 0 ? "R_X" : "z_X" ) << " misses its derivative by " << currentError );
		}
		integrator.setXPointSplit( nullptr );
	}
}

namespace
{
	/// A saddle of psi near ( 1, 0 ), off every dyadic mesh's vertices, with psi = 0.3 there: the quadratic part in
	/// a frame turned by 0.3, a > 0 along u and -b along v, and a cubic and a
	/// quartic so that no P_2 or P_3 polynomial holds it exactly. psi > 0.3, the plasma's side of the
	/// edge under labels ( 1, 0.3 ), is the two sectors about +-u: the core at
	/// u > 0 and the private flux region at u < 0.
	double const saddleR = 1.0123;
	double const saddleZ = 0.0071;
	double const saddleAngle = 0.3;
	double saddle( double radius, double z )
	{
		double const dr = radius - saddleR;
		double const dz = z - saddleZ;
		double const u = std::cos( saddleAngle )*dr + std::sin( saddleAngle )*dz;
		double const v = -std::sin( saddleAngle )*dr + std::cos( saddleAngle )*dz;
		return 0.3 + 0.5*( 2.0*u*u - 3.0*v*v ) + 0.7*u*u*u - 0.4*u*v*v + 0.3*v*v*v + 0.9*u*u*v*v;
	}

	/// CutPlasmaEdge::xPointLevels's derived default on @a element:
	/// k log2( 1/h ), h its diameter over the mesh's, rounded up.
	int derivedLevels( mfem::Mesh &mesh, int element, int k )
	{
		mfem::Vector low, high;
		mesh.GetBoundingBox( low, high );
		double const span = std::hypot( high( 0 ) - low( 0 ), high( 1 ) - low( 1 ) );
		mfem::Array< int > vertices;
		mesh.GetElementVertices( element, vertices );
		double size = 0.0;
		for ( int i = 0; i < vertices.Size(); ++i )
			for ( int j = 0; j < i; ++j )
			{
				mfem::real_t const *a = mesh.GetVertex( vertices[ i ] );
				mfem::real_t const *b = mesh.GetVertex( vertices[ j ] );
				size = std::max( size, std::hypot( static_cast< double >( a[ 0 ] - b[ 0 ] ),
				                                   static_cast< double >( a[ 1 ] - b[ 1 ] ) ) );
			}
		return static_cast< int >( std::ceil( k*std::log2( span/size ) ) );
	}

	/// The saddle's Hessian at ( @a radius, @a z ), ( H_RR, H_Rz, H_zz ), by a
	/// central difference of the closed form at 1e-4, 1e-8 of it: an input,
	/// the located X-point's H as a test gives it.
	std::array< double, 3 > saddleHessian( double radius, double z )
	{
		double const h = 1.0e-4;
		double const centre = saddle( radius, z );
		return { ( saddle( radius + h, z ) - 2.0*centre + saddle( radius - h, z ) )/( h*h ),
		         ( saddle( radius + h, z + h ) - saddle( radius + h, z - h ) - saddle( radius - h, z + h )
		           + saddle( radius - h, z - h ) )/( 4.0*h*h ),
		         ( saddle( radius, z + h ) - 2.0*centre + saddle( radius, z - h ) )/( h*h ) };
	}

	/// The X-point's split at the physical point ( @a xR, @a xZ ) in
	/// @a element, its patch of @a rings, the line along v with its normal +u;
	/// with @a hessian, the patch's quadratic part the located Hessian's
	/// (CutPlasmaEdge::xPointLocatedHessian).
	meq::XPointSplit splitAt( mfem::Mesh &mesh, mfem::Table const &vertexElements, int element, double xR, double xZ,
	                          int rings, bool anchored, int levels, std::array< double, 3 > const *hessian = nullptr )
	{
		mfem::IsoparametricTransformation map;
		mesh.GetElementTransformation( element, &map );
		mfem::InverseElementTransformation inverse( &map );
		inverse.SetSolverType( mfem::InverseElementTransformation::Newton );
		mfem::Vector physical( 2 );
		physical( 0 ) = xR;
		physical( 1 ) = xZ;
		mfem::IntegrationPoint reference;
		inverse.Transform( physical, reference );
		meq::XPointSplit split;
		split.patch = meq::xPointPatchOf( mesh, &vertexElements, element, reference.x, reference.y, xR, xZ,
		                                  std::cos( saddleAngle ), std::sin( saddleAngle ), rings );
		split.element = element;
		split.x = split.patch.front().x;
		split.y = split.patch.front().y;
		split.normalX = split.patch.front().normalX;
		split.normalY = split.patch.front().normalY;
		split.levels = levels;
		split.anchored = anchored;
		split.xR = xR;
		split.xZ = xZ;
		if ( hessian != nullptr )
		{
			split.locatedHessian = true;
			for ( std::size_t m = 0; m < 3; ++m )
				split.hessian[ m ] = ( *hessian )[ m ];
		}
		return split;
	}
}

/// EDGE-NEWTON-PLAN.md SECTION 1.6 ON THE X-POINT ELEMENT'S VERTEX PATCH,
/// THE CUT FROM THE LOCATED X-POINT: ON EVERY ELEMENT OF THE PATCH, THE
/// X-POINT ELEMENT'S POLAR RULE INCLUDED, THE JACOBIAN IS THE RESIDUAL'S
/// DERIVATIVE (CutPlasmaEdge::xPointAnchor, SourceIntegrator::certifyPolar()). On a
/// saddle state at j = 0, x_X near the saddle and the patch about its
/// element, each element's residual and delivered current are differenced
/// against what Newton assembles: along the element's own dofs (J^Gamma, its
/// shape less its Taylor part at x_X, and the current row's edge part);
/// against psi_bnd, which moves no edge on the patch (the column's interior
/// part alone); and against x_X (SourceIntegrator::xPointAnchorColumns() with
/// the dividing line's own columns), at k = 2 and 3, one ring and, off the
/// default, two; each with the patch's quadratic part the element's own and
/// the located Hessian's (CutPlasmaEdge::xPointLocatedHessian), where H's
/// three columns (SourceIntegrator::xPointHessianColumns()) are differenced
/// too, and where at k = 2 the edge does not move with the element's dofs
/// at all, both sides zero (M-681). Also: x_X maps back to itself from each
/// element's reference coordinates, and the x_X and H columns are not small
/// (the control: a check that cannot see them would pass a zero).
BOOST_AUTO_TEST_CASE( thePatchCutFromTheLocatedXPointHasTheResidualsDerivatives )
{
	struct Case
	{
		int k;
		int rings;
		bool located;
	};
	for ( Case const c : { Case{ 2, 1, false }, Case{ 3, 1, false }, Case{ 2, 2, false }, Case{ 2, 1, true },
	                       Case{ 3, 1, true }, Case{ 2, 2, true } } )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, 8 );
		std::unique_ptr< mfem::Table > const vertexElements( mesh.GetVertexToElementTable() );
		auto const source = makeSource( 0, 25.0 );
		double const axis = 1.0;
		double const boundary = 0.3;
		source->setNormalisation( axis, boundary );
		source->setCurrentScale( 1.0 );
		mfem::L2_FECollection collection( c.k, 2, mfem::BasisType::GaussLobatto );
		mfem::FiniteElementSpace space( &mesh, &collection );
		mfem::GridFunction state( &space );
		mfem::FunctionCoefficient field( []( mfem::Vector const &x ) { return saddle( x( 0 ), x( 1 ) ); } );
		state.ProjectCoefficient( field );
		meq::CutPlasmaEdge classifier;
		classifier.enabled = true;
		meq::SourceIntegrator integrator( *source );
		integrator.setCutPlasmaEdge( &classifier );
		integrator.buildCutTables( space );

		// x_X off the saddle and off every vertex, as an iterate's is.
		double const xR = saddleR + 0.013;
		double const xZ = saddleZ - 0.007;
		mfem::DenseMatrix points( 2, 1 );
		points( 0, 0 ) = xR;
		points( 1, 0 ) = xZ;
		mfem::Array< int > found;
		mfem::Array< mfem::IntegrationPoint > references;
		BOOST_TEST_REQUIRE( mesh.FindPoints( points, found, references, false ) == 1 );
		int const xElement = found[ 0 ];
		int const levels = derivedLevels( mesh, xElement, c.k );
		// The located Hessian, where the case takes it: the saddle's at x_X.
		std::array< double, 3 > const hessian = saddleHessian( xR, xZ );
		std::array< double, 3 > const *const located = c.located ? &hessian : nullptr;
		meq::XPointSplit split = splitAt( mesh, *vertexElements, xElement, xR, xZ, c.rings, true, levels, located );
		integrator.setXPointSplit( &split );
		std::printf( "  k = %d, %d ring%s, quadratic part %s: the patch of %zu elements about element %d\n", c.k,
		             c.rings, c.rings == 1 ? "" : "s", c.located ? "the located Hessian's" : "each element's own",
		             split.patch.size(), xElement );

		auto elementState = [ & ]( int e )
		{
			mfem::Array< int > dofs;
			space.GetElementVDofs( e, dofs );
			mfem::Vector elfun;
			state.GetSubVector( dofs, elfun );
			return elfun;
		};
		auto currentOf = [ & ]( mfem::FiniteElement const &el, mfem::ElementTransformation &tr, mfem::Vector const &elfun,
		                        meq::CutQuadrature< mfem::real_t > const &rule )
		{
			double current = 0.0;
			mfem::Vector point, shape( el.GetDof() );
			for ( auto const &p : rule.inside )
			{
				mfem::IntegrationPoint ip;
				ip.Set2( p.x, p.y );
				tr.SetIntPoint( &ip );
				tr.Transform( ip, point );
				el.CalcShape( ip, shape );
				current += p.weight*tr.Weight()*source->scaledFInsidePlasma( point( 0 ), point( 1 ), shape*elfun )
				           /point( 0 );
			}
			return current;
		};
		std::function< double( double, double ) > const jump = [ & ]( double radius, double z )
		{
			return source->edgeJump( radius, z );
		};
		std::function< double( double, double, double ) > const jumpAt = [ & ]( double radius, double z, double psi )
		{
			return source->scaledFInsidePlasma( radius, z, psi );
		};

		int checked = 0;
		for ( meq::XPointSplit::PatchElement const &entry : split.patch )
		{
			int const e = entry.element;
			mfem::FiniteElement const &el = *space.GetFE( e );
			int const dof = el.GetDof();
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			mfem::Vector const elfun = elementState( e );

			// x_X from this element's reference coordinates.
			mfem::IntegrationPoint at;
			at.Set2( entry.x, entry.y );
			mfem::Vector back;
			tr.Transform( at, back );
			// To 5e-7 of |x_X|, what a final quantity needs: single reads
			// 2.6e-7 m at |x_X| = 1.03 m, double 6.7e-16 m (M-543).
			BOOST_TEST( std::hypot( back( 0 ) - xR, back( 1 ) - xZ ) < 5.0e-7*std::hypot( xR, xZ ),
			            "element " << e << ": x_X in its reference coordinates maps to ( " << back( 0 ) << ", "
			            << back( 1 ) << " )" );

			meq::CutQuadrature< mfem::real_t > rule;
			BOOST_TEST_REQUIRE( ( integrator.cutElement( el, elfun, rule, e ) == meq::CutClass::Cut ),
			                    "element " << e << " of the patch is not integrated on its split rule" );
			if ( rule.surface.empty() )
				continue;
			++checked;
			std::size_t const points = rule.inside.size() + rule.outside.size() + rule.surface.size();
			auto pointsAt = [ & ]( mfem::Vector const &u )
			{
				meq::CutQuadrature< mfem::real_t > r;
				integrator.cutElement( el, u, r, e );
				return r.inside.size() + r.outside.size() + r.surface.size();
			};
			/*
			 * ONE INSTRUMENT PER UNKNOWN AND ONE BOUND, 1e-3, IN BOTH BUILDS
			 * (M-543). Along the dofs, Richardson's ( 4 D( h ) - D( 2 h ) )/3
			 * at 1e-4, the largest step at which no element's rule changes in
			 * either build (at 1e-3 one or six do), along the step actually
			 * taken: double reads 1.5e-6 at worst. psi_bnd moves no edge on the
			 * patch, so it takes Richardson at 1e-2: double 1.7e-7. x_X moves
			 * the split's pieces and R5's refinement of them, which a coarse
			 * step of 2e-4 already reads (3.9e-4 in double), so it takes a
			 * central difference at 1e-4: double 1.4e-5, its current 4.9e-7.
			 *
			 * SINGLE IS RED, AT THESE STEPS AND AT EVERY OTHER: along the dofs
			 * 1.2e-2 to 0.35 (the current row 7.3e-3 to 2.6e-2), against
			 * psi_bnd 2.0e-2 to 8.3e-2, against x_X 0.40 to 1.0 and its current
			 * 0.23 to 9.7. Of the steps 1e-5 to 1e-2, plain and extrapolated,
			 * the best one reads 6.3e-2 along the dofs, 6.9e-2 against psi_bnd
			 * and 0.18 against x_X at its worst element, the error falling as
			 * the step rises until the rule changes -- a noise in the patch's
			 * residual far above the format's, which no step removes.
			 */
			double const dofStep = 1.0e-4;
			double const boundaryStep = 1.0e-2;
			double const xStep = 1.0e-4;
			mfem::Vector residual( dof );
			integrator.AssembleElementVector( el, tr, elfun, residual );

			// Along the element's dofs: J^Gamma and the interior, and the
			// current row's edge part.
			mfem::Vector direction( dof );
			for ( int i = 0; i < dof; ++i )
				direction( i ) = std::cos( 0.37*i + 0.2 )*( 1.0 - boundary );
			int ruleChanges = 0;
			auto alongDofs = [ & ]( double s, mfem::Vector &out, double &current, mfem::Vector &applied )
			{
				mfem::Vector up( elfun ), down( elfun ), plus( dof ), minus( dof );
				up.Add( s, direction );
				down.Add( -s, direction );
				applied = up;
				applied -= down;
				applied /= 2.0*s;
				ruleChanges += ( pointsAt( up ) != points ? 1 : 0 ) + ( pointsAt( down ) != points ? 1 : 0 );
				integrator.AssembleElementVector( el, tr, up, plus );
				integrator.AssembleElementVector( el, tr, down, minus );
				out = plus;
				out -= minus;
				out /= 2.0*s;
				meq::CutQuadrature< mfem::real_t > ruleUp, ruleDown;
				integrator.cutElement( el, up, ruleUp, e );
				integrator.cutElement( el, down, ruleDown, e );
				current = ( currentOf( el, tr, up, ruleUp ) - currentOf( el, tr, down, ruleDown ) )/( 2.0*s );
			};
			mfem::Vector differenced, coarse, applied, appliedCoarse;
			double currentDifferenced = 0.0, currentCoarse = 0.0;
			alongDofs( dofStep, differenced, currentDifferenced, applied );
			alongDofs( 2.0*dofStep, coarse, currentCoarse, appliedCoarse );
			differenced *= 4.0/3.0;
			differenced.Add( -1.0/3.0, coarse );
			currentDifferenced = ( 4.0*currentDifferenced - currentCoarse )/3.0;
			applied *= 4.0/3.0;
			applied.Add( -1.0/3.0, appliedCoarse );
			BOOST_TEST( ruleChanges == 0, "element " << e << ": the rule changed within the step" );
			mfem::DenseMatrix gradient;
			integrator.AssembleElementGrad( el, tr, elfun, gradient );
			mfem::Vector assembled( dof );
			gradient.Mult( applied, assembled );
			mfem::Vector error( assembled );
			error -= differenced;
			/*
			 * At k = 2 under the located Hessian the patch's remainder, psi_h
			 * less its second-order Taylor part, is zero, so the edge does not
			 * move with the element's dofs and j = 0's interior does not either:
			 * both sides are zero, and the check is that they are, to 1e-9 of
			 * the residual per unit psi.
			 */
			bool const edgeFixed = c.located && c.k == 2;
			double const fieldScale = residual.Norml2()/( 1.0 - boundary );
			double const fieldError = edgeFixed
			                          ? std::max( assembled.Norml2(), differenced.Norml2() )/fieldScale
			                          : error.Norml2()/differenced.Norml2();

			mfem::Vector currentRow( dof );
			currentRow = 0.0;
			double total = 0.0;
			integrator.integrateCutBorder( el, tr, elfun, rule,
				[ & ]( double radius, double z, double psi )
				{
					return source->scaledDFdPsiInsidePlasma( radius, z, psi );
				}, &jump, currentRow, total, &jumpAt );
			double const currentError = edgeFixed
			                            ? std::max( std::abs( currentRow*applied ), std::abs( currentDifferenced ) )
			                              *( 1.0 - boundary )/std::abs( currentOf( el, tr, elfun, rule ) )
			                            : std::abs( ( currentRow*applied ) - currentDifferenced )
			                              /std::abs( currentDifferenced );

			// Against psi_bnd: the interior's normalisation alone.
			auto againstBoundary = [ & ]( double s )
			{
				mfem::Vector plus( dof ), minus( dof );
				source->setNormalisation( axis, boundary + s );
				integrator.AssembleElementVector( el, tr, elfun, plus );
				source->setNormalisation( axis, boundary - s );
				integrator.AssembleElementVector( el, tr, elfun, minus );
				source->setNormalisation( axis, boundary );
				plus -= minus;
				plus /= 2.0*s;
				return plus;
			};
			mfem::Vector boundaryDifferenced = againstBoundary( boundaryStep );
			boundaryDifferenced *= 4.0/3.0;
			boundaryDifferenced.Add( -1.0/3.0, againstBoundary( 2.0*boundaryStep ) );
			mfem::Vector boundaryColumn( dof );
			boundaryColumn = 0.0;
			double boundaryTotal = 0.0;
			integrator.integrateCutBorder( el, tr, elfun, rule,
				[ & ]( double radius, double z, double psi )
				{
					double dFdAxis = 0.0;
					double dFdBoundary = 0.0;
					source->normalisationDerivativesInsidePlasma( radius, z, psi, dFdAxis, dFdBoundary );
					return -dFdBoundary;
				}, &jump, boundaryColumn, boundaryTotal );
			mfem::Vector boundaryError( boundaryColumn );
			boundaryError -= boundaryDifferenced;
			double const boundaryColumnError = boundaryError.Norml2()/boundaryDifferenced.Norml2();

			// Against x_X: the cut's own motion and the dividing line's.
			mfem::DenseMatrix anchorColumns, lineColumns;
			double anchorCurrent[ 2 ] = { 0.0, 0.0 };
			double lineCurrent[ 2 ] = { 0.0, 0.0 };
			double length = 0.0;
			integrator.xPointAnchorColumns( el, tr, elfun, rule, anchorColumns, anchorCurrent );
			meq::XPointSplit line = split;
			line.element = e;
			line.x = entry.x;
			line.y = entry.y;
			line.normalX = entry.normalX;
			line.normalY = entry.normalY;
			integrator.xPointColumns( el, tr, elfun, line, lineColumns, lineCurrent, length );
			double worstX = 0.0, worstXCurrent = 0.0, smallestX = 1.0e300;
			for ( int column = 0; column < 2; ++column )
			{
				// The split's pieces follow the line, and R5's refinement of
				// them with it: no point count is held fixed against x_X, the
				// agreement below is the check.
				auto againstX = [ & ]( double s, mfem::Vector &out, double &current )
				{
					double const dR = column == 0 ? s : 0.0;
					double const dz = column == 1 ? s : 0.0;
					mfem::Vector plus( dof ), minus( dof );
					meq::XPointSplit moved = splitAt( mesh, *vertexElements, xElement, xR + dR, xZ + dz, c.rings, true,
					                                  levels, located );
					integrator.setXPointSplit( &moved );
					integrator.AssembleElementVector( el, tr, elfun, plus );
					meq::CutQuadrature< mfem::real_t > rulePlus;
					integrator.cutElement( el, elfun, rulePlus, e );
					double const currentPlus = currentOf( el, tr, elfun, rulePlus );
					moved = splitAt( mesh, *vertexElements, xElement, xR - dR, xZ - dz, c.rings, true, levels, located );
					integrator.setXPointSplit( &moved );
					integrator.AssembleElementVector( el, tr, elfun, minus );
					meq::CutQuadrature< mfem::real_t > ruleMinus;
					integrator.cutElement( el, elfun, ruleMinus, e );
					double const currentMinus = currentOf( el, tr, elfun, ruleMinus );
					integrator.setXPointSplit( &split );
					out = plus;
					out -= minus;
					out /= 2.0*s;
					current = ( currentPlus - currentMinus )/( 2.0*s );
				};
				mfem::Vector xDifferenced;
				double xCurrentDifferenced = 0.0;
				againstX( xStep, xDifferenced, xCurrentDifferenced );
				mfem::Vector xAssembled( dof );
				for ( int i = 0; i < dof; ++i )
					xAssembled( i ) = anchorColumns( i, column ) + lineColumns( i, column );
				mfem::Vector xError( xAssembled );
				xError -= xDifferenced;
				worstX = std::max( worstX, static_cast<double>( xError.Norml2()/xDifferenced.Norml2() ) );
				smallestX = std::min( smallestX, static_cast<double>( xDifferenced.Norml2()/residual.Norml2() ) );
				worstXCurrent = std::max( worstXCurrent,
				                          std::abs( anchorCurrent[ column ] + lineCurrent[ column ] - xCurrentDifferenced )
				                          /std::abs( xCurrentDifferenced ) );
			}
			/*
			 * Against H, where the quadratic part is the located Hessian's
			 * (SourceIntegrator::xPointHessianColumns()): a central difference
			 * in each component at 1e-4 of |H|, the step x_X takes, H moving
			 * the cut as x_X does.
			 */
			double worstH = 0.0, worstHCurrent = 0.0, smallestH = 1.0e300;
			if ( c.located )
			{
				mfem::DenseMatrix hessianColumns;
				double hessianCurrent[ 3 ] = { 0.0, 0.0, 0.0 };
				integrator.xPointHessianColumns( el, tr, elfun, rule, hessianColumns, hessianCurrent );
				double const hStep = 1.0e-4*std::max( { std::abs( hessian[ 0 ] ), std::abs( hessian[ 1 ] ),
				                                         std::abs( hessian[ 2 ] ) } );
				for ( int m = 0; m < 3; ++m )
				{
					mfem::Vector plus( dof ), minus( dof );
					meq::XPointSplit moved = split;
					moved.hessian[ m ] += hStep;
					integrator.setXPointSplit( &moved );
					integrator.AssembleElementVector( el, tr, elfun, plus );
					meq::CutQuadrature< mfem::real_t > rulePlus;
					integrator.cutElement( el, elfun, rulePlus, e );
					double const currentPlus = currentOf( el, tr, elfun, rulePlus );
					moved.hessian[ m ] = split.hessian[ m ] - hStep;
					integrator.AssembleElementVector( el, tr, elfun, minus );
					meq::CutQuadrature< mfem::real_t > ruleMinus;
					integrator.cutElement( el, elfun, ruleMinus, e );
					double const currentMinus = currentOf( el, tr, elfun, ruleMinus );
					integrator.setXPointSplit( &split );
					mfem::Vector hDifferenced( plus );
					hDifferenced -= minus;
					hDifferenced /= 2.0*hStep;
					double const hCurrentDifferenced = ( currentPlus - currentMinus )/( 2.0*hStep );
					mfem::Vector hError( dof );
					for ( int i = 0; i < dof; ++i )
						hError( i ) = hessianColumns( i, m ) - hDifferenced( i );
					worstH = std::max( worstH, static_cast< double >( hError.Norml2()/hDifferenced.Norml2() ) );
					worstHCurrent = std::max( worstHCurrent, std::abs( hessianCurrent[ m ] - hCurrentDifferenced )
					                                         /std::abs( hCurrentDifferenced ) );
					smallestH = std::min( smallestH, static_cast< double >( hDifferenced.Norml2()*std::abs( hessian[ m ] )
					                                                        /residual.Norml2() ) );
				}
			}
			std::printf( "    element %5d: %4zu surface, %6zu volume points; along the dofs %.2e, the current row %.2e; against "
			             "psi_bnd %.2e; against x_X %.2e, its current %.2e, the column %.2e of the residual",
			             e, rule.surface.size(), rule.inside.size() + rule.outside.size(), fieldError, currentError,
			             boundaryColumnError, worstX, worstXCurrent, smallestX );
			if ( c.located )
				std::printf( "; against H %.2e, its current %.2e, the column times |H| %.2e of the residual", worstH,
				             worstHCurrent, smallestH );
			std::printf( "\n" );
			std::fflush( stdout );
			double const bound = 1.0e-3;
			double const fieldBound = edgeFixed ? 1.0e-9 : bound;
			BOOST_TEST( fieldError < fieldBound, "k = " << c.k << ", element " << e << ": J^Gamma on the patch misses "
			            "the residual's derivative along the dofs by " << fieldError
			            << ( edgeFixed ? " (at k = 2 under the located Hessian both should vanish)" : "" ) );
			BOOST_TEST( currentError < fieldBound, "k = " << c.k << ", element " << e << ": the current row's edge "
			            "part on the patch misses its derivative by " << currentError
			            << ( edgeFixed ? " (at k = 2 under the located Hessian both should vanish)" : "" ) );
			BOOST_TEST( boundaryColumnError < bound, "k = " << c.k << ", element " << e << ": psi_bnd's column on "
			            "the patch misses the residual's derivative by " << boundaryColumnError
			            << "; the patch's edge does not move with psi_bnd" );
			BOOST_TEST( worstX < bound, "k = " << c.k << ", element " << e << ": x_X's columns on the patch miss "
			            "the residual's derivative by " << worstX );
			BOOST_TEST( worstXCurrent < bound, "k = " << c.k << ", element " << e << ": the current row against "
			            "x_X misses its derivative by " << worstXCurrent );
			BOOST_TEST( smallestX > 1.0e-4, "k = " << c.k << ", element " << e << ": the residual hardly moves with "
			            "x_X, so the check cannot see the columns" );
			if ( c.located )
			{
				BOOST_TEST( worstH < bound, "k = " << c.k << ", element " << e << ": H's columns on the patch miss the "
				            "residual's derivative by " << worstH );
				BOOST_TEST( worstHCurrent < bound, "k = " << c.k << ", element " << e << ": the current row against "
				            "H misses its derivative by " << worstHCurrent );
				BOOST_TEST( smallestH > 1.0e-4, "k = " << c.k << ", element " << e << ": the residual hardly moves "
				            "with H, so the check cannot see its columns" );
			}
		}
		BOOST_TEST( checked >= 3, "k = " << c.k << ": only " << checked << " elements of the patch are cut" );
		integrator.setXPointSplit( nullptr );
	}
}

/// THE CONSISTENCY OF CUTTING THE PATCH FROM THE LOCATED X-POINT (M-453):
/// on the saddle state, the plasma's area in each element of the X-point
/// element's patch, at x_X the saddle, against the exact one (the state is a
/// quartic, so a P_4 space holds it and its own cut is exact), summed over
/// the patch, on four dyadic meshes. Cut from the located X-point
/// (CutPlasmaEdge::xPointAnchor), the X-point element on the polar rule about
/// it, the error falls at k+1, the element's own
/// error over a |grad psi| that is O( h ) on the patch, times the patch's
/// O( h ) extent: the same order as each element on its own psi_h with the
/// split, and under the fixed-mesh target min( k+1, j+1.5 ) at j = 0 by a
/// whole order and more, so it costs the orders nothing. Printed beside it:
/// the X-point element split alone, its neighbours on their own psi_h,
/// which counts their private side as plasma, an O( h^2 ) area. In single
/// the ladder meets the format's floor on the area, and the order is read
/// above it (M-471). The patch's quadratic part from the located Hessian,
/// read from grad psi/R projected at degree k as the solver reads q_h, falls
/// at k+1 too; its control, that Hessian's off-diagonal moved by 5%, at 2
/// (M-681).
BOOST_AUTO_TEST_CASE( thePatchCutFromTheLocatedXPointIsConsistentAtTheElementsOrder )
{
	auto const source = makeSource( 0, 25.0 );
	source->setNormalisation( 1.0, 0.3 );
	source->setCurrentScale( 1.0 );
	mfem::FunctionCoefficient field( []( mfem::Vector const &x ) { return saddle( x( 0 ), x( 1 ) ); } );
	/*
	 * Anchored: each patch element's own quadratic part; Located: the located
	 * X-point's Hessian, read as the solver reads it, R_X sym( grad q_h ) at
	 * x_X, q_h here grad psi/R projected on the vector space of degree k;
	 * LocatedOff, the mutation control, that Hessian's off-diagonal moved by
	 * 5% of sqrt( |H_RR H_zz| ): scaling H would move no cut, since at k = 2
	 * the patch's level set is H's own.
	 */
	enum class Treatment { Anchored, OwnPolynomial, XPointElementAlone, Located, LocatedOff };
	mfem::VectorFunctionCoefficient flux( 2, []( mfem::Vector const &x, mfem::Vector &q )
	{
		double const c = std::cos( saddleAngle ), s = std::sin( saddleAngle );
		double const dr = x( 0 ) - saddleR, dz = x( 1 ) - saddleZ;
		double const u = c*dr + s*dz, v = -s*dr + c*dz;
		double const du = 2.0*u + 2.1*u*u - 0.4*v*v + 1.8*u*v*v;
		double const dv = -3.0*v - 0.8*u*v + 0.9*v*v + 1.8*u*u*v;
		q.SetSize( 2 );
		q( 0 ) = ( c*du - s*dv )/x( 0 );
		q( 1 ) = ( s*du + c*dv )/x( 0 );
	} );
	// The plasma's area in each element of @a patchOf's patch, under a
	// treatment, on a space of degree @a k.
	auto areas = [ & ]( mfem::Mesh &mesh, int k, Treatment treatment, meq::XPointSplit const &patchOf )
	{
		mfem::L2_FECollection collection( k, 2, mfem::BasisType::GaussLobatto );
		mfem::FiniteElementSpace space( &mesh, &collection );
		mfem::GridFunction state( &space );
		state.ProjectCoefficient( field );
		bool const located = treatment == Treatment::Located || treatment == Treatment::LocatedOff;
		meq::CutPlasmaEdge classifier;
		classifier.enabled = true;
		classifier.xPointAnchor = treatment == Treatment::Anchored || located;
		meq::SourceIntegrator integrator( *source );
		integrator.setCutPlasmaEdge( &classifier );
		integrator.buildCutTables( space );
		meq::XPointSplit split = patchOf;
		split.levels = derivedLevels( mesh, split.element, k );
		split.anchored = classifier.xPointAnchor;
		if ( treatment == Treatment::XPointElementAlone )
			split.patch.clear();
		if ( located )
		{
			mfem::FiniteElementSpace vectorSpace( &mesh, &collection, 2 );
			mfem::GridFunction q( &vectorSpace );
			q.ProjectCoefficient( flux );
			mfem::DenseMatrix points( 2, 1 );
			points( 0, 0 ) = patchOf.xR;
			points( 1, 0 ) = patchOf.xZ;
			mfem::Array< int > found;
			mfem::Array< mfem::IntegrationPoint > references;
			mesh.FindPoints( points, found, references, false );
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( patchOf.element, &tr );
			mfem::IntegrationPoint at = references[ 0 ];
			if ( found[ 0 ] != patchOf.element )
			{
				mfem::InverseElementTransformation inverse( &tr );
				mfem::Vector x( 2 );
				x( 0 ) = patchOf.xR;
				x( 1 ) = patchOf.xZ;
				inverse.Transform( x, at );
			}
			tr.SetIntPoint( &at );
			mfem::DenseMatrix gradient;
			q.GetVectorGradient( tr, gradient );
			split.locatedHessian = true;
			split.hessian[ 0 ] = patchOf.xR*gradient( 0, 0 );
			split.hessian[ 1 ] = patchOf.xR*0.5*( gradient( 0, 1 ) + gradient( 1, 0 ) );
			split.hessian[ 2 ] = patchOf.xR*gradient( 1, 1 );
			if ( treatment == Treatment::LocatedOff )
				split.hessian[ 1 ] += 0.05*std::sqrt( std::abs( split.hessian[ 0 ]*split.hessian[ 2 ] ) );
		}
		integrator.setXPointSplit( &split );
		std::vector< double > out;
		for ( meq::XPointSplit::PatchElement const &entry : patchOf.patch )
		{
			int const e = entry.element;
			mfem::Array< int > dofs;
			space.GetElementVDofs( e, dofs );
			mfem::Vector elfun;
			state.GetSubVector( dofs, elfun );
			meq::CutQuadrature< mfem::real_t > rule;
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			double area = 0.0;
			if ( integrator.cutElement( *space.GetFE( e ), elfun, rule, e ) == meq::CutClass::Cut )
				for ( auto const &p : rule.inside )
					area += p.weight;
			else
			{
				// Wholly inside or outside on its own psi_h, read at the
				// element's centroid.
				mfem::IntegrationPoint centroid;
				centroid.Set2( 1.0/3.0, 1.0/3.0 );
				area = state.GetValue( e, centroid ) > 0.3 ? 0.5 : 0.0;
			}
			out.push_back( area*std::abs( tr.Weight() ) );
		}
		return out;
	};
	for ( int k : { 2, 3 } )
	{
		// k = 3 against P_4 still: the quartic term is what P_3 misses.
		std::printf( "  k = %d: the patch's area error, summed over it\n      n  elements   from x_X       own psi_h     "
		             "X element alone   located H     H_Rz moved\n", k );
		std::vector< double > anchored, own, locatedH, locatedOff;
		for ( int n : { 8, 16, 32, 64 } )
		{
			mfem::Mesh mesh = meq::tests::makeMesh( box, n );
			std::unique_ptr< mfem::Table > const vertexElements( mesh.GetVertexToElementTable() );
			// x_X the saddle, in the element holding it.
			mfem::DenseMatrix points( 2, 1 );
			points( 0, 0 ) = saddleR;
			points( 1, 0 ) = saddleZ;
			mfem::Array< int > found;
			mfem::Array< mfem::IntegrationPoint > references;
			BOOST_TEST_REQUIRE( mesh.FindPoints( points, found, references, false ) == 1 );
			meq::XPointSplit const patchOf = splitAt( mesh, *vertexElements, found[ 0 ], saddleR, saddleZ, 1, false, 0 );
			std::vector< double > const exact = areas( mesh, 4, Treatment::OwnPolynomial, patchOf );
			double errors[ 5 ] = { 0.0, 0.0, 0.0, 0.0, 0.0 };
			for ( Treatment t : { Treatment::Anchored, Treatment::OwnPolynomial, Treatment::XPointElementAlone,
			                      Treatment::Located, Treatment::LocatedOff } )
			{
				std::vector< double > const got = areas( mesh, k, t, patchOf );
				for ( std::size_t i = 0; i < got.size(); ++i )
					errors[ static_cast< int >( t ) ] += std::abs( got[ i ] - exact[ i ] );
			}
			anchored.push_back( errors[ 0 ] );
			own.push_back( errors[ 1 ] );
			locatedH.push_back( errors[ 3 ] );
			locatedOff.push_back( errors[ 4 ] );
			std::printf( "    %3d %9zu   %.4e   %.4e   %.4e     %.4e    %.4e\n", n, patchOf.patch.size(), errors[ 0 ],
			             errors[ 1 ], errors[ 2 ], errors[ 3 ], errors[ 4 ] );
			std::fflush( stdout );
		}
		std::printf( "    orders, from x_X:" );
		for ( std::size_t i = 1; i < anchored.size(); ++i )
			std::printf( " %.2f", std::log2( anchored[ i - 1 ]/anchored[ i ] ) );
		std::printf( "; own psi_h:" );
		for ( std::size_t i = 1; i < own.size(); ++i )
			std::printf( " %.2f", std::log2( own[ i - 1 ]/own[ i ] ) );
		std::printf( "; located H:" );
		for ( std::size_t i = 1; i < locatedH.size(); ++i )
			std::printf( " %.2f", std::log2( locatedH[ i - 1 ]/locatedH[ i ] ) );
		std::printf( "; H_Rz moved:" );
		for ( std::size_t i = 1; i < locatedOff.size(); ++i )
			std::printf( " %.2f", std::log2( locatedOff[ i - 1 ]/locatedOff[ i ] ) );
		std::printf( "\n" );
		std::fflush( stdout );
		/*
		 * IN SINGLE THE LADDER REACHES THE FORMAT'S FLOOR. Near the saddle a
		 * round-off delta in psi moves the cut over an area of about
		 * delta/sqrt( |det grad grad psi| ) times a logarithm, so the floor is
		 * measured in eps times psi_X/sqrt( |det grad grad psi| ) = 0.3/sqrt( 6 )
		 * m^2, and it does not fall with h. Against double, the same code, the
		 * anchored column's share of the format reads at most 50 of those at
		 * k = 2 and 2700 at k = 3, where it does not fall over n = 32 and 64:
		 * most of it the halves the polar rule's guard (certifyPolar()) reads
		 * as within their round-off, and with the guard off the arithmetic
		 * alone at 430. A level is read while its error is above 8192 of them,
		 * 1.2e-4 m^2 in single, 2.9 times the worst floored level's 2785; the
		 * rate is asserted over the last two neighbouring levels so read, and
		 * where fewer than two are it is skipped loudly. In double every level
		 * is read. M-471.
		 */
		double const saddleArea = 0.3/std::sqrt( 2.0*3.0 );
		double const floorConstant = 8192.0;
		std::size_t last = anchored.size();
		for ( std::size_t i = anchored.size(); i-- > 1; )
			if ( meq::tests::aboveTheFormatsFloor( anchored[ i - 1 ], saddleArea, floorConstant )
			     && meq::tests::aboveTheFormatsFloor( anchored[ i ], saddleArea, floorConstant ) )
			{
				last = i;
				break;
			}
		if ( last == anchored.size() )
		{
			std::printf( "    *** SKIPPED k = %d: fewer than two neighbouring levels stand above this build's floor "
			             "on the patch's area, %.0f eps x 0.3/sqrt( 6 ) = %.3e m^2, so the order is not measurable. "
			             "M-471\n", k, floorConstant, floorConstant*saddleArea*static_cast< double >(
				             std::numeric_limits< mfem::real_t >::epsilon() ) );
			std::fflush( stdout );
			continue;
		}
		if ( last + 1 < anchored.size() )
		{
			std::printf( "    the order from n = %d to %d, the finer levels under this build's floor on the patch's "
			             "area, %.3e m^2. M-471\n", 8 << static_cast< int >( last - 1 ), 8 << static_cast< int >( last ),
			             floorConstant*saddleArea*static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() ) );
			std::fflush( stdout );
		}
		double const order = std::log2( anchored[ last - 1 ]/anchored[ last ] );
		BOOST_TEST( order > k + 1 - 0.3, "k = " << k << ": cut from the located X-point, the patch's area falls at "
		            << order << ", short of k+1 = " << k + 1 << " less the pair slack" );
		// The located Hessian's quadratic part, and its control: H_Rz moved,
		// the asymptotes turn by O( 1 ) on the patch, an O( h^2 ) area.
		double const locatedOrder = std::log2( locatedH[ last - 1 ]/locatedH[ last ] );
		BOOST_TEST( locatedOrder > k + 1 - 0.3, "k = " << k << ": the patch's quadratic part from the located "
		            "Hessian, the area falls at " << locatedOrder << ", short of k+1 = " << k + 1 << " less the pair "
		            "slack" );
		double const offOrder = std::log2( locatedOff[ last - 1 ]/locatedOff[ last ] );
		BOOST_TEST( offOrder < k + 1 - 0.3, "k = " << k << ": the control, the located Hessian's H_Rz moved, "
		            "still falls at " << offOrder << ", so the check cannot see the Hessian" );
	}
}

/// A PATCH ELEMENT WHOSE REMAINDER IS ITS OWN ROUND-OFF HAS NO LEVEL SET, AND
/// THE POLAR RULE DOES NOT CUT ON THE ROUND-OFF'S SIGNS (M-459). On an affine
/// state Lambda - psi_bnd, the element polynomial less its first-order Taylor
/// part at x_X, is zero, and computed it is round-off of either sign: cut on
/// it, the rule refines to its depth cap, and on the diverted machine a patch
/// element so read exhausted 4 GB. SourceIntegrator::certifyPolar() bounds
/// the round-off from the arithmetic (anchorPatch()'s noise), and a half of a
/// fan triangle within it along every ray is no level set. Asserted, at k = 2
/// and 3 on one ring and two: every element of the patch is cut with nothing
/// inside it and no surface. The control: an affine state plus a remainder
/// above the round-off, 1e5 and 1e6 eps of the saddle's, eps real_t's, is
/// cut, the core's side inside, and neither runs out of memory, as zeroing
/// ray by ray did at a remainder 1e-6 and 1e-8 in double (M-459). The guard's
/// bound is first order in the unit round-off, so the largest remainder it
/// reads as none is about the same multiple of eps in both formats: at
/// k = 3 up to 8400 eps, the first it reads 1.4e4 to 1.7e4 eps (M-471).
/// The controls stand 12 and 120 times above the largest read as none.
BOOST_AUTO_TEST_CASE( theAnchoredCutReadsARoundOffRemainderAsNoLevelSet )
{
	struct Case
	{
		int k;
		int rings;
	};
	double const eps = static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() );
	for ( Case const c : { Case{ 2, 1 }, Case{ 3, 1 }, Case{ 2, 2 } } )
		for ( double const remainder : { 0.0, 1.0e5*eps, 1.0e6*eps } )
		{
			mfem::Mesh mesh = meq::tests::makeMesh( box, 8 );
			std::unique_ptr< mfem::Table > const vertexElements( mesh.GetVertexToElementTable() );
			auto const source = makeSource( 0, 25.0 );
			source->setNormalisation( 1.0, 0.3 );
			source->setCurrentScale( 1.0 );
			mfem::L2_FECollection collection( c.k, 2, mfem::BasisType::GaussLobatto );
			mfem::FiniteElementSpace space( &mesh, &collection );
			mfem::GridFunction state( &space );
			mfem::FunctionCoefficient field( [ remainder ]( mfem::Vector const &x )
			{
				double const affine = 0.3 + 0.2*( x( 0 ) - saddleR ) - 0.1*( x( 1 ) - saddleZ );
				return affine + remainder*( saddle( x( 0 ), x( 1 ) ) - 0.3 );
			} );
			state.ProjectCoefficient( field );
			meq::CutPlasmaEdge classifier;
			classifier.enabled = true;
			meq::SourceIntegrator integrator( *source );
			integrator.setCutPlasmaEdge( &classifier );
			integrator.buildCutTables( space );
			double const xR = saddleR + 0.013;
			double const xZ = saddleZ - 0.007;
			mfem::DenseMatrix points( 2, 1 );
			points( 0, 0 ) = xR;
			points( 1, 0 ) = xZ;
			mfem::Array< int > found;
			mfem::Array< mfem::IntegrationPoint > references;
			BOOST_TEST_REQUIRE( mesh.FindPoints( points, found, references, false ) == 1 );
			meq::XPointSplit split = splitAt( mesh, *vertexElements, found[ 0 ], xR, xZ, c.rings, true,
			                                  derivedLevels( mesh, found[ 0 ], c.k ) );
			integrator.setXPointSplit( &split );
			int withPlasma = 0;
			std::size_t largest = 0;
			for ( meq::XPointSplit::PatchElement const &entry : split.patch )
			{
				mfem::Array< int > dofs;
				space.GetElementVDofs( entry.element, dofs );
				mfem::Vector elfun;
				state.GetSubVector( dofs, elfun );
				meq::CutQuadrature< mfem::real_t > rule;
				BOOST_TEST_REQUIRE( ( integrator.cutElement( *space.GetFE( entry.element ), elfun, rule, entry.element )
				                      == meq::CutClass::Cut ) );
				largest = std::max( largest, rule.inside.size() + rule.outside.size() + rule.surface.size() );
				if ( !rule.inside.empty() )
					++withPlasma;
				if ( remainder == 0.0 )
					BOOST_TEST( ( rule.inside.empty() && rule.surface.empty() ),
					            "k = " << c.k << ", " << c.rings << " ring(s), element " << entry.element << ": an "
					            "affine state's remainder is round-off, and the polar rule cut on its signs: "
					            << rule.inside.size() << " inside and " << rule.surface.size() << " surface points" );
			}
			std::printf( "  k = %d, %d ring(s), remainder %.0e eps = %.2e: %zu elements, %d with plasma, at most %zu "
			             "points an element\n", c.k, c.rings, remainder/eps, remainder, split.patch.size(), withPlasma,
			             largest );
			std::fflush( stdout );
			if ( remainder > 0.0 )
				BOOST_TEST( withPlasma > 0, "k = " << c.k << ": a remainder " << remainder/eps << " eps of the "
				            "saddle's, " << remainder << ", 12 times or more above the largest the guard reads as "
				            "round-off (M-471), was read as none" );
			integrator.setXPointSplit( nullptr );
		}
}

/// A DELIVERED INTEGRAL'S EDGE PART: d/du of int_{Omega_p} g( Psi )/R, the
/// toroidal flux's integrand with G = g^2 = 4 + 3 Psi, so g( 0 ) = 2 is not
/// zero at the edge -- the q-driven flux pin's row (meq::PsiIntegrand). Its
/// interior part is the slope integrand's column, its edge part
/// assemblePsiIntegrandEdge()'s, against a central difference along a
/// direction in the potential; and without the edge part, the control.
BOOST_AUTO_TEST_CASE( theDeliveredIntegralsEdgePartIsItsDerivative )
{
	for ( int k : { 1, 2, 3 } )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, 8 );
		auto const source = makeSource( 0, 25.0 );
		mfem::FunctionCoefficient state( []( mfem::Vector const &x ) { return bump( x( 0 ), x( 1 ) ); } );
		meq::GradShafranovSolver solver( mesh, k );
		solver.setSource( *source, 1.0 );
		solver.setBoundaryData( state );
		solver.setInitialGuess( state );
		// A difference at round-off reads a rule that changes no decision
		// within its step: the tight target's, R5 at its floor.
		meq::CutPlasmaEdge tight;
		tight.enabled = true;
		tight.accuracyTarget = 1e-12;
		solver.setCutPlasmaEdge( tight );
		solver.prepare();
		// The labels the integrand reads and the cut rule's, one pair.
		source->setNormalisation( solver.psiAxis(), solver.psiBoundary() );

		mfem::Vector at( solver.state() );
		int const potentialOffset = solver.fluxSpace().GetVSize();
		int const potentialEnd = potentialOffset + solver.potentialSpace().GetVSize();
		for ( int i = potentialOffset; i < potentialEnd; ++i )
			at( i ) += 0.01*std::sin( 1.7*i + 0.4 );
		mfem::Vector d;
		directionOf( 1, at.Size(), potentialOffset, potentialEnd, d );

		meq::PsiIntegrand root;
		root.kind = meq::PsiIntegrandKind::Root;
		root.polynomial = { 4.0, 3.0 };
		meq::PsiIntegrand slope = root;
		slope.kind = meq::PsiIntegrandKind::SlopeOverRoot;

		auto integral = [ & ]( mfem::Vector const &x )
		{
			mfem::Vector column;
			solver.assemblePsiIntegrandColumn( x, root, column );
			double sum = 0.0;
			for ( int i = potentialOffset; i < potentialEnd; ++i )
				sum -= column( i );
			return sum;
		};
		/*
		 * A CENTRAL DIFFERENCE AT 1e-3, ALONG THE STEP ACTUALLY TAKEN, WITH NO
		 * ELEMENT CHANGING ITS CUT WITHIN IT (asserted), against 1e-3 of the
		 * edge part in both builds (M-543). At 1e-5 single reads 5.7e-2 to
		 * 0.17, its rounding over the step; 1e-3 is the largest step at which
		 * no element of double changes its cut (at 3e-3 one does at k = 2),
		 * where double's truncation is 1.4e-7. Single reads 8.5e-4 and
		 * 7.3e-4 at k = 1 and 2; at k = 3 two of its elements change their
		 * cut within the step, as they do at every step from 1e-3 to 3e-2 in
		 * six directions, and it reads 2.7e-3: red. Without the edge part,
		 * 1.00 in both builds.
		 */
		double const h = 1.0e-3;
		CutCertificates classes( *source, solver );
		auto const centre = classes( at );
		int changes = 0;
		mfem::Vector plusState( at ), minusState( at );
		plusState.Add( h, d );
		minusState.Add( -h, d );
		changes += CutCertificates::changes( centre, classes( plusState ) );
		changes += CutCertificates::changes( centre, classes( minusState ) );
		double const differenced = ( integral( plusState ) - integral( minusState ) )/( 2.0*h );
		d = plusState;
		d -= minusState;
		d /= 2.0*h;
		BOOST_TEST( changes == 0, "k = " << k << ": " << changes << " elements change their cut within the step, so "
		            "the difference reads a rule switch and not a derivative" );

		auto assembled = [ & ]( double borderWeight, double &edgePart, bool own = true )
		{
			meq::CutPlasmaEdge settings = solver.cutPlasmaEdge();
			settings.borderEdgeWeight = borderWeight;
			settings.ownDerivative = own;
			solver.setCutPlasmaEdge( settings );
			mfem::Vector column, edge;
			solver.assemblePsiIntegrandColumn( at, slope, column );
			double againstBoundary = 0.0;
			solver.assemblePsiIntegrandEdge( at, root, edge, againstBoundary );
			double interior = 0.0;
			edgePart = 0.0;
			for ( int i = potentialOffset; i < potentialEnd; ++i )
			{
				interior -= column( i )*d( i );
				edgePart += edge( i )*d( i );
			}
			return interior + edgePart;
		};
		double edgeOn = 0.0, edgeOff = 0.0, edgeTransport = 0.0;
		double const transport = assembled( 1.0, edgeTransport, false );
		double const off = assembled( 0.0, edgeOff );
		double const on = assembled( 1.0, edgeOn );
		double const scale = std::abs( edgeOn );
		std::printf( "  k = %d: d/du int g/R along a direction, differenced %.10e, assembled %.10e (edge part %.3e); "
		             "relative %.3e, on the transport form %.3e, without the edge part %.3e; %d changes within the "
		             "step\n", k, differenced, on, edgeOn, std::abs( on - differenced )/scale,
		             std::abs( transport - differenced )/scale, std::abs( off - differenced )/scale, changes );
		std::fflush( stdout );
		double const bound = 1.0e-3;
		BOOST_TEST( std::abs( on - differenced )/scale < bound,
		            "k = " << k << ": the delivered integral's derivative misses by "
		            << std::abs( on - differenced )/scale << " of its edge part" );
		BOOST_TEST( std::abs( off - differenced )/scale > 10.0*bound,
		            "k = " << k << ": without its edge part the derivative misses by only "
		            << std::abs( off - differenced )/scale << ", so the check cannot see it" );
	}
}

namespace
{
	/// One stage of the j = 0 continuation: how it ended, and the X-point's
	/// two columns at its root against psi_bnd's.
	struct JZeroStage
	{
		double pedestal = 0.0;
		bool converged = false;
		std::string failure;
		std::size_t steps = 0;
		int longestCrawl = 0;
		XPointColumns columns;
	};

	/// THE DIVERTED MACHINE AT j = 0, reached once per process: continuation
	/// in the pedestal, 0 to 0.05 in five stages, each stage from the last's
	/// state, labels, scale and X-point, on the shipped mesh. The last stage's
	/// machine is kept, solved at its root, for the cases that read it.
	struct JZeroContinuation
	{
		bool done = false;
		std::vector< JZeroStage > stages;
		std::unique_ptr< meqtest::Machine > last;
	};

	double const jZeroPedestal = 0.05;
	int const jZeroStages = 5;

	JZeroContinuation &jZeroContinuation()
	{
		static JZeroContinuation out;
		if ( out.done )
			return out;
		out.done = true;
		std::unique_ptr< meqtest::Machine > previous;
		for ( int stage = 0; stage <= jZeroStages; ++stage )
		{
			JZeroStage result;
			result.pedestal = jZeroPedestal*stage/jZeroStages;
			auto m = std::make_unique< meqtest::Machine >( meqtest::buildMachine() );
			meqtest::completeMachine( *m, result.pedestal );
			if ( previous )
			{
				m->solver->setXPointBoundary( previous->solver->xPointR(), previous->solver->xPointZ() );
				m->solver->setInitialState( previous->solver->state(), previous->solver->exteriorCoefficients() );
				m->solver->setBoundaryFluxInitial( previous->solver->psiBoundary() );
				m->solver->setPlasmaCurrentScaleInitial( previous->solver->plasmaCurrentScale() );
			}
			else
				m->solver->setXPointBoundary( meqtest::referenceXPointR + 0.05, meqtest::referenceXPointZ + 0.05 );
			m->solver->setXPointRelocationCap( 0.1 );
			m->solver->setCutPlasmaEdge( true );
			try
			{
				// The first stage is the cold j >= 1 solve: its branch chosen
				// first (solveChoosingBranch()); every later stage is warm.
				if ( previous )
					m->solver->solve();
				else
					m->solver->solveChoosingBranch();
				result.converged = true;
			}
			catch ( std::exception const &failed )
			{
				result.failure = failed.what();
			}
			result.steps = m->solver->borderSteps().size();
			result.longestCrawl = std::max( m->solver->longestCrawl(), m->solver->branchStageCrawl() );
			meq::XPointSplit const split = m->solver->xPointSplit();
			if ( result.converged && split.element >= 0 )
			{
				mfem::GridFunction const &psi = m->solver->potential();
				mfem::Array< int > dofs;
				psi.FESpace()->GetElementVDofs( split.element, dofs );
				mfem::Vector elfun;
				psi.GetSubVector( dofs, elfun );
				result.columns = xPointColumns( *m, split, psi, elfun );
			}
			std::printf( "    pedestal %.3f: %s in %zu, longest crawl %d; X ( %.6f, %.6f ), psi_ax %.9e, psi_bnd %.9e, "
			             "scale %.6f; the dividing line inside { Psi > 0 } %.3e m, its column %.3e per unit dx_X and "
			             "%.3e per unit dtheta against psi_bnd's %.3e\n", result.pedestal,
			             result.converged ? "converged" : result.failure.c_str(), result.steps, result.longestCrawl,
			             m->solver->xPointR(), m->solver->xPointZ(), m->solver->psiAxis(), m->solver->psiBoundary(),
			             m->solver->plasmaCurrentScale(), result.columns.length, result.columns.translation,
			             result.columns.rotation, result.columns.boundary );
			std::fflush( stdout );
			out.stages.push_back( result );
			if ( !result.converged )
				return out;
			previous = std::move( m );
		}
		out.last = std::move( previous );
		return out;
	}
}

/// THE DIVERTED MACHINE AT j = 0 ON THE CUT RULE (EDGE-NEWTON-PLAN.md section
/// 1.6): examples/diverted-tokamak.toml's machine with each of p' and g g'
/// raised by a pedestal, a fraction of its own value at Psi = 1/2, so the
/// source does not vanish at the edge; reached by continuation in the
/// pedestal from the j >= 1 machine (jZeroContinuation(); from freegs4e's
/// j >= 1 guess a pedestal of 0.05 crawls far from the root, M-443).
/// Asserted: every stage converges with no crawl, and at the last, Newton
/// per component from the root moved by eps and one step taken (M-439's
/// sweep, the X-point's two columns left out as by default) superlinear
/// across the sweep, the order between its largest and smallest
/// perturbation above 1.8 in the field block, the psi_bnd row and the
/// current row. Its two largest perturbations move a ring element out of the
/// fill for one step, so their e_1 is that element's jump and not Newton's
/// order; below them e_1/e_0^2 wanders by 5x at 0.05 and 10x at 0.01, where
/// this case is red (M-451). The continuation's first stage is the cold
/// j >= 1 solve, its branch chosen first (solveChoosingBranch(), M-700).
BOOST_AUTO_TEST_CASE( theDivertedMachineAtJZeroSolvesOnTheCutRule )
{
	using Step = meq::GradShafranovSolver::BorderStep;
	std::printf( "\n  the diverted machine at j = 0, by continuation in the pedestal\n" );
	JZeroContinuation &continuation = jZeroContinuation();
	for ( JZeroStage const &stage : continuation.stages )
	{
		BOOST_TEST( stage.converged, "pedestal " << stage.pedestal << ": " << stage.failure
		            << ( stage.pedestal == 0.0 ? std::string( ". Here " ) + coldStartCause : std::string() ) );
		BOOST_TEST( stage.longestCrawl == 0, "pedestal " << stage.pedestal << ": the solve crawled "
		            << stage.longestCrawl << " steps" );
	}
	BOOST_TEST_REQUIRE( continuation.last != nullptr, "the continuation did not reach its last stage; its first, the "
	                    "cold j >= 1 solve, fails where " << coldStartCause );
	meqtest::Machine &m = *continuation.last;

	// One step from the root moved by eps; back to the root between
	// perturbations, so every label restarts there.
	mfem::Vector const root( m.solver->state() );
	std::vector< double > const exterior = m.solver->exteriorCoefficients();
	double const rootScale = m.solver->plasmaCurrentScale();
	double const rootBoundary = m.solver->psiBoundary();
	double const span = m.solver->psiAxis() - rootBoundary;
	int const from = m.solver->fluxSpace().GetVSize();
	int const to = from + m.solver->potentialSpace().GetVSize();
	double const relative = m.config->getSolver().newtonRelativeTolerance;
	double const absolute = m.config->getSolver().newtonAbsoluteTolerance;
	std::vector< double Step::* > const fields = { &Step::fieldNorm, &Step::boundary, &Step::current };
	char const *names[] = { "field", "psi_bnd", "current" };
	std::vector< std::vector< std::pair< double, double > > > pairs( fields.size() );
	for ( double eps : { 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6 } )
	{
		mfem::Vector start( root );
		for ( int i = from; i < to; ++i )
			start( i ) += eps*span*std::cos( 0.37*i + 0.2 );
		m.solver->setInitialState( start, exterior );
		m.solver->setBoundaryFluxInitial( rootBoundary );
		m.solver->setPlasmaCurrentScaleInitial( ( 1.0 + eps )*rootScale );
		m.solver->setNewtonControl( 0.0, 0.0, 1 );
		try
		{
			m.solver->solve();
		}
		catch ( std::exception const & )
		{
			// One step and no target: "did not converge" is the expected end.
		}
		auto const steps = m.solver->borderSteps();
		BOOST_TEST_REQUIRE( steps.size() >= 2u );
		for ( std::size_t c = 0; c < fields.size(); ++c )
			pairs[ c ].emplace_back( std::abs( steps[ 0 ].*fields[ c ] ), std::abs( steps[ 1 ].*fields[ c ] ) );
		m.solver->setInitialState( root, exterior );
		m.solver->setBoundaryFluxInitial( rootBoundary );
		m.solver->setPlasmaCurrentScaleInitial( rootScale );
		m.solver->setNewtonControl( relative, absolute, 20 );
		BOOST_REQUIRE_NO_THROW( m.solver->solve() );
	}
	for ( std::size_t c = 0; c < fields.size(); ++c )
	{
		std::vector< std::pair< double, double > > const &p = pairs[ c ];
		std::printf( "    the sweep, %-8s e_1/e_0^2", names[ c ] );
		for ( auto const &q : p )
			std::printf( " %.3e", q.second/( q.first*q.first ) );
		std::printf( "; pair orders" );
		for ( std::size_t i = 1; i < p.size(); ++i )
			std::printf( " %.2f", std::log( p[ i - 1 ].second/p[ i ].second )/std::log( p[ i - 1 ].first/p[ i ].first ) );
		double const overall = std::log( p.front().second/p.back().second )/std::log( p.front().first/p.back().first );
		std::printf( "; across the sweep %.2f\n", overall );
		std::fflush( stdout );
		BOOST_TEST( overall > 1.8, "the diverted machine at j = 0, the " << names[ c ] << " row: Newton's order "
		            "across the sweep is " << overall << ", not superlinear at the plan's e^2 ln e" );
	}
}

/// A REQUESTED MODE MUST CONVERGE: THE DIVERTED MACHINE AT j = 0 ON THE CUT
/// RULE UNDER REFINEMENT. The continuation's last stage (pedestal 0.05) on the
/// shipped mesh, then on one and two uniform refinements, each level started
/// from the one below's answer carried across (meq::FieldTransfer), its
/// X-point, psi_bnd and scale. Asserted: each level converges, and psi_bnd's
/// and the scale's differences between neighbouring levels fall by at least
/// 2^( 1.5 - 0.3 ), the fixed-mesh target min( k+1, j+1.5 ) at j = 0 less the
/// two-tier rule's pair slack. RED: they do not fall (M-443), where the
/// same study at j >= 1 falls by 145 to 198; 0.05 is 0.002 to 0.004 below a
/// fold of this branch, and the other branch at 0.05 falls at order 3
/// (M-450); and the continuation it starts from does not start, its cold
/// j >= 1 stage ending at the relocation cap (coldStartCause, M-455).
/// TODO, SECOND.
BOOST_AUTO_TEST_CASE( theDivertedMachineAtJZeroConvergesUnderRefinement )
{
	JZeroContinuation &continuation = jZeroContinuation();
	BOOST_TEST_REQUIRE( continuation.last != nullptr, "the continuation did not reach its last stage; its first, the "
	                    "cold j >= 1 solve, fails where " << coldStartCause );
	struct Level
	{
		int elements = 0;
		double axis = 0.0, boundary = 0.0, scale = 0.0, xR = 0.0, xZ = 0.0;
	};
	auto read = []( meqtest::Machine &m )
	{
		return Level{ m.sub->GetNE(), m.solver->psiAxis(), m.solver->psiBoundary(), m.solver->plasmaCurrentScale(),
		              m.solver->xPointR(), m.solver->xPointZ() };
	};
	std::vector< Level > levels = { read( *continuation.last ) };
	std::unique_ptr< meqtest::Machine > below;
	meqtest::Machine *coarser = continuation.last.get();
	for ( int refinements = 1; refinements <= 2; ++refinements )
	{
		auto m = std::make_unique< meqtest::Machine >( meqtest::buildMachine( refinements ) );
		meqtest::completeMachine( *m, jZeroPedestal );
		meq::FieldTransfer transfer( *coarser->sub );
		transfer.transfer( coarser->solver->potential(), m->zero, *m->carried );
		m->solver->setInitialGuess( *m->carried );
		m->solver->setXPointBoundary( coarser->solver->xPointR(), coarser->solver->xPointZ() );
		m->solver->setBoundaryFluxInitial( coarser->solver->psiBoundary() );
		m->solver->setPlasmaCurrentScaleInitial( coarser->solver->plasmaCurrentScale() );
		m->solver->setXPointRelocationCap( 0.1 );
		m->solver->setCutPlasmaEdge( true );
		std::string failure;
		try
		{
			m->solver->solve();
		}
		catch ( std::exception const &failed )
		{
			failure = failed.what();
		}
		BOOST_TEST_REQUIRE( failure.empty(), refinements << " refinements: " << failure );
		levels.push_back( read( *m ) );
		below = std::move( m );
		coarser = below.get();
	}
	std::printf( "\n  the diverted machine at j = 0 under refinement\n" );
	for ( Level const &l : levels )
		std::printf( "    %6d elements: X ( %.9f, %.9f ), psi_ax %.12e, psi_bnd %.12e, scale %.9f\n", l.elements, l.xR,
		             l.xZ, l.axis, l.boundary, l.scale );
	double const target = 1.5 - 0.3;
	for ( auto const field : { &Level::boundary, &Level::scale, &Level::axis } )
	{
		double const coarse = levels[ 1 ].*field - levels[ 0 ].*field;
		double const fine = levels[ 2 ].*field - levels[ 1 ].*field;
		double const order = std::log2( std::abs( coarse/fine ) );
		char const *name = field == &Level::boundary ? "psi_bnd" : field == &Level::scale ? "the scale" : "psi_ax";
		std::printf( "    %s: differences %.3e, %.3e, the order %.2f\n", name, coarse, fine, order );
		std::fflush( stdout );
		BOOST_TEST( order > target, "the diverted machine at j = 0: " << name << " converges at " << order
		            << " under refinement, its differences " << coarse << " then " << fine << ", short of "
		            << target << " (min( k+1, j+1.5 ) less the pair slack). A requested mode must converge "
		            "with h (TODO, SECOND)" );
	}
}

/// THE DIVERTED MACHINE SOLVES COLD ON THE CUT RULE ON A REFINED MESH, BY
/// THE DECISION'S ROUTE (EDGE-NEWTON-PLAN.md section 9; TODO, SECOND): the
/// branch is chosen on the shipped mesh (solveChoosingBranch(), freegs4e's
/// guess, XP-3 seeded 0.05 m from its null in each coordinate, psi_bnd from
/// zero) and carried up one uniform refinement warm, its state, X-point,
/// psi_bnd and scale (meq::FieldTransfer). Cold on the refined mesh itself
/// the machine's three discrete equilibria decide by the mesh, the seed and
/// psi_bnd's start which one is reached, if any (M-449, M-455). Asserted:
/// both levels converge with no crawl, on freegs4e's branch, told from
/// M-449's other two roots by the nearest one.
BOOST_AUTO_TEST_CASE( theDivertedMachineSolvesColdOnTheCutRuleOnceRefined )
{
	meqtest::Machine coarse = meqtest::buildMachine( 0 );
	meqtest::completeMachine( coarse );
	coarse.solver->setXPointBoundary( meqtest::referenceXPointR + 0.05, meqtest::referenceXPointZ + 0.05 );
	coarse.solver->setXPointRelocationCap( 0.1 );
	coarse.solver->setCutPlasmaEdge( true );
	std::string failure;
	try
	{
		coarse.solver->solveChoosingBranch();
	}
	catch ( std::exception const &failed )
	{
		failure = failed.what();
	}
	std::printf( "\n  the diverted machine on the cut rule, the shipped mesh (%d elements), cold: %s in %zu; psi_ax %.9e\n",
	             coarse.sub->GetNE(), failure.empty() ? "converged" : failure.c_str(),
	             coarse.solver->borderSteps().size(), coarse.solver->psiAxis() );
	BOOST_TEST_REQUIRE( failure.empty(), "the diverted machine's cold solve on the shipped mesh: " << failure );
	checkBranchStages( coarse, "the shipped mesh" );

	meqtest::Machine m = meqtest::buildMachine( 1 );
	meqtest::completeMachine( m );
	meq::FieldTransfer transfer( *coarse.sub );
	transfer.transfer( coarse.solver->potential(), m.zero, *m.carried );
	m.solver->setInitialGuess( *m.carried );
	m.solver->setXPointBoundary( coarse.solver->xPointR(), coarse.solver->xPointZ() );
	m.solver->setBoundaryFluxInitial( coarse.solver->psiBoundary() );
	m.solver->setPlasmaCurrentScaleInitial( coarse.solver->plasmaCurrentScale() );
	m.solver->setXPointRelocationCap( 0.1 );
	m.solver->setCutPlasmaEdge( true );
	try
	{
		m.solver->solve();
	}
	catch ( std::exception const &failed )
	{
		failure = failed.what();
	}
	std::printf( "  one refinement (%d elements), warm from it: %s in %zu, longest crawl %d; psi_ax %.9e\n",
	             m.sub->GetNE(), failure.empty() ? "converged" : failure.c_str(), m.solver->borderSteps().size(),
	             m.solver->longestCrawl(), m.solver->psiAxis() );
	std::fflush( stdout );
	BOOST_TEST_REQUIRE( failure.empty(), "the diverted machine carried up one refinement: " << failure );
	BOOST_TEST( m.solver->longestCrawl() == 0, "the refined level crawled " << m.solver->longestCrawl() << " steps" );
	// The branch is told by the nearest root, not by a tolerance on
	// freegs4e's value: A moves 8.6e-05 between these meshes, and B and C
	// (M-449, the shipped mesh) lie 2.2e-03 and 2.1e-03 from it. Half the
	// smaller gap separates A from both.
	double const rootB = 8.486740e-02, rootC = 8.052104e-02;
	double const halfGap = 0.5*std::min( std::abs( rootB - meqtest::referencePsiAxis ),
	                                     std::abs( rootC - meqtest::referencePsiAxis ) );
	for ( meqtest::Machine *level : { &coarse, &m } )
		BOOST_TEST( std::abs( level->solver->psiAxis() - meqtest::referencePsiAxis ) < halfGap,
		            level->sub->GetNE() << " elements: psi_ax " << level->solver->psiAxis() << " against freegs4e's "
		            << meqtest::referencePsiAxis << ", farther than half the gap to the nearest other root ("
		            << halfGap << "): another branch (M-449's B at " << rootB << ", C at " << rootC << ")" );
}

namespace
{
	/// A cold solve of the diverted machine on the cut rule from freegs4e's
	/// guess, XP-3 seeded at freegs4e's null plus @a offset in each
	/// coordinate, the relocation cap 0.1. psi_bnd starts at zero, a fresh
	/// solver's default, or at the guess's own flux at the seed when
	/// @a boundaryFromGuess. Empty on success, else what the solve threw.
	std::string solveDivertedCold( meqtest::Machine &m, double offset, bool boundaryFromGuess )
	{
		double const seedR = meqtest::referenceXPointR + offset;
		double const seedZ = meqtest::referenceXPointZ + offset;
		if ( boundaryFromGuess )
		{
			double flux = 0.0;
			BOOST_TEST_REQUIRE( meqtest::valueAt( *m.carried, seedR, seedZ, flux ), "the seed is outside the mesh" );
			m.solver->setBoundaryFluxInitial( flux );
		}
		m.solver->setXPointBoundary( seedR, seedZ );
		m.solver->setXPointRelocationCap( 0.1 );
		m.solver->setCutPlasmaEdge( true );
		try
		{
			m.solver->solve();
		}
		catch ( std::exception const &failed )
		{
			return failed.what();
		}
		return "";
	}

	/// Solve @a m on the cut rule from @a from's answer: the whole state when
	/// the two share a mesh, the potential carried by meq::FieldTransfer when
	/// they do not; and the X-point, psi_bnd and the scale in both cases.
	std::string solveDivertedFrom( meqtest::Machine &m, meqtest::Machine &from )
	{
		if ( m.sub->GetNE() == from.sub->GetNE() )
			m.solver->setInitialState( from.solver->state(), from.solver->exteriorCoefficients() );
		else
		{
			meq::FieldTransfer transfer( *from.sub );
			transfer.transfer( from.solver->potential(), m.zero, *m.carried );
			m.solver->setInitialGuess( *m.carried );
		}
		m.solver->setXPointBoundary( from.solver->xPointR(), from.solver->xPointZ() );
		m.solver->setBoundaryFluxInitial( from.solver->psiBoundary() );
		m.solver->setPlasmaCurrentScaleInitial( from.solver->plasmaCurrentScale() );
		m.solver->setXPointRelocationCap( 0.1 );
		m.solver->setCutPlasmaEdge( true );
		try
		{
			m.solver->solve();
		}
		catch ( std::exception const &failed )
		{
			return failed.what();
		}
		return "";
	}

	std::unique_ptr< meqtest::Machine > divertedMachine( int refinements, double pedestal )
	{
		auto m = std::make_unique< meqtest::Machine >( meqtest::buildMachine( refinements ) );
		meqtest::completeMachine( *m, pedestal );
		return m;
	}

	void printDivertedState( std::string const &label, meqtest::Machine &m, std::string const &failure )
	{
		std::printf( "    %-34s %6d elements: %s in %zu; X ( %.6f, %.6f ), psi_ax %.9e, psi_bnd %.9e, scale %.6f, "
		             "axis ( %.4f, %.4f )\n", label.c_str(), m.sub->GetNE(),
		             failure.empty() ? "converged" : failure.substr( 0, 120 ).c_str(), m.solver->borderSteps().size(),
		             m.solver->xPointR(), m.solver->xPointZ(), m.solver->psiAxis(), m.solver->psiBoundary(),
		             m.solver->plasmaCurrentScale(), m.solver->axisR(), m.solver->axisZ() );
		std::fflush( stdout );
	}
}

/// THE DIVERTED MACHINE'S BRANCHES ON THE CUT RULE: an instrument, run by
/// name, for MEASUREMENTS.md M-449 and M-450. Nothing is asserted but that
/// each branch's root is reached.
///
/// At j >= 1 the machine has three discrete equilibria within 3 cm of one
/// another, A (freegs4e's), B and C, each found by a cold solve and each
/// reproduced on the mesh below; which one a cold solve reaches, if any,
/// depends on the mesh, the seed and where psi_bnd starts. Each is then
/// continued in the pedestal on the shipped mesh -- 0.01 to 0.05, 0.002 to
/// 0.06, 0.02 to 0.2, stopping at the first stage that does not converge --
/// and A at 0.01, 0.02 and 0.03 and B at 0.05 are refined twice, each level
/// from the one below, as theDivertedMachineAtJZeroConvergesUnderRefinement
/// refines A at 0.05.
BOOST_AUTO_TEST_CASE( theDivertedMachinesBranchesOnTheCutRule, * boost::unit_test::disabled() )
{
	std::printf( "\n  the diverted machine's branches on the cut rule, cold from freegs4e's guess\n" );
	struct Cold
	{
		char const *label;
		int refinements;
		double offset;
		bool boundaryFromGuess;
	};
	std::vector< std::unique_ptr< meqtest::Machine > > roots;
	for ( Cold const &c : { Cold{ "seed +0.05, psi_bnd from 0", 0, 0.05, false },
	                        Cold{ "seed +0.05, psi_bnd from 0", 1, 0.05, false },
	                        Cold{ "seed +0.05, psi_bnd from 0", 2, 0.05, false },
	                        Cold{ "seed +0, psi_bnd from 0", 1, 0.0, false },
	                        Cold{ "seed +0.02, psi_bnd from 0", 1, 0.02, false },
	                        Cold{ "seed +0.05, psi_bnd from the guess", 0, 0.05, true },
	                        Cold{ "seed +0.05, psi_bnd from the guess", 1, 0.05, true },
	                        Cold{ "seed +0.05, psi_bnd from the guess", 2, 0.05, true } } )
	{
		auto m = divertedMachine( c.refinements, 0.0 );
		std::string const failure = solveDivertedCold( *m, c.offset, c.boundaryFromGuess );
		printDivertedState( c.label, *m, failure );
		roots.push_back( failure.empty() ? std::move( m ) : nullptr );
	}
	// A from the shipped mesh's cold solve, B and C carried down from one
	// refinement's.
	BOOST_TEST_REQUIRE( ( roots[ 0 ] && roots[ 6 ] && roots[ 4 ] ),
	                    "a branch's cold solve no longer converges; the instrument's starts have moved" );
	std::printf( "\n  B and C on the shipped mesh\n" );
	std::unique_ptr< meqtest::Machine > branchB = divertedMachine( 0, 0.0 );
	std::string failure = solveDivertedFrom( *branchB, *roots[ 6 ] );
	printDivertedState( "B", *branchB, failure );
	BOOST_TEST_REQUIRE( failure.empty() );
	std::unique_ptr< meqtest::Machine > branchC = divertedMachine( 0, 0.0 );
	failure = solveDivertedFrom( *branchC, *roots[ 4 ] );
	printDivertedState( "C", *branchC, failure );
	BOOST_TEST_REQUIRE( failure.empty() );

	std::vector< double > pedestals;
	for ( int i = 1; i <= 5; ++i )
		pedestals.push_back( 0.01*i );
	for ( int i = 1; i <= 5; ++i )
		pedestals.push_back( 0.05 + 0.002*i );
	for ( int i = 1; i <= 7; ++i )
		pedestals.push_back( 0.06 + 0.02*i );
	// Every converged stage is kept: the refinement studies below start from
	// two of them.
	std::vector< std::vector< std::unique_ptr< meqtest::Machine > > > stages( 3 );
	char const *names[] = { "A", "B", "C" };
	meqtest::Machine *starts[] = { roots[ 0 ].get(), branchB.get(), branchC.get() };
	for ( int branch = 0; branch < 3; ++branch )
	{
		std::printf( "\n  %s, continued in the pedestal on the shipped mesh\n", names[ branch ] );
		meqtest::Machine *from = starts[ branch ];
		for ( double pedestal : pedestals )
		{
			auto m = divertedMachine( 0, pedestal );
			std::string const stage = solveDivertedFrom( *m, *from );
			char label[ 32 ];
			std::snprintf( label, sizeof label, "pedestal %.3f", pedestal );
			printDivertedState( label, *m, stage );
			if ( !stage.empty() )
				break;
			stages[ static_cast< std::size_t >( branch ) ].push_back( std::move( m ) );
			from = stages[ static_cast< std::size_t >( branch ) ].back().get();
		}
	}
	// Stage i < 5 is pedestal 0.01 ( i + 1 ).
	auto stageAt = [ & ]( int branch, std::size_t i ) -> meqtest::Machine *
	{
		std::size_t const b = static_cast< std::size_t >( branch );
		return stages[ b ].size() > i ? stages[ b ][ i ].get() : nullptr;
	};

	struct Study
	{
		char const *label;
		meqtest::Machine *start;
		double pedestal;
	};
	for ( Study const &study : { Study{ "A at pedestal 0.01", stageAt( 0, 0 ), 0.01 },
	                             Study{ "A at pedestal 0.02", stageAt( 0, 1 ), 0.02 },
	                             Study{ "A at pedestal 0.03", stageAt( 0, 2 ), 0.03 },
	                             Study{ "B at pedestal 0.05", stageAt( 1, 4 ), 0.05 } } )
	{
		BOOST_TEST_REQUIRE( study.start != nullptr, study.label << " was not reached" );
		std::printf( "\n  %s under refinement\n", study.label );
		printDivertedState( "", *study.start, "" );
		std::vector< std::unique_ptr< meqtest::Machine > > levels;
		meqtest::Machine *below = study.start;
		std::vector< std::array< double, 3 > > values = { { below->solver->psiAxis(), below->solver->psiBoundary(),
		                                                     below->solver->plasmaCurrentScale() } };
		for ( int refinements = 1; refinements <= 2; ++refinements )
		{
			auto m = divertedMachine( refinements, study.pedestal );
			std::string const level = solveDivertedFrom( *m, *below );
			printDivertedState( "", *m, level );
			if ( !level.empty() )
				break;
			values.push_back( { m->solver->psiAxis(), m->solver->psiBoundary(), m->solver->plasmaCurrentScale() } );
			levels.push_back( std::move( m ) );
			below = levels.back().get();
		}
		char const *quantities[] = { "psi_ax", "psi_bnd", "the scale" };
		for ( int q = 0; q < 3 && values.size() == 3; ++q )
		{
			double const coarse = values[ 1 ][ q ] - values[ 0 ][ q ];
			double const fine = values[ 2 ][ q ] - values[ 1 ][ q ];
			std::printf( "      %-9s differences %+.3e, %+.3e, the order %.2f\n", quantities[ q ], coarse, fine,
			             std::log2( std::abs( coarse/fine ) ) );
		}
		std::fflush( stdout );
	}
}

/// THE BORDERED STEP MOVES THE FIELD ALONG x_X's COLUMNS: on the X-point's
/// anchored patch x_X's columns are live, and the step that takes A from
/// pedestal 0.04 to 0.05, 0.002 to 0.004 below its fold (M-450, M-457), is
/// Newton's only if the field moves along their backsolved columns as along
/// every other border's. Started from A as built at j >= 1 (the X-point
/// element alone, on its own psi_h), since under the patch the cold j >= 1
/// solve from psi_bnd = 0 ends at the relocation cap, which is CE-5's branch
/// control and not this case's (M-455); continued on the patch in stages of
/// 0.01. Asserted: every stage converges with no crawl. Without x_X's field
/// direction the 0.05 stage does not converge in 201 steps (M-457).
BOOST_AUTO_TEST_CASE( theBorderedStepMovesTheFieldAlongTheXPointsColumns )
{
	meq::CutPlasmaEdge asBuilt;
	asBuilt.enabled = true;
	asBuilt.xPointPatchRings = 0;
	asBuilt.xPointAnchor = false;
	auto previous = divertedMachine( 0, 0.0 );
	previous->solver->setXPointBoundary( meqtest::referenceXPointR + 0.05, meqtest::referenceXPointZ + 0.05 );
	previous->solver->setXPointRelocationCap( 0.1 );
	previous->solver->setCutPlasmaEdge( asBuilt );
	std::string failure;
	try
	{
		previous->solver->solve();
	}
	catch ( std::exception const &failed )
	{
		failure = failed.what();
	}
	BOOST_TEST_REQUIRE( failure.empty(), "A as built at j >= 1: " << failure );
	printDivertedState( "A as built, j >= 1", *previous, failure );
	for ( int stage = 1; stage <= jZeroStages; ++stage )
	{
		double const pedestal = jZeroPedestal*stage/jZeroStages;
		auto m = divertedMachine( 0, pedestal );
		failure = solveDivertedFrom( *m, *previous );
		char label[ 64 ];
		std::snprintf( label, sizeof label, "on the patch, pedestal %.3f", pedestal );
		printDivertedState( label, *m, failure );
		BOOST_TEST_REQUIRE( failure.empty(), "pedestal " << pedestal << " on the X-point's patch: " << failure
		                    << ". A has a root there, 0.002 to 0.004 below its fold (M-457): the bordered step must "
		                    "move the field along x_X's backsolved columns where they are live" );
		BOOST_TEST( m->solver->longestCrawl() == 0, "pedestal " << pedestal << ": the solve crawled "
		            << m->solver->longestCrawl() << " steps" );
		previous = std::move( m );
	}
}

/// THE X-POINT'S ANCHORED PATCH IS THE PLASMA'S BY ITS GEOMETRY, NOT BY THE
/// FILL'S NODAL TEST (PlasmaComponent::fill() with a decided set). The
/// diverted machine on the shipped mesh, A at j >= 1 as built and then at
/// pedestal 0.01 on the patch: at the answer every element of the patch is
/// held, and the fill's held set does not move when the X-point element's
/// nodal values are pushed below the edge or above it, where a nodal test
/// would drop it or take it; the private flux region below x_X stays out and
/// the core above it stays in. The control: the same push on an element of
/// the core outside the patch takes it out. Under the nodal test this state
/// holds 7 of the patch's 13 elements, and the push moves the held set
/// (M-460).
BOOST_AUTO_TEST_CASE( theAnchoredPatchIsThePlasmasByItsGeometry )
{
	meq::CutPlasmaEdge asBuilt;
	asBuilt.enabled = true;
	asBuilt.xPointPatchRings = 0;
	asBuilt.xPointAnchor = false;
	auto cold = divertedMachine( 0, 0.0 );
	cold->solver->setXPointBoundary( meqtest::referenceXPointR + 0.05, meqtest::referenceXPointZ + 0.05 );
	cold->solver->setXPointRelocationCap( 0.1 );
	cold->solver->setCutPlasmaEdge( asBuilt );
	std::string failure;
	try
	{
		cold->solver->solve();
	}
	catch ( std::exception const &failed )
	{
		failure = failed.what();
	}
	BOOST_TEST_REQUIRE( failure.empty(), "A as built at j >= 1: " << failure );
	auto m = divertedMachine( 0, 0.01 );
	failure = solveDivertedFrom( *m, *cold );
	printDivertedState( "on the patch, pedestal 0.010", *m, failure );
	BOOST_TEST_REQUIRE( failure.empty(), failure );

	meq::GradShafranovSolver &solver = *m->solver;
	meq::XPointSplit const &split = solver.xPointSplit();
	BOOST_TEST_REQUIRE( split.anchored );
	BOOST_TEST_REQUIRE( split.element >= 0 );
	std::vector< int > patch;
	for ( meq::XPointSplit::PatchElement const &entry : split.patch )
		patch.push_back( entry.element );
	if ( patch.empty() )
		patch.push_back( split.element );
	auto inPatch = [ & ]( int e ) { return std::find( patch.begin(), patch.end(), e ) != patch.end(); };

	mfem::Vector state( solver.state() );
	mfem::FiniteElementSpace &space = solver.potentialSpace();
	mfem::Mesh &mesh = *space.GetMesh();
	int const offset = state.Size() - space.GetVSize() - solver.traceSpace().GetVSize();
	double const boundary = solver.psiBoundary();
	double const span = solver.psiAxis() - boundary;
	std::vector< char > before( static_cast< std::size_t >( mesh.GetNE() ) );
	for ( int e = 0; e < mesh.GetNE(); ++e )
		before[ static_cast< std::size_t >( e ) ] = solver.elementInPlasma( e ) ? 1 : 0;

	BOOST_TEST( solver.plasmaDecidedElements() == static_cast< int >( patch.size() ),
	            solver.plasmaDecidedElements() << " of the patch's " << patch.size() << " elements held by their "
	            "geometry" );
	for ( int const e : patch )
		BOOST_TEST( solver.elementInPlasma( e ), "element " << e << " of the anchored patch is not held" );

	// Every node of an element and its centroid, as the private flux region
	// below x_X and the core above it read them.
	int privateElements = 0, coreElements = 0;
	double const xR = solver.xPointR(), xZ = solver.xPointZ();
	for ( int e = 0; e < mesh.GetNE(); ++e )
	{
		if ( inPatch( e ) )
			continue;
		mfem::Array< int > dofs;
		space.GetElementDofs( e, dofs );
		bool allInside = true;
		for ( int i = 0; i < dofs.Size(); ++i )
			allInside = allInside && ( state( offset + dofs[ i ] ) - boundary )/span > 0.0;
		mfem::Vector centre;
		mesh.GetElementCenter( e, centre );
		double const distance = std::hypot( centre( 0 ) - xR, centre( 1 ) - xZ );
		if ( !allInside || distance > 0.15 )
			continue;
		if ( centre( 1 ) < xZ - 0.02 )
		{
			++privateElements;
			BOOST_TEST( !solver.elementInPlasma( e ), "element " << e << " of the private flux region, ( "
			            << centre( 0 ) << ", " << centre( 1 ) << " ), is held" );
		}
		else if ( centre( 1 ) > xZ + 0.02 )
		{
			++coreElements;
			BOOST_TEST( solver.elementInPlasma( e ), "element " << e << " of the core, ( " << centre( 0 ) << ", "
			            << centre( 1 ) << " ), is not held" );
		}
	}
	std::printf( "    the patch %zu elements, held by geometry %d; within 0.15 m of x_X, %d private and %d core "
	             "elements wholly inside the edge\n", patch.size(), solver.plasmaDecidedElements(), privateElements,
	             coreElements );
	BOOST_TEST( privateElements > 0, "the control: no private flux region within 0.15 m of x_X to keep out" );
	BOOST_TEST( coreElements > 0, "the control: no core within 0.15 m of x_X to keep in" );

	// The X-point element's nodal values pushed below the edge, then above
	// it: the held set does not move.
	auto pushed = [ & ]( int element, double to )
	{
		mfem::Vector moved( state );
		mfem::Array< int > dofs;
		space.GetElementDofs( element, dofs );
		for ( int i = 0; i < dofs.Size(); ++i )
			moved( offset + dofs[ i ] ) = boundary + to*span;
		solver.refreshPlasmaComponent( moved );
		int changed = 0;
		for ( int e = 0; e < mesh.GetNE(); ++e )
			changed += ( solver.elementInPlasma( e ) ? 1 : 0 ) != before[ static_cast< std::size_t >( e ) ];
		return changed;
	};
	for ( double const to : { -0.1, 0.1 } )
		BOOST_TEST( pushed( split.element, to ) == 0, "the X-point element's nodal values at Psi = " << to
		            << " moved the held set: its membership is the fill's nodal test, not its geometry" );

	// The control: an element of the core outside the patch, pushed below the
	// edge, is taken out.
	int coreElement = -1;
	for ( int e = 0; e < mesh.GetNE() && coreElement < 0; ++e )
	{
		mfem::Vector centre;
		mesh.GetElementCenter( e, centre );
		if ( !inPatch( e ) && before[ static_cast< std::size_t >( e ) ] && centre( 1 ) > xZ + 0.05
		     && std::hypot( centre( 0 ) - xR, centre( 1 ) - xZ ) < 0.15 )
			coreElement = e;
	}
	BOOST_TEST_REQUIRE( coreElement >= 0 );
	BOOST_TEST( pushed( coreElement, -0.1 ) > 0, "the control: an element of the core pushed below the edge "
	            "stayed held, so the push cannot see the fill" );
	solver.refreshPlasmaComponent( state );
}

namespace
{
	/// A as built at j >= 1 on the shipped mesh, cold (the X-point element
	/// alone, on its own psi_h): the start the patch's stages are continued
	/// from, since under the patch the cold j >= 1 solve from psi_bnd = 0
	/// ends at the relocation cap (M-455).
	std::unique_ptr< meqtest::Machine > rootAAsBuilt()
	{
		meq::CutPlasmaEdge asBuilt;
		asBuilt.enabled = true;
		asBuilt.xPointPatchRings = 0;
		asBuilt.xPointAnchor = false;
		auto m = divertedMachine( 0, 0.0 );
		m->solver->setXPointBoundary( meqtest::referenceXPointR + 0.05, meqtest::referenceXPointZ + 0.05 );
		m->solver->setXPointRelocationCap( 0.1 );
		m->solver->setCutPlasmaEdge( asBuilt );
		std::string failure;
		try
		{
			m->solver->solve();
		}
		catch ( std::exception const &failed )
		{
			failure = failed.what();
		}
		BOOST_TEST_REQUIRE( failure.empty(), "A as built at j >= 1: " << failure );
		return m;
	}

	/// solveDivertedFrom() under @a settings.
	std::string solveDivertedFrom( meqtest::Machine &m, meqtest::Machine &from, meq::CutPlasmaEdge const &settings )
	{
		m.solver->setCutPlasmaEdge( settings );
		return solveDivertedFrom( m, from );
	}

	/// The best tail order of each component of @a steps, as
	/// theDivertedMachineSolvesOnTheCutRuleWithTheXPointElementSplit reads
	/// it: the last three rows above a thousand epsilon of the first. NaN
	/// where fewer than three rows stand above it, and where the component
	/// never rises above sqrt( eps ) of the largest first row of any
	/// component: from a warm start at a root, psi_bnd's and XP-3's rows are
	/// linear and met, and read their evaluation's round-off throughout.
	std::vector< std::pair< char const *, double > > tailOrders(
		std::vector< meq::GradShafranovSolver::BorderStep > const &steps )
	{
		using Step = meq::GradShafranovSolver::BorderStep;
		BorderedRun run;
		run.steps = steps;
		std::vector< std::pair< char const *, double > > out;
		double const eps = std::numeric_limits< mfem::real_t >::epsilon();
		double const scale = steps.empty() ? 0.0
		                     : std::max( { std::abs( steps.front().fieldNorm ), std::abs( steps.front().axis ),
		                                   std::abs( steps.front().boundary ), std::abs( steps.front().current ),
		                                   std::abs( steps.front().xPoint ) } );
		struct Named
		{
			char const *name;
			double Step::*field;
		};
		for ( Named const n : { Named{ "field", &Step::fieldNorm }, Named{ "axis", &Step::axis },
		                        Named{ "boundary", &Step::boundary }, Named{ "current", &Step::current },
		                        Named{ "x-point", &Step::xPoint } } )
		{
			std::vector< double > const history = component( run, n.field );
			double const floor = 1.0e3*eps*history.front();
			std::vector< double > above;
			for ( double v : history )
				if ( v > floor )
					above.push_back( v );
			double best = std::numeric_limits< double >::quiet_NaN();
			bool const significant = !history.empty()
			                         && *std::max_element( history.begin(), history.end() ) > std::sqrt( eps )*scale;
			if ( above.size() >= 3 && significant )
			{
				best = 0.0;
				for ( std::size_t i = std::max< std::size_t >( 2, above.size() - 3 ); i < above.size(); ++i )
					best = std::max( best, std::log( above[ i ]/above[ i - 1 ] )
					                       /std::log( above[ i - 1 ]/above[ i - 2 ] ) );
			}
			out.emplace_back( n.name, best );
		}
		return out;
	}

	void printBorderHistory( std::vector< meq::GradShafranovSolver::BorderStep > const &steps )
	{
		using Step = meq::GradShafranovSolver::BorderStep;
		BorderedRun run;
		run.steps = steps;
		printHistory( "field", component( run, &Step::fieldNorm ) );
		printHistory( "axis", component( run, &Step::axis ) );
		printHistory( "boundary", component( run, &Step::boundary ) );
		printHistory( "current", component( run, &Step::current ) );
		printHistory( "x-point", component( run, &Step::xPoint ) );
		printHistory( "damping", component( run, &Step::damping ) );
		std::fflush( stdout );
	}
}

/// THE LOCATED HESSIAN'S COUPLING IS THE RESIDUAL'S DERIVATIVE ALONG THE
/// BORDERED STEP (CutPlasmaEdge::xPointLocatedHessian): on the diverted
/// machine at j = 0, pedestal 0.02, from A's root at 0.01, every step's
/// Newton model is checked against the field residual at small dampings t
/// (setDirectionCheck()), H and every border re-read at the moved state.
/// The miss || ( R( t ) - R_0 )/t + R_0 ||/|| R_0 || falls as t where the
/// bordered Jacobian is the derivative; a missing term holds it up. The
/// control: H's columns weighted 0 (xPointHessianColumnWeight), the
/// cut's motion with H missing from the Jacobian, must fail the check.
BOOST_AUTO_TEST_CASE( theLocatedHessiansCouplingIsTheResidualsDerivativeAlongTheStep )
{
	auto const asBuilt = rootAAsBuilt();
	printDivertedState( "A as built, j >= 1", *asBuilt, "" );
	auto start = divertedMachine( 0, 0.01 );
	std::string failure = solveDivertedFrom( *start, *asBuilt );
	printDivertedState( "on the patch, pedestal 0.010", *start, failure );
	BOOST_TEST_REQUIRE( failure.empty(), failure );
	std::vector< double > const dampings = { 1.0e-2, 1.0e-3, 1.0e-4 };
	struct Arm
	{
		char const *label;
		double weight;
	};
	// Per arm, per step: the miss at each damping.
	std::vector< std::vector< std::vector< double > > > misses;
	for ( Arm const arm : { Arm{ "H's columns", 1.0 }, Arm{ "H's columns off (the control)", 0.0 } } )
	{
		meq::CutPlasmaEdge settings;
		settings.enabled = true;
		settings.xPointHessianColumnWeight = arm.weight;
		auto m = divertedMachine( 0, 0.02 );
		m->solver->setDirectionCheck( dampings );
		failure = solveDivertedFrom( *m, *start, settings );
		std::printf( "\n  %s:\n", arm.label );
		printDivertedState( "pedestal 0.020", *m, failure );
		printBorderHistory( m->solver->borderSteps() );
		std::vector< std::vector< double > > armMisses;
		for ( auto const &step : m->solver->borderSteps() )
		{
			std::vector< double > row;
			std::printf( "      miss at t =" );
			for ( auto const &[ t, miss ] : step.directionMiss )
			{
				std::printf( " %.0e: %.3e", t, miss );
				row.push_back( miss );
			}
			std::printf( "\n" );
			armMisses.push_back( row );
		}
		std::fflush( stdout );
		misses.push_back( armMisses );
	}
	/*
	 * Read on each arm's first two steps, the residual still far above the
	 * miss's round-off ( eps ||R||/( t ||R_0|| ), which holds the later steps'
	 * readings up as t falls), from t = 1e-3 to 1e-4: with H's columns the
	 * miss falls as t, 0.100 at both steps; without them it stays put at
	 * the missing term, 0.958 and 0.938 (M-681).
	 */
	BOOST_TEST_REQUIRE( ( misses[ 0 ].size() >= 2 && misses[ 1 ].size() >= 2 ) );
	for ( std::size_t step = 0; step < 2; ++step )
	{
		BOOST_TEST_REQUIRE( ( misses[ 0 ][ step ].size() == dampings.size()
		                      && misses[ 1 ][ step ].size() == dampings.size() ) );
		double const exact = misses[ 0 ][ step ][ 2 ]/misses[ 0 ][ step ][ 1 ];
		double const off = misses[ 1 ][ step ][ 2 ]/misses[ 1 ][ step ][ 1 ];
		std::printf( "    step %zu, the miss from t = 1e-3 to 1e-4: with H's columns x %.3e, without x %.3e\n", step,
		             exact, off );
		BOOST_TEST( exact < 0.2, "step " << step << ": with H's columns the Newton model's miss falls by only "
		            << exact << " from t = 1e-3 to 1e-4; the bordered Jacobian is not the residual's derivative "
		            "along the step" );
		BOOST_TEST( off > 0.5, "step " << step << ": the control, H's columns off, falls by " << off
		            << ": the check cannot see H's coupling" );
	}
}

/// THE THREE j >= 1 ROOTS STAND UNDER THE LOCATED HESSIAN, EACH CONVERGING
/// WARM, QUADRATIC IN EVERY COMPONENT AND WITH NO CRAWL. A from the shipped
/// mesh's cold solve as built; B and C from one refinement's (B: seed +0.05,
/// psi_bnd from the guess; C: seed +0.02, psi_bnd from 0, M-449), and from
/// each carried to the shipped mesh. Each root is solved warm on its own
/// mesh under the default patch (the located Hessian), and under the
/// patch's own Hessian beside it, one change: at j >= 1 [F] = 0, so the
/// roots should not move by more than the patch's change of the volume
/// integrals near x_X. Asserted: converged, quadratic, no crawl, and each
/// root within 1e-6 of psi_ax of the one under the element's own Hessian.
BOOST_AUTO_TEST_CASE( theThreeRootsStandUnderTheLocatedHessian )
{
	meq::CutPlasmaEdge asBuilt;
	asBuilt.enabled = true;
	asBuilt.xPointPatchRings = 0;
	asBuilt.xPointAnchor = false;
	struct Cold
	{
		char const *label;
		int refinements;
		double offset;
		bool boundaryFromGuess;
	};
	std::vector< std::pair< std::string, std::unique_ptr< meqtest::Machine > > > roots;
	for ( Cold const &c : { Cold{ "A", 0, 0.05, false }, Cold{ "B", 1, 0.05, true }, Cold{ "C", 1, 0.02, false } } )
	{
		auto m = divertedMachine( c.refinements, 0.0 );
		m->solver->setCutPlasmaEdge( asBuilt );
		std::string const failure = solveDivertedCold( *m, c.offset, c.boundaryFromGuess );
		printDivertedState( std::string( c.label ) + " as built, cold", *m, failure );
		BOOST_TEST_REQUIRE( failure.empty(), c.label << "'s cold solve as built: " << failure );
		if ( c.refinements > 0 )
		{
			auto coarse = divertedMachine( 0, 0.0 );
			coarse->solver->setCutPlasmaEdge( asBuilt );
			std::string const down = solveDivertedFrom( *coarse, *m );
			printDivertedState( std::string( c.label ) + " as built, carried down", *coarse, down );
			BOOST_TEST_REQUIRE( down.empty(), c.label << " carried to the shipped mesh: " << down );
			roots.emplace_back( c.label, std::move( coarse ) );
		}
		roots.emplace_back( c.label, std::move( m ) );
	}
	for ( auto const &[ label, root ] : roots )
	{
		double psiAxis[ 2 ] = { 0.0, 0.0 };
		for ( bool const located : { false, true } )
		{
			meq::CutPlasmaEdge settings;
			settings.enabled = true;
			settings.xPointLocatedHessian = located;
			auto m = divertedMachine( root->sub->GetNE() == 2642 ? 0 : 1, 0.0 );
			std::string const failure = solveDivertedFrom( *m, *root, settings );
			std::string const name = label + ( located ? ", the located Hessian" : ", each element's own" );
			printDivertedState( name, *m, failure );
			printBorderHistory( m->solver->borderSteps() );
			BOOST_TEST_REQUIRE( failure.empty(), name << ", warm from its root as built: " << failure );
			BOOST_TEST( m->solver->longestCrawl() == 0, name << ": the warm solve crawled "
			            << m->solver->longestCrawl() << " steps" );
			psiAxis[ located ? 1 : 0 ] = m->solver->psiAxis();
			if ( !located )
				continue;
			for ( auto const &[ component, order ] : tailOrders( m->solver->borderSteps() ) )
			{
				if ( std::isnan( order ) )
				{
					std::printf( "      %s: at its round-off, or fewer than three rows above it: not asserted\n",
					             component );
					continue;
				}
				std::printf( "      %s: best tail order %.2f\n", component, order );
				BOOST_TEST( order > 1.8, name << ": " << component << " reads a best tail order of " << order
				            << ", not quadratic" );
			}
		}
		std::printf( "    %s on %d elements: psi_ax %.9e under the located Hessian, %.9e under each element's own, "
		             "apart %.2e\n", label.c_str(), root->sub->GetNE(), psiAxis[ 1 ], psiAxis[ 0 ],
		             psiAxis[ 1 ] - psiAxis[ 0 ] );
		std::fflush( stdout );
		BOOST_TEST( std::abs( psiAxis[ 1 ] - psiAxis[ 0 ] ) < 1.0e-6*std::abs( psiAxis[ 0 ] ),
		            label << ": the located Hessian moves the root by " << psiAxis[ 1 ] - psiAxis[ 0 ] );
	}
}

/// A AT PEDESTALS 0.02 AND 0.03 UNDER REFINEMENT, the patch's quadratic part
/// the located Hessian's and, beside it, each element's own: an instrument,
/// run by name, for MEASUREMENTS.md. A as built at j >= 1 on the shipped
/// mesh, continued in the pedestal on it in stages of 0.01, then each level
/// from the one below. MEQ_REFINEMENTS (default 2) sets the finest level;
/// MEQ_PEDESTALS ("0.02;0.03") which pedestals; MEQ_ARMS ("located;own").
BOOST_AUTO_TEST_CASE( theDivertedMachineUnderRefinementWithTheLocatedHessian, * boost::unit_test::disabled() )
{
	int const finest = std::getenv( "MEQ_REFINEMENTS" ) ? std::atoi( std::getenv( "MEQ_REFINEMENTS" ) ) : 2;
	std::vector< double > pedestals;
	{
		std::stringstream list( std::getenv( "MEQ_PEDESTALS" ) ? std::getenv( "MEQ_PEDESTALS" ) : "0.02;0.03" );
		std::string one;
		while ( std::getline( list, one, ';' ) )
			pedestals.push_back( std::atof( one.c_str() ) );
	}
	std::vector< bool > arms;
	{
		std::stringstream list( std::getenv( "MEQ_ARMS" ) ? std::getenv( "MEQ_ARMS" ) : "located;own" );
		std::string one;
		while ( std::getline( list, one, ';' ) )
			arms.push_back( one == "located" );
	}
	auto const asBuilt = rootAAsBuilt();
	printDivertedState( "A as built, j >= 1", *asBuilt, "" );
	for ( bool const located : arms )
	{
		meq::CutPlasmaEdge settings;
		settings.enabled = true;
		settings.xPointLocatedHessian = located;
		std::printf( "\n  A, the patch's quadratic part %s\n", located ? "the located Hessian's" : "each element's own" );
		std::vector< std::unique_ptr< meqtest::Machine > > stages;
		meqtest::Machine *from = asBuilt.get();
		double const top = *std::max_element( pedestals.begin(), pedestals.end() );
		for ( int i = 1; 0.01*i <= top + 1.0e-9; ++i )
		{
			auto m = divertedMachine( 0, 0.01*i );
			std::string const stage = solveDivertedFrom( *m, *from, settings );
			char label[ 32 ];
			std::snprintf( label, sizeof label, "pedestal %.3f", 0.01*i );
			printDivertedState( label, *m, stage );
			BOOST_TEST_REQUIRE( stage.empty(), label << ": " << stage );
			stages.push_back( std::move( m ) );
			from = stages.back().get();
		}
		for ( double const pedestal : pedestals )
		{
			meqtest::Machine *below = stages[ static_cast< std::size_t >( std::lround( pedestal/0.01 ) ) - 1 ].get();
			std::printf( "\n  A at pedestal %.3f under refinement\n", pedestal );
			std::vector< std::unique_ptr< meqtest::Machine > > levels;
			std::vector< std::array< double, 3 > > values = { { below->solver->psiAxis(), below->solver->psiBoundary(),
			                                                     below->solver->plasmaCurrentScale() } };
			printDivertedState( "", *below, "" );
			for ( int refinements = 1; refinements <= finest; ++refinements )
			{
				auto m = divertedMachine( refinements, pedestal );
				std::string const level = solveDivertedFrom( *m, *below, settings );
				printDivertedState( "", *m, level );
				printBorderHistory( m->solver->borderSteps() );
				std::printf( "      longest crawl %d\n", m->solver->longestCrawl() );
				if ( !level.empty() )
					break;
				values.push_back( { m->solver->psiAxis(), m->solver->psiBoundary(),
				                    m->solver->plasmaCurrentScale() } );
				levels.push_back( std::move( m ) );
				below = levels.back().get();
				// Only the level below is needed from here.
				if ( levels.size() > 1 )
					levels.erase( levels.begin() );
			}
			char const *quantities[] = { "psi_ax", "psi_bnd", "the scale" };
			for ( int q = 0; q < 3; ++q )
			{
				std::printf( "      %-9s differences", quantities[ q ] );
				for ( std::size_t i = 1; i < values.size(); ++i )
					std::printf( " %+.3e", values[ i ][ q ] - values[ i - 1 ][ q ] );
				std::printf( "; orders" );
				for ( std::size_t i = 2; i < values.size(); ++i )
					std::printf( " %.2f", std::log2( std::abs( ( values[ i - 1 ][ q ] - values[ i - 2 ][ q ] )
					                                            /( values[ i ][ q ] - values[ i - 1 ][ q ] ) ) ) );
				std::printf( "\n" );
			}
			std::fflush( stdout );
		}
	}
}
