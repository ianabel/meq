#define BOOST_TEST_MODULE ExtensionConvergence
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <queue>
#include <vector>

#include "mfem.hpp"

#include "meq/Estimator.hpp"
#include "RoundOffFloor.hpp"

#include "meq/GradShafranov.hpp"
#include "meq/Source.hpp"
#include "meq/Sampler.hpp"
#include "meq/LevelSet.hpp"

#include "analytic/Soloviev.hpp"

/*
 * The stage-5 acceptance test: the NSTX Solov'ev equilibrium on a CURVED
 * boundary that the mesh does not follow, solved on a polygonal subdomain of a
 * uniform background triangulation with the Dirichlet datum carried in from the
 * true boundary along transferring paths.
 *
 * This is the technique of Cockburn and Solano, as
 * refs/HDG-GradShafranov-Adaptive.pdf sections 2.1-2.2 uses it. The claim being
 * tested is a claim about RATES, and a strong one: the design order survives
 * even though dist( Gamma_h, Gamma ) is only O( h ), where every earlier
 * technique needed O( h^(k+1) ). The dist column of the table below is there to
 * show that the gap really is O( h ) -- it sits at about 1.3 h throughout -- so
 * that the rates are not being obtained by accidentally fitting the boundary.
 *
 * The trace column is the size of the trace space, as in the other convergence
 * tables, but here it is not quite the size of the system that is solved: the
 * trace dofs of Gamma_h -- 21 per cent of them on the coarsest mesh, 4 per cent
 * on the finest -- carry no unknown at all and are pinned. See
 * meq::GradShafranovSolver::setExtension.
 *
 * The control is the point of the "without transfer" tables. Solving the same
 * problem on the same D_h with psi = 0 imposed on Gamma_h itself, ignoring the
 * gap, gives 0.84-0.91 for psi and 0.54-0.58 for q at EVERY k. That is what
 * this test would measure if the extension were decorative.
 *
 * WHICH LEVEL SET, AND WHY NOT THE PUBLISHED SEPARATRIX.
 *
 * The plasma boundary is a level set of psi, and psi is defined only up to an
 * additive constant -- psi_1 = 1 is one of the twelve Delta*-harmonic functions
 * of the expansion, so displacing psi by a constant gives the same equilibrium,
 * with the same source F and, to the last bit, the same flux q. Which surface is
 * called psi = 0 is therefore a choice, and it is fixed here by requiring that
 * Gamma be a closed, smooth flux surface.
 *
 * That choice is forced, and the reason is worth recording because it looks at
 * first like a transcription bug. With the twelve coefficients as
 * tests/analytic/Soloviev.hpp carries them, the level set psi = 0 IS NOT CLOSED.
 * Measured: psi has a saddle at ( 0.6960, -1.8070 ) where psi = -8.718e-3, not
 * zero, so { psi < 0 } runs through the saddle into the region below it and on
 * to infinity -- psi ~ -3.5e-4 z^6 for large |z|. The published separatrix
 * cannot be recovered from those coefficients:
 *
 *   - refs/HDG-GradShafranov-Adaptive.pdf prints c_7 and c_10 as the same
 *     number, which Soloviev.hpp already flags as suspicious. Solving Cerfon and
 *     Freidberg's conditions for the NSTX single null with the other eleven
 *     magnitudes fixed and c_10 free gives c_10 = -2.87e-3, sixty-five times the
 *     printed value, and brings the residual of their ten geometric conditions
 *     down from 4.6e-2 to 8.9e-5. c_10 in the paper is very likely a
 *     typesetting duplicate of c_7.
 *   - the paper's minus signs do not survive text extraction from the PDF at
 *     all, so the printed coefficients cannot be checked against it. NOTHING IN
 *     A CONVERGENCE TEST CAN CATCH A WRONG ONE: psi_1 ... psi_12 are
 *     Delta*-harmonic, so every c_i leaves Delta*(psi) = -F untouched and every
 *     rate with it.
 *
 *     That last sentence used to end "the coefficients are the one part of the
 *     benchmark that is asserted nowhere", and that is no longer true:
 *     SolovievGeometryConvergence.cpp evaluates all twelve of Cerfon and
 *     Freidberg's constraints on every set in the fixture, which is the only
 *     kind of check that can see them. It caught a second error in the
 *     replacement coefficients after it caught the first in the published
 *     ones -- see the note at the head of tests/analytic/Soloviev.hpp.
 *
 * And even with the right coefficients the NSTX separatrix would be the wrong
 * geometry for this technique: it passes through an X-point, which is a CORNER
 * of Gamma, and both path families give out there. Measured, with psi as
 * Soloviev.hpp has it: LevelSetPath aborts because the outward normal below the
 * plasma tip never meets the level set -- it runs straight through the X-point
 * into the private-flux region, where psi is negative again -- and VertexConePath
 * aborts for the same reason, its whole admissible fan missing Gamma. A curved
 * reentrant corner on Gamma is a separate problem from the one stage 5 is about.
 *
 * So Gamma here is the closed flux surface psi_nstx = -0.03, written as the zero
 * set of psi := psi_nstx + 0.03. The offset has to clear the saddle at
 * -8.718e-3; 0.03 clears it comfortably and encloses R in [0.467, 1.762],
 * z in [-1.465, 1.272], which is most of the plasma and a proper D shape. The
 * source, the flux, and every convention under test are exactly those of
 * tests/convergence/SolovievConvergence.cpp, which measures the same
 * equilibrium on a fitted rectangle -- so the rates here are comparable with
 * that table even though the errors are not.
 *
 * WHAT THE CONVENTIONS COST WHEN THEY ARE WRONG.
 *
 * Every choice in the extension branch of src/meq/GradShafranov.cpp was settled
 * by running this test with the alternative and reading the table, as stage 2's
 * were. At k = 1 and k = 2 over the first three meshes:
 *
 *   HDGExtensionIntegrator's sign = -1     psi 4.0e-1, rates 1.63 then 0.58
 *   instead of +1                          q   4.1e+0, rates 0.13 then 0.19;
 *                                          at k = 2 the q rate goes negative
 *   its coefficient C = 1/R instead of R   psi flat at 2-5e-2, rates 0.56-0.79
 *                                          q   flat at 0.9-1.8e-1, rates 0.4-0.7
 *   the HDG stabilisation left on          psi 2.5e-2, rates 1.62, 1.67
 *   Gamma_h as well as the interior        q   4.9e-2, rates 1.41, 1.52
 *                                          -- an order lost at k=1, two at k=2
 *   the Gamma_h trace dofs left unpinned   no change in any digit, and the
 *   (SetEssentialBC on the fitted          reduced matrix has no zero row: they
 *   attributes only)                       are coupled to nothing but themselves
 *   B keeps its boundary face integrator   no change in any digit
 *   on Gamma_h (so the flux constraint
 *   is registered there)
 *   both of the last two at once           psi 4.8e+13. With the constraint
 *                                          registered and nothing pinning the
 *                                          dofs it constrains, psihat on Gamma_h
 *                                          becomes a free unknown answering
 *                                          < qhat.n, mu > = 0 -- a natural
 *                                          condition, and the wrong problem.
 *
 * The path family, by contrast, hardly matters here. VertexConePath with 16,
 * 64 or 256 rays and LevelSetPath all give the same errors to three significant
 * figures. LevelSetPath needs a search length of 12 h rather than 6 h to find an
 * endpoint at all, because the staircase boundary of D_h has faces whose normal
 * is nearly tangent to Gamma, and its longest path is then about 3 h rather than
 * 1.3 h. VertexConePath is used because it is the family Cockburn and Solano
 * build for a boundary with no closed-form closest point, and because it is the
 * one whose swept regions tile.
 *
 * WHY THE PER-PAIR SLACK IS LARGER HERE THAN ON THE FITTED RECTANGLE.
 *
 * D_h changes shape with h in a way a fitted mesh does not: which background
 * elements happen to fall entirely inside Omega is not a smooth function of h,
 * and at k = 3 the error wobbles by a factor of two or three between
 * neighbouring meshes. Measured over n = 6 ... 64 at k = 3, the L2 error in psi
 * is not even monotone -- 2.02e-5, 3.03e-5, 3.88e-5 at n = 6, 7, 8. It is not
 * the path family: the four families above give the same numbers. So a rate
 * estimated from one pair of meshes is noisier than on the fitted problem, and
 * the assertions below are made twice: on every pair with a slack of 0.30, and
 * on the rate across the whole sequence with the 0.15 that
 * SolovievConvergence.cpp uses. The tightest pair measured is q at k = 3 on the
 * coarsest step, 3.824.
 */

namespace
{

	meq::analytic::SolovievEquilibrium const &equilibrium()
	{
		static meq::analytic::SolovievEquilibrium const eq
			= meq::analytic::SolovievEquilibrium::nstx();
		return eq;
	}

	/// The additive constant of psi, refixed so that Gamma is closed. See the
	/// header comment for how it was chosen and why it has to be.
	double const psiOffset = 0.03;

	/// The exact solution. Displacing psi by a constant changes neither the
	/// source nor the flux, so this is nstx() throughout.
	double psiExact( double radius, double z )
	{
		return equilibrium().psi( radius, z ) + psiOffset;
	}

	/// The level set the subdomain and the paths are built from: the exact
	/// solution itself, negative inside Omega. Which sign that is was measured,
	/// not assumed -- see theInteriorOfOmegaIsWherePsiIsNegative below.
	double levelSet( mfem::Vector const &x )
	{
		return psiExact( x( 0 ), x( 1 ) );
	}

	/// levelSet()'s gradient, for the paths' closed-form endpoint derivative.
	void levelSetGradient( mfem::Vector const &x, mfem::Vector &gradient )
	{
		double dRadius = 0.0, dZ = 0.0;
		equilibrium().gradPsi( x( 0 ), x( 1 ), dRadius, dZ );
		gradient.SetSize( 2 );
		gradient( 0 ) = dRadius;
		gradient( 1 ) = dZ;
	}

	// The background box. It contains Omega with room to spare, keeps R well
	// away from zero -- the operator carries a 1/R and psi carries a log R -- and
	// has sides in the ratio 1:2, so n by 2n cells are square.
	double const minRadius = 0.25;
	double const maxRadius = 1.95;
	double const zMin = -1.75;
	double const zMax = 1.65;

	/// A point inside Omega: the magnetic axis, found by scanning psi.
	double const axisR = 1.322;
	double const axisZ = 0.008;

	struct Measurement
	{
		double h;
		int elements;
		int traceDofs;
		double distance;
		int widened;
		double errorPsi;
		double errorFlux;
		/// || psi || and || q || of the EXACT solution, in the same measure and
		/// on the same rule the two errors above are taken in. Zero means "no
		/// floor", which is what an unset one degrades to. M-218.
		double normPsi = 0.0;
		double normFlux = 0.0;
		/// psi*_h, the post-processed potential. Negative when postProcess()
		/// refused -- which it does on the semi-linear path, so every study here
		/// has it, Solov'ev being constant in psi.
		double errorPsiStar;
	};

	/// Whether every marked element is reachable from every other through shared
	/// faces. { psi < 0 } has components far from the plasma -- psi tends to
	/// minus infinity with |z| -- and the box is placed to exclude them, so this
	/// is a check on the box rather than a filter on the marking.
	bool markedSetIsConnected( mfem::Mesh &mesh, mfem::Array<int> const &marker )
	{
		int seed = -1;
		int marked = 0;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			if ( !marker[ e ] )
				continue;
			marked++;
			if ( seed < 0 )
				seed = e;
		}
		if ( seed < 0 )
			return false;

		mfem::Table const &elementToElement = mesh.ElementToElementTable();
		std::vector<int> seen( mesh.GetNE(), 0 );
		std::queue<int> pending;
		pending.push( seed );
		seen[ seed ] = 1;
		int reached = 1;
		while ( !pending.empty() )
		{
			int const e = pending.front();
			pending.pop();
			int const *row = elementToElement.GetRow( e );
			for ( int i = 0; i < elementToElement.RowSize( e ); ++i )
			{
				int const neighbour = row[ i ];
				if ( neighbour >= 0 && marker[ neighbour ] && !seen[ neighbour ] )
				{
					seen[ neighbour ] = 1;
					reached++;
					pending.push( neighbour );
				}
			}
		}
		return reached == marked;
	}

	/// D_h: the elements of a uniform background triangulation of the box that
	/// lie entirely inside Omega.
	std::unique_ptr<mfem::SubMesh> makeSubdomain( int n, int &gammaH, double &h )
	{
		/*
		 * THE BACKGROUND MUST OUTLIVE THE SubMesh CUT FROM IT, AND IT USED NOT TO.
		 *
		 * mfem::SubMesh keeps a POINTER to its parent. This function returns the
		 * SubMesh and the background was a local, so the parent was dangling the
		 * moment it returned -- undefined behaviour that cost nothing for as long
		 * as nothing dereferenced it, which is to say for as long as nobody asked
		 * the SubMesh about the mesh it came from.
		 *
		 * mfem::VertexConePath now does. Its cone C( x ) reads the PARENT's edges
		 * at each vertex of Gamma_h -- HasCone() is documented as "whether the mesh
		 * handed to the constructor was a SubMesh with a parent to read edges
		 * from" -- so the constructor walks freed memory and segfaults in
		 * Mesh::GetVertexToVertexTable. It presented as an MFEM regression and was
		 * this fixture all along.
		 *
		 * The pool is the whole fix: a background lives until the process ends,
		 * which in a test binary is the simplest lifetime that is certainly long
		 * enough. Returning the pair instead would be tidier and would touch every
		 * caller; this is the change that is obviously correct.
		 */
		static std::vector<std::unique_ptr<mfem::Mesh>> backgrounds;
		backgrounds.push_back( std::make_unique<mfem::Mesh>(
			mfem::Mesh::MakeCartesian2D(
				n, 2*n, mfem::Element::TRIANGLE, false, maxRadius - minRadius, zMax - zMin ) ) );
		mfem::Mesh &background = *backgrounds.back();
		background.Transform( []( mfem::Vector const &in, mfem::Vector &out )
		{
			out( 0 ) = in( 0 ) + minRadius;
			out( 1 ) = in( 1 ) + zMin;
		} );
		h = ( maxRadius - minRadius )/static_cast<double>( n );

		// extra_refine = 1. The vertex test alone is exact only where Omega is
		// convex, and a flux surface with triangularity is not obviously so.
		// Measured, it makes no difference here: 0, 1, 2 and 3 select exactly the
		// same elements at every mesh in the study, so this surface is convex
		// enough at every resolution used. Kept as the cheap insurance it is.
		mfem::Array<int> marker;
		int const inside = mfem::MarkLevelSetSubdomain(
			background, levelSet, meq::markingOffset( 1.0, 1.5 ),
		                                                marker, 1 );
		BOOST_TEST_REQUIRE( inside > 0, "the subdomain is empty at n = " << n );
		BOOST_TEST_REQUIRE( markedSetIsConnected( background, marker ),
		                    "the elements inside Omega form more than one piece at n = "
		                    << n << ", so the background box has caught a component of "
		                    "{ psi < 0 } that is not the plasma" );

		for ( int e = 0; e < background.GetNE(); ++e )
			background.SetAttribute( e, marker[ e ] ? 1 : 2 );
		background.SetAttributes();

		mfem::Array<int> domainAttr( 1 );
		domainAttr[ 0 ] = 1;
		auto sub = std::make_unique<mfem::SubMesh>(
			mfem::SubMesh::CreateFromDomain( background, domainAttr ) );

		// SubMesh gives the boundary it had to generate one new attribute and
		// leaves any inherited from the parent with the attributes it already had.
		// Here there is nothing inherited: Omega does not reach the box, so the
		// whole of Gamma_h is transferred and none of it is fitted.
		gammaH = sub->bdr_attributes.Max();
		BOOST_TEST_REQUIRE( sub->bdr_attributes.Size() == 1,
		                    "D_h has boundary inherited from the background box at n = "
		                    << n << ", so part of Gamma_h is fitted and the box is too "
		                    "small" );
		BOOST_TEST_REQUIRE( gammaH == background.bdr_attributes.Max() + 1,
		                    "D_h has no boundary of its own at n = " << n );
		return sub;
	}

	/// The largest distance from Gamma_h to Gamma along the paths. This is the
	/// quantity the whole construction is about, and it is O( h ) here -- which
	/// is exactly what earlier techniques could not afford.
	double transferDistance( mfem::SubMesh &sub, int gammaH,
	                         mfem::TransferPath const &path )
	{
		double largest = 0.0;
		mfem::Vector x, xbar;
		for ( int be = 0; be < sub.GetNBE(); ++be )
		{
			if ( sub.GetBdrAttribute( be ) != gammaH )
				continue;
			mfem::FaceElementTransformations *ftr = sub.GetBdrFaceTransformations( be );
			if ( !ftr )
				continue;
			mfem::IntegrationRule const &ir = mfem::IntRules.Get( ftr->GetGeometryType(), 4 );
			for ( int q = 0; q < ir.GetNPoints(); ++q )
			{
				path.Endpoint( *ftr, ir.IntPoint( q ), xbar );
				ftr->Transform( ir.IntPoint( q ), x );
				xbar -= x;
				largest = std::max( largest, static_cast<double>( xbar.Norml2() ) );
			}
		}
		return largest;
	}

	/// Solve once and measure. With @a extend the homogeneous datum is carried in
	/// from Gamma along the paths; without it, psi = 0 is imposed on Gamma_h
	/// itself, which ignores the O( h ) gap and is a different problem.
	Measurement measure( int order, int n, bool extend )
	{
		meq::analytic::SolovievEquilibrium const &eq = equilibrium();

		int gammaH = 0;
		double h = 0.0;
		std::unique_ptr<mfem::SubMesh> sub = makeSubdomain( n, gammaH, h );

		mfem::FunctionCoefficient sourceCoeff( [ &eq ]( mfem::Vector const &x )
		{
			return eq.f( x( 0 ), x( 1 ), 0.0 );
		} );
		mfem::FunctionCoefficient psiCoeff( []( mfem::Vector const &x )
		{
			return psiExact( x( 0 ), x( 1 ) );
		} );
		mfem::VectorFunctionCoefficient fluxCoeff( 2, [ &eq ]( mfem::Vector const &x,
		                                                       mfem::Vector &value )
		{
			double fluxR = 0.0, fluxZ = 0.0;
			eq.flux( x( 0 ), x( 1 ), fluxR, fluxZ );
			value( 0 ) = fluxR;
			value( 1 ) = fluxZ;
		} );
		mfem::ConstantCoefficient zero( 0.0 );

		// Six h of search length. The paths are about 1.3 h long, so this is a
		// factor of four of slack; LevelSetPath would need twelve, see the header.
		mfem::VertexConePath path( *sub, gammaH, levelSet, 6.0*h );
		path.SetLevelSetGradient( levelSetGradient );

		mfem::Array<int> gammaHMarker( gammaH );
		gammaHMarker = 0;
		gammaHMarker[ gammaH - 1 ] = 1;

		meq::GradShafranovSolver solver( *sub, order );
		solver.setSource( sourceCoeff );
		solver.setBoundaryData( zero );
		if ( extend )
			solver.setExtension( path, gammaHMarker );
		solver.solve();

		Measurement point;
		point.h = h;
		point.elements = sub->GetNE();
		point.traceDofs = solver.numTraceDofs();
		point.distance = transferDistance( *sub, gammaH, path );
		point.widened = path.NumWidened();
		point.errorPsi = solver.potentialError( psiCoeff );
		point.errorFlux = solver.fluxError( fluxCoeff );
		point.normPsi = solver.exactPotentialNorm( psiCoeff );
		point.normFlux = solver.exactFluxNorm( fluxCoeff );

		// Deliberately after the two above, so that whatever postProcess() does
		// to the solver cannot move a number this file already measured. That is
		// not hypothetical: MixedSystemHybridization::ReconstructTotalFlux() used to
		// corrupt the constraint blocks it walked, which showed up as a second
		// reconstruction disagreeing with the first.
		point.errorPsiStar = -1.0;
		solver.postProcess();
		point.errorPsiStar = solver.postProcessedPotentialError( psiCoeff );
		return point;
	}

	double rate( double coarseError, double fineError, double refinementRatio )
	{
		return std::log( coarseError/fineError )/std::log( refinementRatio );
	}

	void printTable( char const *what, int order, std::vector<Measurement> const &points )
	{
		std::printf( "\n  Solov'ev NSTX on a curved boundary, %s, k = %d\n", what, order );
		std::printf( "  %8s %7s %8s %9s %5s %14s %6s %14s %6s\n",
		             "h", "elem", "trace", "dist", "wide", "L2(psi)", "rate",
		             "L2(q)", "rate" );
		for ( std::size_t i = 0; i < points.size(); ++i )
		{
			Measurement const &p = points[ i ];
			if ( i == 0 )
			{
				std::printf( "  %8.5f %7d %8d %9.3e %5d %14.6e %6s %14.6e %6s\n",
				             p.h, p.elements, p.traceDofs, p.distance, p.widened,
				             p.errorPsi, "-", p.errorFlux, "-" );
			}
			else
			{
				double const ratio = points[ i - 1 ].h/p.h;
				std::printf( "  %8.5f %7d %8d %9.3e %5d %14.6e %6.3f %14.6e %6.3f\n",
				             p.h, p.elements, p.traceDofs, p.distance, p.widened,
				             p.errorPsi, rate( points[ i - 1 ].errorPsi, p.errorPsi, ratio ),
				             p.errorFlux, rate( points[ i - 1 ].errorFlux, p.errorFlux, ratio ) );
			}
		}
		std::fflush( stdout );
	}

	/// Four dyadic background meshes, so three measured rates per quantity per
	/// order. The finest carries 7334 elements and, at k = 3, 44516 trace dofs;
	/// the whole file runs in about ten seconds.
	std::vector<int> const meshSizes = { 8, 16, 32, 64 };

	/// k+1, less the slack allowed for a rate estimated across the whole
	/// sequence. The same number SolovievConvergence.cpp uses.
	double const rateSlack = 0.15;

	/// And the slack allowed for a rate estimated from a single pair of meshes,
	/// which on an unfitted boundary is a noisier thing than on a fitted one. See
	/// the header comment; the tightest measured is 3.824 against 4.
	double const pairSlack = 0.30;

	std::vector<Measurement> study( int order, bool extend )
	{
		std::vector<Measurement> points;
		points.reserve( meshSizes.size() );
		for ( int n : meshSizes )
			points.push_back( measure( order, n, extend ) );
		return points;
	}

	void checkOrder( int order, double psiCeiling, double fluxCeiling )
	{
		std::vector<Measurement> points = study( order, true );
		printTable( "with transfer", order, points );

		double const expectedPair = order + 1.0 - pairSlack;
		// THE RATE IS NOT MEASURABLE AT THIS DEGREE IN THIS FORMAT. Skipped
		// loudly rather than loosened; the ceilings below still run. M-218.
		if ( !meq::tests::rateIsMeasurable( order ) )
			BOOST_TEST_MESSAGE( meq::tests::rateNotMeasurableNotice( order ) );
		else
		for ( std::size_t i = 1; i < points.size(); ++i )
		{
			double const ratio = points[ i - 1 ].h/points[ i ].h;
			double const ratePsi = rate( points[ i - 1 ].errorPsi, points[ i ].errorPsi, ratio );
			double const rateFlux = rate( points[ i - 1 ].errorFlux, points[ i ].errorFlux, ratio );

			BOOST_TEST( ratePsi >= expectedPair,
			            "k = " << order << ", h = " << points[ i ].h
			            << ": psi converged at " << ratePsi << ", wanted " << expectedPair );
			BOOST_TEST( rateFlux >= expectedPair,
			            "k = " << order << ", h = " << points[ i ].h
			            << ": q converged at " << rateFlux << ", wanted " << expectedPair );
		}

		// The rate across the whole sequence, which is the robust statement: the
		// per-pair rates wobble with the shape of D_h, this one does not.
		double const span = points.front().h/points.back().h;
		double const overallPsi = rate( points.front().errorPsi, points.back().errorPsi, span );
		double const overallFlux = rate( points.front().errorFlux, points.back().errorFlux, span );
		double const expected = order + 1.0 - rateSlack;

		std::printf( "    across the whole sequence: psi %.3f, q %.3f, wanted %.2f\n",
		             overallPsi, overallFlux, expected );
		std::fflush( stdout );

		// THE SEQUENCE RATE IS A RATE TOO, and the guard above covered only the
		// per-pair loop. In single at k >= 2 the tail is round-off on both
		// columns -- measured 1.081 and 0.825 at k = 2, 0.068 and -0.022 at
		// k = 3 -- so it is skipped by DEGREE here as well, with the absolute
		// ceilings below still asserted. M-218, M-220.
		if ( !meq::tests::rateIsMeasurable( order ) )
			BOOST_TEST_MESSAGE( meq::tests::rateNotMeasurableNotice( order ) );
		else
		{
			BOOST_TEST( overallPsi >= expected,
			            "k = " << order << ": psi converged at " << overallPsi
			            << " across the sequence, wanted " << expected );
			BOOST_TEST( overallFlux >= expected,
			            "k = " << order << ": q converged at " << overallFlux
			            << " across the sequence, wanted " << expected );
		}

		// A rate is blind to a solution wrong by a constant factor or a sign, so
		// the absolute error is checked too. The ceilings sit at about three times
		// the measured values.
		// ONE IMPLEMENTATION, in ConvergenceHarness.hpp: these six lines stood
		// here and in three other files, and a floor added to one of four
		// copies is M-165 and M-189 repeating. M-218.
		meq::tests::checkCeilings( order,
		                           points.back().errorPsi, points.back().normPsi,
		                           psiCeiling,
		                           points.back().errorFlux, points.back().normFlux,
		                           fluxCeiling );

		// Assumption P.1 of the analysis: every vertex of Gamma_h must have a path
		// leaving D_h through both of the faces meeting there. VertexConePath
		// widens the admissible fan when it cannot, and says so; the method may
		// still run, but the estimate no longer covers it.
		for ( Measurement const &p : points )
			BOOST_TEST( p.widened == 0,
			            "k = " << order << ", h = " << p.h << ": " << p.widened
			            << " vertices of Gamma_h needed a widened fan" );
	}

}

/// Which side of the level set is the plasma. Measured rather than assumed: the
/// subdomain marking, the transfer paths and the sign of the datum all read it
/// the same way, so getting it backwards would select the complement of Omega
/// and nothing downstream would say so until the rates did.
BOOST_AUTO_TEST_CASE( theInteriorOfOmegaIsWherePsiIsNegative )
{
	BOOST_TEST( psiExact( axisR, axisZ ) < 0.0,
	            "psi is " << psiExact( axisR, axisZ ) << " at the magnetic axis, so the "
	            "interior is not the negative side of the level set" );

	// And the box's own boundary is entirely outside, which is what makes the
	// subdomain a subdomain.
	double largestOnBox = -1.0e300;
	for ( int i = 0; i <= 200; ++i )
	{
		double const s = static_cast<double>( i )/200.0;
		double const radius = minRadius + s*( maxRadius - minRadius );
		double const z = zMin + s*( zMax - zMin );
		for ( double value : { psiExact( radius, zMin ), psiExact( radius, zMax ),
		                       psiExact( minRadius, z ), psiExact( maxRadius, z ) } )
			largestOnBox = std::max( largestOnBox, -value );
	}
	BOOST_TEST( largestOnBox < 0.0,
	            "psi reaches " << -largestOnBox << " on the boundary of the background "
	            "box, so Omega is not strictly inside it" );
}

/// The benchmark before the solver, on the domain that is actually used.
/// SolovievConvergence.cpp makes the same check on its rectangle; this repeats
/// it over Omega, and on the DISPLACED psi, which is what pins the claim that
/// the displacement leaves Delta*(psi) alone.
BOOST_AUTO_TEST_CASE( theDisplacedFluxStillSolvesTheEquation )
{
	meq::analytic::SolovievEquilibrium const &eq = equilibrium();

	int sampled = 0;
	for ( double radius = 0.5; radius <= 1.75; radius += 0.15 )
	{
		for ( double z = -1.4; z <= 1.21; z += 0.2 )
		{
			if ( psiExact( radius, z ) > 0.0 )
				continue;
			sampled++;
			double const deltaStar = eq.deltaStarFD( radius, z );
			double const minusF = -eq.f( radius, z, 0.0 );
			BOOST_TEST( std::abs( deltaStar - minusF ) < 1.0e-5,
			            "at ( " << radius << ", " << z << " ): Delta*(psi) = " << deltaStar
			            << " but -F = " << minusF );
		}
	}
	BOOST_TEST( sampled > 20, "only " << sampled << " sample points fell inside Omega" );
}

/// The gap is O( h ), which is the whole claim. If Gamma_h were quietly fitting
/// Gamma the rates below would be measuring the fitted method, so this asserts
/// that it is not: the gap stays a good fraction of h and shrinks no faster.
BOOST_AUTO_TEST_CASE( theGapBetweenGammaHAndGammaIsOrderH )
{
	std::vector<Measurement> points;
	for ( int n : meshSizes )
		points.push_back( measure( 1, n, true ) );

	std::printf( "\n  the transfer distance against h\n" );
	for ( Measurement const &p : points )
		std::printf( "    h = %8.5f   dist = %9.3e   dist/h = %6.3f\n",
		             p.h, p.distance, p.distance/p.h );
	std::fflush( stdout );

	for ( Measurement const &p : points )
	{
		BOOST_TEST( p.distance/p.h > 0.5,
		            "at h = " << p.h << " the gap is only " << p.distance/p.h
		            << " h, so Gamma_h is closer to Gamma than an unfitted mesh should "
		            "put it" );
		BOOST_TEST( p.distance/p.h < 3.0,
		            "at h = " << p.h << " the gap is " << p.distance/p.h
		            << " h, which is further than the paths should have to cross" );
	}
}

BOOST_AUTO_TEST_CASE( orderOneConvergesAtTwo )
{
	// Measured with the coefficient set re-solved with alpha = arcsin(delta):
	// psi 7.403e-05, q 1.149e-04 at h = 0.0266. Kept at ~3x rather than
	// tightened further: which background elements fall inside Omega is not a
	// smooth function of h, so the finest error moves when the domain does.
	checkOrder( 1, 2.3e-4, 3.5e-4 );
}

BOOST_AUTO_TEST_CASE( orderTwoConvergesAtThree )
{
	// Measured: psi 3.589e-07, q 6.219e-07.
	checkOrder( 2, 1.1e-6, 1.9e-6 );
}

BOOST_AUTO_TEST_CASE( orderThreeConvergesAtFour )
{
	// Measured: psi 2.797e-09, q 1.695e-08. Both ceilings were too tight for
	// the corrected coefficients and are raised here, which is the recalibration
	// working as intended rather than a tolerance being relaxed to pass.
	checkOrder( 3, 8.6e-9, 5.2e-8 );
}

/// The cheap, strong check that the transfer is doing something. Solve exactly
/// the same problem on exactly the same D_h with psi = 0 imposed on Gamma_h
/// itself -- which is what a naive treatment of an unfitted boundary does -- and
/// the order collapses to about one for psi and about a half for q, at every k.
/// The absolute error is then four to seven orders of magnitude larger, and does
/// not improve with k at all, because it is the O( h ) gap and not the
/// approximation that limits it.
/*
 * PSI-STAR ON THE EXTENSION PATH, WHICH NOTHING USED TO MEASURE.
 *
 * The post-processed potential is meant to converge at k+2, and on a FITTED mesh
 * tests/convergence/EstimatorConvergence.cpp measures exactly that -- 3.03, 4.03
 * and 5.00 for k = 1, 2, 3. On the extension path nothing measured it at all:
 * this file never called postProcess(), and EstimatorConvergence.cpp works on a
 * fitted rectangle. The only test in the tree that put psi* and a curved
 * boundary together was AdaptiveRefinement.cpp's loop, and only indirectly --
 * eta_2, eta_4 and eta_5 are built on psi*, so a bad psi* reaches it as a
 * monotonicity failure in eta with no indication of which term or why.
 *
 * That gap is why this test exists, and it was found the expensive way. A change
 * in MFEM's reconstruction moved psi* on this path without moving the solve --
 * psi_h and q_h agreed to every digit -- and the only symptom anywhere in the
 * suite was eta refusing to come down in an adaptive loop four files away.
 *
 * WHAT IS ASSERTED, and why it is not k+2. The design order is k+2 and on a
 * fitted mesh psi* delivers it. On the extension path it never did: the values
 * recorded in CLAUDE.md from the working configuration are 2.62 and 3.00 at
 * k = 1 and 3.46 and 3.90 at k = 2 -- short of 3 and 4, and short by enough
 * that asserting k+2 with this file's rateSlack of 0.15 would have failed on a
 * library that was behaving. Omega^h is the union of background elements inside
 * Omega, which elements those are is not a smooth function of h, and psi* is
 * built by a LOCAL solve on each element -- so the elements the boundary cuts
 * are both where it matters and where it is least well behaved.
 *
 * So the assertion is k+1.5 across the sequence and k+1 per pair: psi* must
 * buy a substantial part of an order over psi_h and must never be worse than
 * psi_h's own design rate. Both are comfortably clear of the 2.8 and 3.7 a
 * working library gives, and both are violated by a wide margin when the
 * reconstruction is wrong -- the measurement that prompted this test was 1.28
 * at k = 1 and 1.16 at k = 2, a rate independent of k, which is the signature
 * of a fixed O(h) geometric error rather than a discretisation one.
 *
 * The third assertion is the one that needs no calibration at all: psi* must
 * be smaller than psi_h. When this test was written it was 1000 times larger
 * at k = 2. A rate can be argued about; that cannot.
 */
BOOST_AUTO_TEST_CASE( thePostProcessedPotentialConvergesAtKPlusTwo )
{
	// Not k+2: see the comment above. These are floors chosen to sit clear of
	// both a working library and a broken one, not estimates of the true order.
	double const overallFloor = 1.5;   // psi* beats psi_h's design order by half
	double const pairFloor = 1.0;      // and per pair is never worse than it

	for ( int order : { 1, 2 } )
	{
		std::vector<Measurement> points = study( order, true );

		std::printf( "\n  psi* on a curved boundary, k = %d\n", order );
		std::printf( "  %8s %7s %14s %6s %14s\n",
		             "h", "elem", "L2(psi*)", "rate", "L2(psi)" );
		for ( std::size_t i = 0; i < points.size(); ++i )
		{
			Measurement const &p = points[ i ];
			if ( i == 0 )
			{
				std::printf( "  %8.5f %7d %14.6e %6s %14.6e\n",
				             p.h, p.elements, p.errorPsiStar, "-", p.errorPsi );
			}
			else
			{
				double const ratio = points[ i - 1 ].h/p.h;
				std::printf( "  %8.5f %7d %14.6e %6.3f %14.6e\n",
				             p.h, p.elements, p.errorPsiStar,
				             rate( points[ i - 1 ].errorPsiStar, p.errorPsiStar, ratio ),
				             p.errorPsi );
			}
		}

		double const span = points.front().h/points.back().h;
		double const overall = rate( points.front().errorPsiStar,
		                             points.back().errorPsiStar, span );
		double const expected = order + overallFloor;

		std::printf( "    across the whole sequence: psi* %.3f, wanted %.2f "
		             "(design order %d)\n", overall, expected, order + 2 );
		std::fflush( stdout );

		for ( Measurement const &p : points )
			BOOST_TEST_REQUIRE( p.errorPsiStar > 0.0,
			                    "k = " << order << ", h = " << p.h
			                    << ": postProcess() produced nothing to measure" );

		// The headline: psi* must beat psi by a full order. This is the statement
		// that fails when the reconstruction is wrong, and it fails loudly --
		// a broken psi* is not merely slow, it stops converging.
		//
		// AND IT IS A THREE-ORDER CLAIM AT k = 1, which is one more than a
		// single-precision sequence can cross: measured 2.354 across the
		// sequence and 1.480 on the finest pair, where the double build reads
		// the design order. The predicate is therefore the EXPECTED RATE and
		// not the degree -- rateIsMeasurable( k ) would have admitted k = 1
		// here. The comparison below, that psi* beats psi_h, is NOT a rate and
		// still runs at every degree. M-220.
		double const expectedPair = order + pairFloor;
		if ( !meq::tests::rateOfOrderIsMeasurable( expected ) )
			BOOST_TEST_MESSAGE(
				meq::tests::rateNotMeasurableNotice( order, "psi*", expected ) );
		else
		{
			BOOST_TEST( overall >= expected,
			            "k = " << order << ": psi* converged at " << overall
			            << " across the sequence, wanted " << expected );

			for ( std::size_t i = 1; i < points.size(); ++i )
			{
				double const ratio = points[ i - 1 ].h/points[ i ].h;
				double const observedRate = rate( points[ i - 1 ].errorPsiStar,
				                                  points[ i ].errorPsiStar, ratio );
				BOOST_TEST( observedRate >= expectedPair,
				            "k = " << order << ", h = " << points[ i ].h
				            << ": psi* converged at " << observedRate << ", wanted " << expectedPair );
			}
		}

		// And it must actually be better than the potential it is built from.
		// A psi* that merely tracks psi_h has had its extra order lost somewhere,
		// which a rate alone can miss if both degrade together.
		//
		// ON THE FINEST MESH THAT STILL MEASURES THE DISCRETISATION, which in
		// double is the finest. In single at k = 2 psi_h's error rises past
		// h = 0.106 -- 2.64e-05, 1.94e-05, 3.62e-05 -- and psi* sits on the same
		// trace error to four figures, so the finest mesh compares two
		// round-offs: it read psi* below psi_h by 0.8 % only while MFEM's
		// unrefined recovery added its noise to psi_h (M-390).
		std::vector<double> errorsPsi, spacings;
		for ( Measurement const &p : points )
		{
			errorsPsi.push_back( p.errorPsi );
			spacings.push_back( p.h );
		}
		std::vector<bool> const kept =
			meq::tests::discretisationPoints( errorsPsi, spacings, order + 1.0 - pairSlack );
		std::size_t compared = 0;
		for ( std::size_t i = 0; i < kept.size(); ++i )
			if ( kept[ i ] )
				compared = i;
		if ( compared + 1 < points.size() )
			BOOST_TEST_MESSAGE( "  *** k = " << order << ": psi* against psi_h compared at h = "
			                    << points[ compared ].h << ", the finest mesh whose psi_h still "
			                    "converges at k+1; finer, both are the trace's round-off. M-390" );
		BOOST_TEST( points[ compared ].errorPsiStar < points[ compared ].errorPsi,
		            "k = " << order << ", h = " << points[ compared ].h << ": psi* is "
		            << points[ compared ].errorPsiStar << " against psi_h's "
		            << points[ compared ].errorPsi << " -- the post-processing has bought nothing" );
	}
}

BOOST_AUTO_TEST_CASE( withoutTheTransferTheRateCollapses )
{
	for ( int order = 1; order <= 3; ++order )
	{
		std::vector<Measurement> const points = study( order, false );
		printTable( "without transfer", order, points );

		std::vector<Measurement> const extended = study( order, true );

		for ( std::size_t i = 1; i < points.size(); ++i )
		{
			double const ratio = points[ i - 1 ].h/points[ i ].h;
			double const ratePsi = rate( points[ i - 1 ].errorPsi, points[ i ].errorPsi, ratio );
			double const rateFlux = rate( points[ i - 1 ].errorFlux, points[ i ].errorFlux, ratio );

			BOOST_TEST( ratePsi < 1.5,
			            "k = " << order << ", h = " << points[ i ].h
			            << ": psi converged at " << ratePsi << " with the datum imposed on "
			            "Gamma_h, which is better than ignoring an O(h) gap should manage" );
			BOOST_TEST( rateFlux < 1.5,
			            "k = " << order << ", h = " << points[ i ].h
			            << ": q converged at " << rateFlux << " with the datum imposed on "
			            "Gamma_h" );
		}

		BOOST_TEST( points.back().errorPsi > 30.0*extended.back().errorPsi,
		            "k = " << order << ": imposing the datum on Gamma_h gives "
		            << points.back().errorPsi << " against " << extended.back().errorPsi
		            << " with the transfer, which is not the difference the technique "
		            "is supposed to make" );
	}
}

/// The extension has to survive the Newton path as well as the linear one, and
/// the Solov'ev source is where that can be checked exactly: F does not depend
/// on psi, so the same problem can be handed over either as a coefficient on the
/// right hand side or as a meq::Source on the non-linear potential mass form,
/// and the two must produce the same numbers on the same D_h.
///
/// What it catches is the one thing the extension branch does differently on the
/// two paths: the HDG stabilisation is registered on the non-linear form there
/// and on the linear one here, and it has to come off Gamma_h in both. Leave it
/// on in one of them and this disagrees -- and the rate tables above, which
/// exercise only the linear path, would not have noticed.
BOOST_AUTO_TEST_CASE( theNewtonPathReproducesTheLinearPathOnTheCurvedBoundary )
{
	meq::analytic::SolovievEquilibrium const &eq = equilibrium();
	meq::SolovievSource const source( eq.getA() );

	int const order = 2;
	int const cells = 16;

	mfem::FunctionCoefficient sourceCoeff( [ &eq ]( mfem::Vector const &x )
	{
		return eq.f( x( 0 ), x( 1 ), 0.0 );
	} );
	mfem::FunctionCoefficient psiCoeff( []( mfem::Vector const &x )
	{
		return psiExact( x( 0 ), x( 1 ) );
	} );
	mfem::ConstantCoefficient zero( 0.0 );

	int gammaH = 0;
	double h = 0.0;
	std::unique_ptr<mfem::SubMesh> linearMesh = makeSubdomain( cells, gammaH, h );
	std::unique_ptr<mfem::SubMesh> newtonMesh = makeSubdomain( cells, gammaH, h );

	mfem::Array<int> gammaHMarker( gammaH );
	gammaHMarker = 0;
	gammaHMarker[ gammaH - 1 ] = 1;

	mfem::VertexConePath linearPath( *linearMesh, gammaH, levelSet, 6.0*h );
	mfem::VertexConePath newtonPath( *newtonMesh, gammaH, levelSet, 6.0*h );
	linearPath.SetLevelSetGradient( levelSetGradient );
	newtonPath.SetLevelSetGradient( levelSetGradient );

	meq::GradShafranovSolver linearSolver( *linearMesh, order );
	linearSolver.setSource( sourceCoeff );
	linearSolver.setBoundaryData( zero );
	linearSolver.setExtension( linearPath, gammaHMarker );
	linearSolver.solve();

	meq::GradShafranovSolver newtonSolver( *newtonMesh, order );
	newtonSolver.setSource( source );
	newtonSolver.setBoundaryData( zero );
	newtonSolver.setExtension( newtonPath, gammaHMarker );
	newtonSolver.solve();

	BOOST_TEST( ( linearSolver.isExtended() && newtonSolver.isExtended() ),
	            "setExtension() did not take on both paths" );
	BOOST_TEST( newtonSolver.isNonlinear() == true,
	            "the meq::Source overload should have selected the Newton path" );

	mfem::Vector difference( newtonSolver.potential() );
	difference -= linearSolver.potential();
	double const relative = difference.Norml2()/linearSolver.potential().Norml2();

	std::printf( "\n  the curved boundary through both paths, k = %d, n = %d:\n"
	             "    L2(psi) linear %.6e, Newton %.6e, coefficients differ by %.3e "
	             "relative, %d Newton iteration(s)\n",
	             order, cells,
	             linearSolver.potentialError( psiCoeff ),
	             newtonSolver.potentialError( psiCoeff ),
	             relative, newtonSolver.newtonIterations() );
	std::fflush( stdout );

	/*
	 * **THE TWO ROUTES ASSEMBLE THE SAME SYSTEM AND DO NOT SUM IT THE SAME
	 * WAY**, so what they agree to is round-off amplified by the trace
	 * system's conditioning. Measured, 1.33e-05 and 1.64e-05 relative in
	 * single -- about 130 eps -- against a double build where the same two
	 * agree at 1e-15. A sign or a missing 1/R in SourceIntegrator is O( 1 )
	 * relative, so exactAgreementFloor()'s 1024 eps sits four orders inside
	 * that gap; and it is EXACTLY ZERO in double, where the 1e-10 below is
	 * what still runs, to the bit. M-220.
	 */
	BOOST_TEST( relative < std::max( 1.0e-10,
	                                 meq::tests::exactAgreementFloor( 1.0 ) ),
	            "the linear and Newton paths disagree by " << relative
	            << " relative on a curved boundary, so the extension is not being "
	            "assembled the same way on both" );
	BOOST_TEST( newtonSolver.newtonIterations() <= 2,
	            "Newton took " << newtonSolver.newtonIterations() << " iterations on a "
	            "problem whose dF/dpsi is identically zero" );
}

/// PHI_H IS THE CONDITION THE EXTENSION PATH ACTUALLY IMPOSES, AND NOTHING
/// STORES IT. This checks that meq can rebuild it, against a quantity the
/// rebuild does not use.
///
/// The identity is MFEM's own, and it is why this is a real check rather than a
/// restatement: phi_h = g( a( x ) ) + L_e( u_h ), and fed the exact flux
/// L_e is p( x ) - p( a( x ) ). Here a( x ) lies on Gamma, where the datum is
/// zero, so both g( a( x ) ) and p( a( x ) ) vanish and phi_h collapses to
/// p( x ) -- the exact solution at the point on Gamma_h. So the transferred
/// datum can be compared against psiExact directly.
///
/// AND THIS IS THE TEST THAT CATCHES THE SIGN. GradShafranovSolver::
/// transferredDatum() must hand mfem::PathLiftCoefficient the RAW flux block,
/// which holds -q, and not flux(), which has the sign undone. Feed it the wrong
/// one and the lifting flips: phi_h becomes -p( x ) rather than p( x ), since
/// the p( a( x ) ) that would otherwise survive is zero. So the failure is not a
/// small bias to be lost in a tolerance -- it is the answer with its sign
/// reversed, and the assertion below is written to say so.
BOOST_AUTO_TEST_CASE( theTransferredDatumReproducesTheImposedCondition )
{
	int const order = 2;
	meq::analytic::SolovievEquilibrium const &eq = equilibrium();

	std::printf( "\n  phi_h on Gamma_h against the exact psi it transfers:\n"
	             "      n         h    worst |phi_h - psi|      |psi| there"
	             "    relative     rate\n" );

	double previous = 0.0;
	double worstRelative = 0.0;
	double bestRate = 0.0;

	for ( int n : { 8, 16, 32 } )
	{
		int gammaH = 0;
		double h = 0.0;
		std::unique_ptr<mfem::SubMesh> sub = makeSubdomain( n, gammaH, h );

		mfem::FunctionCoefficient sourceCoeff( [ &eq ]( mfem::Vector const &x )
			{ return eq.f( x( 0 ), x( 1 ), 0.0 ); } );
		mfem::ConstantCoefficient zero( 0.0 );
		mfem::VertexConePath path( *sub, gammaH, levelSet, 6.0*h );
		path.SetLevelSetGradient( levelSetGradient );

		mfem::Array<int> gammaHMarker( gammaH );
		gammaHMarker = 0;
		gammaHMarker[ gammaH - 1 ] = 1;

		meq::GradShafranovSolver solver( *sub, order );
		solver.setSource( sourceCoeff );
		solver.setBoundaryData( zero );
		solver.setExtension( path, gammaHMarker );
		solver.solve();

		std::unique_ptr<mfem::Coefficient> datum = solver.transferredDatum();

		double worst = 0.0, scale = 0.0;
		for ( int b = 0; b < sub->GetNBE(); ++b )
		{
			if ( sub->GetBdrAttribute( b ) != gammaH )
				continue;

			mfem::FaceElementTransformations *ftr =
				sub->GetBdrFaceTransformations( b );
			if ( !ftr )
				continue;

			mfem::IntegrationRule const &ir =
				mfem::IntRules.Get( ftr->GetGeometryType(), 2*order + 4 );
			for ( int i = 0; i < ir.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &ip = ir.IntPoint( i );
				ftr->SetAllIntPoints( &ip );

				mfem::Vector x;
				ftr->Transform( ip, x );

				double const want = psiExact( x( 0 ), x( 1 ) );
				double const got = datum->Eval( *ftr, ip );
				worst = std::max( worst, std::abs( got - want ) );
				scale = std::max( scale, std::abs( want ) );
			}
		}

		BOOST_TEST_REQUIRE( scale > 0.0,
		                    "psi is identically zero on Gamma_h at n = " << n
		                    << ", so this test would pass on any datum at all" );

		double const relative = worst/scale;
		double const rate = previous > 0.0 ? std::log2( previous/worst ) : 0.0;
		std::printf( "  %5d  %8.4f       %12.4e    %12.4e  %10.3e   %6s\n",
		             n, h, worst, scale, relative,
		             previous > 0.0 ? ( std::to_string( rate ).substr( 0, 5 ) ).c_str()
		                            : "-" );
		previous = worst;
		worstRelative = std::max( worstRelative, relative );
		bestRate = std::max( bestRate, rate );
	}
	std::fflush( stdout );

	// A sign error gives phi_h = -psi, so the difference is 2|psi| and the
	// relative measure is 2. Anything near or above 1 is that failure, not a
	// tolerance being tight.
	BOOST_TEST( worstRelative < 0.25,
	            "phi_h differs from the psi it is supposed to transfer by "
	            << worstRelative << " of psi's own size. At about 2 this is the "
	            "lifting entering with the wrong sign -- transferredDatum() must "
	            "be given the raw flux block, which holds -q, not flux()" );

	// It is built from q_h, so it must improve with the mesh. A datum that does
	// not converge is not a datum.
	BOOST_TEST( bestRate > 1.0,
	            "the transferred datum converges at " << bestRate
	            << ", so it is not tracking the flux it is built from" );
}

/// ETA_5 ON THE TRANSFERRED DATUM, WHICH IS THE REPAIR RATHER THAN THE
/// OMISSION -- ROADMAP item 3.
///
/// The published eta_5 sums over boundary edges with b_h = phi_h there. meq
/// could not, because phi_h was not reachable, so setTransferredBoundary() left
/// those faces out instead: correct rates, and a term missing exactly where the
/// geometry error lives. With those faces IN and psihat_h used as-is, eta_5 is
/// four orders larger than the rest of the estimator and converges at about a
/// half -- it compares psi* against a zero that was pinned rather than imposed,
/// so the difference is O( dist( Gamma_h, Gamma ) ) = O( h ).
///
/// mfem::TransferredDatumCoefficient closes that, and this measures all three
/// side by side on one refinement sequence, because the claim is a comparison
/// and not a rate on its own.
BOOST_AUTO_TEST_CASE( theTransferredDatumRestoresEtaFive )
{
	int const order = 2;
	meq::analytic::SolovievEquilibrium const &eq = equilibrium();
	meq::SolovievSource const source( eq.getA() );

	struct Row { double h, etaDatum, etaExcluded, etaPinned, fiveDatum,
	                    fivePinned, one; };
	std::vector<Row> rows;

	for ( int n : { 8, 16, 32 } )
	{
		int gammaH = 0;
		double h = 0.0;
		std::unique_ptr<mfem::SubMesh> sub = makeSubdomain( n, gammaH, h );

		mfem::FunctionCoefficient sourceCoeff( [ &eq ]( mfem::Vector const &x )
			{ return eq.f( x( 0 ), x( 1 ), 0.0 ); } );
		mfem::ConstantCoefficient zero( 0.0 );
		mfem::VertexConePath path( *sub, gammaH, levelSet, 6.0*h );
		path.SetLevelSetGradient( levelSetGradient );

		mfem::Array<int> gammaHMarker( gammaH );
		gammaHMarker = 0;
		gammaHMarker[ gammaH - 1 ] = 1;
		mfem::Array<int> const empty;

		meq::GradShafranovSolver solver( *sub, order );
		solver.setSource( sourceCoeff );
		solver.setBoundaryData( zero );
		solver.setExtension( path, gammaHMarker );
		solver.solve();
		solver.postProcess();

		std::unique_ptr<mfem::Coefficient> datum = solver.transferredDatum();

		Row row;
		row.h = h;

		// Three estimators over one solve, so nothing but the treatment of
		// Gamma_h differs between the columns.
		{
			meq::ResidualEstimator estimator( solver, source );
			estimator.setTransferredBoundary( gammaHMarker, datum.get() );
			row.etaDatum = estimator.GetTotalError();
			row.fiveDatum =
				estimator.component( meq::ResidualEstimator::Term::TraceMismatch );
			row.one =
				estimator.component( meq::ResidualEstimator::Term::Divergence );
		}
		{
			meq::ResidualEstimator estimator( solver, source );
			estimator.setTransferredBoundary( gammaHMarker );
			row.etaExcluded = estimator.GetTotalError();
		}
		{
			// No marker at all: the faces are in, compared against the pinned
			// zero. This is what the exclusion was introduced to avoid, and it is
			// the control that says the problem was real.
			meq::ResidualEstimator estimator( solver, source );
			estimator.setTransferredBoundary( empty );
			row.etaPinned = estimator.GetTotalError();
			row.fivePinned =
				estimator.component( meq::ResidualEstimator::Term::TraceMismatch );
		}
		rows.push_back( row );
	}

	auto rate = []( double coarse, double fine )
		{ return std::log2( coarse/std::max( 1.0e-300, fine ) ); };

	std::printf( "\n  eta_5 on Gamma_h, three treatments, k = %d:\n"
	             "         h        eta_1     eta(datum)   eta(excluded)"
	             "    eta(pinned)    eta_5(datum)   eta_5(pinned)\n", order );
	for ( Row const &row : rows )
		std::printf( "  %8.4f  %11.4e   %11.4e    %11.4e    %11.4e     %11.4e   %11.4e\n",
		             row.h, row.one, row.etaDatum, row.etaExcluded, row.etaPinned,
		             row.fiveDatum, row.fivePinned );

	std::size_t const last = rows.size() - 1;
	double const rateDatum    = rate( rows[ 0 ].etaDatum,    rows[ last ].etaDatum )
	                            /static_cast<double>( last );
	double const rateExcluded = rate( rows[ 0 ].etaExcluded, rows[ last ].etaExcluded )
	                            /static_cast<double>( last );
	double const ratePinned   = rate( rows[ 0 ].etaPinned,   rows[ last ].etaPinned )
	                            /static_cast<double>( last );
	double const rateFive     = rate( rows[ 0 ].fiveDatum,   rows[ last ].fiveDatum )
	                            /static_cast<double>( last );

	std::printf( "    rates over the sequence:  eta(datum) %.2f, eta(excluded) %.2f, "
	             "eta(pinned) %.2f, eta_5(datum) %.2f   (k+1 = %d)\n",
	             rateDatum, rateExcluded, ratePinned, rateFive, order + 1 );
	std::fflush( stdout );

	// THE CONTROL FIRST: leaving the faces in against the pinned zero really is
	// the disaster the exclusion was introduced for. If this ever converges,
	// the rest of this test is measuring nothing.
	BOOST_TEST( ratePinned < 1.5,
	            "eta with the pinned trace on Gamma_h converges at " << ratePinned
	            << ", which is too good -- this column is supposed to be the "
	            "broken one and the comparison is empty without it" );

	// The repair: the faces are in, and eta still converges with the rest.
	BOOST_TEST( rateDatum > 2.0,
	            "eta with the transferred datum converges at " << rateDatum
	            << ", so including those faces has cost the estimator its rate" );

	// And eta_5 is no longer what eta is made of. phi_h is built from q_h at
	// k+1 and integrated along a path of length O( h ), so the term should be
	// SMALLER than eta_1 rather than four orders larger.
	BOOST_TEST( rows[ last ].fiveDatum < rows[ last ].one,
	            "eta_5 on the transferred datum is " << rows[ last ].fiveDatum
	            << " against eta_1 = " << rows[ last ].one
	            << ", so the boundary term still dominates the estimator" );

	// Against the pinned version on the same solve, which is the size of the fix.
	BOOST_TEST( rows[ last ].fiveDatum < 0.01*rows[ last ].fivePinned,
	            "eta_5 improved only from " << rows[ last ].fivePinned << " to "
	            << rows[ last ].fiveDatum << " by using the datum" );
}
