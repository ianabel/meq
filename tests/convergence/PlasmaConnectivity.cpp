/*
 * THE PLASMA IS A CONNECTED SET AND `{ Psi > 0 }` IS NOT -- stage XP-1.
 * CLAUDE_FB.md, XP-1: the plasma support is a connected component, is the record.
 *
 * meq::NormalisedSource::insidePlasma() is a POINTWISE test on the value,
 * ( psi - psi_bnd )*span > 0, with no connectivity in it whatever. On a
 * DIVERTED plasma that costs a current channel -- across an X-point the level
 * psi = psi_X cuts a neighbourhood into four sectors and two opposite ones
 * carry Psi > 0, so the source switches on in the private flux region as well
 * as in the plasma -- and it looks latent, on the grounds that no shipped
 * example sets ConfineToPlasma and MEQ has no diverted case.
 *
 * IT IS NOT LATENT, AND THE HALF-DISC CASE BELOW IS WHY. A LIMITER
 * configuration that ships and converges -- FreeBoundaryCoupling's own
 * half-disc, two borders, an exterior coupling, NO X-POINT ANYWHERE -- already
 * has a `{ psi > psi_bnd }` with more than one component. A level of a field
 * that is not monotone in radius cuts the domain into as many lobes as it
 * likes, and a saddle is only the most dramatic way to get one.
 *
 * WHAT THIS FILE MEASURES, IN THE ORDER THE ANSWERS DEPEND ON EACH OTHER:
 *
 *   1. theIntegratorHonoursTheElementItIsGiven -- the plumbing, directly.
 *      meq::SourceIntegrator reads ElementTransformation::ElementNo and
 *      nothing else identifies an element, so if that number were wrong the
 *      mask would apply to arbitrary elements and every measurement below
 *      would be noise. Checked against a mask holding ONE element.
 *
 *   2. theFillSeparatesThePrivateFluxRegionFromThePlasma -- XP-1's
 *      sharp question, on Soloviev::iterExample2(), whose X-point is known in
 *      closed form. Does a FACE-neighbour fill need the explicit X-point
 *      blocking freegs4e's grid-based core_mask requires? IT DOES: the answer
 *      is no on the face-neighbour reasoning and yes in fact, because two lobes
 *      meeting at a point are joined by the BAND of elements straddling the
 *      separatrix, which near a saddle is several elements wide. The two-rule
 *      fill is what fixes it and it locates nothing. Measured as an element
 *      count AND as the integral of |F|, because a count alone does not say
 *      the difference matters.
 *
 *   3. theLimiterCaseAlreadyHasMoreThanOneLobe -- the fixture above, solved,
 *      with the components counted at the converged answer.
 *
 *   4. theConnectivityChangeIsNotAJumpAtTheSizeThatMatters -- what it costs
 *      Newton. FB-4's discriminator was that the largest step between
 *      neighbouring samples DOES NOT SHRINK as the sampling is refined, and it
 *      is applied here to a connectivity change instead of a quadrature rule.
 *      IT SHRINKS: the control falls by 3.99 and 4.00 as the sampling is
 *      quartered and the connected column by 3.94 and 3.96, with the worst step
 *      at 0.0017% of int |F|. What changes hands as the level slides is a
 *      STRADDLING element, where Psi is near zero and the profile with it -- so
 *      the O( 1 ) jump the structure predicts is not exercised at a size this
 *      experiment can see, and the fill may live inside the Newton loop. The
 *      ring-depth rule this replaced DID jump, 1.68 then 1.20, which is what
 *      says the property belongs to the rule rather than to the problem.
 *
 *   5. theFillDoesNotMoveASingleLobeAnswer -- the control. An UNCONFINED solve
 *      must not see the fill at all, bit for bit; a CONFINED solve whose
 *      support is connected must reach the same answer to the tolerance it was
 *      given, in no more steps. Without this every case above is compatible
 *      with a fill that quietly perturbs the answer.
 *
 *   6. theFillReachesTheAxisOnlyWhereTheAxisGuardRefuses -- CAN THE FILL REACH
 *      R = 0? refreshPlasmaComponent() refuses to SEED an axis-touching element
 *      and does not refuse to REACH one, so an iterate lifting psi_h above
 *      psi_bnd there would put the 1/R pole on the axis back with
 *      `ConfineToPlasma` on. IT DOES REACH IT, on the first Newton steps of the
 *      shipped physical machine, where psi_bnd is transiently negative and
 *      `{ Psi > 0 }` genuinely contains the axis -- and it clears by step 2 to 4.
 *      At a CONVERGED answer it reaches the axis only where
 *      checkAxisSource() refuses, which is what makes that guard sufficient and
 *      is what this case asserts. The margin between the two readings is the
 *      discrete axis layer, and it falls at k+1 while psi_bnd does not move.
 *
 * AND ONE THING WAS FOUND THAT IS NOT ABOUT CONNECTIVITY AT ALL, in case 3:
 * psi_ax on that shipped converged answer is attained in an element TOUCHING
 * R = 0, and reads 2.5x the largest psi_h anywhere off the symmetry axis. That
 * is where the fill's seed rule comes from, and it is worth knowing about the
 * fixture independently of XP-1.
 */

#define BOOST_TEST_MODULE PlasmaConnectivity
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <vector>

#include "mfem.hpp"

#include "ReproducibleTrace.hpp"
#include "RoundOffFloor.hpp"

#include "meq/Coils.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/PlasmaComponent.hpp"
#include "meq/Profiles.hpp"
#include "meq/Source.hpp"
#include "meq/SourceView.hpp"
#include "meq/Sampler.hpp"
#include "meq/LevelSet.hpp"

#include "analytic/Soloviev.hpp"

using meq::GradShafranovSolver;
using meq::PlasmaComponent;
using meq::analytic::SolovievEquilibrium;

namespace
{
	/*
	 * MEQ_TEST_DEVICE, WHEN SET, CONFIGURES AN mfem::Device BEFORE ANY CASE
	 * RUNS. Unset, there is none, which is how the ctest PlasmaConnectivity
	 * runs every case. Set, it is how theBorderedNewtonHasNoShelfOnTheConfined-
	 * Eigenproblem is run on the device integrand's batched route, where the
	 * fold reaches the local block through
	 * MixedSystemHybridization::AddNextGradientCorrection(). A function-local static,
	 * as in DeviceRowsTests.cpp, because a namespace-scope mfem::Device may be
	 * constructed before MFEM's own singleton.
	 */
	char const *requestedDevice()
	{
		char const *const requested = std::getenv( "MEQ_TEST_DEVICE" );
		return requested != nullptr && *requested != '\0' ? requested : nullptr;
	}

	struct DeviceFromEnvironment
	{
		DeviceFromEnvironment()
		{
			if ( char const *const requested = requestedDevice() )
				static mfem::Device device( requested );
		}
	};

	/// p'( Psi ) = amplitude * Psi^power, exact at all three derivative levels.
	///
	/// Copied from FreeBoundaryCoupling.cpp rather than shared, so that a change
	/// to either file's fixture cannot silently move the other's numbers. The
	/// power is a PRECONDITION and not a knob: FB-4 measured that p'( 0 ) != 0
	/// makes the residual discontinuous and Newton converges from nowhere.
	class PowerProfile : public meq::Profile
	{
		public:
			PowerProfile( double amplitudeIn, int powerIn )
				: amplitude( amplitudeIn ), power( powerIn ) {}

			double operator()( double psi ) const override
			{
				return amplitude*std::pow( psi, power );
			}
			double prime( double psi ) const override
			{
				return power < 1 ? 0.0
				       : amplitude*power*std::pow( psi, power - 1 );
			}
			double doublePrime( double psi ) const override
			{
				return power < 2 ? 0.0
				       : amplitude*power*( power - 1 )*std::pow( psi, power - 2 );
			}

		private:
			double amplitude;
			int power;
	};

	/// The coil term alone, as a meq::Source, so that what survives on a masked
	/// element can be compared against a closed form rather than against the
	/// same expression computed the same way one line up.
	class CoilOnly : public meq::Source
	{
		public:
			explicit CoilOnly( std::shared_ptr<meq::CoilSet const> coilsIn )
				: coils( std::move( coilsIn ) ) {}

			double f( double radius, double z, double ) const override
			{
				return coils->f( radius, z );
			}
			double dFdPsi( double, double, double ) const override
			{
				return 0.0;
			}

		private:
			std::shared_ptr<meq::CoilSet const> coils;
	};

	/// The half-disc of FreeBoundaryCoupling.cpp, transcribed rather than shared.
	///
	/// Gamma is the semicircle rho = 1.5 about the AXIS, cut out of a background
	/// box that reaches R = 0 exactly, with Gamma_h the generated arc and the
	/// flat side inherited fitted boundary -- the axis is not an approximation of
	/// anything and needs no transfer.
	///
	/// **THE BACKGROUND IS STATIC ON PURPOSE.** mfem::SubMesh keeps a pointer to
	/// its parent and mfem::VertexConePath reads the parent's edges, so a
	/// background built as a local and left behind is a dangling pointer that
	/// crashes inside MFEM with no MEQ frame in the trace -- CLAUDE.md records
	/// three fixtures that got exactly this wrong.
	double const halfDiscGamma = 1.5;
	double const halfDiscBox = 1.7;

	double halfDiscLevelSet( mfem::Vector const &x )
	{
		return std::hypot( x( 0 ), x( 1 ) ) - halfDiscGamma;
	}

	struct HalfDisc
	{
		mfem::SubMesh *sub = nullptr;
		mfem::VertexConePath *path = nullptr;
		mfem::Array<int> gammaHMarker;
		double h = 0.0;
	};

	HalfDisc makeHalfDisc( int n )
	{
		static std::vector<std::unique_ptr<mfem::Mesh>> backgrounds;
		static std::vector<std::unique_ptr<mfem::SubMesh>> subs;
		static std::vector<std::unique_ptr<mfem::VertexConePath>> paths;

		auto background = std::make_unique<mfem::Mesh>(
			mfem::Mesh::MakeCartesian2D( n, 2*n, mfem::Element::TRIANGLE, false,
			                             halfDiscBox, 2.0*halfDiscBox ) );
		background->Transform( [ ]( mfem::Vector const &in, mfem::Vector &out )
		{
			out( 0 ) = in( 0 );
			out( 1 ) = in( 1 ) - halfDiscBox;
		} );

		HalfDisc out;
		out.h = halfDiscBox/static_cast<double>( n );

		mfem::Array<int> marker;
		BOOST_TEST_REQUIRE( mfem::MarkLevelSetSubdomain(
			*background, halfDiscLevelSet, meq::markingOffset( 1.0, 1.5 ), marker, 1 ) > 0,
			"the half-disc is empty at n = " << n );
		for ( int e = 0; e < background->GetNE(); ++e )
			background->SetAttribute( e, marker[ e ] ? 1 : 2 );
		background->SetAttributes();

		mfem::Array<int> domainAttr( 1 );
		domainAttr[ 0 ] = 1;
		auto sub = std::make_unique<mfem::SubMesh>(
			mfem::SubMesh::CreateFromDomain( *background, domainAttr ) );

		int const gammaH = sub->bdr_attributes.Max();
		BOOST_TEST_REQUIRE( sub->bdr_attributes.Size() >= 2,
			"D_h has only one boundary attribute at n = " << n
			<< ", so the axis was not inherited and Gamma_h has swallowed it" );

		out.gammaHMarker.SetSize( gammaH );
		out.gammaHMarker = 0;
		out.gammaHMarker[ gammaH - 1 ] = 1;

		auto path = std::make_unique<mfem::VertexConePath>(
			*sub, gammaH, halfDiscLevelSet, 6.0*out.h );
		path->SetLevelSetGradient( meq::circleLevelSet( 0.0, 0.0, halfDiscGamma ).gradient );

		out.sub = sub.get();
		out.path = path.get();

		backgrounds.push_back( std::move( background ) );
		subs.push_back( std::move( sub ) );
		paths.push_back( std::move( path ) );
		return out;
	}

	/*
	 * THE PHYSICAL TWO-BORDER MACHINE (CLAUDE_FB.md, The two-border fixture was
	 * the defect), transcribed rather than shared for the reason PowerProfile is: a change
	 * to either file's fixture must not silently move the other's numbers.
	 *
	 * Three ingredients and all three are necessary -- ConfineToPlasma, a
	 * prescribed current, and a vertical field -- and the field is DERIVED
	 * rather than tuned: Shafranov's
	 *
	 *     B_v = mu0 I_p/( 4 pi R )[ ln( 8R/a ) + beta_p + l_i/2 - 3/2 ]
	 *
	 * with a = R_limiter - R_0, and the current that delivers it measured from
	 * the conductors themselves through ExteriorCoilSet::gradPsi, because
	 * ( R_0, 0 ) is not on the symmetry axis and the textbook on-axis loop
	 * formula does not apply there.
	 */
	double const machineRadius = 0.75;
	double const machineCurrent = 0.12;

	meq::ExteriorCoilSet machineCoils( double limiterR, double mu0 )
	{
		double const minorRadius = limiterR - machineRadius;
		double const bracket =
			std::log( 8.0*machineRadius/minorRadius ) + 1.0 - 1.5;
		double const field =
			-machineCurrent*bracket/( 4.0*M_PI*machineRadius );

		meq::ExteriorCoilSet probe( mu0 );
		probe.add( meq::Coil( 1.80, +0.90, 0.10, 0.10, 1.0 ) );
		probe.add( meq::Coil( 1.80, -0.90, 0.10, 0.10, 1.0 ) );
		double probeR = 0.0;
		double probeZ = 0.0;
		probe.gradPsi( machineRadius, 0.0, probeR, probeZ );

		double const current = field/( probeR/machineRadius );
		meq::ExteriorCoilSet set( mu0 );
		set.add( meq::Coil( 1.80, +0.90, 0.10, 0.10, current ) );
		set.add( meq::Coil( 1.80, -0.90, 0.10, 0.10, current ) );
		return set;
	}

	/// What the fill and the assembly say about the symmetry axis at the state
	/// the solver is holding.
	struct AxisReading
	{
		int elements = 0;      ///< elements with a vertex on R = 0
		int candidates = 0;    ///< of those, elements carrying Psi > 0 somewhere
		int reached = 0;       ///< of those, elements the fill put in the plasma
		double layer = 0.0;    ///< the largest psi_h at a node ON R = 0
		double assembled = 0.0;///< the largest | F | the ASSEMBLY puts on R = 0
	};

	/*
	 * AND `assembled` IS THE ONE QUANTITY HERE THAT NOTHING ELSE MEASURES.
	 *
	 * GradShafranovSolver::checkAxisSource() evaluates F at psi = 0, which is
	 * what psi( 0, z ) IS for any axisymmetric field with bounded B, and that is
	 * deliberately the CONTINUOUS question: asking the iterate's own psi_h
	 * instead measures the discretisation's axis layer rather than its cause and
	 * refuses a healthy run at 6.2e-05 of scale.
	 *
	 * This is the DISCRETE question, and it is the one the load functional
	 * answers to. meq::SourceIntegrator assembles -( F/R, w ) with
	 * F = elementInPlasma( e ) ? f( R, z, psi_h ) : fOutsidePlasma( R, z ), so
	 * that expression at a node on R = 0 is exactly what the assembly puts on
	 * the symmetry axis. It needs no tolerance, because on a run where the fill
	 * does not reach the axis there are no such nodes to read and it is EXACTLY
	 * zero.
	 */
	AxisReading readAxis( GradShafranovSolver const &solver, mfem::Mesh &mesh,
	                      meq::NormalisedSource const &source )
	{
		AxisReading out;
		out.layer = -std::numeric_limits<double>::infinity();

		mfem::GridFunction const &potential = solver.potential();
		mfem::FiniteElementSpace const *fes = potential.FESpace();
		double const psiBnd = source.boundaryNormalisation();
		double const span = source.normalisation() - psiBnd;

		mfem::Array<int> vertices;
		mfem::Array<int> dofs;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mesh.GetElementVertices( e, vertices );
			bool onAxis = false;
			for ( int i = 0; i < vertices.Size(); ++i )
				if ( mesh.GetVertex( vertices[ i ] )[ 0 ] <= 0.0 )
					onAxis = true;
			if ( !onAxis )
				continue;

			++out.elements;
			bool const reached = solver.elementInPlasma( e );
			if ( reached )
				++out.reached;

			// A LOCAL transformation: GetElementTransformation( int ) hands out
			// shared scratch and resets pointers obtained from previous calls.
			mfem::FiniteElement const *element = fes->GetFE( e );
			mfem::IntegrationRule const &nodes = element->GetNodes();
			mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( e, &transformation );

			fes->GetElementDofs( e, dofs );
			bool candidate = false;
			for ( int i = 0; i < dofs.Size() && i < nodes.GetNPoints(); ++i )
			{
				int const dof = dofs[ i ] >= 0 ? dofs[ i ] : -1 - dofs[ i ];
				double const psi = potential( dof );
				if ( ( psi - psiBnd )/span > 0.0 )
					candidate = true;

				mfem::Vector point;
				transformation.Transform( nodes.IntPoint( i ), point );
				if ( point( 0 ) != 0.0 )
					continue;

				out.layer = std::max( out.layer, psi );

				// EXACTLY what meq::SourceIntegrator would evaluate here.
				double const value = reached
					? source.f( point( 0 ), point( 1 ), psi )
					: source.fOutsidePlasma( point( 0 ), point( 1 ) );
				out.assembled = std::max( out.assembled, std::abs( value ) );
			}
			if ( candidate )
				++out.candidates;
		}
		return out;
	}

	/// The midplane components of `{ psi > psi_bnd }`, by sampling: what a
	/// pointwise support test would switch the source on in.
	///
	/// A ONE-DIMENSIONAL count, and it is a lower bound on the two-dimensional
	/// one rather than the same number -- a lobe that misses the midplane is
	/// invisible to it. It is here because it is the cheapest possible statement
	/// of the finding and it needs no mesh: run a ray across the domain and
	/// count sign changes.
	int midplaneComponents( GradShafranovSolver &solver, double psiBnd,
	                        double span, double minRadius, double maxRadius, int samples )
	{
		mfem::GridFunction const &potential = solver.potential();
		mfem::Mesh *mesh = potential.FESpace()->GetMesh();

		int components = 0;
		bool previous = false;
		for ( int i = 0; i <= samples; ++i )
		{
			double const radius = minRadius + ( maxRadius - minRadius )*i/samples;

			mfem::DenseMatrix point( 2, 1 );
			point( 0, 0 ) = radius;
			point( 1, 0 ) = 0.0;
			mfem::Array<int> elements;
			mfem::Array<mfem::IntegrationPoint> reference;
			mesh->FindPoints( point, elements, reference );

			bool now = false;
			if ( elements[ 0 ] >= 0 )
			{
				double const psi = potential.GetValue( elements[ 0 ], reference[ 0 ] );
				now = ( psi - psiBnd )*span > 0.0;
			}
			if ( now && !previous )
				++components;
			previous = now;
		}
		return components;
	}
}

BOOST_TEST_GLOBAL_FIXTURE( DeviceFromEnvironment );

/*
 * THE PLUMBING, AND IT RESTS ENTIRELY ON ONE INTEGER.
 *
 * meq::SourceIntegrator applies the mask by ElementTransformation::ElementNo.
 * Nothing else in an AssembleElementVector call identifies which element it is,
 * so if that number were not the element -- if MFEM's own workspaces left it
 * stale, say -- the mask would switch elements off at random and every
 * measurement in this file would be noise that happened to look like a result.
 *
 * So it is checked directly rather than inferred: a component holding exactly
 * ONE element, assembled on that element and on a neighbour, must give the full
 * source term on the first and fOutsidePlasma() on the second.
 *
 * AND THE COIL WRAPPER IS THE SECOND HALF, because the trap is the one this
 * tree has now met four times: a wrapper that forgets to forward. A coil sits
 * in the vacuum region by construction, so an element the fill did not reach
 * must still carry its current -- and the base class answers zero.
 */
BOOST_AUTO_TEST_CASE( theIntegratorHonoursTheElementItIsGiven )
{
	int const order = 2;
	mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
		4, 4, mfem::Element::TRIANGLE, false, 1.0, 1.0 );
	for ( int v = 0; v < mesh.GetNV(); ++v )
		mesh.GetVertex( v )[ 0 ] += 1.0;          // R in [ 1, 2 ], off the axis.

	mfem::L2_FECollection collection( order, 2, mfem::BasisType::GaussLobatto );
	mfem::FiniteElementSpace space( &mesh, &collection );

	auto pPrime = std::make_shared<PowerProfile const>( 0.6, 1 );
	auto ggPrime = std::make_shared<PowerProfile const>( 0.05, 1 );
	auto plasma = std::make_shared<meq::NormalisedMHDSource>( pPrime, ggPrime,
	                                                          0.1, 1.0 );
	plasma->setNormalisation( 0.1, 0.0 );

	// A coil well inside the box, so that every element sees some of it.
	auto coils = std::make_shared<meq::CoilSet>();
	coils->add( meq::Coil( 1.5, 0.5, 0.6, 0.6, 1.0e5 ) );
	meq::CoilAugmentedNormalisedSource augmented( plasma, coils );

	// A component holding element 0 alone: adjacency with no edges at all, so
	// the fill cannot leave the seed.
	PlasmaComponent single;
	std::vector<int> offsets( static_cast<std::size_t>( mesh.GetNE() ) + 1, 0 );
	single.setAdjacency( offsets, {} );
	std::vector<char> everywhere( static_cast<std::size_t>( mesh.GetNE() ), 1 );
	single.fill( everywhere, 0 );
	BOOST_TEST( single.componentNodes() == 1 );

	auto assemble = [ & ]( meq::Source const &source, PlasmaComponent const *mask,
	                       int element )
	{
		meq::SourceIntegrator integrator( source, 4 );
		integrator.setPlasmaComponent( mask );

		mfem::FiniteElement const &el = *space.GetFE( element );
		mfem::IsoparametricTransformation transformation;
		mesh.GetElementTransformation( element, &transformation );

		mfem::Array<int> dofs;
		space.GetElementDofs( element, dofs );
		mfem::Vector coefficients( dofs.Size() );
		// A constant psi of 0.05, which is inside the plasma at psi_ax = 0.1.
		coefficients = 0.05;

		mfem::Vector out;
		integrator.AssembleElementVector( el, transformation, coefficients, out );
		return out.Norml2();
	};

	std::printf( "\n  THE MASK IS APPLIED BY ElementTransformation::ElementNo\n" );
	std::printf( "    %-34s %14s %14s\n", "source", "element 0", "element 1" );

	double const plainSeed = assemble( *plasma, &single, 0 );
	double const plainOther = assemble( *plasma, &single, 1 );
	double const coilSeed = assemble( augmented, &single, 0 );
	double const coilOther = assemble( augmented, &single, 1 );
	double const unmaskedOther = assemble( *plasma, nullptr, 1 );
	CoilOnly const coilSource( coils );
	double const coilOnly = assemble( coilSource, nullptr, 1 );

	std::printf( "    %-34s %14.6e %14.6e\n", "plasma alone, masked",
	             plainSeed, plainOther );
	std::printf( "    %-34s %14.6e %14.6e\n", "plasma + coils, masked",
	             coilSeed, coilOther );
	std::printf( "    %-34s %14.6e %14.6e\n", "plasma alone, no mask",
	             plainSeed, unmaskedOther );
	std::printf( "    the coil term alone on element 1 reads %.6e\n", coilOnly );
	std::fflush( stdout );

	// THE SEED IS UNTOUCHED. If ElementNo were wrong this is the assertion that
	// would most likely still pass, which is why it is not the only one.
	BOOST_TEST( plainSeed > 0.0 );
	BOOST_TEST( std::abs( plainSeed - assemble( *plasma, nullptr, 0 ) )
	            <= 0.0,
	            "the mask changed the element it HOLDS, so it is not being read "
	            "as a per-element test at all" );

	// AND EVERY OTHER ELEMENT IS OFF. Exactly zero, not small: fOutsidePlasma()
	// returns a literal 0.0 for a source with no coils.
	BOOST_TEST( plainOther == 0.0,
	            "element 1 assembled " << plainOther << " with a mask that holds "
	            "only element 0. Either ElementNo is not the element or the mask "
	            "is not being consulted" );
	BOOST_TEST( unmaskedOther > 0.0,
	            "element 1 assembles nothing even WITHOUT a mask, so the case "
	            "above is vacuous" );

	// THE COIL SURVIVES THE MASK, which is the forwarding obligation. Without
	// CoilAugmentedNormalisedSource::fOutsidePlasma() this reads exactly zero
	// and every conductor in the machine is switched off outside the plasma.
	BOOST_TEST( coilOther > 0.0,
	            "the coil term vanished on a masked element, so "
	            "CoilAugmentedNormalisedSource::fOutsidePlasma() is not "
	            "forwarding -- the same trap setPlasmaSupport() and "
	            "normalisationDerivatives() already document" );
	BOOST_TEST( std::abs( coilOther - coilOnly ) <= 1.0e-14*coilOnly,
	            "the masked element carries " << coilOther << " where the coil "
	            "term alone is " << coilOnly << ": what survives outside the "
	            "plasma must be the coils and nothing else" );
}


/*
 * XP-1's SHARP QUESTION: DOES A FACE-NEIGHBOUR FILL LEAK THROUGH AN X-POINT?
 *
 * `../freegs4e` fills on a uniform ( R, z ) grid and has to block a
 * neighbourhood of each X-point first, because on a grid the two lobes -- which
 * meet at a POINT -- are eight-neighbours. The prediction was that MEQ needs no
 * such blocking, "except in whichever element actually contains the X-point,
 * which is cut by both branches and is a face neighbour of both lobes. So the
 * expected leak is ONE ELEMENT WIDE".
 *
 * The fixture is Soloviev::iterExample2(), whose saddle sits at exactly
 * ( 0.88384, -0.704 ) with psi = 3.3e-52 -- so psi_bnd = 0 is the separatrix
 * value in closed form and there is nothing to locate. Its F is single-signed
 * NEGATIVE, so psi is a subsolution, the magnetic axis is an interior MINIMUM
 * and the span psi_ax - psi_bnd is negative; the product test in
 * NormalisedSource::insidePlasma() is written to be sign-agnostic for exactly
 * this reason and this fixture is what exercises it.
 *
 * MEASURED AS AN ELEMENT COUNT AND AS THE INTEGRAL OF |F|, because XP-1 needs
 * both: a count alone does not say whether the difference matters, and
 * the private flux region is where the source would be switched on by mistake.
 */
BOOST_AUTO_TEST_CASE( theFillSeparatesThePrivateFluxRegionFromThePlasma )
{
	SolovievEquilibrium const equilibrium = SolovievEquilibrium::iterExample2();

	// The saddle, in closed form. Soloviev.hpp records it as exactly
	// x_sep = 1 - 1.1 delta eps and y_sep = -1.1 kappa eps.
	double const xPointR = 0.88384;
	double const xPointZ = -0.704;

	/// Everything one mesh has to say about the question.
	struct Reading
	{
		int elements = 0;
		int candidates = 0;
		int xPointElement = -1;
		double largestPsiN = 0.0;

		int pointwiseBelow = 0;
		double pointwiseMass = 0.0;

		int oneRuleBelow = 0;
		int blockedBelow = 0;
		double blockedMass = 0.0;

		int interiorComponents = 0;
		int twoRuleKept = 0;
		int twoRuleRing = 0;
		int twoRuleBelow = 0;
		double twoRuleMass = 0.0;
		int twoRuleLostAbove = 0;

		// The interior rule alone, with no band shared out: the control that
		// says what the watershed is buying.
		int interiorOnlyBelow = 0;
		int interiorOnlyLost = 0;

		int twoRuleLostBelow = 0;
	};

	auto measure = [ & ]( int n )
	{
		Reading out;

		// A box holding the plasma ( R in [ 0.68, 1.32 ], up to z = 0.64 ) and a
		// generous slab of the private flux region below the X-point.
		mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
			n, 2*n, mfem::Element::TRIANGLE, false, 0.9, 1.8 );
		for ( int v = 0; v < mesh.GetNV(); ++v )
		{
			mesh.GetVertex( v )[ 0 ] += 0.55;
			mesh.GetVertex( v )[ 1 ] -= 1.10;
		}
		out.elements = mesh.GetNE();

		/*
		 * psi_ax, THE MAGNETIC AXIS, AND IT MUST BE SOUGHT INSIDE THE PLASMA
		 * RATHER THAN OVER THE WHOLE BOX -- WHICH IS A FINDING AND NOT A FIXTURE
		 * DETAIL.
		 *
		 * This equilibrium's F is single-signed NEGATIVE, so psi is a
		 * subsolution, the magnetic axis is an interior MINIMUM and psi = 0 is
		 * the separatrix -- CriticalPoints.hpp records the same sign trap for
		 * findAxis(), which seeds from BOTH nodal extremes for exactly this
		 * reason. Measured on this box, the most negative psi is -1.097e-01 at
		 * ( 0.879, -1.100 ), which is the bottom edge and is DEEP IN THE PRIVATE
		 * FLUX REGION; the magnetic axis is -3.930e-02 at ( 1.050, 0.025 ).
		 *
		 * So an argmax of Psi over the whole domain -- which is what
		 * GradShafranovSolver::refreshPlasmaComponent uses, and what psi_ax's own
		 * border constrains -- would seed the fill in the WRONG LOBE and name the
		 * private flux region as the plasma. It cannot fire on a free-boundary
		 * solve, where Gamma bounds the domain and the private flux inside it is
		 * a pocket rather than an unbounded sector, but the exposure is real.
		 */
		double psiAxis = 0.0;
		int axisElement = -1;
		for ( int e = 0; e < out.elements; ++e )
		{
			mfem::Vector centre;
			mesh.GetElementCenter( e, centre );
			double const psi = equilibrium.psi( centre( 0 ), centre( 1 ) );
			if ( std::abs( centre( 1 ) ) < 0.4 && psi < psiAxis )
			{
				psiAxis = psi;
				axisElement = e;
			}
		}
		double const psiBnd = 0.0;
		double const span = psiAxis - psiBnd;
		BOOST_TEST_REQUIRE( psiAxis < 0.0 );
		BOOST_TEST_REQUIRE( axisElement >= 0 );

		// The two rules GradShafranovSolver::refreshPlasmaComponent builds, on
		// the element's vertices rather than its dofs -- the analytic field is
		// exact everywhere, so this is the same question without a solve.
		std::vector<char> carriesPlasma( static_cast<std::size_t>( out.elements ), 0 );
		std::vector<char> interior( static_cast<std::size_t>( out.elements ), 1 );
		double bestPsiN = -std::numeric_limits<double>::infinity();

		for ( int e = 0; e < out.elements; ++e )
		{
			mfem::Array<int> vertices;
			mesh.GetElementVertices( e, vertices );
			for ( int i = 0; i < vertices.Size(); ++i )
			{
				mfem::real_t const *v = mesh.GetVertex( vertices[ i ] );
				double const psiN = ( equilibrium.psi( v[ 0 ], v[ 1 ] ) - psiBnd )/span;
				if ( psiN > 0.0 )
					carriesPlasma[ static_cast<std::size_t>( e ) ] = 1;
				else
					interior[ static_cast<std::size_t>( e ) ] = 0;
				bestPsiN = std::max( bestPsiN, psiN );
			}

			// The element containing the saddle, by the ordinary inverse map.
			mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( e, &transformation );
			mfem::Vector target( 2 );
			target( 0 ) = xPointR;
			target( 1 ) = xPointZ;
			mfem::IntegrationPoint reference;
			if ( transformation.TransformBack( target, reference ) ==
			     mfem::InverseElementTransformation::Inside )
				out.xPointElement = e;
		}
		out.largestPsiN = bestPsiN;

		for ( char c : carriesPlasma )
			out.candidates += c ? 1 : 0;

		auto belowTheXPoint = [ & ]( int e )
		{
			mfem::Vector centre;
			mesh.GetElementCenter( e, centre );
			return centre( 1 ) < xPointZ;
		};

		auto below = [ & ]( std::vector<char> const &keep )
		{
			int count = 0;
			for ( int e = 0; e < out.elements; ++e )
				if ( keep[ static_cast<std::size_t>( e ) ] && belowTheXPoint( e ) )
					++count;
			return count;
		};

		auto lostAbove = [ & ]( std::vector<char> const &keep )
		{
			int count = 0;
			for ( int e = 0; e < out.elements; ++e )
				if ( carriesPlasma[ static_cast<std::size_t>( e ) ]
				     && !keep[ static_cast<std::size_t>( e ) ]
				     && !belowTheXPoint( e ) )
					++count;
			return count;
		};

		// int |F| over a set of elements, with the pointwise test still applied
		// INSIDE each: the fill decides which elements the source may live in and
		// the value test decides where in them, exactly as the assembly does.
		auto sourceMass = [ & ]( std::vector<char> const &keep )
		{
			double total = 0.0;
			for ( int e = 0; e < out.elements; ++e )
			{
				if ( !keep[ static_cast<std::size_t>( e ) ] )
					continue;
				mfem::IsoparametricTransformation transformation;
				mesh.GetElementTransformation( e, &transformation );
				mfem::IntegrationRule const &rule =
					mfem::IntRules.Get( mesh.GetElementBaseGeometry( e ), 6 );
				for ( int i = 0; i < rule.GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = rule.IntPoint( i );
					transformation.SetIntPoint( &ip );
					mfem::Vector point;
					transformation.Transform( ip, point );
					double const psi = equilibrium.psi( point( 0 ), point( 1 ) );
					if ( ( psi - psiBnd )*span <= 0.0 )
						continue;
					total += ip.weight*transformation.Weight()
					         *std::abs( equilibrium.f( point( 0 ), point( 1 ), psi ) );
				}
			}
			return total;
		};

		PlasmaComponent component;
		{
			mfem::Table const &neighbours = mesh.ElementToElementTable();
			std::vector<int> offsets{ 0 };
			std::vector<int> list;
			for ( int e = 0; e < out.elements; ++e )
			{
				int const *row = neighbours.GetRow( e );
				for ( int i = 0; i < neighbours.RowSize( e ); ++i )
					if ( row[ i ] >= 0 )
						list.push_back( row[ i ] );
				offsets.push_back( static_cast<int>( list.size() ) );
			}
			component.setAdjacency( std::move( offsets ), std::move( list ) );
		}

		auto keptBy = [ & ]( PlasmaComponent const &c )
		{
			std::vector<char> keep( static_cast<std::size_t>( out.elements ), 0 );
			for ( int e = 0; e < out.elements; ++e )
				if ( c.holds( e ) )
					keep[ static_cast<std::size_t>( e ) ] = 1;
			return keep;
		};

		out.pointwiseBelow = below( carriesPlasma );
		out.pointwiseMass = sourceMass( carriesPlasma );

		component.fill( carriesPlasma, axisElement );
		out.oneRuleBelow = below( keptBy( component ) );

		component.fill( carriesPlasma, axisElement, out.xPointElement );
		std::vector<char> const blocked = keptBy( component );
		out.blockedBelow = below( blocked );
		out.blockedMass = sourceMass( blocked );

		// The interior rule alone -- the fill with no band at all -- as the
		// control for what the watershed adds back.
		{
			std::vector<char> keep( static_cast<std::size_t>( out.elements ), 0 );
			for ( int e = 0; e < out.elements; ++e )
				keep[ static_cast<std::size_t>( e ) ] =
					interior[ static_cast<std::size_t>( e ) ];
			// Only the seed's own interior component, not every interior element.
			component.fill( interior, axisElement );
			keep = keptBy( component );
			out.interiorOnlyBelow = below( keep );
			out.interiorOnlyLost = lostAbove( keep );
		}

		// WHAT THE SOLVER RUNS: traverse the interior, share the band out by a
		// watershed. No depth, no X-point, no parameter.
		component.fill( interior, carriesPlasma, axisElement );
		std::vector<char> const twoRule = keptBy( component );
		out.interiorComponents = component.componentCount();
		out.twoRuleRing = component.ringNodes();
		out.twoRuleBelow = below( twoRule );
		out.twoRuleMass = sourceMass( twoRule );
		out.twoRuleLostAbove = lostAbove( twoRule );
		out.twoRuleLostBelow = below( twoRule );
		for ( int e = 0; e < out.elements; ++e )
			out.twoRuleKept += twoRule[ static_cast<std::size_t>( e ) ] ? 1 : 0;

		return out;
	};

	std::printf( "\n  A DIVERTED PLASMA: DOES A FACE-NEIGHBOUR FILL LEAK THROUGH "
	             "THE SADDLE?\n" );
	std::printf( "    Soloviev::iterExample2, X-point at ( %.5f, %.3f ) in closed "
	             "form\n", xPointR, xPointZ );

	std::vector<Reading> readings;
	for ( int n : { 24, 48, 96 } )
		readings.push_back( measure( n ) );

	/*
	 * THE BAND IS WHAT HAS TO BE SHARED OUT, AND SHARING IT IS NOT OPTIONAL.
	 *
	 * The interior rule alone separates the two lobes perfectly and drops an
	 * O( h ) band of the plasma edge with them: 179, 360, 720 elements over a
	 * fourfold refinement each time, which is the 1/h of a one-element-thick
	 * band around the boundary rather than anything that vanishes. FB-4's
	 * result is that psi* keeps k+2 exactly when k <= j, and an element-aligned
	 * support would put an O( h^(1+j) ) perturbation under it, so the band has
	 * to come back.
	 *
	 * The watershed brings it back and keeps the separation, at all three
	 * resolutions and with no parameter to choose.
	 */
	std::printf( "\n    THE BAND: ( elements below the saddle | plasma elements "
	             "dropped )\n" );
	std::printf( "    %-24s", "rule" );
	for ( Reading const &reading : readings )
		std::printf( " %18d", reading.elements );
	std::printf( "   <- mesh elements\n" );
	std::printf( "    %-24s", "interior alone" );
	for ( Reading const &reading : readings )
		std::printf( " %8d | %7d", reading.interiorOnlyBelow, reading.interiorOnlyLost );
	std::printf( "\n    %-24s", "interior + watershed" );
	for ( Reading const &reading : readings )
		std::printf( " %8d | %7d", reading.twoRuleLostBelow, reading.twoRuleLostAbove );
	std::printf( "\n" );

	Reading const &fine = readings.back();
	std::printf( "\n    ON THE FINEST, %d elements:\n", fine.elements );
	std::printf( "    %-32s %10s %14s %14s\n", "support", "elements",
	             "below X-point", "int |F|" );
	std::printf( "    %-32s %10d %14d %14.6e\n", "pointwise Psi > 0",
	             fine.candidates, fine.pointwiseBelow, fine.pointwiseMass );
	std::printf( "    %-32s %10d %14d %14s\n", "one-rule fill, nothing blocked",
	             fine.candidates, fine.oneRuleBelow, "( identical )" );
	std::printf( "    %-32s %10s %14d %14.6e\n", "one-rule, X-point element blocked",
	             "", fine.blockedBelow, fine.blockedMass );
	std::printf( "    %-32s %10d %14d %14.6e\n", "TWO-RULE, nothing located",
	             fine.twoRuleKept, fine.twoRuleBelow, fine.twoRuleMass );
	std::printf( "    the two-rule mask is %d interior elements and %d straddling "
	             "ones, and drops %d plasma element( s )\n",
	             fine.twoRuleKept - fine.twoRuleRing, fine.twoRuleRing,
	             fine.twoRuleLostAbove );
	std::printf( "    the largest Psi anywhere on the box is %.3f, and it is NOT "
	             "at the axis\n", fine.largestPsiN );
	std::fflush( stdout );

	for ( Reading const &reading : readings )
	{
		BOOST_TEST_REQUIRE( reading.xPointElement >= 0,
		                    "the X-point is not in the mesh at " << reading.elements
		                    << " elements, so this case measures nothing" );

		// THE POINTWISE TEST IS WRONG, which is what makes the rest worth doing.
		BOOST_TEST( reading.pointwiseBelow > 0,
		            "the pointwise test switches the source on in NO element "
		            "below the X-point, so the box needs to reach further down" );

		// AND THE FACE-NEIGHBOUR PREDICTION IS FALSE. It reads: "A fill over FACE
		// neighbours cannot cross a shared vertex, so it should be blocked at
		// the saddle automatically -- except in whichever element actually
		// contains the X-point ... So the expected leak is ONE ELEMENT WIDE."
		// The one-rule fill takes the WHOLE private flux region, because the
		// band of elements STRADDLING the separatrix is several elements wide
		// near a saddle and every one of them carries Psi > 0 at some vertex.
		BOOST_TEST( reading.oneRuleBelow == reading.pointwiseBelow,
		            "the one-rule fill reached " << reading.oneRuleBelow << " of the "
		            "pointwise test's " << reading.pointwiseBelow << " private-flux "
		            "elements. If it now blocks some of them the straddling band "
		            "has stopped bridging the lobes, and the face-neighbour "
		            "prediction is worth re-reading rather than this assertion "
		            "being relaxed" );

		// THE TWO-RULE FILL IS THE ANSWER AND IT LOCATES NOTHING. Traversing the
		// strictly interior elements separates the lobes with no X-point
		// knowledge whatever -- which is what the prediction wanted, by a
		// different mechanism from the one it proposed.
		BOOST_TEST( reading.interiorComponents >= 2,
		            "the interior rule leaves " << reading.interiorComponents
		            << " component( s ), so the private flux region was never "
		            "separate and nothing is being separated" );
		BOOST_TEST( reading.twoRuleBelow == 0,
		            "the two-rule fill still reaches " << reading.twoRuleBelow
		            << " elements below the saddle" );

		// AND IT KEEPS THE PLASMA EDGE, which is the reason for the ring and is
		// not optional: FB-4's result is that psi* holds k+2 exactly when
		// k <= j, and a support switched off in an O( h ) band inside the plasma
		// would put an O( h^(1+j) ) perturbation under it.
		BOOST_TEST( reading.twoRuleLostAbove <= 2,
		            "the two-rule fill dropped " << reading.twoRuleLostAbove
		            << " elements that carry plasma and are NOT in the private "
		            "flux region. The rings are supposed to keep every "
		            "straddling element, so anything beyond the one or two "
		            "pinched at the saddle itself is the plasma edge being "
		            "eaten" );

		// THE DIFFERENCE MATTERS, in the source's own units rather than a count.
		BOOST_TEST( reading.twoRuleMass < 0.95*reading.pointwiseMass,
		            "the connectivity test removed "
		            << ( 1.0 - reading.twoRuleMass/reading.pointwiseMass )*100.0
		            << "% of int |F|, which is too little to be the private flux "
		            "region" );

		// AND IT IS NEVER WORSE THAN BLOCKING THE SADDLE'S OWN ELEMENT, which
		// is the obvious proposed cure and is the control here.
		//
		// **THAT CURE IS RESOLUTION-DEPENDENT AND THE TWO-RULE FILL IS NOT**,
		// which is the second finding of this case and was not expected.
		// Blocking one element works on the two finer meshes and fails on the
		// coarsest, reaching 161 of 2304 elements below the saddle: the
		// straddling band there is wide enough relative to the plasma that
		// removing its middle element leaves the two lobes joined by its
		// neighbours. So the cure that needs an X-point finder -- stage XP-0,
		// not built -- is also the cure that stops working first.
		BOOST_TEST( reading.twoRuleBelow <= reading.blockedBelow,
		            "blocking the X-point's element left " << reading.blockedBelow
		            << " elements below the saddle and the two-rule fill "
		            << reading.twoRuleBelow << ". The two-rule fill is supposed to be "
		            "at least as good everywhere, since it needs no X-point at "
		            "all" );

		// THE BAND REALLY IS THE PLASMA EDGE, which is what says the watershed
		// is adding back something that matters rather than tidying. It is one
		// element thick around the boundary, so it must grow like 1/h.
		BOOST_TEST( reading.interiorOnlyLost > 50,
		            "the interior rule alone drops only " << reading.interiorOnlyLost
		            << " plasma elements, so there is no band to share out and "
		            "the watershed is buying nothing" );
		BOOST_TEST( reading.interiorOnlyBelow == 0,
		            "the interior rule alone reaches " << reading.interiorOnlyBelow
		            << " elements below the saddle, so the two lobes are not "
		            "separated by the traversal at all and everything below "
		            "rests on the band" );
	}

	// TWO ROUTES TO ONE MASK, where both routes work. On the finest mesh the
	// two-rule fill and the blocked one-rule fill remove the SAME region to
	// better than the ring's own width, which is what says neither answer is an
	// artefact of how it was computed.
	BOOST_TEST( std::abs( fine.blockedMass - fine.twoRuleMass )
	            < 0.02*fine.twoRuleMass,
	            "blocking the X-point's element keeps int |F| = "
	            << fine.blockedMass << " and the two-rule fill "
	            << fine.twoRuleMass << ". They are two ways of removing the same "
	            "region and should agree to about the ring's own width" );
	BOOST_TEST( fine.blockedBelow == 0 );

	// AND THE BAND SCALES LIKE THE BOUNDARY IT IS, which is what identifies it:
	// 179 / 360 / 720 over two fourfold refinements is 1/h and not h^0 or h^2.
	for ( std::size_t d = 0; d + 1 < readings.size(); ++d )
		BOOST_TEST( readings[ d + 1 ].interiorOnlyLost
		            > 1.5*readings[ d ].interiorOnlyLost,
		            "the plasma dropped by the interior rule went "
		            << readings[ d ].interiorOnlyLost << " -> "
		            << readings[ d + 1 ].interiorOnlyLost
		            << " over a fourfold refinement. It is a band one element "
		            "thick around the plasma edge, so it must grow like 1/h -- if "
		            "it does not, the watershed is covering something else" );
}


/*
 * AND IT IS LIVE ON A LIMITER CASE, WHICH IS WHAT MAKES XP-1 URGENT RATHER THAN
 * SCHEDULED.
 *
 * The defect looks unable to fire: "no shipped example sets ConfineToPlasma and
 * MEQ has no diverted case". The first half is still true.
 * The second is beside the point: the half-disc below has NO X-POINT ANYWHERE,
 * it converges in six Newton steps, it is exactly the configuration
 * FreeBoundaryCoupling::theTwoBordersConvergeTogether drives at limiter
 * R = 1.20 -- psi_ax and psi_bnd reproduce that case to every printed digit --
 * and its converged `{ psi > psi_bnd }` is 705 elements in more than one piece:
 * two components of the interior on the mesh, and two lobes on the midplane
 * counted by a ray that uses no adjacency at all.
 *
 * The mechanism is more ordinary than a saddle and that is the point: psi_bnd
 * is a LEVEL, and a level of any field that is not monotone in radius cuts the
 * domain into as many pieces as it likes.
 *
 * **AND THE CASE FOUND SOMETHING ELSE ABOUT THAT FIXTURE, REPORTED HERE
 * BECAUSE NOTHING ELSE MEASURES IT.** psi_ax on this converged answer -- the
 * quantity the bordered Newton constrains, and the largest nodal psi_h by
 * definition -- is attained in an element TOUCHING R = 0, in the corner where
 * Gamma meets the symmetry axis. It reads 1.0916e-01 there against 4.4472e-02
 * as the largest value anywhere off the axis, a factor of 2.5. That corner is
 * where two different data meet (psi = 0 on the fitted axis, the transferred
 * exterior trace on Gamma_h) at the one place the lifting weight C = R
 * vanishes, and FB-A measured the flux mass ( R q, v ) giving those elements a
 * weight of order h. So the one thing the fill must not do is take psi_ax's
 * argmax for the magnetic axis, and refreshPlasmaComponent() does not: it seeds
 * off the symmetry axis, and this case is where that rule was measured into
 * existence.
 */
BOOST_AUTO_TEST_CASE( theLimiterCaseAlreadyHasMoreThanOneLobe )
{
	int const order = 2;
	int const n = 24;
	double const mu0 = 1.0;

	auto pPrime = std::make_shared<PowerProfile const>( 0.6, 1 );
	auto ggPrime = std::make_shared<PowerProfile const>( 0.05, 1 );

	HalfDisc d = makeHalfDisc( n );
	meq::ExteriorDtN const dtn( 0.0, halfDiscGamma, 4 );
	mfem::ConstantCoefficient zero( 0.0 );
	mfem::FunctionCoefficient guess( [ ]( mfem::Vector const &x )
	{
		double const dr = x( 0 ) - 0.75;
		double const dz = x( 1 );
		double const t = 1.0 - ( dr*dr + dz*dz )/( 0.40*0.40 );
		return t > 0.0 ? 0.1*t : 0.0;
	} );

	meq::NormalisedMHDSource source( pPrime, ggPrime, 0.1, mu0 );
	GradShafranovSolver solver( *d.sub, order );
	solver.setInitialGuess( guess );
	solver.setNewtonControl( 1.0e-9,
		                  1.0e-12, 150 );
	solver.setSource( source, 0.1 );
	solver.setBoundaryData( zero );
	solver.setExtension( *d.path, d.gammaHMarker );
	solver.setBoundaryFluxPoint( 1.20, 0.0 );
	solver.setExteriorCoupling( dtn );
	solver.solve();

	double const psiAxis = solver.psiAxis();
	double const psiBnd = solver.psiBoundary();
	double const span = psiAxis - psiBnd;

	std::printf( "\n  A LIMITER CASE WITH NO X-POINT, AND ITS SUPPORT IS NOT "
	             "CONNECTED\n" );
	std::printf( "    psi_ax %.9e   psi_bnd %.9e   newton %d   %d elements\n",
	             psiAxis, psiBnd, solver.newtonIterations(), d.sub->GetNE() );

	// THE PROFILE ITSELF, so that "more than one component" is visible rather
	// than only asserted. `+` is inside the pointwise support.
	std::printf( "    psi on z = 0, R = 0.05 .. 1.45:\n      " );
	int midplaneRuns = 0;
	bool previous = false;
	for ( int i = 0; i <= 56; ++i )
	{
		double const radius = 0.05 + 1.40*i/56.0;
		mfem::DenseMatrix point( 2, 1 );
		point( 0, 0 ) = radius;
		point( 1, 0 ) = 0.0;
		mfem::Array<int> elements;
		mfem::Array<mfem::IntegrationPoint> reference;
		d.sub->FindPoints( point, elements, reference );
		bool now = false;
		if ( elements[ 0 ] >= 0 )
		{
			double const psi = solver.potential().GetValue( elements[ 0 ],
			                                                reference[ 0 ] );
			now = ( psi - psiBnd )*span > 0.0;
		}
		if ( now && !previous )
			++midplaneRuns;
		previous = now;
		std::printf( "%c", elements[ 0 ] < 0 ? ' ' : ( now ? '+' : '.' ) );
	}
	std::printf( "\n" );

	// WHERE psi_ax IS, AND WHERE THE LARGEST psi_h OFF THE AXIS IS. If those two
	// agree the peak is a plasma; if they do not it is the corner degeneracy
	// FB-A measured, and the difference is what the seed rule exists for.
	mfem::GridFunction const &potential = solver.potential();
	mfem::Array<int> dofs;
	double onAxisPeak = -std::numeric_limits<double>::infinity();
	double offAxisPeak = -std::numeric_limits<double>::infinity();
	double onAxisR = 0.0, onAxisZ = 0.0, offAxisR = 0.0, offAxisZ = 0.0;

	for ( int e = 0; e < d.sub->GetNE(); ++e )
	{
		mfem::Array<int> vertices;
		d.sub->GetElementVertices( e, vertices );
		bool touchesAxis = false;
		for ( int i = 0; i < vertices.Size(); ++i )
			if ( d.sub->GetVertex( vertices[ i ] )[ 0 ] <= 0.0 )
				touchesAxis = true;

		potential.FESpace()->GetElementDofs( e, dofs );
		for ( int i = 0; i < dofs.Size(); ++i )
		{
			double const value = potential( dofs[ i ] );
			mfem::Vector centre;
			if ( touchesAxis && value > onAxisPeak )
			{
				onAxisPeak = value;
				d.sub->GetElementCenter( e, centre );
				onAxisR = centre( 0 );
				onAxisZ = centre( 1 );
			}
			if ( !touchesAxis && value > offAxisPeak )
			{
				offAxisPeak = value;
				d.sub->GetElementCenter( e, centre );
				offAxisR = centre( 0 );
				offAxisZ = centre( 1 );
			}
		}
	}
	std::printf( "    largest psi_h ON  the symmetry axis: %.6e at ( %.3f, %.3f )"
	             "   <- this is psi_ax\n", onAxisPeak, onAxisR, onAxisZ );
	std::printf( "    largest psi_h OFF the symmetry axis: %.6e at ( %.3f, %.3f )"
	             "   <- where the fill is seeded\n",
	             offAxisPeak, offAxisR, offAxisZ );

	// The fill AT THE CONVERGED ANSWER. The solve above ran with the support
	// OFF, so nothing here perturbed it; this is a report on the answer it
	// found, which is the honest way to ask what a confined run would have met.
	source.setPlasmaSupport( true );
	solver.refreshPlasmaComponent( solver.potential() );

	std::printf( "    %-38s %8d\n", "elements carrying Psi > 0 somewhere",
	             solver.plasmaCandidateElements() );
	std::printf( "    %-38s %8d\n", "components of the interior",
	             solver.plasmaComponentCount() );
	std::printf( "    %-38s %8d\n", "elements the fill reached",
	             solver.plasmaComponentElements() );
	std::printf( "    %-38s %8d\n", "midplane lobes, by sampling", midplaneRuns );
	std::fflush( stdout );

	// THE FIXTURE HAS SOMETHING TO FIX, ON THE MIDPLANE AND ON THE MESH. If
	// either ever reads 1 the case is vacuous and must say so rather than pass
	// quietly -- which is the whole reason plasmaComponentCount() is a public
	// number and not an implementation detail of the fill.
	BOOST_TEST( midplaneRuns >= 2,
	            "a ray across the midplane crosses " << midplaneRuns << " lobe( s )"
	            " of { psi > psi_bnd }. The claim that the pointwise "
	            "support test is a LATENT defect would then be correct after all, "
	            "and this case measures nothing" );
	BOOST_TEST( solver.plasmaComponentCount() > 1,
	            "the converged support has one component on the mesh against "
	            << midplaneRuns << " lobes on the midplane. The two routes "
	            "disagree about whether it is connected" );

	// AND THE FILL REMOVES IT.
	BOOST_TEST( solver.plasmaComponentElements() <
	            solver.plasmaCandidateElements(),
	            "the fill reached every candidate element, so it separated "
	            "nothing" );

	// THE SEED RULE IS DOING REAL WORK HERE, and this is the assertion that
	// records why it exists: psi_ax is 2.5x the largest value off the symmetry
	// axis, so seeding at psi_ax's own argmax would start the fill in a corner
	// element where the flux mass degenerates.
	BOOST_TEST( onAxisPeak > 1.5*offAxisPeak,
	            "psi_ax is " << onAxisPeak << " on the symmetry axis against "
	            << offAxisPeak << " off it. If those have come together the "
	            "corner degeneracy is gone, the off-axis seed rule is buying "
	            "nothing here, and the comment above it should say so" );
	/*
	 * AND psi_ax IS NO LONGER THAT PEAK, WHICH IS THE POINT OF OPTION 3.
	 *
	 * This asserted `onAxisPeak == psiAxis` -- "the same quantity by definition"
	 * -- and under AxisConstraint::NodalMaximum it was. It is not any more:
	 * psi_ax is the flux at the LOCATED magnetic axis, a zero of q_h, so on this
	 * fixture it reads 1.26e-01 at the plasma while the R = 0 layer sits at
	 * 3.08e-01. The border no longer follows the layer, which is precisely the
	 * defect CLAUDE_FB.md, `psi_ax` was the weak point of the whole
	 * free-boundary path, opens with.
	 *
	 * So what is asserted is the SEPARATION, and it is the stronger statement:
	 * the layer is still there -- this fixture carries the 1/R pole on the axis
	 * and nothing here repairs the FIELD -- and psi_ax has stopped
	 * reporting it. Both halves matter, and a test that only checked the second
	 * would pass on a fixture whose layer had quietly gone away.
	 */
	BOOST_TEST( onAxisPeak > 1.5*psiAxis,
	            "the symmetry-axis layer reads " << onAxisPeak << " and psi_ax "
	            "reads " << psiAxis << ". This case exists because those are far "
	            "apart: if they have come together either the layer is gone -- "
	            "check whether the fixture's gg' still fails to vanish at R = 0, "
	            "which is what puts it there -- or psi_ax is following the layer "
	            "again, which would mean the axis constraint has reverted to "
	            "AxisConstraint::NodalMaximum" );

	/*
	 * AND THE FILL SEPARATES THAT LAYER, WHICH IS THE ONE THING STANDING
	 * BETWEEN IT AND THE ASSEMBLY.
	 *
	 * checkAxisSource() evaluates F at psi = 0 -- which psi( 0, z ) IS for any
	 * axisymmetric field with bounded B -- so it asks the CONTINUOUS question
	 * and reads clean here: psi_bnd is positive, Psi_axis = -psi_bnd/span is
	 * negative, and the physical axis is in the vacuum. The DISCRETE state is
	 * the opposite. This fixture's layer puts psi_h on R = 0 at Psi = 2.7,
	 * deep inside `{ Psi > 0 }`, so every one of the 84 axis-touching elements
	 * is a candidate and a pointwise support test would switch mu_0 j_phi on
	 * along the whole symmetry axis.
	 *
	 * The fill reaches NONE of them, because the layer is its own component:
	 * psi_h dips below psi_bnd between it and the plasma, and the two-rule fill
	 * traverses only strictly interior elements. That is the half of the axis
	 * guard nothing else covers -- theFillReachesTheAxisOnlyWhereTheAxisGuardRefuses
	 * asserts the other half, that at a converged answer the fill reaches R = 0
	 * only where checkAxisSource() refuses.
	 *
	 * AND THE SIZE OF WHAT IT IS KEEPING OUT IS MEASURED RATHER THAN ASSERTED
	 * AT: with elementInPlasma() ignored, this state assembles | F | = 1.376 on
	 * R = 0 against a source scale of the same order -- so the fill is not
	 * trimming an edge here, it is the whole of the difference between a bounded
	 * load and mu_0 j_phi diverging like 1/R along the entire symmetry axis.
	 */
	meq::GradShafranovSolver::AxisSourceCheck const axisSource =
		solver.checkAxisSource();
	AxisReading const axisReading = readAxis( solver, *d.sub, source );
	std::printf( "    %-38s %8d\n", "axis-touching elements, candidates",
	             axisReading.candidates );
	std::printf( "    %-38s %8d\n", "of those, reached by the fill",
	             axisReading.reached );
	std::printf( "    checkAxisSource() reads Psi on R = 0 as %.4e, so the "
	             "CONTINUOUS test is clean\n",
	             axisSource.normalisedFluxOnAxis );
	// The rest of the check, so a run under MEQ_TEST_DEVICE -- whose scan of
	// the source runs on the device -- can be read against the host's.
	std::printf( "    %-38s %.6e, on R = 0 %.6e, in the support %.6e "
	             "(reaches %d, support %d, inside %d)\n",
	             "checkAxisSource() source scale",
	             axisSource.sourceScale, axisSource.worstOnAxis,
	             axisSource.worstOnAxisInSupport, axisSource.reachesAxis ? 1 : 0,
	             axisSource.supportReachesAxis ? 1 : 0,
	             axisSource.axisInsidePlasma ? 1 : 0 );
	std::fflush( stdout );

	BOOST_TEST( axisReading.candidates > 0,
	            "no axis-touching element carries Psi > 0 on this fixture, so "
	            "the layer that makes it worth measuring is gone and the fill "
	            "has nothing to separate" );
	BOOST_TEST( !axisSource.axisInsidePlasma,
	            "checkAxisSource() already reports the axis inside the plasma "
	            "here, so this fixture no longer demonstrates the case the "
	            "guard cannot see and the assertion below is redundant" );
	BOOST_TEST( axisReading.reached == 0,
	            "the fill put " << axisReading.reached << " of "
	            << axisReading.elements << " axis-touching elements into the "
	            "plasma's component, on a state where psi_h on R = 0 is "
	            "Psi = " << ( axisReading.layer - psiBnd )/span << ". "
	            "checkAxisSource() asks at psi = 0 and reads this state clean, "
	            "so the fill is the only thing keeping mu_0 j_phi off the "
	            "symmetry axis" );
	BOOST_TEST( axisReading.assembled == 0.0,
	            "the assembly puts | F | = " << axisReading.assembled
	            << " on R = 0 at this state" );
}


/*
 * WHAT THE FILL COSTS NEWTON, AND IT IS THE QUESTION THAT DECIDES WHERE THE
 * FILL MAY LIVE.
 *
 * FB-4 measured that with a fixed quadrature rule and p'( 0 ) != 0 the
 * assembled residual is genuinely DISCONTINUOUS in the unknowns, and that
 * Newton then converges from nowhere -- not from the exact solution, not under
 * PicardThenNewton. The discriminator was not the size of the step but its
 * behaviour under refinement: a JUMP's largest step between neighbouring
 * samples does not shrink as the sampling is quartered, and a steep slope's
 * does.
 *
 * THE STRUCTURAL WORRY IS THAT A CONNECTIVITY TEST HAS NO CONTINUITY TO APPEAL
 * TO. When a lobe joins or leaves the seed's component its whole integral joins
 * or leaves the residual, O( 1 ), however smoothly the profile vanishes at the
 * plasma edge -- so the comfortable argument that j >= 1 makes everything C^1
 * would not apply. That is a prediction, and this case measures it rather than
 * repeating it: slide psi_bnd, which moves the level across the domain, and
 * watch the largest step between neighbouring samples as the sampling is
 * refined.
 *
 * **MEASURED, THE SHIPPED RULE DOES NOT PRODUCE A JUMP AT ALL, AND WHY IS THE
 * FINDING.** Both columns quarter as the sampling is quartered. The reason is
 * the watershed: what changes hands as psi_bnd slides is a STRADDLING element,
 * where Psi is near zero -- and at j >= 1 the profile vanishes there, so an
 * element transferring between components carries a vanishing integral with it.
 * The O( 1 ) jump the structure predicts needs a lobe with real mass to switch,
 * which needs the level to cross a local extremum of psi rather than sweep
 * past it.
 *
 * IT IS A PROPERTY OF THE RULE AND NOT OF THE PROBLEM, which is what makes it
 * worth asserting. An earlier version of the fill took a fixed number of RINGS
 * around the interior instead of sharing the band out, and on this same
 * experiment its column read 1.68 and then 1.20 against the control's 3.99 and
 * 4.00 -- settling on a floor at 1.6e-04 of int |F|, which is a jump. Rings
 * transfer whole lobes; a watershed transfers one element at a time.
 *
 * The integrand is `int |F|` over the confined support, which is what the
 * residual's source term is built from and is a scalar -- so the experiment is
 * PlasmaEdgeConvergence's, on the quantity XP-1 changes.
 */
BOOST_AUTO_TEST_CASE( theConnectivityChangeIsNotAJumpAtTheSizeThatMatters )
{
	int const order = 2;
	int const n = 24;

	auto pPrime = std::make_shared<PowerProfile const>( 0.6, 1 );
	auto ggPrime = std::make_shared<PowerProfile const>( 0.05, 1 );

	HalfDisc d = makeHalfDisc( n );
	meq::ExteriorDtN const dtn( 0.0, halfDiscGamma, 4 );
	mfem::ConstantCoefficient zero( 0.0 );
	mfem::FunctionCoefficient guess( [ ]( mfem::Vector const &x )
	{
		double const dr = x( 0 ) - 0.75;
		double const dz = x( 1 );
		double const t = 1.0 - ( dr*dr + dz*dz )/( 0.40*0.40 );
		return t > 0.0 ? 0.1*t : 0.0;
	} );

	meq::NormalisedMHDSource source( pPrime, ggPrime, 0.1, 1.0 );
	GradShafranovSolver solver( *d.sub, order );
	solver.setInitialGuess( guess );
	solver.setNewtonControl( 1.0e-9,
		                  1.0e-12, 150 );
	solver.setSource( source, 0.1 );
	solver.setBoundaryData( zero );
	solver.setExtension( *d.path, d.gammaHMarker );
	solver.setExteriorCoupling( dtn );
	solver.solve();

	double const psiAxis = solver.psiAxis();
	source.setPlasmaSupport( true );

	// The potential block alone, which refreshPlasmaComponent() accepts beside
	// the full NPC unknown -- it is the only block the fill reads.
	mfem::Vector const state( solver.potential() );

	/*
	 * `int |F|` over the confined support, as a function of psi_bnd.
	 *
	 * The element loop and the quadrature are meq::SourceIntegrator's own, so
	 * this is the residual's source term summed rather than a proxy for it, and
	 * the two connectivity settings differ in nothing but the mask.
	 */
	auto sourceMass = [ & ]( double psiBnd, bool connected )
	{
		source.setNormalisation( psiAxis, psiBnd );
		solver.setPlasmaConnectivity( connected
			? GradShafranovSolver::PlasmaConnectivity::Component
			: GradShafranovSolver::PlasmaConnectivity::Pointwise );
		solver.refreshPlasmaComponent( state );

		mfem::GridFunction const &potential = solver.potential();
		mfem::FiniteElementSpace const &space = *potential.FESpace();
		mfem::Mesh &mesh = *space.GetMesh();

		double total = 0.0;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			if ( !solver.elementInPlasma( e ) )
				continue;

			mfem::FiniteElement const &el = *space.GetFE( e );
			mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( e, &transformation );
			mfem::IntegrationRule const &rule =
				mfem::IntRules.Get( el.GetGeomType(), 2*el.GetOrder() + 4 );

			for ( int i = 0; i < rule.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &ip = rule.IntPoint( i );
				transformation.SetIntPoint( &ip );
				mfem::Vector point;
				transformation.Transform( ip, point );
				double const psi = potential.GetValue( e, ip );
				total += ip.weight*transformation.Weight()
				         *std::abs( source.f( point( 0 ), point( 1 ), psi ) );
			}
		}
		return total;
	};

	// A window of psi_bnd wide enough that the level sweeps across the lobes.
	double const lower = 0.0;
	double const upper = 0.5*psiAxis;

	std::printf( "\n  IS A CONNECTIVITY CHANGE A JUMP? SLIDE psi_bnd AND REFINE "
	             "THE SAMPLING\n" );
	std::printf( "    the largest step between neighbouring samples, and the "
	             "factor it falls by\n" );
	std::printf( "    %-24s %14s %14s %8s %14s %8s\n", "support",
	             "401 samples", "1601", "x", "6401", "x" );

	double worstConnected[ 3 ] = { 0.0, 0.0, 0.0 };
	double worstPointwise[ 3 ] = { 0.0, 0.0, 0.0 };
	double scale = 0.0;

	int samples = 401;
	for ( int level = 0; level < 3; ++level )
	{
		double previousConnected = sourceMass( lower, true );
		double previousPointwise = sourceMass( lower, false );
		scale = std::max( scale, previousPointwise );

		for ( int i = 1; i <= samples; ++i )
		{
			double const psiBnd = lower + ( upper - lower )*i/samples;
			double const connected = sourceMass( psiBnd, true );
			double const pointwise = sourceMass( psiBnd, false );

			worstConnected[ level ] = std::max(
				worstConnected[ level ], std::abs( connected - previousConnected ) );
			worstPointwise[ level ] = std::max(
				worstPointwise[ level ], std::abs( pointwise - previousPointwise ) );

			previousConnected = connected;
			previousPointwise = pointwise;
			scale = std::max( scale, pointwise );
		}
		samples *= 4;
	}

	std::printf( "    %-24s %14.4e %14.4e %8.2f %14.4e %8.2f\n",
	             "pointwise Psi > 0", worstPointwise[ 0 ], worstPointwise[ 1 ],
	             worstPointwise[ 0 ]/worstPointwise[ 1 ], worstPointwise[ 2 ],
	             worstPointwise[ 1 ]/worstPointwise[ 2 ] );
	std::printf( "    %-24s %14.4e %14.4e %8.2f %14.4e %8.2f\n",
	             "connected component", worstConnected[ 0 ], worstConnected[ 1 ],
	             worstConnected[ 0 ]/worstConnected[ 1 ], worstConnected[ 2 ],
	             worstConnected[ 1 ]/worstConnected[ 2 ] );
	std::printf( "    int |F| itself is at most %.4e, so the connected column's "
	             "worst step is %.4f%% of it\n",
	             scale, 100.0*worstConnected[ 2 ]/scale );
	std::fflush( stdout );

	/*
	 * THE ANSWER: THE SHIPPED RULE IS AS CONTINUOUS AS THE POINTWISE ONE.
	 *
	 * The control quarters as the sampling is quartered, which is what a
	 * Lipschitz function does, and so does the connected column -- 3.94 and then
	 * 3.96 against 3.99 and 4.00. There is no floor to settle on, so on this
	 * configuration the connectivity test contributes no discontinuity that this
	 * experiment can see, and the fill may live inside the Newton loop rather
	 * than being frozen per solve and re-decided between them.
	 *
	 * That is not a proof that no configuration produces a jump. What is
	 * asserted is the property the shipped rule has to have: that the elements
	 * changing hands are the ones where the source is smallest, so that a
	 * connectivity change is a perturbation of the size of an element rather
	 * than the size of a lobe.
	 */
	bool const controlQuarters = worstPointwise[ 0 ] > 3.0*worstPointwise[ 1 ]
	                             && worstPointwise[ 1 ] > 3.0*worstPointwise[ 2 ];
	BOOST_TEST( controlQuarters,
	            "the pointwise column fell by "
	            << worstPointwise[ 0 ]/worstPointwise[ 1 ] << " and then "
	            << worstPointwise[ 1 ]/worstPointwise[ 2 ]
	            << " over quarterings of the sampling. It is supposed to fall by "
	            "four -- p' vanishes at the edge, so F -> 0 continuously as a "
	            "point crosses -- and if it does not then this experiment cannot "
	            "separate a jump from a slope and neither column means anything" );

	bool const connectedQuarters = worstConnected[ 0 ] > 3.0*worstConnected[ 1 ]
	                               && worstConnected[ 1 ] > 3.0*worstConnected[ 2 ];
	BOOST_TEST( connectedQuarters,
	            "the connected column fell by "
	            << worstConnected[ 0 ]/worstConnected[ 1 ] << " and then "
	            << worstConnected[ 1 ]/worstConnected[ 2 ]
	            << " where the control fell by four. A column that stops "
	            "shrinking is a JUMP, which is what a rule that transfers whole "
	            "lobes gives -- the ring-depth fill this replaced read 1.68 and "
	            "1.20 here. The watershed transfers one straddling element at a "
	            "time, where Psi is near zero and the profile with it, so if this "
	            "has started jumping the band is no longer what changes hands" );

	BOOST_TEST( worstConnected[ 2 ] < 1.0e-3*scale,
	            "the largest step from a connectivity change is "
	            << worstConnected[ 2 ] << " against an int |F| of " << scale
	            << ", which is " << 100.0*worstConnected[ 2 ]/scale << "%. A lobe "
	            "leaving the component takes its whole integral with it, so a "
	            "step that large means the fill is cutting the plasma rather "
	            "than trimming pockets off it -- and FB-4 measured what a "
	            "residual with an O( 1 ) discontinuity does to Newton" );

	/*
	 * WHAT THIS DOES NOT ESTABLISH, SAID HERE RATHER THAN LEFT TO BE ASSUMED.
	 *
	 * The natural next question is whether a CONFINED solve on this same
	 * half-disc converges with the fill live, and it cannot be answered on this
	 * fixture: run with ConfineToPlasma on, it reaches the iteration cap at
	 * 4.24e-02 with the connectivity test OFF and 6.11e-02 with it on. Neither
	 * converges, so the pair is not a measurement of what the fill costs -- it
	 * is a measurement of a configuration that does not converge confined, which
	 * CLAUDE.md already records for this geometry (the tabulated profile over
	 * [ 0, 1 ] "creeps at 0.99 a step", and ConfineToPlasma finds a different
	 * branch at four times the axis flux).
	 *
	 * So the end-to-end statement available today is the one
	 * theFillDoesNotMoveASingleLobeAnswer makes: on a confined solve whose
	 * converged support IS connected, the fill does not move the answer -- bit
	 * for bit in both formats on a route whose support stays one piece -- and
	 * theFillReachesTheSameRootAcrossASplitSupport adds that it reaches the
	 * same root on a route whose support splits. A confined solve that
	 * converges AND whose converged support is
	 * disconnected is what would close the gap, and MEQ has no such case; the
	 * two properties have never yet been met together.
	 */
}


/*
 * THE CONTROL, AND WITHOUT IT EVERY CASE ABOVE IS COMPATIBLE WITH A FILL THAT
 * QUIETLY PERTURBS THE ANSWER.
 *
 * Two halves, and they are different statements.
 *
 *   AN UNCONFINED SOLVE MUST NOT SEE THE FILL AT ALL. With
 *   setPlasmaSupport() off there is no moving support, no mask is built, no
 *   adjacency is even computed, and every existing solve in this tree is
 *   untouched by XP-1 existing.
 *
 *   AND A CONFINED SOLVE WHOSE CONVERGED SUPPORT IS CONNECTED MUST REACH THE
 *   SAME ANSWER IN NO MORE STEPS. That is the sharper half, and it is a
 *   TOLERANCE rather than a bit: the fill refreshes before every residual, so
 *   at an intermediate iterate -- where psi is still a long way from the
 *   answer -- the level really can fragment and the fill really can drop a
 *   piece. The two runs then take different routes to the same root. What must
 *   not happen is that the route costs anything.
 *
 * The unconfined half IS bit for bit, and has to be: setPlasmaSupport() is off
 * there, so no mask is ever built and the assembly takes the identical branch.
 * A tolerance on that one would let a real perturbation through.
 */
BOOST_AUTO_TEST_CASE( theFillDoesNotMoveASingleLobeAnswer )
{
	int const order = 2;

	/*
	 * gg' = 0 HERE, WHERE EVERY OTHER CASE IN THIS FILE USES 0.05, AND IT IS A
	 * PHYSICS CHANGE RATHER THAN A TUNING ONE.
	 *
	 * This domain reaches R = 0, and F( 0, z, . ) is gg' and nothing else --
	 * p' is killed by its own R^2. So a non-zero gg' is a toroidal current
	 * density diverging like 1/R on the symmetry axis, which
	 * GradShafranovSolver::checkAxisSource() is the guard for and
	 * docs/free_boundary.rst, The domain reaches the axis, is the account of. With gg' = 0 the
	 * axis carries no current, which is what a plasma reaching R = 0 must
	 * satisfy -- a levitated dipole and a magnetic mirror both do, and both
	 * have no toroidal field for exactly this reason.
	 *
	 * THIS CASE IS A CONTROL ABOUT THE FILL AND NOT ABOUT FREE BOUNDARY, so it
	 * needs a solve whose support is connected and nothing more; it does not
	 * need to be a machine. The cases above keep gg' = 0.05 deliberately,
	 * because what they measure is connectivity on the fixture as it was
	 * published.
	 */
	auto pPrime = std::make_shared<PowerProfile const>( 0.6, 1 );
	auto ggPrime = std::make_shared<PowerProfile const>( 0.0, 1 );
	mfem::ConstantCoefficient zero( 0.0 );

	struct Result
	{
		double axis = 0.0;
		int iterations = 0;
		int candidates = 0;
		int reached = 0;
		int components = 0;
		std::vector<double> potential;
	};

	auto worstDifference = [ ]( Result const &a, Result const &b )
	{
		double worst = 0.0;
		BOOST_TEST_REQUIRE( a.potential.size() == b.potential.size() );
		for ( std::size_t i = 0; i < a.potential.size(); ++i )
			worst = std::max( worst,
			                  std::abs( a.potential[ i ] - b.potential[ i ] ) );
		return worst;
	};

	std::printf( "\n  THE CONTROL: THE FILL MUST NOT MOVE AN ANSWER IT DOES NOT "
	             "SEPARATE\n" );

	/*
	 * HALF ONE: the half-disc of the cases above, UNCONFINED.
	 */
	{
		HalfDisc d = makeHalfDisc( 24 );
		meq::ExteriorDtN const dtn( 0.0, halfDiscGamma, 4 );
		mfem::FunctionCoefficient guess( [ ]( mfem::Vector const &x )
		{
			double const dr = x( 0 ) - 0.75;
			double const dz = x( 1 );
			double const t = 1.0 - ( dr*dr + dz*dz )/( 0.40*0.40 );
			return t > 0.0 ? 0.1*t : 0.0;
		} );

		auto run = [ & ]( GradShafranovSolver::PlasmaConnectivity choice )
		{
			meq::NormalisedMHDSource source( pPrime, ggPrime, 0.1, 1.0 );
			GradShafranovSolver solver( *d.sub, order );
			solver.setPlasmaConnectivity( choice );
			solver.setInitialGuess( guess );
			solver.setNewtonControl( 1.0e-9,
		                  1.0e-12, 150 );
			solver.setSource( source, 0.1 );
			solver.setBoundaryData( zero );
			solver.setExtension( *d.path, d.gammaHMarker );
			solver.setExteriorCoupling( dtn );
			// The two connectivities compared to the bit: PARDISO's
			// reproducible mode, since threaded its bits move from run to run
			// (ReproducibleTrace.hpp).
			solver.setTraceSolverReproducible( meq::tests::reproducibleTraceThreads );
			solver.solve();

			Result out;
			out.axis = solver.psiAxis();
			out.iterations = solver.newtonIterations();
			mfem::GridFunction const &potential = solver.potential();
			out.potential.assign( potential.GetData(),
			                      potential.GetData() + potential.Size() );
			return out;
		};

		Result const pointwise =
			run( GradShafranovSolver::PlasmaConnectivity::Pointwise );
		Result const component =
			run( GradShafranovSolver::PlasmaConnectivity::Component );
		double const worst = worstDifference( pointwise, component );

		std::printf( "    UNCONFINED half-disc, %zu dofs\n",
		             pointwise.potential.size() );
		std::printf( "      pointwise  psi_ax %.9e  newton %d\n",
		             pointwise.axis, pointwise.iterations );
		std::printf( "      component  psi_ax %.9e  newton %d\n",
		             component.axis, component.iterations );
		std::printf( "      worst difference in psi_h: %.3e\n", worst );

		BOOST_TEST( worst == 0.0,
		            "switching PlasmaConnectivity moved an UNCONFINED solve by "
		            << worst << ". The fill is inert unless setPlasmaSupport() "
		            "is on, so this is the connectivity test reaching a solve "
		            "that never asked for it" );
		BOOST_TEST( pointwise.iterations == component.iterations );
		BOOST_TEST( pointwise.axis == component.axis );
	}

	/*
	 * HALF TWO: a CONFINED solve on a fitted rectangle, where the support is one
	 * lobe by construction.
	 *
	 * psi = 0 on the whole boundary and F > 0 inside, so psi > 0 = psi_bnd
	 * throughout the interior and `{ Psi > 0 }` is the domain itself. The fill
	 * therefore reaches every candidate element and holds() is true everywhere
	 * it was true before -- which is exactly the configuration in which a
	 * perturbation would be a defect rather than a difference.
	 */
	{
		mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
			16, 16, mfem::Element::TRIANGLE, false, 0.8, 1.6 );
		for ( int v = 0; v < mesh.GetNV(); ++v )
		{
			mesh.GetVertex( v )[ 0 ] += 0.6;
			mesh.GetVertex( v )[ 1 ] -= 0.8;
		}

		/*
		 * STARTED AT psi_ax = 0.2, ABOVE THE ROOT'S 0.178, SO THAT THE SUPPORT
		 * NEVER SPLITS ON THE WAY -- AND THAT IS THE POINT OF THIS HALF, NOT A
		 * CONVENIENCE. This is the control: the fill must not move an answer
		 * it does not separate, and the question is only fair on a route along
		 * which it separates nothing. From 0.2 the field block is definite at
		 * the first step, both formats take one route, and `{ Psi > 0 }` is
		 * one piece at every evaluation.
		 *
		 * From 0.1, which this half used to start at, it is not. The first
		 * bordered step's corner `1 - b . z` is -0.12 in single and -0.14 in
		 * double -- b . z differs by 1.7% at one dof, and the corner turns that
		 * into 15% in d psi_ax -- so the two formats part at the first step,
		 * and single's route then splits the support into up to three pieces
		 * while double's never does. A route that splits is a different
		 * question, and theFillReachesTheSameRootAcrossASplitSupport asks it on
		 * purpose, from a start that splits in both formats.
		 *
		 * Measured from 0.2: 5 steps in single on both MKLs at
		 * `MKL_NUM_THREADS` 1, 2 and 4, and 6 in double, with the two
		 * connectivity choices bit-identical in every one.
		 */
		double const start = 0.2;
		mfem::FunctionCoefficient guess( [ start ]( mfem::Vector const &x )
		{
			double const dr = x( 0 ) - 1.0;
			double const dz = x( 1 );
			double const t = 1.0 - ( dr*dr + dz*dz )/( 0.40*0.40 );
			return t > 0.0 ? start*t : 0.0;
		} );

		auto run = [ & ]( GradShafranovSolver::PlasmaConnectivity choice )
		{
			meq::NormalisedMHDSource source( pPrime, ggPrime, start, 1.0 );
			source.setPlasmaSupport( true );

			GradShafranovSolver solver( mesh, order );
			solver.setPlasmaConnectivity( choice );
			solver.setInitialGuess( guess );
			solver.setNewtonControl( 1.0e-9,
		                  1.0e-12, 60 );
			solver.setSource( source, start );
			solver.setBoundaryData( zero );

			/*
			 * NO SKIP, IN EITHER FORMAT. This half used to skip in single when
			 * the solve threw, on M-186's plateau: it did not converge in 60 at
			 * `MKL_NUM_THREADS` 1 and 2, or took 16 steps where pointwise took
			 * 10, the residual sitting at 1.1e-05 against a target of 1.19e-06.
			 * That was the bordered elimination's shelf, which
			 * theBorderedNewtonHasNoShelfOnTheConfinedEigenproblem names and
			 * GradShafranovSolver::setBorderFolding() removes -- never the
			 * fill, whose support held all 512 elements for the whole of the
			 * plateau. A solve that does not converge now is a failure.
			 */
			solver.solve();

			Result out;
			out.axis = solver.psiAxis();
			out.iterations = solver.newtonIterations();
			out.candidates = solver.plasmaCandidateElements();
			out.reached = solver.plasmaComponentElements();
			out.components = solver.plasmaComponentCount();
			mfem::GridFunction const &potential = solver.potential();
			out.potential.assign( potential.GetData(),
			                      potential.GetData() + potential.Size() );
			return out;
		};

		Result const pointwise =
			run( GradShafranovSolver::PlasmaConnectivity::Pointwise );
		Result const component =
			run( GradShafranovSolver::PlasmaConnectivity::Component );
		double const worst = worstDifference( pointwise, component );

		std::printf( "    CONFINED fitted rectangle, %d elements, %zu dofs\n",
		             mesh.GetNE(), pointwise.potential.size() );
		std::printf( "      pointwise  psi_ax %.9e  newton %d\n",
		             pointwise.axis, pointwise.iterations );
		std::printf( "      component  psi_ax %.9e  newton %d   "
		             "%d component( s ), %d of %d elements\n",
		             component.axis, component.iterations, component.components,
		             component.reached, component.candidates );
		std::printf( "      worst difference in psi_h: %.3e\n", worst );
		std::fflush( stdout );

		// THE FILL RAN AND REACHED EVERYTHING, which is what makes the
		// bit-identity below a statement about the fill rather than about a
		// branch that was never taken.
		BOOST_TEST( component.candidates > 0,
		            "the confined solve has no candidate elements at all, so the "
		            "support test is not on and this half measures nothing" );
		BOOST_TEST( component.components == 1,
		            "the confined support has " << component.components
		            << " components on a fitted rectangle where psi = 0 on the "
		            "whole boundary and F > 0 inside. It is supposed to be one "
		            "lobe by construction, so this is not the control it claims "
		            "to be" );
		BOOST_TEST( component.reached == component.candidates,
		            "the fill reached " << component.reached << " of "
		            << component.candidates << " candidates on a single-lobe "
		            "support, so it dropped elements it had no reason to" );

		/*
		 * AND THE ANSWER DID NOT MOVE. On a route whose support is one piece
		 * at every evaluation the fill holds every element it is offered, the
		 * assembled systems are identical at every step, and the two choices
		 * are bit-identical -- measured so in every draw of both formats. The
		 * bound is floored at round-off on psi_ax anyway, because bit-identity
		 * across two code paths is a property of the build and not of the fill.
		 */
		BOOST_TEST( worst < meq::tests::scalarAgreementFloor( 1.0e-8, pointwise.axis ),
		            "the connectivity test moved a CONFINED single-lobe solve by "
		            << worst << ". The support never splits on this route, so the "
		            "two choices assemble the same system at every step" );
		BOOST_TEST( component.iterations <= pointwise.iterations,
		            "the confined solve took " << pointwise.iterations
		            << " Newton steps without the fill and "
		            << component.iterations << " with it, on a route whose "
		            "support is one piece throughout -- so the fill had nothing "
		            "to drop and cost steps anyway" );
		BOOST_TEST( std::abs( pointwise.axis - component.axis ) < 1.0e-8,
		            "psi_ax came out " << pointwise.axis << " without the fill "
		            "and " << component.axis << " with it" );
	}
}

/*
 * THE SAME ROOT ACROSS A SUPPORT THAT SPLITS ON THE WAY -- THE QUESTION
 * theFillDoesNotMoveASingleLobeAnswer DELIBERATELY DOES NOT ASK.
 *
 * The confined control's fixture again -- p' = 0.6 Psi, gg' = 0, psi = 0 on a
 * fitted rectangle, one lobe at the root by construction -- started from a
 * guess with a SECOND positive pocket, cut off from the main lobe by a band of
 * small negative flux. At the first evaluation `{ Psi > 0 }` is two pieces in
 * either format, so the fill drops the pocket where the pointwise support
 * switches the source on in it, and the two routes are on different problems
 * until the iterate has dissolved it.
 *
 * WHAT IS ASSERTED: that the split happens (the fill reports more than one
 * piece at some iterate), that both routes reach the same root to round-off,
 * and that neither crawls. What the fill COSTS is printed, and asserted only
 * as far as it was measured stable.
 *
 * Measured. The fill keeps 226 of 512 elements at the first iterate, in two
 * pieces, and 510 at the second, and the support is one piece of 512 from
 * the third on. Both routes then close with every step a full one:
 *
 *     single, MKL 2026.1 and 2026.2, MKL_NUM_THREADS 1, 2, 4
 *         5 steps each route in all six; psi_ax 1.4e-09 to 6.5e-09 apart,
 *         psi_h 1.6e-07 to 2.2e-07
 *     double, both MKLs
 *         6 steps each route; psi_ax 2.8e-17 apart, psi_h 3.9e-13
 *
 * So the cost is zero steps on every draw, and that is stable enough to
 * assert: the fill may not cost a step here. The crawl bound is 8 against
 * the measured 5 and 6 -- two steps of room, where a crawl is tens.
 */
BOOST_AUTO_TEST_CASE( theFillReachesTheSameRootAcrossASplitSupport )
{
	int const order = 2;
	double const start = 0.2;

	auto pPrime = std::make_shared<PowerProfile const>( 0.6, 1 );
	auto ggPrime = std::make_shared<PowerProfile const>( 0.0, 1 );
	mfem::ConstantCoefficient zero( 0.0 );

	mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
		16, 16, mfem::Element::TRIANGLE, false, 0.8, 1.6 );
	for ( int v = 0; v < mesh.GetNV(); ++v )
	{
		mesh.GetVertex( v )[ 0 ] += 0.6;
		mesh.GetVertex( v )[ 1 ] -= 0.8;
	}

	// The main lobe, a pocket three elements clear of it, and a moat of
	// small negative flux between them and everywhere else.
	mfem::FunctionCoefficient guess( [ start ]( mfem::Vector const &x )
	{
		double const dr = x( 0 ) - 1.0;
		double const dz = x( 1 );
		double const t = 1.0 - ( dr*dr + dz*dz )/( 0.40*0.40 );
		if ( t > 0.0 )
			return start*t;
		double const pr = x( 0 ) - 1.20;
		double const pz = x( 1 ) - 0.62;
		double const tp = 1.0 - ( pr*pr + pz*pz )/( 0.10*0.10 );
		if ( tp > 0.0 )
			return 0.5*start*tp;
		return -0.05*start;
	} );

	struct Run
	{
		int iterations = 0;
		double axis = 0.0;
		std::vector<double> potential;
		std::vector<GradShafranovSolver::BorderStep> steps;
		int mostComponents = 0;
		int fewestElements = 0;
		int splitWithoutRing = 0;   ///< split iterates whose fill kept no band
	};

	auto run = [ & ]( GradShafranovSolver::PlasmaConnectivity choice )
	{
		meq::NormalisedMHDSource source( pPrime, ggPrime, start, 1.0 );
		source.setPlasmaSupport( true );

		GradShafranovSolver solver( mesh, order );
		solver.setPlasmaConnectivity( choice );
		solver.setInitialGuess( guess );
		solver.setNewtonControl( 1.0e-9,
		                         1.0e-12, 60 );
		solver.setSource( source, start );
		solver.setBoundaryData( zero );
		solver.solve();

		Run out;
		out.iterations = solver.newtonIterations();
		out.axis = solver.psiAxis();
		mfem::GridFunction const &potential = solver.potential();
		out.potential.assign( potential.GetData(),
		                      potential.GetData() + potential.Size() );
		out.steps = solver.borderSteps();
		out.fewestElements = mesh.GetNE();
		for ( auto const &step : out.steps )
		{
			out.mostComponents = std::max( out.mostComponents, step.supportComponents );
			if ( step.supportComponents > 0 )
				out.fewestElements = std::min( out.fewestElements, step.supportElements );
			if ( step.supportComponents >= 2 && step.supportRingElements == 0 )
				++out.splitWithoutRing;
		}
		return out;
	};

	auto print = [ & ]( char const *label, Run const &r )
	{
		std::printf( "    %-9s newton %2d  psi_ax %.9e\n", label, r.iterations, r.axis );
		std::printf( "      merit:     " );
		for ( auto const &step : r.steps )
			std::printf( " %.2e", step.norm );
		std::printf( "\n      damping:   " );
		for ( auto const &step : r.steps )
			std::printf( " %8.4g", step.damping );
		std::printf( "\n      pieces:    " );
		for ( auto const &step : r.steps )
			std::printf( " %8d", step.supportComponents );
		std::printf( "\n      elements:  " );
		for ( auto const &step : r.steps )
			std::printf( " %8d", step.supportElements );
		std::printf( "\n" );
	};

	std::printf( "\n  A SUPPORT THAT SPLITS ON THE WAY TO A ONE-LOBE ROOT\n" );
	Run const pointwise = run( GradShafranovSolver::PlasmaConnectivity::Pointwise );
	Run const component = run( GradShafranovSolver::PlasmaConnectivity::Component );
	print( "pointwise", pointwise );
	print( "component", component );

	double worst = 0.0;
	BOOST_TEST_REQUIRE( pointwise.potential.size() == component.potential.size() );
	for ( std::size_t i = 0; i < pointwise.potential.size(); ++i )
		worst = std::max( worst, std::abs( pointwise.potential[ i ] - component.potential[ i ] ) );
	std::printf( "    the fill's cost: %d Newton steps against %d; psi_ax %.3e apart, "
	             "worst psi_h %.3e; at most %d pieces, as few as %d elements kept\n",
	             component.iterations, pointwise.iterations,
	             std::abs( pointwise.axis - component.axis ), worst,
	             component.mostComponents, component.fewestElements );
	std::fflush( stdout );

	// THE SPLIT HAPPENED, or nothing below is about a split.
	BOOST_TEST( component.mostComponents >= 2,
	            "the fill never saw more than " << component.mostComponents
	            << " piece( s ) on this route, so the guess's pocket did not "
	            "separate and this case is the control over again" );
	// AND WHILE IT IS SPLIT, THE FILL KEEPS ITS COMPONENT'S STRADDLING BAND.
	// The root is one lobe, so a fill that kept only the interior on a split
	// iterate reaches the same answer in the same steps -- measured, 6 against
	// 6 and psi_h 7e-11 -- and only the band count at those iterates can see it.
	BOOST_TEST( component.splitWithoutRing == 0,
	            component.splitWithoutRing << " split iterates kept no straddling "
	            "band: the fill dropped the elements the watershed gives the "
	            "plasma's component" );
	BOOST_TEST( component.fewestElements < mesh.GetNE(),
	            "the fill kept every element at every iterate, so it dropped "
	            "nothing and the two routes were never on different problems" );

	// THE SAME ROOT. At convergence the support is one piece on both routes,
	// so the two are converged solutions of one discrete system.
	BOOST_TEST( std::abs( pointwise.axis - component.axis )
	                <= meq::tests::scalarAgreementFloor( 1.0e-10, pointwise.axis ),
	            "psi_ax came out " << pointwise.axis << " pointwise and "
	            << component.axis << " with the fill, on a root whose support "
	            "is one piece" );
	BOOST_TEST( worst <= meq::tests::scalarAgreementFloor( 1.0e-10, pointwise.axis ),
	            "the fill moved psi_h by " << worst << " across a split it "
	            "should only have changed the route through" );

	// AND NEITHER ROUTE CRAWLS.
	int const crawlBound = 8;
	BOOST_TEST( pointwise.iterations <= crawlBound,
	            "the pointwise route took " << pointwise.iterations
	            << " Newton steps against a bound of " << crawlBound
	            << " (measured 5 in single, 6 in double). A Newton that crawls "
	               "and then converges is a defect report, not a pass" );
	BOOST_TEST( component.iterations <= crawlBound,
	            "the fill's route took " << component.iterations
	            << " Newton steps against a bound of " << crawlBound
	            << " (measured 5 in single, 6 in double) across a support that "
	               "split. A Newton that crawls and then converges is a defect "
	               "report, not a pass" );

	// AND THE FILL COSTS NOTHING HERE, which is what was measured on every
	// draw of both formats.
	BOOST_TEST( component.iterations <= pointwise.iterations,
	            "the fill's route took " << component.iterations
	            << " Newton steps against the pointwise route's "
	            << pointwise.iterations << ". The support splits at the first "
	               "two iterates and re-joins at the third, and on every measured "
	               "draw of both formats that cost nothing" );
}
/*
 * THE CONFINED CONTROL IS AN EIGENPROBLEM, AND ON ONE THE BORDERED NEWTON HAD A
 * SHELF ABOVE ITS OWN TARGET IN SINGLE PRECISION.
 *
 * theFillDoesNotMoveASingleLobeAnswer's half two is p' = 0.6 Psi, gg' = 0 and
 * psi = 0 on a fitted rectangle. Psi = psi/psi_ax there, so F is LINEAR in psi
 * at fixed psi_ax and R( t psi ) = t R( psi ): by Euler, J psi = R exactly. The
 * bordered elimination's `y = J^-1 R` is then the iterate itself, J is singular
 * at the root, and the step is the difference of two iterate-sized vectors --
 * so the residual after a step is the solves' backward error on |psi| and not
 * on the step. GradShafranovSolver::setBorderFolding() has the measurements and
 * the repair.
 *
 * WHAT THIS ASSERTS IS THE BEHAVIOUR, NOT THE MECHANISM: that the terminal
 * phase is a Newton one. Once the field residual is under 1e-2 of the first
 * iterate's, every step is a full step and lands at or below the larger of a
 * thirtieth of where it started and a tenth of the absolute target. A shelf
 * fails it -- the step that reaches 1.1e-05 in single starts from 1.15e-05
 * or from 2e-04 and cannot leave it by a factor of thirty -- and quadratic
 * convergence clears it by orders of magnitude until it meets the format's
 * floor, which the target term is there to allow.
 *
 * STARTED AT psi_ax = 0.2, ABOVE THE ROOT'S 0.178, and that is deliberate
 * rather than convenient. The field block is then definite at the first step
 * and the route is one route in both formats, so what is measured is the
 * terminal phase and nothing upstream of it. From the control's own 0.1 the
 * first step is ill conditioned and the single and double routes part there;
 * theFillDoesNotMoveASingleLobeAnswer records what that does. The shipped
 * solve is run from there too, once, because that is where single shows
 * whether kappa is above the fold's low edge (M-311a).
 *
 * Measured, single, MKL 2026.2 at MKL_NUM_THREADS 1, 2 and 4, as the worst of
 * ( landing / bound ) over the terminal steps:
 *
 *     folded (the default)          0.648 to 0.654   5 steps
 *     unfolded                      9.4 to 10.1      6 steps
 *     folded, from psi_ax = 0.1     0.642 to 0.644   9 to 12 steps
 *
 * the folded landings being the format's floor, 7.7e-08, against a tenth of
 * the target; and in double 0.002 folded and 0.030 to 0.032 unfolded, 6
 * steps each, because the shelf there is under every target. It is THERE,
 * and the same mechanism: the unfolded double solve ends at a field residual
 * of 2.09e-14 and the folded one at 1.45e-16. So in double the case checks the fold is exact algebra
 * rather than that it is needed -- the same answer, psi_ax equal to the bit
 * and psi_h to 3.0e-14, no more steps, and a fold that actually engaged.
 *
 * THE WINDOW IS 1e-2 AND NOT 1e-3 BECAUSE A SOLVE MAY STOP AT ITS TARGET
 * BEFORE A STEP STARTS UNDER 1e-3. Under MEQ_TEST_DEVICE in single the folded
 * step from 2.07e-04 lands at 1.1e-06 with the axis constraint at 4e-07, so
 * the merit meets the 1.19e-06 target in 4 steps and no step had started
 * under 3.8e-05; on the host the same step leaves the constraint at 2e-05 and
 * takes a fifth. The step from 2e-04 discriminates as well: unfolded it lands
 * 1.7 times over its bound in single, folded 0.16. And for the same reason
 * the two answers are held to four times the target rather than to
 * round-off: each may stop anywhere under it, and on the device in single
 * they end 1.6e-06 apart in psi_h.
 */
BOOST_AUTO_TEST_CASE( theBorderedNewtonHasNoShelfOnTheConfinedEigenproblem )
{
	int const order = 2;
	double const start = 0.2;

	// Under MEQ_TEST_DEVICE the same profiles in the kinds the device
	// integrand has a POD form for: a Hermite spline is exact on a linear
	// p', and its knots span every Psi an iterate reaches. PowerProfile has
	// no POD form, so it would leave the solve on the element loop.
	std::shared_ptr<meq::Profile const> pPrime =
		std::make_shared<PowerProfile const>( 0.6, 1 );
	std::shared_ptr<meq::Profile const> ggPrime =
		std::make_shared<PowerProfile const>( 0.0, 1 );
	if ( requestedDevice() != nullptr )
	{
		std::vector<meq::Knot> knots;
		for ( double psi : { -1.0, 0.0, 1.0, 2.0 } )
			knots.push_back( meq::Knot{ psi, 0.6*psi, 0.6 } );
		pPrime = std::make_shared<meq::SplineProfile const>( knots );
		ggPrime = std::make_shared<meq::ConstantProfile const>( 0.0 );
	}
	mfem::ConstantCoefficient zero( 0.0 );

	mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
		16, 16, mfem::Element::TRIANGLE, false, 0.8, 1.6 );
	for ( int v = 0; v < mesh.GetNV(); ++v )
	{
		mesh.GetVertex( v )[ 0 ] += 0.6;
		mesh.GetVertex( v )[ 1 ] -= 0.8;
	}

	double const absoluteTarget = meq::newtonTolerance( 1.0e-12 );

	struct Run
	{
		bool folding = false;
		int iterations = 0;
		double axis = 0.0;
		/// |x|, the whole iterate ( q, psi, psihat ) at the answer.
		double stateNorm = 0.0;
		std::vector<double> potential;
		std::vector<GradShafranovSolver::BorderStep> steps;
		bool deviceIntegrand = false;
	};

	// -1 is the solver's own default, which is the configuration that ships.
	// The envelope row puts a half of the axis row on the flux dofs, which is
	// what the fold carries as its second border unknown; the default row has
	// none, so without this the 2 x 2's second row would never be exercised.
	auto run = [ & ]( int folding, bool envelope, double from )
	{
		mfem::FunctionCoefficient guess( [ from ]( mfem::Vector const &x )
		{
			double const dr = x( 0 ) - 1.0;
			double const dz = x( 1 );
			double const t = 1.0 - ( dr*dr + dz*dz )/( 0.40*0.40 );
			return t > 0.0 ? from*t : 0.0;
		} );
		meq::NormalisedMHDSource source( pPrime, ggPrime, from, 1.0 );
		source.setPlasmaSupport( true );

		GradShafranovSolver solver( mesh, order );
		if ( folding >= 0 )
			solver.setBorderFolding( folding == 1 );
		if ( envelope )
			solver.setAxisRow( GradShafranovSolver::AxisRow::WithEnvelope );
		solver.setInitialGuess( guess );
		solver.setNewtonControl( 1.0e-9,
		                         absoluteTarget, 60 );
		solver.setSource( source, from );
		solver.setBoundaryData( zero );
		solver.solve();

		Run out;
		out.folding = solver.borderFolding();
		out.iterations = solver.newtonIterations();
		out.axis = solver.psiAxis();
		out.stateNorm = solver.state().Norml2();
		mfem::GridFunction const &potential = solver.potential();
		auto const *const values = potential.HostRead();
		out.potential.assign( values, values + potential.Size() );
		out.steps = solver.borderSteps();
		out.deviceIntegrand = solver.deviceIntegrandTaken();
		return out;
	};

	/// The terminal phase: the worst ( landing / bound ) over the steps taken
	/// from under 1e-3 of the first iterate's field residual, and how many of
	/// them were damped.
	struct Tail
	{
		double worst = 0.0;
		int counted = 0;
		int damped = 0;
	};
	double const terminalWindow = 1.0e-2;
	auto terminal = [ & ]( Run const &r )
	{
		Tail t;
		if ( r.steps.empty() )
			return t;
		double const first = r.steps.front().fieldNorm;
		for ( std::size_t k = 0; k + 1 < r.steps.size(); ++k )
		{
			if ( !( r.steps[ k ].fieldNorm < terminalWindow*first ) )
				continue;
			double const bound = std::max( r.steps[ k ].fieldNorm/30.0,
			                               absoluteTarget/10.0 );
			t.worst = std::max( t.worst, r.steps[ k + 1 ].fieldNorm/bound );
			++t.counted;
			if ( r.steps[ k ].damping != 1.0 )
				++t.damped;
		}
		return t;
	};

	auto print = [ & ]( char const *label, Run const &r, Tail const &t )
	{
		std::printf( "    %-9s folding %d  newton %2d  psi_ax %.9e  terminal steps %d, "
		             "worst landing/bound %.3f, damped %d\n",
		             label, r.folding ? 1 : 0, r.iterations, r.axis, t.counted,
		             t.worst, t.damped );
		std::printf( "      field:" );
		for ( auto const &step : r.steps )
			std::printf( " %.2e", step.fieldNorm );
		std::printf( "\n      rho:  " );
		for ( auto const &step : r.steps )
			std::printf( " %.3f", step.foldRho );
		std::printf( "\n" );
	};

	std::printf( "\n  THE CONFINED EIGENPROBLEM'S TERMINAL PHASE, psi_ax started at %.2f\n",
	             start );

	Run const shipped = run( -1, false, start );
	Run const other = run( shipped.folding ? 0 : 1, false, start );
	Run const &folded = shipped.folding ? shipped : other;
	Run const &unfolded = shipped.folding ? other : shipped;
	Tail const shippedTail = terminal( shipped );
	Tail const foldedTail = terminal( folded );
	Tail const unfoldedTail = terminal( unfolded );

	print( "folded", folded, foldedTail );
	print( "unfolded", unfolded, unfoldedTail );

	// UNDER A DEVICE, ON THE ROUTE IT IS RUN FOR. Without the device
	// integrand the solve is the host's element loop on device memory, and a
	// green here would say nothing about the batched route.
	//
	// ON A BUILD WITH NO DEVICE KERNELS THE INTEGRAND CANNOT BE TAKEN: MEQ's
	// device files are host stubs there, so the run is the host's element loop
	// under the Device's memory semantics -- which is still worth running, since
	// it is the only arm that takes the host fallbacks under a Device -- and
	// only the route claim is skipped, loudly.
	if ( char const *const device = requestedDevice() )
	{
		std::printf( "    device %s: device integrand %s\n", device,
		             shipped.deviceIntegrand ? "yes" : "NO" );
		if ( !meq::deviceKernelsBuilt() )
			std::printf( "    device %s: the device-integrand claim is SKIPPED "
			             "-- this build has no device kernels (MEQ's *Device.cpp "
			             "files are host stubs without CUDA)\n", device );
		else
		{
			BOOST_TEST( ( shipped.deviceIntegrand && folded.deviceIntegrand ),
			            "MEQ_TEST_DEVICE=" << device << " is set and the solve "
			            "did not take the device integrand, so the batched "
			            "NPCGradient() route this run exists for was not "
			            "exercised" );
		}
	}

	double worst = 0.0;
	BOOST_TEST_REQUIRE( folded.potential.size() == unfolded.potential.size() );
	for ( std::size_t i = 0; i < folded.potential.size(); ++i )
		worst = std::max( worst, std::abs( folded.potential[ i ] - unfolded.potential[ i ] ) );
	std::printf( "    folded against unfolded: psi_ax %.3e apart, worst psi_h %.3e\n",
	             std::abs( folded.axis - unfolded.axis ), worst );
	std::fflush( stdout );

	// THE CONFIGURATION THAT SHIPS, in this build's format. Counted steps
	// first, so that a history which never reaches the terminal phase cannot
	// pass by having nothing to check.
	BOOST_TEST( shippedTail.counted >= 1,
	            "the shipped solve never brought its field residual under 1e-3 "
	            "of its first, so its terminal phase was not measured" );
	BOOST_TEST( shippedTail.worst <= 1.0,
	            "a terminal step of the shipped bordered Newton landed "
	            << shippedTail.worst << " times above max( 1/30 of where it "
	            "started, a tenth of the target ). On this problem that is the "
	            "elimination's shelf: J psi = R, so y = J^-1 R is the iterate and "
	            "the step inherits the solves' backward error on |psi|. "
	            "GradShafranovSolver::setBorderFolding() is the repair, and is "
	            "on by default" );
	BOOST_TEST( shippedTail.damped == 0,
	            shippedTail.damped << " terminal steps of the shipped solve were "
	            "damped. A line search cutting a step this close to the root is "
	            "a Newton direction that is wrong, which is a crawl" );

	// AND THE FOLDED SOLVE AS SUCH, whatever the default: the shipped run is
	// it today, and this is what holds if the default ever moves.
	BOOST_TEST( foldedTail.counted >= 1 );
	BOOST_TEST( foldedTail.worst <= 1.0,
	            "a terminal step of the FOLDED bordered Newton landed "
	            << foldedTail.worst << " times above its bound, so the fold is "
	            "not removing the shelf it exists for" );
	BOOST_TEST( foldedTail.damped == 0 );

	// THE FOLD IS A ROW OPERATION ON THE NEWTON SYSTEM, NOT A NEW PROBLEM:
	// the same answer to the solves' targets and never more steps.
	double const answerBound =
		std::max( meq::tests::scalarAgreementFloor( 1.0e-12, unfolded.axis ),
		          4.0*absoluteTarget );
	BOOST_TEST( std::abs( folded.axis - unfolded.axis ) <= answerBound,
	            "psi_ax came out " << folded.axis << " folded and "
	            << unfolded.axis << " unfolded. The fold adds a multiple of the "
	            "border row to one field row and the same multiple to the "
	            "right-hand side, so it cannot move the root" );
	BOOST_TEST( worst <= answerBound,
	            "folding moved psi_h by " << worst );
	BOOST_TEST( folded.iterations <= unfolded.iterations,
	            "the folded solve took " << folded.iterations
	            << " Newton steps against the unfolded one's "
	            << unfolded.iterations );

	/*
	 * kappa CLEARS SINGLE PRECISION'S LOW EDGE, ASKED IN EITHER FORMAT.
	 * setBorderFolding() derives it: a folded step keeps 1 - rho of the
	 * unfolded shelf S0 = 4.2 eps |x| (M-311a measures the 4.2 at n = 16, 32
	 * and 64), and the terminal bound wants what is kept under a thirtieth of
	 * where the step started. Evaluated with SINGLE's eps whatever this build's
	 * format, on the rho each terminal step actually measured, so a kappa that
	 * would leave the single shelf on is red in double too -- where the
	 * landings themselves cannot show it. Measured, as a fraction of the
	 * bound: the shipped kappa 3.2e-03 in double and 1.7e-03 in single; the
	 * reaction term alone, a thousand times smaller, 3.2 in double -- red --
	 * and 0.27 in single, whose terminal step here starts at 2e-04 and is
	 * not where its low edge shows. The start below is.
	 */
	double const singleShelf = 4.2*static_cast<double>( std::numeric_limits<float>::epsilon() )
	                           *shipped.stateNorm;
	double worstKept = 0.0;
	for ( std::size_t k = 0; k + 1 < shipped.steps.size(); ++k )
	{
		if ( !( shipped.steps[ k ].fieldNorm < terminalWindow*shipped.steps.front().fieldNorm ) )
			continue;
		worstKept = std::max( worstKept,
		                      std::abs( 1.0 - shipped.steps[ k ].foldRho )*singleShelf
		                      /( shipped.steps[ k ].fieldNorm/30.0 ) );
	}
	std::printf( "    single's shelf 4.2 eps_f |x| = %.3e; the fold keeps at worst %.3e "
	             "of a thirtieth of the terminal residual\n", singleShelf, worstKept );
	std::fflush( stdout );
	BOOST_TEST( worstKept <= 1.0,
	            "the fold keeps " << worstKept << " times a thirtieth of a terminal "
	            "residual of single precision's shelf: kappa is under the low edge "
	            "GradShafranovSolver::setBorderFolding() derives, so in single the "
	            "terminal phase is linear at S0/M rather than Newton's" );

	/*
	 * AND FROM THE CONTROL'S OWN ILL-CONDITIONED START, psi_ax = 0.1, which is
	 * where the low edge is seen in single: the early steps are damped and
	 * the terminal phase starts from residuals near the shelf. The reaction
	 * term alone lands 1.48 to 1.65 times over the bound there in single,
	 * every draw -- red; the shipped kappa 0.63 to 0.66, the format's floor
	 * against a tenth of the target (M-311a).
	 */
	Run const illConditioned = run( -1, false, 0.1 );
	Tail const illTail = terminal( illConditioned );
	print( "from 0.1", illConditioned, illTail );
	BOOST_TEST( illTail.counted >= 1 );
	BOOST_TEST( illTail.worst <= 1.0,
	            "from psi_ax = 0.1 a terminal step of the shipped bordered Newton "
	            "landed " << illTail.worst << " times above its bound: kappa is "
	            "under the low edge setBorderFolding() derives" );
	BOOST_TEST( illTail.damped == 0 );

	// AND IT ENGAGED: every step folded, and rho at the last one near 1,
	// which is the fold carrying a field block that has gone singular. A fold
	// that silently stopped applying would leave double's histories as they
	// are and could not be seen any other way there.
	bool everyStep = folded.steps.size() >= 2;
	for ( std::size_t k = 0; k + 1 < folded.steps.size(); ++k )
		everyStep = everyStep && folded.steps[ k ].folded;
	BOOST_TEST( everyStep,
	            "a step of the folded solve was not folded, on a problem whose "
	            "border is psi_ax alone on one element's row" );

	// AND THE FOLDED BLOCK WAS NEVER ITSELF NEAR SINGULAR. J'^-1 is J^-1
	// amplified by | 1 - rho |, so that is the number to bound; kappa's sign
	// is chosen from the previous step's rho to keep it near 1, and the first
	// step, which has no previous, is not held to it. Measured: at most 0.91
	// over the steps after the first, in both formats; with the sign held
	// fixed, one step at rho = -7.2, an amplification of 8.2.
	double worstAmplification = 0.0;
	for ( std::size_t k = 1; k + 1 < folded.steps.size(); ++k )
		worstAmplification = std::max( worstAmplification,
		                               std::abs( 1.0 - folded.steps[ k ].foldRho ) );
	BOOST_TEST( worstAmplification <= 2.0,
	            "a folded step's block amplified J^-1 by " << worstAmplification
	            << ": 1 + kappa b . J^-1 e_j came near zero, which is what "
	            "choosing kappa's sign from the previous rho is for" );
	BOOST_TEST_REQUIRE( folded.steps.size() >= 2 );
	BOOST_TEST( folded.steps[ folded.steps.size() - 2 ].foldRho > 0.9,
	            "rho at the last folded step is "
	            << folded.steps[ folded.steps.size() - 2 ].foldRho
	            << ". J psi = R makes the field block singular at the root, "
	            "where rho = b . J'^-1( kappa e_j ) must approach 1" );

	/*
	 * THE FOLDED STEP IS THE NEWTON STEP, AND THE EARLY HISTORY SAYS SO
	 * DIRECTLY. Far from the root the field block is regular, the two
	 * eliminations are two orderings of one exact solve, and the merits they
	 * produce agree to the arithmetic. Under the envelope row this is the check
	 * with teeth on eta, the row's flux half: it is 0.03 to 0.16 per cent of
	 * the row (M-120), so a fold that dropped it would still converge -- at a
	 * rate the tail could not tell from Newton's -- and would leave the first
	 * steps a few parts in ten thousand away from the unfolded ones.
	 *
	 * Measured: the first three merits agree to 2.7e-13 relative in double,
	 * and 2.5e-13 under the envelope row, where a fold that drops eta parts
	 * them by 5.4e-05 (M-311a). In single they agree only to 7.9e-05 and
	 * 3.6e-03 -- the field block's conditioning at the start times
	 * eps, and the same between any two orderings of the solve -- which is
	 * above what a dropped eta would move. So the bound is 1e-9 and floored at
	 * 65536 eps (7.8e-03) for the narrow format, and THE TEETH ARE DOUBLE'S:
	 * in single this half only says the two routes are one route.
	 */
	Run const envelopeFolded = run( 1, true, start );
	Run const envelopeUnfolded = run( 0, true, start );
	print( "envelope folded", envelopeFolded, terminal( envelopeFolded ) );
	print( "envelope unfolded", envelopeUnfolded, terminal( envelopeUnfolded ) );

	double const historyBound = std::max(
		1.0e-9, 65536.0*static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() ) );
	auto earlyAgreement = [ & ]( Run const &a, Run const &b )
	{
		double worstRelative = 0.0;
		for ( std::size_t k = 1; k <= 3 && k < a.steps.size() && k < b.steps.size(); ++k )
			worstRelative = std::max( worstRelative,
			                          std::abs( a.steps[ k ].norm - b.steps[ k ].norm )
			                          /b.steps[ k ].norm );
		return worstRelative;
	};
	double const early = earlyAgreement( folded, unfolded );
	double const envelopeEarly = earlyAgreement( envelopeFolded, envelopeUnfolded );
	std::printf( "    first three merits, folded against unfolded: %.3e relative, "
	             "%.3e under the envelope row (bound %.1e)\n",
	             early, envelopeEarly, historyBound );
	std::fflush( stdout );

	BOOST_TEST( early <= historyBound,
	            "the folded and unfolded merits part by " << early
	            << " relative in the first three steps, where the field block "
	            "is regular and the two are one exact solve ordered twice" );
	BOOST_TEST( envelopeEarly <= historyBound,
	            "under AxisRow::WithEnvelope the folded and unfolded merits part "
	            "by " << envelopeEarly << " relative in the first three steps. "
	            "The fold carries the row's flux half as a second border "
	            "unknown, eta; a step that loses it is not the Newton step" );
	BOOST_TEST( std::abs( envelopeFolded.axis - envelopeUnfolded.axis )
	                <= meq::tests::scalarAgreementFloor( 1.0e-12, envelopeUnfolded.axis ) );
	BOOST_TEST( envelopeFolded.iterations <= envelopeUnfolded.iterations );
	Tail const envelopeTail = terminal( envelopeFolded );
	BOOST_TEST( envelopeTail.counted >= 1 );
	BOOST_TEST( envelopeTail.worst <= 1.0,
	            "a terminal step of the folded solve under the envelope row "
	            "landed " << envelopeTail.worst << " times above its bound" );
}

/*
 * CAN THE FILL REACH THE SYMMETRY AXIS, AND DOES IT MATTER?
 *
 * refreshPlasmaComponent() refuses to SEED an axis-touching element -- the
 * argmax of psi_h on a half-disc is the R = 0 layer and not the magnetic axis,
 * which theLimiterCaseAlreadyHasMoreThanOneLobe measures -- and it does not
 * refuse to REACH one. So the question is whether an iterate can lift psi_h
 * above psi_bnd on the axis and put the 1/R pole on the axis back with
 * `ConfineToPlasma` on.
 *
 * IT CAN, AND IT DOES -- ON THE INTERMEDIATE ITERATES OF THE SHIPPED PHYSICAL
 * FIXTURE, at every resolution tried. The first Newton step of the two-border
 * fixture's machine carries psi_bnd NEGATIVE, so `{ Psi > 0 }` genuinely contains
 * R = 0, every axis-touching element is in the plasma's component, and the
 * assembly puts a non-zero F on the axis. It clears by step 2 to 4 and the
 * converged answer has no axis element that is even a candidate.
 *
 * SO THE FILL IS NOT THE DEFECT AND MUST NOT BE CHANGED. At those iterates the
 * fill's answer is CORRECT: the level set really is connected and really does
 * contain the axis, and a rule that refused to say so would be a fill that
 * lies about the state it is given. Blocking axis-touching elements outright
 * would also be wrong for the one device class the axis guard protects -- a
 * levitated dipole and a magnetic mirror both have plasma to R = 0, and both
 * have gg' == 0 there, so F( 0, z ) vanishes and the pole never existed.
 *
 * WHAT MAKES IT SAFE IS A COUPLING BETWEEN TWO SEPARATE READINGS, AND THIS CASE
 * IS THAT COUPLING ASSERTED. psi( 0, z ) = 0 exactly, so the axis is inside the
 * plasma precisely when Psi_axis = -psi_bnd/span is positive -- which is
 * checkAxisSource().axisInsidePlasma, and which the driver refuses on. At a
 * CONVERGED answer psi_h( 0, z ) -> 0, so the fill can only reach the axis when
 * that reading is positive too. Measured over both branches of the limiter
 * sweep: at R = 1.15 the fill reaches none of the 84 axis elements and the
 * guard is clean; at R = 1.20, where psi_bnd is measured going
 * negative, it reaches all 84 and the guard refuses on both counts.
 *
 * THE GAP BETWEEN THE TWO READINGS IS THE DISCRETE LAYER, AND IT IS MEASURED
 * RATHER THAN ASSUMED. checkAxisSource() asks at psi = 0 on purpose -- asking
 * the iterate refuses a healthy run at 6.2e-05 of scale -- so it cannot see a
 * psi_h( 0, z ) that exceeds a POSITIVE psi_bnd. That state exists: an
 * unconfined solve on this same geometry grows a layer reaching Psi = 2.7 at
 * R = 0. It is not reachable from a confined solve, because the layer is what
 * the pole builds and the pole is what confinement removes -- and where the
 * layer does exist the fill separates it as its own component, which is the
 * other half of the coupling. What is asserted here is the margin: psi_h on the
 * axis falls at the potential's own order while psi_bnd stays put, so the gap
 * WIDENS under refinement rather than closing.
 */
BOOST_AUTO_TEST_CASE( theFillReachesTheAxisOnlyWhereTheAxisGuardRefuses )
{
	int const order = 2;
	double const mu0 = 1.0;

	auto pPrime = std::make_shared<PowerProfile const>( 0.6, 1 );
	auto ggPrime = std::make_shared<PowerProfile const>( 0.05, 1 );

	meq::ExteriorDtN const dtn( 0.0, halfDiscGamma, 4 );
	mfem::ConstantCoefficient zero( 0.0 );
	mfem::FunctionCoefficient guess( [ ]( mfem::Vector const &x )
	{
		double const dr = x( 0 ) - machineRadius;
		double const dz = x( 1 );
		double const t = 1.0 - ( dr*dr + dz*dz )/( 0.40*0.40 );
		return t > 0.0 ? 0.1*t : 0.0;
	} );

	struct Row
	{
		int n = 0;
		double limiter = 0.0;
		int cap = 0;
		bool converged = false;
		int iterations = 0;
		double psiBnd = 0.0;
		bool refused = false;      ///< checkAxisSource() would refuse this run
		AxisReading axis;
	};

	// The mesh is built once per resolution: mfem::SubMesh keeps a pointer to
	// its parent and makeHalfDisc()'s pools are what keep that alive.
	std::vector<HalfDisc> meshes;
	for ( int n : { 12, 16, 24 } )
		meshes.push_back( makeHalfDisc( n ) );

	auto run = [ & ]( std::size_t mesh, double limiterR, int cap ) -> Row
	{
		HalfDisc &d = meshes[ mesh ];

		meq::NormalisedMHDSource source( pPrime, ggPrime, 0.1, mu0 );
		source.setPlasmaSupport( true );

		GradShafranovSolver solver( *d.sub, order );
		solver.setInitialGuess( guess );
		solver.setNewtonControl( 1.0e-9,
		                  1.0e-12, cap );
		solver.setSource( source, 0.1 );
		solver.setPlasmaCurrent( machineCurrent );
		solver.setBoundaryData( zero );
		solver.setExtension( *d.path, d.gammaHMarker );
		solver.setBoundaryFluxPoint( limiterR, 0.0 );
		meq::ExteriorCoilSet const coils = machineCoils( limiterR, mu0 );
		solver.setExteriorConductors( coils );
		solver.setExteriorCoupling( dtn );

		Row row;
		row.limiter = limiterR;
		row.cap = cap;
		row.n = d.sub->GetNE();
		try
		{
			solver.solve();
			// TO THE TOLERANCE THE SOLVE CAN REACH, WHICH FOLLOWS real_t: in
			// single the solver stops at its round-off floor
			// (newtonStoppedAtRoundOff()), and a literal 1e-8 rejects that.
			// M-220, M-306.
			row.converged = !solver.newtonResiduals().empty()
			                && solver.newtonResiduals().back()
			                   < meq::tests::convergedResidualFloor(
				                   1.0e-8, solver.newtonResiduals() );
		}
		catch ( std::exception const & )
		{
			// A capped run is EXPECTED to land here: the point of it is the
			// iterate, not the answer.
			row.converged = false;
		}
		row.iterations = static_cast<int>( solver.newtonResiduals().size() ) - 1;
		row.psiBnd = solver.psiBoundary();

		// The mask as the last residual left it, refreshed at the iterate the
		// solver is now holding so that what is read is the state, not a
		// half-step behind it.
		solver.refreshPlasmaComponent( solver.potential() );
		row.axis = readAxis( solver, *d.sub, source );

		GradShafranovSolver::AxisSourceCheck const check = solver.checkAxisSource();
		row.refused = check.reachesAxis
		              && ( !check.bounded
		                   || ( check.axisInsidePlasma
		                        && !check.sourceVanishesOnAxis ) );
		return row;
	};

	std::printf( "\n  CAN THE FILL REACH R = 0, AND DOES checkAxisSource() SEE "
	             "IT WHEN IT DOES?\n" );
	std::printf( "    the two-border fixture's machine: ConfineToPlasma, "
	             "mu0 I_p = %.2f, "
	             "and Shafranov's field for a = R_limiter - %.2f\n",
	             machineCurrent, machineRadius );
	std::printf( "    %-9s %-8s %-5s %5s %14s %10s %11s %11s %12s %9s\n",
	             "elements", "limiter", "cap", "its", "psi_bnd", "axis els",
	             "candidates", "REACHED", "| F | on R=0", "guard" );

	std::vector<Row> rows;

	// 1. THE TRANSIENT, step by step, on the finest of the three meshes.
	for ( int cap : { 1, 2, 3 } )
		rows.push_back( run( 2, 1.15, cap ) );

	// 2. THE CONVERGED ANSWER on both branches of the limiter sweep. 1.15 is
	//    one of the two-border fixture's five healthy radii; 1.20 is where
	//    psi_bnd goes negative and the O-point landing on Gamma.
	std::size_t const healthyRow = rows.size();
	rows.push_back( run( 2, 1.15, 150 ) );
	std::size_t const spuriousRow = rows.size();
	rows.push_back( run( 2, 1.20, 150 ) );

	// 3. THE MARGIN under refinement, at the healthy radius.
	std::size_t const marginRow = rows.size();
	rows.push_back( run( 0, 1.15, 150 ) );
	rows.push_back( run( 1, 1.15, 150 ) );

	for ( Row const &row : rows )
	{
		char capText[ 16 ] = "-";
		if ( row.cap < 150 )
			std::snprintf( capText, sizeof capText, "%d", row.cap );
		std::printf( "    %-9d %-8.2f %-5s %5d %14.6e %10d %11d %11d %12.4e "
		             "%9s\n",
		             row.n, row.limiter, capText, row.iterations, row.psiBnd,
		             row.axis.elements, row.axis.candidates, row.axis.reached,
		             row.axis.assembled, row.refused ? "REFUSES" : "clean" );
	}

	/*
	 * THE MARGIN, COARSEST FIRST. `n` is an element count and h goes as its
	 * square root on a two-dimensional mesh, so that is what the order is taken
	 * against.
	 *
	 * **AND A MESH THAT DID NOT CONVERGE IS NOT A MEMBER OF THIS SEQUENCE.**
	 * What is relaxed is a PRECONDITION and not a tolerance, which is the
	 * `PedestalConvergence` and `XPointBorder` shape and the one thing
	 * *Testing stance* allows: the order is taken against `psi_bnd`, and
	 * `psi_bnd` is the boundary flux OF A CONVERGED EQUILIBRIUM, so a run
	 * parked at its iteration cap carries a number that is not that quantity at
	 * all. Measured in single at 314 elements it reads **1.938e-02 against the
	 * double build's converged 6.814e-04**, 28x, and that denominator alone
	 * inverts both orders. ***A row that did not converge poisons a sequence
	 * through its DENOMINATOR before it poisons it through the quantity being
	 * measured*** -- the layer in the numerator is still three orders above its
	 * own round-off floor, so no floor helper could have repaired this and the
	 * obvious reading of a single-precision red would have been wrong.
	 *
	 * **THE ROW IT DROPS IS A REAL FINDING AND NOT THIS CASE'S SUBJECT.** That
	 * bordered solve runs its full 150 iterations with the residual RISING,
	 * 1212x above the floor [[convergedResidualFloor]] computes for it; `n = 12`
	 * is already the marginal mesh in double at 17 Newton iterations against 10
	 * and 8. M-186's knife edge met in the narrower format, and it is
	 * consistent with the verdict moving when the transfer-path tolerance moves
	 * the exterior datum.
	 *
	 * **IT IS A GAP IN BOTH BUILDS**, not a single-precision repair: double has
	 * simply never had a row fail here, so `margin` is the same three rows
	 * there and every printed number is unchanged.
	 */
	std::vector<Row const *> margin;
	for ( std::size_t i : { marginRow, marginRow + 1, healthyRow } )
	{
		if ( !rows[ i ].converged )
		{
			std::printf( "      DROPPED: %d elements did not converge in %d "
			             "iterations, so its psi_bnd = %.6e is an iterate's "
			             "and not an equilibrium's\n",
			             rows[ i ].n, rows[ i ].iterations, rows[ i ].psiBnd );
			continue;
		}
		margin.push_back( &rows[ i ] );
	}
	std::vector<double> ratio;
	for ( Row const *row : margin )
		ratio.push_back( row->axis.layer/row->psiBnd );

	auto observedOrder = [ & ]( std::size_t from, std::size_t to )
	{
		return std::log( ratio[ from ]/ratio[ to ] )
		       /std::log( std::sqrt( static_cast<double>( margin[ to ]->n )
		                             /margin[ from ]->n ) );
	};

	std::printf( "    the layer psi_h( 0, z ) against psi_bnd, at the healthy "
	             "radius:\n" );
	std::printf( "      %-10s %14s %14s %12s %8s\n", "elements", "max psi_h",
	             "psi_bnd", "ratio", "order" );
	for ( std::size_t i = 0; i < margin.size(); ++i )
	{
		char rateText[ 12 ] = "-";
		if ( i > 0 )
			std::snprintf( rateText, sizeof rateText, "%.3f",
			               observedOrder( i - 1, i ) );
		std::printf( "      %-10d %14.6e %14.6e %12.4e %8s\n", margin[ i ]->n,
		             margin[ i ]->axis.layer, margin[ i ]->psiBnd, ratio[ i ],
		             rateText );
	}
	if ( margin.size() >= 2 )
		std::printf( "      over the whole sequence: %.3f, against k+1 = %d\n",
		             observedOrder( 0, margin.size() - 1 ), order + 1 );
	std::fflush( stdout );

	/*
	 * 1. THE FILL DOES REACH THE AXIS, WHICH IS THE QUESTION ANSWERED. Without this the case is vacuous: every assertion below
	 *    would be satisfied by a fill that simply never got there.
	 */
	BOOST_TEST( rows[ 0 ].axis.reached > 0,
	            "the first Newton step of the physical fixture put "
	            << rows[ 0 ].axis.reached << " of " << rows[ 0 ].axis.elements
	            << " axis-touching elements in the plasma's component. If that "
	            "is now zero the transient this case exists to measure is gone "
	            "-- check whether psi_bnd is still negative at step 1, which is "
	            "what puts R = 0 inside `{ Psi > 0 }` -- and every assertion "
	            "below has become vacuous" );
	BOOST_TEST( rows[ 0 ].axis.assembled > 0.0,
	            "the fill reached " << rows[ 0 ].axis.reached << " axis "
	            "elements at step 1 and the assembly still puts | F | = "
	            << rows[ 0 ].axis.assembled << " on R = 0. Reaching the axis "
	            "without a source there would mean the pointwise test is "
	            "closing the pole on its own and the fill is not load bearing" );

	/*
	 * 2. AND IT DOES NOT SURVIVE TO THE ANSWER. Exactly zero, with no
	 *    tolerance, because on a healthy run there is no node on R = 0 in an
	 *    element the fill reached and the reading is empty rather than small.
	 */
	BOOST_TEST( rows[ healthyRow ].converged );
	BOOST_TEST( rows[ healthyRow ].axis.reached == 0,
	            "the CONVERGED answer at limiter 1.15 has "
	            << rows[ healthyRow ].axis.reached << " axis-touching elements "
	            "in the plasma's component. An intermediate iterate touching "
	            "R = 0 is harmless and this is not: it is a converged "
	            "equilibrium carrying toroidal current on the machine's own "
	            "centre line" );
	BOOST_TEST( rows[ healthyRow ].axis.assembled == 0.0,
	            "the converged healthy answer assembles | F | = "
	            << rows[ healthyRow ].axis.assembled << " on R = 0, where the "
	            "load is -( F/R, w ) and F/R is mu_0 j_phi" );
	BOOST_TEST( !rows[ healthyRow ].refused,
	            "checkAxisSource() refuses the healthy row, so this case is "
	            "measuring a fixture that no longer describes a machine rather "
	            "than the coupling it was written for" );

	/*
	 * 3. THE COUPLING, WHICH IS WHAT MAKES THE EXISTING GUARD SUFFICIENT. The
	 *    fill is a DISCRETE reading of whether the plasma reaches R = 0 and
	 *    checkAxisSource() is the CONTINUOUS one; they must not disagree at a
	 *    converged answer, because only the second is wired to a refusal.
	 */
	BOOST_TEST( rows[ spuriousRow ].axis.reached > 0,
	            "limiter 1.20 was chosen as the row where the fill DOES reach "
	            "the axis at convergence -- psi_bnd is measured going "
	            "negative there -- and it reached "
	            << rows[ spuriousRow ].axis.reached << ". Without it the "
	            "coupling below is asserted over no positive case at all" );
	for ( std::size_t i = healthyRow; i < rows.size(); ++i )
	{
		if ( !rows[ i ].converged || rows[ i ].axis.reached == 0 )
			continue;
		BOOST_TEST( rows[ i ].refused,
		            "the fill put " << rows[ i ].axis.reached << " of "
		            << rows[ i ].axis.elements << " axis-touching elements in "
		            "the plasma at a CONVERGED answer (limiter "
		            << rows[ i ].limiter << ", " << rows[ i ].n << " elements) "
		            "and checkAxisSource() reads clean. The driver refuses on "
		            "the guard alone, so this is a run that would be reported "
		            "as an equilibrium while the assembly carries a 1/R pole on "
		            "the symmetry axis" );
	}

	/*
	 * 4. AND THE MARGIN BETWEEN THE TWO READINGS WIDENS UNDER REFINEMENT. The
	 *    guard evaluates F at psi = 0 and the assembly evaluates it at
	 *    psi_h( 0, z ), so what separates them is the discrete axis layer. It
	 *    falls at the potential's own order while psi_bnd is a converged O( 1 )
	 *    quantity, so the coupling above is not a coincidence of one mesh.
	 *
	 *    TWO TIERS, because the layer is a MAXIMUM over nodes and a pointwise
	 *    quantity need not fall smoothly from one mesh to the next -- the same
	 *    reason CriticalPointConvergence and ExtensionConvergence both allow a
	 *    pair more slack than the sequence.
	 */
	//    AND THE SURVIVORS ARE REQUIRED NON-FATALLY, which is the half that
	//    matters: a BOOST_TEST_REQUIRE here would abandon sections 1 to 3 as
	//    well, and those are the case's subject. XPointBorder's own repair
	//    records that a REQUIRE on a precondition is the brittle direction.
	BOOST_TEST( margin.size() >= 2,
	            "only " << margin.size() << " of the three margin meshes "
	            "converged, so there is no sequence left to take an order over. "
	            "The DROPPED lines above say which went and why" );
	if ( margin.size() >= 2 )
	{
		BOOST_TEST( observedOrder( 0, margin.size() - 1 ) > 2.5,
		            "psi_h on the symmetry axis falls at order "
		            << observedOrder( 0, margin.size() - 1 ) << " across the whole "
		            "sequence, where k+1 = " << order + 1 << " is expected. A layer "
		            "that stops falling is a layer the pole is feeding, and the "
		            "margin that keeps checkAxisSource() sufficient is then a number "
		            "rather than a limit" );
		for ( std::size_t i = 1; i < margin.size(); ++i )
		{
			double const observed = observedOrder( i - 1, i );
			BOOST_TEST( observed > 2.0,
			            "psi_h on the symmetry axis is " << ratio[ i ]
			            << " of psi_bnd at " << margin[ i ]->n << " elements "
			            "against " << ratio[ i - 1 ] << " at " << margin[ i - 1 ]->n
			            << ", an order of " << observed << " over that pair" );
		}
	}
}

/*
 * WITH NO LOCATED AXIS, THE FILL SEEDS AT THE EXTREMUM THE NORMALISATION IS
 * ANCHORED TO, NOT AT THE TALLEST ONE.
 *
 * A cold start's first fill comes before any solve, so no axis has been
 * located and refreshPlasmaComponent() picks its own seed. The plasma's
 * extremum is where Psi = 1 -- the normalisation's psi_ax is the guess's own
 * peak -- and a coil carrying current of the plasma's sign puts a TALLER local
 * maximum in the field, which a guess built on a coarser mesh can leave
 * outside the coil's rectangle, where excluding conductors does not reach it.
 * MEASURED ON machine-c-mast-shaped's inverse cold start: the plasma's peak at
 * Psi = 1.0007 and one beside each of P2U and P2L at Psi = 1.3409. The argmax
 * seeded at P2U's, so the first sweep solved around a coil, half the mesh
 * away from the plasma, and the run left for psi_ax 0.28 against 0.090.
 *
 * The fixture is that guess in miniature: the plasma's bump at ( 0.75, 0 ),
 * Psi = 1 at its peak, and two taller bumps at ( 0.5, +-1.0 ), Psi = 1.34 --
 * no coils at all, since what is under test is the choice among local maxima
 * and not the conductor exclusion. Red until the seed is the local maximum
 * nearest Psi = 1.
 */
BOOST_AUTO_TEST_CASE( theFirstFillSeedsAtTheNormalisationsExtremumNotATallerOne )
{
	int const order = 2;

	auto pPrime = std::make_shared<PowerProfile const>( 0.6, 1 );
	auto ggPrime = std::make_shared<PowerProfile const>( 0.05, 1 );

	double const plasmaR = 0.75;
	double const coilR = 0.5;
	double const coilZ = 1.0;
	auto bump = [ ]( double dr, double dz, double radius, double height )
	{
		double const t = 1.0 - ( dr*dr + dz*dz )/( radius*radius );
		return t > 0.0 ? height*t : 0.0;
	};
	mfem::FunctionCoefficient guess( [ & ]( mfem::Vector const &x )
	{
		return bump( x( 0 ) - plasmaR, x( 1 ), 0.40, 0.1 )
		       + bump( x( 0 ) - coilR, x( 1 ) - coilZ, 0.20, 0.134 )
		       + bump( x( 0 ) - coilR, x( 1 ) + coilZ, 0.20, 0.134 );
	} );

	HalfDisc d = makeHalfDisc( 24 );
	mfem::ConstantCoefficient zero( 0.0 );
	meq::ExteriorDtN const dtn( 0.0, halfDiscGamma, 4 );

	meq::NormalisedMHDSource source( pPrime, ggPrime, 0.1, 1.0 );
	source.setPlasmaSupport( true );
	GradShafranovSolver solver( *d.sub, order );
	solver.setInitialGuess( guess );
	solver.setSource( source, 0.1 );
	solver.setBoundaryData( zero );
	solver.setExtension( *d.path, d.gammaHMarker );
	solver.setExteriorCoupling( dtn );
	solver.prepare();

	// As the driver's first sweep poses it: the edge frozen at the guess's
	// normalisation, and the fill taken before anything has been solved.
	source.setNormalisation( 0.1, 0.0 );
	source.freezePlasmaEdge( 0.1, 0.0 );
	solver.refreshPlasmaComponent( solver.potential() );

	mfem::Mesh const &mesh = *d.sub;
	int plasma = 0, upper = 0, lower = 0;
	for ( int e = 0; e < mesh.GetNE(); ++e )
	{
		if ( !solver.elementInPlasma( e ) )
			continue;
		mfem::Vector centre;
		const_cast<mfem::Mesh &>( mesh ).GetElementCenter( e, centre );
		if ( std::hypot( centre( 0 ) - plasmaR, centre( 1 ) ) < 0.40 )
			++plasma;
		else if ( std::hypot( centre( 0 ) - coilR, centre( 1 ) - coilZ ) < 0.20 )
			++upper;
		else if ( std::hypot( centre( 0 ) - coilR, centre( 1 ) + coilZ ) < 0.20 )
			++lower;
	}
	std::printf( "\n  THE FIRST FILL WITH NO LOCATED AXIS: elements held around "
	             "the plasma's peak %d, around the taller peaks %d above and %d "
	             "below, of %d candidates in %d components\n",
	             plasma, upper, lower, solver.plasmaCandidateElements(),
	             solver.plasmaComponentCount() );

	BOOST_TEST( solver.plasmaComponentCount() == 3 );
	BOOST_TEST( plasma > 0,
		"the fill holds nothing round the plasma's own extremum, Psi = 1: it "
		"seeded at a taller local maximum, which on a cold start is a coil's "
		"O-point. Seed at the local maximum nearest Psi = 1" );
	BOOST_TEST( upper + lower == 0,
		"the fill holds " << upper << " and " << lower << " elements round the "
		"taller peaks, Psi = 1.34: the plasma is the component the "
		"normalisation is anchored to" );
}
