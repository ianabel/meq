#define BOOST_TEST_MODULE MeqContentDrivenMirror

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <functional>
#include <limits>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "mfem.hpp"

#include "meq/Accuracy.hpp"
#include "meq/BandTable.hpp"
#include "meq/ContentSource.hpp"
#include "meq/ExteriorDtN.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/LabelExtension.hpp"
#include "meq/MirrorGeometry.hpp"
#include "meq/PointLocator.hpp"
#include "meq/Profiles.hpp"
#include "meq/RotatingSource.hpp"

#include "convergence/ConvergenceHarness.hpp"
#include "convergence/GeqReference.hpp"
#include "convergence/MirrorMachine.hpp"
#include "convergence/RoundOffFloor.hpp"

#include "unit/SlopeLadder.hpp"

/*
 * MC-7, ROUTE A: THE CONTENT-DRIVEN SOLVE ON THE MIRROR (MANTA-EQUILIBRIUM-
 * PLAN.md section 8.5), on MR-4's machine: geq's filaments subtracted, both
 * labels at their points, the box, the midplane gauge's knots as border
 * unknowns, each ion's N_s and omega on the face-knot basis as border
 * unknowns of the same Newton, phi the quasineutrality root at every point.
 *
 * THE CONSTRUCTION, so that the answer is known before the content-driven
 * solve runs. A first solve holds the unknowns fixed at u_A -- MR-4's own
 * densities and omega, as entries of the basis -- and finds its state x_A.
 * The rows at ( x_A, u_A ) with a zero right-hand side are the moments that
 * state holds; handed those as MaNTA's, the content-driven solve is posed so
 * that ( x_A, u_A ) answers it. So it must return there from the vacuum, to
 * Newton's tolerance, quadratically.
 *
 * WHAT THIS DOES NOT COVER. The rows against an independent line quadrature
 * (RunSession's delivered contents), and phi against mirror-physics' own line
 * solve (tools/manta-line-gate).
 */

namespace
{
	using namespace meqtest::mirror;

	char const *const stem = "ContentDrivenMirror";
	int const order = 2;

	meqtest::geq::GeqCase const &problem()
	{
		static meqtest::geq::GeqCase const p = meqtest::geq::readCase( meqtest::geq::inputDirectory( "rotating" ) );
		return p;
	}

	std::size_t const bandKnots = 13;

	/// The face knots on the band, which is the whole plasma, psi_N in
	/// [ 0, 1 ] (MIRROR-BAND-PLAN.md MB-0).
	std::vector<double> knots()
	{
		std::vector<double> out;
		for ( std::size_t i = 0; i < bandKnots; ++i )
			out.push_back( double( i )/double( bandKnots - 1 ) );
		return out;
	}

	/// @a profile of Psi as basis entries: its value and psi_N-slope a knot.
	std::vector<double> entriesOf( meq::Profile const &profile )
	{
		std::vector<double> out;
		for ( double x : knots() )
		{
			out.push_back( profile( 1.0 - x ) );
			out.push_back( -profile.prime( 1.0 - x ) );
		}
		return out;
	}

	std::shared_ptr<meq::ContentSystem> systemFor()
	{
		std::vector<meq::Species> const species = meqtest::geq::speciesFrom( problem(), false );
		std::vector<double> masses, charges;
		for ( meq::Species const &s : species )
		{
			masses.push_back( s.mass );
			charges.push_back( s.charge );
		}
		return std::make_shared<meq::ContentSystem>( meq::ContentBasis( knots() ), masses, charges );
	}

	/// A following tau's margin that binds in this plasma: its face term's
	/// excess over the floor is printed and asserted non-zero (M-597).
	double const bindingTheta = 200.0;

	/// One solve and everything it aliases.
	struct ContentRun
	{
		std::unique_ptr<Domain> domain;
		meq::ConductorField filaments{ geqFilaments() };
		std::unique_ptr<VacuumSolve> vacuum;
		std::unique_ptr<meq::ContentSource> source;
		std::unique_ptr<meq::ExteriorDtN> dtn;
		mfem::ConstantCoefficient zero{ 0.0 };
		std::unique_ptr<meq::GradShafranovSolver> solver;
		bool converged = false;
		std::string failure;
	};

	struct Setup
	{
		/// The rows; with @a solveContent the unknowns are the Newton's,
		/// otherwise @a held stands installed.
		std::shared_ptr<meq::ContentSystem const> system;
		bool solveContent = true;
		std::vector<double> held;
		bool cutRule = false;
		double followingTau = 0.0;
		meq::RotatingSource::Closure closure = meq::RotatingSource::Closure::Automatic;
		/// The smooth extension past both labels (SMOOTH-LABEL-EXTENSION-
		/// PLAN.md SL-3): every ion's N_s, omega and the temperatures, at
		/// Width extensionWidth, the support and the gauge's knots past
		/// each label by the headroom meq::Run gives.
		bool extension = false;
	};

	/// The extension's Width: a flat N_s's zero, Psi 1.05, short of the
	/// axis's 1.093.
	double const extensionWidth = 0.05;

	/// @a field at the points; NaN where one is not found.
	std::vector<double> valuesAt( mfem::GridFunction const &field, std::vector<double> const &radius,
	                              std::vector<double> const &z )
	{
		int const count = static_cast<int>( radius.size() );
		mfem::Vector positions( 2*count );
		for ( int i = 0; i < count; ++i )
		{
			positions( i ) = radius[ static_cast<std::size_t>( i ) ];
			positions( count + i ) = z[ static_cast<std::size_t>( i ) ];
		}
		meq::PointLocator locator( *field.FESpace()->GetMesh() );
		locator.locate( positions );
		mfem::Vector values;
		locator.interpolate( field, values );
		std::vector<double> out( static_cast<std::size_t>( count ), std::numeric_limits<double>::quiet_NaN() );
		for ( int i = 0; i < count; ++i )
			if ( locator.codes()[ i ] != 2 )
				out[ static_cast<std::size_t>( i ) ] = values( i );
		return out;
	}


	void printHistory( char const *label, meq::GradShafranovSolver const &solver )
	{
		std::vector<double> const &h = solver.newtonResiduals();
		std::printf( "  %s: %zu residuals\n", label, h.size() );
		for ( std::size_t i = 0; i < h.size(); ++i )
		{
			double const o = i >= 2 ? meq::tests::newtonOrder( h[ i - 2 ], h[ i - 1 ], h[ i ] )
			                        : std::numeric_limits<double>::quiet_NaN();
			std::printf( "    %3zu %14.6e %8.3f\n", i, h[ i ], o );
		}
		std::fflush( stdout );
	}


	/*
	 * A QUADRATIC TAIL, RotatingMirror's reading (M-306, M-587): the last
	 * triple above the round-off floor of order above 1.5, or a history that
	 * ended at round-off of its first residual. A cold solve here takes three
	 * steps, so the first triple is the start's and the order lives in the
	 * last. In single a tail that lands on the format's floor shows no order
	 * at all (M-587), and the steps are counted against the held solve's
	 * instead, which an exact Jacobian matches.
	 */
	bool quadraticTail( std::vector<double> const &whole, double rowsMiss, std::string &why )
	{
		std::vector<double> history = meq::tests::aboveTheFloor( whole );
		// THE CONTENT ROWS' OWN FLOOR: the merit carries the rows relative to
		// max |b| on the cold merit's scale, each row a sum over the moments
		// that cancels to its right-hand side; where they end, at 1.2e-14 of
		// it on the fixed rule and 2.4e-14 on the cut rule (53 and 107 eps),
		// is their rounding. A tail step that lands within four of it
		// measures that rounding and not the Jacobian, as
		// meq::tests::aboveTheFloor() reads a solve's own floor.
		double const rowsFloor = 4.0*rowsMiss*history.front();
		while ( history.size() > 1 && history.back() <= rowsFloor )
			history.pop_back();
		if ( history.size() < 4 )
		{
			why = "fewer than four residuals above the floor";
			return false;
		}
		std::size_t const n = history.size() - 1;
		double const order = meq::tests::newtonOrder( history[ n - 2 ], history[ n - 1 ], history[ n ] );
		if ( order > 1.5 || history[ n ]/history.front() <= 10.0*std::numeric_limits<double>::epsilon() )
			return true;
		why = "the last triple's order is " + std::to_string( order ) + ", ending at "
		      + std::to_string( history[ n ]/history.front() ) + " of the first residual";
		return false;
	}

	bool landsOnTheFloorInSingle( std::vector<double> const &whole )
	{
		double const eps = static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() );
		if ( !( eps > 10.0*std::numeric_limits<double>::epsilon() ) )
			return false;
		std::vector<double> const history = meq::tests::aboveTheFloor( whole );
		if ( history.size() < 4 )
			return true;
		std::size_t const n = history.size() - 1;
		double const order = meq::tests::newtonOrder( history[ n - 2 ], history[ n - 1 ], history[ n ] );
		return !( order > 1.5 ) && history[ n ]/history.front() <= eps;
	}

	/// The content-driven Newton against the held solve's: quadratic where an
	/// order can be read, and in steps where it cannot.
	void requireQuadratic( meq::GradShafranovSolver const &driven, meq::GradShafranovSolver const &held,
	                       char const *what )
	{
		double rowsMiss = 0.0;
		for ( double m : driven.contentState().relativeMiss )
			rowsMiss = std::max( rowsMiss, m );
		std::vector<double> const &history = driven.newtonResiduals();
		std::string why;
		if ( landsOnTheFloorInSingle( history ) )
			BOOST_TEST( history.size() <= held.newtonResiduals().size() + 1,
			            what << ": in single the tail lands on the floor (M-587); " << history.size()
			                 << " residuals against the held solve's " << held.newtonResiduals().size() );
		else
			BOOST_TEST( quadraticTail( history, rowsMiss, why ), what << ": " << why );
	}

	double relativeGap( mfem::Vector const &a, mfem::Vector const &b )
	{
		mfem::Vector d( a );
		d -= b;
		return static_cast<double>( d.Normlinf() )/std::max( static_cast<double>( a.Normlinf() ), std::numeric_limits<double>::min() );
	}

	/// < w, R( d ) > and its exact slope, read against the ladder.
	void requireDirectional( mfem::Vector const &exact, std::function<void( double, mfem::Vector & )> const &residual,
	                         char const *what, mfem::Vector const *noise = nullptr )
	{
		mfem::Vector weight( exact );
		double const norm = exact.Normlinf();
		BOOST_TEST_REQUIRE( norm > 0.0, what << ": the exact derivative is zero" );
		weight /= norm;
		double const slope = weight*exact;
		auto projected = [ & ]( double d )
		{
			mfem::Vector r;
			residual( d, r );
			return static_cast<double>( weight*r );
		};
		// The residual's evaluation noise along the weight: @a noise, the
		// residual at a converged state, is that noise itself.
		double projectedNoise = 0.0;
		if ( noise != nullptr )
			for ( int i = 0; i < noise->Size(); ++i )
				projectedNoise += std::abs( weight( i ) )*std::abs( ( *noise )( i ) );
		meq::tests::SlopeMiss const m = meq::tests::slopeAgainstLadder( slope, projected, 1.0, projectedNoise );
		std::printf( "  %s: slope %.6e, miss %.3e, ladder spread %.3e (the residual's noise %.3e)\n", what, slope,
		             m.miss, m.spread, projectedNoise );
		BOOST_TEST( m.miss <= m.spread, what );
	}

	/*
	 * HOW MUCH A FOLLOWING tau's FACE TERM CARRIES AT A STATE: its excess
	 * over the floor, sum w ( tau - tau_b )( u - uhat ), against the
	 * residual's own scale (the source term). Zero where tau sits at its
	 * floor, so a case under the following tau says whether its face terms
	 * were exercised at all.
	 */
	double faceExcess( meq::GradShafranovSolver &solver, mfem::Vector const &state )
	{
		mfem::Vector excess( state.Size() );
		excess = 0.0;
		solver.addReactionFaceExcess( state, nullptr, excess );
		return static_cast<double>( excess.Normlinf() );
	}

	std::unique_ptr<ContentRun> run( Setup const &setup )
	{
		meqtest::geq::GeqCase const &p = problem();
		auto out = std::make_unique<ContentRun>();
		PlasmaMesh plasma;
		plasma.axialEdge = p.axialEdge;
		plasma.aligned = !setup.cutRule;
		plasma.meshedEnds = setup.cutRule;
		out->domain = buildDomain( 0, setup.cutRule ? std::string( stem ) + "Ends" : std::string( stem ), plasma );
		out->vacuum = solveSubtracted( *out->domain, order, defaultModes, out->filaments );
		mfem::GridFunction const &vacuumPsi = out->vacuum->solver->potential();
		std::vector<double> const radius{ p.axisPointR, p.boundaryPointR };
		std::vector<double> const z{ p.axisPointZ, p.boundaryPointZ };
		std::vector<double> labels = valuesAt( vacuumPsi, radius, z );
		for ( std::size_t i = 0; i < labels.size(); ++i )
			labels[ i ] += out->filaments.psi( radius[ i ], z[ i ] );

		std::vector<meq::Species> const species = meqtest::geq::speciesFrom( p, false );
		meq::LabelExtensionOptions options;
		options.width = extensionWidth;
		std::vector<meq::ContentSpecies> content;
		for ( std::size_t s = 0; s < species.size(); ++s )
		{
			std::shared_ptr<meq::Profile const> temperature = species[ s ].temperature;
			if ( setup.extension )
				temperature = std::make_shared<meq::LabelExtensionProfile const>( temperature,
					meq::LabelExtensionKind::Temperature, options );
			content.push_back( { p.species[ s ].name, species[ s ].mass, species[ s ].charge, temperature } );
		}
		out->source = std::make_unique<meq::ContentSource>( content, labels[ 0 ], p.mu0, setup.closure );
		out->source->setPlasmaSupportShape( meq::PlasmaSupportShape::Box, p.axialEdge );
		if ( setup.cutRule )
			out->source->setAxialBoundByElement( true );
		if ( setup.extension )
		{
			double const reach = meq::contentExtensionHeadroom*extensionWidth;
			out->source->setPlasmaSupportRange( -reach, 1.0 + reach );
			out->source->setLabelExtension( options, std::vector<std::array<bool, 2>>(
				setup.system->ions().size() + 1, std::array<bool, 2>{ true, true } ) );
		}
		if ( !setup.held.empty() )
		{
			std::vector<std::shared_ptr<meq::Profile const>> prefactors;
			for ( std::size_t b = 0; b < setup.system->ions().size(); ++b )
				prefactors.push_back( setup.system->prefactor( b, setup.held ) );
			out->source->setUnknowns( prefactors, setup.system->rotation( setup.held ) );
		}

		out->dtn = std::make_unique<meq::ExteriorDtN>( 0.0, rhoGamma, defaultModes );
		out->solver = std::make_unique<meq::GradShafranovSolver>( *out->domain->sub, order,
		                                                          meq::MirrorStabilisation::tau0 );
		meq::GradShafranovSolver &solver = *out->solver;
		solver.setTauScaling( meq::GradShafranovSolver::TauScaling::Diffusion,
		                      meq::MirrorStabilisation::floorRadius );
		if ( setup.followingTau > 0.0 )
			solver.setTauFollowsReaction( setup.followingTau );
		if ( setup.extension )
		{
			// The gauge's knots span the support, no wider apart than the
			// band's, as meq::Run lays them.
			int const knots = solver.midplaneGaugeKnots();
			double const spacing = 1.0/( knots - 1 );
			double const reach = meq::contentExtensionHeadroom*extensionWidth;
			solver.setMidplaneGaugeKnots( static_cast<int>( std::ceil( ( 1.0 + 2.0*reach )/spacing - 1.0e-9 ) ) + 1 );
			solver.setMidplaneGaugeRange( -reach, 1.0 + reach );
		}
		solver.setAxisFluxPoint( p.axisPointR, p.axisPointZ );
		solver.setBoundaryFluxPoint( p.boundaryPointR, p.boundaryPointZ );
		solver.setBoundaryFluxInitial( labels[ 1 ] );
		solver.setSource( *out->source, labels[ 0 ] );
		solver.setBoundaryData( out->zero );
		solver.setExtension( *out->domain->path, out->domain->gammaHMarker );
		solver.setConductorField( out->filaments );
		solver.setExteriorCoupling( *out->dtn );
		solver.setInitialGuess( vacuumPsi );
		if ( setup.cutRule )
		{
			mfem::Array<int> beyond;
			beyond.Append( meq::beyondThroatAttribute );
			solver.setPlasmaExclusion( beyond );
			solver.setCutPlasmaEdge( true );
		}
		if ( setup.solveContent )
			solver.setContentSystem( setup.system );
		meq::BandSplineProfile::resetOutsideReads();
		try
		{
			solver.solve();
			out->converged = true;
		}
		catch ( std::exception const &e )
		{
			out->failure = e.what();
		}
		return out;
	}

	/// The held solve, the moments it holds, and the system that asks for them.
	struct Construction
	{
		std::unique_ptr<ContentRun> held;
		std::vector<double> heldUnknowns;
		std::shared_ptr<meq::ContentSystem const> system;
		std::vector<std::vector<double>> contents;
		std::vector<double> angularMomentum;
	};

	/// @a steepOuterEdge: each ion's density falls into the outer label to a
	/// twentieth of its value there, its slope at the label twelve times that
	/// per knot spacing -- a transport code's small, steep boundary value,
	/// positive on the whole band.
	Construction construct( bool cutRule = false, double followingTau = 0.0,
	                        meq::RotatingSource::Closure closure = meq::RotatingSource::Closure::Automatic,
	                        bool steepOuterEdge = false, bool extension = false )
	{
		Construction c;
		std::vector<meq::Species> const species = meqtest::geq::speciesFrom( problem(), false );
		std::shared_ptr<meq::ContentSystem> const zero = systemFor();
		for ( std::size_t ion : zero->ions() )
		{
			std::vector<double> e = entriesOf( *species[ ion ].density );
			if ( steepOuterEdge )
			{
				std::size_t const last = bandKnots - 1;
				e[ 2*last ] *= 0.05;
				e[ 2*last + 1 ] = -12.0*e[ 2*last ]*double( bandKnots - 1 );
				meq::BandMinimum const low = zero->basis().minimum( e );
				BOOST_TEST_REQUIRE( low.value > 0.0, "the steep edge reaches " << low.value << " at psi_N = " << low.at );
			}
			c.heldUnknowns.insert( c.heldUnknowns.end(), e.begin(), e.end() );
		}
		std::vector<double> const w = entriesOf( *meqtest::geq::omegaFrom( problem() ) );
		c.heldUnknowns.insert( c.heldUnknowns.end(), w.begin(), w.end() );
		// In the rows' space: the inner label's slopes on their ties
		// (ContentSystem::innerSlopeTie()), so the held state is one the
		// content solve can reproduce.
		zero->tie( c.heldUnknowns );
		Setup held;
		held.system = zero;
		held.solveContent = false;
		held.held = c.heldUnknowns;
		held.cutRule = cutRule;
		held.followingTau = followingTau;
		held.closure = closure;
		held.extension = extension;
		c.held = run( held );
		BOOST_TEST_REQUIRE( c.held->converged, "the held solve: " << c.held->failure );
		printHistory( "held unknowns", *c.held->solver );

		meq::GradShafranovSolver &solver = *c.held->solver;
		solver.setContentSystem( zero );
		meq::ContentSystem::Evaluation const e = solver.contentRows( solver.state(), c.heldUnknowns );
		solver.setContentSystem( nullptr );
		std::size_t const k = zero->blockSize();
		for ( std::size_t b = 0; b < zero->ions().size(); ++b )
			c.contents.emplace_back( e.moments.begin() + static_cast<long>( b*k ),
			                         e.moments.begin() + static_cast<long>( ( b + 1 )*k ) );
		c.angularMomentum.assign( e.moments.begin() + static_cast<long>( zero->omegaBlock()*k ), e.moments.end() );
		auto answered = systemFor();
		answered->setMoments( c.contents, c.angularMomentum );
		c.system = answered;
		return c;
	}
}

namespace
{
	/*
	 * NOTHING IS READ OR SOURCED OFF THE BAND (MIRROR-BAND-PLAN.md MB-0). The
	 * band is the whole plasma, so off it -- beyond either label, or past the
	 * throats -- F and dF/dpsi are zero exactly, read through the source the
	 * solve used at its labels; and the solve itself read no band profile
	 * beyond an end (meq::BandSplineProfile counts every such read, reset
	 * before the solve by run()).
	 */
	void requireTheBandAlone( ContentRun const &answer, char const *what )
	{
		std::printf( "  band profiles read off the band during the solve: %zu, reaching %.3e\n",
		             meq::BandSplineProfile::outsideReads(), meq::BandSplineProfile::outsideReach() );
		BOOST_TEST( meq::BandSplineProfile::outsideReads() == 0u,
		            what << ": " << meq::BandSplineProfile::outsideReads() << " reads of a band profile off the "
		                 "band, reaching " << meq::BandSplineProfile::outsideReach() << " in Psi" );
		double const inner = answer.solver->psiAxis(), outer = answer.solver->psiBoundary();
		double const edge = problem().axialEdge;
		std::size_t offBand = 0;
		for ( double psiN : { -0.5, -1.0e-3, -1.0e-9, 1.0 + 1.0e-9, 1.0 + 1.0e-3, 1.5 } )
			for ( double radius : { 0.05, 0.15, 0.25, 0.4 } )
				for ( double z : { 0.0, 0.5*edge, 0.99*edge } )
				{
					double const psi = inner + psiN*( outer - inner );
					double const f = answer.source->f( radius, z, psi ), d = answer.source->dFdPsi( radius, z, psi );
					BOOST_TEST( ( f == 0.0 && d == 0.0 ), what << ": psi_N = " << psiN << ", R = " << radius
					                                         << ", z = " << z << ": F " << f << ", dF/dpsi " << d );
					++offBand;
				}
		// Past the throats by z where the box's ends are the plane; where they
		// are the mesh's (setAxialBoundByElement()), the solver keeps the
		// source off those elements by element, and no point test applies.
		std::vector<double> const beyond = answer.source->axialBoundByElement() ? std::vector<double>{}
		                                                                        : std::vector<double>{ 1.01*edge, 1.5*edge };
		for ( double psiN : { 0.25, 0.5, 0.75 } )
			for ( double z : beyond )
			{
				double const psi = inner + psiN*( outer - inner );
				double const f = answer.source->f( 0.2, z, psi ), d = answer.source->dFdPsi( 0.2, z, psi );
				BOOST_TEST( ( f == 0.0 && d == 0.0 ), what << ": beyond the throat, psi_N = " << psiN << ", z = " << z
				                                         << ": F " << f << ", dF/dpsi " << d );
				++offBand;
			}
		std::printf( "  F and dF/dpsi at %zu points off the band: zero\n", offBand );
		BOOST_TEST( meq::BandSplineProfile::outsideReads() == 0u, what << ": reading F off the band read a profile there" );
	}

	/// The content-driven solve against the held one: the state, the labels,
	/// the unknowns and the rows, each to the accuracy target, and Newton
	/// quadratic.
	void requireReproduced( Construction const &c, ContentRun const &answer, char const *what )
	{
		BOOST_TEST_REQUIRE( answer.converged, what << ": " << answer.failure );
		printHistory( what, *answer.solver );
		meq::GradShafranovSolver::ContentState const &state = answer.solver->contentState();
		std::printf( "  refreshes %d, content steps %d\n", state.refreshes, state.correctedSteps );
		BOOST_TEST( state.correctedSteps > 0 );
		double const target = meq::defaultAccuracyTarget;
		for ( std::size_t b = 0; b < state.relativeMiss.size(); ++b )
		{
			std::printf( "  block %zu: rows %.3e of their right-hand side\n", b, state.relativeMiss[ b ] );
			BOOST_TEST( state.relativeMiss[ b ] <= target, what << ", block " << b );
		}
		std::size_t const k = c.system->blockSize();
		for ( std::size_t b = 0; b < c.system->blocks(); ++b )
		{
			double largest = 0.0, miss = 0.0;
			for ( std::size_t i = 0; i < k; i += 2 )
			{
				largest = std::max( largest, std::abs( c.heldUnknowns[ b*k + i ] ) );
				miss = std::max( miss, std::abs( state.unknowns[ b*k + i ] - c.heldUnknowns[ b*k + i ] ) );
			}
			std::printf( "  block %zu: unknowns against the held ones, %.3e of their peak\n", b, miss/largest );
			BOOST_TEST( miss <= target*largest, what << ", block " << b );
		}
		double const gap = relativeGap( answer.solver->state(), c.held->solver->state() );
		std::printf( "  state against the held solve's: %.3e\n", gap );
		BOOST_TEST( gap <= target );
		BOOST_TEST( std::abs( answer.solver->psiAxis() - c.held->solver->psiAxis() )
		            <= target*std::abs( c.held->solver->psiAxis() ) );
		requireQuadratic( *answer.solver, *c.held->solver, what );
		requireTheBandAlone( answer, what );
	}
}

BOOST_AUTO_TEST_CASE( theContentsAreReproducedAndNewtonIsQuadratic )
{
	Construction const c = construct();
	Setup driven;
	driven.system = c.system;
	std::unique_ptr<ContentRun> const answer = run( driven );
	requireReproduced( c, *answer, "content-driven, the closed form" );
}

BOOST_AUTO_TEST_CASE( theRootFindClosureReproducesTheContents )
{
	// The root find, as three species or more take it, forced at two: phi by
	// the safeguarded scalar Newton at every point, its derivatives by the
	// implicit step.
	Construction const c = construct( false, 0.0, meq::RotatingSource::Closure::RootFind );
	Setup driven;
	driven.system = c.system;
	driven.closure = meq::RotatingSource::Closure::RootFind;
	std::unique_ptr<ContentRun> const answer = run( driven );
	requireReproduced( c, *answer, "content-driven, the root find" );
}

BOOST_AUTO_TEST_CASE( theContentsAreReproducedOnTheCutRule )
{
	Construction const c = construct( true );
	Setup driven;
	driven.system = c.system;
	driven.cutRule = true;
	std::unique_ptr<ContentRun> const answer = run( driven );
	requireReproduced( c, *answer, "content-driven, the cut rule" );
}

BOOST_AUTO_TEST_CASE( theContentsAreReproducedAsTheDriverRunsABox )
{
	// The cut rule with meshed ends and the host's following tau at its
	// default margin, theta = 10: what a session on a box solves with.
	Construction const c = construct( true, 10.0 );
	Setup driven;
	driven.system = c.system;
	driven.cutRule = true;
	driven.followingTau = 10.0;
	std::unique_ptr<ContentRun> const answer = run( driven );
	requireReproduced( c, *answer, "content-driven, the cut rule, following tau" );
}

/*
 * A STEEP OUTER EDGE STAYS QUADRATIC (MIRROR-BAND-PLAN.md MB-0): each ion's
 * density falling steeply into the limiter's label, as a transport code's
 * small boundary value does, positive on the whole band. With no extension
 * beyond the band nothing there can change sign, no reading stops half way,
 * and the Jacobian keeps every term: the content-driven Newton reproduces the
 * held solve and is quadratic to the end, as the driver runs a box.
 */
BOOST_AUTO_TEST_CASE( aSteepOuterEdgeIsReproducedQuadratically )
{
	Construction const c = construct( true, 10.0, meq::RotatingSource::Closure::Automatic, true );
	Setup driven;
	driven.system = c.system;
	driven.cutRule = true;
	driven.followingTau = 10.0;
	std::unique_ptr<ContentRun> const answer = run( driven );
	requireReproduced( c, *answer, "content-driven, a steep outer edge" );
}

/*
 * QUASINEUTRALITY AT EVERY POINT, AND THE GAUGE: at the solved unknowns,
 * Sum_s Z_s n_s against Sum_s |Z_s n_s| at points spread over the plasma's
 * ( R, Psi ), and phi on the gauge's crossing R_0( Psi ) against T_e/e.
 */
BOOST_AUTO_TEST_CASE( quasineutralityHoldsAtEveryPointAndPhiVanishesAtTheCrossing )
{
	for ( auto closure : { meq::RotatingSource::Closure::Automatic, meq::RotatingSource::Closure::RootFind } )
	{
		Construction const c = construct( false, 0.0, closure );
		Setup driven;
		driven.system = c.system;
		driven.closure = closure;
		std::unique_ptr<ContentRun> const answer = run( driven );
		BOOST_TEST_REQUIRE( answer->converged, answer->failure );
		meq::ContentSource const &source = *answer->source;
		meq::Profile const &crossing = *source.unnormalised().midplaneCrossing();
		std::mt19937 draw( 7 );
		std::uniform_real_distribution<double> unit( 0.0, 1.0 );
		double worst = 0.0, worstGauge = 0.0;
		meq::ContentSource::PointReading reading;
		for ( int i = 0; i < 2000; ++i )
		{
			double const x = 0.01 + 0.98*unit( draw );
			double const r0 = crossing( x );
			double const radius = r0*( 0.5 + unit( draw ) );
			source.read( radius, x, reading );
			double net = 0.0, scale = 0.0;
			for ( std::size_t s = 0; s < reading.count; ++s )
			{
				double const zn = source.species()[ s ].charge*reading.n[ s ];
				net += zn;
				scale += std::abs( zn );
			}
			worst = std::max( worst, std::abs( net )/scale );
			source.read( r0, x, reading );
			double const te = ( *source.species()[ source.electron() ].temperature )( x );
			worstGauge = std::max( worstGauge, std::abs( reading.y )/te );
		}
		double const eps = std::numeric_limits<double>::epsilon();
		std::printf( "  %s: |Sum Z n|/Sum |Z n| worst %.3e (%.1f eps); |e phi|/T_e on the crossing worst %.3e\n",
		             closure == meq::RotatingSource::Closure::RootFind ? "root find" : "closed form", worst,
		             worst/eps, worstGauge );
		BOOST_TEST( worst <= 64.0*eps );
		BOOST_TEST( worstGauge <= 64.0*eps );
	}
}

/*
 * THE STEP'S PIECES AGAINST THEIR LADDERS at a converged state: A, the rows'
 * derivative in the unknowns with phi's chain; B, the rows' covectors on the
 * state; and C, the residual's columns in the unknowns -- under a following
 * tau that binds, its face term too.
 */
namespace
{
	void piecesAgainstLadders( double followingTau, bool extension = false )
	{
		Construction const c = construct( false, followingTau, meq::RotatingSource::Closure::Automatic, false,
		                                  extension );
		Setup driven;
		driven.system = c.system;
		driven.followingTau = followingTau;
		driven.extension = extension;
		std::unique_ptr<ContentRun> const answer = run( driven );
		BOOST_TEST_REQUIRE( answer->converged, answer->failure );
		meq::GradShafranovSolver &solver = *answer->solver;
		mfem::Vector const state = solver.state();
		std::vector<double> const u = solver.contentState().unknowns;
		if ( followingTau > 0.0 )
		{
			double const excess = faceExcess( solver, state );
			std::printf( "  theta = %g: the face term's excess over its floor, max %.3e\n", followingTau, excess );
			BOOST_TEST( excess > 0.0, "theta = " << followingTau << " does not bind" );
		}
		// The unknowns' direction: 0.1 sin( 3 k/K ) of each entry.
		std::vector<double> du( u.size() );
		for ( std::size_t i = 0; i < u.size(); ++i )
			du[ i ] = 0.1*std::sin( 3.0*double( i )/double( u.size() ) )*u[ i ];
		std::size_t const k = u.size();

		// A.
		std::vector<double> const a = solver.contentRowJacobian( state );
		std::vector<double> exactRows( k, 0.0 );
		for ( std::size_t j = 0; j < k; ++j )
			for ( std::size_t i = 0; i < k; ++i )
				exactRows[ j ] += a[ j*k + i ]*du[ i ];
		/*
		 * THE BOUND: the ladder's own spread, its stencil's rounding read at
		 * the rows' measured evaluation noise -- the rows are moments less
		 * their right-hand side, each a sum of a million points' terms, so
		 * near the root their rounding is the floor the converged rows sit
		 * at (ContentState::relativeMiss, of each block's largest |b|), not
		 * eps of their tiny value.
		 */
		double floor = 0.0;
		for ( double m : solver.contentState().relativeMiss )
			floor = std::max( floor, m );
		auto rowsCheck = [ & ]( std::vector<double> const &exact, std::function<std::vector<double>( double )> const &rows,
		                        char const *what )
		{
			for ( std::size_t b = 0; b < c.system->blocks(); ++b )
			{
				std::size_t const n = c.system->blockSize();
				std::vector<double> weight( exact.begin() + static_cast<long>( b*n ),
				                            exact.begin() + static_cast<long>( ( b + 1 )*n ) );
				double norm = 0.0;
				for ( double w : weight )
					norm = std::max( norm, std::abs( w ) );
				BOOST_TEST_REQUIRE( norm > 0.0, what << ", block " << b << ": zero" );
				double slope = 0.0;
				for ( std::size_t i = 0; i < n; ++i )
				{
					weight[ i ] /= norm;
					slope += weight[ i ]*exact[ b*n + i ];
				}
				auto projected = [ & ]( double d )
				{
					std::vector<double> const r = rows( d );
					double total = 0.0;
					for ( std::size_t i = 0; i < n; ++i )
						total += weight[ i ]*r[ b*n + i ];
					return total;
				};
				double largestB = 0.0, weights = 0.0;
				for ( std::size_t i = 0; i < n; ++i )
				{
					largestB = std::max( largestB, std::abs( c.system->rightHandSide()[ b*n + i ] ) );
					weights += std::abs( weight[ i ] );
				}
				double const noise = floor*largestB*weights;
				meq::tests::SlopeMiss const m = meq::tests::slopeAgainstLadder( slope, projected, 1.0, noise );
				std::printf( "  %s, block %zu: slope %.6e, miss %.3e, ladder spread %.3e (the rows' noise %.3e)\n",
				             what, b, slope, m.miss, m.spread, noise );
				BOOST_TEST( m.miss <= m.spread, what << ", block " << b );
			}
		};
		rowsCheck( exactRows, [ & ]( double d )
		{
			std::vector<double> moved( u );
			for ( std::size_t i = 0; i < k; ++i )
				moved[ i ] += d*du[ i ];
			return solver.contentRows( state, moved ).residual;
		}, "A, d( rows )/du" );

		// B, along the state's own direction.
		solver.setContentUnknowns( u );
		mfem::Vector const direction( state );
		std::vector<double> const exactB = solver.applyContentRows( state, direction );
		rowsCheck( exactB, [ & ]( double d )
		{
			mfem::Vector moved( state );
			moved.Add( d, direction );
			return solver.contentRows( moved, u ).residual;
		}, "B, d( rows )/dx" );

		/*
		 * B again, along a direction that reshapes the flux rather than
		 * scaling it: 0.1 sin( 7 i/n ) of each entry. The strip rule's parts
		 * sit where the corners' linear interpolant of Psi crosses the
		 * midpoints between knots, so they move with any such direction, and
		 * B must carry that motion (RulePart::dCorner); the state's own
		 * direction alone moves every strip corner alike in Psi.
		 */
		solver.setContentUnknowns( u );
		mfem::Vector reshape( state.Size() );
		for ( int i = 0; i < state.Size(); ++i )
			reshape( i ) = 0.1*std::sin( 7.0*double( i )/double( state.Size() ) )*state( i );
		std::vector<double> const exactReshaped = solver.applyContentRows( state, reshape );
		rowsCheck( exactReshaped, [ & ]( double d )
		{
			mfem::Vector moved( state );
			moved.Add( d, reshape );
			return solver.contentRows( moved, u ).residual;
		}, "B, d( rows )/dx along a reshaping direction" );

		// C, against the residual's own noise: the residual at the converged
		// state is nothing else.
		mfem::Vector exactC, converged;
		solver.setContentUnknowns( u );
		solver.evaluateResidual( state, converged );
		solver.applyContentUnknowns( state, du, exactC );
		requireDirectional( exactC, [ & ]( double d, mfem::Vector &r )
		{
			std::vector<double> moved( u );
			for ( std::size_t i = 0; i < k; ++i )
				moved[ i ] += d*du[ i ];
			solver.setContentUnknowns( moved );
			solver.evaluateResidual( state, r );
			solver.setContentUnknowns( u );
		}, "C, dR/du", &converged );
	}
}

BOOST_AUTO_TEST_CASE( theStepsPiecesMeetTheirLadders )
{
	piecesAgainstLadders( 0.0 );
}

BOOST_AUTO_TEST_CASE( theStepsPiecesMeetTheirLaddersUnderAFollowingTau )
{
	piecesAgainstLadders( bindingTheta );
}

/*
 * BESIDE THE SMOOTH LABEL EXTENSION (SMOOTH-LABEL-EXTENSION-PLAN.md SL-3):
 * every ion's N_s and omega continued past both labels, so F past them reads
 * the unknowns' entries through the extension, which is not linear in them;
 * C's columns there are its derivatives in the entries
 * (ContentBasis::basisThrough()), and under a following tau the face term's
 * too. The rows stay on the band, so A and B are the band's.
 */
BOOST_AUTO_TEST_CASE( theStepsPiecesMeetTheirLaddersBesideTheLabelExtension )
{
	piecesAgainstLadders( 0.0, true );
}

BOOST_AUTO_TEST_CASE( theStepsPiecesMeetTheirLaddersBesideTheLabelExtensionUnderAFollowingTau )
{
	piecesAgainstLadders( bindingTheta, true );
}

/*
 * linearise() WITH THE UNKNOWNS ELIMINATED: the tangent along a direction of
 * the contents and the angular momentum against the Richardson difference of
 * content-driven solves at the moments +- h d, each converged from the
 * vacuum. The bound is the difference's own: its two rungs' spread and the
 * solves' round-off over the step.
 */
BOOST_AUTO_TEST_CASE( theLinearisedTangentIsADifferenceOfTwoContentSolves )
{
	Construction const c = construct();
	Setup driven;
	driven.system = c.system;
	std::unique_ptr<ContentRun> const base = run( driven );
	BOOST_TEST_REQUIRE( base->converged, base->failure );
	meq::GradShafranovSolver &solver = *base->solver;
	mfem::Vector const state = solver.state();
	meq::GradShafranovSolver::ContentDirection direction;
	for ( auto const &m : c.contents )
	{
		std::vector<double> d( m.size() );
		for ( std::size_t i = 0; i < m.size(); ++i )
			d[ i ] = 0.1*std::sin( 3.0*double( i )/double( m.size() ) )*m[ i ];
		direction.contents.push_back( d );
	}
	direction.angularMomentum.resize( c.angularMomentum.size() );
	for ( std::size_t i = 0; i < c.angularMomentum.size(); ++i )
		direction.angularMomentum[ i ] = 0.05*std::cos( 2.0*double( i )/double( c.angularMomentum.size() ) )
		                                 *c.angularMomentum[ i ];
	mfem::Vector dRdp;
	solver.applyContentDirection( state, direction, dRdp );
	solver.linearise( state );
	mfem::Vector dx;
	std::vector<double> ds;
	solver.linearisedTangent( dRdp, {}, nullptr, dx, ds );
	double const dInner = ds.front();

	auto at = [ & ]( double by, double &inner )
	{
		std::vector<std::vector<double>> contents = c.contents;
		for ( std::size_t b = 0; b < contents.size(); ++b )
			for ( std::size_t i = 0; i < contents[ b ].size(); ++i )
				contents[ b ][ i ] += by*direction.contents[ b ][ i ];
		std::vector<double> momentum = c.angularMomentum;
		for ( std::size_t i = 0; i < momentum.size(); ++i )
			momentum[ i ] += by*direction.angularMomentum[ i ];
		auto moved = systemFor();
		moved->setMoments( contents, momentum );
		Setup s = driven;
		s.system = moved;
		std::unique_ptr<ContentRun> const r = run( s );
		BOOST_TEST_REQUIRE( r->converged, r->failure );
		inner = r->solver->psiAxis();
		return mfem::Vector( r->solver->state() );
	};
	auto central = [ & ]( double step, double &innerDifference )
	{
		double ip = 0.0, im = 0.0;
		mfem::Vector d = at( step, ip );
		d -= at( -step, im );
		d /= 2.0*step;
		innerDifference = ( ip - im )/( 2.0*step );
		return d;
	};
	double const h = 1.0e-2;
	double innerHalf = 0.0, innerFull = 0.0;
	mfem::Vector const half = central( h/2.0, innerHalf );
	mfem::Vector const full = central( h, innerFull );
	mfem::Vector richardson( half );
	richardson *= 4.0;
	richardson -= full;
	richardson /= 3.0;
	double const innerRichardson = ( 4.0*innerHalf - innerFull )/3.0;
	mfem::Vector error( richardson );
	error -= dx;
	mfem::Vector spread( half );
	spread -= full;
	double const scale = static_cast<double>( dx.Norml2() );
	double const miss = static_cast<double>( error.Norml2() )/scale;
	double const rungs = static_cast<double>( spread.Norml2() )/scale;
	double const floor = 16.0*std::numeric_limits<mfem::real_t>::epsilon()
	                     *static_cast<double>( state.Norml2() )/( h*scale );
	double const innerMiss = std::abs( innerRichardson - dInner )/std::abs( dInner );
	double const innerRungs = std::abs( innerHalf - innerFull )/std::abs( dInner );
	std::printf( "  the content tangent against two converged solves: state %.3e (rungs %.3e, solves' floor %.3e), "
	             "d psi_inner %.10e against %.10e (%.3e, rungs %.3e)\n",
	             miss, rungs, floor, dInner, innerRichardson, innerMiss, innerRungs );
	BOOST_TEST( miss <= rungs + floor, "the content tangent misses the difference by " << miss );
	BOOST_TEST( innerMiss <= innerRungs + floor, "d psi_inner misses the difference by " << innerMiss );
}

/*
 * ONE SET OF MOMENT POINTS A STATE, AND PSI_C HELD FOR THE SESSION
 * (GradShafranovSolver::MomentReuse, HeldMomentPoints,
 * conductorPointCacheStats()). At the solved state: the points are laid
 * once at a state and read again there, by other unknowns too and with no
 * MomentReuse open, while a state whose potential moved lays its own. Every
 * served row is the rebuilt one to the bit. psi_c is served from the
 * session's hold at every point of an unmoved state, and evaluated afresh
 * at every point once the conductors' currents change (no hit; the cut
 * points move with the total flux, so their count changes too).
 */
BOOST_AUTO_TEST_CASE( theMomentPointsAreBuiltOnceAStateAndPsiCIsHeld )
{
	Construction const c = construct();
	Setup driven;
	driven.system = c.system;
	std::unique_ptr<ContentRun> const base = run( driven );
	BOOST_TEST_REQUIRE( base->converged, base->failure );
	meq::GradShafranovSolver &solver = *base->solver;
	mfem::Vector const state = solver.state();
	std::vector<double> const unknowns = solver.contentState().unknowns;
	auto same = []( std::vector<double> const &a, std::vector<double> const &b )
	{
		return a.size() == b.size() && std::memcmp( a.data(), b.data(), a.size()*sizeof( double ) ) == 0;
	};
	// The reference rows, each on points laid for it: a state between two
	// calls at another lays its points afresh. The points read the potential
	// block alone, so the state is moved there, wherever the plasma is.
	mfem::Vector moved( state );
	for ( int i = solver.flux().Size(); i < solver.flux().Size() + solver.potential().Size(); ++i )
		moved( i ) *= 1.0 + 1e-9;
	solver.contentRows( moved, unknowns );
	std::vector<double> const reference = solver.contentRows( state, unknowns ).residual;
	std::vector<double> const movedReference = solver.contentRows( moved, unknowns ).residual;
	std::vector<double> otherUnknowns( unknowns );
	otherUnknowns[ 0 ] *= 1.0 + 1e-6;
	std::vector<double> const otherReference = solver.contentRows( state, otherUnknowns ).residual;
	solver.contentRows( moved, unknowns );
	{
		meq::GradShafranovSolver::MomentReuse const reuse( solver );
		long const before = solver.momentPointBuilds();
		BOOST_TEST( same( solver.contentRows( state, unknowns ).residual, reference ) );
		BOOST_TEST( solver.momentPointBuilds() == before + 1, "a changed state lays its points" );
		BOOST_TEST( same( solver.contentRows( state, unknowns ).residual, reference ) );
		BOOST_TEST( solver.momentPointBuilds() == before + 1, "an unchanged state does not rebuild" );
		BOOST_TEST( same( solver.contentRows( state, otherUnknowns ).residual, otherReference ) );
		BOOST_TEST( solver.momentPointBuilds() == before + 1, "other unknowns read the state's points" );
		BOOST_TEST( same( solver.contentRows( moved, unknowns ).residual, movedReference ) );
		BOOST_TEST( solver.momentPointBuilds() == before + 2, "a changed state rebuilds" );
	}
	long const closed = solver.momentPointBuilds();
	BOOST_TEST( same( solver.contentRows( moved, otherUnknowns ).residual,
	                  solver.contentRows( moved, otherUnknowns ).residual ) );
	BOOST_TEST( solver.momentPointBuilds() == closed, "with no scope, the held points serve their own state" );

	// psi_c: an unmoved state's points, laid again, read every psi_c from
	// the hold.
	std::vector<meq::GradShafranovSolver::PlasmaPoint> laid;
	solver.momentPoints( state, laid );
	meq::GradShafranovSolver::ConductorPointCacheStats const first = solver.conductorPointCacheStats();
	solver.momentPoints( state, laid );
	meq::GradShafranovSolver::ConductorPointCacheStats const second = solver.conductorPointCacheStats();
	std::printf( "psi_c held: %ld hits, %ld misses at an unmoved state\n", second.hits - first.hits,
	             second.misses - first.misses );
	BOOST_TEST( second.hits > first.hits );
	BOOST_TEST( second.misses == first.misses );
	// Other currents: every point evaluated afresh.
	meq::ConductorField scaled;
	for ( meq::CurrentFilament const &f : base->filaments.filaments() )
		scaled.add( meq::CurrentFilament( f.radius(), f.height(), 1.01*f.current() ) );
	for ( meq::Coil const &coil : base->filaments.coils().coils() )
	{
		meq::Coil movedCoil = coil;
		movedCoil.setCurrent( 1.01*coil.current() );
		scaled.add( movedCoil );
	}
	solver.setConductorField( scaled );
	solver.contentRows( state, unknowns );
	meq::GradShafranovSolver::ConductorPointCacheStats const third = solver.conductorPointCacheStats();
	std::printf( "psi_c after the currents change: %ld hits, %ld misses, %ld clears\n", third.hits - second.hits,
	             third.misses - second.misses, third.clears - second.clears );
	BOOST_TEST( third.hits == second.hits );
	// The labels' level sets are the total flux's, so the points move too.
	BOOST_TEST( third.misses > second.misses );
	BOOST_TEST( third.clears == second.clears + 1 );
	solver.setConductorField( base->filaments );
}
