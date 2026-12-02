// Unit tests for the coil model in src/meq/Coils.
//
// Stage FB-2 puts a prescribed current inside the domain and checks the
// exterior. meq::CoilSet is the current, and its acceptance -- the outward flux
// against the total current, the sharpest whole-assembly test available --
// rests on two things being right that no
// convergence rate could see:
//
//   * THE SOURCE FACTOR. F = mu0 R j_phi, derived in Coils.cpp from
//     Delta* psi = -mu0 R j_phi rather than transcribed. An extra or missing R
//     converges at the full rate to the wrong function, and CLAUDE.md records
//     that failure happening in this codebase already.
//   * THE SIGN of the outward flux. A coupling sign is the thing most likely to
//     be got wrong. This file pins it here, where the answer is mu0 I exactly
//     and there is nothing else in the way.
//
// MFEM-FREE, like the unit under test, so CI can run it -- which for a stage
// whose acceptance is these two numbers means CI can gate FB-2's foundation
// even though it cannot build the solver.

#define BOOST_TEST_MODULE CoilsTests
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <chrono>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>

#include "meq/Coils.hpp"

#include "SlopeLadder.hpp"

// The fixture this file's CurrentFilament is checked against. It is MFEM-free,
// and tests/CMakeLists.txt already puts tests/ on the include path so that a
// unit test can reach the closed forms in analytic/ -- SourceFactoryTests does
// the same thing for the same reason.
#include "analytic/CurrentLoop.hpp"

using meq::Coil;
using meq::CoilSet;
using meq::CurrentFilament;

namespace
{
	/// One coil, well away from the axis, with a current large enough that the
	/// numbers are readable and small enough that nothing overflows.
	Coil standardCoil()
	{
		return Coil( 2.0, 0.0, 0.15, 0.20, 1.0e6 );
	}

	/// Delta* psi = d_rr psi - ( 1/R ) d_r psi + d_zz psi, by central
	/// differences, in EXACTLY the arrangement tests/analytic/VacuumHarmonic.hpp
	/// and ManufacturedNonlinear.hpp use. Copied rather than reinvented so that
	/// a disagreement between this file and those is a real one.
	template <typename Psi>
	double deltaStarFD( Psi psi, double radius, double z, double h )
	{
		auto innerR = [ & ]( double rr )
		{
			return ( psi( rr + h, z ) - psi( rr - h, z ) )/( 2.0*h )/rr;
		};
		double const dRInner = ( innerR( radius + h ) - innerR( radius - h ) )/( 2.0*h );
		double const dZZ = ( psi( radius, z + h ) - 2.0*psi( radius, z ) + psi( radius, z - h ) )
		                   /( h*h );
		return radius*dRInner + dZZ;
	}
}

/*
 * THE SOURCE FACTOR, AND A CONTROL THAT SAYS AN R WOULD BE CAUGHT.
 *
 * f() and psi() are two independent statements of the same physics: one is the
 * source term the solver is fed, the other is the field that source produces.
 * Checking them against each other by recomputing Delta* is the only check here
 * that can see a missing or extra factor of R -- a convergence study cannot,
 * because a wrong constant converges at the full rate to the wrong function.
 *
 * The interior points are what pin the constant. OUTSIDE the coil Delta* psi is
 * zero and stays zero under ANY rescaling of psi, so an exterior check
 * establishes that the field is harmonic and nothing at all about its size.
 * That is worth stating because the exterior residual is the smaller and
 * prettier number, and it is the one that means less.
 */
BOOST_AUTO_TEST_CASE( the_source_is_mu0_r_jphi_and_an_extra_r_would_be_caught )
{
	CoilSet set;
	set.add( standardCoil() );

	auto psi = [ &set ]( double radius, double z ) { return set.psi( radius, z ); };

	double const centreR = 2.0;
	double const centreZ = 0.0;
	double const expected = set.f( centreR, centreZ );

	std::printf( "\n  the source at the coil centre: F = %.6e\n", expected );

	// Delta* psi must be -F, inside the coil.
	double const h = 5.0e-3;
	double const measured = deltaStarFD( psi, centreR, centreZ, h );

	std::printf( "    Delta*_FD psi = %.6e against -F = %.6e, relative %.3e\n",
	             measured, -expected,
	             std::fabs( measured + expected )/std::fabs( expected ) );

	BOOST_TEST( std::fabs( measured + expected )/std::fabs( expected ) < 1.0e-3,
	            "Delta* of the coil's own field is not -f(). One of the two is "
	            "wrong, and since they are independent statements of the same "
	            "physics that is a real defect rather than a tolerance" );

	/*
	 * THE CONTROL. The plausible wrong answers are F/R and F*R, and at R = 2 they
	 * differ from F by a factor of two -- far outside any finite-difference
	 * floor. Asserting that they are REJECTED is what turns the check above from
	 * "these two agree" into "these two agree and the neighbouring conventions
	 * do not".
	 */
	double const wrongDivided = expected/centreR;
	double const wrongMultiplied = expected*centreR;

	std::printf( "    the neighbouring conventions: F/R = %.6e, F*R = %.6e\n",
	             wrongDivided, wrongMultiplied );

	BOOST_TEST( std::fabs( measured + wrongDivided )/std::fabs( wrongDivided ) > 0.1,
	            "Delta* psi is as close to -F/R as it is to -F, so this test "
	            "cannot tell the two conventions apart and is not doing its job" );
	BOOST_TEST( std::fabs( measured + wrongMultiplied )/std::fabs( wrongMultiplied ) > 0.1,
	            "Delta* psi is as close to -F*R as it is to -F" );
}

/*
 * The source is uniform inside a coil and exactly zero outside it.
 *
 * A top-hat, and the header says what that costs: a discontinuous right-hand
 * side caps the achievable convergence rate unless the mesh resolves the coil
 * edges. That is precisely why FB-2's acceptance is the outward flux rather
 * than a rate -- and it is the same defect tests/analytic/ExteriorMatched.hpp
 * exists to avoid, met from the other side.
 */
BOOST_AUTO_TEST_CASE( the_source_is_a_top_hat )
{
	Coil const c = standardCoil();
	CoilSet set;
	set.add( c );

	double const inside = set.f( c.centreR(), c.centreZ() );
	BOOST_TEST( inside != 0.0 );

	// Uniform within: f depends on R through mu0 * R * j, so it is NOT constant
	// in R -- it is the CURRENT DENSITY that is uniform. Checking the ratio is
	// what states that correctly.
	double const atEdge = set.f( c.maxRadius() - 1.0e-9, c.centreZ() );
	double const ratio = atEdge/inside;
	double const expectedRatio = ( c.maxRadius() - 1.0e-9 )/c.centreR();

	std::printf( "\n  f scales as R within the coil: %.9f against %.9f\n",
	             ratio, expectedRatio );
	BOOST_TEST( std::fabs( ratio - expectedRatio ) < 1.0e-8,
	            "f is not proportional to R inside the coil, so it is not "
	            "mu0 R j_phi with j uniform" );

	// And exactly zero outside, at every side.
	for ( double radius : { c.minRadius() - 1.0e-6, c.maxRadius() + 1.0e-6 } )
		BOOST_TEST( set.f( radius, c.centreZ() ) == 0.0 );
	for ( double z : { c.zMin() - 1.0e-6, c.zMax() + 1.0e-6 } )
		BOOST_TEST( set.f( c.centreR(), z ) == 0.0 );

	BOOST_TEST( set.indexContaining( c.centreR(), c.centreZ() ) == 0 );
	BOOST_TEST( set.indexContaining( c.maxRadius() + 1.0, c.centreZ() ) == -1 );
}

/*
 * FB-2's OWN ACCEPTANCE, AT UNIT SCALE: the outward flux is -mu0 I.
 *
 * Integrating the Grad-Shafranov equation over a region enclosing the coils and
 * applying the divergence theorem gives
 *
 *     oint ( 1/R ) dpsi/dn dl  =  -mu0 * totalCurrent()
 *
 * with no discretisation anywhere in it. It is the sharpest whole-assembly
 * test available for FB-2; here it is checked on the exact field, so that when FB-2 checks it on a SOLVE any
 * discrepancy is the solve rather than the identity.
 *
 * THE SIGN IS NEGATIVE AND IS ASSERTED AS SUCH. A coupling sign is the thing
 * most likely to be got wrong; this is the cheapest place to pin it.
 * The same identity written as a counterclockwise circulation of B in ( R, z )
 * comes out POSITIVE, because phi-hat = z-hat x R-hat -- so both signs are
 * defensible statements about different quantities, which is exactly how a sign
 * error survives review.
 */
BOOST_AUTO_TEST_CASE( the_outward_flux_is_minus_mu0_times_the_total_current )
{
	CoilSet set;
	set.add( Coil( 1.6, -0.3, 0.10, 0.12, 6.0e5 ) );
	set.add( Coil( 2.2, 0.4, 0.12, 0.10, -2.0e5 ) );

	BOOST_TEST( set.totalCurrent() == 4.0e5 );

	// A rectangle enclosing both coils with room to spare.
	double const radiusA = 1.0, radiusB = 3.0, zA = -1.2, zB = 1.2;

	// The flux of ( 1/R ) grad-bar psi outward through it, by a midpoint rule
	// refined and Richardson-extrapolated -- the header records the same
	// construction giving 1.07e-08.
	auto flux = [ &set ]( int m, double rA_, double rB_, double zA_, double zB_ )
	{
		double const dr = ( rB_ - rA_ )/m;
		double const dz = ( zB_ - zA_ )/m;
		double const eps = 1.0e-6;
		double total = 0.0;

		// d psi/dn by a central difference, divided by R, times the length.
		auto normalDerivative = [ &set, eps ]( double radius, double z,
		                                       double nr, double nz )
		{
			double const plus = set.psi( radius + eps*nr, z + eps*nz );
			double const minus = set.psi( radius - eps*nr, z - eps*nz );
			return ( plus - minus )/( 2.0*eps )/radius;
		};

		for ( int i = 0; i < m; ++i )
		{
			double const radius = rA_ + ( i + 0.5 )*dr;
			total += normalDerivative( radius, zB_, 0.0, 1.0 )*dr;   // top,    n = +z
			total += normalDerivative( radius, zA_, 0.0, -1.0 )*dr;  // bottom, n = -z
			double const z = zA_ + ( i + 0.5 )*dz;
			total += normalDerivative( rB_, z, 1.0, 0.0 )*dz;   // right,  n = +R
			total += normalDerivative( rA_, z, -1.0, 0.0 )*dz;  // left,   n = -R
		}
		return total;
	};

	double const coarse = flux( 200, radiusA, radiusB, zA, zB );
	double const fine = flux( 400, radiusA, radiusB, zA, zB );
	// Midpoint is second order, so Richardson is ( 4 fine - coarse )/3.
	double const extrapolated = ( 4.0*fine - coarse )/3.0;
	double const expected = -set.mu0()*set.totalCurrent();

	std::printf( "\n  the outward flux against -mu0 I\n" );
	std::printf( "    m = 200      : %.10e\n", coarse );
	std::printf( "    m = 400      : %.10e\n", fine );
	std::printf( "    Richardson   : %.10e\n", extrapolated );
	std::printf( "    -mu0 I       : %.10e\n", expected );
	std::printf( "    relative     : %.3e\n",
	             std::fabs( extrapolated - expected )/std::fabs( expected ) );
	std::fflush( stdout );

	BOOST_TEST( std::fabs( extrapolated - expected )/std::fabs( expected ) < 1.0e-6,
	            "the outward flux of ( 1/R ) grad psi is not -mu0 I. This is an "
	            "identity with no discretisation in it, so a failure is the coil "
	            "field or the source constant, not a resolution question -- and "
	            "it is what FB-2 will check a SOLVE against" );

	// The SIGN, separately and loudly.
	BOOST_TEST( extrapolated < 0.0,
	            "the outward flux came out positive for a positive total "
	            "current. The identity is oint ( 1/R ) dpsi/dn = -mu0 I; the "
	            "POSITIVE convention belongs to the circulation of B, which is a "
	            "different quantity. Both are defensible sentences, which is how "
	            "a sign error survives review" );
}

/*
 * A thin coil is a filament, and it approaches one at second order.
 *
 * This is what says the finite cross-section is a smoothing of the filament
 * rather than a different object -- which matters because FB-1's reference
 * field, tests/analytic/CurrentLoop.hpp, IS the filament, and filament loop
 * fields are the obvious candidate for FB-1's exact answer
 * (tests/analytic/ExteriorMatched.hpp says why they cannot be it).
 */
BOOST_AUTO_TEST_CASE( a_thin_coil_approaches_the_filament_at_second_order )
{
	double const current = 1.0e6;
	double const centreR = 1.5;
	double const fieldR = 2.4;
	double const fieldZ = 0.7;

	std::printf( "\n  a shrinking coil against the filament it becomes\n" );
	std::printf( "    %10s %18s %12s\n", "half-width", "psi", "ratio" );

	double previous = 0.0;
	double previousDifference = 0.0;
	bool first = true;

	// The filament limit, from a very thin coil rather than from a second
	// implementation: the point is the LIMIT, and taking it from the same code
	// keeps this a statement about the cross-section rather than about two
	// transcriptions of an elliptic integral.
	CoilSet reference;
	reference.add( Coil( centreR, 0.0, 1.0e-7, 1.0e-7, current ) );
	double const limit = reference.psi( fieldR, fieldZ );

	for ( double halfSize : { 0.16, 0.08, 0.04, 0.02, 0.01 } )
	{
		CoilSet set;
		set.add( Coil( centreR, 0.0, halfSize, halfSize, current ) );
		double const value = set.psi( fieldR, fieldZ );
		double const difference = std::fabs( value - limit );

		double ratio = 0.0;
		if ( !first && difference > 0.0 )
			ratio = previousDifference/difference;

		std::printf( "    %10.4f %18.10e %12.3f\n", halfSize, value, ratio );

		if ( !first && previousDifference > 0.0 && difference > 0.0 )
			BOOST_TEST( ratio > 3.0,
			            "halving the cross-section reduced the difference from "
			            "the filament by only " << ratio << "; second order "
			            "demands about 4" );

		previous = value;
		previousDifference = difference;
		first = false;
	}
	(void)previous;
	std::fflush( stdout );
}

/*
 * The refusals, which are the contract.
 *
 * A coil reaching the axis is the one worth singling out: the operator's 1/R is
 * not integrable through R = 0, so a coil straddling it is not merely unusual,
 * it is unsolvable -- the same refusal meq::BoundaryShape makes, for the same
 * reason, and stage FB-A measured what the axis costs even when it is only
 * touched by the mesh.
 */
BOOST_AUTO_TEST_CASE( the_refusals_are_the_contract )
{
	// Reaching or crossing the axis.
	BOOST_CHECK_THROW( Coil( 0.10, 0.0, 0.10, 0.1, 1.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( Coil( 0.05, 0.0, 0.10, 0.1, 1.0 ), std::invalid_argument );

	// Degenerate cross-sections.
	BOOST_CHECK_THROW( Coil( 2.0, 0.0, 0.0, 0.1, 1.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( Coil( 2.0, 0.0, 0.1, 0.0, 1.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( Coil( 2.0, 0.0, -0.1, 0.1, 1.0 ), std::invalid_argument );

	// Zero current is legitimate: a coil that is present and carrying nothing
	// is an ordinary configuration, and refusing it would make a scan through
	// zero impossible.
	BOOST_CHECK_NO_THROW( Coil( 2.0, 0.0, 0.1, 0.1, 0.0 ) );

	CoilSet set;
	// An empty set is legitimate too, and its total current is zero.
	BOOST_TEST( set.size() == 0u );
	BOOST_TEST( set.totalCurrent() == 0.0 );
	BOOST_TEST( set.f( 2.0, 0.0 ) == 0.0 );

	BOOST_CHECK_THROW( set.coil( 0 ), std::out_of_range );

	set.add( standardCoil() );
	BOOST_CHECK_THROW( set.psiOf( 5, 2.0, 0.0 ), std::out_of_range );
	BOOST_CHECK_THROW( set.setQuadratureOrder( 0 ), std::invalid_argument );
}

/*
 * THE ADAPTERS, AND THE ONE THING ABOUT THEM THAT CAN BE SILENTLY WRONG.
 *
 * meq::CoilAugmentedSource and its normalised sibling exist so that a coil set
 * can be handed to the solver as a meq::Source, which is what the driver does.
 * The sum and the derivative pass-through are easy to get right and are checked
 * below for completeness. What is NOT easy is the plasma support: it is
 * consulted by whichever object evaluates the profiles, and that is the WRAPPED
 * source -- so a setPlasmaSupport() that set only the wrapper's flag would
 * compile, run, converge, and leave the plasma unconfined. The three cases at
 * the end are about that, and the second of them goes through a base reference
 * on purpose, because that is the call a non-virtual method would get wrong.
 */
namespace
{
	/// A plasma source that is a plain function of psi, so the sum below has a
	/// closed form and the coil half is what is being isolated.
	class LinearPlasma : public meq::NormalisedSource
	{
		public:
			double f( double radius, double z, double psi ) const override
			{
				if ( !insidePlasma( radius, z, psi ) )
					return 0.0;
				return radius*( psi - boundaryValue )/( axisValue - boundaryValue );
			}

			double dFdPsi( double radius, double z, double psi ) const override
			{
				if ( !insidePlasma( radius, z, psi ) )
					return 0.0;
				return radius/( axisValue - boundaryValue );
			}

			void setNormalisation( double psiAxis, double psiBoundary ) override
			{
				axisValue = psiAxis;
				boundaryValue = psiBoundary;
			}

			double normalisation() const override { return axisValue; }
			double boundaryNormalisation() const override { return boundaryValue; }

		private:
			double axisValue = 1.0;
			double boundaryValue = 0.0;
	};
}

BOOST_AUTO_TEST_CASE( the_augmented_source_is_the_sum_and_the_coils_are_not_in_the_jacobian )
{
	auto coils = std::make_shared<CoilSet>();
	coils->add( standardCoil() );

	auto plasma = std::make_shared<LinearPlasma>();
	plasma->setNormalisation( 2.0, 0.0 );

	meq::CoilAugmentedNormalisedSource sum( plasma, coils );

	// Inside the coil, where both terms are non-zero, and outside it, where
	// only the plasma is. The coil's own contribution is checked against
	// CoilSet::f rather than recomputed, since Coils.hpp's derivation is what
	// the earlier cases in this file pin.
	for ( auto point : { std::make_pair( 2.0, 0.0 ), std::make_pair( 1.0, 0.5 ) } )
	{
		double const radius = point.first, z = point.second;
		for ( double psi : { -0.7, 0.0, 0.4, 1.9 } )
		{
			BOOST_TEST( sum.f( radius, z, psi )
			            == plasma->f( radius, z, psi ) + coils->f( radius, z ),
			            boost::test_tools::tolerance( 1.0e-15 ) );

			// EXACT EQUALITY, not a tolerance: the coils contribute nothing at
			// all to the Jacobian, so this is the same double travelling
			// through one more function call. A tolerance here would accept a
			// coil term that had leaked into dF/dpsi and happened to be small.
			BOOST_TEST( sum.dFdPsi( radius, z, psi ) == plasma->dFdPsi( radius, z, psi ) );
		}
	}

	// The coil term really is doing something at the first point, or the check
	// above is satisfied by two zeros.
	BOOST_TEST( coils->f( 2.0, 0.0 ) != 0.0 );
	BOOST_TEST( coils->f( 1.0, 0.5 ) == 0.0 );

	// The plain adapter agrees with the normalised one on the same pair, which
	// is what says neither of them applies the normalisation twice.
	meq::CoilAugmentedSource plain( plasma, coils );
	BOOST_TEST( plain.f( 2.0, 0.0, 0.4 ) == sum.f( 2.0, 0.0, 0.4 ) );
}

BOOST_AUTO_TEST_CASE( the_normalisation_is_the_wrapped_sources_and_there_is_only_one_of_it )
{
	auto coils = std::make_shared<CoilSet>();
	coils->add( standardCoil() );
	auto plasma = std::make_shared<LinearPlasma>();

	meq::CoilAugmentedNormalisedSource sum( plasma, coils );

	// Set through the WRAPPER and read back through the plasma, then the other
	// way round. Two stored copies of the pair would pass one direction and
	// fail the other.
	sum.setNormalisation( 3.0, -0.5 );
	BOOST_TEST( plasma->normalisation() == 3.0 );
	BOOST_TEST( plasma->boundaryNormalisation() == -0.5 );
	BOOST_TEST( sum.normalisation() == 3.0 );
	BOOST_TEST( sum.boundaryNormalisation() == -0.5 );

	// The one-argument convenience of the base class must still be reachable
	// through the override; a plain `override` without the using-declaration
	// hides it and the fixed-boundary call stops compiling.
	sum.setNormalisation( 4.0 );
	BOOST_TEST( plasma->normalisation() == 4.0 );
	BOOST_TEST( plasma->boundaryNormalisation() == 0.0 );

	plasma->setNormalisation( 5.0, 1.0 );
	BOOST_TEST( sum.normalisation() == 5.0 );
	BOOST_TEST( sum.boundaryNormalisation() == 1.0 );
}

BOOST_AUTO_TEST_CASE( the_plasma_support_reaches_the_source_that_evaluates_the_profiles )
{
	auto coils = std::make_shared<CoilSet>();
	coils->add( standardCoil() );
	auto plasma = std::make_shared<LinearPlasma>();
	plasma->setNormalisation( 2.0, 0.0 );

	auto sum = std::make_shared<meq::CoilAugmentedNormalisedSource>( plasma, coils );

	// Off by default, and then on -- through a BASE REFERENCE, which is the
	// handle the driver holds and the call a non-virtual setPlasmaSupport()
	// would send to the wrong object.
	BOOST_TEST( sum->plasmaSupport() == false );
	meq::NormalisedSource &asBase = *sum;
	asBase.setPlasmaSupport( true );

	BOOST_TEST( sum->plasmaSupport() == true );
	BOOST_TEST( plasma->plasmaSupport() == true,
	            "setPlasmaSupport() did not reach the wrapped source, so the "
	            "moving plasma support would silently do nothing" );

	// AND THE COILS ARE OUTSIDE THE SUPPORT, WHICH IS THE POINT OF THE ORDER
	// THE SUM IS TAKEN IN. At psi below the boundary value the plasma term is
	// switched off and the coil term is not -- a coil sits in the vacuum
	// region by construction, so confining it to the plasma would switch off
	// every coil in the machine.
	double const outside = -1.0;
	BOOST_TEST( plasma->f( 2.0, 0.0, outside ) == 0.0 );
	BOOST_TEST( sum->f( 2.0, 0.0, outside ) == coils->f( 2.0, 0.0 ) );
	BOOST_TEST( sum->f( 2.0, 0.0, outside ) != 0.0 );

	// Inside, both terms are live.
	BOOST_TEST( sum->f( 2.0, 0.0, 1.0 )
	            == plasma->f( 2.0, 0.0, 1.0 ) + coils->f( 2.0, 0.0 ),
	            boost::test_tools::tolerance( 1.0e-15 ) );

	asBase.setPlasmaSupport( false );
	BOOST_TEST( plasma->plasmaSupport() == false );
	BOOST_TEST( sum->f( 2.0, 0.0, outside ) != coils->f( 2.0, 0.0 ) );
}

/*
 * AND A MIRROR'S BOX FORWARDS THE SAME WAY. MR-1.
 *
 * meq::PlasmaSupportShape::Box adds `Psi <= 1` and `|z| <= z_edge` to the
 * support, and it is consulted by the object that evaluates the profiles --
 * the wrapped one. Both ends are asserted for the frozen edge's reason: the
 * wrapped source not hearing is a source that fills R = 0 and the expander;
 * the WRAPPER not hearing is GradShafranovSolver reading a one-sided shape
 * and running XP-1's fill on a support that has no seed.
 */
BOOST_AUTO_TEST_CASE( the_support_shape_reaches_the_wrapped_source )
{
	auto coils = std::make_shared<CoilSet>();
	coils->add( standardCoil() );
	auto plasma = std::make_shared<LinearPlasma>();
	plasma->setNormalisation( 2.0, 0.0 );

	auto sum = std::make_shared<meq::CoilAugmentedNormalisedSource>( plasma, coils );
	meq::NormalisedSource &asBase = *sum;
	asBase.setPlasmaSupportShape( meq::PlasmaSupportShape::Box, 0.5 );

	BOOST_TEST( ( plasma->plasmaSupportShape() == meq::PlasmaSupportShape::Box ),
	            "setPlasmaSupportShape() did not reach the wrapped source, so "
	            "the mirror's support would silently be one-sided" );
	BOOST_TEST( ( sum->plasmaSupportShape() == meq::PlasmaSupportShape::Box ) );
	BOOST_TEST( plasma->plasmaSupportAxialEdge() == 0.5 );
	BOOST_TEST( sum->plasmaSupportAxialEdge() == 0.5 );

	// A box is a confinement, on both objects.
	BOOST_TEST( plasma->plasmaSupport() == true );
	BOOST_TEST( sum->plasmaSupport() == true );

	// Inside the box the plasma term is live; beyond the throat and inside
	// the inner surface it is not, and the coil term survives both.
	BOOST_TEST( plasma->f( 2.0, 0.0, 1.0 ) != 0.0 );
	for ( double const z : { 0.75, -0.75 } )
	{
		BOOST_TEST( plasma->f( 2.0, z, 1.0 ) == 0.0 );
		BOOST_TEST( sum->f( 2.0, z, 1.0 ) == coils->f( 2.0, z ) );
	}
	BOOST_TEST( plasma->f( 2.0, 0.0, 3.0 ) == 0.0 );   // Psi = 1.5

	// A refused edge throws on the wrapped source BEFORE the wrapper is
	// touched, so the two still agree afterwards.
	BOOST_CHECK_THROW( asBase.setPlasmaSupportShape( meq::PlasmaSupportShape::Box,
	                                                 -1.0 ),
	                   std::invalid_argument );
	BOOST_TEST( plasma->plasmaSupportAxialEdge() == 0.5 );
	BOOST_TEST( sum->plasmaSupportAxialEdge() == 0.5 );

	// And back to the tokamak's.
	asBase.setPlasmaSupportShape( meq::PlasmaSupportShape::OneSided );
	BOOST_TEST( ( plasma->plasmaSupportShape() == meq::PlasmaSupportShape::OneSided ) );
	BOOST_TEST( ( sum->plasmaSupportShape() == meq::PlasmaSupportShape::OneSided ) );
	BOOST_TEST( plasma->f( 2.0, 0.75, 1.0 ) != 0.0 );
}

/*
 * AND THE FROZEN EDGE FORWARDS THE SAME WAY, FOR THE SAME REASON AND WITH THE
 * SAME FAILURE MODE IF IT DOES NOT.
 *
 * XP-2 holds the plasma edge fixed within a Newton solve and moves it between
 * solves. The plasma term is evaluated through the WRAPPED source, so it is
 * that source's frozen edge insidePlasma() consults -- freeze only the wrapper
 * and the support goes on moving while plasmaEdgeIsFrozen() says it does not,
 * which is worse than not having the control at all.
 *
 * BOTH ENDS ARE ASSERTED, because they fail differently. The wrapped source not
 * hearing is a support that still moves; the WRAPPER not hearing is a
 * GradShafranovSolver::refreshPlasmaComponent() taking its fill at a different
 * edge from the pointwise test it is the connectivity half of, which disagrees
 * element by element exactly in the band where it matters.
 */
BOOST_AUTO_TEST_CASE( the_frozen_plasma_edge_reaches_the_wrapped_source )
{
	auto coils = std::make_shared<CoilSet>();
	coils->add( standardCoil() );
	auto plasma = std::make_shared<LinearPlasma>();
	plasma->setNormalisation( 2.0, 0.0 );

	auto sum = std::make_shared<meq::CoilAugmentedNormalisedSource>( plasma, coils );
	meq::NormalisedSource &asBase = *sum;
	asBase.setPlasmaSupport( true );

	BOOST_TEST( sum->plasmaEdgeIsFrozen() == false );
	BOOST_TEST( plasma->plasmaEdgeIsFrozen() == false );
	// Unfrozen, the support edge IS the normalisation the source carries.
	BOOST_TEST( sum->supportAxis() == 2.0 );
	BOOST_TEST( sum->supportBoundary() == 0.0 );

	// Through the base reference, which is the handle the solver holds.
	asBase.freezePlasmaEdge( 2.0, 1.0 );
	BOOST_TEST( sum->plasmaEdgeIsFrozen() == true );
	BOOST_TEST( plasma->plasmaEdgeIsFrozen() == true,
	            "freezePlasmaEdge() did not reach the wrapped source, so the "
	            "plasma support would go on moving while the wrapper reported "
	            "it frozen" );
	BOOST_TEST( sum->supportBoundary() == 1.0 );

	// AND THE FROZEN EDGE IS WHAT SWITCHES F OFF, not the live normalisation:
	// psi = 0.5 is inside { psi > 0 } and outside { psi > 1 }.
	BOOST_TEST( plasma->f( 2.0, 0.0, 0.5 ) == 0.0,
	            "the wrapped source is still testing against its live boundary "
	            "normalisation, so the freeze reached the flag and not the "
	            "test" );
	BOOST_TEST( sum->f( 2.0, 0.0, 0.5 ) == coils->f( 2.0, 0.0 ) );

	// MOVING THE NORMALISATION UNDER A FROZEN EDGE MUST NOT MOVE THE SUPPORT,
	// which is the whole contract: psi_ax and psi_bnd stay unknowns of the
	// Newton while the region F is switched on in does not move.
	asBase.setNormalisation( 4.0, -1.0 );
	BOOST_TEST( sum->supportAxis() == 2.0 );
	BOOST_TEST( sum->supportBoundary() == 1.0 );
	BOOST_TEST( plasma->f( 2.0, 0.0, 0.5 ) == 0.0 );

	asBase.thawPlasmaEdge();
	BOOST_TEST( sum->plasmaEdgeIsFrozen() == false );
	BOOST_TEST( plasma->plasmaEdgeIsFrozen() == false );
	BOOST_TEST( sum->supportBoundary() == -1.0 );
	// Thawed, psi = 0.5 is inside { psi > -1 } again.
	BOOST_TEST( plasma->f( 2.0, 0.0, 0.5 ) != 0.0 );
}

BOOST_AUTO_TEST_CASE( the_adapters_refuse_a_null_half )
{
	auto coils = std::make_shared<CoilSet>();
	auto plasma = std::make_shared<LinearPlasma>();

	BOOST_CHECK_THROW( meq::CoilAugmentedSource( nullptr, coils ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( meq::CoilAugmentedSource( plasma, nullptr ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( meq::CoilAugmentedNormalisedSource( nullptr, coils ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( meq::CoilAugmentedNormalisedSource( plasma, nullptr ),
	                   std::invalid_argument );
}

/*
 * THE GRADIENT, AGAINST A RICHARDSON-EXTRAPOLATED DIFFERENCE OF psi.
 *
 * A plain central difference cannot settle this and it is worth saying why
 * rather than discovering it: it carries its own O( h^2 ) truncation, so the
 * comparison FLOORS at the instrument rather than at the derivative, and no
 * choice of h gets past it -- CLAUDE.md records that in four separate places,
 * from Zernike's derivative to the flux-surface identity, and each time the cure
 * is ( 4 D( h/2 ) - D( h ) )/3.
 *
 * Both columns are printed, because the PLAIN one is the control: if the two
 * agreed there would be nothing to demonstrate, and its being three or four
 * orders worse is what says the extrapolation is doing the work.
 */
BOOST_AUTO_TEST_CASE( the_gradient_is_analytic_and_a_plain_difference_cannot_see_it )
{
	auto richardson = [ ]( auto value, double h )
	{
		double const coarse = ( value( h ) - value( -h ) )/( 2.0*h );
		double const fine = ( value( 0.5*h ) - value( -0.5*h ) )/h;
		return std::make_pair( coarse, ( 4.0*fine - coarse )/3.0 );
	};

	std::printf( "\n  the analytic gradient against a difference of psi\n" );
	std::printf( "    %-28s %12s %12s\n", "case", "plain", "Richardson" );

	double worstPlain = 0.0;
	double worstRich = 0.0;

	// A FILAMENT and a COIL, because they are different code paths: the
	// filament evaluates the derivative kernel once and the coil integrates it
	// over a cross-section, so a sign or a factor could be right in one and
	// wrong in the other.
	CurrentFilament const filament( 1.5, 0.1, 1.0e6 );
	Coil const coil = standardCoil();

	struct Probe { char const *name; double radius; double z; bool isCoil; };
	std::vector<Probe> const probes = {
		{ "filament, outboard",       2.40, 0.70, false },
		{ "filament, above",          1.60, 1.30, false },
		{ "filament, inboard",        0.60, 0.20, false },
		{ "coil, 5 cm clear",         2.20, 0.00, true  },
		{ "coil, far field",          5.00, 3.00, true  },
		{ "coil, inboard",            1.00, 0.40, true  },
	};

	for ( Probe const &probe : probes )
	{
		double dR = 0.0;
		double dZ = 0.0;
		auto psiAt = [ & ]( double radius, double z )
		{
			return probe.isCoil ? meq::coilPsi( coil, radius, z )
			                    : meq::filamentPsi( filament, radius, z );
		};
		if ( probe.isCoil )
			meq::coilGradPsi( coil, probe.radius, probe.z, dR, dZ );
		else
			meq::filamentGradPsi( filament, probe.radius, probe.z, dR, dZ );

		double const h = 1.0e-3;
		auto const inR = richardson(
			[ & ]( double d ) { return psiAt( probe.radius + d, probe.z ); }, h );
		auto const inZ = richardson(
			[ & ]( double d ) { return psiAt( probe.radius, probe.z + d ); }, h );

		// Relative to the size of the gradient rather than to either
		// component, so that a component which is small by symmetry does not
		// dominate the measure.
		double const scale = std::fabs( dR ) + std::fabs( dZ );
		double const plain =
			( std::fabs( inR.first - dR ) + std::fabs( inZ.first - dZ ) )/scale;
		double const rich =
			( std::fabs( inR.second - dR )
			  + std::fabs( inZ.second - dZ ) )/scale;

		std::printf( "    %-28s %12.3e %12.3e\n", probe.name, plain, rich );
		worstPlain = std::max( worstPlain, plain );
		worstRich = std::max( worstRich, rich );
	}
	std::fflush( stdout );

	BOOST_TEST( worstRich < 1.0e-9,
	            "the analytic gradient disagrees with a Richardson-extrapolated "
	            "difference of psi by " << worstRich << ". These are the same "
	            "function differentiated two ways, so a disagreement is a "
	            "defect in the chain rule and not a tolerance to widen" );

	// THE CONTROL. If the plain difference were as good, the extrapolation
	// would be decoration and this file would be claiming something it had not
	// shown.
	BOOST_TEST( worstPlain > 100.0*worstRich,
	            "the plain central difference is " << worstPlain
	            << " against the extrapolated " << worstRich
	            << ", so the two are comparable and the Richardson step is "
	            "buying nothing here. Either h has been chosen where the "
	            "truncation and the round-off happen to cross, or the "
	            "comparison is no longer measuring what it claims" );
}

/*
 * meq::CurrentFilament AGAINST tests/analytic/CurrentLoop.hpp.
 *
 * Two implementations of one closed form, sharing no code: the fixture writes
 * the textbook  psi = ( mu0 I/2 pi ) d [ ( 1 - k^2/2 )K - E ]  with
 * std::comp_ellint of the MODULUS, and the library writes Carlson's symmetric
 * forms of the COMPLEMENTARY modulus squared. So this is the check that the
 * promotion is faithful, and it is the same shape as
 * SolovievGeometryConvergence checking coefficients the solver also uses.
 *
 * NOT ROUND-OFF, AND THE HEADER ALREADY SAID SO. Coils.hpp records a worst
 * 1.4e-12 relative between these two over the benchmark box, and that is a
 * property of the two ALGEBRAIC arrangements rather than of either
 * implementation -- ( 1 - k^2/2 )K - E is formed by cancellation and Carlson's
 * k^2( R_D/3 - R_F/2 ) is not. Asserting round-off here would be asserting
 * something known to be false; 1e-11 is the bar, and where they genuinely
 * diverge -- at the conductor -- Coils.hpp measures that THIS file is the one
 * that is right.
 */
BOOST_AUTO_TEST_CASE( the_filament_agrees_with_the_analytic_fixture )
{
	double const filamentRadius = 1.5;
	double const height = 0.1;
	double const current = 1.0e6;

	CurrentFilament const filament( filamentRadius, height, current );
	meq::analytic::CurrentLoop const loop( filamentRadius, height, current );

	std::printf( "\n  meq::CurrentFilament against analytic::CurrentLoop\n" );
	std::printf( "    %8s %8s %14s %12s %12s\n",
	             "R", "z", "psi", "rel psi", "rel grad" );

	double worstPsi = 0.0;
	double worstGrad = 0.0;

	for ( double radius : { 0.4, 0.9, 2.2, 3.5 } )
	{
		for ( double z : { -1.1, 0.35, 1.7 } )
		{
			double const mine = meq::filamentPsi( filament, radius, z );
			double const theirs = loop.psi( radius, z );
			double const scale = std::max( std::fabs( theirs ), 1.0e-300 );
			double const relPsi = std::fabs( mine - theirs )/scale;

			double dR = 0.0;
			double dZ = 0.0;
			meq::filamentGradPsi( filament, radius, z, dR, dZ );
			double tR = 0.0;
			double tZ = 0.0;
			loop.gradPsi( radius, z, tR, tZ );
			double const gradScale =
				std::max( std::fabs( tR ) + std::fabs( tZ ), 1.0e-300 );
			double const relGrad =
				( std::fabs( dR - tR ) + std::fabs( dZ - tZ ) )/gradScale;

			std::printf( "    %8.2f %8.2f %14.6e %12.3e %12.3e\n",
			             radius, z, mine, relPsi, relGrad );
			worstPsi = std::max( worstPsi, relPsi );
			worstGrad = std::max( worstGrad, relGrad );
		}
	}
	std::fflush( stdout );

	BOOST_TEST( worstPsi < 1.0e-11,
	            "meq::filamentPsi and analytic::CurrentLoop::psi differ by "
	            << worstPsi << ". They are two arrangements of one closed form, "
	            "so this is a transcription error rather than a tolerance" );
	BOOST_TEST( worstGrad < 1.0e-11,
	            "the two gradients differ by " << worstGrad
	            << ". The library's is Carlson throughout and the fixture's "
	            "divides by 1 - k^2; away from the conductor they must still "
	            "agree, and near it Coils.hpp records which one to believe" );
}

/*
 * THE AXIS, WHERE THE LIBRARY REACHES A LIMIT THE FIXTURE DOES NOT.
 *
 * This is the one place the two DELIBERATELY differ, so it is asserted rather
 * than left to be discovered. CurrentLoop.hpp writes
 * dk/dr = k[ 1/( 2r ) - ( a + R )/d^2 ] literally and says of it: *"the
 * 1/( 2r ) is why this is NaN at R = 0. It is a real 1/R and not an artefact:
 * psi ~ R^2 there, so d psi/d R ~ R and the limit exists, but the expression as
 * written does not reach it."*
 *
 * The library's arrangement reaches it. Both brackets carry k^2 as an explicit
 * factor and k^2 = 4ar/d^2 is exactly zero on the axis, so grad_bar psi is
 * ( 0, 0 ) BIT EXACTLY -- not to round-off. That is worth having exactly for
 * the same reason psi( 0, z ) = 0 is: it is the boundary condition the
 * free-boundary problem imposes there.
 *
 * AND THE FLUX q IS STILL NaN, WHICH IS A SEPARATE STATEMENT. q divides that
 * exact zero by R, and 0/0 is not 0. The limit is finite and this does not
 * reach it. It matters because a semicircle centred on the axis MEETS the axis
 * at both ends, so a sweep of such a Gamma samples exactly the point where q is
 * unavailable -- a caller must handle its endpoints rather than discover NaN in
 * a quadrature sum.
 */
BOOST_AUTO_TEST_CASE( the_gradient_is_exactly_zero_on_the_axis_where_the_flux_is_not )
{
	CurrentFilament const filament( 1.5, 0.1, 1.0e6 );

	for ( double z : { -0.8, 0.0, 0.1, 2.0 } )
	{
		BOOST_TEST( meq::filamentPsi( filament, 0.0, z ) == 0.0,
		            "psi is not exactly zero on the axis at z = " << z );

		double dR = 1.0;
		double dZ = 1.0;
		meq::filamentGradPsi( filament, 0.0, z, dR, dZ );
		BOOST_TEST( dR == 0.0,
		            "d psi/d R on the axis at z = " << z << " is " << dR
		            << " and not exactly 0.0. Both brackets carry k^2, which is "
		            "exactly zero there, so anything else means the factored "
		            "form has been replaced by the literal chain rule -- which "
		            "is NaN here, as CurrentLoop.hpp records" );
		BOOST_TEST( dZ == 0.0,
		            "d psi/d z on the axis at z = " << z << " is " << dZ );

		// AND THE FLUX IS NOT. 0/0, and deliberately not special-cased.
		double qR = 0.0;
		double qZ = 0.0;
		meq::filamentFlux( filament, 0.0, z, qR, qZ );
		BOOST_TEST( std::isnan( qR ),
		            "q_r on the axis is " << qR << " rather than NaN. If this "
		            "has become finite, someone has substituted the limit -- "
		            "which is a kindness that hides from a caller sweeping a "
		            "Gamma that MEETS the axis that its endpoints are special" );
		BOOST_TEST( std::isnan( qZ ), "q_z on the axis is " << qZ );
	}

	// The fixture's behaviour, asserted so that the difference above is a
	// measured contrast and not an assumption about someone else's code.
	meq::analytic::CurrentLoop const loop( 1.5, 0.1, 1.0e6 );
	double tR = 0.0;
	double tZ = 0.0;
	loop.gradPsi( 0.0, 0.3, tR, tZ );
	BOOST_TEST( std::isnan( tR ),
	            "analytic::CurrentLoop::dPsiDr is no longer NaN on the axis, so "
	            "the contrast this case draws has gone away and its comment is "
	            "stale" );
}

/*
 * A FILAMENT AS THE LIMIT OF A SHRINKING COIL -- FOR THE GRADIENT THIS TIME.
 *
 * a_thin_coil_approaches_the_filament_at_second_order does this for psi, and
 * took its limit from a very thin COIL rather than from a second
 * implementation, deliberately: it wanted a statement about the cross-section
 * and not about two transcriptions.
 *
 * THIS ONE TAKES THE LIMIT FROM meq::CurrentFilament, and that is the point.
 * The two classes are separate code -- one integrates the derivative kernel
 * over a rectangle at a quadrature order, the other evaluates it once -- so a
 * convention mismatch between them is invisible to either alone. A factor of
 * the area, a sign, a missing mu0, a current density confused with a current:
 * every one of those leaves both classes internally consistent and makes them
 * disagree here. It is the same argument the psi case makes for its own
 * existence, applied across the seam instead of along it.
 */
BOOST_AUTO_TEST_CASE( a_shrinking_coils_gradient_approaches_the_filaments )
{
	double const current = 1.0e6;
	double const centreR = 1.5;
	double const centreZ = 0.1;
	double const fieldR = 2.4;
	double const fieldZ = 0.7;

	CurrentFilament const filament( centreR, centreZ, current );
	double limitR = 0.0;
	double limitZ = 0.0;
	meq::filamentGradPsi( filament, fieldR, fieldZ, limitR, limitZ );
	double const limitScale = std::fabs( limitR ) + std::fabs( limitZ );

	std::printf( "\n  a shrinking coil's GRADIENT against the filament's\n" );
	std::printf( "    %10s %16s %16s %12s %10s\n",
	             "half-size", "d psi/d R", "d psi/d z", "rel", "ratio" );

	double previousDifference = 0.0;
	bool first = true;
	double worst = 0.0;

	for ( double halfSize : { 0.16, 0.08, 0.04, 0.02, 0.01 } )
	{
		Coil const coil( centreR, centreZ, halfSize, halfSize, current );
		double dR = 0.0;
		double dZ = 0.0;
		meq::coilGradPsi( coil, fieldR, fieldZ, dR, dZ );

		double const difference =
			( std::fabs( dR - limitR ) + std::fabs( dZ - limitZ ) )/limitScale;
		double ratio = 0.0;
		if ( !first && difference > 0.0 )
			ratio = previousDifference/difference;

		std::printf( "    %10.4f %16.8e %16.8e %12.3e %10.3f\n",
		             halfSize, dR, dZ, difference, ratio );

		if ( !first && previousDifference > 0.0 && difference > 0.0 )
			BOOST_TEST( ratio > 3.0,
			            "halving the cross-section reduced the gradient's "
			            "difference from the filament by only " << ratio
			            << "; second order demands about 4. A ratio near 1 "
			            "means the two classes disagree by a CONSTANT, which "
			            "is a convention mismatch -- an area, a sign, a mu0 -- "
			            "and not a cross-section effect" );

		previousDifference = difference;
		worst = difference;
		first = false;
	}
	std::fflush( stdout );

	// AND IT ACTUALLY ARRIVES. A rate alone is satisfied by two quantities
	// converging to different limits at second order.
	BOOST_TEST( worst < 1.0e-4,
	            "the thinnest coil's gradient is still " << worst
	            << " from the filament's. The RATE above can be met by two "
	            "sequences approaching different limits, so this is the half "
	            "that says they approach the SAME one" );
}

/*
 * AMPERE'S LAW ON THE FILAMENT, which is FB-2's acceptance identity applied to
 * the class that has no cross-section.
 *
 *     oint ( 1/R ) dpsi/dn dl = -mu0 I
 *
 * Coils.hpp derives the sign and the_outward_flux_is_minus_mu0_times_the_total_current
 * pins it for a rectangle, at 1.07e-08 by central differences of psi. THIS one
 * uses the ANALYTIC gradient, so the only error left is the contour quadrature
 * -- which is why it reaches so much further, and which makes it a check on the
 * gradient rather than on the difference stencil.
 *
 * The contour encloses the filament, and the identity is exact for ANY contour
 * that does: it is Ampere's law, and what is enclosed is the whole current.
 */
BOOST_AUTO_TEST_CASE( amperes_law_holds_on_the_filament )
{
	double const current = 1.0e6;
	CurrentFilament const filament( 1.5, 0.1, current );
	double const mu0 = meq::vacuumPermeability;

	double const rLo = 0.7;
	double const rHi = 2.6;
	double const zLo = -0.9;
	double const zHi = 1.2;

	auto circulation = [ & ]( int panels )
	{
		double total = 0.0;
		double const dr = ( rHi - rLo )/panels;
		double const dz = ( zHi - zLo )/panels;
		for ( int i = 0; i < panels; ++i )
		{
			double const radius = rLo + ( i + 0.5 )*dr;
			double const z = zLo + ( i + 0.5 )*dz;
			double dR = 0.0;
			double dZ = 0.0;

			// The two vertical sides: n = +/- R-hat, dl = dz.
			meq::filamentGradPsi( filament, rHi, z, dR, dZ );
			total += ( dR/rHi )*dz;
			meq::filamentGradPsi( filament, rLo, z, dR, dZ );
			total += ( -dR/rLo )*dz;

			// The two horizontal sides: n = +/- z-hat, dl = dr.
			meq::filamentGradPsi( filament, radius, zHi, dR, dZ );
			total += ( dZ/radius )*dr;
			meq::filamentGradPsi( filament, radius, zLo, dR, dZ );
			total += ( -dZ/radius )*dr;
		}
		return total;
	};

	double const coarse = circulation( 400 );
	double const fine = circulation( 800 );
	// Midpoint is second order in the panel count, so Richardson is
	// ( 4 fine - coarse )/3 -- the same step the gradient test needs and for
	// the same reason.
	double const extrapolated = ( 4.0*fine - coarse )/3.0;
	double const expected = -mu0*current;

	std::printf( "\n  Ampere's law on a filament: oint ( 1/R ) dpsi/dn dl\n" );
	std::printf( "    400 panels        %18.10e\n", coarse );
	std::printf( "    800 panels        %18.10e\n", fine );
	std::printf( "    Richardson        %18.10e\n", extrapolated );
	std::printf( "    -mu0 I            %18.10e\n", expected );
	std::printf( "    relative          %18.3e\n",
	             std::fabs( extrapolated - expected )/std::fabs( expected ) );
	std::fflush( stdout );

	BOOST_TEST( std::fabs( extrapolated - expected )
	            < 1.0e-9*std::fabs( expected ),
	            "the circulation is " << extrapolated << " against -mu0 I = "
	            << expected << ". THE SIGN IS THE THING TO CHECK FIRST: "
	            "Coils.hpp records that the same identity as a circulation of B "
	            "counterclockwise comes out POSITIVE, because phi-hat = "
	            "z-hat x R-hat, and a sign is the thing most likely to be got "
	            "wrong" );
}

/*
 * ExteriorCoilSet: THE SET FOR CONDUCTORS OUTSIDE Gamma, AND WHAT MAKES IT A
 * TYPE OF ITS OWN RATHER THAN A FLAG.
 *
 * The distinguishing property is an ABSENCE -- there is no f() -- and an absence
 * cannot be asserted at run time. What CAN be asserted is that the type is
 * closed under the operations that make sense for it: a mixed set's field is the
 * sum of its members' fields, whichever kind each member is, and the two kinds
 * keep separate index spaces because a single index over a heterogeneous set
 * would have to be decoded before it could be used.
 *
 * THE COMPILE-TIME HALF IS THE REAL GUARD and it is stated here for the record
 * rather than tested: GradShafranovSolver::setExteriorConductors() takes an
 * ExteriorCoilSet, so handing it a meq::CoilSet -- whose f() IS the interior
 * source term, and which therefore describes a conductor the mesh is supposed to
 * reach -- does not compile. Before the type existed it compiled and converged,
 * having silently dropped that conductor's current from the source.
 */
BOOST_AUTO_TEST_CASE( the_exterior_set_sums_rectangles_and_filaments_alike )
{
	double const mu0 = 1.0;

	meq::Coil const rectangle( 2.0, 0.4, 0.10, 0.15, 3.0e5 );
	meq::CurrentFilament const filament( 1.7, -0.6, -1.2e5 );

	meq::ExteriorCoilSet set( mu0 );
	set.add( rectangle );
	set.add( filament );

	BOOST_TEST( set.size() == 2u );
	BOOST_TEST( set.coilCount() == 1u );
	BOOST_TEST( set.filamentCount() == 1u );
	BOOST_TEST( !set.empty() );
	BOOST_TEST( set.totalCurrent() == rectangle.current() + filament.current() );

	// THE SUM IS EXACT, not merely close: psi() adds the same two numbers the
	// free functions return, in the same order, so any difference would be a
	// different quadrature order or a different mu0 rather than round-off.
	for ( double radius : { 0.35, 1.10, 2.05, 3.40 } )
		for ( double z : { -0.90, 0.0, 0.55 } )
		{
			double const want =
				meq::coilPsi( rectangle, radius, z, set.quadratureOrder(), mu0 )
				+ meq::filamentPsi( filament, radius, z, mu0 );
			BOOST_TEST( set.psi( radius, z ) == want,
				"psi at ( " << radius << ", " << z << " ) is " << set.psi( radius, z )
				<< " against a member-by-member sum of " << want );

			double wantR = 0.0;
			double wantZ = 0.0;
			double partR = 0.0;
			double partZ = 0.0;
			meq::coilGradPsi( rectangle, radius, z, wantR, wantZ,
			                  set.quadratureOrder(), mu0 );
			meq::filamentGradPsi( filament, radius, z, partR, partZ, mu0 );
			wantR += partR;
			wantZ += partZ;

			double gotR = 0.0;
			double gotZ = 0.0;
			set.gradPsi( radius, z, gotR, gotZ );
			BOOST_TEST( gotR == wantR );
			BOOST_TEST( gotZ == wantZ );

			// q = grad_bar psi / R, and off the axis that is all it is.
			double qR = 0.0;
			double qZ = 0.0;
			set.flux( radius, z, qR, qZ );
			BOOST_TEST( qR == wantR/radius );
			BOOST_TEST( qZ == wantZ/radius );
		}

	// AN EMPTY SET IS EXACTLY ZERO AND EVALUATES NOTHING, which is what lets a
	// solver hold one unconditionally.
	meq::ExteriorCoilSet const none( mu0 );
	BOOST_TEST( none.empty() );
	BOOST_TEST( none.size() == 0u );
	BOOST_TEST( none.totalCurrent() == 0.0 );
	BOOST_TEST( none.psi( 1.0, 0.2 ) == 0.0 );

	// AND psi( 0, z ) IS 0.0 BIT EXACTLY FOR BOTH KINDS OF MEMBER. That is the
	// condition the free-boundary problem imposes on the axis, and Gamma is a
	// semicircle whose two ends sit there -- so it is worth having exactly
	// rather than to round-off. k^2 = 4 a R/d^2 carries R as a factor.
	for ( double z : { -1.0, 0.0, 0.75 } )
		BOOST_TEST( set.psi( 0.0, z ) == 0.0,
			"psi on the axis at z = " << z << " is " << set.psi( 0.0, z )
			<< " and not exactly zero" );
}

/*
 * clearance(): THE PRECONDITION THE SOLVER COULD NOT CHECK FOR ITSELF.
 *
 * GradShafranovSolver::setExteriorConductors() cannot know where Gamma is -- the
 * DtN arrives in a separate call -- so its header used to say the "must be
 * outside Gamma" requirement "IS NOT CHECKED HERE" and leave it at that. The
 * geometry is knowable the moment both are in hand, and this is the half of it
 * that needs no MFEM.
 *
 * IT MEASURES THE NEAREST POINT AND NOT THE CENTRE, which is the whole reason it
 * is worth having rather than a hypot() at the call site: a coil whose centre
 * clears Gamma while its inboard edge does not is exactly the case a
 * centre-based check waves through, and it is the case where psi_coil stops
 * being Delta*-harmonic inside Gamma.
 */
BOOST_AUTO_TEST_CASE( the_exterior_sets_clearance_is_to_the_nearest_point )
{
	double const rhoGamma = 1.5;

	// COMFORTABLY OUTSIDE. Nearest point of the rectangle to ( 0, 0 ) is
	// ( 1.9, 0.4 ), at 1.9416, so it clears by 0.4416 -- and the CENTRE is at
	// 2.0616, which would have said 0.5616. The two differ by the half-extents,
	// which is the margin being protected.
	meq::ExteriorCoilSet outside;
	outside.add( meq::Coil( 2.0, 0.5, 0.10, 0.10, 1.0 ) );
	BOOST_TEST( outside.clearance( 0.0, rhoGamma )
	            == std::hypot( 1.9, 0.4 ) - rhoGamma,
	            boost::test_tools::tolerance( 1.0e-14 ) );

	// STRADDLING: the centre is outside at 1.55 and the inboard edge is inside
	// at 1.35. A centre-based test passes it and this one does not, which is the
	// case this method exists for.
	meq::ExteriorCoilSet straddling;
	straddling.add( meq::Coil( 1.55, 0.0, 0.20, 0.10, 1.0 ) );
	BOOST_TEST( straddling.clearance( 0.0, rhoGamma ) < 0.0,
		"a coil spanning R in [ 1.35, 1.75 ] reports a clearance of "
		<< straddling.clearance( 0.0, rhoGamma ) << " against Gamma at "
		<< rhoGamma << ", so it reads as outside while its inboard edge is "
		"inside. THE NEAREST POINT is what decides this, not the centre." );

	// A FILAMENT HAS NO EXTENT, so nearest point and centre coincide and the
	// clearance is the plain distance.
	meq::ExteriorCoilSet ring;
	ring.add( meq::CurrentFilament( 2.0, 0.5, 1.0 ) );
	BOOST_TEST( ring.clearance( 0.0, rhoGamma )
	            == std::hypot( 2.0, 0.5 ) - rhoGamma,
	            boost::test_tools::tolerance( 1.0e-14 ) );

	// THE LEAST OVER THE WHOLE SET, mixed kinds included -- one conductor inside
	// Gamma spoils the set however far out the others sit.
	meq::ExteriorCoilSet mixed;
	mixed.add( meq::Coil( 3.0, 0.0, 0.10, 0.10, 1.0 ) );
	mixed.add( meq::CurrentFilament( 0.9, 0.0, 1.0 ) );
	BOOST_TEST( mixed.clearance( 0.0, rhoGamma ) == 0.9 - rhoGamma,
	            boost::test_tools::tolerance( 1.0e-14 ) );

	// THE CENTRE OF Gamma IS AN ARGUMENT, because a half-disc need not be
	// centred on z = 0. Slid up to the coil's own height, the same ring clears
	// by its radius alone.
	BOOST_TEST( ring.clearance( 0.5, rhoGamma ) == 2.0 - rhoGamma,
	            boost::test_tools::tolerance( 1.0e-14 ) );

	// AN EMPTY SET CLEARS EVERYTHING, and says so with an infinity rather than a
	// large number a caller might read as a measurement.
	meq::ExteriorCoilSet const none;
	BOOST_TEST( std::isinf( none.clearance( 0.0, rhoGamma ) ) );
	BOOST_TEST( none.clearance( 0.0, rhoGamma ) > 0.0 );

	// THE REFUSALS.
	BOOST_CHECK_THROW( meq::ExteriorCoilSet( 0.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::ExteriorCoilSet( -1.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( ring.clearance( 0.0, 0.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( ring.clearance( 0.0, -1.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( outside.setQuadratureOrder( 1 ), std::invalid_argument );
	BOOST_CHECK_THROW( outside.coil( 1 ), std::out_of_range );
	BOOST_CHECK_THROW( outside.filament( 0 ), std::out_of_range );
	BOOST_CHECK_THROW( ring.coil( 0 ), std::out_of_range );
}

/*
 * THE CONDUCTOR FIELD IS Delta*-HARMONIC AWAY FROM ITS CONDUCTORS, AND THAT IS
 * THE WHOLE FOUNDATION OF THE SUBTRACTION PATH.
 *
 * The conductor split solves for a REMAINDER: `psi = psi_c + psi_p`, with
 * `psi_c` the conductors' analytic field and `psi_p` what MEQ discretises. That
 * is only a reformulation of the same problem if
 *
 *     Delta*( psi_c ) = 0   everywhere the conductors are not,
 *
 * because then `Delta*( psi_p ) = -mu0 R J_plasma` with the conductor term gone
 * from the right-hand side entirely. If it did not hold, the remainder would
 * carry a source nobody wrote down and the scheme would converge to the wrong
 * machine.
 *
 * **IT IS ASSERTED HERE RATHER THAN ASSUMED, because nothing else in the tree
 * checks it.** `filamentPsi()` is verified against an analytic fixture and
 * Ampere's law, and `ExteriorCoilSet::psi()` against the sum of its members --
 * both of which would pass on a field that satisfied some OTHER equation. This
 * is the one property the subtraction needs and it is a different statement.
 *
 * WHY A FILAMENT IS THE RIGHT TEST CASE AND NOT A RECTANGLE. A filament is the
 * conductor MEQ structurally cannot mesh -- a point source has no
 * finite-element representation as a current density -- so it is the case the
 * subtraction exists for, and it is also the harder test: the field is
 * logarithmically singular at the ring, so a scheme that only worked far away
 * would show up here.
 *
 * Delta* psi = R d/dr( ( 1/R ) dpsi/dr ) + d2psi/dz2, by central differences on
 * the analytic field. The step is chosen relative to the distance to the
 * nearest conductor, so the truncation is uniform across the probes rather than
 * tightest where the field is flattest.
 */
BOOST_AUTO_TEST_CASE( the_conductor_field_is_delta_star_harmonic_off_the_conductors )
{
	meq::ExteriorCoilSet set;
	// Two filaments of opposite sign, so a field that happened to be harmonic
	// for one by symmetry is not trivially so for the pair.
	set.add( meq::CurrentFilament( 1.40, 0.90, 3.0e5 ) );
	set.add( meq::CurrentFilament( 0.75, -1.15, -1.7e5 ) );

	auto deltaStar = [ & ]( double radius, double z, double h )
	{
		// R d/dr( ( 1/R ) dpsi/dr ) expanded as psi_rr - psi_r/R, which avoids
		// differencing a quotient and is the form the solver's own operator is
		// written in.
		double const pr = ( set.psi( radius + h, z ) - set.psi( radius - h, z ) )/( 2.0*h );
		double const prr = ( set.psi( radius + h, z ) - 2.0*set.psi( radius, z )
		                     + set.psi( radius - h, z ) )/( h*h );
		double const pzz = ( set.psi( radius, z + h ) - 2.0*set.psi( radius, z )
		                     + set.psi( radius, z - h ) )/( h*h );
		return prr - pr/radius + pzz;
	};

	/*
	 * THE STEP IS REFINED AND THE RATE ASSERTED, NOT A TOLERANCE.
	 *
	 * THE FIRST VERSION OF THIS CASE ASSERTED 1e-06 AND FAILED AT 3.7e-03 --
	 * and the bar was wrong, not the field. A central second difference at step
	 * h carries O( h^2 ) truncation, so a residual scaled by the field's own
	 * curvature sits at about ( h/L )^2 with L the field's scale length; at
	 * h = 0.02*gap on a scale length of 0.5 that is 1.6e-03, which is what was
	 * printed. Asserting 1e-06 was asserting the instrument.
	 *
	 * A RATE SEPARATES THE TWO CLEANLY where no tolerance can. Truncation falls
	 * by four when the step halves; a field satisfying some OTHER equation
	 * leaves a residual that does not move. That is the same distinction this
	 * tree drew between a derivative and a jump in BorderJacobian.cpp, and it
	 * is drawn the same way.
	 */
	std::printf( "\n  Delta* OF THE CONDUCTOR FIELD, REFINED\n" );
	std::printf( "    %8s %8s %12s %12s %12s %8s\n",
	             "R", "z", "h", "h/2", "h/4", "rate" );

	double worstRate = 99.0;
	for ( double const radius : { 0.45, 0.90, 1.10, 1.75, 2.30 } )
		for ( double const z : { -0.60, 0.0, 0.35, 1.50 } )
		{
			double const gap = std::min(
				std::hypot( radius - 1.40, z - 0.90 ),
				std::hypot( radius - 0.75, z + 1.15 ) );
			double const h = 0.02*gap;
			double const a = std::abs( deltaStar( radius, z, h ) );
			double const b = std::abs( deltaStar( radius, z, h/2.0 ) );
			double const c = std::abs( deltaStar( radius, z, h/4.0 ) );

			// The rate over the WHOLE range rather than one pair, for the
			// reason ExtensionConvergence reads its rate across a sequence:
			// one pair of a noisy quantity is not a rate.
			double const rate = ( a > 0.0 && c > 0.0 )
			                    ? std::log( a/c )/std::log( 4.0 ) : 0.0;
			worstRate = std::min( worstRate, rate );
			std::printf( "    %8.3f %8.3f %12.3e %12.3e %12.3e %8.2f\n",
			             radius, z, a, b, c, rate );
		}
	std::fflush( stdout );

	/*
	 * 1.5 RATHER THAN 2.0, because at h/4 the round-off floor of a second
	 * difference -- O( eps/h^2 ) -- is starting to bite on the probes nearest
	 * the rings, which flattens the last pair. What the bar rules out is a
	 * residual that does not fall at all, which is what a non-harmonic field
	 * gives and which reads as a rate near zero.
	 */
	BOOST_TEST( worstRate > 1.5,
	            "the Delta* residual of the conductor field does not fall with "
	            "the step -- worst rate " << worstRate << " against the 2.0 a "
	            "truncation error gives. A residual that does not refine away "
	            "is a field satisfying a DIFFERENT equation, and the "
	            "subtraction path rests on this one." );

	// AND THE AXIS, EXACTLY. Gamma is a semicircle whose ends sit on R = 0, so
	// psi_c must vanish there BIT exactly or the subtracted Dirichlet datum
	// acquires a spurious value at the two points the free-boundary problem is
	// most sensitive to.
	for ( double const z : { -2.0, -0.5, 0.0, 0.5, 2.0 } )
		BOOST_TEST( set.psi( 0.0, z ) == 0.0 );
}

/*
 * THE ELLIPTICAL COLUMN, WHICH EXISTS TO BE BOUNDED WHERE A FILAMENT IS NOT.
 *
 * meq::ellipsePsi() is the initial guess's plasma. The guess that preceded it
 * carried I_p on a filament at the guessed magnetic axis, which is singular at
 * exactly the point locateAxisPoint() has to find -- so the case that matters
 * is not an accuracy but a BOUNDEDNESS, and the filament is carried alongside
 * as the control that says the instrument can see a divergence at all.
 */
BOOST_AUTO_TEST_CASE( the_elliptical_column_is_bounded_where_a_filament_diverges )
{
	// MAST-U's scale: the guessed axis of examples/mastu-nke.toml and its
	// prescribed current.
	double const centreR = 0.95;
	double const centreZ = 0.0;
	double const semiR = 0.45;
	double const semiZ = 0.70;
	double const current = 6.0e5;

	std::printf( "\n  APPROACHING THE GUESSED AXIS\n" );
	std::printf( "    %10s %14s %14s\n", "distance", "ellipse", "filament" );

	double ellipseLow = 1.0e300;
	double ellipseHigh = 0.0;
	double filamentLow = 1.0e300;
	double filamentHigh = 0.0;

	for ( double const distance : { 3.0e-1, 3.0e-2, 3.0e-3, 3.0e-4 } )
	{
		double const radius = centreR + distance;
		double const ellipse =
			meq::ellipsePsi( radius, centreZ, centreR, centreZ, semiR, semiZ,
			                 current );
		double const filament =
			meq::filamentPsi( radius, centreZ, centreR, centreZ, current );

		std::printf( "    %10.1e %14.6e %14.6e\n", distance, ellipse,
		             filament );

		ellipseLow = std::min( ellipseLow, ellipse );
		ellipseHigh = std::max( ellipseHigh, ellipse );
		filamentLow = std::min( filamentLow, filament );
		filamentHigh = std::max( filamentHigh, filament );
	}
	std::fflush( stdout );

	/*
	 * THE RATIO ACROSS FOUR DECADES OF APPROACH IS THE ASSERTION, not a value
	 * at any one point. psi of a uniform elliptical column is smooth through
	 * its own interior, so closing on the centre changes it by the curvature
	 * of a quadratic over the approach -- a few per cent. psi of a filament
	 * goes as log( 1/distance ) and has no bound at all.
	 */
	BOOST_TEST( ellipseHigh/ellipseLow < 1.3,
	            "the elliptical column is not bounded on its own axis: psi "
	            "spans " << ellipseLow << " to " << ellipseHigh << " over four "
	            "decades of approach. This primitive exists BECAUSE a filament "
	            "does not, and a guess that spikes at the guessed axis puts the "
	            "spike where the axis search has to look" );

	BOOST_TEST( filamentHigh/filamentLow > 3.0,
	            "the FILAMENT control did not diverge, so this case cannot see "
	            "the property it asserts: " << filamentLow << " to "
	            << filamentHigh );

	// AND THE AXIS, EXACTLY, for the reason the conductor case gives: Gamma is
	// a semicircle whose ends sit on R = 0.
	for ( double const z : { -2.0, -0.5, 0.0, 0.5, 2.0 } )
		BOOST_TEST( meq::ellipsePsi( 0.0, z, centreR, centreZ, semiR, semiZ,
		                             current ) == 0.0 );
}

/*
 * AND IT IS THE FIELD OF THAT CURRENT DENSITY, which is what says the pi a b
 * is right and the sign with it. Delta* psi = -mu0 R j_phi, so inside the
 * ellipse it is -mu0 R I/( pi a b ) and outside it is zero -- the same
 * instrument the conductor case uses, read against a NON-ZERO right-hand side
 * for the first time in this file.
 */
BOOST_AUTO_TEST_CASE( the_elliptical_columns_current_density_is_uniform_and_is_i_over_the_area )
{
	double const centreR = 0.95;
	double const centreZ = 0.0;
	double const semiR = 0.45;
	double const semiZ = 0.70;
	double const current = 6.0e5;
	double const density = current/( 3.14159265358979323846*semiR*semiZ );

	auto psi = [ & ]( double radius, double z )
	{
		return meq::ellipsePsi( radius, z, centreR, centreZ, semiR, semiZ, current );
	};

	auto deltaStar = [ & ]( double radius, double z, double h )
	{
		double const pr = ( psi( radius + h, z ) - psi( radius - h, z ) )/( 2.0*h );
		double const prr =
			( psi( radius + h, z ) - 2.0*psi( radius, z ) + psi( radius - h, z ) )/( h*h );
		double const pzz =
			( psi( radius, z + h ) - 2.0*psi( radius, z ) + psi( radius, z - h ) )/( h*h );
		return prr - pr/radius + pzz;
	};

	std::printf( "\n  Delta* OF THE ELLIPTICAL COLUMN\n" );
	std::printf( "    %8s %8s %6s %14s %14s %10s\n",
	             "R", "z", "where", "Delta*", "-mu0 R J", "relative" );

	double worstInside = 0.0;
	double worstOutside = 0.0;

	for ( double const radius : { 0.70, 0.95, 1.20, 1.60, 2.20 } )
		for ( double const z : { -0.85, -0.30, 0.0, 0.40, 1.30 } )
		{
			double const normalised = ( radius - centreR )*( radius - centreR )
			                          /( semiR*semiR )
			                        + ( z - centreZ )*( z - centreZ )
			                          /( semiZ*semiZ );

			// Well clear of the boundary in either direction: the current
			// density jumps across it, so Delta* is genuinely discontinuous
			// there and a centred difference straddling it means nothing.
			if ( normalised > 0.5 && normalised < 2.0 )
				continue;

			bool const inside = normalised < 1.0;
			double const h = 0.01;
			double const measured = deltaStar( radius, z, h );
			double const expected =
				inside ? -meq::vacuumPermeability*radius*density : 0.0;

			// Scaled by the INTERIOR value throughout, so the exterior row is
			// read as a fraction of the thing that is not zero rather than
			// against its own zero.
			double const scale = meq::vacuumPermeability*radius*density;
			double const relative = std::abs( measured - expected )/scale;

			std::printf( "    %8.3f %8.3f %6s %14.6e %14.6e %10.2e\n",
			             radius, z, inside ? "in" : "out", measured, expected,
			             relative );

			if ( inside )
				worstInside = std::max( worstInside, relative );
			else
				worstOutside = std::max( worstOutside, relative );
		}
	std::fflush( stdout );

	BOOST_TEST( worstInside < 1.0e-3,
	            "the current density inside the elliptical column is not "
	            "I/( pi a b ): worst relative departure " << worstInside
	            << ". This is the normalisation and the sign together, and "
	            "nothing else in this file reads Delta* against a non-zero "
	            "right-hand side" );

	BOOST_TEST( worstOutside < 1.0e-3,
	            "the elliptical column carries current OUTSIDE itself: worst "
	            "Delta* residual " << worstOutside << " of the interior value" );
}

/*
 * AND THE FAR FIELD IS THE FILAMENT'S, at second order in the semi-axes --
 * the same statement a_thin_coil_approaches_the_filament_at_second_order makes
 * for a rectangle, and the check that the quadrature is integrating the region
 * it claims to.
 */
BOOST_AUTO_TEST_CASE( a_thin_elliptical_column_approaches_the_filament_at_second_order )
{
	double const centreR = 1.40;
	double const centreZ = 0.20;
	double const current = 3.0e5;

	// Far enough that the multipole correction is the leading error and near
	// enough that it is above round-off.
	double const probeR = 2.60;
	double const probeZ = 0.90;

	double const reference =
		meq::filamentPsi( probeR, probeZ, centreR, centreZ, current );

	std::printf( "\n  A SHRINKING ELLIPTICAL COLUMN AGAINST ITS FILAMENT\n" );
	std::printf( "    %8s %8s %14s %12s %8s\n",
	             "semiR", "semiZ", "psi", "error", "rate" );

	double previous = 0.0;
	double worstRate = 99.0;
	for ( double const shrink : { 1.0, 0.5, 0.25, 0.125 } )
	{
		double const semiR = shrink*0.40;
		double const semiZ = shrink*0.60;
		double const value =
			meq::ellipsePsi( probeR, probeZ, centreR, centreZ, semiR, semiZ,
			                 current );
		double const error = std::abs( value - reference );
		double const rate = previous > 0.0
			? std::log( previous/error )/std::log( 2.0 ) : 0.0;
		if ( previous > 0.0 )
			worstRate = std::min( worstRate, rate );

		std::printf( "    %8.3f %8.3f %14.6e %12.3e %8.2f\n",
		             semiR, semiZ, value, error, rate );
		previous = error;
	}
	std::fflush( stdout );

	BOOST_TEST( worstRate > 1.8,
	            "a shrinking elliptical column does not approach its filament "
	            "at second order -- worst rate " << worstRate << ". The leading "
	            "correction is the quadrupole moment of the cross-section, "
	            "which is O( a^2 ), so anything slower says the quadrature is "
	            "not integrating the ellipse it was given" );
}

BOOST_AUTO_TEST_CASE( the_elliptical_columns_refusals_are_the_contract )
{
	auto call = []( double radius, double z, double centreR, double centreZ,
	                double semiR, double semiZ, int order )
	{
		return meq::ellipsePsi( radius, z, centreR, centreZ, semiR, semiZ, 1.0e5,
		                        order );
	};

	// A negative field radius, which the half-disc mesh reaches to round-off.
	BOOST_CHECK_THROW( call( -1.0e-12, 0.0, 1.0, 0.0, 0.3, 0.4, 16 ),
	                   std::invalid_argument );
	// Exactly zero is the VALUE, not a refusal.
	BOOST_CHECK_NO_THROW( call( 0.0, 0.0, 1.0, 0.0, 0.3, 0.4, 16 ) );

	BOOST_CHECK_THROW( call( 1.5, 0.0, 1.0, 0.0, 0.0, 0.4, 16 ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( call( 1.5, 0.0, 1.0, 0.0, 0.3, -0.4, 16 ),
	                   std::invalid_argument );
	// The ellipse reaching the axis, which is meq::Coil's refusal and
	// meq::CurrentFilament's.
	BOOST_CHECK_THROW( call( 1.5, 0.0, 0.30, 0.0, 0.30, 0.4, 16 ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( call( 1.5, 0.0, 1.0, 0.0, 0.3, 0.4, 1 ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW(
		call( std::numeric_limits<double>::quiet_NaN(), 0.0, 1.0, 0.0, 0.3,
		      0.4, 16 ), std::invalid_argument );
}

/*
 * THE SEAM BETWEEN THE TWO RULES, WHICH IS WHERE A SILENT ERROR WOULD LIVE.
 *
 * meq::ellipsePsi() switches quadrature at the boundary of the ellipse: a
 * chord sweep from the field point inside it, the ellipse's own disc outside.
 * psi itself is continuous there -- a current density with a jump gives a C^1
 * potential -- so ANY step across the boundary is one rule or the other being
 * wrong, and this is the only case in this file that can see it. The timing is
 * printed because this primitive is evaluated once per quadrature point of a
 * projection and its cost is the guess's cost.
 */
BOOST_AUTO_TEST_CASE( the_two_elliptical_sweeps_agree_across_their_own_seam )
{
	double const centreR = 0.95;
	double const centreZ = 0.0;
	double const semiR = 0.45;
	double const semiZ = 0.70;
	double const current = 6.0e5;

	std::printf( "\n  ACROSS THE BOUNDARY OF THE ELLIPSE\n" );
	std::printf( "    %8s %14s %14s %12s %10s\n",
	             "angle", "from inside", "from outside", "step",
	             "relative" );

	/*
	 * EXTRAPOLATED TO THE BOUNDARY FROM EACH SIDE, NOT DIFFERENCED ACROSS IT.
	 *
	 * THE FIRST VERSION OF THIS CASE STRADDLED THE BOUNDARY AND READ 3.7e-02,
	 * AND ALMOST ALL OF THAT WAS psi DOING WHAT psi DOES. Two points a gap
	 * apart differ by the gap times the gradient whether or not the quadrature
	 * is right, so the instrument was measuring the field's own slope and
	 * calling it a seam -- the same species of error as the conductor case's
	 * first tolerance. Two points on ONE side give that side's limit at the
	 * boundary to O( gap^2 ), and the two limits are of the SAME number.
	 */
	double const gap = 1.0e-3;
	double worst = 0.0;
	for ( double const angle : { 0.0, 0.7, 1.6, 2.4, 3.1, 4.0, 5.2 } )
	{
		double const cosine = std::cos( angle );
		double const sine = std::sin( angle );

		auto at = [ & ]( double s )
		{
			return meq::ellipsePsi( centreR + semiR*s*cosine,
			                        centreZ + semiZ*s*sine, centreR,
			                        centreZ, semiR, semiZ, current );
		};

		double const inside = 2.0*at( 1.0 - gap ) - at( 1.0 - 2.0*gap );
		double const outside = 2.0*at( 1.0 + gap ) - at( 1.0 + 2.0*gap );
		double const relative =
			std::abs( inside - outside )/std::abs( inside );
		worst = std::max( worst, relative );

		std::printf( "    %8.2f %14.6e %14.6e %12.3e %10.2e\n",
		             angle, inside, outside, inside - outside, relative );
	}
	std::fflush( stdout );

	/*
	 * THE BAR IS THE DISC SWEEP'S OWN WEAK POINT AND IS SET FROM IT. Just
	 * outside the boundary the kernel is nearly singular immediately inside
	 * the domain of integration, which is the one configuration the disc sweep
	 * is not spectral for; the chord sweep is graded onto that same point and
	 * is the better of the two there. A step of a few parts in 1e4 is that
	 * error, and it is a guess's worth. A step of PER CENT would be a rule
	 * integrating the wrong region.
	 */
	BOOST_TEST( worst < 2.0e-3,
	            "the two elliptical sweeps disagree across the boundary they "
	            "are split at -- worst relative step " << worst << ". psi is "
	            "continuous there, so this is one of the two rules being "
	            "wrong rather than anything physical" );

	auto const start = std::chrono::steady_clock::now();
	int const samples = 2000;
	double sink = 0.0;
	for ( int i = 0; i < samples; ++i )
	{
		// A spiral covering inside, the boundary band and well outside, so the
		// figure is an average over the branches rather than of one of them.
		double const s = 3.0*( i + 0.5 )/samples;
		double const angle = 0.37*i;
		// Clamped at the axis exactly as the driver's guess clamps it: this
		// spiral reaches R < 0, and the mesh does too.
		double const probe =
			std::max( 0.0, centreR + semiR*s*std::cos( angle ) );
		sink += meq::ellipsePsi( probe, centreZ + semiZ*s*std::sin( angle ),
		                         centreR, centreZ, semiR, semiZ, current );
	}
	auto const elapsed = std::chrono::steady_clock::now() - start;
	double const microseconds =
		std::chrono::duration<double, std::micro>( elapsed ).count()/samples;

	std::printf( "\n  ellipsePsi: %.2f us per point over %d points"
	             " ( sink %.6e )\n", microseconds, samples, sink );
	std::fflush( stdout );
}

/// THE WRAPPER'S SLOPES IN R AND z: inside, the wrapped source's plus the
/// coil term's, mu0 j_phi in R inside a coil; the plasma term's alone for the
/// borders; the coil term's outside. Against a ladder of fourth-order
/// differences of the wrapper's own fInsidePlasma(), scaledFInsidePlasma()
/// and fOutsidePlasma() (tests/unit/SlopeLadder.hpp), inside the coil, where
/// the coil term is not zero, and outside it.
BOOST_AUTO_TEST_CASE( the_augmented_slopes_are_the_sum_of_the_plasmas_and_the_coils )
{
	struct Quadratic : meq::Profile
	{
		double operator()( double psi ) const override { return 1.0 + psi*psi; }
		double prime( double psi ) const override { return 2.0*psi; }
		double doublePrime( double ) const override { return 2.0; }
	};
	auto coils = std::make_shared<CoilSet>();
	coils->add( standardCoil() );
	auto const profile = std::make_shared<Quadratic>();
	auto plasma = std::make_shared<meq::NormalisedMHDSource>( profile, profile, 0.9, 1.3 );
	meq::CoilAugmentedNormalisedSource sum( plasma, coils );
	sum.setNormalisation( 0.9, 0.1 );
	sum.setCurrentScale( 1.4 );
	BOOST_TEST_REQUIRE( sum.admitsCutEdge() );
	BOOST_TEST( coils->f( 2.0, 0.0 ) != 0.0 );
	for ( auto point : { std::make_pair( 2.0, 0.0 ), std::make_pair( 1.0, 0.5 ) } )
	{
		double const radius = point.first, z = point.second;
		for ( double psi : { 0.15, 0.5, 0.85 } )
		{
			double dR = 0.0, dZ = 0.0;
			auto check = [ & ]( char const *what, double exact, std::function< double( double ) > const &f )
			{
				meq::tests::SlopeMiss const m = meq::tests::slopeAgainstLadder( exact, f, radius );
				BOOST_CHECK_MESSAGE( m.miss <= m.spread, what << " at R = " << radius << ", z = " << z << ", psi = "
				                     << psi << " is " << exact << ", " << m.miss << " from the ladder against its "
				                     "spread " << m.spread );
			};
			sum.fInsidePlasmaSlopes( radius, z, psi, dR, dZ );
			check( "the inside dF/dR", dR, [ & ]( double d ) { return sum.fInsidePlasma( radius + d, z, psi ); } );
			check( "the inside dF/dz", dZ, [ & ]( double d ) { return sum.fInsidePlasma( radius, z + d, psi ); } );
			sum.scaledFInsidePlasmaSlopes( radius, z, psi, dR, dZ );
			check( "the plasma term's dF/dR", dR,
			       [ & ]( double d ) { return sum.scaledFInsidePlasma( radius + d, z, psi ); } );
			check( "the plasma term's dF/dz", dZ,
			       [ & ]( double d ) { return sum.scaledFInsidePlasma( radius, z + d, psi ); } );
			sum.fOutsidePlasmaSlopes( radius, z, dR, dZ );
			check( "the outside dF/dR", dR, [ & ]( double d ) { return sum.fOutsidePlasma( radius + d, z ); } );
			check( "the outside dF/dz", dZ, [ & ]( double d ) { return sum.fOutsidePlasma( radius, z + d ); } );
		}
	}
}

namespace
{
	/// A fourth-order central difference of @a f at @a x, step @a h: the
	/// reference the closed-form second derivatives are checked against.
	double fourthOrder( std::function<double( double )> const &f, double x, double h )
	{
		return ( 8.0*( f( x + h ) - f( x - h ) ) - ( f( x + 2.0*h ) - f( x - 2.0*h ) ) )/( 12.0*h );
	}
}

/*
 * THE SECOND DERIVATIVES ARE THE GRADIENT'S DERIVATIVES, AND psi_c IS
 * Delta*-HARMONIC (meq::filamentHessianPsi(), meq::coilHessianPsi()): against a
 * fourth-order difference of the analytic gradient (truncation h^4, round-off
 * eps/h: about 1e-10 of the scale at h = 1e-3 of the distance), symmetric in
 * the mixed derivative, and psi_RR - psi_R/R + psi_ZZ = 0 to round-off off
 * the conductors -- the closed form's own identity. Near the axis (R = 1e-2
 * of the loop) as well as at distance. The coil at points outside it, and
 * refused inside.
 */
BOOST_AUTO_TEST_CASE( the_second_derivatives_are_the_gradients_and_harmonic )
{
	struct Point
	{
		double radius, z;
	};
	double const loopRadius = 0.5, loopHeight = 0.4, current = 3.0e5;
	double worstDifference = 0.0, worstHarmonic = 0.0;
	for ( Point const p : { Point{ 0.3, 0.1 }, Point{ 0.05, -0.2 }, Point{ 1.2, 0.7 }, Point{ 0.005, 0.4 },
	                        Point{ 0.45, 0.42 } } )
	{
		double rr = 0.0, rz = 0.0, zz = 0.0;
		meq::filamentHessianPsi( p.radius, p.z, loopRadius, loopHeight, current, rr, rz, zz );
		double const distance = std::hypot( p.radius - loopRadius, p.z - loopHeight );
		double const h = 1.0e-3*std::min( distance, p.radius );
		auto gradient = [ & ]( double radius, double z, int component )
		{
			double gR = 0.0, gZ = 0.0;
			meq::filamentGradPsi( radius, z, loopRadius, loopHeight, current, gR, gZ );
			return component == 0 ? gR : gZ;
		};
		double const dRR = fourthOrder( [ & ]( double r ) { return gradient( r, p.z, 0 ); }, p.radius, h );
		double const dRZ = fourthOrder( [ & ]( double zz2 ) { return gradient( p.radius, zz2, 0 ); }, p.z, h );
		double const dZR = fourthOrder( [ & ]( double r ) { return gradient( r, p.z, 1 ); }, p.radius, h );
		double const dZZ = fourthOrder( [ & ]( double zz2 ) { return gradient( p.radius, zz2, 1 ); }, p.z, h );
		double const scale = std::abs( dRR ) + std::abs( dRZ ) + std::abs( dZZ );
		double const difference = std::max( { std::abs( rr - dRR ), std::abs( rz - dRZ ), std::abs( rz - dZR ),
		                                      std::abs( zz - dZZ ) } )/scale;
		double gR = 0.0, gZ = 0.0;
		meq::filamentGradPsi( p.radius, p.z, loopRadius, loopHeight, current, gR, gZ );
		double const harmonic = std::abs( rr - gR/p.radius + zz )/( std::abs( rr ) + std::abs( gR/p.radius )
		                                                             + std::abs( zz ) );
		BOOST_TEST_MESSAGE( "filament at ( " << p.radius << ", " << p.z << " ): against the difference "
		                    << difference << ", Delta* " << harmonic );
		worstDifference = std::max( worstDifference, difference );
		worstHarmonic = std::max( worstHarmonic, harmonic );
	}
	BOOST_TEST( worstDifference <= 1.0e-8 );
	BOOST_TEST( worstHarmonic <= 1.0e3*std::numeric_limits<double>::epsilon() );

	// A coil, outside it, against its own gradient's difference.
	meq::Coil const coil( 0.6, -0.1, 0.05, 0.08, 2.0e5 );
	for ( Point const p : { Point{ 0.3, 0.0 }, Point{ 0.6, 0.3 }, Point{ 0.9, -0.5 } } )
	{
		double rr = 0.0, rz = 0.0, zz = 0.0;
		meq::coilHessianPsi( coil, p.radius, p.z, rr, rz, zz );
		double const h = 1.0e-4;
		auto gradient = [ & ]( double radius, double z, int component )
		{
			double gR = 0.0, gZ = 0.0;
			meq::coilGradPsi( coil, radius, z, gR, gZ );
			return component == 0 ? gR : gZ;
		};
		double const dRR = fourthOrder( [ & ]( double r ) { return gradient( r, p.z, 0 ); }, p.radius, h );
		double const dRZ = fourthOrder( [ & ]( double zz2 ) { return gradient( p.radius, zz2, 0 ); }, p.z, h );
		double const dZZ = fourthOrder( [ & ]( double zz2 ) { return gradient( p.radius, zz2, 1 ); }, p.z, h );
		double const scale = std::abs( dRR ) + std::abs( dRZ ) + std::abs( dZZ );
		double const difference = std::max( { std::abs( rr - dRR ), std::abs( rz - dRZ ), std::abs( zz - dZZ ) } )
		                          /scale;
		BOOST_TEST_MESSAGE( "coil at ( " << p.radius << ", " << p.z << " ): against the difference " << difference );
		BOOST_TEST( difference <= 1.0e-8 );
	}
	double rr = 0.0, rz = 0.0, zz = 0.0;
	BOOST_CHECK_THROW( meq::coilHessianPsi( coil, 0.6, -0.1, rr, rz, zz ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::filamentHessianPsi( loopRadius, loopHeight, loopRadius, loopHeight, current, rr, rz, zz ),
	                   std::invalid_argument );
}

/*
 * THE THIRD DERIVATIVES ARE THE HESSIAN'S DERIVATIVES, AND HARMONIC'S
 * (meq::filamentThirdPsi(), meq::coilThirdPsi()): against a fourth-order
 * difference of the closed-form Hessian, as the second derivatives are held
 * against the gradient's; each mixed derivative from both orders; and the
 * derivatives of Delta* psi = 0, psi_RRR - psi_RR/R + psi_R/R^2 + psi_RZZ = 0
 * and psi_RRZ - psi_RZ/R + psi_ZZZ = 0, to round-off. What the band's E''
 * moves a node's grad| B | by where the conductors are subtracted.
 */
BOOST_AUTO_TEST_CASE( the_third_derivatives_are_the_hessians_and_harmonic )
{
	struct Point
	{
		double radius, z;
	};
	double const loopRadius = 0.5, loopHeight = 0.4, current = 3.0e5;
	double worstDifference = 0.0, worstHarmonic = 0.0;
	for ( Point const p : { Point{ 0.3, 0.1 }, Point{ 0.05, -0.2 }, Point{ 1.2, 0.7 }, Point{ 0.45, 0.42 } } )
	{
		double rrr = 0.0, rrz = 0.0, rzz = 0.0, zzz = 0.0;
		meq::filamentThirdPsi( p.radius, p.z, loopRadius, loopHeight, current, rrr, rrz, rzz, zzz );
		double const distance = std::hypot( p.radius - loopRadius, p.z - loopHeight );
		double const h = 1.0e-3*std::min( distance, p.radius );
		auto hessian = [ & ]( double radius, double z, int component )
		{
			double rr = 0.0, rz = 0.0, zz = 0.0;
			meq::filamentHessianPsi( radius, z, loopRadius, loopHeight, current, rr, rz, zz );
			return component == 0 ? rr : component == 1 ? rz : zz;
		};
		double const dRRR = fourthOrder( [ & ]( double r ) { return hessian( r, p.z, 0 ); }, p.radius, h );
		double const dRRZ = fourthOrder( [ & ]( double z ) { return hessian( p.radius, z, 0 ); }, p.z, h );
		double const dRZR = fourthOrder( [ & ]( double r ) { return hessian( r, p.z, 1 ); }, p.radius, h );
		double const dRZZ = fourthOrder( [ & ]( double z ) { return hessian( p.radius, z, 1 ); }, p.z, h );
		double const dZZR = fourthOrder( [ & ]( double r ) { return hessian( r, p.z, 2 ); }, p.radius, h );
		double const dZZZ = fourthOrder( [ & ]( double z ) { return hessian( p.radius, z, 2 ); }, p.z, h );
		double const scale = std::abs( dRRR ) + std::abs( dRRZ ) + std::abs( dRZZ ) + std::abs( dZZZ );
		double const difference = std::max( { std::abs( rrr - dRRR ), std::abs( rrz - dRRZ ), std::abs( rrz - dRZR ),
		                                      std::abs( rzz - dRZZ ), std::abs( rzz - dZZR ),
		                                      std::abs( zzz - dZZZ ) } )/scale;
		double gR = 0.0, gZ = 0.0, rr = 0.0, rz = 0.0, zz = 0.0;
		meq::filamentGradPsi( p.radius, p.z, loopRadius, loopHeight, current, gR, gZ );
		meq::filamentHessianPsi( p.radius, p.z, loopRadius, loopHeight, current, rr, rz, zz );
		double const r = p.radius;
		double const inR = std::abs( rrr - rr/r + gR/( r*r ) + rzz )
		                   /( std::abs( rrr ) + std::abs( rr/r ) + std::abs( gR/( r*r ) ) + std::abs( rzz ) );
		double const inZ = std::abs( rrz - rz/r + zzz )/( std::abs( rrz ) + std::abs( rz/r ) + std::abs( zzz ) );
		BOOST_TEST_MESSAGE( "filament at ( " << p.radius << ", " << p.z << " ): against the difference "
		                    << difference << ", Delta*'s derivatives " << inR << ", " << inZ );
		worstDifference = std::max( worstDifference, difference );
		worstHarmonic = std::max( { worstHarmonic, inR, inZ } );
	}
	BOOST_TEST( worstDifference <= 1.0e-8 );
	BOOST_TEST( worstHarmonic <= 1.0e3*std::numeric_limits<double>::epsilon() );

	meq::Coil const coil( 0.6, -0.1, 0.05, 0.08, 2.0e5 );
	for ( Point const p : { Point{ 0.3, 0.0 }, Point{ 0.6, 0.3 }, Point{ 0.9, -0.5 } } )
	{
		double rrr = 0.0, rrz = 0.0, rzz = 0.0, zzz = 0.0;
		meq::coilThirdPsi( coil, p.radius, p.z, rrr, rrz, rzz, zzz );
		double const h = 1.0e-4;
		auto hessian = [ & ]( double radius, double z, int component )
		{
			double rr = 0.0, rz = 0.0, zz = 0.0;
			meq::coilHessianPsi( coil, radius, z, rr, rz, zz );
			return component == 0 ? rr : component == 1 ? rz : zz;
		};
		double const dRRR = fourthOrder( [ & ]( double r ) { return hessian( r, p.z, 0 ); }, p.radius, h );
		double const dRRZ = fourthOrder( [ & ]( double z ) { return hessian( p.radius, z, 0 ); }, p.z, h );
		double const dRZZ = fourthOrder( [ & ]( double z ) { return hessian( p.radius, z, 1 ); }, p.z, h );
		double const dZZZ = fourthOrder( [ & ]( double z ) { return hessian( p.radius, z, 2 ); }, p.z, h );
		double const scale = std::abs( dRRR ) + std::abs( dRRZ ) + std::abs( dRZZ ) + std::abs( dZZZ );
		double const difference = std::max( { std::abs( rrr - dRRR ), std::abs( rrz - dRRZ ), std::abs( rzz - dRZZ ),
		                                      std::abs( zzz - dZZZ ) } )/scale;
		BOOST_TEST_MESSAGE( "coil at ( " << p.radius << ", " << p.z << " ): against the difference " << difference );
		BOOST_TEST( difference <= 1.0e-8 );
	}
	double a = 0.0, b = 0.0, c = 0.0, d = 0.0;
	BOOST_CHECK_THROW( meq::coilThirdPsi( coil, 0.6, -0.1, a, b, c, d ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::filamentThirdPsi( loopRadius, loopHeight, loopRadius, loopHeight, current, a, b, c, d ),
	                   std::invalid_argument );
}
