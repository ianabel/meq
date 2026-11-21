// The mirror's box on the exact cut rule at j = 0: stage CE-8 of
// EDGE-NEWTON-PLAN.md, section 1.9.
//
// A box's plasma lies between two labels, psi_bnd and psi_inner, inside the
// throat |z| <= z_edge, and at j = 0 the source jumps at both labels. Each is
// a moving edge with its own [F], its own edge term J^Gamma and its own
// border's edge part. What this file asserts, on meq::analytic::TwoLabelEdge,
// a manufactured annulus whose source jumps at both labels, in both
// orientations of the span (a mirror's inner label is the smaller flux):
//
//   * ONE ELEMENT: AssembleElementGrad() against a Richardson central
//     difference of AssembleElementVector() on every element either label
//     cuts, at k = 1, 2, 3; and THE CONTROL PER LABEL: that label's edge term
//     off (CutPlasmaEdge::outerLabelEdgeWeight, innerLabelEdgeWeight) fails
//     on its own elements and leaves the other label's passing.
//   * ASSEMBLED: the NPC Jacobian through its own factorisation against a
//     central difference of the NPC residual, at the fixture's floor, with
//     the control per label.
//   * THE BORDERS: psi_inner's column (its c^Gamma at the inner label),
//     psi_bnd's (at the outer), the current row and both corners, against
//     central differences of the bordered residual; and each label's edge
//     parts off failing the column that moves it.
//   * NEWTON, PER COMPONENT, on the bordered solve, psi_inner read at an
//     electrode point and psi_bnd at a limiter point: quadratic with both
//     labels' edge parts, linear with either off.
//   * THE ORDER: psi_h at min( k+1, j+1.5 ) at j = 0, k = 1, 2, 3, cold.
//   * THE DOUBLY CUT ELEMENT (the user's first assumption): named and
//     rejected; refined, and the refined solve converging; and a transient
//     one's handling measured.
//   * THE THROAT (the user's second and third assumptions): a mesh
//     straddling it refused, the alignment tolerance read off its default;
//     the source ratio mu0 a |j_phi|/B on its faces against the closed form,
//     its warning off the default threshold.
//   * A TAU THAT FOLLOWS THE REACTION (setTauFollowsReaction()) on the cut
//     rule: every face point reads c as the certificate classifies it, at
//     both labels, at a throat through the plasma by membership, and beside
//     the conductor split on psi_p,h + I_r psi_c, against the fixed rule's
//     reading as the control; the assembled Jacobian and the border columns,
//     with and without the split, against central differences, each
//     column's face part held above its bound.

#define BOOST_TEST_MODULE MirrorBoxCutRule
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "mfem.hpp"

#include "ConvergenceHarness.hpp"
#include "RoundOffFloor.hpp"
#include "analytic/TwoLabelEdge.hpp"
#include "meq/ConductorField.hpp"
#include "meq/CutRule.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/RotatingSource.hpp"
#include "meq/Source.hpp"

using meq::analytic::TwoLabelEdge;

namespace
{
	/**
	 * TwoLabelEdge AS A BOX SOURCE, in orientation @a sigma: the exact
	 * solution is sigma psi, the labels psi_bnd = 0 and psi_inner = sigma T,
	 * so sigma = -1 is a mirror's span, the inner label the smaller flux.
	 * F reads the labels through psi~ = T( psi - psi_bnd )/( psi_inner - psi_bnd ),
	 * which is the fixture's own psi at the exact labels, so both labels'
	 * columns carry an interior part beside their edge's. The plasma term is
	 * sigma( F_in - b ), scaled by the current scale; the background sigma b
	 * is not, as a coil term is not.
	 */
	class BoxEdgeSource : public meq::NormalisedSource
	{
		public:
			BoxEdgeSource( TwoLabelEdge const &eqIn, double sigmaIn, double axialEdge )
				: eq( eqIn ), sigma( sigmaIn ), axis( sigmaIn*eqIn.innerLabel() )
			{
				setPlasmaSupport( true );
				setPlasmaSupportShape( meq::PlasmaSupportShape::Box, axialEdge );
			}
			double tilde( double psi ) const
			{
				return eq.innerLabel()*( psi - boundary )/( axis - boundary );
			}
			double plasma( double radius, double psi ) const
			{
				return currentScale()*sigma*( eq.inside( radius, tilde( psi ) ) - eq.outside( radius ) );
			}
			double plasmaSlope( double radius, double psi ) const
			{
				return currentScale()*sigma*eq.insideSlope( radius, tilde( psi ) );
			}
			double background( double radius ) const
			{
				return sigma*eq.outside( radius );
			}
			double f( double radius, double z, double psi ) const override
			{
				return background( radius ) + ( insidePlasma( radius, z, psi ) ? plasma( radius, psi ) : 0.0 );
			}
			double dFdPsi( double radius, double z, double psi ) const override
			{
				return insidePlasma( radius, z, psi ) ? dFdPsiInsidePlasma( radius, z, psi ) : 0.0;
			}
			double fOutsidePlasma( double radius, double ) const override
			{
				return background( radius );
			}
			bool admitsCutEdge() const override
			{
				return true;
			}
			double fInsidePlasma( double radius, double, double psi ) const override
			{
				return background( radius ) + plasma( radius, psi );
			}
			double dFdPsiInsidePlasma( double radius, double, double psi ) const override
			{
				return plasmaSlope( radius, psi )*eq.innerLabel()/( axis - boundary );
			}
			double scaledF( double radius, double z, double psi ) const override
			{
				return insidePlasma( radius, z, psi ) ? plasma( radius, psi ) : 0.0;
			}
			double scaledDFdPsi( double radius, double z, double psi ) const override
			{
				return dFdPsi( radius, z, psi );
			}
			double scaledFInsidePlasma( double radius, double, double psi ) const override
			{
				return plasma( radius, psi );
			}
			double scaledDFdPsiInsidePlasma( double radius, double z, double psi ) const override
			{
				return dFdPsiInsidePlasma( radius, z, psi );
			}
			void normalisationDerivativesInsidePlasma( double radius, double, double psi, double &dFdAxis,
			                                           double &dFdBoundary ) const override
			{
				double const span = axis - boundary;
				double const t = tilde( psi );
				double const slope = plasmaSlope( radius, psi );
				dFdAxis = -slope*t/span;
				dFdBoundary = slope*( t - eq.innerLabel() )/span;
			}
			bool normalisationDerivatives( double radius, double z, double psi, double &dFdAxis,
			                               double &dFdBoundary ) const override
			{
				dFdAxis = 0.0;
				dFdBoundary = 0.0;
				if ( insidePlasma( radius, z, psi ) )
					normalisationDerivativesInsidePlasma( radius, z, psi, dFdAxis, dFdBoundary );
				return true;
			}
			void setNormalisation( double psiAxis, double psiBoundary ) override
			{
				axis = psiAxis;
				boundary = psiBoundary;
			}
			using meq::NormalisedSource::setNormalisation;
			double normalisation() const override
			{
				return axis;
			}
			double boundaryNormalisation() const override
			{
				return boundary;
			}

		private:
			TwoLabelEdge eq;
			double sigma;
			double axis;
			double boundary = 0.0;
	};

	meq::tests::Rectangle const box{ 0.5, 1.5, -0.5, 0.5 };

	/// The solves' fixture: TwoLabelEdge at its defaults but for the inner
	/// radius, which the doubly cut case narrows.
	double fixtureInner = 0.15;
	TwoLabelEdge fixtureOf( int j )
	{
		return TwoLabelEdge( j, 1.01, 0.013, 0.3, fixtureInner );
	}

	/// The throat: a mesh line of every n = 8 2^l mesh of the box, beyond the
	/// annulus (|z - z_0| < 0.3), so the exact solution is the box's.
	double const throat = 0.375;

	/// The electrode and the limiter: on the inner and the outer label of the
	/// exact solution, off the mesh's lines.
	double const labelAngle = 0.7;
	double electrodeR( TwoLabelEdge const &eq ) { return eq.centre( 0 ) + eq.inner()*std::cos( labelAngle ); }
	double electrodeZ( TwoLabelEdge const &eq ) { return eq.centre( 1 ) + eq.inner()*std::sin( labelAngle ); }
	double limiterR( TwoLabelEdge const &eq ) { return eq.centre( 0 ) - eq.outer()*std::cos( labelAngle ); }
	double limiterZ( TwoLabelEdge const &eq ) { return eq.centre( 1 ) - eq.outer()*std::sin( labelAngle ); }

	char const *labelName( int label ) { return label == 0 ? "psi_bnd" : "psi_inner"; }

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

	/// A certificate per element: class, label, point count, doubly cut.
	struct Certificate
	{
		int cls = 0;
		int label = 0;
		std::size_t points = 0;
		bool doublyCut = false;
		bool operator==( Certificate const &o ) const
		{
			return cls == o.cls && label == o.label && points == o.points && doublyCut == o.doublyCut;
		}
	};

	std::vector< Certificate > certificatesOf( meq::SourceIntegrator const &integrator,
	                                           mfem::FiniteElementSpace &potential, mfem::Vector const &x,
	                                           int potentialOffset )
	{
		std::vector< Certificate > out;
		mfem::Array< int > dofs;
		for ( int e = 0; e < potential.GetNE(); ++e )
		{
			potential.GetElementVDofs( e, dofs );
			mfem::Vector elfun( dofs.Size() );
			for ( int i = 0; i < dofs.Size(); ++i )
				elfun( i ) = x( potentialOffset + dofs[ i ] );
			meq::CutQuadrature< mfem::real_t > rule;
			Certificate c;
			c.cls = static_cast< int >( integrator.cutElement( *potential.GetFE( e ), elfun, rule, e ) );
			c.label = rule.levelSet;
			c.points = rule.inside.size() + rule.outside.size();
			integrator.classifyElement( *potential.GetFE( e ), elfun, e, &c.doublyCut );
			out.push_back( c );
		}
		return out;
	}

	/**
	 * THE CONDUCTOR SPLIT ON THE FIXTURE: one filament outside the box, its
	 * current set so that psi_c spans @a fraction of T over the box, and the
	 * solved remainder psi_p = sigma psi - psi_c, so the total -- what the
	 * source and the edges read -- is the fixture's.
	 */
	meq::ConductorField splitField( double fraction )
	{
		meq::ConductorField unit;
		unit.add( meq::CurrentFilament( 1.05, 0.56, 1.0 ) );
		double low = std::numeric_limits< double >::infinity(), high = -low;
		for ( int i = 0; i <= 20; ++i )
			for ( int l = 0; l <= 20; ++l )
			{
				double const value = unit.psi( box.minRadius + box.width()*i/20.0,
				                               box.zMin + ( box.zMax - box.zMin )*l/20.0 );
				low = std::min( low, value );
				high = std::max( high, value );
			}
		meq::ConductorField out;
		out.add( meq::CurrentFilament( 1.05, 0.56, fraction*fixtureOf( 0 ).innerLabel()/( high - low ) ) );
		return out;
	}

	/// Whether @a total is inside the box's labels at @a axis and @a boundary
	/// by the certificate's own tests: s( psi - psi_bnd ) > 0 for the outer,
	/// s( psi_inner - psi ) >= 0 for the inner, s the span's sign.
	bool insideLabel( int label, double total, double axis, double boundary )
	{
		double const sign = axis - boundary > 0.0 ? 1.0 : -1.0;
		return label == 0 ? sign*( total - boundary ) > 0.0 : sign*( axis - total ) >= 0.0;
	}

	/// How many face points change their following tau's reading between
	/// @a centre and @a other: admitted or not, or on the following branch or
	/// the floor. Either is a kink of the residual in the state, and a
	/// central difference straddling one reads it rather than the Jacobian.
	int readingChanges( std::vector< meq::GradShafranovSolver::FaceReading > const &centre,
	                    std::vector< meq::GradShafranovSolver::FaceReading > const &other )
	{
		BOOST_REQUIRE( centre.size() == other.size() );
		int changes = 0;
		for ( std::size_t i = 0; i < centre.size(); ++i )
			changes += centre[ i ].admitted != other[ i ].admitted || centre[ i ].following != other[ i ].following
			           ? 1 : 0;
		return changes;
	}
}

/// THE FIXTURE IS ITS OWN SOLUTION: Delta* psi = -F away from both labels,
/// psi at the labels is 0 and T, and the jumps are the closed forms
/// -8 c T^2 a^2 at j = 0 and zero at j = 1.
BOOST_AUTO_TEST_CASE( theTwoLabelFixtureIsItsOwnSolution )
{
	for ( int j : { 0, 1 } )
	{
		TwoLabelEdge const eq = fixtureOf( j );
		double worst = 0.0;
		double scale = 0.0;
		for ( int i = 0; i < 41; ++i )
			for ( int l = 0; l < 41; ++l )
			{
				double const radius = 0.6 + 0.8*i/40.0;
				double const z = -0.4 + 0.8*l/40.0;
				if ( !eq.awayFromLabels( radius, z, 0.01 ) )
					continue;
				worst = std::max( worst, std::abs( eq.deltaStarFD( radius, z ) + eq.f( radius, z ) ) );
				scale = std::max( scale, std::abs( eq.f( radius, z ) ) );
			}
		std::printf( "  j = %d: c = %.6e, T = %.6e, |Delta* psi + F| <= %.3e of max |F| %.3e\n", j,
		             eq.coefficient(), eq.innerLabel(), worst, scale );
		BOOST_TEST( worst < 1.0e-6*scale, "j = " << j << ": the fixture's F is not -Delta* of its psi" );
		BOOST_TEST( std::abs( eq.psi( limiterR( eq ), limiterZ( eq ) ) ) < 1.0e-14 );
		BOOST_TEST( std::abs( eq.psi( electrodeR( eq ), electrodeZ( eq ) ) - eq.innerLabel() ) < 1.0e-14 );
		double const t2 = eq.innerLabel()*eq.innerLabel();
		double const outer = j == 0 ? -8.0*eq.coefficient()*t2*eq.outer()*eq.outer() : 0.0;
		double const inner = j == 0 ? -8.0*eq.coefficient()*t2*eq.inner()*eq.inner() : 0.0;
		for ( double radius : { 0.8, 1.0, 1.2 } )
		{
			BOOST_TEST( std::abs( eq.outerJump( radius ) - outer ) <= 1.0e-9*std::max( 1.0, std::abs( outer ) ),
			            "j = " << j << ": [F] at psi_bnd " << eq.outerJump( radius ) << " against " << outer );
			BOOST_TEST( std::abs( eq.innerJump( radius ) - inner ) <= 1.0e-9*std::max( 1.0, std::abs( inner ) ),
			            "j = " << j << ": [F] at psi_inner " << eq.innerJump( radius ) << " against " << inner );
		}
	}
}

namespace
{
	struct LabelElementCheck
	{
		std::array< int, 2 > cut{ 0, 0 };
		int doublyCut = 0;
		/// relative, over each label's cut elements: the Jacobian, and with
		/// [0] the outer's and [1] the inner's edge term off.
		std::array< double, 2 > worst{ 0.0, 0.0 };
		std::array< std::array< double, 2 >, 2 > worstOff{};
		/// The Richardson difference's own remainder on the same elements and
		/// directions: the combination at the step against the one at half
		/// of it. Reads no Jacobian.
		std::array< double, 2 > truncation{ 0.0, 0.0 };
	};

	LabelElementCheck checkElements( int j, int k, int n, double sigma )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, n );
		mfem::L2_FECollection collection( k, 2, mfem::BasisType::GaussLobatto );
		mfem::FiniteElementSpace space( &mesh, &collection );
		TwoLabelEdge const eq = fixtureOf( j );
		BoxEdgeSource source( eq, sigma, throat );

		meq::CutPlasmaEdge on;
		on.enabled = true;
		meq::CutPlasmaEdge outerOff = on;
		outerOff.outerLabelEdgeWeight = 0.0;
		meq::CutPlasmaEdge innerOff = on;
		innerOff.innerLabelEdgeWeight = 0.0;
		meq::SourceIntegrator cut( source ), noOuter( source ), noInner( source );
		cut.setCutPlasmaEdge( &on );
		noOuter.setCutPlasmaEdge( &outerOff );
		noInner.setCutPlasmaEdge( &innerOff );
		for ( meq::SourceIntegrator *integrator : { &cut, &noOuter, &noInner } )
			integrator->buildCutTables( space );

		mfem::FunctionCoefficient state( [ &eq, sigma ]( mfem::Vector const &x )
		{
			return sigma*eq.psi( x( 0 ), x( 1 ) );
		} );
		// CutSourceJacobian's Richardson step and combination.
		double const step = std::max( 1.0e-4, 0.5*std::pow( static_cast< double >(
			std::numeric_limits< mfem::real_t >::epsilon() ), 0.25 ) )*eq.innerLabel();
		auto difference = [ & ]( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
		                         mfem::Vector const &at, mfem::Vector const &d, double h, mfem::Vector &out )
		{
			mfem::Vector shifted( at ), forward, backward;
			shifted.Add( h, d );
			cut.AssembleElementVector( el, tr, shifted, forward );
			shifted = at;
			shifted.Add( -h, d );
			cut.AssembleElementVector( el, tr, shifted, backward );
			out = forward;
			out -= backward;
			out /= 2.0*h;
		};

		LabelElementCheck check;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::FiniteElement const &el = *space.GetFE( e );
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			mfem::Vector elfun( el.GetDof() );
			el.Project( state, tr, elfun );
			bool doubly = false;
			cut.classifyElement( el, elfun, e, &doubly );
			check.doublyCut += doubly ? 1 : 0;
			meq::CutQuadrature< mfem::real_t > rule;
			if ( cut.cutElement( el, elfun, rule, e ) != meq::CutClass::Cut )
				continue;
			int const label = rule.levelSet;
			++check.cut[ static_cast< std::size_t >( label ) ];
			mfem::DenseMatrix jac, jacOuterOff, jacInnerOff;
			tr.ElementNo = e;
			cut.AssembleElementGrad( el, tr, elfun, jac );
			noOuter.AssembleElementGrad( el, tr, elfun, jacOuterOff );
			noInner.AssembleElementGrad( el, tr, elfun, jacInnerOff );
			for ( int trial = 0; trial < 3; ++trial )
			{
				mfem::Vector d;
				directionOf( trial + e, el.GetDof(), 0, el.GetDof(), d );
				mfem::Vector fine, coarse, finer;
				difference( el, tr, elfun, d, step, fine );
				difference( el, tr, elfun, d, 2.0*step, coarse );
				difference( el, tr, elfun, d, 0.5*step, finer );
				mfem::Vector derivative( fine );
				derivative *= 4.0/3.0;
				derivative.Add( -1.0/3.0, coarse );
				mfem::Vector halved( finer );
				halved *= 4.0/3.0;
				halved.Add( -1.0/3.0, fine );
				double const scale = jac.FNorm();
				halved -= derivative;
				check.truncation[ static_cast< std::size_t >( label ) ] = std::max(
					check.truncation[ static_cast< std::size_t >( label ) ], halved.Norml2()/scale );
				auto miss = [ & ]( mfem::DenseMatrix const &j )
				{
					mfem::Vector applied( el.GetDof() );
					j.Mult( d, applied );
					applied -= derivative;
					return applied.Norml2()/scale;
				};
				std::size_t const l = static_cast< std::size_t >( label );
				check.worst[ l ] = std::max( check.worst[ l ], miss( jac ) );
				check.worstOff[ l ][ 0 ] = std::max( check.worstOff[ l ][ 0 ], miss( jacOuterOff ) );
				check.worstOff[ l ][ 1 ] = std::max( check.worstOff[ l ][ 1 ], miss( jacInnerOff ) );
			}
		}
		return check;
	}
}

/// ONE ELEMENT AT A TIME, at j = 0 and k = 1, 2, 3, in both orientations:
/// each label's cut elements' Jacobian is the derivative of their residual,
/// and the control per label -- one label's edge term off -- fails on that
/// label's elements and nowhere else.
BOOST_AUTO_TEST_CASE( eachLabelsCutElementsJacobianIsTheDerivativeOfItsResidual )
{
	// ONE BOUND IN BOTH BUILDS, THE INSTRUMENT'S OWN ERROR: twice the
	// Richardson difference's remainder measured in this run on the same
	// elements and directions -- the combination at the step less the one at
	// half of it, which is 15/16 of the combination's error where truncation
	// leads and three times it where round-off does, so twice it covers
	// both. The remainder reads no Jacobian, so it cannot hide a wrong one: a
	// missing term is the same at every step. Each label's edge-off control
	// is held to ten times the remainder.
	for ( double sigma : { 1.0, -1.0 } )
		for ( int k : { 1, 2, 3 } )
		{
			LabelElementCheck const check = checkElements( 0, k, 16, sigma );
			for ( int label : { 0, 1 } )
			{
				std::size_t const l = static_cast< std::size_t >( label );
				double const bound = 2.0*check.truncation[ l ];
				std::printf( "  sigma %+.0f, k = %d, %s: %d cut elements, worst %.3e; outer label's edge off %.3e, "
				             "inner's off %.3e (%d doubly cut); the difference's remainder %.3e, the bound %.3e\n",
				             sigma, k, labelName( label ), check.cut[ l ], check.worst[ l ], check.worstOff[ l ][ 0 ],
				             check.worstOff[ l ][ 1 ], check.doublyCut, check.truncation[ l ], bound );
				std::fflush( stdout );
				BOOST_TEST( check.cut[ l ] > 10, labelName( label ) << " cuts too few elements to test anything" );
				BOOST_TEST( check.worst[ l ] < bound,
				            "sigma " << sigma << ", k = " << k << ": an element " << labelName( label )
				            << " cuts has a Jacobian " << check.worst[ l ] << " from a central difference of its "
				            "residual, against " << bound << ". Its edge term reads that label's [F] and sign "
				            "(EDGE-NEWTON-PLAN.md section 1.9)" );
				BOOST_TEST( check.worstOff[ l ][ l ] > 10.0*check.truncation[ l ],
				            "sigma " << sigma << ", k = " << k << ": with " << labelName( label ) << "'s edge term off "
				            "the check on its elements reads " << check.worstOff[ l ][ l ] << ": it cannot see it" );
				BOOST_TEST( check.worstOff[ l ][ 1 - l ] < bound,
				            "sigma " << sigma << ", k = " << k << ": the other label's edge term off moved the "
				            "Jacobian of an element " << labelName( label ) << " cuts, to " << check.worstOff[ l ][ 1 - l ] );
			}
			BOOST_TEST( check.doublyCut == 0, "n = 16 has elements both labels cut at the exact solution" );
		}
}

namespace
{
	struct AssembledCheck
	{
		double worst = 0.0;
		std::array< double, 2 > worstOff{ 0.0, 0.0 };
		int classificationChanges = 0;
		int doublyCut = 0;
		/// With a following tau: face points whose reading changes within
		/// the step (readingChanges()), and how many of the centre's face
		/// points are on the following branch, of how many.
		int readingChanges = 0;
		int following = 0;
		int facePoints = 0;
	};

	/// CutSourceJacobian's assembled check (what production's Newton
	/// differentiates, the NPC residual, through its own factorisation) on
	/// the box, with the control per label; with a following tau of margin
	/// @a theta, and beside the conductor split @a conductors, where given.
	AssembledCheck checkAssembled( int j, int k, int n, double sigma, bool cutRule, double relativeStep,
	                               double phase, double theta = 0.0,
	                               meq::ConductorField const *conductors = nullptr )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, n );
		TwoLabelEdge const eq = fixtureOf( j );
		BoxEdgeSource source( eq, sigma, throat );
		mfem::FunctionCoefficient state( [ &eq, sigma, conductors ]( mfem::Vector const &x )
		{
			return sigma*eq.psi( x( 0 ), x( 1 ) ) - ( conductors ? conductors->psi( x( 0 ), x( 1 ) ) : 0.0 );
		} );
		meq::GradShafranovSolver solver( mesh, k );
		solver.setSource( source );
		if ( conductors )
			solver.setConductorField( *conductors );
		solver.setBoundaryData( state );
		solver.setInitialGuess( state );
		solver.setCutPlasmaEdge( cutRule );
		if ( theta > 0.0 )
			solver.setTauFollowsReaction( theta );
		solver.prepare();

		mfem::Vector at( solver.state() );
		int const size = at.Size();
		int const traceOffset = size - solver.reducedSolution().Size();
		std::vector< bool > isEssential( static_cast< std::size_t >( size ), false );
		mfem::Array< int > const &essential = solver.essentialTraceDofs();
		for ( int i = 0; i < essential.Size(); ++i )
			isEssential[ static_cast< std::size_t >( traceOffset + essential[ i ] ) ] = true;
		double const perturbation = 1.0e-3*eq.innerLabel();
		for ( int i = 0; i < size; ++i )
			if ( !isEssential[ static_cast< std::size_t >( i ) ] )
				at( i ) += perturbation*std::sin( 1.7*i + phase );

		double const step = relativeStep*eq.innerLabel();
		int const directions = 4;
		mfem::FiniteElementSpace &potential = solver.potentialSpace();
		int const potentialOffset = solver.fluxSpace().GetVSize();
		meq::CutPlasmaEdge classifier;
		classifier.enabled = true;
		meq::SourceIntegrator certificate( source );
		certificate.setCutPlasmaEdge( &classifier );
		if ( conductors )
			certificate.setConductorField( conductors );
		certificate.buildCutTables( potential );

		AssembledCheck check;
		auto const centre = certificatesOf( certificate, potential, at, potentialOffset );
		for ( auto const &c : centre )
			check.doublyCut += c.doublyCut ? 1 : 0;
		auto const reading = solver.followingTauReading( at );
		check.facePoints = static_cast< int >( reading.size() );
		for ( auto const &point : reading )
			check.following += point.following ? 1 : 0;
		std::vector< mfem::Vector > d( directions ), differences( directions );
		for ( int trial = 0; trial < directions; ++trial )
		{
			mfem::Vector &direction = d[ static_cast< std::size_t >( trial ) ];
			directionOf( trial, size, 0, size, direction, &isEssential );
			mfem::Vector forward, backward, shifted( at );
			shifted.Add( step, direction );
			auto const plus = certificatesOf( certificate, potential, shifted, potentialOffset );
			check.readingChanges += readingChanges( reading, solver.followingTauReading( shifted ) );
			solver.evaluateResidual( shifted, forward );
			shifted = at;
			shifted.Add( -step, direction );
			auto const minus = certificatesOf( certificate, potential, shifted, potentialOffset );
			check.readingChanges += readingChanges( reading, solver.followingTauReading( shifted ) );
			solver.evaluateResidual( shifted, backward );
			for ( std::size_t e = 0; e < centre.size(); ++e )
				check.classificationChanges += ( !( plus[ e ] == centre[ e ] ) || !( minus[ e ] == centre[ e ] ) ) ? 1 : 0;
			mfem::Vector &difference = differences[ static_cast< std::size_t >( trial ) ];
			difference = forward;
			difference -= backward;
			difference /= 2.0*step;
		}
		auto tangentMiss = [ & ]( meq::CutPlasmaEdge const &settings )
		{
			solver.setCutPlasmaEdge( settings );
			double worst = 0.0;
			for ( int trial = 0; trial < directions; ++trial )
			{
				mfem::Vector tangent;
				solver.solveTangent( at, differences[ static_cast< std::size_t >( trial ) ], nullptr, tangent, 0 );
				tangent += d[ static_cast< std::size_t >( trial ) ];
				worst = std::max( worst, static_cast< double >( tangent.Norml2() ) );
			}
			return worst;
		};
		meq::CutPlasmaEdge settings = solver.cutPlasmaEdge();
		if ( cutRule )
		{
			meq::CutPlasmaEdge off = settings;
			off.outerLabelEdgeWeight = 0.0;
			check.worstOff[ 0 ] = tangentMiss( off );
			off = settings;
			off.innerLabelEdgeWeight = 0.0;
			check.worstOff[ 1 ] = tangentMiss( off );
		}
		check.worst = tangentMiss( settings );
		return check;
	}
}

/// ASSEMBLED, at j = 0 and k = 1, 2, 3, in both orientations: -J^{-1} of the
/// NPC residual's central difference against the direction, read at two
/// steps four apart. A JACOBIAN THAT IS THE RESIDUAL'S DERIVATIVE MISSES BY
/// THE DIFFERENCE'S OWN ERROR, which moves with the step -- sixteen times
/// larger at four times the step where truncation leads, four times smaller
/// where round-off does -- and a missing term does not move: so the miss at
/// the smaller step is held to twice its change between the steps, one
/// bound in both builds, and with either label's edge term off the miss is
/// held to ten times above it.
///
/// WHY THE DIFFERENCE'S OWN ERROR AND NOT A FLOOR. CutSourceJacobian holds its check to three
/// times the fixed rule's at j = 1 on the same fixture; here that comparison
/// changes the source as well as the rule (the margin sets c, 338 at j = 0
/// and 2.7e5 at j = 1). The steps here, 8e-3 and 2e-3 of T, are where the
/// difference's truncation leads: at 2e-3 and 5e-4 round-off already reads
/// at k = 3 (M-472). THE PRECONDITION: no element changes its cut within
/// either step, asserted; the perturbation's phase is the first of five that
/// meets it, and failing all five the steps are halved, since an element on a
/// vertex within the step reads the rule switching and not the Jacobian.
BOOST_AUTO_TEST_CASE( theAssembledJacobianIsTheDerivativeAtBothLabels )
{
	for ( double sigma : { 1.0, -1.0 } )
		for ( int k : { 1, 2, 3 } )
		{
			AssembledCheck checks[ 2 ];
			double steps[ 2 ] = { 0.0, 0.0 };
			double phase = 0.0;
			bool met = false;
			// The precondition, relaxed by the perturbation's phase and then by
			// the steps' scale, never by the bound.
			for ( double scale : { 1.0, 0.5 } )
				for ( double candidate : { 0.4, 1.1, 2.3, 3.7, 5.2 } )
				{
					if ( met )
						break;
					steps[ 0 ] = 8.0e-3*scale;
					steps[ 1 ] = 2.0e-3*scale;
					checks[ 0 ] = checkAssembled( 0, k, 16, sigma, true, steps[ 0 ], candidate );
					checks[ 1 ] = checkAssembled( 0, k, 16, sigma, true, steps[ 1 ], candidate );
					if ( checks[ 0 ].classificationChanges == 0 && checks[ 1 ].classificationChanges == 0 )
					{
						phase = candidate;
						met = true;
					}
				}
			double const ratio = std::log( steps[ 0 ]/steps[ 1 ] );
			BOOST_TEST_REQUIRE( met, "sigma " << sigma << ", k = " << k << ": every phase moves an element's cut "
			                    "within the step" );
			double const order = std::log( checks[ 0 ].worst/checks[ 1 ].worst )/ratio;
			double const orderOff[ 2 ] = {
				std::log( checks[ 0 ].worstOff[ 0 ]/checks[ 1 ].worstOff[ 0 ] )/ratio,
				std::log( checks[ 0 ].worstOff[ 1 ]/checks[ 1 ].worstOff[ 1 ] )/ratio };
			std::printf( "  sigma %+.0f, k = %d, phase %.1f: misses %.3e, %.3e at steps %.0e, %.0e of T, order %.2f; "
			             "outer label's edge off %.3e, %.3e, order %.2f; inner's off %.3e, %.3e, order %.2f\n",
			             sigma, k, phase, checks[ 0 ].worst, checks[ 1 ].worst, steps[ 0 ], steps[ 1 ], order,
			             checks[ 0 ].worstOff[ 0 ], checks[ 1 ].worstOff[ 0 ], orderOff[ 0 ], checks[ 0 ].worstOff[ 1 ],
			             checks[ 1 ].worstOff[ 1 ], orderOff[ 1 ] );
			std::fflush( stdout );
			double const instrument = std::abs( checks[ 0 ].worst - checks[ 1 ].worst );
			std::printf( "    the difference's own error, its change between the steps: %.3e\n", instrument );
			BOOST_TEST( checks[ 1 ].worst <= 2.0*instrument, "sigma " << sigma << ", k = " << k << ": the NPC "
			            "Jacobian misses by " << checks[ 1 ].worst << ", and the difference moves by only " << instrument
			            << " between the steps: the miss is not the difference's, so a term is missing. In single, if "
			            "the edge-off controls also fail, the difference is under the residual's evaluation round-off "
			            "(M-481; TODO, SINGLE PRECISION AT DOUBLE'S STANDARD)" );
			for ( int label : { 0, 1 } )
			{
				std::size_t const l = static_cast< std::size_t >( label );
				BOOST_TEST( checks[ 1 ].worstOff[ l ] > 10.0*instrument, "sigma " << sigma << ", k = " << k << ": with "
				            << labelName( label ) << "'s edge term off the miss, " << checks[ 1 ].worstOff[ l ]
				            << ", is within ten times the difference's own error, " << instrument << ". In single that "
				            "is the residual's evaluation round-off (M-481; TODO, SINGLE "
				            "PRECISION AT DOUBLE'S STANDARD)" );
			}
		}
}

namespace
{
	struct BorderCheck
	{
		std::array< int, 2 > cut{ 0, 0 };
		int classificationChanges = 0;
		/// With a following tau: face points whose reading changes within a
		/// label's or the scale's step, how many of the centre's are on the
		/// following branch of how many, and each column's face part -- the
		/// column less a twin solver's with no following tau at the same
		/// state -- relative to the column.
		int readingChanges = 0;
		int following = 0;
		int facePoints = 0;
		double axisFacePart = 0.0, boundaryFacePart = 0.0, currentFacePart = 0.0;
		double axisColumn = 0.0, boundaryColumn = 0.0, currentColumn = 0.0;
		double currentRow = 0.0, axisCorner = 0.0, boundaryCorner = 0.0;
		/// [l]: with label l's edge parts off.
		std::array< double, 2 > axisColumnOff{}, boundaryColumnOff{}, currentRowOff{}, axisCornerOff{},
			boundaryCornerOff{};
	};

	/// Of T, the smaller of the two steps the border check reads:
	/// cbrt( eps )/16, 3.8e-07 in double and 3.1e-04 in single, the larger a
	/// quarter of the central difference's balance of truncation against
	/// round-off, so that no element changes its cut within either.
	double const borderStep = std::cbrt( static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() ) )/16.0;

	/// CutBorderJacobian's checkBorders() on the box: each column and row
	/// against a central difference of the bordered residual at the exact
	/// labels, psi_inner in the axis slot.
	BorderCheck checkBorders( int k, int n, double sigma, double relativeStep = borderStep, double theta = 0.0,
	                          meq::ConductorField const *conductors = nullptr )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, n );
		TwoLabelEdge const eq = fixtureOf( 0 );
		BoxEdgeSource source( eq, sigma, throat );
		mfem::FunctionCoefficient state( [ &eq, sigma, conductors ]( mfem::Vector const &x )
		{
			return sigma*eq.psi( x( 0 ), x( 1 ) ) - ( conductors ? conductors->psi( x( 0 ), x( 1 ) ) : 0.0 );
		} );
		auto pose = [ & ]( meq::GradShafranovSolver &solver, double margin )
		{
			solver.setSource( source, sigma*eq.innerLabel() );
			solver.setAxisFluxPoint( electrodeR( eq ), electrodeZ( eq ) );
			solver.setBoundaryFluxPoint( limiterR( eq ), limiterZ( eq ) );
			solver.setBoundaryFluxInitial( 0.0 );
			solver.setPlasmaCurrent( 1.0 );
			if ( conductors )
				solver.setConductorField( *conductors );
			solver.setBoundaryData( state );
			solver.setInitialGuess( state );
			solver.setCutPlasmaEdge( true );
			if ( margin > 0.0 )
				solver.setTauFollowsReaction( margin );
			solver.prepare();
		};
		meq::GradShafranovSolver solver( mesh, k );
		pose( solver, theta );

		double const axis = sigma*eq.innerLabel();
		double const boundary = 0.0;
		double const scale = 1.0;
		auto labels = [ & ]( double a, double b, double c )
		{
			source.setNormalisation( a, b );
			source.setCurrentScale( c );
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
				at( i ) += 1.0e-3*eq.innerLabel()*std::sin( 1.7*i + 0.4 );

		mfem::FiniteElementSpace &potential = solver.potentialSpace();
		meq::CutPlasmaEdge classifier;
		classifier.enabled = true;
		meq::SourceIntegrator certificate( source );
		certificate.setCutPlasmaEdge( &classifier );
		if ( conductors )
			certificate.setConductorField( conductors );
		certificate.buildCutTables( potential );

		BorderCheck check;
		labels( axis, boundary, scale );
		auto const centre = certificatesOf( certificate, potential, at, potentialOffset );
		for ( auto const &c : centre )
			if ( c.cls == static_cast< int >( meq::CutClass::Cut ) )
				++check.cut[ static_cast< std::size_t >( c.label ) ];
		auto const reading = solver.followingTauReading( at );
		check.facePoints = static_cast< int >( reading.size() );
		for ( auto const &point : reading )
			check.following += point.following ? 1 : 0;
		auto changes = [ & ]( mfem::Vector const &x )
		{
			auto const other = certificatesOf( certificate, potential, x, potentialOffset );
			for ( std::size_t e = 0; e < centre.size(); ++e )
				check.classificationChanges += other[ e ] == centre[ e ] ? 0 : 1;
			if ( theta > 0.0 )
				check.readingChanges += readingChanges( reading, solver.followingTauReading( x ) );
		};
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
		double const h = relativeStep*eq.innerLabel();
		mfem::Vector up, down;
		auto residualDifference = [ & ]( double da, double db, double dc )
		{
			labels( axis + da, boundary + db, scale + dc );
			changes( at );
			solver.evaluateResidual( at, up );
			labels( axis - da, boundary - db, scale - dc );
			changes( at );
			solver.evaluateResidual( at, down );
			labels( axis, boundary, scale );
			mfem::Vector difference( up );
			difference -= down;
			difference /= 2.0*( da + db + dc );
			return difference;
		};
		mfem::Vector const dAxis = residualDifference( h, 0.0, 0.0 );
		mfem::Vector const dBoundary = residualDifference( 0.0, h, 0.0 );
		mfem::Vector const dScale = residualDifference( 0.0, 0.0, relativeStep );
		auto currentDifference = [ & ]( double da, double db )
		{
			labels( axis + da, boundary + db, scale );
			changes( at );
			double const plus = solver.assemblePlasmaCurrent( at );
			labels( axis - da, boundary - db, scale );
			changes( at );
			double const minus = solver.assemblePlasmaCurrent( at );
			labels( axis, boundary, scale );
			return ( plus - minus )/( 2.0*( da + db ) );
		};
		double const currentAxis = currentDifference( h, 0.0 );
		double const currentBoundary = currentDifference( 0.0, h );
		mfem::Vector d;
		directionOf( 0, size, potentialOffset, potentialEnd, d );
		double currentAlong = 0.0;
		{
			mfem::Vector shifted( at );
			shifted.Add( h, d );
			changes( shifted );
			double const plus = solver.assemblePlasmaCurrent( shifted );
			shifted = at;
			shifted.Add( -h, d );
			changes( shifted );
			double const minus = solver.assemblePlasmaCurrent( shifted );
			currentAlong = ( plus - minus )/( 2.0*h );
		}

		double rowScale = 0.0;
		struct Pieces
		{
			double axisColumn, boundaryColumn, currentRow, axisCorner, boundaryCorner;
		};
		auto assembled = [ & ]( double outerWeight, double innerWeight, bool all ) -> Pieces
		{
			meq::CutPlasmaEdge settings = solver.cutPlasmaEdge();
			settings.outerLabelEdgeWeight = outerWeight;
			settings.innerLabelEdgeWeight = innerWeight;
			solver.setCutPlasmaEdge( settings );
			labels( axis, boundary, scale );
			mfem::Vector column;
			Pieces out{};
			BOOST_REQUIRE( solver.assembleNormalisationColumn( at, true, column ) );
			out.axisColumn = relative( column, dAxis );
			BOOST_REQUIRE( solver.assembleNormalisationColumn( at, false, column ) );
			out.boundaryColumn = relative( column, dBoundary );
			if ( all )
			{
				solver.assembleCurrentColumn( at, column );
				check.currentColumn = relative( column, dScale );
			}
			mfem::Vector row;
			solver.assembleCurrentRow( at, row );
			if ( all )
				rowScale = row.Norml2();
			out.currentRow = std::abs( ( row*d ) - currentAlong )/rowScale;
			double againstAxis = 0.0, againstBoundary = 0.0;
			solver.assembleCurrentNormalisationCorner( at, againstAxis, againstBoundary );
			out.axisCorner = std::abs( againstAxis - currentAxis )/std::abs( againstAxis );
			out.boundaryCorner = std::abs( againstBoundary - currentBoundary )/std::abs( againstBoundary );
			return out;
		};
		Pieces const on = assembled( 1.0, 1.0, true );
		if ( theta > 0.0 )
		{
			// The face part: the same columns on a twin with no following tau.
			meq::GradShafranovSolver plain( mesh, k );
			pose( plain, 0.0 );
			labels( axis, boundary, scale );
			mfem::Vector followed, without;
			auto part = [ & ]( mfem::Vector const &a, mfem::Vector const &b )
			{
				double difference = 0.0, norm = 0.0;
				for ( int i = potentialOffset; i < potentialEnd; ++i )
				{
					difference += ( a( i ) - b( i ) )*( a( i ) - b( i ) );
					norm += a( i )*a( i );
				}
				return std::sqrt( difference/norm );
			};
			for ( bool axisSlot : { true, false } )
			{
				BOOST_REQUIRE( solver.assembleNormalisationColumn( at, axisSlot, followed ) );
				BOOST_REQUIRE( plain.assembleNormalisationColumn( at, axisSlot, without ) );
				( axisSlot ? check.axisFacePart : check.boundaryFacePart ) = part( followed, without );
			}
			solver.assembleCurrentColumn( at, followed );
			plain.assembleCurrentColumn( at, without );
			check.currentFacePart = part( followed, without );
		}
		check.axisColumn = on.axisColumn;
		check.boundaryColumn = on.boundaryColumn;
		check.currentRow = on.currentRow;
		check.axisCorner = on.axisCorner;
		check.boundaryCorner = on.boundaryCorner;
		for ( int label : { 0, 1 } )
		{
			Pieces const off = assembled( label == 0 ? 0.0 : 1.0, label == 1 ? 0.0 : 1.0, false );
			std::size_t const l = static_cast< std::size_t >( label );
			check.axisColumnOff[ l ] = off.axisColumn;
			check.boundaryColumnOff[ l ] = off.boundaryColumn;
			check.currentRowOff[ l ] = off.currentRow;
			check.axisCornerOff[ l ] = off.axisCorner;
			check.boundaryCornerOff[ l ] = off.boundaryCorner;
		}
		if ( theta > 0.0 )
			std::printf( "  theta %.1f%s: %d of %d face points following, %d reading changes; the columns' face "
			             "parts psi_inner %.3e, psi_bnd %.3e, current %.3e\n",
			             theta, conductors ? ", the conductor split" : "", check.following, check.facePoints,
			             check.readingChanges, check.axisFacePart, check.boundaryFacePart, check.currentFacePart );
		std::printf( "  sigma %+.0f, k = %d, n = %d: %d elements cut at psi_bnd, %d at psi_inner, %d changes\n"
		             "    psi_inner column %.3e (outer off %.3e, inner off %.3e)\n"
		             "    psi_bnd column   %.3e (outer off %.3e, inner off %.3e)\n"
		             "    current column %.3e; current row %.3e (outer off %.3e, inner off %.3e)\n"
		             "    corner psi_inner %.3e (outer off %.3e, inner off %.3e); psi_bnd %.3e (outer off %.3e, "
		             "inner off %.3e)\n",
		             sigma, k, n, check.cut[ 0 ], check.cut[ 1 ], check.classificationChanges, check.axisColumn,
		             check.axisColumnOff[ 0 ], check.axisColumnOff[ 1 ], check.boundaryColumn,
		             check.boundaryColumnOff[ 0 ], check.boundaryColumnOff[ 1 ], check.currentColumn,
		             check.currentRow, check.currentRowOff[ 0 ], check.currentRowOff[ 1 ], check.axisCorner,
		             check.axisCornerOff[ 0 ], check.axisCornerOff[ 1 ], check.boundaryCorner,
		             check.boundaryCornerOff[ 0 ], check.boundaryCornerOff[ 1 ] );
		std::fflush( stdout );
		return check;
	}
}

/// EVERY BORDER COLUMN AND ROW AT BOTH LABELS IS THE BORDERED RESIDUAL'S
/// DERIVATIVE at j = 0, k = 1, 2, 3, in both orientations: psi_inner's column
/// with its c^Gamma at the inner label, psi_bnd's at the outer, the current
/// row with both, and each corner with its own label's; and each label's edge
/// parts off fail exactly the pieces that label moves.
BOOST_AUTO_TEST_CASE( bothLabelsBorderColumnsAreTheBorderedResidualsDerivatives )
{
	// ONE BOUND IN BOTH BUILDS: each piece read at two steps four apart,
	// borderStep and four times it. A piece that is the derivative misses by
	// the difference's error, which moves with the step (sixteen times where
	// truncation leads, a quarter where round-off does), and by the cut
	// rule's own error's derivative, which does not -- R5's tolerance, 1e-12
	// in double, read at 1e-11 to 2e-10 on the current row and the corners --
	// and a missing part does not move either but is O( 1 ). So each piece's
	// miss at the smaller step is held to twice its change between the steps
	// plus the 5e-7 MEQ needs, and each label's edge parts off to ten times
	// above that.
	for ( double sigma : { 1.0, -1.0 } )
		for ( int k : { 1, 2, 3 } )
		{
			BorderCheck const c = checkBorders( k, 16, sigma, borderStep );
			BorderCheck const wide = checkBorders( k, 16, sigma, 4.0*borderStep );
			BOOST_TEST_REQUIRE( ( c.classificationChanges == 0 && wide.classificationChanges == 0 ),
			                    "an element changes its cut within the step" );
			BOOST_TEST( ( c.cut[ 0 ] > 10 && c.cut[ 1 ] > 10 ) );
			std::string const where = "sigma " + std::to_string( static_cast< int >( sigma ) ) + ", k = "
			                          + std::to_string( k ) + ": ";
			auto holds = [ & ]( char const *piece, double miss, double wider, double onOff, double otherOff,
			                    bool otherBlind )
			{
				double const instrument = 2.0*std::abs( wider - miss ) + 5.0e-7;
				std::printf( "    %s: miss %.3e, the bound %.3e; own edge off %.3e, the other label's off %.3e\n",
				             piece, miss, instrument, onOff, otherOff );
				BOOST_TEST( miss <= instrument, where << piece << " misses by " << miss << " against twice the "
				            "difference's change between the steps and 5e-7, " << instrument << ": a part is missing. "
				            "In single the step-independent part is the cut rule's own error moving with the "
				            "interface, which R5 locates to 64 eps, 7.6e-06 (CutRuleOptions::interfaceTolerance): "
				            "the cut rule's geometry in real_t, open in TODO, FIRST (CE-8)" );
				BOOST_TEST( onOff > 10.0*instrument, where << piece << " cannot see its own label's edge part: off it "
				            "misses by " << onOff << " against the difference's own error " << instrument );
				if ( otherBlind )
					BOOST_TEST( otherOff <= instrument, where << piece << " read the other label's edge part: "
					            << otherOff );
			};
			holds( "psi_inner's column", c.axisColumn, wide.axisColumn, c.axisColumnOff[ 1 ], c.axisColumnOff[ 0 ],
			       true );
			holds( "psi_bnd's column", c.boundaryColumn, wide.boundaryColumn, c.boundaryColumnOff[ 0 ],
			       c.boundaryColumnOff[ 1 ], true );
			holds( "the current row, outer", c.currentRow, wide.currentRow, c.currentRowOff[ 0 ], 0.0, false );
			holds( "the current row, inner", c.currentRow, wide.currentRow, c.currentRowOff[ 1 ], 0.0, false );
			holds( "the psi_inner corner", c.axisCorner, wide.axisCorner, c.axisCornerOff[ 1 ], 0.0, false );
			holds( "the psi_bnd corner", c.boundaryCorner, wide.boundaryCorner, c.boundaryCornerOff[ 0 ], 0.0, false );
			double const currentInstrument = 2.0*std::abs( wide.currentColumn - c.currentColumn ) + 5.0e-7;
			BOOST_TEST( c.currentColumn <= currentInstrument, where << "the current column misses by "
			            << c.currentColumn << " and the difference moves by only " << currentInstrument );
		}
}

namespace
{
	/// The following tau's margin on the fixture: setTauFollowsReaction()'s
	/// theta, at which the following branch carries PROVISIONAL.
	double const followingTheta = 10.0;

	/// A throat through the plasma: a mesh line of every n = 8 2^l mesh of
	/// the box that the annulus crosses (|z - z_0| < 0.3), so that face points
	/// lie on the plane with the plasma's labels admitting them on both sides.
	double const throatThroughPlasma = 0.25;

	struct ReadingCheck
	{
		int points = 0, admitted = 0, following = 0, doublyCut = 0;
		/// Face points read in, or out, against the certificate's
		/// classification of the point, and points read with c != 0 that the
		/// certificate puts outside.
		int mismatches = 0, readOutside = 0;
		/// The largest |total - ( psi_p,h + I_r psi_c )| over the points,
		/// relative to T: the face term's total against the level set's.
		double totalMiss = 0.0;
		/// Where the fixed rule's reading -- the exact psi_c, the plane
		/// |z| <= z_edge -- classifies a point otherwise than the cut rule:
		/// by the throat, and by the conductor flux.
		int throatDisagrees = 0, exactDisagrees = 0;
	};

	/// followingTauReading() at a perturbed fixture state against the
	/// certificate's classification of each face point: an element Outside
	/// or Inside is that at every point, a cut one is its cutting label's side
	/// read on psi_p,h + I_r psi_c by its own shapes, a doubly cut one both
	/// labels' sides.
	ReadingCheck checkReading( int k, int n, double sigma, double throatAt, meq::ConductorField const *conductors,
	                           int interpolantDegree )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, n );
		TwoLabelEdge const eq = fixtureOf( 0 );
		BoxEdgeSource source( eq, sigma, throatAt );
		mfem::FunctionCoefficient state( [ &eq, sigma, conductors ]( mfem::Vector const &x )
		{
			return sigma*eq.psi( x( 0 ), x( 1 ) ) - ( conductors ? conductors->psi( x( 0 ), x( 1 ) ) : 0.0 );
		} );
		meq::CutPlasmaEdge on;
		on.enabled = true;
		if ( conductors )
			on.conductorInterpolantDegree = interpolantDegree;
		meq::GradShafranovSolver solver( mesh, k );
		solver.setSource( source );
		if ( conductors )
			solver.setConductorField( *conductors );
		solver.setBoundaryData( state );
		solver.setInitialGuess( state );
		solver.setCutPlasmaEdge( on );
		solver.setTauFollowsReaction( followingTheta );
		solver.prepare();

		mfem::Vector at( solver.state() );
		int const size = at.Size();
		int const traceOffset = size - solver.reducedSolution().Size();
		std::vector< bool > isEssential( static_cast< std::size_t >( size ), false );
		mfem::Array< int > const &essential = solver.essentialTraceDofs();
		for ( int i = 0; i < essential.Size(); ++i )
			isEssential[ static_cast< std::size_t >( traceOffset + essential[ i ] ) ] = true;
		for ( int i = 0; i < size; ++i )
			if ( !isEssential[ static_cast< std::size_t >( i ) ] )
				at( i ) += 1.0e-3*eq.innerLabel()*std::sin( 1.7*i + 0.4 );

		mfem::FiniteElementSpace &potential = solver.potentialSpace();
		int const potentialOffset = solver.fluxSpace().GetVSize();
		meq::CutPlasmaEdge classifier = on;
		meq::SourceIntegrator certificate( source );
		certificate.setCutPlasmaEdge( &classifier );
		if ( conductors )
			certificate.setConductorField( conductors );
		certificate.buildCutTables( potential );
		auto const certificates = certificatesOf( certificate, potential, at, potentialOffset );

		double const axis = source.normalisation();
		double const boundary = source.boundaryNormalisation();
		ReadingCheck check;
		for ( auto const &c : certificates )
			check.doublyCut += c.doublyCut ? 1 : 0;
		mfem::Array< int > dofs;
		mfem::Vector shape, centre;
		for ( auto const &point : solver.followingTauReading( at ) )
		{
			++check.points;
			check.admitted += point.admitted ? 1 : 0;
			check.following += point.following ? 1 : 0;
			int const e = point.element;
			mfem::FiniteElement const &el = *potential.GetFE( e );
			potential.GetElementVDofs( e, dofs );
			std::vector< double > const shift = certificate.conductorInterpolant( e );
			mfem::IntegrationPoint ip;
			ip.Set2( point.x, point.y );
			shape.SetSize( el.GetDof() );
			el.CalcShape( ip, shape );
			double level = 0.0;
			for ( int i = 0; i < dofs.Size(); ++i )
				level += shape( i )*( at( potentialOffset + dofs[ i ] )
				                      + ( shift.empty() ? 0.0 : shift[ static_cast< std::size_t >( i ) ] ) );
			check.totalMiss = std::max( check.totalMiss, std::abs( point.total - level )/eq.innerLabel() );

			Certificate const &c = certificates[ static_cast< std::size_t >( e ) ];
			bool expected = false;
			if ( c.cls == static_cast< int >( meq::CutClass::Cut ) )
				expected = insideLabel( c.label, level, axis, boundary );
			else if ( c.cls == static_cast< int >( meq::CutClass::Inside ) )
				expected = !c.doublyCut || ( insideLabel( 0, level, axis, boundary )
				                             && insideLabel( 1, level, axis, boundary ) );
			check.mismatches += point.admitted != expected ? 1 : 0;
			check.readOutside += !expected && point.reaction != 0.0 ? 1 : 0;

			// The fixed rule's reading of the same point, by its two parts.
			mfem::IsoparametricTransformation map;
			mesh.GetElementTransformation( e, &map );
			map.Transform( mfem::Geometries.GetCenter( mesh.GetElementBaseGeometry( e ) ), centre );
			bool const member = std::abs( centre( 1 ) ) <= throatAt;
			bool const plane = std::abs( point.z ) <= throatAt;
			bool const labelsOnLevel = insideLabel( 0, level, axis, boundary ) && insideLabel( 1, level, axis, boundary );
			double const exactTotal = point.psi + ( conductors ? conductors->psi( point.radius, point.z ) : 0.0 );
			bool const labelsOnExact = insideLabel( 0, exactTotal, axis, boundary )
			                           && insideLabel( 1, exactTotal, axis, boundary );
			check.throatDisagrees += labelsOnLevel && plane != member ? 1 : 0;
			check.exactDisagrees += member && labelsOnExact != labelsOnLevel ? 1 : 0;
		}
		std::printf( "  sigma %+.0f, k = %d, n = %d, throat %.3f%s: %d face points, %d admitted, %d following, %d "
		             "doubly cut elements; %d against the certificate, %d read outside it; total against the level "
		             "set %.3e of T; the fixed rule's reading differs at %d by the throat, %d by psi_c\n",
		             sigma, k, n, throatAt, conductors ? ", the conductor split" : "", check.points, check.admitted,
		             check.following, check.doublyCut, check.mismatches, check.readOutside, check.totalMiss,
		             check.throatDisagrees, check.exactDisagrees );
		std::fflush( stdout );
		return check;
	}
}

/// THE FOLLOWING TAU READS EACH FACE POINT AS THE CUT RULE CLASSIFIES IT, at
/// k = 1, 2, 3 in both orientations: c is read, and read non-zero, exactly
/// where the certificate puts the point inside -- each side of a face by its
/// own element, at both labels, at the throat by the element's membership,
/// and beside the conductor split on psi_p,h + I_r psi_c. THE CONTROL IS THE
/// FIXED RULE'S READING, the exact psi_c and the plane |z| <= z_edge: the
/// throat through the plasma and the split at r = 1 each put face points
/// where it reads otherwise, counted and required, so a reading that fell
/// back to it fails. The total the face term reads is the level set's to
/// the format's round-off.
BOOST_AUTO_TEST_CASE( theFollowingTauReadsEachFacePointAsTheCutRuleClassifiesIt )
{
	meq::ConductorField const conductors = splitField( 4.0 );
	double const roundOff = 1.0e3*static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() );
	for ( double sigma : { 1.0, -1.0 } )
		for ( int k : { 1, 2, 3 } )
		{
			ReadingCheck const plain = checkReading( k, 16, sigma, throat, nullptr, 0 );
			ReadingCheck const throated = checkReading( k, 16, sigma, throatThroughPlasma, nullptr, 0 );
			ReadingCheck const split = checkReading( k, 16, sigma, throat, &conductors, 1 );
			std::string const where = "sigma " + std::to_string( static_cast< int >( sigma ) ) + ", k = "
			                          + std::to_string( k ) + ": ";
			for ( ReadingCheck const *c : { &plain, &throated, &split } )
			{
				BOOST_TEST( c->mismatches == 0, where << c->mismatches << " face points read in or out against the "
				            "cut rule's classification of them (SourceIntegrator::cutAdmits())" );
				BOOST_TEST( c->readOutside == 0, where << c->readOutside << " face points read c != 0 where the "
				            "certificate puts them outside the plasma" );
				BOOST_TEST( c->totalMiss <= roundOff, where << "the face term's total is " << c->totalMiss
				            << " of T from the level set's, psi_p,h + I_r psi_c" );
				BOOST_TEST( c->following > 0, where << "no face point is on the following branch" );
			}
			BOOST_TEST( throated.throatDisagrees > 0, where << "no face point on the throat's plane, so the check "
			            "cannot tell membership from the plane" );
			BOOST_TEST( split.exactDisagrees > 0, where << "no face point between the exact psi_c's edge and "
			            "I_1 psi_c's, so the check cannot tell the two apart" );
		}
}

/// THE FOLLOWING TAU'S ASSEMBLED JACOBIAN IS THE RESIDUAL'S DERIVATIVE ON
/// THE CUT RULE, theAssembledJacobianIsTheDerivativeAtBothLabels' check with
/// setTauFollowsReaction() on, and again beside the conductor split: -J^{-1}
/// of the NPC residual's central difference against the direction, J the
/// factorised Newton matrix -- EvalGrad()'s dtau/dpsi through c on every
/// face the following branch holds -- at the same bound, twice the miss's
/// change between steps four apart. THE PRECONDITION is the original's and
/// one more: no face point changes its reading within the step, admitted or
/// not, following or not (readingChanges()), since either is a kink;
/// relaxed by the perturbation's phase and then the steps' scale, as there.
/// WHAT IT DOES NOT COVER: it cannot isolate dtau/dpsi from the rest of J;
/// that is the mutation MEASUREMENTS.md records.
BOOST_AUTO_TEST_CASE( theFollowingTausAssembledJacobianIsTheDerivativeOnTheCutRule )
{
	meq::ConductorField const conductors = splitField( 4.0 );
	for ( meq::ConductorField const *split : { static_cast< meq::ConductorField const * >( nullptr ), &conductors } )
		for ( double sigma : { 1.0, -1.0 } )
			for ( int k : { 1, 2, 3 } )
			{
				AssembledCheck checks[ 2 ];
				double steps[ 2 ] = { 0.0, 0.0 };
				double phase = 0.0;
				bool met = false;
				for ( double scale : { 1.0, 0.5, 0.25 } )
					for ( double candidate : { 0.4, 1.1, 2.3, 3.7, 5.2 } )
					{
						if ( met )
							break;
						steps[ 0 ] = 8.0e-3*scale;
						steps[ 1 ] = 2.0e-3*scale;
						checks[ 0 ] = checkAssembled( 0, k, 16, sigma, true, steps[ 0 ], candidate, followingTheta, split );
						checks[ 1 ] = checkAssembled( 0, k, 16, sigma, true, steps[ 1 ], candidate, followingTheta, split );
						if ( checks[ 0 ].classificationChanges == 0 && checks[ 1 ].classificationChanges == 0
						     && checks[ 0 ].readingChanges == 0 && checks[ 1 ].readingChanges == 0 )
						{
							phase = candidate;
							met = true;
						}
					}
				BOOST_TEST_REQUIRE( met, "sigma " << sigma << ", k = " << k << ": every phase moves an element's cut "
				                    "or a face point's reading within the step" );
				double const instrument = std::abs( checks[ 0 ].worst - checks[ 1 ].worst );
				std::printf( "  sigma %+.0f, k = %d%s, phase %.1f: %d of %d face points following; misses %.3e, %.3e at "
				             "steps %.0e, %.0e of T; the difference's own error %.3e; outer label's edge off %.3e, "
				             "inner's off %.3e\n",
				             sigma, k, split ? ", the conductor split" : "", phase, checks[ 1 ].following,
				             checks[ 1 ].facePoints, checks[ 0 ].worst, checks[ 1 ].worst, steps[ 0 ], steps[ 1 ],
				             instrument, checks[ 1 ].worstOff[ 0 ], checks[ 1 ].worstOff[ 1 ] );
				std::fflush( stdout );
				BOOST_TEST( checks[ 1 ].following > 0, "no face point is on the following branch" );
				BOOST_TEST( checks[ 1 ].worst <= 2.0*instrument, "sigma " << sigma << ", k = " << k << ": the NPC "
				            "Jacobian with the following tau misses by " << checks[ 1 ].worst << ", and the difference "
				            "moves by only " << instrument << " between the steps: a term is missing" );
				for ( int label : { 0, 1 } )
					BOOST_TEST( checks[ 1 ].worstOff[ static_cast< std::size_t >( label ) ] > 10.0*instrument,
					            "sigma " << sigma << ", k = " << k << ": with " << labelName( label ) << "'s edge term "
					            "off the miss is within ten times the difference's own error" );
			}
}

/// THE FOLLOWING TAU'S BORDER COLUMNS ARE THE BORDERED RESIDUAL'S DERIVATIVES
/// ON THE CUT RULE, bothLabelsBorderColumnsAreTheBorderedResidualsDerivatives'
/// check with setTauFollowsReaction() on, and again beside the conductor
/// split: psi_inner's and psi_bnd's columns, whose face term reads c's
/// dependence on each label through the cut rule's reading (the inside
/// value, on the level set's total), the current column, and the row and
/// corners, at its bounds. THE POWER: each column's face part -- the column
/// less a twin's with no following tau at the same state -- is held to ten
/// times above its bound, so a column without it fails. THE PRECONDITION adds
/// no face point changing its reading within a label's step to the
/// original's; the classification's own derivative is a delta on the edge,
/// which a face point meets only there.
BOOST_AUTO_TEST_CASE( theFollowingTausBorderColumnsAreTheBorderedResidualsDerivatives )
{
	meq::ConductorField const conductors = splitField( 4.0 );
	for ( meq::ConductorField const *split : { static_cast< meq::ConductorField const * >( nullptr ), &conductors } )
		for ( double sigma : { 1.0, -1.0 } )
			for ( int k : { 1, 2, 3 } )
			{
				BorderCheck const c = checkBorders( k, 16, sigma, borderStep, followingTheta, split );
				BorderCheck const wide = checkBorders( k, 16, sigma, 4.0*borderStep, followingTheta, split );
				BOOST_TEST_REQUIRE( ( c.classificationChanges == 0 && wide.classificationChanges == 0 ),
				                    "an element changes its cut within the step" );
				BOOST_TEST_REQUIRE( ( c.readingChanges == 0 && wide.readingChanges == 0 ),
				                    "a face point changes its following tau's reading within the step" );
				BOOST_TEST( c.following > 0, "no face point is on the following branch" );
				std::string const where = "sigma " + std::to_string( static_cast< int >( sigma ) ) + ", k = "
				                          + std::to_string( k ) + ( split ? ", the conductor split" : "" ) + ": ";
				auto holds = [ & ]( char const *piece, double miss, double wider, double facePart )
				{
					double const instrument = 2.0*std::abs( wider - miss ) + 5.0e-7;
					std::printf( "    %s: miss %.3e, the bound %.3e; its face part %.3e\n", piece, miss, instrument,
					             facePart );
					BOOST_TEST( miss <= instrument, where << piece << " misses by " << miss << " against twice the "
					            "difference's change between the steps and 5e-7, " << instrument << ": a part is "
					            "missing" );
					if ( facePart >= 0.0 )
						BOOST_TEST( facePart > 10.0*instrument, where << piece << "'s face part, " << facePart
						            << ", is within ten times its bound, " << instrument << ": the check cannot see it" );
				};
				holds( "psi_inner's column", c.axisColumn, wide.axisColumn, c.axisFacePart );
				holds( "psi_bnd's column", c.boundaryColumn, wide.boundaryColumn, c.boundaryFacePart );
				holds( "the current column", c.currentColumn, wide.currentColumn, c.currentFacePart );
				holds( "the current row", c.currentRow, wide.currentRow, -1.0 );
				holds( "the psi_inner corner", c.axisCorner, wide.axisCorner, -1.0 );
				holds( "the psi_bnd corner", c.boundaryCorner, wide.boundaryCorner, -1.0 );
			}
}

namespace
{
	struct Root
	{
		bool converged = false;
		std::string failure;
		mfem::Vector state;
		double axis = 0.0, boundary = 0.0;
	};

	struct BorderedRun
	{
		bool converged = false;
		std::string failure;
		std::vector< meq::GradShafranovSolver::BorderStep > steps;
		int newton = 0;
		int doublyCutEvaluations = 0;
		std::vector< int > doublyCutSeen;
		std::vector< int > refusedElements;
		mfem::Vector state;
		double axis = 0.0, boundary = 0.0;
	};

	/// The bordered box solve: psi_inner at the electrode, psi_bnd at the
	/// limiter, each started at @a guess's flux at its point, as the driver
	/// starts them; the guess either the exact solution or, cold, phi alone.
	BorderedRun solveBox( mfem::Mesh &mesh, int k, int j, double sigma, bool cold, meq::CutPlasmaEdge settings,
	                      mfem::Vector const *start = nullptr, int steps = 60, double epsilon = 0.0,
	                      double startAxis = std::numeric_limits< double >::quiet_NaN(),
	                      double startBoundary = std::numeric_limits< double >::quiet_NaN() )
	{
		TwoLabelEdge const eq = fixtureOf( j );
		BoxEdgeSource source( eq, sigma, throat );
		mfem::FunctionCoefficient exact( [ &eq, sigma ]( mfem::Vector const &x )
		{
			return sigma*eq.psi( x( 0 ), x( 1 ) );
		} );
		mfem::FunctionCoefficient vacuum( [ &eq, sigma ]( mfem::Vector const &x )
		{
			return sigma*eq.levelSet( x( 0 ), x( 1 ) );
		} );
		mfem::FunctionCoefficient &guess = cold ? vacuum : exact;
		meq::GradShafranovSolver solver( mesh, k );
		double const innerStart = sigma*( cold ? eq.levelSet( electrodeR( eq ), electrodeZ( eq ) )
		                                       : eq.psi( electrodeR( eq ), electrodeZ( eq ) ) );
		double const outerStart = sigma*( cold ? eq.levelSet( limiterR( eq ), limiterZ( eq ) )
		                                       : eq.psi( limiterR( eq ), limiterZ( eq ) ) );
		solver.setSource( source, std::isnan( startAxis ) ? innerStart : startAxis );
		solver.setAxisFluxPoint( electrodeR( eq ), electrodeZ( eq ) );
		solver.setBoundaryFluxPoint( limiterR( eq ), limiterZ( eq ) );
		solver.setBoundaryFluxInitial( std::isnan( startBoundary ) ? outerStart : startBoundary );
		solver.setBoundaryData( exact );
		if ( start )
		{
			// The potential block moved by epsilon of the span along a fixed
			// field, which moves both edges.
			mfem::Vector moved( *start );
			int const from = solver.fluxSpace().GetVSize();
			int const to = from + solver.potentialSpace().GetVSize();
			for ( int i = from; i < to; ++i )
				moved( i ) += epsilon*eq.innerLabel()*std::cos( 0.37*i + 0.2 );
			solver.setInitialState( moved, {} );
		}
		else
			solver.setInitialGuess( guess );
		settings.enabled = true;
		solver.setCutPlasmaEdge( settings );
		solver.setNewtonControl( steps == 1 ? 0.0 : 1.0e-12, steps == 1 ? 0.0 : 1.0e-14, steps );
		BorderedRun run;
		try
		{
			solver.solve();
			run.converged = true;
		}
		catch ( meq::DoublyCutElementsError const &refused )
		{
			run.failure = refused.what();
			run.refusedElements = refused.elements();
		}
		catch ( std::exception const &failed )
		{
			run.failure = failed.what();
		}
		run.steps = solver.borderSteps();
		run.newton = solver.newtonIterations();
		run.doublyCutEvaluations = solver.doublyCutEvaluations();
		run.doublyCutSeen = solver.doublyCutSeen();
		if ( run.converged )
		{
			run.state = solver.state();
			run.axis = solver.psiAxis();
			run.boundary = solver.psiBoundary();
		}
		return run;
	}
}

/// NEWTON PER COMPONENT AT j = 0 ON THE BORDERED BOX SOLVE, read from a sweep
/// as CutBorderJacobian reads CE-3's: the root moved by epsilon along a fixed
/// field and ONE step taken. With both labels' edge parts e_1/e_0^2 is
/// constant -- quadratic -- in the field block; with either label's edge
/// (its J^Gamma and its border's c^Gamma) off, e_1/e_0 is: linear. The two
/// label rows are point rows, linear in the state, and read round-off after
/// any step; they are printed.
BOOST_AUTO_TEST_CASE( newtonIsQuadraticPerComponentWithBothLabelsEdges )
{
	// From 3e-4 of T down: above it the pair orders wander, 3.32 and 2.22 at
	// 3e-3 to 1e-3 (the mirror's span, k = 2 and 3) and 1.78 at 1e-3 to 3e-4
	// (sigma = +1, k = 3), e_1/e_0^2 moving by up to 30% before settling to
	// three figures (M-473); not diagnosed.
	std::vector< double > const sizes = { 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6 };
	for ( double sigma : { 1.0, -1.0 } )
		for ( int k : { 1, 2, 3 } )
		{
			mfem::Mesh mesh = meq::tests::makeMesh( box, 16 );
			BorderedRun const root = solveBox( mesh, k, 0, sigma, false, {} );
			std::printf( "  sigma %+.0f, k = %d, the root: %s, psi_inner %.9e, psi_bnd %.9e, %d steps\n", sigma, k,
			             root.converged ? "converged" : root.failure.c_str(), root.axis, root.boundary, root.newton );
			BOOST_TEST_REQUIRE( root.converged, "the bordered box root did not solve: " << root.failure );
			for ( int control : { -1, 0, 1 } )
			{
				meq::CutPlasmaEdge settings;
				if ( control == 0 )
					settings.outerLabelEdgeWeight = 0.0;
				if ( control == 1 )
					settings.innerLabelEdgeWeight = 0.0;
				std::vector< std::pair< double, double > > pairs;
				double rows = 0.0;
				double floor = 0.0;
				for ( double epsilon : sizes )
				{
					BorderedRun const run = solveBox( mesh, k, 0, sigma, false, settings, &root.state, 1, epsilon,
					                                  root.axis, root.boundary );
					if ( run.steps.size() < 2 )
						continue;
					double const e0 = std::abs( run.steps[ 0 ].fieldNorm );
					double const e1 = std::abs( run.steps[ 1 ].fieldNorm );
					rows = std::max( { rows, std::abs( run.steps[ 1 ].axis ), std::abs( run.steps[ 1 ].boundary ) } );
					if ( floor == 0.0 )
						floor = 1.0e4*std::numeric_limits< mfem::real_t >::epsilon()*e0/epsilon;
					if ( e1 > floor )
						pairs.emplace_back( e0, e1 );
				}
				char const *name = control < 0 ? "both edges" : control == 0 ? "outer off " : "inner off ";
				std::printf( "    sigma %+.0f, k = %d, %s: e_1/e_0", sigma, k, name );
				for ( auto const &p : pairs )
					std::printf( " %.3e", p.second/p.first );
				std::printf( "; e_1/e_0^2" );
				for ( auto const &p : pairs )
					std::printf( " %.3e", p.second/( p.first*p.first ) );
				double worst = 0.0;
				std::printf( "; orders" );
				for ( std::size_t i = 1; i < pairs.size(); ++i )
				{
					double const order = std::log( pairs[ i - 1 ].second/pairs[ i ].second )
					                     /std::log( pairs[ i - 1 ].first/pairs[ i ].first );
					std::printf( " %.2f", order );
					if ( control < 0 || i + 3 >= pairs.size() )
						worst = std::max( worst, std::abs( order - ( control < 0 ? 2.0 : 1.0 ) ) );
				}
				std::printf( "; label rows after the step <= %.2e\n", rows );
				std::fflush( stdout );
				BOOST_TEST( pairs.size() >= 3, "too few steps above the floor, 1e4 eps e_0/epsilon, to read an order. "
				            "In single that floor is the residual's evaluation round-off (M-481; TODO, SINGLE PRECISION AT DOUBLE'S STANDARD)" );
				BOOST_TEST( worst < 0.2, "sigma " << sigma << ", k = " << k << ", " << name << ": Newton's order "
				            "in the field block strays " << worst << " from " << ( control < 0 ? 2 : 1 ) );
			}
		}
}

namespace
{
	/// psi_h's L2 error against sigma psi, on a rule exact for both labels:
	/// meq::CutRule on the product of the two circles' level sets, a quartic,
	/// so each piece's integrand is smooth across neither kink.
	double psiError( meq::GradShafranovSolver const &solver, TwoLabelEdge const &eq, double sigma )
	{
		mfem::GridFunction const &psi = solver.potential();
		mfem::Mesh &mesh = *psi.FESpace()->GetMesh();
		meq::CutRule< double > const rule( 4 );
		std::vector< double > values( static_cast< std::size_t >( rule.coefficientCount() ) );
		std::vector< double > coefficients( values.size() );
		double squared = 0.0;
		mfem::Vector point;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			mfem::IntegrationPoint ip;
			for ( int i = 0; i < rule.coefficientCount(); ++i )
			{
				double x = 0.0, y = 0.0;
				rule.latticePoint( i, x, y );
				ip.Set2( x, y );
				tr.Transform( ip, point );
				double const phi = eq.levelSet( point( 0 ), point( 1 ) );
				values[ static_cast< std::size_t >( i ) ] = phi*( phi - eq.innerLabel() );
			}
			rule.bernsteinFromLattice( values.data(), coefficients.data() );
			meq::CutQuadrature< double > cut;
			rule.build( coefficients.data(), cut );
			for ( auto const *side : { &cut.inside, &cut.outside } )
				for ( auto const &p : *side )
				{
					ip.Set2( p.x, p.y );
					tr.SetIntPoint( &ip );
					tr.Transform( ip, point );
					double const error = psi.GetValue( tr, ip ) - sigma*eq.psi( point( 0 ), point( 1 ) );
					squared += p.weight*tr.Weight()*error*error;
				}
		}
		return std::sqrt( squared );
	}

	struct Converged
	{
		BorderedRun run;
		double error = 0.0;
	};

	Converged solveAndMeasure( mfem::Mesh &mesh, int k, int j, double sigma, bool cold,
	                           meq::CutPlasmaEdge const &settings = {} )
	{
		TwoLabelEdge const eq = fixtureOf( j );
		BoxEdgeSource source( eq, sigma, throat );
		mfem::FunctionCoefficient exact( [ &eq, sigma ]( mfem::Vector const &x )
		{
			return sigma*eq.psi( x( 0 ), x( 1 ) );
		} );
		mfem::FunctionCoefficient vacuum( [ &eq, sigma ]( mfem::Vector const &x )
		{
			return sigma*eq.levelSet( x( 0 ), x( 1 ) );
		} );
		meq::GradShafranovSolver solver( mesh, k );
		double const innerStart = sigma*( cold ? eq.levelSet( electrodeR( eq ), electrodeZ( eq ) )
		                                       : eq.psi( electrodeR( eq ), electrodeZ( eq ) ) );
		double const outerStart = sigma*( cold ? eq.levelSet( limiterR( eq ), limiterZ( eq ) )
		                                       : eq.psi( limiterR( eq ), limiterZ( eq ) ) );
		solver.setSource( source, innerStart );
		solver.setAxisFluxPoint( electrodeR( eq ), electrodeZ( eq ) );
		solver.setBoundaryFluxPoint( limiterR( eq ), limiterZ( eq ) );
		solver.setBoundaryFluxInitial( outerStart );
		solver.setBoundaryData( exact );
		solver.setInitialGuess( cold ? vacuum : exact );
		meq::CutPlasmaEdge on = settings;
		on.enabled = true;
		solver.setCutPlasmaEdge( on );
		solver.setNewtonControl( 1.0e-12, 1.0e-14, 60 );
		Converged out;
		try
		{
			solver.solve();
			out.run.converged = true;
		}
		catch ( meq::DoublyCutElementsError const &refused )
		{
			out.run.failure = refused.what();
			out.run.refusedElements = refused.elements();
		}
		catch ( std::exception const &failed )
		{
			out.run.failure = failed.what();
		}
		out.run.steps = solver.borderSteps();
		out.run.newton = solver.newtonIterations();
		out.run.doublyCutEvaluations = solver.doublyCutEvaluations();
		out.run.doublyCutSeen = solver.doublyCutSeen();
		if ( out.run.converged )
		{
			out.run.state = solver.state();
			out.run.axis = solver.psiAxis();
			out.run.boundary = solver.psiBoundary();
			out.error = psiError( solver, eq, sigma );
		}
		return out;
	}
}

/// THE ORDER: psi_h at min( k+1, j+1.5 ) -- 1.5 at j = 0 -- on the bordered
/// box, cold, at k = 1, 2, 3, n = 16 ... 128, under the two-tier rule as
/// PlasmaEdgeConvergence reads it (CLAUDE_HDGGS.md): no neighbouring pair
/// more than 0.30 short of the target and the whole sequence no more than
/// 0.15 short. The mirror's span (sigma = -1).
BOOST_AUTO_TEST_CASE( psiHConvergesAtItsFixedMeshRateOnTheBox )
{
	std::vector< int > const meshes = { 16, 32, 64, 128 };
	double const sigma = -1.0;
	for ( int k : { 1, 2, 3 } )
	{
		double const target = std::min( k + 1.0, 1.5 );
		std::vector< double > errors;
		std::printf( "  j = 0, k = %d: psi_h errors", k );
		for ( int n : meshes )
		{
			mfem::Mesh mesh = meq::tests::makeMesh( box, n );
			Converged const c = solveAndMeasure( mesh, k, 0, sigma, true );
			BOOST_TEST_REQUIRE( c.run.converged, "k = " << k << ", n = " << n << ": the cold box solve failed: "
			                    << c.run.failure );
			BOOST_TEST( c.run.doublyCutEvaluations == 0, "k = " << k << ", n = " << n << ": the cold solve met "
			            << c.run.doublyCutEvaluations << " doubly cut evaluations" );
			errors.push_back( c.error );
			std::printf( " %.4e (%d steps)", c.error, c.run.newton );
			std::fflush( stdout );
		}
		std::printf( "; rates" );
		double worstPair = std::numeric_limits< double >::infinity();
		for ( std::size_t i = 1; i < errors.size(); ++i )
		{
			double const rate = std::log2( errors[ i - 1 ]/errors[ i ] );
			std::printf( " %.2f", rate );
			worstPair = std::min( worstPair, rate );
		}
		double const whole = std::log2( errors.front()/errors.back() )/static_cast< double >( errors.size() - 1 );
		std::printf( "; whole %.2f against %.1f\n", whole, target );
		std::fflush( stdout );
		BOOST_TEST( worstPair > target - 0.30, "k = " << k << ": a pair's rate " << worstPair
		            << " is short of min( k+1, j+1.5 ) = " << target );
		BOOST_TEST( whole > target - 0.15, "k = " << k << ": the sequence's rate " << whole
		            << " is short of " << target );
	}
}

/// THE DOUBLY CUT ELEMENT (the user's first assumption): on n = 8 an annulus
/// 0.05 wide is narrower than an element's diameter, and at the exact
/// solution elements are cut by both labels. The solve from it stops naming
/// them; refining the named elements, round by round, reaches a mesh on which
/// the solve converges, with no doubly cut element at its answer.
BOOST_AUTO_TEST_CASE( aDoublyCutElementIsNamedRefinedAndTheRefinedSolveConverges )
{
	double const sigma = -1.0;
	int const k = 2;
	// An annulus 0.05 wide, narrower than n = 8's elements (0.177 across).
	fixtureInner = 0.25;
	mfem::Mesh mesh = meq::tests::makeMesh( box, 8 );
	// The exact solution's own doubly cut elements, as the certificate reads them.
	{
		TwoLabelEdge const eq = fixtureOf( 0 );
		BoxEdgeSource source( eq, sigma, throat );
		mfem::L2_FECollection collection( k, 2, mfem::BasisType::GaussLobatto );
		mfem::FiniteElementSpace space( &mesh, &collection );
		meq::CutPlasmaEdge on;
		on.enabled = true;
		meq::SourceIntegrator certificate( source );
		certificate.setCutPlasmaEdge( &on );
		certificate.buildCutTables( space );
		mfem::FunctionCoefficient exact( [ &eq, sigma ]( mfem::Vector const &x )
		{
			return sigma*eq.psi( x( 0 ), x( 1 ) );
		} );
		int doubly = 0;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			mfem::Vector elfun( space.GetFE( e )->GetDof() );
			space.GetFE( e )->Project( exact, tr, elfun );
			bool cut = false;
			certificate.classifyElement( *space.GetFE( e ), elfun, e, &cut );
			doubly += cut ? 1 : 0;
		}
		std::printf( "  n = 8: %d elements both labels cut at the exact solution\n", doubly );
		BOOST_TEST_REQUIRE( doubly > 0, "the fixture's coarse mesh has no doubly cut element to test" );
	}
	bool converged = false;
	for ( int round = 0; round < 8 && !converged; ++round )
	{
		Converged const c = solveAndMeasure( mesh, k, 0, sigma, false );
		std::printf( "  round %d, %d elements: %s", round, mesh.GetNE(),
		             c.run.converged ? "converged" : "stopped" );
		if ( c.run.converged )
		{
			converged = true;
			std::printf( " in %d steps, psi_h error %.4e, psi_inner %.9e, psi_bnd %.9e\n", c.run.newton, c.error,
			             c.run.axis, c.run.boundary );
			break;
		}
		std::printf( " after %d steps, %zu elements named\n", c.run.newton, c.run.refusedElements.size() );
		std::fflush( stdout );
		BOOST_TEST_REQUIRE( !c.run.refusedElements.empty(), "the solve failed without naming a doubly cut element: "
		                    << c.run.failure );
		mfem::Array< int > marked;
		for ( int e : c.run.refusedElements )
			marked.Append( e );
		// Conforming, as the driver's adaptive loop refines.
		mesh.GeneralRefinement( marked );
	}
	fixtureInner = 0.15;
	BOOST_TEST( converged, "refining the named elements did not reach a mesh the box solves on" );
}

/// HOW A TRANSIENT DOUBLY CUT ELEMENT IS HANDLED, MEASURED: the box solve at
/// n = 8, 16, 32, k = 1, 2, 3, from the exact solution and cold (phi alone,
/// the labels at their points), under the default that stops at the first
/// residual meeting one and under the diagnostic that damps through a doubly
/// cut trial (CutPlasmaEdge::doublyCutStops = false): how many residual
/// evaluations met one, how many elements, and the outcome. A report; what
/// it asserts is the default's contract, that a solve which converges met
/// none, and that every stop names its elements.
BOOST_AUTO_TEST_CASE( aTransientDoublyCutElementIsMeasured )
{
	double const sigma = -1.0;
	for ( bool cold : { false, true } )
		for ( int n : { 8, 16, 32 } )
			for ( int k : { 1, 2, 3 } )
			{
				mfem::Mesh stopMesh = meq::tests::makeMesh( box, n );
				Converged const stops = solveAndMeasure( stopMesh, k, 0, sigma, cold );
				meq::CutPlasmaEdge damped;
				damped.doublyCutStops = false;
				mfem::Mesh dampMesh = meq::tests::makeMesh( box, n );
				Converged const through = solveAndMeasure( dampMesh, k, 0, sigma, cold, damped );
				std::printf( "  %s, n = %2d, k = %d: stops: %s after %d steps (%zu named); damped through: %s in %d "
				             "steps, %d evaluations met %zu doubly cut elements", cold ? "cold " : "exact", n, k,
				             stops.run.converged ? "converged" : "stopped", stops.run.newton,
				             stops.run.refusedElements.size(), through.run.converged ? "converged" : "failed",
				             through.run.newton, through.run.doublyCutEvaluations, through.run.doublyCutSeen.size() );
				if ( !through.run.converged )
					std::printf( " (%s)", through.run.failure.substr( 0, 100 ).c_str() );
				std::printf( "\n" );
				std::fflush( stdout );
				if ( stops.run.converged )
					BOOST_TEST( stops.run.doublyCutEvaluations == 0 );
				else if ( stops.run.doublyCutEvaluations > 0 )
					BOOST_TEST( !stops.run.refusedElements.empty() );
			}
}

/// THE BOX'S ENDS ARE MESH-ALIGNED (the user's second assumption): beside the
/// cut rule a mesh with ANY element straddling the plane |z| = z_edge is
/// refused, naming it, wherever the plasma is; an aligned mesh is accepted;
/// and the alignment tolerance is a parameter, read off its derived default
/// on a mesh whose end vertices sit 3e-10 off the plane. (Ends the generator
/// fits to the field are faces by construction, read by element:
/// RotatingMirror and the driver.)
BOOST_AUTO_TEST_CASE( aMeshStraddlingTheBoxsEndIsRefused )
{
	TwoLabelEdge const eq = fixtureOf( 0 );
	double const sigma = -1.0;
	auto attempt = [ & ]( mfem::Mesh &mesh, double edge, std::optional< double > tolerance ) -> std::string
	{
		BoxEdgeSource source( eq, sigma, edge );
		meq::GradShafranovSolver solver( mesh, 1 );
		solver.setSource( source, sigma*eq.innerLabel() );
		meq::CutPlasmaEdge settings;
		settings.enabled = true;
		settings.throatAlignmentTolerance = tolerance;
		try
		{
			solver.setCutPlasmaEdge( settings );
		}
		catch ( std::invalid_argument const &refused )
		{
			return refused.what();
		}
		return {};
	};
	{
		// n = 10's lines are z = 0.2 and 0.3 about the end at 0.25, which the
		// annulus reaches, and 0.4 and 0.5 about 0.45, which it does not:
		// refused either way.
		for ( double edge : { 0.25, 0.45 } )
		{
			mfem::Mesh straddling = meq::tests::makeMesh( box, 10 );
			std::string const refused = attempt( straddling, edge, std::nullopt );
			std::printf( "  n = 10, end %.2f: %s\n", edge, refused.c_str() );
			BOOST_TEST( refused.find( "straddle" ) != std::string::npos,
			            "a mesh straddling the box's end at " << edge << " is accepted" );
		}
	}
	{
		mfem::Mesh aligned = meq::tests::makeMesh( box, 16 );
		std::string const refused = attempt( aligned, 0.25, std::nullopt );
		BOOST_TEST( refused.empty(), "an aligned end is refused: " << refused );
	}
	{
		// Nudged by ten times the derived tolerance of an element side,
		// which the derived tolerance of the element's diameter refuses and
		// a hundred times it accepts: both read off the precision.
		double const derived = meq::throatAlignmentTolerance( meq::CutPlasmaEdge{} );
		double const side = ( box.zMax - box.zMin )/16.0;
		double const nudge = 10.0*derived*side;
		mfem::Mesh nudged = meq::tests::makeMesh( box, 16 );
		for ( int v = 0; v < nudged.GetNV(); ++v )
		{
			mfem::real_t *x = nudged.GetVertex( v );
			if ( std::abs( std::abs( x[ 1 ] ) - 0.25 ) < 1.0e-12 )
				x[ 1 ] += static_cast< mfem::real_t >( nudge );
		}
		mfem::Mesh second( nudged );
		std::string const atDefault = attempt( nudged, 0.25, std::nullopt );
		std::string const loosened = attempt( second, 0.25, 100.0*derived );
		std::printf( "  nudged %.1e: at the derived tolerance %.1e %s; at a hundred times it %s\n", nudge, derived,
		             atDefault.empty() ? "accepted" : "refused", loosened.empty() ? "accepted" : "refused" );
		BOOST_TEST( !atDefault.empty(), "an end " << nudge << " off the mesh's plane passes the derived tolerance" );
		BOOST_TEST( loosened.empty(), "the alignment tolerance is not read: " << 100.0*derived << " still refuses: "
		            << loosened );
	}
}

/// THE THROAT'S SOURCE RATIO (the user's third assumption): mu0 a |j_phi|/B on
/// the throat's faces, a = |B|/|grad B|, against the closed form at the point
/// it reports. The fields are handed in (checkThroatSource()'s second form): q
/// a quadratic, which the k = 2 flux space holds exactly, so B and a are the
/// closed form's to round-off -- the faces, the side and the gradient's
/// convention pinned -- and psi the fixture's projection, so the plasma
/// current converges to the closed form's at the projection's rate. The throat
/// is moved into the annulus, |z| = 0.25, so that its faces carry current. And
/// the warning against a threshold that is a parameter, read off its default.
BOOST_AUTO_TEST_CASE( theThroatsSourceRatioIsTheClosedFormAndItsWarningAParameter )
{
	TwoLabelEdge const eq = fixtureOf( 0 );
	double const sigma = -1.0;
	double const edge = 0.25;
	BoxEdgeSource source( eq, sigma, edge );
	// q = ( 0.3 + 0.2 R - 0.5 z + 0.4 R z, -0.7 + 0.6 R^2 + 0.3 z ), and
	// grad q by hand.
	auto qOf = []( double radius, double z, double &qR, double &qZ )
	{
		qR = 0.3 + 0.2*radius - 0.5*z + 0.4*radius*z;
		qZ = -0.7 + 0.6*radius*radius + 0.3*z;
	};
	struct Closed
	{
		double field, length, ratio;
	};
	auto closed = [ & ]( double radius, double z )
	{
		double qR = 0.0, qZ = 0.0;
		qOf( radius, z, qR, qZ );
		double const field = std::hypot( qR, qZ );
		double const dR = ( ( 0.2 + 0.4*z )*qR + 1.2*radius*qZ )/field;
		double const dZ = ( ( -0.5 + 0.4*radius )*qR + 0.3*qZ )/field;
		double const zEdge = z < 0.0 ? -edge : edge;
		double const current = std::abs( source.scaledF( radius, zEdge, sigma*eq.psi( radius, z ) ) )/radius;
		return Closed{ field, field/std::hypot( dR, dZ ), current/std::hypot( dR, dZ ) };
	};
	std::vector< double > differences;
	for ( int n : { 16, 32, 64 } )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, n );
		mfem::FunctionCoefficient exact( [ &eq, sigma ]( mfem::Vector const &x )
		{
			return sigma*eq.psi( x( 0 ), x( 1 ) );
		} );
		mfem::VectorFunctionCoefficient flux( 2, [ &qOf ]( mfem::Vector const &x, mfem::Vector &q )
		{
			double qR = 0.0, qZ = 0.0;
			qOf( x( 0 ), x( 1 ), qR, qZ );
			q( 0 ) = qR;
			q( 1 ) = qZ;
		} );
		meq::GradShafranovSolver solver( mesh, 2 );
		solver.setSource( source, sigma*eq.innerLabel() );
		solver.setAxisFluxPoint( electrodeR( eq ), electrodeZ( eq ) );
		solver.setBoundaryFluxPoint( limiterR( eq ), limiterZ( eq ) );
		solver.setBoundaryData( exact );
		solver.setInitialGuess( exact );
		solver.prepare();
		mfem::GridFunction psi( &solver.potentialSpace() ), q( &solver.fluxSpace() );
		psi.ProjectCoefficient( exact );
		q.ProjectCoefficient( flux );
		meq::GradShafranovSolver::ThroatSourceCheck const check = solver.checkThroatSource( psi, q, 1.0 );
		BOOST_TEST_REQUIRE( check.applies );
		Closed const there = closed( check.radius, check.z );
		// The closed form's largest over the same faces' Gauss points.
		double largest = 0.0;
		mfem::IntegrationRule const &rule = mfem::IntRules.Get( mfem::Geometry::SEGMENT, 6 );
		for ( double zLine : { -edge, edge } )
			for ( int cell = 0; cell < n; ++cell )
				for ( int i = 0; i < rule.GetNPoints(); ++i )
				{
					double const radius = box.minRadius + ( cell + rule.IntPoint( i ).x )*box.width()/n;
					largest = std::max( largest, closed( radius, zLine ).ratio );
				}
		differences.push_back( std::abs( check.ratio - there.ratio )/there.ratio );
		std::printf( "  n = %d: %d throat faces, %d points; ratio %.9e at ( %.4f, %.4f ), B %.6e, a %.6e, "
		             "abs( F )/R %.6e; closed form there: ratio %.9e, B %.6e, a %.6e; its largest on the faces "
		             "%.9e\n", n, check.faces, check.points, check.ratio, check.radius, check.z, check.field,
		             check.lengthScale, check.current, there.ratio, there.field, there.length, largest );
		std::fflush( stdout );
		BOOST_TEST( check.faces == 2*n );
		BOOST_TEST( std::abs( std::abs( check.z ) - edge ) < 1.0e-12, "the reported point is off the throat" );
		BOOST_TEST( check.ratio > 0.0, "the throat in the annulus reads no current" );
		// B and a are final quantities: held to the 5e-7 MEQ needs, in both
		// builds. a reads grad q, the element polynomial's derivative of q's
		// real_t coefficients, so their rounding reaches it times a/h.
		BOOST_TEST( std::abs( check.field - there.field ) <= 5.0e-7*there.field,
		            "B is " << check.field << " against the closed form's " << there.field << ". In single B is |q| "
		            "of q's float coefficients: the flux's representation floor, MEQ-wide, as q_h's is (M-479; TODO, SINGLE PRECISION AT DOUBLE'S STANDARD)" );
		BOOST_TEST( std::abs( check.lengthScale - there.length ) <= 5.0e-7*there.length,
		            "a = |B|/|grad B| is " << check.lengthScale << " against the closed form's " << there.length
		            << ". In single grad q is the derivative of q's float coefficients, their rounding times a/h ("
		            << there.length*n/box.width() << " here): the flux's representation floor, MEQ-wide, as q_h's is "
		            "(M-479; TODO, SINGLE PRECISION AT DOUBLE'S STANDARD)" );
		BOOST_TEST( std::abs( check.ratio - largest ) <= 2.0*differences.back()*largest + 1.0e-12*largest,
		            "the largest reading is not where the closed form's is" );
		// The warning, either side of the reading, and the default's value.
		BOOST_TEST( solver.checkThroatSource( psi, q, 0.5*check.ratio ).warned );
		BOOST_TEST( !solver.checkThroatSource( psi, q, 2.0*check.ratio ).warned );
		double const fallback = meq::GradShafranovSolver::ThroatSourceCheck::defaultWarningRatio;
		BOOST_TEST( solver.checkThroatSource( psi, q, fallback ).warned == ( check.ratio > fallback ) );
		BOOST_CHECK_THROW( solver.checkThroatSource( psi, q, 0.0 ), std::invalid_argument );
	}
	// The current from psi's projection: its difference falls under refinement.
	BOOST_TEST( differences[ 2 ] < differences[ 1 ] );
	BOOST_TEST( differences[ 1 ] < differences[ 0 ] );
	BOOST_TEST( differences[ 2 ] < 1.0e-3, "the ratio is " << differences[ 2 ] << " from the closed form at n = 64" );
	// The throat beyond the plasma reads no current.
	{
		BoxEdgeSource far( eq, sigma, throat );
		mfem::Mesh mesh = meq::tests::makeMesh( box, 16 );
		mfem::FunctionCoefficient exact( [ &eq, sigma ]( mfem::Vector const &x ) { return sigma*eq.psi( x( 0 ), x( 1 ) ); } );
		meq::GradShafranovSolver solver( mesh, 2 );
		solver.setSource( far, sigma*eq.innerLabel() );
		solver.setAxisFluxPoint( electrodeR( eq ), electrodeZ( eq ) );
		solver.setBoundaryFluxPoint( limiterR( eq ), limiterZ( eq ) );
		solver.setBoundaryData( exact );
		solver.setInitialGuess( exact );
		solver.prepare();
		mfem::GridFunction psi( &solver.potentialSpace() ), q( &solver.fluxSpace() );
		psi.ProjectCoefficient( exact );
		q = 1.0;
		meq::GradShafranovSolver::ThroatSourceCheck const check = solver.checkThroatSource( psi, q, 1.0 );
		BOOST_TEST( check.applies );
		BOOST_TEST( check.ratio == 0.0 );
	}
}

/// THE ROTATING SOURCE ADMITS THE CUT RULE beside a box, in either gauge: its
/// inside values are f()'s ungated and each label's jump is F at that label;
/// the midplane gauge's knot columns read the cut rule
/// (RotatingMirror's theCrossingColumnsReadTheCutRule).
BOOST_AUTO_TEST_CASE( theRotatingSourceAdmitsTheCutRuleInEitherGauge )
{
	auto constant = []( double v ) { return std::make_shared< meq::ConstantProfile const >( v ); };
	std::vector< meq::Species > species( 2 );
	// A density rising with Psi, so that F is not zero inside.
	auto const density = std::make_shared< meq::SplineProfile const >(
		[]( double x ) { return 1.0e19*( 1.0 + x ); }, []( double ) { return 1.0e19; }, 64 );
	species[ 0 ] = { 9.109e-31, -1.602e-19, constant( 1.6e-17 ), density };
	species[ 1 ] = { 3.344e-27, 1.602e-19, constant( 1.6e-17 ), density };
	mfem::Mesh mesh = meq::tests::makeMesh( box, 16 );
	mfem::FunctionCoefficient vacuum( []( mfem::Vector const &x ) { return -x( 0 )*x( 0 ); } );
	for ( auto gauge : { meq::RotatingSource::Gauge::FixedRadius, meq::RotatingSource::Gauge::Midplane } )
	{
		meq::NormalisedRotatingSource source( species, constant( 1.0e5 ), constant( 0.0 ),
		                                      gauge == meq::RotatingSource::Gauge::Midplane ? 0.0 : 1.0, -0.6,
		                                      meq::vacuumPermeability, meq::RotatingSource::Closure::Automatic,
		                                      gauge );
		source.setPlasmaSupportShape( meq::PlasmaSupportShape::Box, throat );
		BOOST_TEST( source.admitsCutEdge() );
		source.setNormalisation( -0.6, -1.2 );
		// Inside the box, the ungated value is f(); its jump at each label
		// is F there.
		// The midplane gauge reads a crossing table this case does not build.
		if ( gauge == meq::RotatingSource::Gauge::FixedRadius )
		{
			BOOST_TEST( source.fInsidePlasma( 1.0, 0.0, -0.9 ) == source.f( 1.0, 0.0, -0.9 ) );
			BOOST_TEST( source.fInsidePlasma( 1.0, 0.0, -0.9 ) != 0.0 );
			BOOST_TEST( source.edgeJump( 1.0, 0.0 ) == source.fInsidePlasma( 1.0, 0.0, -1.2 ) );
			BOOST_TEST( source.innerEdgeJump( 1.0, 0.0 ) == source.fInsidePlasma( 1.0, 0.0, -0.6 ) );
		}
		meq::GradShafranovSolver solver( mesh, 1 );
		solver.setSource( source, -0.6 );
		solver.setAxisFluxPoint( 1.2, 0.0 );
		solver.setBoundaryFluxPoint( 0.8, 0.0 );
		solver.setBoundaryFluxInitial( -1.2 );
		solver.setBoundaryData( vacuum );
		BOOST_CHECK_NO_THROW( solver.setCutPlasmaEdge( true ) );
	}
}



