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
//     central difference of the NPC residual, with the control per label.
//   * THE BORDERS: psi_inner's column (its c^Gamma at the inner label),
//     psi_bnd's (at the outer), the current row and both corners, against
//     central differences of the bordered residual; and each label's edge
//     parts off failing the column that moves it.
//   * EVERY EDGE PART THE CUT RULE'S OWN DERIVATIVE: J^Gamma, the product's
//     edge term, both columns, the current row and both corners against a
//     ladder of differences, at the derived orders and at ( 2, 2 ), where
//     the transport form must be seen to miss.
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
//     with and without the split, against central differences at the checks'
//     one step and bound, each column's face part held above the bound; and
//     the per-element tau's assembled Jacobian, its gradient's rank-one block
//     with the cut rule's own motion, on the fixed rule and the cut rule.


#define BOOST_TEST_MODULE MirrorBoxCutRule
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <chrono>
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
			void scaledFInsidePlasmaSlopes( double radius, double, double psi, double &dFdR,
			                                double &dFdZ ) const override
			{
				dFdR = currentScale()*sigma*( eq.insideRadialSlope( radius, tilde( psi ) ) - eq.outsideSlope( radius ) );
				dFdZ = 0.0;
			}
			void fInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR, double &dFdZ ) const override
			{
				scaledFInsidePlasmaSlopes( radius, z, psi, dFdR, dFdZ );
				dFdR += sigma*eq.outsideSlope( radius );
			}
			void fOutsidePlasmaSlopes( double radius, double, double &dFdR, double &dFdZ ) const override
			{
				dFdR = sigma*eq.outsideSlope( radius );
				dFdZ = 0.0;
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

	/// A certificate per element: class, label, the arcs' topology (the
	/// cutting label's boundary crossings), point count, doubly cut.
	struct Certificate
	{
		int cls = 0;
		int label = 0;
		int crossings = 0;
		std::size_t points = 0;
		bool doublyCut = false;
		bool operator==( Certificate const &o ) const
		{
			return cls == o.cls && label == o.label && crossings == o.crossings && points == o.points
			       && doublyCut == o.doublyCut;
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
			c.crossings = integrator.labelCrossings( *potential.GetFE( e ), elfun, e );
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

	/// Whether @a total is inside the box's label @a label at @a axis and
	/// @a boundary by the certificate's own tests: s( psi - psi_bnd ) > 0 for
	/// the outer, s( psi_inner - psi ) >= 0 for the inner, s the span's sign.
	bool insideLabel( int label, double total, double axis, double boundary )
	{
		double const sign = axis - boundary > 0.0 ? 1.0 : -1.0;
		return label == 0 ? sign*( total - boundary ) > 0.0 : sign*( axis - total ) >= 0.0;
	}

	/// How many face points change their following tau's reading between
	/// @a centre and @a other: [ 0 ] admitted or not -- a step of c, the
	/// classification's own derivative -- and [ 1 ] on the following branch
	/// or the floor, a kink of max( tau_b, follow ).
	std::array< int, 2 > readingChanges( std::vector< meq::GradShafranovSolver::FaceReading > const &centre,
	                                     std::vector< meq::GradShafranovSolver::FaceReading > const &other )
	{
		BOOST_REQUIRE( centre.size() == other.size() );
		std::array< int, 2 > changes{ 0, 0 };
		for ( std::size_t i = 0; i < centre.size(); ++i )
		{
			changes[ 0 ] += centre[ i ].admitted != other[ i ].admitted ? 1 : 0;
			changes[ 1 ] += centre[ i ].following != other[ i ].following ? 1 : 0;
		}
		return changes;
	}

	/*
	 * THE KINKS OF THE PER-ELEMENT tau A STEP CROSSES, element by element,
	 * between @a centre's state and @a other's: an element whose face points'
	 * branch of max( tau_b, T_K ) differs (followingTauReading()), or whose
	 * T_K reading does (followingTauElements(): the fixed rule against the
	 * cut rule, or a point's c+ > 0 -- c changing sign, a gate crossing).
	 * Each is a kink of the residual in the state, which no derivative
	 * carries; marked into @a kinked. A cut rule rebuilt with another point
	 * count is not one where c+ > 0, or c+ = 0, at every point of both: its
	 * integral moves by R5's tolerance, as every check here allows an
	 * element's rule to change; with a mixed sign it is counted.
	 */
	void markKinks( std::vector< meq::GradShafranovSolver::FaceReading > const &centreFaces,
	                std::vector< meq::GradShafranovSolver::FaceReading > const &otherFaces,
	                std::vector< meq::GradShafranovSolver::ElementReading > const &centre,
	                std::vector< meq::GradShafranovSolver::ElementReading > const &other,
	                std::vector< bool > &kinked )
	{
		BOOST_REQUIRE( centreFaces.size() == otherFaces.size() );
		BOOST_REQUIRE( centre.size() == other.size() );
		kinked.resize( centre.size(), false );
		for ( std::size_t i = 0; i < centreFaces.size(); ++i )
			if ( centreFaces[ i ].following != otherFaces[ i ].following )
				kinked[ static_cast< std::size_t >( centreFaces[ i ].element ) ] = true;
		auto uniform = []( std::vector< char > const &reads, char value )
		{
			return std::all_of( reads.begin(), reads.end(), [ value ]( char r ) { return r == value; } );
		};
		for ( std::size_t e = 0; e < centre.size(); ++e )
		{
			std::vector< char > const &a = centre[ e ].reads;
			std::vector< char > const &b = other[ e ].reads;
			bool const rebuilt = centre[ e ].cut && other[ e ].cut && a.size() != b.size()
			                     && ( ( uniform( a, 1 ) && uniform( b, 1 ) ) || ( uniform( a, 0 ) && uniform( b, 0 ) ) );
			if ( centre[ e ].cut != other[ e ].cut || ( a != b && !rebuilt ) )
				kinked[ e ] = true;
		}
	}

	int countKinked( std::vector< bool > const &kinked )
	{
		return static_cast< int >( std::count( kinked.begin(), kinked.end(), true ) );
	}

	/// The following tau's margin in its checks below: production's
	/// suggested theta, 10 (docs/configuration.rst), at which the following
	/// branch holds on 2 to 6% of the fixture's face points.
	double const followingTheta = 10.0;

	/*
	 * THE FOLLOWING TAU'S DERIVATIVE CHECKS ARE AT j = 2, where c vanishes at
	 * both labels, so tau is continuous as a face point crosses one. At
	 * j <= 1 c is not zero at a label, and where the following branch holds
	 * there tau steps between the following value and the floor as a face
	 * point crosses it: the residual itself steps, and a central difference
	 * straddling it reads the step, 0.57 of the direction at j = 0, k = 1
	 * with six face points crossing in the step, against 9.2e-6 where none
	 * does (MEASUREMENTS.md M-563). The state's perturbation is the original
	 * checks', and the phases are tried in turn for the precondition.
	 */
	int const followingOrder = 2;
	double const followingAmplitude = 1.0e-3;
	std::array< double, 12 > const followingPhases{ 0.4, 1.1, 2.3, 3.7, 5.2, 0.9, 2.9, 4.4, 1.5, 3.3, 4.8, 5.8 };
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
		/// Elements whose certificate (class, label, rule) changes within the
		/// step, and of them those whose class does.
		int classificationChanges = 0, classChanges = 0;
		int doublyCut = 0;
		/// With a following tau: face points whose reading changes within
		/// the step, admitted [ 0 ] and branch [ 1 ] (readingChanges()), and
		/// how many of the centre's are on the following branch, of how many.
		std::array< int, 2 > readingChanges{ 0, 0 };
		int following = 0, facePoints = 0;
	};

	/// CutSourceJacobian's assembled check (what production's Newton
	/// differentiates, the NPC residual, through its own factorisation) on
	/// the box, with the control per label: -J^{-1} of the residual's
	/// central difference at @a relativeStep of T against the direction as
	/// the step stored it, ( x_+ - x_- )/2 h, worst of four directions.
	/// With a following tau of margin @a theta and beside the conductor
	/// split @a conductors, where given.
	AssembledCheck checkAssembled( int j, int k, int n, double sigma, double relativeStep, double phase,
	                               double theta = 0.0, meq::ConductorField const *conductors = nullptr,
	                               double amplitude = 1.0e-3 )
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
		solver.setCutPlasmaEdge( true );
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
		double const perturbation = amplitude*eq.innerLabel();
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
		auto readingMoves = [ & ]( mfem::Vector const &x )
		{
			if ( theta <= 0.0 )
				return;
			std::array< int, 2 > const moved = readingChanges( reading, solver.followingTauReading( x ) );
			check.readingChanges[ 0 ] += moved[ 0 ];
			check.readingChanges[ 1 ] += moved[ 1 ];
		};
		std::vector< mfem::Vector > d( directions ), differences( directions );
		for ( int trial = 0; trial < directions; ++trial )
		{
			mfem::Vector unit;
			directionOf( trial, size, 0, size, unit, &isEssential );
			mfem::Vector forward, backward, plusState( at ), minusState( at );
			plusState.Add( step, unit );
			minusState.Add( -step, unit );
			auto const plus = certificatesOf( certificate, potential, plusState, potentialOffset );
			auto const minus = certificatesOf( certificate, potential, minusState, potentialOffset );
			for ( std::size_t e = 0; e < centre.size(); ++e )
			{
				check.classificationChanges += ( !( plus[ e ] == centre[ e ] ) || !( minus[ e ] == centre[ e ] ) )
				                               ? 1 : 0;
				check.classChanges += ( plus[ e ].cls != centre[ e ].cls || minus[ e ].cls != centre[ e ].cls ) ? 1 : 0;
			}
			readingMoves( plusState );
			readingMoves( minusState );
			solver.evaluateResidual( plusState, forward );
			solver.evaluateResidual( minusState, backward );
			mfem::Vector &difference = differences[ static_cast< std::size_t >( trial ) ];
			difference = forward;
			difference -= backward;
			difference /= 2.0*step;
			mfem::Vector &direction = d[ static_cast< std::size_t >( trial ) ];
			direction = plusState;
			direction -= minusState;
			direction /= 2.0*step;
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
				worst = std::max( worst, static_cast< double >( tangent.Norml2()/d[ static_cast< std::size_t >(
					trial ) ].Norml2() ) );
			}
			return worst;
		};
		meq::CutPlasmaEdge settings = solver.cutPlasmaEdge();
		meq::CutPlasmaEdge off = settings;
		off.outerLabelEdgeWeight = 0.0;
		check.worstOff[ 0 ] = tangentMiss( off );
		off = settings;
		off.innerLabelEdgeWeight = 0.0;
		check.worstOff[ 1 ] = tangentMiss( off );
		check.worst = tangentMiss( settings );
		return check;
	}
}

/// ASSEMBLED, at j = 0 and k = 1, 2, 3, in both orientations: -J^{-1} of the
/// NPC residual's central difference against the direction it was taken
/// along (checkAssembled()), and with either label's edge term off.
///
/// ONE INSTRUMENT AND ONE BOUND IN BOTH BUILDS (M-548): a central difference
/// at 3e-2 of T along the step stored, at the perturbation's phase 0.4,
/// against 1e-3 of |d|; either label's edge term off is held to ten times
/// the bound. In double the miss is the difference's truncation, 1.0e-5 to
/// 3.5e-5 (it falls as the step's square, 7.2e-7 to 2.5e-6 at 8e-3), and
/// the edge terms off read 0.15 to 0.20 (outer) and 0.052 to 0.066 (inner).
///
/// SINGLE IS RED, AND THE INSTRUMENT IS WHY: the residual's rounding over the
/// step, eps |F|/h, through J^{-1}. It falls as the step rises -- 0.17 to
/// 1.2 at 2e-3, 4.5e-2 to 0.35 at 8e-3, 1.1e-2 to 9.8e-2 at 3e-2, 3.5e-3 to
/// 2.9e-2 at 1e-1 -- the same at every phase, and the edge terms off are no
/// different from it until 3e-2. The step stops at 3e-2 because double
/// changes 23 elements' rule within 1e-1 at k = 2. It is CutSourceJacobian's
/// assembled red, on the box (M-543).
///
/// THE PRECONDITION, ASSERTED: no element changes its class within the step.
/// An element's rule may change its point count (R5 refining the cut) in
/// double, by R5's tolerance, 1e-12 of its integral -- 0 to 26 elements do
/// here -- and single changes none at this step. Both counts are printed.
BOOST_AUTO_TEST_CASE( theAssembledJacobianIsTheDerivativeAtBothLabels )
{
	double const step = 3.0e-2;
	double const phase = 0.4;
	double const bound = 1.0e-3;
	for ( double sigma : { 1.0, -1.0 } )
		for ( int k : { 1, 2, 3 } )
		{
			AssembledCheck const check = checkAssembled( 0, k, 16, sigma, step, phase );
			std::printf( "  sigma %+.0f, k = %d: miss %.3e against %.0e; outer label's edge off %.3e, inner's %.3e "
			             "(%.0f and %.0f times the bound); %d elements change their rule within the step, %d their "
			             "class\n", sigma, k, check.worst, bound, check.worstOff[ 0 ], check.worstOff[ 1 ],
			             check.worstOff[ 0 ]/bound, check.worstOff[ 1 ]/bound, check.classificationChanges,
			             check.classChanges );
			std::fflush( stdout );
			BOOST_TEST( check.classChanges == 0, "sigma " << sigma << ", k = " << k << ": " << check.classChanges
			            << " elements change their class within the step, so the difference reads the rule "
			            "switching and not the Jacobian" );
			BOOST_TEST( check.worst < bound, "sigma " << sigma << ", k = " << k << ": the NPC Jacobian misses a "
			            "central difference of the NPC residual by " << check.worst << " of the direction, against "
			            << bound << ". In single the difference is the residual's rounding over the step through "
			            "J^{-1} (M-548; CutSourceJacobian's assembled check, M-543)" );
			for ( int label : { 0, 1 } )
			{
				std::size_t const l = static_cast< std::size_t >( label );
				BOOST_TEST( check.worstOff[ l ] > 10.0*bound, "sigma " << sigma << ", k = " << k << ": with "
				            << labelName( label ) << "'s edge term off the miss is " << check.worstOff[ l ]
				            << ", within ten times the bound: the check cannot see it" );
			}
		}
}

namespace
{
	struct BorderCheck
	{
		std::array< int, 2 > cut{ 0, 0 };
		int classificationChanges = 0;
		/// Of them, the elements whose class changes.
		int classChanges = 0;
		double axisColumn = 0.0, boundaryColumn = 0.0, currentColumn = 0.0;
		double axisCorner = 0.0, boundaryCorner = 0.0;
		/// The current row along a direction over every potential dof, over
		/// psi_bnd's cut elements' and over psi_inner's.
		std::array< double, 3 > rows{ 0.0, 0.0, 0.0 };
		/// [l]: with label l's edge parts off.
		std::array< double, 2 > axisColumnOff{}, boundaryColumnOff{}, axisCornerOff{}, boundaryCornerOff{};
		std::array< std::array< double, 3 >, 2 > rowsOff{};
		/// The assembled corners and their interior parts.
		double againstAxis = 0.0, againstBoundary = 0.0, axisScale = 0.0, boundaryScale = 0.0;
		/// With a following tau: face points whose reading changes within
		/// the steps, admitted [ 0 ] and branch [ 1 ], how many of the
		/// centre's are on the following branch of how many, and each
		/// column's face part -- the column less a twin solver's with no
		/// following tau at the same state -- relative to the column.
		std::array< int, 2 > readingChanges{ 0, 0 };
		/// Face points changing branch within the scale's step alone, which
		/// the current column reads; the counts above are the labels' steps'.
		int scaleBranchChanges = 0;
		/// Elements crossing a kink of the per-element tau (markKinks())
		/// within the labels' steps and within the scale's. Their rows --
		/// each one's potential rows and its faces' trace rows, all its tau
		/// reaches -- are left out of the columns' misses and face parts that
		/// those steps difference, so a column is held where it is a
		/// derivative and nowhere else.
		int labelKinks = 0, scaleKinks = 0;
		int following = 0, facePoints = 0;
		double axisFacePart = 0.0, boundaryFacePart = 0.0, currentFacePart = 0.0;
	};

	/*
	 * THE STEPS OF THE BORDER CHECK, OF T, THE SAME IN BOTH BUILDS (M-548).
	 * Both labels and a direction in the state move an edge; the scale moves
	 * none and the residual is linear in it.
	 *
	 *   THE LABELS TAKE A CENTRAL DIFFERENCE AT 6e-4. Single's rounding over
	 *   the step reads 2.4e-3 on the columns at 1e-4 and falls as the step
	 *   (8.8e-4 at 3e-4); double's truncation rises as its square, 1.6e-4 to
	 *   1.15e-3 at 1e-3 on psi_bnd's column, 5.4e-5 to 4.1e-4 at 6e-4.
	 *   Richardson at 6e-4 would need 1.2e-3, where double's truncation is
	 *   gone but single's rounding is weighted up by 5/3.
	 *   THE DIRECTIONS TAKE 1e-2: per dof that is 1e-2 T/sqrt( n ), and no
	 *   element changes its class within it.
	 *   THE SCALE TAKES 1e-2, exact but for the rounding: single 7.9e-5 to
	 *   1.0e-4, double 1.5e-13.
	 */
	double const labelStep = 6.0e-4;
	double const directionStep = 1.0e-2;
	double const scaleStep = 1.0e-2;

	/// CutBorderJacobian's checkBorders() on the box: each column and row
	/// against a central difference of the bordered residual at the exact
	/// labels, psi_inner in the axis slot, at the steps above; directions
	/// are differenced along the step actually stored.
	/// With a following tau of margin @a theta and beside the conductor
	/// split @a conductors, where given, at vanishing order @a j, the
	/// state perturbed by @a amplitude of T at @a phase.
	BorderCheck checkBorders( int k, int n, double sigma, double theta = 0.0,
	                          meq::ConductorField const *conductors = nullptr, int j = 0,
	                          double amplitude = 1.0e-3, double phase = 0.4, double currentScaleStep = scaleStep,
	                          double labelsStep = labelStep )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, n );
		TwoLabelEdge const eq = fixtureOf( j );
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
				at( i ) += amplitude*eq.innerLabel()*std::sin( 1.7*i + phase );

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
		auto const elementReading = solver.followingTauElements( at );
		std::vector< bool > labelKinked, scaleKinked;
		check.facePoints = static_cast< int >( reading.size() );
		for ( auto const &point : reading )
			check.following += point.following ? 1 : 0;
		// The face term's reading counts within the labels' steps, and apart
		// within the scale's; the current, which the directions' steps
		// difference, reads no tau. 0 labels, 1 the scale, -1 neither.
		int faceStep = 0;
		auto changes = [ & ]( mfem::Vector const &x )
		{
			auto const other = certificatesOf( certificate, potential, x, potentialOffset );
			for ( std::size_t e = 0; e < centre.size(); ++e )
			{
				check.classificationChanges += other[ e ] == centre[ e ] ? 0 : 1;
				check.classChanges += other[ e ].cls == centre[ e ].cls ? 0 : 1;
			}
			if ( theta > 0.0 && faceStep >= 0 )
			{
				auto const faces = solver.followingTauReading( x );
				std::array< int, 2 > const moved = readingChanges( reading, faces );
				markKinks( reading, faces, elementReading, solver.followingTauElements( x ),
				           faceStep == 0 ? labelKinked : scaleKinked );
				if ( faceStep == 0 )
				{
					check.readingChanges[ 0 ] += moved[ 0 ];
					check.readingChanges[ 1 ] += moved[ 1 ];
				}
				else
					check.scaleBranchChanges += moved[ 1 ];
			}
		};
		// The potential and trace rows: a column's domain part is on the
		// first, and the following tau's face part on both.
		std::vector< bool > labelSkip, scaleSkip;
		auto relative = [ & ]( mfem::Vector const &assembled, mfem::Vector const &differenced,
		                       std::vector< bool > const &skip )
		{
			double error = 0.0;
			double norm = 0.0;
			for ( int i = potentialOffset; i < size; ++i )
			{
				if ( !skip.empty() && skip[ static_cast< std::size_t >( i ) ] )
					continue;
				double const e = assembled( i ) - differenced( i );
				error += e*e;
				norm += assembled( i )*assembled( i );
			}
			return std::sqrt( error/norm );
		};
		double const h = labelsStep*eq.innerLabel();
		mfem::Vector up, down;
		auto residualDifference = [ & ]( double ua, double ub )
		{
			auto central = [ & ]( double s )
			{
				labels( axis + s*ua, boundary + s*ub, scale );
				changes( at );
				solver.evaluateResidual( at, up );
				labels( axis - s*ua, boundary - s*ub, scale );
				changes( at );
				solver.evaluateResidual( at, down );
				labels( axis, boundary, scale );
				mfem::Vector difference( up );
				difference -= down;
				difference /= 2.0*s;
				return difference;
			};
			return central( h );
		};
		mfem::Vector const dAxis = residualDifference( 1.0, 0.0 );
		mfem::Vector const dBoundary = residualDifference( 0.0, 1.0 );
		mfem::Vector dScale;
		faceStep = 1;
		{
			labels( axis, boundary, scale + currentScaleStep );
			changes( at );
			solver.evaluateResidual( at, up );
			labels( axis, boundary, scale - currentScaleStep );
			changes( at );
			solver.evaluateResidual( at, down );
			labels( axis, boundary, scale );
			dScale = up;
			dScale -= down;
			dScale /= 2.0*currentScaleStep;
		}
		faceStep = -1;
		check.labelKinks = countKinked( labelKinked );
		check.scaleKinks = countKinked( scaleKinked );
		// The rows a kinked element's tau reaches: its potential rows and the
		// trace rows of its faces.
		auto rowsOf = [ & ]( std::vector< bool > const &kinked )
		{
			std::vector< bool > skip( static_cast< std::size_t >( size ), false );
			mfem::FiniteElementSpace &trace = solver.traceSpace();
			mfem::Mesh const &elements = *potential.GetMesh();
			mfem::Array< int > dofs, faces, orientation;
			for ( std::size_t e = 0; e < kinked.size(); ++e )
			{
				if ( !kinked[ e ] )
					continue;
				int const element = static_cast< int >( e );
				potential.GetElementVDofs( element, dofs );
				for ( int i = 0; i < dofs.Size(); ++i )
					skip[ static_cast< std::size_t >( potentialOffset + dofs[ i ] ) ] = true;
				elements.GetElementEdges( element, faces, orientation );
				for ( int f = 0; f < faces.Size(); ++f )
				{
					trace.GetFaceVDofs( faces[ f ], dofs );
					for ( int i = 0; i < dofs.Size(); ++i )
						skip[ static_cast< std::size_t >( traceOffset + dofs[ i ] ) ] = true;
				}
			}
			return skip;
		};
		labelSkip = rowsOf( labelKinked );
		scaleSkip = rowsOf( scaleKinked );
		auto currentDifference = [ & ]( double ua, double ub )
		{
			labels( axis + h*ua, boundary + h*ub, scale );
			changes( at );
			double const plus = solver.assemblePlasmaCurrent( at );
			labels( axis - h*ua, boundary - h*ub, scale );
			changes( at );
			double const minus = solver.assemblePlasmaCurrent( at );
			labels( axis, boundary, scale );
			return ( plus - minus )/( 2.0*h );
		};
		double const currentAxis = currentDifference( 1.0, 0.0 );
		double const currentBoundary = currentDifference( 0.0, 1.0 );
		/*
		 * THE CURRENT ROW ALONG THREE DIRECTIONS IN THE POTENTIAL: one over
		 * every dof, and one per label over the dofs of the elements that
		 * label cuts, where its edge part lives. Each is differenced along the
		 * step as stored, at @a directionStep of T.
		 */
		std::array< std::vector< int >, 3 > supports;
		{
			mfem::Array< int > dofs;
			for ( int i = potentialOffset; i < potentialEnd; ++i )
				supports[ 0 ].push_back( i );
			for ( int e = 0; e < potential.GetNE(); ++e )
			{
				Certificate const &c = centre[ static_cast< std::size_t >( e ) ];
				if ( c.cls != static_cast< int >( meq::CutClass::Cut ) )
					continue;
				potential.GetElementVDofs( e, dofs );
				for ( int i = 0; i < dofs.Size(); ++i )
					supports[ 1 + static_cast< std::size_t >( c.label ) ].push_back( potentialOffset + dofs[ i ] );
			}
		}
		std::array< mfem::Vector, 3 > d;
		std::array< double, 3 > currentAlong{ 0.0, 0.0, 0.0 };
		for ( std::size_t which = 0; which < 3; ++which )
		{
			mfem::Vector unit( size );
			unit = 0.0;
			for ( int i : supports[ which ] )
				unit( i ) = which == 0 ? std::cos( 2.3*i ) + 0.5*std::sin( 0.7*i ) : 1.0;
			unit /= unit.Norml2();
			double const hd = directionStep*eq.innerLabel();
			auto central = [ & ]( double s, mfem::Vector &taken )
			{
				mfem::Vector plusState( at ), minusState( at );
				plusState.Add( s, unit );
				minusState.Add( -s, unit );
				changes( plusState );
				changes( minusState );
				taken = plusState;
				taken -= minusState;
				taken /= 2.0*s;
				return ( solver.assemblePlasmaCurrent( plusState ) - solver.assemblePlasmaCurrent( minusState ) )
				       /( 2.0*s );
			};
			currentAlong[ which ] = central( hd, d[ which ] );
		}

		std::array< double, 3 > rowScale{ 0.0, 0.0, 0.0 };
		struct Pieces
		{
			double axisColumn, boundaryColumn;
			std::array< double, 3 > rows;
			double againstAxis, againstBoundary;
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
			out.axisColumn = relative( column, dAxis, labelSkip );
			BOOST_REQUIRE( solver.assembleNormalisationColumn( at, false, column ) );
			out.boundaryColumn = relative( column, dBoundary, labelSkip );
			if ( all )
			{
				solver.assembleCurrentColumn( at, column );
				check.currentColumn = relative( column, dScale, scaleSkip );
			}
			mfem::Vector row;
			solver.assembleCurrentRow( at, row );
			for ( std::size_t which = 0; which < 3; ++which )
			{
				if ( all )
				{
					double norm = 0.0;
					for ( int i : supports[ which ] )
						norm += row( i )*row( i );
					rowScale[ which ] = std::sqrt( norm );
				}
				out.rows[ which ] = std::abs( ( row*d[ which ] ) - currentAlong[ which ] )/rowScale[ which ];
			}
			solver.assembleCurrentNormalisationCorner( at, out.againstAxis, out.againstBoundary );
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
			auto part = [ & ]( mfem::Vector const &a, mfem::Vector const &b, std::vector< bool > const &skip )
			{
				double difference = 0.0, norm = 0.0;
				for ( int i = potentialOffset; i < potentialEnd; ++i )
				{
					if ( !skip.empty() && skip[ static_cast< std::size_t >( i ) ] )
						continue;
					difference += ( a( i ) - b( i ) )*( a( i ) - b( i ) );
					norm += a( i )*a( i );
				}
				return std::sqrt( difference/norm );
			};
			for ( bool axisSlot : { true, false } )
			{
				BOOST_REQUIRE( solver.assembleNormalisationColumn( at, axisSlot, followed ) );
				BOOST_REQUIRE( plain.assembleNormalisationColumn( at, axisSlot, without ) );
				( axisSlot ? check.axisFacePart : check.boundaryFacePart ) = part( followed, without, labelSkip );
			}
			solver.assembleCurrentColumn( at, followed );
			plain.assembleCurrentColumn( at, without );
			check.currentFacePart = part( followed, without, scaleSkip );
		}
		Pieces const outerOff = assembled( 0.0, 1.0, false );
		Pieces const innerOff = assembled( 1.0, 0.0, false );
		check.axisColumn = on.axisColumn;
		check.boundaryColumn = on.boundaryColumn;
		check.rows = on.rows;
		for ( Pieces const *off : { &outerOff, &innerOff } )
		{
			std::size_t const l = off == &outerOff ? 0 : 1;
			check.axisColumnOff[ l ] = off->axisColumn;
			check.boundaryColumnOff[ l ] = off->boundaryColumn;
			check.rowsOff[ l ] = off->rows;
		}
		/*
		 * EACH CORNER RELATIVE TO ITS INTERIOR PART, the corner with its own
		 * label's edge part off: the corner itself is a near-cancellation of
		 * that part and the edge's (M-548).
		 */
		check.axisScale = std::abs( innerOff.againstAxis );
		check.boundaryScale = std::abs( outerOff.againstBoundary );
		check.againstAxis = on.againstAxis;
		check.againstBoundary = on.againstBoundary;
		check.axisCorner = std::abs( on.againstAxis - currentAxis )/check.axisScale;
		check.boundaryCorner = std::abs( on.againstBoundary - currentBoundary )/check.boundaryScale;
		check.axisCornerOff = { std::abs( outerOff.againstAxis - currentAxis )/check.axisScale,
		                        std::abs( innerOff.againstAxis - currentAxis )/check.axisScale };
		check.boundaryCornerOff = { std::abs( outerOff.againstBoundary - currentBoundary )/check.boundaryScale,
		                            std::abs( innerOff.againstBoundary - currentBoundary )/check.boundaryScale };
		if ( theta > 0.0 )
			std::printf( "  theta %.1f%s: %d of %d face points following, %d change their admission and %d their "
			             "branch within the labels' steps, %d their branch within the scale's; the columns' face "
			             "parts psi_inner %.3e, psi_bnd %.3e, current %.3e\n", theta,
			             conductors ? ", the conductor split" : "", check.following, check.facePoints,
			             check.readingChanges[ 0 ], check.readingChanges[ 1 ], check.scaleBranchChanges,
			             check.axisFacePart, check.boundaryFacePart, check.currentFacePart );
		std::printf( "  sigma %+.0f, k = %d, n = %d: %d elements cut at psi_bnd, %d at psi_inner, %d changes\n"
		             "    psi_inner column %.3e (outer off %.3e, inner off %.3e)\n"
		             "    psi_bnd column   %.3e (outer off %.3e, inner off %.3e)\n"
		             "    current column %.3e\n"
		             "    current row over every dof %.3e (outer off %.3e, inner off %.3e)\n"
		             "    current row over psi_bnd's cut elements %.3e (outer off %.3e, inner off %.3e)\n"
		             "    current row over psi_inner's cut elements %.3e (outer off %.3e, inner off %.3e)\n"
		             "    corner psi_inner %.6e, %.3e of its interior part %.6e (outer off %.3e, inner off %.3e)\n"
		             "    corner psi_bnd %.6e, %.3e of its interior part %.6e (outer off %.3e, inner off %.3e)\n",
		             sigma, k, n, check.cut[ 0 ], check.cut[ 1 ], check.classificationChanges, check.axisColumn,
		             check.axisColumnOff[ 0 ], check.axisColumnOff[ 1 ], check.boundaryColumn,
		             check.boundaryColumnOff[ 0 ], check.boundaryColumnOff[ 1 ], check.currentColumn,
		             check.rows[ 0 ], check.rowsOff[ 0 ][ 0 ], check.rowsOff[ 1 ][ 0 ],
		             check.rows[ 1 ], check.rowsOff[ 0 ][ 1 ], check.rowsOff[ 1 ][ 1 ],
		             check.rows[ 2 ], check.rowsOff[ 0 ][ 2 ], check.rowsOff[ 1 ][ 2 ],
		             check.againstAxis, check.axisCorner, check.axisScale, check.axisCornerOff[ 0 ],
		             check.axisCornerOff[ 1 ], check.againstBoundary, check.boundaryCorner, check.boundaryScale,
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
///
/// ONE INSTRUMENT AND ONE BOUND, 1e-3, IN BOTH BUILDS (M-548), the steps
/// above. Each label's edge parts off are held to ten times the bound on the
/// pieces it moves, and the other label's off within it.
///
///   THE COLUMNS read single's rounding over the step and double's
///   truncation: psi_inner's 3.7e-4 to 4.3e-4 in single, 1.4e-5 to 3.9e-5 in
///   double; psi_bnd's 3.3e-4 to 4.7e-4 in single, 5.4e-5 to 4.1e-4 in
///   double. Either label's edge part off reads 0.92 to 1.07.
///   THE CURRENT ROW is read along a direction constant on the potential dofs
///   of the elements each label cuts, which moves that label's edge
///   coherently, relative to the row's norm there: along a direction over
///   every dof the outer label's edge part is 2.3e-4 of the row at k = 1, so
///   no bound the rounding allows could see it, and on the cut elements it
///   is 0.52 to 1.37 (the inner's 0.39 to 0.77). The row along every dof is
///   still held to the bound.
///   THE CORNERS relative to their interior part, the corner with its own
///   label's edge part off: each corner is a near-cancellation of that part
///   and the edge's, -3.56 + 3.61 for psi_bnd's and 0.895 - 0.857 for
///   psi_inner's at k = 1, so relative to itself the rounding is amplified
///   up to seventy times. They read 8.5e-8 to 3.2e-6 in single.
///
/// THE PRECONDITION, ASSERTED: no element changes its class within a step.
/// Within the labels' step double changes 3 to 5 elements' rule point count
/// at k = 2, 3 (R5 refining the cut, by its tolerance, 1e-12 of the
/// element's integral); single changes none. Both counts are printed.
BOOST_AUTO_TEST_CASE( bothLabelsBorderColumnsAreTheBorderedResidualsDerivatives )
{
	double const bound = 1.0e-3;
	for ( double sigma : { 1.0, -1.0 } )
		for ( int k : { 1, 2, 3 } )
		{
			BorderCheck const c = checkBorders( k, 16, sigma );
			std::string const where = "sigma " + std::to_string( static_cast< int >( sigma ) ) + ", k = "
			                          + std::to_string( k ) + ": ";
			std::printf( "    %d elements change their rule within the steps, %d their class\n",
			             c.classificationChanges, c.classChanges );
			BOOST_TEST( c.classChanges == 0, where << c.classChanges << " elements change their class within the "
			            "steps, so the differences read a rule switch and not a derivative" );
			BOOST_TEST( ( c.cut[ 0 ] > 10 && c.cut[ 1 ] > 10 ) );
			auto holds = [ & ]( char const *piece, double miss, double ownOff, double otherOff, bool otherBlind )
			{
				std::printf( "    %s: miss %.3e against %.0e; own edge off %.3e (%.0f times the bound), the other "
				             "label's off %.3e\n", piece, miss, bound, ownOff, ownOff/bound, otherOff );
				BOOST_TEST( miss < bound, where << piece << " misses the bordered residual's derivative by " << miss
				            << ", against " << bound );
				BOOST_TEST( ownOff > 10.0*bound, where << piece << " cannot see its own label's edge part: off it "
				            "misses by " << ownOff << ", within ten times the bound" );
				if ( otherBlind )
					BOOST_TEST( otherOff < bound, where << piece << " read the other label's edge part: " << otherOff );
			};
			holds( "psi_inner's column", c.axisColumn, c.axisColumnOff[ 1 ], c.axisColumnOff[ 0 ], true );
			holds( "psi_bnd's column", c.boundaryColumn, c.boundaryColumnOff[ 0 ], c.boundaryColumnOff[ 1 ], true );
			holds( "the current row on psi_bnd's cut elements", c.rows[ 1 ], c.rowsOff[ 0 ][ 1 ], c.rowsOff[ 1 ][ 1 ],
			       false );
			holds( "the current row on psi_inner's cut elements", c.rows[ 2 ], c.rowsOff[ 1 ][ 2 ],
			       c.rowsOff[ 0 ][ 2 ], false );
			holds( "the psi_inner corner", c.axisCorner, c.axisCornerOff[ 1 ], c.axisCornerOff[ 0 ], true );
			holds( "the psi_bnd corner", c.boundaryCorner, c.boundaryCornerOff[ 0 ], c.boundaryCornerOff[ 1 ], true );
			BOOST_TEST( c.rows[ 0 ] < bound, where << "the current row along every dof misses by " << c.rows[ 0 ] );
			BOOST_TEST( c.currentColumn < bound, where << "the current column misses by " << c.currentColumn );
		}
}

/*
 * EVERY EDGE PART IS THE CUT RULE'S OWN DERIVATIVE (CutPlasmaEdge::
 * ownDerivative, EDGE-NEWTON-PLAN.md section 1.4): the residual and the
 * delivered current sum over the cut rule's points, which move with the
 * labels and the state, so each edge part is the derivative of that sum --
 * J^Gamma on each label's cut elements, psi_inner's and psi_bnd's columns,
 * the current row along each label's cut elements' dofs, and both corners --
 * against a ladder of central differences, at j = 0, k = 2, both
 * orientations. And the Jacobian-vector product's edge term
 * (addEdgeProduct()) is J^Gamma applied, to the bit's neighbourhood.
 *
 * THE LADDER DIFFERENCES AN INSTRUMENT IN DOUBLE, IN EITHER BUILD: each
 * cut element's residual rows and delivered current summed on the cut rule
 * built in double (SourceIntegrator::ruleInDouble()), on the element's map
 * and nodal basis in double (DoubleTriangle). A difference of the working
 * precision's own sums returns its rounding amplified by the edge part's
 * cancellation, which in single leaves the ladder's spread at 1e-2 of the
 * pieces; the instrument's spread is double's in both builds. The bound is
 * the ladder's own, as RotatingMirror's case 5c -- the spread of the
 * differences about the middle step h, |D( h ) - D( 4h )| + |D( h ) -
 * D( h/4 )|, h = eps^( 1/3 ) of T in double, the step that balances
 * truncation against the instrument's rounding -- plus the product's own
 * evaluation in its working precision, C u ||block|| per element
 * (workingPrecisionTerm(), C the operation count), the same formula in both
 * builds and far below the spread in double. Nothing is chosen. AT THE
 * DERIVED ORDERS the claim is asserted besides: each piece within 5e-7 of
 * itself, what a Jacobian keeping Newton converging to a 5e-7 answer needs,
 * in both builds; there the rule's thousands of points make the C u term
 * the looser of the two. ( 2, 2 ) is an order no run takes, kept so that
 * the control can see the rule's own error move, and is held to the bound
 * alone. The instrument is printed against the residual's and the
 * current's own sums.
 * The transport form beside it (ownDerivative false): the exactly
 * integrated plasma's derivative, which misses the rule's own quadrature
 * error's (M-572).
 *
 * AT THE DERIVED ORDERS this fixture's F is integrated so nearly exactly
 * that the transport form is within the ladder too. AT ORDERS ( 2, 2 ), R5
 * off, the rule's own error is large and moves: there the transport form is
 * held to miss by more than ten times the bound, which is the check seeing
 * what it checks (M-574).
 *
 * ELEMENT BY ELEMENT, AND THE PRECONDITION HELD ON EACH: every piece is
 * summed over the elements whose own rule -- its class, the label that cuts
 * it, its arcs' topology and its points -- holds through the ladder's every
 * rung, so the differences read a derivative and not a switch. A potential
 * row is its element's alone, so an element switching within the step
 * leaves the others' differences derivatives; the columns' and the
 * corners' are the labels' moves, the row's and J^Gamma's each element's
 * own directions, the current per element on its own cut rule. The case
 * asserts that the rule holds on most of each piece's elements. The pieces
 * are read on the cut elements, where the rule moves; an uncut element's
 * column is the fixed rule's (bothLabelsBorderColumnsAreTheBordered-
 * ResidualsDerivatives). One instrument, one step and one bound, in both
 * builds.
 */
namespace
{
	struct LadderMiss
	{
		std::string name;
		double own = 0.0, transport = 0.0, spread = 0.0;
		/// The working precision's own term, C u ||block|| over the
		/// elements read (workingPrecisionTerm()).
		double floor = 0.0;
		/// The elements (or element directions) whose rule holds through the
		/// ladder, of how many.
		int held = 0, total = 0;
	};

	/**
	 * AN AFFINE TRIANGLE AND ITS NODAL BASIS, IN DOUBLE IN EITHER BUILD: the
	 * map from MFEM's reference triangle through the element's three vertices,
	 * and the Lagrange basis at the element's own nodes (the potential space's
	 * GaussLobatto L2 basis), its monomial coefficients solved in double. The
	 * instrument's shapes and points, without the working precision's
	 * rounding of either.
	 */
	struct DoubleTriangle
	{
		std::array< double, 2 > origin{};
		std::array< double, 4 > map{};   // ( dR/dxi, dR/deta, dz/dxi, dz/deta )
		double determinant = 0.0;
		std::vector< std::array< int, 2 > > powers;
		std::vector< double > coefficients;   // L_i = sum_j coefficients[ j*dof + i ] m_j

		DoubleTriangle( mfem::Mesh &mesh, int e, mfem::FiniteElement const &el )
		{
			mfem::Array< int > vertices;
			mesh.GetElementVertices( e, vertices );
			std::array< std::array< double, 2 >, 3 > v{};
			for ( int k = 0; k < 3; ++k )
				for ( int c = 0; c < 2; ++c )
					v[ static_cast< std::size_t >( k ) ][ static_cast< std::size_t >( c ) ]
						= static_cast< double >( mesh.GetVertex( vertices[ k ] )[ c ] );
			origin = v[ 0 ];
			map = { v[ 1 ][ 0 ] - v[ 0 ][ 0 ], v[ 2 ][ 0 ] - v[ 0 ][ 0 ], v[ 1 ][ 1 ] - v[ 0 ][ 1 ],
			        v[ 2 ][ 1 ] - v[ 0 ][ 1 ] };
			determinant = std::abs( map[ 0 ]*map[ 3 ] - map[ 1 ]*map[ 2 ] );
			int const order = el.GetOrder();
			for ( int total = 0; total <= order; ++total )
				for ( int a = total; a >= 0; --a )
					powers.push_back( { a, total - a } );
			int const dof = el.GetDof();
			BOOST_REQUIRE_EQUAL( static_cast< int >( powers.size() ), dof );
			// V C = I, V_ij = m_j( node_i ), by elimination with partial pivoting.
			std::vector< double > system( static_cast< std::size_t >( dof*2*dof ), 0.0 );
			auto entry = [ & ]( int r, int c ) -> double & { return system[ static_cast< std::size_t >( r*2*dof + c ) ]; };
			mfem::IntegrationRule const &nodes = el.GetNodes();
			for ( int i = 0; i < dof; ++i )
			{
				std::vector< double > m;
				monomials( static_cast< double >( nodes.IntPoint( i ).x ), static_cast< double >( nodes.IntPoint( i ).y ),
				           m );
				for ( int j = 0; j < dof; ++j )
					entry( i, j ) = m[ static_cast< std::size_t >( j ) ];
				entry( i, dof + i ) = 1.0;
			}
			for ( int c = 0; c < dof; ++c )
			{
				int pivot = c;
				for ( int r = c + 1; r < dof; ++r )
					if ( std::abs( entry( r, c ) ) > std::abs( entry( pivot, c ) ) )
						pivot = r;
				for ( int k = 0; k < 2*dof; ++k )
					std::swap( entry( c, k ), entry( pivot, k ) );
				double const diagonal = entry( c, c );
				for ( int k = 0; k < 2*dof; ++k )
					entry( c, k ) /= diagonal;
				for ( int r = 0; r < dof; ++r )
				{
					if ( r == c )
						continue;
					double const factor = entry( r, c );
					for ( int k = 0; k < 2*dof; ++k )
						entry( r, k ) -= factor*entry( c, k );
				}
			}
			coefficients.resize( static_cast< std::size_t >( dof*dof ) );
			for ( int j = 0; j < dof; ++j )
				for ( int i = 0; i < dof; ++i )
					coefficients[ static_cast< std::size_t >( j*dof + i ) ] = entry( j, dof + i );
		}

		void monomials( double xi, double eta, std::vector< double > &out ) const
		{
			out.resize( powers.size() );
			for ( std::size_t j = 0; j < powers.size(); ++j )
				out[ j ] = std::pow( xi, powers[ j ][ 0 ] )*std::pow( eta, powers[ j ][ 1 ] );
		}

		/// The basis at the reference point, and the physical point.
		void at( double xi, double eta, std::vector< double > &shape, double &radius, double &z ) const
		{
			std::vector< double > m;
			monomials( xi, eta, m );
			std::size_t const dof = powers.size();
			shape.assign( dof, 0.0 );
			for ( std::size_t j = 0; j < dof; ++j )
				for ( std::size_t i = 0; i < dof; ++i )
					shape[ i ] += coefficients[ j*dof + i ]*m[ j ];
			radius = origin[ 0 ] + map[ 0 ]*xi + map[ 1 ]*eta;
			z = origin[ 1 ] + map[ 2 ]*xi + map[ 3 ]*eta;
		}
	};

	/// The pieces at element degree @a k on n x n, orientation @a sigma, the
	/// rule's interface order and volume degree both @a ruleOrder with R5
	/// off, or derived where it is zero.
	std::vector< LadderMiss > ownDerivativeLadders( int k, int n, double sigma, int ruleOrder )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, n );
		TwoLabelEdge const eq = fixtureOf( 0 );
		BoxEdgeSource source( eq, sigma, throat );
		mfem::FunctionCoefficient state( [ &eq, sigma ]( mfem::Vector const &x )
		{
			return sigma*eq.psi( x( 0 ), x( 1 ) );
		} );
		meq::GradShafranovSolver solver( mesh, k );
		solver.setSource( source, sigma*eq.innerLabel() );
		solver.setAxisFluxPoint( electrodeR( eq ), electrodeZ( eq ) );
		solver.setBoundaryFluxPoint( limiterR( eq ), limiterZ( eq ) );
		solver.setBoundaryFluxInitial( 0.0 );
		solver.setPlasmaCurrent( 1.0 );
		solver.setBoundaryData( state );
		solver.setInitialGuess( state );
		meq::CutPlasmaEdge on;
		on.enabled = true;
		if ( ruleOrder > 0 )
		{
			// R5 off: its refinement would follow the low order's interface
			// error and change the rule within the ladder.
			on.interfaceOrder = ruleOrder;
			on.volumeDegree = ruleOrder;
			on.interfaceTolerance = std::numeric_limits< double >::infinity();
		}
		solver.setCutPlasmaEdge( on );
		solver.prepare();

		double const axis = sigma*eq.innerLabel();
		double const boundary = 0.0;
		auto labels = [ & ]( double a, double b ) { source.setNormalisation( a, b ); };
		mfem::Vector at( solver.state() );
		int const size = at.Size();
		int const traceOffset = size - solver.reducedSolution().Size();
		int const potentialOffset = solver.fluxSpace().GetVSize();
		std::vector< bool > isEssential( static_cast< std::size_t >( size ), false );
		mfem::Array< int > const &essential = solver.essentialTraceDofs();
		for ( int i = 0; i < essential.Size(); ++i )
			isEssential[ static_cast< std::size_t >( traceOffset + essential[ i ] ) ] = true;
		for ( int i = 0; i < size; ++i )
			if ( !isEssential[ static_cast< std::size_t >( i ) ] )
				at( i ) += 1.0e-3*eq.innerLabel()*std::sin( 1.7*i + 0.4 );

		mfem::FiniteElementSpace &potential = solver.potentialSpace();
		meq::CutPlasmaEdge transport = on;
		transport.ownDerivative = false;
		meq::CutPlasmaEdge edgeOff = on;
		edgeOff.edgeWeight = 0.0;
		meq::SourceIntegrator own( source ), plain( source ), noEdge( source );
		own.setCutPlasmaEdge( &on );
		plain.setCutPlasmaEdge( &transport );
		noEdge.setCutPlasmaEdge( &edgeOff );
		for ( meq::SourceIntegrator *integrator : { &own, &plain, &noEdge } )
			integrator->buildCutTables( potential );

		labels( axis, boundary );
		auto const centre = certificatesOf( own, potential, at, potentialOffset );
		int const elements = potential.GetNE();
		// The instrument is in double in either build (exactSum() below), so
		// its step is double's.
		double const h = std::cbrt( std::numeric_limits< double >::epsilon() )*eq.innerLabel();
		std::array< double, 3 > const steps{ 4.0*h, h, 0.25*h };
		auto isCut = [ & ]( int e )
		{
			return centre[ static_cast< std::size_t >( e ) ].cls == static_cast< int >( meq::CutClass::Cut );
		};

		/*
		 * ONE PIECE, SUMMED ELEMENT BY ELEMENT over the elements whose own
		 * rule holds through the ladder: the squares of the own derivative's
		 * miss, the transport form's, the piece itself, and the ladder's two
		 * rungs. A potential row is its element's alone (L2), so an element
		 * whose rule switches within the step leaves every other element's
		 * difference a derivative.
		 */
		struct Sum
		{
			double own = 0.0, transport = 0.0, scale = 0.0, coarse = 0.0, fine = 0.0, floor = 0.0;
			int held = 0, total = 0;
			void add( double ownMiss, double transportMiss, double value, double coarseRung, double fineRung )
			{
				own += ownMiss*ownMiss;
				transport += transportMiss*transportMiss;
				scale += value*value;
				coarse += coarseRung*coarseRung;
				fine += fineRung*fineRung;
			}
			/// One element's working-precision term.
			void addFloor( double term )
			{
				floor += term*term;
			}
		};
		std::vector< LadderMiss > out;
		std::vector< std::array< int, 2 > > heldCounts;
		auto record = [ & ]( std::string const &name, Sum const &sum, bool transportRead = true )
		{
			LadderMiss m;
			m.name = name;
			double const scale = std::sqrt( sum.scale );
			m.own = std::sqrt( sum.own )/scale;
			m.transport = transportRead ? std::sqrt( sum.transport )/scale : std::numeric_limits< double >::quiet_NaN();
			m.spread = ( std::sqrt( sum.coarse ) + std::sqrt( sum.fine ) )/scale;
			m.floor = std::sqrt( sum.floor )/scale;
			m.held = sum.held;
			m.total = sum.total;
			out.push_back( m );
		};

		/*
		 * THE WORKING PRECISION'S OWN TERM, C u ||block||, on element e: u
		 * real_t's epsilon, ||block|| the norm of the element's block of the
		 * piece, and C the evaluation's operation count. Each entry is a sum
		 * over the element's n rule points (inside and outside; the motion
		 * sums over the same points), each term carrying psi_h, a d-term dot
		 * product of the shapes, a shape, itself d terms of the basis, and
		 * eight roundings of its own -- the four products of G = |det J| a
		 * phi_i/R and the two of its slope, and the two the motion's dx, dy
		 * and dw multiply -- so C = n + 2 d + 8, the first-order bound of a
		 * recursive sum of n terms each of 2 d + 8 operations, against the
		 * block's norm. The same formula in both builds; in double it is far
		 * below the ladder.
		 */
		double const roundOff = static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() );
		auto workingPrecisionTerm = [ & ]( int e, double blockNorm )
		{
			int const dof = potential.GetFE( e )->GetDof();
			double const operations = static_cast< double >( centre[ static_cast< std::size_t >( e ) ].points )
			                          + 2.0*dof + 8.0;
			return operations*roundOff*blockNorm;
		};

		// The element's potential values at a state, in the working precision
		// and in double, and a double state moved along a direction.
		mfem::Array< int > dofs;
		auto elementState = [ & ]( mfem::Vector const &x, int e )
		{
			potential.GetElementVDofs( e, dofs );
			mfem::Vector elfun( dofs.Size() );
			for ( int i = 0; i < dofs.Size(); ++i )
				elfun( i ) = x( potentialOffset + dofs[ i ] );
			return elfun;
		};
		auto centreValues = [ & ]( int e )
		{
			mfem::Vector const elfun = elementState( at, e );
			std::vector< double > out( static_cast< std::size_t >( elfun.Size() ) );
			for ( int i = 0; i < elfun.Size(); ++i )
				out[ static_cast< std::size_t >( i ) ] = static_cast< double >( elfun( i ) );
			return out;
		};
		auto moved = []( std::vector< double > x, double step, mfem::Vector const &direction )
		{
			for ( std::size_t i = 0; i < x.size(); ++i )
				x[ i ] += step*static_cast< double >( direction( static_cast< int >( i ) ) );
			return x;
		};
		// Whether element e's rule at @a elfun is its centre's.
		auto holds = [ & ]( int e, mfem::Vector const &elfun )
		{
			mfem::FiniteElement const &el = *potential.GetFE( e );
			Certificate const &c = centre[ static_cast< std::size_t >( e ) ];
			meq::CutQuadrature< mfem::real_t > rule;
			int const cls = static_cast< int >( own.cutElement( el, elfun, rule, e ) );
			return cls == c.cls && ( cls != static_cast< int >( meq::CutClass::Cut )
			                         || ( rule.levelSet == c.label
			                              && rule.inside.size() + rule.outside.size() == c.points
			                              && own.labelCrossings( el, elfun, e ) == c.crossings ) );
		};

		/*
		 * THE INSTRUMENT: element e's residual rows, -w F phi_i/R on the
		 * inside rule and -w F_out phi_i/R on the outside one, and its
		 * delivered current, w F_scaled/R inside, at the state @a x and the
		 * source's present labels, wholly in double in either build: the cut
		 * rule built in double (SourceIntegrator::ruleInDouble()), the
		 * element's map and nodal basis in double (DoubleTriangle), the sums
		 * in double. The sums the residual and the current take, without the
		 * working precision's rounding, which a difference over the step
		 * returns amplified by the edge part's cancellation. Not valid where
		 * the element's rule does not hold its centre's (holds()) or the
		 * construction in double places other points.
		 */
		struct Exact
		{
			bool valid = false;
			std::vector< double > rows;
			double current = 0.0;
		};
		std::vector< std::unique_ptr< DoubleTriangle > > triangles( static_cast< std::size_t >( elements ) );
		auto triangleOf = [ & ]( int e ) -> DoubleTriangle const &
		{
			std::unique_ptr< DoubleTriangle > &t = triangles[ static_cast< std::size_t >( e ) ];
			if ( !t )
				t = std::make_unique< DoubleTriangle >( mesh, e, *potential.GetFE( e ) );
			return *t;
		};
		auto exactSum = [ & ]( int e, std::vector< double > const &x )
		{
			Exact out;
			mfem::FiniteElement const &el = *potential.GetFE( e );
			int const dof = el.GetDof();
			mfem::Vector elfun( dof );
			for ( int i = 0; i < dof; ++i )
				elfun( i ) = static_cast< mfem::real_t >( x[ static_cast< std::size_t >( i ) ] );
			if ( !holds( e, elfun ) )
				return out;
			meq::CutQuadrature< mfem::real_t > rule;
			own.cutElement( el, elfun, rule, e, true );
			meq::CutQuadrature< double > exact;
			if ( !own.ruleInDouble( el, x.data(), rule, exact ) )
				return out;
			DoubleTriangle const &triangle = triangleOf( e );
			std::vector< double > shape;
			double radius = 0.0, z = 0.0;
			out.rows.assign( static_cast< std::size_t >( dof ), 0.0 );
			auto addRows = [ & ]( double a )
			{
				for ( std::size_t i = 0; i < shape.size(); ++i )
					out.rows[ i ] += a*shape[ i ];
			};
			for ( auto const &p : exact.inside )
			{
				triangle.at( p.x, p.y, shape, radius, z );
				double const weight = p.weight*triangle.determinant;
				double psi = 0.0;
				for ( std::size_t i = 0; i < shape.size(); ++i )
					psi += shape[ i ]*x[ i ];
				addRows( -weight*source.fInsidePlasma( radius, z, psi )/radius );
				out.current += weight*source.scaledFInsidePlasma( radius, z, psi )/radius;
			}
			for ( auto const &p : exact.outside )
			{
				triangle.at( p.x, p.y, shape, radius, z );
				addRows( -p.weight*triangle.determinant*source.fOutsidePlasma( radius, z )/radius );
			}
			out.valid = true;
			return out;
		};

		// The instrument against what the residual and the current sum, at the
		// centre, printed: the working precision's construction of the rule
		// is the difference.
		{
			double rowsMiss = 0.0, rowsScale = 0.0, currentMiss = 0.0, currentScale = 0.0;
			std::function< double( double, double, double ) > const plasma = [ &source ]( double r, double z, double psi )
			{
				return source.scaledFInsidePlasma( r, z, psi );
			};
			for ( int e = 0; e < elements; ++e )
			{
				if ( !isCut( e ) )
					continue;
				Exact const sum = exactSum( e, centreValues( e ) );
				if ( !sum.valid )
					continue;
				mfem::FiniteElement const &el = *potential.GetFE( e );
				mfem::IsoparametricTransformation tr;
				mesh.GetElementTransformation( e, &tr );
				tr.ElementNo = e;
				mfem::Vector const elfun = elementState( at, e );
				mfem::Vector vector;
				own.AssembleElementVector( el, tr, elfun, vector );
				for ( int i = 0; i < el.GetDof(); ++i )
				{
					double const miss = static_cast< double >( vector( i ) ) - sum.rows[ static_cast< std::size_t >( i ) ];
					rowsMiss += miss*miss;
					rowsScale += sum.rows[ static_cast< std::size_t >( i ) ]*sum.rows[ static_cast< std::size_t >( i ) ];
				}
				meq::CutQuadrature< mfem::real_t > rule;
				own.cutElement( el, elfun, rule, e );
				mfem::Vector local( el.GetDof() );
				local = 0.0;
				double total = 0.0;
				own.integrateCutBorder( el, tr, elfun, rule, plasma, nullptr, local, total );
				currentMiss += ( total - sum.current )*( total - sum.current );
				currentScale += sum.current*sum.current;
			}
			std::printf( "    the instrument against the residual's own sums on the cut elements: the rows %.3e, the "
			             "current %.3e\n", std::sqrt( rowsMiss/rowsScale ), std::sqrt( currentMiss/currentScale ) );
		}

		// The delivered current's integrand, for the corners' rule's own
		// derivative.
		meq::CutIntegrand plasmaIntegrand;
		plasmaIntegrand.inside = [ &source ]( double radius, double z, double psi, double *gradient )
		{
			source.scaledFInsidePlasmaSlopes( radius, z, psi, gradient[ 0 ], gradient[ 1 ] );
			gradient[ 2 ] = source.scaledDFdPsiInsidePlasma( radius, z, psi );
			return source.scaledFInsidePlasma( radius, z, psi );
		};

		// THE LABELS' COLUMNS AND THE CORNERS, on each cut element.
		for ( bool axisSlot : { true, false } )
		{
			mfem::Vector columnOwn, columnTransport;
			solver.setCutPlasmaEdge( on );
			BOOST_REQUIRE( solver.assembleNormalisationColumn( at, axisSlot, columnOwn ) );
			solver.setCutPlasmaEdge( transport );
			BOOST_REQUIRE( solver.assembleNormalisationColumn( at, axisSlot, columnTransport ) );
			solver.setCutPlasmaEdge( on );

			// The corner's analytic share on a cut element, as the solver
			// takes it: the normalisation derivatives inside, and the edge
			// part of the label the slot names.
			std::function< double( double, double ) > const jump = [ &source ]( double r, double z )
			{
				return -source.edgeJump( r, z );
			};
			std::function< double( double, double ) > const innerJump = [ &source ]( double r, double z )
			{
				return -source.innerEdgeJump( r, z );
			};
			std::function< double( double, double, double ) > const explicitPart
				= [ &source, axisSlot ]( double r, double z, double psi )
			{
				double dFdAxis = 0.0, dFdBoundary = 0.0;
				source.normalisationDerivativesInsidePlasma( r, z, psi, dFdAxis, dFdBoundary );
				return axisSlot ? dFdAxis : dFdBoundary;
			};
			auto cornerOf = [ & ]( meq::SourceIntegrator const &integrator, int e )
			{
				mfem::Vector const elfun = elementState( at, e );
				mfem::FiniteElement const &el = *potential.GetFE( e );
				mfem::IsoparametricTransformation tr;
				mesh.GetElementTransformation( e, &tr );
				meq::CutQuadrature< mfem::real_t > rule;
				integrator.cutElement( el, elfun, rule, e, true );
				mfem::Vector local( el.GetDof() );
				local = 0.0;
				double total = 0.0;
				integrator.integrateCutBorder( el, tr, elfun, rule, explicitPart, axisSlot ? nullptr : &jump, local,
				                               total, nullptr, axisSlot ? &innerJump : nullptr, &plasmaIntegrand );
				return total;
			};

			Sum column, corners;
			for ( int e = 0; e < elements; ++e )
			{
				if ( !isCut( e ) )
					continue;
				++column.total;
				++corners.total;
				std::vector< double > const x = centreValues( e );
				std::array< std::vector< double >, 3 > d;
				std::array< double, 3 > corner{};
				bool isHeld = true;
				for ( std::size_t s = 0; s < steps.size() && isHeld; ++s )
				{
					std::array< Exact, 2 > ends;
					for ( std::size_t end = 0; end < 2; ++end )
					{
						double const step = end == 0 ? steps[ s ] : -steps[ s ];
						labels( axis + ( axisSlot ? step : 0.0 ), boundary + ( axisSlot ? 0.0 : step ) );
						ends[ end ] = exactSum( e, x );
					}
					labels( axis, boundary );
					isHeld = ends[ 0 ].valid && ends[ 1 ].valid;
					if ( !isHeld )
						break;
					d[ s ].resize( x.size() );
					for ( std::size_t i = 0; i < x.size(); ++i )
						d[ s ][ i ] = ( ends[ 0 ].rows[ i ] - ends[ 1 ].rows[ i ] )/( 2.0*steps[ s ] );
					corner[ s ] = ( ends[ 0 ].current - ends[ 1 ].current )/( 2.0*steps[ s ] );
				}
				if ( !isHeld )
					continue;
				++column.held;
				++corners.held;
				potential.GetElementVDofs( e, dofs );
				double block = 0.0;
				for ( int i = 0; i < dofs.Size(); ++i )
				{
					std::size_t const at_ = static_cast< std::size_t >( i );
					int const row = potentialOffset + dofs[ i ];
					column.add( columnOwn( row ) - d[ 1 ][ at_ ], columnTransport( row ) - d[ 1 ][ at_ ], columnOwn( row ),
					            d[ 1 ][ at_ ] - d[ 0 ][ at_ ], d[ 1 ][ at_ ] - d[ 2 ][ at_ ] );
					block += columnOwn( row )*columnOwn( row );
				}
				column.addFloor( workingPrecisionTerm( e, std::sqrt( block ) ) );
				double const ownValue = cornerOf( own, e );
				double const transportValue = cornerOf( plain, e );
				corners.add( ownValue - corner[ 1 ], transportValue - corner[ 1 ], ownValue, corner[ 1 ] - corner[ 0 ],
				             corner[ 1 ] - corner[ 2 ] );
				corners.addFloor( workingPrecisionTerm( e, std::abs( ownValue ) ) );
			}
			record( std::string( axisSlot ? "psi_inner" : "psi_bnd" ) + "'s column on the cut elements", column );
			record( std::string( "the " ) + ( axisSlot ? "psi_inner" : "psi_bnd" ) + " corner", corners );
		}

		// THE CURRENT ROW along each cut element's own dofs, per label.
		mfem::Vector rowOwn, rowTransport;
		solver.setCutPlasmaEdge( on );
		solver.assembleCurrentRow( at, rowOwn );
		solver.setCutPlasmaEdge( transport );
		solver.assembleCurrentRow( at, rowTransport );
		solver.setCutPlasmaEdge( on );
		std::array< Sum, 2 > rows;
		for ( int e = 0; e < elements; ++e )
		{
			if ( !isCut( e ) )
				continue;
			Sum &sum = rows[ static_cast< std::size_t >( centre[ static_cast< std::size_t >( e ) ].label ) ];
			++sum.total;
			std::vector< double > const x = centreValues( e );
			int const dof = static_cast< int >( x.size() );
			mfem::Vector along( dof );
			along = 1.0/std::sqrt( static_cast< double >( dof ) );
			bool isHeld = true;
			std::array< double, 3 > diff{};
			for ( std::size_t s = 0; s < steps.size() && isHeld; ++s )
			{
				Exact const plus = exactSum( e, moved( x, steps[ s ], along ) );
				Exact const minus = exactSum( e, moved( x, -steps[ s ], along ) );
				isHeld = plus.valid && minus.valid;
				if ( isHeld )
					diff[ s ] = ( plus.current - minus.current )/( 2.0*steps[ s ] );
			}
			if ( !isHeld )
				continue;
			++sum.held;
			potential.GetElementVDofs( e, dofs );
			double ownValue = 0.0, transportValue = 0.0, block = 0.0;
			for ( int i = 0; i < dofs.Size(); ++i )
			{
				ownValue += rowOwn( potentialOffset + dofs[ i ] )*along( i );
				transportValue += rowTransport( potentialOffset + dofs[ i ] )*along( i );
				block += rowOwn( potentialOffset + dofs[ i ] )*rowOwn( potentialOffset + dofs[ i ] );
			}
			sum.add( ownValue - diff[ 1 ], transportValue - diff[ 1 ], ownValue, diff[ 1 ] - diff[ 0 ],
			         diff[ 1 ] - diff[ 2 ] );
			sum.addFloor( workingPrecisionTerm( e, std::sqrt( block ) ) );
		}
		for ( int label : { 0, 1 } )
			record( std::string( "the current row on " ) + labelName( label ) + "'s cut elements",
			        rows[ static_cast< std::size_t >( label ) ] );

		// J^Gamma ON EACH LABEL'S CUT ELEMENTS, one element at a time, and
		// the Jacobian-vector product's edge term on the Jacobian without its
		// own.
		std::array< Sum, 2 > jacobians, products;
		for ( int e = 0; e < elements; ++e )
		{
			if ( !isCut( e ) )
				continue;
			Certificate const &c = centre[ static_cast< std::size_t >( e ) ];
			std::size_t const l = static_cast< std::size_t >( c.label );
			mfem::FiniteElement const &el = *potential.GetFE( e );
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			tr.ElementNo = e;
			mfem::Vector const elfun = elementState( at, e );
			std::vector< double > const x = centreValues( e );
			mfem::DenseMatrix jacOwn, jacTransport, jacNoEdge;
			own.AssembleElementGrad( el, tr, elfun, jacOwn );
			plain.AssembleElementGrad( el, tr, elfun, jacTransport );
			noEdge.AssembleElementGrad( el, tr, elfun, jacNoEdge );
			meq::CutQuadrature< mfem::real_t > rule;
			own.cutElement( el, elfun, rule, e, true );
			for ( int trial = 0; trial < 3; ++trial )
			{
				++jacobians[ l ].total;
				++products[ l ].total;
				mfem::Vector direction;
				directionOf( trial + e, el.GetDof(), 0, el.GetDof(), direction );
				std::array< std::vector< double >, 3 > d;
				bool isHeld = true;
				for ( std::size_t s = 0; s < steps.size() && isHeld; ++s )
				{
					Exact const forward = exactSum( e, moved( x, steps[ s ], direction ) );
					Exact const backward = exactSum( e, moved( x, -steps[ s ], direction ) );
					isHeld = forward.valid && backward.valid;
					if ( !isHeld )
						break;
					d[ s ].resize( x.size() );
					for ( std::size_t i = 0; i < x.size(); ++i )
						d[ s ][ i ] = ( forward.rows[ i ] - backward.rows[ i ] )/( 2.0*steps[ s ] );
				}
				if ( !isHeld )
					continue;
				++jacobians[ l ].held;
				++products[ l ].held;
				double const block = workingPrecisionTerm( e, jacOwn.FNorm()*direction.Norml2() );
				jacobians[ l ].addFloor( block );
				products[ l ].addFloor( block );
				mfem::Vector applied( el.GetDof() ), appliedTransport( el.GetDof() ), product( el.GetDof() );
				jacOwn.Mult( direction, applied );
				jacTransport.Mult( direction, appliedTransport );
				jacNoEdge.Mult( direction, product );
				own.addEdgeProduct( el, tr, elfun, rule, direction, 1.0, product );
				for ( int i = 0; i < el.GetDof(); ++i )
				{
					std::size_t const at_ = static_cast< std::size_t >( i );
					jacobians[ l ].add( applied( i ) - d[ 1 ][ at_ ], appliedTransport( i ) - d[ 1 ][ at_ ], applied( i ),
					                    d[ 1 ][ at_ ] - d[ 0 ][ at_ ], d[ 1 ][ at_ ] - d[ 2 ][ at_ ] );
					products[ l ].add( product( i ) - d[ 1 ][ at_ ], 0.0, applied( i ), d[ 1 ][ at_ ] - d[ 0 ][ at_ ],
					                   d[ 1 ][ at_ ] - d[ 2 ][ at_ ] );
				}
			}
		}

		/*
		 * THE COST PER CUT ELEMENT, host, printed and never asserted: the
		 * residual, the gradient on the rule's own derivative and on the
		 * transport form, each over every cut element, the best of three
		 * passes.
		 */
		{
			auto pass = [ & ]( auto const &work )
			{
				double best = std::numeric_limits< double >::infinity();
				for ( int repeat = 0; repeat < 3; ++repeat )
				{
					auto const start = std::chrono::steady_clock::now();
					int count = 0;
					for ( int e = 0; e < potential.GetNE(); ++e )
					{
						if ( centre[ static_cast< std::size_t >( e ) ].cls != static_cast< int >( meq::CutClass::Cut ) )
							continue;
						mfem::FiniteElement const &el = *potential.GetFE( e );
						mfem::IsoparametricTransformation tr;
						mesh.GetElementTransformation( e, &tr );
						potential.GetElementVDofs( e, dofs );
						mfem::Vector elfun( dofs.Size() );
						for ( int i = 0; i < dofs.Size(); ++i )
							elfun( i ) = at( potentialOffset + dofs[ i ] );
						work( el, tr, elfun );
						++count;
					}
					best = std::min( best, std::chrono::duration< double >( std::chrono::steady_clock::now()
					                                                         - start ).count()/count );
				}
				return best;
			};
			mfem::Vector vector;
			mfem::DenseMatrix matrix;
			double const residual = pass( [ & ]( auto const &el, auto &tr, auto const &elfun )
				{ own.AssembleElementVector( el, tr, elfun, vector ); } );
			double const gradientOwn = pass( [ & ]( auto const &el, auto &tr, auto const &elfun )
				{ own.AssembleElementGrad( el, tr, elfun, matrix ); } );
			double const gradientTransport = pass( [ & ]( auto const &el, auto &tr, auto const &elfun )
				{ plain.AssembleElementGrad( el, tr, elfun, matrix ); } );
			std::printf( "    per cut element, host: the residual %.3e s, the gradient on the rule's own derivative "
			             "%.3e s, on the transport form %.3e s\n", residual, gradientOwn, gradientTransport );
		}

		for ( int label : { 0, 1 } )
		{
			std::size_t const l = static_cast< std::size_t >( label );
			record( std::string( "J^Gamma on " ) + labelName( label ) + "'s cut elements", jacobians[ l ] );
			record( std::string( "the product's edge term on " ) + labelName( label ) + "'s", products[ l ], false );
		}
		return out;
	}
}

BOOST_AUTO_TEST_CASE( everyEdgePartIsTheCutRulesOwnDerivative )
{
	// What the claim needs: a Jacobian that keeps Newton converging to a
	// 5e-7 answer, in both builds (CLAUDE.md, single precision).
	double const claim = 5.0e-7;
	for ( int ruleOrder : { 0, 2 } )
		for ( double sigma : { 1.0, -1.0 } )
		{
			std::vector< LadderMiss > const pieces = ownDerivativeLadders( 2, 16, sigma, ruleOrder );
			std::printf( "  sigma %+.0f, k = 2, n = 16, j = 0, the rule's orders %s\n", sigma,
			             ruleOrder > 0 ? std::to_string( ruleOrder ).c_str() : "derived" );
			for ( LadderMiss const &p : pieces )
			{
				std::printf( "    %-50s own derivative %.3e, transport form %.3e, the ladder's spread %.3e, the "
				             "working precision's %.3e, on %d of %d\n", p.name.c_str(), p.own, p.transport, p.spread,
				             p.floor, p.held, p.total );
				// THE PRECONDITION: the rule holds through the ladder on the
				// elements read, and on most of them.
				BOOST_TEST( 2*p.held > p.total, "sigma " << sigma << ", orders " << ruleOrder << ": " << p.name
				            << " holds its rule through the ladder on only " << p.held << " of " << p.total );
				double const bound = p.spread + p.floor;
				BOOST_TEST( p.own <= bound, "sigma " << sigma << ", orders " << ruleOrder << ": " << p.name
				            << " misses the derivative of the cut rule's own sum by " << p.own << " of itself, "
				            "outside the ladder's spread " << p.spread << " and the working precision's "
				            << p.floor );
				// THE CLAIM, at the orders a run takes. ( 2, 2 ) is an order no
				// run takes, there so that the rule's own error moves enough for
				// the control to see; it is held to the bound above and not to
				// what a production Jacobian needs.
				if ( ruleOrder == 0 )
					BOOST_TEST( p.own <= claim, "sigma " << sigma << ": " << p.name << " misses by " << p.own
					            << " of itself, more than the " << claim << " a Newton converging to a "
					            << claim << " answer needs" );
				// THE CONTROL: at the low orders the rule's own quadrature error
				// moves, and the transport form, which misses its derivative,
				// must be seen to miss.
				if ( ruleOrder > 0 && !std::isnan( p.transport ) )
					BOOST_TEST( p.transport > 10.0*bound, "sigma " << sigma << ", orders " << ruleOrder << ": "
					            << p.name << " on the transport form misses by " << p.transport << ", within ten "
					            "times the bound " << bound << ": the check cannot see the rule's own "
					            "derivative" );
			}
			std::fflush( stdout );
		}
}

namespace
{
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
/// THE CUT RULE: theAssembledJacobianIsTheDerivativeAtBothLabels' check, its
/// step and bound, with setTauFollowsReaction() on, at j = 2
/// (followingOrder), and again beside the conductor split. J is the factorised Newton matrix, which carries
/// EvalGrad()'s dtau/dpsi through c on every face the following branch
/// holds; solveTangent() takes it with no refinement pass.
///
/// THE PRECONDITION, ASSERTED: no element changes its class, and no face
/// point its branch, within the step: the kink of max( tau_b, follow ), which
/// no derivative carries. A face point changing its admission changes tau
/// only if it follows on one side, and c is zero outside, so it changes its
/// branch too; one that stays on the floor does not move tau, and is printed
/// only. Relaxed by the perturbation's phase, the first of followingPhases
/// that meets it, never by the step or the bound.
/// WHAT IT DOES NOT COVER: it cannot isolate dtau/dpsi from the rest of J;
/// MEASUREMENTS.md M-563 records the mutation that does.
BOOST_AUTO_TEST_CASE( theFollowingTausAssembledJacobianIsTheDerivativeOnTheCutRule )
{
	double const step = 3.0e-2;
	double const bound = 1.0e-3;
	meq::ConductorField const conductors = splitField( 4.0 );
	for ( meq::ConductorField const *split : { static_cast< meq::ConductorField const * >( nullptr ), &conductors } )
		for ( double sigma : { 1.0, -1.0 } )
			for ( int k : { 1, 2, 3 } )
			{
				// The precondition relaxed by the perturbation's phase, the
				// first that meets it, never by the step or the bound.
				AssembledCheck check;
				double phase = 0.0;
				bool met = false;
				for ( double candidate : followingPhases )
				{
					check = checkAssembled( followingOrder, k, 16, sigma, step, candidate, followingTheta, split,
					                        followingAmplitude );
					phase = candidate;
					met = check.classChanges == 0 && check.readingChanges[ 1 ] == 0;
					if ( met )
						break;
				}
				std::string const where = "sigma " + std::to_string( static_cast< int >( sigma ) ) + ", k = "
				                          + std::to_string( k ) + ( split ? ", the conductor split" : "" ) + ": ";
				std::printf( "  %sphase %.1f: %d of %d face points following; miss %.3e against %.0e; %d elements "
				             "change their rule within the step, %d their class; %d face points their admission, %d "
				             "their branch\n", where.c_str(), phase, check.following, check.facePoints, check.worst,
				             bound, check.classificationChanges, check.classChanges, check.readingChanges[ 0 ],
				             check.readingChanges[ 1 ] );
				std::fflush( stdout );
				BOOST_TEST( met, where << "every phase moves an element's class or a face point's reading within "
				            "the step" );
				if ( !met )
					continue;
				BOOST_TEST( check.following > 0, where << "no face point is on the following branch" );
				BOOST_TEST( check.worst < bound, where << "the NPC Jacobian with the following tau misses a central "
				            "difference of the NPC residual by " << check.worst << " of the direction, against "
				            << bound );
			}
}

namespace
{
	struct ElementTauCheck
	{
		/// Over the directions: the worst miss at the step, the worst of the
		/// ladder's floor, and the worst of the miss less its own direction's
		/// floor and the format's -- at most zero where J is the derivative.
		double worst = 0.0, floor = 0.0, excess = -std::numeric_limits< double >::infinity();
		/// Elements on the following branch at some face point at the
		/// centre, and of the face points how many follow, of how many.
		int elementsFollowing = 0, following = 0, facePoints = 0;
		/// Elements crossing a kink of the per-element tau at any step of the
		/// ladder (markKinks()); on the cut rule, elements changing class.
		int kinkedElements = 0, classChanges = 0;
		/// THE CONTROL: the worst miss at the step with the per-element
		/// block dropped from J (setElementTauBlockWeight( 0 )).
		double worstWithoutBlock = 0.0;
	};

	/*
	 * THE PER-ELEMENT tau's ASSEMBLED JACOBIAN AGAINST A LADDER OF CENTRAL
	 * DIFFERENCES OF THE NPC RESIDUAL, at k, orientation @a sigma, on the
	 * fixed rule or the cut rule, j = followingOrder, theta followingTheta,
	 * the state perturbed by followingAmplitude at @a phase. Along each of
	 * four directions the tangent -J^{-1} of the difference at @a step of T,
	 * and at a quarter and a sixteenth of it, against the direction as each
	 * step stored it, e = t + d.
	 *
	 * THE BOUND IS THE INSTRUMENT'S OWN ERROR, MEASURED BY MOVING ITS STEP
	 * DOWN: |e( 1 ) - e( 1/4 )| + |e( 1 ) - e( 1/16 )|, relative to |d|,
	 * plus the format's roundOffFloor(). Below its step a difference's
	 * truncation falls and its rounding rises, so either way the moved steps
	 * read the step's own error, and J -- the same matrix at every step --
	 * cancels out of it: a J that is not the residual's derivative misses by
	 * its own error at every step and the floor does not see it.
	 */
	ElementTauCheck checkElementTau( int k, double sigma, double step, double phase, bool cutRule )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, 16 );
		TwoLabelEdge const eq = fixtureOf( followingOrder );
		BoxEdgeSource source( eq, sigma, throat );
		mfem::FunctionCoefficient state( [ &eq, sigma ]( mfem::Vector const &x )
		{
			return sigma*eq.psi( x( 0 ), x( 1 ) );
		} );
		meq::GradShafranovSolver solver( mesh, k );
		solver.setSource( source );
		solver.setBoundaryData( state );
		solver.setInitialGuess( state );
		solver.setCutPlasmaEdge( cutRule );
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
				at( i ) += followingAmplitude*eq.innerLabel()*std::sin( 1.7*i + phase );

		mfem::FiniteElementSpace &potential = solver.potentialSpace();
		int const potentialOffset = solver.fluxSpace().GetVSize();
		meq::CutPlasmaEdge classifier;
		classifier.enabled = true;
		meq::SourceIntegrator certificate( source );
		certificate.setCutPlasmaEdge( &classifier );
		certificate.buildCutTables( potential );
		auto const centreCertificates = certificatesOf( certificate, potential, at, potentialOffset );

		ElementTauCheck check;
		auto const centreFaces = solver.followingTauReading( at );
		auto const centreElements = solver.followingTauElements( at );
		check.facePoints = static_cast< int >( centreFaces.size() );
		std::vector< bool > follows( centreElements.size(), false ), kinked, classMoved( centreElements.size(), false );
		for ( auto const &point : centreFaces )
			if ( point.following )
			{
				++check.following;
				follows[ static_cast< std::size_t >( point.element ) ] = true;
			}
		check.elementsFollowing = countKinked( follows );

		std::array< double, 3 > const ladder{ 1.0, 0.25, 0.0625 };
		for ( int trial = 0; trial < 4; ++trial )
		{
			mfem::Vector unit;
			directionOf( trial, size, 0, size, unit, &isEssential );
			std::array< mfem::Vector, 3 > errors;
			double norm = 0.0;
			for ( std::size_t s = 0; s < ladder.size(); ++s )
			{
				double const h = ladder[ s ]*step*eq.innerLabel();
				mfem::Vector plusState( at ), minusState( at ), forward, backward;
				plusState.Add( h, unit );
				minusState.Add( -h, unit );
				for ( mfem::Vector const *x : { &plusState, &minusState } )
				{
					markKinks( centreFaces, solver.followingTauReading( *x ), centreElements,
					           solver.followingTauElements( *x ), kinked );
					auto const moved = certificatesOf( certificate, potential, *x, potentialOffset );
					for ( std::size_t e = 0; e < moved.size(); ++e )
						if ( moved[ e ].cls != centreCertificates[ e ].cls )
							classMoved[ e ] = true;
				}
				solver.evaluateResidual( plusState, forward );
				solver.evaluateResidual( minusState, backward );
				mfem::Vector difference( forward );
				difference -= backward;
				difference /= 2.0*h;
				mfem::Vector direction( plusState );
				direction -= minusState;
				direction /= 2.0*h;
				solver.solveTangent( at, difference, nullptr, errors[ s ], 0 );
				errors[ s ] += direction;
				if ( s == 0 )
					norm = direction.Norml2();
			}
			mfem::Vector quarter( errors[ 0 ] ), sixteenth( errors[ 0 ] );
			quarter -= errors[ 1 ];
			sixteenth -= errors[ 2 ];
			double const miss = errors[ 0 ].Norml2()/norm;
			double const floor = ( quarter.Norml2() + sixteenth.Norml2() )/norm;
			check.worst = std::max( check.worst, miss );
			check.floor = std::max( check.floor, floor );
			check.excess = std::max( check.excess, miss - floor - meq::tests::roundOffFloor( 1.0 ) );

			// The control: the same difference through J without the block.
			{
				double const h = step*eq.innerLabel();
				mfem::Vector plusState( at ), minusState( at ), forward, backward;
				plusState.Add( h, unit );
				minusState.Add( -h, unit );
				solver.evaluateResidual( plusState, forward );
				solver.evaluateResidual( minusState, backward );
				mfem::Vector difference( forward );
				difference -= backward;
				difference /= 2.0*h;
				mfem::Vector direction( plusState );
				direction -= minusState;
				direction /= 2.0*h;
				mfem::Vector without;
				solver.setElementTauBlockWeight( 0.0 );
				solver.solveTangent( at, difference, nullptr, without, 0 );
				solver.setElementTauBlockWeight( 1.0 );
				without += direction;
				check.worstWithoutBlock = std::max( check.worstWithoutBlock,
				                                    static_cast< double >( without.Norml2()/direction.Norml2() ) );
			}
		}
		check.kinkedElements = countKinked( kinked );
		check.classChanges = cutRule ? countKinked( classMoved ) : 0;
		return check;
	}
}

/// THE PER-ELEMENT tau's ASSEMBLED JACOBIAN IS THE RESIDUAL'S DERIVATIVE, ON
/// THE FIXED RULE AND ON THE EXACT CUT RULE (TODO, TAU_K): tau =
/// max( tau_b, T_K ) at every face point of element K, T_K the element's
/// mean of c+ over its plasma part, and J the factorised Newton matrix,
/// which carries the rank-one block ( ds/dT_K )( u - uhat )[ phi ; mu ] (x)
/// g_K -- on a cut element g_K holds the cut rule's own motion along each
/// dof. checkElementTau()'s ladder at production's margin, theta 10, at
/// j = 2, k = 1, 2, 3, in both orientations; the bound is the ladder's own
/// error and the format's, so the same in both builds.
///
/// THE PRECONDITION, ASSERTED: no element crosses a kink of the per-element
/// tau at any step of the ladder (markKinks(): a branch of
/// max( tau_b, T_K ), a point of T_K's rule changing the sign of c+, a rule
/// rebuilt), and on the cut rule none changes class. Relaxed by the
/// perturbation's phase, the first of followingPhases that meets it, never
/// by the step or the bound. The count of elements on the following branch
/// is printed and required positive.
/// WHAT IT DOES NOT COVER: the cut rule's own motion along the dofs is in
/// g_K but c+ vanishes at both labels at j = 2, so it reads little of it;
/// nor the border columns' dT_K/dp, nor the batched and device routes.
BOOST_AUTO_TEST_CASE( thePerElementTausAssembledJacobianIsTheDerivative )
{
	// THE STEP IS THE FORMAT'S: the cube root of epsilon, which balances a
	// central difference's truncation against its rounding.
	double const step = std::cbrt( static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() ) );
	for ( bool cutRule : { false, true } )
		for ( double sigma : { 1.0, -1.0 } )
			for ( int k : { 1, 2, 3 } )
			{
				ElementTauCheck check;
				double phase = 0.0;
				bool met = false;
				for ( double candidate : followingPhases )
				{
					check = checkElementTau( k, sigma, step, candidate, cutRule );
					phase = candidate;
					met = check.kinkedElements == 0 && check.classChanges == 0;
					if ( met )
						break;
				}
				std::string const where = std::string( cutRule ? "the cut rule" : "the fixed rule" ) + ", sigma "
				                          + std::to_string( static_cast< int >( sigma ) ) + ", k = "
				                          + std::to_string( k ) + ": ";
				std::printf( "  %sphase %.1f: %d elements following (%d of %d face points); miss %.3e, the ladder's "
				             "floor %.3e, excess %.3e; without the block %.3e (%.3g floors); %d elements cross a "
				             "kink, %d change class\n", where.c_str(), phase, check.elementsFollowing, check.following,
				             check.facePoints, check.worst, check.floor, check.excess, check.worstWithoutBlock,
				             check.worstWithoutBlock/check.floor, check.kinkedElements, check.classChanges );
				std::fflush( stdout );
				BOOST_TEST( met, where << "every phase puts a kink of the per-element tau or a class change within "
				            "the ladder's steps" );
				if ( !met )
					continue;
				BOOST_TEST( check.elementsFollowing > 0, where << "no element is on the following branch" );
				BOOST_TEST( check.excess <= 0.0, where << "the NPC Jacobian with the per-element tau misses a central "
				            "difference of the NPC residual by " << check.worst << " of the direction, beyond the "
				            "ladder's own error " << check.floor << " and the format's" );
				BOOST_TEST( check.worstWithoutBlock > 10.0*check.floor, where << "without the per-element block J "
				            "misses by " << check.worstWithoutBlock << ", within ten times the ladder's own error "
				            << check.floor << ": the check cannot see the block" );
			}
}

/// THE FOLLOWING TAU'S BORDER COLUMNS ARE THE BORDERED RESIDUAL'S DERIVATIVES
/// ON THE CUT RULE: bothLabelsBorderColumnsAreTheBorderedResidualsDerivatives'
/// check and bound, with setTauFollowsReaction() on, at j = 2
/// (followingOrder), at the format's step: psi_inner's and psi_bnd's
/// columns, whose face term is ( ds/dT_K ) dT_K/d label -- the element
/// mean's interior part, and on a cut element the rule's own motion along
/// the label that cuts it -- the current column, the current row and both
/// corners. THE POWER: each column's face part -- the
/// column less a twin's with no following tau at the same state -- less the
/// column's miss is held above the bound, since a column without the part
/// would miss by at least that, so it would fail. THE PRECONDITION: no
/// element changes class within any step, relaxed by the phase, and every
/// case meets it. THE KINKS: an element crossing a kink of the per-element
/// tau (markKinks()) within the labels' steps, or within the scale's, has
/// no derivative there, so its rows are left out of the columns those steps
/// difference (BorderCheck::labelKinks); the labels' pieces and the current
/// column each take the first phase where none crosses, and where every
/// phase has one, the phase with the fewest, its count printed. The power
/// is read on the rows that are checked.
/// The conductor split's face reading is the assembled check's and the
/// reading check's, so it is not repeated here.
BOOST_AUTO_TEST_CASE( theFollowingTausBorderColumnsAreTheBorderedResidualsDerivatives )
{
	double const bound = 1.0e-3;
	/*
	 * THE LABELS' AND THE SCALE'S STEPS ARE THE FORMAT'S, THE CUBE ROOT OF
	 * EPSILON, which balances the difference's truncation and rounding for
	 * the build. A label moves the normalised flux at every point of the
	 * plasma, and at j = 2 c vanishes at both labels, so a cut element's
	 * inside rule, 1600 to 16000 points, has points reading c near zero:
	 * some change the sign of c within any step, a kink of T_K, and their
	 * elements' rows are left out (BorderCheck::labelKinks) -- in double 0
	 * to 2 elements at the format's step, 26 to 60 at the box's 6e-4. The
	 * box's steps, 6e-4 and 1e-2, are not taken: at 6e-4 psi_inner's corner
	 * at k = 1, whose interior part is 1e-4 to 1e-3 here against 3e-2 at
	 * k >= 2, misses by 1.1e-3 in double (sigma -1) where the format's step
	 * reads 2.5e-8.
	 */
	double const formatStep = std::cbrt( static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() ) );
	meq::ConductorField const *const split = nullptr;
	int cases = 0, met = 0;
	for ( double sigma : { 1.0, -1.0 } )
		for ( int k : { 1, 2, 3 } )
		{
			++cases;
			// The labels' pieces and the current column each take the first
			// phase where no element changes class and none crosses a kink
			// within their own steps; failing that, the class-free phase with
			// the fewest kinked elements, whose rows are left out.
			std::optional< BorderCheck > labelled, scaled;
			double labelPhase = 0.0, scalePhase = 0.0;
			for ( double candidate : followingPhases )
			{
				if ( labelled && scaled && labelled->labelKinks == 0 && scaled->scaleKinks == 0 )
					break;
				BorderCheck const c = checkBorders( k, 16, sigma, followingTheta, split, followingOrder,
				                                    followingAmplitude, candidate, formatStep, formatStep );
				if ( c.classChanges != 0 )
					continue;
				if ( !labelled || c.labelKinks < labelled->labelKinks )
				{
					labelled = c;
					labelPhase = candidate;
				}
				if ( !scaled || c.scaleKinks < scaled->scaleKinks )
				{
					scaled = c;
					scalePhase = candidate;
				}
			}
			std::string const where = "sigma " + std::to_string( static_cast< int >( sigma ) ) + ", k = "
			                          + std::to_string( k ) + ( split ? ", the conductor split" : "" ) + ": ";
			BOOST_TEST( labelled.has_value(), where << "an element changes class within the steps at every phase" );
			if ( !labelled )
				continue;
			++met;
			std::printf( "    %sthe labels' pieces at phase %.1f with %d kinked elements' rows left out, the current "
			             "column at phase %.1f with %d\n", where.c_str(), labelPhase, labelled->labelKinks,
			             scalePhase, scaled->scaleKinks );
			auto holds = [ & ]( char const *piece, double miss, double facePart )
			{
				std::printf( "    %s: miss %.3e against %.0e; its face part %.3e\n", piece, miss, bound,
				             facePart );
				BOOST_TEST( miss < bound, where << piece << " misses the bordered residual's derivative by "
				            << miss << ", against " << bound );
				// Without its face part the column would miss by at least
				// the part less this miss, which must fail the bound.
				if ( facePart >= 0.0 )
					BOOST_TEST( facePart - miss > bound, where << piece << "'s face part, " << facePart
					            << ", less its miss is within the bound: a column without it would pass" );
			};
			BOOST_TEST( scaled->following > 0, where << "no face point is on the following branch" );
			holds( "the current column", scaled->currentColumn, scaled->currentFacePart );
			BorderCheck const &c = *labelled;
			holds( "psi_inner's column", c.axisColumn, c.axisFacePart );
			holds( "psi_bnd's column", c.boundaryColumn, c.boundaryFacePart );
			holds( "the current row along every dof", c.rows[ 0 ], -1.0 );
			holds( "the current row on psi_bnd's cut elements", c.rows[ 1 ], -1.0 );
			holds( "the current row on psi_inner's cut elements", c.rows[ 2 ], -1.0 );
			holds( "the psi_inner corner", c.axisCorner, -1.0 );
			holds( "the psi_bnd corner", c.boundaryCorner, -1.0 );
		}
	std::printf( "  the border columns checked on %d of %d cases\n", met, cases );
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

	/// The share of the perturbation the elements at the edges take:
	/// @a edgeWeight on the potential dofs of every element whose exact field
	/// comes within 5e-2 T of either exact label, 1 on the rest; a
	/// state-sized vector from @a from.
	mfem::Vector perturbationWeight( mfem::FiniteElementSpace &potential, int from, int size, TwoLabelEdge const &eq,
	                                 double sigma, double edgeWeight )
	{
		mfem::Vector weight( size );
		weight = 1.0;
		mfem::FunctionCoefficient exact( [ &eq, sigma ]( mfem::Vector const &x )
		{
			return sigma*eq.psi( x( 0 ), x( 1 ) );
		} );
		double const margin = 5.0e-2*eq.innerLabel();
		mfem::Array< int > dofs;
		for ( int e = 0; e < potential.GetNE(); ++e )
		{
			mfem::FiniteElement const &el = *potential.GetFE( e );
			mfem::IsoparametricTransformation tr;
			potential.GetMesh()->GetElementTransformation( e, &tr );
			mfem::Vector values( el.GetDof() );
			el.Project( exact, tr, values );
			double const low = values.Min() - margin, high = values.Max() + margin;
			bool const near = ( low <= 0.0 && 0.0 <= high )
			                  || ( low <= sigma*eq.innerLabel() && sigma*eq.innerLabel() <= high );
			if ( !near )
				continue;
			potential.GetElementVDofs( e, dofs );
			for ( int i = 0; i < dofs.Size(); ++i )
				weight( from + dofs[ i ] ) = edgeWeight;
		}
		return weight;
	}

	/// The bordered box solve: psi_inner at the electrode, psi_bnd at the
	/// limiter, each started at @a guess's flux at its point, as the driver
	/// starts them; the guess either the exact solution or, cold, phi alone.
	BorderedRun solveBox( mfem::Mesh &mesh, int k, int j, double sigma, bool cold, meq::CutPlasmaEdge settings,
	                      mfem::Vector const *start = nullptr, int steps = 60, double epsilon = 0.0,
	                      double startAxis = std::numeric_limits< double >::quiet_NaN(),
	                      double startBoundary = std::numeric_limits< double >::quiet_NaN(),
	                      double edgeWeight = 1.0 )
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
			mfem::Vector const weight = perturbationWeight( solver.potentialSpace(), from, moved.Size(), eq, sigma,
			                                                edgeWeight );
			for ( int i = from; i < to; ++i )
				moved( i ) += epsilon*eq.innerLabel()*std::cos( 0.37*i + 0.2 )*weight( i );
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
///
/// ONE SWEEP IN BOTH BUILDS, EVERY PAIR READ, NO FLOOR (M-548). Single's
/// field residual has a floor of 1.2e-7, its evaluation round-off, so a pair
/// is read only where e_1 is well above it, from about 6e-3 of T up. There
/// the field moved at full weight changes elements' class within the step
/// (1 to 3 at k = 2, 3 from 3e-3 up, in both builds) and the order wanders,
/// 1.16 to 2.30 at sigma = -1, k = 2, the same to two figures in both
/// builds, as it does in double's own window above 3e-4 (M-473). So the
/// field is moved at a tenth of the weight on the elements whose exact field
/// comes within 5e-2 T of either label (perturbationWeight()): the edges move
/// a tenth as far, no element changes class within 1e-2 (up to three do at
/// 3e-2, without moving the order), and e_1 at 6e-3 is still 5.9e-7, five
/// times single's floor. At 3e-2, 1e-2, 6e-3 the orders read 1.93 to 2.04 in
/// single. The edge parts' control still sees them: with psi_bnd's off
/// e_1/e_0 is 0.012 to 0.019 and linear throughout; with psi_inner's off the
/// linear term, 0.0028 to 0.0050, overtakes the quadratic one only within
/// the window (orders 1.20 to 1.34, then 1.04 to 1.09). So the control is
/// held to stray from 2 by more than twice the bound, and its last pair to
/// lie within the bound of 1.
BOOST_AUTO_TEST_CASE( newtonIsQuadraticPerComponentWithBothLabelsEdges )
{
	std::vector< double > const sizes = { 3e-2, 1e-2, 6e-3 };
	double const edgeWeight = 0.1;
	double const bound = 0.2;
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
				for ( double epsilon : sizes )
				{
					BorderedRun const run = solveBox( mesh, k, 0, sigma, false, settings, &root.state, 1, epsilon,
					                                  root.axis, root.boundary, edgeWeight );
					if ( run.steps.size() < 2 )
						continue;
					pairs.emplace_back( std::abs( run.steps[ 0 ].fieldNorm ), std::abs( run.steps[ 1 ].fieldNorm ) );
					rows = std::max( { rows, std::abs( run.steps[ 1 ].axis ), std::abs( run.steps[ 1 ].boundary ) } );
				}
				char const *name = control < 0 ? "both edges" : control == 0 ? "outer off " : "inner off ";
				std::printf( "    sigma %+.0f, k = %d, %s: e_1", sigma, k, name );
				for ( auto const &p : pairs )
					std::printf( " %.3e", p.second );
				std::printf( "; e_1/e_0" );
				for ( auto const &p : pairs )
					std::printf( " %.3e", p.second/p.first );
				std::printf( "; e_1/e_0^2" );
				for ( auto const &p : pairs )
					std::printf( " %.3e", p.second/( p.first*p.first ) );
				double fromQuadratic = 0.0, lastFromLinear = 0.0;
				std::printf( "; orders" );
				for ( std::size_t i = 1; i < pairs.size(); ++i )
				{
					double const order = std::log( pairs[ i - 1 ].second/pairs[ i ].second )
					                     /std::log( pairs[ i - 1 ].first/pairs[ i ].first );
					std::printf( " %.2f", order );
					fromQuadratic = std::max( fromQuadratic, std::abs( order - 2.0 ) );
					lastFromLinear = std::abs( order - 1.0 );
				}
				std::printf( "; label rows after the step <= %.2e\n", rows );
				std::fflush( stdout );
				BOOST_TEST( pairs.size() == sizes.size(), "sigma " << sigma << ", k = " << k << ", " << name
				            << ": a perturbation's step did not run" );
				if ( control < 0 )
					BOOST_TEST( fromQuadratic < bound, "sigma " << sigma << ", k = " << k << ": with both labels' "
					            "edge parts Newton's order in the field block strays " << fromQuadratic << " from 2. "
					            "The edge parts are the bordered residual's derivative (the case above), so the step "
					            "is Newton's" );
				else
				{
					BOOST_TEST( fromQuadratic > 2.0*bound, "sigma " << sigma << ", k = " << k << ", " << name
					            << ": the order strays only " << fromQuadratic << " from 2, so the sweep cannot see "
					            "the edge parts" );
					BOOST_TEST( lastFromLinear < bound, "sigma " << sigma << ", k = " << k << ", " << name
					            << ": the last pair's order strays " << lastFromLinear << " from 1. Without a label's "
					            "edge parts the bordered Jacobian is not the residual's derivative, and Newton is "
					            "linear" );
				}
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



