#ifndef MEQ_CUTROUTE_HPP
#define MEQ_CUTROUTE_HPP

#include "CutKernels.hpp"
#include "CutRule.hpp"
#include "DeviceBasis.hpp"
#include "DeviceConductors.hpp"
#include "SourceView.hpp"

#include "mfem.hpp"

#include <functional>
#include <memory>
#include <optional>
#include <vector>

/**
 * @file
 *
 * THE EXACT CUT RULE'S DEVICE ROUTE: EDGE-NEWTON-PLAN.md SECTION 5.3's K1 TO
 * K4 AND SECTION 5.2's SPLIT.
 *
 * The uniform batched route keeps every element the certificate calls uncut;
 * its integrand returns zero on the cut ones (cutFlags()). Those are
 * integrated here, on their own ragged rules, into one potential-row vector
 * and one potential block each, which upstream's additive element-local term
 * (MixedSystemHybridization::NPCResidual()/NPCGradient() with an element list) adds
 * before NonlinearResidualFinish() and before D is factored. A border's
 * column or row takes the same split: the plasma loops skip a cut element and
 * this adds its share.
 *
 *   * K1, THE CERTIFICATE, is a PLACEHOLDER with ONE label: every element's
 *     Bernstein form of s( psi_h - psi_b ) and CutRule::classify() on it, to
 *     the bit of the host's. EDGE-NEWTON-PLAN.md CE-8 makes the label per
 *     element (the mirror's box: psi_inner beside psi_bnd), so what K3 and K4
 *     read is already per element -- the Bernstein coefficients, the label
 *     and its sign -- and only locate()'s one-label fill is replaced then.
 *   * K2, THE LIST, is mfem::CopyFlagged: the elements K1 calls cut.
 *   * K3, THE RULE, is meq::cutRuleLeaves() (CutKernels.hpp), one thread per
 *     cut element, and the point expansion one thread per leaf. BOUNDED: an
 *     element past the stack, the leaf capacity or the point bound is
 *     flagged, built on the host by meq::CutRule, and counted
 *     (overflowCount()); its owner prints the count.
 *   * K4, THE SOURCE, is a coefficient per point (one thread per point,
 *     cutPointCoefficient()) and then, per cut element, one thread per output
 *     entry summing its element's points IN THE HOST'S ORDER, Neumaier-
 *     compensated as SourceIntegrator's CompensatedSum is: the ordered,
 *     single-thread sum meq::DeviceRows' contract asks of a border's sums,
 *     and no reassociating reduction anywhere.
 *   * THE RULE'S OWN DERIVATIVE (CutPlasmaEdge::ownDerivative, the host's
 *     SourceIntegrator::ruleMotion()): K3 builds each cut element's rule a
 *     second time, in double, with its points' motion against the level
 *     set's coefficients (cutRuleLeaves()'s, cutLeafPointMotion()), and K4
 *     sums the derivative of each row's sum through the moving points
 *     (cutMotionKernel()), chained to the dofs and the label as
 *     levelSetJacobian() chains it, in place of the surface rule's transport
 *     form. An element whose construction in double places other points
 *     than the working precision's is the host's, as the host takes its
 *     working-precision motion there.
 *
 * What is left on the host, counted: the elements K3 overflows, and every
 * element the caller marks host-classified -- the X-point's patch, whose
 * split and anchored rules (SourceIntegrator::certifySplit(),
 * certifyPolar()) are not ported. Their terms come from the caller's host
 * functions (HostTerm) and are added into their slots on the device.
 */

namespace meq
{
	/// Which term K4 integrates on the cut elements' rules.
	enum class CutQuantity : int
	{
		/// The residual's potential rows: -w ( F_in + coil )/R phi_i over the
		/// inside rule, -w coil/R phi_i over the outside rule.
		Residual = 0,
		/// The potential block: -theta w dF/dpsi_in/R phi_i phi_j inside, and
		/// J^Gamma, -s theta_Gamma [F] |det J| w/( R |grad psi_h| ) phi_i phi_j,
		/// on the surface rule.
		Jacobian = 1,
		/// psi_ax's column: -w dF/dpsi_ax/R phi_i inside; no edge.
		AxisColumn = 2,
		/// psi_bnd's column: -w dF/dpsi_bnd/R phi_i inside, and the edge's
		/// + s theta_Gamma beta [F] |det J| w/( R |grad psi_h| ) phi_i.
		BoundaryColumn = 3,
		/// The current scale's column: -w ( F_p/scale )/R phi_i; no edge.
		CurrentColumn = 4,
		/// The current's row: w dF_p/dpsi/R phi_i and the edge's [F] part.
		CurrentRow = 5,
		/// The corner's two totals: w dF/dpsi_ax/R, no edge ...
		CornerAxis = 6,
		/// ... and w dF/dpsi_bnd/R with the edge's -[F] part.
		CornerBoundary = 7,
		/// The delivered current: w F_p/R; no edge.
		Current = 8
	};

	/// Whether @a quantity is a block (nd x nd per element) rather than a
	/// row (nd per element, and a total).
	inline bool cutQuantityIsBlock( CutQuantity quantity )
	{
		return quantity == CutQuantity::Jacobian;
	}

	/**
	 * K4's PHYSICS AND WEIGHTS, as plain data a kernel captures: the POD
	 * source and its coils, the linearisation's theta, the edge's
	 * theta_Gamma (CutPlasmaEdge::edgeWeight times the step's
	 * LinearisationChoice::edge, times CutPlasmaEdge::borderEdgeWeight on a
	 * border), and the current scale a CurrentColumn divides by. Pointers
	 * are device pointers. No default member initialisers.
	 */
	struct CutSourcePhysics
	{
		SourceView source;
		KnotView const *knots;
		CoilView const *coils;
		int coilCount;
		SourceReal permeability;
		mfem::real_t reaction;
		mfem::real_t edge;
		mfem::real_t scale;
		/// CutPlasmaEdge::outerLabelEdgeWeight and innerLabelEdgeWeight: the
		/// per-label control on each label's edge part.
		mfem::real_t outerWeight;
		mfem::real_t innerWeight;
		/// CutPlasmaEdge::ownDerivative: non-zero takes each edge part as the
		/// rule's own derivative (cutMotionKernel()), zero as the transport
		/// form on the surface rule.
		int ownDerivative;
	};

	/**
	 * THE LABELS AN ELEMENT MAY BE CUT BY (EDGE-NEWTON-PLAN.md section 1.9):
	 * the outer label s( psi_h - psi_bnd ) always, and beside a box the inner
	 * s( psi_inner - psi_h ), s the span's sign. Plain data for K1.
	 */
	struct CutLabels
	{
		double outer;  ///< psi_bnd, NormalisedSource::boundaryNormalisation()
		double inner;  ///< psi_inner, NormalisedSource::normalisation()
		double sign;   ///< s
		int box;       ///< whether the inner label is an edge
	};

	/**
	 * Everything one point's coefficient needs: the physics, the element's
	 * map and level-set field, and the point. No default member initialisers.
	 */
	struct CutPointInputs
	{
		CutSourcePhysics physics;
		int quantity;
		TriangleBasisView basis;
		AffineTriangle const *maps;
		int const *elementDofs;     ///< e*nd + j
		mfem::real_t const *state;  ///< the potential, at potentialStart
		int potentialStart;
		mfem::real_t const *interpolant; ///< I_r psi_c's e*nd + j, or null
		SourceReal const *labels;        ///< per element: the cutting label's flux
		mfem::real_t const *signs;       ///< per element: s outer, -s inner
		int const *labelKinds;           ///< per element: 0 outer, 1 inner
		int dofs;
	};

	/// The element's level-set field's monomial coefficients: its potential
	/// dofs, plus I_r psi_c's under the conductor split (levelSetField()).
	MFEM_HOST_DEVICE inline void cutFieldCoefficients( CutPointInputs const &in, int element,
	                                                   mfem::real_t *coefficients )
	{
		mfem::real_t u[ triangleBasisMaxDofs ];
		for ( int j = 0; j < in.dofs; ++j )
		{
			u[ j ] = in.state[ in.potentialStart + in.elementDofs[ element*in.dofs + j ] ];
			if ( in.interpolant )
				u[ j ] = u[ j ] + in.interpolant[ element*in.dofs + j ];
		}
		triangleBasisCoefficients( in.basis, u, coefficients );
	}

	/**
	 * THE SHAPE FUNCTIONS AT ( xi, eta ): phi_i = sum_b change[ b ][ i ]
	 * m_b( xi, eta ), m_b the barycentric monomials in evaluateTriangleBasis()'s
	 * order, so that sum_i u_i phi_i is that function's value.
	 */
	MFEM_HOST_DEVICE inline void cutShapes( TriangleBasisView const &basis, mfem::real_t xi, mfem::real_t eta,
	                                        mfem::real_t *phi )
	{
		int const degree = basis.degree;
		mfem::real_t const lambda0 = mfem::real_t( 1 ) - xi - eta;
		mfem::real_t p0[ triangleBasisMaxDegree + 1 ];
		mfem::real_t p1[ triangleBasisMaxDegree + 1 ];
		mfem::real_t p2[ triangleBasisMaxDegree + 1 ];
		p0[ 0 ] = 1;
		p1[ 0 ] = 1;
		p2[ 0 ] = 1;
		for ( int e = 1; e <= degree; ++e )
		{
			p0[ e ] = p0[ e - 1 ]*lambda0;
			p1[ e ] = p1[ e - 1 ]*xi;
			p2[ e ] = p2[ e - 1 ]*eta;
		}
		for ( int i = 0; i < basis.dofs; ++i )
			phi[ i ] = 0;
		int at = 0;
		for ( int j = 0; j <= degree; ++j )
			for ( int k = 0; k <= degree - j; ++k, ++at )
			{
				mfem::real_t const monomial = p0[ degree - j - k ]*p1[ j ]*p2[ k ];
				for ( int i = 0; i < basis.dofs; ++i )
					phi[ i ] += basis.change[ at*basis.dofs + i ]*monomial;
			}
	}

	/**
	 * cutShapes() AND THEIR REFERENCE GRADIENTS at ( xi, eta ): the
	 * barycentric monomials differentiated through lambda0 = 1 - xi - eta.
	 */
	MFEM_HOST_DEVICE inline void cutShapeGradients( TriangleBasisView const &basis, mfem::real_t xi,
	                                                mfem::real_t eta, mfem::real_t *phi, mfem::real_t *dxi,
	                                                mfem::real_t *deta )
	{
		int const degree = basis.degree;
		mfem::real_t const lambda0 = mfem::real_t( 1 ) - xi - eta;
		mfem::real_t p0[ triangleBasisMaxDegree + 1 ];
		mfem::real_t p1[ triangleBasisMaxDegree + 1 ];
		mfem::real_t p2[ triangleBasisMaxDegree + 1 ];
		p0[ 0 ] = 1;
		p1[ 0 ] = 1;
		p2[ 0 ] = 1;
		for ( int e = 1; e <= degree; ++e )
		{
			p0[ e ] = p0[ e - 1 ]*lambda0;
			p1[ e ] = p1[ e - 1 ]*xi;
			p2[ e ] = p2[ e - 1 ]*eta;
		}
		for ( int i = 0; i < basis.dofs; ++i )
		{
			phi[ i ] = 0;
			dxi[ i ] = 0;
			deta[ i ] = 0;
		}
		int at = 0;
		for ( int j = 0; j <= degree; ++j )
			for ( int k = 0; k <= degree - j; ++k, ++at )
			{
				int const a = degree - j - k;
				mfem::real_t const monomial = p0[ a ]*p1[ j ]*p2[ k ];
				// d/dxi and d/deta of lambda0^a xi^j eta^k, lambda0 falling with each.
				mfem::real_t const along0 = a > 0 ? mfem::real_t( a )*p0[ a - 1 ] : mfem::real_t( 0 );
				mfem::real_t const along1 = j > 0 ? mfem::real_t( j )*p1[ j - 1 ] : mfem::real_t( 0 );
				mfem::real_t const along2 = k > 0 ? mfem::real_t( k )*p2[ k - 1 ] : mfem::real_t( 0 );
				mfem::real_t const dX = ( along1*p0[ a ] - p1[ j ]*along0 )*p2[ k ];
				mfem::real_t const dY = ( along2*p0[ a ] - p2[ k ]*along0 )*p1[ j ];
				for ( int i = 0; i < basis.dofs; ++i )
				{
					mfem::real_t const c = basis.change[ at*basis.dofs + i ];
					phi[ i ] += c*monomial;
					dxi[ i ] += c*dX;
					deta[ i ] += c*dY;
				}
			}
	}

	/**
	 * THE CONSTRUCTION IN DOUBLE FOR THE RULE'S OWN DERIVATIVE, K3's half:
	 * each listed element's level set from its dofs (the conductor
	 * interpolant added) at its cutting label, in double, as
	 * SourceIntegrator::ruleInDouble() forms it, and its rule built on the
	 * double tables with its curve motion. Pointers are device pointers;
	 * @a leaves, @a curve and @a records are written, built x capacity
	 * leaves, each leaf's curve motion cutLeafMotionStride() long, one
	 * record per listed element. No default member initialisers.
	 */
	struct CutMotionInputs
	{
		CutTables< double > tables;
		mfem::real_t const *latticeShape;  ///< count x dof
		int const *elementDofs;            ///< e*nd + j
		mfem::real_t const *state;
		int potentialStart;
		mfem::real_t const *interpolant;   ///< I_r psi_c's e*nd + j, or null
		SourceReal const *labels;          ///< per element: the cutting label's flux
		mfem::real_t const *signs;         ///< per element: s outer, -s inner
		int dofs;
		CutLeaf< double > *leaves;
		double *curve;
		CutElementRecord *records;
	};

	/// K3's expansion of the construction in double: each side's points and
	/// their motion (3 count per point: dx, dy, dw), at the working rule's
	/// offsets. Device pointers; [ 0 ] inside, [ 1 ] outside.
	struct CutMotionPoints
	{
		double *x[ 2 ];
		double *y[ 2 ];
		double *w[ 2 ];
		double *motion[ 2 ];
	};

	/// The same, read: what K4's cutMotionKernel() sums over.
	struct CutMotionView
	{
		double const *x[ 2 ];
		double const *y[ 2 ];
		double const *w[ 2 ];
		double const *motion[ 2 ];
		CutElementRecord const *records;   ///< the working construction's: overflow is the host's
		CutTables< mfem::real_t > tables;  ///< the working tables, for the lattice's Bernstein form
		mfem::real_t const *latticeShape;  ///< count x dof
		int count;
	};

	/**
	 * K4'S COEFFICIENT AT ONE POINT of a cut element's rule: what multiplies
	 * phi_i (or phi_i phi_j) there, in the host consumer's expression and
	 * order (SourceIntegrator::assembleCutElement() and integrateCutBorder()).
	 * @a side is a meq::CutRuleSide; ( xi, eta ) the point and @a weight its
	 * reference weight. Zero where the quantity has no term on that side.
	 */
	MFEM_HOST_DEVICE inline mfem::real_t cutPointCoefficient( CutPointInputs const &in, int element, int side,
	                                                          mfem::real_t xi, mfem::real_t eta,
	                                                          mfem::real_t weight )
	{
		/*
		 * THE SOURCE AND THE POINT'S COEFFICIENT IN DOUBLE, rounded to real_t
		 * once, as SourceIntegrator forms -w F/R and integrateCutBorder()
		 * forms w g/R (meq::SourceReal, M-514); the point, its potential and
		 * the gradient stay real_t, as the host's are.
		 */
		CutSourcePhysics const &f = in.physics;
		AffineTriangle const &map = in.maps[ element ];
		mfem::real_t radius = 0;
		mfem::real_t z = 0;
		affineTransform( map, xi, eta, radius, z );
		mfem::real_t coefficients[ triangleBasisMaxDofs ];
		cutFieldCoefficients( in, element, coefficients );
		int const quantity = in.quantity;
		SourceReal const r = radius;

		if ( side == static_cast< int >( CutRuleSide::Outside ) )
		{
			if ( quantity != static_cast< int >( CutQuantity::Residual ) )
				return 0;
			SourceReal const outside = coilF( f.coils, f.coilCount, f.permeability, radius, z );
			if ( outside == SourceReal( 0 ) )
				return 0;
			return static_cast< mfem::real_t >( -SourceReal( weight )*SourceReal( map.determinant )*outside/r );
		}

		if ( side == static_cast< int >( CutRuleSide::Inside ) )
		{
			mfem::real_t psiValue = 0;
			evaluateTriangleBasis( in.basis.degree, coefficients, xi, eta, psiValue, nullptr, nullptr );
			SourceReal const psi = psiValue;
			SourceReal const w = SourceReal( weight )*SourceReal( map.determinant );
			SourceReal value = 0;
			switch ( quantity )
			{
				case static_cast< int >( CutQuantity::Residual ):
				{
					SourceReal const inside = sourceFInside( f.source, f.knots, radius, z, psi )
					                          + coilF( f.coils, f.coilCount, f.permeability, radius, z );
					value = -w*inside/r;
					break;
				}
				case static_cast< int >( CutQuantity::Jacobian ):
					value = -SourceReal( f.reaction )*w*sourceDFdPsiInside( f.source, f.knots, radius, z, psi )/r;
					break;
				case static_cast< int >( CutQuantity::AxisColumn ):
				case static_cast< int >( CutQuantity::BoundaryColumn ):
				case static_cast< int >( CutQuantity::CornerAxis ):
				case static_cast< int >( CutQuantity::CornerBoundary ):
				{
					SourceReal dAxis = 0, dBoundary = 0;
					sourceNormalisationDerivativesInside( f.source, f.knots, radius, z, psi, dAxis, dBoundary );
					SourceReal g = 0;
					if ( quantity == static_cast< int >( CutQuantity::AxisColumn ) )
						g = -dAxis;
					else if ( quantity == static_cast< int >( CutQuantity::BoundaryColumn ) )
						g = -dBoundary;
					else if ( quantity == static_cast< int >( CutQuantity::CornerAxis ) )
						g = dAxis;
					else
						g = dBoundary;
					value = w*g/r;
					break;
				}
				case static_cast< int >( CutQuantity::CurrentColumn ):
					value = w*( -sourceFInside( f.source, f.knots, radius, z, psi )/SourceReal( f.scale ) )/r;
					break;
				case static_cast< int >( CutQuantity::CurrentRow ):
					value = w*sourceDFdPsiInside( f.source, f.knots, radius, z, psi )/r;
					break;
				case static_cast< int >( CutQuantity::Current ):
					value = w*sourceFInside( f.source, f.knots, radius, z, psi )/r;
					break;
				default:
					return 0;
			}
			return static_cast< mfem::real_t >( value );
		}

		/*
		 * The surface rule: the edge's part, on the quantities that carry one,
		 * at the label that cuts the element (EDGE-NEWTON-PLAN.md sections 1.5
		 * and 1.9): psi_bnd's column and corner take the outer edge, the
		 * psi_ax slot -- a box's psi_inner -- the inner one, the residual's
		 * Jacobian and the current's row both; each label's control weight.
		 */
		// On the rule's own derivative the edge parts are cutMotionKernel()'s.
		if ( f.ownDerivative != 0 )
			return 0;
		bool const inner = in.labelKinds[ element ] == 1;
		SourceReal direction = 0;
		switch ( quantity )
		{
			case static_cast< int >( CutQuantity::Jacobian ):
				direction = -1;
				break;
			case static_cast< int >( CutQuantity::BoundaryColumn ):
				direction = inner ? 0 : 1;
				break;
			case static_cast< int >( CutQuantity::AxisColumn ):
				direction = inner ? 1 : 0;
				break;
			case static_cast< int >( CutQuantity::CurrentRow ):
				direction = 1;
				break;
			case static_cast< int >( CutQuantity::CornerAxis ):
				direction = inner ? -1 : 0;
				break;
			case static_cast< int >( CutQuantity::CornerBoundary ):
				direction = inner ? 0 : -1;
				break;
			default:
				return 0;
		}
		if ( direction == SourceReal( 0 ) )
			return 0;
		direction *= SourceReal( inner ? f.innerWeight : f.outerWeight );
		if ( f.edge == mfem::real_t( 0 ) )
			return 0;
		SourceReal const jump = sourceEdgeJump( f.source, f.knots, radius, z, in.labels[ element ] );
		if ( jump == SourceReal( 0 ) )
			return 0;
		mfem::real_t value = 0, gx = 0, gy = 0;
		evaluateTriangleBasis( in.basis.degree, coefficients, xi, eta, value, &gx, &gy );
		SourceReal const gradient = std::sqrt( SourceReal( gx )*SourceReal( gx ) + SourceReal( gy )*SourceReal( gy ) );
		SourceReal const determinant = map.determinant < mfem::real_t( 0 ) ? -map.determinant : map.determinant;
		return static_cast< mfem::real_t >( direction*SourceReal( in.signs[ element ] )*SourceReal( f.edge )*jump
		                                    *determinant*SourceReal( weight )/( r*gradient ) );
	}

	/**
	 * A cut element's term, computed on the host: what the caller supplies
	 * for every element the route did not build -- K3's overflow and the
	 * host-classified ones. @a elfun is the element's potential dofs (the
	 * level-set field's own, I_r psi_c not added); @a out is sized nd + 1
	 * (the rows, then the total) for a row quantity and nd^2 (column-major)
	 * for the block.
	 */
	using CutHostTerm = std::function< void( int element, mfem::Vector const &elfun, mfem::Vector &out ) >;

	/**
	 * THE RESIDUAL ESTIMATOR'S CUT TERMS AT ONE ELEMENT'S RULE
	 * (ADAPTIVE-SESSION-PLAN.md AS-5): what meq::ResidualEstimator::compute()
	 * reads on a cut element, from the fields the estimate is of. Plain data;
	 * pointers are device pointers. No default member initialisers.
	 *
	 *   * L2's sum, `sum w |det J| ( F/R + div q_h )^2` over the inside rule
	 *     and then the outside rule, F read at the potential in use plus
	 *     I_r psi_c: inside sourceFInside() and the coils', outside the
	 *     coils' alone (fInsidePlasma(), fOutsidePlasma());
	 *   * L1's ratio, `max |[F]|/( R |B| )` over the surface rule, [F] at the
	 *     cutting label (sourceEdgeJump()), B from q_h plus the conductors'
	 *     field (deviceConductorPoloidalField()).
	 */
	struct CutEstimatorInputs
	{
		CutSourcePhysics physics;
		TriangleBasisView potentialBasis;  ///< psi_h's, which I_r psi_c is written in
		TriangleBasisView psiBasis;        ///< the potential in use's (psi* or psi_h)
		TriangleBasisView fluxBasis;       ///< q_h's scalar element
		AffineTriangle const *maps;
		int const *psiDofs;                ///< e*psiBasis.dofs + j
		mfem::real_t const *psi;
		int const *fluxDofs;               ///< e*2*fluxBasis.dofs + c*fluxBasis.dofs + j
		mfem::real_t const *flux;
		mfem::real_t const *interpolant;   ///< I_r psi_c's e*nd + j, or null
		SourceReal const *labels;          ///< per element: the cutting label's flux
		ConductorFieldView conductors;
		int hasConductors;
	};

	/**
	 * THE ESTIMATOR'S TERMS ON EVERY ELEMENT K3 BUILT, one thread per
	 * element summing its points in the host's order: @a divergence and
	 * @a worst per built element, @a served non-zero where the device's rule
	 * stands (not overflowed). False without device kernels.
	 */
	bool cutEstimatorKernel( CutEstimatorInputs const &inputs, mfem::Array< int > const &list,
	                         mfem::Array< CutElementRecord > const &records, mfem::Array< int > const &pointOffsets,
	                         int built, mfem::Vector const *x, mfem::Vector const *y, mfem::Vector const *w,
	                         mfem::Vector &divergence, mfem::Vector &worst, mfem::Array< int > &served );

	/**
	 * The route: phase B once per space and rule, locate() once per state,
	 * integrate() once per term. Every buffer it hands out is left
	 * DEVICE-VALID. A host build has no kernels, so prepare() refuses and the
	 * caller keeps the host loops.
	 */
	class DeviceCutRoute
	{
		public:
			/**
			 * Phase B: the rule's tables, the lattice shapes, the change of
			 * basis, the element maps and dofs, and I_r psi_c's coefficients
			 * (@a interpolant, element-contiguous, empty without the split).
			 * @a pointBound caps the volume points one element may carry on
			 * the device (cutDevicePointBound()).
			 * @return false, having kept nothing, without device kernels, on a
			 *         space that is not one scalar L2 triangle element of degree
			 *         1 to 4, or on a mesh with a curved or degenerate element.
			 */
			bool prepare( mfem::FiniteElementSpace &potential, CutRule< mfem::real_t > const &rule,
			              std::vector< double > const &interpolant, int pointBound,
			              CoordinateField *coordinates = nullptr, bool climb = false );

			bool prepared() const;

			/**
			 * K1, K2 AND K3 at the potential @a potential from @a potentialStart.
			 * An element is a candidate where @a component (device, per
			 * element: XP-1's fill) is non-zero and, beside a box whose ends
			 * are planes, @a membership (per element, the throat's: SourceIntegrator::
			 * throatMembership()) is not negative; one in @a hostClassified is
			 * certified on the host by @a isHostCut instead (the X-point's
			 * patch). K1 certifies each candidate against @a labels as
			 * SourceIntegrator::certify() and certifyBox() do: cut by one
			 * label, its rule built on that label; by both, doubly cut, Inside
			 * and not listed (doublyCut()). Overflow elements keep their slots
			 * in the device's list and take host terms; host-cut ones are
			 * listed after them.
			 */
			bool locate( mfem::Vector const &potential, int potentialStart, mfem::Array< int > const &component,
			             mfem::Array< int > const *membership, std::vector< int > const &hostClassified,
			             CutLabels const &labels,
			             std::function< bool( int element, mfem::Vector const &elfun ) > const &isHostCut );

			/**
			 * K1 ON EVERY CANDIDATE, as locate() takes them: the elements both
			 * of a box's labels cut, ascending, in @a out -- what
			 * SourceIntegrator::classifyElement() flags, to the element. Only
			 * the count crosses unless there are any. Touches nothing locate()
			 * built.
			 */
			bool doublyCut( mfem::Vector const &potential, int potentialStart, mfem::Array< int > const &component,
			                mfem::Array< int > const *membership, CutLabels const &labels, std::vector< int > &out );

			/**
			 * K1 ON EVERY CANDIDATE WITH THE CROSSINGS COUNTED: the elements
			 * whose cutting label crosses their boundary more than twice --
			 * SourceIntegrator::labelCrossings() above 2, element for element
			 * (cutBoundaryCrossings()) -- ascending, in @a out. @a component
			 * null reads every element, as labelCrossings() does beside a
			 * one-sided support; @a hostClassified's elements count none, as
			 * the X-point's patch does there. False, nothing listed, where an
			 * element's walk outgrows cutCrossingStack. Touches nothing
			 * locate() built.
			 */
			bool multiArc( mfem::Vector const &potential, int potentialStart, mfem::Array< int > const *component,
			               mfem::Array< int > const *membership, std::vector< int > const &hostClassified,
			               CutLabels const &labels, std::vector< int > &out );

			/**
			 * K1 ON EVERY ELEMENT, its certificate kept where it is computed:
			 * how many differ from the last call's (@a changed), unless
			 * @a fresh. @a hostClassified's elements are Cut, as the X-point's
			 * split always calls them. @a component null reads every element,
			 * as SourceIntegrator::certify() does; beside a box it is the
			 * fill's, which certifyBox() reads. Touches nothing locate() built.
			 */
			bool certificateChanges( mfem::Vector const &potential, int potentialStart,
			                         mfem::Array< int > const *component, mfem::Array< int > const *membership,
			                         std::vector< int > const &hostClassified, CutLabels const &labels, bool fresh,
			                         int &changed );

			/// Every listed element: device-built first, then host ones.
			mfem::Array< int > const &elements() const;
			/// Per element, non-zero on every listed one.
			mfem::Array< int > const &cutFlags() const;
			int deviceCount() const;
			std::vector< int > const &hostElements() const;
			/// K3's overflow at the last locate(), and over the route's life.
			/// The elements whose construction in double differs are the
			/// host's too, and counted apart (motionDifferCount()).
			int overflowCount() const;
			long overflowTotal() const;
			/// The elements the order ladder's first rung would refine, which
			/// the host builds and climbs (prepare()'s @a climb), at the last
			/// locate() and over the route's life. Not overflow: no bound was
			/// passed.
			int climbCount() const;
			long climbTotal() const;
			/// Host-classified elements found cut at the last locate(), and
			/// over the route's life.
			int hostClassifiedCount() const;
			long hostClassifiedTotal() const;
			/// The most volume points one element's rule carried, over the
			/// route's life, among the elements K3 built: what a point bound
			/// is measured against.
			int largestPoints() const;

			/**
			 * K4: @a quantity on every listed element, into @a out --
			 * `elements().Size() * nd` rows (and @a totals, one per element)
			 * for a row quantity, `elements().Size() * nd * nd` for the block,
			 * column-major per element. Host elements' terms from @a host.
			 */
			bool integrate( CutQuantity quantity, CutSourcePhysics const &physics, mfem::Vector const &potential,
			                int potentialStart, mfem::Vector &out, mfem::Vector *totals,
			                CutHostTerm const &host );

			/**
			 * THE RESIDUAL ESTIMATOR'S CUT TERMS at the state the route was
			 * last located at (ADAPTIVE-SESSION-PLAN.md AS-5): on every
			 * element whose rule K3 built, L2's sum and L1's ratio
			 * (CutEstimatorInputs) of the potential in use @a psi and the
			 * flux @a flux, with @a conductors' field where non-null. The
			 * served elements, ascending in the route's order, in
			 * @a elements, their terms beside them; an element K3
			 * overflowed, or the host classified, is not served and stays
			 * the caller's. False, nothing served, without device kernels or
			 * on a space the device basis does not take (a triangle degree
			 * above triangleBasisMaxDegree).
			 */
			bool estimate( CutSourcePhysics const &physics, mfem::GridFunction const &psi,
			               mfem::GridFunction const &flux, ConductorFieldView const *conductors,
			               std::vector< int > &elements, std::vector< double > &divergence,
			               std::vector< double > &worst );

			/**
			 * The rule K3 built for listed device element @a index, its points
			 * in build()'s order, brought to the host: CutRouteTests' parity
			 * instrument against meq::CutRule::build(). Not for production.
			 */
			void hostRule( int index, CutQuadrature< mfem::real_t > &rule, CutElementRecord &record ) const;

			/// `out[ start + dof_j( e ) ] += rows[ k*nd + j ]` over the list.
			bool scatterRows( mfem::Vector const &rows, int start, mfem::Vector &out ) const;
			/// `perElement[ elements[ k ] ] = totals[ k ]` over the list.
			bool scatterTotals( mfem::Vector const &totals, mfem::Vector &perElement ) const;

			/**
			 * EVERY CUT ELEMENT'S TERMS FROM THE HOST, K3 and K4 not run: the
			 * caller's HostTerm on each listed element, added through the same
			 * slots. Off by default; the parity instrument that separates the
			 * hook from the kernels (CutRouteTests).
			 */
			void setHostTerms( bool all );

			/**
			 * THE RULE'S OWN DERIVATIVE: whether locate() builds each cut
			 * element's construction in double with its motion, which
			 * integrate() reads where CutSourcePhysics::ownDerivative asks
			 * for it. On by default, as CutPlasmaEdge::ownDerivative is.
			 */
			void setMotion( bool on );
			/// Elements the last locate() left to the host because their
			/// construction in double placed other point counts.
			int motionDifferCount() const;

			int dofsPerElement() const;
			int pointBound() const;

		private:
			CutTables< mfem::real_t > deviceTables() const;
			CutTables< double > motionTables() const;
			CutPointInputs pointInputs( CutQuantity quantity, CutSourcePhysics const &physics,
			                            mfem::Vector const &potential, int potentialStart ) const;
			/// The listed host element @a k's potential dofs, brought down.
			void hostElementDofs( mfem::Vector const &potential, int potentialStart, std::vector< int > const &which,
			                      std::vector< mfem::Vector > &elfuns ) const;

			bool ready = false;
			bool hostTermsOnly = false;
			mfem::FiniteElementSpace const *space = nullptr;
			long sequence = -1;
			int elementCount = 0;
			int dofs = 0;
			int count = 0;
			int bound = 0;
			int capacity = 0;
			CutTables< mfem::real_t > hostTables{};
			mfem::Vector tableData;
			std::vector< int > tableOffsets;
			mfem::Vector latticeShape;
			mfem::Array< int > elementDofs;
			mfem::Array< AffineTriangle > maps;
			DeviceTriangleBasis basis;
			mfem::Vector interpolantData;
			bool hasInterpolant = false;
			mfem::Array< int > indices;

			/// K1 into the certificate buffers below, for certificateChanges()
			/// and doublyCut().
			bool classifyEvery( mfem::Vector const &potential, int potentialStart, mfem::Array< int > const &component,
			                    mfem::Array< int > const *membership, std::vector< int > const &hostClassified,
			                    CutLabels const &labels, bool crossings = false );

			// certificateChanges()'s and doublyCut()'s own.
			mfem::Array< int > everyElement;
			mfem::Array< int > certificateCandidates;
			mfem::Array< int > certificates;
			mfem::Array< int > previousCertificates;
			mfem::Array< int > certificateFlags;
			mfem::Vector certificateCoefficients;
			mfem::Array< SourceReal > certificateLabels;
			mfem::Vector certificateSigns;
			mfem::Array< int > certificateKinds;
			mfem::Array< int > certificateDoubly;
			mfem::Array< int > certificateMultiArc;
			mfem::Array< int > certificateCrossingOverflow;

			// estimate()'s own, per call.
			DeviceTriangleBasis estimatePsiBasis;
			DeviceTriangleBasis estimateFluxBasis;
			mfem::Array< int > estimatePsiDofs;
			mfem::Array< int > estimateFluxDofs;
			mfem::Vector estimateDivergence;
			mfem::Vector estimateWorst;
			mfem::Array< int > estimateServed;

			// Per locate().
			mfem::Array< int > candidates;
			mfem::Array< int > classes;
			mfem::Array< int > flags;
			mfem::Vector coefficients;
			mfem::Array< SourceReal > labels;
			mfem::Vector signs;
			mfem::Array< int > labelKinds;
			mfem::Array< int > doubly;
			mfem::Array< int > deviceList;
			mfem::Array< int > selected;
			mfem::Array< int > list;
			int built = 0;
			std::vector< int > hostList;
			int overflows = 0;
			long overflowSum = 0;
			int climbs = 0;
			long climbSum = 0;
			int largest = 0;
			int hostCut = 0;
			long hostCutSum = 0;
			mfem::Array< CutLeaf< mfem::real_t > > leaves;
			mfem::Array< CutElementRecord > records;
			mfem::Array< int > pointCounts;   // 3 x built: inside, outside, surface
			mfem::Array< int > pointOffsets;  // 3 x ( built + 1 )
			int totals[ 3 ] = { 0, 0, 0 };
			mfem::Vector pointX[ 3 ];
			mfem::Vector pointY[ 3 ];
			mfem::Vector pointW[ 3 ];
			mfem::Vector pointCoefficient[ 3 ];
			mfem::Vector hostTerms;
			mfem::Array< int > hostSlots;

			// The rule's own derivative: the construction in double, its
			// tables uploaded at prepare(), its rules and motion per locate().
			bool motionWanted = true;
			bool motionLocated = false;
			std::shared_ptr< CutRule< double > const > motionRule;
			CutTables< double > motionHostTables{};
			mfem::Array< double > motionTableData;
			mfem::Array< CutLeaf< double > > motionLeaves;
			mfem::Array< double > motionCurve;
			mfem::Array< CutElementRecord > motionRecords;
			mfem::Array< double > motionX[ 2 ];
			mfem::Array< double > motionY[ 2 ];
			mfem::Array< double > motionW[ 2 ];
			mfem::Array< double > motionData[ 2 ];
			int motionDiffers = 0;
	};

	/**
	 * THE DEVICE'S POINT BOUND PER CUT ELEMENT, derived where @a requested
	 * is unset: a tangency followed to the depth cap @a maximumDepth, about
	 * eighteen leaves a level of at most 2 p^2 points each, 36 d p^2 for
	 * @a gaussPoints p (CutPlasmaEdge::devicePointBound). K3's leaf capacity
	 * is the bound over p^2, every leaf carrying at least p^2.
	 */
	int cutDevicePointBound( std::optional< int > const &requested, int gaussPoints, int maximumDepth );

	/// The kernel halves, in CutRouteDevice.cpp; false without a device
	/// language. See AxisSearch.hpp for why the split.
	bool cutClassifyKernel( CutTables< mfem::real_t > const &tables, mfem::Vector const &latticeShape,
	                        mfem::Array< int > const &elementDofs, mfem::Vector const &potential, int potentialStart,
	                        mfem::Vector const *interpolant, mfem::Array< int > const &candidates, int elements,
	                        int dofs, CutLabels const &labelsIn, mfem::Vector &coefficients,
	                        mfem::Array< int > &classes, mfem::Array< int > &flags, mfem::Array< SourceReal > &labels,
	                        mfem::Vector &signs, mfem::Array< int > &labelKinds, mfem::Array< int > &doubly,
	                        mfem::Array< int > *multiArc = nullptr, mfem::Array< int > *crossingOverflow = nullptr );
	/// mfem::CopyFlagged of @a indices where @a flags: the cut list.
	bool cutSelectKernel( mfem::Array< int > const &indices, mfem::Array< int > const &flags,
	                      mfem::Array< int > &out, mfem::Array< int > &selectedCount, int &selected );
	/// K3. With @a motion, the construction in double as well; an element
	/// whose construction in double does not place the working precision's
	/// point counts is flagged as overflow, the host's, and counted into
	/// @a mismatches and not into @a overflows; an element the order ladder's
	/// first rung would refine (CutTables::stopAtRefinement) is the host's
	/// too, and counted into @a climbs.
	bool cutLeavesKernel( CutTables< mfem::real_t > const &tables, mfem::Vector const &coefficients,
	                      mfem::Array< int > const &list, int built, int capacity, int pointBound,
	                      mfem::Array< CutLeaf< mfem::real_t > > &leaves, mfem::Array< CutElementRecord > &records,
	                      mfem::Array< int > &pointCounts, int &overflows, int &largest,
	                      CutMotionInputs const *motion, int &mismatches, int &climbs );
	bool cutOffsetsKernel( mfem::Array< int > const &pointCounts, int built, mfem::Array< int > &pointOffsets,
	                       int totals[ 3 ] );
	/// K3's expansion; with @a motion, the construction in double's points
	/// and motion into @a motionPoints too.
	bool cutExpandKernel( CutTables< mfem::real_t > const &tables, mfem::Array< CutLeaf< mfem::real_t > > const &leaves,
	                      mfem::Array< CutElementRecord > const &records, mfem::Array< int > const &pointOffsets,
	                      int built, int capacity, mfem::Vector *x, mfem::Vector *y, mfem::Vector *w,
	                      CutMotionInputs const *motion, CutMotionPoints const *motionPoints );
	/**
	 * K4 ON THE RULE'S OWN DERIVATIVE: per device-built element and row r
	 * (r < nd the test function phi_r, r = nd none), the derivative of the
	 * row's sum through the moving points against each coefficient,
	 * SourceIntegrator::ruleMotion()'s, chained to the dofs and the label as
	 * levelSetJacobian() chains it and added into @a out and @a totals as
	 * assembleCutElement() and integrateCutBorder() add it: J^Gamma, a label
	 * column's or corner's edge part, the current row's. Nothing on a
	 * quantity with no edge part, or at a label whose edge it does not take.
	 */
	bool cutMotionKernel( CutPointInputs const &inputs, CutMotionView const &motion, mfem::Array< int > const &list,
	                      mfem::Array< int > const &pointOffsets, int built, mfem::Vector &out, mfem::Vector *totals );
	bool cutCoefficientKernel( CutPointInputs const &inputs, mfem::Array< int > const &list,
	                           mfem::Array< int > const &pointOffsets, int built, int side, int points,
	                           mfem::Vector const &x, mfem::Vector const &y, mfem::Vector const &w,
	                           mfem::Vector &coefficient );
	bool cutSumKernel( TriangleBasisView const &basis, mfem::Array< int > const &pointOffsets, int built,
	                   int listed, bool block, int quantity, mfem::Vector const *x, mfem::Vector const *y,
	                   mfem::Vector const *coefficient, mfem::Vector &out, mfem::Vector *totals );
	bool cutAddSlotsKernel( mfem::Vector const &terms, mfem::Array< int > const &slots, int width, int totalWidth,
	                        mfem::Vector &out, mfem::Vector *totals );
	bool cutScatterRowsKernel( mfem::Array< int > const &list, mfem::Array< int > const &elementDofs, int dofs,
	                           mfem::Vector const &rows, int start, mfem::Vector &out );
	bool cutScatterTotalsKernel( mfem::Array< int > const &list, mfem::Vector const &totals,
	                             mfem::Vector &perElement );
	/// candidates[ e ] = component[ e ] != 0 and membership[ e ] >= 0 (no
	/// membership: every element), and 2 at @a hostClassified's elements
	/// where that holds.
	bool cutCandidatesKernel( mfem::Array< int > const &component, mfem::Array< int > const *membership,
	                          mfem::Array< int > const &hostClassified, int elements, mfem::Array< int > &candidates );
	/// The number of @a certificates (host-classified read as Cut) that
	/// differ from @a previous, which takes them.
	bool cutCertificatesKernel( mfem::Array< int > const &certificates, mfem::Array< int > &previous, bool fresh,
	                            int &changed );
	bool cutSetFlagsKernel( mfem::Array< int > const &which, mfem::Array< int > &flags );
	bool cutGatherDofsKernel( mfem::Array< int > const &which, mfem::Array< int > const &elementDofs, int dofs,
	                          mfem::Vector const &potential, int potentialStart, mfem::Vector &out );
}

#endif
