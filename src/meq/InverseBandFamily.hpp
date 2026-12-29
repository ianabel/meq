#ifndef MEQ_INVERSEBANDFAMILY_HPP
#define MEQ_INVERSEBANDFAMILY_HPP

/*
 * A MIRROR'S FAMILY OF OPEN FIELD LINES FROM ITS INVERSE BAND.
 * INVERSE-EQUILIBRIUM-PLAN.md IE-2: every slot is algebraic in X( psi, sigma )
 * and its spectral derivatives, at lines of any label, so the family is the
 * band's own polynomial read off -- no trace and no interpolation across
 * lines -- and B along each a fit to a given field's. The definitions are MirrorGeometry.hpp's, column for column,
 * as meq::extractMirrorGeometry() fills them:
 *
 *   the midplane    sigma_0( psi ), where Z( psi, sigma_0 ) = 0, by Newton;
 *   s               each half's normalised arc length, linear in sigma on each
 *                   half since arc length is: sigma = sigma_0 + s ( 1 + sigma_0 )
 *                   for s <= 0, sigma_0 + s ( 1 - sigma_0 ) for s >= 0;
 *   B               a field's, given, fitted along the line
 *                   (BandFamilyOptions::field), so that it has the machine's
 *                   wells and none of the mesh's; | grad psi |/R = | X_sigma |/
 *                   ( R | D | ) otherwise;
 *   V'              sign( psi_bnd - psi_inner ) 2 pi int R | D | dsigma, the
 *                   2 pi int dl/B of the extraction;
 *   L_par, halves   int | X_sigma | dsigma, split at sigma_0;
 *   V               pi ( int R^2 Z_sigma dsigma + the ends' caps ) less the
 *                   inner label's line's, the caps int_0^R R^2 g'( R ) dR on a
 *                   polygon end z = g( R ), zero on a plane;
 *   dR/dV at s      ( R_psi + R_sigma dsigma/dpsi|_s )/V', sigma_0's motion
 *                   carried by dsigma/dpsi|_s; with a field given, q~'s
 *                   instead (fieldDRdV(), M-591);
 *   dX/dpsi at s    R_psi + R_sigma dsigma/dpsi|_s and its Z, the map's own,
 *                   always: the served nodes' x-derivatives (M-605);
 *   dV'/dpsi        2 pi int sgn( D ) ( R D )_psi dsigma, ( R D )_psi from the
 *                   band's equation in X's first psi-derivatives, on its own
 *                   psi lines and interpolated between them (M-826);
 *   dL/dpsi, halves int ( X_sigma . X_psi-sigma )/| X_sigma | dsigma, and each
 *                   half's L ( 1 -+ sigma_0 )/2 differentiated with sigma_0;
 *   dB/dpsi at s    that fit's derivative, grad| B | . dX/dpsi at its samples
 *                   (BandFamilyOptions::gradient), off the map's d ln B/dpsi
 *                   at fixed s otherwise;
 *   R_max, R_min    along the line, by Newton on R_sigma = 0 from a sampling;
 *   the status      off B along the line, its floor the fit's worst residual,
 *                   or the B interpolant's tail off the map.
 *
 * MFEM-FREE, as MirrorGeometry.hpp is.
 */

#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <vector>

#include "InverseBand.hpp"
#include "MirrorGeometry.hpp"

namespace meq
{
	/// The box's ends as their polygons' vertices (one vertex: a plane),
	/// for V's caps: meq::MirrorEnd's convention.
	struct BandEnds
	{
		std::vector<double> lowerRadius, lowerZ;
		std::vector<double> upperRadius, upperZ;
		/// The ends are the natural cubic splines through these vertices
		/// (meq::splineEnd()), not the polygons: V's caps follow them.
		bool smooth = false;
	};

	/// int_0^radius R^2 g'( R ) dR on the polygon z = g( R ): the end's cap.
	double polygonCap( std::vector<double> const &vertexRadius, std::vector<double> const &vertexZ,
	                   double radius );

	/// The same on the end as the band has it: the polygon's, or with
	/// @a smooth the natural cubic spline's through the same vertices, held
	/// level beyond them (meq::splineEnd()), by three-point Gauss on each
	/// interval -- exact, R^2 g' being quartic there.
	double endCap( std::vector<double> const &vertexRadius, std::vector<double> const &vertexZ, bool smooth,
	               double radius );

	/// B_R and B_Z at each ( R, Z ) of a batch.
	using BandFamilyField = std::function<void( std::vector<double> const &radius, std::vector<double> const &z,
	                                            std::vector<double> &bR, std::vector<double> &bZ )>;

	/// The field's gradient at each ( R, Z ) of a batch: d B_R/dR, d B_R/dZ,
	/// d B_Z/dR, d B_Z/dZ.
	using BandFamilyFieldGradient = std::function<void( std::vector<double> const &radius, std::vector<double> const &z,
	                                                    std::vector<double> &bRR, std::vector<double> &bRZ,
	                                                    std::vector<double> &bZR, std::vector<double> &bZZ )>;

	/// The field's second derivatives at each ( R, Z ) of a batch: B_R,RR,
	/// B_R,RZ, B_R,ZZ, then B_Z's, in that order.
	using BandFamilyFieldHessian = std::function<void( std::vector<double> const &radius,
	                                                   std::vector<double> const &z,
	                                                   std::array<std::vector<double>, 6> &out )>;

	/// A field's gradient at points: d B_R/dR, d B_R/dZ, d B_Z/dR, d B_Z/dZ.
	struct BandFieldGradient
	{
		std::vector<double> bRR, bRZ, bZR, bZZ;
	};

	/// The most B's fit along a line resolves: half its samples.
	inline std::size_t constexpr bandFieldDegreeCap = 64;

	/// What to read off. A zero is DERIVED, as each says.
	struct BandFamilyOptions
	{
		/// psi_N of each line, strictly ascending, in the band. Empty: `lines`
		/// evenly spaced over the band.
		std::vector<double> labels;
		/// Lines when no labels are given, at least 2. Derived: the band's
		/// psi nodes, as many as determine its polynomial in psi.
		std::size_t lines = 0;
		/// s nodes per line, odd and at least 3 (meq::mirrorNodes()). Derived:
		/// on two sigma domains of n nodes each, 2 n - 1 -- each half's own
		/// CGL nodes, the band's on an up-down symmetric line; on one domain,
		/// its count, made odd.
		std::size_t nodes = 0;
		/// delta, MirrorGeometryOptions::statusTolerance's.
		double statusTolerance = mirrorStatusThresholdDefault;
		/// B_R and B_Z at points ( R, Z ), batched: the solved field's, from
		/// MEQ's continuous flux q~ (meq::Run; the user, 2026-11-26). Given,
		/// every B the family reads -- the nodes', at the midplane and the
		/// throats, the ratios, the status's along the line -- is one
		/// Chebyshev fit to its |B| along the line (the user, 2026-12-23;
		/// MEASUREMENTS.md M-787), and so is dR/dV's normal part,
		/// 1/| grad psi | (M-591); the geometry (R, Z, s, V, V', dR/dV's
		/// tangent and curvature) stays the band's.
		/// Empty: B = | X_sigma |/( R | D | ) and dR/dV off the band's map,
		/// whose psi-derivatives amplify the data's own round-off by about
		/// N^2 (MEASUREMENTS.md M-585, M-591).
		BandFamilyField field;
		/// The field's gradient at points, batched: with a field, what B_j's
		/// derivative across lines reads, the fit's to grad| B | . dX at its
		/// samples (MirrorFieldLine::fieldPrime). Without one beside a field,
		/// fieldPrime is left empty; without a field, B and its derivative are
		/// the map's.
		BandFamilyFieldGradient gradient;
		/// Its second derivatives at points, batched: what the family's
		/// tangent moves a sample's grad| B | by (E'' of dB_j/dpsi). Unused by
		/// the family itself.
		BandFamilyFieldHessian hessian;
		/// The degree of B's fit along a line, to bandFieldDegreeCap. Derived:
		/// one block of eight past the last whose coefficients stand twice
		/// above the field's noise, over all the lines
		/// (MirrorGeometry::fieldDegree).
		std::size_t fieldDegree = 0;
		/// Whether B along a line has a corner at the midplane, as under a
		/// closure's tables in | z |: B's fit is then a series on each half,
		/// the two meeting at the midplane. One series across a corner misses
		/// B beside it by the jump in slope over the degree, and rings along
		/// the line. The family's tangent refuses it.
		bool midplaneCorner = false;
	};

	/**
	 * THE FAMILY: @a band read off at the options' lines and nodes, the labels
	 * psi_N = 0 at @a psiInner and 1 at @a psiBoundary, V measured from
	 * @a innerVolumeOffset (bandLineVolume() of the inner label's own line).
	 * The band spans psi_N in [ @a bandEdge, 1 - @a bandEdge ], the values it
	 * was built from, which are the default first and last labels exactly.
	 * Off a band solved on its upper half (InverseBandSolution::
	 * upDownSymmetric) every line is its own image about z = 0 to the bit, B's
	 * fit being even: at -s, R, B and their derivatives are s's, and Z minus
	 * it.
	 * dV'/dpsi is @a problem's equation's, whose flux divergence has V''s
	 * psi-derivative in it: F, and 1 - Delta with its slopes, are asked for at the
	 * band's nodes, so @a problem is the one the band was solved for. The map's
	 * own second psi-derivative is not determined on the label lines, where no
	 * row holds the equation (MEASUREMENTS.md M-826).
	 * fitDistance and worstResidual are left zero, for a caller holding the
	 * boundary flux to fill; `modes` is the band's sigma nodes per domain.
	 * @throws std::invalid_argument for an option out of range, a label
	 *         outside the band, or a band whose edges are not @a bandEdge's.
	 * @throws std::runtime_error, naming the line, where it does not cross
	 *         z = 0.
	 */
	MirrorGeometry inverseBandFamily( InverseBandProblem const &problem, InverseBandSolution const &band,
	                                  double psiInner, double psiBoundary, double bandEdge, double axialEdge,
	                                  double innerVolumeOffset, BandEnds const &ends,
	                                  BandFamilyOptions const &options );

	/*
	 * THE FAMILY'S TANGENT (INVERSE-EQUILIBRIUM-PLAN.md tier 1; MANTA-EQUILIBRIUM-
	 * PLAN.md MC-6): how DM4's slots on each line move with the band's data and
	 * with the field, at frozen counts and labels. A line at fixed psi_N sits at a
	 * fixed place across the band, so it rides the edge levels as the band's
	 * own psi nodes do; the band's motion is inverseBandTangent()'s. The slots:
	 *
	 *   R_j, Z_j, B_j   at the s nodes, sigma_j moving with sigma_0, the
	 *                   throats the first and last; B_j the fit's, its samples
	 *                   moving with the line;
	 *   R_mid, B_mid    at sigma_0, d sigma_0 = -dZ( sigma_0 )/Z_sigma;
	 *   dR_mid/dpsi     R_psi + R_sigma sigma_0' at sigma_0, the map's, the
	 *                   midplane node's own dX/dpsi below;
	 *   V'              the band's, 2 pi int R | D | dsigma, so its tangent
	 *                   carries X_psi's, the psi scale 1/( psi_b - psi_a )
	 *                   included;
	 *   L per half      L ( 1 -+ sigma_0 )/2, sigma being arc length's;
	 *   dV'/dpsi        the equation's on the band's own psi lines, in X, X_psi
	 *                   and F there, F's direction at every node of the band
	 *                   (BandDataDirection::unsolvedSource beside source);
	 *   dL/dpsi, halves L' ( 1 -+ sigma_0 )/2 -+ L sigma_0'/2, sigma_0' = -Z_psi/Z_sigma
	 *                   at sigma_0, each factor moved;
	 *   dX_j/dpsi       X_psi + X_sigma s' sigma_0' at the node, s' each half's
	 *                   ( 1 -+ s ), every factor moved with the node's sigma;
	 *   dB_j/dpsi       the fit's to grad| B | . dX/dpsi at its samples, grad| B |
	 *                   moved by the field's direction's gradient and its own
	 *                   second derivatives times the sample's motion
	 *                   (options.hessian).
	 *
	 * B at a point P is | q |( P ), q the field given (q~ from meq::Run):
	 * d| B | = ( B . ( dq( P ) + grad q dP ) )/| B |,
	 * dq( P ) being the state's direction of q, given at readRadius(),
	 * readZ(). dR/dV, V, R_max, R_min and the status are not linearised.
	 * Built once per state (each line's map is a small dense matrix), applied
	 * to any number of directions; the transpose uses the same matrices, so
	 * the pair is exactly adjoint. The problem and band are held by
	 * reference and must outlive it.
	 */

	/// A direction, or a cotangent, of one line's slots.
	struct BandLineSlots
	{
		double rMidplane = 0.0;
		double rMidplanePrime = 0.0;   ///< dR_mid/dpsi
		double bMidplane = 0.0;
		double vPrime = 0.0;
		double lengthLower = 0.0, lengthUpper = 0.0;
		/// At the s nodes; the throats' R and B are the first and last.
		std::vector<double> radius, z, field;
		/// The line's derivatives across lines (MirrorFieldLine::vPrimePrime,
		/// lengthLowerPrime, lengthUpperPrime): their directions, E''s.
		double vPrimePrime = 0.0, lengthLowerPrime = 0.0, lengthUpperPrime = 0.0;
		/// The nodes' dR/dpsi, dZ/dpsi and dB/dpsi at fixed s (MirrorFieldLine's
		/// radiusPrime, zPrime and fieldPrime, the map's motion): their directions,
		/// E''s. fieldPrime is served where the tangent has the field's
		/// second derivatives and apply() the direction's gradient, and is
		/// empty otherwise. Forward only: the transpose refuses them.
		std::vector<double> radiusPrime, zPrime, fieldPrime;
	};

	class InverseBandFamilyTangent
	{
	public:
		/// At @a family, read off @a band by inverseBandFamily() with the same
		/// labels, ends and options; @a options.field is required, and
		/// @a gradient is its gradient.
		/// @throws std::invalid_argument without a field or a gradient, or for
		///         a family not of these options' nodes.
		InverseBandFamilyTangent( InverseBandProblem const &problem, InverseBandSolution const &band,
		                          MirrorGeometry const &family, BandEnds const &ends,
		                          BandFamilyOptions const &options, BandFamilyFieldGradient const &gradient );
		~InverseBandFamilyTangent();
		InverseBandFamilyTangent( InverseBandFamilyTangent && ) noexcept;
		InverseBandFamilyTangent &operator=( InverseBandFamilyTangent && ) noexcept;

		/// Where q_h is read, every line's points in turn: the direction of
		/// q_h is asked, and its cotangent given, at these.
		std::vector<double> const &readRadius() const;
		std::vector<double> const &readZ() const;

		/// The band it is the tangent of, whose kept factors its solves use
		/// (InverseBandSolution::conditionEstimate()).
		InverseBandSolution const &band() const;

		/// The slots' direction, line by line, for the band's data direction
		/// @a data and q_h's direction ( @a dBR, @a dBZ ) at the read points,
		/// and with @a gradient, that direction's gradient there, the nodes'
		/// dB/dpsi's (BandLineSlots::fieldPrime). Threaded over the lines,
		/// each its own; host work, as the band is.
		std::vector<BandLineSlots> apply( BandDataDirection const &data, std::vector<double> const &dBR,
		                                  std::vector<double> const &dBZ,
		                                  BandFieldGradient const *gradient = nullptr ) const;

		/// The transpose: for the slots' cotangent @a bar, the data's and q_h's
		/// at the read points, so that < bar, apply( d, b ) > = < dataBar, d >
		/// + < ( bRBar, bZBar ), b >.
		void applyTransposed( std::vector<BandLineSlots> const &bar, BandDataDirection &dataBar,
		                      std::vector<double> &bRBar, std::vector<double> &bZBar ) const;

	private:
		struct Impl;
		std::unique_ptr<Impl> impl;
	};

	/// pi ( int R^2 Z_sigma dsigma + the caps ) of one line given at
	/// @a sigmaAxis's nodes, in any parametrisation running lower end to
	/// upper: the volume between the axis, the line and the box's ends.
	double bandLineVolume( BandAxis const &sigmaAxis, std::vector<double> const &radius,
	                       std::vector<double> const &z, BandEnds const &ends );

	/// psi_N at which @a label of the family's lines takes @a value, by Newton
	/// on the band's own functions from the family's monotone cubic: exact
	/// for the flux labels, R_midplane's and V's root otherwise.
	/// @throws std::domain_error outside the band.
	double bandLabelToPsiN( InverseBandSolution const &band, MirrorGeometry const &family, MirrorLabel label,
	                        double value, BandEnds const &ends );
}

#endif // MEQ_INVERSEBANDFAMILY_HPP
