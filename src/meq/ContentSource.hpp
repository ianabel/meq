#ifndef MEQ_CONTENTSOURCE_HPP
#define MEQ_CONTENTSOURCE_HPP

/*
 * THE CONTENT-DRIVEN SOURCE ON A MIRROR: MANTA-EQUILIBRIUM-PLAN.md section
 * 8.5, stage MC-7.
 *
 * MaNTA hands MEQ each species' CONTENT, Ntilde_s = V' < n_s > = dN_s/dpsi_N:
 * V' = dV/dpsi_N, dV/dpsi = 2 pi int dl/B for psi per radian, and < . > the
 * flux-tube average between the throats with weight dl/B (dl_p/B_p where
 * g != 0). MaNTA's V' < n_s > per unit of its label x is this times
 * 1 - 2 alpha. With it come each species' temperature,
 * the rotation omega, and the potential phi( psi_N, s ) along each line from
 * its own quasineutrality solve (DM3, DM6). MEQ finds the equilibrium whose
 * own integrals hold that content. This file is the MFEM-free half: the
 * source F at a point, given each species' midplane density N_s( Psi ), and
 * the linear algebra that turns MaNTA's content into N_s. The solver
 * assembles the integrals (GradShafranovSolver::setContentRows()).
 *
 * EACH SPECIES IS BOLTZMANN ALONG ITS LINES AT MaNTA's phi:
 *
 *     n_s( R, z ) = N_s( Psi ) exp A_s,
 *     A_s = [ m_s omega^2 ( R^2/2 - W ) - Z_s e ( phi( Psi, sigma ) - phi( Psi, 0 ) ) ]/T_s,
 *
 * with W( Psi ) = R_0^2/2 the midplane gauge's crossing and sigma the point's
 * normalised arc length along its line. A_s vanishes where each line crosses
 * the midplane, so N_s IS the midplane density.
 *
 * THE SOURCE IS FORCE BALANCE WITH NO CLOSURE IN IT:
 *
 *     F = mu0 R^2 Sum_s dp_s/dpsi |_{R, phi} + g g',   p_s = n_s T_s.
 *
 * For each species -grad p_s - Z_s e n_s grad phi + m_s n_s omega^2 R grad R
 * = -( dp_s/dpsi |_{R,phi} ) grad psi identically, since dp_s/dR at fixed psi
 * and phi is m_s n_s omega^2 R and dp_s/dphi is -Z_s e n_s. RoPP's (136) form,
 * dp/dpsi at fixed R with phi_0 from quasineutrality, equals it only where
 * Sum_s Z_s n_s = 0; MaNTA's phi is quasineutral at its converged state and
 * not at every iterate, so this is the form that is right at every iterate.
 * F READS phi's VALUE AT THE POINT AND NEVER ITS DERIVATIVE; only the
 * Jacobian differentiates phi.
 *
 * A SHIFT OF phi BY A FLUX FUNCTION c( Psi ) moves no density -- it cancels
 * in A_s exactly -- and moves F only through the electric force on the net
 * charge, mu0 R^2 c' Sum_s Z_s e n_s, which vanishes where phi is
 * quasineutral. So MaNTA's gauge for phi reaches MEQ only while its phi and
 * MEQ's densities disagree on quasineutrality.
 *
 * UNITS: SI. Temperatures in J, phi in V, omega in rad/s, masses in kg,
 * charges in units of e, densities in m^-3, contents V' < n_s > in
 * particles per unit psi_N.
 *
 * MFEM-FREE, as Source.hpp and Profiles.hpp are.
 */

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "BandEdge.hpp"
#include "Profiles.hpp"
#include "Source.hpp"

namespace meq
{
	/// The elementary charge, C: Z_s e phi is species s's potential energy
	/// in J for phi in V. Exact since the 2019 SI redefinition.
	inline constexpr double elementaryCharge = 1.602176634e-19;

	/**
	 * WHERE A POINT IS ALONG ITS LINE: sigma, each half's normalised arc
	 * length, 0 at the midplane and -1, +1 at the throats (DM6), with its
	 * slopes in R and z at a fixed state. A SEAM: the production map is the
	 * inverse band's (InverseBand, bandCoordinatesAt(), INVERSE-EQUILIBRIUM-
	 * PLAN.md IE-3), whose sigma is exactly DM6's s; tests give a closed
	 * form. Its derivative in the state -- the band's tangent -- is not part
	 * of this interface yet (MANTA-EQUILIBRIUM-PLAN.md section 8.5.6).
	 *
	 * Called from the element loop's threads, so an implementation must be
	 * reentrant.
	 */
	class LineCoordinateMap
	{
		public:
			virtual ~LineCoordinateMap() = default;

			/// @param psiNormalised  the point's Psi, for a map that wants it.
			virtual void at( double radius, double z, double psiNormalised, double &sigma,
			                 double &dSigmaDR, double &dSigmaDZ ) const = 0;
	};

	/// s = 0 everywhere: phi read at each line's midplane, so A_s holds none
	/// of it -- the map a content source starts from before any band is
	/// solved (meq::ContentBand), and a bordered solve's seed.
	class MidplaneLineMap : public LineCoordinateMap
	{
		public:
			void at( double, double, double, double &sigma, double &dSigmaDR, double &dSigmaDZ ) const override
			{
				sigma = 0.0;
				dSigmaDR = 0.0;
				dSigmaDZ = 0.0;
			}
	};

	/**
	 * phi( Psi, sigma ), IN VOLTS: a profile of Psi at each sigma node, and
	 * between nodes the polynomial through each half's nodes by the
	 * barycentric formula (DM4's Chebyshev-Gauss-Lobatto nodes in each half
	 * give the interpolant MaNTA's line solve integrates on).
	 */
	class LinePotentialTable
	{
		public:
			/**
			 * @param sigma    ascending on [ -1, 1 ], holding -1, 0 and 1; a
			 *                 single node 0 is a potential uniform along every
			 *                 line.
			 * @param columns  phi at each node as a profile of Psi.
			 * @throws std::invalid_argument for a count mismatch, a null
			 *         column, or nodes that are not ascending or miss -1, 0, 1.
			 */
			LinePotentialTable( std::vector<double> sigma,
			                    std::vector<std::shared_ptr<Profile const>> columns );

			/// phi, dphi/dPsi at fixed sigma, and dphi/dsigma at fixed Psi.
			void at( double psiNormalised, double sigma, double &value, double &dPsi,
			         double &dSigma ) const;

			/// phi( Psi, 0 ) and its two Psi-derivatives.
			void midplane( double psiNormalised, double &value, double &prime,
			               double &doublePrime ) const;

			/// phi( Psi, 0 )'s third Psi-derivative, the midplane column's
			/// Profile::thirdPrime(): what dF/dpsi's own psi-derivative reads.
			double midplaneThird( double psiNormalised ) const;

			/// phi at ( Psi, sigma ) and its first three Psi-derivatives at
			/// fixed sigma, into @a out[ 0 .. 3 ].
			void psiDerivatives( double psiNormalised, double sigma, double out[ 4 ] ) const;

			/// The Lagrange weight of each node at @a sigma, and its sigma-slope.
			void weights( double sigma, std::vector<double> &value, std::vector<double> &slope ) const;

			/// True when every column is the same profile, or there is one:
			/// phi then cancels from every A_s and no line map is read.
			bool uniformAlongLines() const;

			std::vector<double> const &nodes() const { return sigmaNodes; }
			Profile const &column( std::size_t i ) const { return *profiles.at( i ); }
			std::size_t midplaneIndex() const { return midplaneNode; }

		private:
			std::vector<double> sigmaNodes;
			std::vector<std::shared_ptr<Profile const>> profiles;
			/// Barycentric weights within each half.
			std::vector<double> barycentric;
			/// The upper half's weight at the midplane node, which both halves hold.
			double upperMidplaneWeight = 0.0;
			std::size_t midplaneNode = 0;
			bool uniform = false;
	};

	/**
	 * MaNTA's BLOCK ON THE BAND AS A LinePotentialTable: @a band of width
	 * sigma.size() on knots in psi_N, extended to the labels by MC-3's held
	 * map, each column re-knotted in Psi = 1 - psi_N.
	 */
	std::shared_ptr<LinePotentialTable const> linePotentialFromBand(
		std::vector<double> sigma, BandProfile const &band, BandEdgeOptions const &edge );

	/// The degree of the Legendre weights the plasma's volume is read through
	/// (ContentRows) at polynomial degree @a k: 4 k. Measured against each
	/// line's own quadrature on the session's mirror (RunSession's
	/// theContentPrefactorsAgainstEachLinesQuadrature, M-SESSION-16): at
	/// k = 2, 4 leaves W's own shape out, 25%, and 14 reads the element
	/// quadrature's noise, 1.5%, against 1.2% at 8; at k = 3, 12 reads 0.5%.
	inline constexpr int contentMomentDegree( int k )
	{
		return 4*k;
	}
	inline constexpr int contentMomentDegreeDefault = contentMomentDegree( 2 );

	/**
	 * THE MOMENTS' OWN RULE ORDER on an element of degree @a k for Legendre
	 * weights of degree @a p: q P_m( 2 Psi - 1 ) is a polynomial of degree
	 * p + 4 in Psi, and Psi_h one of degree k in the element's reference
	 * coordinates, so the weight is of degree ( p + 4 ) k there, and the
	 * volume element's R one more; e^A, smooth and not a polynomial, is read
	 * at that order too. The residual's own rule, 2k, reads the weights short
	 * of their degree, and on a coarse mesh that error grows with p
	 * (MEASUREMENTS.md M-SESSION-16).
	 *
	 * CAPPED AT contentMomentRuleCap, MFEM's last tabulated triangle rule:
	 * above it MFEM falls back to Grundmann-Moller, whose point count grows
	 * with the cube of the order and whose negative weights lose accuracy
	 * (MFEM's own warning: 2.7e-5 at order 64). So k = 2 at p = 8 is exact,
	 * and k = 3 at p = 12 reads its degree-49 weights at order 25, which the
	 * delivered contents measure (M-SESSION-16).
	 */
	inline constexpr int contentMomentRuleCap = 25;
	inline constexpr int contentMomentRuleOrder( int k, int p )
	{
		return ( p + 4 )*k + 1 < contentMomentRuleCap ? ( p + 4 )*k + 1 : contentMomentRuleCap;
	}

	/**
	 * ONE SPECIES' CONTENT ROWS (MANTA-EQUILIBRIUM-PLAN.md section 8.5.3):
	 * the basis l_k of its midplane density N_s( Psi ), the content's
	 * moments b_j, and the explicit solve of the Galerkin system
	 *
	 *     Sum_k M_jk N_k = b_j,   M_jk = int l_j l_k exp( A_s ) dV,
	 *     b_j = int l_j V' < n_s > dpsi_N,
	 *
	 * dV = 2 pi R dR dz over the plasma. N's unknowns are the band's Hermite
	 * entries -- a value and a slope at each of the content table's band
	 * knots -- and past the band edges N is MC-3's vanishing extension of
	 * them, a fixed linear map, so N vanishes at each label exactly as a
	 * density handed over does. The test functions are the same basis.
	 *
	 * M IS READ FROM THE VOLUME THROUGH SMOOTH WEIGHTS ONLY. l_j depends on
	 * the point through Psi alone, so M_jk = int l_j l_k W( Psi ) dPsi with
	 * W dPsi = int_shell e^A dV, a smooth function. The plasma gives W's
	 * moments against q( Psi ) P_m( 2 Psi - 1 ), q = Psi^2 ( 1 - Psi )^2
	 * vanishing at both labels and P_m Legendre's, m <= the degree:
	 *
	 *     mu_m = int q P_m e^A dV = int q P_m W dPsi,
	 *     W = Sum_n c_n P_n,   Sum_n Q_mn c_n = mu_m,   Q_mn = int q P_m P_n dPsi,
	 *     M = Sum_m mu_m G^m,   G^m = Sum_n ( Q^-1 )_nm H^n,   H^n_jk = int l_j l_k P_n dPsi:
	 *
	 * W the q-weighted least-squares fit to its moments, so that no 1/q
	 * amplifies its error at a label, and the G^m exact in 1-D. The kinked
	 * products l_j l_k themselves are never put to the element quadrature,
	 * whose elements may be wider than the knots' spacing.
	 */
	class ContentRows
	{
		public:
			/**
			 * @param content  V' < n_s > = dN_s/dpsi_N on the band, width 1,
			 *                 particles per unit psi_N, with its psi_N-slope.
			 * @throws std::invalid_argument as BandEdgeExtension does.
			 */
			ContentRows( BandProfile const &content, BandEdgeOptions const &edge,
			             int momentDegree = contentMomentDegreeDefault );

			/// The Legendre weights' count, the degree plus one.
			std::size_t momentCount() const { return static_cast<std::size_t>( degree + 1 ); }

			/// q P_m and its Psi-derivative at @a psiNormalised, m = 0 ..
			/// degree, into the two arrays of momentCount().
			void momentWeightsAt( double psiNormalised, double *value, double *slope ) const;

			/// M = Sum_m mu_m G^m, row-major, from the plasma's moments.
			std::vector<double> matrix( std::vector<double> const &moments ) const;

			/// ( G^m n )_j, row-major j by m: d( M n )/d mu_m for each m.
			std::vector<double> momentColumns( std::vector<double> const &n ) const;

			/// The number of unknowns, 2 x the band's knots.
			std::size_t size() const { return unknowns; }

			/// The extended profile's knots in Psi, ascending: the basis is a
			/// Hermite cubic on each interval between them.
			std::vector<Knot> const &knots() const { return knotsInPsi; }

			/// b, each moment exact on the Hermite pieces.
			std::vector<double> const &rightHandSide() const { return rhs; }

			/// The content on the band, as handed in.
			BandProfile const &content() const { return band; }

			/**
			 * l_k( Psi ) and dl_k/dPsi for each band entry k with a share at
			 * @a psiNormalised, appended to the three vectors after clearing.
			 * Inside [ 0, 1 ]; outside, nothing. With @a curvature, d2l_k/dPsi2
			 * too, in the same order (Profile::curvatureWeights()): what a
			 * reaction-following tau's face term reads of a column.
			 */
			void basisAt( double psiNormalised, std::vector<std::size_t> &index,
			              std::vector<double> &value, std::vector<double> &slope,
			              std::vector<double> *curvature = nullptr ) const;

			/// N( Psi ) from band entries @a n, a SplineProfile in Psi on [ 0, 1 ].
			std::shared_ptr<SplineProfile const> prefactor( std::vector<double> const &n ) const;

			/**
			 * The explicit solve: @a n = M^-1 b, M symmetric positive definite,
			 * by Cholesky, row-major @a matrix of size() x size().
			 * @throws std::runtime_error naming the pivot if M is not positive
			 *         definite: a basis function the plasma does not reach.
			 */
			static void solve( std::vector<double> const &matrix, std::vector<double> const &rhs,
			                   std::vector<double> &n );

			/// The moments of @a contentDirection, a direction of the content on
			/// the band's knots: b's derivative, which is b's map.
			std::vector<double> moments( BandProfile const &contentDirection ) const;

		private:
			BandEdgeExtension extension;
			BandProfile band;
			std::size_t unknowns = 0;
			/// The extended profile's knots in Psi, and each of its entries as a
			/// combination of band entries: ( band entry, coefficient ) lists.
			std::vector<Knot> knotsInPsi;
			std::vector<std::vector<std::pair<std::size_t, double>>> entryMap;
			std::shared_ptr<SplineProfile const> shape;
			std::vector<double> rhs;
			int degree = 0;
			/// G^m, m-major then row-major.
			std::vector<double> legendreMatrices;
			std::vector<double> momentsOf( BandProfile const &content ) const;
	};

	/// One species of a content-driven source.
	struct ContentSpecies
	{
		std::string name;
		/// kg, positive.
		double mass = 0.0;
		/// In units of e, non-zero.
		double charge = 0.0;
		/// T_s( Psi ) in J, positive where the plasma is.
		std::shared_ptr<Profile const> temperature;
	};

	/**
	 * THE SOURCE, A NormalisedSource IN THE MIDPLANE GAUGE: Psi =
	 * ( psi - psi_bnd )/( psi_ax - psi_bnd ), the box support, the gauge's
	 * crossing from setMidplaneCrossing() as the bordered gauge installs it,
	 * and each species' N_s from setPrefactors() as the solver's content rows
	 * install it before every residual evaluation.
	 */
	class ContentSource : public NormalisedSource
	{
		public:
			/**
			 * @param omega     omega( Psi ), rad/s; null is zero.
			 * @param ggPrime   g g' in d( g^2/2 )/dPsi; null is zero (a mirror).
			 * @param potential phi( Psi, sigma ); not null.
			 * @param lines     sigma at a point; may be null only where
			 *                  @a potential is uniform along lines.
			 * @throws std::invalid_argument for no species, a null
			 *         temperature or potential, a
			 *         non-positive mass, a zero charge, or a potential varying
			 *         along lines with no map.
			 */
			ContentSource( std::vector<ContentSpecies> species, std::shared_ptr<Profile const> omega,
			               std::shared_ptr<Profile const> ggPrime,
			               std::shared_ptr<LinePotentialTable const> potential,
			               std::shared_ptr<LineCoordinateMap const> lines, double psiAxis,
			               double mu0 = vacuumPermeability );

			/// Each species' N_s( Psi ), in species order.
			/// @throws std::invalid_argument for a wrong count or a null.
			void setPrefactors( std::vector<std::shared_ptr<Profile const>> prefactors );
			bool hasPrefactors() const { return !prefactorProfiles.empty(); }
			Profile const &prefactor( std::size_t s ) const { return *prefactorProfiles.at( s ); }

			std::vector<ContentSpecies> const &species() const { return speciesData; }
			LinePotentialTable const &potential() const { return *potentialTable; }

			/// Replace phi, keeping the line map: what a difference in phi
			/// moves. @throws std::invalid_argument as the constructor does.
			void setPotential( std::shared_ptr<LinePotentialTable const> potential );

			/// Replace the line map, keeping phi: the band re-solved inside a
			/// residual evaluation installs its own (meq::ContentBand).
			/// @throws std::invalid_argument for a null map beside a phi that
			///         varies along lines.
			void setLineMap( std::shared_ptr<LineCoordinateMap const> lines );
			LineCoordinateMap const *lineCoordinates() const { return lineMap.get(); }

			/// sigma at a point by the line map; zero where phi is uniform
			/// along lines and no map was given.
			double sigmaAt( double radius, double z, double psiNormalised ) const;

			/// A_s at a point, its Psi-derivative at fixed ( R, z ) -- phi read
			/// at fixed sigma -- and its derivative in W at fixed Psi.
			void exponent( std::size_t s, double radius, double z, double psiNormalised, double &a,
			               double &dAdPsi, double &dAdW ) const;

			/// A_s's slopes in R and z at fixed psi: the centrifugal term's,
			/// and phi's through the line map's.
			void exponentSlopes( std::size_t s, double radius, double z, double psiNormalised, double &dAdR,
			                     double &dAdZ ) const;

			/// n_s at ( R, z ) for the total flux psi, m^-3; no support gate.
			double density( std::size_t s, double radius, double z, double psi ) const;

			/**
			 * dF/dN_s and dF/dN_s' at a point (N' in Psi), the support's gate
			 * NOT applied -- the cut rule's inside form, and the gated one
			 * where the caller has gated -- scaled and over the span as f() is.
			 */
			void prefactorDerivatives( std::size_t s, double radius, double z, double psi,
			                           double &dFdN, double &dFdNPrime ) const;

			/**
			 * dF ALONG A DIRECTION OF phi, the support's gate not applied:
			 * phi at the point, at the midplane and its midplane slope, each
			 * moved by @a direction, N held.
			 */
			double potentialDerivative( double radius, double z, double psi,
			                            LinePotentialTable const &direction ) const;

			/**
			 * dF/ds AT FIXED ( R, z, psi ), phi( Psi, s ) read at the point's
			 * s -- the line map's, or @a givenSigma where given -- the
			 * support's gate not applied. Zero where phi is uniform along
			 * lines.
			 */
			double halfArcDerivative( double radius, double z, double psi, double const *givenSigma = nullptr ) const;

			/// dA_s/ds at fixed ( R, z, Psi ), at the line map's s.
			double exponentHalfArcSlope( std::size_t s, double radius, double z, double psiNormalised ) const;

			/**
			 * d( dF/dpsi )/dN_s, /dN_s' AND /dN_s'' at a point (primes in
			 * Psi), the support's gate NOT applied: prefactorDerivatives()'
			 * psi-derivative, by the symmetry of the mixed derivative -- what a
			 * reaction-following tau's face term reads of the content rows'
			 * columns. dF/dpsi reads N through its curvature too.
			 */
			void prefactorDerivativesOfDFdPsi( std::size_t s, double radius, double z, double psi, double &dN,
			                                   double &dNPrime, double &dNCurvature ) const;
			/// The same for every species at once, three to a species in
			/// species order: one pass where a caller wants them all.
			void prefactorDerivativesOfDFdPsi( double radius, double z, double psi, std::vector<double> &out ) const;

			/// potentialDerivative() OF dFdPsi(): d( dF/dpsi ) along
			/// @a direction, N held, the support's gate not applied.
			double potentialDerivativeOfDFdPsi( double radius, double z, double psi,
			                                    LinePotentialTable const &direction ) const;

			/**
			 * dA_s/d( entry ) AT FIXED ( R, z ) AND Psi for every entry of
			 * @a tables A_s reads -- species s's temperature and omega, through
			 * their values -- laid out as Source::tableDerivatives()'. What the
			 * content rows' matrix moves by with a table, M reading the tables
			 * through e^{A_s} alone (GradShafranovSolver::applyTableDerivative()).
			 */
			void exponentTableDerivatives( std::size_t s, double radius, double z, double psiNormalised,
			                               std::vector<SplineProfile const *> const &tables,
			                               std::vector<TableDerivative> &out ) const;

			/// Everything the band's node reads of F at a given s, the band
			/// holding its nodes' s itself: F, its slopes in R and z, psi,
			/// s, the labels and W (W') at fixed s, and each species' dF/dN_s
			/// and dF/dN_s', the support's gate not applied.
			struct HalfArcReading
			{
				double value = 0.0, dFdR = 0.0, dFdZ = 0.0, dFdPsi = 0.0, dFdS = 0.0;
				double dFdAxis = 0.0, dFdBoundary = 0.0, dFdW = 0.0, dFdWPrime = 0.0;
				std::vector<double> dFdN, dFdNPrime;
			};
			void readAtHalfArc( double radius, double z, double psi, double sigma, HalfArcReading &out ) const;

			// ---- NormalisedSource ----
			double f( double radius, double z, double psi ) const override;
			double dFdPsi( double radius, double z, double psi ) const override;
			bool admitsCutEdge() const override;
			double fInsidePlasma( double radius, double z, double psi ) const override;
			double dFdPsiInsidePlasma( double radius, double z, double psi ) const override;
			void fInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR,
			                          double &dFdZ ) const override;
			bool normalisationDerivatives( double radius, double z, double psi, double &dFdAxis,
			                               double &dFdBoundary ) const override;
			void normalisationDerivativesInsidePlasma( double radius, double z, double psi,
			                                           double &dFdAxis,
			                                           double &dFdBoundary ) const override;
			void setNormalisation( double psiAxis, double psiBoundary ) override;
			using NormalisedSource::setNormalisation;
			double normalisation() const override;
			double boundaryNormalisation() const override;
			bool readsMidplane() const override;
			void setMidplaneCrossing( std::shared_ptr<Profile const> crossing ) override;
			bool crossingDerivatives( double radius, double z, double psi, double &dFdW,
			                          double &dFdWPrime ) const override;
			bool crossingDerivativesInsidePlasma( double radius, double z, double psi, double &dFdW,
			                                      double &dFdWPrime ) const override;

			/*
			 * dF/dpsi's OWN DERIVATIVES, what a reaction-following tau reads:
			 * Newton's face slope (d2FdPsi2()) and the face term of every
			 * border and parameter column (the labels', the gauge's, the
			 * tables'). EXACT, by one forward-mode pass through H and H' at
			 * the point (Eigen's AutoDiff), seeded on every input H' reads --
			 * the crossing's W, W', W'', omega's three levels, phi_0's three and
			 * phi's two at the point, and each species' T and N to their
			 * curvatures -- or, for d2FdPsi2(), on each input's own
			 * Psi-derivative, so a profile's third level is read
			 * (Profile::thirdPrime()). N is held: the content rows' chain is
			 * the solver's. Zero outside the plasma where gated.
			 */
			bool d2FdPsi2( double radius, double z, double psi, double &out ) const override;
			bool d2FdPsi2InsidePlasma( double radius, double z, double psi, double &out ) const override;
			bool normalisationDerivativesOfDFdPsi( double radius, double z, double psi, double &dAxis,
			                                       double &dBoundary ) const override;
			bool normalisationDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi, double &dAxis,
			                                                   double &dBoundary ) const override;
			bool crossingDerivativesOfDFdPsi( double radius, double z, double psi, double &dW, double &dWPrime,
			                                  double &dWDoublePrime ) const override;
			bool crossingDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi, double &dW,
			                                              double &dWPrime, double &dWDoublePrime ) const override;

			/// dF/d( entry ) for each species' temperature table and omega's,
			/// at fixed N: the source's direct part of dR/dT. The content rows'
			/// chain through M is the solver's.
			bool tableDerivatives( double radius, double z, double psi,
			                       std::vector<SplineProfile const *> const &tables,
			                       std::vector<TableDerivative> &out ) const override;
			bool tableDerivativesInsidePlasma( double radius, double z, double psi,
			                                   std::vector<SplineProfile const *> const &tables,
			                                   std::vector<TableDerivative> &out ) const override;
			bool tableDerivativesOfDFdPsi( double radius, double z, double psi,
			                               std::vector<SplineProfile const *> const &tables,
			                               std::vector<TableDerivative> &out ) const override;
			bool tableDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi,
			                                           std::vector<SplineProfile const *> const &tables,
			                                           std::vector<TableDerivative> &out ) const override;
			/// Each species' temperature table and omega's.
			void profileTables( std::vector<SplineProfile const *> &out ) const override;

		private:
			/// The inputs H and H' read at a point, laid out as
			/// ContentSource.cpp's input slots, into @a value; with @a slope, each
			/// one's Psi-derivative at fixed ( R, z ) too (a profile's next
			/// level, its third where it is read to its curvature).
			void sampleInputs( double radius, double z, double psiNormalised, double *value, double *slope ) const;
			/// d H/d( input ) and d H'/d( input ) at a point, the input slots' layout.
			void inputDerivatives( double radius, double z, double psiNormalised, double *dH, double *dHPrime ) const;
			/// H' and H'' at a point.
			void slopeAndCurvature( double radius, double z, double psiNormalised, double &hPrime,
			                        double &hCurvature ) const;
			/// Appends each table's share from the input derivatives @a d
			/// (dH or dH'), scaled by @a scale.
			void appendInputTables( double psiNormalised, double const *d, double scale,
			                        std::vector<SplineProfile const *> const &tables,
			                        std::vector<TableDerivative> &out ) const;

			/// Everything one point needs: H = mu0 R^2 Sum e^A Q + g g' and its
			/// total Psi-derivative, and the parts the other derivatives read.
			struct PointState;
			void evaluate( double radius, double z, double psiNormalised, PointState &out,
			               bool wantSlope, double const *givenSigma = nullptr ) const;
			double span() const { return psiAxisValue - psiBoundaryValue; }

			std::vector<ContentSpecies> speciesData;
			std::shared_ptr<Profile const> omegaProfile;
			std::shared_ptr<Profile const> ggPrimeProfile;
			std::shared_ptr<LinePotentialTable const> potentialTable;
			std::shared_ptr<LineCoordinateMap const> lineMap;
			std::vector<std::shared_ptr<Profile const>> prefactorProfiles;
			std::shared_ptr<Profile const> crossingProfile;
			double permeability;
			double psiAxisValue = 1.0;
			double psiBoundaryValue = 0.0;
	};
}

#endif // MEQ_CONTENTSOURCE_HPP
