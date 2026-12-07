#ifndef MEQ_CONTENTSOURCE_HPP
#define MEQ_CONTENTSOURCE_HPP

/*
 * THE CONTENT-DRIVEN SOURCE ON A MIRROR, ROUTE A: MANTA-EQUILIBRIUM-PLAN.md
 * section 8.5, stage MC-7.
 *
 * MEQ RUNS THE LINE SOLVE, INSIDE ITS ONE NEWTON, ON ITS OWN ITERATE'S LINES,
 * AND ONLY MEQ COMPUTES phi (the user's route A, 2026-11-29). On each surface,
 * with every T_s and omega constant along the line, the equations are
 *
 *   quasineutrality at every point   Sum_s Z_s n_s( R, Psi ) = 0, electrons included,
 *   each ion species' content        V' < n_s > = Ntilde_s, in the Galerkin sense,
 *   the angular momentum             omega Sum_s m_s V' < n_s R^2 > = Ltilde, likewise,
 *   the gauge                        phi = 0 at the midplane crossing,
 *
 * with every species Boltzmann in its energy in the rotating frame,
 *
 *     n_s = N_s( Psi ) exp A_s,   A_s = [ m_s omega^2 ( R^2 - R_0^2 )/2 - Z_s e phi ]/T_s,
 *
 * R_0( Psi ) the midplane gauge's crossing. The unknowns are each ion's N_s
 * and omega, as Hermite cubics on the face-knot basis (ContentBasis), and phi
 * at every point. The electrons' N_e = -( 1/Z_e ) Sum_ions Z_i N_i, which is
 * quasineutrality at the crossing, so phi vanishes there: the gauge. Their
 * content is an output.
 *
 * phi AT A POINT IS THE ROTATING SOURCE'S QUASINEUTRALITY ROOT
 * (meq::RotatingSource, RoPP (96) and (97), Gauge::Midplane), given N_s,
 * T_s, omega and R_0 there: a point evaluation, differentiated by one
 * implicit step and never through its iterations. So this class IS a
 * meq::NormalisedRotatingSource whose densities and rotation are installed
 * by the solver from its border unknowns before every residual
 * (setUnknowns()); F, dF/dpsi, d2F/dpsi2, the labels' and the crossing's
 * derivatives and the cut rule's inside forms are the rotating source's. What
 * this class adds is what the content rows read at a point: each species'
 * exponent and its derivatives in every input (read()), and F's derivatives
 * in the unknowns themselves.
 *
 * THE ROWS are ContentSystem's (MFEM-free; the moments' volume integrals
 * are the solver's, GradShafranovSolver::setContentSystem()).
 *
 * UNITS: SI. Temperatures in J, phi in V, omega in rad/s, masses in kg,
 * charges in units of e, densities in m^-3. Contents and the angular
 * momentum arrive as their moments against the basis: particles and
 * kg m^2/s.
 *
 * MFEM-FREE, as Source.hpp and Profiles.hpp are.
 */

#include <array>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "BandEdge.hpp"
#include "Profiles.hpp"
#include "RotatingSource.hpp"
#include "Source.hpp"

namespace meq
{
	/// The elementary charge, C: Z_s e phi is species s's potential energy
	/// in J for phi in V. Exact since the 2019 SI redefinition.
	inline constexpr double elementaryCharge = 1.602176634e-19;

	/// The degree of the Legendre weights the plasma's volume is read through
	/// (ContentSystem) at polynomial degree @a k: 4 k. Measured against each
	/// line's own quadrature on the session's mirror: each line's delivered
	/// content against the content asked for, k = 3 no worse than k = 2
	/// (RunSession's theDeliveredContentsConvergeToTheContentsAskedFor, M-597).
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
	 * at that order too.
	 *
	 * CAPPED AT contentMomentRuleCap, MFEM's last tabulated triangle rule:
	 * above it MFEM falls back to Grundmann-Moller, whose negative weights
	 * lose accuracy (MFEM's own warning: 2.7e-5 at order 64).
	 */
	inline constexpr int contentMomentRuleCap = 25;
	inline constexpr int contentMomentRuleOrder( int k, int p )
	{
		return ( p + 4 )*k + 1 < contentMomentRuleCap ? ( p + 4 )*k + 1 : contentMomentRuleCap;
	}

	/**
	 * THE FACE-KNOT HERMITE BASIS (the user's Q2, 2026-11-29): one Hermite
	 * cubic interval per MaNTA cell, the knots MaNTA's cell faces mapped to
	 * psi_N = alpha + ( 1 - 2 alpha ) x, so the first knot is alpha and the
	 * last 1 - alpha. Two functions a knot, in BandProfile's layout: entry 2i
	 * the VALUE function of knot i (one there, zero at every other knot, zero
	 * slope at every knot), entry 2i + 1 its SLOPE function (zero at every
	 * knot, unit psi_N-slope at knot i and zero slope at the others).
	 *
	 * WHAT MaNTA COMPUTES AGAINST: b_j = int l_j Ntilde dx over its domain,
	 * x in [ 0, 1 ], for each of these l_j as functions of psi_N.
	 *
	 * BEYOND THE BAND each function is extended to the labels by MC-3's linear
	 * map (BandEdgeExtension), of one of two kinds: Vanishing, a density's,
	 * and Held, the rotation's -- held, or vanishing as t^q where [source]
	 * BandEdgeOmegaOrder gives q (BandEdgeOptions::slotOrders). On the band
	 * both kinds are the same function.
	 * The solver reads everything in Psi = 1 - psi_N; basisAt() takes Psi
	 * and gives Psi-derivatives.
	 */
	class ContentBasis
	{
		public:
			/**
			 * @param knots  psi_N, strictly increasing, from alpha to 1 - alpha
			 *               (to bandEdgeAbscissaTolerance), at least two.
			 * @throws std::invalid_argument as BandEdgeExtension and
			 *         BandProfile::check() do.
			 */
			ContentBasis( std::vector<double> knots, BandEdgeOptions const &edge );

			/// 2 x the knots.
			std::size_t size() const { return 2*knotsPsiN.size(); }
			std::vector<double> const &knots() const { return knotsPsiN; }
			BandEdgeOptions const &edge() const { return edgeOptions; }

			/**
			 * l_k( Psi ), dl_k/dPsi and, with @a curvature, d2l_k/dPsi2 for
			 * each entry k with a share at @a psiNormalised, the extension of
			 * @a kind beyond the band, appended after clearing. The curvature
			 * is the level a source's dF/dpsi reads: l_k's continuous one
			 * under a meq::ContinuousCurvature (meq::curvatureLevelWeights()).
			 */
			void basisAt( double psiNormalised, BandEdgeKind kind, std::vector<std::size_t> &index,
			              std::vector<double> &value, std::vector<double> &slope,
			              std::vector<double> *curvature = nullptr ) const;

			/// Sum_k @a entries_k l_k, extended by @a kind: a SplineProfile in
			/// Psi on [ 0, 1 ].
			std::shared_ptr<SplineProfile const> profile( std::vector<double> const &entries, BandEdgeKind kind ) const;

			/**
			 * MOMENTS OF A PROFILE ON THE BAND, int_band l_j f dpsi_N for every
			 * basis function, f the Hermite cubic through @a profile's values
			 * and psi_N-slopes at the basis's own knots, exact: what MaNTA
			 * hands for a content f per unit psi_N, in BandProfile's layout
			 * (value[ i ] against knot i's value function, derivative[ i ]
			 * against its slope function). Per unit x the same moments, the
			 * content per unit x being ( 1 - 2 alpha ) times the content per
			 * unit psi_N and dx = dpsi_N/( 1 - 2 alpha ).
			 * @throws std::invalid_argument for a profile off the knots, or
			 *         wider than one.
			 */
			BandProfile momentsOf( BandProfile const &profile ) const;

			/**
			 * THE CONTENT A SET OF MOMENTS STATES, momentsOf()'s inverse: the
			 * Hermite cubic f on the knots with int_band l_j f dpsi_N =
			 * @a moments' j-th, by the band's mass matrix, as a BandProfile of
			 * values and psi_N-slopes at the knots. A content in the basis's
			 * space -- MaNTA's, on the same faces -- comes back as itself, to
			 * the mass matrix's conditioning times round-off.
			 * @throws std::invalid_argument for moments off the knots, or
			 *         wider than one.
			 */
			BandProfile contentOf( BandProfile const &moments ) const;

			/// The band's knot intervals in Psi, ascending.
			std::vector<std::pair<double, double>> bandIntervals() const;

			/**
			 * THE SIGN OF A DENSITY BEYOND THE BAND: Sum_k @a entries_k l_k
			 * extended by the vanishing map, each side's lowest value and
			 * whether it changes sign (BandEdgeExtension::signs(), inner then
			 * outer), on the knots the source reads through profile().
			 * @throws std::invalid_argument for a wrong count.
			 */
			std::vector<BandEdgeSign> densitySigns( std::vector<double> const &entries ) const;

		private:
			struct Extended
			{
				std::vector<Knot> knots;
				std::shared_ptr<SplineProfile const> shape;
				/// Each profile entry as ( basis entry, coefficient ) terms.
				std::vector<std::vector<std::pair<std::size_t, double>>> entryMap;
			};
			Extended const &extended( BandEdgeKind kind ) const
			{
				return kind == BandEdgeKind::Vanishing ? vanishing : held;
			}
			std::vector<double> knotsPsiN;
			BandEdgeOptions edgeOptions;
			/// The density's map, for densitySigns().
			BandEdgeExtension densityExtension;
			Extended vanishing, held;
	};

	/// One species of a content-driven source: the configuration's.
	struct ContentSpecies
	{
		std::string name;
		/// kg, positive.
		double mass = 0.0;
		/// In units of e, non-zero. Exactly one species is negative: the
		/// electrons.
		double charge = 0.0;
		/// T_s( Psi ) in J, positive where the plasma is.
		std::shared_ptr<Profile const> temperature;
	};

	/**
	 * ROUTE A's GALERKIN ROWS, MFEM-FREE: every ion's content row, one a
	 * basis function, then the angular momentum's, at the volume's moments
	 * the solver assembles. The unknowns are laid out ion by ion, in the
	 * species' order skipping the electrons, each the basis's size(), then
	 * omega's: (ions + 1) x size() in all, and the rows the same.
	 *
	 * THE VOLUME IS READ THROUGH SMOOTH WEIGHTS ONLY (section 8.5.3). Per
	 * species t, electrons included, the plasma gives two sets of moments,
	 *
	 *     mu_tm = int q P_m e^{A_t} dV,   nu_tm = int q P_m e^{A_t} R^2 dV,
	 *
	 * q = Psi^2 ( 1 - Psi )^2, P_m Legendre's in 2 Psi - 1, m <= the degree,
	 * dV = 2 pi R dR dz: set 2t is mu_t and set 2t + 1 nu_t, each
	 * momentCount() long. W_t = Sum_n c_n P_n with Q c = mu_t (Q_mn =
	 * int q P_m P_n dPsi) is the shell's weight, W_t dPsi = int_shell e^{A_t}
	 * dV, a q-weighted least-squares fit, and V_t likewise from nu_t. Then,
	 * by Gauss on each of the band's knot intervals, exactly for those fits,
	 *
	 *     ion s, row j:   int_band l_j N_s W_s dPsi - b_sj,
	 *     omega, row j:   int_band l_j omega Sum_t m_t N_t V_t dPsi - bL_j,
	 *
	 * N_e = -( 1/Z_e ) Sum_i Z_i N_i. The rows are MaNTA's band [ alpha,
	 * 1 - alpha ] exactly, so its moments are held exactly in the Galerkin
	 * sense on its own domain; beyond the band N_s is its basis's vanishing
	 * extension and omega its held one.
	 */
	class ContentSystem
	{
		public:
			/**
			 * @param masses, charges  every species, in the source's order;
			 *                exactly one charge negative, the electrons.
			 * @param momentDegree  the Legendre weights' degree p.
			 * @throws std::invalid_argument for a count mismatch, no ion, not
			 *         exactly one negative charge, or a negative degree.
			 */
			ContentSystem( ContentBasis basis, std::vector<double> masses, std::vector<double> charges,
			               int momentDegree = contentMomentDegreeDefault );

			ContentBasis const &basis() const { return basisValue; }
			std::size_t speciesCount() const { return massValues.size(); }
			std::size_t electron() const { return electronIndex; }
			/// The ions' species indices, in order: unknown block b is ions()[ b ].
			std::vector<std::size_t> const &ions() const { return ionIndices; }
			/// Unknown blocks: one an ion, then omega's.
			std::size_t blocks() const { return ionIndices.size() + 1; }
			std::size_t blockSize() const { return basisValue.size(); }
			std::size_t size() const { return blocks()*blockSize(); }
			std::size_t omegaBlock() const { return ionIndices.size(); }

			/// The Legendre weights' count, the degree plus one, and the sets:
			/// two a species.
			std::size_t momentCount() const { return static_cast<std::size_t>( degree + 1 ); }
			std::size_t momentSets() const { return 2*speciesCount(); }
			std::size_t moments() const { return momentSets()*momentCount(); }

			/// q P_m and its Psi-derivative at @a psiNormalised, m = 0 .. the
			/// degree, into the two arrays of momentCount().
			void momentWeightsAt( double psiNormalised, double *value, double *slope ) const;

			/**
			 * MaNTA's MOMENTS: @a contents, one an ion in ions()' order, and the
			 * angular momentum's, each blockSize() long in the basis's layout.
			 * @a names, if given, name the ions in the messages.
			 * @throws std::invalid_argument for a count or a size mismatch, a
			 *         non-finite entry, or a content whose Hermite content
			 *         (ContentBasis::contentOf()) is not positive at a knot: no
			 *         density reaches it, and a Newton asked for it crawls
			 *         until the Boltzmann factors overflow.
			 */
			void setMoments( std::vector<std::vector<double>> contents, std::vector<double> angularMomentum,
			                 std::vector<std::string> const &names = {} );
			/// The rows' right-hand side, size(): the ions' then omega's.
			std::vector<double> const &rightHandSide() const { return rhs; }

			/// The ions' N_s( Psi ) and omega( Psi ) from the unknowns.
			std::shared_ptr<SplineProfile const> prefactor( std::size_t block, std::vector<double> const &unknowns ) const;
			std::shared_ptr<SplineProfile const> rotation( std::vector<double> const &unknowns ) const;

			/// One species' density beyond the band on one side: the
			/// species' index in the source's order, and its sign.
			struct DensitySign
			{
				std::size_t species = 0;
				BandEdgeSign sign;
			};

			/**
			 * EVERY SPECIES' MIDPLANE DENSITY BEYOND THE BAND at @a unknowns:
			 * each ion's N_s and the electrons' N_e = -( 1/Z_e ) Sum_i Z_i N_i,
			 * each extended to both labels by the vanishing map, which is
			 * linear, so N_e's extension is the ions' combined. In the
			 * species' order, inner then outer.
			 *
			 * ROUTE A REPORTS A SIGN CHANGE AND DOES NOT REFUSE IT (the user's
			 * decision, 2026-12-06): the polynomial t^p( v + ( w - p v ) u )
			 * goes negative for a steep edge, w > ( p + 1 ) v at C^1, and
			 * these densities are the solve's own unknowns, so a refusal
			 * would stop a solve that converged. n_s = N_s e^A_s, so N_s's
			 * sign is the density's.
			 *
			 * Not threaded: two small polynomials a species, each a map of a
			 * few dozen knots, microseconds in all, below an OpenMP region's
			 * own cost, and read once a solve.
			 * @throws std::invalid_argument for a wrong count.
			 */
			std::vector<DensitySign> densitySigns( std::vector<double> const &unknowns ) const;

			/// The rows at @a moments (moments() long) and @a unknowns (size()).
			struct Evaluation
			{
				/// The rows less their right-hand side, size().
				std::vector<double> residual;
				/// The electrons' moments int_band l_j N_e W_e dPsi, blockSize():
				/// their content, an output.
				std::vector<double> electronMoments;
				/// d( row )/d( unknown ) at fixed moments, row-major size() x size().
				std::vector<double> dUnknowns;
				/// d( row )/d( moment ), row-major size() x moments().
				std::vector<double> dMoments;
				/// The electrons' moments' derivatives, the rows' algebra with
				/// N_e = -( 1/Z_e ) Sum_i Z_i N_i and W_e from moment set 2e:
				/// in the unknowns, row-major blockSize() x size(), and in the
				/// moments, blockSize() x moments().
				std::vector<double> dElectronUnknowns;
				std::vector<double> dElectronMoments;
			};
			void evaluate( std::vector<double> const &momentValues, std::vector<double> const &unknowns,
			               Evaluation &out, bool derivatives = true ) const;

		private:
			ContentBasis basisValue;
			std::vector<double> massValues, chargeValues;
			std::size_t electronIndex = 0;
			std::vector<std::size_t> ionIndices;
			int degree = 0;
			std::vector<double> rhs;
			/// The band's 1-D rule: each point's Psi, weight, basis entries and
			/// values, and a_m = Sum_n ( Q^-1 )_nm P_n there.
			struct BandPoint
			{
				double psi = 0.0, weight = 0.0;
				std::vector<std::size_t> index;
				std::vector<double> value;
				std::vector<double> fit;
			};
			std::vector<BandPoint> points;
	};

	/**
	 * THE SOURCE: the rotating source in the midplane gauge, its densities
	 * and rotation the solver's unknowns. See the file comment.
	 */
	class ContentSource : public NormalisedRotatingSource
	{
		public:
			/**
			 * @param species  every species, the electrons the one with a
			 *                 negative charge.
			 * @param closure  RotatingSource's; Automatic takes the closed form
			 *                 at two species and the root find above.
			 * @throws std::invalid_argument for fewer than two species, not
			 *         exactly one negative charge, or what RotatingSource
			 *         refuses.
			 */
			ContentSource( std::vector<ContentSpecies> species, double psiAxis, double mu0 = vacuumPermeability,
			               RotatingSource::Closure closure = RotatingSource::Closure::Automatic );

			std::vector<ContentSpecies> const &species() const { return speciesData; }
			std::size_t electron() const { return electronIndex; }
			std::vector<std::size_t> const &ions() const { return ionIndices; }

			/**
			 * THE UNKNOWNS IN FORCE: each ion's N_s( Psi ), in ions()' order,
			 * and omega( Psi ); the electrons' density is quasineutrality's.
			 * Installed by the solver before every residual evaluation.
			 * @throws std::invalid_argument for a wrong count or a null.
			 */
			void setUnknowns( std::vector<std::shared_ptr<Profile const>> ionPrefactors,
			                  std::shared_ptr<Profile const> omega );
			bool hasUnknowns() const { return installed; }
			/// N_s( Psi ) of any species, the electrons' included.
			Profile const &prefactor( std::size_t s ) const;
			Profile const &rotation() const;

			/**
			 * EVERYTHING THE ROWS READ AT A POINT, ungated: phi and each
			 * species' exponent and density, and their derivatives at fixed
			 * ( R, Psi ) in each input -- by the implicit step through (97):
			 *
			 *   dy = ( 1/D ) Sum_t Z_t n_t [ dN_t/N_t + ( 2 m_t omega h domega
			 *        + m_t omega^2 dh )/T_t - A_t dT_t/T_t ],   D = Sum_t Z_t^2 n_t/T_t,
			 *
			 * y = e phi, h = ( R^2 - R_0^2 )/2 -- and their total derivatives
			 * in Psi at fixed R and in R at fixed Psi. N's derivatives are per
			 * ion, the electrons' share chained through N_e.
			 */
			struct PointReading
			{
				std::size_t count = 0;
				/// e phi, J, and its derivatives.
				double y = 0.0, dYdPsi = 0.0, dYdR = 0.0, dYdOmega = 0.0, dYdW = 0.0;
				std::array<double, maxSpecies> dYdN{}, dYdT{};
				std::array<double, maxSpecies> a{}, n{}, dAdPsi{}, dAdR{}, dAdOmega{}, dAdW{};
				/// dA_t/dN_i (value), [ t ][ i ], i a species index (ions only).
				std::array<std::array<double, maxSpecies>, maxSpecies> dAdN{};
				/// dA_t/dT_r (value), [ t ][ r ].
				std::array<std::array<double, maxSpecies>, maxSpecies> dAdT{};
			};
			void read( double radius, double psiNormalised, PointReading &out ) const;

			/**
			 * A DIRECTION OF A READING'S INPUTS AT ONE POINT: each ion's dN and
			 * dN/dPsi (by species index; the electrons' follow by
			 * quasineutrality and are ignored here), omega's, W's ( W =
			 * R_0^2/2, the gauge's) and each species' temperature's value and
			 * Psi-slope, and the point's own dR.
			 */
			struct ReadingDirection
			{
				std::array<double, maxSpecies> dN{}, dNPrime{}, dT{}, dTPrime{};
				double dOmega = 0.0, dOmegaPrime = 0.0, dW = 0.0, dWPrime = 0.0, dR = 0.0;
			};

			/// The reading's derivatives along a ReadingDirection: phi's and each
			/// exponent's value (read()'s first derivatives contracted), and the
			/// SECOND derivatives -- of y_Psi and y_R, and of each A_Psi and A_R.
			struct SecondReading
			{
				double dY = 0.0, dYPsi = 0.0, dYR = 0.0;
				std::array<double, maxSpecies> dA{}, dAPsi{}, dAR{};
			};

			/**
			 * read()'s y_Psi, y_R, A_Psi and A_R DIFFERENTIATED ALONG @a direction
			 * (route A's dphi_j/dx and dn_j/dx responses): those are explicit in
			 * the inputs and in y, so they are carried forward in a tangent
			 * from the inputs moved and y moved by its own first derivative,
			 * dy -- the implicit step's -- and never through the root find.
			 */
			void readSecond( double radius, double psiNormalised, ReadingDirection const &direction,
			                 SecondReading &out ) const;

			/// phi at ( R, psi ), V, psi physical.
			double potentialVolts( double radius, double psi ) const;
			/// n_s at ( R, z ) for the total flux psi, m^-3; no support gate.
			double density( std::size_t s, double radius, double z, double psi ) const;

			/**
			 * dF/d( UNKNOWN PROFILE ) at a point, the support's gate NOT
			 * applied, scaled and over the span as f() is: two an ion, ions()'
			 * order, its N's value then slope, into @a dN; omega's value and
			 * slope into @a dOmega. By RotatingSource::profileDerivatives(),
			 * the electrons' density chained to the ions'.
			 */
			void unknownDerivatives( double radius, double z, double psi, double *dN, double *dOmega ) const;

			/// The same of dFdPsi(), to the curvatures: three an ion, and three
			/// of omega -- what a reaction-following tau's face term reads.
			void unknownDerivativesOfDFdPsi( double radius, double z, double psi, double *dN, double *dOmega ) const;

			/// Each distinct temperature table: the inputs the rows and F read
			/// beside the unknowns.
			void profileTables( std::vector<SplineProfile const *> &out ) const override;

		private:
			std::vector<ContentSpecies> speciesData;
			std::size_t electronIndex = 0;
			std::vector<std::size_t> ionIndices;
			std::vector<std::shared_ptr<Profile const>> prefactors;
			std::shared_ptr<Profile const> omegaProfile;
			bool installed = false;
			double span() const { return normalisation() - boundaryNormalisation(); }
	};
}

#endif // MEQ_CONTENTSOURCE_HPP
