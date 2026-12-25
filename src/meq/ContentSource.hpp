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
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "BandTable.hpp"
#include "LabelExtension.hpp"
#include "Profiles.hpp"
#include "RotatingSource.hpp"
#include "Source.hpp"

namespace meq
{
	/// The elementary charge, C: Z_s e phi is species s's potential energy
	/// in J for phi in V. Exact since the 2019 SI redefinition.
	inline constexpr double elementaryCharge = 1.602176634e-19;

	/**
	 * THE FIT'S SPACE (ContentSystem): W_t and V_t are fit in the face-knot
	 * basis's own space, the Hermite cubics on the band's knots with each knot
	 * interval split into this many equal parts, so the fit refines with the
	 * knots, and a W whose second derivative jumps at a knot -- a table's, or
	 * omega's -- is a W the space resolves. A parameter, tested off its
	 * default (ContentSourceTests' theFitConvergesAsTheKnotsRefine).
	 */
	inline constexpr int contentFitRefinementDefault = 1;
	/// The fit's piece degree in Psi: the Hermite cubic's.
	inline constexpr int contentFitDegree = 3;

	/**
	 * THE MOMENTS' RULE AT A TARGET (GradShafranovSolver::momentPoints(),
	 * MEASUREMENTS.md M-664). The moments are read on strips between the
	 * fit's knots, each knot placed by meq::CutRule with a curved interface,
	 * and their error is held to contentMomentShare of [accuracy] Target,
	 * relative to the largest moment, as the cut rule's quadrature is
	 * (cutQuadratureShare). Two parameters follow the target:
	 *
	 * THE BASE ORDER q, of the whole parts' rule and of the cut parts'
	 * pieces (the user's rule, 2026-12-09): 8 at meq::defaultAccuracyTarget,
	 * 6 at every looser target, and below the default one order more for
	 * each 0.75 decade, the rows' error falling 1.5 decades for two orders
	 * on the proxy (GF1, 25 knots, k = 3: 2.7e-5 at q = 4, 1.35e-7 at 6,
	 * 2.8e-8 at 8), up to contentMomentRuleCap, MFEM's last tabulated
	 * triangle rule (above it MFEM falls back to Grundmann-Moller, whose
	 * negative weights lose accuracy). Order 6 is the floor because below it
	 * the rows' Jacobian is no longer exact (9.6e-7 at q = 3 and 4 against
	 * 3e-9 from 6 up). [discretisation] ContentMomentOrder replaces it, and a
	 * MaNTA session (meq.manta) gives 6 unless configured otherwise.
	 *
	 * THE INTERFACE ORDER m. The chord (m = 1) misses by 1.6e-5 at base
	 * order 8 and 2.4e-6 still at 12 and 16, which is M-635's failure on the label lines (CLAUDE_DECLINED.md,
	 * the strips cut by the linear interpolant), so m is 2 at least; m = 2
	 * takes it below 2.8e-8, a factor of 1.8e-3 or less, and m is one more
	 * for each such factor the share asks below the chord's error.
	 */
	inline constexpr double contentMomentShare = 0.1;
	/// The base order at meq::defaultAccuracyTarget, and at every looser one.
	inline constexpr int contentMomentOrderAtDefault = 8;
	inline constexpr int contentMomentOrderLoose = 6;
	/// Decades of the rows' error each base order buys below the default (M-664).
	inline constexpr double contentMomentDecadesPerOrder = 0.75;
	/// The chord's error, and what each interface order more multiplies it by (M-664).
	inline constexpr double contentChordError = 1.6e-5;
	inline constexpr double contentInterfaceFactor = 1.8e-3;
	/// MFEM's last tabulated triangle rule.
	inline constexpr int contentMomentRuleCap = 25;
	/**
	 * THE LOWEST ORDER A SESSION'S RESOLVES READ ON A KNOT INTERVAL
	 * (GradShafranovSolver::MomentOrderSelection): each interval runs here
	 * or at the order the run asks, whichever keeps what its quadrature
	 * delivers within contentMomentShare of the target. Below 6 the rows'
	 * Jacobian is no longer exact (9.6e-7 at 3), which GF1's coupled runs at
	 * 3 took in the same Newton steps.
	 */
	inline constexpr int contentMomentFloor = 3;

	/**
	 * WHICH INTERVALS A SELECTION RAISES FROM THE FLOOR TO THE ORDER ASKED
	 * (GradShafranovSolver::MomentOrderSelection). @a floorMoves[ j ] and
	 * @a topMoves[ j ] are interval j's moves of the delivered profiles, one
	 * entry each, at the floor and at the order asked; the estimate of a
	 * choice is the largest entry of their sum over the intervals, each at
	 * its order. From every interval at the floor, the greatest gain
	 * ( the largest floor move less the largest top move ) is raised first
	 * while the estimate is above @a budget. Where no choice brings it within
	 * the budget, every interval is raised: a floor is chosen only where
	 * the estimate shows it harmless, and an interval whose order asked
	 * estimates no better than its floor is unresolved against the
	 * reference, which shows nothing.
	 * @throws std::invalid_argument unless both have the same intervals and
	 * entries.
	 */
	struct MomentOrderChoice
	{
		std::vector<bool> raised;
		double estimateAtFloor = 0.0, estimateSelected = 0.0;
	};
	MomentOrderChoice chooseMomentOrders( std::vector<std::vector<double>> const &floorMoves,
	                                      std::vector<std::vector<double>> const &topMoves, double budget );

	/// The moments' base order at @a target. @throws std::invalid_argument
	/// unless target is in ( 0, 1 ).
	int contentMomentOrderFor( double target );
	/// The moments' interface order at @a target: 2 at least.
	/// @throws std::invalid_argument unless target is in ( 0, 1 ).
	int contentMomentInterfaceOrderFor( double target );

	/**
	 * THE FACE-KNOT HERMITE BASIS (the user's Q2, 2026-11-29): one Hermite
	 * cubic interval per MaNTA cell, the knots MaNTA's cell faces in psi_N,
	 * which is MaNTA's x: the band is the whole plasma, so the first knot is
	 * 0, the inner label, and the last 1, the outer (MIRROR-BAND-PLAN.md
	 * MB-0). Two functions a knot, in BandProfile's layout: entry 2i the VALUE
	 * function of knot i (one there, zero at every other knot, zero slope at
	 * every knot), entry 2i + 1 its SLOPE function (zero at every knot, unit
	 * psi_N-slope at knot i and zero slope at the others).
	 *
	 * WHAT MaNTA COMPUTES AGAINST: b_j = int l_j Ntilde dx over its domain,
	 * x in [ 0, 1 ], for each of these l_j as functions of psi_N.
	 *
	 * NOTHING LIES BEYOND THE BAND: a density, omega and every other profile
	 * built on this basis is a meq::BandSplineProfile, read at the band's
	 * edge for a point past it, and the source is zero outside the labels.
	 * The solver reads everything in Psi = 1 - psi_N; basisAt() takes Psi
	 * and gives Psi-derivatives.
	 */
	class ContentBasis
	{
		public:
			/**
			 * @param knots  psi_N, strictly increasing, from 0 to 1 (to
			 *               bandEdgeAbscissaTolerance, then set to them
			 *               exactly), at least two.
			 * @throws std::invalid_argument as BandProfile::check() does, or
			 *         for ends away from 0 and 1.
			 */
			explicit ContentBasis( std::vector<double> knots );

			/// 2 x the knots.
			std::size_t size() const { return 2*knotsPsiN.size(); }
			std::vector<double> const &knots() const { return knotsPsiN; }

			/**
			 * l_k( Psi ), dl_k/dPsi and, with @a curvature, d2l_k/dPsi2 for
			 * each entry k with a share at @a psiNormalised, appended after
			 * clearing; a point past the band reads its edge. The curvature
			 * is the level a source's dF/dpsi reads: l_k's continuous one
			 * under a meq::ContinuousCurvature (meq::curvatureLevelWeights()).
			 */
			void basisAt( double psiNormalised, std::vector<std::size_t> &index,
			              std::vector<double> &value, std::vector<double> &slope,
			              std::vector<double> *curvature = nullptr ) const;

			/**
			 * basisAt() THROUGH A PROFILE READ OFF ONE OF THIS BASIS'S
			 * PROFILES: @a readAs is built on @a table, a profile() of this
			 * basis, and its weights in the basis's entries are appended
			 * after clearing -- d( readAs )/du_k, d( readAs' )/du_k and, with
			 * @a curvature, the curvature level's. On the band, where readAs
			 * reads @a table as it stands, they are basisAt()'s; past a label
			 * where readAs is a meq::LabelExtensionProfile they are the
			 * extension's derivatives in the label's data, chained through
			 * the table's weights there (SMOOTH-LABEL-EXTENSION-PLAN.md SL-3),
			 * whichever profile the unknowns are.
			 */
			void basisThrough( Profile const &readAs, SplineProfile const &table, double psiNormalised,
			                   std::vector<std::size_t> &index, std::vector<double> &value,
			                   std::vector<double> &slope, std::vector<double> *curvature = nullptr ) const;

			/**
			 * ONE PIECE EXTENDED: the Hermite cubic every l_k is on the knot
			 * interval @a piece in Psi (0 the interval from Psi = 0, the outer
			 * label, up; bandIntervals()' order), read at @a psiNormalised
			 * wherever that lies, value and Psi-slope appended after clearing
			 * for each k with a share on that piece. A piece below 0 or past
			 * the last interval is zero: nothing lies beyond the band. On its
			 * own interval it is basisAt()'s value and slope.
			 */
			void pieceAt( double psiNormalised, int piece, std::vector<std::size_t> &index,
			              std::vector<double> &value, std::vector<double> &slope ) const;

			/**
			 * THE JUMP AT A KNOT: the piece above Psi-knot @a knot less the
			 * piece below it, both extended (pieceAt()), at @a psiNormalised.
			 * Every l_k is C^1, so at an inner knot the jump and its slope
			 * vanish; at an end knot it is the edge piece itself, the band's
			 * edge, which the moments' q ~ Psi^2 ( 1 - Psi )^2 carries.
			 */
			void jumpAt( double psiNormalised, int knot, std::vector<std::size_t> &index,
			             std::vector<double> &value, std::vector<double> &slope ) const;

			/// The knots in Psi, ascending: knot j is psi_N's knot n - 1 - j.
			std::vector<double> knotsPsi() const;

			/// Sum_k @a entries_k l_k: a BandSplineProfile in Psi on [ 0, 1 ].
			std::shared_ptr<SplineProfile const> profile( std::vector<double> const &entries ) const;

			/// The least value of Sum_k @a entries_k l_k on the band, exactly
			/// (meq::bandProfileMinimum()), and where it is, in psi_N.
			/// @throws std::invalid_argument for a wrong count.
			BandMinimum minimum( std::vector<double> const &entries ) const;

			/**
			 * MOMENTS OF A PROFILE ON THE BAND, int_band l_j f dpsi_N for every
			 * basis function, f the Hermite cubic through @a profile's values
			 * and psi_N-slopes at the basis's own knots, exact: what MaNTA
			 * hands for a content f per unit psi_N, in BandProfile's layout
			 * (value[ i ] against knot i's value function, derivative[ i ]
			 * against its slope function). x is psi_N, so per unit x they
			 * are the same moments.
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

		private:
			std::vector<double> knotsPsiN;
			/// The knots in Psi, reversed, and the shape their entries make.
			std::vector<Knot> knotsInPsiValue;
			std::shared_ptr<SplineProfile const> shapeValue;
			/// Each Psi-knot entry as ( basis entry, coefficient ) terms.
			std::vector<std::vector<std::pair<std::size_t, double>>> entryMap;
	};

	/// A content-driven Newton iterate whose density is not positive
	/// somewhere on the band: refused, never read (MIRROR-BAND-PLAN.md MB-0).
	/// A line search rejects such a trial as it does any step that leaves
	/// the source's domain.
	class NonPositiveDensityError : public std::invalid_argument
	{
		public:
			using std::invalid_argument::invalid_argument;
	};

	/**
	 * ROUTE A's SUPPORT PAST A LABEL BESIDE THE LABEL EXTENSION: this times
	 * the backstop's width there (meq::Run, extendContentSource()), fixed by
	 * the configuration so that the discrete problem is the same from every
	 * start. The room a zero has before its iterate is refused
	 * (ExtensionBeyondSupportError): a falling N_s ends within the width, so
	 * only a rising one uses it. A margin, not a measured optimum.
	 */
	inline constexpr double contentExtensionHeadroom = 1.5;

	/// A content-driven Newton iterate whose extended density reaches past
	/// the support's range, which the run fixes for the extension's zeros
	/// (ContentSource::setLabelExtension()): refused, as a
	/// density that is not positive is, so a line search rejects the trial.
	class ExtensionBeyondSupportError : public std::invalid_argument
	{
		public:
			using std::invalid_argument::invalid_argument;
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
	 * THE VOLUME IS READ THROUGH WEIGHTS THAT VANISH AT THE LABELS (section
	 * 8.5.3). Per species t, electrons included, the plasma gives two sets of
	 * moments,
	 *
	 *     mu_tm = int q f_m e^{A_t} dV,   nu_tm = int q f_m e^{A_t} R^2 dV,
	 *
	 * q = Psi^2 ( 1 - Psi )^2, f_m the FIT'S BASIS: the face-knot Hermite
	 * cubics on the band's knots, each interval split into the refinement's
	 * equal parts (contentFitRefinementDefault), so q f_m is C^1 in Psi and
	 * vanishes to second order at both labels. dV = 2 pi R dR dz: set 2t is
	 * mu_t and set 2t + 1 nu_t, each momentCount() long. W_t = Sum_n c_n f_n
	 * with Q c = mu_t (Q_mn = int q f_m f_n dPsi) is the shell's weight,
	 * W_t dPsi = int_shell e^{A_t} dV, a q-weighted least-squares fit in a
	 * space that refines with the knots, and V_t likewise from nu_t. The
	 * fit's error at a label is the local one, the knots' power, and not a
	 * global polynomial's, whose end values q leaves unconstrained (MEASUREMENTS.md
	 * M-635). Then, by Gauss on each of the fit's intervals, exactly for those fits,
	 *
	 *     ion s, row j:   int_band l_j N_s W_s dPsi - b_sj,
	 *     omega, row j:   int_band l_j omega Sum_t m_t N_t V_t dPsi - bL_j,
	 *
	 * N_e = -( 1/Z_e ) Sum_i Z_i N_i. The rows are MaNTA's band, the whole
	 * plasma, exactly, so its moments are held exactly in the Galerkin sense
	 * on its own domain.
	 */
	class ContentSystem
	{
		public:
			/**
			 * @param masses, charges  every species, in the source's order;
			 *                exactly one charge negative, the electrons.
			 * @param fitRefinement  the fit's parts per knot interval, at least 1.
			 * @throws std::invalid_argument for a count mismatch, no ion, not
			 *         exactly one negative charge, or a refinement below one.
			 */
			ContentSystem( ContentBasis basis, std::vector<double> masses, std::vector<double> charges,
			               int fitRefinement = contentFitRefinementDefault );

			ContentBasis const &basis() const { return basisValue; }
			/// The fit's basis: the band's knots, each interval split into
			/// the refinement's parts.
			ContentBasis const &fitBasis() const { return fitBasisValue; }
			std::size_t speciesCount() const { return massValues.size(); }
			std::size_t electron() const { return electronIndex; }
			/// The ions' species indices, in order: unknown block b is ions()[ b ].
			std::vector<std::size_t> const &ions() const { return ionIndices; }
			/// Unknown blocks: one an ion, then omega's.
			std::size_t blocks() const { return ionIndices.size() + 1; }
			std::size_t blockSize() const { return basisValue.size(); }
			std::size_t size() const { return blocks()*blockSize(); }
			std::size_t omegaBlock() const { return ionIndices.size(); }

			/// The weights' count, the fit basis's size, and the sets: two a
			/// species.
			std::size_t momentCount() const { return fitBasisValue.size(); }
			std::size_t momentSets() const { return 2*speciesCount(); }
			std::size_t moments() const { return momentSets()*momentCount(); }

			/// q f_m and its Psi-derivative at @a psiNormalised, every m, into
			/// the two arrays of momentCount(): at most four are not zero.
			void momentWeightsAt( double psiNormalised, double *value, double *slope ) const;
			/// The same, only the m with a share at @a psiNormalised (at most
			/// four, the fit's basisAt()'s), their indices in @a index: a
			/// point's moment loops run over these, so a moment costs a point
			/// only where the point meets its support.
			void momentWeightsAt( double psiNormalised, std::vector<std::size_t> &index, std::vector<double> &value,
			                      std::vector<double> &slope ) const;

			/**
			 * WHICH POLYNOMIAL A MOMENT POINT READS (GradShafranovSolver::
			 * momentPoints()' element-and-crossing form): q f_m itself (both
			 * -1), q times the fit's piece @a extended read past its interval
			 * (ContentBasis::pieceAt()), or q times the jump at the fit's
			 * Psi-knot @a jump (ContentBasis::jumpAt()), negated with
			 * @a negate.
			 */
			struct Piece
			{
				int extended = -1;
				int jump = -1;
				bool negate = false;
			};
			/// momentWeightsAt() on @a piece's polynomial.
			void momentWeightsAt( double psiNormalised, Piece piece, std::vector<std::size_t> &index,
			                      std::vector<double> &value, std::vector<double> &slope ) const;
			/// The same into the two arrays of momentCount().
			void momentWeightsAt( double psiNormalised, Piece piece, double *value, double *slope ) const;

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
			/// A tied row's (innerSlopeTie()) is zero.
			std::vector<double> const &rightHandSide() const { return rhs; }

			/**
			 * THE INNER LABEL'S END SLOPES ARE TIED (TODO, M-604; the
			 * user's pick, 2026-12-10): in every block, ions' and omega's,
			 * knot 0's slope is not a free unknown. Its row, the moment of
			 * l_1, is replaced by the not-a-knot condition at knot 1 -- the
			 * cubic's second derivative continuous there, so the first two
			 * intervals are one cubic:
			 *   s_0 = -3( v_0 - v_1 )/h_0 + 3 h_0 ( v_2 - v_1 )/h_1^2
			 *         - h_0 ( 2 s_1 + s_2 )/h_1 - 2 s_1,
			 * h_i the psi_N knot intervals; exact for a cubic. Why: the
			 * moments' weight q vanishes like Psi^2 at the label, so l_1's
			 * moment barely sees s_0, and the rows' Schur complement is
			 * singular along it (M-693). Every value row stays, so each
			 * block's total, Sum_i b_{2i}, is held exactly. With two knots
			 * there is nothing interior to tie to and no row is tied.
			 *
			 * The tie as weights on the block's entries 0 to 5 (v_0, s_0,
			 * v_1, s_1, v_2, s_2): the row reads Sum_e w_e u_e = 0, w_1 = 1.
			 * Empty with two knots.
			 */
			std::vector<double> const &innerSlopeTie() const { return tieWeights; }
			/// @a unknowns (size()) put on every tie: each tied slope set
			/// from its tie's other entries.
			void tie( std::vector<double> &unknowns ) const;
			/// Whether row @a row (of size()) is a tie's.
			bool tiedRow( std::size_t row ) const { return !tieWeights.empty() && row%blockSize() == 1; }
			/// A tie row's natural scale at @a unknowns: the block's largest
			/// value entry over h_0, a slope's; 1 where the values are zero.
			double tieScale( std::size_t block, std::vector<double> const &unknowns ) const;

			/// The ions' N_s( Psi ) and omega( Psi ) from the unknowns.
			std::shared_ptr<SplineProfile const> prefactor( std::size_t block, std::vector<double> const &unknowns ) const;
			std::shared_ptr<SplineProfile const> rotation( std::vector<double> const &unknowns ) const;

			/**
			 * EVERY DENSITY POSITIVE ON THE BAND at @a unknowns, or a
			 * NonPositiveDensityError naming the ion (@a names by species
			 * index, if given), the least value and where: each ion's N_s
			 * exactly (ContentBasis::minimum()), and with them the
			 * electrons' quasineutral N_e. Called before the unknowns are
			 * installed, so a density that is not positive is never read.
			 * Not threaded: a few dozen cubics, microseconds, below an
			 * OpenMP region's own cost.
			 */
			void requirePositiveDensities( std::vector<double> const &unknowns,
			                               std::vector<std::string> const &names = {} ) const;

			/// The rows at @a moments (moments() long) and @a unknowns (size()).
			struct Evaluation
			{
				/// The rows less their right-hand side, size().
				std::vector<double> residual;
				/// Every basis function's moment the rows read, size(): the
				/// rows before their right-hand side, a tied row's (l_1's)
				/// included, which the residual replaces by its tie.
				std::vector<double> moments;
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

			/**
			 * PROBE (MEQ_PROBE_L_ROWS, M-604's option (c)): omega's rows become
			 * int_band l_j S ( omega - L_h/lambda ) dPsi, L_h the Hermite cubic
			 * whose moments are the angular momentum's (the band's mass
			 * matrix), lambda = Sum_t m_t N_t V_t, S the largest lambda at the
			 * first evaluation after setMoments(). Off, these are the
			 * production rows. // PROBE
			 */
			static bool probeLRows();
			/// The omega rows' motion for a motion @a dL of the angular
			/// momentum's moments, at the last evaluation's lambda: -dL off
			/// the probe, -S int l_j dL_h/lambda on it. // PROBE
			std::vector<double> angularMomentumRows( std::vector<double> const &dL ) const;

		private:
			ContentBasis basisValue;
			std::vector<double> massValues, chargeValues;
			std::size_t electronIndex = 0;
			std::vector<std::size_t> ionIndices;
			ContentBasis fitBasisValue;
			std::vector<double> rhs;
			std::vector<double> tieWeights;
			/// The band's 1-D rule: each point's Psi, weight, basis entries and
			/// values, and a_m = Sum_n ( Q^-1 )_nm f_n there.
			struct BandPoint
			{
				double psi = 0.0, weight = 0.0;
				std::vector<std::size_t> index;
				std::vector<double> value;
				std::vector<double> fit;
			};
			std::vector<BandPoint> points;
			// PROBE (MEQ_PROBE_L_ROWS): L_h's coefficients, the scale S, the
			// last evaluation's lambda at each band point.
			std::vector<double> probeL;
			mutable double probeScale = 0.0;
			mutable std::vector<double> probeLambda;
			std::vector<double> probeHermite( std::vector<double> const &moments ) const;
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

			/**
			 * THE SMOOTH EXTENSION PAST THE LABELS OF THE UNKNOWN PROFILES
			 * (SMOOTH-LABEL-EXTENSION-PLAN.md SL-3), decided once a resolve and
			 * applied at every setUnknowns() after it: @a sides, one an
			 * unknown profile -- the ions' N_s in ions()' order, then omega's
			 * -- gives the labels it is continued past, [ 0 ] Psi = 0 (the
			 * outer) and [ 1 ] Psi = 1 (the inner). An ion's N_s falls to its
			 * zero (LabelExtensionKind::Density), omega takes its Taylor
			 * continuation (Free); the electrons' N_e is quasineutrality's of
			 * the extended ions, beyond the labels as on the band. The
			 * temperatures are the species' own, extended or not by whoever
			 * built them.
			 *
			 * Every N_s's zero lies inside the support's range
			 * (setPlasmaSupportRange(), set before this): an iterate whose
			 * zero passes it is refused (ExtensionBeyondSupportError).
			 *
			 * @throws std::invalid_argument for a count that is not one an
			 *         unknown profile, or options the extension refuses.
			 */
			void setLabelExtension( LabelExtensionOptions const &options, std::vector<std::array<bool, 2>> sides );
			bool extendsUnknowns() const { return extension.has_value(); }
			/// Unknown profile @a block -- ions()' order, then omega's -- as F
			/// reads it, extended where setLabelExtension() says, and the
			/// band table it is built on (ContentSystem::prefactor(),
			/// rotation()).
			Profile const &unknownProfile( std::size_t block ) const;
			SplineProfile const &unknownTable( std::size_t block ) const;
			/// Whether unknown profile @a block reads its table at
			/// @a psiNormalised as it stands: on the band, or past a label it
			/// is not extended past.
			bool readsTableAt( std::size_t block, double psiNormalised ) const;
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
			struct Extension
			{
				LabelExtensionOptions options;
				std::vector<std::array<bool, 2>> sides;
			};
			std::optional<Extension> extension;
			/// The unknown profiles as F reads them and the tables under
			/// them: the ions' then omega's.
			std::vector<std::shared_ptr<Profile const>> unknownProfiles;
			std::vector<std::shared_ptr<SplineProfile const>> unknownTables;
			double span() const { return normalisation() - boundaryNormalisation(); }
	};
}

#endif // MEQ_CONTENTSOURCE_HPP
