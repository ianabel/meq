#ifndef MEQ_SESSION_INPUT_HPP
#define MEQ_SESSION_INPUT_HPP

/*
 * WHAT A TRANSPORT CODE HANDS A SESSION -- meq::Run::resolve()'s input
 * (MANTA-EQUILIBRIUM-PLAN.md section 4.1, and section 8.5.9).
 *
 * THE CONTENT IS, PER SPECIES, A NUMERICAL PART f_s PLUS A SUM OF ANALYTIC
 * MAXWELLIANS (the user's DM3, 2026-11-21): each Maxwellian given by its own
 * parameters on the surfaces -- its content (or density) and temperature --
 * and f_s on the surfaces in the invariants ( E, mu ), gffp's cellwise
 * polynomials. AN ISOTROPIC CASE IS THIS INTERFACE WITH f_s = 0 and one
 * Maxwellian a species, not a separate one. An f_s, or more than one
 * Maxwellian, is read beside `held` alone (ANISOTROPY-PLAN.md AN-7), where phi
 * and omega are given; meq::Run::resolve() refuses it elsewhere by name.
 *
 * ROUTE A (the user's, 2026-11-29): MEQ runs the line solve and only MEQ
 * computes phi, so no potential is handed over. A content-driven session
 * states each ion's content and the angular momentum, each as its MOMENTS
 * against MEQ's face-knot basis (meq::ContentBasis), and the temperatures;
 * omega, each ion's midplane density and the electrons' are MEQ's unknowns,
 * and the electrons' content is an output.
 *
 * EVERY PART OF IT IS ON THE BAND, the whole plasma, psi_N in [ 0, 1 ] from
 * the electrode's label to the limiter's, as MaNTA solves (MIRROR-BAND-PLAN.md
 * MB-0): nothing crosses a gap to the labels, because there is none. So each
 * part is a meq::BandProfile, per component of a per-surface block
 * (MANTA-COUPLING.md section 3), and the temperatures become band tables by
 * the slots of meq::bandSlotIsPositive(), a density or a temperature refused
 * where it is not positive. A content's moments are held by the rows on the
 * band, and each unknown is read on it and nowhere else.
 *
 * `profiles` and `bandProfiles` are the routes every front end already has --
 * tables by the slot they replace, on [ 0, 1 ] and on the band -- and a
 * resolve reads all three; a slot stated twice is refused.
 *
 * ONE AGGREGATE, SO THAT WHAT IT CARRIES CAN GROW AND NO SIGNATURE CHANGES:
 * f( P_phi, E, mu ), AN-7's second step, joins as a member the same way.
 *
 * MFEM-FREE, as Profiles.hpp and BandTable.hpp are.
 */

#include <cstddef>
#include <initializer_list>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "BandTable.hpp"
#include "Profiles.hpp"

namespace meq
{
	/// ONE ANALYTIC MAXWELLIAN OF A SPECIES, by its parameters on the band,
	/// each a meq::BandProfile of width one. A profile with no knots is not
	/// stated: the neutralising species' density, which quasineutrality
	/// gives, and the rotation of a species that does not drift.
	///
	/// ITS AMOUNT IS STATED ONE OF TWO WAYS, never both: by its CONTENT, as
	/// MaNTA hands it (the content-driven solve, MANTA-EQUILIBRIUM-PLAN.md
	/// section 8.5), or by its density on the gauge curve, as the tables a
	/// loose loop and MEQ's own tests hand over.
	struct AnalyticMaxwellian
	{
		/// THE CONTENT'S MOMENTS, b_j = int l_j Ntilde dx over MaNTA's x in
		/// [ 0, 1 ], Ntilde = V' < n_s > particles per unit x, against MEQ's
		/// face-knot Hermite basis (meq::ContentBasis) in BandProfile's
		/// layout: x the knots in psi_N (MaNTA's faces, 0 to 1, the whole plasma),
		/// value[ i ] the moment against knot i's value function and
		/// derivative[ i ] against its slope function (unit psi_N-slope at
		/// the knot). An ion's only: the electrons' content is MEQ's output.
		BandProfile content;
		/// The density, m^-3, as the species' Density slot reads it: on the
		/// gauge curve, R = ReferenceRadius.
		BandProfile density;
		/// The temperature, J, values and psi_N-slopes at the knots. In a
		/// content-driven session every ion states the same one, T_i.
		BandProfile temperature;
		/// The rigid rotation omega, rad/s: the drift omega R. Refused in a
		/// content-driven session, where omega is MEQ's unknown.
		BandProfile rotation;
	};

	/**
	 * THE NUMERICAL PART OF A SPECIES' DISTRIBUTION, f_s( psi_N, E, mu ), AS
	 * gffp HOLDS IT: gffp is an HDG code, so on each surface f_s is a
	 * polynomial on each cell of its ( E, mu ) mesh. A surface at every node of
	 * HeldFields' transport cells, one after another in each array, and every
	 * surface of as many cells. meq::DistributionSurface has the meaning of each
	 * entry. Empty is f_s = 0.
	 */
	struct NumericalDistribution
	{
		/// The degree on each cell, in each of its two coordinates, f_s's and
		/// its slope's.
		int degree = 0;
		/// One a cell: non-zero where its lower edge stands for v_par = 0 and
		/// not for the end of f_s (DistributionCell::openBelow).
		std::vector<int> openBelow;
		/// Six a cell, in meq::DistributionCell's order: mu at the low and the
		/// high side, J/T; E on the lower edge at each, then on the upper, J.
		std::vector<double> cells;
		/// f_s, s^3/m^6, and df_s/dpsi_N at fixed ( E, mu ), the mesh's own
		/// motion with psi_N included: ( degree + 1 )^2 a cell each.
		std::vector<double> values;
		std::vector<double> slopes;
		/// T, J, one a surface: f_s and its slope are the arrays times
		/// exp( -E/T ). Empty is no factor.
		std::vector<double> temperature;

		bool empty() const
		{
			return values.empty();
		}
	};

	/**
	 * WHAT A HELD PLASMA IS GIVEN BESIDE ITS DISTRIBUTIONS (ANISOTROPY-PLAN.md
	 * AN-7), all of it on the nodes of MaNTA's own discontinuous grid
	 * (meq::TransportCells), values and psi_N-slopes. STATED, IT IS THE MODE:
	 * the source is then the pressure of the species' f_s and Maxwellians
	 * (meq::DistributionPressure), each Maxwellian by its density where phi = 0
	 * at R = R_0 and its temperature, on the same nodes. phi and omega are
	 * given and not found, so nothing here is made neutral and no content is
	 * asked for: both are read off the answer. Empty is no held plasma.
	 */
	struct HeldFields
	{
		/// The transport cells: the faces in psi_N, from 0 to 1, and MaNTA's k.
		std::vector<double> faces;
		int degree = 0;
		/// phi, V, and dphi/dpsi_N at fixed z: at every node a block of its
		/// values at `width` uniform z from `low` to `high`, m, which hold the
		/// box (meq::potentialOnHeights() makes them from a line's own nodes).
		double low = 0.0;
		double high = 0.0;
		BandProfile potential;
		/// omega, rad/s, and R_0, m: the midplane radius the potential energy
		/// is measured from.
		BandProfile rotation;
		BandProfile midplaneRadius;
		/// THE PRESSURE'S TABLE, where a species has cells: its nodes in B and
		/// in the potential energy, a transport cell, and how far either may
		/// move from the state the solve starts at
		/// (DistributionPressure::ranges()).
		std::size_t fieldNodes = 17;
		std::size_t potentialNodes = 9;
		double margin = 0.2;

		bool empty() const
		{
			return faces.empty();
		}
	};

	/// A SPECIES' CONTENT: f_s plus the sum of its Maxwellians.
	struct SpeciesContent
	{
		std::vector<AnalyticMaxwellian> maxwellians;
		NumericalDistribution numerical;
	};

	struct SessionInput
	{
		/// Nothing replaced: a resolve at the tables the run holds.
		SessionInput() = default;

		/// Tables alone, as a caller holding them writes them:
		/// `run.resolve( tables )` and `run.resolve( { { "Omega", table } } )`.
		SessionInput( ProfileTables tables )
			: profiles( std::move( tables ) )
		{
		}
		SessionInput( std::initializer_list<ProfileTables::value_type> tables )
			: profiles( tables )
		{
		}

		/// Tables by the slot they replace, on [ 0, 1 ], as
		/// meq::RunOptions::profiles: the rest stand as they were.
		ProfileTables profiles;

		/// Tables by slot on the band, extended to the labels by the run, as
		/// meq::RunOptions::bandProfiles.
		BandProfiles bandProfiles;

		/// Each species' content, by its [[source.species]] Name.
		std::map<std::string, SpeciesContent> species;

		/// THE ANGULAR MOMENTUM'S MOMENTS, b_j = int l_j Ltilde dx, Ltilde =
		/// omega Sum_s m_s V' < n_s R^2 > per unit x, kg m^2/s, in the
		/// contents' layout and on their knots. Stated with the contents.
		BandProfile angularMomentum;

		/// THE HELD PLASMA'S FIELDS, stated with every species' distribution and
		/// with no table, content or angular momentum.
		HeldFields held;

		/// CONSECUTIVE CRAWLS AFTER WHICH THIS RESOLVE GIVES UP
		/// (GradShafranovSolver::setStallLimit(): a crawl is a step damped
		/// below 1/64 of the Newton step), beside a box, whose solves
		/// otherwise run a crawl on. Zero runs it on. A caller that would
		/// reject a crawling answer anyway -- meq.manta's continuation --
		/// stops the resolve at the crawl rather than waiting it out.
		int stallLimit = 0;

		/// HOLD THE WARM SNAPSHOT, NOT SOLVE FROM IT (meq::Run::hold()): the
		/// resolve reinstates the warm snapshot as the run's state, with no
		/// Newton step, these inputs being the ones it answers (its
		/// inputFingerprint); refused otherwise, and refused without a warm
		/// snapshot.
		bool hold = false;
	};
}

#endif // MEQ_SESSION_INPUT_HPP
