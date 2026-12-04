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
 * polynomials (ANISOTROPY-PLAN.md AN-7). AN ISOTROPIC CASE IS THIS INTERFACE
 * WITH f_s = 0 and one Maxwellian a species, not a separate one; it is the
 * only case MEQ's source reads today, and meq::Run::resolve() refuses the
 * rest by name until it does.
 *
 * ROUTE A (the user's, 2026-11-29): MEQ runs the line solve and only MEQ
 * computes phi, so no potential is handed over. A content-driven session
 * states each ion's content and the angular momentum, each as its MOMENTS
 * against MEQ's face-knot basis (meq::ContentBasis), and the temperatures;
 * omega, each ion's midplane density and the electrons' are MEQ's unknowns,
 * and the electrons' content is an output.
 *
 * EVERY PART OF IT IS ON THE BAND psi_N in [ alpha, 1 - alpha ], as MaNTA
 * solves, and crosses to the labels by MC-3's one linear map, per component of
 * a per-surface block (meq::BandEdgeExtension; MANTA-COUPLING.md section 3): a
 * Maxwellian's density vanishing, its temperature and rotation held, f_s
 * vanishing with the density it carries ("species.<Name>.Distribution"). So
 * each part is a meq::BandProfile, and the temperatures become band tables by
 * the slots of meq::bandEdgeKindOfSlot(). A content's moments cross no map:
 * the rows hold them on the band, and beyond it each unknown is its basis's
 * extension.
 *
 * `profiles` and `bandProfiles` are the routes every front end already has --
 * tables by the slot they replace, on [ 0, 1 ] and on the band -- and a
 * resolve reads all three; a slot stated twice is refused.
 *
 * ONE AGGREGATE, SO THAT WHAT IT CARRIES CAN GROW AND NO SIGNATURE CHANGES:
 * f( P_phi, E, mu ), AN-7's second step, joins as a member the same way.
 *
 * MFEM-FREE, as Profiles.hpp and BandEdge.hpp are.
 */

#include <cstddef>
#include <initializer_list>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "BandEdge.hpp"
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
		/// layout: x the knots in psi_N (MaNTA's faces, alpha to 1 - alpha),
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
	 * gffp HOLDS IT (MEQ's reply to MaNTA, section 2.4): gffp is an HDG code,
	 * so on each surface f_s is a polynomial on each cell of its ( E, mu )
	 * mesh, whose boundary includes v_par = 0. MEQ integrates each cell
	 * exactly in v_par, split where a point's turning surface
	 * E = mu |B| + Z_s e phi crosses it, which away from the chart's
	 * reference point it does (ANISOTROPY-PLAN.md AN-7).
	 *
	 * FIXED FOR A SESSION: the cell count, the connectivity, the degree and
	 * the basis. PER CALL, each a block a surface on the band: each cell's
	 * geometry and its coefficients, with the psi_N-derivative at fixed
	 * ( E, mu ), the mesh's own motion with psi included. Empty is f_s = 0.
	 */
	struct NumericalDistribution
	{
		/// The cells of the ( E, mu ) mesh.
		std::size_t cellCount = 0;
		/// Each cell's vertices, cell-major, as indices into the geometry's
		/// vertex list.
		std::vector<std::size_t> connectivity;
		/// The polynomial degree on each cell, and the basis by name: what
		/// the coefficients are coefficients of.
		int degree = 0;
		std::string basis;
		/// Each surface's mesh geometry: the vertices' ( E, mu ), J and J/T,
		/// and whatever represents a curved edge such as the loss boundary,
		/// as gffp states it; a block a surface.
		BandProfile geometry;
		/// Each surface's coefficients, cell-major, and their
		/// psi_N-derivatives; a block a surface.
		BandProfile values;

		bool empty() const
		{
			return values.x.empty();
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
