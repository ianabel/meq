#ifndef MEQ_SESSION_INPUT_HPP
#define MEQ_SESSION_INPUT_HPP

/*
 * WHAT A TRANSPORT CODE HANDS A SESSION -- meq::Run::resolve()'s input
 * (MANTA-EQUILIBRIUM-PLAN.md section 4.1, and section 8.3, DM3 and DM6).
 *
 * THE CONTENT IS, PER SPECIES, A NUMERICAL PART f_s PLUS A SUM OF ANALYTIC
 * MAXWELLIANS (the user's DM3, 2026-11-21): each Maxwellian given by its own
 * parameters on the surfaces -- its content (or density), temperature, and
 * the rotation where it applies -- and f_s on the surfaces in the invariants
 * ( E, mu ), gffp's cellwise polynomials (ANISOTROPY-PLAN.md AN-7); beside them the potential along each line,
 * phi( psi_N, s ), that MaNTA's line solve finds (DM3, DM6). AN ISOTROPIC CASE
 * IS THIS INTERFACE WITH f_s = 0 and one Maxwellian a species, not a separate
 * one; it is the only case MEQ's source reads today, and meq::Run::resolve()
 * refuses the rest by name until it does.
 *
 * EVERY PART OF IT IS ON THE BAND psi_N in [ alpha, 1 - alpha ], as MaNTA
 * solves, and crosses to the labels by MC-3's one linear map, per component of
 * a per-surface block (meq::BandEdgeExtension; MANTA-COUPLING.md section 3): a
 * Maxwellian's density vanishing, its temperature and rotation held, f_s
 * vanishing with the density it carries ("species.<Name>.Distribution"), phi
 * held ("Potential"). So each part is a meq::BandProfile, and the content
 * becomes band tables by the slots of meq::bandEdgeKindOfSlot().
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
		/// V' < n_s > = dN_s/dpsi_N, particles per unit psi_N: V' = dV/dpsi_N,
		/// dV/dpsi = 2 pi int dl/B for psi per radian, < . > the flux-tube
		/// average between the throats with weight dl/B (dl_p/B_p where
		/// g != 0). MaNTA's V' < n_s > per unit of its label x is this times
		/// 1 - 2 alpha.
		BandProfile content;
		/// The density, m^-3, as the species' Density slot reads it: on the
		/// gauge curve, R = ReferenceRadius.
		BandProfile density;
		/// The temperature, J.
		BandProfile temperature;
		/// The rigid rotation omega, rad/s: the drift omega R.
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

	/// THE POTENTIAL ALONG EACH LINE, phi( psi_N, s ) (DM6): s each half's
	/// normalised arc length on [ -1, 1 ], 0 the midplane and -+1 the throats,
	/// at `s`, and on the band a block of s.size() a surface. Empty: none
	/// handed over.
	struct LinePotential
	{
		std::vector<double> s;
		BandProfile values;

		bool empty() const
		{
			return values.x.empty();
		}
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

		/// phi( psi_N, s ) along each line.
		LinePotential potential;
	};
}

#endif // MEQ_SESSION_INPUT_HPP
