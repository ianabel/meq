#ifndef MEQ_SESSION_INPUT_HPP
#define MEQ_SESSION_INPUT_HPP

/*
 * WHAT A TRANSPORT CODE HANDS A SESSION -- meq::Run::resolve()'s input
 * (MANTA-EQUILIBRIUM-PLAN.md section 4.1, and section 8.3, DM3).
 *
 * THE CONTENT IS, PER SPECIES, A NUMERICAL PART f_s PLUS A SUM OF ANALYTIC
 * MAXWELLIANS (the user's DM3, 2026-11-21): each Maxwellian given by its own
 * parameters on the surfaces -- density, temperature, and the rotation where
 * it applies -- and f_s on the surfaces in the invariants ( E, mu )
 * (ANISOTROPY-PLAN.md AN-7). AN ISOTROPIC CASE IS THIS INTERFACE WITH f_s = 0
 * and one Maxwellian a species, not a separate one; it is the only case MEQ's
 * source reads today, and meq::Run::resolve() refuses the rest by name until
 * it does.
 *
 * `profiles` beside it is the route every front end already has -- tables by
 * the slot they replace -- and a resolve reads both: the species' Maxwellians
 * become the slots they state (species.<Name>.Density, .Temperature, and
 * Omega from the rotation), and a slot stated twice is refused.
 *
 * ONE AGGREGATE, SO THAT WHAT IT CARRIES CAN GROW AND NO SIGNATURE CHANGES:
 * the potential along each line, phi( l ), that MaNTA's line solve finds
 * (DM3), joins as a member once its parametrisation on MEQ's moving geometry
 * is decided (DM6), and f( P_phi, E, mu ), AN-7's second step, the same way.
 *
 * MFEM-FREE, as Profiles.hpp is.
 */

#include <cstddef>
#include <initializer_list>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "Profiles.hpp"

namespace meq
{
	/// ONE ANALYTIC MAXWELLIAN OF A SPECIES, by its parameters on the
	/// surfaces, each a table in its own abscissa. A table with no knots is
	/// not stated: the neutralising species' density, which quasineutrality
	/// gives, and the rotation of a species that does not drift.
	struct AnalyticMaxwellian
	{
		/// The density, m^-3, as the species' Density slot reads it: on the
		/// gauge curve, R = ReferenceRadius.
		ProfileTable density;
		/// The temperature, J.
		ProfileTable temperature;
		/// The rigid rotation omega, rad/s: the drift omega R.
		ProfileTable rotation;
	};

	/// THE NUMERICAL PART OF A SPECIES' DISTRIBUTION, f_s( psi, E, mu ) on a
	/// tensor grid (ANISOTROPY-PLAN.md AN-7). Empty is f_s = 0.
	struct NumericalDistribution
	{
		/// The surfaces' label, and the surfaces, ascending.
		ProfileAbscissa abscissa = ProfileAbscissa::PsiN;
		std::vector<double> surfaces;
		/// The energy, J, and the magnetic moment, J/T, ascending.
		std::vector<double> energy;
		std::vector<double> magneticMoment;
		/// f_s at ( surface, energy, magnetic moment ), the last fastest.
		std::vector<double> values;

		bool empty() const
		{
			return values.empty();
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

		/// Tables by the slot they replace, as meq::RunOptions::profiles: the
		/// rest stand as they were.
		ProfileTables profiles;

		/// Each species' content, by its [[source.species]] Name.
		std::map<std::string, SpeciesContent> species;
	};
}

#endif // MEQ_SESSION_INPUT_HPP
