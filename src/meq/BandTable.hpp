#ifndef MEQ_BANDTABLE_HPP
#define MEQ_BANDTABLE_HPP

/*
 * A MIRROR'S BAND TABLES: PROFILES ON THE WHOLE PLASMA, psi_N IN [ 0, 1 ].
 * MIRROR-BAND-PLAN.md MB-0; PYTHON-PLAN.md PY-6; MANTA-COUPLING.md section 3.
 *
 * A box mirror has no magnetic axis and no X-point to stand off from, so the
 * band a transport code solves on IS the plasma: from the inner label
 * psi_inner, the electrode's field line, psi_N = 0, to the outer label
 * psi_bnd, the limiter's, psi_N = 1. A band table is a profile on knots that
 * span exactly that, its first knot 0 and its last 1 to
 * bandEdgeAbscissaTolerance, and the source reads it as it is: NOTHING IS
 * INVENTED BETWEEN A BAND EDGE AND A LABEL, because there is no gap.
 *
 * F, with the densities and the pressure, therefore JUMPS AT EACH LABEL
 * wherever the transport code's boundary values are not zero: inside the
 * plasma F is the profiles', outside it is zero. The exact cut rule
 * integrates that jump and the Jacobian carries its edge terms
 * (EDGE-NEWTON-PLAN.md section 1.9); its cost is order, psi_h at
 * min( k + 1, j + 1.5 ) with j = 0 (MIRROR-BAND-PLAN.md MB-1).
 *
 * A DENSITY OR A TEMPERATURE IS NEVER NEGATIVE, AND NEVER ZERO, ON THE BAND:
 * bandTable() refuses one whose Hermite cubic reaches zero anywhere on it,
 * at a knot or between two (the exact minimum of each piece,
 * hermiteMinimum()). omega's sign is a direction and is free.
 *
 * THE SOURCE NEVER READS A BAND TABLE OUTSIDE THE BAND: its profile is a
 * meq::BandSplineProfile (Profiles.hpp), which reads a point beyond an end
 * at that end and counts it, so a reader that skips the support's gate shows
 * in a test rather than reading a continuation nobody gave.
 *
 * A PER-SURFACE BLOCK (the user's decision DM3): each knot carries `width`
 * components, row-major, so a distribution f_s on a fixed ( E, mu ) grid is
 * a band profile of the grid's width. No source reads one yet.
 *
 * MFEM-FREE: plain doubles in and out.
 */

#include <cstddef>
#include <map>
#include <string>
#include <vector>

#include "Profiles.hpp"

namespace meq
{
	/// How far a band's first and last knots may sit from 0 and 1: a front
	/// end computes psi_N from its own grid in floating point, so the ends
	/// are equal to rounding and no further.
	inline constexpr double bandEdgeAbscissaTolerance = 1.0e-12;

	/**
	 * A PROFILE ON KNOTS IN psi_N, `width` components to a knot, the band
	 * [ 0, 1 ]. value[ i width + c ] and derivative[ i width + c ] are
	 * component c at knot i, the derivative in psi_N.
	 */
	struct BandProfile
	{
		std::vector<double> x;
		std::size_t width = 1;
		std::vector<double> value;
		std::vector<double> derivative;

		std::size_t size() const { return x.size(); }

		/// @throws std::invalid_argument for a width of zero, fewer than two
		///         knots, arrays of the wrong length, a non-finite entry, or
		///         abscissae not strictly increasing; @a who names the caller.
		void check( char const *who ) const;
	};

	/// Band tables by the slot they fill, as meq::ProfileTables are.
	using BandProfiles = std::map<std::string, BandProfile>;

	/**
	 * THE SLOTS A BAND TABLE FILLS. Per species, a sum of analytic
	 * Maxwellians and a numerical part f_s (the user's decisions of 2026-11-13
	 * and 2026-11-21); MEQ computes phi itself (route A), so no potential
	 * crosses:
	 *
	 *   "species.<Name>.Density"       positive: a Maxwellian's density
	 *   "species.<Name>.Temperature"   positive: its temperature
	 *   "Omega"                        sign free: its rotation drift
	 *   "species.<Name>.Distribution"  positive: f_s on a fixed ( E, mu )
	 *                                  grid, a block of the grid's width
	 *
	 * Returns whether the slot's profile must be positive on the band.
	 * @throws std::invalid_argument for any other slot, naming it: GGPrime
	 *         has no band (a mirror's g is zero).
	 */
	bool bandSlotIsPositive( std::string const &slot );

	/// Whether a source reads the slot today: the isotropic Maxwellians'
	/// density, temperature and rotation, and not yet f_s.
	bool bandSlotIsRead( std::string const &slot );

	/// The least value of the Hermite cubic through ( x0, f0, d0 ) and
	/// ( x1, f1, d1 ) on [ x0, x1 ], exactly: at an end, or where its slope
	/// vanishes inside.
	double hermiteMinimum( double x0, double f0, double d0, double x1, double f1, double d1 );

	/// THE LEAST VALUE OF A BAND PROFILE on [ x.front(), x.back() ], over
	/// every component's every Hermite piece, exactly, and where it is.
	struct BandMinimum
	{
		double value = 0.0;
		double at = 0.0;
		std::size_t component = 0;
	};
	BandMinimum bandProfileMinimum( BandProfile const &band );

	/**
	 * A BAND TABLE AS THE SOURCE READS IT: @a band, whose first knot is 0
	 * and last 1 to bandEdgeAbscissaTolerance, as a meq::ProfileTable in
	 * psi_N, the ends set to 0 and 1 exactly, width one, marked as a band's
	 * (ProfileTable::band) so that the source never reads it beyond the
	 * band.
	 * @throws std::invalid_argument as BandProfile::check() does, for a
	 *         width other than one, for ends away from 0 and 1, naming both,
	 *         and for a slot bandSlotIsPositive() names whose cubic reaches
	 *         zero or below anywhere on the band, naming the least value and
	 *         where it is.
	 */
	ProfileTable bandTable( BandProfile const &band, std::string const &slot );
}

#endif // MEQ_BANDTABLE_HPP
