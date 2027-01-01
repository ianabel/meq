#ifndef MEQ_PASSEDDENSITY_HPP
#define MEQ_PASSEDDENSITY_HPP

/*
 * THE DENSITY OF WHAT HAS GOT TO A PLACE FROM THE MIDPLANE. ANISOTROPY-PLAN.md
 * AN-7.
 *
 * f_s( E, mu ) is one function for a whole field line and carries no place. It
 * is zero on what the line does not hold, above the throat's own barrier, but
 * where U + mu B peaks short of the throat a particle held inside the peak has
 * an E that would be allowed again beyond it, where it cannot be. There
 * meq::DistributionPressure, which reads f_s at a point's own ( B, U ), counts
 * it. This counts at each place only what is above U + mu B at every place
 * between it and the midplane (DistributionSurface::moments()'s passed places).
 *
 * THE TABLE. That depends on the line and not on ( B, U ) alone, so it is read
 * once off the lines of a solved state, one at each of the plasma's transport
 * nodes, at places from the first that has a higher one before it
 * outwards, and interpolated: a C^1 cubic in z on each line, and across a
 * transport cell the polynomial through its lines, of asinh( n/d ), d a fixed
 * small share of the cell's largest midplane density, since n falls by decades
 * to the throat. Short of that place nothing is excluded and the density is
 * the pressure's own, to the bit; a Maxwellian stated as one fills the line
 * and is never cut.
 *
 * THE DENSITY ALONE: the pressure the equation is solved on is
 * DistributionPressure's (TODO, *The pressure beyond an interior peak*).
 *
 * MFEM-FREE. The build is threaded over lines, sides, species and places, its
 * bits the same at any count; every read is const and reentrant.
 */

#include <array>
#include <cstddef>
#include <memory>
#include <vector>

#include "DistributionPressure.hpp"

namespace meq
{
	/// A field line: its nodes from one end to the other, the midplane's the
	/// middle one, m and T.
	struct PassedLine
	{
		std::vector<double> radius;
		std::vector<double> z;
		std::vector<double> field;
	};

	class PassedDensity
	{
		public:
			/**
			 * @param pressure the plasma; kept.
			 * @param lines    one at each of its transport nodes, in order, all of
			 *                 one odd count of nodes, nine or more, z increasing.
			 * @param threads  zero is OpenMP's own.
			 * @throws std::invalid_argument for lines that are not those.
			 */
			PassedDensity( std::shared_ptr<DistributionPressure const> pressure, std::vector<PassedLine> const &lines,
			               std::size_t threads = 0 );

			/**
			 * DistributionPressure::density(), of what has got there. Beyond an
			 * interior peak it is the lines' own, a function of psi_N and z alone:
			 * @a radius and @a field are not read, and the slopes in them are zero.
			 */
			DensityReading density( std::size_t index, double psiN, double radius, double z, double field ) const;

			/// Whether @a z on @a psiN is where species @a index has a higher place
			/// before it.
			bool beyondPeak( std::size_t index, double psiN, double z ) const;

		private:
			/// One line's knots on one side, outwards: | z - z_mid |, and
			/// asinh( n/d ) with its slope.
			struct Side
			{
				std::vector<double> distance, value, slope;
			};
			/// A species on one side of a transport cell: none without lines.
			struct Cell
			{
				/// The distance the table starts from.
				double start = 0.0;
				double scale = 0.0;
				std::vector<Side> lines;
			};

			/// The table that serves a place, or null.
			Cell const *serving( std::size_t index, double psiN, double z ) const;

			std::shared_ptr<DistributionPressure const> plasma;
			/// By transport cell, species and side, the lower one first.
			std::vector<Cell> table;
			/// By transport cell, the z its lines cross the midplane at.
			std::vector<double> middles;
	};
}

#endif // MEQ_PASSEDDENSITY_HPP
