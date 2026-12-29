#ifndef MEQ_HELDINPUT_HPP
#define MEQ_HELDINPUT_HPP

/*
 * A HELD PLASMA FROM WHAT A SESSION IS HANDED (SessionInput::held), and the
 * potential a transport code finds along field lines as the function of z it
 * is handed as. ANISOTROPY-PLAN.md AN-7d.
 *
 * MFEM-FREE.
 */

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "DistributionPressure.hpp"
#include "SessionInput.hpp"

namespace meq
{
	/// A species as the configuration names it: kg, and C, signed.
	struct HeldIdentity
	{
		std::string name;
		double mass = 0.0;
		double charge = 0.0;
	};

	/**
	 * The plasma @a input holds, its species in @a named's order.
	 * @throws std::invalid_argument, naming what is wrong, unless every one of
	 *         @a named and no other species is stated; every profile is on the
	 *         transport cells' own nodes; each Maxwellian states a density and a
	 *         temperature and neither a content nor a rotation; and nothing a
	 *         held plasma does not read, a table, a content or an angular
	 *         momentum, is stated beside it.
	 */
	HeldPlasma heldPlasma( SessionInput const &input, std::vector<HeldIdentity> const &named );

	/// Every number and count @a input's held plasma is made of, as one: two
	/// inputs with the same digest are the same held plasma.
	std::uint64_t heldDigest( SessionInput const &input );

	/// A point of a solved state: its psi_N, where, B, T, and dpsi_N/d( R^2/2 )
	/// at fixed z.
	struct StatePoint
	{
		double psiN = 0.0;
		double radius = 0.0;
		double z = 0.0;
		double field = 0.0;
		double byHalfSquare = 0.0;
	};

	/**
	 * WHAT A TABLE STARTED AT A STATE IS TO SERVE
	 * (DistributionPressure::ranges()), from that state's points, a group an
	 * element. Every transport cell an element may reach, its points' range in
	 * psi_N widened by half either way, is given each of its points: as it is
	 * where it lies in the cell, and carried at fixed z and B to both of the
	 * cell's faces and to its nodes, R^2 moving as psi_N's slope has it. So the
	 * samples span the cell at every height the element has, a potential that
	 * turns inside the cell included, and a transport cell narrower than the
	 * mesh has them too.
	 */
	std::vector<PressureSample> pressureSamples( TransportCells const &cells,
	                                             std::vector<std::vector<StatePoint>> const &elements );

	/// phi at the nodes of field lines, one line after another: at each node
	/// its z, phi, and both's psi_N-derivative as the node moves with its line,
	/// at fixed s.
	struct LinePotentials
	{
		std::size_t nodes = 0;
		std::vector<double> z;
		std::vector<double> zSlope;
		std::vector<double> value;
		std::vector<double> slope;
	};

	/// phi and dphi/dpsi_N at fixed z at uniform heights, a block a line: what
	/// HeldFields::potential takes.
	struct PotentialOnHeights
	{
		std::vector<double> value;
		std::vector<double> slope;
		/// The furthest a height lies past the end of its line, m, where phi
		/// goes on by its value and slope in z.
		double continued = 0.0;
	};

	/**
	 * dphi/dpsi_N|_z = dphi/dpsi_N|_s - dphi/dz dz/dpsi_N|_s at the nodes, and
	 * both carried to the heights by the lines' own rational interpolant in z
	 * (Floater and Hormann's, of order six in the nodes' spacing).
	 * @throws std::invalid_argument for fewer than two heights, high not above
	 *         low, fewer than four nodes a line, arrays that are not one entry
	 *         a node, a non-finite entry, or z that does not increase along a
	 *         line.
	 */
	PotentialOnHeights potentialOnHeights( LinePotentials const &lines, double low, double high, std::size_t count );
}

#endif // MEQ_HELDINPUT_HPP
