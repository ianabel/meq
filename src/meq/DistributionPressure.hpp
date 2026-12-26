#ifndef MEQ_DISTRIBUTIONPRESSURE_HPP
#define MEQ_DISTRIBUTIONPRESSURE_HPP

/*
 * THE PARALLEL PRESSURE OF A PLASMA WHOSE DISTRIBUTIONS ARE GIVEN, AS ONE
 * FUNCTION P( psi_N, R, z, B ), AND THE FIELD STRENGTH IT LEAVES.
 * ANISOTROPY-PLAN.md AN-7b.
 *
 * WHAT IS HANDED OVER is a transport code's, on its own discontinuous
 * Galerkin nodes (meq::TransportCells): at every node each species'
 * f_s( E, mu ) AND df_s/dpsi_N at fixed ( E, mu ), the potential
 * phi( psi_N, z ), the rotation omega and the midplane radius R_0 the energy
 * is measured from, each with its psi_N-slope. NO SLOPE IS EVER TAKEN FROM
 * VALUES HERE.
 *
 * With the species' potential energy at a point
 *
 *     U_s = Z_s e phi( psi_N, z ) - m_s omega^2 ( R^2 - R_0^2 )/2,
 *
 * and p_s( psi_N, B, U ) = int d^3w m w_par^2 f_s its parallel pressure,
 *
 *     P = sum_s p_s( psi_N, B, U_s ),
 *     n_s = -dp_s/dU,     p_perp,s = p_s - B dp_s/dB,
 *     F = mu0 R^2 dP/dpsi at fixed ( R, z, B ),     |q| = B - mu0 dP/dB,
 *
 * so the force along the field balances whatever f_s, phi and omega are.
 *
 * ACROSS SURFACES p_s is meq::TransportCells' function of the moments at the
 * nodes: dp_s/dpsi_N is the polynomial through the handed slopes' moments and
 * p_s its antiderivative, one function a cell.
 *
 * THE TABLE. A moment read off the ( E, mu ) cells costs a fraction of a
 * millisecond, so each transport cell's p_s is tabulated once, on nodes in B
 * and, at each of those, on nodes in U of its own. It is the bicubic Hermite
 * interpolant of the moments and THEIR OWN derivatives: p_s, dp_s/dB =
 * ( p_par - p_perp )/B, dp_s/dU = -n and d2p_s/dBdU = -dn/dB, none of them
 * differenced. It is C^1 in ( B, U ), of order four in p_s, three in n, p_perp
 * and dP/dB, two in their derivatives, and every quantity above is that one
 * function's exact derivative. exact() reads the cells instead, which is how
 * a table's error is measured. Along a field line U is nearly a function of
 * B, so ranges() gives every node in B the stretch of U its own points have
 * and no more. Beyond its range the table goes on linearly, one C^1 function
 * still, and says so.
 *
 * THE FIELD STRENGTH at a given |q| is a root in B, and dP/dB is a quadratic
 * in B between two of the table's nodes, all species sharing them: so the
 * root is found in closed form, walking from B = |q| to the side the
 * anisotropy pushes B, interval by interval, and is the first one met, the
 * branch that starts at Delta = 0. Past the mirror limit, d|q|/dB = 0, there
 * is none.
 *
 * SI, and permeability is an argument. MFEM-FREE. The build is threaded over
 * transport cells, species, nodes and field strengths, its bits the same at
 * any count; every read is const and reentrant.
 */

#include <cstddef>
#include <vector>

#include "DistributionMoments.hpp"
#include "Profiles.hpp"
#include "Source.hpp"
#include "TransportCells.hpp"

namespace meq
{
	/// phi( psi_N, z ), V: at every node of the TransportCells its values at
	/// @a count uniform z from @a low to @a high, node-major, and
	/// dphi/dpsi_N at fixed z. In z it is the not-a-knot cubic spline.
	struct HeldPotential
	{
		double low = 0.0;
		double high = 0.0;
		std::size_t count = 0;
		NodalProfile profile;
	};

	/// A whole Maxwellian, f = N ( m/( 2 pi T ) )^{3/2} exp( -E/T ): its density
	/// N where the potential energy is zero, m^-3, and T, J.
	struct HeldMaxwellian
	{
		NodalProfile density;
		NodalProfile temperature;
	};

	/// One species: f_s on a surface a node, each with its slopes, or none, and
	/// any number of Maxwellians beside it.
	struct HeldSpecies
	{
		double mass = 0.0;
		/// C, signed.
		double charge = 0.0;
		std::vector<DistributionSurface> surfaces;
		std::vector<HeldMaxwellian> maxwellians;
	};

	struct HeldPlasma
	{
		TransportCells cells;
		HeldPotential potential;
		/// omega, rad/s, and R_0, m.
		NodalProfile rotation;
		NodalProfile midplaneRadius;
		std::vector<HeldSpecies> species;
	};

	/// What one transport cell's table spans: its nodes in B, T, and at each of
	/// them the stretch of every species' U, J, species-major.
	struct PressureRange
	{
		std::vector<double> field;
		std::vector<double> potentialLow;
		std::vector<double> potentialHigh;
	};

	/// A point a table is to serve.
	struct PressureSample
	{
		double psiN = 0.0;
		double radius = 0.0;
		double z = 0.0;
		double field = 0.0;
	};

	/// P at a point and its derivatives: in psi_N at fixed ( R, z, B ), and in
	/// B at fixed ( psi_N, R, z ).
	struct PressureValue
	{
		double value = 0.0;
		double byPsi = 0.0;
		double byField = 0.0;
		double psiPsi = 0.0;
		double psiField = 0.0;
		double fieldField = 0.0;
		/// Every species was inside its table.
		bool inside = true;
	};

	/// B where |q| = B - mu0 dP/dB.
	struct FieldStrength
	{
		double field = 0.0;
		/// dB/d|q| at fixed ( psi_N, R, z ), and dB/dpsi_N at fixed
		/// ( |q|, R, z ).
		double byFlux = 0.0;
		double byPsi = 0.0;
		/// d|q|/dB = 1 - mu0 d2P/dB2: one with no anisotropy, zero at the
		/// mirror limit. |q|/B is the firehose limit's.
		double stiffness = 0.0;
		/// False past the mirror limit, where no field carries this |q| on the
		/// branch from Delta = 0; the rest is then zero.
		bool found = false;
		bool inside = true;
		/// P at that field.
		PressureValue pressure;
	};

	/// One species' density and pressures at a point.
	struct SpeciesPressure
	{
		double density = 0.0;
		double parallel = 0.0;
		double perpendicular = 0.0;
	};

	class DistributionPressure
	{
		public:
			/**
			 * @throws std::invalid_argument for no species; a profile without
			 *         one finite value and slope a node; a mass, a midplane
			 *         radius or a Maxwellian's temperature that is not
			 *         positive; a species with neither surfaces nor
			 *         Maxwellians, or with surfaces that are not one a node or
			 *         state no slopes.
			 */
			explicit DistributionPressure( HeldPlasma plasma );

			/**
			 * The ranges that hold every one of @a samples wherever its B moves
			 * by a factor of up to 1 + @a margin either way at the same U:
			 * @a fieldNodes nodes in geometric progression a transport cell,
			 * and each stretch of U wider either way by @a margin of p_par/n
			 * where the transport cell's U is least. Between two samples the
			 * ranges hold what is within the margin of either.
			 * @throws std::invalid_argument for a transport cell without a
			 *         sample, or whose f_s is empty where U is least, a sample
			 *         whose B is not positive, fewer than two nodes or a margin
			 *         that is not positive.
			 */
			std::vector<PressureRange> ranges( std::vector<PressureSample> const &samples, std::size_t fieldNodes, double margin ) const;

			/**
			 * Build the table every read below needs where a species has
			 * surfaces; without any there is none to build. Again, it replaces
			 * the one before.
			 * @param ranges         one a transport cell, all of as many nodes in
			 *                       B.
			 * @param potentialNodes the nodes in U at each, uniform, two at
			 *                       least.
			 * @param threads        zero is OpenMP's own.
			 * @throws std::invalid_argument for a range that is not one.
			 */
			void tabulate( std::vector<PressureRange> const &ranges, std::size_t potentialNodes, std::size_t threads = 0 );

			/// @throws std::logic_error, as every read of the table does, before
			///         tabulate() where a species has surfaces.
			PressureValue at( double psiN, double radius, double z, double field ) const;

			/// at(), the moments read off the ( E, mu ) cells and not the table.
			PressureValue exact( double psiN, double radius, double z, double field ) const;

			FieldStrength fieldStrength( double psiN, double radius, double z, double flux,
			                             double permeability = vacuumPermeability ) const;

			SpeciesPressure species( std::size_t index, double psiN, double radius, double z, double field ) const;

			/// U_s and its first two psi_N-derivatives at fixed ( R, z ).
			CellwiseValue potentialEnergy( std::size_t index, double psiN, double radius, double z ) const;

			/// How far the handed slopes and the handed values are from being
			/// one function's, by the parallel pressures at the table's nodes:
			/// the largest over every cell and species of the miss at a node
			/// over the cell's largest pressure (TransportCells::Disagreement).
			TransportCells::Disagreement disagreement() const { return worstDisagreement; }

		private:
			struct Table
			{
				/// At each node in B, uniform in U; no data without surfaces.
				std::vector<double> potentialLow;
				std::vector<double> potentialStep;
				/// ( iB, iU, datum, function ): the data p, dp/dB, dp/dU and
				/// d2p/dBdU; the functions the values' mean, then each node's
				/// slope.
				std::vector<double> data;
			};

			/// p at one ( psi_N, B, U ) and its derivatives in the three.
			struct Local;
			/// A species' p at one ( psi_N, U ) on one of the table's nodes in
			/// B, and its B-slope there, each with its U- and
			/// psi_N-derivatives.
			struct Column;
			/// Everything at a point that depends on neither B nor the species.
			struct Point;

			void check() const;
			void needTable() const;
			Point point( double psiN, double radius, double z ) const;
			CellwiseValue read( NodalProfile const &profile, Point const &at ) const;
			CellwiseValue energy( HeldSpecies const &one, Point const &at ) const;
			Column column( Table const &table, Point const &at, std::size_t node, double potential ) const;
			Local tabulated( Table const &table, Point const &at, double potential, double field ) const;
			Local direct( HeldSpecies const &one, Point const &at, double potential, double field ) const;
			PressureValue sum( Point const &at, double field, bool offTheCells ) const;

			HeldPlasma plasma;
			/// phi's knot curvatures in z, node-major, the values' and the
			/// slopes'.
			std::vector<double> valueCurvature, slopeCurvature;
			std::size_t fieldCount = 0;
			std::size_t potentialCount = 0;
			/// The nodes in B, a transport cell's fieldCount after another's.
			std::vector<double> fields;
			/// By transport cell, then species; empty without surfaces.
			std::vector<Table> tables;
			bool kinetic = false;
			TransportCells::Disagreement worstDisagreement;
	};
}

#endif // MEQ_DISTRIBUTIONPRESSURE_HPP
