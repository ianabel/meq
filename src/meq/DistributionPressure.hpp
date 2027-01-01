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
 * function's exact derivative. WHAT IS INTERPOLATED IS p_s exp( ( U - U_0 )/T )
 * on each surface, T its own p_par/n where the transport cell's U is least: a
 * species' U may span a hundred temperatures along a line, over which p_s falls
 * as exp( -U/T ) and what is left of it hardly moves. So a Maxwellian's own T
 * costs no nodes, however it differs from the next surface's. exact() reads the
 * cells instead, which is how a table's error is measured. Along a field line U
 * is nearly a function of B, so ranges() gives every node in B the stretch of U its own points have
 * and no more. Beyond its range the table goes on linearly, one C^1 function
 * still, and says so.
 *
 * WHERE U_s + mu B PEAKS SHORT OF THE THROAT, f_s, which carries no place, is
 * read beyond the peak as well, where what it holds cannot be: P and n_s there
 * are too large. meq::PassedDensity is the density without it.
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
#include "PressureFunction.hpp"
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

	/// One species' density and pressures at a point.
	struct SpeciesPressure
	{
		double density = 0.0;
		double parallel = 0.0;
		double perpendicular = 0.0;
	};

	/// One species' density at a point, m^-3, and its slopes in psi_N, R, z and
	/// B, each with the other three held.
	struct DensityReading
	{
		double value = 0.0;
		double byPsi = 0.0;
		double byRadius = 0.0;
		double byZ = 0.0;
		double byField = 0.0;
	};

	/// phi at a point, V, and its slopes in psi_N at fixed z and in z.
	struct PotentialReading
	{
		double value = 0.0;
		double byPsi = 0.0;
		double byZ = 0.0;
	};

	class DistributionPressure : public PressureFunction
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
			 * where the transport cell's U is least and by @a margin of the
			 * stretch, so that a potential many temperatures deep is held
			 * between its samples as well as at them. No stretch
			 * goes further under the transport cell's least U than the first
			 * of the two, since f_s need not be there; and one ends where f_s
			 * does (DistributionSurface::energyEnd()), above which the table is
			 * zero, and inside.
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
			PressureValue at( double psiN, double radius, double z, double field ) const override;

			PressureValue withSlopes( double psiN, double radius, double z, double field, PressureSlopes &slopes ) const override;

			/// The transport cells' interior faces: a DG profile's own jumps.
			std::vector<double> jumps() const override;

			/// at(), the moments read off the ( E, mu ) cells and not the table.
			PressureValue exact( double psiN, double radius, double z, double field ) const;

			FieldStrength fieldStrength( double psiN, double radius, double z, double flux,
			                             double permeability = vacuumPermeability ) const override;

			SpeciesPressure species( std::size_t index, double psiN, double radius, double z, double field ) const;

			DensityReading density( std::size_t index, double psiN, double radius, double z, double field ) const;

			/// density(), of the species' Maxwellians alone.
			DensityReading maxwellianDensity( std::size_t index, double psiN, double radius, double z ) const;

			/// What was handed over.
			HeldPlasma const &held() const { return plasma; }

			/// The density where the potential energy is zero, on phi = 0 at
			/// R_0: for a Maxwellian its N, whatever B.
			DensityReading densityAtRest( std::size_t index, double psiN, double field ) const;

			/// U_s and its first two psi_N-derivatives at fixed ( R, z ).
			CellwiseValue potentialEnergy( std::size_t index, double psiN, double radius, double z ) const;

			/// phi, V, and omega, rad/s.
			double potential( double psiN, double z ) const;
			double rotation( double psiN ) const;
			/// The same, and R_0, m, each with its slopes.
			PotentialReading potentialReading( double psiN, double z ) const;
			CellwiseValue rotationReading( double psiN ) const;
			CellwiseValue midplaneReading( double psiN ) const;

			/// How far below an open edge a species' f_s is read at ( R, z, B )
			/// on the surface at transport node @a node
			/// (DistributionSurface::continuation()); zero without surfaces.
			double continuation( std::size_t index, std::size_t node, double radius, double z, double field ) const;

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
				/// U_0 and, a surface of the transport cell each, 1/T of the
				/// factor exp( -( U - U_0 )/T ) its data are over; zero where
				/// it has none.
				double potentialOrigin = 0.0;
				std::vector<double> rate;
				/// The U from which there is no f_s, and nothing to interpolate.
				double potentialEnd = 0.0;
				/// ( iB, iU, datum, function ): the data g, dg/dB, dg/dU and
				/// d2g/dBdU, g = p exp( ( U - U_0 )/T ); the
				/// functions the mean's share of each surface's value, then
				/// each one's slope.
				std::vector<double> data;
			};

			/// The most of energyEnd() over species @a s's surfaces on
			/// transport cell @a c: from that U up its table is zero.
			double energyEnd( std::size_t c, std::size_t s ) const;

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
			/// Species @a index's density where its potential energy is
			/// @a potentialHere, of slopes @a byR and @a byZ in the place; of its
			/// Maxwellians alone without @a cells.
			DensityReading densityWhere( std::size_t index, Point const &at, CellwiseValue const &potentialHere, double byR,
			                             double byZ, double field, bool cells = true ) const;
			/// @a slopes: filled where not null.
			PressureValue sum( Point const &at, double field, bool offTheCells, PressureSlopes *slopes = nullptr ) const;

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
