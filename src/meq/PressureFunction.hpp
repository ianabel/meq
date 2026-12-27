#ifndef MEQ_PRESSUREFUNCTION_HPP
#define MEQ_PRESSUREFUNCTION_HPP

/*
 * A PLASMA AS ONE FUNCTION, ITS PARALLEL PRESSURE P( psi_N, R, z, B ), which
 * is everything the equilibrium equation reads of it (ANISOTROPY-PLAN.md
 * AN-7):
 *
 *     F = mu0 R^2 dP/dpsi at fixed ( R, z, B ),
 *     |q| = B - mu0 dP/dB,   1 - Delta = |q|/B.
 *
 * psi_N is 0 at the inner label and 1 at the outer. meq::DistributionPressure
 * is the one a plasma's distribution functions make; meq::PressureSource is
 * what a solve reads one through. SI. MFEM-free.
 */

#include <stdexcept>
#include <vector>

namespace meq
{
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

	/// How dP/dpsi and dP/dB move with the place at fixed ( psi_N, B ): what an
	/// equilibrium posed in flux coordinates differentiates, R and z being its
	/// unknowns.
	struct PressureSlopes
	{
		double psiRadius = 0.0;
		double psiZ = 0.0;
		double fieldRadius = 0.0;
		double fieldZ = 0.0;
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
		/// branch from Delta = 0. The field is then the one the branch ends at,
		/// with P there and no slopes, so that a solve's iterate can pass
		/// through the limit on a law that is continuous there.
		bool found = false;
		bool inside = true;
		/// P at that field.
		PressureValue pressure;
	};

	class PressureFunction
	{
		public:
			virtual ~PressureFunction() = default;

			/// Each reentrant: a solve reads them on every thread.
			virtual PressureValue at( double psiN, double radius, double z, double field ) const = 0;

			/// at(), and @a slopes with it.
			/// @throws std::logic_error from a function that gives none.
			virtual PressureValue withSlopes( double psiN, double radius, double z, double field, PressureSlopes &slopes ) const
			{
				static_cast<void>( psiN + radius + z + field );
				slopes = {};
				throw std::logic_error( "meq::PressureFunction: this one gives no slopes in R and z at fixed ( psi_N, B )" );
			}

			/// The field strength that carries |q| = @a flux, on the branch from
			/// Delta = 0, and P there; not found past the mirror limit.
			virtual FieldStrength fieldStrength( double psiN, double radius, double z, double flux,
			                                     double permeability ) const = 0;

			/// The psi_N, ascending, P or its slopes jump at; none by default.
			virtual std::vector<double> jumps() const { return {}; }

		protected:
			PressureFunction() = default;
			PressureFunction( PressureFunction const & ) = default;
			PressureFunction( PressureFunction && ) = default;
			PressureFunction &operator=( PressureFunction const & ) = default;
			PressureFunction &operator=( PressureFunction && ) = default;
	};
}

#endif // MEQ_PRESSUREFUNCTION_HPP
