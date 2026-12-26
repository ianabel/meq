#ifndef MEQ_PRESSURESOURCE_HPP
#define MEQ_PRESSURESOURCE_HPP

/*
 * THE SOURCE AND THE FLUX LAW OF AN EQUILIBRIUM POSED BY ONE PRESSURE
 * FUNCTION, ANISOTROPY-PLAN.md AN-7c:
 *
 *     -div( q ) = F/R,   grad psi/R = q/( 1 - Delta ),
 *
 * both read off P( psi_N, R, z, B ) at the B that carries the point's |q|, so
 * neither is a function of ( R, z, psi ) alone: f() and dFdPsi() throw, and
 * the solver asks evaluate(), which also gives it the other half of the law.
 *
 * TWO DERIVATIVES ARE ONE. With s = 1 - mu0 d2P/dB2 and everything at fixed
 * |q|,
 *
 *     d( B/|q| )/dpsi = mu0 P_psiB/( s |q| ),   dF/d|q| = mu0 R^2 P_psiB/s,
 *
 * so the flux row's slope in psi and the potential row's in q are one vector,
 * and the Jacobian's cross blocks are transposes up to the sign the weak form
 * gives them. Both rows are the slopes of one Hamiltonian in ( q, psi ), and
 * nothing about P beyond its being a function is used.
 *
 * MFEM-free. Every read is const and reentrant where the function's are.
 */

#include <memory>

#include "PressureFunction.hpp"
#include "Source.hpp"

namespace meq
{
	/// The law and the source at a point at a given |q|. Derivatives in |q| are
	/// at fixed ( psi, labels ), in psi at fixed ( |q|, labels ), and in a
	/// label, the inner (psi_ax's slot) or the outer (psi_bnd's), at fixed
	/// ( |q|, psi ).
	struct PressurePoint
	{
		/// 1/( 1 - Delta ) = B/|q|.
		double weight = 1.0;
		double weightByFlux = 0.0;
		double weightByPsi = 0.0;
		double weightByAxis = 0.0;
		double weightByBoundary = 0.0;
		/// F, the plasma's alone.
		double source = 0.0;
		double sourceByFlux = 0.0;
		double sourceByPsi = 0.0;
		double sourceByAxis = 0.0;
		double sourceByBoundary = 0.0;
		/// B, T.
		double field = 0.0;
		/// Whether the point is read as the plasma's.
		bool plasma = false;
		/// False past the mirror limit, where no B carries |q|. The law and F
		/// are then those of the limit, held: Delta and B there at any lower
		/// |q|, as meq::fieldDelta() holds its fold's.
		bool found = true;
		/// Whether P's table held the point (PressureValue::inside).
		bool tabulated = true;
	};

	/// The law read at one point of a solve: where, the total psi, |q| and
	/// what it gives there.
	struct PressureReading
	{
		double radius = 0.0;
		double z = 0.0;
		double psi = 0.0;
		double flux = 0.0;
		PressurePoint law;
	};

	class PressureSource : public NormalisedSource
	{
		public:
			/// @param psiAxis      the inner label, where psi_N = 0.
			/// @param psiBoundary  the outer, where psi_N = 1.
			/// @throws std::invalid_argument for no function, a mu0 that is not
			///         positive, or labels that setNormalisation() refuses.
			PressureSource( std::shared_ptr<PressureFunction const> pressure, double psiAxis, double psiBoundary,
			                double mu0 = vacuumPermeability );

			/// At the point, the support's gate applied: outside the plasma
			/// F = 0 and Delta = 0.
			PressurePoint evaluate( double radius, double z, double psi, double flux ) const;

			/// evaluate() with the gate not applied: a cut rule's inside points.
			PressurePoint evaluateInside( double radius, double z, double psi, double flux ) const;

			/// Delta = mu0 P_B/B at a B given outright, the gate applied: a
			/// starting state's, which has a field and no |q| yet. Zero where
			/// it would be one or more, past the firehose limit.
			double deltaAtField( double radius, double z, double psi, double field ) const;

			/// @throws std::logic_error: F reads B.
			double f( double radius, double z, double psi ) const override;
			double dFdPsi( double radius, double z, double psi ) const override;

			PressureSource const *pressureSource() const override;

			/// True: the cut rule reads evaluateInside(), through
			/// meq::PressureIntegrator, and no scalar inside value.
			bool admitsCutEdge() const override;

			/// @throws std::invalid_argument unless both are finite and differ.
			void setNormalisation( double psiAxis, double psiBoundary ) override;
			using NormalisedSource::setNormalisation;
			double normalisation() const override;
			double boundaryNormalisation() const override;

			/// @throws std::logic_error for any scale but one: the pressure is
			///         what is given.
			void setCurrentScale( double scale ) override;

			PressureFunction const &pressure() const;
			double mu0() const;

		private:
			std::shared_ptr<PressureFunction const> function;
			double axisValue = 0.0;
			double boundaryValue = 1.0;
			double permeability;
	};
}

#endif // MEQ_PRESSURESOURCE_HPP
