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
#include <vector>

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

	/// The equation's two coefficients at a B given outright, which a solve in
	/// flux coordinates has: | grad psi |/R off its own map, and no root to
	/// find. Slopes in R, z and B are at fixed psi and each other.
	struct PressureAtField
	{
		/// 1 - Delta = 1 - mu0 P_B/B.
		double tension = 1.0;
		double tensionByRadius = 0.0;
		double tensionByZ = 0.0;
		double tensionByField = 0.0;
		/// F.
		double source = 0.0;
		double sourceByRadius = 0.0;
		double sourceByZ = 0.0;
		double sourceByField = 0.0;
	};

	/// B at a |q|, and how it moves with |q|, psi and the place, each at the
	/// others fixed.
	struct FieldAtFlux
	{
		double field = 0.0;
		double byFlux = 1.0;
		double byPsi = 0.0;
		double byRadius = 0.0;
		double byZ = 0.0;
		bool found = true;
	};

	/// A poloidal vector at a point and its gradient: ( v_R, v_Z ), then
	/// dv_R/dR, dv_R/dz, dv_Z/dR and dv_Z/dz.
	struct PoloidalVector
	{
		double r = 0.0, z = 0.0;
		double rByR = 0.0, rByZ = 0.0, zByR = 0.0, zByZ = 0.0;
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

			/// The coefficients at a B, the gate not applied.
			/// @throws std::logic_error where the function gives no slopes in
			///         R and z.
			PressureAtField atField( double radius, double z, double psi, double field ) const;

			/// atField(), and at one of the function's jumps in psi_N the mean of
			/// its two sides: a collocation node there is on either by the last
			/// bit of its psi, and one polynomial through both sides takes the
			/// mean.
			/// @throws std::logic_error as atField() does.
			PressureAtField meanAtField( double radius, double z, double psi, double field ) const;

			/// evaluateInside()'s B alone, with every slope.
			/// @throws std::logic_error as atField() does.
			FieldAtFlux fieldAtFlux( double radius, double z, double psi, double flux ) const;

			/**
			 * B AND ITS GRADIENT FROM A SOLVED FLUX'S, @a flux = ( 1 - Delta ) B
			 * as a vector at the point, @a psiByR and @a psiByZ being psi's
			 * slopes there. With w = B/| q |,
			 *
			 *     grad( w q ) = w grad q + q grad w,
			 *     grad w = ( grad B - w grad | q | )/| q |,
			 *
			 * grad B through | q |, psi and the place. Where Delta is zero w is
			 * one and both are @a flux's to the bit.
			 * @throws std::runtime_error where no B gives | q |, past the
			 * mirror limit; and std::logic_error as atField() does.
			 */
			PoloidalVector fieldOf( double radius, double z, double psi, double psiByR, double psiByZ,
			                        PoloidalVector const &flux ) const;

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
			std::vector<double> jumpList;
			double axisValue = 0.0;
			double boundaryValue = 1.0;
			double permeability;
	};
}

#endif // MEQ_PRESSURESOURCE_HPP
