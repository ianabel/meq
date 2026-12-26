#ifndef MEQ_PRESSUREINTEGRATOR_HPP
#define MEQ_PRESSUREINTEGRATOR_HPP

/*
 * THE ELEMENT EQUATIONS OF AN EQUILIBRIUM POSED BY ONE PRESSURE FUNCTION,
 * ANISOTROPY-PLAN.md AN-7c. In MixedSystemForm's u = -q, and with
 * m = R u - grad psi_c the whole field's flux where conductors are subtracted
 * (m = R u without), |q| = |m|/R:
 *
 *     flux row       ( w m + grad psi_c, v ),     w = 1/( 1 - Delta ) = B/|q|,
 *     potential row  -( F/R, phi ),
 *
 * w and F both meq::PressureSource's at ( psi + psi_c, |q| ). ONE integrator
 * holds both rows, because F reads q as w reads psi: the gradient has all four
 * blocks, and its cross blocks are transposes up to their sign. It is a
 * mfem::MixedConductionNLFIntegrator because that is what MixedSystemForm looks
 * for when it reconstructs psi*, whose law is meq::PressureLaw's; every
 * element routine is its own.
 *
 * THE POINTS ARE meq::SourceIntegrator's: its rule, its quadrature table, its
 * psi_c, the plasma's component and the linearisation in force are read from
 * it, and it stays installed on the potential mass with its own source carried
 * here (SourceIntegrator::carryElsewhere()). A coil in the source, whatever
 * NormalisedSource::fOutsidePlasma() gives, is in the potential row here.
 *
 * ON THE EXACT CUT RULE (meq::CutPlasmaEdge) an element a label cuts is
 * integrated on each side of it: the law and F over the inside, ungated, and
 * the isotropic law over the outside, at the rule the source integrator's own
 * certificate builds. Both rows jump at the edge, by ( w - 1 ) m and by F, and
 * the edge moves with psi_h and with the label that cuts, so both have an edge
 * term in their psi columns and in that label's (EDGE-NEWTON-PLAN.md section
 * 1.4): Reynolds' transport form on the surface rule, the exactly integrated
 * plasma's derivative. The rule's own derivative, which SourceIntegrator
 * takes, would need P's slopes in R and z, which a meq::PressureFunction does
 * not give. grad psi_c at the rule's moving points is the nodal interpolant of
 * the exact one, at the element's own degree, as psi_c's is.
 *
 * HOST ONLY, and reentrant: an element routine writes its arguments alone.
 */

#include <vector>

#include "ConductorField.hpp"
#include "GradShafranov.hpp"
#include "PressureSource.hpp"

#include "mfem.hpp"

namespace meq
{
	/**
	 * THE FLUX ROW AS A LAW FROZEN AT A SOLVED STATE, for the reconstruction
	 * alone: MixedSystemForm::Reconstruct() reads a law's value and flux slope
	 * at zero flux, where there is no B, so Delta is the solved flux's.
	 */
	class PressureLaw : public mfem::MixedFluxFunction
	{
		public:
			/// Everything is borrowed. @a conductors is null without the split.
			/// @throws std::invalid_argument unless @a whole holds a
			///         meq::PressureSource.
			PressureLaw( SourceIntegrator const &points, NormalisedSource const &whole, ConductorField const *conductors );

			/// Another source for the same forms, as the constructor takes it.
			void rebind( NormalisedSource const &whole );

			/// Read |q| from @a flux, the host values of a field on @a space in
			/// the solver's sign u; null for both thaws, and the law then
			/// throws std::logic_error wherever it is asked.
			void freezeAt( mfem::FiniteElementSpace const *space, mfem::real_t const *flux );

			mfem::real_t ComputeDualFlux( mfem::Vector const &state, mfem::DenseMatrix const &flux, // NOLINT(readability-identifier-naming)
			                              mfem::ElementTransformation &transformation, mfem::DenseMatrix &dualFlux ) const override;
			mfem::real_t ComputeFlux( mfem::Vector const &state, mfem::ElementTransformation &transformation, // NOLINT(readability-identifier-naming)
			                          mfem::DenseMatrix &flux ) const override;
			void ComputeDualFluxJacobian( mfem::Vector const &state, mfem::DenseMatrix const &flux, // NOLINT(readability-identifier-naming)
			                              mfem::ElementTransformation &transformation, mfem::DenseMatrix &jacobianState,
			                              mfem::DenseMatrix &jacobianFlux ) const override;

		private:
			/// R w, and ( 1 - w ) grad psi_c.
			struct Frozen
			{
				double weight = 0.0;
				double load[ 2 ] = { 0.0, 0.0 };
			};
			Frozen at( double psi, mfem::ElementTransformation &transformation ) const;

			SourceIntegrator const *points;
			PressureSource const *plasma;
			ConductorField const *conductors;
			mfem::FiniteElementSpace const *fluxSpace = nullptr;
			mfem::real_t const *fluxValues = nullptr;
	};

	class PressureIntegrator : public mfem::MixedConductionNLFIntegrator
	{
		public:
			/// Everything is borrowed, @a law included.
			/// @throws std::invalid_argument unless @a whole holds a
			///         meq::PressureSource.
			PressureIntegrator( PressureLaw const &law, SourceIntegrator const &points, NormalisedSource const &whole,
			                    ConductorField const *conductors );

			/// Another source for the same forms, as the constructor takes it.
			void rebind( NormalisedSource const &whole );

			/// grad psi_c at every point of the source's rule, and at every node
			/// of @a space's elements for the cut rule's points, once per mesh:
			/// nothing without conductors. Threaded per element.
			void buildConductorCache( mfem::FiniteElementSpace const &space );

			void AssembleElementVector( mfem::Array<mfem::FiniteElement const *> const &elements, // NOLINT(readability-identifier-naming)
			                            mfem::ElementTransformation &transformation,
			                            mfem::Array<mfem::Vector const *> const &state,
			                            mfem::Array<mfem::Vector *> const &rows ) override;
			void AssembleElementGrad( mfem::Array<mfem::FiniteElement const *> const &elements, // NOLINT(readability-identifier-naming)
			                          mfem::ElementTransformation &transformation,
			                          mfem::Array<mfem::Vector const *> const &state,
			                          mfem::Array2D<mfem::DenseMatrix *> const &blocks ) override;

			/// The two rows' derivative in a label, psi_ax's slot when @a axis
			/// and psi_bnd's otherwise, at fixed state: exact whatever the
			/// linearisation in force.
			void assembleLabel( mfem::FiniteElement const &fluxElement, mfem::FiniteElement const &potentialElement,
			                    mfem::ElementTransformation &transformation, mfem::Vector const &flux,
			                    mfem::Vector const &potential, bool axis, mfem::Vector &fluxRow, mfem::Vector &potentialRow ) const;

			/// int F/R over the element, the plasma's alone, or of |F|/R: on a
			/// cut element over its inside.
			double elementCurrent( mfem::FiniteElement const &fluxElement, mfem::FiniteElement const &potentialElement,
			                       mfem::ElementTransformation &transformation, mfem::Vector const &flux,
			                       mfem::Vector const &potential, bool absolute ) const;

			/// Every point's reading on the element, appended to @a out.
			void read( mfem::FiniteElement const &fluxElement, mfem::FiniteElement const &potentialElement,
			           mfem::ElementTransformation &transformation, mfem::Vector const &flux, mfem::Vector const &potential,
			           std::vector<PressureReading> &out ) const;

		private:
			struct Visit;
			/// Every quadrature point with the law there: the source's rule and
			/// gate, or on a cut element the cut rule's two sides.
			/// @a cut, where given, takes that rule, and its class is Cut there
			/// and on no other element.
			template< typename Function >
			void visit( mfem::FiniteElement const &fluxElement, mfem::FiniteElement const &potentialElement,
			            mfem::ElementTransformation &transformation, mfem::Vector const &flux, mfem::Vector const &potential,
			            Function const &function, CutQuadrature<mfem::real_t> *cut = nullptr ) const;

			/// One point of a cut element's edge: a Visit there, the law just
			/// inside the label, and @a rate, the weight times s/|grad psi_h|,
			/// how far the edge moves outward as psi_h - label grows.
			template< typename Function >
			void visitEdge( mfem::FiniteElement const &fluxElement, mfem::FiniteElement const &potentialElement,
			                mfem::ElementTransformation &transformation, mfem::Vector const &flux, mfem::Vector const &potential,
			                CutQuadrature<mfem::real_t> const &cut, Function const &function ) const;

			/// The point of a cut element at @a x, @a y in its reference
			/// coordinates. @a field is the total psi's coefficients there.
			void placeOnCut( mfem::FiniteElement const &fluxElement, mfem::FiniteElement const &potentialElement,
			                 mfem::ElementTransformation &transformation, mfem::Vector const &flux, mfem::Vector const &field,
			                 double x, double y, double weight, mfem::Vector &fluxShape, mfem::Vector &potentialShape,
			                 Visit &at ) const;

			SourceIntegrator const *points;
			NormalisedSource const *whole;
			PressureSource const *plasma;
			ConductorField const *conductors;
			/// Two values a point, element e's from conductorOffset[ e ].
			std::vector<double> conductorGradient;
			std::vector<std::size_t> conductorOffset;
			/// grad psi_c at element e's own nodes, R's then z's, from
			/// nodeOffset[ e ].
			std::vector<double> conductorNodes;
			std::vector<std::size_t> nodeOffset;
	};
}

#endif // MEQ_PRESSUREINTEGRATOR_HPP
