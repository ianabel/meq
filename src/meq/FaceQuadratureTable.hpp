#ifndef MEQ_FACEQUADRATURETABLE_HPP
#define MEQ_FACEQUADRATURETABLE_HPP

#include "mfem.hpp"

#include <cstddef>
#include <memory>
#include <vector>

namespace meq
{
	/**
	 * THE HDG FACE QUADRATURE OF EVERY FACE SIDE, TABULATED ONCE PER MESH: per
	 * side of a face and per point of the one-sided rule the weight
	 * `ip.weight |n|` and the stabilisation's `wq`, and per element type, rule
	 * and local face the side element's shape functions and its reference
	 * point there, and per trace element type and rule the trace's shape
	 * functions. Each entry is the double MFEM's own calls return --
	 * mfem::CalcOrtho() on the face Jacobian, ElementTransformation::Weight(),
	 * the coefficient's Eval(), mfem::FiniteElement::CalcShape() at the point
	 * mfem::FaceElementTransformations::SetAllIntPoints() maps to -- computed
	 * once and read back, so meq::TabulatedHDGDiffusionIntegrator sums the same
	 * doubles in the same order as mfem::HDGDiffusionIntegrator and changes no
	 * answer by construction.
	 *
	 * WHY IT EXISTS. Under a reaction-following tau the HDG face term is
	 * evaluated live, per element, per face and per residual or gradient, and
	 * MFEM's integrator recomputes the face Jacobian, the element Jacobian and
	 * the element's shape functions at every point of every call; on a
	 * triangle L2_TriangleElement::CalcShape() is a Vandermonde solve through
	 * LAPACK. Those calls were 20-30 % of a solve's instructions at k = 3 and
	 * 4 (→ M-627).
	 *
	 * WHAT IS SHARED AND WHAT IS NOT. The reference point a face point maps to
	 * in an element depends only on the element's local face and the face's
	 * orientation, so the element shape tables are shared by every side with
	 * the same element type, rule and reference points -- compared to the
	 * byte, a handful per mesh. The weights are per side and point, since they
	 * carry the element's Jacobian and the coefficient at the physical point.
	 *
	 * A LOOKUP THAT CANNOT SERVE RETURNS FALSE, and the caller evaluates as
	 * MFEM does: a mesh other than the one built on, the same mesh after a
	 * refinement or a move of its nodes (mfem::Mesh::GetSequence(),
	 * GetNodesSequence(), GetNodes()), a non-conforming mesh (not tabulated at
	 * all), a face side whose element, element type, trace element or rule is
	 * not the tabulated one, an element whose map type is not VALUE, or a
	 * coefficient other than the one the weights were built with. The
	 * coefficient must be a fixed function of position.
	 *
	 * Read only after build(), so a threaded element loop reads it with no
	 * synchronisation.
	 */
	class FaceQuadratureTable
	{
		public:
			/// One point of one face side.
			struct Point
			{
				/// `( wn n ).n`, wn = ip.weight Q/|J_el|: MFEM's `wq`, the
				/// built-in stabilisation's weight and the hook's s_diff numerator.
				double wq;
				/// `ip.weight |n|`: MFEM's `face_w`, the physical measure.
				double faceWeight;
			};

			/// What a lookup hands back for one face side: @a count points, and
			/// at each the side element's reference point and shapes and the
			/// trace's shapes, dof-contiguous per point.
			struct View
			{
				Point const *points = nullptr;
				int count = 0;
				mfem::IntegrationPoint const *elementPoints = nullptr;
				mfem::real_t const *elementShapes = nullptr;
				mfem::real_t const *traceShapes = nullptr;
			};

			/**
			 * Tabulates every face side of @a potential's mesh: each interior
			 * face's two sides and each boundary face's one, on the one-sided
			 * rule of mfem::HDGDiffusionIntegrator::GetHDGFaceIntRule(), with the
			 * trace element @a trace gives that face and the weights taken with
			 * @a coefficient (null: none, as the integrator without one).
			 * Threaded per face; each face writes its own slice. Replaces
			 * whatever was built before.
			 */
			void build( mfem::FiniteElementSpace const &potential, mfem::FiniteElementSpace const &trace,
			            mfem::Coefficient *coefficient );

			/// Empty: every lookup returns false.
			void clear();

			/**
			 * The tabulated points of side @a side (0 or 1, the integrator's
			 * `type & 1` after its boundary normalisation) of the face @a tr
			 * describes, for element @a el, trace element @a traceEl, rule
			 * @a ir and coefficient @a coefficient; false, with @a out
			 * untouched, where this table cannot serve (see the class).
			 */
			bool lookup( mfem::FaceElementTransformations const &tr, int side, mfem::FiniteElement const &el,
			             mfem::FiniteElement const &traceEl, mfem::IntegrationRule const &ir,
			             mfem::Coefficient const *coefficient, View &out ) const;

			/// The same, by face number, for a caller with no transformation in
			/// hand (GradShafranovSolver's face column sweep); @a element the
			/// side's element.
			bool lookup( mfem::Mesh const &mesh, int face, int side, int element, mfem::FiniteElement const &el,
			             mfem::FiniteElement const &traceEl, mfem::IntegrationRule const &ir,
			             mfem::Coefficient const *coefficient, View &out ) const;

			/// The number of face-side points tabulated: zero when empty.
			std::size_t pointCount() const;

			/// The number of distinct element shape tables, and of trace ones.
			std::size_t elementShapeTableCount() const;
			std::size_t traceShapeTableCount() const;

			/// The heap the table holds, in bytes, capacity rather than size.
			std::size_t bytes() const;

		private:
			struct Side
			{
				int element = -1;
				mfem::FiniteElement const *el = nullptr;
				mfem::FiniteElement const *trace = nullptr;
				mfem::IntegrationRule const *rule = nullptr;
				int elementShapes = -1; ///< into elementTables; -1: not served
				int traceShapes = -1;   ///< into traceTables
				std::size_t start = 0;  ///< first point in pointData
			};

			struct ElementShapes
			{
				mfem::FiniteElement const *el = nullptr;
				mfem::IntegrationRule const *rule = nullptr;
				std::vector< mfem::IntegrationPoint > points;
				std::vector< mfem::real_t > values;
			};

			struct TraceShapes
			{
				mfem::FiniteElement const *el = nullptr;
				mfem::IntegrationRule const *rule = nullptr;
				std::vector< mfem::real_t > values;
			};

			bool serve( Side const &entry, int element, mfem::FiniteElement const &el,
			            mfem::FiniteElement const &traceEl, mfem::IntegrationRule const &ir,
			            mfem::Coefficient const *coefficient, View &out ) const;
			bool current( mfem::Mesh const &mesh ) const;

			mfem::Mesh const *builtMesh = nullptr;
			mfem::GridFunction const *builtNodes = nullptr;
			long builtSequence = -1;
			long builtNodesSequence = -1;
			mfem::Coefficient const *builtCoefficient = nullptr;

			/// Two per face, side 0 then side 1; a boundary face's second is
			/// empty.
			std::vector< Side > sides;
			std::vector< Point > pointData;
			std::vector< ElementShapes > elementTables;
			std::vector< TraceShapes > traceTables;
	};

	/**
	 * A STATE-DEPENDENT STABILISATION WHOSE VALUE AT A FACE POINT READS ITS
	 * SIDE'S WHOLE ELEMENT, not the point's potential alone: the
	 * reaction-following tau beside the cut rule, whose c gains the edge
	 * term's share of the element (meq::SourceIntegrator::edgeShare()).
	 * MFEM's hook sees a point, so the element is opened around the calls:
	 * meq::TabulatedHDGDiffusionIntegrator opens the side's element at its
	 * coefficients before its face residual and face gradient read the hook,
	 * and closes it after, per thread (ElementReading). The gradient's part
	 * through the element's reading is rank one, d tau/d( reading ) at each
	 * point times the reading's gradient in the element's coefficients,
	 * which the face gradient adds (elementSlope(), elementGradient()).
	 */
	class ElementReadingStabilization : public mfem::HDGStabilization
	{
		public:
			/// Opens the calling thread's reading of mesh element @a element
			/// at its potential coefficients @a elfun, with the reading's
			/// gradient in them where @a derivative; closeElement() closes
			/// it, the one opened before it then open again.
			virtual void openElement( int element, mfem::Vector const &elfun, bool derivative ) const = 0;
			virtual void closeElement() const = 0;
			/// The open reading's gradient in the element's coefficients, or
			/// null where it has none (opened without, or nothing read).
			virtual std::vector< double > const *elementGradient() const = 0;
			/// d tau/d( the reading ) at @a tr's point of the open element,
			/// with Eval()'s arguments.
			virtual double elementSlope( mfem::real_t sDiff, mfem::real_t un, mfem::real_t u, // NOLINT(readability-identifier-naming)
			                             mfem::real_t uhat, mfem::ElementTransformation &tr ) const = 0;
	};

	/// ElementReadingStabilization::openElement() for a scope; nothing for
	/// any other stabilisation.
	class ElementReading
	{
		public:
			ElementReading( mfem::HDGStabilization const *stabilization, int element, mfem::Vector const &elfun,
			                bool derivative );
			~ElementReading();
			ElementReading( ElementReading const & ) = delete;
			ElementReading &operator=( ElementReading const & ) = delete;
			/// The reading, or null for a stabilisation that reads no element.
			ElementReadingStabilization const *reading() const
			{
				return opened;
			}
		private:
			ElementReadingStabilization const *opened = nullptr;
	};

	/**
	 * mfem::HDGDiffusionIntegrator READING meq::FaceQuadratureTable: the
	 * one-sided face matrix, the face residual and the face gradient --
	 * AssembleHDGFaceMatrix( side, ... ), AssembleHDGFaceVector() and
	 * AssembleHDGFaceGrad() -- with each point's shapes, weights and normal
	 * measure read from the table instead of recomputed, and every other line
	 * MFEM's own, so the same doubles are combined in the same order. Where the
	 * table cannot serve a call (FaceQuadratureTable::lookup()), or the
	 * integrator carries a velocity, a matrix coefficient or a caller-set rule,
	 * the call is MFEM's, unchanged.
	 *
	 * THE STABILISATION STILL SEES ITS POINT. A hook is handed the side
	 * element's transformation with its integration point set to the tabulated
	 * reference point, which is the point MFEM's SetAllIntPoints() sets -- the
	 * same coordinates -- so a hook reading the position or the element number
	 * reads what it reads under MFEM. The face transformation's own point is
	 * not set, and no hook MEQ installs reads it.
	 *
	 * Every override is reentrant, as the base's are under MFEM_THREAD_SAFE: a
	 * threaded element loop calls them with no synchronisation.
	 */
	class TabulatedHDGDiffusionIntegrator : public mfem::HDGDiffusionIntegrator
	{
		public:
			/// mfem::HDGDiffusionIntegrator( q, a ).
			TabulatedHDGDiffusionIntegrator( mfem::Coefficient &q, mfem::real_t a );

			/// The table this integrator reads; null reads none, which is MFEM's
			/// integrator exactly. Shared, since an interior and a boundary
			/// integrator read one table.
			void setFaceTable( std::shared_ptr< FaceQuadratureTable const > tableIn );

			FaceQuadratureTable const *faceTable() const;

			using mfem::HDGDiffusionIntegrator::AssembleHDGFaceMatrix;

			/// MFEM's spelling: the one-sided face matrix.
			void AssembleHDGFaceMatrix( int side, mfem::FiniteElement const &traceEl, // NOLINT(readability-identifier-naming)
			                            mfem::FiniteElement const &el, mfem::FaceElementTransformations &trans,
			                            mfem::DenseMatrix &elmat ) override;

			/// MFEM's spelling: the face residual.
			void AssembleHDGFaceVector( int type, mfem::FiniteElement const &traceEl, // NOLINT(readability-identifier-naming)
			                            mfem::FiniteElement const &el, mfem::FaceElementTransformations &trans,
			                            mfem::Vector const &trfun, mfem::Vector const &elfun,
			                            mfem::Vector &elvec ) override;

			/// MFEM's spelling: the face gradient.
			void AssembleHDGFaceGrad( int type, mfem::FiniteElement const &traceEl, // NOLINT(readability-identifier-naming)
			                          mfem::FiniteElement const &el, mfem::FaceElementTransformations &trans,
			                          mfem::Vector const &trfun, mfem::Vector const &elfun,
			                          mfem::DenseMatrix &grad ) override;

			/// Whether a call on side @a side of @a trans would read the table:
			/// for a test, and nothing else.
			bool serves( int side, mfem::FiniteElement const &traceEl, mfem::FiniteElement const &el,
			             mfem::FaceElementTransformations const &trans ) const;

		private:
			bool view( int side, mfem::FiniteElement const &traceEl, mfem::FiniteElement const &el,
			           mfem::FaceElementTransformations const &trans, FaceQuadratureTable::View &out ) const;

			/// The face gradient's part through the side element's reading
			/// (ElementReadingStabilization), added to @a grad in its
			/// extracted layout for @a type.
			void addElementReading( int type, mfem::FiniteElement const &traceEl, mfem::FiniteElement const &el,
			                        mfem::FaceElementTransformations &trans, mfem::Vector const &trfun,
			                        mfem::Vector const &elfun, ElementReadingStabilization const &reading,
			                        mfem::DenseMatrix &grad );

			std::shared_ptr< FaceQuadratureTable const > table;
	};
}

#endif // MEQ_FACEQUADRATURETABLE_HPP
