#ifndef MEQ_QUADRATURETABLE_HPP
#define MEQ_QUADRATURETABLE_HPP

#include "mfem.hpp"

#include <cstddef>
#include <functional>
#include <vector>

namespace meq
{
	/**
	 * THE SOURCE'S QUADRATURE ON EVERY ELEMENT, TABULATED ONCE PER MESH: per
	 * element and point the weight ip.weight |J| and the point's ( R, z ), and
	 * per element type and rule the shape functions at the rule's points. Each
	 * entry is the double MFEM's own call returns --
	 * mfem::ElementTransformation::Weight() and Transform() on the mesh's own
	 * transformation, mfem::FiniteElement::CalcShape() -- computed once and
	 * read back, so a loop that reads the table sums the same doubles in the
	 * same order as one that makes the calls. It changes no answer by
	 * construction.
	 *
	 * WHY IT EXISTS. meq::SourceIntegrator's residual and Jacobian and
	 * GradShafranovSolver::assembleNormalisationColumn() visit the same points
	 * of the same elements at every evaluation, about two dozen times a
	 * bordered solve, and the geometry does not move between them. Per point,
	 * MFEM's Jacobian is a small dgemm through MKL, and CalcShape() builds its
	 * scratch on the heap under MFEM_THREAD_SAFE; together they cost those
	 * loops more than the source itself (→ M-624).
	 *
	 * A LOOKUP THAT CANNOT SERVE RETURNS NULL, and the caller evaluates as it
	 * does without a table: a mesh other than the one built on, the same mesh
	 * after a refinement or a move of its nodes (mfem::Mesh::GetSequence(),
	 * GetNodesSequence(), GetNodes()), an element out of range, or an element
	 * type or rule other than the one tabulated for that element.
	 *
	 * Read only after build(), so a threaded element loop reads it with no
	 * synchronisation.
	 */
	class QuadratureTable
	{
		public:
			/// One quadrature point: ip.weight*tr.Weight(), and tr.Transform( ip ),
			/// each held as the double its reader holds it in.
			struct Point
			{
				double weight;
				double radius;
				double z;
			};

			/// The rule a consumer integrates element @a el on, given the mesh's
			/// transformation of that element.
			using RuleOf = std::function< mfem::IntegrationRule const &( mfem::FiniteElement const &,
			                                                             mfem::ElementTransformation & ) >;

			/**
			 * Tabulates every element of @a space on ruleOf( el, tr ), tr the
			 * mesh's transformation of the element through the caller-allocated
			 * overload. Threaded per element; each element writes its own slice.
			 * Replaces whatever was built before.
			 */
			void build( mfem::FiniteElementSpace const &space, RuleOf const &ruleOf );

			/// Empty: every lookup returns null.
			void clear();

			/**
			 * Element @a element's points on @a ir, and through @a shapes its
			 * element type's shape functions there, dof-contiguous per point;
			 * null, with @a shapes untouched, where this table cannot serve
			 * (see the class).
			 */
			Point const *points( mfem::Mesh const &mesh, int element, mfem::FiniteElement const &el,
			                     mfem::IntegrationRule const &ir, mfem::real_t const *&shapes ) const;

			/// The number of points tabulated over all elements: zero when empty.
			std::size_t size() const;

		private:
			struct Shapes
			{
				mfem::FiniteElement const *element;
				mfem::IntegrationRule const *rule;
				std::vector< mfem::real_t > values;
			};

			mfem::Mesh const *builtMesh = nullptr;
			mfem::GridFunction const *builtNodes = nullptr;
			long builtSequence = -1;
			long builtNodesSequence = -1;

			std::vector< Point > pointData;
			/// Per element, the start of its points in pointData; one more entry
			/// than elements.
			std::vector< std::size_t > offset;
			/// Per element, its entry in shapeTables.
			std::vector< int > shapeOf;
			std::vector< Shapes > shapeTables;
	};
}

#endif // MEQ_QUADRATURETABLE_HPP
