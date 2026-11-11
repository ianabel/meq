#ifndef MEQ_SUPPORTMEMBERSHIP_HPP
#define MEQ_SUPPORTMEMBERSHIP_HPP

#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace meq
{

	/**
	 * **WHICH SOURCE QUADRATURE POINTS CARRY PLASMA, DECIDED ONCE PER FROZEN
	 * SUPPORT AND HELD UNTIL THE NEXT.** The per-point half of XP-2's freeze;
	 * meq::PlasmaComponent is the per-element half.
	 *
	 * meq::NormalisedSource::freezePlasmaEdge() fixes the LABELS the pointwise
	 * test reads, and the test still reads the live `psi`: a point whose `psi`
	 * crosses the frozen level within a solve switches `F` on or off there, and
	 * at the frozen level `F` is not zero once the live `psi_bnd` has left the
	 * frozen one. So the residual jumps within a solve and the Newton tail
	 * alternates odd and even. This holds the ANSWER of the test instead: one
	 * flag per (element, point) of the source rule, taken from the state at
	 * which the support was frozen, at the frozen labels -- the same test,
	 * asked once.
	 *
	 * Plain data, MFEM-free like PlasmaComponent: `offsets` is a prefix sum of
	 * the rule's point count per element, so point `q` of element `e` is
	 * `inside[ offsets[ e ] + q ]`, the layout of
	 * meq::SourceIntegrator's conductor cache.
	 *
	 * **THE LABELS ARE KEPT WITH THE FLAGS**, so a source frozen afresh at
	 * other labels without a new decision is noticed by the reader rather than
	 * read against a membership decided for a different edge: decidedFor()
	 * is false then, and the reader keeps the pointwise test.
	 */
	class SupportMembership
	{
		public:
			/// Hold @a insideIn, one flag a point laid out by @a offsetsIn,
			/// decided at the frozen labels @a axis and @a boundary.
			/// @throws std::invalid_argument if the two do not describe each
			///         other.
			void decide( std::vector<int> offsetsIn, std::vector<char> insideIn,
			             double axis, double boundary )
			{
				if ( offsetsIn.empty() || offsetsIn.front() != 0
				     || static_cast<std::size_t>( offsetsIn.back() ) != insideIn.size() )
					throw std::invalid_argument( "meq::SupportMembership::decide: the offsets must be a prefix sum from zero ending at the flag count" );
				offsets = std::move( offsetsIn );
				inside = std::move( insideIn );
				axisLabel = axis;
				boundaryLabel = boundary;
				isDecided = true;
				++generationValue;
			}

			/// Hold nothing. The next reader takes the pointwise test.
			void clear()
			{
				if ( !isDecided )
					return;
				offsets.clear();
				inside.clear();
				isDecided = false;
				++generationValue;
			}

			/// Whether a membership is held at all.
			bool decided() const
			{
				return isDecided;
			}

			/**
			 * WHETHER THE SUPPORT IS FROZEN WITHIN A SOLVE, which is the only
			 * time a held membership is read: the solver's
			 * setPlasmaSupportFrozen() sets it. A decision outlives a thaw so
			 * that the outer loop's thaw-refresh-freeze sequence keeps the one
			 * it just made; it is not read while thawed.
			 */
			void hold( bool frozen )
			{
				if ( isHeld != frozen )
					++generationValue;
				isHeld = frozen;
			}

			/// What hold() last said.
			bool held() const
			{
				return isHeld;
			}

			/**
			 * WHETHER A READER TAKES THE HELD MEMBERSHIP: held, decided, and
			 * decided at the labels the source is frozen at now. A source whose
			 * edge is not frozen, or is frozen at other labels, keeps the
			 * pointwise test.
			 */
			bool inForce( bool edgeFrozen, double axis, double boundary ) const
			{
				return isHeld && edgeFrozen && decidedFor( axis, boundary );
			}

			/// Whether one is held AND was decided at exactly these labels.
			bool decidedFor( double axis, double boundary ) const
			{
				return isDecided && axis == axisLabel && boundary == boundaryLabel;
			}

			/// 1 inside, 0 outside, and -1 for a point the layout does not
			/// have -- a mesh or a rule that changed under it -- so the reader
			/// keeps the pointwise test there rather than reading a neighbour.
			int at( int element, int point ) const
			{
				if ( !isDecided || element < 0 || point < 0
				     || static_cast<std::size_t>( element ) + 1 >= offsets.size() )
					return -1;
				int const begin = offsets[ static_cast<std::size_t>( element ) ];
				if ( begin + point >= offsets[ static_cast<std::size_t>( element ) + 1 ] )
					return -1;
				return inside[ static_cast<std::size_t>( begin + point ) ] != 0 ? 1 : 0;
			}

			/// The elements the layout covers.
			int elements() const
			{
				return isDecided ? static_cast<int>( offsets.size() ) - 1 : 0;
			}

			/// The points the layout covers.
			int points() const
			{
				return isDecided ? static_cast<int>( inside.size() ) : 0;
			}

			/// How many points are held inside.
			int insideCount() const
			{
				int count = 0;
				for ( char flag : inside )
					count += flag != 0 ? 1 : 0;
				return count;
			}

			std::vector<int> const &pointOffsets() const
			{
				return offsets;
			}

			std::vector<char> const &flags() const
			{
				return inside;
			}

			double axis() const
			{
				return axisLabel;
			}

			double boundary() const
			{
				return boundaryLabel;
			}

			/// Moves on every decide(), every hold() that changes it and every
			/// clear() that drops something,
			/// so a copy elsewhere -- the device's -- can tell it is stale
			/// without comparing the flags.
			long generation() const
			{
				return generationValue;
			}

		private:
			std::vector<int> offsets;
			std::vector<char> inside;
			double axisLabel = 0.0;
			double boundaryLabel = 0.0;
			bool isDecided = false;
			bool isHeld = false;
			long generationValue = 0;
	};

}

#endif // MEQ_SUPPORTMEMBERSHIP_HPP
