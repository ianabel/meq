#ifndef MEQ_SOURCE_RULE_HPP
#define MEQ_SOURCE_RULE_HPP

#include "mfem.hpp"

#include <stdexcept>
#include <string>

namespace meq
{
	/// Whether every point of @a rule lies strictly inside the reference
	/// @a geometry: no coordinate, barycentric or tensor, at 0 or 1. TRUE for
	/// a geometry this does not know, which keeps the rule it is given.
	inline bool ruleIsStrictlyInterior( mfem::Geometry::Type geometry, mfem::IntegrationRule const &rule )
	{
		for ( int i = 0; i < rule.GetNPoints(); ++i )
		{
			mfem::IntegrationPoint const &ip = rule.IntPoint( i );
			switch ( geometry )
			{
				case mfem::Geometry::TRIANGLE:
					if ( !( ip.x > 0.0 && ip.y > 0.0 && 1.0 - ip.x - ip.y > 0.0 ) )
						return false;
					break;
				case mfem::Geometry::SQUARE:
					if ( !( ip.x > 0.0 && ip.x < 1.0 && ip.y > 0.0 && ip.y < 1.0 ) )
						return false;
					break;
				default:
					return true;
			}
		}
		return true;
	}

	/**
	 * **THE SOURCE RULE'S ORDER: THE LEAST ORDER AT LEAST @a order WHOSE MFEM
	 * RULE ON @a geometry HAS NO POINT ON THE ELEMENT'S BOUNDARY.**
	 *
	 * The source integrand is `f/R`, and on a mesh reaching the axis an element
	 * has an edge ON `R = 0`, where a point is `0/0` (NaN) wherever `f` vanishes
	 * on the axis and infinite wherever it does not, and the bordered Newton
	 * refuses its first step. MFEM's
	 * symmetric triangle rule of order 16 puts three of its 55 points at the
	 * edges' midpoints (the only one of orders 1 to 25 with a point on an
	 * edge), so at `2k + OrderW + extra = 16` -- `k = 2` at `extra = 12`,
	 * `k = 6` at the default 4 -- that rule would put the residual of every
	 * mesh reaching the axis at NaN (MEASUREMENTS.md M-680).
	 * The rule returned at the order this gives integrates every polynomial
	 * the asked-for order does, so it is never a coarser rule.
	 *
	 * EVERY SITE BUILDING THE SOURCE RULE TAKES ITS ORDER FROM HERE -- the
	 * integrator, the residual's derivative columns, the quadrature table, the
	 * device routes -- because the derivative of the assembled residual has to
	 * be taken on the points it was assembled on. The search ends at @a order
	 * plus @a reach and refuses past it.
	 */
	inline int sourceRuleOrder( mfem::Geometry::Type geometry, int order, int reach = 8 )
	{
		for ( int candidate = order; candidate <= order + reach; ++candidate )
			if ( ruleIsStrictlyInterior( geometry, mfem::IntRules.Get( geometry, candidate ) ) )
				return candidate;
		throw std::runtime_error( "meq::sourceRuleOrder: MFEM has no rule of order " + std::to_string( order )
		                          + " to " + std::to_string( order + reach ) + " on geometry "
		                          + std::to_string( static_cast<int>( geometry ) )
		                          + " with every point inside the element, and the source integrand f/R is "
		                            "0/0 on the axis" );
	}
}

#endif
