#ifndef MEQ_CUTKERNELS_HPP
#define MEQ_CUTKERNELS_HPP

#include "CutRule.hpp"

#include "mfem.hpp"

#include <limits>

/**
 * @file
 *
 * EDGE-NEWTON-PLAN.md SECTION 5.3's K3 -- THE CUT RULE'S CONSTRUCTION ON ONE
 * ELEMENT -- AS ARITHMETIC A KERNEL CAN RUN, and its point expansion.
 *
 * **IT IS meq::CutRule's run() AND construct(), OPERATION FOR OPERATION, ON
 * THE SAME TABLES.** The tables are CutRule's own (CutRule::tables()), copied
 * to the device unchanged, and every expression below is the host's in the
 * host's order, so a construction here gives build()'s leaves and, expanded,
 * build()'s points to the bit wherever the arithmetic is IEEE and the
 * contraction is off -- which is what CutKernelsTests asserts, on the host and
 * under a Device. What differs is the shape of the work:
 *
 *   * BOUNDED. No allocation: the refinement's stack is a fixed array of
 *     cutStackCapacity children, and the leaves go into a caller's array of
 *     @a capacity. A construction that would need more -- a depth past the
 *     stack's, more leaves than the capacity, more volume points than the
 *     bound -- stops and says OVERFLOW, and the caller builds that element on
 *     the host with meq::CutRule, counts it and prints the count.
 *   * IN TWO HALVES. build() appends points as it certifies; here the
 *     construction records each LEAF -- an uncut child, or a cut child's
 *     corners and interface nodes -- and checks R5 and the sub-elements'
 *     Jacobians at the points without storing them; cutLeafPoint() then
 *     regenerates any one point of any leaf, by the same expression, so the
 *     expansion can run one thread per point. The checks are therefore made
 *     twice over the same arithmetic, which costs the maps once more and
 *     nothing in exactness.
 *
 * Templated on the scalar so the suite runs in double and in single in every
 * build, as CutRuleTests does; the solver instantiates mfem::real_t.
 */

namespace meq
{
	/// The deepest refinement the device's stack holds. A rule whose depth cap
	/// is above it builds every cut element on the host, counted: this is the
	/// stack's capacity, not the rule's depth (CutRuleOptions::maximumDepth).
	int constexpr cutStackDepth = 32;
	int constexpr cutStackCapacity = 3*cutStackDepth + 1;
	/// meq::CutRule's own ceilings on the degree and the interface order.
	int constexpr cutMaximumDegree = 12;
	int constexpr cutMaximumCoefficients = ( cutMaximumDegree + 1 )*( cutMaximumDegree + 2 )/2;
	int constexpr cutMaximumOrder = 16;

	/// What a leaf is: a child certified one-signed (or capped, or a chord
	/// below the floor), on the outside or the inside, or a cut child.
	enum class CutLeafKind : int
	{
		Outside = 0,
		Inside = 1,
		Cut = 2
	};

	/**
	 * ONE LEAF OF THE REFINEMENT: the child's corners in the root's frame and,
	 * for a cut child, which corner is alone, whether it is inside, and the
	 * interface element's nodes in the root's frame. The offsets are where
	 * its points start in the element's inside, outside and surface rules,
	 * which is build()'s order. No default member initialisers: a device
	 * array of these must be trivial.
	 */
	template< typename Real >
	struct CutLeaf
	{
		Real x[ 3 ];
		Real y[ 3 ];
		int kind;
		int lone;
		int loneInside;
		int insideBefore;
		int outsideBefore;
		int surfaceBefore;
		Real curveX[ cutMaximumOrder + 1 ];
		Real curveY[ cutMaximumOrder + 1 ];
	};

	/**
	 * WHAT ONE ELEMENT'S CONSTRUCTION DID: the certificate, whether it
	 * overflowed, its leaves and points, and meq::CutRuleCounts' fields, so a
	 * test can hold the two to each other. Trivial, for a device array.
	 */
	/// CutElementRecord::overflow where the element is the host's because the
	/// order ladder climbs there, not because a device bound was passed.
	constexpr int cutOverflowClimb = 2;

	struct CutElementRecord
	{
		int classification;  ///< a meq::CutClass
		int overflow;        ///< non-zero: the device stopped, build on the host;
		                     ///< cutOverflowClimb where the order ladder's
		                     ///< first rung would refine (CutTables::stopAtRefinement)
		int leaves;
		int inside;
		int outside;
		int surface;
		int levelSetEvaluations;
		int subdivisions;
		int deepest;
		int capped;
		int cutLeaves;
		int uncutLeaves;
		int snappedCorners;
		int snappedEdges;
		int interfaceRefinements;
		/// The device route's: the construction in double for the rule's own
		/// derivative placed other point counts, so the host builds it.
		int motionDiffers;
	};

	namespace cutkernel
	{
		template< typename Real >
		MFEM_HOST_DEVICE inline Real absolute( Real v )
		{
			return v < Real( 0 ) ? -v : v;
		}

		template< typename Real >
		MFEM_HOST_DEVICE inline Real larger( Real a, Real b )
		{
			// std::max's: the first unless the second is greater.
			return a < b ? b : a;
		}

		template< typename Real >
		MFEM_HOST_DEVICE inline Real smaller( Real a, Real b )
		{
			// std::min's: the first unless the second is less.
			return b < a ? b : a;
		}

		template< typename Real >
		MFEM_HOST_DEVICE inline bool finite( Real v )
		{
			return v == v && v - v == Real( 0 );
		}

		MFEM_HOST_DEVICE inline int indexOf( int d, int j, int l )
		{
			return l*( d + 1 ) - l*( l - 1 )/2 + j;
		}

		MFEM_HOST_DEVICE inline int countOf( int d )
		{
			return ( d + 1 )*( d + 2 )/2;
		}

		/// CutRule.cpp's reduce(): one de Casteljau step in place.
		template< typename Real >
		MFEM_HOST_DEVICE inline void reduce( Real *c, int d, Real w0, Real w1, Real w2 )
		{
			for ( int l = 0; l < d; ++l )
				for ( int j = 0; j + l < d; ++j )
					c[ indexOf( d - 1, j, l ) ] = w0*c[ indexOf( d, j, l ) ]
					                              + w1*c[ indexOf( d, j + 1, l ) ]
					                              + w2*c[ indexOf( d, j, l + 1 ) ];
		}

		/// CutRule.cpp's casteljau(): the value and the reference gradient.
		template< typename Real >
		MFEM_HOST_DEVICE inline Real casteljau( Real const *coefficients, int d, Real x, Real y,
		                                        Real *dx, Real *dy )
		{
			Real c[ cutMaximumCoefficients ];
			for ( int k = 0; k < countOf( d ); ++k )
				c[ k ] = coefficients[ k ];
			Real const w0 = Real( 1 ) - x - y;
			for ( int level = d; level > 1; --level )
				reduce( c, level, w0, x, y );
			Real const c0 = c[ indexOf( 1, 0, 0 ) ];
			Real const c1 = c[ indexOf( 1, 1, 0 ) ];
			Real const c2 = c[ indexOf( 1, 0, 1 ) ];
			if ( dx )
				*dx = Real( d )*( c1 - c0 );
			if ( dy )
				*dy = Real( d )*( c2 - c0 );
			return w0*c0 + x*c1 + y*c2;
		}

		/// CutRule.cpp's bernsteinValues(): every Bernstein basis function of
		/// degree @a d at ( x, y ), by indexOf( d, j, l ) -- each coefficient's
		/// derivative of the polynomial's value there.
		template< typename Real >
		MFEM_HOST_DEVICE inline void bernsteinValues( int d, Real x, Real y, Real *values )
		{
			Real powersW[ cutMaximumDegree + 1 ];
			Real powersX[ cutMaximumDegree + 1 ];
			Real powersY[ cutMaximumDegree + 1 ];
			Real factorial[ cutMaximumDegree + 1 ];
			Real const w = Real( 1 ) - x - y;
			powersW[ 0 ] = powersX[ 0 ] = powersY[ 0 ] = factorial[ 0 ] = Real( 1 );
			for ( int k = 1; k <= d; ++k )
			{
				powersW[ k ] = powersW[ k - 1 ]*w;
				powersX[ k ] = powersX[ k - 1 ]*x;
				powersY[ k ] = powersY[ k - 1 ]*y;
				factorial[ k ] = factorial[ k - 1 ]*Real( k );
			}
			for ( int l = 0; l <= d; ++l )
				for ( int j = 0; j + l <= d; ++j )
				{
					int const i = d - j - l;
					values[ indexOf( d, j, l ) ] = factorial[ d ]/( factorial[ i ]*factorial[ j ]*factorial[ l ] )
					                               *powersW[ i ]*powersX[ j ]*powersY[ l ];
				}
		}

		template< typename Real >
		MFEM_HOST_DEVICE inline void edgeOf( Real const *c, int d, int from, int to, Real *edge )
		{
			for ( int q = 0; q <= d; ++q )
			{
				int power[ 3 ] = { 0, 0, 0 };
				power[ from ] = d - q;
				power[ to ] = q;
				edge[ q ] = c[ indexOf( d, power[ 1 ], power[ 2 ] ) ];
			}
		}

		template< typename Real >
		MFEM_HOST_DEVICE inline int signChanges( Real const *values, int size )
		{
			int changes = 0;
			for ( int q = 0; q < size; ++q )
			{
				if ( !( values[ q ] > Real( 0 ) || values[ q ] < Real( 0 ) ) )
					return -1;
				if ( q > 0 && ( values[ q ] > Real( 0 ) ) != ( values[ q - 1 ] > Real( 0 ) ) )
					++changes;
			}
			return changes;
		}

		template< typename Real >
		MFEM_HOST_DEVICE inline Real univariate( Real const *edge, int d, Real t, Real &derivative )
		{
			Real c[ cutMaximumDegree + 1 ];
			for ( int q = 0; q <= cutMaximumDegree; ++q )
				c[ q ] = q <= d ? edge[ q ] : Real( 0 );
			for ( int level = d; level > 1; --level )
				for ( int q = 0; q < level; ++q )
					c[ q ] = ( Real( 1 ) - t )*c[ q ] + t*c[ q + 1 ];
			derivative = Real( d )*( c[ 1 ] - c[ 0 ] );
			return ( Real( 1 ) - t )*c[ 0 ] + t*c[ 1 ];
		}

		/// The level set along an edge's own polynomial, or along a search
		/// line cx + s N: CutRule.cpp's two lambdas as one functor.
		template< typename Real >
		struct LevelSetAlong
		{
			Real const *edge;      ///< the edge's coefficients, or null for a line
			Real const *local;     ///< the child's coefficients, for a line
			int degree;
			Real cx, cy, nx, ny;

			MFEM_HOST_DEVICE Real operator()( Real at, Real &derivative ) const
			{
				if ( edge )
					return univariate( edge, degree, at, derivative );
				Real gx = 0;
				Real gy = 0;
				Real const value = casteljau( local, degree, cx + at*nx, cy + at*ny, &gx, &gy );
				derivative = gx*nx + gy*ny;
				return value;
			}
		};

		/// CutRule.cpp's bracketedRoot(), operation for operation.
		template< typename Real >
		MFEM_HOST_DEVICE inline bool bracketedRoot( LevelSetAlong< Real > const &f, Real lo, Real hi, Real start,
		                                            Real &root, int &evaluations )
		{
			Real derivative = 0;
			Real flo = f( lo, derivative );
			++evaluations;
			bool const positiveAtLo = flo > Real( 0 );
			Real t = start;
			Real const epsilon = std::numeric_limits< Real >::epsilon();
			for ( int iteration = 0; iteration < 200; ++iteration )
			{
				Real const value = f( t, derivative );
				++evaluations;
				if ( value == Real( 0 ) )
				{
					root = t;
					return true;
				}
				if ( ( value > Real( 0 ) ) == positiveAtLo )
					lo = t;
				else
					hi = t;
				Real next = t - value/derivative;
				if ( !( next > smaller( lo, hi ) && next < larger( lo, hi ) ) || !finite( next ) )
					next = Real( 0.5 )*( lo + hi );
				Real const tolerance = Real( 4 )*epsilon*larger( Real( 1 ), absolute( next ) );
				if ( absolute( next - t ) <= tolerance || absolute( hi - lo ) <= tolerance )
				{
					root = next;
					return true;
				}
				t = next;
			}
			return false;
		}

		template< typename Real >
		struct Child
		{
			Real x[ 3 ];
			Real y[ 3 ];
			int depth;
		};

		/// CutRule.cpp's childCoefficients(): blossoming.
		template< typename Real >
		MFEM_HOST_DEVICE inline void childCoefficients( Real const *root, int n, Child< Real > const &child,
		                                                Real *into )
		{
			Real weights[ 3 ][ 3 ];
			for ( int v = 0; v < 3; ++v )
			{
				weights[ v ][ 0 ] = Real( 1 ) - child.x[ v ] - child.y[ v ];
				weights[ v ][ 1 ] = child.x[ v ];
				weights[ v ][ 2 ] = child.y[ v ];
			}
			int const count = countOf( n );
			Real work[ cutMaximumCoefficients ];
			for ( int a2 = 0; a2 <= n; ++a2 )
				for ( int a1 = 0; a1 + a2 <= n; ++a1 )
				{
					int const a0 = n - a1 - a2;
					for ( int k = 0; k < count; ++k )
						work[ k ] = root[ k ];
					int d = n;
					for ( int k = 0; k < a0; ++k, --d )
						reduce( work, d, weights[ 0 ][ 0 ], weights[ 0 ][ 1 ], weights[ 0 ][ 2 ] );
					for ( int k = 0; k < a1; ++k, --d )
						reduce( work, d, weights[ 1 ][ 0 ], weights[ 1 ][ 1 ], weights[ 1 ][ 2 ] );
					for ( int k = 0; k < a2; ++k, --d )
						reduce( work, d, weights[ 2 ][ 0 ], weights[ 2 ][ 1 ], weights[ 2 ][ 2 ] );
					into[ indexOf( n, a1, a2 ) ] = work[ 0 ];
				}
		}

		/// CutRule.cpp's snapCorners lambda (R1), with the edge marks a fixed
		/// array; @a snap is the root's, settings.vertexSnap times its scale.
		template< typename Real >
		MFEM_HOST_DEVICE inline void snapCorners( CutTables< Real > const &t, Real *c, Real snap,
		                                          CutElementRecord &record )
		{
			int const n = t.degree;
			int const count = t.count;
			Real local = 0;
			for ( int k = 0; k < count; ++k )
				local = larger( local, absolute( c[ k ] ) );
			Real const edgeSnap = t.vertexSnap*local;
			auto edgeIndex = [ n ]( int side, int s )
			{
				return side == 0 ? indexOf( n, n - s, s ) : ( side == 1 ? indexOf( n, 0, n - s ) : indexOf( n, s, 0 ) );
			};
			bool whole[ 3 ] = { false, false, false };
			for ( int side = 0; side < 3; ++side )
			{
				whole[ side ] = true;
				for ( int s = 0; s <= n && whole[ side ]; ++s )
					whole[ side ] = absolute( c[ edgeIndex( side, s ) ] ) <= edgeSnap;
			}
			if ( whole[ 0 ] || whole[ 1 ] || whole[ 2 ] )
			{
				bool onEdge[ cutMaximumCoefficients ];
				for ( int k = 0; k < count; ++k )
					onEdge[ k ] = false;
				for ( int side = 0; side < 3; ++side )
					if ( whole[ side ] )
						for ( int s = 0; s <= n; ++s )
							onEdge[ edgeIndex( side, s ) ] = true;
				bool restPositive = true;
				bool any = false;
				for ( int k = 0; k < count; ++k )
					if ( !onEdge[ k ] )
					{
						any = true;
						restPositive = restPositive && c[ k ] > Real( 0 );
					}
				Real const value = any && restPositive ? Real( 2 )*larger( snap, edgeSnap ) : -snap;
				for ( int k = 0; k < count; ++k )
					if ( onEdge[ k ] )
						c[ k ] = value;
				++record.snappedEdges;
			}
			int const corners[ 3 ] = { indexOf( n, 0, 0 ), indexOf( n, n, 0 ), indexOf( n, 0, n ) };
			for ( int corner : corners )
				if ( absolute( c[ corner ] ) <= snap )
				{
					c[ corner ] = -snap;
					++record.snappedCorners;
				}
		}

		/// One point of a cut leaf's surface rule: CutRule::construct()'s loop
		/// body, position, unit tangent's length and the reference normal.
		template< typename Real >
		MFEM_HOST_DEVICE inline void surfacePoint( CutTables< Real > const &t, Real const *curveX,
		                                           Real const *curveY, int g, Real &x, Real &y,
		                                           Real &tx, Real &ty )
		{
			int const m = t.order;
			x = 0;
			y = 0;
			tx = 0;
			ty = 0;
			for ( int i = 0; i <= m; ++i )
			{
				Real const value = t.curveValue[ g*( m + 1 ) + i ];
				Real const derivative = t.curveDerivative[ g*( m + 1 ) + i ];
				x += value*curveX[ i ];
				y += value*curveY[ i ];
				tx += derivative*curveX[ i ];
				ty += derivative*curveY[ i ];
			}
		}

		/// One point of a cut leaf's sub-triangle L, A, B: position and the
		/// map's Jacobian determinant.
		template< typename Real >
		MFEM_HOST_DEVICE inline void trianglePoint( CutTables< Real > const &t, Real loneX, Real loneY,
		                                            Real const *curveX, Real const *curveY, int g,
		                                            Real &x, Real &y, Real &determinant )
		{
			int const controls = t.order + 2;
			x = 0;
			y = 0;
			Real xa = 0, ya = 0, xb = 0, yb = 0;
			for ( int c = 0; c < controls; ++c )
			{
				Real const px = c == 0 ? loneX : curveX[ c - 1 ];
				Real const py = c == 0 ? loneY : curveY[ c - 1 ];
				int const at = g*controls + c;
				x += t.trianglePosition[ at ]*px;
				y += t.trianglePosition[ at ]*py;
				xa += t.triangleDa[ at ]*px;
				ya += t.triangleDa[ at ]*py;
				xb += t.triangleDb[ at ]*px;
				yb += t.triangleDb[ at ]*py;
			}
			determinant = xa*yb - xb*ya;
		}

		/// One point of a cut leaf's sub-quadrilateral i1, i2, B, A.
		template< typename Real >
		MFEM_HOST_DEVICE inline void quadPoint( CutTables< Real > const &t, Real p1x, Real p1y, Real p2x,
		                                        Real p2y, Real const *curveX, Real const *curveY, int g,
		                                        Real &x, Real &y, Real &determinant )
		{
			int const m = t.order;
			int const controls = m + 3;
			x = 0;
			y = 0;
			Real xa = 0, ya = 0, xb = 0, yb = 0;
			for ( int c = 0; c < controls; ++c )
			{
				Real px = 0;
				Real py = 0;
				if ( c == 0 )
				{
					px = p1x;
					py = p1y;
				}
				else if ( c == 1 )
				{
					px = p2x;
					py = p2y;
				}
				else
				{
					px = curveX[ m - ( c - 2 ) ];
					py = curveY[ m - ( c - 2 ) ];
				}
				int const at = g*controls + c;
				x += t.quadPosition[ at ]*px;
				y += t.quadPosition[ at ]*py;
				xa += t.quadDa[ at ]*px;
				ya += t.quadDa[ at ]*py;
				xb += t.quadDb[ at ]*px;
				yb += t.quadDb[ at ]*py;
			}
			determinant = xa*yb - xb*ya;
		}

		/**
		 * CutRule::construct() on one valid child, its points CHECKED and not
		 * stored: true with @a leaf filled as a cut leaf, or as an uncut one
		 * where R1's chord floor drops the sliver; false sends the child back
		 * to be refined, counted as build() counts it.
		 */
		template< typename Real >
		MFEM_HOST_DEVICE inline bool construct( CutTables< Real > const &t, Real const *root, Real const *local,
		                                        Child< Real > const &child, CutLeaf< Real > &leaf,
		                                        CutElementRecord &record, Real *curveMotion = nullptr )
		{
			int const n = t.degree;
			int const m = t.order;
			int const corner[ 3 ] = { indexOf( n, 0, 0 ), indexOf( n, n, 0 ), indexOf( n, 0, n ) };
			bool const positive[ 3 ] = { local[ corner[ 0 ] ] > Real( 0 ), local[ corner[ 1 ] ] > Real( 0 ),
			                             local[ corner[ 2 ] ] > Real( 0 ) };
			int lone = -1;
			if ( positive[ 0 ] != positive[ 1 ] && positive[ 0 ] != positive[ 2 ] )
				lone = 0;
			else if ( positive[ 1 ] != positive[ 0 ] && positive[ 1 ] != positive[ 2 ] )
				lone = 1;
			else if ( positive[ 2 ] != positive[ 0 ] && positive[ 2 ] != positive[ 1 ] )
				lone = 2;
			if ( lone < 0 )
				return false;
			int const i1 = ( lone + 1 )%3;
			int const i2 = ( lone + 2 )%3;

			Real edge1[ cutMaximumDegree + 1 ];
			Real edge2[ cutMaximumDegree + 1 ];
			Real edge3[ cutMaximumDegree + 1 ];
			edgeOf( local, n, lone, i1, edge1 );
			edgeOf( local, n, lone, i2, edge2 );
			edgeOf( local, n, i1, i2, edge3 );
			if ( signChanges( edge1, n + 1 ) != 1 || signChanges( edge2, n + 1 ) != 1
			     || signChanges( edge3, n + 1 ) != 0 )
				return false;

			Real const vx[ 3 ] = { 0, 1, 0 };
			Real const vy[ 3 ] = { 0, 0, 1 };

			auto crossing = [ & ]( Real const *coefficientsOnEdge, Real &at ) -> bool
			{
				LevelSetAlong< Real > const f{ coefficientsOnEdge, nullptr, n, 0, 0, 0, 0 };
				Real const f0 = coefficientsOnEdge[ 0 ];
				Real const f1 = coefficientsOnEdge[ n ];
				Real const start = f0/( f0 - f1 );
				return bracketedRoot< Real >( f, Real( 0 ), Real( 1 ), start, at, record.levelSetEvaluations );
			};
			Real t1 = 0;
			Real t2 = 0;
			if ( !crossing( edge1, t1 ) || !crossing( edge2, t2 ) )
				return false;
			Real const ax = vx[ lone ] + t1*( vx[ i1 ] - vx[ lone ] );
			Real const ay = vy[ lone ] + t1*( vy[ i1 ] - vy[ lone ] );
			Real const bx = vx[ lone ] + t2*( vx[ i2 ] - vx[ lone ] );
			Real const by = vy[ lone ] + t2*( vy[ i2 ] - vy[ lone ] );

			Real const mapAx = child.x[ 1 ] - child.x[ 0 ];
			Real const mapAy = child.y[ 1 ] - child.y[ 0 ];
			Real const mapBx = child.x[ 2 ] - child.x[ 0 ];
			Real const mapBy = child.y[ 2 ] - child.y[ 0 ];
			auto toRootX = [ & ]( Real x, Real y ) { return child.x[ 0 ] + mapAx*x + mapBx*y; };
			auto toRootY = [ & ]( Real x, Real y ) { return child.y[ 0 ] + mapAy*x + mapBy*y; };

			bool const loneInside = positive[ lone ];
			for ( int v = 0; v < 3; ++v )
			{
				leaf.x[ v ] = child.x[ v ];
				leaf.y[ v ] = child.y[ v ];
			}

			// R1: crossings closer than the floor are no cut.
			{
				Real const dx = toRootX( bx, by ) - toRootX( ax, ay );
				Real const dy = toRootY( bx, by ) - toRootY( ax, ay );
				if ( std::sqrt( dx*dx + dy*dy ) < t.chordFloor )
				{
					leaf.kind = static_cast< int >( loneInside ? CutLeafKind::Outside : CutLeafKind::Inside );
					++record.cutLeaves;
					return true;
				}
			}

			Real const chordX = bx - ax;
			Real const chordY = by - ay;
			Real const chordLength = std::sqrt( chordX*chordX + chordY*chordY );
			Real const normalX = -chordY/chordLength;
			Real const normalY = chordX/chordLength;

			{
				Real const w0 = -normalX - normalY;
				Real const w1 = normalX;
				Real const w2 = normalY;
				int sign = 0;
				for ( int l = 0; l < n; ++l )
					for ( int j = 0; j + l < n; ++j )
					{
						Real const value = w0*local[ indexOf( n, j, l ) ] + w1*local[ indexOf( n, j + 1, l ) ]
						                   + w2*local[ indexOf( n, j, l + 1 ) ];
						int const s = value > Real( 0 ) ? 1 : ( value < Real( 0 ) ? -1 : 0 );
						if ( s == 0 || ( sign != 0 && s != sign ) )
							return false;
						sign = s;
					}
			}

			Real nodeX[ cutMaximumOrder + 1 ];
			Real nodeY[ cutMaximumOrder + 1 ];
			nodeX[ 0 ] = ax;
			nodeY[ 0 ] = ay;
			nodeX[ m ] = bx;
			nodeY[ m ] = by;
			Real const infinity = std::numeric_limits< Real >::infinity();
			for ( int i = 1; i < m; ++i )
			{
				Real const fraction = Real( i )/Real( m );
				Real const cx = ax + fraction*chordX;
				Real const cy = ay + fraction*chordY;
				Real lo = -infinity;
				Real hi = infinity;
				auto clip = [ & ]( Real value, Real rate )
				{
					if ( rate > Real( 0 ) )
						lo = larger( lo, -value/rate );
					else if ( rate < Real( 0 ) )
						hi = smaller( hi, -value/rate );
				};
				clip( cx, normalX );
				clip( cy, normalY );
				clip( Real( 1 ) - cx - cy, -normalX - normalY );
				if ( !( lo <= Real( 0 ) && hi >= Real( 0 ) ) )
					return false;
				LevelSetAlong< Real > const f{ nullptr, local, n, cx, cy, normalX, normalY };
				Real derivative = 0;
				Real const atLo = f( lo, derivative );
				Real const atHi = f( hi, derivative );
				record.levelSetEvaluations += 2;
				if ( !( ( atLo > Real( 0 ) && atHi < Real( 0 ) ) || ( atLo < Real( 0 ) && atHi > Real( 0 ) ) ) )
					return false;
				Real s = 0;
				if ( !bracketedRoot< Real >( f, lo, hi, Real( 0 ), s, record.levelSetEvaluations ) )
					return false;
				nodeX[ i ] = cx + s*normalX;
				nodeY[ i ] = cy + s*normalY;
			}

			for ( int i = 0; i <= m; ++i )
			{
				leaf.curveX[ i ] = toRootX( nodeX[ i ], nodeY[ i ] );
				leaf.curveY[ i ] = toRootY( nodeX[ i ], nodeY[ i ] );
			}
			Real const loneX = child.x[ lone ];
			Real const loneY = child.y[ lone ];

			// The surface rule and R5, as build() appends it; nothing stored.
			for ( int g = 0; g < t.gauss; ++g )
			{
				Real x = 0, y = 0, tx = 0, ty = 0;
				surfacePoint( t, leaf.curveX, leaf.curveY, g, x, y, tx, ty );
				Real const speed = std::sqrt( tx*tx + ty*ty );
				if ( !( speed > Real( 0 ) ) )
				{
					++record.interfaceRefinements;
					return false;
				}
				if ( t.checkInterface )
				{
					Real gx = 0, gy = 0;
					Real const value = casteljau( root, n, x, y, &gx, &gy );
					++record.levelSetEvaluations;
					Real const gradient = std::sqrt( gx*gx + gy*gy );
					if ( !( absolute( value ) <= t.interfaceTolerance*gradient ) )
					{
						++record.interfaceRefinements;
						return false;
					}
				}
			}
			for ( int g = 0; g < t.rows; ++g )
			{
				Real x = 0, y = 0, determinant = 0;
				trianglePoint( t, loneX, loneY, leaf.curveX, leaf.curveY, g, x, y, determinant );
				if ( !( determinant > Real( 0 ) ) )
				{
					++record.interfaceRefinements;
					return false;
				}
			}
			for ( int g = 0; g < t.rows; ++g )
			{
				Real x = 0, y = 0, determinant = 0;
				quadPoint( t, child.x[ i1 ], child.y[ i1 ], child.x[ i2 ], child.y[ i2 ], leaf.curveX, leaf.curveY,
				           g, x, y, determinant );
				if ( !( determinant > Real( 0 ) ) )
				{
					++record.interfaceRefinements;
					return false;
				}
			}
			leaf.kind = static_cast< int >( CutLeafKind::Cut );
			leaf.lone = lone;
			leaf.loneInside = loneInside ? 1 : 0;
			++record.cutLeaves;

			/*
			 * THE RULE'S OWN DERIVATIVE, CutRule::construct()'s: each interface
			 * node's motion against each coefficient c_k of the root polynomial,
			 * by the implicit function theorem on the equation that placed it,
			 * in the child's frame and stored mapped to the root's, into
			 * @a curveMotion: X at node*count + k, then Y at ( m + 1 )*count +
			 * node*count + k. The same expressions in the same order as the host's.
			 */
			if ( curveMotion )
			{
				int const count = t.count;
				Real *const motionX = curveMotion;
				Real *const motionY = curveMotion + ( m + 1 )*count;
				Real basis[ cutMaximumCoefficients ];
				auto localGradient = [ & ]( Real lx, Real ly, Real &gx, Real &gy )
				{
					Real rx = 0;
					Real ry = 0;
					casteljau( root, n, toRootX( lx, ly ), toRootY( lx, ly ), &rx, &ry );
					gx = mapAx*rx + mapAy*ry;
					gy = mapBx*rx + mapBy*ry;
				};
				Real crossingX[ 2 ][ cutMaximumCoefficients ];
				Real crossingY[ 2 ][ cutMaximumCoefficients ];
				auto crossingMotion = [ & ]( Real lx, Real ly, Real ex, Real ey, int which )
				{
					bernsteinValues( n, toRootX( lx, ly ), toRootY( lx, ly ), basis );
					Real gx = 0;
					Real gy = 0;
					localGradient( lx, ly, gx, gy );
					Real const slope = gx*ex + gy*ey;
					for ( int k = 0; k < count; ++k )
					{
						Real const dt = -basis[ k ]/slope;
						crossingX[ which ][ k ] = dt*ex;
						crossingY[ which ][ k ] = dt*ey;
					}
				};
				crossingMotion( ax, ay, vx[ i1 ] - vx[ lone ], vy[ i1 ] - vy[ lone ], 0 );
				crossingMotion( bx, by, vx[ i2 ] - vx[ lone ], vy[ i2 ] - vy[ lone ], 1 );
				auto store = [ & ]( int node, int k, Real dx, Real dy )
				{
					motionX[ node*count + k ] = mapAx*dx + mapBx*dy;
					motionY[ node*count + k ] = mapAy*dx + mapBy*dy;
				};
				for ( int k = 0; k < count; ++k )
				{
					store( 0, k, crossingX[ 0 ][ k ], crossingY[ 0 ][ k ] );
					store( m, k, crossingX[ 1 ][ k ], crossingY[ 1 ][ k ] );
				}
				for ( int i = 1; i < m; ++i )
				{
					Real const fraction = Real( i )/Real( m );
					Real const cx = ax + fraction*chordX;
					Real const cy = ay + fraction*chordY;
					Real const s = ( nodeX[ i ] - cx )*normalX + ( nodeY[ i ] - cy )*normalY;
					bernsteinValues( n, toRootX( nodeX[ i ], nodeY[ i ] ), toRootY( nodeX[ i ], nodeY[ i ] ), basis );
					Real gx = 0;
					Real gy = 0;
					localGradient( nodeX[ i ], nodeY[ i ], gx, gy );
					Real const across = gx*normalX + gy*normalY;
					for ( int k = 0; k < count; ++k )
					{
						Real const dDx = crossingX[ 1 ][ k ] - crossingX[ 0 ][ k ];
						Real const dDy = crossingY[ 1 ][ k ] - crossingY[ 0 ][ k ];
						Real const along = ( chordX*dDx + chordY*dDy )/chordLength;
						Real const dNx = ( -dDy - normalX*along )/chordLength;
						Real const dNy = ( dDx - normalY*along )/chordLength;
						Real const dCx = crossingX[ 0 ][ k ] + fraction*dDx;
						Real const dCy = crossingY[ 0 ][ k ] + fraction*dDy;
						Real const ds = -( basis[ k ] + gx*( dCx + s*dNx ) + gy*( dCy + s*dNy ) )/across;
						store( i, k, dCx + ds*normalX + s*dNx, dCy + ds*normalY + s*dNy );
					}
				}
			}
			return true;
		}
	}

	/// The Reals one leaf's curve motion takes (cutRuleLeaves()'s @a motion):
	/// X and Y of each of the m + 1 interface nodes against each coefficient.
	template< typename Real >
	MFEM_HOST_DEVICE inline int cutLeafMotionStride( CutTables< Real > const &t )
	{
		return 2*( t.order + 1 )*t.count;
	}

	/**
	 * K3 ON ONE ELEMENT: meq::CutRule::build()'s refinement on the Bernstein
	 * coefficients @a coefficients (CutRule::bernsteinFromLattice()'s), its
	 * leaves into @a leaves (@a capacity of them) with each leaf's offsets
	 * into the element's three rules, and the certificate, the point counts
	 * and build()'s counts into @a record. @a pointBound caps the volume
	 * points, inside and outside together.
	 *
	 * OVERFLOW -- a depth past cutStackDepth, more leaves than @a capacity,
	 * more volume points than @a pointBound -- stops the construction with
	 * `record.overflow` set and the rest of the record meaningless: the
	 * caller builds that element on the host.
	 *
	 * With @a motion, each cut leaf's curve motion as well, at the leaf's
	 * slot times cutLeafMotionStride() (cutkernel::construct()); an uncut
	 * leaf's slot is not written.
	 */
	template< typename Real >
	MFEM_HOST_DEVICE inline void cutRuleLeaves( CutTables< Real > const &t, Real const *coefficients,
	                                            CutLeaf< Real > *leaves, int capacity, int pointBound,
	                                            CutElementRecord &record, Real *motion = nullptr )
	{
		using namespace cutkernel;
		record = CutElementRecord{};
		int const n = t.degree;
		int const count = t.count;
		if ( t.maximumDepth > cutStackDepth || n > cutMaximumDegree || t.order > cutMaximumOrder )
		{
			record.overflow = 1;
			return;
		}

		Real root[ cutMaximumCoefficients ];
		for ( int k = 0; k < count; ++k )
			root[ k ] = coefficients[ k ];
		Real scale = 0;
		bool isFinite = true;
		for ( int k = 0; k < count; ++k )
		{
			if ( !finite( root[ k ] ) )
				isFinite = false;
			scale = larger( scale, absolute( root[ k ] ) );
		}

		auto append = [ & ]( CutLeaf< Real > const &leaf ) -> bool
		{
			if ( record.leaves >= capacity )
			{
				record.overflow = 1;
				return false;
			}
			int volume = t.rows;
			int surface = 0;
			if ( leaf.kind == static_cast< int >( CutLeafKind::Cut ) )
			{
				volume = 2*t.rows;
				surface = t.gauss;
			}
			if ( record.inside + record.outside + volume > pointBound )
			{
				record.overflow = 1;
				return false;
			}
			CutLeaf< Real > &into = leaves[ record.leaves ];
			into = leaf;
			into.insideBefore = record.inside;
			into.outsideBefore = record.outside;
			into.surfaceBefore = record.surface;
			if ( leaf.kind == static_cast< int >( CutLeafKind::Cut ) )
			{
				record.inside += t.rows;
				record.outside += t.rows;
				record.surface += surface;
			}
			else if ( leaf.kind == static_cast< int >( CutLeafKind::Inside ) )
				record.inside += t.rows;
			else
				record.outside += t.rows;
			++record.leaves;
			return true;
		};

		cutkernel::Child< Real > const whole{ { 0, 1, 0 }, { 0, 0, 1 }, 0 };
		auto uncut = [ & ]( cutkernel::Child< Real > const &child, bool inside ) -> bool
		{
			CutLeaf< Real > leaf{};
			for ( int v = 0; v < 3; ++v )
			{
				leaf.x[ v ] = child.x[ v ];
				leaf.y[ v ] = child.y[ v ];
			}
			leaf.kind = static_cast< int >( inside ? CutLeafKind::Inside : CutLeafKind::Outside );
			return append( leaf );
		};

		if ( !isFinite || !( scale > Real( 0 ) ) )
		{
			uncut( whole, false );
			record.classification = static_cast< int >( CutClass::Outside );
			return;
		}

		int const corners[ 3 ] = { indexOf( n, 0, 0 ), indexOf( n, n, 0 ), indexOf( n, 0, n ) };
		Real const snap = t.vertexSnap*scale;
		snapCorners( t, root, snap, record );

		bool anyInside = false;
		bool anyOutside = false;
		bool anyCut = false;

		cutkernel::Child< Real > stack[ cutStackCapacity ];
		int top = 0;
		stack[ top++ ] = whole;
		Real local[ cutMaximumCoefficients ];

		while ( top > 0 )
		{
			cutkernel::Child< Real > const child = stack[ --top ];
			record.deepest = record.deepest < child.depth ? child.depth : record.deepest;

			if ( child.depth == 0 )
				for ( int k = 0; k < count; ++k )
					local[ k ] = root[ k ];
			else
			{
				childCoefficients( root, n, child, local );
				snapCorners( t, local, snap, record );
			}

			bool allPositive = true;
			bool allNegative = true;
			Real sum = 0;
			for ( int k = 0; k < count; ++k )
			{
				Real const value = local[ k ];
				allPositive = allPositive && value > Real( 0 );
				allNegative = allNegative && value < Real( 0 );
				sum += value;
			}

			if ( allPositive || allNegative )
			{
				anyInside = anyInside || allPositive;
				anyOutside = anyOutside || allNegative;
				++record.uncutLeaves;
				if ( !uncut( child, allPositive ) )
					return;
				continue;
			}

			bool const cornersDiffer = ( local[ corners[ 0 ] ] > Real( 0 ) ) != ( local[ corners[ 1 ] ] > Real( 0 ) )
			                           || ( local[ corners[ 0 ] ] > Real( 0 ) ) != ( local[ corners[ 2 ] ] > Real( 0 ) );

			if ( cornersDiffer )
			{
				CutLeaf< Real > leaf{};
				// The motion into the slot append() gives the leaf.
				Real *const leafMotion = motion && record.leaves < capacity
				                         ? motion + record.leaves*cutLeafMotionStride( t ) : nullptr;
				if ( cutkernel::construct( t, root, local, child, leaf, record, leafMotion ) )
				{
					anyCut = true;
					if ( !append( leaf ) )
						return;
					continue;
				}
				// The order ladder's first rung: an interface that wants
				// refining is a higher rung's, the host's to build.
				if ( t.stopAtRefinement != 0 && record.interfaceRefinements > 0 )
				{
					record.overflow = cutOverflowClimb;
					return;
				}
			}

			if ( child.depth >= t.maximumDepth )
			{
				++record.capped;
				anyCut = true;
				if ( !uncut( child, sum > Real( 0 ) ) )
					return;
				continue;
			}

			if ( top + 4 > cutStackCapacity )
			{
				record.overflow = 1;
				return;
			}
			++record.subdivisions;
			Real const mx[ 3 ] = { Real( 0.5 )*( child.x[ 0 ] + child.x[ 1 ] ), Real( 0.5 )*( child.x[ 1 ] + child.x[ 2 ] ),
			                       Real( 0.5 )*( child.x[ 2 ] + child.x[ 0 ] ) };
			Real const my[ 3 ] = { Real( 0.5 )*( child.y[ 0 ] + child.y[ 1 ] ), Real( 0.5 )*( child.y[ 1 ] + child.y[ 2 ] ),
			                       Real( 0.5 )*( child.y[ 2 ] + child.y[ 0 ] ) };
			int const depth = child.depth + 1;
			stack[ top++ ] = { { child.x[ 0 ], mx[ 0 ], mx[ 2 ] }, { child.y[ 0 ], my[ 0 ], my[ 2 ] }, depth };
			stack[ top++ ] = { { mx[ 0 ], child.x[ 1 ], mx[ 1 ] }, { my[ 0 ], child.y[ 1 ], my[ 1 ] }, depth };
			stack[ top++ ] = { { mx[ 2 ], mx[ 1 ], child.x[ 2 ] }, { my[ 2 ], my[ 1 ], child.y[ 2 ] }, depth };
			stack[ top++ ] = { { mx[ 0 ], mx[ 1 ], mx[ 2 ] }, { my[ 0 ], my[ 1 ], my[ 2 ] }, depth };
		}

		CutClass classification = CutClass::Outside;
		if ( anyCut || ( anyInside && anyOutside ) )
			classification = CutClass::Cut;
		else if ( anyInside )
			classification = CutClass::Inside;
		record.classification = static_cast< int >( classification );
	}

	/**
	 * K1's certificate on one element (CutRule::classify()): the refinement
	 * stopped at the first child whose corners differ. -1 where the device's
	 * stack is too shallow for the rule's depth, which the caller certifies
	 * on the host.
	 */
	template< typename Real >
	MFEM_HOST_DEVICE inline int cutRuleClassify( CutTables< Real > const &t, Real const *coefficients )
	{
		using namespace cutkernel;
		int const n = t.degree;
		int const count = t.count;
		if ( t.maximumDepth > cutStackDepth || n > cutMaximumDegree )
			return -1;
		CutElementRecord record{};
		Real root[ cutMaximumCoefficients ];
		Real scale = 0;
		bool isFinite = true;
		for ( int k = 0; k < count; ++k )
		{
			root[ k ] = coefficients[ k ];
			if ( !finite( root[ k ] ) )
				isFinite = false;
			scale = larger( scale, absolute( root[ k ] ) );
		}
		if ( !isFinite || !( scale > Real( 0 ) ) )
			return static_cast< int >( CutClass::Outside );
		int const corners[ 3 ] = { indexOf( n, 0, 0 ), indexOf( n, n, 0 ), indexOf( n, 0, n ) };
		Real const snap = t.vertexSnap*scale;
		snapCorners( t, root, snap, record );
		bool anyInside = false;
		bool anyOutside = false;
		bool anyCut = false;
		cutkernel::Child< Real > stack[ cutStackCapacity ];
		int top = 0;
		stack[ top++ ] = { { 0, 1, 0 }, { 0, 0, 1 }, 0 };
		Real local[ cutMaximumCoefficients ];
		while ( top > 0 )
		{
			cutkernel::Child< Real > const child = stack[ --top ];
			if ( child.depth == 0 )
				for ( int k = 0; k < count; ++k )
					local[ k ] = root[ k ];
			else
			{
				childCoefficients( root, n, child, local );
				snapCorners( t, local, snap, record );
			}
			bool allPositive = true;
			bool allNegative = true;
			for ( int k = 0; k < count; ++k )
			{
				allPositive = allPositive && local[ k ] > Real( 0 );
				allNegative = allNegative && local[ k ] < Real( 0 );
			}
			if ( allPositive || allNegative )
			{
				anyInside = anyInside || allPositive;
				anyOutside = anyOutside || allNegative;
				continue;
			}
			bool const cornersDiffer = ( local[ corners[ 0 ] ] > Real( 0 ) ) != ( local[ corners[ 1 ] ] > Real( 0 ) )
			                           || ( local[ corners[ 0 ] ] > Real( 0 ) ) != ( local[ corners[ 2 ] ] > Real( 0 ) );
			if ( cornersDiffer )
			{
				anyCut = true;
				break;
			}
			if ( child.depth >= t.maximumDepth )
			{
				anyCut = true;
				continue;
			}
			if ( top + 4 > cutStackCapacity )
				return -1;
			Real const mx[ 3 ] = { Real( 0.5 )*( child.x[ 0 ] + child.x[ 1 ] ), Real( 0.5 )*( child.x[ 1 ] + child.x[ 2 ] ),
			                       Real( 0.5 )*( child.x[ 2 ] + child.x[ 0 ] ) };
			Real const my[ 3 ] = { Real( 0.5 )*( child.y[ 0 ] + child.y[ 1 ] ), Real( 0.5 )*( child.y[ 1 ] + child.y[ 2 ] ),
			                       Real( 0.5 )*( child.y[ 2 ] + child.y[ 0 ] ) };
			int const depth = child.depth + 1;
			stack[ top++ ] = { { child.x[ 0 ], mx[ 0 ], mx[ 2 ] }, { child.y[ 0 ], my[ 0 ], my[ 2 ] }, depth };
			stack[ top++ ] = { { mx[ 0 ], child.x[ 1 ], mx[ 1 ] }, { my[ 0 ], child.y[ 1 ], my[ 1 ] }, depth };
			stack[ top++ ] = { { mx[ 2 ], mx[ 1 ], child.x[ 2 ] }, { my[ 2 ], my[ 1 ], child.y[ 2 ] }, depth };
			stack[ top++ ] = { { mx[ 0 ], mx[ 1 ], mx[ 2 ] }, { my[ 0 ], my[ 1 ], my[ 2 ] }, depth };
		}
		if ( anyCut || ( anyInside && anyOutside ) )
			return static_cast< int >( CutClass::Cut );
		return static_cast< int >( anyInside ? CutClass::Inside : CutClass::Outside );
	}

	/// The pieces cutBoundaryCrossings() may hold at once: a halving to
	/// CutRuleOptions::chordFloor is 33 levels deep at double's derived floor
	/// (sqrt( eps )/100) and 19 at single's, and a depth-first walk holds one
	/// more piece than its depth.
	int constexpr cutCrossingStack = 64;

	/**
	 * CutRule::boundaryCrossings(), operation for operation: the sign changes
	 * along each edge after R1's snap, Descartes' rule in Bernstein form on
	 * each piece and de Casteljau's halving where it says more than one, to a
	 * piece shorter than chordFloor, where the change between its ends
	 * decides. -1 where the walk outgrows cutCrossingStack, which the caller
	 * counts on the host.
	 */
	template< typename Real >
	MFEM_HOST_DEVICE inline int cutBoundaryCrossings( CutTables< Real > const &t, Real const *coefficients )
	{
		using namespace cutkernel;
		int const n = t.degree;
		int const count = t.count;
		if ( n > cutMaximumDegree )
			return -1;
		Real root[ cutMaximumCoefficients ];
		Real scale = 0;
		for ( int k = 0; k < count; ++k )
		{
			root[ k ] = coefficients[ k ];
			if ( !finite( root[ k ] ) )
				return 0;
			scale = larger( scale, absolute( root[ k ] ) );
		}
		if ( !( scale > Real( 0 ) ) )
			return 0;
		CutElementRecord unused{};
		snapCorners( t, root, t.vertexSnap*scale, unused );

		struct Piece
		{
			Real c[ cutMaximumDegree + 1 ];
			Real length;
		};
		Piece stack[ cutCrossingStack ];
		int total = 0;
		int const from[ 3 ] = { 0, 1, 2 };
		int const to[ 3 ] = { 1, 2, 0 };
		for ( int side = 0; side < 3; ++side )
		{
			int top = 0;
			stack[ 0 ].length = Real( 1 );
			edgeOf( root, n, from[ side ], to[ side ], stack[ 0 ].c );
			top = 1;
			while ( top > 0 )
			{
				Piece const piece = stack[ --top ];
				int v = 0;
				for ( int q = 1; q <= n; ++q )
					if ( ( piece.c[ q ] > Real( 0 ) ) != ( piece.c[ q - 1 ] > Real( 0 ) ) )
						++v;
				if ( v <= 1 )
				{
					total += v;
					continue;
				}
				if ( piece.length < t.chordFloor )
				{
					total += ( piece.c[ 0 ] > Real( 0 ) ) != ( piece.c[ n ] > Real( 0 ) ) ? 1 : 0;
					continue;
				}
				if ( top + 2 > cutCrossingStack )
					return -1;
				// de Casteljau at one half, left then right, as the host
				// pushes them.
				Piece &left = stack[ top ];
				Piece &right = stack[ top + 1 ];
				left.length = right.length = Real( 0.5 )*piece.length;
				Real work[ cutMaximumDegree + 1 ];
				for ( int q = 0; q <= n; ++q )
					work[ q ] = piece.c[ q ];
				left.c[ 0 ] = work[ 0 ];
				right.c[ n ] = work[ n ];
				for ( int level = 1; level <= n; ++level )
				{
					for ( int q = 0; q + level <= n; ++q )
						work[ q ] = Real( 0.5 )*( work[ q ] + work[ q + 1 ] );
					left.c[ level ] = work[ 0 ];
					right.c[ n - level ] = work[ n - level ];
				}
				top += 2;
			}
		}
		return total;
	}

	/// Which of a leaf's rules point @a index is in, and where in it.
	enum class CutRuleSide : int
	{
		Inside = 0,
		Outside = 1,
		Surface = 2
	};

	/// The number of points a leaf carries, volume and surface together.
	template< typename Real >
	MFEM_HOST_DEVICE inline int cutLeafPointCount( CutTables< Real > const &t, CutLeaf< Real > const &leaf )
	{
		return leaf.kind == static_cast< int >( CutLeafKind::Cut ) ? 2*t.rows + t.gauss : t.rows;
	}

	/**
	 * POINT @a index OF A LEAF, by build()'s expression: an uncut leaf's
	 * collapsed rule, or a cut leaf's surface points (index < p), then its
	 * sub-triangle's, then its sub-quadrilateral's. @a side is which rule it
	 * belongs to and @a at its index in the element's rule there; the normal
	 * is set on a surface point only.
	 */
	template< typename Real >
	MFEM_HOST_DEVICE inline void cutLeafPoint( CutTables< Real > const &t, CutLeaf< Real > const &leaf, int index,
	                                           int &side, int &at, Real &x, Real &y, Real &weight, Real &normalX,
	                                           Real &normalY )
	{
		using namespace cutkernel;
		normalX = 0;
		normalY = 0;
		if ( leaf.kind != static_cast< int >( CutLeafKind::Cut ) )
		{
			Real const ax = leaf.x[ 1 ] - leaf.x[ 0 ];
			Real const ay = leaf.y[ 1 ] - leaf.y[ 0 ];
			Real const bx = leaf.x[ 2 ] - leaf.x[ 0 ];
			Real const by = leaf.y[ 2 ] - leaf.y[ 0 ];
			Real const determinant = ax*by - ay*bx;
			Real const a = t.fullA[ index ];
			Real const b = t.fullB[ index ];
			x = leaf.x[ 0 ] + ax*a + bx*b;
			y = leaf.y[ 0 ] + ay*a + by*b;
			weight = t.triangleWeight[ index ]*determinant;
			bool const inside = leaf.kind == static_cast< int >( CutLeafKind::Inside );
			side = static_cast< int >( inside ? CutRuleSide::Inside : CutRuleSide::Outside );
			at = ( inside ? leaf.insideBefore : leaf.outsideBefore ) + index;
			return;
		}
		if ( index < t.gauss )
		{
			Real tx = 0, ty = 0;
			surfacePoint( t, leaf.curveX, leaf.curveY, index, x, y, tx, ty );
			Real const speed = std::sqrt( tx*tx + ty*ty );
			Real nx = -ty/speed;
			Real ny = tx/speed;
			if ( !leaf.loneInside )
			{
				nx = -nx;
				ny = -ny;
			}
			weight = t.curveWeight[ index ]*speed;
			normalX = nx;
			normalY = ny;
			side = static_cast< int >( CutRuleSide::Surface );
			at = leaf.surfaceBefore + index;
			return;
		}
		int const lone = leaf.lone;
		Real determinant = 0;
		if ( index < t.gauss + t.rows )
		{
			int const g = index - t.gauss;
			trianglePoint( t, leaf.x[ lone ], leaf.y[ lone ], leaf.curveX, leaf.curveY, g, x, y, determinant );
			weight = t.triangleWeight[ g ]*determinant;
			bool const inside = leaf.loneInside != 0;
			side = static_cast< int >( inside ? CutRuleSide::Inside : CutRuleSide::Outside );
			at = ( inside ? leaf.insideBefore : leaf.outsideBefore ) + g;
			return;
		}
		int const g = index - t.gauss - t.rows;
		int const i1 = ( lone + 1 )%3;
		int const i2 = ( lone + 2 )%3;
		quadPoint( t, leaf.x[ i1 ], leaf.y[ i1 ], leaf.x[ i2 ], leaf.y[ i2 ], leaf.curveX, leaf.curveY, g, x, y,
		           determinant );
		weight = t.quadWeight[ g ]*determinant;
		bool const inside = leaf.loneInside == 0;
		side = static_cast< int >( inside ? CutRuleSide::Inside : CutRuleSide::Outside );
		at = ( inside ? leaf.insideBefore : leaf.outsideBefore ) + g;
	}

	/**
	 * THE MOTION OF POINT @a index OF A LEAF against each of the element's
	 * t.count coefficients, CutRule::construct()'s pointMotion(): @a dx, @a dy
	 * and @a dw, each t.count long, from the leaf's curve motion @a leafMotion
	 * (cutRuleLeaves()'s, at the leaf's slot). Zero on an uncut leaf, whose
	 * points do not move with the level set, and on a surface point, which
	 * the rule's own derivative does not read.
	 */
	template< typename Real >
	MFEM_HOST_DEVICE inline void cutLeafPointMotion( CutTables< Real > const &t, CutLeaf< Real > const &leaf,
	                                                 Real const *leafMotion, int index, Real *dx, Real *dy, Real *dw )
	{
		int const count = t.count;
		for ( int k = 0; k < count; ++k )
		{
			dx[ k ] = 0;
			dy[ k ] = 0;
			dw[ k ] = 0;
		}
		if ( leaf.kind != static_cast< int >( CutLeafKind::Cut ) || index < t.gauss )
			return;
		int const m = t.order;
		Real const *const motionX = leafMotion;
		Real const *const motionY = leafMotion + ( m + 1 )*count;
		int const lone = leaf.lone;
		bool const triangle = index < t.gauss + t.rows;
		int const g = triangle ? index - t.gauss : index - t.gauss - t.rows;
		int const controls = triangle ? m + 2 : m + 3;
		Real const *const position = ( triangle ? t.trianglePosition : t.quadPosition ) + g*controls;
		Real const *const da = ( triangle ? t.triangleDa : t.quadDa ) + g*controls;
		Real const *const db = ( triangle ? t.triangleDb : t.quadDb ) + g*controls;
		Real const weight = triangle ? t.triangleWeight[ g ] : t.quadWeight[ g ];
		int const i1 = ( lone + 1 )%3;
		int const i2 = ( lone + 2 )%3;
		// Control c's position, and its interface node: -1 for a fixed corner.
		auto control = [ & ]( int c, Real &px, Real &py ) -> int
		{
			if ( triangle )
			{
				if ( c == 0 )
				{
					px = leaf.x[ lone ];
					py = leaf.y[ lone ];
					return -1;
				}
				px = leaf.curveX[ c - 1 ];
				py = leaf.curveY[ c - 1 ];
				return c - 1;
			}
			if ( c < 2 )
			{
				int const v = c == 0 ? i1 : i2;
				px = leaf.x[ v ];
				py = leaf.y[ v ];
				return -1;
			}
			px = leaf.curveX[ m - ( c - 2 ) ];
			py = leaf.curveY[ m - ( c - 2 ) ];
			return m - ( c - 2 );
		};
		// The map's rows at the point, as trianglePoint() and quadPoint() take them.
		Real xa = 0, ya = 0, xb = 0, yb = 0;
		for ( int c = 0; c < controls; ++c )
		{
			Real px = 0, py = 0;
			control( c, px, py );
			xa += da[ c ]*px;
			ya += da[ c ]*py;
			xb += db[ c ]*px;
			yb += db[ c ]*py;
		}
		for ( int k = 0; k < count; ++k )
		{
			Real px = 0, py = 0, pxa = 0, pya = 0, pxb = 0, pyb = 0;
			for ( int c = 0; c < controls; ++c )
			{
				Real cx = 0, cy = 0;
				int const node = control( c, cx, cy );
				if ( node < 0 )
					continue;
				Real const mx = motionX[ node*count + k ];
				Real const my = motionY[ node*count + k ];
				px += position[ c ]*mx;
				py += position[ c ]*my;
				pxa += da[ c ]*mx;
				pya += da[ c ]*my;
				pxb += db[ c ]*mx;
				pyb += db[ c ]*my;
			}
			dx[ k ] = px;
			dy[ k ] = py;
			dw[ k ] = weight*( pxa*yb + xa*pyb - pxb*ya - xb*pya );
		}
	}

	/// Bernstein coefficients from lattice values: CutRule::bernsteinFromLattice().
	template< typename Real >
	MFEM_HOST_DEVICE inline void cutBernstein( CutTables< Real > const &t, Real const *values, Real *coefficients )
	{
		for ( int row = 0; row < t.count; ++row )
		{
			Real sum = 0;
			for ( int k = 0; k < t.count; ++k )
				sum += t.latticeInverse[ row*t.count + k ]*values[ k ];
			coefficients[ row ] = sum;
		}
	}

	/**
	 * NEUMAIER'S COMPENSATED SUM, ONE TERM: SourceIntegrator's CompensatedSum
	 * on one entry, operation for operation, so an ordered loop of these is
	 * the host's sum to the bit given the same terms.
	 */
	template< typename Real >
	MFEM_HOST_DEVICE inline void compensatedAdd( Real &sum, Real &compensation, Real term )
	{
		Real const t = sum + term;
		compensation += cutkernel::absolute( sum ) >= cutkernel::absolute( term ) ? ( sum - t ) + term
		                                                                           : ( term - t ) + sum;
		sum = t;
	}
}

#endif
