#include "CriticalPoints.hpp"
#include "AxisSearch.hpp"
#include "Crossings.hpp"

#include <cstdlib>

#include "ConductorField.hpp"
#include "Threading.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

/*
 * The implementation of stage IN-A. CriticalPoints.hpp
 * carries the argument; this file carries the arithmetic, and comments here are
 * confined to the places where the arithmetic is not the obvious transcription
 * of it.
 */

namespace
{

	double const twoPi = 6.283185307179586476925286766559;

	/// A 2x2 solve, by Cramer. Returns false on a singular matrix, which for
	/// Newton on q = 0 means the point is degenerate and there is no step to
	/// take -- not an error, just a place to stop.
	bool solveTwoByTwo( double const matrix[ 2 ][ 2 ], double const rhs[ 2 ],
	                    double solution[ 2 ] )
	{
		double const det = matrix[ 0 ][ 0 ]*matrix[ 1 ][ 1 ]
		                   - matrix[ 0 ][ 1 ]*matrix[ 1 ][ 0 ];
		if ( !( std::abs( det ) > 0.0 ) )
			return false;

		solution[ 0 ] = (  matrix[ 1 ][ 1 ]*rhs[ 0 ] - matrix[ 0 ][ 1 ]*rhs[ 1 ] )/det;
		solution[ 1 ] = ( -matrix[ 1 ][ 0 ]*rhs[ 0 ] + matrix[ 0 ][ 0 ]*rhs[ 1 ] )/det;
		return true;
	}

	/// The signed angular increment from @a from to @a to, folded into
	/// ( -pi, pi ]. This is the branch choice that makes a turning number a
	/// turning number: it assumes the walk resolves the rotation, and
	/// IndexAudit::worstTurn is what says whether that assumption held.
	double angleStep( double from, double to )
	{
		double delta = to - from;
		while ( delta > M_PI )
			delta -= twoPi;
		while ( delta <= -M_PI )
			delta += twoPi;
		return delta;
	}

	mfem::IntegrationPoint referencePoint( double x, double y )
	{
		mfem::IntegrationPoint ip;
		ip.Init( 0 );
		ip.Set2( x, y );
		return ip;
	}

}

namespace meq
{

	char const *criticalPointName( CriticalPointType type )
	{
		switch ( type )
		{
			case CriticalPointType::Maximum:
				return "maximum";
			case CriticalPointType::Minimum:
				return "minimum";
			case CriticalPointType::Saddle:
				return "saddle";
			case CriticalPointType::Degenerate:
				break;
		}
		return "degenerate";
	}

	int criticalPointIndex( CriticalPointType type )
	{
		switch ( type )
		{
			case CriticalPointType::Maximum:
			case CriticalPointType::Minimum:
				return 1;
			case CriticalPointType::Saddle:
				return -1;
			case CriticalPointType::Degenerate:
				break;
		}
		return 0;
	}

	int eulerCharacteristic( mfem::Mesh &mesh )
	{
		// V - E + F. GetNEdges() is only populated once the edge table has been
		// built, which GetNEdges() itself does not do -- Mesh::GetNEdges returns
		// the cached count, and on a freshly constructed 2D mesh that count is
		// already set by Mesh::FinalizeTopology. Asking for the edge-to-vertex
		// table is the cheap way to be sure rather than to assume.
		mesh.GetEdgeVertexTable();
		return mesh.GetNV() - mesh.GetNEdges() + mesh.GetNE();
	}

	CriticalPointFinder::CriticalPointFinder( GradShafranovSolver const &solverIn )
		: CriticalPointFinder( solverIn.flux(), solverIn.potential() )
	{
		// The solver knows whether the split is in use, so a finder built from
		// one never has to be told separately -- which is what stops a caller
		// searching the remainder for a physical axis by forgetting a line.
		setConductorField( solverIn.conductorField() );
		coordinates = &solverIn.coordinateField();
	}

	CriticalPointFinder::CriticalPointFinder( GradShafranovSolver const &solverIn,
	                                          mfem::GridFunction const &fluxIn )
		: CriticalPointFinder( fluxIn, solverIn.potential() )
	{
		if ( fluxIn.FESpace() != solverIn.flux().FESpace() )
			throw std::invalid_argument( "CriticalPointFinder: the flux must be on the solver's flux space" );
		setConductorField( solverIn.conductorField() );
		coordinates = &solverIn.coordinateField();
	}

	CriticalPointFinder::CriticalPointFinder( mfem::GridFunction const &fluxIn,
	                                          mfem::GridFunction const &potentialIn )
		: fluxField( fluxIn ),
		  potentialField( potentialIn ),
		  meshRef( *fluxIn.FESpace()->GetMesh() )
	{
		if ( fluxIn.FESpace()->GetVDim() != 2 )
			throw std::invalid_argument( "CriticalPointFinder: the flux must have vdim 2" );

		if ( meshRef.Dimension() != 2 )
			throw std::invalid_argument( "CriticalPointFinder: MEQ is two dimensional" );

		if ( potentialIn.FESpace()->GetMesh() != &meshRef )
			throw std::invalid_argument(
				"CriticalPointFinder: the flux and the potential are on different meshes" );

		/*
		 * THIS CLASS IS HOST CODE THROUGHOUT, SO THE FIELDS COME TO THE HOST
		 * ONCE, HERE.
		 *
		 * fluxScale() and the potential sweeps read these through operator(),
		 * which is RAW -- it neither syncs nor invalidates -- and every other
		 * reader goes through GetValue()/GetVectorValue(), which evaluate on
		 * the host as well. With an mfem::Device configured the fields arrive
		 * from a solve that left them device-resident, so those raw reads take
		 * a stale host copy.
		 *
		 * THE CONSTRUCTOR IS THE RIGHT PLACE because the finder does not own
		 * the fields and never writes them: one sync at the point they are
		 * taken covers every method, where a sync per reader is a list that has
		 * to be kept correct as methods are added. Found by
		 * mfem::Device( "debug" ) faulting in fluxScale(), reached from
		 * checkAxis() -- the driver's post-solve axis check, which is to say on
		 * a path that had already produced the right answer and was about to
		 * report on it.
		 *
		 * No-ops with no Device configured.
		 */
		countedHostRead( fluxIn, __LINE__ );
		countedHostRead( potentialIn, __LINE__ );
	}

	void CriticalPointFinder::setExcluded(
		std::function< bool( double, double ) > excludedIn )
	{
		excluded = std::move( excludedIn );
	}

	void CriticalPointFinder::setTolerance( double toleranceIn )
	{
		if ( !( toleranceIn > 0.0 ) )
			throw std::invalid_argument( "CriticalPointFinder: tolerance must be positive" );
		tolerance = toleranceIn;
	}

	void CriticalPointFinder::setMaxIterations( int maxIterationsIn )
	{
		if ( maxIterationsIn < 1 )
			throw std::invalid_argument( "CriticalPointFinder: need at least one iteration" );
		maxIterations = maxIterationsIn;
	}

	void CriticalPointFinder::setJacobianStep( double stepIn )
	{
		if ( !( stepIn > 0.0 ) || stepIn > 0.25 )
			throw std::invalid_argument(
				"CriticalPointFinder: the Jacobian step must be in ( 0, 0.25 ]" );
		jacobianStep = stepIn;
	}

	void CriticalPointFinder::setBoundarySamples( int samplesIn )
	{
		if ( samplesIn < 1 )
			throw std::invalid_argument( "CriticalPointFinder: need at least one sample" );
		boundarySamples = samplesIn;
	}

	void CriticalPointFinder::setSeparation( double separationIn )
	{
		if ( !( separationIn > 0.0 ) )
			throw std::invalid_argument( "CriticalPointFinder: separation must be positive" );
		separation = separationIn;
	}

	void CriticalPointFinder::setSeedRings( int ringsIn )
	{
		if ( ringsIn < 0 )
			throw std::invalid_argument(
				"CriticalPointFinder::setSeedRings: the number of rings cannot be "
				"negative" );
		seedRings = ringsIn;
	}

	bool CriticalPointFinder::senseAccepts( AxisSense sense,
	                                        CriticalPointType type )
	{
		// Degenerate is refused by every sense, including Saddle. A determinant
		// at round-off says the classification is not entitled, not that the
		// point is indefinite -- see CriticalPointType's own comment -- and a
		// caller following an X-point through a continuation would take one as
		// the X-point having moved rather than as a point that could not be
		// classified.
		switch ( sense )
		{
			case AxisSense::Either:
				return type == CriticalPointType::Maximum
				       || type == CriticalPointType::Minimum;
			case AxisSense::Maximum:
				return type == CriticalPointType::Maximum;
			case AxisSense::Minimum:
				return type == CriticalPointType::Minimum;
			case AxisSense::Saddle:
				break;
		}
		return type == CriticalPointType::Saddle;
	}

	long CriticalPointFinder::newtonSolves() const
	{
		return newtonSolveCount;
	}

	long CriticalPointFinder::elementsRooted() const
	{
		return elementCount;
	}

	void CriticalPointFinder::resetCounters()
	{
		newtonSolveCount = 0;
		elementCount = 0;
	}

	void CriticalPointFinder::setContainment( double containmentIn )
	{
		if ( containmentIn < 0.0 || containmentIn > 0.5 )
			throw std::invalid_argument(
				"CriticalPointFinder: containment must be in [ 0, 0.5 ]" );
		containment = containmentIn;
	}

	double CriticalPointFinder::newtonTolerance() const
	{
		return tolerance;
	}

	int CriticalPointFinder::newtonMaxIterations() const
	{
		return maxIterations;
	}

	double CriticalPointFinder::newtonJacobianStep() const
	{
		return jacobianStep;
	}

	double CriticalPointFinder::rootContainment() const
	{
		return containment;
	}

	std::vector< CriticalPoint > CriticalPointFinder::mergeCandidates(
		std::vector< CriticalPoint > const &ordered ) const
	{
		// The bounding box, purely as the length scale the deduplication
		// tolerance is relative to.
		double diameter = 0.0;
		if ( meshRef.GetNV() > 0 )
		{
			mfem::real_t lo[ 2 ] = { meshRef.GetVertex( 0 )[ 0 ],
			                         meshRef.GetVertex( 0 )[ 1 ] };
			mfem::real_t hi[ 2 ] = { lo[ 0 ], lo[ 1 ] };
			for ( int v = 1; v < meshRef.GetNV(); ++v )
			{
				auto const *vertex = meshRef.GetVertex( v );
				for ( int d = 0; d < 2; ++d )
				{
					lo[ d ] = std::min( lo[ d ], vertex[ d ] );
					hi[ d ] = std::max( hi[ d ], vertex[ d ] );
				}
			}
			diameter = std::sqrt( ( hi[ 0 ] - lo[ 0 ] )*( hi[ 0 ] - lo[ 0 ] )
			                      + ( hi[ 1 ] - lo[ 1 ] )*( hi[ 1 ] - lo[ 1 ] ) );
		}

		// THREAD LOCAL, NOT THE MESH'S SHARED SCRATCH -- the reentrant
		// overload, for the reason rootInElement() gives.
		thread_local mfem::IsoparametricTransformation sizeScratch;

		// `reach` travels WITH the candidate: the size of the element the root
		// was found in, so a candidate is merged against its own element's
		// reach and not the one being merged into. Taken up front because the
		// largest of them sizes the grid below.
		std::vector<double> reaches( ordered.size(), 0.0 );
		double largestReach = 0.0;
		for ( std::size_t i = 0; i < ordered.size(); ++i )
		{
			int const element = ordered[ i ].element;
			if ( element >= 0 && element < meshRef.GetNE() )
			{
				meshRef.GetElementTransformation( element, &sizeScratch );
				reaches[ i ] = 0.5*meshRef.GetElementSize( &sizeScratch );
				largestReach = std::max( largestReach, reaches[ i ] );
			}
		}

		/*
		 * A GRID OF KEPT POINTS, AND THE ANSWER IS THE QUADRATIC LOOP'S TO THE
		 * BIT.
		 *
		 * The rule is: walk the kept list in order and stop at the FIRST point
		 * within `separation*diameter`, or of the same type within the
		 * candidate's reach. Both thresholds are at most `cell`, so every point
		 * that can match lies in the 3 x 3 block of cells around the candidate
		 * -- two cells apart is strictly more than `cell` in one coordinate --
		 * and the smallest matching index among that block is the index the
		 * walk would have stopped at. Same distances, same expression, same
		 * comparisons; only the points that cannot match are skipped.
		 *
		 * **IT WAS QUADRATIC AND ON ONE ITERATE THAT IS THE WHOLE OF A LEG.** A
		 * guess that seeds the potential and not the flux -- `Type = "ramp"`,
		 * every `examples/fixed-*.toml` -- has `q_h` identically zero, so every
		 * element meets the absolute stopping rule at its own seed and the list
		 * is two candidates per element, nearly all of them kept. On
		 * `fixed-f-diiid`'s 102,840 elements that walk was 22 seconds of a 22.1
		 * second axis leg, and the rooting beside it was too small for `perf`
		 * to rank.
		 */
		double const cell = std::max( separation*diameter, largestReach );
		// A non-finite coordinate has no cell, so a list carrying one takes
		// the plain walk. The finder produces none; the guard is what makes
		// that a property of the caller rather than undefined behaviour here.
		bool indexed = cell > 0.0 && std::isfinite( cell );
		for ( CriticalPoint const &point : ordered )
			if ( !std::isfinite( point.radius/cell )
			     || !std::isfinite( point.z/cell ) )
				indexed = false;
		auto cellOf = [ & ]( double radius, double z )
		{
			long long const i =
				static_cast<long long>( std::floor( radius/cell ) );
			long long const j = static_cast<long long>( std::floor( z/cell ) );
			return std::pair<long long, long long>( i, j );
		};
		auto key = []( long long i, long long j )
		{
			return static_cast<unsigned long long>( i )*0x9E3779B97F4A7C15ULL
			       ^ static_cast<unsigned long long>( j );
		};
		std::unordered_map<unsigned long long, std::vector<std::size_t>> grid;
		auto insert = [ & ]( std::size_t at, double radius, double z )
		{
			auto const c = cellOf( radius, z );
			grid[ key( c.first, c.second ) ].push_back( at );
		};
		auto erase = [ & ]( std::size_t at, double radius, double z )
		{
			auto const c = cellOf( radius, z );
			std::vector<std::size_t> &slot = grid[ key( c.first, c.second ) ];
			slot.erase( std::find( slot.begin(), slot.end(), at ) );
		};

		std::vector<CriticalPoint> points;
		std::vector<std::size_t> nearby;
		for ( std::size_t i = 0; i < ordered.size(); ++i )
		{
			CriticalPoint const &point = ordered[ i ];
			double const reach = reaches[ i ];

			// What can match, in no particular order. Without a grid --
			// a mesh with no extent -- everything can.
			nearby.clear();
			if ( indexed )
			{
				auto const c = cellOf( point.radius, point.z );
				for ( long long di = -1; di <= 1; ++di )
					for ( long long dj = -1; dj <= 1; ++dj )
					{
						auto const found =
							grid.find( key( c.first + di, c.second + dj ) );
						if ( found != grid.end() )
							nearby.insert( nearby.end(), found->second.begin(),
							               found->second.end() );
					}
				// Two distinct cells can hash to one key, so a slot may hold
				// points from elsewhere. They are tested like any other and
				// cannot match, which is the distance test's job.
				std::sort( nearby.begin(), nearby.end() );
				nearby.erase( std::unique( nearby.begin(), nearby.end() ),
				              nearby.end() );
			}
			else
			{
				nearby.resize( points.size() );
				for ( std::size_t j = 0; j < points.size(); ++j )
					nearby[ j ] = j;
			}

			bool duplicate = false;
			for ( std::size_t const j : nearby )
			{
				double const dr = points[ j ].radius - point.radius;
				double const dz = points[ j ].z - point.z;
				double const distance = std::sqrt( dr*dr + dz*dz );
				if ( distance < separation*diameter )
				{
					duplicate = true;
					// One point of one type: the total order the seeded
					// search keeps too (tryFindCriticalPointFrom()), least
					// outside its own element and ties to the lower element
					// index, so the sweep and a seeded search name the same
					// root of one critical point on an element edge
					// (MEASUREMENTS.md M-600).
					if ( points[ j ].type == point.type
					     && ( point.overshoot < points[ j ].overshoot
					          || ( point.overshoot == points[ j ].overshoot
					               && point.element < points[ j ].element ) ) )
					{
						if ( indexed )
						{
							erase( j, points[ j ].radius, points[ j ].z );
							insert( j, point.radius, point.z );
						}
						points[ j ] = point;
					}
					break;
				}
				// Same type and within half an element: one object seen from
				// both sides of a face. Different types are never merged, so a
				// spurious maximum-and-saddle pair -- which is the only shape
				// numerical noise produces, and the one thing audit() is blind
				// to -- is reported rather than tidied away.
				if ( points[ j ].type == point.type && distance < reach )
				{
					duplicate = true;
					// KEEP THE ONE LEAST OUTSIDE ITS OWN ELEMENT, which without
					// this rule is decided by element numbering. Measured on the
					// Solov'ev benchmark at k = 1, n = 6: the candidate strictly
					// inside its element is 2.7e-3 from the true axis and the one
					// sitting 8.5e-2 outside a neighbour is 6.1e-3, and the
					// neighbour has the lower element index. Element order is not
					// a tie break.
					if ( point.overshoot < points[ j ].overshoot
					     || ( point.overshoot == points[ j ].overshoot && point.element < points[ j ].element ) )
					{
						// It keeps its place in the list and moves on the grid.
						if ( indexed )
						{
							erase( j, points[ j ].radius, points[ j ].z );
							insert( j, point.radius, point.z );
						}
						points[ j ] = point;
					}
					break;
				}
			}
			if ( !duplicate )
			{
				if ( indexed )
					insert( points.size(), point.radius, point.z );
				points.push_back( point );
			}
		}

		return points;
	}

	double CriticalPointFinder::rootSeparation() const
	{
		return separation;
	}

	void CriticalPointFinder::setConductorField( ConductorField const *c )
	{
		conductors = c;
		nodal = NodalConductors();
	}


	ConductorField const *CriticalPointFinder::conductorField() const
	{
		return conductors;
	}

	namespace
	{
		/*
		 * The physical point of a reference point, through the REENTRANT
		 * transformation overload. CLAUDE.md records Mesh::GetElementTransformation( int )
		 * handing out shared scratch, and this file already paid for that once:
		 * its own site was among the six fixed into function-local thread_locals.
		 */
		void pointOf( mfem::Mesh &mesh, int element,
		              mfem::IntegrationPoint const &ip, double &radius, double &z )
		{
			thread_local mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( element, &transformation );
			transformation.SetIntPoint( &ip );

			mfem::real_t coordinates[ 3 ] = { 0.0, 0.0, 0.0 };
			mfem::Vector position( coordinates, 3 );
			transformation.Transform( ip, position );
			radius = position( 0 );
			z = position( 1 );
		}
	}

	bool CriticalPointFinder::totalFlux( int element,
	                                     mfem::IntegrationPoint const &ip,
	                                     mfem::Vector &out ) const
	{
		if ( !conductors )
		{
			fluxField.GetVectorValue( element, ip, out );
			return true;
		}

		double radius = 0.0;
		double z = 0.0;
		pointOf( meshRef, element, ip, radius, z );

		// THE DOMAIN TEST COMES BEFORE THE SOLVED FIELD, so that a refusal
		// costs no evaluation and, more importantly, so that `out` is not
		// half-written when one is returned. See the header for why an iterate
		// gets here at all.
		if ( !( radius > 0.0 ) )
			return false;

		fluxField.GetVectorValue( element, ip, out );

		/*
		 * EXACT, POINTWISE, AND THE INTERPOLANT WAS TRIED AND FALSIFIED HERE.
		 *
		 * The nodal q_c table IS a dof vector of MEQ's own flux space -- both
		 * spaces are nodal `L2_FECollection( GaussLobatto )` -- so evaluating a
		 * grid function built from it instead of calling
		 * meq::ConductorField::flux() per iterate is a polynomial evaluation
		 * against a cross-section quadrature of elliptic integrals, and it
		 * takes the axis leg of a warm subtracted run from 9.5 s to 0.4 s.
		 * The index map is exact: `theConductorInterpolantIsExactAtTheNodes`
		 * reads 0.000e+00.
		 *
		 * **AND IT CHANGES WHICH EQUILIBRIUM A NORMALISED SOLVE FINDS.**
		 * Measured against an exact control on the same fixture at three mesh
		 * sizes: the gap between `psi_ax` and the nodal peak of the total is
		 * 5.6e-17 at every mesh exactly, and 7.5e-02, 1.6e-03, 2.9e-02 with
		 * the interpolant -- non-monotone, so not a converging perturbation.
		 * A normalised solve selects among DISCRETE equilibria
		 * ( MEASUREMENTS.md M-132 ) and the search feeds that selection.
		 *
		 * **POLISHING DOES NOT RECOVER IT**, which is what settles the design
		 * rather than the size of the error: correcting an accepted root with
		 * exact Newton steps, and reporting its psi exactly, both leave the
		 * three numbers above unchanged to every digit. What the interpolant
		 * moves is WHICH candidates exist and are accepted, and a candidate
		 * set is not something a later correction can restore.
		 */
		if ( interpolateFlux )
		{
			if ( mfem::GridFunction const *interpolant = conductorFlux() )
			{
				mfem::real_t shift[ 2 ] = { 0.0, 0.0 };
				mfem::Vector conductorPart( shift, 2 );
				interpolant->GetVectorValue( element, ip, conductorPart );
				out( 0 ) += conductorPart( 0 );
				out( 1 ) += conductorPart( 1 );
				return true;
			}
		}

		double qR = 0.0;
		double qZ = 0.0;
		conductors->flux( radius, z, qR, qZ );
		out( 0 ) += qR;
		out( 1 ) += qZ;
		return true;
	}

	double CriticalPointFinder::totalPotential(
		int element, mfem::IntegrationPoint const &ip ) const
	{
		double const solved = potentialField.GetValue( element, ip );
		if ( !conductors )
			return solved;

		/*
		 * EXACT, AND DELIBERATELY NOT THE INTERPOLANT.
		 *
		 * This is called ONCE per located critical point, to report its psi --
		 * never per Newton iterate, which is what makes the FLUX side worth
		 * interpolating. So there is no cost to save here and a real thing to
		 * lose: `psi_ax` IS this number on the located-axis path, and the
		 * conductors being resolved exactly rather than to the mesh's order is
		 * the whole claim of the conductor split.
		 */
		double radius = 0.0;
		double z = 0.0;
		pointOf( meshRef, element, ip, radius, z );
		return solved + conductors->psi( radius, z );
	}

	double CriticalPointFinder::nodeShift( int element, int localDof ) const
	{
		if ( !conductors )
			return 0.0;

		// A coefficient IS the value at its node here: meq's spaces are
		// BasisType::GaussLobatto, so this shift is exact rather than a
		// convenient approximation. On a non-nodal basis it would still be the
		// right O( 1 ) correction for a SCREEN, which is all these callers are.
		//
		// FROM THE TABLE, because both callers of this are WHOLE-MESH screens
		// and a conductor evaluation is milliseconds. See nodalConductors().
		NodalConductors const &table = nodalConductors();
		return table.potentialPsi[
			static_cast< std::size_t >(
				table.potentialOffset[ static_cast< std::size_t >( element ) ] )
			+ static_cast< std::size_t >( localDof ) ];
	}

	CriticalPointFinder::NodalConductors const &
	CriticalPointFinder::nodalConductorTable() const
	{
		return nodalConductors();
	}

	CriticalPointFinder::NodalConductors
	criticalTableFromCache( ConductorCache const &cache )
	{
		CriticalPointFinder::NodalConductors table;
		table.potentialPsi = cache.criticalPotentialPsi;
		table.potentialOffset = cache.criticalPotentialOffset;
		table.fluxQ = cache.criticalFluxQ;
		table.fluxOffset = cache.criticalFluxOffset;
		table.scale = cache.criticalFluxScale;
		table.fluxUsable.assign( cache.criticalFluxUsable.size(), 0 );
		for ( std::size_t i = 0; i < cache.criticalFluxUsable.size(); ++i )
			table.fluxUsable[ i ] = cache.criticalFluxUsable[ i ] != 0 ? 1 : 0;
		table.built = true;
		return table;
	}

	void criticalTableIntoCache(
		CriticalPointFinder::NodalConductors const &table,
		ConductorCache &cache )
	{
		cache.criticalPotentialPsi = table.potentialPsi;
		cache.criticalPotentialOffset = table.potentialOffset;
		cache.criticalFluxQ = table.fluxQ;
		cache.criticalFluxOffset = table.fluxOffset;
		cache.criticalFluxScale = table.scale;
		cache.criticalFluxUsable.assign( table.fluxUsable.size(), 0 );
		for ( std::size_t i = 0; i < table.fluxUsable.size(); ++i )
			cache.criticalFluxUsable[ i ] = table.fluxUsable[ i ] ? 1u : 0u;
	}

	void CriticalPointFinder::adoptNodalConductors( NodalConductors table )
	{
		// `built` is what stops nodalConductors() overwriting this on the next
		// call, and it is set here rather than trusted from the caller: a
		// table that came out of a file has no business deciding whether this
		// finder considers itself built.
		nodal = std::move( table );
		nodal.built = true;
		conductorFluxField.reset();
	}

	void CriticalPointFinder::setInterpolatedFlux( bool interpolate )
	{
		interpolateFlux = interpolate;
		conductorFluxField.reset();
	}

	bool CriticalPointFinder::interpolatedFlux() const
	{
		return interpolateFlux;
	}

	mfem::GridFunction const *CriticalPointFinder::conductorFlux() const
	{
		if ( !interpolateFlux )
			return nullptr;
		nodalConductors();
		if ( !conductorFluxField )
			refreshConductorFields();
		return conductorFluxField.get();
	}

	void CriticalPointFinder::refreshConductorFields() const
	{
		conductorFluxField.reset();
		if ( !conductors || !interpolateFlux || nodal.fluxQ.empty() )
			return;

		/*
		 * THE TABLE IS ALREADY A DOF VECTOR AND THIS ONLY RESHAPES IT.
		 *
		 * The flux space is a nodal `L2_FECollection( GaussLobatto )`, so a
		 * coefficient IS the value at its node and every dof belongs to
		 * exactly one element -- the same two facts
		 * GradShafranovSolver::conductorPsiAtDof() rests on. Nothing here is
		 * fitted, projected or resampled; the loop below is an index map, and
		 * `theConductorInterpolantIsExactAtTheNodes` asserts that by reading
		 * 0.000e+00 rather than a tolerance.
		 */
		auto *fluxSpace = const_cast< mfem::FiniteElementSpace * >(
			fluxField.FESpace() );

		conductorFluxField
			= std::make_unique< mfem::GridFunction >( fluxSpace );
		*conductorFluxField = 0.0;

		mfem::Array< int > vdofs;
		for ( int e = 0; e < meshRef.GetNE(); ++e )
		{
			std::size_t const qBase = static_cast< std::size_t >(
				nodal.fluxOffset[ static_cast< std::size_t >( e ) ] );
			fluxSpace->GetElementVDofs( e, vdofs );
			int const nodesHere = vdofs.Size()/2;
			mfem::IntegrationRule const &fluxNodes
				= fluxSpace->GetFE( e )->GetNodes();

			for ( int n = 0; n < nodesHere; ++n )
			{
				std::size_t const at = qBase + static_cast< std::size_t >( n );
				double qR = nodal.fluxQ[ 2*at ];
				double qZ = nodal.fluxQ[ 2*at + 1 ];

				/*
				 * THE AXIS, WHICH IS THE ONE PLACE THIS CANNOT JUST COPY.
				 *
				 * q_c is NaN on R = 0 -- meq::ConductorField::flux()'s own
				 * contract -- and a single NaN dof makes the WHOLE element's
				 * polynomial NaN, so the screen that serves a nodal reader
				 * cannot serve this one. poloidalField() is finite there and
				 * is the only entry point that takes the limit: B_R is exactly
				 * zero and B_Z is the closed form, so q_R = B_Z and
				 * q_Z = -B_R = 0. A half-disc machine's first column of
				 * elements sits here.
				 */
				if ( !nodal.fluxUsable[ at ] )
				{
					double radius = 0.0;
					double z = 0.0;
					pointOf( meshRef, e, fluxNodes.IntPoint( n ), radius, z );
					double bR = 0.0;
					double bZ = 0.0;
					conductors->poloidalField( radius, z, bR, bZ );
					qR = bZ;
					qZ = -bR;
				}

				int const dofR = vdofs[ n ] >= 0 ? vdofs[ n ]
				                                 : -1 - vdofs[ n ];
				int const dofZ = vdofs[ nodesHere + n ] >= 0
					? vdofs[ nodesHere + n ]
					: -1 - vdofs[ nodesHere + n ];
				( *conductorFluxField )( dofR ) = qR;
				( *conductorFluxField )( dofZ ) = qZ;
			}
		}
	}

	CriticalPointFinder::NodalConductors const &
	CriticalPointFinder::nodalConductors() const
	{
		if ( nodal.built )
			return nodal;
		nodal.built = true;
		if ( !conductors )
			return nodal;

		// SIZES FIRST, SERIALLY: two prefix sums over a table lookup each.
		int const elements = meshRef.GetNE();
		mfem::FiniteElementSpace const &potentialSpace = *potentialField.FESpace();
		mfem::FiniteElementSpace const &fluxSpace = *fluxField.FESpace();

		nodal.potentialOffset.assign(
			static_cast< std::size_t >( elements ) + 1, 0 );
		nodal.fluxOffset.assign(
			static_cast< std::size_t >( elements ) + 1, 0 );
		for ( int e = 0; e < elements; ++e )
		{
			std::size_t const i = static_cast< std::size_t >( e );
			nodal.potentialOffset[ i + 1 ]
				= nodal.potentialOffset[ i ]
				  + potentialSpace.GetFE( e )->GetNodes().GetNPoints();
			nodal.fluxOffset[ i + 1 ]
				= nodal.fluxOffset[ i ]
				  + fluxSpace.GetFE( e )->GetNodes().GetNPoints();
		}

		std::size_t const potentialPoints = static_cast< std::size_t >(
			nodal.potentialOffset[ static_cast< std::size_t >( elements ) ] );
		std::size_t const fluxPoints = static_cast< std::size_t >(
			nodal.fluxOffset[ static_cast< std::size_t >( elements ) ] );

		nodal.potentialPsi.assign( potentialPoints, 0.0 );
		nodal.fluxQ.assign( 2*fluxPoints, 0.0 );
		nodal.fluxUsable.assign( fluxPoints, 0 );

		/*
		 * THREADED, AND IT IS THE EASY KIND -- each element writes its own
		 * disjoint slice and reads nothing another writes. Disjoint in BYTES,
		 * which is why `fluxUsable` is not a std::vector< bool >: its bits
		 * share words across elements, and under schedule( dynamic ) two
		 * threads setting bits of one word lose a write. The one hazard is
		 * MFEM's, and CLAUDE.md records it: GetElementTransformation( int )
		 * hands out shared scratch, so this takes the caller-supplied
		 * overload into a per-thread object. `pointOf` already does that;
		 * calling it here keeps one transcription of the transform rather
		 * than two.
		 *
		 * THE SCALE IS A REDUCTION AND IS TAKEN SERIALLY AFTERWARDS. A max is
		 * associative, so a threaded reduction would give the same answer --
		 * over one array pass of a few tens of thousands of doubles, which is
		 * nothing beside the kernel evaluations above.
		 */
		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elements; ++e )
		{
			std::size_t const i = static_cast< std::size_t >( e );

			mfem::IntegrationRule const &potentialNodes
				= potentialSpace.GetFE( e )->GetNodes();
			std::size_t const pBase = static_cast< std::size_t >(
				nodal.potentialOffset[ i ] );
			for ( int n = 0; n < potentialNodes.GetNPoints(); ++n )
			{
				double radius = 0.0;
				double z = 0.0;
				pointOf( meshRef, e, potentialNodes.IntPoint( n ), radius, z );
				// psi_c IS EXACTLY ZERO ON THE AXIS and refuses R < 0, so the
				// stored zero is the right value at a node on R = 0 and the
				// right neutral one off the half-plane, which a node of an
				// element cannot be anyway.
				nodal.potentialPsi[ pBase + static_cast< std::size_t >( n ) ]
					= radius >= 0.0 ? conductors->psi( radius, z ) : 0.0;
			}

			mfem::IntegrationRule const &fluxNodes
				= fluxSpace.GetFE( e )->GetNodes();
			std::size_t const qBase = static_cast< std::size_t >(
				nodal.fluxOffset[ i ] );
			for ( int n = 0; n < fluxNodes.GetNPoints(); ++n )
			{
				double radius = 0.0;
				double z = 0.0;
				pointOf( meshRef, e, fluxNodes.IntPoint( n ), radius, z );
				if ( !( radius > 0.0 ) )
					continue;

				double qR = 0.0;
				double qZ = 0.0;
				conductors->flux( radius, z, qR, qZ );
				std::size_t const at = qBase + static_cast< std::size_t >( n );
				nodal.fluxQ[ 2*at ] = qR;
				nodal.fluxQ[ 2*at + 1 ] = qZ;
				nodal.fluxUsable[ at ] = 1;
			}
		}

		for ( std::size_t at = 0; at < fluxPoints; ++at )
		{
			if ( !nodal.fluxUsable[ at ] )
				continue;
			double const qR = nodal.fluxQ[ 2*at ];
			double const qZ = nodal.fluxQ[ 2*at + 1 ];
			nodal.scale = std::max( nodal.scale, std::sqrt( qR*qR + qZ*qZ ) );
		}

		return nodal;
	}

	double CriticalPointFinder::fluxScale() const
	{
		// The largest | q | over the flux dofs. For a nodal basis those are
		// nodal values, so this is a genuine sup over the nodes; for any other
		// basis it is still an O( 1 ) scale, which is all a relative stopping
		// rule needs.
		mfem::FiniteElementSpace const &space = *fluxField.FESpace();
		int const scalarDofs = space.GetNDofs();

		mfem::real_t worst = 0.0;
		for ( int i = 0; i < scalarDofs; ++i )
		{
			double const a = fluxField( space.DofToVDof( i, 0 ) );
			double const b = fluxField( space.DofToVDof( i, 1 ) );
			worst = std::max( worst, mfem::real_t( std::sqrt( a*a + b*b ) ) );
		}

		/*
		 * AND THE SCALE MUST BE THE PHYSICAL FIELD'S UNDER THE SPLIT, WHICH IS
		 * NOT A TIDINESS POINT. The residual this scale sets a target for is
		 * | q_p + q_c |, so a target of tolerance * max | q_p | is measured
		 * against the wrong field -- and where a conductor dominates, q_p is
		 * small while the residual is not, giving a target the Newton cannot
		 * reach and a search that reports failure on a perfectly good axis. In
		 * the vacuum limit q_p is identically zero and the fallback below would
		 * make the rule absolute at `tolerance`, which is the same defect in
		 * its most extreme form.
		 *
		 * One extra pass over the nodes, only when the split is in use.
		 */
		if ( conductors )
		{
			// ONE NUMBER OUT OF THE TABLE, not a sweep. This is called once
			// per RING of every seeded search and once per sweep, so the pass
			// it replaces was 102 s of MAST-U per call -- see
			// nodalConductors(), which reduces it at build time.
			worst = std::max( worst, mfem::real_t( nodalConductors().scale ) );
		}

		return worst > 0.0 ? worst : 1.0;
	}

	void CriticalPointFinder::referenceJacobian( int element,
	                                             mfem::IntegrationPoint const &ip,
	                                             double jacobian[ 2 ][ 2 ] ) const
	{
		mfem::Geometry::Type const geom = meshRef.GetElementBaseGeometry( element );

		double const base[ 2 ] = { ip.x, ip.y };
		mfem::Vector high( 2 );
		mfem::Vector low( 2 );

		for ( int d = 0; d < 2; ++d )
		{
			// A central difference about the point wanted, unless that would put
			// a sample outside the reference element -- in which case the whole
			// stencil slides until both ends are inside. Sliding changes the
			// point the derivative belongs to by at most one step, which at the
			// default 1e-4 is far below anything that reaches the answer; see the
			// header on why the Jacobian's accuracy does not reach it at all.
			double shift = 0.0;
			for ( int attempt = 0; attempt < 3; ++attempt )
			{
				double hi[ 2 ] = { base[ 0 ], base[ 1 ] };
				double lo[ 2 ] = { base[ 0 ], base[ 1 ] };
				hi[ d ] += shift + jacobianStep;
				lo[ d ] += shift - jacobianStep;

				bool const hiIn = mfem::Geometry::CheckPoint(
					geom, referencePoint( hi[ 0 ], hi[ 1 ] ), 0.0 );
				bool const loIn = mfem::Geometry::CheckPoint(
					geom, referencePoint( lo[ 0 ], lo[ 1 ] ), 0.0 );

				if ( hiIn && loIn )
					break;
				if ( !hiIn )
					shift -= jacobianStep;
				else
					shift += jacobianStep;
			}

			double hi[ 2 ] = { base[ 0 ], base[ 1 ] };
			double lo[ 2 ] = { base[ 0 ], base[ 1 ] };
			hi[ d ] += shift + jacobianStep;
			lo[ d ] += shift - jacobianStep;

			// A DIFFERENCE POINT OFF THE HALF-PLANE ZEROES ITS COLUMN, which
			// makes this Jacobian singular and sends solveTwoByTwo's caller
			// home. That is the wanted outcome and it needs no new control
			// flow here: the loop above has already tried three times to bring
			// both points inside the element, so reaching this with one of
			// them outside the machine means the element is on the axis and
			// the iterate has walked off it.
			if ( !totalFlux( element, referencePoint( hi[ 0 ], hi[ 1 ] ), high )
			     || !totalFlux( element, referencePoint( lo[ 0 ], lo[ 1 ] ), low ) )
			{
				jacobian[ 0 ][ d ] = 0.0;
				jacobian[ 1 ][ d ] = 0.0;
				continue;
			}

			jacobian[ 0 ][ d ] = ( high( 0 ) - low( 0 ) )/( 2.0*jacobianStep );
			jacobian[ 1 ][ d ] = ( high( 1 ) - low( 1 ) )/( 2.0*jacobianStep );
		}
	}

	bool CriticalPointFinder::rootInElement( int element,
	                                         mfem::IntegrationPoint const &seed,
	                                         double target,
	                                         CriticalPoint &found ) const
	{
		mfem::Geometry::Type const geom = meshRef.GetElementBaseGeometry( element );

		// THE UNIT OF WORK, COUNTED AT THE TOP AND NOT AT THE BOTTOM. An attempt
		// that diverges or lands outside its element costs the same iterations
		// as one that succeeds, so counting only the accepted roots would make a
		// search that fails everywhere look free. newtonSolves() is what the
		// seeded entry points are measured against a sweep by.
		//
		// ATOMIC, because sweep() calls this from an OpenMP region. A count is
		// order independent, so the total is exactly the serial one -- which is
		// why this is an atomic increment rather than a per-thread partial: the
		// number is the same and there is nothing to reassociate.
		MEQ_OMP( atomic )
		++newtonSolveCount;

		mfem::IntegrationPoint ip = seed;
		mfem::Vector value( 2 );

		bool converged = false;
		for ( int iteration = 0; iteration < maxIterations; ++iteration )
		{
			if ( !totalFlux( element, ip, value ) )
				return false;
			double const residual = std::sqrt( value( 0 )*value( 0 )
			                                   + value( 1 )*value( 1 ) );
			if ( residual <= target )
			{
				converged = true;
				break;
			}

			double jacobian[ 2 ][ 2 ];
			referenceJacobian( element, ip, jacobian );

			double const rhs[ 2 ] = { -value( 0 ), -value( 1 ) };
			double step[ 2 ];
			if ( !solveTwoByTwo( jacobian, rhs, step ) )
				return false;

			// The reference element has diameter one, so a step longer than that
			// is Newton leaving rather than converging. Truncating it keeps the
			// iterate in a region where the polynomial is the one being rooted;
			// the acceptance test below throws away anything that ends up outside
			// regardless.
			double const length = std::sqrt( step[ 0 ]*step[ 0 ] + step[ 1 ]*step[ 1 ] );
			if ( !std::isfinite( length ) )
				return false;
			if ( length > 1.0 )
			{
				step[ 0 ] /= length;
				step[ 1 ] /= length;
			}

			ip.x += step[ 0 ];
			ip.y += step[ 1 ];

			if ( !mfem::Geometry::CheckPoint( geom, ip, 2.0 ) )
				return false;

			if ( length < 1.0e-15 )
			{
				if ( !totalFlux( element, ip, value ) )
					return false;
				converged = true;
				break;
			}
		}

		if ( !converged )
			return false;

		// The root belongs to this element only if it lies in it, or close enough
		// to a face that q_h's own jump there makes the question meaningless. A
		// root of this element's polynomial well outside this element is a root of
		// nothing: psi_h is a different polynomial there. See setContainment() and
		// CriticalPoint::overshoot.
		if ( !mfem::Geometry::CheckPoint( geom, ip, containment + 1.0e-9 ) )
			return false;

		mfem::real_t overshoot = 0.0;
		if ( !mfem::Geometry::CheckPoint( geom, ip, 0.0 ) )
		{
			// How far outside, measured the way CheckPoint measures inside: the
			// worst violated face of the reference element.
			if ( geom == mfem::Geometry::TRIANGLE )
			{
				overshoot = std::max( std::max( -ip.x, -ip.y ), mfem::real_t( ip.x + ip.y - 1.0 ) );
			}
			else
			{
				overshoot = std::max( std::max( -ip.x, mfem::real_t( ip.x - 1.0 ) ),
				                      std::max( -ip.y, mfem::real_t( ip.y - 1.0 ) ) );
			}
			overshoot = std::max( overshoot, mfem::real_t( 0.0 ) );
		}

		// THREAD LOCAL, NOT THE MESH'S SHARED SCRATCH.
		// Mesh::GetElementTransformation( int ) returns a pointer to one
		// IsoparametricTransformation owned by the Mesh -- "calling this
		// function resets pointers obtained from previous calls" -- so two
		// threads refining two candidates would silently be reading each
		// other's element, and the failure is a Jacobian and a position taken
		// from the wrong map rather than a crash. The
		// ( i, IsoparametricTransformation * ) overload writes only into what
		// it is given. A function static rather than a local so that a sweep
		// over every element does not construct a DenseMatrix per candidate;
		// see the same pattern in ContourTracer::locate().
		thread_local mfem::IsoparametricTransformation scratch;
		meshRef.GetElementTransformation( element, &scratch );
		mfem::ElementTransformation *trans = &scratch;
		trans->SetIntPoint( &ip );

		mfem::Vector physical( 2 );
		trans->Transform( ip, physical );

		double reference[ 2 ][ 2 ];
		referenceJacobian( element, ip, reference );

		// dq/dx = ( dq/dxi )( dxi/dx ). MFEM's InverseJacobian() is dxi/dx.
		mfem::DenseMatrix const &inverse = trans->InverseJacobian();
		double physicalJacobian[ 2 ][ 2 ] = { { 0.0, 0.0 }, { 0.0, 0.0 } };
		for ( int i = 0; i < 2; ++i )
			for ( int j = 0; j < 2; ++j )
				for ( int m = 0; m < 2; ++m )
					physicalJacobian[ i ][ j ] += reference[ i ][ m ]*inverse( m, j );

		double const det = physicalJacobian[ 0 ][ 0 ]*physicalJacobian[ 1 ][ 1 ]
		                   - physicalJacobian[ 0 ][ 1 ]*physicalJacobian[ 1 ][ 0 ];
		double const tr = physicalJacobian[ 0 ][ 0 ] + physicalJacobian[ 1 ][ 1 ];

		double norm = 0.0;
		for ( int i = 0; i < 2; ++i )
			for ( int j = 0; j < 2; ++j )
				norm = std::max( norm, std::abs( physicalJacobian[ i ][ j ] ) );

		// Degeneracy is judged against the square of the matrix's own scale,
		// which is the only scale a determinant can be compared with. The
		// threshold is loose on purpose: a point this close to degenerate has no
		// classification worth reporting, and saying so is better than picking
		// one of the three answers.
		double const degenerate = 1.0e-10*norm*norm;

		found.radius = physical( 0 );
		found.z = physical( 1 );
		found.psi = totalPotential( element, ip );
		found.element = element;
		found.fluxResidual = std::sqrt( value( 0 )*value( 0 ) + value( 1 )*value( 1 ) );
		found.determinant = det;
		found.trace = tr;
		found.overshoot = overshoot;

		// The Newton iterate itself, in reference coordinates. See
		// CriticalPoint::referenceX for why this is reported rather than left to
		// be recovered by inverting the element map.
		found.referenceX = ip.x;
		found.referenceY = ip.y;

		if ( std::abs( det ) <= degenerate )
			found.type = CriticalPointType::Degenerate;
		else if ( det < 0.0 )
			found.type = CriticalPointType::Saddle;
		else if ( tr > 0.0 )
			found.type = CriticalPointType::Minimum;
		else
			found.type = CriticalPointType::Maximum;

		found.index = criticalPointIndex( found.type );
		return true;
	}

	void CriticalPointFinder::elementSeeds(
		int element, std::vector<mfem::IntegrationPoint> &seeds ) const
	{
		seeds.clear();

		mfem::Geometry::Type const geom = meshRef.GetElementBaseGeometry( element );
		seeds.push_back( mfem::Geometries.GetCenter( geom ) );

		// The node where | q_h | is smallest is the best starting point the
		// element offers for free, and on a coarse mesh it is much better than
		// the centre. Skipped for a basis whose dofs are not nodal values, where
		// GetNodes() is empty and the centre is all there is.
		mfem::FiniteElement const *fe = fluxField.FESpace()->GetFE( element );
		mfem::IntegrationRule const &nodes = fe->GetNodes();
		if ( nodes.Size() != fe->GetDof() )
			return;

		int best = -1;
		double bestValue = std::numeric_limits<double>::infinity();
		mfem::Vector value( 2 );
		// THESE ARE THE FLUX SPACE'S OWN NODES, so the conductor half comes
		// out of the table rather than being evaluated -- this loop runs once
		// per element of a sweep and a conductor evaluation is milliseconds.
		NodalConductors const *const table
			= conductors ? &nodalConductors() : nullptr;
		for ( int i = 0; i < nodes.Size(); ++i )
		{
			fluxField.GetVectorValue( element, nodes[ i ], value );
			if ( table )
			{
				std::size_t const at = static_cast< std::size_t >(
					table->fluxOffset[ static_cast< std::size_t >( element ) ] )
					+ static_cast< std::size_t >( i );
				// A NODE ON THE AXIS IS SKIPPED RATHER THAN SCORED. `q_c` is
				// NaN there and every comparison against a NaN is false, so
				// leaving this to the < below would silently never pick such a
				// node -- which is the right outcome by accident, and an
				// accident is not what a half-disc machine's whole first
				// column of nodes should rest on.
				if ( !table->fluxUsable[ at ] )
					continue;
				value( 0 ) += table->fluxQ[ 2*at ];
				value( 1 ) += table->fluxQ[ 2*at + 1 ];
			}
			double const magnitude = std::sqrt( value( 0 )*value( 0 )
			                                    + value( 1 )*value( 1 ) );
			if ( magnitude < bestValue )
			{
				bestValue = magnitude;
				best = i;
			}
		}
		if ( best >= 0 )
			seeds.push_back( nodes[ best ] );
	}

	void CriticalPointFinder::axisSeeds( std::vector<int> &elements ) const
	{
		elements.clear();

		mfem::FiniteElementSpace const &space = *potentialField.FESpace();

		// The largest and the smallest NODAL value of psi_h, and which element
		// each sits in. The larger one is what GradShafranovSolver::psiAxis()
		// reports when psi_ax is an unknown -- deliberately, because a nodal value
		// is one entry of the discrete unknown and the bordered Newton needs a
		// differentiable constraint. It is used here only as a place to start
		// looking; the answer this file returns is the critical point, which is a
		// different quantity. See the header.
		//
		// BOTH ENDS, because MEQ's psi is not sign-normalised: with F single
		// signed negative -- which is what every Solov'ev fixture has -- the axis
		// is an interior MINIMUM and the largest nodal value is a corner of the
		// mesh.
		int maximumElement = -1;
		int minimumElement = -1;
		double largest = -std::numeric_limits<double>::infinity();
		double smallest = std::numeric_limits<double>::infinity();

		mfem::Array<int> dofs;
		for ( int element = 0; element < meshRef.GetNE(); ++element )
		{
			space.GetElementDofs( element, dofs );
			for ( int i = 0; i < dofs.Size(); ++i )
			{
				// SCREENING ON THE TOTAL, not the remainder: a nearby
				// conductor's psi_c can dominate psi_p, and seeding in the
				// wrong basin finds a different equilibrium's axis.
				double const value = potentialField( dofs[ i ] )
				                     + nodeShift( element, i );
				if ( value > largest )
				{
					largest = value;
					maximumElement = element;
				}
				if ( value < smallest )
				{
					smallest = value;
					minimumElement = element;
				}
			}
		}

		if ( maximumElement < 0 || minimumElement < 0 )
			return;

		std::vector<bool> chosen( meshRef.GetNE(), false );
		chosen[ maximumElement ] = true;
		chosen[ minimumElement ] = true;

		// Two rings of face neighbours. See the header for the measurement that
		// says one is not enough.
		mfem::Table const &neighbours = meshRef.ElementToElementTable();
		for ( int ring = 0; ring < 2; ++ring )
		{
			std::vector<bool> grown = chosen;
			for ( int element = 0; element < meshRef.GetNE(); ++element )
			{
				if ( !chosen[ element ] )
					continue;
				int const *row = neighbours.GetRow( element );
				for ( int i = 0; i < neighbours.RowSize( element ); ++i )
					if ( row[ i ] >= 0 )
						grown[ row[ i ] ] = true;
			}
			chosen.swap( grown );
		}

		for ( int element = 0; element < meshRef.GetNE(); ++element )
			if ( chosen[ element ] )
				elements.push_back( element );
	}

	std::vector<CriticalPoint>
	CriticalPointFinder::pointsFrom( std::vector<int> const &elements,
	                                 AxisSense sense ) const
	{
		std::vector<CriticalPoint> points;
		std::vector<mfem::IntegrationPoint> seeds;
		double const target = tolerance*fluxScale();

		for ( std::size_t e = 0; e < elements.size(); ++e )
		{
			int const element = elements[ e ];
			++elementCount;
			elementSeeds( element, seeds );

			for ( std::size_t i = 0; i < seeds.size(); ++i )
			{
				CriticalPoint point;
				if ( !rootInElement( element, seeds[ i ], target, point ) )
					continue;
				if ( !senseAccepts( sense, point.type ) )
					continue;

				// One physical critical point found from two neighbouring elements
				// gives two answers O( h^(k+1) ) apart, because that is how far q_h
				// disagrees with itself across a face. They are the same object, so
				// they are merged whenever they are of the same type and within an
				// element of each other -- a scale on which a seeded search cannot
				// tell two of them apart in any case. A maximum and a saddle are
				// never merged, so a spurious PAIR survives this and is reported,
				// which is what sweep() is for. That the same-type rule is what
				// keeps the pair is why this filters AFTER classifying rather than
				// asking rootInElement() for one type: the merge needs to see both.
				double const reach = meshRef.GetElementSize( element );
				bool duplicate = false;
				for ( std::size_t j = 0; j < points.size(); ++j )
				{
					double const dr = points[ j ].radius - point.radius;
					double const dz = points[ j ].z - point.z;
					if ( points[ j ].type == point.type
					     && std::sqrt( dr*dr + dz*dz ) < reach )
					{
						duplicate = true;
						// The merge's own total order: least outside, ties to
						// the lower element index, so no frontier order decides.
						if ( point.overshoot < points[ j ].overshoot
						     || ( point.overshoot == points[ j ].overshoot && point.element < points[ j ].element ) )
							points[ j ] = point;
						break;
					}
				}
				if ( !duplicate )
					points.push_back( point );
			}
		}

		return points;
	}

	bool CriticalPointFinder::tryFindAxis( CriticalPoint &found,
	                                       AxisSense sense ) const
	{
		// REFUSED RATHER THAN ANSWERED false, and the header says why: this
		// entry point's seeds are the extreme NODAL values of psi_h, which an
		// X-point is nowhere near, so a false here would report the absence of a
		// saddle on the strength of never having looked for one.
		if ( sense == AxisSense::Saddle )
			throw std::invalid_argument(
				"CriticalPointFinder::tryFindAxis: AxisSense::Saddle. This entry "
				"point seeds from the extreme nodal values of psi_h, which is "
				"where an axis is and is not where an X-point is. Use "
				"tryFindCriticalPointFrom() with a prior, or sweep() without one" );

		std::vector<int> elements;
		axisSeeds( elements );

		std::vector<CriticalPoint> extrema = pointsFrom( elements, sense );

		// THE SEEDED SEARCH IS THE FAST PATH AND NOT THE ONLY ONE, because the
		// seed can be wrong and it is cheap to find out. A zero of q_h sitting on
		// a mesh line is credited to whichever element the L2 jump at that node
		// happens to favour, and neither ring reaches the element that actually
		// holds it; measured at k = 1, n = 4 on the Solov'ev benchmark, the seeded
		// search returns nothing at all. Falling back to a full sweep costs one
		// Newton per element -- microseconds beside the solve that produced the
		// field -- and makes the answer independent of a heuristic. The seeded
		// path is kept because it is what runs every other time.
		//
		// AND AN OUT-OF-ELEMENT ROOT IS NOT GOOD ENOUGH TO STOP AT, which is the
		// less obvious half. A root accepted on the containment allowance is an
		// answer from a polynomial evaluated outside its own element, and some
		// OTHER element may hold the same root properly -- a seed set of two rings
		// cannot know. Measured at k = 1, n = 8: the seeded search returns a root
		// 9.2e-2 outside its element and 2.8e-3 from the true axis, while a full
		// sweep finds one strictly inside an element and 6.4e-4 away, four times
		// better. So a non-zero overshoot buys the sweep too.
		if ( extrema.size() != 1 || extrema.front().overshoot > 0.0 )
		{
			CriticalPoint const seeded
				= extrema.size() == 1 ? extrema.front() : CriticalPoint();
			bool const haveSeeded = ( extrema.size() == 1 );

			std::vector<CriticalPoint> const all = sweep();
			extrema.clear();
			for ( std::size_t i = 0; i < all.size(); ++i )
				if ( senseAccepts( sense, all[ i ].type ) )
					extrema.push_back( all[ i ] );

			// The sweep is a superset of the seeded search, so it should never do
			// worse. If it somehow finds nothing where the seeded search found
			// something, keep what was found rather than throwing it away.
			if ( extrema.empty() && haveSeeded )
				extrema.push_back( seeded );
		}

		if ( extrema.size() != 1 )
			return false;

		found = extrema.front();
		return true;
	}

	int CriticalPointFinder::nearestElementCentre( double radius, double z ) const
	{
		int best = -1;
		double bestDistance = std::numeric_limits<double>::infinity();

		mfem::Vector centre;
		for ( int element = 0; element < meshRef.GetNE(); ++element )
		{
			meshRef.GetElementCenter( element, centre );
			double const dr = centre( 0 ) - radius;
			double const dz = centre( 1 ) - z;
			double const distance = dr*dr + dz*dz;
			if ( distance < bestDistance )
			{
				bestDistance = distance;
				best = element;
			}
		}
		return best;
	}

	bool CriticalPointFinder::tryFindAxisFrom( double radius, double z,
	                                          AxisSense sense,
	                                          CriticalPoint &found ) const
	{
		// The whole of this function, and deliberately so: the search below
		// serves a saddle perfectly well, and what is withheld here is only the
		// NAME. See the header on why the axis keeps a name of its own over a
		// search that finds more than one kind of point.
		if ( sense == AxisSense::Saddle )
			throw std::invalid_argument(
				"CriticalPointFinder::tryFindAxisFrom: AxisSense::Saddle is not an "
				"axis. The search itself serves it -- call "
				"tryFindCriticalPointFrom(), which is this function without the "
				"refusal" );

		return tryFindCriticalPointFrom( radius, z, sense, found );
	}

	bool CriticalPointFinder::tryFindCriticalPointFrom( double radius, double z,
	                                                   AxisSense sense,
	                                                   CriticalPoint &found ) const
	{
		int const seed = nearestElementCentre( radius, z );
		if ( seed < 0 )
			return false;

		/*
		 * RING BY RING, STOPPING AS SOON AS SOMETHING IS FOUND, WHICH IS WHAT
		 * MAKES A GENEROUS CAP AFFORDABLE.
		 *
		 * The cost of this entry point is then set by how far the axis actually
		 * moved rather than by seedRings: a warm start whose axis is still in
		 * the seed element roots ONE element and stops, and only a seed that has
		 * fallen behind pays for the outer rings. A fixed count would charge the
		 * worst case every time, and the worst case is the rare one.
		 *
		 * AND THE CAP HAS TO BE GENEROUS BECAUSE A RING IS NOT A DISTANCE.
		 * Face-neighbour hops on a diagonally split Cartesian mesh advance about
		 * a quarter of an element each: measured on the Solov'ev benchmark at
		 * k = 1, n = 16, a seed HALF an element away diagonally needs THREE
		 * rings, and two -- axisSeeds()' own choice -- returns nothing at all.
		 * That is not a defect in the seed; axisSeeds() grows its two rings from
		 * the element holding the extreme NODAL value, which is already within a
		 * node of the answer, and a general seed is not.
		 */
		mfem::Table const &neighbours = meshRef.ElementToElementTable();
		std::vector<bool> chosen( static_cast<std::size_t>( meshRef.GetNE() ),
		                          false );
		chosen[ static_cast<std::size_t>( seed ) ] = true;

		std::vector<int> frontier( 1, seed );
		std::vector<CriticalPoint> points;

		for ( int ring = 0; ring <= seedRings && !frontier.empty(); ++ring )
		{
			std::vector<CriticalPoint> const reached =
				pointsFrom( frontier, sense );
			points.insert( points.end(), reached.begin(), reached.end() );

			/*
			 * AN OUT-OF-ELEMENT ROOT IS NOT GOOD ENOUGH TO STOP AT, AND THAT IS
			 * MEASURED RATHER THAN CAUTIOUS. tryFindAxis() records the same rule
			 * for its own seeded path; this is the same hazard one entry point
			 * along, and the test for it caught this stopping on the first ring
			 * that yielded anything.
			 *
			 * q_h jumps across a face, so a root lying within that jump belongs
			 * to NEITHER neighbour strictly: each side's polynomial puts its own
			 * version of it a little way into the other's territory, and
			 * setContainment() lets both through so that an axis landing on a
			 * mesh line is found at all. The two versions are O( h^(k+1) )
			 * apart. Measured on the Solov'ev benchmark at n = 8, seeded half an
			 * element away: element 62 offers the root 3.1e-03 / 1.0e-04 /
			 * 2.6e-07 away at k = 1 / 2 / 3 with a non-zero overshoot, and
			 * element 79 -- one ring further out -- holds it properly.
			 *
			 * FOR A POSITION THAT GAP IS HARMLESS. For a caller building a
			 * BORDERED JACOBIAN ROW out of this element's shape functions it is
			 * not: the row would sit on the wrong element's dofs. So a root that
			 * is strictly inside its element stops the search and one that is
			 * merely admissible does not.
			 */
			bool clean = false;
			for ( std::size_t i = 0; i < points.size(); ++i )
				clean = clean || ( points[ i ].overshoot <= 0.0 );
			if ( clean )
				break;

			// GROWN FROM THE FRONTIER RATHER THAN BY RE-SCANNING THE MESH.
			// axisSeeds() re-walks every element per ring, which it can afford
			// because it is already paying a pass over every nodal value; here
			// that would make the growth the dominant cost and there would be no
			// point to the entry point at all.
			std::vector<int> next;
			for ( std::size_t f = 0; f < frontier.size(); ++f )
			{
				int const element = frontier[ f ];
				int const *row = neighbours.GetRow( element );
				for ( int i = 0; i < neighbours.RowSize( element ); ++i )
				{
					int const other = row[ i ];
					if ( other < 0 || chosen[ static_cast<std::size_t>( other ) ] )
						continue;
					chosen[ static_cast<std::size_t>( other ) ] = true;
					next.push_back( other );
				}
			}
			frontier.swap( next );
		}

		if ( points.empty() )
			return false;

		/*
		 * THE ELEMENTS ACROSS THE EDGE OR VERTEX A CLEAN POINT LIES BY,
		 * WHICHEVER ELEMENT THE SEARCH CAME FROM. The rings stop at the first
		 * clean point, and each element's Newton runs from its own seeds on its
		 * own polynomial, so a critical point on an edge or a vertex -- within
		 * the discontinuous field's jump of it -- is a root inside two elements,
		 * or a fan of them, and the one returned was the one the search entered
		 * first. A bordered solve's last search and a restart's first entered
		 * from opposite sides of a z = 0 edge (MEASUREMENTS.md M-600). Another
		 * element's root is clean only on the far side of a shared edge or
		 * vertex, within the jump's displacement of it, so where a clean
		 * point's barycentric coordinate opposite an edge is under a quarter
		 * the element across that edge is searched too, and where two are, the
		 * whole fan about the vertex between them: a quarter of the element is
		 * far more than the jump moves a root on a field the mesh resolves, and
		 * a point deeper inside costs nothing. The merge below -- least outside
		 * its element, ties to the lower element index, a total order, which
		 * the sweep's merge keeps too -- then names one point from every entry.
		 */
		{
			double const near = 0.25;
			mfem::Array<int> vertices;
			mfem::Array<int> otherVertices;
			std::vector<int> patch;
			auto holds = [ & ]( int element, std::initializer_list<int> wanted )
			{
				meshRef.GetElementVertices( element, otherVertices );
				for ( int v : wanted )
				{
					bool found = false;
					for ( int b = 0; b < otherVertices.Size() && !found; ++b )
						found = otherVertices[ b ] == v;
					if ( !found )
						return false;
				}
				return true;
			};
			auto add = [ & ]( int element )
			{
				if ( element >= 0 && !chosen[ static_cast<std::size_t>( element ) ]
				     && std::find( patch.begin(), patch.end(), element ) == patch.end() )
					patch.push_back( element );
			};
			std::size_t const found = points.size();
			for ( std::size_t i = 0; i < found; ++i )
			{
				int const centre = points[ i ].element;
				if ( points[ i ].overshoot > 0.0 || centre < 0
				     || meshRef.GetElementBaseGeometry( centre ) != mfem::Geometry::TRIANGLE )
					continue;
				mfem::IntegrationPoint const at = points[ i ].referencePoint();
				double const lambda[ 3 ] = { 1.0 - at.x - at.y, at.x, at.y };
				meshRef.GetElementVertices( centre, vertices );
				int nearEdges = 0;
				int farVertex = -1;
				for ( int v = 0; v < 3; ++v )
				{
					if ( lambda[ v ] < near )
						++nearEdges;
					else
						farVertex = v;
				}
				if ( nearEdges == 0 )
					continue;
				int const *row = neighbours.GetRow( centre );
				if ( nearEdges == 1 )
				{
					// The edge opposite the vertex whose coordinate is small.
					int small = 0;
					for ( int v = 1; v < 3; ++v )
						if ( lambda[ v ] < lambda[ small ] )
							small = v;
					int const a = vertices[ ( small + 1 )%3 ];
					int const c = vertices[ ( small + 2 )%3 ];
					for ( int j = 0; j < neighbours.RowSize( centre ); ++j )
						if ( row[ j ] >= 0 && holds( row[ j ], { a, c } ) )
							add( row[ j ] );
					continue;
				}
				// Near the vertex where the small coordinates' edges meet: the
				// one coordinate not small, if any, names it; else the largest.
				int corner = farVertex;
				if ( corner < 0 )
				{
					corner = 0;
					for ( int v = 1; v < 3; ++v )
						if ( lambda[ v ] > lambda[ corner ] )
							corner = v;
				}
				int const pivot = vertices[ corner ];
				std::vector<int> queue( 1, centre );
				std::vector<int> fan( 1, centre );
				for ( std::size_t q = 0; q < queue.size(); ++q )
				{
					int const *around = neighbours.GetRow( queue[ q ] );
					for ( int j = 0; j < neighbours.RowSize( queue[ q ] ); ++j )
					{
						int const other = around[ j ];
						if ( other < 0 || std::find( fan.begin(), fan.end(), other ) != fan.end()
						     || !holds( other, { pivot } ) )
							continue;
						fan.push_back( other );
						queue.push_back( other );
					}
				}
				for ( int element : fan )
					add( element );
			}
			std::sort( patch.begin(), patch.end() );
			if ( !patch.empty() )
			{
				std::vector<CriticalPoint> const around = pointsFrom( patch, sense );
				points.insert( points.end(), around.begin(), around.end() );
			}
		}

		/*
		 * TWINS ARE MERGED ACROSS RINGS, BY pointsFrom()'s OWN RULE, BEFORE
		 * ANYTHING IS CHOSEN BY DISTANCE TO THE SEED.
		 *
		 * pointsFrom() merges one physical critical point found from two
		 * neighbouring elements -- the two versions q_h's jump across a face
		 * gives it -- but only within one call, and the loop above calls it
		 * once per ring. A point ON a mesh line has one version in each
		 * neighbour, the seed's element offers the first and the next ring the
		 * second, and the nearest-to-the-seed rule below then FOLLOWED
		 * WHICHEVER SIDE THE SEED WAS ON, where sweep() keeps the one least
		 * outside its own element. The two routes disagreed about which twin is
		 * the point, and a bordered solve constrains psi_ax at it: measured on
		 * examples/rotating-normalised.toml, whose up-down symmetric axis sits
		 * on the mesh line z = 0, the twins carry psi = 1.0393250657e-01 (above,
		 * 2.5e-04 outside its element) and 1.0392688528e-01 (below, 7.9e-05
		 * outside), the cold solve's continuation followed the first, and a
		 * restart -- which sweeps -- converged to a different equilibrium,
		 * 2.7e-05 away in psi_ax. MEASUREMENTS.md M-299.
		 *
		 * The rule is the one the sweep applies, so the two routes now name the
		 * same twin: same type and within an element, the one least outside
		 * its element kept, ties to the lower element index. Distinct critical
		 * points are further apart than an element and are still chosen by
		 * distance below, so following one axis among several is unchanged.
		 */
		{
			std::vector<CriticalPoint> merged;
			for ( CriticalPoint const &point : points )
			{
				double const reach = point.element >= 0
					? meshRef.GetElementSize( point.element ) : 0.0;
				bool duplicate = false;
				for ( CriticalPoint &kept : merged )
				{
					double const dr = kept.radius - point.radius;
					double const dz = kept.z - point.z;
					if ( kept.type == point.type && std::sqrt( dr*dr + dz*dz ) < reach )
					{
						duplicate = true;
						if ( point.overshoot < kept.overshoot
						     || ( point.overshoot == kept.overshoot
						          && point.element < kept.element ) )
							kept = point;
						break;
					}
				}
				if ( !duplicate )
					merged.push_back( point );
			}
			points.swap( merged );
		}

		// STRICTLY INSIDE ITS ELEMENT FIRST, THEN NEAREST THE SEED.
		//
		// The first key is the one above: a root its own element actually holds
		// is worth more than a nearer one seen from across a face, because what
		// the caller does with `element` is evaluate its shape functions.
		//
		// The second is the tie-break, and it is where this entry point differs
		// from tryFindAxis(). A caller with a prior is FOLLOWING one critical
		// point, so among equally admissible roots the continuation of the one
		// being followed is the nearest to where it was last seen. tryFindAxis()
		// has no prior and refuses the ambiguity instead.
		std::size_t best = 0;
		double bestDistance = std::numeric_limits<double>::infinity();
		bool bestClean = false;
		for ( std::size_t i = 0; i < points.size(); ++i )
		{
			double const dr = points[ i ].radius - radius;
			double const dz = points[ i ].z - z;
			double const distance = dr*dr + dz*dz;
			bool const isClean = ( points[ i ].overshoot <= 0.0 );

			if ( i == 0 || ( isClean && !bestClean )
			     || ( isClean == bestClean && distance < bestDistance ) )
			{
				bestDistance = distance;
				bestClean = isClean;
				best = i;
			}
		}

		found = points[ best ];
		return true;
	}

	CriticalPoint CriticalPointFinder::findAxis( AxisSense sense ) const
	{
		// Named here as well as in tryFindAxis(), so that the message a caller
		// meets says findAxis() -- which is what they wrote -- rather than
		// naming the helper it delegates to.
		if ( sense == AxisSense::Saddle )
			throw std::invalid_argument(
				"CriticalPointFinder::findAxis: AxisSense::Saddle. An X-point is "
				"not an extreme nodal value of psi_h and is not near one, so this "
				"entry point's seeds cannot reach it. Use "
				"tryFindCriticalPointFrom() with a prior, or sweep() without one" );

		CriticalPoint found;
		if ( tryFindAxis( found, sense ) )
			return found;

		// Say which of the two failures it was, because they call for opposite
		// responses: nothing found means the mesh carries no interior extremum of
		// q_h at all, and more than one found means the caller has to say which
		// one they mean.
		int maxima = 0;
		int minima = 0;
		int saddles = 0;
		std::vector<CriticalPoint> const all = sweep();
		for ( std::size_t i = 0; i < all.size(); ++i )
		{
			if ( all[ i ].type == CriticalPointType::Maximum )
				++maxima;
			if ( all[ i ].type == CriticalPointType::Minimum )
				++minima;
			if ( all[ i ].type == CriticalPointType::Saddle )
				++saddles;
		}

		std::ostringstream message;
		message << "CriticalPointFinder::findAxis: no unique interior extremum. "
		        << "A sweep of the mesh found " << maxima << " maxima, "
		        << minima << " minima and " << saddles << " saddles";
		if ( sense == AxisSense::Either && maxima > 0 && minima > 0 )
			message << "; pass AxisSense::Maximum or AxisSense::Minimum to choose";
		if ( maxima + minima == 0 )
			message << ". A sweep is a seeded search and not an exhaustive one, so "
			           "this is not proof that there is none";
		message << ".";
		throw std::runtime_error( message.str() );
	}

	bool CriticalPointFinder::sweepOnDevice( std::vector<CriticalPoint> &out ) const
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		if ( conductors != nullptr || nodal.built )
			return false;

		mfem::FiniteElementSpace const *fluxSpace = fluxField.FESpace();
		mfem::FiniteElementSpace const *potentialSpace = potentialField.FESpace();
		if ( fluxSpace == nullptr || potentialSpace == nullptr
		     || fluxSpace->GetVDim() != 2
		     || fluxSpace->GetOrdering() != mfem::Ordering::byNODES )
			return false;

		DeviceTriangleBasis fluxBasis;
		DeviceTriangleBasis potentialBasis;
		mfem::Array<AffineTriangle> maps;
		if ( !fluxBasis.build( *fluxSpace ) || !potentialBasis.build( *potentialSpace )
		     || !affineTrianglesOf( meshRef, maps, coordinates ) )
			return false;

		// ONE STATE, laid out as the solver's: the flux block, then the
		// potential at potentialOffset. The kernel NEGATES the flux on read,
		// because it is written for mfem::DarcyForm's `-q`, and this finder
		// holds `q` -- so `-q` goes in, or every Maximum comes back a Minimum.
		// All three copies are kernels, so a field already on the device never
		// visits the host.
		int const fluxSize = fluxField.Size();
		mfem::Vector negated( fluxSize );
		negated.UseDevice( true );
		negated.Set( -1.0, fluxField );
		mfem::Vector state( fluxSize + potentialField.Size() );
		state.UseDevice( true );
		state.SetVector( negated, 0 );
		state.SetVector( potentialField, fluxSize );
		// AND HANDED BACK: the copies read both fields on the device, and every
		// other reader of them -- nodalExtreme() here, and the solver's own
		// post-solve checks -- indexes them raw on the host. Free where the
		// host copy is valid, as it is under CUDA; under the debug backend it
		// is what lifts the protection a device read leaves on the host page.
		fluxField.HostRead();
		potentialField.HostRead();

		mfem::Vector target;
		if ( !axisFluxScaleOnDevice( state, fluxSpace->GetNDofs(),
		                             static_cast<mfem::real_t>( tolerance ), target ) )
			return false;

		int const elementTotal = meshRef.GetNE();
		mfem::Array<int> selected( elementTotal );
		selected.UseDevice( true );
		{
			int *const host = selected.HostWrite();
			for ( int e = 0; e < elementTotal; ++e )
				host[ e ] = e;
		}

		mfem::IntegrationPoint const centre =
			mfem::Geometries.GetCenter( mfem::Geometry::TRIANGLE );

		AxisSearchInputs inputs{};
		inputs.flux = fluxBasis.view();
		inputs.potential = potentialBasis.view();
		inputs.maps = maps.Read();
		inputs.state = state.Read();
		inputs.target = target.Read();
		inputs.centreXi = static_cast<mfem::real_t>( centre.x );
		inputs.centreEta = static_cast<mfem::real_t>( centre.y );
		inputs.selected = selected.Read();
		inputs.selectedCount = elementTotal;
		inputs.elements = elementTotal;
		inputs.fluxScalarDofs = fluxSpace->GetNDofs();
		inputs.potentialOffset = fluxSize;
		inputs.jacobianStep = static_cast<mfem::real_t>( jacobianStep );
		inputs.containment = static_cast<mfem::real_t>( containment );
		inputs.maxIterations = maxIterations;

		mfem::Array<AxisCandidate> raw;
		int count = 0;
		if ( !axisCandidatesOnDevice( inputs, raw, count ) )
			return false;

		// In ELEMENT order, which is what the host loop hands the merge, and
		// the merge keeps the first of two equals.
		std::vector<CriticalPoint> ordered;
		ordered.reserve( static_cast<std::size_t>( count ) );
		for ( int i = 0; i < count; ++i )
		{
			AxisCandidate const &from = raw[ i ];
			CriticalPoint point;
			point.radius = from.radius;
			point.z = from.z;
			point.psi = from.psi;
			point.type = static_cast<CriticalPointType>( from.type );
			point.index = criticalPointIndex( point.type );
			point.element = from.element;
			point.fluxResidual = from.fluxResidual;
			point.determinant = from.determinant;
			point.trace = from.trace;
			point.overshoot = from.overshoot;
			point.referenceX = from.referenceX;
			point.referenceY = from.referenceY;
			ordered.push_back( point );
		}

		elementCount += elementTotal;
		out = mergeCandidates( ordered );
		return true;
	}

	std::vector<CriticalPoint> CriticalPointFinder::sweep() const
	{
		{
			std::vector<CriticalPoint> rooted;
			if ( sweepOnDevice( rooted ) )
				return rooted;
		}

		// The deduplication's length scale is the mesh bounding box, and it is
		// mergeCandidates()'s to compute -- this routine walked every vertex to
		// build a second copy and then handed the merge nothing, which is what
		// extracting the merge left behind. -Wunused-but-set-variable is the
		// only thing that reported it, a sweep being per Newton step.
		double const target = tolerance*fluxScale();
		int const elementTotal = meshRef.GetNE();

		/*
		 * THE ROOT FINDING IS THREADED AND THE DEDUPLICATION IS NOT, AND THAT
		 * SPLIT IS THE WHOLE DESIGN.
		 *
		 * The merge rule below keeps "the one least outside its own element",
		 * and the comment on it records why: on the Solov'ev benchmark at
		 * k = 1, n = 6 the candidate strictly inside its element is 2.7e-3 from
		 * the true axis and the neighbour sitting 8.5e-2 outside is 6.1e-3, so
		 * WHICH candidate survives is the answer rather than a detail. The
		 * serial loop compares each candidate against the list built SO FAR,
		 * and that list is in element order. Deduplicating inside the parallel
		 * region would make it thread-arrival order, and the reported axis
		 * would move at the 1e-3 level with OMP_NUM_THREADS -- quietly, at a
		 * magnitude that reads as mesh noise.
		 *
		 * So each element writes its own candidates, the buffers are walked in
		 * ELEMENT ORDER afterwards, and the existing merge runs serially over
		 * that concatenation. It sees exactly the sequence the serial loop saw,
		 * so the returned vector is identical entry for entry and field for
		 * field at any thread count.
		 *
		 * `reach` travels WITH the candidate: it is the size of the element the
		 * root was found in, so a candidate compared later must be compared
		 * against its own element's reach and not the one being merged into.
		 */
		struct Candidate
		{
			CriticalPoint point;
			double reach = 0.0;
		};
		std::vector<std::vector<Candidate>> perElement(
			static_cast<std::size_t>( elementTotal ) );
		std::exception_ptr failure;

		MEQ_OMP_ELEMENT_LOOP
		for ( int element = 0; element < elementTotal; ++element )
		{
			// Nothing on this path is documented to throw, but the region is
			// structured and an escaping exception would be undefined
			// behaviour rather than a diagnosable failure. Caught and rethrown
			// after the region, as the border assemblers do.
			try
			{
				// PER THREAD, not the one vector the serial loop reused across
				// elements: elementSeeds() clears and refills it, and a shared
				// std::vector resized from several threads is a reallocation
				// under another thread's iterator.
				std::vector<mfem::IntegrationPoint> seeds;
				elementSeeds( element, seeds );

				/*
				 * AND `Mesh::GetElementSize( int, int )` IS THE MESH'S SHARED
				 * SCRATCH BY ANOTHER NAME, WHICH NOTHING HAD NAMED.
				 *
				 * It is `GetElementSize( GetElementTransformation( i ), type )`
				 * -- the one-argument overload, the one CLAUDE.md records as
				 * "the returned object is owned by the class and is shared" --
				 * and it then calls SetIntPoint() and Jacobian() on it. Two
				 * threads asking two elements for their size would each read
				 * the other's geometry, with no crash and no error. The
				 * const overload taking a transformation is the reentrant
				 * route, and filling a local with the same
				 * GetElementTransformation( i, & ) the shared one uses makes
				 * the answer bit-identical.
				 */
				thread_local mfem::IsoparametricTransformation sizeScratch;
				meshRef.GetElementTransformation( element, &sizeScratch );
				double const reach = 0.5*meshRef.GetElementSize( &sizeScratch );

				for ( std::size_t i = 0; i < seeds.size(); ++i )
				{
					CriticalPoint point;
					if ( !rootInElement( element, seeds[ i ], target, point ) )
						continue;
					perElement[ static_cast<std::size_t>( element ) ].push_back(
						Candidate{ point, reach } );
				}
			}
			catch ( ... )
			{
				MEQ_OMP( critical( meqCriticalPointSweep ) )
				{
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}

		if ( failure )
			std::rethrow_exception( failure );

		// Unconditional in the serial loop and unconditional here: every
		// element is visited whether or not it yields a candidate.
		elementCount += elementTotal;

		/*
		 * FLATTENED IN ELEMENT ORDER AND THEN MERGED BY THE SHARED ROUTINE.
		 *
		 * The merge used to be written out here. It is now
		 * mergeCandidates(), because the device route produces the same list
		 * by another means and has to be merged the same way -- and a second
		 * copy of a rule that decides WHICH EQUILIBRIUM is reported is the
		 * defect meq::limiterPolygonMaximum() and meq::extensionFdStep() both
		 * turned out to be. `Candidate::reach` is `0.5*GetElementSize` of the
		 * element the root was found in, which is `point.element`, so the
		 * shared routine recovers it rather than being handed it.
		 */
		std::vector<CriticalPoint> ordered;
		for ( int element = 0; element < elementTotal; ++element )
			for ( Candidate const &candidate :
			      perElement[ static_cast<std::size_t>( element ) ] )
				ordered.push_back( candidate.point );

		std::vector<CriticalPoint> const points = mergeCandidates( ordered );

		return points;
	}

	void CriticalPointFinder::nodalExtreme( bool wantMaximum, double &value,
	                                        int &element, double &radius,
	                                        double &z ) const
	{
		// The same loop GradShafranovSolver runs to produce psi_ax: every element,
		// every dof, strict comparison so a tie goes to the first seen. Written
		// out rather than shared because the solver's version reads a block of the
		// recovery scratch mid-Newton and this one reads a GridFunction after it.
		mfem::FiniteElementSpace const *space = potentialField.FESpace();
		double best = wantMaximum ? -std::numeric_limits<double>::infinity()
		                          : std::numeric_limits<double>::infinity();
		int bestElement = -1;
		int bestLocal = -1;

		mfem::Array<int> dofs;
		for ( int e = 0; e < meshRef.GetNE(); ++e )
		{
			space->GetElementDofs( e, dofs );
			for ( int i = 0; i < dofs.Size(); ++i )
			{
				int const index = dofs[ i ] >= 0 ? dofs[ i ] : -1 - dofs[ i ];
				// The same screen and the same reason; see nodeShift().
				double const here = potentialField( index )
				                    + nodeShift( e, i );
				if ( wantMaximum ? here > best : here < best )
				{
					best = here;
					bestElement = e;
					bestLocal = i;
				}
			}
		}

		value = best;
		element = bestElement;
		radius = 0.0;
		z = 0.0;
		if ( bestElement < 0 )
			return;

		// The node's own position, from the element's nodal IntegrationRule. Every
		// space MEQ builds for the potential is a nodal L2 collection, so the rule
		// has one point per dof; a basis where it does not gets the element centre
		// rather than a throw, because this is a diagnostic and a basis choice is
		// not the thing it is guarding.
		mfem::FiniteElement const *fe = space->GetFE( bestElement );
		mfem::IntegrationRule const &nodes = fe->GetNodes();

		// THREAD LOCAL, NOT THE MESH'S SHARED SCRATCH -- see rootInElement().
		thread_local mfem::IsoparametricTransformation scratch;
		meshRef.GetElementTransformation( bestElement, &scratch );

		mfem::IntegrationPoint node;
		if ( nodes.GetNPoints() == fe->GetDof() )
			node = nodes.IntPoint( bestLocal );
		else
			node = mfem::Geometries.GetCenter(
				meshRef.GetElementBaseGeometry( bestElement ) );

		mfem::Vector physical( 2 );
		scratch.Transform( node, physical );
		radius = physical( 0 );
		z = physical( 1 );
	}

	AxisAgreement CriticalPointFinder::checkAxis( double psiAxisIn,
	                                             double psiBoundaryIn,
	                                             double toleranceIn ) const
	{
		double const span = psiAxisIn - psiBoundaryIn;
		if ( !( std::abs( span ) > 0.0 ) )
			throw std::invalid_argument(
				"CriticalPointFinder::checkAxis: psi_ax equals psi_bnd, so the "
				"normalised flux is undefined and there is nothing to compare" );

		AxisAgreement result;
		result.psiAxis = psiAxisIn;
		result.psiBoundary = psiBoundaryIn;

		// THE SENSE FOLLOWS THE SPAN AND IS NOT GUESSED. The plasma is where
		// ( psi - psi_bnd ) carries the span's sign -- NormalisedSource's own
		// insidePlasma() -- so a positive span puts the axis at a maximum. That is
		// what lets this dodge AxisSense::Either's refusal, which is the right
		// behaviour for a caller who does not know the sign of F and the wrong one
		// here, where psi_ax itself says which way round the plasma is.
		CriticalPointType const wanted = span > 0.0 ? CriticalPointType::Maximum
		                                            : CriticalPointType::Minimum;

		nodalExtreme( span > 0.0, result.nodalExtreme, result.nodeElement,
		              result.nodeR, result.nodeZ );

		// A FULL SWEEP, NOT tryFindAxis(). Two reasons, and both are about the
		// failure this exists to catch. tryFindAxis() seeds from the extreme nodal
		// values -- the very quantity under suspicion -- and it returns false
		// outright wherever more than one extremum is reachable, which on a real
		// machine case with a spurious ridge near the axis is the ordinary
		// outcome. A sweep costs two Newtons per element and is negligible beside
		// the solve that produced the field.
		std::vector<CriticalPoint> const all = sweep();
		for ( std::size_t i = 0; i < all.size(); ++i )
		{
			if ( all[ i ].type == CriticalPointType::Saddle )
				++result.saddles;
			if ( all[ i ].type != wanted )
				continue;

			// WHERE AN AXIS CANNOT BE. setExcluded() says at length what this
			// is for; the short version is that a conductor's O-point is an
			// extremum of psi and would otherwise win on flux. It is NOT
			// counted in extrema either: the count is of candidates, and a
			// point that cannot be an axis is not one.
			if ( excluded && excluded( all[ i ].radius, all[ i ].z ) )
				continue;

			++result.extrema;
			double const flux = ( all[ i ].psi - psiBoundaryIn )/span;
			// THE LARGEST Psi WINS, deliberately: a spurious extremum then costs a
			// missed detection rather than a false alarm, which is the right way
			// round for a warning. AxisAgreement's comment carries the argument.
			if ( !result.located || flux > result.normalisedFlux )
			{
				result.located = true;
				result.axis = all[ i ];
				result.normalisedFlux = flux;
			}
		}

		if ( !result.located )
			return result;

		double const dr = result.axis.radius - result.nodeR;
		double const dz = result.axis.z - result.nodeZ;
		result.separation = std::sqrt( dr*dr + dz*dz );

		double const size = result.axis.element >= 0
			? meshRef.GetElementSize( result.axis.element ) : 0.0;
		result.separationInElements = size > 0.0 ? result.separation/size : 0.0;

		result.agrees = result.normalisedFlux >= 1.0 - toleranceIn;
		return result;
	}

	IndexAudit CriticalPointFinder::audit() const
	{
		IndexAudit result;
		result.eulerCharacteristic = eulerCharacteristic( meshRef );

		int const boundaryElements = meshRef.GetNBE();
		if ( boundaryElements == 0 )
			throw std::runtime_error( "CriticalPointFinder::audit: the mesh has no boundary" );

		// --- assemble the boundary into closed loops -------------------------
		//
		// The winding number is an integral along the boundary, so the boundary
		// has to be walked in order and with a consistent orientation. MFEM
		// stores boundary elements in no particular order, so they are threaded
		// here by shared vertex.

		std::vector<std::array<int, 2> > endpoints( boundaryElements );
		std::vector<std::vector<int> > incident( meshRef.GetNV() );

		mfem::Array<int> vertices;
		for ( int b = 0; b < boundaryElements; ++b )
		{
			meshRef.GetBdrElementVertices( b, vertices );
			if ( vertices.Size() != 2 )
				throw std::runtime_error(
					"CriticalPointFinder::audit: a boundary element is not a segment" );
			endpoints[ b ][ 0 ] = vertices[ 0 ];
			endpoints[ b ][ 1 ] = vertices[ 1 ];
			incident[ vertices[ 0 ] ].push_back( b );
			incident[ vertices[ 1 ] ].push_back( b );
		}

		struct Segment
		{
			int boundaryElement;
			bool forward;
		};

		std::vector<std::vector<Segment> > loops;
		std::vector<bool> used( boundaryElements, false );

		for ( int start = 0; start < boundaryElements; ++start )
		{
			if ( used[ start ] )
				continue;

			std::vector<Segment> loop;
			int current = start;
			bool forward = true;
			int const first = endpoints[ start ][ 0 ];

			while ( true )
			{
				used[ current ] = true;
				loop.push_back( Segment{ current, forward } );

				int const last = endpoints[ current ][ forward ? 1 : 0 ];
				if ( last == first )
					break;

				int next = -1;
				bool nextForward = true;
				for ( std::size_t i = 0; i < incident[ last ].size(); ++i )
				{
					int const candidate = incident[ last ][ i ];
					if ( used[ candidate ] )
						continue;
					next = candidate;
					nextForward = ( endpoints[ candidate ][ 0 ] == last );
					break;
				}

				if ( next < 0 )
					throw std::runtime_error(
						"CriticalPointFinder::audit: the boundary does not close into loops" );

				current = next;
				forward = nextForward;
			}

			loops.push_back( loop );
		}

		result.boundaryLoops = static_cast<int>( loops.size() );

		// Orient: the outer loop counter-clockwise, every hole clockwise, which
		// is the orientation of dOmega as the boundary of Omega -- the domain on
		// the left throughout, so the right-hand normal is the outward one.
		std::vector<double> areas( loops.size(), 0.0 );
		for ( std::size_t l = 0; l < loops.size(); ++l )
		{
			double area = 0.0;
			for ( std::size_t s = 0; s < loops[ l ].size(); ++s )
			{
				Segment const &segment = loops[ l ][ s ];
				auto const *from = meshRef.GetVertex(
					endpoints[ segment.boundaryElement ][ segment.forward ? 0 : 1 ] );
				auto const *to = meshRef.GetVertex(
					endpoints[ segment.boundaryElement ][ segment.forward ? 1 : 0 ] );
				area += from[ 0 ]*to[ 1 ] - to[ 0 ]*from[ 1 ];
			}
			areas[ l ] = 0.5*area;
		}

		std::size_t outer = 0;
		for ( std::size_t l = 1; l < loops.size(); ++l )
			if ( std::abs( areas[ l ] ) > std::abs( areas[ outer ] ) )
				outer = l;

		for ( std::size_t l = 0; l < loops.size(); ++l )
		{
			bool const wantPositive = ( l == outer );
			if ( ( areas[ l ] > 0.0 ) != wantPositive )
			{
				std::reverse( loops[ l ].begin(), loops[ l ].end() );
				for ( std::size_t s = 0; s < loops[ l ].size(); ++s )
					loops[ l ][ s ].forward = !loops[ l ][ s ].forward;
				areas[ l ] = -areas[ l ];
			}
		}

		// --- walk, accumulating the turning of q ------------------------------

		double turning = 0.0;
		double worstTurn = 0.0;
		double smallest = std::numeric_limits<double>::infinity();
		double transversality = std::numeric_limits<double>::infinity();
		int normalSign = 0;
		bool signConsistent = true;

		mfem::Vector value( 2 );
		mfem::Vector physical( 2 );

		for ( std::size_t l = 0; l < loops.size(); ++l )
		{
			bool haveAngle = false;
			double previous = 0.0;
			double firstAngle = 0.0;

			for ( std::size_t s = 0; s < loops[ l ].size(); ++s )
			{
				Segment const &segment = loops[ l ][ s ];
				int const b = segment.boundaryElement;

				mfem::FaceElementTransformations *face
					= meshRef.GetBdrFaceTransformations( b );
				if ( face == nullptr )
					throw std::runtime_error(
						"CriticalPointFinder::audit: no transformation for a boundary face" );

				// Which way the face's own reference coordinate runs relative to
				// the direction this loop traverses it. Asked of the geometry
				// rather than assumed of the vertex ordering, because the two are
				// related by MFEM's face orientation bookkeeping and a wrong guess
				// here reverses a segment silently.
				auto const *fromVertex = meshRef.GetVertex(
					endpoints[ b ][ segment.forward ? 0 : 1 ] );

				face->Transform( referencePoint( 0.0, 0.0 ), physical );
				double const atZero = std::abs( physical( 0 ) - fromVertex[ 0 ] )
				                      + std::abs( physical( 1 ) - fromVertex[ 1 ] );
				face->Transform( referencePoint( 1.0, 0.0 ), physical );
				double const atOne = std::abs( physical( 0 ) - fromVertex[ 0 ] )
				                     + std::abs( physical( 1 ) - fromVertex[ 1 ] );
				bool const faceForward = ( atZero <= atOne );

				auto const *toVertex = meshRef.GetVertex(
					endpoints[ b ][ segment.forward ? 1 : 0 ] );
				double tangent[ 2 ] = { toVertex[ 0 ] - fromVertex[ 0 ],
				                        toVertex[ 1 ] - fromVertex[ 1 ] };
				double const length = std::sqrt( tangent[ 0 ]*tangent[ 0 ]
				                                 + tangent[ 1 ]*tangent[ 1 ] );
				if ( length > 0.0 )
				{
					tangent[ 0 ] /= length;
					tangent[ 1 ] /= length;
				}
				// The domain is on the left, so the outward normal is the right
				// one.
				double const normal[ 2 ] = { tangent[ 1 ], -tangent[ 0 ] };

				int const firstSample = haveAngle ? 1 : 0;
				for ( int j = firstSample; j <= boundarySamples; ++j )
				{
					double const t = static_cast<double>( j )
					                 /static_cast<double>( boundarySamples );
					double const s2 = faceForward ? t : 1.0 - t;

					mfem::IntegrationPoint faceIp = referencePoint( s2, 0.0 );
					mfem::IntegrationPoint elementIp;
					face->Loc1.Transform( faceIp, elementIp );
					// SKIPPED, NOT SCORED, for the reason elementSeeds() gives
					// one line at a time: a sample on the axis has no `q_c`,
					// and a NaN in this loop would poison the winding sum
					// rather than being ignored by it.
					if ( !totalFlux( face->Elem1No, elementIp, value ) )
						continue;

					double const magnitude = std::sqrt( value( 0 )*value( 0 )
					                                    + value( 1 )*value( 1 ) );
					smallest = std::min( smallest, magnitude );

					if ( magnitude > 0.0 )
					{
						double const projection = ( value( 0 )*normal[ 0 ]
						                            + value( 1 )*normal[ 1 ] )/magnitude;
						transversality = std::min( transversality, std::abs( projection ) );
						int const sign = projection > 0.0 ? 1 : -1;
						if ( normalSign == 0 )
							normalSign = sign;
						else if ( normalSign != sign )
							signConsistent = false;
					}

					double const angle = std::atan2( value( 1 ), value( 0 ) );
					if ( !haveAngle )
					{
						firstAngle = angle;
						previous = angle;
						haveAngle = true;
					}
					else
					{
						double const delta = angleStep( previous, angle );
						worstTurn = std::max( worstTurn, std::abs( delta ) );
						turning += delta;
						previous = angle;
					}
				}
			}

			// Close the loop: the last sample is the last face's far end, which is
			// the first face's near end, so the two are the same point on the
			// boundary and there is no further increment to take -- except that
			// they are evaluated from different elements, and q_h disagrees with
			// itself by O( h^(k+1) ) across a face. That disagreement is the final
			// increment, and dropping it would leave the turning off by it.
			if ( haveAngle )
			{
				double const delta = angleStep( previous, firstAngle );
				worstTurn = std::max( worstTurn, std::abs( delta ) );
				turning += delta;
			}
		}

		result.turning = turning/twoPi;
		result.windingNumber = static_cast<int>( std::lround( result.turning ) );
		result.windingDefect = std::abs( result.turning
		                                 - static_cast<double>( result.windingNumber ) );
		result.worstTurn = worstTurn;
		result.smallestFlux = ( smallest == std::numeric_limits<double>::infinity() )
		                      ? 0.0 : smallest;
		result.transversality
			= ( transversality == std::numeric_limits<double>::infinity() )
			  ? 0.0 : transversality;
		result.transverse = signConsistent && result.transversality > 0.0;

		return result;
	}

}
