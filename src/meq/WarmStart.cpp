#include "WarmStart.hpp"
#include "Crossings.hpp"
#include "Estimator.hpp"
#include "Threading.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <exception>
#include <limits>
#include <stdexcept>
#include <vector>

namespace meq
{

	FieldTransfer::FieldTransfer( mfem::Mesh &sourceMeshIn )
		: sourceMesh( sourceMeshIn ), locator( sourceMeshIn ), misses( 0 ),
		  points( 0 ), worstDist( 0.0 )
	{
		if ( sourceMesh.Dimension() != 2 )
			throw std::invalid_argument( "meq::FieldTransfer: the source mesh must be two dimensional ( R, z )" );

		// A mesh from Mesh::MakeCartesian2D or read from a .mesh file carries no
		// explicit nodal grid function until it is asked for one. EnsureNodes()
		// builds it at the mesh's own order, which for MEQ's straight-sided
		// triangles is degree 1 and exact. This is why the constructor takes a
		// non-const Mesh &: setting up the search modifies the mesh, and
		// pretending otherwise would need a copy of it.
		/*
		 * EnsureNodes() IS KEPT THOUGH NOTHING HERE NEEDS IT. gslib refused a
		 * mesh without nodes, so this call was made for it; meq::PointLocator
		 * asks the geometry's DEGREE instead and is happy either way, and so
		 * does meq::GridSampler's affine fast path (Sampler.cpp,
		 * affineGeometry()), so the nodal field it installs on the caller's
		 * mesh -- permanently -- changes no route. Removing it changes the
		 * caller's mesh's state, which is a decision for a change of its own.
		 */
		sourceMesh.EnsureNodes();

		/*
		 * NONE, AND THAT IS THE DIFFERENCE BETWEEN AN EXACT TRANSFER AND A LOSSY
		 * ONE. Measured before it was chosen.
		 *
		 * FindPointsGSLIB::Interpolate() evaluates every point exactly through
		 * InterpolateGeneral() and then, for an L2 field with an averaging type
		 * set, goes back over the points gslib classified as being ON AN ELEMENT
		 * BORDER (code 1), projects the whole field to H1 and re-interpolates
		 * those. For a continuous field that is a sensible tie-break. For a
		 * DISCONTINUOUS one it replaces the value with a smoothed one, and the
		 * smoothing is not small: with ARITHMETIC, transferring a converged
		 * solution onto a mesh whose space CONTAINS it -- where the exact answer
		 * exists -- came back 28%, 10% and 12% wrong in L2 at k = 1, 2, 3.
		 *
		 * MEQ does not need the tie-break. The target nodes are Gauss-Legendre
		 * points, strictly interior to their own element, so on a nested
		 * refinement each is interior to exactly one source element and the value
		 * there is unambiguous. Where a node genuinely does land on a border --
		 * two meshes that are not nested -- picking one side of a jump is a
		 * better guess than averaging across it, because the average belongs to
		 * neither element's polynomial.
		 *
		 * MEQ'S OWN LOCATOR HAS NO SUCH MODE AND THAT IS THE POINT OF THE
		 * PARAGRAPH SURVIVING THE SWITCH. meq::PointLocator returns the value
		 * of the element it located the point in and never averages across a
		 * face, so the behaviour above is the default rather than a setting --
		 * and the measurement that justified choosing NONE is what says the
		 * default is the right one.
		 */
	}

	FieldTransfer::~FieldTransfer() = default;

	int FieldTransfer::transfer( mfem::GridFunction const &source,
	                             mfem::Coefficient &fallback,
	                             mfem::GridFunction &target )
	{
		mfem::FiniteElementSpace *targetSpace = target.FESpace();
		if ( targetSpace == nullptr )
			throw std::invalid_argument( "meq::FieldTransfer::transfer: the target has no finite element space" );
		if ( source.FESpace() == nullptr || source.FESpace()->GetMesh() != &sourceMesh )
			throw std::invalid_argument( "meq::FieldTransfer::transfer: the source field does not live on the mesh this was constructed with" );

		mfem::Mesh &targetMesh = *targetSpace->GetMesh();
		int const elements = targetMesh.GetNE();

		/*
		 * ELEMENT-LOCAL L2 PROJECTION, NOT NODAL INTERPOLATION, AND THE REASON IS
		 * MEASURED RATHER THAN STYLISTIC.
		 *
		 * The obvious transfer reads the source at each target dof point. It is
		 * wrong here for two compounding reasons. MEQ's spaces are L2 on a
		 * GAUSS-LOBATTO basis, so the dof points include the element boundary --
		 * and an L2 field is DISCONTINUOUS across a source element boundary, so a
		 * target node landing on one has two values and gslib picks a side.
		 * Measured: transferring a converged solution onto a mesh whose space
		 * CONTAINS it, where the exact answer exists, came back 9%, 6% and 11%
		 * wrong in L2 at k = 1, 2, 3. Setting FindPointsGSLIB's L2 averaging did
		 * not fix it either -- it replaces the jump with a smoothed value that
		 * belongs to neither element, and measured 28%, 10%, 12%.
		 *
		 * A projection avoids the discontinuities entirely: GAUSS quadrature
		 * points are strictly interior, so every evaluation is unambiguous, and
		 * the projection of a function the target space can represent is that
		 * function. It also drops the requirement that the target be nodal at
		 * all, which the previous version had to check for and refuse.
		 *
		 * The mass matrix is element-local because the space is discontinuous:
		 * ndof x ndof, dense, one per element, and no global solve.
		 *
		 * WHAT IS LEFT after that is 1e-6 to 1e-9 relative on a transfer that has
		 * an exact answer, and it is NOT gslib's point search: tightening
		 * Setup()'s Newton tolerance from its default 1e-12 to 1e-15 changes not
		 * one digit. It is not chased further, because a guess reproduced to
		 * around 1e-8 relative is not the limiting factor in anything a starting
		 * point is used for.
		 */
		/*
		 * THE RULES AND THE OFFSETS FIRST, SERIALLY, AND THE TWO ELEMENT LOOPS
		 * AFTER THEM THREADED.
		 *
		 * Both loops below are one element at a time with nothing shared but
		 * read-only state, so they are threaded, and the answer does not depend
		 * on the thread count: every element's arithmetic is the same in the
		 * same order whichever thread does it. Three things make that true and
		 * each is a trap the serial version never had to know about:
		 *
		 *   * mfem::IntRules.Get() may BUILD a rule the first time it is asked
		 *     for one, into a process-wide table. It is called here, before any
		 *     thread exists, and the threads read the pointers.
		 *   * Mesh::GetElementTransformation( int ) returns SHARED SCRATCH, so
		 *     each thread fills its own through the caller-allocated overload
		 *     (CLAUDE.md, *Traps*).
		 *   * Each thread's point lands at an offset fixed in advance, rather
		 *     than at the end of a growing vector, so the cloud is the same
		 *     cloud in the same order as the serial loop built.
		 *
		 * WHAT IT IS FOR: a cold start interpolates its guess through here, on
		 * every quadrature point of the new mesh, inside makeSolver() -- which
		 * --profile reads at one core and 0.9 to 1.5 s on TCV shaped.
		 *
		 * AND UNDER AN mfem::Device TOO, WHERE THAT IS PROVABLY SAFE. A warm
		 * start is setup, host work on every arm, so it threads like meshing
		 * does. MFEM's memory manager is not reentrant, so
		 * meq::setupLoopMayThread() lets the loops thread only where they
		 * cannot reach it: plain HOST memory and no registered object read
		 * through an MFEM accessor. The only such object here is the target
		 * mesh's nodes, when it has any; `target` itself is written through a
		 * raw pointer taken before the loop.
		 */
		mfem::GridFunction const *targetNodes = targetMesh.GetNodes();
		bool const hostThreads = meq::setupLoopMayThread(
			{ targetNodes != nullptr ? targetNodes->GetData() : nullptr } );

		std::vector<mfem::IntegrationRule const *> rules(
			static_cast<std::size_t>( elements ) );
		std::vector<int> firstPoint( elements + 1, 0 );
		for ( int e = 0; e < elements; ++e )
		{
			mfem::FiniteElement const *fe = targetSpace->GetFE( e );
			// 2k + 2 integrates the mass matrix of a degree-k space exactly and
			// leaves room for the source, which is the same degree on a mesh that
			// does not line up with this one.
			rules[ static_cast<std::size_t>( e ) ] =
				&mfem::IntRules.Get( fe->GetGeomType(), 2*fe->GetOrder() + 2 );
			firstPoint[ e + 1 ] = firstPoint[ e ]
				+ rules[ static_cast<std::size_t>( e ) ]->GetNPoints();
		}

		std::vector<double> radius( static_cast<std::size_t>( firstPoint[ elements ] ) );
		std::vector<double> z( radius.size() );

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
		#pragma omp parallel if ( hostThreads )
#endif
		{
			mfem::IsoparametricTransformation tr;
			mfem::Vector node( 2 );
#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
			#pragma omp for schedule( static )
#endif
			for ( int e = 0; e < elements; ++e )
			{
				targetMesh.GetElementTransformation( e, &tr );
				mfem::IntegrationRule const &ir = *rules[ static_cast<std::size_t>( e ) ];
				for ( int q = 0; q < ir.GetNPoints(); ++q )
				{
					tr.Transform( ir.IntPoint( q ), node );
					std::size_t const at = static_cast<std::size_t>( firstPoint[ e ] + q );
					radius[ at ] = node( 0 );
					z[ at ] = node( 1 );
				}
			}
		}

		points = static_cast<int>( radius.size() );
		misses = 0;
		worstDist = 0.0;
		if ( points == 0 )
			return 0;

		// byNODES: every R, then every z. gslib's own default, passed explicitly
		// because the two orderings differ silently and a transposed point cloud
		// would give a plausible wrong answer rather than an error.
		mfem::Vector positions( 2*points );
		for ( int i = 0; i < points; ++i )
		{
			positions( i ) = radius[ i ];
			positions( points + i ) = z[ i ];
		}

		ratios.clear();
		ends.clear();
		continued.clear();
		locator.locate( positions );

		mfem::Vector values;
		locator.interpolate( source, values );
		if ( bandFlux != nullptr )
			continueIntoBand( source, positions, values );

		mfem::Array<unsigned int> const &code = locator.codes();
		mfem::Vector const &distance = locator.distances();

		/*
		 * THE THREE HOST READS THAT FOLLOW, MADE HOST READS EXPLICITLY.
		 *
		 * Everything below this line is host arithmetic -- CalcShape, a dense
		 * element mass matrix, DenseMatrixInverse -- and it reads `values`,
		 * `code` and `distance` through operator() and operator[], which are
		 * RAW: they neither sync nor invalidate. With an mfem::Device
		 * configured, meq::PointLocator runs its search as a kernel --
		 * PointLocatorDevice.cpp is one of the five translation units nvcc owns
		 * -- and leaves its output on the device, so those raw reads take a
		 * STALE HOST COPY. The hazard belongs to the LOCATOR being device-aware
		 * and not to any one implementation of it: gslib had it too, through
		 * fem/gslib.hpp's InterpolateOnDevice, and replacing gslib did not
		 * remove it.
		 *
		 * WHAT THAT COSTS IS NOT A CRASH, WHICH IS WHY IT IS WORTH THE COMMENT.
		 * Under CUDA it is silent: the projection is built from whatever the
		 * host buffer last held, so the warm start comes back wrong and the
		 * solve begins from a different iterate. Measured on
		 * examples/limited-tokamak.toml, ||r_0|| read 1.048568e-01 against the
		 * host's 2.411595e-01 at the SAME stored guess, and the bordered Newton
		 * then reported a singular Jacobian at iteration zero -- a failure that
		 * names the border and has nothing to do with it.
		 *
		 * mfem::Device( "debug" ) is what turns it into a diagnosis: it
		 * mprotects the host page, so the first of these reads is a named fault
		 * with a backtrace instead of a wrong number.
		 *
		 * SAME SPECIES AS THE FOUR SITES BEHIND M-79, and dormant for the same
		 * reason: a contract MEQ never had to honour until a Device existed.
		 * These calls are no-ops with none configured.
		 */
		countedHostRead( values, __LINE__ );
		countedHostRead( code, __LINE__ );
		countedHostRead( distance, __LINE__ );

		/*
		 * THREADED ONLY WHERE THE ELEMENTS' DOFS ARE DISJOINT. On a
		 * discontinuous space -- every space MEQ transfers into -- each element
		 * writes only its own dofs, so the order the elements are done in
		 * cannot matter. On a continuous one two elements write a shared dof
		 * and the serial loop's last writer wins; that order is kept by keeping
		 * the loop serial there.
		 */
		bool const disjoint = dynamic_cast<mfem::L2_FECollection const *>(
			targetSpace->FEColl() ) != nullptr;
		int notFound = 0;
		double farthest = 0.0;
		std::exception_ptr failure;

		// Once, before the loop. Vector::SetSubVector() would call ReadWrite()
		// on `target` per element, which on a registered vector goes through
		// MFEM's memory manager from every thread.
		mfem::real_t *const targetData = target.HostReadWrite();

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
		#pragma omp parallel if ( disjoint && hostThreads ) reduction( + : notFound ) reduction( max : farthest )
#endif
		{
			mfem::IsoparametricTransformation tr;
			mfem::Array<int> elementDofs;
			// The THREE-argument GetElementDofs() and its own DofTransformation:
			// the two-argument overload fills one the space owns, a shared
			// Array copy-assignment that upstream records as benign only by
			// accident of the space (doc/HDG-ELEMENT-LOCAL-PARALLELISM.md).
			mfem::DofTransformation dofTransformation;
			mfem::DenseMatrix mass;
			mfem::Vector shape, rhs, coefficients;

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
			#pragma omp for schedule( static )
#endif
			for ( int e = 0; e < elements; ++e )
			{
				// An exception may not leave a parallel region, so the first one
				// is kept and rethrown once the region has closed.
				try
				{
					mfem::FiniteElement const *fe = targetSpace->GetFE( e );
					targetMesh.GetElementTransformation( e, &tr );
					mfem::IntegrationRule const &ir = *rules[ static_cast<std::size_t>( e ) ];

					int const ndof = fe->GetDof();
					mass.SetSize( ndof );
					mass = 0.0;
					rhs.SetSize( ndof );
					rhs = 0.0;
					shape.SetSize( ndof );

					for ( int q = 0; q < ir.GetNPoints(); ++q )
					{
						mfem::IntegrationPoint const &ip = ir.IntPoint( q );
						tr.SetIntPoint( &ip );
						fe->CalcShape( ip, shape );

						double const weight = ip.weight*tr.Weight();
						mfem::AddMult_a_VVt( weight, shape, mass );

						int const point = firstPoint[ e ] + q;
						double value = 0.0;
						bool const band = !continued.empty() && continued[ static_cast<std::size_t>( point ) ] != 0;
						if ( code[ point ] == 2 && !band )
						{
							// Nothing there to read. The fallback is the Dirichlet
							// datum in every caller MEQ has, which is what a cold
							// start would have had at that point anyway. ONE
							// THREAD AT A TIME: it is any mfem::Coefficient, and
							// nothing promises that one is reentrant. A point is
							// missed rarely enough that the lock costs nothing.
							++notFound;
#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
							#pragma omp critical( meqFieldTransferFallback )
#endif
							value = fallback.Eval( tr, ip );
						}
						else
						{
							value = values( point );
							if ( !band )
								farthest = std::max( farthest, double( distance( point ) ) );
						}

						rhs.Add( weight*value, shape );
					}

					mfem::DenseMatrixInverse inverse( mass );
					coefficients.SetSize( ndof );
					inverse.Mult( rhs, coefficients );

					targetSpace->GetElementDofs( e, elementDofs, dofTransformation );
					// Vector::SetSubVector()'s own arithmetic, including its
					// sign convention for an orientation-flipped dof.
					for ( int i = 0; i < elementDofs.Size(); ++i )
					{
						int const dof = elementDofs[ i ];
						if ( dof >= 0 )
							targetData[ dof ] = coefficients( i );
						else
							targetData[ -1 - dof ] = -coefficients( i );
					}
				}
				catch ( ... )
				{
#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
					#pragma omp critical( meqFieldTransferFailure )
#endif
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}
		if ( failure )
			std::rethrow_exception( failure );

		misses = notFound;
		worstDist = farthest;
		return misses;

	}

	void FieldTransfer::setBandContinuation( mfem::GridFunction const *flux, mfem::TransferPath const *path,
	                                         int gammaH, mfem::PositionFunction levelSet )
	{
		if ( flux != nullptr && path == nullptr )
			throw std::invalid_argument( "meq::FieldTransfer::setBandContinuation: the band needs the transfer path" );
		if ( flux != nullptr && !levelSet )
			throw std::invalid_argument( "meq::FieldTransfer::setBandContinuation: the band needs the level set its paths were built on" );
		if ( flux != nullptr && flux->FESpace()->GetMesh() != &sourceMesh )
			throw std::invalid_argument( "meq::FieldTransfer::setBandContinuation: the flux must live on the source mesh" );
		bandFlux = flux;
		bandPath = path;
		bandGammaH = gammaH;
		bandLevelSet = std::move( levelSet );
	}

	std::vector<double> const &FieldTransfer::bandRatios() const
	{
		return ratios;
	}

	int FieldTransfer::endContinued() const
	{
		return static_cast<int>( ends.size() );
	}

	std::vector<int> const &FieldTransfer::endPoints() const
	{
		return ends;
	}

	namespace
	{
		/// One face of Gamma_h and the region its transfer paths sweep.
		struct BandFace
		{
			int boundaryElement;
			double rLow, rHigh, zLow, zHigh;
		};

		/// A boundary element's two vertices, and whether it is on Gamma_h.
		struct BoundaryEdge
		{
			int first, second;
			bool gammaH;
		};

		/*
		 * AN END OF Gamma_h: a vertex of Gamma_h on one face of it only, where
		 * Gamma_h meets the fitted boundary. Its path leaves at `path`; the
		 * fitted boundary carries on beyond it along `fitted`; the wedge
		 * between the two is swept by no path, and a node there continues from
		 * the vertex along the straight ray to it.
		 */
		struct BandEnd
		{
			int boundaryElement;
			double xi;
			double vertex[ 2 ];
			double path[ 2 ];
			double fitted[ 2 ];
		};

		/// The cross product of two plane vectors.
		double cross( double const a[ 2 ], double const b[ 2 ] )
		{
			return a[ 0 ]*b[ 1 ] - a[ 1 ]*b[ 0 ];
		}

		/// Whether @a d lies strictly inside the wedge from @a from to @a to,
		/// whose opening is under pi.
		bool insideWedge( double const from[ 2 ], double const to[ 2 ], double const d[ 2 ] )
		{
			double const opening = cross( from, to );
			if ( opening == 0.0 )
				return false;
			return cross( from, d )*opening > 0.0 && cross( d, to )*opening > 0.0;
		}
	}

	/*
	 * THREADED, ONE POINT AT A TIME, AND THE BITS DO NOT DEPEND ON THE THREAD
	 * COUNT. Three loops: over the source's boundary elements (the faces of
	 * Gamma_h and the boxes their paths sweep, and every boundary element's
	 * vertices, for the ends), over the ends (two on a half disc, serial), and
	 * over the target's points. Each writes only its own index of an array
	 * sized before it; the transformations, the cell's extension and the
	 * line rule's evaluations are per thread or per point; the ratios are
	 * compacted in point order afterwards; and a failure is reported for the
	 * LOWEST point that fails, whichever thread met it first. The rules the
	 * line integral takes are fetched before any thread exists, since
	 * mfem::IntRules.Get() may build one. Under a Device the loops thread
	 * only where meq::setupLoopMayThread() says they cannot reach MFEM's
	 * memory manager: the source, its flux and its mesh's nodes are read
	 * through accessors here.
	 */
	void FieldTransfer::continueIntoBand( mfem::GridFunction const &source, mfem::Vector const &positions,
	                                      mfem::Vector &values )
	{
		continued.assign( static_cast<std::size_t>( points ), 0 );
		ratios.clear();
		ends.clear();
		mfem::Array<unsigned int> const &code = locator.codes();
		countedHostRead( code, __LINE__ );
		mfem::real_t *const value = values.HostReadWrite();
		mfem::real_t const *const at = positions.HostRead();

		mfem::GridFunction const *sourceNodes = sourceMesh.GetNodes();
		bool const hostThreads = meq::setupLoopMayThread(
			{ source.GetData(), bandFlux->GetData(),
			  sourceNodes != nullptr ? sourceNodes->GetData() : nullptr } );
		static_cast<void>( hostThreads );

		/// Per-thread scratch for x( xi ) on a face and a( xi ), its path's end
		/// on Gamma.
		struct FaceScratch
		{
			mfem::FaceElementTransformations faceTr;
			mfem::IsoparametricTransformation elem1, elem2;
		};
		auto pathAt = [ this ]( FaceScratch &scratch, int boundaryElement, double xi,
		                        mfem::Vector &x, mfem::Vector &a ) -> bool
		{
			sourceMesh.GetBdrFaceTransformations( boundaryElement, scratch.faceTr, scratch.elem1, scratch.elem2 );
			if ( scratch.faceTr.GetGeometryType() == mfem::Geometry::INVALID )
				return false;
			mfem::IntegrationPoint ip;
			ip.Set1w( xi, 1.0 );
			scratch.faceTr.SetAllIntPoints( &ip );
			scratch.faceTr.Transform( ip, x );
			bandPath->Endpoint( scratch.faceTr, ip, a );
			return true;
		};

		// Every boundary element's vertices, and for each face of Gamma_h the
		// box its paths sweep: the face and its endpoints sampled, padded by a
		// tenth for the curve between.
		int const boundaryElements = sourceMesh.GetNBE();
		std::vector<BoundaryEdge> edges( static_cast<std::size_t>( boundaryElements ) );
		std::vector<BandFace> boxes( static_cast<std::size_t>( boundaryElements ) );
		std::vector<char> boxed( static_cast<std::size_t>( boundaryElements ), 0 );
		int const samples = 8;
		MEQ_OMP( parallel if ( hostThreads ) )
		{
			FaceScratch scratch;
			mfem::Array<int> vertices;
			mfem::Vector x( 2 ), a( 2 );
			MEQ_OMP( for schedule( static ) )
			for ( int be = 0; be < boundaryElements; ++be )
			{
				std::size_t const slot = static_cast<std::size_t>( be );
				sourceMesh.GetBdrElementVertices( be, vertices );
				bool const onGammaH = sourceMesh.GetBdrAttribute( be ) == bandGammaH;
				edges[ slot ] = { vertices[ 0 ], vertices[ vertices.Size() - 1 ], onGammaH };
				if ( !onGammaH )
					continue;
				BandFace face{ be, std::numeric_limits<double>::max(), -std::numeric_limits<double>::max(),
				               std::numeric_limits<double>::max(), -std::numeric_limits<double>::max() };
				bool valid = true;
				for ( int k = 0; k <= samples && valid; ++k )
				{
					valid = pathAt( scratch, be, double( k )/samples, x, a );
					if ( !valid )
						break;
					for ( mfem::Vector const *v : { &x, &a } )
					{
						face.rLow = std::min( face.rLow, double( ( *v )( 0 ) ) );
						face.rHigh = std::max( face.rHigh, double( ( *v )( 0 ) ) );
						face.zLow = std::min( face.zLow, double( ( *v )( 1 ) ) );
						face.zHigh = std::max( face.zHigh, double( ( *v )( 1 ) ) );
					}
				}
				if ( face.rLow > face.rHigh )
					continue;
				double const pad = 0.1*std::max( face.rHigh - face.rLow, face.zHigh - face.zLow );
				face.rLow -= pad;
				face.rHigh += pad;
				face.zLow -= pad;
				face.zHigh += pad;
				boxes[ slot ] = face;
				boxed[ slot ] = 1;
			}
		}
		std::vector<BandFace> faces;
		for ( int be = 0; be < boundaryElements; ++be )
			if ( boxed[ static_cast<std::size_t>( be ) ] != 0 )
				faces.push_back( boxes[ static_cast<std::size_t>( be ) ] );

		/*
		 * THE ENDS OF Gamma_h. A vertex on one face of Gamma_h only is where
		 * Gamma_h meets fitted boundary; the fitted face there names the
		 * boundary's direction, and its continuation beyond the vertex --
		 * outwards, away from that face's other vertex -- is the wedge's far
		 * side. A vertex of Gamma_h with no fitted face beside it has no wedge,
		 * and a node near it that no path reaches still throws.
		 */
		std::vector<BandEnd> endList;
		{
			std::vector<int> incidence;
			for ( BoundaryEdge const &edge : edges )
				if ( edge.gammaH )
				{
					incidence.push_back( edge.first );
					incidence.push_back( edge.second );
				}
			std::sort( incidence.begin(), incidence.end() );
			FaceScratch scratch;
			mfem::Vector x( 2 ), a( 2 );
			for ( std::size_t i = 0; i < incidence.size(); )
			{
				std::size_t j = i;
				while ( j < incidence.size() && incidence[ j ] == incidence[ i ] )
					++j;
				int const vertex = incidence[ i ];
				bool const single = j - i == 1;
				i = j;
				if ( !single )
					continue;
				int gammaFace = -1, fittedFace = -1;
				for ( int be = 0; be < boundaryElements; ++be )
				{
					BoundaryEdge const &edge = edges[ static_cast<std::size_t>( be ) ];
					if ( edge.first != vertex && edge.second != vertex )
						continue;
					( edge.gammaH ? gammaFace : fittedFace ) = be;
				}
				if ( gammaFace < 0 || fittedFace < 0 )
					continue;
				mfem::real_t const *const v = sourceMesh.GetVertex( vertex );
				BandEnd end{};
				end.boundaryElement = gammaFace;
				end.vertex[ 0 ] = v[ 0 ];
				end.vertex[ 1 ] = v[ 1 ];
				// Which end of the face's reference coordinate the vertex is.
				double nearest = std::numeric_limits<double>::max();
				for ( double xi : { 0.0, 1.0 } )
				{
					if ( !pathAt( scratch, gammaFace, xi, x, a ) )
						continue;
					double const miss = std::hypot( double( x( 0 ) ) - v[ 0 ], double( x( 1 ) ) - v[ 1 ] );
					if ( miss < nearest )
					{
						nearest = miss;
						end.xi = xi;
						double const dr = a( 0 ) - x( 0 ), dz = a( 1 ) - x( 1 );
						double const length = std::hypot( dr, dz );
						end.path[ 0 ] = length > 0.0 ? dr/length : 0.0;
						end.path[ 1 ] = length > 0.0 ? dz/length : 0.0;
					}
				}
				BoundaryEdge const &fitted = edges[ static_cast<std::size_t>( fittedFace ) ];
				mfem::real_t const *const w = sourceMesh.GetVertex( fitted.first == vertex ? fitted.second : fitted.first );
				double const fr = v[ 0 ] - w[ 0 ], fz = v[ 1 ] - w[ 1 ];
				double const fittedLength = std::hypot( fr, fz );
				if ( fittedLength <= 0.0 || ( end.path[ 0 ] == 0.0 && end.path[ 1 ] == 0.0 ) )
					continue;
				end.fitted[ 0 ] = fr/fittedLength;
				end.fitted[ 1 ] = fz/fittedLength;
				endList.push_back( end );
			}
		}

		// The line rules, built before any thread can ask for one.
		int const maxFluxOrder = bandFlux->FESpace()->GetMaxElementOrder();
		std::vector<mfem::IntegrationRule const *> lineRules( static_cast<std::size_t>( maxFluxOrder + 1 ) );
		for ( int o = 0; o <= maxFluxOrder; ++o )
			lineRules[ static_cast<std::size_t>( o ) ] = &mfem::IntRules.Get( mfem::Geometry::SEGMENT, 2*o + 2 );

		double const tolerance = static_cast<double>( locatorInsideTolerance() );
		// Per point: delta/h where continued, and whether from an end.
		std::vector<double> ratioAt( static_cast<std::size_t>( points ), -1.0 );
		std::vector<char> fromEnd( static_cast<std::size_t>( points ), 0 );
		int failedPoint = std::numeric_limits<int>::max();
		std::string failure;

		MEQ_OMP( parallel if ( hostThreads ) )
		{
			FaceScratch scratch;
			mfem::Vector x( 2 ), a( 2 ), here( 2 );
			mfem::IsoparametricTransformation cellTr;
			MEQ_OMP( for schedule( dynamic, 16 ) )
			for ( int p = 0; p < points; ++p )
			{
				if ( code[ p ] == 0u )
					continue;
				here( 0 ) = at[ p ];
				here( 1 ) = at[ points + p ];

				// THE PATH THROUGH p: xi with p on the line x( xi ) -> a( xi ),
				// where the cross product changes sign, then the fraction s of
				// the way along it; p is on the path when 0 <= s <= 1.
				int found = -1;
				double foundXi = 0.0;
				auto side = [ & ]( int be, double xi, double &s ) -> double
				{
					pathAt( scratch, be, xi, x, a );
					double const dr = a( 0 ) - x( 0 ), dz = a( 1 ) - x( 1 );
					double const pr = here( 0 ) - x( 0 ), pz = here( 1 ) - x( 1 );
					double const length2 = dr*dr + dz*dz;
					s = length2 > 0.0 ? ( pr*dr + pz*dz )/length2 : -1.0;
					return dr*pz - dz*pr;
				};
				for ( BandFace const &face : faces )
				{
					if ( here( 0 ) < face.rLow || here( 0 ) > face.rHigh
					     || here( 1 ) < face.zLow || here( 1 ) > face.zHigh )
						continue;
					double s = 0.0;
					double lowXi = 0.0, lowSide = side( face.boundaryElement, 0.0, s );
					for ( int k = 1; k <= samples && found < 0; ++k )
					{
						double const highXi = double( k )/samples;
						double const highSide = side( face.boundaryElement, highXi, s );
						if ( ( lowSide <= 0.0 && highSide >= 0.0 ) || ( lowSide >= 0.0 && highSide <= 0.0 ) )
						{
							double lo = lowXi, hi = highXi, flo = lowSide;
							for ( int it = 0; it < 80 && hi - lo > 1.0e-15; ++it )
							{
								double const mid = 0.5*( lo + hi );
								double const fmid = side( face.boundaryElement, mid, s );
								if ( ( flo <= 0.0 && fmid <= 0.0 ) || ( flo >= 0.0 && fmid >= 0.0 ) )
								{
									lo = mid;
									flo = fmid;
								}
								else
									hi = mid;
							}
							double const xi = 0.5*( lo + hi );
							side( face.boundaryElement, xi, s );
							if ( s >= -tolerance && s <= 1.0 + tolerance )
							{
								found = face.boundaryElement;
								foundXi = xi;
							}
						}
						lowXi = highXi;
						lowSide = highSide;
					}
					if ( found >= 0 )
						break;
				}

				// NO PATH: an end's wedge, inside Gamma. The foot is the end
				// vertex itself, and the segment runs straight from it to p.
				bool const onPath = found >= 0;
				if ( !onPath && bandLevelSet( here ) <= 0.0 )
					for ( BandEnd const &end : endList )
					{
						double const d[ 2 ] = { here( 0 ) - end.vertex[ 0 ], here( 1 ) - end.vertex[ 1 ] };
						if ( insideWedge( end.path, end.fitted, d ) )
						{
							found = end.boundaryElement;
							foundXi = end.xi;
							break;
						}
					}
				if ( found < 0 )
				{
					MEQ_OMP( critical( meqFieldTransferBand ) )
					if ( p < failedPoint )
					{
						failedPoint = p;
						failure = "meq::FieldTransfer: the node ( " + std::to_string( here( 0 ) ) + ", "
							+ std::to_string( here( 1 ) ) + " ) of the refined mesh is on no transfer path "
							"of the previous one and in no wedge at an end of its Gamma_h, inside Gamma, so "
							"it is not between the previous Gamma_h and Gamma. Every node the previous mesh "
							"does not cover must be: this is a DEFECT upstream of the warm start (a node "
							"beyond Gamma, or a mesh the previous one does not belong to)";
					}
					continue;
				}

				// x on the face, and its cell: psi_h there, and the segment's lift.
				pathAt( scratch, found, foundXi, x, a );
				int const cell = scratch.faceTr.Elem1No;
				mfem::IntegrationPoint const footIp = scratch.faceTr.GetElement1IntPoint();
				sourceMesh.GetElementTransformation( cell, &cellTr );
				mfem::ElementExtension extender;
				extender.SetElement( cellTr );
				mfem::IntegrationRule const &line
					= *lineRules[ static_cast<std::size_t>( bandFlux->FESpace()->GetOrder( cell ) ) ];
				bool reached = true;
				auto flux = [ & ]( mfem::Vector const &y, mfem::Vector &out )
				{
					mfem::IntegrationPoint eip;
					if ( !extender.TransformBack( y, eip ) )
					{
						reached = false;
						out = 0.0;
						return;
					}
					bandFlux->GetVectorValue( cell, eip, out );
					out *= -y( 0 );
				};
				double const lift = mfem::PathIntegral( flux, here, x, line );
				if ( !reached || !std::isfinite( lift ) )
				{
					MEQ_OMP( critical( meqFieldTransferBand ) )
					if ( p < failedPoint )
					{
						failedPoint = p;
						failure = "meq::FieldTransfer: the flux could not be continued from cell "
							+ std::to_string( cell ) + " to the node ( " + std::to_string( here( 0 ) )
							+ ", " + std::to_string( here( 1 ) ) + " )";
					}
					continue;
				}
				value[ p ] = static_cast<mfem::real_t>( source.GetValue( cell, footIp ) + lift );
				continued[ static_cast<std::size_t>( p ) ] = 1;
				fromEnd[ static_cast<std::size_t>( p ) ] = onPath ? 0 : 1;
				double const dr = here( 0 ) - x( 0 ), dz = here( 1 ) - x( 1 );
				ratioAt[ static_cast<std::size_t>( p ) ]
					= std::sqrt( dr*dr + dz*dz )/elementDiameter( sourceMesh, cell );
			}
		}
		if ( failedPoint != std::numeric_limits<int>::max() )
			throw std::runtime_error( failure );

		for ( int p = 0; p < points; ++p )
			if ( continued[ static_cast<std::size_t>( p ) ] != 0 )
			{
				ratios.push_back( ratioAt[ static_cast<std::size_t>( p ) ] );
				if ( fromEnd[ static_cast<std::size_t>( p ) ] != 0 )
					ends.push_back( p );
			}
	}

	int FieldTransfer::missed() const
	{
		return misses;
	}

	int FieldTransfer::queried() const
	{
		return points;
	}

	double FieldTransfer::worstDistance() const
	{
		return worstDist;
	}

}
