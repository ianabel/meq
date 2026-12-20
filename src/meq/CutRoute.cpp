#include "CutRoute.hpp"

#include "Crossings.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>

/*
 * THE HOST HALF OF THE CUT RULE'S DEVICE ROUTE: phase B's tables, the order
 * of the launches, and the host fallback for what the device does not build.
 * The launches are in CutRouteDevice.cpp; CutRoute.hpp says what each is.
 */

namespace meq
{
	int cutDevicePointBound( std::optional< int > const &requested, int gaussPoints, int maximumDepth )
	{
		if ( requested )
		{
			if ( *requested < gaussPoints*gaussPoints )
				throw std::invalid_argument( "meq::cutDevicePointBound: the device's point bound per cut element is "
				                             + std::to_string( *requested ) + ", below one leaf's "
				                             + std::to_string( gaussPoints*gaussPoints )
				                             + " volume points; every cut element would be built on the host" );
			return *requested;
		}
		/*
		 * A TANGENCY FOLLOWED TO THE DEPTH CAP (CutRule.hpp, R3): the
		 * refinement follows the tangency only, about eighteen leaves a level
		 * (EDGE-NEWTON-PLAN.md section 4.3), each at most a cut leaf's two
		 * sub-elements of p^2 points. A limited plasma touches its limiter
		 * tangentially, so the shipped limited machine meets one at every
		 * evaluation (MEASUREMENTS.md M-511).
		 */
		long const bound = 36L*std::max( 1, maximumDepth )*gaussPoints*gaussPoints;
		return static_cast< int >( std::min< long >( bound, std::numeric_limits< int >::max() ) );
	}

	bool DeviceCutRoute::prepare( mfem::FiniteElementSpace &potential, CutRule< mfem::real_t > const &rule,
	                              std::vector< double > const &interpolant, int pointBoundIn,
	                              CoordinateField *coordinates, bool climb )
	{
		mfem::Mesh &mesh = *potential.GetMesh();
		if ( ready && space == &potential && sequence == mesh.GetSequence() && bound == pointBoundIn
		     && hostTables.degree == rule.degree() && hostTables.order == rule.tables().order
		     && hostTables.gauss == rule.tables().gauss && hostTables.maximumDepth == rule.tables().maximumDepth
		     && hostTables.interfaceTolerance == rule.tables().interfaceTolerance
		     && hostTables.stopAtRefinement == ( climb ? 1 : 0 )
		     && hasInterpolant == !interpolant.empty() )
			return true;
		ready = false;
		if ( !deviceKernelsBuilt() || !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		if ( potential.GetVDim() != 1 || mesh.GetNE() == 0 )
			return false;
		// The device's stack holds cutStackDepth levels; a deeper cap is the
		// host's to build.
		if ( rule.tables().maximumDepth > cutStackDepth )
			return false;
		if ( !basis.build( potential ) || basis.degree() != rule.degree() || basis.degree() < 1
		     || basis.degree() > triangleBasisMaxDegree )
			return false;
		mfem::FiniteElement const *const reference = potential.GetFE( 0 );
		elementCount = mesh.GetNE();
		dofs = reference->GetDof();
		for ( int e = 0; e < elementCount; ++e )
			if ( potential.GetFE( e ) != reference )
				return false;
		if ( !affineTrianglesOf( mesh, maps, coordinates ) )
			return false;

		// The element-contiguous dof table: an L2 space numbers no dof twice.
		elementDofs.SetSize( elementCount*dofs );
		elementDofs.HostWrite();
		mfem::Array< int > vdofs;
		for ( int e = 0; e < elementCount; ++e )
		{
			potential.GetElementVDofs( e, vdofs );
			if ( vdofs.Size() != dofs )
				return false;
			for ( int j = 0; j < dofs; ++j )
			{
				if ( vdofs[ j ] < 0 )
					return false;
				elementDofs[ e*dofs + j ] = vdofs[ j ];
			}
		}
		elementDofs.Read();

		// The rule's tables, one buffer, uploaded once.
		hostTables = rule.tables();
		// The order ladder's first rung: an element it would refine at the
		// interface overflows to the host, which climbs (CutPlasmaEdge::
		// orderLadder).
		hostTables.stopAtRefinement = climb ? 1 : 0;
		count = hostTables.count;
		int const m = hostTables.order;
		int const p = hostTables.gauss;
		int const rows = hostTables.rows;
		std::vector< std::pair< mfem::real_t const *, int > > const parts = {
			{ hostTables.latticeInverse, count*count },
			{ hostTables.curveValue, p*( m + 1 ) },
			{ hostTables.curveDerivative, p*( m + 1 ) },
			{ hostTables.curveWeight, p },
			{ hostTables.trianglePosition, rows*( m + 2 ) },
			{ hostTables.triangleDa, rows*( m + 2 ) },
			{ hostTables.triangleDb, rows*( m + 2 ) },
			{ hostTables.triangleWeight, rows },
			{ hostTables.quadPosition, rows*( m + 3 ) },
			{ hostTables.quadDa, rows*( m + 3 ) },
			{ hostTables.quadDb, rows*( m + 3 ) },
			{ hostTables.quadWeight, rows },
			{ hostTables.fullA, rows },
			{ hostTables.fullB, rows } };
		tableOffsets.assign( 1, 0 );
		for ( auto const &part : parts )
			tableOffsets.push_back( tableOffsets.back() + part.second );
		tableData.SetSize( tableOffsets.back() );
		tableData.UseDevice( true );
		mfem::real_t *const data = tableData.HostWrite();
		for ( std::size_t i = 0; i < parts.size(); ++i )
			std::copy( parts[ i ].first, parts[ i ].first + parts[ i ].second, data + tableOffsets[ i ] );
		tableData.Read();

		/*
		 * THE CONSTRUCTION IN DOUBLE, for the rule's own derivative: the same
		 * orders, guards and depth (SourceIntegrator's CutTable::exact), its
		 * tables in the working tables' layout, uploaded once.
		 */
		{
			CutRuleOptions< mfem::real_t > const &from = rule.options();
			CutRuleOptions< double > options;
			options.interfaceOrder = from.interfaceOrder;
			options.gaussPoints = from.gaussPoints;
			options.maximumDepth = from.maximumDepth;
			options.maximumCapped = from.maximumCapped;
			options.vertexSnap = static_cast< double >( from.vertexSnap );
			options.chordFloor = static_cast< double >( from.chordFloor );
			options.interfaceTolerance = static_cast< double >( from.interfaceTolerance );
			motionRule = std::make_shared< CutRule< double > const >( rule.degree(), options );
			motionHostTables = motionRule->tables();
			motionHostTables.stopAtRefinement = hostTables.stopAtRefinement;
			CutTables< double > const &d = motionHostTables;
			std::vector< std::pair< double const *, int > > const motionParts = {
				{ d.latticeInverse, count*count },
				{ d.curveValue, p*( m + 1 ) },
				{ d.curveDerivative, p*( m + 1 ) },
				{ d.curveWeight, p },
				{ d.trianglePosition, rows*( m + 2 ) },
				{ d.triangleDa, rows*( m + 2 ) },
				{ d.triangleDb, rows*( m + 2 ) },
				{ d.triangleWeight, rows },
				{ d.quadPosition, rows*( m + 3 ) },
				{ d.quadDa, rows*( m + 3 ) },
				{ d.quadDb, rows*( m + 3 ) },
				{ d.quadWeight, rows },
				{ d.fullA, rows },
				{ d.fullB, rows } };
			motionTableData.SetSize( tableOffsets.back() );
			double *const motionData = motionTableData.HostWrite();
			for ( std::size_t i = 0; i < motionParts.size(); ++i )
				std::copy( motionParts[ i ].first, motionParts[ i ].first + motionParts[ i ].second,
				           motionData + tableOffsets[ i ] );
			motionTableData.Read();
		}

		// The lattice shapes: the element's own at the degree-k lattice,
		// count x dof, as SourceIntegrator's latticeShapesOf() tabulates them.
		latticeShape.SetSize( count*dofs );
		latticeShape.UseDevice( true );
		{
			mfem::real_t *const shapes = latticeShape.HostWrite();
			mfem::Vector shape( dofs );
			mfem::IntegrationPoint ip;
			for ( int q = 0; q < count; ++q )
			{
				mfem::real_t x = 0;
				mfem::real_t y = 0;
				rule.latticePoint( q, x, y );
				ip.Set2( x, y );
				reference->CalcShape( ip, shape );
				for ( int i = 0; i < dofs; ++i )
					shapes[ q*dofs + i ] = shape( i );
			}
		}
		latticeShape.Read();

		hasInterpolant = !interpolant.empty();
		interpolantData.SetSize( hasInterpolant ? elementCount*dofs : 1 );
		interpolantData.UseDevice( true );
		{
			mfem::real_t *const values = interpolantData.HostWrite();
			if ( hasInterpolant )
			{
				if ( static_cast< int >( interpolant.size() ) != elementCount*dofs )
					return false;
				for ( int k = 0; k < elementCount*dofs; ++k )
					values[ k ] = static_cast< mfem::real_t >( interpolant[ static_cast< std::size_t >( k ) ] );
			}
			else
				values[ 0 ] = 0;
		}
		interpolantData.Read();

		indices.SetSize( elementCount );
		indices.HostWrite();
		for ( int e = 0; e < elementCount; ++e )
			indices[ e ] = e;
		indices.Read();
		everyElement.SetSize( elementCount );
		everyElement.HostWrite();
		for ( int e = 0; e < elementCount; ++e )
			everyElement[ e ] = 1;
		everyElement.Read();
		previousCertificates.SetSize( 0 );

		bound = pointBoundIn;
		capacity = std::max( 1, bound/rows );
		space = &potential;
		sequence = mesh.GetSequence();
		ready = true;
		return true;
	}

	bool DeviceCutRoute::prepared() const
	{
		return ready;
	}

	CutTables< double > DeviceCutRoute::motionTables() const
	{
		CutTables< double > t = motionHostTables;
		double const *const base = motionTableData.Read();
		t.latticeInverse = base + tableOffsets[ 0 ];
		t.curveValue = base + tableOffsets[ 1 ];
		t.curveDerivative = base + tableOffsets[ 2 ];
		t.curveWeight = base + tableOffsets[ 3 ];
		t.trianglePosition = base + tableOffsets[ 4 ];
		t.triangleDa = base + tableOffsets[ 5 ];
		t.triangleDb = base + tableOffsets[ 6 ];
		t.triangleWeight = base + tableOffsets[ 7 ];
		t.quadPosition = base + tableOffsets[ 8 ];
		t.quadDa = base + tableOffsets[ 9 ];
		t.quadDb = base + tableOffsets[ 10 ];
		t.quadWeight = base + tableOffsets[ 11 ];
		t.fullA = base + tableOffsets[ 12 ];
		t.fullB = base + tableOffsets[ 13 ];
		return t;
	}

	void DeviceCutRoute::setMotion( bool on )
	{
		motionWanted = on;
	}

	int DeviceCutRoute::motionDifferCount() const
	{
		return motionDiffers;
	}

	CutTables< mfem::real_t > DeviceCutRoute::deviceTables() const
	{
		CutTables< mfem::real_t > t = hostTables;
		mfem::real_t const *const base = tableData.Read();
		t.latticeInverse = base + tableOffsets[ 0 ];
		t.curveValue = base + tableOffsets[ 1 ];
		t.curveDerivative = base + tableOffsets[ 2 ];
		t.curveWeight = base + tableOffsets[ 3 ];
		t.trianglePosition = base + tableOffsets[ 4 ];
		t.triangleDa = base + tableOffsets[ 5 ];
		t.triangleDb = base + tableOffsets[ 6 ];
		t.triangleWeight = base + tableOffsets[ 7 ];
		t.quadPosition = base + tableOffsets[ 8 ];
		t.quadDa = base + tableOffsets[ 9 ];
		t.quadDb = base + tableOffsets[ 10 ];
		t.quadWeight = base + tableOffsets[ 11 ];
		t.fullA = base + tableOffsets[ 12 ];
		t.fullB = base + tableOffsets[ 13 ];
		return t;
	}

	void DeviceCutRoute::hostElementDofs( mfem::Vector const &potential, int potentialStart,
	                                      std::vector< int > const &which, std::vector< mfem::Vector > &elfuns ) const
	{
		/*
		 * A FEW ELEMENTS' DOFS, GATHERED WHERE THE POTENTIAL LIVES and brought
		 * down together: the host fallback's input, and the only download the
		 * fallback makes besides its count.
		 */
		elfuns.assign( which.size(), mfem::Vector() );
		if ( which.empty() )
			return;
		mfem::Array< int > selection( static_cast< int >( which.size() ) );
		selection.HostWrite();
		for ( std::size_t k = 0; k < which.size(); ++k )
			selection[ static_cast< int >( k ) ] = which[ k ];
		mfem::Vector gathered( static_cast< int >( which.size() )*dofs );
		gathered.UseDevice( true );
		if ( !cutGatherDofsKernel( selection, elementDofs, dofs, potential, potentialStart, gathered ) )
			throw std::logic_error( "meq::DeviceCutRoute: the gather of a host element's dofs refused" );
		countedHostRead( gathered, __LINE__ );
		mfem::real_t const *const values = gathered.HostRead();
		for ( std::size_t k = 0; k < which.size(); ++k )
		{
			elfuns[ k ].SetSize( dofs );
			elfuns[ k ].UseDevice( false );
			for ( int j = 0; j < dofs; ++j )
				elfuns[ k ]( j ) = values[ static_cast< int >( k )*dofs + j ];
		}
	}

	bool DeviceCutRoute::locate( mfem::Vector const &potential, int potentialStart, mfem::Array< int > const &component,
	                             mfem::Array< int > const *membership, std::vector< int > const &hostClassified,
	                             CutLabels const &cutLabels,
	                             std::function< bool( int, mfem::Vector const & ) > const &isHostCut )
	{
		if ( !ready || component.Size() != elementCount
		     || ( membership != nullptr && membership->Size() != elementCount ) )
			return false;
		CutTables< mfem::real_t > const tables = deviceTables();
		{
			mfem::Array< int > patch( std::max( 1, static_cast< int >( hostClassified.size() ) ) );
			patch.HostWrite();
			for ( std::size_t k = 0; k < hostClassified.size(); ++k )
				patch[ static_cast< int >( k ) ] = hostClassified[ k ];
			patch.SetSize( static_cast< int >( hostClassified.size() ) );
			candidates.SetSize( elementCount );
			if ( !cutCandidatesKernel( component, membership, patch, elementCount, candidates ) )
				return false;
		}

		// K1: the certificate on every element, and the label that cuts it.
		coefficients.SetSize( elementCount*count );
		coefficients.UseDevice( true );
		classes.SetSize( elementCount );
		flags.SetSize( elementCount );
		labels.SetSize( elementCount );
		signs.SetSize( elementCount );
		signs.UseDevice( true );
		labelKinds.SetSize( elementCount );
		doubly.SetSize( elementCount );
		if ( !cutClassifyKernel( tables, latticeShape, elementDofs, potential, potentialStart,
		                         hasInterpolant ? &interpolantData : nullptr, candidates, elementCount, dofs, cutLabels,
		                         coefficients, classes, flags, labels, signs, labelKinds, doubly ) )
			return false;

		// K2: the device's cut list.
		int listed = 0;
		if ( !cutSelectKernel( indices, flags, deviceList, selected, listed ) )
			return false;

		// K3: the rules, unless every term is the host's.
		int largestHere = 0;
		leaves.SetSize( std::max( 1, listed*capacity ) );
		records.SetSize( std::max( 1, listed ) );
		pointCounts.SetSize( std::max( 1, 3*listed ) );
		overflows = 0;
		climbs = 0;
		motionDiffers = 0;
		motionLocated = motionWanted && !hostTermsOnly;
		CutMotionInputs motion{};
		if ( motionLocated && listed > 0 )
		{
			motionLeaves.SetSize( listed*capacity );
			motionCurve.SetSize( listed*capacity*cutLeafMotionStride( motionHostTables ) );
			motionRecords.SetSize( listed );
			motion.tables = motionTables();
			motion.latticeShape = latticeShape.Read();
			motion.elementDofs = elementDofs.Read();
			motion.state = potential.Read();
			motion.potentialStart = potentialStart;
			motion.interpolant = hasInterpolant ? interpolantData.Read() : nullptr;
			motion.labels = labels.Read();
			motion.signs = signs.Read();
			motion.dofs = dofs;
			motion.leaves = motionLeaves.Write();
			motion.curve = motionCurve.Write();
			motion.records = motionRecords.Write();
		}
		if ( listed > 0 && !hostTermsOnly
		     && !cutLeavesKernel( tables, coefficients, deviceList, listed, capacity, bound, leaves, records,
		                          pointCounts, overflows, largestHere, motionLocated ? &motion : nullptr,
		                          motionDiffers, climbs ) )
			return false;
		largest = std::max( largest, largestHere );

		/*
		 * THE HOST'S SHARE, COUNTED: elements K3 overflowed, whose counts it
		 * zeroed so nothing below expands them, and the host-classified
		 * candidates the caller's own certificate calls cut. Each is listed
		 * after the device-built ones.
		 */
		std::vector< int > deviceBuilt;
		hostList.clear();
		{
			countedHostRead( deviceList, __LINE__ );
			int const *const listHost = deviceList.HostRead();
			std::vector< int > overflowed;
			if ( hostTermsOnly )
				for ( int k = 0; k < listed; ++k )
					overflowed.push_back( k );
			// Every element K3 flagged: past a bound, its construction in
			// double apart, or the order ladder's climb.
			else if ( overflows > 0 || motionDiffers > 0 || climbs > 0 )
			{
				countedHostRead( records, __LINE__ );
				CutElementRecord const *const recordHost = records.HostRead();
				for ( int k = 0; k < listed; ++k )
					if ( recordHost[ k ].overflow != 0 )
						overflowed.push_back( k );
			}
			// The device's list stays as K2 wrote it; overflowed elements
			// keep their slots, with no points, and take host terms.
			for ( int k = 0; k < listed; ++k )
				deviceBuilt.push_back( listHost[ k ] );
			for ( int k : overflowed )
				hostList.push_back( listHost[ k ] );
			hostSlots.SetSize( 0 );
			std::vector< int > slots( overflowed.begin(), overflowed.end() );
			overflowSum += overflows;
			climbSum += climbs;

			hostCut = 0;
			std::vector< int > const &hostCandidates = hostClassified;
			std::vector< mfem::Vector > elfuns;
			hostElementDofs( potential, potentialStart, hostCandidates, elfuns );
			for ( std::size_t i = 0; i < hostCandidates.size(); ++i )
				if ( isHostCut( hostCandidates[ i ], elfuns[ i ] ) )
				{
					slots.push_back( listed + hostCut );
					hostList.push_back( hostCandidates[ i ] );
					++hostCut;
				}
			hostCutSum += hostCut;
			hostSlots.SetSize( static_cast< int >( slots.size() ) );
			hostSlots.HostWrite();
			for ( std::size_t k = 0; k < slots.size(); ++k )
				hostSlots[ static_cast< int >( k ) ] = slots[ k ];
			hostSlots.Read();
		}
		built = listed;

		// The full list: device-built, then host-cut. Overflowed elements are
		// in the device's part already.
		list.SetSize( listed + hostCut );
		{
			int *const out = list.HostWrite();
			for ( int k = 0; k < listed; ++k )
				out[ k ] = deviceBuilt[ static_cast< std::size_t >( k ) ];
			for ( int k = 0; k < hostCut; ++k )
				out[ listed + k ] = hostList[ hostList.size() - static_cast< std::size_t >( hostCut )
				                              + static_cast< std::size_t >( k ) ];
		}
		list.Read();
		if ( hostCut > 0 )
		{
			// The host-cut elements' flags, so the uniform route leaves them.
			mfem::Array< int > extra( hostCut );
			extra.HostWrite();
			for ( int k = 0; k < hostCut; ++k )
				extra[ k ] = list.HostRead()[ listed + k ];
			if ( !cutSetFlagsKernel( extra, flags ) )
				return false;
		}

		// The offsets of each built element's points, and the expansion.
		pointOffsets.SetSize( 3*( listed + 1 ) );
		totals[ 0 ] = totals[ 1 ] = totals[ 2 ] = 0;
		if ( listed > 0 && hostTermsOnly )
		{
			int *const offsets = pointOffsets.HostWrite();
			for ( int k = 0; k < 3*( listed + 1 ); ++k )
				offsets[ k ] = 0;
			pointOffsets.Read();
		}
		else if ( listed > 0 )
		{
			if ( !cutOffsetsKernel( pointCounts, listed, pointOffsets, totals ) )
				return false;
			for ( int s = 0; s < 3; ++s )
			{
				for ( mfem::Vector *v : { &pointX[ s ], &pointY[ s ], &pointW[ s ] } )
				{
					v->SetSize( std::max( 1, totals[ s ] ) );
					v->UseDevice( true );
				}
			}
			CutMotionPoints motionPoints{};
			if ( motionLocated )
			{
				for ( int s = 0; s < 2; ++s )
				{
					motionX[ s ].SetSize( std::max( 1, totals[ s ] ) );
					motionY[ s ].SetSize( std::max( 1, totals[ s ] ) );
					motionW[ s ].SetSize( std::max( 1, totals[ s ] ) );
					motionData[ s ].SetSize( std::max( 1, 3*count*totals[ s ] ) );
					motionPoints.x[ s ] = motionX[ s ].Write();
					motionPoints.y[ s ] = motionY[ s ].Write();
					motionPoints.w[ s ] = motionW[ s ].Write();
					motionPoints.motion[ s ] = motionData[ s ].Write();
				}
				motion.tables = motionTables();
				motion.leaves = motionLeaves.ReadWrite();
				motion.curve = motionCurve.ReadWrite();
				motion.records = motionRecords.ReadWrite();
			}
			if ( !cutExpandKernel( tables, leaves, records, pointOffsets, listed, capacity, pointX, pointY,
			                       pointW, motionLocated ? &motion : nullptr, motionLocated ? &motionPoints : nullptr ) )
				return false;
		}
		else
		{
			int *const offsets = pointOffsets.HostWrite();
			offsets[ 0 ] = offsets[ 1 ] = offsets[ 2 ] = 0;
			pointOffsets.Read();
		}
		return true;
	}

	bool DeviceCutRoute::classifyEvery( mfem::Vector const &potential, int potentialStart,
	                                    mfem::Array< int > const &component, mfem::Array< int > const *membership,
	                                    std::vector< int > const &hostClassified, CutLabels const &cutLabels,
	                                    bool crossings )
	{
		if ( !ready || component.Size() != elementCount
		     || ( membership != nullptr && membership->Size() != elementCount ) )
			return false;
		mfem::Array< int > patch( std::max( 1, static_cast< int >( hostClassified.size() ) ) );
		patch.HostWrite();
		for ( std::size_t k = 0; k < hostClassified.size(); ++k )
			patch[ static_cast< int >( k ) ] = hostClassified[ k ];
		patch.SetSize( static_cast< int >( hostClassified.size() ) );
		certificateCandidates.SetSize( elementCount );
		certificateCoefficients.SetSize( elementCount*count );
		certificateCoefficients.UseDevice( true );
		certificates.SetSize( elementCount );
		certificateFlags.SetSize( elementCount );
		certificateLabels.SetSize( elementCount );
		certificateSigns.SetSize( elementCount );
		certificateSigns.UseDevice( true );
		certificateKinds.SetSize( elementCount );
		certificateDoubly.SetSize( elementCount );
		if ( crossings )
		{
			certificateMultiArc.SetSize( elementCount );
			certificateCrossingOverflow.SetSize( elementCount );
		}
		return cutCandidatesKernel( component, membership, patch, elementCount, certificateCandidates )
		       && cutClassifyKernel( deviceTables(), latticeShape, elementDofs, potential, potentialStart,
		                             hasInterpolant ? &interpolantData : nullptr, certificateCandidates, elementCount,
		                             dofs, cutLabels, certificateCoefficients, certificates, certificateFlags,
		                             certificateLabels, certificateSigns, certificateKinds, certificateDoubly,
		                             crossings ? &certificateMultiArc : nullptr,
		                             crossings ? &certificateCrossingOverflow : nullptr );
	}

	bool DeviceCutRoute::certificateChanges( mfem::Vector const &potential, int potentialStart,
	                                         mfem::Array< int > const *component, mfem::Array< int > const *membership,
	                                         std::vector< int > const &hostClassified, CutLabels const &cutLabels,
	                                         bool fresh, int &changed )
	{
		if ( !classifyEvery( potential, potentialStart, component ? *component : everyElement, membership,
		                     hostClassified, cutLabels ) )
			return false;
		if ( previousCertificates.Size() != elementCount )
		{
			previousCertificates.SetSize( elementCount );
			fresh = true;
		}
		return cutCertificatesKernel( certificates, previousCertificates, fresh, changed );
	}

	bool DeviceCutRoute::multiArc( mfem::Vector const &potential, int potentialStart,
	                               mfem::Array< int > const *component, mfem::Array< int > const *membership,
	                               std::vector< int > const &hostClassified, CutLabels const &cutLabels,
	                               std::vector< int > &out )
	{
		out.clear();
		if ( !classifyEvery( potential, potentialStart, component ? *component : everyElement, membership,
		                     hostClassified, cutLabels, true ) )
			return false;
		mfem::Array< int > listed;
		mfem::Array< int > listedCount;
		int found = 0;
		if ( !cutSelectKernel( indices, certificateCrossingOverflow, listed, listedCount, found ) || found > 0 )
			return false;
		if ( !cutSelectKernel( indices, certificateMultiArc, listed, listedCount, found ) )
			return false;
		if ( found == 0 )
			return true;
		countedHostRead( listed, __LINE__ );
		int const *const host = listed.HostRead();
		out.assign( host, host + found );
		return true;
	}

	bool DeviceCutRoute::doublyCut( mfem::Vector const &potential, int potentialStart,
	                                mfem::Array< int > const &component, mfem::Array< int > const *membership,
	                                CutLabels const &cutLabels, std::vector< int > &out )
	{
		out.clear();
		if ( !classifyEvery( potential, potentialStart, component, membership, {}, cutLabels ) )
			return false;
		mfem::Array< int > listed;
		mfem::Array< int > listedCount;
		int found = 0;
		if ( !cutSelectKernel( indices, certificateDoubly, listed, listedCount, found ) )
			return false;
		if ( found == 0 )
			return true;
		countedHostRead( listed, __LINE__ );
		int const *const host = listed.HostRead();
		out.assign( host, host + found );
		return true;
	}

	mfem::Array< int > const &DeviceCutRoute::elements() const
	{
		return list;
	}

	mfem::Array< int > const &DeviceCutRoute::cutFlags() const
	{
		return flags;
	}

	int DeviceCutRoute::deviceCount() const
	{
		return built - overflows - climbs - motionDiffers;
	}

	std::vector< int > const &DeviceCutRoute::hostElements() const
	{
		return hostList;
	}

	int DeviceCutRoute::overflowCount() const
	{
		return overflows;
	}

	long DeviceCutRoute::overflowTotal() const
	{
		return overflowSum;
	}

	int DeviceCutRoute::climbCount() const
	{
		return climbs;
	}

	long DeviceCutRoute::climbTotal() const
	{
		return climbSum;
	}

	int DeviceCutRoute::hostClassifiedCount() const
	{
		return hostCut;
	}

	long DeviceCutRoute::hostClassifiedTotal() const
	{
		return hostCutSum;
	}

	void DeviceCutRoute::setHostTerms( bool all )
	{
		hostTermsOnly = all;
	}

	int DeviceCutRoute::largestPoints() const
	{
		return largest;
	}

	int DeviceCutRoute::dofsPerElement() const
	{
		return dofs;
	}

	int DeviceCutRoute::pointBound() const
	{
		return bound;
	}

	CutPointInputs DeviceCutRoute::pointInputs( CutQuantity quantity, CutSourcePhysics const &physics,
	                                            mfem::Vector const &potential, int potentialStart ) const
	{
		CutPointInputs in{};
		in.physics = physics;
		in.quantity = static_cast< int >( quantity );
		in.basis = basis.view();
		in.maps = maps.Read();
		in.elementDofs = elementDofs.Read();
		in.state = potential.Read();
		in.potentialStart = potentialStart;
		in.interpolant = hasInterpolant ? interpolantData.Read() : nullptr;
		in.labels = labels.Read();
		in.signs = signs.Read();
		in.labelKinds = labelKinds.Read();
		in.dofs = dofs;
		return in;
	}

	bool DeviceCutRoute::integrate( CutQuantity quantity, CutSourcePhysics const &physics,
	                                mfem::Vector const &potential, int potentialStart, mfem::Vector &out,
	                                mfem::Vector *totalsOut, CutHostTerm const &host )
	{
		if ( !ready )
			return false;
		bool const block = cutQuantityIsBlock( quantity );
		int const listed = list.Size();
		int const width = block ? dofs*dofs : dofs;
		out.SetSize( listed*width );
		out.UseDevice( true );
		if ( totalsOut )
		{
			totalsOut->SetSize( listed );
			totalsOut->UseDevice( true );
		}
		if ( listed == 0 )
			return true;

		CutPointInputs const inputs = pointInputs( quantity, physics, potential, potentialStart );
		for ( int s = 0; s < 3; ++s )
		{
			pointCoefficient[ s ].SetSize( std::max( 1, totals[ s ] ) );
			pointCoefficient[ s ].UseDevice( true );
			if ( built > 0 && totals[ s ] > 0
			     && !cutCoefficientKernel( inputs, list, pointOffsets, built, s, totals[ s ], pointX[ s ], pointY[ s ],
			                               pointW[ s ], pointCoefficient[ s ] ) )
				return false;
		}
		if ( !cutSumKernel( basis.view(), pointOffsets, built, listed, block, static_cast< int >( quantity ),
		                    pointX, pointY, pointCoefficient, out, totalsOut ) )
			return false;

		// The edge parts on the rule's own derivative, on the device-built
		// elements; the host's slots take theirs from the host below.
		if ( physics.ownDerivative != 0 && built > 0 && !hostTermsOnly )
		{
			if ( !motionLocated )
				return false;
			CutMotionView view{};
			for ( int s = 0; s < 2; ++s )
			{
				view.x[ s ] = motionX[ s ].Read();
				view.y[ s ] = motionY[ s ].Read();
				view.w[ s ] = motionW[ s ].Read();
				view.motion[ s ] = motionData[ s ].Read();
			}
			view.records = records.Read();
			view.tables = deviceTables();
			view.latticeShape = latticeShape.Read();
			view.count = count;
			if ( !cutMotionKernel( inputs, view, list, pointOffsets, built, out, totalsOut ) )
				return false;
		}

		// The host's share, into its slots.
		if ( hostSlots.Size() > 0 )
		{
			int const hostCount = hostSlots.Size();
			int const termWidth = block ? width : width + 1;
			std::vector< int > which( static_cast< std::size_t >( hostCount ) );
			countedHostRead( list, __LINE__ );
			int const *const listHost = list.HostRead();
			int const *const slotHost = hostSlots.HostRead();
			for ( int k = 0; k < hostCount; ++k )
				which[ static_cast< std::size_t >( k ) ] = listHost[ slotHost[ k ] ];
			std::vector< mfem::Vector > elfuns;
			hostElementDofs( potential, potentialStart, which, elfuns );
			hostTerms.SetSize( hostCount*termWidth );
			hostTerms.UseDevice( true );
			mfem::real_t *const terms = hostTerms.HostWrite();
			mfem::Vector one( termWidth );
			one.UseDevice( false );
			for ( int k = 0; k < hostCount; ++k )
			{
				one = 0.0;
				host( which[ static_cast< std::size_t >( k ) ], elfuns[ static_cast< std::size_t >( k ) ], one );
				for ( int i = 0; i < termWidth; ++i )
					terms[ k*termWidth + i ] = one( i );
			}
			hostTerms.Read();
			if ( !cutAddSlotsKernel( hostTerms, hostSlots, width, termWidth, out, block ? nullptr : totalsOut ) )
				return false;
		}
		return true;
	}

	bool DeviceCutRoute::estimate( CutSourcePhysics const &physics, mfem::GridFunction const &psi,
	                               mfem::GridFunction const &flux, ConductorFieldView const *conductors,
	                               std::vector< int > &elementsOut, std::vector< double > &divergenceOut,
	                               std::vector< double > &worstOut )
	{
		elementsOut.clear();
		divergenceOut.clear();
		worstOut.clear();
		if ( !ready || hostTermsOnly )
			return false;
		mfem::FiniteElementSpace const &psiSpace = *psi.FESpace();
		mfem::FiniteElementSpace const &fluxSpace = *flux.FESpace();
		if ( psiSpace.GetNE() != elementCount || fluxSpace.GetNE() != elementCount || psiSpace.GetVDim() != 1
		     || fluxSpace.GetVDim() != 2 )
			return false;
		if ( !estimatePsiBasis.build( psiSpace ) || !estimateFluxBasis.build( fluxSpace ) )
			return false;
		if ( built <= 0 )
			return true;

		/*
		 * EACH ELEMENT'S DOFS, as GetElementVDofs() lists them: the flux's
		 * two components one after the other. L2 dofs carry no sign. Once per
		 * call: the estimate is once per cycle, and these are O( N ).
		 */
		int const psiDofs = estimatePsiBasis.view().dofs;
		int const fluxDofs = estimateFluxBasis.view().dofs;
		estimatePsiDofs.SetSize( elementCount*psiDofs );
		estimateFluxDofs.SetSize( elementCount*2*fluxDofs );
		{
			int *const psiOut = estimatePsiDofs.HostWrite();
			int *const fluxOut = estimateFluxDofs.HostWrite();
			mfem::Array< int > vdofs;
			for ( int e = 0; e < elementCount; ++e )
			{
				psiSpace.GetElementVDofs( e, vdofs );
				if ( vdofs.Size() != psiDofs )
					return false;
				for ( int j = 0; j < psiDofs; ++j )
					psiOut[ e*psiDofs + j ] = vdofs[ j ];
				fluxSpace.GetElementVDofs( e, vdofs );
				if ( vdofs.Size() != 2*fluxDofs )
					return false;
				for ( int j = 0; j < 2*fluxDofs; ++j )
					fluxOut[ e*2*fluxDofs + j ] = vdofs[ j ];
			}
		}

		CutEstimatorInputs inputs{};
		inputs.physics = physics;
		inputs.potentialBasis = basis.view();
		inputs.psiBasis = estimatePsiBasis.view();
		inputs.fluxBasis = estimateFluxBasis.view();
		inputs.maps = maps.Read();
		inputs.psiDofs = estimatePsiDofs.Read();
		inputs.psi = psi.Read();
		inputs.fluxDofs = estimateFluxDofs.Read();
		inputs.flux = flux.Read();
		inputs.interpolant = hasInterpolant ? interpolantData.Read() : nullptr;
		inputs.labels = labels.Read();
		inputs.hasConductors = conductors != nullptr ? 1 : 0;
		if ( conductors != nullptr )
			inputs.conductors = *conductors;

		estimateDivergence.SetSize( built );
		estimateDivergence.UseDevice( true );
		estimateWorst.SetSize( built );
		estimateWorst.UseDevice( true );
		estimateServed.SetSize( built );
		if ( !cutEstimatorKernel( inputs, list, records, pointOffsets, built, pointX, pointY, pointW,
		                          estimateDivergence, estimateWorst, estimateServed ) )
			return false;

		countedHostRead( list, __LINE__ );
		int const *const listHost = list.HostRead();
		int const *const servedHost = estimateServed.HostRead();
		mfem::real_t const *const divergenceHost = estimateDivergence.HostRead();
		mfem::real_t const *const worstHost = estimateWorst.HostRead();
		for ( int k = 0; k < built; ++k )
		{
			if ( servedHost[ k ] < 0 )
				throw std::invalid_argument(
					"meq::DeviceCutRoute::estimate: a surface point of element " + std::to_string( listHost[ k ] )
					+ "'s cut rule lies ON a conductor filament, where the field is genuinely infinite (the host's "
					  "meq::filamentGradPsi() refuses the same point)" );
			if ( servedHost[ k ] != 0 )
			{
				elementsOut.push_back( listHost[ k ] );
				divergenceOut.push_back( static_cast< double >( divergenceHost[ k ] ) );
				worstOut.push_back( static_cast< double >( worstHost[ k ] ) );
			}
		}
		return true;
	}

	void DeviceCutRoute::hostRule( int index, CutQuadrature< mfem::real_t > &rule, CutElementRecord &record ) const
	{
		countedHostRead( records, __LINE__ );
		record = records.HostRead()[ index ];
		rule.inside.clear();
		rule.outside.clear();
		rule.surface.clear();
		rule.classification = static_cast< CutClass >( record.classification );
		if ( index >= built || record.overflow != 0 )
			return;
		int const *const offsets = pointOffsets.HostRead();
		CutLeaf< mfem::real_t > const *const leafHost = leaves.HostRead();
		CutTables< mfem::real_t > const &t = hostTables;
		for ( int s = 0; s < 3; ++s )
		{
			int const begin = offsets[ s*( built + 1 ) + index ];
			int const end = offsets[ s*( built + 1 ) + index + 1 ];
			mfem::real_t const *const x = pointX[ s ].HostRead();
			mfem::real_t const *const y = pointY[ s ].HostRead();
			mfem::real_t const *const w = pointW[ s ].HostRead();
			for ( int q = begin; q < end; ++q )
			{
				if ( s == static_cast< int >( CutRuleSide::Surface ) )
					rule.surface.push_back( { x[ q ], y[ q ], w[ q ], 0, 0 } );
				else if ( s == static_cast< int >( CutRuleSide::Inside ) )
					rule.inside.push_back( { x[ q ], y[ q ], w[ q ] } );
				else
					rule.outside.push_back( { x[ q ], y[ q ], w[ q ] } );
			}
		}
		// The normals are not stored on the device; the test regenerates them
		// from the leaves by the same expression.
		std::size_t surface = 0;
		for ( int l = 0; l < record.leaves; ++l )
		{
			CutLeaf< mfem::real_t > const &leaf = leafHost[ index*capacity + l ];
			if ( leaf.kind != static_cast< int >( CutLeafKind::Cut ) )
				continue;
			for ( int g = 0; g < t.gauss; ++g, ++surface )
			{
				int side = 0, at = 0;
				mfem::real_t x = 0, y = 0, w = 0, nx = 0, ny = 0;
				cutLeafPoint( t, leaf, g, side, at, x, y, w, nx, ny );
				rule.surface[ surface ].normalX = nx;
				rule.surface[ surface ].normalY = ny;
			}
		}
	}

	bool DeviceCutRoute::scatterRows( mfem::Vector const &rows, int start, mfem::Vector &out ) const
	{
		if ( list.Size() == 0 )
			return true;
		return cutScatterRowsKernel( list, elementDofs, dofs, rows, start, out );
	}

	bool DeviceCutRoute::scatterTotals( mfem::Vector const &totalsIn, mfem::Vector &perElement ) const
	{
		if ( list.Size() == 0 )
			return true;
		return cutScatterTotalsKernel( list, totalsIn, perElement );
	}
}
