#include "CutRoute.hpp"

#include "Crossings.hpp"

#include "mfem/general/reducers.hpp"
#include "mfem/general/scan.hpp"

/*
 * THE LAUNCHES OF THE CUT RULE'S DEVICE ROUTE, AND NOTHING ELSE: CutRoute.hpp
 * says what each is, CutRoute.cpp in what order they run.
 *
 * COMPILED WITHOUT FMA CONTRACTION (CMakeLists.txt), for meq::DeviceRows'
 * recorded reason: K1 and K3 are meq::CutRule's own arithmetic, which the host
 * build rounds twice, and their acceptance is the host's certificate and
 * points to the bit; K4's sums are ordered for the same contract.
 */

namespace meq
{

#if defined( MFEM_USE_CUDA_OR_HIP_LANG )

	bool cutClassifyKernel( CutTables< mfem::real_t > const &tables, mfem::Vector const &latticeShape,
	                        mfem::Array< int > const &elementDofs, mfem::Vector const &potential, int potentialStart,
	                        mfem::Vector const *interpolant, mfem::Array< int > const &candidates, int elements,
	                        int dofs, CutLabels const &labelsIn, mfem::Vector &coefficients,
	                        mfem::Array< int > &classes, mfem::Array< int > &flags, mfem::Array< SourceReal > &labels,
	                        mfem::Vector &signs, mfem::Array< int > &labelKinds, mfem::Array< int > &doubly,
	                        mfem::Array< int > *multiArc, mfem::Array< int > *crossingOverflow )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) || elements <= 0 )
			return false;
		CutTables< mfem::real_t > const t = tables;
		auto const *shape = latticeShape.Read();
		auto const *table = elementDofs.Read();
		auto const *state = potential.Read();
		auto const *shift = interpolant ? interpolant->Read() : nullptr;
		auto const *candidate = candidates.Read();
		auto *coefficient = coefficients.Write();
		auto *cls = classes.Write();
		auto *flag = flags.Write();
		auto *labelOut = labels.Write();
		auto *signOut = signs.Write();
		auto *kindOut = labelKinds.Write();
		auto *doublyOut = doubly.Write();
		auto *multiOut = multiArc ? multiArc->Write() : nullptr;
		auto *overflowOut = crossingOverflow ? crossingOverflow->Write() : nullptr;
		int const count = t.count;
		double const outer = labelsIn.outer;
		double const inner = labelsIn.inner;
		double const sign = labelsIn.sign;
		bool const box = labelsIn.box != 0;
		int const cut = static_cast< int >( CutClass::Cut );
		int const insideClass = static_cast< int >( CutClass::Inside );
		int const outsideClass = static_cast< int >( CutClass::Outside );
		/*
		 * SourceIntegrator::certify()'s and certifyBox()'s arithmetic,
		 * operation for operation: the lattice values summed from zero in dof
		 * order in real_t, each label's level set formed in DOUBLE as the host
		 * forms it (psi promoted, the labels and the sign doubles) and rounded
		 * once, the Bernstein transform, and CutRule::classify(). Beside a box
		 * the outer label first: Outside by either label is Outside, inside
		 * both Inside, cut by one Cut on that label's coefficients, label and
		 * sign (-s for the inner), and cut by both DOUBLY CUT, Inside and
		 * not listed, as certifyBox() calls it. With @a multiArc, each label's
		 * boundary crossings where it cuts, the larger of the two, as
		 * SourceIntegrator::labelCrossings() counts them (cutBoundaryCrossings()),
		 * flagged above two, and a walk that outgrew its stack flagged in
		 * @a crossingOverflow.
		 */
		mfem::forall( elements, [ = ] MFEM_HOST_DEVICE ( int e )
		{
			labelOut[ e ] = outer;
			signOut[ e ] = static_cast< mfem::real_t >( sign );
			kindOut[ e ] = 0;
			doublyOut[ e ] = 0;
			flag[ e ] = 0;
			if ( multiOut )
			{
				multiOut[ e ] = 0;
				overflowOut[ e ] = 0;
			}
			// labelCrossings()'s count, flagged where it reads more than one
			// arc; a walk past the stack is the host's, flagged apart.
			auto crossingsOf = [ & ]( mfem::real_t const *coefficientsOf, int &most )
			{
				int const c = cutBoundaryCrossings( t, coefficientsOf );
				if ( c < 0 )
					overflowOut[ e ] = 1;
				most = c > most ? c : most;
			};
			if ( candidate[ e ] != 1 )
			{
				cls[ e ] = -1 - candidate[ e ];
				return;
			}
			mfem::real_t u[ triangleBasisMaxDofs ];
			for ( int i = 0; i < dofs; ++i )
			{
				u[ i ] = state[ potentialStart + table[ e*dofs + i ] ];
				if ( shift )
					u[ i ] = u[ i ] + shift[ e*dofs + i ];
			}
			mfem::real_t psi[ triangleBasisMaxDofs ];
			mfem::real_t values[ triangleBasisMaxDofs ];
			for ( int q = 0; q < count; ++q )
			{
				mfem::real_t sum = 0;
				for ( int i = 0; i < dofs; ++i )
					sum += shape[ q*dofs + i ]*u[ i ];
				psi[ q ] = sum;
				values[ q ] = static_cast< mfem::real_t >( sign*( static_cast< double >( sum ) - outer ) );
			}
			mfem::real_t *const own = coefficient + e*count;
			cutBernstein( t, values, own );
			int const outerClass = cutRuleClassify( t, own );
			if ( !box )
			{
				cls[ e ] = outerClass;
				flag[ e ] = outerClass == cut ? 1 : 0;
				if ( multiOut && outerClass == cut )
				{
					int most = 0;
					crossingsOf( own, most );
					multiOut[ e ] = most > 2 ? 1 : 0;
				}
				return;
			}
			if ( outerClass == outsideClass )
			{
				cls[ e ] = outsideClass;
				return;
			}
			for ( int q = 0; q < count; ++q )
				values[ q ] = static_cast< mfem::real_t >( sign*( inner - static_cast< double >( psi[ q ] ) ) );
			mfem::real_t innerCoefficients[ triangleBasisMaxDofs ];
			cutBernstein( t, values, innerCoefficients );
			int const innerClass = cutRuleClassify( t, innerCoefficients );
			if ( innerClass == outsideClass )
			{
				cls[ e ] = outsideClass;
				return;
			}
			if ( multiOut )
			{
				int most = 0;
				if ( outerClass == cut )
					crossingsOf( own, most );
				if ( innerClass == cut )
					crossingsOf( innerCoefficients, most );
				multiOut[ e ] = most > 2 ? 1 : 0;
			}
			if ( outerClass == insideClass && innerClass == insideClass )
			{
				cls[ e ] = insideClass;
				return;
			}
			if ( outerClass == cut && innerClass == cut )
			{
				doublyOut[ e ] = 1;
				cls[ e ] = insideClass;
				return;
			}
			if ( innerClass == cut )
			{
				for ( int q = 0; q < count; ++q )
					own[ q ] = innerCoefficients[ q ];
				labelOut[ e ] = inner;
				signOut[ e ] = static_cast< mfem::real_t >( -sign );
				kindOut[ e ] = 1;
			}
			cls[ e ] = cut;
			flag[ e ] = 1;
		} );
		return true;
	}

	bool cutSelectKernel( mfem::Array< int > const &indices, mfem::Array< int > const &flags,
	                      mfem::Array< int > &out, mfem::Array< int > &selectedCount, int &selected )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		int const n = indices.Size();
		out.SetSize( std::max( 1, n ) );
		selectedCount.SetSize( 1 );
		mfem::CopyFlagged( true, indices.Read(), flags.Read(), out.Write(), selectedCount.Write(),
		                   static_cast< std::size_t >( n ) );
		countedHostRead( selectedCount, __LINE__ );
		selected = selectedCount.HostRead()[ 0 ];
		// The list is what K3 reads; the count crossed and nothing else.
		out.Read();
		return true;
	}

	bool cutLeavesKernel( CutTables< mfem::real_t > const &tables, mfem::Vector const &coefficients,
	                      mfem::Array< int > const &list, int built, int capacity, int pointBound,
	                      mfem::Array< CutLeaf< mfem::real_t > > &leaves, mfem::Array< CutElementRecord > &records,
	                      mfem::Array< int > &pointCounts, int &overflows, int &largest,
	                      CutMotionInputs const *motion, int &mismatches, int &climbs )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) || built <= 0 )
			return false;
		CutTables< mfem::real_t > const t = tables;
		int const count = t.count;
		bool const withMotion = motion != nullptr;
		CutMotionInputs const mi = withMotion ? *motion : CutMotionInputs{};
		int const stride = withMotion ? cutLeafMotionStride( mi.tables ) : 0;
		int const cut = static_cast< int >( CutClass::Cut );
		auto const *coefficient = coefficients.Read();
		auto const *element = list.Read();
		auto *leaf = leaves.Write();
		auto *record = records.Write();
		auto *counts = pointCounts.Write();
		/*
		 * ONE THREAD PER CUT ELEMENT. Its work is bounded by construction --
		 * the stack is cutStackCapacity children, the leaves `capacity`, the
		 * points `pointBound` -- and an element past any of them is flagged
		 * and its counts zeroed, so the expansion skips it and the host
		 * builds it.
		 */
		mfem::forall( built, [ = ] MFEM_HOST_DEVICE ( int k )
		{
			CutElementRecord r{};
			cutRuleLeaves( t, coefficient + element[ k ]*count, leaf + k*capacity, capacity, pointBound, r );
			if ( withMotion )
			{
				/*
				 * THE CONSTRUCTION IN DOUBLE (SourceIntegrator::ruleInDouble()):
				 * the level set at the lattice from the element's dofs in
				 * double, its Bernstein form on the double tables, and the rule
				 * with its curve motion. Where it does not cut the element or
				 * places other counts than the working rule's, the element is
				 * the host's, whose motion falls back as ruleMotion()'s does.
				 */
				CutElementRecord moved{};
				if ( r.overflow == 0 && r.classification == cut )
				{
					int const e = element[ k ];
					int const dofs = mi.dofs;
					double values[ cutMaximumCoefficients ];
					double bernstein[ cutMaximumCoefficients ];
					for ( int q = 0; q < count; ++q )
					{
						double psi = 0;
						for ( int j = 0; j < dofs; ++j )
						{
							mfem::real_t u = mi.state[ mi.potentialStart + mi.elementDofs[ e*dofs + j ] ];
							if ( mi.interpolant )
								u = u + mi.interpolant[ e*dofs + j ];
							psi += static_cast< double >( mi.latticeShape[ q*dofs + j ] )*static_cast< double >( u );
						}
						values[ q ] = static_cast< double >( mi.signs[ e ] )*( psi - static_cast< double >( mi.labels[ e ] ) );
					}
					cutBernstein( mi.tables, values, bernstein );
					cutRuleLeaves( mi.tables, bernstein, mi.leaves + k*capacity, capacity, pointBound, moved,
					               mi.curve + k*capacity*stride );
					if ( moved.overflow != 0 || moved.classification != cut || moved.inside != r.inside
					     || moved.outside != r.outside )
					{
						r.overflow = 1;
						r.motionDiffers = 1;
					}
				}
				mi.records[ k ] = moved;
			}
			record[ k ] = r;
			bool const keep = r.overflow == 0;
			counts[ k ] = keep ? r.inside : 0;
			counts[ built + k ] = keep ? r.outside : 0;
			counts[ 2*built + k ] = keep ? r.surface : 0;
		} );
		int total = 0;
		mfem::Array< int > work;
		auto const *recordRead = records.Read();
		// K3's own overflow; an element the construction in double moved to
		// the host is counted apart (motionDiffers).
		mfem::reduce( built, total,
		              [ = ] MFEM_HOST_DEVICE ( int k, int &r )
		              {
		                      r += recordRead[ k ].overflow != 0 && recordRead[ k ].overflow != cutOverflowClimb
		                           && recordRead[ k ].motionDiffers == 0 ? 1 : 0;
		              },
		              mfem::SumReducer< int >{}, true, work );
		overflows = total;
		// The order ladder's climbs, apart: no bound was passed.
		int climbed = 0;
		mfem::Array< int > climbWork;
		mfem::reduce( built, climbed,
		              [ = ] MFEM_HOST_DEVICE ( int k, int &r )
		              {
		                      r += recordRead[ k ].overflow == cutOverflowClimb ? 1 : 0;
		              },
		              mfem::SumReducer< int >{}, true, climbWork );
		climbs = climbed;
		int differ = 0;
		if ( withMotion )
		{
			mfem::Array< int > differWork;
			mfem::reduce( built, differ,
			              [ = ] MFEM_HOST_DEVICE ( int k, int &r )
			              {
			                      r += recordRead[ k ].motionDiffers != 0 ? 1 : 0;
			              },
			              mfem::SumReducer< int >{}, true, differWork );
		}
		mismatches = differ;
		int most = 0;
		mfem::Array< int > maxWork;
		mfem::reduce( built, most,
		              [ = ] MFEM_HOST_DEVICE ( int k, int &r )
		              {
		                      int const points = recordRead[ k ].overflow != 0 ? 0
		                                         : recordRead[ k ].inside + recordRead[ k ].outside;
		                      r = points > r ? points : r;
		              },
		              mfem::MaxReducer< int >{}, true, maxWork );
		largest = most;
		return true;
	}

	bool cutOffsetsKernel( mfem::Array< int > const &pointCounts, int built, mfem::Array< int > &pointOffsets,
	                       int totals[ 3 ] )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) || built <= 0 )
			return false;
		auto const *counts = pointCounts.Read();
		auto *offsets = pointOffsets.Write();
		mfem::forall( 3, [ = ] MFEM_HOST_DEVICE ( int s ) { offsets[ s*( built + 1 ) ] = 0; } );
		for ( int s = 0; s < 3; ++s )
			mfem::InclusiveScan( true, counts + s*built, offsets + s*( built + 1 ) + 1,
			                     static_cast< std::size_t >( built ) );
		mfem::Array< int > last( 3 );
		auto *lastWrite = last.Write();
		mfem::forall( 3, [ = ] MFEM_HOST_DEVICE ( int s ) { lastWrite[ s ] = offsets[ s*( built + 1 ) + built ]; } );
		countedHostRead( last, __LINE__ );
		int const *const host = last.HostRead();
		for ( int s = 0; s < 3; ++s )
			totals[ s ] = host[ s ];
		return true;
	}

	bool cutExpandKernel( CutTables< mfem::real_t > const &tables, mfem::Array< CutLeaf< mfem::real_t > > const &leaves,
	                      mfem::Array< CutElementRecord > const &records, mfem::Array< int > const &pointOffsets,
	                      int built, int capacity, mfem::Vector *x, mfem::Vector *y, mfem::Vector *w,
	                      CutMotionInputs const *motion, CutMotionPoints const *motionPoints )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) || built <= 0 )
			return false;
		CutTables< mfem::real_t > const t = tables;
		auto const *leaf = leaves.Read();
		auto const *record = records.Read();
		auto const *offsets = pointOffsets.Read();
		mfem::real_t *px[ 3 ];
		mfem::real_t *py[ 3 ];
		mfem::real_t *pw[ 3 ];
		for ( int s = 0; s < 3; ++s )
		{
			px[ s ] = x[ s ].Write();
			py[ s ] = y[ s ].Write();
			pw[ s ] = w[ s ].Write();
		}
		mfem::real_t *const x0 = px[ 0 ], *const x1 = px[ 1 ], *const x2 = px[ 2 ];
		mfem::real_t *const y0 = py[ 0 ], *const y1 = py[ 1 ], *const y2 = py[ 2 ];
		mfem::real_t *const w0 = pw[ 0 ], *const w1 = pw[ 1 ], *const w2 = pw[ 2 ];
		/*
		 * ONE THREAD PER LEAF, writing each of its points at its place in its
		 * element's rule: build()'s points in build()'s order, by
		 * cutLeafPoint()'s expression.
		 */
		mfem::forall( built*capacity, [ = ] MFEM_HOST_DEVICE ( int i )
		{
			int const k = i/capacity;
			int const l = i - k*capacity;
			if ( record[ k ].overflow != 0 || l >= record[ k ].leaves )
				return;
			CutLeaf< mfem::real_t > const &one = leaf[ i ];
			int const points = cutLeafPointCount( t, one );
			for ( int index = 0; index < points; ++index )
			{
				int side = 0, at = 0;
				mfem::real_t a = 0, b = 0, c = 0, nx = 0, ny = 0;
				cutLeafPoint( t, one, index, side, at, a, b, c, nx, ny );
				int const where = offsets[ side*( built + 1 ) + k ] + at;
				mfem::real_t *const xs = side == 0 ? x0 : ( side == 1 ? x1 : x2 );
				mfem::real_t *const ys = side == 0 ? y0 : ( side == 1 ? y1 : y2 );
				mfem::real_t *const ws = side == 0 ? w0 : ( side == 1 ? w1 : w2 );
				xs[ where ] = a;
				ys[ where ] = b;
				ws[ where ] = c;
			}
		} );
		if ( !motion || !motionPoints )
			return true;
		/*
		 * THE CONSTRUCTION IN DOUBLE'S POINTS AND MOTION, one thread per
		 * leaf, at the working rule's offsets: K3 kept only the elements
		 * whose two constructions place the same counts on each side.
		 */
		CutMotionInputs const mi = *motion;
		CutMotionPoints const mp = *motionPoints;
		int const stride = cutLeafMotionStride( mi.tables );
		int const count = mi.tables.count;
		mfem::forall( built*capacity, [ = ] MFEM_HOST_DEVICE ( int i )
		{
			int const k = i/capacity;
			int const l = i - k*capacity;
			if ( record[ k ].overflow != 0 || l >= mi.records[ k ].leaves )
				return;
			CutLeaf< double > const &one = mi.leaves[ i ];
			int const points = cutLeafPointCount( mi.tables, one );
			for ( int index = 0; index < points; ++index )
			{
				int side = 0, at = 0;
				double a = 0, b = 0, c = 0, nx = 0, ny = 0;
				cutLeafPoint( mi.tables, one, index, side, at, a, b, c, nx, ny );
				if ( side == static_cast< int >( CutRuleSide::Surface ) )
					continue;
				int const where = offsets[ side*( built + 1 ) + k ] + at;
				mp.x[ side ][ where ] = a;
				mp.y[ side ][ where ] = b;
				mp.w[ side ][ where ] = c;
				double *const into = mp.motion[ side ] + where*3*count;
				cutLeafPointMotion( mi.tables, one, mi.curve + i*stride, index, into, into + count, into + 2*count );
			}
		} );
		return true;
	}

	bool cutMotionKernel( CutPointInputs const &inputs, CutMotionView const &motionView, mfem::Array< int > const &list,
	                      mfem::Array< int > const &pointOffsets, int built, mfem::Vector &out, mfem::Vector *totals )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) || built <= 0 )
			return false;
		CutPointInputs const in = inputs;
		CutMotionView const mv = motionView;
		int const quantity = in.quantity;
		int const jacobian = static_cast< int >( CutQuantity::Jacobian );
		int const axisColumn = static_cast< int >( CutQuantity::AxisColumn );
		int const boundaryColumn = static_cast< int >( CutQuantity::BoundaryColumn );
		int const currentRow = static_cast< int >( CutQuantity::CurrentRow );
		int const cornerAxis = static_cast< int >( CutQuantity::CornerAxis );
		int const cornerBoundary = static_cast< int >( CutQuantity::CornerBoundary );
		bool const residual = quantity == jacobian || quantity == axisColumn || quantity == boundaryColumn;
		bool const plasma = quantity == currentRow || quantity == cornerAxis || quantity == cornerBoundary;
		// No edge part, or the transport form's: nothing to add.
		if ( ( !residual && !plasma ) || in.physics.ownDerivative == 0 || in.physics.edge == mfem::real_t( 0 ) )
			return true;
		int const dofs = in.dofs;
		int const count = mv.count;
		bool const block = quantity == jacobian;
		auto const *element = list.Read();
		auto const *offsets = pointOffsets.Read();
		auto *rows = out.ReadWrite();
		auto *total = totals ? totals->ReadWrite() : nullptr;
		/*
		 * ONE THREAD PER DEVICE-BUILT ELEMENT AND ROW r: the row's sum's
		 * derivative through the points against each coefficient,
		 * sum_q [ dw_q G( x_q ) + w_q grad G( x_q ) . dx_q ], G = |det J| a
		 * phi_r/R (a alone at r = nd), in the reference coordinates, over the
		 * inside points then the outside ones in build()'s order,
		 * Neumaier-compensated in double: SourceIntegrator::ruleMotion()'s
		 * expressions in its order. Then chained, and added once.
		 */
		mfem::forall( built*( dofs + 1 ), [ = ] MFEM_HOST_DEVICE ( int index )
		{
			int const slot = index/( dofs + 1 );
			int const r = index - slot*( dofs + 1 );
			if ( mv.records[ slot ].overflow != 0 )
				return;
			int const e = element[ slot ];
			bool const inner = in.labelKinds[ e ] == 1;
			// The label whose edge this quantity takes (EDGE-NEWTON-PLAN.md
			// section 1.9), as integrateCutBorder() reads its edges.
			bool takes = quantity == jacobian || quantity == currentRow;
			if ( quantity == boundaryColumn || quantity == cornerBoundary )
				takes = !inner;
			if ( quantity == axisColumn || quantity == cornerAxis )
				takes = inner;
			if ( !takes || ( block && r == dofs ) || ( quantity == currentRow && r != dofs )
			     || ( !block && quantity != currentRow && r == dofs && !total ) )
				return;
			CutSourcePhysics const &f = in.physics;
			double const scale = static_cast< double >( f.edge )
			                     *static_cast< double >( inner ? f.innerWeight : f.outerWeight );
			if ( scale == 0.0 )
				return;
			mfem::real_t u[ triangleBasisMaxDofs ];
			for ( int j = 0; j < dofs; ++j )
			{
				u[ j ] = in.state[ in.potentialStart + in.elementDofs[ e*dofs + j ] ];
				if ( in.interpolant )
					u[ j ] = u[ j ] + in.interpolant[ e*dofs + j ];
			}
			AffineTriangle const &map = in.maps[ e ];
			double const radiusX = map.jacobian[ 0 ];
			double const radiusY = map.jacobian[ 1 ];
			double const zX = map.jacobian[ 2 ];
			double const zY = map.jacobian[ 3 ];
			double const determinant = map.determinant;
			double sum[ cutMaximumCoefficients ];
			double compensation[ cutMaximumCoefficients ];
			for ( int c = 0; c < count; ++c )
			{
				sum[ c ] = 0;
				compensation[ c ] = 0;
			}
			for ( int s = 0; s < ( residual ? 2 : 1 ); ++s )
				for ( int q = offsets[ s*( built + 1 ) + slot ]; q < offsets[ s*( built + 1 ) + slot + 1 ]; ++q )
				{
					mfem::real_t const xi = static_cast< mfem::real_t >( mv.x[ s ][ q ] );
					mfem::real_t const eta = static_cast< mfem::real_t >( mv.y[ s ][ q ] );
					mfem::real_t phi[ triangleBasisMaxDofs ];
					mfem::real_t dxi[ triangleBasisMaxDofs ];
					mfem::real_t deta[ triangleBasisMaxDofs ];
					cutShapeGradients( in.basis, xi, eta, phi, dxi, deta );
					mfem::real_t radiusAt = 0, zAt = 0;
					affineTransform( map, xi, eta, radiusAt, zAt );
					double const radius = radiusAt;
					double const z = zAt;
					double psi = 0, psiX = 0, psiY = 0;
					for ( int j = 0; j < dofs; ++j )
					{
						psi += phi[ j ]*u[ j ];
						psiX += dxi[ j ]*u[ j ];
						psiY += deta[ j ]*u[ j ];
					}
					// a and its exact partials, in R and z at fixed psi and in psi.
					double a = 0, aR = 0, aZ = 0, aPsi = 0;
					if ( s == 0 && residual )
					{
						SourceReal dR = 0, dZ = 0;
						sourceFInsideSlopes( f.source, f.knots, radius, z, psi, dR, dZ );
						aR = -( dR + coilFSlope( f.coils, f.coilCount, f.permeability, radius, z ) );
						aZ = -dZ;
						aPsi = -sourceDFdPsiInside( f.source, f.knots, radius, z, psi );
						a = -( sourceFInside( f.source, f.knots, radius, z, psi )
						       + coilF( f.coils, f.coilCount, f.permeability, radius, z ) );
					}
					else if ( s == 0 )
					{
						SourceReal dR = 0, dZ = 0;
						sourceFInsideSlopes( f.source, f.knots, radius, z, psi, dR, dZ );
						aR = dR;
						aZ = dZ;
						aPsi = sourceDFdPsiInside( f.source, f.knots, radius, z, psi );
						a = sourceFInside( f.source, f.knots, radius, z, psi );
					}
					else
					{
						aR = -coilFSlope( f.coils, f.coilCount, f.permeability, radius, z );
						a = -coilF( f.coils, f.coilCount, f.permeability, radius, z );
						if ( a == 0.0 && aR == 0.0 )
							continue;
					}
					double const base = determinant*a/radius;
					double const baseX = determinant*( aR*radiusX + aZ*zX + aPsi*psiX )/radius
					                     - determinant*a*radiusX/( radius*radius );
					double const baseY = determinant*( aR*radiusY + aZ*zY + aPsi*psiY )/radius
					                     - determinant*a*radiusY/( radius*radius );
					double value = base, slopeX = baseX, slopeY = baseY;
					if ( r < dofs )
					{
						value = base*phi[ r ];
						slopeX = baseX*phi[ r ] + base*dxi[ r ];
						slopeY = baseY*phi[ r ] + base*deta[ r ];
					}
					double const weight = mv.w[ s ][ q ];
					double const *const m = mv.motion[ s ] + q*3*count;
					for ( int c = 0; c < count; ++c )
					{
						double const term = m[ 2*count + c ]*value + weight*( slopeX*m[ c ] + slopeY*m[ count + c ] );
						double const next = sum[ c ] + term;
						compensation[ c ] += ( sum[ c ] >= 0 ? sum[ c ] : -sum[ c ] ) >= ( term >= 0 ? term : -term )
						                     ? ( sum[ c ] - next ) + term : ( term - next ) + sum[ c ];
						sum[ c ] = next;
					}
				}
			for ( int c = 0; c < count; ++c )
				sum[ c ] += compensation[ c ];

			// levelSetJacobian(): d c/d u_j = sign L^-1 S_j, d c/d label = -sign.
			double const sign = static_cast< double >( in.signs[ e ] );
			auto alongDof = [ & ]( int j, double *into )
			{
				mfem::real_t values[ cutMaximumCoefficients ];
				mfem::real_t coefficients[ cutMaximumCoefficients ];
				for ( int q = 0; q < count; ++q )
					values[ q ] = mv.latticeShape[ q*dofs + j ];
				cutBernstein( mv.tables, values, coefficients );
				for ( int c = 0; c < count; ++c )
					into[ c ] = sign*static_cast< double >( coefficients[ c ] );
			};
			double rate = 0;
			for ( int c = 0; c < count; ++c )
				rate += sum[ c ];
			double const labelRate = scale*( -sign )*rate;
			double along[ cutMaximumCoefficients ];
			if ( block )
			{
				for ( int j = 0; j < dofs; ++j )
				{
					alongDof( j, along );
					double entry = 0;
					for ( int c = 0; c < count; ++c )
						entry += sum[ c ]*along[ c ];
					rows[ slot*dofs*dofs + r + j*dofs ] += static_cast< mfem::real_t >( scale*entry );
				}
				return;
			}
			if ( quantity == currentRow )
			{
				for ( int i = 0; i < dofs; ++i )
				{
					alongDof( i, along );
					double entry = 0;
					for ( int c = 0; c < count; ++c )
						entry += sum[ c ]*along[ c ];
					rows[ slot*dofs + i ] += static_cast< mfem::real_t >( scale*entry );
				}
				if ( total )
					total[ slot ] += static_cast< mfem::real_t >( -labelRate );
				return;
			}
			if ( r < dofs )
				rows[ slot*dofs + r ] += static_cast< mfem::real_t >( labelRate );
			else
				total[ slot ] += static_cast< mfem::real_t >( labelRate );
		} );
		return true;
	}

	bool cutCoefficientKernel( CutPointInputs const &inputs, mfem::Array< int > const &list,
	                           mfem::Array< int > const &pointOffsets, int built, int side, int points,
	                           mfem::Vector const &x, mfem::Vector const &y, mfem::Vector const &w,
	                           mfem::Vector &coefficient )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) || built <= 0 || points <= 0 )
			return false;
		CutPointInputs const in = inputs;
		auto const *element = list.Read();
		auto const *offsets = pointOffsets.Read() + side*( built + 1 );
		auto const *px = x.Read();
		auto const *py = y.Read();
		auto const *pw = w.Read();
		auto *out = coefficient.Write();
		/*
		 * ONE THREAD PER POINT, each finding its element by bisection in the
		 * side's offsets: the source is evaluated once per point, which is the
		 * expensive half of K4.
		 */
		mfem::forall( points, [ = ] MFEM_HOST_DEVICE ( int q )
		{
			int lo = 0;
			int hi = built;
			while ( hi - lo > 1 )
			{
				int const mid = ( lo + hi )/2;
				if ( offsets[ mid ] <= q )
					lo = mid;
				else
					hi = mid;
			}
			out[ q ] = cutPointCoefficient( in, element[ lo ], side, px[ q ], py[ q ], pw[ q ] );
		} );
		return true;
	}

	bool cutSumKernel( TriangleBasisView const &basis, mfem::Array< int > const &pointOffsets, int built,
	                   int listed, bool block, int quantity, mfem::Vector const *x, mfem::Vector const *y,
	                   mfem::Vector const *coefficient, mfem::Vector &out, mfem::Vector *totals )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) || listed <= 0 )
			return false;
		(void)quantity;
		TriangleBasisView const b = basis;
		int const dofs = b.dofs;
		auto const *offsets = built > 0 ? pointOffsets.Read() : nullptr;
		mfem::real_t const *px[ 3 ];
		mfem::real_t const *py[ 3 ];
		mfem::real_t const *pc[ 3 ];
		for ( int s = 0; s < 3; ++s )
		{
			px[ s ] = built > 0 ? x[ s ].Read() : nullptr;
			py[ s ] = built > 0 ? y[ s ].Read() : nullptr;
			pc[ s ] = built > 0 ? coefficient[ s ].Read() : nullptr;
		}
		mfem::real_t const *const x0 = px[ 0 ], *const x1 = px[ 1 ], *const x2 = px[ 2 ];
		mfem::real_t const *const y0 = py[ 0 ], *const y1 = py[ 1 ], *const y2 = py[ 2 ];
		mfem::real_t const *const c0 = pc[ 0 ], *const c1 = pc[ 1 ], *const c2 = pc[ 2 ];
		auto *rows = out.Write();
		auto *total = totals ? totals->Write() : nullptr;
		int const entries = block ? dofs*dofs : dofs + ( total ? 1 : 0 );
		/*
		 * ONE THREAD PER OUTPUT ENTRY, SUMMING ITS ELEMENT'S POINTS IN THE
		 * HOST'S ORDER -- the inside rule, the outside rule, the surface rule,
		 * each in build()'s order -- Neumaier-compensated as
		 * SourceIntegrator's CompensatedSum is, and the compensation added
		 * once at the end. No tree reduction: meq::DeviceRows' contract.
		 */
		mfem::forall( listed*entries, [ = ] MFEM_HOST_DEVICE ( int index )
		{
			int const k = index/entries;
			int const entry = index - k*entries;
			mfem::real_t sum = 0;
			mfem::real_t compensation = 0;
			if ( k < built )
				for ( int s = 0; s < 3; ++s )
				{
					mfem::real_t const *const xs = s == 0 ? x0 : ( s == 1 ? x1 : x2 );
					mfem::real_t const *const ys = s == 0 ? y0 : ( s == 1 ? y1 : y2 );
					mfem::real_t const *const cs = s == 0 ? c0 : ( s == 1 ? c1 : c2 );
					for ( int q = offsets[ s*( built + 1 ) + k ]; q < offsets[ s*( built + 1 ) + k + 1 ]; ++q )
					{
						mfem::real_t term = cs[ q ];
						if ( block || entry < dofs )
						{
							mfem::real_t phi[ triangleBasisMaxDofs ];
							cutShapes( b, xs[ q ], ys[ q ], phi );
							if ( block )
							{
								int const i = entry%dofs;
								int const j = entry/dofs;
								term = term*phi[ i ]*phi[ j ];
							}
							else
								term = term*phi[ entry ];
						}
						compensatedAdd( sum, compensation, term );
					}
				}
			mfem::real_t const value = sum + compensation;
			if ( block || entry < dofs )
				rows[ k*( block ? dofs*dofs : dofs ) + entry ] = value;
			else
				total[ k ] = value;
		} );
		return true;
	}

	bool cutAddSlotsKernel( mfem::Vector const &terms, mfem::Array< int > const &slots, int width, int totalWidth,
	                        mfem::Vector &out, mfem::Vector *totals )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		auto const *term = terms.Read();
		auto const *slot = slots.Read();
		auto *rows = out.ReadWrite();
		auto *total = totals ? totals->ReadWrite() : nullptr;
		mfem::forall( slots.Size(), [ = ] MFEM_HOST_DEVICE ( int h )
		{
			for ( int i = 0; i < width; ++i )
				rows[ slot[ h ]*width + i ] += term[ h*totalWidth + i ];
			if ( total && totalWidth > width )
				total[ slot[ h ] ] += term[ h*totalWidth + width ];
		} );
		return true;
	}

	bool cutScatterRowsKernel( mfem::Array< int > const &list, mfem::Array< int > const &elementDofs, int dofs,
	                           mfem::Vector const &rows, int start, mfem::Vector &out )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		auto const *element = list.Read();
		auto const *table = elementDofs.Read();
		auto const *row = rows.Read();
		auto *column = out.ReadWrite();
		// Disjoint: an L2 space shares no dof between elements.
		mfem::forall( list.Size()*dofs, [ = ] MFEM_HOST_DEVICE ( int i )
		{
			int const k = i/dofs;
			int const j = i - k*dofs;
			column[ start + table[ element[ k ]*dofs + j ] ] += row[ i ];
		} );
		return true;
	}

	bool cutScatterTotalsKernel( mfem::Array< int > const &list, mfem::Vector const &totals,
	                             mfem::Vector &perElement )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		auto const *element = list.Read();
		auto const *total = totals.Read();
		auto *out = perElement.ReadWrite();
		mfem::forall( list.Size(), [ = ] MFEM_HOST_DEVICE ( int k ) { out[ element[ k ] ] = total[ k ]; } );
		return true;
	}

	bool cutCandidatesKernel( mfem::Array< int > const &component, mfem::Array< int > const *membership,
	                          mfem::Array< int > const &hostClassified, int elements, mfem::Array< int > &candidates )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		auto const *flag = component.Read();
		auto const *throat = membership ? membership->Read() : nullptr;
		auto *candidate = candidates.Write();
		mfem::forall( elements, [ = ] MFEM_HOST_DEVICE ( int e )
		{
			candidate[ e ] = flag[ e ] != 0 && ( throat == nullptr || throat[ e ] >= 0 ) ? 1 : 0;
		} );
		if ( hostClassified.Size() > 0 )
		{
			auto const *host = hostClassified.Read();
			mfem::forall( hostClassified.Size(), [ = ] MFEM_HOST_DEVICE ( int k )
			{
				if ( candidate[ host[ k ] ] != 0 )
					candidate[ host[ k ] ] = 2;
			} );
		}
		return true;
	}

	bool cutCertificatesKernel( mfem::Array< int > const &certificates, mfem::Array< int > &previous, bool fresh,
	                            int &changed )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		int const elements = certificates.Size();
		auto const *now = certificates.Read();
		// Candidate 2, host-classified, reads -3: the X-point's split is Cut.
		int const cut = static_cast< int >( CutClass::Cut );
		changed = 0;
		if ( !fresh )
		{
			auto const *before = previous.Read();
			mfem::Array< int > work;
			mfem::reduce( elements, changed,
			              [ = ] MFEM_HOST_DEVICE ( int e, int &r )
			              {
			                      int const c = now[ e ] == -3 ? cut : now[ e ];
			                      r += c != before[ e ] ? 1 : 0;
			              },
			              mfem::SumReducer< int >{}, true, work );
		}
		auto *store = previous.Write();
		mfem::forall( elements, [ = ] MFEM_HOST_DEVICE ( int e ) { store[ e ] = now[ e ] == -3 ? cut : now[ e ]; } );
		return true;
	}

	bool cutSetFlagsKernel( mfem::Array< int > const &which, mfem::Array< int > &flags )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		auto const *element = which.Read();
		auto *flag = flags.ReadWrite();
		mfem::forall( which.Size(), [ = ] MFEM_HOST_DEVICE ( int k ) { flag[ element[ k ] ] = 1; } );
		return true;
	}

	bool cutGatherDofsKernel( mfem::Array< int > const &which, mfem::Array< int > const &elementDofs, int dofs,
	                          mfem::Vector const &potential, int potentialStart, mfem::Vector &out )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		auto const *element = which.Read();
		auto const *table = elementDofs.Read();
		auto const *state = potential.Read();
		auto *values = out.Write();
		mfem::forall( which.Size()*dofs, [ = ] MFEM_HOST_DEVICE ( int i )
		{
			int const k = i/dofs;
			int const j = i - k*dofs;
			values[ i ] = state[ potentialStart + table[ element[ k ]*dofs + j ] ];
		} );
		return true;
	}

	bool cutEstimatorKernel( CutEstimatorInputs const &inputs, mfem::Array< int > const &list,
	                         mfem::Array< CutElementRecord > const &records, mfem::Array< int > const &pointOffsets,
	                         int built, mfem::Vector const *x, mfem::Vector const *y, mfem::Vector const *w,
	                         mfem::Vector &divergence, mfem::Vector &worst, mfem::Array< int > &served )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) || built <= 0 )
			return false;
		CutEstimatorInputs const in = inputs;
		auto const *element = list.Read();
		auto const *record = records.Read();
		auto const *offsets = pointOffsets.Read();
		int const inside = static_cast< int >( CutRuleSide::Inside );
		int const outside = static_cast< int >( CutRuleSide::Outside );
		int const surface = static_cast< int >( CutRuleSide::Surface );
		mfem::real_t const *const xi0 = x[ inside ].Read(), *const xi1 = x[ outside ].Read(),
		                   *const xi2 = x[ surface ].Read();
		mfem::real_t const *const eta0 = y[ inside ].Read(), *const eta1 = y[ outside ].Read(),
		                   *const eta2 = y[ surface ].Read();
		mfem::real_t const *const w0 = w[ inside ].Read(), *const w1 = w[ outside ].Read();
		auto *divergenceOut = divergence.Write();
		auto *worstOut = worst.Write();
		auto *servedOut = served.Write();
		/*
		 * ONE THREAD PER ELEMENT, its points in the host's order -- the inside
		 * rule, then the outside rule, then the surface rule, each in build()'s
		 * order -- and its sum a plain running sum, as
		 * ResidualEstimator::compute()'s is. The expressions are the host's,
		 * term for term; the bases are the monomial change of basis, so a
		 * point's value agrees with MFEM's CalcShape() to round-off, not to
		 * the bit.
		 */
		mfem::forall( built, [ = ] MFEM_HOST_DEVICE ( int k )
		{
			divergenceOut[ k ] = 0;
			worstOut[ k ] = 0;
			servedOut[ k ] = 0;
			if ( record[ k ].overflow != 0 )
				return;
			int const e = element[ k ];
			AffineTriangle const map = in.maps[ e ];
			mfem::real_t const weightScale = map.determinant < 0 ? -map.determinant : map.determinant;
			int const np = in.psiBasis.dofs;
			int const nf = in.fluxBasis.dofs;
			int const nd = in.potentialBasis.dofs;
			CutSourcePhysics const &f = in.physics;

			mfem::real_t phi[ triangleBasisMaxDofs ];
			mfem::real_t dxi[ triangleBasisMaxDofs ];
			mfem::real_t deta[ triangleBasisMaxDofs ];
			double sum = 0.0;
			for ( int side = 0; side < 2; ++side )
			{
				int const s = side == 0 ? inside : outside;
				mfem::real_t const *const xs = side == 0 ? xi0 : xi1;
				mfem::real_t const *const ys = side == 0 ? eta0 : eta1;
				mfem::real_t const *const ws = side == 0 ? w0 : w1;
				for ( int q = offsets[ s*( built + 1 ) + k ]; q < offsets[ s*( built + 1 ) + k + 1 ]; ++q )
				{
					mfem::real_t radius = 0;
					mfem::real_t z = 0;
					affineTransform( map, xs[ q ], ys[ q ], radius, z );
					// The potential in use, plus I_r psi_c in psi_h's basis.
					cutShapes( in.psiBasis, xs[ q ], ys[ q ], phi );
					double psi = 0.0;
					for ( int j = 0; j < np; ++j )
						psi += in.psi[ in.psiDofs[ e*np + j ] ]*phi[ j ];
					if ( in.interpolant )
					{
						cutShapes( in.potentialBasis, xs[ q ], ys[ q ], phi );
						double shift = 0.0;
						for ( int j = 0; j < nd; ++j )
							shift += phi[ j ]*in.interpolant[ e*nd + j ];
						psi = psi + shift;
					}
					SourceReal const coil = coilF( f.coils, f.coilCount, f.permeability, radius, z );
					double const source = s == inside ? sourceFInside( f.source, f.knots, radius, z, psi ) + coil
					                                  : coil;
					// div q_h: each component's physical derivative.
					cutShapeGradients( in.fluxBasis, xs[ q ], ys[ q ], phi, dxi, deta );
					double dqRdR = 0.0;
					double dqZdZ = 0.0;
					for ( int j = 0; j < nf; ++j )
					{
						double const qR = in.flux[ in.fluxDofs[ e*2*nf + j ] ];
						double const qZ = in.flux[ in.fluxDofs[ e*2*nf + nf + j ] ];
						dqRdR += qR*( dxi[ j ]*map.inverseJacobian[ 0 ] + deta[ j ]*map.inverseJacobian[ 2 ] );
						dqZdZ += qZ*( dxi[ j ]*map.inverseJacobian[ 1 ] + deta[ j ]*map.inverseJacobian[ 3 ] );
					}
					double const residual = source/radius + ( dqRdR + dqZdZ );
					sum += ws[ q ]*weightScale*residual*residual;
				}
			}

			double largest = 0.0;
			bool onFilament = false;
			for ( int q = offsets[ surface*( built + 1 ) + k ]; q < offsets[ surface*( built + 1 ) + k + 1 ]; ++q )
			{
				mfem::real_t radius = 0;
				mfem::real_t z = 0;
				affineTransform( map, xi2[ q ], eta2[ q ], radius, z );
				double const jump = sourceEdgeJump( f.source, f.knots, radius, z, in.labels[ e ] );
				cutShapes( in.fluxBasis, xi2[ q ], eta2[ q ], phi );
				double qR = 0.0;
				double qZ = 0.0;
				for ( int j = 0; j < nf; ++j )
				{
					qR += in.flux[ in.fluxDofs[ e*2*nf + j ] ]*phi[ j ];
					qZ += in.flux[ in.fluxDofs[ e*2*nf + nf + j ] ]*phi[ j ];
				}
				double fieldR = -qZ;
				double fieldZ = qR;
				if ( !( radius > 0 ) )
					continue;
				if ( in.hasConductors )
				{
					double conductorR = 0.0;
					double conductorZ = 0.0;
					if ( !deviceConductorPoloidalField( in.conductors, radius, z, conductorR, conductorZ ) )
						onFilament = true;
					fieldR += conductorR;
					fieldZ += conductorZ;
				}
				double const field = hypot( fieldR, fieldZ );
				// std::max( largest, ratio ): the first unless the second is greater.
				if ( field > 0.0 )
				{
					double const ratio = fabs( jump )/( radius*field );
					if ( largest < ratio )
						largest = ratio;
				}
			}
			divergenceOut[ k ] = static_cast< mfem::real_t >( sum );
			worstOut[ k ] = static_cast< mfem::real_t >( largest );
			// -1: a surface point on a filament, where the host's field throws.
			servedOut[ k ] = onFilament ? -1 : 1;
		} );
		return true;
	}

	bool conductorFieldKernel( ConductorFieldView const &view, mfem::Vector const &radius, mfem::Vector const &z,
	                           mfem::Vector &bR, mfem::Vector &bZ )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		ConductorFieldView const v = view;
		int const count = radius.Size();
		auto const *r = radius.Read();
		auto const *h = z.Read();
		auto *outR = bR.Write();
		auto *outZ = bZ.Write();
		mfem::forall( count, [ = ] MFEM_HOST_DEVICE ( int i )
		{
			double fieldR = 0.0;
			double fieldZ = 0.0;
			deviceConductorPoloidalField( v, r[ i ], h[ i ], fieldR, fieldZ );
			outR[ i ] = static_cast< mfem::real_t >( fieldR );
			outZ[ i ] = static_cast< mfem::real_t >( fieldZ );
		} );
		return true;
	}

#else

	bool cutClassifyKernel( CutTables< mfem::real_t > const &, mfem::Vector const &, mfem::Array< int > const &,
	                        mfem::Vector const &, int, mfem::Vector const *, mfem::Array< int > const &, int, int,
	                        CutLabels const &, mfem::Vector &, mfem::Array< int > &, mfem::Array< int > &,
	                        mfem::Array< SourceReal > &, mfem::Vector &, mfem::Array< int > &, mfem::Array< int > &,
	                        mfem::Array< int > *, mfem::Array< int > * )
	{
		return false;
	}

	bool cutSelectKernel( mfem::Array< int > const &, mfem::Array< int > const &, mfem::Array< int > &,
	                      mfem::Array< int > &, int & )
	{
		return false;
	}

	bool cutLeavesKernel( CutTables< mfem::real_t > const &, mfem::Vector const &, mfem::Array< int > const &, int,
	                      int, int, mfem::Array< CutLeaf< mfem::real_t > > &, mfem::Array< CutElementRecord > &,
	                      mfem::Array< int > &, int &, int &, CutMotionInputs const *, int &, int & )
	{
		return false;
	}

	bool cutOffsetsKernel( mfem::Array< int > const &, int, mfem::Array< int > &, int[ 3 ] )
	{
		return false;
	}

	bool cutExpandKernel( CutTables< mfem::real_t > const &, mfem::Array< CutLeaf< mfem::real_t > > const &,
	                      mfem::Array< CutElementRecord > const &, mfem::Array< int > const &, int, int,
	                      mfem::Vector *, mfem::Vector *, mfem::Vector *, CutMotionInputs const *,
	                      CutMotionPoints const * )
	{
		return false;
	}

	bool cutMotionKernel( CutPointInputs const &, CutMotionView const &, mfem::Array< int > const &,
	                      mfem::Array< int > const &, int, mfem::Vector &, mfem::Vector * )
	{
		return false;
	}

	bool cutCoefficientKernel( CutPointInputs const &, mfem::Array< int > const &, mfem::Array< int > const &, int,
	                           int, int, mfem::Vector const &, mfem::Vector const &, mfem::Vector const &, mfem::Vector & )
	{
		return false;
	}

	bool cutSumKernel( TriangleBasisView const &, mfem::Array< int > const &, int, int, bool, int,
	                   mfem::Vector const *, mfem::Vector const *, mfem::Vector const *, mfem::Vector &,
	                   mfem::Vector * )
	{
		return false;
	}

	bool cutAddSlotsKernel( mfem::Vector const &, mfem::Array< int > const &, int, int, mfem::Vector &,
	                        mfem::Vector * )
	{
		return false;
	}

	bool cutScatterRowsKernel( mfem::Array< int > const &, mfem::Array< int > const &, int, mfem::Vector const &,
	                           int, mfem::Vector & )
	{
		return false;
	}

	bool cutScatterTotalsKernel( mfem::Array< int > const &, mfem::Vector const &, mfem::Vector & )
	{
		return false;
	}

	bool cutCandidatesKernel( mfem::Array< int > const &, mfem::Array< int > const *, mfem::Array< int > const &, int,
	                          mfem::Array< int > & )
	{
		return false;
	}

	bool cutCertificatesKernel( mfem::Array< int > const &, mfem::Array< int > &, bool, int & )
	{
		return false;
	}

	bool cutSetFlagsKernel( mfem::Array< int > const &, mfem::Array< int > & )
	{
		return false;
	}

	bool cutGatherDofsKernel( mfem::Array< int > const &, mfem::Array< int > const &, int, mfem::Vector const &, int,
	                          mfem::Vector & )
	{
		return false;
	}

	bool cutEstimatorKernel( CutEstimatorInputs const &, mfem::Array< int > const &,
	                         mfem::Array< CutElementRecord > const &, mfem::Array< int > const &, int,
	                         mfem::Vector const *, mfem::Vector const *, mfem::Vector const *, mfem::Vector &,
	                         mfem::Vector &, mfem::Array< int > & )
	{
		return false;
	}

	bool conductorFieldKernel( ConductorFieldView const &, mfem::Vector const &, mfem::Vector const &,
	                           mfem::Vector &, mfem::Vector & )
	{
		return false;
	}

#endif

}
