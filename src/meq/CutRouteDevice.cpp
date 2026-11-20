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
	                      mfem::Array< int > &pointCounts, int &overflows, int &largest )
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) || built <= 0 )
			return false;
		CutTables< mfem::real_t > const t = tables;
		int const count = t.count;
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
			record[ k ] = r;
			bool const keep = r.overflow == 0;
			counts[ k ] = keep ? r.inside : 0;
			counts[ built + k ] = keep ? r.outside : 0;
			counts[ 2*built + k ] = keep ? r.surface : 0;
		} );
		int total = 0;
		mfem::Array< int > work;
		auto const *recordRead = records.Read();
		mfem::reduce( built, total,
		              [ = ] MFEM_HOST_DEVICE ( int k, int &r )
		              {
		                      r += recordRead[ k ].overflow != 0 ? 1 : 0;
		              },
		              mfem::SumReducer< int >{}, true, work );
		overflows = total;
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
	                      int built, int capacity, mfem::Vector *x, mfem::Vector *y, mfem::Vector *w )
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
	                      mfem::Array< int > &, int &, int & )
	{
		return false;
	}

	bool cutOffsetsKernel( mfem::Array< int > const &, int, mfem::Array< int > &, int[ 3 ] )
	{
		return false;
	}

	bool cutExpandKernel( CutTables< mfem::real_t > const &, mfem::Array< CutLeaf< mfem::real_t > > const &,
	                      mfem::Array< CutElementRecord > const &, mfem::Array< int > const &, int, int,
	                      mfem::Vector *, mfem::Vector *, mfem::Vector * )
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

#endif

}
