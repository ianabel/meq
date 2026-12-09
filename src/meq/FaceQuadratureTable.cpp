#include "FaceQuadratureTable.hpp"

#include "Threading.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <exception>
#include <stdexcept>

namespace meq
{
	namespace
	{
		using FaceType = mfem::NonlinearFormIntegrator::HDGFaceType;

		/// The one-sided rule, as mfem::HDGDiffusionIntegrator::GetHDGFaceIntRule()
		/// and AssembleHDGFaceVector()'s default compute it.
		mfem::IntegrationRule const &oneSidedRule( mfem::Geometry::Type geometry, mfem::FiniteElement const &el,
		                                           mfem::FiniteElement const &traceEl )
		{
			return mfem::IntRules.Get( geometry, 2*std::max( el.GetOrder(), traceEl.GetOrder() ) );
		}

		bool samePoints( std::vector< mfem::IntegrationPoint > const &a, mfem::IntegrationPoint const *b, int count )
		{
			if ( static_cast< int >( a.size() ) != count )
				return false;
			for ( int p = 0; p < count; ++p )
			{
				mfem::IntegrationPoint const &u = a[ static_cast< std::size_t >( p ) ];
				mfem::IntegrationPoint const &v = b[ p ];
				// To the byte: -0.0 and 0.0 are different keys, which can only
				// split a table, never merge two that differ.
				if ( std::memcmp( &u.x, &v.x, sizeof( u.x ) ) != 0 || std::memcmp( &u.y, &v.y, sizeof( u.y ) ) != 0
				     || std::memcmp( &u.z, &v.z, sizeof( u.z ) ) != 0 )
					return false;
			}
			return true;
		}
	}

	void FaceQuadratureTable::clear()
	{
		builtMesh = nullptr;
		builtNodes = nullptr;
		builtSequence = -1;
		builtNodesSequence = -1;
		builtCoefficient = nullptr;
		sides.clear();
		pointData.clear();
		elementTables.clear();
		traceTables.clear();
	}

	void FaceQuadratureTable::build( mfem::FiniteElementSpace const &potential, mfem::FiniteElementSpace const &trace,
	                                 mfem::Coefficient *coefficient )
	{
		/*
		 * Three passes, the shape of meq::QuadratureTable::build(): serially
		 * each side's element, trace element and rule and the offsets as a
		 * prefix sum in face order; then threaded per face every point's
		 * weights and reference point, each face writing only its own
		 * entries; then serially one element shape table per distinct
		 * ( element type, rule, reference points ) and one trace table per
		 * ( trace type, rule ). The transformations are the caller-allocated
		 * overloads into thread-local objects, since the one-argument ones
		 * hand out the mesh's shared scratch (CLAUDE.md, Traps).
		 */
		clear();
		mfem::Mesh const &mesh = *potential.GetMesh();
		if ( mesh.Nonconforming() || trace.GetMesh() != potential.GetMesh() )
			return;
		int const faces = mesh.GetNumFaces();
		sides.assign( 2*static_cast< std::size_t >( faces ), Side{} );

		std::size_t running = 0;
		for ( int f = 0; f < faces; ++f )
		{
			int e1 = -1, e2 = -1;
			mesh.GetFaceElements( f, &e1, &e2 );
			mfem::FiniteElement const *traceEl = trace.GetFaceElement( f );
			if ( traceEl == nullptr || traceEl->GetMapType() != mfem::FiniteElement::VALUE )
				continue;
			for ( int s = 0; s < 2; ++s )
			{
				int const element = s == 0 ? e1 : e2;
				if ( element < 0 )
					continue;
				mfem::FiniteElement const *el = potential.GetFE( element );
				if ( el == nullptr || el->GetMapType() != mfem::FiniteElement::VALUE )
					continue;
				Side &entry = sides[ 2*static_cast< std::size_t >( f ) + static_cast< std::size_t >( s ) ];
				entry.element = element;
				entry.el = el;
				entry.trace = traceEl;
				entry.rule = &oneSidedRule( mesh.GetFaceGeometry( f ), *el, *traceEl );
				entry.start = running;
				running += static_cast< std::size_t >( entry.rule->GetNPoints() );
			}
		}

		pointData.assign( running, Point{ 0.0, 0.0 } );
		std::vector< mfem::IntegrationPoint > referencePoints( running );

		std::exception_ptr failure;
		MEQ_OMP_ELEMENT_LOOP
		for ( int f = 0; f < faces; ++f )
		{
			try
			{
				Side const *const pair = sides.data() + 2*static_cast< std::size_t >( f );
				if ( pair[ 0 ].rule == nullptr && pair[ 1 ].rule == nullptr )
					continue;
				thread_local mfem::FaceElementTransformations faceTr;
				thread_local mfem::IsoparametricTransformation elem1;
				thread_local mfem::IsoparametricTransformation elem2;
				mesh.GetFaceElementTransformations( f, faceTr, elem1, elem2 );
				mfem::Vector nor, ni;
				for ( int s = 0; s < 2; ++s )
				{
					Side const &entry = pair[ s ];
					if ( entry.rule == nullptr )
						continue;
					int const dim = entry.el->GetDim();
					nor.SetSize( dim );
					ni.SetSize( dim );
					mfem::ElementTransformation &elTr = s != 0 ? *faceTr.Elem2 : *faceTr.Elem1;
					for ( int p = 0; p < entry.rule->GetNPoints(); ++p )
					{
						// MFEM's per-point prelude, line for line
						// (HDGDiffusionIntegrator::AssembleHDGFaceVector()).
						mfem::IntegrationPoint const &ip = entry.rule->IntPoint( p );
						faceTr.SetAllIntPoints( &ip );
						mfem::IntegrationPoint const &eip1 = faceTr.GetElement1IntPoint();
						mfem::IntegrationPoint const &eip2 = faceTr.GetElement2IntPoint();
						if ( dim == 1 )
							nor( 0 ) = 2*eip1.x - 1.0;
						else
							mfem::CalcOrtho( faceTr.Jacobian(), nor );
						if ( s != 0 )
							nor.Neg();
						mfem::IntegrationPoint const &eip = s != 0 ? eip2 : eip1;
						mfem::real_t wn = ip.weight/elTr.Weight();
						if ( coefficient )
							wn *= coefficient->Eval( elTr, eip );
						ni.Set( wn, nor );
						std::size_t const at = entry.start + static_cast< std::size_t >( p );
						pointData[ at ].wq = ni*nor;
						pointData[ at ].faceWeight = ip.weight*nor.Norml2();
						// Only the coordinates: MFEM's Loc transformations set
						// x and y (and z in 3D), and nothing reads the rest.
						mfem::IntegrationPoint &into = referencePoints[ at ];
						into.x = eip.x;
						into.y = dim > 1 ? eip.y : 0.0;
						into.z = dim > 2 ? eip.z : 0.0;
						into.weight = 0.0;
						into.index = 0;
					}
				}
			}
			catch ( ... )
			{
				MEQ_OMP( critical( meqFaceTable ) )
				{
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}
		if ( failure )
		{
			clear();
			std::rethrow_exception( failure );
		}

		mfem::Vector shape;
		for ( Side &entry : sides )
		{
			if ( entry.rule == nullptr )
				continue;
			int const count = entry.rule->GetNPoints();
			mfem::IntegrationPoint const *const points = referencePoints.data() + entry.start;
			for ( std::size_t t = 0; t < elementTables.size() && entry.elementShapes < 0; ++t )
				if ( elementTables[ t ].el == entry.el && elementTables[ t ].rule == entry.rule
				     && samePoints( elementTables[ t ].points, points, count ) )
					entry.elementShapes = static_cast< int >( t );
			if ( entry.elementShapes < 0 )
			{
				int const dof = entry.el->GetDof();
				ElementShapes table{ entry.el, entry.rule, std::vector< mfem::IntegrationPoint >( points, points + count ),
				                     std::vector< mfem::real_t >( static_cast< std::size_t >( dof*count ) ) };
				shape.SetSize( dof );
				for ( int p = 0; p < count; ++p )
				{
					// CalcPhysShape() for a VALUE element is CalcShape() at the
					// transformation's point, which is this one.
					entry.el->CalcShape( table.points[ static_cast< std::size_t >( p ) ], shape );
					for ( int j = 0; j < dof; ++j )
						table.values[ static_cast< std::size_t >( p*dof + j ) ] = shape( j );
				}
				entry.elementShapes = static_cast< int >( elementTables.size() );
				elementTables.push_back( std::move( table ) );
			}
			for ( std::size_t t = 0; t < traceTables.size() && entry.traceShapes < 0; ++t )
				if ( traceTables[ t ].el == entry.trace && traceTables[ t ].rule == entry.rule )
					entry.traceShapes = static_cast< int >( t );
			if ( entry.traceShapes < 0 )
			{
				int const dof = entry.trace->GetDof();
				TraceShapes table{ entry.trace, entry.rule, std::vector< mfem::real_t >( static_cast< std::size_t >( dof*count ) ) };
				shape.SetSize( dof );
				for ( int p = 0; p < count; ++p )
				{
					entry.trace->CalcShape( entry.rule->IntPoint( p ), shape );
					for ( int j = 0; j < dof; ++j )
						table.values[ static_cast< std::size_t >( p*dof + j ) ] = shape( j );
				}
				entry.traceShapes = static_cast< int >( traceTables.size() );
				traceTables.push_back( std::move( table ) );
			}
		}

		builtMesh = &mesh;
		builtNodes = mesh.GetNodes();
		builtSequence = mesh.GetSequence();
		builtNodesSequence = mesh.GetNodesSequence();
		builtCoefficient = coefficient;
	}

	bool FaceQuadratureTable::current( mfem::Mesh const &mesh ) const
	{
		return &mesh == builtMesh && mesh.GetSequence() == builtSequence
		       && mesh.GetNodesSequence() == builtNodesSequence && mesh.GetNodes() == builtNodes;
	}

	bool FaceQuadratureTable::serve( Side const &entry, int element, mfem::FiniteElement const &el,
	                                 mfem::FiniteElement const &traceEl, mfem::IntegrationRule const &ir,
	                                 mfem::Coefficient const *coefficient, View &out ) const
	{
		if ( entry.rule == nullptr || entry.element != element || entry.el != &el || entry.trace != &traceEl
		     || entry.rule != &ir || coefficient != builtCoefficient )
			return false;
		ElementShapes const &shapes = elementTables[ static_cast< std::size_t >( entry.elementShapes ) ];
		TraceShapes const &traces = traceTables[ static_cast< std::size_t >( entry.traceShapes ) ];
		out.points = pointData.data() + entry.start;
		out.count = ir.GetNPoints();
		out.elementPoints = shapes.points.data();
		out.elementShapes = shapes.values.data();
		out.traceShapes = traces.values.data();
		return true;
	}

	bool FaceQuadratureTable::lookup( mfem::FaceElementTransformations const &tr, int side,
	                                  mfem::FiniteElement const &el, mfem::FiniteElement const &traceEl,
	                                  mfem::IntegrationRule const &ir, mfem::Coefficient const *coefficient,
	                                  View &out ) const
	{
		if ( tr.mesh == nullptr || !current( *tr.mesh ) )
			return false;
		// GetFaceElementTransformations() numbers the face; the boundary
		// overload renumbers it as the boundary element.
		int face = -1;
		if ( tr.ElementType == mfem::ElementTransformation::FACE )
			face = tr.ElementNo;
		else if ( tr.ElementType == mfem::ElementTransformation::BDR_FACE && tr.ElementNo >= 0
		          && tr.ElementNo < builtMesh->GetNBE() )
			face = builtMesh->GetBdrElementFaceIndex( tr.ElementNo );
		if ( face < 0 || 2*static_cast< std::size_t >( face ) + 1 >= sides.size() || ( side != 0 && side != 1 ) )
			return false;
		// The face's own elements, which pins the face as well as the side.
		Side const &first = sides[ 2*static_cast< std::size_t >( face ) ];
		if ( first.rule != nullptr && first.element != tr.Elem1No )
			return false;
		return serve( sides[ 2*static_cast< std::size_t >( face ) + static_cast< std::size_t >( side ) ],
		              side != 0 ? tr.Elem2No : tr.Elem1No, el, traceEl, ir, coefficient, out );
	}

	bool FaceQuadratureTable::lookup( mfem::Mesh const &mesh, int face, int side, int element,
	                                  mfem::FiniteElement const &el, mfem::FiniteElement const &traceEl,
	                                  mfem::IntegrationRule const &ir, mfem::Coefficient const *coefficient,
	                                  View &out ) const
	{
		if ( !current( mesh ) || face < 0 || 2*static_cast< std::size_t >( face ) + 1 >= sides.size()
		     || ( side != 0 && side != 1 ) )
			return false;
		return serve( sides[ 2*static_cast< std::size_t >( face ) + static_cast< std::size_t >( side ) ], element, el,
		              traceEl, ir, coefficient, out );
	}

	std::size_t FaceQuadratureTable::pointCount() const
	{
		return pointData.size();
	}

	std::size_t FaceQuadratureTable::elementShapeTableCount() const
	{
		return elementTables.size();
	}

	std::size_t FaceQuadratureTable::traceShapeTableCount() const
	{
		return traceTables.size();
	}

	std::size_t FaceQuadratureTable::bytes() const
	{
		std::size_t total = sides.capacity()*sizeof( Side ) + pointData.capacity()*sizeof( Point )
		                    + elementTables.capacity()*sizeof( ElementShapes )
		                    + traceTables.capacity()*sizeof( TraceShapes );
		for ( ElementShapes const &table : elementTables )
			total += table.points.capacity()*sizeof( mfem::IntegrationPoint ) + table.values.capacity()*sizeof( mfem::real_t );
		for ( TraceShapes const &table : traceTables )
			total += table.values.capacity()*sizeof( mfem::real_t );
		return total;
	}

	TabulatedHDGDiffusionIntegrator::TabulatedHDGDiffusionIntegrator( mfem::Coefficient &q, mfem::real_t a )
		: mfem::HDGDiffusionIntegrator( q, a )
	{
	}

	void TabulatedHDGDiffusionIntegrator::setFaceTable( std::shared_ptr< FaceQuadratureTable const > tableIn )
	{
		table = std::move( tableIn );
	}

	FaceQuadratureTable const *TabulatedHDGDiffusionIntegrator::faceTable() const
	{
		return table.get();
	}

	ElementReading::ElementReading( mfem::HDGStabilization const *stabilization, int element,
	                                mfem::Vector const &elfun, bool derivative )
	{
		auto const *reading = dynamic_cast< ElementReadingStabilization const * >( stabilization );
		if ( reading == nullptr )
			return;
		reading->openElement( element, elfun, derivative );
		opened = reading;
	}

	ElementReading::~ElementReading()
	{
		if ( opened )
			opened->closeElement();
	}

	bool TabulatedHDGDiffusionIntegrator::view( int side, mfem::FiniteElement const &traceEl,
	                                            mfem::FiniteElement const &el,
	                                            mfem::FaceElementTransformations const &trans,
	                                            FaceQuadratureTable::View &out ) const
	{
		// The integrator's own terms the table does not carry: a velocity, a
		// matrix coefficient, a caller-set rule.
		if ( !table || v != nullptr || MQ != nullptr || IntRule != nullptr )
			return false;
		if ( traceEl.GetMapType() != mfem::FiniteElement::VALUE )
			return false;
		// The rule GetHDGFaceIntRule() gives, by the same expression; the
		// table holds the pointer it was built on and compares.
		mfem::IntegrationRule const &ir = oneSidedRule( trans.GetGeometryType(), el, traceEl );
		return table->lookup( trans, side, el, traceEl, ir, Q, out );
	}

	bool TabulatedHDGDiffusionIntegrator::serves( int side, mfem::FiniteElement const &traceEl,
	                                              mfem::FiniteElement const &el,
	                                              mfem::FaceElementTransformations const &trans ) const
	{
		FaceQuadratureTable::View unused;
		return view( trans.Elem2No < 0 ? 0 : side, traceEl, el, trans, unused );
	}

	/*
	 * THE THREE OVERRIDES BELOW ARE MFEM's BODIES (fem/mixed_system/bilininteg_hdg.cpp
	 * of the meq-integration MFEM MEQ links) WITH THE PER-POINT PRELUDE READ
	 * FROM THE TABLE. With v == null the prelude reduces to un = 0, a = 0,
	 * b = beta, and its products are the table's wq and face_w; the arithmetic
	 * after it is copied line for line, operand order included, because the
	 * claim is bit-identity and not agreement. Re-read them against MFEM's
	 * whenever its integrator changes; FaceQuadratureTableTests compares the
	 * two to the bit on every face of a straight and a curved mesh, under
	 * every kind of stabilisation hook.
	 */

	void TabulatedHDGDiffusionIntegrator::AssembleHDGFaceMatrix( int side, mfem::FiniteElement const &traceEl,
	                                                             mfem::FiniteElement const &el,
	                                                             mfem::FaceElementTransformations &trans,
	                                                             mfem::DenseMatrix &elmat )
	{
		FaceQuadratureTable::View at;
		if ( !view( side, traceEl, el, trans, at ) )
		{
			mfem::HDGDiffusionIntegrator::AssembleHDGFaceMatrix( side, traceEl, el, trans, elmat );
			return;
		}
		MFEM_VERIFY( !stab || stab->IsConstant(),
		             "A state dependent stabilization makes the face term nonlinear; "
		             "assemble it through AssembleHDGFaceVector/Grad instead of as a "
		             "bilinear form." );

		int const trNdof = traceEl.GetDof();
		int const elNdof = el.GetDof();
		elmat.SetSize( elNdof + trNdof );
		elmat = 0.0;

		mfem::ElementTransformation *elTr = ( side != 0 ) ? ( trans.Elem2 ) : ( trans.Elem1 );
		for ( int p = 0; p < at.count; p++ )
		{
			mfem::real_t const *elShape = at.elementShapes + p*elNdof;
			mfem::real_t const *trShape = at.traceShapes + p*trNdof;
			elTr->SetIntPoint( &at.elementPoints[ p ] );

			mfem::real_t const unRaw = 0.0;
			mfem::real_t const a = 0.0;
			mfem::real_t const b = beta;
			mfem::real_t const faceW = at.points[ p ].faceWeight;
			mfem::real_t const w = StabValue( at.points[ p ].wq, b + a, unRaw, faceW, 0., 0., *elTr );
			if ( w != 0.0 )
			{
				for ( int i = 0; i < elNdof; i++ )
				{
					mfem::real_t const wsi = w*elShape[ i ];
					for ( int j = 0; j <= i; j++ )
						elmat( i, j ) += wsi*elShape[ j ];
				}
				for ( int i = 0; i < elNdof; i++ )
				{
					mfem::real_t const wsi = w*elShape[ i ];
					for ( int j = 0; j < trNdof; j++ )
						elmat( i, elNdof + j ) -= wsi*trShape[ j ];
				}
				for ( int i = 0; i < trNdof; i++ )
				{
					mfem::real_t const wsi = w*trShape[ i ];
					for ( int j = 0; j <= i; j++ )
						elmat( elNdof + i, elNdof + j ) -= wsi*trShape[ j ];
				}
			}
		}

		for ( int i = 0; i < elNdof; i++ )
			for ( int j = 0; j < i; j++ )
				elmat( j, i ) = elmat( i, j );
		for ( int i = 0; i < elNdof; i++ )
			for ( int j = 0; j < trNdof; j++ )
				elmat( elNdof + j, i ) = -elmat( i, elNdof + j );
		for ( int i = 0; i < trNdof; i++ )
			for ( int j = 0; j < i; j++ )
				elmat( elNdof + j, elNdof + i ) = elmat( elNdof + i, elNdof + j );
	}

	void TabulatedHDGDiffusionIntegrator::AssembleHDGFaceVector( int type, mfem::FiniteElement const &traceEl,
	                                                             mfem::FiniteElement const &el,
	                                                             mfem::FaceElementTransformations &trans,
	                                                             mfem::Vector const &trfun, mfem::Vector const &elfun,
	                                                             mfem::Vector &elvec )
	{
		int const side = ( trans.Elem2No < 0 ) ? 0 : ( type & 1 );
		// The side element opened for a hook that reads it whole, on either route.
		ElementReading const reading( stab, side ? trans.Elem2No : trans.Elem1No, elfun, false );
		FaceQuadratureTable::View at;
		if ( !view( side, traceEl, el, trans, at ) )
		{
			mfem::HDGDiffusionIntegrator::AssembleHDGFaceVector( type, traceEl, el, trans, trfun, elfun, elvec );
			return;
		}
		if ( trans.Elem2No < 0 )
			type &= ~1;

		int const trNdof = traceEl.GetDof();
		int const elNdof = el.GetDof();
		int const ioff = ( type & ( FaceType::ELEM | FaceType::TRACE ) ) ? ( elNdof ) : ( 0 );

		int ndofs = 0;
		if ( type & ( FaceType::ELEM | FaceType::TRACE ) )
			ndofs += elNdof;
		if ( type & ( FaceType::CONSTR | FaceType::FACE ) )
			ndofs += trNdof;
		elvec.SetSize( ndofs );
		elvec = 0.0;

		mfem::ElementTransformation *elTr = ( type & 1 ) ? ( trans.Elem2 ) : ( trans.Elem1 );
		mfem::Vector elShape, trShape;
		for ( int p = 0; p < at.count; p++ )
		{
			// Views on the table's doubles, so that the dot products below are
			// mfem::Vector::operator*()'s, as MFEM's are.
			elShape.SetDataAndSize( const_cast< mfem::real_t * >( at.elementShapes ) + p*elNdof, elNdof );
			trShape.SetDataAndSize( const_cast< mfem::real_t * >( at.traceShapes ) + p*trNdof, trNdof );

			mfem::real_t const unRaw = 0.0;
			mfem::real_t const a = 0.0;
			mfem::real_t const b = beta;
			mfem::real_t const wq = at.points[ p ].wq;
			mfem::real_t w;
			if ( !stab )
				w = wq*( b + a );
			else
			{
				elTr->SetIntPoint( &at.elementPoints[ p ] );
				mfem::real_t const faceW = at.points[ p ].faceWeight;
				w = StabValue( wq, b + a, unRaw, faceW, elShape*elfun, trShape*trfun, *elTr );
			}
			if ( w == 0. )
				continue;

			if ( type & ( FaceType::ELEM | FaceType::CONSTR ) )
			{
				mfem::real_t const vQ = elShape*elfun;
				mfem::real_t const wv = w*vQ;
				if ( wv != 0.0 )
				{
					if ( type & FaceType::ELEM )
						for ( int i = 0; i < elNdof; i++ )
							elvec( i ) += wv*elShape( i );
					if ( type & FaceType::CONSTR )
						for ( int i = 0; i < trNdof; i++ )
							elvec( ioff + i ) += wv*trShape( i );
				}
			}

			if ( type & ( FaceType::TRACE | FaceType::FACE ) )
			{
				mfem::real_t const trQ = trShape*trfun;
				mfem::real_t const wt = w*trQ;
				if ( wt != 0.0 )
				{
					if ( type & FaceType::TRACE )
						for ( int i = 0; i < elNdof; i++ )
							elvec( i ) -= wt*elShape( i );
					if ( type & FaceType::FACE )
						for ( int i = 0; i < trNdof; i++ )
							elvec( ioff + i ) -= wt*trShape( i );
				}
			}
		}
	}

	void TabulatedHDGDiffusionIntegrator::AssembleHDGFaceGrad( int type, mfem::FiniteElement const &traceEl,
	                                                           mfem::FiniteElement const &el,
	                                                           mfem::FaceElementTransformations &trans,
	                                                           mfem::Vector const &trfun, mfem::Vector const &elfun,
	                                                           mfem::DenseMatrix &grad )
	{
		if ( !stab || stab->IsConstant() )
		{
			// The base class builds it from AssembleHDGFaceMatrix( side, ... ),
			// which is this class's, so the table serves this route too.
			mfem::BilinearFormIntegrator::AssembleHDGFaceGrad( type, traceEl, el, trans, trfun, elfun, grad );
			return;
		}

		int const trNdof = traceEl.GetDof();
		int const elNdof = el.GetDof();
		int const side = ( trans.Elem2No < 0 ) ? 0 : ( type & 1 );
		// The side element opened for a hook that reads it whole, with the
		// reading's gradient, on either route; its rank-one part added last.
		ElementReading const reading( stab, side ? trans.Elem2No : trans.Elem1No, elfun, true );
		FaceQuadratureTable::View at;
		if ( elfun.Size() != elNdof || trfun.Size() != trNdof || !view( side, traceEl, el, trans, at ) )
		{
			mfem::HDGDiffusionIntegrator::AssembleHDGFaceGrad( type, traceEl, el, trans, trfun, elfun, grad );
			if ( reading.reading() )
				addElementReading( type, traceEl, el, trans, trfun, elfun, *reading.reading(), grad );
			return;
		}
		int const typeIn = type;
		if ( trans.Elem2No < 0 )
			type &= ~1;

		thread_local mfem::DenseMatrix full;
		full.SetSize( elNdof + trNdof );
		full = 0.0;

		mfem::ElementTransformation *elTr = ( type & 1 ) ? ( trans.Elem2 ) : ( trans.Elem1 );
		mfem::Vector elShape, trShape;
		for ( int p = 0; p < at.count; p++ )
		{
			elShape.SetDataAndSize( const_cast< mfem::real_t * >( at.elementShapes ) + p*elNdof, elNdof );
			trShape.SetDataAndSize( const_cast< mfem::real_t * >( at.traceShapes ) + p*trNdof, trNdof );
			elTr->SetIntPoint( &at.elementPoints[ p ] );

			mfem::real_t const unRaw = 0.0;
			mfem::real_t const a = 0.0;
			mfem::real_t const b = beta;
			mfem::real_t const wq = at.points[ p ].wq;
			mfem::real_t const faceW = at.points[ p ].faceWeight;
			if ( faceW == 0. )
				continue;
			mfem::real_t const sDiff = wq*( b + a )/faceW;

			mfem::real_t const uQ = elShape*elfun;
			mfem::real_t const tQ = trShape*trfun;

			mfem::real_t const s = stab->Eval( sDiff, unRaw, uQ, tQ, *elTr );
			mfem::real_t d1s, d2s;
			stab->EvalGrad( sDiff, unRaw, uQ, tQ, *elTr, d1s, d2s );

			mfem::real_t const jump = uQ - tQ;
			mfem::real_t const cu = faceW*( s + d1s*jump );
			mfem::real_t const ct = faceW*( -s + d2s*jump );

			for ( int i = 0; i < elNdof; i++ )
			{
				mfem::real_t const si = elShape( i );
				for ( int j = 0; j < elNdof; j++ )
					full( i, j ) += cu*si*elShape( j );
				for ( int j = 0; j < trNdof; j++ )
					full( i, elNdof + j ) += ct*si*trShape( j );
			}
			for ( int i = 0; i < trNdof; i++ )
			{
				mfem::real_t const si = trShape( i );
				for ( int j = 0; j < elNdof; j++ )
					full( elNdof + i, j ) += cu*si*elShape( j );
				for ( int j = 0; j < trNdof; j++ )
					full( elNdof + i, elNdof + j ) += ct*si*trShape( j );
			}
		}

		int h = 0, w = 0;
		if ( type & ( FaceType::ELEM | FaceType::TRACE ) )
			h += elNdof;
		if ( type & ( FaceType::CONSTR | FaceType::FACE ) )
			h += trNdof;
		if ( type & ( FaceType::ELEM | FaceType::CONSTR ) )
			w += elNdof;
		if ( type & ( FaceType::TRACE | FaceType::FACE ) )
			w += trNdof;

		grad.SetSize( h, w );
		grad = 0.;

		int ioff = 0, joff = 0;
		if ( type & FaceType::ELEM )
			grad.CopyMN( full, elNdof, elNdof, 0, 0, ioff, joff );
		if ( type & ( FaceType::ELEM | FaceType::CONSTR ) )
			joff += elNdof;
		if ( type & FaceType::TRACE )
			grad.CopyMN( full, elNdof, trNdof, 0, elNdof, ioff, joff );
		if ( type & ( FaceType::ELEM | FaceType::TRACE ) )
			ioff += elNdof;
		joff = 0;
		if ( type & FaceType::CONSTR )
			grad.CopyMN( full, trNdof, elNdof, elNdof, 0, ioff, joff );
		if ( type & ( FaceType::ELEM | FaceType::CONSTR ) )
			joff += elNdof;
		if ( type & FaceType::FACE )
			grad.CopyMN( full, trNdof, trNdof, elNdof, elNdof, ioff, joff );
		if ( reading.reading() )
			addElementReading( typeIn, traceEl, el, trans, trfun, elfun, *reading.reading(), grad );
	}

	void TabulatedHDGDiffusionIntegrator::addElementReading( int type, mfem::FiniteElement const &traceEl,
	                                                         mfem::FiniteElement const &el,
	                                                         mfem::FaceElementTransformations &trans,
	                                                         mfem::Vector const &trfun, mfem::Vector const &elfun,
	                                                         ElementReadingStabilization const &reading,
	                                                         mfem::DenseMatrix &grad )
	{
		/*
		 * THE PART THROUGH THE ELEMENT'S READING E: the residual's face term
		 * is face_w tau( u, uhat, E )( u - uhat ) against phi_i on the element
		 * rows and mu_i on the trace rows, and E reads the side element's
		 * coefficients, so its gradient gains
		 *
		 *     sum_p face_w ( d tau/d E )( u - uhat ) [ phi_i; mu_i ] x d E/d u_j
		 *
		 * in the element's columns: rank one per side. On MFEM's rule and with
		 * its prelude (v and MQ absent, which the table route requires too),
		 * whichever route built the rest.
		 */
		std::vector< double > const *gradient = reading.elementGradient();
		if ( gradient == nullptr )
			return;
		if ( v != nullptr || MQ != nullptr )
			throw std::logic_error( "meq::TabulatedHDGDiffusionIntegrator: a stabilisation that reads the side's "
			                        "element is built without a velocity or a matrix coefficient" );
		if ( trans.Elem2No < 0 )
			type &= ~1;
		int const trNdof = traceEl.GetDof();
		int const elNdof = el.GetDof();
		if ( static_cast< int >( gradient->size() ) != elNdof )
			throw std::logic_error( "meq::TabulatedHDGDiffusionIntegrator: the element reading's gradient is not "
			                        "the element's size" );
		int const dim = el.GetDim();
		mfem::IntegrationRule const &ir = IntRule ? *IntRule : GetHDGFaceIntRule( traceEl, el, trans );
		mfem::ElementTransformation *elTr = ( type & 1 ) ? trans.Elem2 : trans.Elem1;
		mfem::Vector elShape( elNdof ), trShape( trNdof ), nor( dim );
		std::vector< double > elementRow( static_cast< std::size_t >( elNdof ), 0.0 );
		std::vector< double > traceRow( static_cast< std::size_t >( trNdof ), 0.0 );
		bool any = false;
		for ( int p = 0; p < ir.GetNPoints(); p++ )
		{
			mfem::IntegrationPoint const &ip = ir.IntPoint( p );
			trans.SetAllIntPoints( &ip );
			mfem::IntegrationPoint const &eip = ( type & 1 ) ? trans.GetElement2IntPoint()
			                                                 : trans.GetElement1IntPoint();
			mfem::CalcOrtho( trans.Jacobian(), nor );
			traceEl.CalcShape( ip, trShape );
			el.CalcPhysShape( *elTr, elShape );
			mfem::real_t wn = ip.weight/elTr->Weight();
			if ( Q )
				wn *= Q->Eval( *elTr, eip );
			mfem::real_t const wq = wn*( nor*nor );
			mfem::real_t const faceW = ip.weight*nor.Norml2();
			if ( faceW == 0. )
				continue;
			mfem::real_t const sDiff = wq*beta/faceW;
			mfem::real_t const uQ = elShape*elfun;
			mfem::real_t const tQ = trShape*trfun;
			double const slope = reading.elementSlope( sDiff, 0.0, uQ, tQ, *elTr );
			if ( slope == 0.0 || uQ == tQ )
				continue;
			double const factor = static_cast< double >( faceW )*slope*static_cast< double >( uQ - tQ );
			for ( int i = 0; i < elNdof; i++ )
				elementRow[ static_cast< std::size_t >( i ) ] += factor*elShape( i );
			for ( int i = 0; i < trNdof; i++ )
				traceRow[ static_cast< std::size_t >( i ) ] += factor*trShape( i );
			any = true;
		}
		if ( !any )
			return;
		if ( type & FaceType::ELEM )
			for ( int i = 0; i < elNdof; i++ )
				for ( int j = 0; j < elNdof; j++ )
					grad( i, j ) += static_cast< mfem::real_t >( elementRow[ static_cast< std::size_t >( i ) ]
					                                             *( *gradient )[ static_cast< std::size_t >( j ) ] );
		if ( type & FaceType::CONSTR )
		{
			int const rowOffset = ( type & ( FaceType::ELEM | FaceType::TRACE ) ) ? elNdof : 0;
			for ( int i = 0; i < trNdof; i++ )
				for ( int j = 0; j < elNdof; j++ )
					grad( rowOffset + i, j ) += static_cast< mfem::real_t >( traceRow[ static_cast< std::size_t >( i ) ]
					                                                         *( *gradient )[ static_cast< std::size_t >( j ) ] );
		}
	}
}
