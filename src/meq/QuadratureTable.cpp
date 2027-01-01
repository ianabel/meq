#include "QuadratureTable.hpp"
#include "AffineMap.hpp"

#include "Threading.hpp"

namespace meq
{
	void QuadratureTable::clear()
	{
		builtMesh = nullptr;
		builtNodes = nullptr;
		builtSequence = -1;
		builtNodesSequence = -1;
		pointData.clear();
		offset.clear();
		shapeOf.clear();
		shapeTables.clear();
	}

	void QuadratureTable::build( mfem::FiniteElementSpace const &space, RuleOf const &ruleOf )
	{
		/*
		 * Three passes, each element writing only its own entries in the two
		 * threaded ones -- the shape of SourceIntegrator::buildConductorCache():
		 * each element's type and rule, then serially the offsets as a prefix
		 * sum in element order and one shape table per distinct type and rule,
		 * then every point. The transformation is the caller-allocated
		 * overload into a local, since the one-argument one hands out the
		 * mesh's shared scratch (CLAUDE.md, Traps).
		 */
		clear();
		mfem::Mesh const &mesh = *space.GetMesh();
		int const elements = mesh.GetNE();
		std::size_t const count = static_cast< std::size_t >( elements );

		std::vector< mfem::FiniteElement const * > elementOf( count, nullptr );
		std::vector< mfem::IntegrationRule const * > ruleFor( count, nullptr );

		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elements; ++e )
		{
			mfem::FiniteElement const &el = *space.GetFE( e );
			mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( e, &transformation );
			elementOf[ static_cast< std::size_t >( e ) ] = &el;
			ruleFor[ static_cast< std::size_t >( e ) ] = &ruleOf( el, transformation );
		}

		offset.assign( count + 1, 0 );
		shapeOf.assign( count, -1 );
		for ( std::size_t e = 0; e < count; ++e )
		{
			offset[ e + 1 ] = offset[ e ] + static_cast< std::size_t >( ruleFor[ e ]->GetNPoints() );
			int found = -1;
			for ( std::size_t t = 0; t < shapeTables.size() && found < 0; ++t )
				if ( shapeTables[ t ].element == elementOf[ e ] && shapeTables[ t ].rule == ruleFor[ e ] )
					found = static_cast< int >( t );
			if ( found < 0 )
			{
				mfem::FiniteElement const &el = *elementOf[ e ];
				mfem::IntegrationRule const &ir = *ruleFor[ e ];
				int const dof = el.GetDof();
				Shapes table{ &el, &ir, std::vector< mfem::real_t >( static_cast< std::size_t >( dof*ir.GetNPoints() ) ) };
				mfem::Vector shape( dof );
				for ( int i = 0; i < ir.GetNPoints(); ++i )
				{
					el.CalcShape( ir.IntPoint( i ), shape );
					for ( int j = 0; j < dof; ++j )
						table.values[ static_cast< std::size_t >( i*dof + j ) ] = shape( j );
				}
				found = static_cast< int >( shapeTables.size() );
				shapeTables.push_back( std::move( table ) );
			}
			shapeOf[ e ] = found;
		}

		pointData.assign( offset[ count ], Point{ 0.0, 0.0, 0.0 } );

		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elements; ++e )
		{
			mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( e, &transformation );
			mfem::IntegrationRule const &ir = *ruleFor[ static_cast< std::size_t >( e ) ];
			std::size_t const base = offset[ static_cast< std::size_t >( e ) ];
			mfem::Vector point;
			for ( int i = 0; i < ir.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &ip = ir.IntPoint( i );
				transformation.SetIntPoint( &ip );
				mapPoint( transformation, ip, point );
				Point &out = pointData[ base + static_cast< std::size_t >( i ) ];
				out.weight = ip.weight*mapWeight( transformation );
				out.radius = point( 0 );
				out.z = point( 1 );
			}
		}

		builtMesh = &mesh;
		builtNodes = mesh.GetNodes();
		builtSequence = mesh.GetSequence();
		builtNodesSequence = mesh.GetNodesSequence();
	}

	QuadratureTable::Point const *QuadratureTable::points( mfem::Mesh const &mesh, int element,
	                                                       mfem::FiniteElement const &el,
	                                                       mfem::IntegrationRule const &ir,
	                                                       mfem::real_t const *&shapes ) const
	{
		if ( &mesh != builtMesh || mesh.GetSequence() != builtSequence
		     || mesh.GetNodesSequence() != builtNodesSequence || mesh.GetNodes() != builtNodes )
			return nullptr;
		if ( element < 0 || static_cast< std::size_t >( element ) >= shapeOf.size() )
			return nullptr;
		Shapes const &table = shapeTables[ static_cast< std::size_t >( shapeOf[ static_cast< std::size_t >( element ) ] ) ];
		if ( table.element != &el || table.rule != &ir )
			return nullptr;
		shapes = table.values.data();
		return pointData.data() + offset[ static_cast< std::size_t >( element ) ];
	}

	std::size_t QuadratureTable::size() const
	{
		return pointData.size();
	}
}
