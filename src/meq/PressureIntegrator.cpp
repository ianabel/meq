#include "PressureIntegrator.hpp"
#include "AffineMap.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <typeinfo>

#include "Threading.hpp"

namespace meq
{
	namespace
	{
		PressureSource const *pressureSourceOf( NormalisedSource const &whole, char const *what )
		{
			PressureSource const *const plasma = whole.pressureSource();
			if ( plasma == nullptr )
				throw std::invalid_argument( std::string( what ) + ": the source holds no meq::PressureSource" );
			return plasma;
		}

		/// Whether two nodal elements of one type have the same shapes: L2's
		/// are the Lagrange functions of their nodes.
		bool sameShapes( mfem::FiniteElement const &a, mfem::FiniteElement const &b )
		{
			if ( typeid( a ) != typeid( b ) || a.GetDof() != b.GetDof() )
				return false;
			for ( int i = 0; i < a.GetDof(); ++i )
				if ( a.GetNodes().IntPoint( i ).x != b.GetNodes().IntPoint( i ).x
				     || a.GetNodes().IntPoint( i ).y != b.GetNodes().IntPoint( i ).y )
					return false;
			return true;
		}
	}

	PressureLaw::PressureLaw( SourceIntegrator const &pointsIn, NormalisedSource const &whole, ConductorField const *conductorsIn )
		: mfem::MixedFluxFunction( 1, 2 ), points( &pointsIn ), plasma( pressureSourceOf( whole, "meq::PressureLaw" ) ),
		  conductors( conductorsIn )
	{
	}

	void PressureLaw::rebind( NormalisedSource const &whole )
	{
		plasma = pressureSourceOf( whole, "meq::PressureLaw" );
	}

	void PressureLaw::freezeAt( mfem::FiniteElementSpace const *space, mfem::real_t const *flux )
	{
		fluxSpace = space;
		fluxValues = flux;
	}

	PressureLaw::Frozen PressureLaw::at( double psi, mfem::ElementTransformation &transformation ) const
	{
		if ( fluxSpace == nullptr || fluxValues == nullptr )
			throw std::logic_error( "meq::PressureLaw: the law is read frozen at a solved flux (freezeAt()) and at no other" );
		mfem::real_t coordinates[ 3 ];
		mfem::Vector x( coordinates, 3 );
		mfem::IntegrationPoint const &point = transformation.GetIntPoint();
		mapPoint( transformation, point, x );
		double const radius = x( 0 );
		double const z = x( 1 );
		Frozen out;
		out.weight = radius;
		int const element = transformation.ElementNo;
		if ( !points->carriesPlasma( element ) )
			return out;

		mfem::FiniteElement const &fe = *fluxSpace->GetFE( element );
		int const dof = fe.GetDof();
		mfem::Array<int> vdofs;
		fluxSpace->GetElementVDofs( element, vdofs );
		mfem::Vector shape( dof );
		fe.CalcShape( point, shape );
		double conductorPsi = 0.0;
		double gradient[ 2 ] = { 0.0, 0.0 };
		if ( conductors != nullptr )
		{
			conductorPsi = conductors->psi( radius, z );
			conductors->gradPsi( radius, z, gradient[ 0 ], gradient[ 1 ] );
		}
		double square = 0.0;
		for ( int d = 0; d < 2; ++d )
		{
			double sum = 0.0;
			for ( int i = 0; i < dof; ++i )
				sum += shape( i )*fluxValues[ vdofs[ d*dof + i ] ];
			double const moment = radius*sum - gradient[ d ];
			square += moment*moment;
		}
		double const weight = plasma->evaluate( radius, z, psi + conductorPsi, std::sqrt( square )/radius ).weight;
		out.weight = radius*weight;
		for ( int d = 0; d < 2; ++d )
			out.load[ d ] = ( 1.0 - weight )*gradient[ d ];
		return out;
	}

	mfem::real_t PressureLaw::ComputeDualFlux( mfem::Vector const &state, mfem::DenseMatrix const &flux, // NOLINT(readability-identifier-naming)
	                                           mfem::ElementTransformation &transformation, mfem::DenseMatrix &dualFlux ) const
	{
		Frozen const frozen = at( state( 0 ), transformation );
		dualFlux.SetSize( 1, 2 );
		for ( int d = 0; d < 2; ++d )
			dualFlux( 0, d ) = frozen.weight*flux( 0, d ) + frozen.load[ d ];
		return static_cast<mfem::real_t>( frozen.weight );
	}

	mfem::real_t PressureLaw::ComputeFlux( mfem::Vector const &, mfem::ElementTransformation &, // NOLINT(readability-identifier-naming)
	                                       mfem::DenseMatrix &flux ) const
	{
		flux = 0.0;
		return 0.0;
	}

	void PressureLaw::ComputeDualFluxJacobian( mfem::Vector const &state, mfem::DenseMatrix const &, // NOLINT(readability-identifier-naming)
	                                           mfem::ElementTransformation &transformation, mfem::DenseMatrix &jacobianState,
	                                           mfem::DenseMatrix &jacobianFlux ) const
	{
		jacobianFlux.Diag( static_cast<mfem::real_t>( at( state( 0 ), transformation ).weight ), 2 );
		jacobianState.SetSize( 2, 1 );
		jacobianState = 0.0;
	}

	PressureIntegrator::PressureIntegrator( PressureLaw const &law, SourceIntegrator const &pointsIn, NormalisedSource const &wholeIn,
	                                        ConductorField const *conductorsIn )
		: mfem::MixedConductionNLFIntegrator( law ), points( &pointsIn ), whole( &wholeIn ),
		  plasma( pressureSourceOf( wholeIn, "meq::PressureIntegrator" ) ), conductors( conductorsIn )
	{
	}

	void PressureIntegrator::rebind( NormalisedSource const &wholeIn )
	{
		plasma = pressureSourceOf( wholeIn, "meq::PressureIntegrator" );
		whole = &wholeIn;
	}

	void PressureIntegrator::buildConductorCache( mfem::FiniteElementSpace const &space )
	{
		conductorGradient.clear();
		conductorOffset.clear();
		conductorNodes.clear();
		nodeOffset.clear();
		if ( conductors == nullptr )
			return;
		mfem::Mesh &mesh = *space.GetMesh();
		int const elements = mesh.GetNE();
		conductorOffset.assign( static_cast<std::size_t>( elements ) + 1, 0 );
		nodeOffset.assign( static_cast<std::size_t>( elements ) + 1, 0 );
		for ( int e = 0; e < elements; ++e )
		{
			mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( e, &transformation );
			std::size_t const at = static_cast<std::size_t>( e );
			conductorOffset[ at + 1 ] = conductorOffset[ at ]
			                            + 2*static_cast<std::size_t>( points->pointRule( *space.GetFE( e ), transformation ).GetNPoints() );
			nodeOffset[ at + 1 ] = nodeOffset[ at ] + 2*static_cast<std::size_t>( space.GetFE( e )->GetDof() );
		}
		conductorGradient.assign( conductorOffset.back(), 0.0 );
		conductorNodes.assign( nodeOffset.back(), 0.0 );
		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elements; ++e )
		{
			mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( e, &transformation );
			mfem::IntegrationRule const &rule = points->pointRule( *space.GetFE( e ), transformation );
			double *const values = conductorGradient.data() + conductorOffset[ static_cast<std::size_t>( e ) ];
			mfem::Vector x;
			for ( int i = 0; i < rule.GetNPoints(); ++i )
			{
				mapPoint( transformation, rule.IntPoint( i ), x );
				conductors->gradPsi( x( 0 ), x( 1 ), values[ 2*i ], values[ 2*i + 1 ] );
			}
			mfem::IntegrationRule const &nodes = space.GetFE( e )->GetNodes();
			int const dof = nodes.GetNPoints();
			double *const nodal = conductorNodes.data() + nodeOffset[ static_cast<std::size_t>( e ) ];
			for ( int i = 0; i < dof; ++i )
			{
				mapPoint( transformation, nodes.IntPoint( i ), x );
				conductors->gradPsi( x( 0 ), x( 1 ), nodal[ i ], nodal[ dof + i ] );
			}
		}
	}

	/// One quadrature point: everything both rows read there.
	struct PressureIntegrator::Visit
	{
		double weight, radius, z;
		/// The total psi, the remainder's u, m = R u - grad psi_c, |m| and
		/// |q| = |m|/R.
		double psi;
		double u[ 2 ];
		double conductor[ 2 ];
		double moment[ 2 ];
		double size, flux;
		mfem::real_t const *fluxShape;
		mfem::real_t const *potentialShape;
		/// The law and F there: the isotropic law and none off the plasma.
		PressurePoint law;

		/// moment, size and flux, from u and grad psi_c.
		void close()
		{
			for ( int d = 0; d < 2; ++d )
				moment[ d ] = radius*u[ d ] - conductor[ d ];
			size = std::hypot( moment[ 0 ], moment[ 1 ] );
			flux = size/radius;
			law.field = flux;
		}
	};

	namespace
	{
		/// sum_i shape_i field_i.
		double along( mfem::real_t const *shape, mfem::real_t const *field, int dof )
		{
			double sum = 0.0;
			for ( int i = 0; i < dof; ++i )
				sum += shape[ i ]*field[ i ];
			return sum;
		}
	}

	void PressureIntegrator::placeOnCut( mfem::FiniteElement const &fluxElement, mfem::FiniteElement const &potentialElement,
	                                     mfem::ElementTransformation &transformation, mfem::Vector const &flux,
	                                     mfem::Vector const &field, double x, double y, double weight, mfem::Vector &fluxShape,
	                                     mfem::Vector &potentialShape, Visit &at ) const
	{
		int const fluxDof = fluxElement.GetDof();
		int const dof = potentialElement.GetDof();
		mfem::IntegrationPoint ip;
		ip.Set2( static_cast<mfem::real_t>( x ), static_cast<mfem::real_t>( y ) );
		transformation.SetIntPoint( &ip );
		mfem::real_t coordinates[ 3 ];
		mfem::Vector where( coordinates, 3 );
		mapPoint( transformation, ip, where );
		fluxElement.CalcShape( ip, fluxShape );
		potentialElement.CalcShape( ip, potentialShape );
		at.weight = weight*mapWeight( transformation );
		at.radius = where( 0 );
		at.z = where( 1 );
		at.fluxShape = fluxShape.GetData();
		at.potentialShape = potentialShape.GetData();
		at.psi = along( at.potentialShape, field.GetData(), dof );
		double const *const nodal = nodeOffset.empty() || transformation.ElementNo < 0
		                            ? nullptr : conductorNodes.data() + nodeOffset[ static_cast<std::size_t>( transformation.ElementNo ) ];
		for ( int d = 0; d < 2; ++d )
		{
			at.u[ d ] = along( at.fluxShape, flux.GetData() + d*fluxDof, fluxDof );
			at.conductor[ d ] = nodal != nullptr ? along( at.potentialShape, nodal + d*dof, dof ) : 0.0;
		}
		at.close();
	}

	template< typename Function >
	void PressureIntegrator::visit( mfem::FiniteElement const &fluxElement, mfem::FiniteElement const &potentialElement,
	                                mfem::ElementTransformation &transformation, mfem::Vector const &flux,
	                                mfem::Vector const &potential, Function const &function,
	                                CutQuadrature<mfem::real_t> *cut ) const
	{
		int const fluxDof = fluxElement.GetDof();
		int const dof = potentialElement.GetDof();
		int const element = transformation.ElementNo;
		bool const carries = points->carriesPlasma( element );
		if ( cut != nullptr )
			cut->classification = CutClass::Inside;
		if ( carries && points->cutRuleApplies() )
		{
			thread_local CutQuadrature<mfem::real_t> own;
			CutQuadrature<mfem::real_t> &sides = cut != nullptr ? *cut : own;
			sides.classification = points->cutElement( potentialElement, potential, sides, element );
			if ( sides.classification == CutClass::Cut )
			{
				mfem::Vector scratch, fluxShape( fluxDof ), potentialShape( dof );
				mfem::Vector const &field = points->levelSetField( element, potential, scratch );
				for ( bool const inside : { true, false } )
					for ( auto const &p : inside ? sides.inside : sides.outside )
					{
						Visit at;
						placeOnCut( fluxElement, potentialElement, transformation, flux, field, p.x, p.y, p.weight, fluxShape,
						            potentialShape, at );
						if ( inside )
							at.law = plasma->evaluateInside( at.radius, at.z, at.psi, at.flux );
						function( at );
					}
				return;
			}
		}
		mfem::IntegrationRule const &rule = points->pointRule( potentialElement, transformation );
		mfem::real_t const *tabulated = nullptr;
		QuadratureTable::Point const *const table
			= transformation.mesh != nullptr
			  ? points->quadratureTable().points( *transformation.mesh, element, potentialElement, rule, tabulated ) : nullptr;
		mfem::Vector fluxShape( fluxDof ), potentialShape, x;
		if ( table == nullptr )
			potentialShape.SetSize( dof );
		bool const shared = sameShapes( fluxElement, potentialElement );
		double const *const gradient = conductorOffset.empty() || element < 0
		                               ? nullptr : conductorGradient.data() + conductorOffset[ static_cast<std::size_t>( element ) ];
		for ( int i = 0; i < rule.GetNPoints(); ++i )
		{
			mfem::IntegrationPoint const &ip = rule.IntPoint( i );
			Visit at;
			if ( table != nullptr )
			{
				at.weight = table[ i ].weight;
				at.radius = table[ i ].radius;
				at.z = table[ i ].z;
				at.potentialShape = tabulated + i*dof;
			}
			else
			{
				transformation.SetIntPoint( &ip );
				mapPoint( transformation, ip, x );
				potentialElement.CalcShape( ip, potentialShape );
				at.weight = ip.weight*mapWeight( transformation );
				at.radius = x( 0 );
				at.z = x( 1 );
				at.potentialShape = potentialShape.GetData();
			}
			if ( shared )
				at.fluxShape = at.potentialShape;
			else
			{
				fluxElement.CalcShape( ip, fluxShape );
				at.fluxShape = fluxShape.GetData();
			}
			at.psi = along( at.potentialShape, potential.GetData(), dof ) + points->conductorShiftAt( element, i );
			for ( int d = 0; d < 2; ++d )
			{
				at.u[ d ] = along( at.fluxShape, flux.GetData() + d*fluxDof, fluxDof );
				at.conductor[ d ] = gradient != nullptr ? gradient[ 2*i + d ] : 0.0;
			}
			at.close();
			if ( carries )
				at.law = plasma->evaluate( at.radius, at.z, at.psi, at.flux );
			function( at );
		}
	}

	template< typename Function >
	void PressureIntegrator::visitEdge( mfem::FiniteElement const &fluxElement, mfem::FiniteElement const &potentialElement,
	                                    mfem::ElementTransformation &transformation, mfem::Vector const &flux,
	                                    mfem::Vector const &potential, CutQuadrature<mfem::real_t> const &cut,
	                                    Function const &function ) const
	{
		int const dof = potentialElement.GetDof();
		mfem::Vector scratch, fluxShape( fluxElement.GetDof() ), potentialShape( dof );
		mfem::Vector const &field = points->levelSetField( transformation.ElementNo, potential, scratch );
		mfem::DenseMatrix slopes( dof, 2 );
		mfem::IntegrationPoint ip;
		double const sign = points->edgeSignOf( cut );
		double const label = cut.levelSet == 1 ? plasma->normalisation() : plasma->boundaryNormalisation();
		for ( auto const &p : cut.surface )
		{
			Visit at;
			placeOnCut( fluxElement, potentialElement, transformation, flux, field, p.x, p.y, p.weight, fluxShape, potentialShape, at );
			at.law = plasma->evaluateInside( at.radius, at.z, label, at.flux );
			ip.Set2( p.x, p.y );
			potentialElement.CalcDShape( ip, slopes );
			// ds_x/|grad_x psi| is |det J| ds_xi/|grad_xi psi|.
			double const x = along( slopes.GetColumn( 0 ), field.GetData(), dof );
			double const y = along( slopes.GetColumn( 1 ), field.GetData(), dof );
			function( at, sign*std::abs( at.weight )/std::hypot( x, y ) );
		}
	}

	void PressureIntegrator::AssembleElementVector( mfem::Array<mfem::FiniteElement const *> const &elements, // NOLINT(readability-identifier-naming)
	                                                mfem::ElementTransformation &transformation,
	                                                mfem::Array<mfem::Vector const *> const &state,
	                                                mfem::Array<mfem::Vector *> const &rows )
	{
		int const fluxDof = elements[ 0 ]->GetDof();
		int const dof = elements[ 1 ]->GetDof();
		mfem::Vector &fluxRow = *rows[ 0 ];
		mfem::Vector &potentialRow = *rows[ 1 ];
		fluxRow.SetSize( 2*fluxDof );
		potentialRow.SetSize( dof );
		fluxRow = 0.0;
		potentialRow = 0.0;
		visit( *elements[ 0 ], *elements[ 1 ], transformation, *state[ 0 ], *state[ 1 ], [ & ]( Visit const &at )
		{
			PressurePoint const &law = at.law;
			for ( int d = 0; d < 2; ++d )
			{
				double const value = at.weight*( at.radius*law.weight*at.u[ d ] + ( 1.0 - law.weight )*at.conductor[ d ] );
				for ( int i = 0; i < fluxDof; ++i )
					fluxRow( d*fluxDof + i ) += value*at.fluxShape[ i ];
			}
			double const load = -at.weight*( law.source + whole->fOutsidePlasma( at.radius, at.z ) )/at.radius;
			if ( load != 0.0 )
				for ( int i = 0; i < dof; ++i )
					potentialRow( i ) += load*at.potentialShape[ i ];
		} );
	}

	void PressureIntegrator::AssembleElementGrad( mfem::Array<mfem::FiniteElement const *> const &elements, // NOLINT(readability-identifier-naming)
	                                              mfem::ElementTransformation &transformation,
	                                              mfem::Array<mfem::Vector const *> const &state,
	                                              mfem::Array2D<mfem::DenseMatrix *> const &blocks )
	{
		int const fluxDof = elements[ 0 ]->GetDof();
		int const dof = elements[ 1 ]->GetDof();
		auto const zeroed = []( mfem::DenseMatrix *block, int height, int width )
		{
			if ( block == nullptr )
				return;
			block->SetSize( height, width );
			*block = 0.0;
		};
		zeroed( blocks( 0, 0 ), 2*fluxDof, 2*fluxDof );
		zeroed( blocks( 0, 1 ), 2*fluxDof, dof );
		zeroed( blocks( 1, 0 ), dof, 2*fluxDof );
		zeroed( blocks( 1, 1 ), dof, dof );
		double reaction = 1.0;
		double edge = 1.0;
		points->jacobianWeights( reaction, edge );
		CutQuadrature<mfem::real_t> cut;
		// a row( i ) column( j ), added into the block from ( rowAt, columnAt ).
		auto const add = []( mfem::DenseMatrix *block, int rowAt, int columnAt, double a, mfem::real_t const *row, int rows,
		                     mfem::real_t const *column, int columns )
		{
			if ( block == nullptr || a == 0.0 )
				return;
			for ( int j = 0; j < columns; ++j )
			{
				double const scaled = a*column[ j ];
				mfem::real_t *const into = block->GetColumn( columnAt + j ) + rowAt;
				for ( int i = 0; i < rows; ++i )
					into[ i ] += static_cast<mfem::real_t>( scaled*row[ i ] );
			}
		};
		visit( *elements[ 0 ], *elements[ 1 ], transformation, *state[ 0 ], *state[ 1 ], [ & ]( Visit const &at )
		{
			PressurePoint const &law = at.law;
			double const perSize = at.size > 0.0 ? 1.0/at.size : 0.0;
			for ( int c = 0; c < 2; ++c )
				for ( int d = 0; d < 2; ++d )
					add( blocks( 0, 0 ), d*fluxDof, c*fluxDof,
					     at.weight*( ( c == d ? at.radius*law.weight : 0.0 )
					                 + reaction*law.weightByFlux*at.moment[ d ]*at.moment[ c ]*perSize ),
					     at.fluxShape, fluxDof, at.fluxShape, fluxDof );
			for ( int d = 0; d < 2; ++d )
			{
				add( blocks( 0, 1 ), d*fluxDof, 0, at.weight*reaction*law.weightByPsi*at.moment[ d ], at.fluxShape, fluxDof,
				     at.potentialShape, dof );
				add( blocks( 1, 0 ), 0, d*fluxDof, -at.weight*reaction*law.sourceByFlux*at.moment[ d ]*perSize/at.radius,
				     at.potentialShape, dof, at.fluxShape, fluxDof );
			}
			add( blocks( 1, 1 ), 0, 0, -at.weight*reaction*law.sourceByPsi/at.radius, at.potentialShape, dof, at.potentialShape, dof );
		}, &cut );
		if ( cut.classification != CutClass::Cut )
			return;
		double const edgeWeight = edge*points->labelWeightOf( cut );
		if ( edgeWeight == 0.0 )
			return;
		visitEdge( *elements[ 0 ], *elements[ 1 ], transformation, *state[ 0 ], *state[ 1 ], cut, [ & ]( Visit const &at, double rate )
		{
			for ( int d = 0; d < 2; ++d )
				add( blocks( 0, 1 ), d*fluxDof, 0, edgeWeight*rate*( at.law.weight - 1.0 )*at.moment[ d ], at.fluxShape, fluxDof,
				     at.potentialShape, dof );
			add( blocks( 1, 1 ), 0, 0, -edgeWeight*rate*at.law.source/at.radius, at.potentialShape, dof, at.potentialShape, dof );
		} );
	}

	void PressureIntegrator::assembleLabel( mfem::FiniteElement const &fluxElement, mfem::FiniteElement const &potentialElement,
	                                        mfem::ElementTransformation &transformation, mfem::Vector const &flux,
	                                        mfem::Vector const &potential, bool axis, mfem::Vector &fluxRow,
	                                        mfem::Vector &potentialRow ) const
	{
		int const fluxDof = fluxElement.GetDof();
		int const dof = potentialElement.GetDof();
		fluxRow.SetSize( 2*fluxDof );
		potentialRow.SetSize( dof );
		fluxRow = 0.0;
		potentialRow = 0.0;
		if ( !points->carriesPlasma( transformation.ElementNo ) )
			return;
		auto const add = [ & ]( Visit const &at, double byWeight, double bySource )
		{
			for ( int d = 0; d < 2; ++d )
				for ( int i = 0; i < fluxDof; ++i )
					fluxRow( d*fluxDof + i ) += byWeight*at.moment[ d ]*at.fluxShape[ i ];
			double const load = -bySource/at.radius;
			for ( int i = 0; i < dof; ++i )
				potentialRow( i ) += load*at.potentialShape[ i ];
		};
		CutQuadrature<mfem::real_t> cut;
		visit( fluxElement, potentialElement, transformation, flux, potential, [ & ]( Visit const &at )
		{
			PressurePoint const &law = at.law;
			add( at, at.weight*( axis ? law.weightByAxis : law.weightByBoundary ),
			     at.weight*( axis ? law.sourceByAxis : law.sourceByBoundary ) );
		}, &cut );
		// A label moves the edge of the elements it cuts, the other way from psi_h.
		if ( cut.classification != CutClass::Cut || axis != ( cut.levelSet == 1 ) )
			return;
		double const edgeWeight = points->borderEdgeWeightOf( cut );
		if ( edgeWeight == 0.0 )
			return;
		visitEdge( fluxElement, potentialElement, transformation, flux, potential, cut, [ & ]( Visit const &at, double rate )
		{
			add( at, -edgeWeight*rate*( at.law.weight - 1.0 ), -edgeWeight*rate*at.law.source );
		} );
	}

	double PressureIntegrator::elementCurrent( mfem::FiniteElement const &fluxElement, mfem::FiniteElement const &potentialElement,
	                                           mfem::ElementTransformation &transformation, mfem::Vector const &flux,
	                                           mfem::Vector const &potential, bool absolute ) const
	{
		double sum = 0.0;
		if ( points->carriesPlasma( transformation.ElementNo ) )
			visit( fluxElement, potentialElement, transformation, flux, potential, [ & ]( Visit const &at )
			{
				double const term = at.weight*at.law.source/at.radius;
				sum += absolute ? std::abs( term ) : term;
			} );
		return sum;
	}

	void PressureIntegrator::read( mfem::FiniteElement const &fluxElement, mfem::FiniteElement const &potentialElement,
	                               mfem::ElementTransformation &transformation, mfem::Vector const &flux,
	                               mfem::Vector const &potential, std::vector<PressureReading> &out ) const
	{
		if ( !points->carriesPlasma( transformation.ElementNo ) )
			return;
		visit( fluxElement, potentialElement, transformation, flux, potential, [ & ]( Visit const &at )
		{
			out.push_back( { at.radius, at.z, at.psi, at.flux, at.law } );
		} );
	}
}
