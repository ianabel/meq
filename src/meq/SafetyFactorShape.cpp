#include "meq/SafetyFactorTangent.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "meq/ConductorField.hpp"
#include "meq/FluxSurfaces.hpp"
#include "meq/SafetyFactorShapeKernel.hpp"

/*
 * THE q-DRIVEN JACOBIAN BY SHAPE DERIVATIVE (MEASUREMENTS.md M-408).
 *
 * The extraction's quadrature, as fitByAngle() and surfaceAverages() compute
 * it, is
 *
 *     ( q/g )_i = ( 1/N ) sum_j a_j/( | u_j . Q( x_j ) | R_j^2 ),
 *
 * over the N rays at theta_j = 2 pi j/N about the origin O (the located
 * axis). u_j = ( cos theta_j, sin theta_j ), and x_j = O + a_j u_j is the ray's
 * root of psi( x ) = c_i. psi is psi~ plus the conductors' psi_c, and Q is
 * q~ plus q_c. The weight 2 pi R | dx/dtheta | dtheta/( R | Q | ) and
 * < R^-2 > fold into that one sum, because | dx/dtheta | = a | Q |/| u . Q |
 * when the tangent is Q's perpendicular, as the tracer takes it.
 *
 * Along a tangent the fields move by ( dpsi, dQ ), the origin by dO, and the
 * label by dc_i = ( 1 - Psi_N,i ) dpsi_ax + Psi_N,i dpsi_bnd. So, at each
 * node:
 *
 *     da  = ( dc - dpsi( x ) - grad psi . dO )/( grad psi . u ),
 *     dx  = dO + da u,
 *     d( u . Q ) = u . ( dQ( x ) + ( grad Q ) dx ),
 *     df  = f ( da/a - d( u . Q )/( u . Q ) - 2 dR/R ).
 *
 * That is the derivative of the map as implemented, not of its continuous
 * idealisation. The trapezoid rule's own dependence on the origin and its
 * error are both in it, so it matches the differenced extraction up to that
 * difference's truncation and noise. The label is read on psi~ and the metric
 * on q~, as the tracer reads them.
 *
 * WHAT IS GATHERED. Each interior node's values -- psi~, grad psi~, q~,
 * grad q~ and, per tangent, dpsi~ and dq~ -- are element polynomials at a
 * fixed point. Each is one row of a LinearBlocks, one block per node, applied
 * by applyLinearBlocks() or its kernel (applyLinearBlocksOnDevice()), the
 * same loop either way. The conductors' psi_c gradient, q_c and q_c's
 * gradient are added on the host in double, from ConductorField, q_c's
 * gradient centrally differenced as the axis root's already is.
 *
 * A BAND NODE (a curved boundary's, past Gamma_h) has no element
 * polynomial. Its values come from the tracer's own sampleAt(), and the
 * tangent's from a tracer on the tangent fields, since the transfer lift is
 * linear. Its gradients are central differences over cbrt( eps ) of the
 * family's size, so in single they carry the noise the gathered nodes do not.
 */

namespace meq
{

	namespace
	{
		int const baseRows = 9;
		int const tangentRows = 3;

		/// Where a value's rows sit in a base block.
		enum BaseRow
		{
			Psi = 0,
			PsiR,
			PsiZ,
			FluxR,
			FluxZ,
			FluxRR,
			FluxRZ,
			FluxZR,
			FluxZZ
		};

		/// The total field at one node, and what a tangent moves there.
		struct NodeValues
		{
			double psiR = 0.0, psiZ = 0.0;
			double qR = 0.0, qZ = 0.0;
			double qRR = 0.0, qRZ = 0.0, qZR = 0.0, qZZ = 0.0;
		};

		bool gather( LinearBlocks const &blocks, mfem::GridFunction const &potential,
		             mfem::GridFunction const &flux, ContinuousInterpolant::Route route, mfem::Vector &out,
		             int shift = 0 )
		{
			int const split = potential.Size();
			bool const deviceAllowed = mfem::Device::Allows( mfem::Backend::DEVICE_MASK );
			if ( route != ContinuousInterpolant::Route::Host && deviceAllowed
			     && applyLinearBlocksOnDevice( blocks, potential, &flux, split, out, shift ) )
				return true;
			if ( route == ContinuousInterpolant::Route::Device )
				throw std::runtime_error( "meq::SafetyFactorEquilibrium::shapeDerivative: the device "
				                          "gather was asked for and cannot run" );
			applyLinearBlocks( blocks, potential, &flux, split, out, shift );
			return false;
		}
	}

	bool SafetyFactorEquilibrium::shapeDerivative( ContinuousFields const &base, CriticalPoint const &axis,
	                                               double boundary, std::vector<mfem::Vector> const &dx,
	                                               std::vector<double> const &dAxis,
	                                               std::vector<double> const &dBoundary,
	                                               std::vector<double> const &originR,
	                                               std::vector<double> const &originZ,
	                                               std::vector<double> &out )
	{
		std::size_t const m = dx.size();
		FluxSurfaceFamily const family =
			extractFamily( *base.potential, *base.flux, axis, boundary );
		extractionCount += 1;
		if ( family.surfaces.size() != m )
			return false;

		/*
		 * THE NODES. Every surface's, in order; an interior node's element
		 * point found by an unrestricted Newton inverse, as the axis root's is
		 * (a root on a face sits a little outside its element).
		 */
		mfem::FiniteElementSpace const &potentialSpace = *base.potential->FESpace();
		mfem::FiniteElementSpace const &fluxSpace = *base.flux->FESpace();
		mfem::Mesh &mesh = *potentialSpace.GetMesh();
		int const potentialSize = base.potential->Size();

		std::vector<std::size_t> surfaceOf;
		std::vector<double> nodeR, nodeZ, nodeA, cosine, sine;
		std::vector<int> gathered;
		std::vector<int> bandNodes;
		LinearBlocks baseBlocks, tangentBlocks;
		std::vector<int> outOffset{ 0 }, tangentOutOffset{ 0 }, inOffset{ 0 }, matrixOffset{ 0 },
			tangentMatrixOffset{ 0 };
		std::vector<int> outIndex, tangentOutIndex, inIndex;
		std::vector<double> matrix, tangentMatrix;
		double size = 0.0;

		mfem::IsoparametricTransformation transformation;
		mfem::Array<int> potentialDofs, fluxDofs;
		mfem::Vector shape, fluxShape;
		mfem::DenseMatrix dshape, fluxDShape;
		int interior = 0;
		for ( std::size_t i = 0; i < m; ++i )
		{
			FluxSurface const &surface = family.surfaces[ i ];
			std::size_t const count = surface.radius.size();
			if ( count < 4 )
				return false;
			for ( std::size_t j = 0; j < count; ++j )
			{
				double const theta = 2.0*M_PI*static_cast<double>( j )/static_cast<double>( count );
				double const c = std::cos( theta ), sn = std::sin( theta );
				double const radius = surface.radius[ j ], z = surface.z[ j ];
				surfaceOf.push_back( i );
				nodeR.push_back( radius );
				nodeZ.push_back( z );
				cosine.push_back( c );
				sine.push_back( sn );
				double const a = ( radius - axis.radius )*c + ( z - axis.z )*sn;
				nodeA.push_back( a );
				size = std::max( size, a );
				int const element = j < surface.elements.size() ? surface.elements[ j ] : -1;
				bool const band = ( j < surface.extended.size() && surface.extended[ j ] != 0 ) || element < 0;
				if ( band )
				{
					gathered.push_back( -1 );
					bandNodes.push_back( static_cast<int>( nodeR.size() - 1 ) );
					continue;
				}
				gathered.push_back( interior++ );

				mesh.GetElementTransformation( element, &transformation );
				mfem::InverseElementTransformation inverse( &transformation );
				inverse.SetSolverType( mfem::InverseElementTransformation::Newton );
				mfem::IntegrationPoint ip;
				mfem::Vector physical( 2 );
				physical( 0 ) = radius;
				physical( 1 ) = z;
				inverse.Transform( physical, ip );
				transformation.SetIntPoint( &ip );

				mfem::FiniteElement const &potentialElement = *potentialSpace.GetFE( element );
				mfem::FiniteElement const &fluxElement = *fluxSpace.GetFE( element );
				int const np = potentialElement.GetDof();
				int const nq = fluxElement.GetDof();
				shape.SetSize( np );
				dshape.SetSize( np, 2 );
				fluxShape.SetSize( nq );
				fluxDShape.SetSize( nq, 2 );
				potentialElement.CalcPhysShape( transformation, shape );
				potentialElement.CalcPhysDShape( transformation, dshape );
				fluxElement.CalcPhysShape( transformation, fluxShape );
				fluxElement.CalcPhysDShape( transformation, fluxDShape );
				potentialSpace.GetElementDofs( element, potentialDofs );
				fluxSpace.GetElementVDofs( element, fluxDofs );

				// The block's columns: psi~'s dofs, then q~'s two components'.
				int const columns = np + 2*nq;
				std::vector<double> sign( static_cast<std::size_t>( columns ), 1.0 );
				for ( int k = 0; k < np; ++k )
				{
					int dof = potentialDofs[ k ];
					if ( dof < 0 )
					{
						dof = -1 - dof;
						sign[ static_cast<std::size_t>( k ) ] = -1.0;
					}
					inIndex.push_back( dof );
				}
				for ( int k = 0; k < 2*nq; ++k )
				{
					int dof = fluxDofs[ k ];
					if ( dof < 0 )
					{
						dof = -1 - dof;
						sign[ static_cast<std::size_t>( np + k ) ] = -1.0;
					}
					inIndex.push_back( potentialSize + dof );
				}
				inOffset.push_back( static_cast<int>( inIndex.size() ) );

				std::vector<double> rows( static_cast<std::size_t>( baseRows*columns ), 0.0 );
				auto entry = [ &rows, columns ]( int row, int column ) -> double &
				{
					return rows[ static_cast<std::size_t>( row*columns + column ) ];
				};
				for ( int k = 0; k < np; ++k )
				{
					entry( Psi, k ) = shape( k );
					entry( PsiR, k ) = dshape( k, 0 );
					entry( PsiZ, k ) = dshape( k, 1 );
				}
				for ( int k = 0; k < nq; ++k )
				{
					entry( FluxR, np + k ) = fluxShape( k );
					entry( FluxZ, np + nq + k ) = fluxShape( k );
					entry( FluxRR, np + k ) = fluxDShape( k, 0 );
					entry( FluxRZ, np + k ) = fluxDShape( k, 1 );
					entry( FluxZR, np + nq + k ) = fluxDShape( k, 0 );
					entry( FluxZZ, np + nq + k ) = fluxDShape( k, 1 );
				}
				for ( int row = 0; row < baseRows; ++row )
					for ( int column = 0; column < columns; ++column )
						matrix.push_back( entry( row, column )*sign[ static_cast<std::size_t>( column ) ] );
				// The tangent's: the values alone -- psi, q_R, q_Z.
				for ( int row : { static_cast<int>( Psi ), static_cast<int>( FluxR ), static_cast<int>( FluxZ ) } )
					for ( int column = 0; column < columns; ++column )
						tangentMatrix.push_back( entry( row, column )*sign[ static_cast<std::size_t>( column ) ] );
				for ( int row = 0; row < baseRows; ++row )
					outIndex.push_back( ( interior - 1 )*baseRows + row );
				for ( int row = 0; row < tangentRows; ++row )
					tangentOutIndex.push_back( ( interior - 1 )*tangentRows + row );
				outOffset.push_back( static_cast<int>( outIndex.size() ) );
				tangentOutOffset.push_back( static_cast<int>( tangentOutIndex.size() ) );
				matrixOffset.push_back( static_cast<int>( matrix.size() ) );
				tangentMatrixOffset.push_back( static_cast<int>( tangentMatrix.size() ) );
			}
		}
		std::size_t const nodes = nodeR.size();
		lastShapeNodes = static_cast<int>( nodes );
		lastShapeBandNodes = static_cast<int>( bandNodes.size() );

		auto fill = [ interior ]( LinearBlocks &blocks, std::vector<int> const &outs, std::vector<int> const &outIdx,
		                          std::vector<int> const &ins, std::vector<int> const &inIdx,
		                          std::vector<int> const &matrixOffsets, std::vector<double> const &values )
		{
			blocks.count = interior;
			auto copy = []( mfem::Array<int> &to, std::vector<int> const &from )
			{
				to.SetSize( static_cast<int>( from.size() ) );
				for ( std::size_t k = 0; k < from.size(); ++k )
					to[ static_cast<int>( k ) ] = from[ k ];
			};
			copy( blocks.outOffset, outs );
			copy( blocks.outIndex, outIdx );
			copy( blocks.inOffset, ins );
			copy( blocks.inIndex, inIdx );
			copy( blocks.matrixOffset, matrixOffsets );
			blocks.knownOffset.SetSize( interior + 1 );
			blocks.knownOffset = 0;
			blocks.knownIndex.SetSize( 0 );
			blocks.matrix.SetSize( static_cast<int>( values.size() ) );
			for ( std::size_t k = 0; k < values.size(); ++k )
				blocks.matrix( static_cast<int>( k ) ) = static_cast<mfem::real_t>( values[ k ] );
		};
		fill( baseBlocks, outOffset, outIndex, inOffset, inIndex, matrixOffset, matrix );
		fill( tangentBlocks, tangentOutOffset, tangentOutIndex, inOffset, inIndex, tangentMatrixOffset,
		      tangentMatrix );

		/*
		 * THE BASE AT EVERY NODE: gathered where it can be, the conductors
		 * added in double; sampled and differenced in the band.
		 */
		std::vector<NodeValues> values( nodes );
		mfem::Vector baseGathered( interior*baseRows );
		lastShapeOnDevice = gather( baseBlocks, *base.potential, *base.flux, options.gatherRoute, baseGathered );
		{
			mfem::real_t const *g = baseGathered.HostRead();
			ConductorField const *conductors = solver.conductorField();
			for ( std::size_t n = 0; n < nodes; ++n )
			{
				if ( gathered[ n ] < 0 )
					continue;
				mfem::real_t const *row = g + gathered[ n ]*baseRows;
				NodeValues &v = values[ n ];
				v.psiR = row[ PsiR ];
				v.psiZ = row[ PsiZ ];
				v.qR = row[ FluxR ];
				v.qZ = row[ FluxZ ];
				v.qRR = row[ FluxRR ];
				v.qRZ = row[ FluxRZ ];
				v.qZR = row[ FluxZR ];
				v.qZZ = row[ FluxZZ ];
				if ( conductors )
				{
					double const radius = nodeR[ n ], z = nodeZ[ n ];
					double dR = 0.0, dZ = 0.0, cR = 0.0, cZ = 0.0;
					conductors->gradPsi( radius, z, dR, dZ );
					conductors->flux( radius, z, cR, cZ );
					v.psiR += dR;
					v.psiZ += dZ;
					v.qR += cR;
					v.qZ += cZ;
					double const step = 1.0e-6*std::max( 1.0, std::abs( radius ) );
					double aR = 0.0, aZ = 0.0, bR = 0.0, bZ = 0.0;
					conductors->flux( radius + step, z, aR, aZ );
					conductors->flux( radius - step, z, bR, bZ );
					v.qRR += ( aR - bR )/( 2.0*step );
					v.qZR += ( aZ - bZ )/( 2.0*step );
					conductors->flux( radius, z + step, aR, aZ );
					conductors->flux( radius, z - step, bR, bZ );
					v.qRZ += ( aR - bR )/( 2.0*step );
					v.qZZ += ( aZ - bZ )/( 2.0*step );
				}
			}
		}

		std::unique_ptr<ContourTracer> baseTracer;
		double const bandStep = std::cbrt( static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() ) )
		                        *std::max( size, 1.0e-12 );
		auto bandTracer = [ this ]( mfem::GridFunction const &potential, mfem::GridFunction const &flux,
		                            bool conductors )
		{
			auto tracer = std::make_unique<ContourTracer>( potential, flux );
			tracer->setTolerance( options.tracerTolerance );
			if ( conductors )
				tracer->setConductorField( solver.conductorField() );
			if ( options.gammaHMarker != nullptr )
				tracer->setBandExtension( BandExtension::TransferLift, *options.gammaHMarker, options.path );
			return tracer;
		};
		if ( !bandNodes.empty() )
		{
			baseTracer = bandTracer( *base.potential, *base.flux, true );
			for ( int n : bandNodes )
			{
				double const radius = nodeR[ static_cast<std::size_t>( n ) ];
				double const z = nodeZ[ static_cast<std::size_t>( n ) ];
				double psi[ 4 ], qR[ 5 ], qZ[ 5 ];
				double const dR[ 5 ] = { bandStep, -bandStep, 0.0, 0.0, 0.0 };
				double const dZ[ 5 ] = { 0.0, 0.0, bandStep, -bandStep, 0.0 };
				for ( int k = 0; k < 5; ++k )
				{
					double value = 0.0;
					if ( !baseTracer->sampleAt( radius + dR[ k ], z + dZ[ k ], value, qR[ k ], qZ[ k ] ) )
						return false;
					if ( k < 4 )
						psi[ k ] = value;
				}
				NodeValues &v = values[ static_cast<std::size_t>( n ) ];
				v.psiR = ( psi[ 0 ] - psi[ 1 ] )/( 2.0*bandStep );
				v.psiZ = ( psi[ 2 ] - psi[ 3 ] )/( 2.0*bandStep );
				v.qR = qR[ 4 ];
				v.qZ = qZ[ 4 ];
				v.qRR = ( qR[ 0 ] - qR[ 1 ] )/( 2.0*bandStep );
				v.qZR = ( qZ[ 0 ] - qZ[ 1 ] )/( 2.0*bandStep );
				v.qRZ = ( qR[ 2 ] - qR[ 3 ] )/( 2.0*bandStep );
				v.qZZ = ( qZ[ 2 ] - qZ[ 3 ] )/( 2.0*bandStep );
			}
		}

		/*
		 * EACH NODE'S OWN TERMS, in double: f, u . grad psi, u . Q and the
		 * base values the node formula reads (SafetyFactorShapeKernel.hpp).
		 */
		int const m32 = static_cast<int>( m );
		int const nodeCount = static_cast<int>( nodes );
		int const bandCount = static_cast<int>( bandNodes.size() );
		mfem::Array<double> nodeData( ShapeNodeValues*nodeCount );
		mfem::Array<int> gatheredRow( nodeCount ), bandRow( nodeCount ), surfaceStart( m32 + 1 );
		mfem::Array<double> surfaceFlux( m32 ), direction( 4*m32 );
		{
			double *b = nodeData.HostWrite();
			int *g = gatheredRow.HostWrite();
			int *br = bandRow.HostWrite();
			int nextBand = 0;
			for ( std::size_t n = 0; n < nodes; ++n )
			{
				NodeValues const &v = values[ n ];
				double *row = b + ShapeNodeValues*n;
				double const gradAlong = v.psiR*cosine[ n ] + v.psiZ*sine[ n ];
				double const fluxAlong = v.qR*cosine[ n ] + v.qZ*sine[ n ];
				if ( !( std::abs( gradAlong ) > 0.0 ) || !( std::abs( fluxAlong ) > 0.0 )
				     || !( nodeA[ n ] > 0.0 ) || !( nodeR[ n ] > 0.0 ) )
					return false;
				row[ ShapeA ] = nodeA[ n ];
				row[ ShapeR ] = nodeR[ n ];
				row[ ShapeCosine ] = cosine[ n ];
				row[ ShapeSine ] = sine[ n ];
				row[ ShapeF ] = nodeA[ n ]/( std::abs( fluxAlong )*nodeR[ n ]*nodeR[ n ] );
				row[ ShapeGradAlong ] = gradAlong;
				row[ ShapeFluxAlong ] = fluxAlong;
				row[ ShapePsiR ] = v.psiR;
				row[ ShapePsiZ ] = v.psiZ;
				row[ ShapeQRR ] = v.qRR;
				row[ ShapeQRZ ] = v.qRZ;
				row[ ShapeQZR ] = v.qZR;
				row[ ShapeQZZ ] = v.qZZ;
				g[ n ] = gathered[ n ];
				br[ n ] = gathered[ n ] < 0 ? nextBand++ : -1;
			}
			int *start = surfaceStart.HostWrite();
			double *flux = surfaceFlux.HostWrite();
			int at = 0;
			for ( std::size_t i = 0; i < m; ++i )
			{
				start[ i ] = at;
				at += static_cast<int>( family.surfaces[ i ].radius.size() );
				flux[ i ] = family.surfaces[ i ].normalisedFlux;
			}
			start[ m ] = at;
			double *d = direction.HostWrite();
			for ( std::size_t j = 0; j < m; ++j )
			{
				d[ 4*j ] = dAxis[ j ];
				d[ 4*j + 1 ] = dBoundary[ j ];
				d[ 4*j + 2 ] = originR[ j ];
				d[ 4*j + 3 ] = originZ[ j ];
			}
		}

		/*
		 * EACH TANGENT'S VALUES AT THE NODES: its continuous pair gathered at
		 * the interior nodes into its own stretch of one vector, and sampled
		 * at the band's.
		 */
		mfem::Vector tangentGathered( std::max( 1, m32*interior*tangentRows ) );
		tangentGathered.UseDevice( true );
		mfem::Array<double> bandTangent( std::max( 1, 3*m32*bandCount ) );
		double *bandValues = bandTangent.HostWrite();
		bool allOnDevice = lastShapeOnDevice;
		for ( std::size_t j = 0; j < m; ++j )
		{
			Fields const directionFields =
				along( dx[ j ], j < tangentMotions.size() ? tangentMotions[ j ] : GradShafranovSolver::SourceMotion() );
			ContinuousFields const tangent =
				solver.continuousInterpolant().apply( *directionFields.psiStar, *directionFields.qStar,
				                                      *directionFields.trace );
			allOnDevice = gather( tangentBlocks, *tangent.potential, *tangent.flux, options.gatherRoute,
			                      tangentGathered, static_cast<int>( j )*interior*tangentRows ) && allOnDevice;
			if ( bandNodes.empty() )
				continue;
			std::unique_ptr<ContourTracer> const tangentTracer =
				bandTracer( *tangent.potential, *tangent.flux, false );
			for ( int b = 0; b < bandCount; ++b )
			{
				std::size_t const n = static_cast<std::size_t>( bandNodes[ static_cast<std::size_t>( b ) ] );
				double *row = bandValues + 3*( static_cast<int>( j )*bandCount + b );
				if ( !tangentTracer->sampleAt( nodeR[ n ], nodeZ[ n ], row[ 0 ], row[ 1 ], row[ 2 ] ) )
					return false;
			}
		}

		/*
		 * EVERY ( surface, direction ) ENTRY: shapeEntry() on the device where
		 * the gathers ran there, the same loop on the host otherwise.
		 */
		mfem::Array<double> entries( m32*m32 );
		bool const onDevice = options.gatherRoute != ContinuousInterpolant::Route::Host
		                      && mfem::Device::Allows( mfem::Backend::DEVICE_MASK );
		auto viewOn = [ & ]( bool device )
		{
			ShapeView v{};
			v.node = device ? nodeData.Read() : nodeData.HostRead();
			v.gathered = device ? gatheredRow.Read() : gatheredRow.HostRead();
			v.band = device ? bandRow.Read() : bandRow.HostRead();
			v.surfaceStart = device ? surfaceStart.Read() : surfaceStart.HostRead();
			v.surfaceFlux = device ? surfaceFlux.Read() : surfaceFlux.HostRead();
			v.direction = device ? direction.Read() : direction.HostRead();
			v.tangent = device ? tangentGathered.Read() : tangentGathered.HostRead();
			v.bandTangent = device ? bandTangent.Read() : bandTangent.HostRead();
			v.m = m32;
			v.interior = interior;
			v.bands = bandCount;
			return v;
		};
		bool entriesOnDevice = false;
		if ( onDevice )
		{
			ShapeView const v = viewOn( true );
			entriesOnDevice = shapeEntriesOnDevice( v, entries.Write() );
		}
		if ( !entriesOnDevice )
		{
			ShapeView const v = viewOn( false );
			double *e = entries.HostWrite();
			for ( int i = 0; i < m32; ++i )
				for ( int j = 0; j < m32; ++j )
					e[ i*m32 + j ] = shapeEntry( v, i, j );
		}
		lastShapeOnDevice = allOnDevice && entriesOnDevice;
		double const *e = entries.HostRead();
		out.assign( e, e + m*m );
		return true;
	}

}
