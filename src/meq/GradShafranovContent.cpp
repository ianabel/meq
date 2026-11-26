/*
 * MC-7's CONTENT ROWS IN THE SOLVER (MANTA-EQUILIBRIUM-PLAN.md section 8.5):
 * the plasma's quadrature points, each species' Galerkin matrix M and its
 * explicit solve before every residual, and the rank-K correction the
 * bordered Newton's step carries for dN/dx. The source half is
 * meq::ContentSource (ContentSource.hpp), MFEM-free.
 *
 * HOST ONLY, AND REFUSED UNDER A DEVICE: the content source is evaluated on
 * the host as the rotating source is, which has no device form (CE-6,
 * deferred under D5), and a session refuses a Device.
 */

#include "GradShafranov.hpp"

#include "Threading.hpp"

#include <algorithm>
#include <cmath>
#include <exception>
#include <stdexcept>
#include <string>

namespace meq
{
	namespace
	{
		/// The span's Psi-chain: Psi = ( psi - psi_bnd )/span.
		struct Labels
		{
			double axis = 1.0;
			double boundary = 0.0;
			double span() const { return axis - boundary; }
			double normalised( double psi ) const { return ( psi - boundary )/span(); }
		};

		Labels labelsOf( NormalisedSource const &source )
		{
			return Labels{ source.normalisation(), source.boundaryNormalisation() };
		}

		double const twoPi = 2.0*3.14159265358979323846;

		/// Dense row-major LU with partial pivoting, in place; @a pivot the rows.
		void luFactor( std::vector<double> &a, std::size_t n, std::vector<std::size_t> &pivot )
		{
			pivot.resize( n );
			for ( std::size_t i = 0; i < n; ++i )
				pivot[ i ] = i;
			for ( std::size_t k = 0; k < n; ++k )
			{
				std::size_t best = k;
				for ( std::size_t i = k + 1; i < n; ++i )
					if ( std::abs( a[ i*n + k ] ) > std::abs( a[ best*n + k ] ) )
						best = i;
				if ( a[ best*n + k ] == 0.0 )
					throw std::runtime_error( "meq::GradShafranovSolver: the content rows' correction I + V^temperature J^-1 C "
					                          "is singular" );
				if ( best != k )
				{
					for ( std::size_t j = 0; j < n; ++j )
						std::swap( a[ k*n + j ], a[ best*n + j ] );
					std::swap( pivot[ k ], pivot[ best ] );
				}
				for ( std::size_t i = k + 1; i < n; ++i )
				{
					double const f = a[ i*n + k ]/a[ k*n + k ];
					a[ i*n + k ] = f;
					for ( std::size_t j = k + 1; j < n; ++j )
						a[ i*n + j ] -= f*a[ k*n + j ];
				}
			}
		}

		std::vector<double> luSolve( std::vector<double> const &lu, std::vector<std::size_t> const &pivot,
		                             std::vector<double> const &b )
		{
			std::size_t const n = pivot.size();
			std::vector<double> x( n );
			for ( std::size_t i = 0; i < n; ++i )
				x[ i ] = b[ pivot[ i ] ];
			for ( std::size_t i = 0; i < n; ++i )
				for ( std::size_t j = 0; j < i; ++j )
					x[ i ] -= lu[ i*n + j ]*x[ j ];
			for ( std::size_t i = n; i-- > 0; )
			{
				for ( std::size_t j = i + 1; j < n; ++j )
					x[ i ] -= lu[ i*n + j ]*x[ j ];
				x[ i ] /= lu[ i*n + i ];
			}
			return x;
		}

		double dot( mfem::Vector const &a, mfem::Vector const &b )
		{
			double total = 0.0;
			for ( int i = 0; i < a.Size(); ++i )
				total += static_cast<double>( a( i ) )*static_cast<double>( b( i ) );
			return total;
		}
	}

	void GradShafranovSolver::setContentRows( std::vector<std::shared_ptr<ContentRows const>> rows )
	{
		for ( auto const &r : rows )
			if ( !r )
				throw std::invalid_argument( "meq::GradShafranovSolver::setContentRows: a null species' rows" );
		contentRowsValue = std::move( rows );
		contentEntries.clear();
		contentMatrices.clear();
	}

	void GradShafranovSolver::setContentCorrection( bool on )
	{
		contentCorrectionOn = on;
	}

	ContentSource *GradShafranovSolver::contentSource() const
	{
		if ( contentRowsValue.empty() )
			return nullptr;
		auto *const content = dynamic_cast<ContentSource *>( normalisedSource );
		if ( content == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver: content rows are set and the source is not a "
			                        "meq::ContentSource, the one source that reads N_s from them" );
		if ( content->species().size() != contentRowsValue.size() )
			throw std::logic_error( "meq::GradShafranovSolver: " + std::to_string( contentRowsValue.size() )
			                        + " species' content rows for a source of "
			                        + std::to_string( content->species().size() ) );
		return content;
	}

	void GradShafranovSolver::requireContentRows( char const *caller ) const
	{
		std::string const name = std::string( "meq::GradShafranovSolver::" ) + caller;
		if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			throw std::logic_error( name + ": content rows are host work and refused under a Device: the content "
			                        "source, as the rotating one, has no device form (MANTA-EQUILIBRIUM-PLAN.md "
			                        "section 8.5.7)" );
		if ( anisotropyValue != nullptr )
			throw std::logic_error( name + ": content rows beside an anisotropy, whose law reads the same "
			                        "species and is not carried by prefactorValue's chain" );
	}

	void GradShafranovSolver::plasmaPoints( mfem::Vector const &state, std::vector<PlasmaPoint> &out ) const
	{
		countedHostRead( state, __LINE__ );
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		int const elementTotal = mesh.GetNE();
		bool const cutRule = sourceIntegrator != nullptr && sourceIntegrator->cutRuleApplies();
		std::vector<std::vector<PlasmaPoint>> perElement( static_cast<std::size_t>( elementTotal ) );
		std::exception_ptr failure;

		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elementTotal; ++e )
		{
			try
			{
				if ( !elementInPlasma( e ) )
					continue;
				std::vector<PlasmaPoint> &points = perElement[ static_cast<std::size_t>( e ) ];
				mfem::FiniteElement const &el = *potentialFes->GetFE( e );
				thread_local mfem::IsoparametricTransformation scratch;
				mesh.GetElementTransformation( e, &scratch );
				mfem::ElementTransformation &tr = scratch;
				mfem::Array<int> dofs;
				mfem::DofTransformation doftrans;
				potentialFes->GetElementDofs( e, dofs, doftrans );
				int const dof = el.GetDof();
				mfem::Vector shape( dof ), point;
				mfem::Vector elfun( dof );
				for ( int j = 0; j < dof; ++j )
					elfun( j ) = state( potentialStart + dofs[ j ] );

				if ( cutRule )
				{
					CutQuadrature< mfem::real_t > rule;
					if ( sourceIntegrator->cutElement( el, elfun, rule, e ) == CutClass::Cut )
					{
						mfem::Vector const levelSet = cutRuleField( e, elfun );
						mfem::IntegrationPoint at;
						for ( auto const &p : rule.inside )
						{
							at.Set2( p.x, p.y );
							tr.SetIntPoint( &at );
							el.CalcShape( at, shape );
							tr.Transform( at, point );
							points.push_back( { e, point( 0 ), point( 1 ), shape*levelSet,
							                    static_cast<double>( p.weight )*tr.Weight(), true } );
						}
						continue;
					}
				}

				mfem::IntegrationRule const &ir = sourceQuadratureRule( el, tr, sourceQuadratureExtra );
				for ( int i = 0; i < ir.GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = ir.IntPoint( i );
					tr.SetIntPoint( &ip );
					el.CalcShape( ip, shape );
					tr.Transform( ip, point );
					double const psi = shape*elfun + conductorPsiAtQuadrature( e, i );
					points.push_back( { e, point( 0 ), point( 1 ), psi, ip.weight*tr.Weight(), false } );
				}
			}
			catch ( ... )
			{
				MEQ_OMP( critical( meqPlasmaElementLoop ) )
				{
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}
		if ( failure )
			std::rethrow_exception( failure );
		out.clear();
		for ( auto const &points : perElement )
			out.insert( out.end(), points.begin(), points.end() );
	}

	void GradShafranovSolver::assembleContentMatrices( mfem::Vector const &state,
	                                                   std::vector<std::vector<double>> &out ) const
	{
		// Each species' Legendre moments mu_m = int q P_m e^A dV over the
		// plasma's own points, and M = Sum_m mu_m G^m (ContentRows).
		ContentSource *const content = contentSource();
		Labels const labels = labelsOf( *content );
		std::vector<PlasmaPoint> points;
		plasmaPoints( state, points );
		std::size_t const species = contentRowsValue.size();
		out.assign( species, {} );
		for ( std::size_t s = 0; s < species; ++s )
		{
			ContentRows const &rows = *contentRowsValue[ s ];
			std::size_t const count = rows.momentCount();
			std::vector<double> moments( count, 0.0 ), value( count ), slope( count );
			for ( PlasmaPoint const &p : points )
			{
				if ( !p.cut && !content->insidePlasma( p.radius, p.z, p.psi ) )
					continue;
				double const x = labels.normalised( p.psi );
				double a = 0.0, dA = 0.0, dW = 0.0;
				content->exponent( s, p.radius, p.z, x, a, dA, dW );
				double const w = p.weight*twoPi*p.radius*std::exp( a );
				rows.momentWeightsAt( x, value.data(), slope.data() );
				for ( std::size_t m = 0; m < count; ++m )
					moments[ m ] += w*value[ m ];
			}
			out[ s ] = rows.matrix( moments );
		}
	}

	std::vector<std::vector<double>> GradShafranovSolver::contentMoments(
		mfem::Vector const &state, std::vector<std::vector<double>> const &entries )
	{
		if ( contentSource() == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::contentMoments: no content rows" );
		if ( entries.size() != contentRowsValue.size() )
			throw std::invalid_argument( "meq::GradShafranovSolver::contentMoments: one set of entries a species" );
		std::vector<std::vector<double>> m;
		assembleContentMatrices( state, m );
		std::vector<std::vector<double>> out( entries.size() );
		for ( std::size_t s = 0; s < entries.size(); ++s )
		{
			std::size_t const k = contentRowsValue[ s ]->size();
			if ( entries[ s ].size() != k )
				throw std::invalid_argument( "meq::GradShafranovSolver::contentMoments: a species' entries are "
				                             "not its rows' count" );
			out[ s ].assign( k, 0.0 );
			for ( std::size_t i = 0; i < k; ++i )
				for ( std::size_t j = 0; j < k; ++j )
					out[ s ][ i ] += m[ s ][ i*k + j ]*entries[ s ][ j ];
		}
		return out;
	}

	std::vector<double> GradShafranovSolver::applyContentRows( mfem::Vector const &state,
	                                                         mfem::Vector const &direction )
	{
		if ( contentSource() == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::applyContentRows: no content rows" );
		ContentStep step;
		prepareContentStep( state, nullptr, {}, step );
		std::vector<double> out( step.size );
		for ( std::size_t k = 0; k < step.size; ++k )
			out[ k ] = dot( step.rows[ k ], direction );
		return out;
	}

	void GradShafranovSolver::refreshContent( mfem::Vector const &state )
	{
		ContentSource *const content = contentSource();
		if ( content == nullptr || contentHold )
			return;
		requireContentRows( "solve" );
		std::size_t const species = contentRowsValue.size();
		assembleContentMatrices( state, contentMatrices );
		contentEntries.assign( species, {} );
		contentStateValue.entries.assign( species, {} );
		contentStateValue.relativeMomentMiss.assign( species, 0.0 );
		for ( std::size_t s = 0; s < species; ++s )
		{
			ContentRows const &rows = *contentRowsValue[ s ];
			std::size_t const k = rows.size();
			std::vector<double> const &m = contentMatrices[ s ];
			ContentRows::solve( m, rows.rightHandSide(), contentEntries[ s ] );
			contentStateValue.entries[ s ] = contentEntries[ s ];
			double largest = 0.0, miss = 0.0;
			for ( std::size_t i = 0; i < k; ++i )
			{
				double r = -rows.rightHandSide()[ i ];
				for ( std::size_t j = 0; j < k; ++j )
					r += m[ i*k + j ]*contentEntries[ s ][ j ];
				miss = std::max( miss, std::abs( r ) );
				largest = std::max( largest, std::abs( rows.rightHandSide()[ i ] ) );
			}
			contentStateValue.relativeMomentMiss[ s ] = largest > 0.0 ? miss/largest : miss;
		}
		std::vector<std::shared_ptr<Profile const>> prefactors;
		for ( std::size_t s = 0; s < species; ++s )
			prefactors.push_back( contentRowsValue[ s ]->prefactor( contentEntries[ s ] ) );
		content->setPrefactors( std::move( prefactors ) );
		++contentStateValue.refreshes;
	}

	/*
	 * THE STEP'S PIECES at the state, labels and gauge knots in force, N as the
	 * last refresh left it:
	 *
	 *   C_k = dR/dN_k         -w ( dF/dN ell_k + dF/dN' ell_k' )/R, a column
	 *   B_j = d( M N )_j/dx   w 2 pi R e^A ( ell_j' N + ell_j N' + ell_j N A_t )/span, a covector
	 *   d( M N )_j/d psi_ax, d psi_bnd   the same integrand times dPsi/dlabel
	 *   d( M N )_j/d R_0k                2 pi R e^A ell_j N A_W R_0k phi_k( Psi )
	 *
	 * K = Sum_s 2 knots_s, species blocks in order.
	 */
	void GradShafranovSolver::prepareContentStep( mfem::Vector const &state, CardinalSpline const *gaugeBasis,
	                                              std::vector<double> const &gaugeR, ContentStep &step )
	{
		ContentSource *const content = contentSource();
		Labels const labels = labelsOf( *content );
		std::size_t const species = contentRowsValue.size();
		step.offset.assign( species + 1, 0 );
		step.momentOffset.assign( species + 1, 0 );
		for ( std::size_t s = 0; s < species; ++s )
		{
			step.offset[ s + 1 ] = step.offset[ s ] + contentRowsValue[ s ]->size();
			step.momentOffset[ s + 1 ] = step.momentOffset[ s ] + contentRowsValue[ s ]->momentCount();
		}
		std::size_t const k = step.offset.back();
		std::size_t const moments = step.momentOffset.back();
		step.size = k;
		step.matrices = contentMatrices;
		int const n = state.Size();

		auto fill = [ & ]( std::vector<mfem::Vector> &v, std::size_t count )
		{
			v.resize( count );
			for ( mfem::Vector &x : v )
			{
				x.SetSize( n );
				x = 0.0;
			}
		};
		fill( step.columns, k );
		fill( step.solved, k );
		std::vector<mfem::Vector> momentRows;
		fill( momentRows, moments );
		std::vector<mfem::Vector *> columns, rowPointers;
		for ( std::size_t i = 0; i < k; ++i )
			columns.push_back( &step.columns[ i ] );
		for ( std::size_t i = 0; i < moments; ++i )
			rowPointers.push_back( &momentRows[ i ] );

		// THE COLUMNS, dR/dN_k: dF/dN l_k + dF/dN' l_k' at each point, ungated
		// (the cut rule's inside reading), gated by the fixed rule's test.
		auto columnAt = [ this, content, labels, species, &step ]( double radius, double z, double psi, double *g )
		{
			std::fill( g, g + step.size, 0.0 );
			double const x = labels.normalised( psi );
			std::vector<std::size_t> index;
			std::vector<double> value, slope;
			for ( std::size_t s = 0; s < species; ++s )
			{
				double dN = 0.0, dNPrime = 0.0;
				content->prefactorDerivatives( s, radius, z, psi, dN, dNPrime );
				contentRowsValue[ s ]->basisAt( x, index, value, slope );
				for ( std::size_t i = 0; i < index.size(); ++i )
					g[ step.offset[ s ] + index[ i ] ] = dN*value[ i ] + dNPrime*slope[ i ];
			}
			return true;
		};
		// THE MOMENTS' ROWS, d mu_m/dx: 2 pi R e^A ( ( q P_m )' + q P_m A_t )/span,
		// scattered by addSourceColumns() as -w g/R, so g = -R times that.
		auto rowAt = [ this, content, labels, species, &step ]( double radius, double z, double psi, double *g )
		{
			std::fill( g, g + step.momentOffset.back(), 0.0 );
			double const x = labels.normalised( psi );
			for ( std::size_t s = 0; s < species; ++s )
			{
				std::size_t const count = contentRowsValue[ s ]->momentCount();
				std::vector<double> value( count ), slope( count );
				double a = 0.0, dA = 0.0, dW = 0.0;
				content->exponent( s, radius, z, x, a, dA, dW );
				double const e = twoPi*radius*std::exp( a )/labels.span();
				contentRowsValue[ s ]->momentWeightsAt( x, value.data(), slope.data() );
				for ( std::size_t m = 0; m < count; ++m )
					g[ step.momentOffset[ s ] + m ] = -radius*e*( slope[ m ] + value[ m ]*dA );
			}
			return true;
		};
		auto gatedColumn = [ content, columnAt, &step ]( double radius, double z, double psi, double *g )
		{
			if ( !content->insidePlasma( radius, z, psi ) )
			{
				std::fill( g, g + step.size, 0.0 );
				return true;
			}
			return columnAt( radius, z, psi, g );
		};
		auto gatedRow = [ content, rowAt, &step ]( double radius, double z, double psi, double *g )
		{
			if ( !content->insidePlasma( radius, z, psi ) )
			{
				std::fill( g, g + step.momentOffset.back(), 0.0 );
				return true;
			}
			return rowAt( radius, z, psi, g );
		};
		CutReading columnReading;
		columnReading.inside = columnAt;
		columnReading.outside = [ &step ]( double, double, double *g )
		{
			std::fill( g, g + step.size, 0.0 );
			return true;
		};
		CutReading rowReading;
		rowReading.inside = rowAt;
		rowReading.outside = [ &step ]( double, double, double *g )
		{
			std::fill( g, g + step.momentOffset.back(), 0.0 );
			return true;
		};
		if ( !addSourceColumns( state, k, gatedColumn, columns, nullptr, &columnReading ) )
			throw std::logic_error( "meq::GradShafranovSolver: the content source refused dF/dN" );
		if ( reactionStabilization && !addReactionFaceColumns( state, k, gatedColumn, columns ) )
			throw std::logic_error( "meq::GradShafranovSolver: the content source refused dF/dN on a face" );
		if ( !addSourceColumns( state, moments, gatedRow, rowPointers, nullptr, &rowReading ) )
			throw std::logic_error( "meq::GradShafranovSolver: the content source refused its rows" );

		// The moments' derivatives in the labels and the gauge's knots: point
		// sums, element order; the cut rule's motion is added after, to both.
		std::vector<PlasmaPoint> points;
		plasmaPoints( state, points );
		std::size_t const knots = gaugeBasis ? gaugeBasis->size() : 0;
		std::vector<double> axis( moments, 0.0 ), boundary( moments, 0.0 );
		std::vector<std::vector<double>> knot( knots, std::vector<double>( moments, 0.0 ) );
		std::vector<double> spline( knots );
		for ( PlasmaPoint const &p : points )
		{
			if ( !p.cut && !content->insidePlasma( p.radius, p.z, p.psi ) )
				continue;
			double const x = labels.normalised( p.psi );
			double const dXdAxis = -x/labels.span();
			double const dXdBoundary = ( x - 1.0 )/labels.span();
			if ( knots > 0 )
				gaugeBasis->basis( x, spline.data(), nullptr, nullptr );
			for ( std::size_t s = 0; s < species; ++s )
			{
				std::size_t const count = contentRowsValue[ s ]->momentCount();
				std::vector<double> value( count ), slope( count );
				double a = 0.0, dA = 0.0, dW = 0.0;
				content->exponent( s, p.radius, p.z, x, a, dA, dW );
				double const w = p.weight*twoPi*p.radius*std::exp( a );
				contentRowsValue[ s ]->momentWeightsAt( x, value.data(), slope.data() );
				for ( std::size_t m = 0; m < count; ++m )
				{
					std::size_t const at = step.momentOffset[ s ] + m;
					double const dX = w*( slope[ m ] + value[ m ]*dA );
					axis[ at ] += dX*dXdAxis;
					boundary[ at ] += dX*dXdBoundary;
					for ( std::size_t q = 0; q < knots; ++q )
						knot[ q ][ at ] += w*value[ m ]*dW*gaugeR[ q ]*spline[ q ];
				}
			}
		}
		addContentRuleMotion( state, step, momentRows, axis, boundary );

		// d( M N )_j = Sum_m ( G^m N )_j d mu_m: the rows, the labels' and the
		// knots' in the basis's own count.
		step.rows.resize( k );
		step.againstAxis.assign( k, 0.0 );
		step.againstBoundary.assign( k, 0.0 );
		step.againstKnot.assign( knots, std::vector<double>( k, 0.0 ) );
		for ( std::size_t s = 0; s < species; ++s )
		{
			ContentRows const &rows = *contentRowsValue[ s ];
			std::size_t const count = rows.momentCount();
			std::vector<double> const u = rows.momentColumns( contentEntries[ s ] );
			for ( std::size_t j = 0; j < rows.size(); ++j )
			{
				std::size_t const at = step.offset[ s ] + j;
				mfem::Vector &row = step.rows[ at ];
				row.SetSize( n );
				row = 0.0;
				for ( std::size_t m = 0; m < count; ++m )
				{
					std::size_t const from = step.momentOffset[ s ] + m;
					double const c = u[ j*count + m ];
					if ( c == 0.0 )
						continue;
					row.Add( c, momentRows[ from ] );
					step.againstAxis[ at ] += c*axis[ from ];
					step.againstBoundary[ at ] += c*boundary[ from ];
					for ( std::size_t q = 0; q < knots; ++q )
						step.againstKnot[ q ][ at ] += c*knot[ q ][ from ];
				}
			}
		}
	}

	void GradShafranovSolver::addContentRuleMotion( mfem::Vector const &state, ContentStep const &step,
	                                                std::vector<mfem::Vector> &momentRows,
	                                                std::vector<double> &axis, std::vector<double> &boundary ) const
	{
		if ( sourceIntegrator == nullptr || !sourceIntegrator->cutRuleApplies() )
			return;
		ContentSource *const content = contentSource();
		Labels const labels = labelsOf( *content );
		countedHostRead( state, __LINE__ );
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		for ( mfem::Vector &row : momentRows )
			countedHostReadWrite( row, __LINE__ );
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			if ( !elementInPlasma( e ) )
				continue;
			mfem::FiniteElement const &el = *potentialFes->GetFE( e );
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			mfem::Array<int> dofs;
			mfem::DofTransformation doftrans;
			potentialFes->GetElementDofs( e, dofs, doftrans );
			int const dof = el.GetDof();
			mfem::Vector elfun( dof );
			for ( int j = 0; j < dof; ++j )
				elfun( j ) = state( potentialStart + dofs[ j ] );
			CutQuadrature< mfem::real_t > rule;
			if ( sourceIntegrator->cutElement( el, elfun, rule, e, true ) != CutClass::Cut || rule.motionCount == 0 )
				continue;
			mfem::DenseMatrix alongDofs;
			double alongLabel = 0.0;
			sourceIntegrator->levelSetJacobian( el, rule, alongDofs, alongLabel );
			int const count = rule.motionCount;
			for ( std::size_t s = 0; s + 1 < step.momentOffset.size(); ++s )
			{
				std::size_t const momentCount = contentRowsValue[ s ]->momentCount();
				for ( std::size_t m = 0; m < momentCount; ++m )
				{
					std::size_t const at = step.momentOffset[ s ] + m;
					// a = R g_m, g_m = 2 pi R q P_m e^A: the motion's sum is
					// Sum w |J| a/R, the moment's own.
					CutIntegrand integrand;
					integrand.inside = [ this, content, labels, s, m, momentCount ]( double radius, double z,
					                                                                 double psi, double *gradient )
					{
						double const x = labels.normalised( psi );
						std::vector<double> value( momentCount ), slope( momentCount );
						contentRowsValue[ s ]->momentWeightsAt( x, value.data(), slope.data() );
						double a = 0.0, dA = 0.0, dW = 0.0, aR = 0.0, aZ = 0.0;
						content->exponent( s, radius, z, x, a, dA, dW );
						content->exponentSlopes( s, radius, z, x, aR, aZ );
						double const e = twoPi*std::exp( a );
						gradient[ 0 ] = e*value[ m ]*( 2.0*radius + radius*radius*aR );
						gradient[ 1 ] = e*value[ m ]*radius*radius*aZ;
						gradient[ 2 ] = e*radius*radius*( slope[ m ] + value[ m ]*dA )/labels.span();
						return e*radius*radius*value[ m ];
					};
					mfem::DenseMatrix moved;
					sourceIntegrator->ruleMotion( el, tr, elfun, rule, integrand, moved );
					double labelTotal = 0.0;
					for ( int q = 0; q < count; ++q )
						labelTotal += moved( dof, q );
					for ( int jd = 0; jd < dof; ++jd )
					{
						double entry = 0.0;
						for ( int q = 0; q < count; ++q )
							entry += moved( dof, q )*alongDofs( q, jd );
						momentRows[ at ]( potentialStart + dofs[ jd ] ) += static_cast<mfem::real_t>( entry );
					}
					// The label that cuts the element moves its edge too.
					if ( rule.levelSet == 1 )
						axis[ at ] += alongLabel*labelTotal;
					else
						boundary[ at ] += alongLabel*labelTotal;
				}
			}
		}
	}

	std::vector<double> GradShafranovSolver::contentVt( ContentStep const &step, mfem::Vector const &z ) const
	{
		// V^T z = -M^-1 ( B z ), species block by block.
		std::vector<double> out( step.size, 0.0 );
		for ( std::size_t s = 0; s + 1 < step.offset.size(); ++s )
		{
			std::size_t const first = step.offset[ s ], k = step.offset[ s + 1 ] - first;
			std::vector<double> bz( k );
			for ( std::size_t i = 0; i < k; ++i )
				bz[ i ] = dot( step.rows[ first + i ], z );
			std::vector<double> v;
			ContentRows::solve( step.matrices[ s ], bz, v );
			for ( std::size_t i = 0; i < k; ++i )
				out[ first + i ] = -v[ i ];
		}
		return out;
	}

	std::vector<double> GradShafranovSolver::contentChain( ContentStep const &step,
	                                                       std::vector<double> const &dMN ) const
	{
		// dN/dp = -M^-1 d( M N )/dp, species block by block.
		std::vector<double> out( step.size, 0.0 );
		for ( std::size_t s = 0; s + 1 < step.offset.size(); ++s )
		{
			std::size_t const first = step.offset[ s ], k = step.offset[ s + 1 ] - first;
			std::vector<double> rhs( dMN.begin() + static_cast<long>( first ),
			                         dMN.begin() + static_cast<long>( first + k ) );
			std::vector<double> v;
			ContentRows::solve( step.matrices[ s ], rhs, v );
			for ( std::size_t i = 0; i < k; ++i )
				out[ first + i ] = -v[ i ];
		}
		return out;
	}

	void GradShafranovSolver::factorContentStep( ContentStep &step ) const
	{
		std::size_t const k = step.size;
		step.lu.assign( k*k, 0.0 );
		for ( std::size_t j = 0; j < k; ++j )
		{
			std::vector<double> const column = contentVt( step, step.solved[ j ] );
			for ( std::size_t i = 0; i < k; ++i )
				step.lu[ i*k + j ] = column[ i ] + ( i == j ? 1.0 : 0.0 );
		}
		luFactor( step.lu, k, step.pivot );
	}

	void GradShafranovSolver::correctWithContent( ContentStep const &step, mfem::Vector &z,
	                                              std::vector<double> const *chain ) const
	{
		// ( J + C V^T )^-1 r = z - Y S^-1 V^T z, and its columns' chain
		// ( J + C V^T )^-1 C u = Y S^-1 u.
		countedHostReadWrite( z, __LINE__ );
		std::vector<double> u = contentVt( step, z );
		for ( double &v : u )
			v = -v;
		if ( chain )
			for ( std::size_t i = 0; i < u.size(); ++i )
				u[ i ] += ( *chain )[ i ];
		std::vector<double> const t = luSolve( step.lu, step.pivot, u );
		for ( std::size_t j = 0; j < step.size; ++j )
		{
			if ( t[ j ] == 0.0 )
				continue;
			mfem::Vector const &y = step.solved[ j ];
			for ( int i = 0; i < z.Size(); ++i )
				z( i ) += static_cast<mfem::real_t>( t[ j ]*y( i ) );
		}
	}

	void GradShafranovSolver::applyContentDerivative( mfem::Vector const &state,
	                                                  std::vector<BandProfile> const &directions,
	                                                  mfem::Vector &out )
	{
		ContentSource *const content = contentSource();
		if ( content == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::applyContentDerivative: no content rows" );
		if ( directions.size() != contentRowsValue.size() )
			throw std::invalid_argument( "meq::GradShafranovSolver::applyContentDerivative: one direction a species" );
		refreshContent( state );
		ContentStep step;
		prepareContentStep( state, nullptr, {}, step );
		out.SetSize( state.Size() );
		out = 0.0;
		for ( std::size_t s = 0; s < directions.size(); ++s )
		{
			if ( directions[ s ].x.empty() )
				continue;
			std::vector<double> const db = contentRowsValue[ s ]->moments( directions[ s ] );
			std::vector<double> dn;
			ContentRows::solve( contentMatrices[ s ], db, dn );
			for ( std::size_t i = 0; i < dn.size(); ++i )
				out.Add( dn[ i ], step.columns[ step.offset[ s ] + i ] );
		}
	}

	void GradShafranovSolver::applyPotentialDerivative( mfem::Vector const &state, LinePotentialTable const &direction,
	                                                    mfem::Vector &out )
	{
		ContentSource *const content = contentSource();
		if ( content == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::applyPotentialDerivative: no content rows" );
		refreshContent( state );
		ContentStep step;
		prepareContentStep( state, nullptr, {}, step );
		Labels const labels = labelsOf( *content );

		// The direct part: dF along the direction, N held.
		CutReading reading;
		reading.inside = [ content, &direction ]( double radius, double z, double psi, double *g )
		{
			g[ 0 ] = content->potentialDerivative( radius, z, psi, direction );
			return true;
		};
		reading.outside = []( double, double, double *g )
		{
			g[ 0 ] = 0.0;
			return true;
		};
		auto direct = [ content, &direction ]( double radius, double z, double psi, double *g )
		{
			g[ 0 ] = content->insidePlasma( radius, z, psi ) ? content->potentialDerivative( radius, z, psi, direction )
			                                                 : 0.0;
			return true;
		};
		out.SetSize( state.Size() );
		out = 0.0;
		std::vector<mfem::Vector *> one{ &out };
		if ( !addSourceColumns( state, 1, direct, one, nullptr, &reading ) )
			throw std::logic_error( "meq::GradShafranovSolver::applyPotentialDerivative: refused" );
		if ( reactionStabilization && !addReactionFaceColumns( state, 1, direct, one ) )
			throw std::logic_error( "meq::GradShafranovSolver::applyPotentialDerivative: refused on a face" );

		// N's chain: d mu_m = int q P_m e^A dA, dA = Z e ( dphi_0 - dphi )/T, and
		// d( M N )_j = Sum_m ( G^m N )_j d mu_m.
		std::vector<PlasmaPoint> points;
		plasmaPoints( state, points );
		std::vector<double> dMu( step.momentOffset.back(), 0.0 );
		for ( PlasmaPoint const &p : points )
		{
			if ( !p.cut && !content->insidePlasma( p.radius, p.z, p.psi ) )
				continue;
			double const x = labels.normalised( p.psi );
			double d0 = 0.0, d0p = 0.0, d0pp = 0.0, dp = 0.0;
			direction.midplane( x, d0, d0p, d0pp );
			dp = d0;
			if ( !direction.uniformAlongLines() )
			{
				double dPsi = 0.0, dSigma = 0.0;
				double const sigma = content->sigmaAt( p.radius, p.z, x );
				direction.at( x, sigma, dp, dPsi, dSigma );
			}
			for ( std::size_t s = 0; s < contentRowsValue.size(); ++s )
			{
				std::size_t const count = contentRowsValue[ s ]->momentCount();
				std::vector<double> value( count ), slope( count );
				double a = 0.0, dA = 0.0, dW = 0.0;
				content->exponent( s, p.radius, p.z, x, a, dA, dW );
				double const temperature = ( *content->species()[ s ].temperature )( x );
				double const shift = content->species()[ s ].charge*elementaryCharge*( d0 - dp )/temperature;
				double const w = p.weight*twoPi*p.radius*std::exp( a )*shift;
				contentRowsValue[ s ]->momentWeightsAt( x, value.data(), slope.data() );
				for ( std::size_t m = 0; m < count; ++m )
					dMu[ step.momentOffset[ s ] + m ] += w*value[ m ];
			}
		}
		std::vector<double> dMN( step.size, 0.0 );
		for ( std::size_t s = 0; s < contentRowsValue.size(); ++s )
		{
			ContentRows const &rows = *contentRowsValue[ s ];
			std::size_t const count = rows.momentCount();
			std::vector<double> const u = rows.momentColumns( contentEntries[ s ] );
			for ( std::size_t j = 0; j < rows.size(); ++j )
				for ( std::size_t m = 0; m < count; ++m )
					dMN[ step.offset[ s ] + j ] += u[ j*count + m ]*dMu[ step.momentOffset[ s ] + m ];
		}
		std::vector<double> const dn = contentChain( step, dMN );
		for ( std::size_t i = 0; i < dn.size(); ++i )
			out.Add( dn[ i ], step.columns[ i ] );
	}
}
