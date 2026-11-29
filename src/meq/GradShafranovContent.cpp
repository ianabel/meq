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

#include "InverseBandField.hpp"
#include "PointLocator.hpp"
#include "Threading.hpp"

#include <algorithm>
#include <chrono>
#include <functional>
#include <mutex>
#include <cstdint>
#include <cstring>
#include <unordered_map>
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
					throw std::runtime_error( "meq::GradShafranovSolver: the content rows' correction I + V^T J^-1 C "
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

		/// A point's index by its exact ( R, z ).
		struct PointIndex
		{
			struct Hash
			{
				std::size_t operator()( std::pair<double, double> const &k ) const noexcept
				{
					std::uint64_t a = 0, b = 0;
					std::memcpy( &a, &k.first, sizeof a );
					std::memcpy( &b, &k.second, sizeof b );
					return static_cast<std::size_t>( a*0x9E3779B97F4A7C15ULL ^ ( b + ( a << 6 ) + ( a >> 2 ) ) );
				}
			};
			std::unordered_map<std::pair<double, double>, std::size_t, Hash> map;
			static constexpr std::size_t outside = static_cast<std::size_t>( -1 );
			/// The point's place in the tangent's table; outside for a point
			/// beyond the plasma, whose s no source term reads.
			std::size_t find( double radius, double z ) const
			{
				auto const at = map.find( { radius, z } );
				if ( at == map.end() )
					throw std::logic_error( "meq::GradShafranovSolver: a source point the plasma's rule did not "
					                        "list; the band's tangent was read only at the rule's points" );
				return at->second;
			}
		};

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

	void GradShafranovSolver::setContentBand( std::shared_ptr<ContentBand> band )
	{
		contentBandValue = std::move( band );
	}

	void GradShafranovSolver::setContentBordered( bool on )
	{
		contentBorderedChoice = on;
	}

	bool GradShafranovSolver::contentIsBordered() const
	{
		return contentBorderedChoice || contentBandValue != nullptr;
	}

	void GradShafranovSolver::setContentEntries( std::vector<std::vector<double>> entries )
	{
		contentEntries = std::move( entries );
	}

	/*
	 * THE TEMPORARY INNER SOLVE (setContentBand()): the band on the iterate's
	 * psi~, at the labels and N in force, installed as the source's line map,
	 * and the plasma's points primed for the residual's repeated reads.
	 */
	void GradShafranovSolver::resolveContentBand( mfem::Vector const &state )
	{
		ContentSource *const content = contentSource();
		auto const start = std::chrono::steady_clock::now();
		std::shared_ptr<mfem::GridFunction> const continuous = iterateContinuousPotential( state );
		BandFlux const inner = inverseBandFlux( *continuous, conductorField() );
		BandFlux flux = [ continuous, inner ]( std::vector<double> const &radius, std::vector<double> const &z,
		                                       std::vector<double> &psi, std::vector<double> &dR,
		                                       std::vector<double> &dZ )
		{
			inner( radius, z, psi, dR, dZ );
		};
		std::size_t const stepsBefore = contentBandValue->newtonSteps();
		std::shared_ptr<ContentBand::Solved const> const solved =
			contentBandValue->resolve( content->normalisation(), content->boundaryNormalisation(), flux, *content );
		content->setLineMap( std::shared_ptr<LineCoordinateMap const>( solved, solved->lines.get() ) );
		std::vector<PlasmaPoint> points;
		plasmaPoints( state, points );
		std::vector<double> radius, z;
		radius.reserve( points.size() );
		z.reserve( points.size() );
		for ( PlasmaPoint const &p : points )
			if ( p.cut || content->insidePlasma( p.radius, p.z, p.psi ) )
			{
				radius.push_back( p.radius );
				z.push_back( p.z );
			}
		solved->lines->prime( radius, z );
		++contentStateValue.bandSolves;
		contentStateValue.bandNewtonSteps += contentBandValue->newtonSteps() - stepsBefore;
		contentStateValue.bandSeconds += std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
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

	int GradShafranovSolver::contentMomentOrder() const
	{
		std::size_t degree = 0;
		for ( auto const &rows : contentRowsValue )
			degree = std::max( degree, rows->momentCount() - 1 );
		return contentMomentRuleOrder( potentialFes->GetMaxElementOrder(), static_cast<int>( degree ) );
	}

	void GradShafranovSolver::plasmaPoints( mfem::Vector const &state, std::vector<PlasmaPoint> &out ) const
	{
		plasmaPointsAt( state, out, -1 );
	}

	void GradShafranovSolver::momentPoints( mfem::Vector const &state, std::vector<PlasmaPoint> &out ) const
	{
		plasmaPointsAt( state, out, contentMomentOrder() );
	}

	void GradShafranovSolver::plasmaPointsAt( mfem::Vector const &state, std::vector<PlasmaPoint> &out,
	                                          int order ) const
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

				mfem::IntegrationRule const &ir = order < 0
					? sourceQuadratureRule( el, tr, sourceQuadratureExtra )
					: mfem::IntRules.Get( el.GetGeomType(), std::min( contentMomentRuleCap, order + tr.OrderW() ) );
				for ( int i = 0; i < ir.GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = ir.IntPoint( i );
					tr.SetIntPoint( &ip );
					el.CalcShape( ip, shape );
					tr.Transform( ip, point );
					double const psi = shape*elfun + ( order < 0 ? conductorPsiAtQuadrature( e, i )
					                                             : conductorPsi( point( 0 ), point( 1 ) ) );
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
		momentPoints( state, points );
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
		auto install = [ & ]()
		{
			std::vector<std::shared_ptr<Profile const>> prefactors;
			for ( std::size_t s = 0; s < species; ++s )
				prefactors.push_back( contentRowsValue[ s ]->prefactor( contentEntries[ s ] ) );
			content->setPrefactors( std::move( prefactors ) );
		};
		auto explicitSolve = [ & ]()
		{
			assembleContentMatrices( state, contentMatrices );
			contentEntries.assign( species, {} );
			for ( std::size_t s = 0; s < species; ++s )
				ContentRows::solve( contentMatrices[ s ], contentRowsValue[ s ]->rightHandSide(), contentEntries[ s ] );
		};

		if ( contentIsBordered() )
		{
			/*
			 * N IN THE BORDER: its entries are the Newton's, and the rows are
			 * residuals. Seeded once, where none are held, by the rows'
			 * explicit solve -- s read at the midplane where no band is
			 * solved yet -- which is a start, as a warm start is.
			 */
			bool seeded = contentEntries.size() == species;
			for ( std::size_t s = 0; seeded && s < species; ++s )
				seeded = contentEntries[ s ].size() == contentRowsValue[ s ]->size();
			if ( !seeded )
			{
				if ( contentBandValue && !contentBandValue->last() )
					content->setLineMap( std::make_shared<MidplaneLineMap const>() );
				explicitSolve();
			}
			install();
			if ( contentBandValue )
				resolveContentBand( state );
			assembleContentMatrices( state, contentMatrices );
		}
		else
			explicitSolve();

		if ( !contentIsBordered() )
			install();
		std::size_t total = 0;
		for ( std::size_t s = 0; s < species; ++s )
			total += contentRowsValue[ s ]->size();
		contentRowResidual.assign( total, 0.0 );
		contentConstraintValue.assign( contentIsBordered() ? total : 0, 0.0 );
		contentStateValue.entries.assign( species, {} );
		contentStateValue.relativeMomentMiss.assign( species, 0.0 );
		std::size_t first = 0;
		for ( std::size_t s = 0; s < species; ++s )
		{
			ContentRows const &rows = *contentRowsValue[ s ];
			std::size_t const k = rows.size();
			std::vector<double> const &m = contentMatrices[ s ];
			contentStateValue.entries[ s ] = contentEntries[ s ];
			double largest = 0.0, miss = 0.0;
			for ( std::size_t i = 0; i < k; ++i )
				largest = std::max( largest, std::abs( rows.rightHandSide()[ i ] ) );
			for ( std::size_t i = 0; i < k; ++i )
			{
				double r = -rows.rightHandSide()[ i ];
				for ( std::size_t j = 0; j < k; ++j )
					r += m[ i*k + j ]*contentEntries[ s ][ j ];
				contentRowResidual[ first + i ] = r;
				if ( contentIsBordered() )
					contentConstraintValue[ first + i ] = largest > 0.0 ? r/largest : r;
				miss = std::max( miss, std::abs( r ) );
			}
			contentStateValue.relativeMomentMiss[ s ] = largest > 0.0 ? miss/largest : miss;
			first += k;
		}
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
		// Under a following tau, the face term's share: tau reads dF/dpsi, so
		// the column reads d( dF/dpsi )/dN_k = d( dF/dpsi )/dN l_k
		// + .../dN' l_k' + .../dN'' l_k'', exact from the source; the inside
		// value where the face term reads the cut rule, which gates it.
		if ( reactionStabilization && !addReactionFaceColumns( state, k, contentFaceColumns( step.offset ), columns ) )
			throw std::logic_error( "meq::GradShafranovSolver: the content source refused dF/dN on a face" );
		// The rows on the moments' own rule (contentMomentRuleOrder()): the cut
		// elements through addSourceColumns()'s cut reading, as the moments
		// read them, and the fixed rule's elements on the moments' rule here,
		// scattered as addSourceColumns() scatters, -w g/R on each shape.
		auto noFixed = [ &step ]( double, double, double, double *g )
		{
			std::fill( g, g + step.momentOffset.back(), 0.0 );
			return true;
		};
		if ( !addSourceColumns( state, moments, noFixed, rowPointers, nullptr, &rowReading ) )
			throw std::logic_error( "meq::GradShafranovSolver: the content source refused its rows" );
		{
			std::vector<PlasmaPoint> fixedPoints;
			momentPoints( state, fixedPoints );
			mfem::Mesh &mesh = *potentialFes->GetMesh();
			int const potentialStart = blockOffsets[ 1 ];
			int const order = contentMomentOrder();
			std::vector<double> g( moments );
			int previous = -1;
			mfem::Array<int> dofs;
			mfem::IsoparametricTransformation tr;
			mfem::Vector shape;
			mfem::IntegrationRule const *ir = nullptr;
			int pointInElement = 0;
			for ( PlasmaPoint const &pt : fixedPoints )
			{
				if ( pt.cut )
					continue;
				mfem::FiniteElement const &el = *potentialFes->GetFE( pt.element );
				if ( pt.element != previous )
				{
					previous = pt.element;
					mesh.GetElementTransformation( pt.element, &tr );
					mfem::DofTransformation doftrans;
					potentialFes->GetElementDofs( pt.element, dofs, doftrans );
					shape.SetSize( el.GetDof() );
					ir = &mfem::IntRules.Get( el.GetGeomType(), std::min( contentMomentRuleCap, order + tr.OrderW() ) );
					pointInElement = 0;
				}
				el.CalcShape( ir->IntPoint( pointInElement++ ), shape );
				if ( !gatedRow( pt.radius, pt.z, pt.psi, g.data() ) )
					throw std::logic_error( "meq::GradShafranovSolver: the content source refused its rows" );
				for ( std::size_t m = 0; m < moments; ++m )
				{
					if ( g[ m ] == 0.0 )
						continue;
					double const factor = -pt.weight*g[ m ]/pt.radius;
					mfem::Vector &row = momentRows[ m ];
					for ( int j = 0; j < dofs.Size(); ++j )
						row( potentialStart + dofs[ j ] ) += static_cast<mfem::real_t>( factor*shape( j ) );
				}
			}
		}

		// The moments' derivatives in the labels and the gauge's knots: point
		// sums on the moments' rule, element order; the cut rule's motion is
		// added after, to both.
		std::vector<PlasmaPoint> points;
		momentPoints( state, points );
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

		// THE BORDERED FORM: A, the rows' N-block, M per species at fixed s;
		// with a band, s's chain through everything.
		if ( contentIsBordered() )
		{
			step.bordered = true;
			step.fullMatrix.assign( k*k, 0.0 );
			for ( std::size_t s = 0; s < species; ++s )
			{
				std::size_t const first = step.offset[ s ], size = step.offset[ s + 1 ] - first;
				for ( std::size_t i = 0; i < size; ++i )
					for ( std::size_t j = 0; j < size; ++j )
						step.fullMatrix[ ( first + i )*k + first + j ] = contentMatrices[ s ][ i*size + j ];
			}
			if ( contentBandValue )
				prepareContentBandStep( state, gaugeBasis, gaugeR, step );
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

	/*
	 * THE CONTENT ROWS' COLUMNS' FACE TERM under a reaction-following tau:
	 * at a face point, d( dF/dpsi )/dN_k for every basis entry k, species
	 * block by block at @a offset -- the source's exact derivatives of
	 * dF/dpsi in N, N' and N'' against l_k, l_k' and l_k''. Gated by the
	 * support where the cut rule does not apply; where it does, the face
	 * term gates by the rule's classification and reads the inside value
	 * (addReactionFaceColumns()).
	 */
	std::function<bool( double, double, double, double * )> GradShafranovSolver::contentFaceColumns(
		std::vector<std::size_t> const &offset ) const
	{
		ContentSource *const content = contentSource();
		Labels const labels = labelsOf( *content );
		bool const faceCut = sourceIntegrator != nullptr && sourceIntegrator->cutRuleApplies();
		std::size_t const species = contentRowsValue.size();
		return [ this, content, labels, faceCut, species, offset ]( double radius, double z, double psi, double *g )
		{
			std::fill( g, g + offset.back(), 0.0 );
			if ( !faceCut && !content->insidePlasma( radius, z, psi ) )
				return true;
			double const x = labels.normalised( psi );
			std::vector<double> slope;
			content->prefactorDerivativesOfDFdPsi( radius, z, psi, slope );
			std::vector<std::size_t> index;
			std::vector<double> value, prime, curvature;
			for ( std::size_t s = 0; s < species; ++s )
			{
				contentRowsValue[ s ]->basisAt( x, index, value, prime, &curvature );
				for ( std::size_t i = 0; i < index.size(); ++i )
					g[ offset[ s ] + index[ i ] ] = slope[ 3*s ]*value[ i ] + slope[ 3*s + 1 ]*prime[ i ]
					                                + slope[ 3*s + 2 ]*curvature[ i ];
			}
			return true;
		};
	}

	void GradShafranovSolver::applyContentDerivative( mfem::Vector const &state,
	                                                  std::vector<BandProfile> const &directions,
	                                                  mfem::Vector &out )
	{
		if ( contentSource() == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::applyContentDerivative: no content rows" );
		if ( directions.size() != contentRowsValue.size() )
			throw std::invalid_argument( "meq::GradShafranovSolver::applyContentDerivative: one direction a species" );
		ContentDirection direction;
		direction.contents = directions;
		applyContentDirection( state, direction, out );
	}

	void GradShafranovSolver::applyPotentialDerivative( mfem::Vector const &state, LinePotentialTable const &direction,
	                                                    mfem::Vector &out )
	{
		if ( contentSource() == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::applyPotentialDerivative: no content rows" );
		ContentDirection along;
		along.potential = &direction;
		applyContentDirection( state, along, out );
	}

	void GradShafranovSolver::refreshContentAt( mfem::Vector const &state )
	{
		if ( contentSource() != nullptr )
			refreshContent( state );
	}

	std::vector<double> GradShafranovSolver::contentParameterChain( mfem::Vector const &state,
	                                                                ContentStep const &step,
	                                                                ContentDirection const &direction )
	{
		ContentSource *const content = contentSource();
		Labels const labels = labelsOf( *content );
		std::size_t const species = contentRowsValue.size();
		std::vector<double> dN( step.size, 0.0 );

		// The contents: b is linear in them, dN = M^-1 db.
		if ( !direction.contents.empty() )
		{
			if ( direction.contents.size() != species )
				throw std::invalid_argument( "meq::GradShafranovSolver: a content direction is one a species" );
			for ( std::size_t s = 0; s < species; ++s )
			{
				if ( direction.contents[ s ].x.empty() )
					continue;
				std::vector<double> const db = contentRowsValue[ s ]->moments( direction.contents[ s ] );
				std::vector<double> dn;
				ContentRows::solve( step.matrices[ s ], db, dn );
				for ( std::size_t i = 0; i < dn.size(); ++i )
					dN[ step.offset[ s ] + i ] += dn[ i ];
			}
		}

		// phi and the tables move M through e^A: d mu_m = int q P_m e^A dA,
		// dA = Z e ( dphi_0 - dphi )/T + Sum_e dA/dT_e dT_e, and
		// d( M N )_j = Sum_m ( G^m N )_j d mu_m, on the moments' rule.
		std::vector<std::size_t> const offsets = tableEntryOffsets( direction.tables );
		if ( direction.tableDirection.size() != offsets.back() )
			throw std::invalid_argument( "meq::GradShafranovSolver: the tables' direction is not their entries' count" );
		bool const tablesMove = std::any_of( direction.tableDirection.begin(), direction.tableDirection.end(),
		                                     []( double d ) { return d != 0.0; } );
		LinePotentialTable const *const phi = direction.potential;
		if ( phi == nullptr && !tablesMove )
			return dN;
		std::vector<PlasmaPoint> points;
		momentPoints( state, points );
		std::vector<double> dMu( step.momentOffset.back(), 0.0 );
		std::vector<TableDerivative> local;
		for ( PlasmaPoint const &p : points )
		{
			if ( !p.cut && !content->insidePlasma( p.radius, p.z, p.psi ) )
				continue;
			double const x = labels.normalised( p.psi );
			double d0 = 0.0, dp = 0.0;
			if ( phi != nullptr )
			{
				double d0p = 0.0, d0pp = 0.0;
				phi->midplane( x, d0, d0p, d0pp );
				dp = d0;
				if ( !phi->uniformAlongLines() )
				{
					double dPsi = 0.0, dSigma = 0.0;
					phi->at( x, content->sigmaAt( p.radius, p.z, x ), dp, dPsi, dSigma );
				}
			}
			for ( std::size_t s = 0; s < species; ++s )
			{
				std::size_t const count = contentRowsValue[ s ]->momentCount();
				std::vector<double> value( count ), slope( count );
				double a = 0.0, dA = 0.0, dW = 0.0;
				content->exponent( s, p.radius, p.z, x, a, dA, dW );
				double change = 0.0;
				if ( phi != nullptr )
				{
					double const temperature = ( *content->species()[ s ].temperature )( x );
					change += content->species()[ s ].charge*elementaryCharge*( d0 - dp )/temperature;
				}
				if ( tablesMove )
				{
					content->exponentTableDerivatives( s, p.radius, p.z, x, direction.tables, local );
					for ( TableDerivative const &one : local )
						change += one.value*direction.tableDirection[ offsets[ one.table ] + one.entry ];
				}
				if ( change == 0.0 )
					continue;
				double const w = p.weight*twoPi*p.radius*std::exp( a )*change;
				contentRowsValue[ s ]->momentWeightsAt( x, value.data(), slope.data() );
				for ( std::size_t m = 0; m < count; ++m )
					dMu[ step.momentOffset[ s ] + m ] += w*value[ m ];
			}
		}
		std::vector<double> dMN( step.size, 0.0 );
		for ( std::size_t s = 0; s < species; ++s )
		{
			ContentRows const &rows = *contentRowsValue[ s ];
			std::size_t const count = rows.momentCount();
			std::vector<double> const u = rows.momentColumns( contentEntries[ s ] );
			for ( std::size_t j = 0; j < rows.size(); ++j )
				for ( std::size_t m = 0; m < count; ++m )
					dMN[ step.offset[ s ] + j ] += u[ j*count + m ]*dMu[ step.momentOffset[ s ] + m ];
		}
		std::vector<double> const chain = contentChain( step, dMN );
		for ( std::size_t i = 0; i < dN.size(); ++i )
			dN[ i ] += chain[ i ];
		return dN;
	}

	void GradShafranovSolver::applyContentDirection( mfem::Vector const &state, ContentDirection const &direction,
	                                                 mfem::Vector &out )
	{
		ContentSource *const content = contentSource();
		if ( content == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::applyContentDirection: no content rows" );
		std::shared_ptr<ContentStep const> const step = contentStepAt( state );
		out.SetSize( state.Size() );
		out = 0.0;
		std::vector<mfem::Vector *> one{ &out };

		// phi's direct part, N held: the domain term on the residual's rule,
		// a cut element's inside points on the cut rule, and the following
		// tau's face share from d( dF/dpsi ).
		if ( LinePotentialTable const *const phi = direction.potential )
		{
			CutReading reading;
			reading.inside = [ content, phi ]( double radius, double z, double psi, double *g )
			{
				g[ 0 ] = content->potentialDerivative( radius, z, psi, *phi );
				return true;
			};
			reading.outside = []( double, double, double *g )
			{
				g[ 0 ] = 0.0;
				return true;
			};
			auto gated = [ content, phi ]( double radius, double z, double psi, double *g )
			{
				g[ 0 ] = content->insidePlasma( radius, z, psi ) ? content->potentialDerivative( radius, z, psi, *phi )
				                                                 : 0.0;
				return true;
			};
			if ( !addSourceColumns( state, 1, gated, one, nullptr, &reading ) )
				throw std::logic_error( "meq::GradShafranovSolver::applyContentDirection: phi's columns refused" );
			if ( reactionStabilization )
			{
				bool const faceCut = sourceIntegrator != nullptr && sourceIntegrator->cutRuleApplies();
				auto face = [ content, phi, faceCut ]( double radius, double z, double psi, double *g )
				{
					g[ 0 ] = faceCut || content->insidePlasma( radius, z, psi )
					         ? content->potentialDerivativeOfDFdPsi( radius, z, psi, *phi ) : 0.0;
					return true;
				};
				if ( !addReactionFaceColumns( state, 1, face, one ) )
					throw std::logic_error( "meq::GradShafranovSolver::applyContentDirection: phi's face term "
					                        "refused" );
			}
		}

		// The tables' direct part, N held: dR/dT's own columns.
		if ( !direction.tables.empty() )
		{
			requireTableDerivative( "applyContentDirection" );
			std::vector<std::size_t> const offsets = tableEntryOffsets( direction.tables );
			if ( direction.tableDirection.size() != offsets.back() )
				throw std::invalid_argument( "meq::GradShafranovSolver::applyContentDirection: the tables' "
				                             "direction is not their entries' count" );
			if ( !addTableColumns( state, direction.tables, offsets, { direction.tableDirection }, one ) )
				throw std::logic_error( "meq::GradShafranovSolver::applyContentDirection: the source refused its "
				                        "table derivatives" );
		}

		// N's chain, C dN.
		std::vector<double> const dN = contentParameterChain( state, *step, direction );
		for ( std::size_t i = 0; i < dN.size(); ++i )
			if ( dN[ i ] != 0.0 )
				out.Add( dN[ i ], step->columns[ i ] );
	}

	std::vector<double> GradShafranovSolver::contentEntriesDirection( mfem::Vector const &state,
	                                                                  mfem::Vector const &dx, double dAxis,
	                                                                  double dBoundary,
	                                                                  std::vector<double> const &dKnots,
	                                                                  ContentDirection const &direction )
	{
		if ( contentSource() == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::contentEntriesDirection: no content rows" );
		if ( dx.Size() != state.Size() )
			throw std::invalid_argument( "meq::GradShafranovSolver::contentEntriesDirection: the state direction is "
			                             "not state-sized" );
		std::shared_ptr<ContentStep const> const step = contentStepAt( state );
		// V^T dx = -M^-1 B dx, and the borders' -M^-1 d( M N )/dp.
		std::vector<double> out = contentVt( *step, dx );
		std::vector<double> dMN( step->size, 0.0 );
		for ( std::size_t j = 0; j < step->size; ++j )
			dMN[ j ] = step->againstAxis[ j ]*dAxis + step->againstBoundary[ j ]*dBoundary;
		if ( !dKnots.empty() )
		{
			if ( dKnots.size() != step->againstKnot.size() )
				throw std::invalid_argument( "meq::GradShafranovSolver::contentEntriesDirection: "
				                             + std::to_string( dKnots.size() ) + " gauge knots' motion, where the "
				                             "solve has " + std::to_string( step->againstKnot.size() ) );
			for ( std::size_t q = 0; q < dKnots.size(); ++q )
				for ( std::size_t j = 0; j < step->size; ++j )
					dMN[ j ] += step->againstKnot[ q ][ j ]*dKnots[ q ];
		}
		std::vector<double> const chain = contentChain( *step, dMN );
		std::vector<double> const parameters = contentParameterChain( state, *step, direction );
		for ( std::size_t i = 0; i < out.size(); ++i )
			out[ i ] += chain[ i ] + parameters[ i ];
		return out;
	}

	std::vector<std::shared_ptr<SplineProfile const>> GradShafranovSolver::contentPrefactorProfiles(
		std::vector<double> const &entries ) const
	{
		std::vector<std::shared_ptr<SplineProfile const>> out;
		std::size_t first = 0;
		for ( auto const &rows : contentRowsValue )
		{
			if ( first + rows->size() > entries.size() )
				throw std::invalid_argument( "meq::GradShafranovSolver::contentPrefactorProfiles: too few entries" );
			out.push_back( rows->prefactor( std::vector<double>( entries.begin() + static_cast<long>( first ),
			                                                     entries.begin() + static_cast<long>( first + rows->size() ) ) ) );
			first += rows->size();
		}
		if ( first != entries.size() )
			throw std::invalid_argument( "meq::GradShafranovSolver::contentPrefactorProfiles: too many entries" );
		return out;
	}

	GradShafranovSolver::SourceMotion GradShafranovSolver::inputSourceMotion(
		ContentDirection const &direction, std::vector<double> const &contentEntries ) const
	{
		if ( !reactionStabilization )
			return {};
		bool const faceCut = sourceIntegrator != nullptr && sourceIntegrator->cutRuleApplies();
		Source const *const source = nonlinearSource;
		ContentSource const *const content = contentSource();
		std::vector<std::size_t> const offsets = tableEntryOffsets( direction.tables );
		if ( direction.tableDirection.size() != offsets.back() )
			throw std::invalid_argument( "meq::GradShafranovSolver::inputSourceMotion: the tables' direction is not "
			                             "their entries' count" );
		bool const contentMoves = std::any_of( contentEntries.begin(), contentEntries.end(),
		                                       []( double d ) { return d != 0.0; } );
		if ( ( contentMoves || direction.potential ) && content == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::inputSourceMotion: N and phi are a content "
			                        "source's, and this solver has none" );
		std::vector<std::shared_ptr<SplineProfile const>> const dN =
			contentMoves ? contentPrefactorProfiles( contentEntries ) : std::vector<std::shared_ptr<SplineProfile const>>{};
		std::vector<SplineProfile const *> const tables = direction.tables;
		std::vector<double> const tableDirection = direction.tableDirection;
		LinePotentialTable const *const phi = direction.potential;
		return [ source, content, faceCut, offsets, tables, tableDirection, phi, dN ]( double radius, double z,
		                                                                               double psi )
		{
			double out = 0.0;
			if ( !tables.empty() )
			{
				thread_local std::vector<TableDerivative> local;
				bool const answered = faceCut
					? source->tableDerivativesOfDFdPsiInsidePlasma( radius, z, psi, tables, local )
					: source->tableDerivativesOfDFdPsi( radius, z, psi, tables, local );
				if ( !answered )
					throw std::logic_error( "meq::GradShafranovSolver::inputSourceMotion: the source gives no "
					                        "Source::tableDerivativesOfDFdPsi()" );
				for ( TableDerivative const &one : local )
					out += one.value*tableDirection[ offsets[ one.table ] + one.entry ];
			}
			// N and phi: the inside value where the cut rule applies, gated
			// by the support where it does not.
			if ( ( phi == nullptr && dN.empty() ) || ( !faceCut && !content->insidePlasma( radius, z, psi ) ) )
				return out;
			if ( phi != nullptr )
				out += content->potentialDerivativeOfDFdPsi( radius, z, psi, *phi );
			if ( !dN.empty() )
			{
				double const span = content->normalisation() - content->boundaryNormalisation();
				double const x = ( psi - content->boundaryNormalisation() )/span;
				thread_local std::vector<double> slope;
				content->prefactorDerivativesOfDFdPsi( radius, z, psi, slope );
				for ( std::size_t s = 0; s < dN.size(); ++s )
					out += slope[ 3*s ]*( *dN[ s ] )( x ) + slope[ 3*s + 1 ]*dN[ s ]->prime( x )
					       + slope[ 3*s + 2 ]*dN[ s ]->doublePrime( x );
			}
			return out;
		};
	}

	/*
	 * s's CHAIN, at the band the last residual solved (setContentBand()).
	 * Each direction of the band's data -- psi~ at each flux node, F's motion
	 * at its source nodes with each N entry, each label and gauge knot, the
	 * levels with the labels -- moves s at every plasma point through the
	 * band's tangent (BandLineCoordinates::PointTangent), and s moves F by
	 * dF/ds and each moment by dA/ds. So:
	 *   U_f, the flux directions' residual columns, and P their rows' values;
	 *   E += the N directions' columns, and A += their rows' values;
	 *   each border's s-column, and its rows' values into against*.
	 */
	void GradShafranovSolver::prepareContentBandStep( mfem::Vector const &state, CardinalSpline const *gaugeBasis,
	                                                  std::vector<double> const &gaugeR, ContentStep &step )
	{
		// A following tau's face term reads d( dF/dpsi ) along every column,
		// and s's chain here gives dF/ds alone: refused, by name, until the
		// inner band's work resumes (TODO, MC-7's inner band solve).
		if ( reactionStabilization )
			throw std::logic_error( "meq::GradShafranovSolver: the inner band's s-chain under a reaction-following "
			                        "tau reads d( dF/dpsi )/ds, which the content source does not give yet: the "
			                        "inner band solve is work in progress (TODO, MC-7)" );
		auto const start = std::chrono::steady_clock::now();
		ContentSource *const content = contentSource();
		Labels const labels = labelsOf( *content );
		std::shared_ptr<ContentBand::Solved const> const solved = contentBandValue->last();
		if ( !solved )
			throw std::logic_error( "meq::GradShafranovSolver: no band solved at this state" );
		InverseBandSolution const &band = solved->solution;
		BandLineCoordinates const &lines = *solved->lines;
		std::size_t const species = contentRowsValue.size();
		std::size_t const k = step.size;
		std::size_t const knots = gaugeBasis ? gaugeBasis->size() : 0;
		int const n = state.Size();
		double const alpha = contentBandValue->alpha();

		step.at = state;
		// The points, their dF/ds and each species' dA/ds; under a following
		// tau the faces' points too, which its term and the reconstruction's
		// tau read F's s at.
		std::vector<PlasmaPoint> points;
		plasmaPoints( state, points );
		std::vector<double> radius, z;
		PointIndex index;
		std::vector<std::size_t> pointAt( points.size(), PointIndex::outside );
		for ( std::size_t p = 0; p < points.size(); ++p )
		{
			PlasmaPoint const &pt = points[ p ];
			if ( !pt.cut && !content->insidePlasma( pt.radius, pt.z, pt.psi ) )
			{
				index.map.emplace( std::make_pair( pt.radius, pt.z ), PointIndex::outside );
				continue;
			}
			pointAt[ p ] = radius.size();
			index.map.emplace( std::make_pair( pt.radius, pt.z ), radius.size() );
			radius.push_back( pt.radius );
			z.push_back( pt.z );
		}
		bool const following = reactionStabilization != nullptr;
		if ( following )
		{
			// A face point beyond the plasma whose s the map cannot read is
			// one no face term reads F at; one inside it must be read.
			std::mutex lock;
			std::exception_ptr failure;
			auto record = [ & ]( double r, double zz, double psi, double *g )
			{
				g[ 0 ] = 0.0;
				std::lock_guard<std::mutex> const held( lock );
				if ( index.map.count( std::make_pair( r, zz ) ) )
					return true;
				double psiBand = 0.0, sigma = 0.0;
				try
				{
					lines.coordinates( r, zz, psiBand, sigma );
				}
				catch ( std::domain_error const & )
				{
					if ( content->insidePlasma( r, zz, psi ) && !failure )
						failure = std::current_exception();
					index.map.emplace( std::make_pair( r, zz ), PointIndex::outside );
					return true;
				}
				index.map.emplace( std::make_pair( r, zz ), radius.size() );
				radius.push_back( r );
				z.push_back( zz );
				return true;
			};
			mfem::Vector scratch( n );
			scratch = 0.0;
			std::vector<mfem::Vector *> one{ &scratch };
			if ( !addReactionFaceColumns( state, 1, record, one ) )
				throw std::logic_error( "meq::GradShafranovSolver: the face term refused its points" );
			if ( failure )
				std::rethrow_exception( failure );
			// The faces' s read from the table too.
			solved->lines->prime( radius, z );
		}
		BandLineCoordinates::PointTangent const tangent( lines, radius, z );

		// The source nodes' readings at their own s.
		std::vector<std::size_t> const fluxNodes = inverseBandFluxNodes( band );
		std::vector<std::size_t> const sourceNodes = inverseBandSourceNodes( band );
		std::size_t const ns = band.sigmaAxis.size();
		std::vector<ContentSource::HalfArcReading> reading( sourceNodes.size() );
		std::vector<double> nodeX( sourceNodes.size() );
		for ( std::size_t m = 0; m < sourceNodes.size(); ++m )
		{
			std::size_t const node = sourceNodes[ m ];
			double const psi = band.psiAxis.nodes[ node/ns ];
			double const sigma = band.sigmaAxis.nodes[ node%ns ];
			double sigma0 = 0.0, slope = 0.0;
			lines.midplane( psi, sigma0, slope );
			double const sHalf = sigma >= sigma0 ? ( sigma - sigma0 )/( 1.0 - sigma0 ) : ( sigma - sigma0 )/( 1.0 + sigma0 );
			content->readAtHalfArc( band.radius[ node ], band.z[ node ], psi, sHalf, reading[ m ] );
			nodeX[ m ] = labels.normalised( psi );
		}
		step.fluxR.clear();
		step.fluxZ.clear();
		for ( std::size_t node : fluxNodes )
		{
			step.fluxR.push_back( band.radius[ node ] );
			step.fluxZ.push_back( band.z[ node ] );
		}
		{
			int const count = static_cast<int>( fluxNodes.size() );
			mfem::Vector positions( 2*count );
			for ( int i = 0; i < count; ++i )
			{
				positions( i ) = step.fluxR[ static_cast<std::size_t>( i ) ];
				positions( count + i ) = step.fluxZ[ static_cast<std::size_t>( i ) ];
			}
			step.fluxLocator = std::make_shared<PointLocator>( *potentialFes->GetMesh() );
			step.fluxLocator->locate( positions );
			for ( int i = 0; i < count; ++i )
				if ( step.fluxLocator->codes()[ i ] == 2 )
					throw std::runtime_error( "meq::GradShafranovSolver: the band's flux node ( "
					                          + std::to_string( step.fluxR[ static_cast<std::size_t>( i ) ] ) + ", "
					                          + std::to_string( step.fluxZ[ static_cast<std::size_t>( i ) ] )
					                          + " ) is off the mesh" );
		}

		// The directions: flux nodes, N entries, axis, boundary, knots.
		std::size_t const nf = fluxNodes.size();
		std::size_t const directions = nf + k + 2 + knots;
		std::size_t const nOffset = nf, axisAt = nf + k, boundaryAt = axisAt + 1, knotAt = boundaryAt + 1;
		std::vector<std::vector<double>> ds( directions );
		{
			BandDataDirection d;
			d.flux.assign( nf, 0.0 );
			d.source.assign( sourceNodes.size(), 0.0 );
			for ( std::size_t c = 0; c < nf; ++c )
			{
				d.flux[ c ] = 1.0;
				ds[ c ] = tangent.apply( d );
				d.flux[ c ] = 0.0;
			}
			std::vector<std::size_t> basisIndex;
			std::vector<double> value, slope;
			for ( std::size_t s = 0; s < species; ++s )
			{
				std::size_t const size = contentRowsValue[ s ]->size();
				std::vector<std::vector<double>> sourceOf( size, std::vector<double>( sourceNodes.size(), 0.0 ) );
				for ( std::size_t m = 0; m < sourceNodes.size(); ++m )
				{
					contentRowsValue[ s ]->basisAt( nodeX[ m ], basisIndex, value, slope );
					for ( std::size_t i = 0; i < basisIndex.size(); ++i )
						sourceOf[ basisIndex[ i ] ][ m ] = reading[ m ].dFdN[ s ]*value[ i ]
						                                  + reading[ m ].dFdNPrime[ s ]*slope[ i ];
				}
				for ( std::size_t j = 0; j < size; ++j )
				{
					BandDataDirection e;
					e.flux.assign( nf, 0.0 );
					e.source = sourceOf[ j ];
					ds[ nOffset + step.offset[ s ] + j ] = tangent.apply( e );
				}
			}
			BandDataDirection axis, boundary;
			axis.flux.assign( nf, 0.0 );
			boundary.flux.assign( nf, 0.0 );
			for ( std::size_t m = 0; m < sourceNodes.size(); ++m )
			{
				axis.source.push_back( reading[ m ].dFdAxis );
				boundary.source.push_back( reading[ m ].dFdBoundary );
			}
			axis.psiInner = 1.0 - alpha;
			axis.psiOuter = alpha;
			boundary.psiInner = alpha;
			boundary.psiOuter = 1.0 - alpha;
			ds[ axisAt ] = tangent.apply( axis );
			ds[ boundaryAt ] = tangent.apply( boundary );
			std::vector<double> phi( knots ), phiPrime( knots );
			std::vector<BandDataDirection> knotDirection( knots );
			for ( std::size_t q = 0; q < knots; ++q )
				knotDirection[ q ].flux.assign( nf, 0.0 );
			for ( std::size_t m = 0; m < sourceNodes.size() && knots > 0; ++m )
			{
				gaugeBasis->basis( nodeX[ m ], phi.data(), phiPrime.data(), nullptr );
				for ( std::size_t q = 0; q < knots; ++q )
					knotDirection[ q ].source.push_back( ( reading[ m ].dFdW*phi[ q ] + reading[ m ].dFdWPrime*phiPrime[ q ] )
					                                     *gaugeR[ q ] );
			}
			for ( std::size_t q = 0; q < knots; ++q )
				ds[ knotAt + q ] = tangent.apply( knotDirection[ q ] );
		}

		// The residual's columns: dF/ds ds at each point, the inside form on
		// the cut rule, gated on the fixed rule.
		std::vector<mfem::Vector> columns( directions );
		std::vector<mfem::Vector *> pointers;
		for ( mfem::Vector &c : columns )
		{
			c.SetSize( n );
			c = 0.0;
			pointers.push_back( &c );
		}
		auto columnAt = [ & ]( double r, double zz, double psi, double *g )
		{
			std::size_t const p = index.find( r, zz );
			if ( p == PointIndex::outside )
			{
				std::fill( g, g + directions, 0.0 );
				return true;
			}
			double const dFds = content->halfArcDerivative( r, zz, psi );
			for ( std::size_t c = 0; c < directions; ++c )
				g[ c ] = dFds*ds[ c ][ p ];
			return true;
		};
		auto gated = [ & ]( double r, double zz, double psi, double *g )
		{
			if ( !content->insidePlasma( r, zz, psi ) )
			{
				std::fill( g, g + directions, 0.0 );
				return true;
			}
			return columnAt( r, zz, psi, g );
		};
		CutReading reading2;
		reading2.inside = columnAt;
		reading2.outside = [ directions ]( double, double, double *g )
		{
			std::fill( g, g + directions, 0.0 );
			return true;
		};
		if ( !addSourceColumns( state, directions, gated, pointers, nullptr, &reading2 ) )
			throw std::logic_error( "meq::GradShafranovSolver: the content source refused dF/ds" );
		if ( following && !addReactionFaceColumns( state, directions, gated, pointers ) )
			throw std::logic_error( "meq::GradShafranovSolver: the content source refused dF/ds on a face" );

		// The moments' motion: d mu_m = Sum w 2 pi R q P_m e^A dA/ds ds, then
		// the rows' d( M N )_j = Sum_m ( G^m N )_j d mu_m.
		std::vector<std::vector<double>> dMN( directions, std::vector<double>( k, 0.0 ) );
		for ( std::size_t s = 0; s < species; ++s )
		{
			ContentRows const &rows = *contentRowsValue[ s ];
			std::size_t const count = rows.momentCount();
			std::vector<double> value( count ), slope( count );
			std::vector<std::vector<double>> dMu( directions, std::vector<double>( count, 0.0 ) );
			for ( std::size_t p = 0; p < points.size(); ++p )
			{
				PlasmaPoint const &pt = points[ p ];
				if ( !pt.cut && !content->insidePlasma( pt.radius, pt.z, pt.psi ) )
					continue;
				double const x = labels.normalised( pt.psi );
				double a = 0.0, dA = 0.0, dW = 0.0;
				content->exponent( s, pt.radius, pt.z, x, a, dA, dW );
				double const dAds = content->exponentHalfArcSlope( s, pt.radius, pt.z, x );
				if ( dAds == 0.0 )
					continue;
				double const w = pt.weight*twoPi*pt.radius*std::exp( a )*dAds;
				rows.momentWeightsAt( x, value.data(), slope.data() );
				for ( std::size_t c = 0; c < directions; ++c )
				{
					double const wc = w*ds[ c ][ pointAt[ p ] ];
					if ( wc == 0.0 )
						continue;
					for ( std::size_t m = 0; m < count; ++m )
						dMu[ c ][ m ] += wc*value[ m ];
				}
			}
			std::vector<double> const u = rows.momentColumns( contentEntries[ s ] );
			for ( std::size_t c = 0; c < directions; ++c )
				for ( std::size_t j = 0; j < rows.size(); ++j )
					for ( std::size_t m = 0; m < count; ++m )
						dMN[ c ][ step.offset[ s ] + j ] += u[ j*count + m ]*dMu[ c ][ m ];
		}

		// Into the step.
		step.fluxColumns.assign( columns.begin(), columns.begin() + static_cast<long>( nf ) );
		step.fluxSolved.assign( nf, mfem::Vector( n ) );
		step.fluxRows.assign( dMN.begin(), dMN.begin() + static_cast<long>( nf ) );
		for ( std::size_t j = 0; j < k; ++j )
		{
			step.columns[ j ] += columns[ nOffset + j ];
			for ( std::size_t i = 0; i < k; ++i )
				step.fullMatrix[ i*k + j ] += dMN[ nOffset + j ][ i ];
		}
		step.axisS = columns[ axisAt ];
		step.boundaryS = columns[ boundaryAt ];
		step.axisSSolved.SetSize( n );
		step.boundarySSolved.SetSize( n );
		for ( std::size_t i = 0; i < k; ++i )
		{
			step.againstAxis[ i ] += dMN[ axisAt ][ i ];
			step.againstBoundary[ i ] += dMN[ boundaryAt ][ i ];
		}
		step.knotS.assign( columns.begin() + static_cast<long>( knotAt ), columns.end() );
		step.knotSSolved.assign( knots, mfem::Vector( n ) );
		for ( std::size_t q = 0; q < knots; ++q )
			for ( std::size_t i = 0; i < k; ++i )
				step.againstKnot[ q ][ i ] += dMN[ knotAt + q ][ i ];
		/*
		 * UNDER A FOLLOWING tau, psi~ MOVES WITH tau, and tau with F: at a
		 * fixed state, each unknown's motion of F -- dF/ds ds along each band
		 * direction, and an N entry's or a border's own dF/dp beside it --
		 * moves psi~ at the flux nodes through the reconstruction's tangent.
		 */
		step.tauFlux.clear();
		step.tauN.clear();
		step.tauKnot.clear();
		step.tauAxis.clear();
		step.tauBoundary.clear();
		if ( following )
		{
			bool const faceCut = sourceIntegrator != nullptr && sourceIntegrator->cutRuleApplies();
			mfem::Vector zero( n );
			zero = 0.0;
			// F's motion along direction c at ( R, z, psi ), plus @a own.
			auto motionOf = [ &, faceCut ]( std::size_t c, std::function<double( double, double, double )> own )
			{
				return SourceMotion( [ &, c, own, faceCut ]( double r, double zz, double psi )
				{
					if ( !faceCut && !content->insidePlasma( r, zz, psi ) )
						return 0.0;
					std::size_t const at = index.find( r, zz );
					double out = at == PointIndex::outside ? 0.0
					                                       : content->halfArcDerivative( r, zz, psi )*ds[ c ][ at ];
					if ( own )
						out += own( r, zz, psi );
					return out;
				} );
			};
			for ( std::size_t c = 0; c < nf; ++c )
				step.tauFlux.push_back( contentFluxFunctional( step, zero, motionOf( c, nullptr ) ) );
			for ( std::size_t sp = 0; sp < species; ++sp )
				for ( std::size_t j = 0; j < contentRowsValue[ sp ]->size(); ++j )
				{
					auto own = [ this, content, labels, sp, j ]( double r, double zz, double psi )
					{
						double dN = 0.0, dNPrime = 0.0;
						content->prefactorDerivatives( sp, r, zz, psi, dN, dNPrime );
						std::vector<std::size_t> at;
						std::vector<double> value, slope;
						contentRowsValue[ sp ]->basisAt( labels.normalised( psi ), at, value, slope );
						for ( std::size_t i = 0; i < at.size(); ++i )
							if ( at[ i ] == j )
								return dN*value[ i ] + dNPrime*slope[ i ];
						return 0.0;
					};
					step.tauN.push_back( contentFluxFunctional( step, zero,
					                                            motionOf( nOffset + step.offset[ sp ] + j, own ) ) );
				}
			auto labelOwn = [ content, faceCut ]( bool axis )
			{
				return [ content, faceCut, axis ]( double r, double zz, double psi )
				{
					double dFdAxis = 0.0, dFdBoundary = 0.0;
					if ( faceCut )
						content->normalisationDerivativesInsidePlasma( r, zz, psi, dFdAxis, dFdBoundary );
					else
						content->normalisationDerivatives( r, zz, psi, dFdAxis, dFdBoundary );
					return axis ? dFdAxis : dFdBoundary;
				};
			};
			step.tauAxis = contentFluxFunctional( step, zero, motionOf( axisAt, labelOwn( true ) ) );
			step.tauBoundary = contentFluxFunctional( step, zero, motionOf( boundaryAt, labelOwn( false ) ) );
			for ( std::size_t q = 0; q < knots; ++q )
			{
				double const weight = gaugeR[ q ];
				auto own = [ content, faceCut, gaugeBasis, q, weight, labels ]( double r, double zz, double psi )
				{
					double dFdW = 0.0, dFdWPrime = 0.0;
					if ( faceCut )
						content->crossingDerivativesInsidePlasma( r, zz, psi, dFdW, dFdWPrime );
					else
						content->crossingDerivatives( r, zz, psi, dFdW, dFdWPrime );
					if ( dFdW == 0.0 && dFdWPrime == 0.0 )
						return 0.0;
					thread_local std::vector<double> phi, phiPrime;
					phi.resize( gaugeBasis->size() );
					phiPrime.resize( gaugeBasis->size() );
					gaugeBasis->basis( labels.normalised( psi ), phi.data(), phiPrime.data(), nullptr );
					return ( dFdW*phi[ q ] + dFdWPrime*phiPrime[ q ] )*weight;
				};
				step.tauKnot.push_back( contentFluxFunctional( step, zero, motionOf( knotAt + q, own ) ) );
			}
		}
		contentStateValue.tangentColumns = directions;
		contentStateValue.tangentSeconds += std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
	}

	std::vector<double> GradShafranovSolver::contentFluxFunctional( ContentStep const &step,
	                                                                mfem::Vector const &direction,
	                                                                SourceMotion const &motion )
	{
		std::shared_ptr<mfem::GridFunction> const continuous = continuousPotentialDirection( direction, motion,
		                                                                                     step.at );
		mfem::Vector values;
		step.fluxLocator->interpolate( *continuous, values );
		values.HostRead();
		std::vector<double> psi( static_cast<std::size_t>( values.Size() ) );
		for ( int i = 0; i < values.Size(); ++i )
			psi[ static_cast<std::size_t>( i ) ] = values( i );
		return psi;
	}

	void GradShafranovSolver::factorBorderedStep( ContentStep &step )
	{
		auto const start = std::chrono::steady_clock::now();
		std::size_t const k = step.size, nf = step.fluxColumns.size(), size = nf + k;
		step.small.assign( size*size, 0.0 );
		auto rowsDot = [ & ]( mfem::Vector const &v, std::vector<double> &out )
		{
			out.resize( k );
			for ( std::size_t j = 0; j < k; ++j )
				out[ j ] = dot( step.rows[ j ], v );
		};
		std::vector<double> b;
		for ( std::size_t c = 0; c < size; ++c )
		{
			mfem::Vector const &y = c < nf ? step.fluxSolved[ c ] : step.solved[ c - nf ];
			if ( nf > 0 )
			{
				std::vector<double> const f = contentFluxFunctional( step, y );
				// Under a following tau, psi~'s motion with tau's along the
				// unknown itself: f's own ( T_f ) and n's ( T_N ).
				std::vector<double> const *tau = nullptr;
				if ( !step.tauFlux.empty() )
					tau = c < nf ? &step.tauFlux[ c ] : &step.tauN[ c - nf ];
				for ( std::size_t i = 0; i < nf; ++i )
					step.small[ i*size + c ] = f[ i ] + ( i == c ? 1.0 : 0.0 ) - ( tau ? ( *tau )[ i ] : 0.0 );
			}
			rowsDot( y, b );
			for ( std::size_t j = 0; j < k; ++j )
			{
				double const coupling = c < nf ? step.fluxRows[ c ][ j ] : step.fullMatrix[ j*k + c - nf ];
				step.small[ ( nf + j )*size + c ] = coupling - b[ j ];
			}
		}
		luFactor( step.small, size, step.smallPivot );
		if ( nf > 0 )
			contentStateValue.tangentSeconds +=
				std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
	}

	void GradShafranovSolver::correctBordered( ContentStep const &step, mfem::Vector &z, std::vector<double> const &g,
	                                           std::vector<double> &n, std::vector<double> const *tau )
	{
		std::size_t const k = step.size, nf = step.fluxColumns.size(), size = nf + k;
		countedHostReadWrite( z, __LINE__ );
		std::vector<double> rhs( size, 0.0 );
		if ( nf > 0 )
		{
			std::vector<double> const f = contentFluxFunctional( step, z );
			for ( std::size_t i = 0; i < nf; ++i )
				rhs[ i ] = f[ i ] + ( tau != nullptr && !tau->empty() ? ( *tau )[ i ] : 0.0 );
		}
		for ( std::size_t j = 0; j < k; ++j )
			rhs[ nf + j ] = ( g.empty() ? 0.0 : g[ j ] ) - dot( step.rows[ j ], z );
		std::vector<double> const t = luSolve( step.small, step.smallPivot, rhs );
		for ( std::size_t c = 0; c < size; ++c )
		{
			if ( t[ c ] == 0.0 )
				continue;
			mfem::Vector const &y = c < nf ? step.fluxSolved[ c ] : step.solved[ c - nf ];
			for ( int i = 0; i < z.Size(); ++i )
				z( i ) -= static_cast<mfem::real_t>( t[ c ]*y( i ) );
		}
		n.assign( t.begin() + static_cast<long>( nf ), t.end() );
	}

	void GradShafranovSolver::luFactorDense( std::vector<double> &a, std::size_t n, std::vector<std::size_t> &pivot )
	{
		luFactor( a, n, pivot );
	}

	std::vector<double> GradShafranovSolver::luSolveDense( std::vector<double> const &lu,
	                                                       std::vector<std::size_t> const &pivot,
	                                                       std::vector<double> const &b )
	{
		return luSolve( lu, pivot, b );
	}
}
