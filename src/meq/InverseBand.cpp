#include "InverseBand.hpp"

#include <algorithm>
#include <array>
#include <cstdlib> // PROBE
#include <cstdio> // PROBE
#include <chrono>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include <Eigen/Dense>

#ifdef _OPENMP
#include <omp.h>
#include <time.h>
#endif

namespace meq
{
	namespace
	{
		constexpr double pi = 3.14159265358979323846;

		// The CGL node j of n + 1 on [ -1, 1 ], ascending, exactly symmetric.
		double lobattoNode( std::size_t j, std::size_t n )
		{
			return std::sin( pi*( 2.0*static_cast<double>( j ) - static_cast<double>( n ) )
			                 /( 2.0*static_cast<double>( n ) ) );
		}

		// The barycentric weight of node j: ( -1 )^j, halved at the ends.
		double lobattoWeight( std::size_t j, std::size_t n )
		{
			double const sign = ( j % 2 == 0 ) ? 1.0 : -1.0;
			return ( j == 0 || j == n ) ? 0.5*sign : sign;
		}

		using Clock = std::chrono::steady_clock;

		double secondsSince( Clock::time_point start )
		{
			return std::chrono::duration<double>( Clock::now() - start ).count();
		}

		/// The process's CPU seconds so far, every thread's.
		double cpuNow()
		{
			timespec now{};
			if ( clock_gettime( CLOCK_PROCESS_CPUTIME_ID, &now ) != 0 )
				return 0.0;
			return static_cast<double>( now.tv_sec ) + 1.0e-9*static_cast<double>( now.tv_nsec );
		}

		enum class NodeKind
		{
			Interior,
			Edge,
			End,
			InterfaceLeft,       ///< X continuous across the interface
			/// X_sigma continuous across it, on an edge as inside: the edge's
			/// two polynomials meet C^1, so its node there is off the contour
			/// by the sigma interpolant's own error. Held on the contour with
			/// only | X_sigma | continuous, they would meet at that error's
			/// angle (1.9e-6 rad at 33 nodes a domain), a corner the psi
			/// polynomial cannot hold: the edge's X_psipsi there grows with
			/// the psi count (MEASUREMENTS.md M-690).
			InterfaceRight,
			/// The plane of symmetry, an upper half's first node: Z = 0 and
			/// R_sigma = 0, what the two interface rows are for a line that is
			/// its own image, on an edge as inside for the same reason.
			Midplane
		};

		NodeKind kindOf( std::size_t i, std::size_t j, std::size_t np, std::size_t ns, bool periodic,
		                 std::vector<std::size_t> const &interfaces, bool fromMidplane = false )
		{
			if ( fromMidplane && j == 0 )
				return NodeKind::Midplane;
			if ( !periodic && ( j == 0 || j + 1 == ns ) )
				return NodeKind::End;
			bool const edge = i == 0 || i + 1 == np;
			for ( std::size_t left : interfaces )
			{
				if ( j == left )
					return NodeKind::InterfaceLeft;
				if ( j == left + 1 )
					return NodeKind::InterfaceRight;
			}
			if ( edge )
				return NodeKind::Edge;
			return NodeKind::Interior;
		}

		/// An axis in the working precision.
		template <typename T>
		struct WorkingAxis
		{
			std::vector<double> nodes;
			std::vector<T> derivative;
			std::vector<std::size_t> interfaces;
			bool fromMidplane = false;
			/// Each derivative row's nonzero span [ first, last ): its own
			/// domain's nodes, on a sigma axis of several. The sums and the
			/// Jacobian's entries run over it alone, half the work on two
			/// domains; what they skip is a sum of zeros.
			std::vector<std::size_t> first, last;
			std::size_t size() const { return nodes.size(); }
		};

		template <typename T>
		WorkingAxis<T> working( BandAxis const &axis )
		{
			WorkingAxis<T> out;
			out.nodes = axis.nodes;
			out.derivative.assign( axis.derivative.begin(), axis.derivative.end() );
			out.interfaces = axis.interfaces;
			out.fromMidplane = axis.fromMidplane;
			std::size_t const n = axis.nodes.size();
			out.first.assign( n, 0 );
			out.last.assign( n, 0 );
			for ( std::size_t i = 0; i < n; ++i )
			{
				std::size_t lo = n, hi = 0;
				for ( std::size_t j = 0; j < n; ++j )
					if ( axis.derivative[ i*n + j ] != 0.0 )
					{
						lo = std::min( lo, j );
						hi = j + 1;
					}
				out.first[ i ] = lo < hi ? lo : 0;
				out.last[ i ] = hi;
			}
			return out;
		}

		/// The threads the band's own loops and a caller's LU take: the
		/// option's, or the OpenMP budget the process was given.
		std::size_t bandThreads( InverseBandOptions const &options )
		{
			if ( options.threads > 0 )
				return options.threads;
#ifdef _OPENMP
			return static_cast<std::size_t>( std::max( omp_get_max_threads(), 1 ) );
#else
			return 1;
#endif
		}

		template <typename T>
		using Matrix = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;

		/*
		 * A FUNCTIONAL OF THE NODAL VALUES THAT ONE NODE'S DERIVED QUANTITIES
		 * DEPEND ON LINEARLY: c_Rs dR_sigma + c_Zs dZ_sigma + c_Rp dR_psi +
		 * c_Zp dZ_psi + c_R dR + c_Z dZ, all at node ( a, b ). Added into a
		 * Jacobian row with weight w, the sigma derivatives spread along the
		 * node's psi line and the psi derivatives along its sigma line.
		 */
		template <typename T>
		struct Local
		{
			T rs = 0, zs = 0, rp = 0, zp = 0, r = 0, z = 0;
		};

		// The Jacobian is ROW-MAJOR, 2 N x 2 N: every write of a row lands in
		// that row's own 2 N entries.
		template <typename T, typename Matrix>
		void addLocal( Matrix &jacobian, std::size_t row, std::size_t a, std::size_t b, T w,
		               Local<T> const &c, WorkingAxis<T> const &psiAxis,
		               WorkingAxis<T> const &sigmaAxis )
		{
			std::size_t const np = psiAxis.size();
			std::size_t const ns = sigmaAxis.size();
			std::size_t const n = np*ns;
			std::size_t const node = a*ns + b;
			T *const r = jacobian.data() + row*2*n;
			T *const zRow = r + n;
			r[ node ] += w*c.r;
			zRow[ node ] += w*c.z;
			if ( c.rs != T( 0 ) || c.zs != T( 0 ) )
			{
				T const *const d = sigmaAxis.derivative.data() + b*ns;
				T const wr = w*c.rs, wz = w*c.zs;
				for ( std::size_t l = sigmaAxis.first[ b ]; l < sigmaAxis.last[ b ]; ++l )
				{
					r[ a*ns + l ] += wr*d[ l ];
					zRow[ a*ns + l ] += wz*d[ l ];
				}
			}
			if ( c.rp != T( 0 ) || c.zp != T( 0 ) )
			{
				T const *const d = psiAxis.derivative.data() + a*np;
				T const wr = w*c.rp, wz = w*c.zp;
				for ( std::size_t k = psiAxis.first[ a ]; k < psiAxis.last[ a ]; ++k )
				{
					r[ k*ns + b ] += wr*d[ k ];
					zRow[ k*ns + b ] += wz*d[ k ];
				}
			}
		}

		/*
		 * THE RESIDUAL, AND ITS JACOBIAN WHERE ASKED, AT ( radius, z ), in the
		 * working precision T. The callbacks are double.
		 */
		template <typename T, typename Matrix>
		void evaluate( InverseBandProblem const &problem, WorkingAxis<T> const &psiAxis,
		               WorkingAxis<T> const &sigmaAxis, bool periodic,
		               std::vector<T> const &radius, std::vector<T> const &z,
		               std::vector<T> &residual, Matrix *jacobian, std::size_t threads,
		               InverseBandTimings *timings = nullptr )
		{
			std::size_t const np = psiAxis.size();
			std::size_t const ns = sigmaAxis.size();
			std::size_t const n = np*ns;
			Clock::time_point const start = Clock::now();
			double const startCpu = cpuNow();
			double callbacks = 0.0, callbacksCpu = 0.0;

			// The first derivatives at every node.
			std::vector<T> rp( n, T( 0 ) ), zp( n, T( 0 ) ), rs( n, T( 0 ) ), zs( n, T( 0 ) );
			for ( std::size_t i = 0; i < np; ++i )
				for ( std::size_t j = 0; j < ns; ++j )
				{
					T sumRp = 0, sumZp = 0, sumRs = 0, sumZs = 0;
					for ( std::size_t k = 0; k < np; ++k )
					{
						T const d = psiAxis.derivative[ i*np + k ];
						sumRp += d*radius[ k*ns + j ];
						sumZp += d*z[ k*ns + j ];
					}
					for ( std::size_t l = sigmaAxis.first[ j ]; l < sigmaAxis.last[ j ]; ++l )
					{
						T const d = sigmaAxis.derivative[ j*ns + l ];
						sumRs += d*radius[ i*ns + l ];
						sumZs += d*z[ i*ns + l ];
					}
					rp[ i*ns + j ] = sumRp;
					zp[ i*ns + j ] = sumZp;
					rs[ i*ns + j ] = sumRs;
					zs[ i*ns + j ] = sumZs;
				}

			// D, the two fluxes of the divergence, and the arc length's square.
			std::vector<T> jac( n ), a( n ), b( n ), q( n );
			for ( std::size_t m = 0; m < n; ++m )
			{
				jac[ m ] = rp[ m ]*zs[ m ] - rs[ m ]*zp[ m ];
				T const rd = radius[ m ]*jac[ m ];
				q[ m ] = rs[ m ]*rs[ m ] + zs[ m ]*zs[ m ];
				a[ m ] = q[ m ]/rd;
				b[ m ] = ( rs[ m ]*rp[ m ] + zs[ m ]*zp[ m ] )/rd;
			}

			// The nodes each callback is asked about, and each node's place
			// in its callback's batch.
			std::vector<std::size_t> interior, onFlux, slot( n, 0 );
			for ( std::size_t i = 0; i < np; ++i )
				for ( std::size_t j = 0; j < ns; ++j )
				{
					NodeKind const kind = kindOf( i, j, np, ns, periodic, sigmaAxis.interfaces, sigmaAxis.fromMidplane );
					if ( kind == NodeKind::Interior )
					{
						slot[ i*ns + j ] = interior.size();
						interior.push_back( i*ns + j );
					}
					else if ( kind == NodeKind::Edge || kind == NodeKind::End )
					{
						slot[ i*ns + j ] = onFlux.size();
						onFlux.push_back( i*ns + j );
					}
				}

			// UNDER A LAW the fluxes carry 1 - Delta, asked at every node at the
			// map's own B; tension is one without, and changes no bit.
			std::vector<T> tension( n, T( 1 ) ), field;
			BandLawValues law;
			if ( problem.law )
			{
				std::vector<double> lawPsi( n ), lawSigma( n ), lawR( n ), lawZ( n ), lawField( n );
				field.resize( n );
				for ( std::size_t m = 0; m < n; ++m )
				{
					field[ m ] = std::sqrt( q[ m ] )/( radius[ m ]*std::abs( jac[ m ] ) );
					lawPsi[ m ] = psiAxis.nodes[ m/ns ];
					lawSigma[ m ] = sigmaAxis.nodes[ m%ns ];
					lawR[ m ] = static_cast<double>( radius[ m ] );
					lawZ[ m ] = static_cast<double>( z[ m ] );
					lawField[ m ] = static_cast<double>( field[ m ] );
				}
				Clock::time_point const call = Clock::now();
				double const callCpu = cpuNow();
				problem.law( lawPsi, lawSigma, lawR, lawZ, lawField, law );
				double const spent = secondsSince( call ), spentCpu = cpuNow() - callCpu;
				callbacks += spent;
				callbacksCpu += spentCpu;
				if ( timings )
				{
					timings->source += spent;
					timings->sourceCpu += spentCpu;
				}
				for ( std::size_t m = 0; m < n; ++m )
				{
					tension[ m ] = T( law.tension[ m ] );
					a[ m ] *= tension[ m ];
					b[ m ] *= tension[ m ];
				}
			}
			// Adds @a by dG for a G of ( R, z, B ) at node m, whose slopes are
			// @a byR, @a byZ and @a byB: B = | X_s |/( R | D | ) is the map's.
			auto const addPlace = [ & ]( Local<T> &c, std::size_t m, T by, double byR, double byZ, double byB )
			{
				T const along = by*T( byB )*field[ m ];
				c.r += by*T( byR ) - along/radius[ m ];
				c.z += by*T( byZ );
				c.rs += along*( rs[ m ]/q[ m ] + zp[ m ]/jac[ m ] );
				c.zs += along*( zs[ m ]/q[ m ] - rp[ m ]/jac[ m ] );
				c.rp -= along*zs[ m ]/jac[ m ];
				c.zp += along*rs[ m ]/jac[ m ];
			};

			std::vector<double> sourcePsi, sourceSigma, sourceR, sourceZ, value, dFdR, dFdZ;
			if ( problem.law )
				for ( std::size_t m : interior )
				{
					value.push_back( law.source[ m ] );
					dFdR.push_back( law.sourceByRadius[ m ] );
					dFdZ.push_back( law.sourceByZ[ m ] );
				}
			else
				for ( std::size_t m : interior )
				{
					sourcePsi.push_back( psiAxis.nodes[ m/ns ] );
					sourceSigma.push_back( sigmaAxis.nodes[ m%ns ] );
					sourceR.push_back( static_cast<double>( radius[ m ] ) );
					sourceZ.push_back( static_cast<double>( z[ m ] ) );
				}
			if ( !interior.empty() && !problem.law )
			{
				Clock::time_point const call = Clock::now();
				double const callCpu = cpuNow();
				problem.source( sourcePsi, sourceSigma, sourceR, sourceZ, value, dFdR, dFdZ );
				double const spent = secondsSince( call ), spentCpu = cpuNow() - callCpu;
				callbacks += spent;
				callbacksCpu += spentCpu;
				if ( timings )
				{
					timings->source += spent;
					timings->sourceCpu += spentCpu;
				}
			}

			std::vector<double> fluxR, fluxZ, psi, psiR, psiZ;
			for ( std::size_t m : onFlux )
			{
				fluxR.push_back( static_cast<double>( radius[ m ] ) );
				fluxZ.push_back( static_cast<double>( z[ m ] ) );
			}
			if ( !onFlux.empty() )
			{
				Clock::time_point const call = Clock::now();
				double const callCpu = cpuNow();
				problem.flux( fluxR, fluxZ, psi, psiR, psiZ );
				double const spent = secondsSince( call ), spentCpu = cpuNow() - callCpu;
				callbacks += spent;
				callbacksCpu += spentCpu;
				if ( timings )
				{
					timings->flux += spent;
					timings->fluxCpu += spentCpu;
				}
			}
			Clock::time_point const rows = Clock::now();
			double const rowsCpu = cpuNow();
			if ( timings )
			{
				timings->residual += std::chrono::duration<double>( rows - start ).count() - callbacks;
				timings->residualCpu += rowsCpu - startCpu - callbacksCpu;
			}

			residual.assign( 2*n, T( 0 ) );
			// Each row is zeroed by the thread that assembles it, below: a
			// band matrix's resize leaves its entries unset (BandAlignedAllocator).
			if ( jacobian )
				jacobian->resize( 4*n*n );
			auto entry = [ & ]( std::size_t row, std::size_t col ) -> T &
			{
				return ( *jacobian )[ row*2*n + col ];
			};

			// The arc length's condition, wherever a node's second equation is it.
			auto angleRow = [ & ]( std::size_t i, std::size_t j )
			{
				std::size_t const row = n + i*ns + j;
				T sum = 0;
				for ( std::size_t l = sigmaAxis.first[ j ]; l < sigmaAxis.last[ j ]; ++l )
					sum += sigmaAxis.derivative[ j*ns + l ]*q[ i*ns + l ];
				residual[ row ] = sum;
				if ( !jacobian )
					return;
				for ( std::size_t l = sigmaAxis.first[ j ]; l < sigmaAxis.last[ j ]; ++l )
				{
					Local<T> c;
					c.rs = T( 2 )*rs[ i*ns + l ];
					c.zs = T( 2 )*zs[ i*ns + l ];
					addLocal( *jacobian, row, i, l, sigmaAxis.derivative[ j*ns + l ], c, psiAxis, sigmaAxis );
				}
			};

			// The inverse Grad-Shafranov equation at interior node ( i, j ).
			auto equilibriumRow = [ & ]( std::size_t i, std::size_t j )
			{
				std::size_t const sourceIndex = slot[ i*ns + j ];
				std::size_t const row = i*ns + j;
				std::size_t const node = row;
				T divergence = 0;
				for ( std::size_t k = 0; k < np; ++k )
					divergence += psiAxis.derivative[ i*np + k ]*a[ k*ns + j ];
				for ( std::size_t l = sigmaAxis.first[ j ]; l < sigmaAxis.last[ j ]; ++l )
					divergence -= sigmaAxis.derivative[ j*ns + l ]*b[ i*ns + l ];
				T const r = radius[ node ];
				T const d = jac[ node ];
				T const g = r/d;
				residual[ row ] = g*divergence + T( value[ sourceIndex ] );
				if ( jacobian )
				{
					// d( psi-flux ) along the node's psi line.
					for ( std::size_t k = 0; k < np; ++k )
					{
						std::size_t const m = k*ns + j;
						T const rdm = radius[ m ]*jac[ m ];
						Local<T> c;
						c.rs = T( 2 )*tension[ m ]*rs[ m ]/rdm + a[ m ]*zp[ m ]/jac[ m ];
						c.zs = T( 2 )*tension[ m ]*zs[ m ]/rdm - a[ m ]*rp[ m ]/jac[ m ];
						c.rp = -a[ m ]*zs[ m ]/jac[ m ];
						c.zp = a[ m ]*rs[ m ]/jac[ m ];
						c.r = -a[ m ]/radius[ m ];
						if ( problem.law )
							addPlace( c, m, a[ m ]/tension[ m ], law.tensionByRadius[ m ], law.tensionByZ[ m ], law.tensionByField[ m ] );
						addLocal( *jacobian, row, k, j, g*psiAxis.derivative[ i*np + k ], c, psiAxis, sigmaAxis );
					}
					// -d( sigma-flux ) along its sigma line.
					for ( std::size_t l = sigmaAxis.first[ j ]; l < sigmaAxis.last[ j ]; ++l )
					{
						std::size_t const m = i*ns + l;
						T const rdm = radius[ m ]*jac[ m ];
						Local<T> c;
						c.rs = tension[ m ]*rp[ m ]/rdm + b[ m ]*zp[ m ]/jac[ m ];
						c.zs = tension[ m ]*zp[ m ]/rdm - b[ m ]*rp[ m ]/jac[ m ];
						c.rp = tension[ m ]*rs[ m ]/rdm - b[ m ]*zs[ m ]/jac[ m ];
						c.zp = tension[ m ]*zs[ m ]/rdm + b[ m ]*rs[ m ]/jac[ m ];
						c.r = -b[ m ]/radius[ m ];
						if ( problem.law )
							addPlace( c, m, b[ m ]/tension[ m ], law.tensionByRadius[ m ], law.tensionByZ[ m ], law.tensionByField[ m ] );
						addLocal( *jacobian, row, i, l, -g*sigmaAxis.derivative[ j*ns + l ], c, psiAxis, sigmaAxis );
					}
					// The prefactor R/D, and F's own slopes.
					T const e = -divergence*r/( d*d );
					Local<T> c;
					c.rp = e*zs[ node ];
					c.zs = e*rp[ node ];
					c.rs = -e*zp[ node ];
					c.zp = -e*rs[ node ];
					c.r = divergence/d + T( dFdR[ sourceIndex ] );
					c.z = T( dFdZ[ sourceIndex ] );
					if ( problem.law )
						addPlace( c, node, T( 1 ), 0.0, 0.0, law.sourceByField[ node ] );
					addLocal( *jacobian, row, i, j, T( 1 ), c, psiAxis, sigmaAxis );
				}
			};

			// The ends' curves at their nodes, before the threads: a
			// caller's callback is asked from one thread, as the others are.
			std::vector<double> endHeight( n, 0.0 ), endSlope( n, 0.0 );
			for ( std::size_t i = 0; i < np; ++i )
				for ( std::size_t j = 0; j < ns; ++j )
					if ( kindOf( i, j, np, ns, periodic, sigmaAxis.interfaces, sigmaAxis.fromMidplane ) == NodeKind::End )
					{
						BandEnd const &end = ( j == 0 ) ? problem.lowerEnd : problem.upperEnd;
						end( static_cast<double>( radius[ i*ns + j ] ), endHeight[ i*ns + j ], endSlope[ i*ns + j ] );
					}

			/*
			 * EVERY NODE WRITES ITS OWN TWO ROWS AND NOTHING ELSE, so the
			 * nodes are shared out over threads. The band is a host problem
			 * -- a dense Jacobian for a dense LU in host memory -- so this
			 * loop has no device route; the LU on a card (cuSOLVER) would
			 * take the assembly with it, a question for the session's swap
			 * (INVERSE-EQUILIBRIUM-PLAN.md, *A device route*).
			 */
#ifdef _OPENMP
			#pragma omp parallel for schedule( dynamic, 1 ) num_threads( static_cast<int>( threads ) )
#else
			static_cast<void>( threads );
#endif
			for ( std::size_t i = 0; i < np; ++i )
				for ( std::size_t j = 0; j < ns; ++j )
				{
					std::size_t const node = i*ns + j;
					std::size_t const fluxIndex = slot[ node ];
					if ( jacobian )
					{
						std::fill_n( jacobian->begin() + static_cast<std::ptrdiff_t>( node*2*n ), 2*n, T( 0 ) );
						std::fill_n( jacobian->begin() + static_cast<std::ptrdiff_t>( ( n + node )*2*n ), 2*n, T( 0 ) );
					}
					double const level = psiAxis.nodes[ i ];
					switch ( kindOf( i, j, np, ns, periodic, sigmaAxis.interfaces, sigmaAxis.fromMidplane ) )
					{
						case NodeKind::InterfaceLeft:
						{
							// Position continuous: this node and its partner.
							residual[ node ] = radius[ node ] - radius[ node + 1 ];
							residual[ n + node ] = z[ node ] - z[ node + 1 ];
							if ( jacobian )
							{
								entry( node, node ) = T( 1 );
								entry( node, node + 1 ) = T( -1 );
								entry( n + node, n + node ) = T( 1 );
								entry( n + node, n + node + 1 ) = T( -1 );
							}
							break;
						}
						case NodeKind::InterfaceRight:
						{
							// X_sigma continuous: each side by its own domain's row.
							residual[ node ] = rs[ node - 1 ] - rs[ node ];
							residual[ n + node ] = zs[ node - 1 ] - zs[ node ];
							if ( jacobian )
							{
								Local<T> cr, cz;
								cr.rs = T( 1 );
								cz.zs = T( 1 );
								addLocal( *jacobian, node, i, j - 1, T( 1 ), cr, psiAxis, sigmaAxis );
								addLocal( *jacobian, node, i, j, T( -1 ), cr, psiAxis, sigmaAxis );
								addLocal( *jacobian, n + node, i, j - 1, T( 1 ), cz, psiAxis, sigmaAxis );
								addLocal( *jacobian, n + node, i, j, T( -1 ), cz, psiAxis, sigmaAxis );
							}
							break;
						}
						case NodeKind::Midplane:
						{
							// The line crosses z = 0, at right angles.
							residual[ node ] = rs[ node ];
							residual[ n + node ] = z[ node ];
							if ( jacobian )
							{
								Local<T> c;
								c.rs = T( 1 );
								addLocal( *jacobian, node, i, j, T( 1 ), c, psiAxis, sigmaAxis );
								entry( n + node, n + node ) = T( 1 );
							}
							break;
						}
						case NodeKind::Interior:
							equilibriumRow( i, j );
							angleRow( i, j );
							break;
						case NodeKind::Edge:
							residual[ node ] = T( psi[ fluxIndex ] - level );
							if ( jacobian )
							{
								entry( node, node ) = T( psiR[ fluxIndex ] );
								entry( node, n + node ) = T( psiZ[ fluxIndex ] );
							}
							angleRow( i, j );
							break;
						case NodeKind::End:
						{
							double const height = endHeight[ node ], slope = endSlope[ node ];
							residual[ node ] = T( static_cast<double>( z[ node ] ) - height );
							residual[ n + node ] = T( psi[ fluxIndex ] - level );
							if ( jacobian )
							{
								entry( node, node ) = T( -slope );
								entry( node, n + node ) = T( 1 );
								entry( n + node, node ) = T( psiR[ fluxIndex ] );
								entry( n + node, n + node ) = T( psiZ[ fluxIndex ] );
							}
							break;
						}
					}
				}
			// The rows' own residual arithmetic is a few flops each; the time
			// here is the Jacobian's entries where it is asked for.
			if ( timings )
			{
				( jacobian ? timings->assembly : timings->residual ) += secondsSince( rows );
				( jacobian ? timings->assemblyCpu : timings->residualCpu ) += cpuNow() - rowsCpu;
			}
		}

		template <typename T>
		std::vector<T> determinants( WorkingAxis<T> const &psiAxis, WorkingAxis<T> const &sigmaAxis,
		                             std::vector<T> const &radius, std::vector<T> const &z )
		{
			std::size_t const np = psiAxis.size();
			std::size_t const ns = sigmaAxis.size();
			std::vector<T> out( np*ns );
			for ( std::size_t i = 0; i < np; ++i )
				for ( std::size_t j = 0; j < ns; ++j )
				{
					T rp = 0, zp = 0, rs = 0, zs = 0;
					for ( std::size_t k = 0; k < np; ++k )
					{
						rp += psiAxis.derivative[ i*np + k ]*radius[ k*ns + j ];
						zp += psiAxis.derivative[ i*np + k ]*z[ k*ns + j ];
					}
					for ( std::size_t l = 0; l < ns; ++l )
					{
						rs += sigmaAxis.derivative[ j*ns + l ]*radius[ i*ns + l ];
						zs += sigmaAxis.derivative[ j*ns + l ]*z[ i*ns + l ];
					}
					out[ i*ns + j ] = rp*zs - rs*zp;
				}
			return out;
		}

		// The first node, if any, at which the map folds: D ( psi_b - psi_a ) <= 0.
		template <typename T>
		bool folds( std::vector<T> const &jac, double orientation, std::size_t &where )
		{
			for ( std::size_t m = 0; m < jac.size(); ++m )
				if ( !( static_cast<double>( jac[ m ] )*orientation > 0.0 ) )
				{
					where = m;
					return true;
				}
			return false;
		}

		std::string foldMessage( char const *when, BandAxis const &psiAxis, BandAxis const &sigmaAxis,
		                         std::size_t where, double d )
		{
			std::size_t const ns = sigmaAxis.size();
			std::ostringstream out;
			out.precision( 6 );
			out << "meq::solveInverseBand: the map is not one-to-one " << when << ": D = " << d
			    << " at node ( " << where/ns << ", " << where%ns << " ), psi = " << psiAxis.nodes[ where/ns ]
			    << ", sigma = " << sigmaAxis.nodes[ where%ns ]
			    << ", where D ( psi_b - psi_a ) must be positive at every node";
			return out.str();
		}

		/*
		 * EIGEN'S LU OF J, kept. J row-major is J's transpose in Eigen's
		 * column-major, so it is factored as it lies and solved transposed.
		 */
		template <typename T>
		class EigenLU
		{
			public:
				void factor( std::size_t size, BandMatrixOf<T> &&matrix )
				{
					stored = std::move( matrix );
					Eigen::Map<Matrix<T>> transposed( stored.data(), static_cast<Eigen::Index>( size ),
					                                  static_cast<Eigen::Index>( size ) );
					lu.compute( transposed );
				}

				void solve( T *rhs ) const
				{
					Eigen::Map<Eigen::Matrix<T, Eigen::Dynamic, 1>> b( rhs, lu.rows() );
					Eigen::Matrix<T, Eigen::Dynamic, 1> const x = lu.transpose().solve( b );
					b = x;
				}

				/// J^T x = b in place: the stored matrix is J^T, so it is
				/// solved as it lies.
				void solveTransposed( T *rhs ) const
				{
					Eigen::Map<Eigen::Matrix<T, Eigen::Dynamic, 1>> b( rhs, lu.rows() );
					Eigen::Matrix<T, Eigen::Dynamic, 1> const x = lu.solve( b );
					b = x;
				}

				BandMatrixOf<T> release() { return std::move( stored ); }

			private:
				BandMatrixOf<T> stored;
				Eigen::PartialPivLU<Matrix<T>> lu;
		};

		class EigenDenseSolver : public BandDenseSolver
		{
			public:
				void factor( std::size_t size, BandMatrix &&matrix ) override
				{
					lu.factor( size, std::move( matrix ) );
				}
				void solve( double *rhs ) const override
				{
					lu.solve( rhs );
				}
				void solveTransposed( double *rhs ) const override
				{
					lu.solveTransposed( rhs );
				}
				BandMatrix release() override
				{
					return lu.release();
				}

			private:
				EigenLU<double> lu;
		};

		/*
		 * ONE NEWTON-KRYLOV STEP (InverseBandOptions::krylovPreconditioner):
		 * J( X ) d = -r( X ) by GMRES without restart, right-preconditioned
		 * by @a kept's LU, J v a forward difference of the residual at a
		 * step 1e-7 of the extent over | M v |. @a step gets d; returns the
		 * residual's max norm scaled by the kept rows' scales, as the dense
		 * Newton reports its own, in @a residualNorm. False, @a step
		 * untouched, where GMRES misses @a tolerance in @a cap: the caller
		 * refactorises.
		 */
		template <typename T>
		bool krylovStep( InverseBandProblem const &problem, WorkingAxis<T> const &psiAxis,
		                 WorkingAxis<T> const &sigmaAxis, bool periodic, std::vector<T> const &radius,
		                 std::vector<T> const &z, BandDenseSolver const &factors, std::vector<double> const &scales,
		                 std::size_t cap, double tolerance, std::size_t threads, InverseBandTimings &timings,
		                 std::vector<T> &residual, std::vector<T> &step, std::size_t &iterations,
		                 double &residualNorm )
		{
			if constexpr ( !std::is_same_v<T, double> )
				throw std::logic_error( "meq::solveInverseBand: Newton-Krylov is double precision only" );
			else
			{
				using Matrix = BandMatrixOf<double>;
				std::size_t const n = radius.size(), size = 2*n;
				evaluate( problem, psiAxis, sigmaAxis, periodic, radius, z, residual, static_cast<Matrix *>( nullptr ),
				          threads, &timings );
				double extent = 0.0;
				for ( std::size_t m = 0; m < n; ++m )
					extent = std::max( { extent, std::abs( radius[ m ] ), std::abs( z[ m ] ) } );
				double scaledNorm = 0.0;
				for ( std::size_t row = 0; row < size; ++row )
					scaledNorm = std::max( scaledNorm, std::abs( residual[ row ]/scales[ row ] ) );
				residualNorm = scaledNorm;
				auto precondition = [ &factors, &scales ]( std::vector<double> &x )
				{
					for ( std::size_t row = 0; row < x.size(); ++row )
						x[ row ] /= scales[ row ];
					factors.solve( x.data() );
				};
				// GMRES's vector operations over the unknowns, threaded in fixed
				// chunks summed in order: the bits do not move with the threads.
				std::size_t const chunk = 4096, chunks = ( size + chunk - 1 )/chunk;
				std::vector<double> partial( chunks );
				auto dot = [ &, threads ]( std::vector<double> const &a, std::vector<double> const &c )
				{
#ifdef _OPENMP
					#pragma omp parallel for schedule( static ) num_threads( static_cast<int>( threads ) ) \
					        if ( chunks > 1 )
#endif
					for ( std::size_t q = 0; q < chunks; ++q )
					{
						double sum = 0.0;
						for ( std::size_t i = q*chunk; i < std::min( size, ( q + 1 )*chunk ); ++i )
							sum += a[ i ]*c[ i ];
						partial[ q ] = sum;
					}
					double total = 0.0;
					for ( double p : partial )
						total += p;
					return total;
				};
				auto axpy = [ &, threads ]( double alpha, std::vector<double> const &x, std::vector<double> &into )
				{
#ifdef _OPENMP
					#pragma omp parallel for schedule( static ) num_threads( static_cast<int>( threads ) ) \
					        if ( chunks > 1 )
#endif
					for ( std::size_t q = 0; q < chunks; ++q )
						for ( std::size_t i = q*chunk; i < std::min( size, ( q + 1 )*chunk ); ++i )
							into[ i ] += alpha*x[ i ];
				};
				auto norm = [ & ]( std::vector<double> const &v ) { return std::sqrt( dot( v, v ) ); };
				auto timedPrecondition = [ & ]( std::vector<double> &x )
				{
					Clock::time_point const start = Clock::now();
					double const startCpu = cpuNow();
					precondition( x );
					timings.triangular += secondsSince( start );
					timings.triangularCpu += cpuNow() - startCpu;
				};
				std::vector<double> b( size );
				for ( std::size_t i = 0; i < size; ++i )
					b[ i ] = -residual[ i ];
				double const beta = norm( b );
				std::fill( step.begin(), step.end(), 0.0 );
				if ( !( beta > 0.0 ) )
					return true;
				std::vector<std::vector<double>> v( 1, b );
				for ( double &x : v[ 0 ] )
					x /= beta;
				std::vector<std::vector<double>> h( cap + 1, std::vector<double>( cap, 0.0 ) );
				std::vector<double> cs( cap ), sn( cap ), g( cap + 1, 0.0 ), plus;
				std::vector<double> rp( n ), zp( n );
				g[ 0 ] = beta;
				std::size_t k = 0;
				bool met = false;
				double own = 0.0, ownCpu = 0.0;
				for ( ; k < cap && !met; ++k )
				{
					std::vector<double> w( v[ k ] );
					timedPrecondition( w );
					double const size2 = norm( w );
					double const eps = 1e-7*std::max( 1.0, extent )/std::max( size2, 1e-300 );
					for ( std::size_t i = 0; i < n; ++i )
					{
						rp[ i ] = radius[ i ] + eps*w[ i ];
						zp[ i ] = z[ i ] + eps*w[ n + i ];
					}
					evaluate( problem, psiAxis, sigmaAxis, periodic, rp, zp, plus, static_cast<Matrix *>( nullptr ),
					          threads, &timings );
					Clock::time_point const basisStart = Clock::now();
					double const basisStartCpu = cpuNow();
					for ( std::size_t i = 0; i < size; ++i )
						w[ i ] = ( plus[ i ] - residual[ i ] )/eps;
					for ( std::size_t j = 0; j <= k; ++j )
					{
						double const projection = dot( w, v[ j ] );
						h[ j ][ k ] = projection;
						axpy( -projection, v[ j ], w );
					}
					double const wn = norm( w );
					h[ k + 1 ][ k ] = wn;
					for ( std::size_t j = 0; j < k; ++j )
					{
						double const t = cs[ j ]*h[ j ][ k ] + sn[ j ]*h[ j + 1 ][ k ];
						h[ j + 1 ][ k ] = -sn[ j ]*h[ j ][ k ] + cs[ j ]*h[ j + 1 ][ k ];
						h[ j ][ k ] = t;
					}
					double const d = std::hypot( h[ k ][ k ], h[ k + 1 ][ k ] );
					cs[ k ] = h[ k ][ k ]/d;
					sn[ k ] = h[ k + 1 ][ k ]/d;
					h[ k ][ k ] = d;
					h[ k + 1 ][ k ] = 0.0;
					g[ k + 1 ] = -sn[ k ]*g[ k ];
					g[ k ] = cs[ k ]*g[ k ];
					met = std::abs( g[ k + 1 ] ) <= tolerance*beta || !( wn > 0.0 );
					if ( !met )
					{
						for ( double &x : w )
							x /= wn;
						v.push_back( std::move( w ) );
					}
					own += secondsSince( basisStart );
					ownCpu += cpuNow() - basisStartCpu;
				}
				iterations += k;
				timings.krylov += own;
				timings.krylovCpu += ownCpu;
				if ( !met )
					return false;
				std::vector<double> y( k, 0.0 );
				for ( std::size_t i = k; i-- > 0; )
				{
					double sum = g[ i ];
					for ( std::size_t j = i + 1; j < k; ++j )
						sum -= h[ i ][ j ]*y[ j ];
					y[ i ] = sum/h[ i ][ i ];
				}
				std::vector<double> d( size, 0.0 );
				for ( std::size_t j = 0; j < k; ++j )
					axpy( y[ j ], v[ j ], d );
				timedPrecondition( d );
				std::copy( d.begin(), d.end(), step.begin() );
				return true;
			}
		}

		template <typename T>
		InverseBandSolution newton( InverseBandProblem const &problem, InverseBandOptions const &options,
		                            BandAxis const &psiAxisIn, BandAxis const &sigmaAxisIn,
		                            std::vector<double> const &radiusIn, std::vector<double> const &zIn )
		{
			WorkingAxis<T> const psiAxis = working<T>( psiAxisIn );
			WorkingAxis<T> const sigmaAxis = working<T>( sigmaAxisIn );
			bool const periodic = sigmaAxisIn.periodic;
			std::size_t const n = psiAxis.size()*sigmaAxis.size();
			double const orientation = problem.psiOuter > problem.psiInner ? 1.0 : -1.0;

			std::vector<T> radius( radiusIn.begin(), radiusIn.end() );
			std::vector<T> z( zIn.begin(), zIn.end() );

			double extent = 0.0;
			for ( std::size_t m = 0; m < n; ++m )
				extent = std::max( { extent, std::abs( radiusIn[ m ] ), std::abs( zIn[ m ] ) } );

			std::size_t where = 0;
			{
				std::vector<T> const jac = determinants( psiAxis, sigmaAxis, radius, z );
				if ( folds( jac, orientation, where ) )
					throw std::runtime_error( foldMessage( "at the start", psiAxisIn, sigmaAxisIn, where,
					                                       static_cast<double>( jac[ where ] ) ) );
			}

			double tolerance = options.stepTolerance;
			if ( tolerance == 0.0 )
				tolerance = std::max( bandStepToleranceFor( options.accuracyTarget > 0.0 ? options.accuracyTarget
				                                                                     : bandAccuracyTarget ),
				                      bandRoundOffSteps*std::max( static_cast<double>( std::numeric_limits<T>::epsilon() ),
				                                     options.dataEpsilon ) );
			int const maxIterations = options.maxIterations > 0 ? options.maxIterations : 30;
			int const maxHalvings = options.maxHalvings > 0 ? options.maxHalvings : 30;

			InverseBandSolution out;
			out.psiAxis = psiAxisIn;
			out.sigmaAxis = sigmaAxisIn;
			out.extent = extent;

			std::vector<T> residual;
			BandMatrixOf<T> jacobian;
			std::vector<T> step( 2*n );
			std::size_t const size = 2*n;
			std::vector<T> scales( size );
			InverseBandTimings &timings = out.timings;
			timings.unknowns = size;
			std::size_t const threads = bandThreads( options );
			// The LU: the caller's for double, where it gives one, Eigen's otherwise.
			std::shared_ptr<BandDenseSolver> given;
			EigenLU<T> own;
			if constexpr ( std::is_same_v<T, double> )
				given = options.denseSolver ? std::shared_ptr<BandDenseSolver>( options.denseSolver( threads ) )
				                            : std::shared_ptr<BandDenseSolver>( eigenDenseSolver() );
			// NEWTON-KRYLOV on another state's LU, where one is given, and on
			// this solve's own once a step has refactorised.
			bool const krylov = [ & ]
			{
				if constexpr ( std::is_same_v<T, double> )
					return options.krylovPreconditioner && options.krylovPreconditioner->lastFactors
					       && options.krylovPreconditioner->lastRowScales.size() == 2*n;
				return false;
			}();
			std::shared_ptr<BandDenseSolver const> preconditioner;
			std::vector<double> preconditionerScales;
			double preconditionerNorm = 0.0;
			if ( krylov )
			{
				preconditioner = options.krylovPreconditioner->lastFactors;
				preconditionerScales = options.krylovPreconditioner->lastRowScales;
				preconditionerNorm = options.krylovPreconditioner->lastScaledNorm;
			}
			// The infinity norm of the last matrix factored, its rows scaled.
			double scaledNorm = 0.0;
			bool lastStepDense = !krylov;
			// The cap's two prices, the preconditioner's as measured, each
			// replaced as this solve measures its own.
			double factorSeconds = 0.0, iterationSeconds = 0.0;
			if ( krylov )
			{
				factorSeconds = options.krylovPreconditioner->factorSeconds;
				iterationSeconds = options.krylovPreconditioner->krylovIterationSeconds;
			}
			double const krylovTolerance = options.krylovTolerance > 0.0 ? options.krylovTolerance : 1.0e-3;
			/*
			 * THE DENSE NEWTON'S STOP, ON EITHER PATH. The dense Newton stops
			 * on a step below the tolerance, and being quadratic its answer is
			 * then at round-off of the extent. A Newton-Krylov step contracts
			 * only by GMRES's tolerance, so a Krylov step that meets the
			 * tolerance goes on until a step is at round-off (bandRoundOffSteps eps of the
			 * extent, or the data's) or stops contracting by half, which is
			 * round-off reached, within a few more steps: the two paths then
			 * end at one answer to round-off, not to the tolerance.
			 */
			double const roundOffStep = bandRoundOffSteps*std::max( static_cast<double>( std::numeric_limits<T>::epsilon() ),
			                                           options.dataEpsilon );
			int const extraKrylovSteps = 4;
			int krylovPastTolerance = 0;
			double previousMet = std::numeric_limits<double>::infinity();
			bool converged = false;
			for ( int iteration = 0; iteration < maxIterations && !converged; ++iteration )
			{
				double residualNorm = 0.0;
				bool krylovStepped = false;
				if constexpr ( std::is_same_v<T, double> )
					if ( krylov )
					{
						std::size_t const krylovCap =
							options.krylovMaxIterations > 0
								? options.krylovMaxIterations
								: inverseBandKrylovCap( 2*n, factorSeconds, iterationSeconds );
						std::size_t const iterationsBefore = out.krylovIterations;
						Clock::time_point const krylovStart = Clock::now();
						krylovStepped = krylovStep( problem, psiAxis, sigmaAxis, periodic, radius, z, *preconditioner,
						                            preconditionerScales, krylovCap, krylovTolerance, threads,
						                            timings, residual, step, out.krylovIterations, residualNorm );
						if ( std::size_t const done = out.krylovIterations - iterationsBefore; done > 0 )
							iterationSeconds = secondsSince( krylovStart )/static_cast<double>( done );
						if ( krylovStepped )
							lastStepDense = false;
						else
						{
							// Refactorised: the old preconditioner is let go
							// first, so that at most two LUs are held at once,
							// the caller's and this one's.
							++out.krylovRefactorisations;
							preconditioner.reset();
						}
					}
				if ( !krylovStepped )
				{
				Clock::time_point const denseStart = Clock::now();
				// The last step's matrix storage, for this step's assembly.
				if ( iteration > 0 )
				{
					if constexpr ( std::is_same_v<T, double> )
						jacobian = given->release();
					else
						jacobian = own.release();
				}
				evaluate( problem, psiAxis, sigmaAxis, periodic, radius, z, residual, &jacobian, threads, &timings );
				Clock::time_point const equilibrate = Clock::now();
				double const equilibrateCpu = cpuNow();

				// ROW EQUILIBRATION: the rows carry four units (F, an arc
				// length's square per sigma, flux, length), so each is scaled
				// by its largest entry before the factorisation, and the
				// residual reported is the scaled one.
				double rowSumNorm = 0.0;
#ifdef _OPENMP
				#pragma omp parallel for schedule( static ) num_threads( static_cast<int>( threads ) ) \
				        reduction( max : residualNorm, rowSumNorm )
#endif
				for ( std::size_t row = 0; row < size; ++row )
				{
					T *const r = jacobian.data() + row*size;
					T scale = 0;
					for ( std::size_t col = 0; col < size; ++col )
						scale = std::max( scale, std::abs( r[ col ] ) );
					if ( !( scale > T( 0 ) ) )
						scale = T( 1 );
					double rowSum = 0.0;
					for ( std::size_t col = 0; col < size; ++col )
					{
						r[ col ] /= scale;
						rowSum += std::abs( static_cast<double>( r[ col ] ) );
					}
					rowSumNorm = std::max( rowSumNorm, rowSum );
					scales[ row ] = scale;
					step[ row ] = -residual[ row ]/scale;
					residualNorm = std::max( residualNorm, std::abs( static_cast<double>( step[ row ] ) ) );
				}
				timings.equilibration += secondsSince( equilibrate );
				timings.equilibrationCpu += cpuNow() - equilibrateCpu;
				scaledNorm = rowSumNorm;
				Clock::time_point const factorStart = Clock::now();
				double const factorStartCpu = cpuNow();
				if constexpr ( std::is_same_v<T, double> )
				{
					// A fresh solver each step, so that the last one's factors
					// can be handed out with the answer and never overwritten.
					if ( iteration > 0 )
						given = options.denseSolver ? std::shared_ptr<BandDenseSolver>( options.denseSolver( threads ) )
						                            : std::shared_ptr<BandDenseSolver>( eigenDenseSolver() );
					given->factor( size, std::move( jacobian ) );
				}
				else
					own.factor( size, std::move( jacobian ) );
				timings.factor += secondsSince( factorStart );
				timings.factorCpu += cpuNow() - factorStartCpu;
				++timings.factorisations;
				Clock::time_point const solveStart = Clock::now();
				double const solveStartCpu = cpuNow();
				if constexpr ( std::is_same_v<T, double> )
					given->solve( step.data() );
				else
					own.solve( step.data() );
				timings.triangular += secondsSince( solveStart );
				timings.triangularCpu += cpuNow() - solveStartCpu;
				jacobian.clear();
				factorSeconds = secondsSince( denseStart );
				if constexpr ( std::is_same_v<T, double> )
					if ( krylov )
					{
						preconditioner = given;
						preconditionerScales.assign( scales.begin(), scales.end() );
						preconditionerNorm = scaledNorm;
					}
				lastStepDense = true;
				}
				// The midplane's row is Z's own, Z = 0: met exactly, past the
				// linear solve's round-off.
				if ( sigmaAxis.fromMidplane )
					for ( std::size_t m = 0; m < n; m += sigmaAxis.size() )
						step[ n + m ] = -z[ m ];
				double stepNorm = 0.0;
				for ( std::size_t m = 0; m < size; ++m )
					stepNorm = std::max( stepNorm, std::abs( static_cast<double>( step[ m ] ) ) );
				stepNorm /= extent;
				if ( !std::isfinite( stepNorm ) )
					throw std::runtime_error( "meq::solveInverseBand: the Newton step is not finite at iteration "
					                          + std::to_string( iteration ) );

				// A STEP THAT FOLDS THE MAP IS HALVED; nothing else damps it.
				double damping = 1.0;
				std::vector<T> trialR( n ), trialZ( n );
				for ( int halving = 0;; ++halving )
				{
					for ( std::size_t m = 0; m < n; ++m )
					{
						trialR[ m ] = radius[ m ] + T( damping )*step[ m ];
						trialZ[ m ] = z[ m ] + T( damping )*step[ n + m ];
					}
					Clock::time_point const foldStart = Clock::now();
					double const foldStartCpu = cpuNow();
					bool const folded = folds( determinants( psiAxis, sigmaAxis, trialR, trialZ ), orientation, where );
					timings.folds += secondsSince( foldStart );
					timings.foldsCpu += cpuNow() - foldStartCpu;
					if ( !folded )
						break;
					if ( halving == maxHalvings )
						throw std::runtime_error( "meq::solveInverseBand: every step of iteration "
						                          + std::to_string( iteration ) + " down to 2^-"
						                          + std::to_string( maxHalvings )
						                          + " of Newton's folds the map" );
					damping *= 0.5;
				}
				radius = std::move( trialR );
				z = std::move( trialZ );
				out.steps.push_back( InverseBandStep{ residualNorm, stepNorm, damping } );
				bool const met = damping == 1.0 && stepNorm <= tolerance;
				if ( met && !lastStepDense )
				{
					// Past the tolerance: round-off, or no longer contracting.
					converged = stepNorm <= roundOffStep || stepNorm > 0.5*previousMet
					            || ++krylovPastTolerance > extraKrylovSteps;
					previousMet = stepNorm;
				}
				else
					converged = met;
			}
			if ( !converged )
			{
				std::ostringstream message;
				message.precision( 3 );
				message << "meq::solveInverseBand: Newton did not converge in " << maxIterations
				        << " steps to a relative step of " << tolerance << "; its steps were";
				for ( InverseBandStep const &step : out.steps )
					message << " " << step.step;
				throw std::runtime_error( message.str() );
			}

			std::vector<T> const jac = determinants( psiAxis, sigmaAxis, radius, z );
			if ( folds( jac, orientation, where ) )
				throw std::runtime_error( foldMessage( "at the answer", psiAxisIn, sigmaAxisIn, where,
				                                       static_cast<double>( jac[ where ] ) ) );

			out.radius.assign( radius.begin(), radius.end() );
			out.z.assign( z.begin(), z.end() );
			out.jacobian.assign( jac.begin(), jac.end() );
			out.factorSeconds = factorSeconds;
			out.krylovIterationSeconds = iterationSeconds;
			if constexpr ( std::is_same_v<T, double> )
			{
				if ( krylov )
				{
					out.lastFactors = preconditioner;
					out.lastRowScales = preconditionerScales;
					out.lastScaledNorm = preconditionerNorm;
					out.factorsAtAnswer = lastStepDense;
				}
				else
				{
					out.lastFactors = given;
					out.lastRowScales.assign( scales.begin(), scales.end() );
					out.lastScaledNorm = scaledNorm;
				}
			}

			// L( psi ): | X_sigma | by Clenshaw-Curtis along each line.
			std::size_t const np = psiAxis.size();
			std::size_t const ns = sigmaAxis.size();
			std::vector<double> const weights = bandAxisWeights( sigmaAxisIn );
			out.length.assign( np, 0.0 );
			for ( std::size_t i = 0; i < np; ++i )
				for ( std::size_t j = 0; j < ns; ++j )
				{
					double rs = 0.0, zs = 0.0;
					for ( std::size_t l = 0; l < ns; ++l )
					{
						rs += sigmaAxisIn.derivative[ j*ns + l ]*out.radius[ i*ns + l ];
						zs += sigmaAxisIn.derivative[ j*ns + l ]*out.z[ i*ns + l ];
					}
					out.length[ i ] += weights[ j ]*std::hypot( rs, zs );
				}
			return out;
		}

		/*
		 * A SYMMETRIC BAND'S TWO LAYOUTS: over the whole of sigma, as every
		 * reader has it, and its upper half's, as it is solved. Nodal values
		 * and rows are psi-major in both, @a ns the whole axis's nodes, and
		 * @a sign is the image's: +1 for R, -1 for Z.
		 */
		std::vector<double> upperHalfOf( std::vector<double> const &whole, std::size_t ns, double sign, double weight )
		{
			std::size_t const half = ns/2, lines = whole.size()/ns;
			std::vector<double> out( lines*half );
			for ( std::size_t i = 0; i < lines; ++i )
				for ( std::size_t j = 0; j < half; ++j )
					out[ i*half + j ] = weight*( whole[ i*ns + half + j ] + sign*whole[ i*ns + half - 1 - j ] );
			return out;
		}

		std::vector<double> withItsImage( std::vector<double> const &upper, std::size_t ns, double sign )
		{
			std::size_t const half = ns/2, lines = upper.size()/half;
			std::vector<double> out( lines*ns );
			for ( std::size_t i = 0; i < lines; ++i )
				for ( std::size_t j = 0; j < half; ++j )
				{
					out[ i*ns + half + j ] = upper[ i*half + j ];
					out[ i*ns + half - 1 - j ] = sign*upper[ i*half + j ];
				}
			return out;
		}

		/// The two blocks of a system's vector, R's or the first equation's
		/// and then Z's or the second's, each through @a map with its sign.
		template <typename Map>
		std::vector<double> blockwise( std::vector<double> const &v, double secondSign, Map const &map )
		{
			auto const middle = v.begin() + static_cast<std::ptrdiff_t>( v.size()/2 );
			std::vector<double> out = map( std::vector<double>( v.begin(), middle ), 1.0 );
			std::vector<double> const second = map( std::vector<double>( middle, v.end() ), secondSign );
			out.insert( out.end(), second.begin(), second.end() );
			return out;
		}

		/*
		 * ROOTS OF psi_bd ALONG CURVES z = c( R ), ALL IN LOCKSTEP: one batch
		 * call per pass. The first bracket from @a low is scanned for, then
		 * closed by Newton held inside it, bisecting where Newton leaves.
		 */
		struct RayTarget
		{
			double level = 0.0;
			std::function<void( double, double &, double & )> curve;   // z and dz/dR at R
			std::size_t line = 0, node = 0;
		};

		std::vector<double> rootAlongRays( BandFlux const &flux, std::vector<RayTarget> const &targets,
		                                   double low, double high, std::size_t samples )
		{
			std::size_t const count = targets.size();
			std::vector<double> radius, z, psi, psiR, psiZ;
			radius.reserve( count*samples );
			z.reserve( count*samples );
			for ( RayTarget const &target : targets )
				for ( std::size_t s = 0; s < samples; ++s )
				{
					double const r = low + ( high - low )*static_cast<double>( s )/static_cast<double>( samples - 1 );
					double height = 0.0, slope = 0.0;
					target.curve( r, height, slope );
					radius.push_back( r );
					z.push_back( height );
				}
			flux( radius, z, psi, psiR, psiZ );

			std::vector<double> a( count ), b( count ), fa( count ), x( count );
			for ( std::size_t t = 0; t < count; ++t )
			{
				bool found = false;
				for ( std::size_t s = 0; s + 1 < samples && !found; ++s )
				{
					double const f0 = psi[ t*samples + s ] - targets[ t ].level;
					double const f1 = psi[ t*samples + s + 1 ] - targets[ t ].level;
					if ( f0*f1 <= 0.0 )
					{
						a[ t ] = radius[ t*samples + s ];
						b[ t ] = radius[ t*samples + s + 1 ];
						fa[ t ] = f0;
						// Start at the secant's root.
						x[ t ] = ( f0 == f1 ) ? a[ t ] : a[ t ] - f0*( b[ t ] - a[ t ] )/( f1 - f0 );
						found = true;
					}
				}
				if ( !found )
				{
					std::ostringstream message;
					message << "meq::inverseBandWarmStart: line " << targets[ t ].line << " (psi = "
					        << targets[ t ].level << "), node " << targets[ t ].node
					        << ": the boundary flux does not reach its level for R in [ " << low << ", "
					        << high << " ]";
					throw std::runtime_error( message.str() );
				}
			}

			double const epsilon = std::numeric_limits<double>::epsilon();
			std::vector<char> done( count, 0 );
			std::vector<double> at( 1 ), atZ( 1 );
			for ( int pass = 0; pass < 200; ++pass )
			{
				std::vector<std::size_t> open;
				radius.clear();
				z.clear();
				for ( std::size_t t = 0; t < count; ++t )
					if ( !done[ t ] )
					{
						double height = 0.0, slope = 0.0;
						targets[ t ].curve( x[ t ], height, slope );
						radius.push_back( x[ t ] );
						z.push_back( height );
						open.push_back( t );
					}
				if ( open.empty() )
					break;
				flux( radius, z, psi, psiR, psiZ );
				for ( std::size_t o = 0; o < open.size(); ++o )
				{
					std::size_t const t = open[ o ];
					double height = 0.0, slope = 0.0;
					targets[ t ].curve( x[ t ], height, slope );
					double const f = psi[ o ] - targets[ t ].level;
					double const df = psiR[ o ] + psiZ[ o ]*slope;
					if ( f == 0.0 )
					{
						done[ t ] = 1;
						continue;
					}
					// Keep the bracket.
					if ( ( f < 0.0 ) == ( fa[ t ] < 0.0 ) )
					{
						a[ t ] = x[ t ];
						fa[ t ] = f;
					}
					else
						b[ t ] = x[ t ];
					double next = ( df != 0.0 ) ? x[ t ] - f/df : 0.5*( a[ t ] + b[ t ] );
					double const lo = std::min( a[ t ], b[ t ] ), hi = std::max( a[ t ], b[ t ] );
					if ( !( next > lo && next < hi ) )
						next = 0.5*( a[ t ] + b[ t ] );
					double const scale = std::max( std::abs( x[ t ] ), std::abs( high - low ) );
					if ( std::abs( next - x[ t ] ) <= 4.0*epsilon*scale || hi - lo <= 4.0*epsilon*scale )
						done[ t ] = 1;
					x[ t ] = next;
				}
			}
			return x;
		}
	}

	std::unique_ptr<BandDenseSolver> eigenDenseSolver()
	{
		return std::make_unique<EigenDenseSolver>();
	}

	void InverseBandTimings::add( InverseBandTimings const &other )
	{
		warmStart += other.warmStart;
		residual += other.residual;
		flux += other.flux;
		source += other.source;
		assembly += other.assembly;
		equilibration += other.equilibration;
		factor += other.factor;
		triangular += other.triangular;
		folds += other.folds;
		krylov += other.krylov;
		factorisations += other.factorisations;
		unknowns = other.unknowns;
		warmStartCpu += other.warmStartCpu;
		residualCpu += other.residualCpu;
		fluxCpu += other.fluxCpu;
		sourceCpu += other.sourceCpu;
		assemblyCpu += other.assemblyCpu;
		equilibrationCpu += other.equilibrationCpu;
		factorCpu += other.factorCpu;
		triangularCpu += other.triangularCpu;
		foldsCpu += other.foldsCpu;
		krylovCpu += other.krylovCpu;
	}

	double InverseBandTimings::total() const
	{
		return warmStart + residual + flux + source + assembly + equilibration + factor + triangular + folds + krylov;
	}

	std::size_t inverseBandKrylovCap( std::size_t unknowns, double factorSeconds, double iterationSeconds )
	{
		std::size_t const most = std::max<std::size_t>( 1, unknowns );
		if ( factorSeconds > 0.0 && iterationSeconds > 0.0 && std::isfinite( factorSeconds/iterationSeconds ) )
		{
			double const ratio = std::ceil( factorSeconds/iterationSeconds );
			return ratio >= static_cast<double>( most ) ? most
			                                            : std::max<std::size_t>( 1, static_cast<std::size_t>( ratio ) );
		}
		// The seed: unknowns/170, the ratio one workstation measured on
		// eight threads (InverseBand.hpp, MEASUREMENTS.md M-668).
		constexpr std::size_t unknownsAnIteration = 170;
		return std::min( most, std::max<std::size_t>( 1, ( unknowns + unknownsAnIteration - 1 )/unknownsAnIteration ) );
	}

	void refactorInverseBand( InverseBandProblem const &problem, InverseBandSolution const &solution,
	                          InverseBandOptions const &options )
	{
		if ( solution.factorsAtAnswer && solution.lastFactors )
			return;
		if ( solution.radius.empty() || solution.z.size() != solution.radius.size() )
			throw std::logic_error( "meq::refactorInverseBand: the solution holds no answer" );
		if ( problem.upDownSymmetric != solution.upDownSymmetric )
			throw std::logic_error( "meq::refactorInverseBand: the band and the problem are not both up-down symmetric" );
		std::size_t const ns = solution.sigmaAxis.size();
		bool const halved = solution.upDownSymmetric;
		BandAxis const sigma = halved ? inverseBandUpperHalf( solution.sigmaAxis ) : solution.sigmaAxis;
		std::vector<double> const radius = halved ? upperHalfOf( solution.radius, ns, 1.0, 0.5 ) : solution.radius;
		std::vector<double> const z = halved ? upperHalfOf( solution.z, ns, -1.0, 0.5 ) : solution.z;
		std::size_t const size = 2*radius.size();
		WorkingAxis<double> const psiAxis = working<double>( solution.psiAxis );
		WorkingAxis<double> const sigmaAxis = working<double>( sigma );
		std::size_t const threads = bandThreads( options );
		std::vector<double> residual;
		BandMatrixOf<double> jacobian;
		Clock::time_point const started = Clock::now();
		// The old factors go first: one LU held at a time.
		solution.lastFactors.reset();
		evaluate( problem, psiAxis, sigmaAxis, sigma.periodic, radius, z, residual, &jacobian, threads );
		std::vector<double> scales( size );
		double rowSumNorm = 0.0;
#ifdef _OPENMP
		#pragma omp parallel for schedule( static ) num_threads( static_cast<int>( threads ) ) \
		        reduction( max : rowSumNorm )
#endif
		for ( std::size_t row = 0; row < size; ++row )
		{
			double *const r = jacobian.data() + row*size;
			double scale = 0.0;
			for ( std::size_t col = 0; col < size; ++col )
				scale = std::max( scale, std::abs( r[ col ] ) );
			if ( !( scale > 0.0 ) )
				scale = 1.0;
			double rowSum = 0.0;
			for ( std::size_t col = 0; col < size; ++col )
			{
				r[ col ] /= scale;
				rowSum += std::abs( r[ col ] );
			}
			rowSumNorm = std::max( rowSumNorm, rowSum );
			scales[ row ] = scale;
		}
		std::shared_ptr<BandDenseSolver> factors = options.denseSolver
		                                             ? std::shared_ptr<BandDenseSolver>( options.denseSolver( threads ) )
		                                             : std::shared_ptr<BandDenseSolver>( eigenDenseSolver() );
		factors->factor( size, std::move( jacobian ) );
		solution.lastFactors = std::move( factors );
		solution.lastRowScales = std::move( scales );
		solution.lastScaledNorm = rowSumNorm;
		solution.factorsAtAnswer = true;
		solution.factorSeconds = secondsSince( started );
	}

	double InverseBandSolution::conditionEstimate() const
	{
		if ( !lastFactors || lastRowScales.empty() )
			throw std::logic_error( "meq::InverseBandSolution::conditionEstimate: no double-precision factors kept" );
		// || J_s^-1 ||_inf = || C ||_1, C = J_s^-T: C x is the transposed
		// solve and C^T x the plain one, both on the kept factors.
		std::size_t const n = lastRowScales.size();
		auto oneNorm = []( std::vector<double> const &v )
		{
			double sum = 0.0;
			for ( double const e : v )
				sum += std::abs( e );
			return sum;
		};
		std::vector<double> x( n, 1.0/static_cast<double>( n ) ), y( n ), z( n );
		double estimate = 0.0;
		std::size_t previous = n;
		for ( int iteration = 0; iteration < 5; ++iteration )
		{
			y = x;
			lastFactors->solveTransposed( y.data() );
			estimate = std::max( estimate, oneNorm( y ) );
			for ( std::size_t i = 0; i < n; ++i )
				z[ i ] = y[ i ] >= 0.0 ? 1.0 : -1.0;
			lastFactors->solve( z.data() );
			std::size_t largest = 0;
			double zx = 0.0;
			for ( std::size_t i = 0; i < n; ++i )
			{
				zx += z[ i ]*x[ i ];
				if ( std::abs( z[ i ] ) > std::abs( z[ largest ] ) )
					largest = i;
			}
			if ( iteration > 0 && ( std::abs( z[ largest ] ) <= zx || largest == previous ) )
				break;
			previous = largest;
			std::fill( x.begin(), x.end(), 0.0 );
			x[ largest ] = 1.0;
		}
		// Higham's alternating vector, the estimator's second lower bound.
		for ( std::size_t i = 0; i < n; ++i )
			x[ i ] = ( i % 2 == 0 ? 1.0 : -1.0 )
			         *( 1.0 + static_cast<double>( i )/static_cast<double>( n > 1 ? n - 1 : 1 ) );
		lastFactors->solveTransposed( x.data() );
		estimate = std::max( estimate, 2.0*oneNorm( x )/( 3.0*static_cast<double>( n ) ) );
		return lastScaledNorm*estimate;
	}

	void InverseBandSolution::applyKeptFactors( std::vector<double> &rhs ) const
	{
		if ( !lastFactors || rhs.size() != lastRowScales.size() )
			throw std::logic_error( "meq::InverseBandSolution::applyKeptFactors: no double-precision factors kept, "
			                        "or a right-hand side of another size" );
		for ( std::size_t row = 0; row < rhs.size(); ++row )
			rhs[ row ] /= lastRowScales[ row ];
		lastFactors->solve( rhs.data() );
	}

	void InverseBandSolution::solveJacobian( std::vector<double> &rhs ) const
	{
		if ( !factorsAtAnswer )
			throw std::logic_error( "meq::InverseBandSolution::solveJacobian: the band was solved by Newton-Krylov "
			                        "(MirrorBandNewtonKrylov) and its kept factors are another state's: its tangent "
			                        "is not served on them until meq::refactorInverseBand() makes them the answer's" );
		std::size_t const ns = sigmaAxis.size();
		if ( !lastFactors || rhs.size() != ( upDownSymmetric ? 2 : 1 )*lastRowScales.size() )
			throw std::logic_error( "meq::InverseBandSolution::solveJacobian: no double-precision factors kept, "
			                        "or a right-hand side of another size" );
		// Both equations' rows are even: each datum is its mean with its image's.
		if ( upDownSymmetric )
			rhs = blockwise( rhs, 1.0, [ ns ]( std::vector<double> const &v, double sign )
			                 { return upperHalfOf( v, ns, sign, 0.5 ); } );
		applyKeptFactors( rhs );
		if ( upDownSymmetric )
			rhs = blockwise( rhs, -1.0, [ ns ]( std::vector<double> const &v, double sign )
			                 { return withItsImage( v, ns, sign ); } );
	}

	void InverseBandSolution::solveJacobianTransposed( std::vector<double> &rhs ) const
	{
		std::size_t const ns = sigmaAxis.size();
		if ( !lastFactors || rhs.size() != ( upDownSymmetric ? 2 : 1 )*lastRowScales.size() )
			throw std::logic_error( "meq::InverseBandSolution::solveJacobianTransposed: no double-precision factors "
			                        "kept, or a right-hand side of another size" );
		if ( !factorsAtAnswer )
			throw std::logic_error( "meq::InverseBandSolution::solveJacobianTransposed: the band was solved by "
			                        "Newton-Krylov (MirrorBandNewtonKrylov) and its kept factors are another state's" );
		// solveJacobian()'s two maps transposed, in turn.
		if ( upDownSymmetric )
			rhs = blockwise( rhs, -1.0, [ ns ]( std::vector<double> const &v, double sign )
			                 { return upperHalfOf( v, ns, sign, 1.0 ); } );
		// J = S J_s, the rows scaled: J^T y = b is J_s^T z = b, y = S^-1 z.
		lastFactors->solveTransposed( rhs.data() );
		for ( std::size_t row = 0; row < rhs.size(); ++row )
			rhs[ row ] /= lastRowScales[ row ];
		if ( upDownSymmetric )
		{
			for ( double &y : rhs )
				y *= 0.5;
			rhs = blockwise( rhs, 1.0, [ ns ]( std::vector<double> const &v, double sign )
			                 { return withItsImage( v, ns, sign ); } );
		}
	}

	namespace
	{
		/// The rows each kind of datum enters, node by node: the flux's
		/// level rows and the source's equilibrium rows.
		void tangentRows( InverseBandSolution const &solution, std::vector<std::size_t> &fluxNodes,
		                  std::vector<std::size_t> &fluxRows, std::vector<std::size_t> &sourceNodes )
		{
			std::size_t const np = solution.psiAxis.size(), ns = solution.sigmaAxis.size(), n = np*ns;
			for ( std::size_t i = 0; i < np; ++i )
				for ( std::size_t j = 0; j < ns; ++j )
				{
					std::size_t const node = i*ns + j;
					switch ( kindOf( i, j, np, ns, solution.sigmaAxis.periodic, solution.sigmaAxis.interfaces ) )
					{
						case NodeKind::Edge:
							fluxNodes.push_back( node );
							fluxRows.push_back( node );
							break;
						case NodeKind::End:
							fluxNodes.push_back( node );
							fluxRows.push_back( n + node );
							break;
						case NodeKind::Interior:
							sourceNodes.push_back( node );
							break;
						default:
							break;
					}
				}
		}

		void refuseLaw( InverseBandProblem const &problem )
		{
			if ( problem.law )
				throw std::invalid_argument( "meq::inverseBandTangent: the problem's 1 - Delta and F are a law's, and the "
				                             "band has no tangent beside one" );
		}

		/*
		 * THE RESIDUAL'S DERIVATIVES IN THE EDGE LEVELS, EXACT, at fixed X.
		 * The levels enter four ways, all through psi_i = psi_a + w_b,i
		 * ( psi_b - psi_a ), w_b,i = ( 1 + xi_i )/2 and w_a,i = 1 - w_b,i:
		 *  - the flux rows read psi~( X ) - psi_i: -w_i;
		 *  - the psi derivative is 2/( psi_b - psi_a ) times the reference
		 *    one, so X_psi scales as 1/Delta, Delta = psi_b - psi_a. D scales
		 *    with it, a = |X_sigma|^2/( R D ) as Delta, b = X_sigma.X_psi/( R D )
		 *    not at all, so the divergence d_psi a - d_sigma b is unchanged
		 *    and g = R/D carries g div as Delta: d( g div )/d Delta = g div/Delta;
		 *  - F is read at psi_i: F_psi w_i;
		 *  - every other row (arc length, interfaces, ends' heights) reads
		 *    sigma derivatives and positions only: zero.
		 * The tangent and its transpose use the same two columns, so the pair
		 * is exactly adjoint.
		 */
		void levelColumns( InverseBandProblem const &problem, InverseBandSolution const &solution,
		                   std::vector<double> &inner, std::vector<double> &outer )
		{
			refuseLaw( problem );
			std::size_t const np = solution.psiAxis.size(), ns = solution.sigmaAxis.size(), n = np*ns;
			double const first = solution.psiAxis.nodes.front(), last = solution.psiAxis.nodes.back();
			double const width = last - first;
			std::vector<std::size_t> fluxNodes, fluxRows, sourceNodes;
			tangentRows( solution, fluxNodes, fluxRows, sourceNodes );
			auto weightOuter = [ & ]( std::size_t node ) { return ( solution.psiAxis.nodes[ node/ns ] - first )/width; };
			inner.assign( 2*n, 0.0 );
			outer.assign( 2*n, 0.0 );
			for ( std::size_t k = 0; k < fluxRows.size(); ++k )
			{
				double const w = weightOuter( fluxNodes[ k ] );
				inner[ fluxRows[ k ] ] = -( 1.0 - w );
				outer[ fluxRows[ k ] ] = -w;
			}
			if ( sourceNodes.empty() )
				return;
			if ( !problem.sourcePsiSlope )
				throw std::invalid_argument( "meq::inverseBandTangent: the edge levels move every interior node's psi, "
				                             "and the problem has no sourcePsiSlope to say how F moves with it" );
			// g div at fixed X: the residual's interior rows less F.
			std::vector<double> residual;
			inverseBandResidual( problem, solution.psiAxis, solution.sigmaAxis, solution.radius, solution.z, residual );
			std::vector<double> psi, sigma, radius, z, value, dFdR, dFdZ, dFdPsi;
			for ( std::size_t node : sourceNodes )
			{
				psi.push_back( solution.psiAxis.nodes[ node/ns ] );
				sigma.push_back( solution.sigmaAxis.nodes[ node%ns ] );
				radius.push_back( solution.radius[ node ] );
				z.push_back( solution.z[ node ] );
			}
			problem.source( psi, sigma, radius, z, value, dFdR, dFdZ );
			problem.sourcePsiSlope( psi, sigma, radius, z, dFdPsi );
			if ( value.size() != sourceNodes.size() || dFdPsi.size() != sourceNodes.size() )
				throw std::logic_error( "meq::inverseBandTangent: the source callbacks answered for "
				                        + std::to_string( value.size() ) + " and " + std::to_string( dFdPsi.size() )
				                        + " of " + std::to_string( sourceNodes.size() ) + " nodes" );
			for ( std::size_t k = 0; k < sourceNodes.size(); ++k )
			{
				std::size_t const node = sourceNodes[ k ];
				double const w = weightOuter( node );
				double const scaled = ( residual[ node ] - value[ k ] )/width;
				inner[ node ] = -scaled + dFdPsi[ k ]*( 1.0 - w );
				outer[ node ] = scaled + dFdPsi[ k ]*w;
			}
		}
	}

	void BandLawValues::resize( std::size_t count )
	{
		for ( std::vector<double> *one : { &tension, &tensionByRadius, &tensionByZ, &tensionByField, &tensionByPsi,
		                                   &source, &sourceByRadius, &sourceByZ, &sourceByField } )
			one->resize( count );
	}

	std::vector<std::size_t> inverseBandFluxNodes( InverseBandSolution const &solution )
	{
		std::vector<std::size_t> flux, rows, source;
		tangentRows( solution, flux, rows, source );
		return flux;
	}

	std::vector<std::size_t> inverseBandSourceNodes( InverseBandSolution const &solution )
	{
		std::vector<std::size_t> flux, rows, source;
		tangentRows( solution, flux, rows, source );
		return source;
	}

	std::vector<std::size_t> inverseBandUnsolvedNodes( InverseBandSolution const &solution )
	{
		std::vector<std::size_t> const solved = inverseBandSourceNodes( solution );
		std::vector<std::size_t> out;
		auto next = solved.begin();
		for ( std::size_t node = 0; node < solution.radius.size(); ++node )
			if ( next != solved.end() && *next == node )
				++next;
			else
				out.push_back( node );
		return out;
	}

	void inverseBandTangent( InverseBandProblem const &problem, InverseBandSolution const &solution,
	                         BandDataDirection const &direction, std::vector<double> &dRadius, std::vector<double> &dZ )
	{
		refuseLaw( problem );
		std::vector<std::size_t> fluxNodes, fluxRows, sourceNodes;
		tangentRows( solution, fluxNodes, fluxRows, sourceNodes );
		if ( direction.flux.size() != fluxNodes.size() || direction.source.size() != sourceNodes.size() )
			throw std::invalid_argument( "meq::inverseBandTangent: the direction has " + std::to_string( direction.flux.size() )
			                             + " flux and " + std::to_string( direction.source.size() )
			                             + " source values, where the band reads " + std::to_string( fluxNodes.size() )
			                             + " and " + std::to_string( sourceNodes.size() ) );
		std::size_t const n = solution.radius.size();
		// - R_data d(data): the flux rows read psi( X ) - level, the source rows + F.
		std::vector<double> rhs( 2*n, 0.0 );
		for ( std::size_t k = 0; k < fluxRows.size(); ++k )
			rhs[ fluxRows[ k ] ] -= direction.flux[ k ];
		for ( std::size_t k = 0; k < sourceNodes.size(); ++k )
			rhs[ sourceNodes[ k ] ] -= direction.source[ k ];
		if ( direction.psiInner != 0.0 || direction.psiOuter != 0.0 )
		{
			std::vector<double> inner, outer;
			levelColumns( problem, solution, inner, outer );
			for ( std::size_t m = 0; m < rhs.size(); ++m )
				rhs[ m ] -= inner[ m ]*direction.psiInner + outer[ m ]*direction.psiOuter;
		}
		solution.solveJacobian( rhs );
		dRadius.assign( rhs.begin(), rhs.begin() + static_cast<std::ptrdiff_t>( n ) );
		dZ.assign( rhs.begin() + static_cast<std::ptrdiff_t>( n ), rhs.end() );
	}

	BandDataDirection inverseBandTangentTranspose( InverseBandProblem const &problem,
	                                               InverseBandSolution const &solution,
	                                               std::vector<double> const &radiusBar,
	                                               std::vector<double> const &zBar )
	{
		std::size_t const n = solution.radius.size();
		if ( radiusBar.size() != n || zBar.size() != n )
			throw std::invalid_argument( "meq::inverseBandTangentTranspose: one cotangent value per node" );
		std::vector<std::size_t> fluxNodes, fluxRows, sourceNodes;
		tangentRows( solution, fluxNodes, fluxRows, sourceNodes );
		std::vector<double> y( radiusBar );
		y.insert( y.end(), zBar.begin(), zBar.end() );
		solution.solveJacobianTransposed( y );
		BandDataDirection bar;
		bar.flux.resize( fluxRows.size() );
		for ( std::size_t k = 0; k < fluxRows.size(); ++k )
			bar.flux[ k ] = -y[ fluxRows[ k ] ];
		bar.source.resize( sourceNodes.size() );
		for ( std::size_t k = 0; k < sourceNodes.size(); ++k )
			bar.source[ k ] = -y[ sourceNodes[ k ] ];
		std::vector<double> inner, outer;
		levelColumns( problem, solution, inner, outer );
		for ( std::size_t m = 0; m < y.size(); ++m )
		{
			bar.psiInner -= inner[ m ]*y[ m ];
			bar.psiOuter -= outer[ m ]*y[ m ];
		}
		return bar;
	}

	BandAxis chebyshevAxis( std::size_t count, double first, double last )
	{
		if ( count < 2 )
			throw std::invalid_argument( "meq::chebyshevAxis: at least two nodes" );
		if ( first == last || !std::isfinite( first ) || !std::isfinite( last ) )
			throw std::invalid_argument( "meq::chebyshevAxis: the interval must have two distinct, finite ends" );
		std::size_t const n = count - 1;
		BandAxis axis;
		axis.nodes.resize( count );
		axis.derivative.assign( count*count, 0.0 );
		double const half = 0.5*( last - first );
		for ( std::size_t j = 0; j < count; ++j )
		{
			double const xi = lobattoNode( j, n );
			axis.nodes[ j ] = ( j == 0 ) ? first : ( j == n ) ? last : first + half*( 1.0 + xi );
		}
		for ( std::size_t i = 0; i < count; ++i )
		{
			double sum = 0.0;
			for ( std::size_t j = 0; j < count; ++j )
			{
				if ( i == j )
					continue;
				// xi_i - xi_j = 2 sin( pi ( i + j )/( 2 n ) ) sin( pi ( i - j )/( 2 n ) ).
				double const di = static_cast<double>( i ), dj = static_cast<double>( j );
				double const nn = static_cast<double>( n );
				double const gap = 2.0*std::sin( pi*( di + dj )/( 2.0*nn ) )*std::sin( pi*( di - dj )/( 2.0*nn ) );
				double const entry = ( lobattoWeight( j, n )/lobattoWeight( i, n ) )/gap/half;
				axis.derivative[ i*count + j ] = entry;
				sum += entry;
			}
			axis.derivative[ i*count + i ] = -sum;
		}
		return axis;
	}

	std::vector<double> chebyshevCoefficients( std::vector<double> const &values )
	{
		std::size_t const count = values.size();
		if ( count < 2 )
			throw std::invalid_argument( "meq::chebyshevCoefficients: at least two values" );
		std::size_t const n = count - 1;
		std::vector<double> out( count, 0.0 );
		for ( std::size_t k = 0; k <= n; ++k )
		{
			double sum = 0.0;
			for ( std::size_t j = 0; j <= n; ++j )
			{
				double const w = ( j == 0 || j == n ) ? 0.5 : 1.0;
				// T_k at -cos( pi j/n ) is ( -1 )^k cos( pi k j/n ); k j reduced mod 2 n.
				std::size_t const phase = ( k*j ) % ( 2*n );
				sum += w*values[ j ]*std::cos( pi*static_cast<double>( phase )/static_cast<double>( n ) );
			}
			double const sign = ( k % 2 == 0 ) ? 1.0 : -1.0;
			out[ k ] = sign*2.0*sum/static_cast<double>( n );
		}
		out[ 0 ] *= 0.5;
		out[ n ] *= 0.5;
		return out;
	}

	std::vector<double> clenshawCurtisWeights( std::size_t count )
	{
		if ( count < 2 )
			throw std::invalid_argument( "meq::clenshawCurtisWeights: at least two nodes" );
		std::size_t const n = count - 1;
		double const nn = static_cast<double>( n );
		std::vector<double> w( count, 0.0 );
		std::vector<double> v( count, 1.0 );
		if ( n % 2 == 0 )
		{
			w[ 0 ] = w[ n ] = 1.0/( nn*nn - 1.0 );
			for ( std::size_t j = 1; j < n; ++j )
			{
				double const theta = pi*static_cast<double>( j )/nn;
				for ( std::size_t k = 1; k < n/2; ++k )
				{
					double const kk = static_cast<double>( k );
					v[ j ] -= 2.0*std::cos( 2.0*kk*theta )/( 4.0*kk*kk - 1.0 );
				}
				v[ j ] -= std::cos( nn*theta )/( nn*nn - 1.0 );
			}
		}
		else
		{
			w[ 0 ] = w[ n ] = 1.0/( nn*nn );
			for ( std::size_t j = 1; j < n; ++j )
			{
				double const theta = pi*static_cast<double>( j )/nn;
				for ( std::size_t k = 1; k <= ( n - 1 )/2; ++k )
				{
					double const kk = static_cast<double>( k );
					v[ j ] -= 2.0*std::cos( 2.0*kk*theta )/( 4.0*kk*kk - 1.0 );
				}
			}
		}
		for ( std::size_t j = 1; j < n; ++j )
			w[ j ] = 2.0*v[ j ]/nn;
		return w;
	}

	void BandAxis::domainOf( double at, std::size_t &first, std::size_t &last ) const
	{
		first = 0;
		last = nodes.size() - 1;
		bool const ascending = nodes.back() > nodes.front();
		for ( std::size_t left : interfaces )
		{
			bool const beyond = ascending ? at >= nodes[ left ] : at <= nodes[ left ];
			if ( beyond )
				first = left + 1;
			else
			{
				last = left;
				break;
			}
		}
	}

	double chebyshevInterpolate( BandAxis const &axis, std::vector<double> const &values, double at )
	{
		std::size_t first = 0, last = 0;
		axis.domainOf( at, first, last );
		std::size_t const n = last - first;
		double numerator = 0.0, denominator = 0.0;
		for ( std::size_t j = 0; j <= n; ++j )
		{
			double const gap = at - axis.nodes[ first + j ];
			if ( gap == 0.0 )
				return values[ first + j ];
			double const w = lobattoWeight( j, n )/gap;
			numerator += w*values[ first + j ];
			denominator += w;
		}
		return numerator/denominator;
	}

	BandAxis chebyshevDomainsAxis( std::size_t domains, std::size_t count, double first, double last )
	{
		if ( domains == 0 )
			throw std::invalid_argument( "meq::chebyshevDomainsAxis: at least one domain" );
		if ( domains == 1 )
			return chebyshevAxis( count, first, last );
		BandAxis axis;
		std::size_t const total = domains*count;
		axis.derivative.assign( total*total, 0.0 );
		for ( std::size_t d = 0; d < domains; ++d )
		{
			double const a = first + ( last - first )*static_cast<double>( d )/static_cast<double>( domains );
			double const b = ( d + 1 == domains )
				? last : first + ( last - first )*static_cast<double>( d + 1 )/static_cast<double>( domains );
			BandAxis const block = chebyshevAxis( count, a, b );
			std::size_t const offset = d*count;
			axis.nodes.insert( axis.nodes.end(), block.nodes.begin(), block.nodes.end() );
			for ( std::size_t i = 0; i < count; ++i )
				for ( std::size_t j = 0; j < count; ++j )
					axis.derivative[ ( offset + i )*total + offset + j ] = block.derivative[ i*count + j ];
			if ( d + 1 < domains )
				axis.interfaces.push_back( offset + count - 1 );
		}
		return axis;
	}

	std::vector<double> bandAxisWeights( BandAxis const &axis )
	{
		std::vector<double> out( axis.size(), 0.0 );
		std::size_t first = 0;
		std::vector<std::size_t> ends = axis.interfaces;
		ends.push_back( axis.size() - 1 );
		for ( std::size_t last : ends )
		{
			std::vector<double> const w = clenshawCurtisWeights( last - first + 1 );
			double const half = 0.5*std::abs( axis.nodes[ last ] - axis.nodes[ first ] );
			for ( std::size_t j = first; j <= last; ++j )
				out[ j ] = half*w[ j - first ];
			first = last + 1;
		}
		return out;
	}

	BandAxis inverseBandPsiAxis( InverseBandProblem const &problem, InverseBandOptions const &options )
	{
		return chebyshevAxis( options.psiNodes, problem.psiInner, problem.psiOuter );
	}

	BandAxis inverseBandSigmaAxis( InverseBandOptions const &options )
	{
		return chebyshevDomainsAxis( options.sigmaDomains > 0 ? options.sigmaDomains : 2, options.sigmaNodes,
		                             -1.0, 1.0 );
	}

	BandAxis inverseBandUpperHalf( BandAxis const &sigmaAxis )
	{
		std::size_t const ns = sigmaAxis.size(), domains = sigmaAxis.interfaces.size() + 1;
		if ( sigmaAxis.periodic || domains % 2 != 0 )
			throw std::invalid_argument( "meq::inverseBandUpperHalf: a band is halved at an interface at sigma = 0, so it "
			                             "takes two ends and an even number of sigma domains, not "
			                             + std::to_string( domains ) );
		std::size_t const first = ns/2, count = ns - first;
		BandAxis half;
		half.fromMidplane = true;
		half.nodes.assign( sigmaAxis.nodes.begin() + static_cast<std::ptrdiff_t>( first ), sigmaAxis.nodes.end() );
		half.derivative.resize( count*count );
		for ( std::size_t i = 0; i < count; ++i )
			for ( std::size_t j = 0; j < count; ++j )
				half.derivative[ i*count + j ] = sigmaAxis.derivative[ ( first + i )*ns + first + j ];
		for ( std::size_t left : sigmaAxis.interfaces )
			if ( left >= first )
				half.interfaces.push_back( left - first );
		return half;
	}

	InverseBandProblem upDownSymmetricProblem( InverseBandProblem problem )
	{
		// The points and their images, asked for in one batch.
		auto const withImages = []( std::vector<double> const &values, double sign )
		{
			std::vector<double> out( values );
			for ( double v : values )
				out.push_back( sign*v );
			return out;
		};
		// Each value's mean with its image's, or half its difference from it.
		auto const meanWithImage = []( std::vector<double> &values, double sign )
		{
			std::size_t const n = values.size()/2;
			for ( std::size_t m = 0; m < n; ++m )
				values[ m ] = 0.5*( values[ m ] + sign*values[ n + m ] );
			values.resize( n );
		};
		if ( problem.flux )
			problem.flux = [ flux = std::move( problem.flux ), withImages, meanWithImage ](
				std::vector<double> const &radius, std::vector<double> const &z, std::vector<double> &psi,
				std::vector<double> &dPsidR, std::vector<double> &dPsidZ )
			{
				flux( withImages( radius, 1.0 ), withImages( z, -1.0 ), psi, dPsidR, dPsidZ );
				meanWithImage( psi, 1.0 );
				meanWithImage( dPsidR, 1.0 );
				meanWithImage( dPsidZ, -1.0 );
			};
		if ( problem.source )
			problem.source = [ source = std::move( problem.source ), withImages, meanWithImage ](
				std::vector<double> const &psi, std::vector<double> const &sigma, std::vector<double> const &radius,
				std::vector<double> const &z, std::vector<double> &value, std::vector<double> &dFdR,
				std::vector<double> &dFdZ )
			{
				source( withImages( psi, 1.0 ), withImages( sigma, -1.0 ), withImages( radius, 1.0 ),
				        withImages( z, -1.0 ), value, dFdR, dFdZ );
				meanWithImage( value, 1.0 );
				meanWithImage( dFdR, 1.0 );
				meanWithImage( dFdZ, -1.0 );
			};
		if ( problem.law )
			problem.law = [ law = std::move( problem.law ), withImages, meanWithImage ](
				std::vector<double> const &psi, std::vector<double> const &sigma, std::vector<double> const &radius,
				std::vector<double> const &z, std::vector<double> const &field, BandLawValues &values )
			{
				law( withImages( psi, 1.0 ), withImages( sigma, -1.0 ), withImages( radius, 1.0 ),
				     withImages( z, -1.0 ), withImages( field, 1.0 ), values );
				for ( std::vector<double> *one : { &values.tension, &values.tensionByRadius, &values.tensionByField,
				                                   &values.tensionByPsi, &values.source, &values.sourceByRadius, &values.sourceByField } )
					meanWithImage( *one, 1.0 );
				meanWithImage( values.tensionByZ, -1.0 );
				meanWithImage( values.sourceByZ, -1.0 );
			};
		if ( problem.sourcePsiSlope )
			problem.sourcePsiSlope = [ slope = std::move( problem.sourcePsiSlope ), withImages, meanWithImage ](
				std::vector<double> const &psi, std::vector<double> const &sigma, std::vector<double> const &radius,
				std::vector<double> const &z, std::vector<double> &dFdPsi )
			{
				slope( withImages( psi, 1.0 ), withImages( sigma, -1.0 ), withImages( radius, 1.0 ),
				       withImages( z, -1.0 ), dFdPsi );
				meanWithImage( dFdPsi, 1.0 );
			};
		if ( problem.lowerEnd && problem.upperEnd )
		{
			auto const half = [ lower = std::move( problem.lowerEnd ), upper = std::move( problem.upperEnd ) ](
				double radius, double &z, double &slope )
			{
				double lowerZ = 0.0, lowerSlope = 0.0;
				lower( radius, lowerZ, lowerSlope );
				upper( radius, z, slope );
				z = 0.5*( z - lowerZ );
				slope = 0.5*( slope - lowerSlope );
			};
			problem.upperEnd = half;
			problem.lowerEnd = [ half ]( double radius, double &z, double &slope )
			{
				half( radius, z, slope );
				z = -z;
				slope = -slope;
			};
		}
		problem.upDownSymmetric = true;
		return problem;
	}

	BandEnd polygonEnd( std::vector<double> radius, std::vector<double> z )
	{
		if ( radius.empty() || radius.size() != z.size() )
			throw std::invalid_argument( "meq::polygonEnd: one or more vertices, as many heights as radii" );
		for ( std::size_t v = 1; v < radius.size(); ++v )
			if ( !( radius[ v ] > radius[ v - 1 ] ) )
				throw std::invalid_argument( "meq::polygonEnd: the vertices' R must ascend strictly" );
		return [ radius = std::move( radius ), z = std::move( z ) ]( double r, double &height, double &slope )
		{
			if ( radius.size() == 1 || r <= radius.front() )
			{
				height = z.front();
				slope = 0.0;
				return;
			}
			if ( r >= radius.back() )
			{
				height = z.back();
				slope = 0.0;
				return;
			}
			std::size_t const v = static_cast<std::size_t>(
				std::upper_bound( radius.begin(), radius.end(), r ) - radius.begin() );
			slope = ( z[ v ] - z[ v - 1 ] )/( radius[ v ] - radius[ v - 1 ] );
			height = z[ v - 1 ] + slope*( r - radius[ v - 1 ] );
		};
	}

	BandEnd splineEnd( std::vector<double> radius, std::vector<double> z )
	{
		if ( radius.size() < 3 )
			return polygonEnd( std::move( radius ), std::move( z ) );
		polygonEnd( radius, z );   // the same validation
		// Second derivatives, natural ends: the tridiagonal system by Thomas.
		std::size_t const n = radius.size();
		std::vector<double> m( n, 0.0 ), c( n, 0.0 ), d( n, 0.0 );
		for ( std::size_t i = 1; i + 1 < n; ++i )
		{
			double const h0 = radius[ i ] - radius[ i - 1 ], h1 = radius[ i + 1 ] - radius[ i ];
			double const rhs = 6.0*( ( z[ i + 1 ] - z[ i ] )/h1 - ( z[ i ] - z[ i - 1 ] )/h0 );
			double const diagonal = 2.0*( h0 + h1 ) - h0*c[ i - 1 ];
			c[ i ] = h1/diagonal;
			d[ i ] = ( rhs - h0*d[ i - 1 ] )/diagonal;
		}
		for ( std::size_t i = n - 2; i >= 1; --i )
			m[ i ] = d[ i ] - c[ i ]*m[ i + 1 ];
		return [ radius = std::move( radius ), z = std::move( z ), m = std::move( m ) ]( double r, double &height,
		                                                                                     double &slope )
		{
			if ( r <= radius.front() )
			{
				height = z.front();
				slope = 0.0;
				return;
			}
			if ( r >= radius.back() )
			{
				height = z.back();
				slope = 0.0;
				return;
			}
			std::size_t const v = static_cast<std::size_t>(
				std::upper_bound( radius.begin(), radius.end(), r ) - radius.begin() );
			double const h = radius[ v ] - radius[ v - 1 ];
			double const a = ( radius[ v ] - r )/h, b = ( r - radius[ v - 1 ] )/h;
			height = a*z[ v - 1 ] + b*z[ v ] + ( ( a*a*a - a )*m[ v - 1 ] + ( b*b*b - b )*m[ v ] )*h*h/6.0;
			slope = ( z[ v ] - z[ v - 1 ] )/h
			        + ( -( 3.0*a*a - 1.0 )*m[ v - 1 ] + ( 3.0*b*b - 1.0 )*m[ v ] )*h/6.0;
		};
	}

	void InverseBandSolution::at( double psi, double sigma, double &r, double &zOut ) const
	{
		std::size_t const np = psiAxis.size();
		std::size_t const ns = sigmaAxis.size();
		std::vector<double> alongR( np ), alongZ( np ), lineR( ns ), lineZ( ns );
		for ( std::size_t i = 0; i < np; ++i )
		{
			for ( std::size_t j = 0; j < ns; ++j )
			{
				lineR[ j ] = radius[ i*ns + j ];
				lineZ[ j ] = z[ i*ns + j ];
			}
			alongR[ i ] = chebyshevInterpolate( sigmaAxis, lineR, sigma );
			alongZ[ i ] = chebyshevInterpolate( sigmaAxis, lineZ, sigma );
		}
		r = chebyshevInterpolate( psiAxis, alongR, psi );
		zOut = chebyshevInterpolate( psiAxis, alongZ, psi );
	}

	void inverseBandResidual( InverseBandProblem const &problem, BandAxis const &psiAxis,
	                          BandAxis const &sigmaAxis, std::vector<double> const &radius,
	                          std::vector<double> const &z, std::vector<double> &residual,
	                          std::vector<double> *jacobian )
	{
		WorkingAxis<double> const p = working<double>( psiAxis );
		WorkingAxis<double> const s = working<double>( sigmaAxis );
		evaluate( problem, p, s, sigmaAxis.periodic, radius, z, residual, jacobian, bandThreads( InverseBandOptions() ) );
	}

	namespace
	{
		/// The rays' contours at @a levels, psi-major over @a sigmaAxis's nodes.
		void linesAtLevels( InverseBandProblem const &problem, std::vector<double> const &levels,
		                    BandAxis const &sigmaAxis, BandWarmStartOptions const &options,
		                    std::vector<double> &radius, std::vector<double> &z )
		{
			if ( !( options.radiusHigh > options.radiusLow ) )
				throw std::invalid_argument( "meq::inverseBandWarmStart: the R bracket must have low < high" );
			if ( sigmaAxis.periodic )
				throw std::invalid_argument( "meq::inverseBandWarmStart: the rays run between two ends, and a "
				                             "periodic sigma axis has none" );
			std::size_t const np = levels.size();
			std::size_t const ns = sigmaAxis.size();
			// A symmetric problem's rays are its upper half's, and the lower
			// half their image.
			bool const halved = problem.upDownSymmetric && ns % 2 == 0;
			std::size_t const samples = options.raySamples > 0 ? options.raySamples : 2*np + 1;
			if ( samples < 2 )
				throw std::invalid_argument( "meq::inverseBandWarmStart: at least two samples per ray" );

			// The ends first: each line's node on each end curve.
			std::vector<RayTarget> ends;
			for ( std::size_t i = 0; i < np; ++i )
				for ( std::size_t e = 0; e < 2; ++e )
					ends.push_back( RayTarget{ levels[ i ], e == 0 ? problem.lowerEnd : problem.upperEnd, i,
					                           e == 0 ? 0 : ns - 1 } );
			std::vector<double> const endR = rootAlongRays( problem.flux, ends, options.radiusLow,
			                                                options.radiusHigh, samples );

			radius.assign( np*ns, 0.0 );
			z.assign( np*ns, 0.0 );
			std::vector<RayTarget> rays;
			for ( std::size_t i = 0; i < np; ++i )
			{
				double lowerZ = 0.0, upperZ = 0.0, slope = 0.0;
				problem.lowerEnd( endR[ 2*i ], lowerZ, slope );
				problem.upperEnd( endR[ 2*i + 1 ], upperZ, slope );
				radius[ i*ns ] = endR[ 2*i ];
				z[ i*ns ] = lowerZ;
				radius[ i*ns + ns - 1 ] = endR[ 2*i + 1 ];
				z[ i*ns + ns - 1 ] = upperZ;
				for ( std::size_t j = halved ? ns/2 : 1; j + 1 < ns; ++j )
				{
					double const height = 0.5*( lowerZ + upperZ ) + 0.5*( upperZ - lowerZ )*sigmaAxis.nodes[ j ];
					z[ i*ns + j ] = height;
					rays.push_back( RayTarget{ levels[ i ],
					                           [ height ]( double, double &zz, double &dz )
					                           {
						                           zz = height;
						                           dz = 0.0;
					                           },
					                           i, j } );
				}
			}
			if ( rays.empty() )
				return;
			std::vector<double> const rayR = rootAlongRays( problem.flux, rays, options.radiusLow,
			                                                options.radiusHigh, samples );
			for ( std::size_t t = 0; t < rays.size(); ++t )
				radius[ rays[ t ].line*ns + rays[ t ].node ] = rayR[ t ];
			if ( halved )
				for ( std::size_t i = 0; i < np; ++i )
					for ( std::size_t j = 0; j < ns/2; ++j )
					{
						radius[ i*ns + j ] = radius[ i*ns + ns - 1 - j ];
						z[ i*ns + j ] = -z[ i*ns + ns - 1 - j ];
					}
		}
	}

	void inverseBandWarmStart( InverseBandProblem const &problem, BandAxis const &psiAxis,
	                           BandAxis const &sigmaAxis, BandWarmStartOptions const &options,
	                           std::vector<double> &radius, std::vector<double> &z )
	{
		linesAtLevels( problem, psiAxis.nodes, sigmaAxis, options, radius, z );
	}

	void inverseBandLine( InverseBandProblem const &problem, BandAxis const &sigmaAxis, double level,
	                      BandWarmStartOptions const &options, std::vector<double> &radius,
	                      std::vector<double> &z )
	{
		linesAtLevels( problem, { level }, sigmaAxis, options, radius, z );
	}

	void bandTails( InverseBandSolution const &solution, double &psiTail, double &sigmaTail )
	{
		std::size_t const np = solution.psiAxis.size();
		std::size_t const ns = solution.sigmaAxis.size();
		std::vector<std::size_t> starts{ 0 };
		for ( std::size_t left : solution.sigmaAxis.interfaces )
			starts.push_back( left + 1 );
		starts.push_back( ns );
		psiTail = 0.0;
		sigmaTail = 0.0;
		for ( std::size_t d = 0; d + 1 < starts.size(); ++d )
		{
			std::size_t const width = starts[ d + 1 ] - starts[ d ];
			for ( int which = 0; which < 2; ++which )
			{
				std::vector<double> const &all = which == 0 ? solution.radius : solution.z;
				std::vector<double> block( np*width );
				for ( std::size_t i = 0; i < np; ++i )
					for ( std::size_t j = 0; j < width; ++j )
						block[ i*width + j ] = all[ i*ns + starts[ d ] + j ];
				std::vector<double> inPsi, inSigma;
				chebyshevDecay( chebyshevCoefficients2D( block, np, width ), np, width, inPsi, inSigma );
				std::size_t const topPsi = std::max<std::size_t>( 2, np/4 );
				std::size_t const topSigma = std::max<std::size_t>( 2, width/4 );
				for ( std::size_t k = np - topPsi; k < np; ++k )
					psiTail = std::max( psiTail, inPsi[ k ] );
				for ( std::size_t l = width - topSigma; l < width; ++l )
					sigmaTail = std::max( sigmaTail, inSigma[ l ] );
			}
		}
		psiTail /= solution.extent;
		sigmaTail /= solution.extent;
	}

	InverseBandSolution solveInverseBand( InverseBandProblem const &problem, InverseBandOptions const &options,
	                                      BandWarmStartOptions const &rays )
	{
		std::size_t const start = options.startNodes > 0 ? options.startNodes : inverseBandStartNodes;
		std::size_t const cap = options.maxNodes > 0 ? options.maxNodes : inverseBandMaxNodes;
		double const tolerance = options.tailTolerance > 0.0 ? options.tailTolerance
		                                                  : 1.0e-2*( options.accuracyTarget > 0.0 ? options.accuracyTarget
		                                                                                           : bandAccuracyTarget );
		double const gapFraction = options.gapFraction > 0.0 ? options.gapFraction : 0.1;
		double const gapHold = options.gapHold > 0.0 ? options.gapHold : 0.25;
		if ( start < 3 || cap < start || !( options.tailTolerance >= 0.0 ) || !( options.gapFraction >= 0.0 )
		     || !( options.gapHold >= 0.0 ) )
			throw std::invalid_argument( "meq::solveInverseBand: the ladder needs 3 <= startNodes <= maxNodes and "
			                             "a tail tolerance and gap fraction >= 0" );
		// The worst node's distance from the flux's contour of its level.
		auto gapOf = [ & ]( InverseBandSolution const &solved )
		{
			std::vector<double> psi, dR, dZ;
			problem.flux( solved.radius, solved.z, psi, dR, dZ );
			std::size_t const ns = solved.sigmaAxis.size();
			double worst = 0.0;
			for ( std::size_t m = 0; m < psi.size(); ++m )
				worst = std::max( worst, std::abs( psi[ m ] - solved.psiAxis.nodes[ m/ns ] )/std::hypot( dR[ m ], dZ[ m ] ) );
			return worst/solved.extent;
		};
		bool const freePsi = options.psiNodes == 0;
		bool const freeSigma = options.sigmaNodes == 0;
		InverseBandOptions rung = options;
		rung.psiNodes = freePsi ? start : options.psiNodes;
		rung.sigmaNodes = freeSigma ? start : options.sigmaNodes;

		std::vector<InverseBandRung> ladder;
		std::vector<double> radius, z;

		/*
		 * A RUNG WHOSE NEWTON FAILS IS TOO COARSE TO HOLD THE ANSWER: there is
		 * no discrete solution near the start at those counts (GF1's midplane
		 * current at nine nodes a half). Every free direction is refined and
		 * the rung tried again from the same kind of start, until the counts
		 * reach the cap, where the failure is the ladder's.
		 */
		auto grow = [ & ]( InverseBandOptions &counts )
		{
			bool grown = false;
			if ( freePsi && 2*counts.psiNodes - 1 <= cap )
			{
				counts.psiNodes = 2*counts.psiNodes - 1;
				grown = true;
			}
			if ( freeSigma && 2*counts.sigmaNodes - 1 <= cap )
			{
				counts.sigmaNodes = 2*counts.sigmaNodes - 1;
				grown = true;
			}
			return grown;
		};
		auto failed = [ & ]( InverseBandOptions const &counts )
		{
			InverseBandRung rung;
			rung.psiNodes = counts.psiNodes;
			rung.sigmaNodes = counts.sigmaNodes;
			rung.psiTail = rung.sigmaTail = rung.gap = std::numeric_limits<double>::infinity();
			ladder.push_back( rung );
		};
		InverseBandSolution solution;
		InverseBandTimings spent;
		while ( true )
		{
			Clock::time_point const warm = Clock::now();
			double const warmCpu = cpuNow();
			inverseBandWarmStart( problem, inverseBandPsiAxis( problem, rung ), inverseBandSigmaAxis( rung ), rays,
			                      radius, z );
			spent.warmStart += secondsSince( warm );
			spent.warmStartCpu += cpuNow() - warmCpu;
			try
			{
				solution = solveInverseBand( problem, rung, radius, z );
				spent.add( solution.timings );
				break;
			}
			catch ( std::runtime_error const & )
			{
				InverseBandOptions next = rung;
				if ( !grow( next ) )
					throw;
				failed( rung );
				rung = next;
			}
		}
		bool stalledPsi = !freePsi, stalledSigma = !freeSigma;
		// THE DELIVERED STOP (InverseBandOptions::delivered): each direction's
		// last change, infinite until a rung that refined it is read.
		bool const delivering = static_cast<bool>( options.delivered );
		double const deliveredTolerance = ( options.deliveredShare > 0.0 ? options.deliveredShare : 0.1 )
		                                  *( options.accuracyTarget > 0.0 ? options.accuracyTarget : bandAccuracyTarget );
		double psiChange = std::numeric_limits<double>::infinity(), sigmaChange = psiChange;
		// And the change before it, infinite until two rungs have refined it.
		double psiBefore = psiChange, sigmaBefore = psiChange;
		// A DIRECTION HELD AT THE CAP HOLDS THE OTHER: whether @a change,
		// falling once more as it last fell from @a before, would be under a
		// tenth of @a held, the change the held direction is left with. The
		// band misses by that whatever the other's count, and the rung not
		// taken is the largest, both directions at the cap.
		auto foreseenUnder = []( double change, double before, double held )
		{
			return std::isfinite( before ) && std::isfinite( change )
			       && change*std::min( 1.0, change/before ) <= 0.1*held;
		};
		std::vector<std::vector<double>> lastDelivered;
		// Each direction's last change's group and entry, for the record
		// when the cap stops it unmet.
		std::size_t worstGroup = 0, worstEntry = 0;
		std::size_t worstSize = 0;
		std::array<std::size_t, 3> psiWhere{}, sigmaWhere{};
		auto changeOf = [ & ]( std::vector<std::vector<double>> const &now )
		{
			if ( now.size() != lastDelivered.size() )
				throw std::logic_error( "meq::solveInverseBand: the delivered quantities' groups changed between rungs" );
			double worst = 0.0;
			for ( std::size_t g = 0; g < now.size(); ++g )
			{
				if ( now[ g ].size() != lastDelivered[ g ].size() )
					throw std::logic_error( "meq::solveInverseBand: delivered group " + std::to_string( g )
					                        + " changed its size between rungs, " + std::to_string( lastDelivered[ g ].size() )
					                        + " to " + std::to_string( now[ g ].size() ) );
				double big = 0.0, moved = 0.0;
				std::size_t where = 0;
				for ( std::size_t i = 0; i < now[ g ].size(); ++i )
				{
					big = std::max( big, std::abs( now[ g ][ i ] ) );
					if ( std::abs( now[ g ][ i ] - lastDelivered[ g ][ i ] ) > moved )
					{
						moved = std::abs( now[ g ][ i ] - lastDelivered[ g ][ i ] );
						where = i;
					}
				}
				if ( ( big > 0.0 ? moved/big : moved ) > worst )
				{
					worst = big > 0.0 ? moved/big : moved;
					worstGroup = g;
					worstEntry = where;
					worstSize = now[ g ].size();
				}
				if ( std::getenv( "MEQ_PROBE_BAND" ) ) // PROBE: each group's change and where
					std::printf( "PROBE band group %zu: change %.3e of its largest, worst at %zu of %zu\n", g,
					             big > 0.0 ? moved/big : moved, where, now[ g ].size() );
			}
			return worst;
		};
		while ( true )
		{
			InverseBandRung here;
			here.psiNodes = rung.psiNodes;
			here.sigmaNodes = rung.sigmaNodes;
			here.newtonSteps = solution.steps.size();
			bandTails( solution, here.psiTail, here.sigmaTail );
			if ( delivering )
			{
				std::vector<std::vector<double>> now = options.delivered( solution );
				if ( !lastDelivered.empty() )
				{
					InverseBandRung const &last = ladder.back();
					if ( std::getenv( "MEQ_PROBE_BAND" ) ) // PROBE
						std::printf( "PROBE band rung %zu x %zu against %zu x %zu\n", here.psiNodes, here.sigmaNodes,
						             last.psiNodes, last.sigmaNodes );
					here.deliveredChange = changeOf( now );
					if ( here.psiNodes != last.psiNodes )
					{
						psiBefore = psiChange;
						psiChange = here.deliveredChange;
						psiWhere = { worstGroup, worstEntry, worstSize };
					}
					if ( here.sigmaNodes != last.sigmaNodes )
					{
						sigmaBefore = sigmaChange;
						sigmaChange = here.deliveredChange;
						sigmaWhere = { worstGroup, worstEntry, worstSize };
					}
				}
				lastDelivered = std::move( now );
			}
			Clock::time_point const gapStart = Clock::now();
			double const gapCpu = cpuNow();
			here.gap = gapOf( solution );
			spent.flux += secondsSince( gapStart );
			spent.fluxCpu += cpuNow() - gapCpu;
			// THE DATA'S OWN ERROR: a gap that held from the last rung is the
			// data's, not the band's truncation, and a direction whose tail is
			// below a fraction of it is resolved past what the data can tell. A
			// tail alone cannot say so on a coarse rung, where the coefficients
			// still decay slowly and the truncation is many times the last of
			// them; that is what the gap's holding answers.
			bool const trusted = !ladder.empty() && std::abs( here.gap - ladder.back().gap ) <= gapHold*here.gap;
			bool const psiResolved = trusted && here.psiTail <= gapFraction*here.gap;
			bool const sigmaResolved = trusted && here.sigmaTail <= gapFraction*here.gap;
			if ( !ladder.empty() )
			{
				// A refined direction whose tail did not fall fourfold has met
				// its data's smoothness: it stays where it is.
				InverseBandRung const &last = ladder.back();
				if ( here.psiNodes != last.psiNodes && here.psiTail > 0.25*last.psiTail )
					stalledPsi = true;
				if ( here.sigmaNodes != last.sigmaNodes && here.sigmaTail > 0.25*last.sigmaTail )
					stalledSigma = true;
			}
			ladder.push_back( here );
			// A tail is read only from a direction's second rung on: at the
			// first its last coefficients are too few to say the decay has set
			// in, and a slot reads many times them.
			std::size_t const second = std::min( 2*start - 1, cap );
			bool refinePsi = freePsi && rung.psiNodes < second;
			bool refineSigma = freeSigma && rung.sigmaNodes < second;
			if ( delivering )
			{
				// Every free direction reaches its second rung, as above; then
				// a direction refines while its delivered change is above the
				// target's share, the cap allows it, and the other is not held
				// at the cap by a change this one's would be lost under.
				bool const psiAsks = freePsi && psiChange > deliveredTolerance;
				bool const sigmaAsks = freeSigma && sigmaChange > deliveredTolerance;
				bool const psiHeld = psiAsks && 2*rung.psiNodes - 1 > cap;
				bool const sigmaHeld = sigmaAsks && 2*rung.sigmaNodes - 1 > cap;
				refinePsi = refinePsi || ( psiAsks && !psiHeld
				                           && !( sigmaHeld && foreseenUnder( psiChange, psiBefore, sigmaChange ) ) );
				refineSigma = refineSigma || ( sigmaAsks && !sigmaHeld
				                               && !( psiHeld && foreseenUnder( sigmaChange, sigmaBefore, psiChange ) ) );
			}
			else
			{
				refinePsi = refinePsi
				            || ( !psiResolved && !stalledPsi && here.psiTail > tolerance && 2*rung.psiNodes - 1 <= cap );
				refineSigma = refineSigma
				              || ( !sigmaResolved && !stalledSigma && here.sigmaTail > tolerance
				                   && 2*rung.sigmaNodes - 1 <= cap );
			}
			// ONE DIRECTION A RUNG, THE FARTHER: doubling both multiplies the
			// LU by 64, and the other's tail (or delivered change) is read
			// again on the next rung.
			if ( refinePsi && refineSigma && rung.psiNodes >= second && rung.sigmaNodes >= second )
			{
				bool const psiFarther = delivering ? psiChange >= sigmaChange : here.psiTail >= here.sigmaTail;
				if ( psiFarther )
					refineSigma = false;
				else
					refinePsi = false;
			}
			if ( !refinePsi && !refineSigma )
				break;
			InverseBandOptions next = rung;
			if ( refinePsi )
				next.psiNodes = 2*rung.psiNodes - 1;
			if ( refineSigma )
				next.sigmaNodes = 2*rung.sigmaNodes - 1;
			BandAxis const psiAxis = inverseBandPsiAxis( problem, next );
			BandAxis const sigmaAxis = inverseBandSigmaAxis( next );
			radius.assign( psiAxis.size()*sigmaAxis.size(), 0.0 );
			z.assign( radius.size(), 0.0 );
			for ( std::size_t i = 0; i < psiAxis.size(); ++i )
				for ( std::size_t j = 0; j < sigmaAxis.size(); ++j )
					solution.at( psiAxis.nodes[ i ], sigmaAxis.nodes[ j ], radius[ i*sigmaAxis.size() + j ],
					             z[ i*sigmaAxis.size() + j ] );
			// An interface pair is one point: the left domain's value at both.
			for ( std::size_t left : sigmaAxis.interfaces )
				for ( std::size_t i = 0; i < psiAxis.size(); ++i )
				{
					radius[ i*sigmaAxis.size() + left + 1 ] = radius[ i*sigmaAxis.size() + left ];
					z[ i*sigmaAxis.size() + left + 1 ] = z[ i*sigmaAxis.size() + left ];
				}
			try
			{
				InverseBandSolution refined = solveInverseBand( problem, next, radius, z );
				spent.add( refined.timings );
				solution = std::move( refined );
			}
			catch ( std::runtime_error const & )
			{
				// Keep the last rung that solved: its answer stands.
				failed( next );
				break;
			}
			rung = next;
		}
		if ( std::getenv( "MEQ_PROBE_BAND" ) ) // PROBE: the ladder's rungs
		{
			for ( InverseBandRung const &r : ladder )
				std::printf( "PROBE band rung psi %zu sigma %zu: psiTail %.3e sigmaTail %.3e gap %.3e delivered %.3e "
				             "(tolerance %.3e, delivered %.3e)\n",
				             r.psiNodes, r.sigmaNodes, r.psiTail, r.sigmaTail, r.gap, r.deliveredChange, tolerance,
				             delivering ? deliveredTolerance : 0.0 );
			std::fflush( stdout );
		}
		// A free direction the cap (or a failed rung) stopped with its last
		// change above the tolerance: the stop is unmet, and says so.
		if ( delivering )
		{
			solution.deliveredTolerance = deliveredTolerance;
			// The direction held at the cap, where the other stopped short of
			// it for being lost under that one's change; else the larger.
			bool const psiHeld = freePsi && psiChange > deliveredTolerance && 2*rung.psiNodes - 1 > cap;
			bool const sigmaHeld = freeSigma && sigmaChange > deliveredTolerance && 2*rung.sigmaNodes - 1 > cap;
			bool const psiReported = psiHeld != sigmaHeld ? psiHeld : psiChange >= ( freeSigma ? sigmaChange : 0.0 );
			if ( freePsi && psiChange > deliveredTolerance && psiReported )
			{
				solution.unmetDeliveredChange = psiChange;
				solution.unmetGroup = psiWhere[ 0 ];
				solution.unmetEntry = psiWhere[ 1 ];
				solution.unmetGroupSize = psiWhere[ 2 ];
			}
			else if ( freeSigma && sigmaChange > deliveredTolerance )
			{
				solution.unmetDeliveredChange = sigmaChange;
				solution.unmetGroup = sigmaWhere[ 0 ];
				solution.unmetEntry = sigmaWhere[ 1 ];
				solution.unmetGroupSize = sigmaWhere[ 2 ];
			}
		}
		solution.rungs = std::move( ladder );
		solution.timings = spent;
		return solution;
	}

	InverseBandSolution solveInverseBand( InverseBandProblem const &problem, InverseBandOptions const &options,
	                                      std::vector<double> radius, std::vector<double> z )
	{
		if ( options.psiNodes < 3 || options.sigmaNodes < 3 )
			throw std::invalid_argument( "meq::solveInverseBand: at least three nodes in psi and in sigma" );
		if ( !( options.stepTolerance >= 0.0 ) || !( options.dataEpsilon >= 0.0 ) || !( options.accuracyTarget >= 0.0 )
		     || options.maxIterations < 0
		     || options.maxHalvings < 0 )
			throw std::invalid_argument( "meq::solveInverseBand: a tolerance or count is negative" );
		if ( problem.psiInner == problem.psiOuter )
			throw std::invalid_argument( "meq::solveInverseBand: the band's two edges carry one flux" );
		if ( !problem.flux || !( problem.source || problem.law ) || !problem.lowerEnd || !problem.upperEnd )
			throw std::invalid_argument( "meq::solveInverseBand: the problem lacks its flux, source or an end" );
		if ( problem.source && problem.law )
			throw std::invalid_argument( "meq::solveInverseBand: the problem states both a source and a law" );
		BandAxis const psiAxis = inverseBandPsiAxis( problem, options );
		BandAxis const sigmaAxis = inverseBandSigmaAxis( options );
		std::size_t const n = psiAxis.size()*sigmaAxis.size();
		if ( radius.size() != n || z.size() != n )
			throw std::invalid_argument( "meq::solveInverseBand: the start has " + std::to_string( radius.size() )
			                             + " nodes, not psiNodes x sigmaDomains sigmaNodes = " + std::to_string( n ) );
		auto const solved = [ & ]( BandAxis const &along, std::vector<double> const &r, std::vector<double> const &height )
		{
			return options.precision == BandPrecision::Single
				? newton<float>( problem, options, psiAxis, along, r, height )
				: newton<double>( problem, options, psiAxis, along, r, height );
		};
		std::size_t const ns = sigmaAxis.size();
		InverseBandSolution out;
		if ( problem.upDownSymmetric )
		{
			// THE UPPER HALF, AND ITS IMAGE.
			out = solved( inverseBandUpperHalf( sigmaAxis ), upperHalfOf( radius, ns, 1.0, 0.5 ),
			              upperHalfOf( z, ns, -1.0, 0.5 ) );
			out.upDownSymmetric = true;
			out.sigmaAxis = sigmaAxis;
			out.radius = withItsImage( out.radius, ns, 1.0 );
			out.z = withItsImage( out.z, ns, -1.0 );
			out.jacobian = withItsImage( out.jacobian, ns, 1.0 );
			for ( double &length : out.length )
				length *= 2.0;
		}
		else
			out = solved( sigmaAxis, radius, z );
		InverseBandRung only;
		only.psiNodes = options.psiNodes;
		only.sigmaNodes = options.sigmaNodes;
		only.newtonSteps = out.steps.size();
		bandTails( out, only.psiTail, only.sigmaTail );
		out.rungs.push_back( only );
		return out;
	}

	std::vector<double> chebyshevCoefficients2D( std::vector<double> const &values, std::size_t psiNodes,
	                                             std::size_t sigmaNodes )
	{
		if ( values.size() != psiNodes*sigmaNodes )
			throw std::invalid_argument( "meq::chebyshevCoefficients2D: psiNodes x sigmaNodes values" );
		std::vector<double> rows( values.size() );
		std::vector<double> line( sigmaNodes );
		for ( std::size_t i = 0; i < psiNodes; ++i )
		{
			std::copy( values.begin() + static_cast<std::ptrdiff_t>( i*sigmaNodes ),
			           values.begin() + static_cast<std::ptrdiff_t>( ( i + 1 )*sigmaNodes ), line.begin() );
			std::vector<double> const c = chebyshevCoefficients( line );
			std::copy( c.begin(), c.end(), rows.begin() + static_cast<std::ptrdiff_t>( i*sigmaNodes ) );
		}
		std::vector<double> out( values.size() );
		std::vector<double> column( psiNodes );
		for ( std::size_t l = 0; l < sigmaNodes; ++l )
		{
			for ( std::size_t i = 0; i < psiNodes; ++i )
				column[ i ] = rows[ i*sigmaNodes + l ];
			std::vector<double> const c = chebyshevCoefficients( column );
			for ( std::size_t k = 0; k < psiNodes; ++k )
				out[ k*sigmaNodes + l ] = c[ k ];
		}
		return out;
	}

	void chebyshevDecay( std::vector<double> const &coefficients, std::size_t psiNodes, std::size_t sigmaNodes,
	                     std::vector<double> &inPsi, std::vector<double> &inSigma )
	{
		inPsi.assign( psiNodes, 0.0 );
		inSigma.assign( sigmaNodes, 0.0 );
		for ( std::size_t k = 0; k < psiNodes; ++k )
			for ( std::size_t l = 0; l < sigmaNodes; ++l )
			{
				double const c = std::abs( coefficients[ k*sigmaNodes + l ] );
				inPsi[ k ] = std::max( inPsi[ k ], c );
				inSigma[ l ] = std::max( inSigma[ l ], c );
			}
	}
	namespace
	{
		/// The barycentric interpolation weights at @a at over its domain's
		/// nodes, first to last: values . weights is chebyshevInterpolate().
		void interpolationWeights( BandAxis const &axis, double at, std::size_t &first, std::vector<double> &weights )
		{
			std::size_t last = 0;
			axis.domainOf( at, first, last );
			std::size_t const n = last - first;
			weights.assign( n + 1, 0.0 );
			double denominator = 0.0;
			for ( std::size_t j = 0; j <= n; ++j )
			{
				double const gap = at - axis.nodes[ first + j ];
				if ( gap == 0.0 )
				{
					weights.assign( n + 1, 0.0 );
					weights[ j ] = 1.0;
					return;
				}
				weights[ j ] = lobattoWeight( j, n )/gap;
				denominator += weights[ j ];
			}
			for ( double &w : weights )
				w /= denominator;
		}
	}

	std::vector<double> bandInterpolationWeights( BandAxis const &axis, double at )
	{
		std::size_t first = 0;
		std::vector<double> local, out( axis.size(), 0.0 );
		interpolationWeights( axis, at, first, local );
		std::copy( local.begin(), local.end(), out.begin() + static_cast<std::ptrdiff_t>( first ) );
		return out;
	}

	namespace
	{
		/// One point's place in the band: its psi weights over every psi node
		/// and its sigma weights over its domain's nodes from sigmaFirst.
		struct BandPoint
		{
			std::vector<double> across, along;
			std::size_t sigmaFirst = 0;

			BandPoint( InverseBandSolution const &band, double psi, double sigma )
			{
				std::size_t psiFirst = 0;
				interpolationWeights( band.psiAxis, psi, psiFirst, across );
				interpolationWeights( band.sigmaAxis, sigma, sigmaFirst, along );
			}

			double of( std::vector<double> const &values, std::size_t ns ) const
			{
				double sum = 0.0;
				for ( std::size_t k = 0; k < across.size(); ++k )
				{
					if ( across[ k ] == 0.0 )
						continue;
					double inner = 0.0;
					for ( std::size_t l = 0; l < along.size(); ++l )
						inner += along[ l ]*values[ k*ns + sigmaFirst + l ];
					sum += across[ k ]*inner;
				}
				return sum;
			}

			void spread( double bar, std::vector<double> &values, std::size_t ns ) const
			{
				for ( std::size_t k = 0; k < across.size(); ++k )
					for ( std::size_t l = 0; l < along.size(); ++l )
						values[ k*ns + sigmaFirst + l ] += bar*across[ k ]*along[ l ];
			}
		};

		/// X and its first derivatives at every node, psi-major.
		struct BandSlopes
		{
			std::vector<double> rp, zp, rs, zs;

			explicit BandSlopes( InverseBandSolution const &band )
			{
				std::size_t const np = band.psiAxis.size(), ns = band.sigmaAxis.size();
				rp.assign( np*ns, 0.0 );
				zp.assign( np*ns, 0.0 );
				rs.assign( np*ns, 0.0 );
				zs.assign( np*ns, 0.0 );
				for ( std::size_t i = 0; i < np; ++i )
					for ( std::size_t j = 0; j < ns; ++j )
					{
						for ( std::size_t k = 0; k < np; ++k )
						{
							rp[ i*ns + j ] += band.psiAxis.derivative[ i*np + k ]*band.radius[ k*ns + j ];
							zp[ i*ns + j ] += band.psiAxis.derivative[ i*np + k ]*band.z[ k*ns + j ];
						}
						for ( std::size_t l = 0; l < ns; ++l )
						{
							rs[ i*ns + j ] += band.sigmaAxis.derivative[ j*ns + l ]*band.radius[ i*ns + l ];
							zs[ i*ns + j ] += band.sigmaAxis.derivative[ j*ns + l ]*band.z[ i*ns + l ];
						}
					}
			}
		};
	}

	BandCoordinates bandCoordinatesAt( InverseBandSolution const &band, std::vector<double> const &radius,
	                                   std::vector<double> const &z, double accuracyTarget )
	{
		if ( radius.size() != z.size() )
			throw std::invalid_argument( "meq::bandCoordinatesAt: as many heights as radii" );
		if ( !( accuracyTarget >= 0.0 ) )
			throw std::invalid_argument( "meq::bandCoordinatesAt: the accuracy target must be non-negative" );
		std::size_t const np = band.psiAxis.size(), ns = band.sigmaAxis.size();
		double const psiA = band.psiAxis.nodes.front(), psiB = band.psiAxis.nodes.back();
		double const width = psiB - psiA;
		double const tolerance = bandStepToleranceFor( accuracyTarget > 0.0 ? accuracyTarget : bandAccuracyTarget );
		BandSlopes const slopes( band );
		double extent = 0.0;
		for ( std::size_t m = 0; m < np*ns; ++m )
			extent = std::max( { extent, std::abs( band.radius[ m ] ), std::abs( band.z[ m ] ) } );

		BandCoordinates out;
		out.psi.resize( radius.size() );
		out.sigma.resize( radius.size() );
		for ( std::size_t p = 0; p < radius.size(); ++p )
		{
			// From the nearest node.
			std::size_t nearest = 0;
			double best = std::numeric_limits<double>::infinity();
			for ( std::size_t m = 0; m < np*ns; ++m )
			{
				double const d = std::hypot( band.radius[ m ] - radius[ p ], band.z[ m ] - z[ p ] );
				if ( d < best )
				{
					best = d;
					nearest = m;
				}
			}
			double psi = band.psiAxis.nodes[ nearest/ns ], sigma = band.sigmaAxis.nodes[ nearest%ns ];
			bool settled = false;
			double missR = 0.0, missZ = 0.0;
			for ( int iteration = 0; iteration < 50 && !settled; ++iteration )
			{
				BandPoint const at( band, psi, sigma );
				missR = at.of( band.radius, ns ) - radius[ p ];
				missZ = at.of( band.z, ns ) - z[ p ];
				double const a = at.of( slopes.rp, ns ), b = at.of( slopes.rs, ns );
				double const c = at.of( slopes.zp, ns ), d = at.of( slopes.zs, ns );
				double const determinant = a*d - b*c;
				double const dPsi = -( d*missR - b*missZ )/determinant;
				double const dSigma = -( -c*missR + a*missZ )/determinant;
				if ( !std::isfinite( dPsi ) || !std::isfinite( dSigma ) )
					break;
				psi = std::clamp( psi + dPsi, std::min( psiA, psiB ), std::max( psiA, psiB ) );
				sigma = std::clamp( sigma + dSigma, -1.0, 1.0 );
				settled = std::abs( dPsi ) <= tolerance*std::abs( width ) && std::abs( dSigma ) <= tolerance;
			}
			// Settled on the band's edge or end without reaching the point: outside.
			if ( settled )
			{
				BandPoint const at( band, psi, sigma );
				double const miss = std::hypot( at.of( band.radius, ns ) - radius[ p ], at.of( band.z, ns ) - z[ p ] );
				settled = miss <= tolerance*extent;
			}
			if ( !settled )
			{
				std::ostringstream message;
				message << "meq::bandCoordinatesAt: ( " << radius[ p ] << ", " << z[ p ]
				        << " ) is outside the band, or Newton did not settle there (last at psi = " << psi
				        << ", sigma = " << sigma << ", " << std::hypot( missR, missZ ) << " m off)";
				throw std::domain_error( message.str() );
			}
			out.psi[ p ] = psi;
			out.sigma[ p ] = sigma;
		}
		return out;
	}

	struct BandCoordinatesTangent::Impl
	{
		InverseBandProblem const *problem = nullptr;
		InverseBandSolution const *band = nullptr;
		std::vector<BandPoint> points;
		/// Each point's [ X_psi X_sigma ]^-1, row-major, and w.
		std::vector<double> inverse, levelWeight;

		BandCoordinates apply( std::vector<double> const &dR, std::vector<double> const &dZ, double dA, double dB ) const
		{
			std::size_t const ns = band->sigmaAxis.size();
			BandCoordinates out;
			for ( std::size_t p = 0; p < points.size(); ++p )
			{
				double const xR = points[ p ].of( dR, ns ), xZ = points[ p ].of( dZ, ns );
				double const *const j = &inverse[ 4*p ];
				double const w = levelWeight[ p ];
				out.psi.push_back( -( j[ 0 ]*xR + j[ 1 ]*xZ ) + ( 1.0 - w )*dA + w*dB );
				out.sigma.push_back( -( j[ 2 ]*xR + j[ 3 ]*xZ ) );
			}
			return out;
		}

		void transpose( BandCoordinates const &bar, std::vector<double> &rBar, std::vector<double> &zBar,
		                double &aBar, double &bBar ) const
		{
			if ( bar.psi.size() != points.size() || bar.sigma.size() != points.size() )
				throw std::invalid_argument( "meq::BandCoordinatesTangent: one cotangent per point" );
			std::size_t const n = band->radius.size(), ns = band->sigmaAxis.size();
			rBar.assign( n, 0.0 );
			zBar.assign( n, 0.0 );
			aBar = 0.0;
			bBar = 0.0;
			for ( std::size_t p = 0; p < points.size(); ++p )
			{
				double const *const j = &inverse[ 4*p ];
				double const w = levelWeight[ p ];
				points[ p ].spread( -( j[ 0 ]*bar.psi[ p ] + j[ 2 ]*bar.sigma[ p ] ), rBar, ns );
				points[ p ].spread( -( j[ 1 ]*bar.psi[ p ] + j[ 3 ]*bar.sigma[ p ] ), zBar, ns );
				aBar += ( 1.0 - w )*bar.psi[ p ];
				bBar += w*bar.psi[ p ];
			}
		}
	};

	BandCoordinatesTangent::BandCoordinatesTangent( InverseBandProblem const &problem,
	                                                InverseBandSolution const &band, BandCoordinates const &at )
		: impl( std::make_unique<Impl>() )
	{
		if ( at.psi.size() != at.sigma.size() )
			throw std::invalid_argument( "meq::BandCoordinatesTangent: as many sigma as psi" );
		impl->problem = &problem;
		impl->band = &band;
		std::size_t const ns = band.sigmaAxis.size();
		double const psiA = band.psiAxis.nodes.front(), width = band.psiAxis.nodes.back() - psiA;
		BandSlopes const slopes( band );
		for ( std::size_t p = 0; p < at.psi.size(); ++p )
		{
			BandPoint const point( band, at.psi[ p ], at.sigma[ p ] );
			double const a = point.of( slopes.rp, ns ), b = point.of( slopes.rs, ns );
			double const c = point.of( slopes.zp, ns ), d = point.of( slopes.zs, ns );
			double const determinant = a*d - b*c;
			impl->inverse.insert( impl->inverse.end(),
			                      { d/determinant, -b/determinant, -c/determinant, a/determinant } );
			impl->levelWeight.push_back( ( at.psi[ p ] - psiA )/width );
			impl->points.push_back( point );
		}
	}

	BandCoordinatesTangent::~BandCoordinatesTangent() = default;
	BandCoordinatesTangent::BandCoordinatesTangent( BandCoordinatesTangent && ) noexcept = default;
	BandCoordinatesTangent &BandCoordinatesTangent::operator=( BandCoordinatesTangent && ) noexcept = default;

	BandCoordinates BandCoordinatesTangent::apply( BandDataDirection const &data ) const
	{
		std::vector<double> dR, dZ;
		inverseBandTangent( *impl->problem, *impl->band, data, dR, dZ );
		return impl->apply( dR, dZ, data.psiInner, data.psiOuter );
	}

	BandCoordinates BandCoordinatesTangent::applyToNodes( std::vector<double> const &dRadius,
	                                                      std::vector<double> const &dZ, double dPsiInner,
	                                                      double dPsiOuter ) const
	{
		if ( dRadius.size() != impl->band->radius.size() || dZ.size() != impl->band->radius.size() )
			throw std::invalid_argument( "meq::BandCoordinatesTangent: one node motion per node" );
		return impl->apply( dRadius, dZ, dPsiInner, dPsiOuter );
	}

	BandDataDirection BandCoordinatesTangent::applyTransposed( BandCoordinates const &bar ) const
	{
		std::vector<double> rBar, zBar;
		double aBar = 0.0, bBar = 0.0;
		impl->transpose( bar, rBar, zBar, aBar, bBar );
		BandDataDirection out = inverseBandTangentTranspose( *impl->problem, *impl->band, rBar, zBar );
		out.psiInner += aBar;
		out.psiOuter += bBar;
		return out;
	}

	void BandCoordinatesTangent::applyToNodesTransposed( BandCoordinates const &bar, std::vector<double> &radiusBar,
	                                                     std::vector<double> &zBar, double &psiInnerBar,
	                                                     double &psiOuterBar ) const
	{
		impl->transpose( bar, radiusBar, zBar, psiInnerBar, psiOuterBar );
	}
}
