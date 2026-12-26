/*
 * PY-5: A MIRROR'S TRANSPORT GEOMETRY, ON ITS OPEN FIELD LINES.
 *
 * PYTHON-PLAN.md, PY-5, is the specification and its acceptance list is what
 * this file asserts:
 *
 *   * vacuum: on MR-3's vacuum mirror (MirrorMachine.hpp, the packs meshed),
 *     the family read off the inverse band on the solved field
 *     (meq::inverseBandFlux(), meq::sourceFreeBandProblem()) against
 *     meq::coilPsi()'s own field traced by an adaptive ODE integration --
 *     V', L_par, R_max, R_min, the ratios, B( psi, s ), dR/dV and the status
 *     codes -- within the discretisation error, which falls at its order
 *     under h and k; V' against a central difference of V( psi ), and the
 *     lines on a box's fitted ends;
 *   * status: a field whose B is not least at the midplane, and a throat
 *     beyond the coils' peak, each set their bit at the threshold delta, on
 *     the exact field, and the margin each clears it by is printed;
 *   * asymmetric: packs carrying unequal currents, so that each line's
 *     midplane crossing is not its arc length's middle: s = 0 on z = 0, each
 *     half at its own normalisation, and dR/dV at that s, against the traced
 *     field -- on the exact field by the extraction, on the solved one off
 *     the band;
 *   * options: every derived count and tolerance off its default;
 *   * driver: mirror-rotating solved through meq::Run, whose
 *     Run::fluxSurfaces() writes the family off the inverse band,
 *     converging under h and k.
 *
 * The .nc against Python, to the bit, is tests/python/test_results.py's.
 */

#define BOOST_TEST_MODULE MirrorGeometry
#include <boost/test/unit_test.hpp>

#include <boost/numeric/odeint.hpp>

#include <omp.h>

#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <map>
#include <type_traits>
#include <variant>
#include <memory>
#include <string>
#include <vector>

#include "mfem.hpp"

#include "meq/Coils.hpp"
#include "meq/Field.hpp"
#include "meq/FluxSurfaces.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/InverseBand.hpp"
#include "meq/InverseBandFamily.hpp"
#include "meq/InverseBandField.hpp"
#include "meq/MirrorExtraction.hpp"
#include "meq/MirrorGeometry.hpp"
#include "meq/PointLocator.hpp"
#include "meq/Sampler.hpp"

#include "RoundOffFloor.hpp"
#include "SourceTree.hpp"

#include "meq/Dataset.hpp"
#include "meq/Run.hpp"

#include "convergence/ConvergenceHarness.hpp"
#include "convergence/MirrorMachine.hpp"

namespace
{
	using namespace meqtest::mirror;

	char const *const meshStem = "MirrorGeometry";

	/// The vacuum's labels, as the shipped mirror's: the electrode's point
	/// and the limiter's, both on z = 0.
	double const innerRadius = 0.1;
	double const outerRadius = 0.35;

	/// The vacuum's throat: inside the packs' peak, so that B rises all the
	/// way to it on every line.
	double const vacuumThroat = 1.4;

	/// B_R and B_Z of a coil set, from its gradient.
	void coilField( meq::CoilSet const &coils, double radius, double z, double &bR, double &bZ )
	{
		double dR = 0.0, dZ = 0.0;
		coils.gradPsi( radius, z, dR, dZ );
		bR = -dZ/radius;
		bZ = dR/radius;
	}

	/// One reference line: the exact field, traced by an adaptive ODE.
	struct ReferenceLine
	{
		double psiN = 0.0;
		double seedR = 0.0;
		double length = 0.0;
		double lengthLower = 0.0, lengthUpper = 0.0;  ///< each half's
		double inverseField = 0.0;   ///< int dl/B
		double lineVolume = 0.0;     ///< pi int R^2 dZ
		double rMax = 0.0, rMin = 0.0;
		double bMidplane = 0.0, bLower = 0.0, bUpper = 0.0;
		int status = 0;
		/// The ratios the bits read: B_min/B_midplane, and B_throat/B_max on
		/// each half.
		double minimumRatio = 1.0, throatRatioLower = 1.0, throatRatioUpper = 1.0;
		std::vector<double> radius, z, field;
	};

	using State = std::array<double, 4>;

	class Reference
	{
		public:
			/// @param wholeLine places the nodes by the whole line's normalised
			///        arc length, ( s + 1 )/2, rather than by each half's own:
			///        not the definition, and what shows a case can tell the two
			///        apart.
			Reference( std::shared_ptr<meq::CoilSet> coilsIn, double throatIn,
			           std::vector<double> const &nodesIn,
			           double thresholdIn = meq::mirrorStatusThresholdDefault,
			           bool wholeLineIn = false )
				: coils( std::move( coilsIn ) ), throat( throatIn ), nodes( nodesIn ),
				  threshold( thresholdIn ), wholeLine( wholeLineIn )
			{
				psiInner = coils->psi( innerRadius, 0.0 );
				psiBoundary = coils->psi( outerRadius, 0.0 );
			}

			double level( double psiN ) const
			{
				return psiInner + psiN*( psiBoundary - psiInner );
			}

			ReferenceLine line( double psiN ) const
			{
				ReferenceLine out;
				out.psiN = psiN;
				double const target = level( psiN );
				// The crossing: Newton on psi( R, 0 ).
				double radius = innerRadius + psiN*( outerRadius - innerRadius );
				for ( int i = 0; i < 60; ++i )
				{
					double dR = 0.0, dZ = 0.0;
					coils->gradPsi( radius, 0.0, dR, dZ );
					double const step = ( coils->psi( radius, 0.0 ) - target )/dR;
					radius -= step;
					if ( std::abs( step ) < 1.0e-15*radius )
						break;
				}
				out.seedR = radius;

				// Pass 1, in z: R, sigma, int dz/B_z, int R^2 dz, to each throat.
				namespace odeint = boost::numeric::odeint;
				auto inZ = [ this ]( State const &x, State &dxdz, double z )
				{
					double bR = 0.0, bZ = 0.0;
					coilField( *coils, x[ 0 ], z, bR, bZ );
					dxdz[ 0 ] = bR/bZ;
					dxdz[ 1 ] = std::hypot( bR, bZ )/bZ;
					dxdz[ 2 ] = 1.0/bZ;
					dxdz[ 3 ] = x[ 0 ]*x[ 0 ];
				};
				auto stepper = odeint::make_controlled<odeint::runge_kutta_dopri5<State>>(
					tolerance, tolerance );
				State up{ radius, 0.0, 0.0, 0.0 };
				State down{ radius, 0.0, 0.0, 0.0 };
				odeint::integrate_adaptive( stepper, inZ, up, 0.0, throat, 1.0e-3 );
				odeint::integrate_adaptive( stepper, inZ, down, 0.0, -throat, -1.0e-3 );
				out.length = up[ 1 ] - down[ 1 ];
				out.lengthLower = -down[ 1 ];
				out.lengthUpper = up[ 1 ];
				// s at a node, as arc length from the lower throat: each half
				// at its own normalisation.
				auto arcAt = [ & ]( double s )
				{
					if ( wholeLine )
						return 0.5*( s + 1.0 )*out.length;
					return s <= 0.0 ? ( 1.0 + s )*out.lengthLower
					                : out.lengthLower + s*out.lengthUpper;
				};
				out.inverseField = up[ 2 ] - down[ 2 ];
				out.lineVolume = M_PI*( up[ 3 ] - down[ 3 ] );
				double bR = 0.0, bZ = 0.0;
				coilField( *coils, radius, 0.0, bR, bZ );
				out.bMidplane = std::hypot( bR, bZ );
				coilField( *coils, down[ 0 ], -throat, bR, bZ );
				out.bLower = std::hypot( bR, bZ );
				coilField( *coils, up[ 0 ], throat, bR, bZ );
				out.bUpper = std::hypot( bR, bZ );

				// Pass 2, in arc length from the lower throat: the nodes, and a
				// dense set for the extremes and the status.
				std::size_t const dense = 2000;
				std::vector<double> times;
				for ( double const s : nodes )
					times.push_back( arcAt( s ) );
				for ( std::size_t i = 0; i <= dense; ++i )
					times.push_back( out.length*static_cast<double>( i )/static_cast<double>( dense ) );
				std::sort( times.begin(), times.end() );
				times.erase( std::unique( times.begin(), times.end() ), times.end() );
				auto inArc = [ this ]( State const &x, State &dx, double )
				{
					double bR2 = 0.0, bZ2 = 0.0;
					coilField( *coils, x[ 0 ], x[ 1 ], bR2, bZ2 );
					double const b = std::hypot( bR2, bZ2 );
					dx[ 0 ] = bR2/b;
					dx[ 1 ] = bZ2/b;
					dx[ 2 ] = 0.0;
					dx[ 3 ] = 0.0;
				};
				std::vector<State> along;
				std::vector<double> at;
				State x{ down[ 0 ], -throat, 0.0, 0.0 };
				odeint::integrate_times( stepper, inArc, x, times.begin(), times.end(), 1.0e-3,
				                         [ & ]( State const &state, double t )
				                         {
					                         along.push_back( state );
					                         at.push_back( t );
				                         } );
				BOOST_TEST_REQUIRE( std::abs( along.back()[ 1 ] - throat ) < 1.0e-9,
				                    "the arc-length pass ends at z = " << along.back()[ 1 ] );
				out.rMax = std::max( { radius, down[ 0 ], up[ 0 ] } );
				out.rMin = std::min( { radius, down[ 0 ], up[ 0 ] } );
				double least = std::min( { out.bLower, out.bUpper, out.bMidplane } );
				double mostLower = std::max( out.bLower, out.bMidplane );
				double mostUpper = std::max( out.bUpper, out.bMidplane );
				for ( std::size_t i = 0; i < along.size(); ++i )
				{
					out.rMax = std::max( out.rMax, along[ i ][ 0 ] );
					out.rMin = std::min( out.rMin, along[ i ][ 0 ] );
					coilField( *coils, along[ i ][ 0 ], along[ i ][ 1 ], bR, bZ );
					double const b = std::hypot( bR, bZ );
					least = std::min( least, b );
					if ( along[ i ][ 1 ] <= 0.0 )
						mostLower = std::max( mostLower, b );
					else
						mostUpper = std::max( mostUpper, b );
				}
				// The exact field's status, at the threshold and with no fit
				// under it.
				out.minimumRatio = least/out.bMidplane;
				out.throatRatioLower = out.bLower/mostLower;
				out.throatRatioUpper = out.bUpper/mostUpper;
				if ( out.minimumRatio < 1.0 - threshold )
					out.status |= meq::MirrorMinimumOffMidplane;
				if ( out.throatRatioLower < 1.0 - threshold || out.throatRatioUpper < 1.0 - threshold )
					out.status |= meq::MirrorMaximumOffThroat;
				for ( double const s : nodes )
				{
					std::size_t const i = static_cast<std::size_t>(
						std::lower_bound( at.begin(), at.end(), arcAt( s ) ) - at.begin() );
					out.radius.push_back( along[ i ][ 0 ] );
					out.z.push_back( along[ i ][ 1 ] );
					coilField( *coils, along[ i ][ 0 ], along[ i ][ 1 ], bR, bZ );
					out.field.push_back( std::hypot( bR, bZ ) );
				}
				return out;
			}

			std::shared_ptr<meq::CoilSet> coils;
			double throat;
			std::vector<double> nodes;
			double threshold;
			bool wholeLine;
			double psiInner = 0.0;
			double psiBoundary = 0.0;
			double tolerance = 1.0e-12;
	};


	/// The reference family at a family's labels and nodes, with dR/dV at
	/// fixed s by a Richardson-extrapolated central difference across lines.
	struct ReferenceFamily
	{
		std::vector<ReferenceLine> lines;
		std::vector<std::vector<double>> dRdV;
		std::vector<double> volumes;
		double sign = 1.0;
		/// The line's other derivatives across lines, by the same
		/// differences, per unit psi: dV'/dpsi, each half's dL/dpsi, and R, Z
		/// and B's at fixed s.
		std::vector<double> vPrimePrime, lengthLowerPrime, lengthUpperPrime;
		std::vector<std::vector<double>> dRdPsi, dZdPsi, dBdPsi;
	};

	ReferenceFamily referenceFamily( Reference const &reference,
	                                 meq::MirrorGeometry const &family )
	{
		ReferenceFamily out;
		double const innerVolume = reference.line( 0.0 ).lineVolume;
		double const delta = 1.0e-3;
		double const span = reference.psiBoundary - reference.psiInner;
		out.sign = span > 0.0 ? 1.0 : -1.0;
		for ( meq::MirrorFieldLine const &m : family.lines )
		{
			ReferenceLine const line = reference.line( m.normalisedFlux );
			ReferenceLine const p1 = reference.line( m.normalisedFlux + delta );
			ReferenceLine const m1 = reference.line( m.normalisedFlux - delta );
			ReferenceLine const p2 = reference.line( m.normalisedFlux + 2.0*delta );
			ReferenceLine const m2 = reference.line( m.normalisedFlux - 2.0*delta );
			std::vector<double> d( family.s.size() ), dRp( family.s.size() ), dZ( family.s.size() ),
			    dB( family.s.size() );
			double const vPrime = out.sign*2.0*M_PI*line.inverseField;
			// Richardson's extrapolation of the central differences at delta
			// and 2 delta of psi_N, per unit psi.
			auto across = [ & ]( auto const &of )
			{
				double const one = ( of( p1 ) - of( m1 ) )/( 2.0*delta );
				double const two = ( of( p2 ) - of( m2 ) )/( 4.0*delta );
				return ( 4.0*one - two )/3.0/span;
			};
			for ( std::size_t j = 0; j < d.size(); ++j )
			{
				dRp[ j ] = across( [ j ]( ReferenceLine const &l ) { return l.radius[ j ]; } );
				d[ j ] = dRp[ j ]/vPrime;
				dZ[ j ] = across( [ j ]( ReferenceLine const &l ) { return l.z[ j ]; } );
				dB[ j ] = across( [ j ]( ReferenceLine const &l ) { return l.field[ j ]; } );
			}
			out.dRdV.push_back( d );
			out.dRdPsi.push_back( dRp );
			out.dZdPsi.push_back( dZ );
			out.dBdPsi.push_back( dB );
			double const sign = out.sign;
			out.vPrimePrime.push_back( across( [ sign ]( ReferenceLine const &l ) { return sign*2.0*M_PI*l.inverseField; } ) );
			out.lengthLowerPrime.push_back( across( []( ReferenceLine const &l ) { return l.lengthLower; } ) );
			out.lengthUpperPrime.push_back( across( []( ReferenceLine const &l ) { return l.lengthUpper; } ) );
			out.volumes.push_back( line.lineVolume - innerVolume );
			out.lines.push_back( line );
		}
		return out;
	}

	/*
	 * The quantities compared, every one expected at k+1. B, V' and the
	 * ratios are the flux's, q_h at k+1. The line's geometry is psi*'s level
	 * set, and on this machine psi* converges at k+1 (VacuumMirror). dR/dV at
	 * fixed s is N + c t, N = grad psi/| grad psi |^2 from B, and c carries
	 * the integral along the line of - N . kappa: a second derivative of the
	 * geometry, but integrated once, so by parts it is N . ( t_h - t ) at the
	 * node and the integral of N's derivative against the tangent's error --
	 * k+1 when the tangent is, and the tangent is B's direction. Measured, its
	 * error at k = 1 is B's: the same with the geometry exact (M-445).
	 */
	enum Quantity
	{
		VPrime, Length, RMax, RMin, Ratio, Position, Field, DRDV, Volume, Quantities
	};
	char const *const quantityName[ Quantities ] = {
		"V'", "L_par", "R_max", "R_min", "ratio", "R,Z", "B", "dR/dV", "V" };

	/// Each quantity's RMS error over the family against the reference,
	/// relative to its own scale, and the lines whose status codes differ.
	struct GeometryErrors
	{
		double rms[ Quantities ] = {};
		int statusMismatches = 0;
		int statusSet = 0;      ///< lines with any bit set, in the reference
	};

	GeometryErrors compare( meq::MirrorGeometry const &family, ReferenceFamily const &exact )
	{
		GeometryErrors e;
		std::size_t counts[ Quantities ] = {};
		auto add = [ & ]( Quantity q, double mine, double theirs, double scale )
		{
			double const relative = ( mine - theirs )/scale;
			e.rms[ q ] += relative*relative;
			++counts[ q ];
		};
		for ( std::size_t l = 0; l < family.size(); ++l )
		{
			meq::MirrorFieldLine const &m = family.lines[ l ];
			ReferenceLine const &r = exact.lines[ l ];
			double const vPrime = exact.sign*2.0*M_PI*r.inverseField;
			add( VPrime, m.vPrime, vPrime, std::abs( vPrime ) );
			add( Length, m.length, r.length, r.length );
			add( Length, m.lengthLower, r.lengthLower, r.length );
			add( Length, m.lengthUpper, r.lengthUpper, r.length );
			add( RMax, m.rMax, r.rMax, r.rMax );
			add( RMin, m.rMin, r.rMin, r.rMax );
			add( Ratio, m.ratioLower, r.bLower/r.bMidplane, r.bLower/r.bMidplane );
			add( Ratio, m.ratioUpper, r.bUpper/r.bMidplane, r.bUpper/r.bMidplane );
			add( Volume, m.volume, exact.volumes[ l ], exact.volumes.back() );
			double dRdVScale = 0.0;
			for ( double const d : exact.dRdV[ l ] )
				dRdVScale = std::max( dRdVScale, std::abs( d ) );
			for ( std::size_t j = 0; j < family.s.size(); ++j )
			{
				add( Position, m.radius[ j ], r.radius[ j ], r.rMax );
				add( Position, m.z[ j ], r.z[ j ], r.rMax );
				add( Field, m.field[ j ], r.field[ j ], r.bMidplane );
				add( DRDV, m.dRdV[ j ], exact.dRdV[ l ][ j ], dRdVScale );
			}
			if ( m.status != r.status )
				++e.statusMismatches;
			if ( r.status != 0 )
				++e.statusSet;
		}
		for ( int q = 0; q < Quantities; ++q )
			e.rms[ q ] = std::sqrt( e.rms[ q ]/static_cast<double>( counts[ q ] ) );
		return e;
	}

	/*
	 * THE LINE'S DERIVATIVES ACROSS LINES (MirrorFieldLine::vPrimePrime and
	 * its kin, what MaNTA's mirror case reads as x-derivatives) against the
	 * reference's differences across its own lines, every one per unit psi:
	 * V''s, each half's length's, and R, Z and B's at fixed s, the map's. Each
	 * an RMS over the family relative to its kind's largest reference value.
	 *
	 * THE ORDERS EACH IS HELD TO, k + 1 less what it differentiates beyond
	 * the family's own slots: dL/dpsi and the nodes' dR/dpsi and dZ/dpsi at
	 * fixed s read X_psi and X_psi-sigma, one psi-derivative of the band as
	 * V' does, at k + 1; dV'/dpsi reads X_psi-psi, a second, at k; and
	 * dB/dpsi reads q_h's gradient, at k (MEASUREMENTS.md M-605).
	 */
	enum AcrossQuantity
	{
		VPrimePrime, LengthPrime, DRDPSI, DZDPSI, DBDPSI, AcrossQuantities
	};
	char const *const acrossName[ AcrossQuantities ] = { "dV'/dpsi", "dL/dpsi", "dR/dpsi", "dZ/dpsi", "dB/dpsi" };
	double const acrossOrderOffset[ AcrossQuantities ] = { 0.0, 1.0, 1.0, 1.0, 0.0 };

	struct AcrossErrors
	{
		double rms[ AcrossQuantities ] = {};
	};

	AcrossErrors compareAcross( meq::MirrorGeometry const &family, ReferenceFamily const &exact )
	{
		AcrossErrors e;
		double scale[ AcrossQuantities ] = {};
		std::size_t counts[ AcrossQuantities ] = {};
		for ( std::size_t l = 0; l < family.size(); ++l )
		{
			scale[ VPrimePrime ] = std::max( scale[ VPrimePrime ], std::abs( exact.vPrimePrime[ l ] ) );
			scale[ LengthPrime ] = std::max( { scale[ LengthPrime ], std::abs( exact.lengthLowerPrime[ l ] ),
			                                   std::abs( exact.lengthUpperPrime[ l ] ) } );
			for ( std::size_t j = 0; j < family.s.size(); ++j )
			{
				scale[ DRDPSI ] = std::max( scale[ DRDPSI ], std::abs( exact.dRdPsi[ l ][ j ] ) );
				scale[ DZDPSI ] = std::max( scale[ DZDPSI ], std::abs( exact.dZdPsi[ l ][ j ] ) );
				scale[ DBDPSI ] = std::max( scale[ DBDPSI ], std::abs( exact.dBdPsi[ l ][ j ] ) );
			}
		}
		auto add = [ & ]( AcrossQuantity q, double mine, double theirs )
		{
			double const relative = ( mine - theirs )/scale[ q ];
			e.rms[ q ] += relative*relative;
			++counts[ q ];
		};
		for ( std::size_t l = 0; l < family.size(); ++l )
		{
			meq::MirrorFieldLine const &m = family.lines[ l ];
			BOOST_TEST_REQUIRE( m.radiusPrime.size() == family.s.size() );
			BOOST_TEST_REQUIRE( m.zPrime.size() == family.s.size() );
			BOOST_TEST_REQUIRE( m.fieldPrime.size() == family.s.size() );
			add( VPrimePrime, m.vPrimePrime, exact.vPrimePrime[ l ] );
			add( LengthPrime, m.lengthLowerPrime, exact.lengthLowerPrime[ l ] );
			add( LengthPrime, m.lengthUpperPrime, exact.lengthUpperPrime[ l ] );
			for ( std::size_t j = 0; j < family.s.size(); ++j )
			{
				add( DRDPSI, m.radiusPrime[ j ], exact.dRdPsi[ l ][ j ] );
				add( DZDPSI, m.zPrime[ j ], exact.dZdPsi[ l ][ j ] );
				add( DBDPSI, m.fieldPrime[ j ], exact.dBdPsi[ l ][ j ] );
			}
		}
		for ( int q = 0; q < AcrossQuantities; ++q )
			e.rms[ q ] = std::sqrt( e.rms[ q ]/static_cast<double>( counts[ q ] ) );
		return e;
	}

	/*
	 * WHETHER A RUNG CAN DECIDE THE STATUS CODES. On the vacuum's throat B
	 * rises all the way to it, so B_throat/B_max is one and each bit sits
	 * exactly delta = 1e-3 from its threshold. The family reads B from q_h,
	 * which carries the discretisation's error, and raises each line's
	 * threshold by the tail of B's interpolant at the band's nodes; a bit
	 * is decided only once B's error is well under delta, a tenth of it,
	 * RMS. Coarser rungs print their mismatches and assert none.
	 */
	bool statusDecided( GeometryErrors const &e )
	{
		return e.rms[ Field ] < 0.1*meq::mirrorStatusThresholdDefault;
	}

	void printErrors( char const *label, GeometryErrors const &e )
	{
		std::printf( "    %-14s", label );
		for ( int q = 0; q < Quantities; ++q )
			std::printf( " %9.3e", e.rms[ q ] );
		std::printf( "   %d\n", e.statusMismatches );
		std::fflush( stdout );
	}

	void printHeader()
	{
		std::printf( "    %-14s", "" );
		for ( int q = 0; q < Quantities; ++q )
			std::printf( " %9s", quantityName[ q ] );
		std::printf( "   status mismatches\n" );
	}

	/// THE SUB-BAND M-444 TO M-447 WERE MEASURED ON, alpha = 0.05, given
	/// rather than taken from the default (the whole plasma), so that the
	/// measurements stand; theDefaultsAreDerived reads the default itself.
	double const measuredBandEdge = 0.05;

	meq::MirrorGeometryOptions measuredOptions()
	{
		meq::MirrorGeometryOptions options;
		options.bandEdge = measuredBandEdge;
		return options;
	}

	/// Labels at the electrode's and the limiter's points, in the tracer's
	/// own field, and the midplane bracket between them.
	meq::MirrorGeometry familyOn( meq::ContourTracer const &tracer, meq::MirrorField const &field,
	                              int degree, meq::MirrorGeometryOptions options )
	{
		double psi = 0.0, qR = 0.0, qZ = 0.0;
		BOOST_TEST_REQUIRE( tracer.sampleAt( innerRadius, 0.0, psi, qR, qZ ) );
		double const psiInner = psi;
		BOOST_TEST_REQUIRE( tracer.sampleAt( outerRadius, 0.0, psi, qR, qZ ) );
		double const psiBoundary = psi;
		options.polynomialDegree = degree;
		options.midplaneLow = innerRadius;
		options.midplaneHigh = outerRadius;
		return meq::extractMirrorGeometry( tracer, field, psiInner, psiBoundary, options );
	}

	// ---- the solved vacuum -----------------------------------------------------

	/// The vacuum solved on the meshed route, with B as eq.at() samples it --
	/// a relabelling of q, continued with its gradient -- less the band and
	/// the conductors, which the vacuum has neither of inside the box.
	struct Solved
	{
		std::unique_ptr<Domain> domain;
		std::unique_ptr<VacuumSolve> solve;
		std::unique_ptr<mfem::GridFunction> field;
	};

	Solved solveVacuum( int level, int order,
	                    std::shared_ptr<meq::CoilSet> coils = machineCoils() )
	{
		Solved out;
		out.domain = buildDomain( level, meshStem );
		out.solve = solveMeshed( *out.domain, order, defaultModes, std::move( coils ) );
		out.solve->solver->postProcess();
		mfem::GridFunction const &q = out.solve->solver->flux();
		out.field = std::make_unique<mfem::GridFunction>(
			const_cast<mfem::FiniteElementSpace *>( q.FESpace() ) );
		meq::poloidalField( q, *out.field );
		return out;
	}

	/// B's gradient where sampledField() reads B: q relabelled, each
	/// component's element gradient (meq::GridSampler).
	meq::BandFamilyFieldGradient sampledGradient( Solved const &solved )
	{
		mfem::Mesh *mesh = solved.domain->sub.get();
		mfem::GridFunction const *field = solved.field.get();
		return [ mesh, field ]( std::vector<double> const &radius, std::vector<double> const &z,
		                        std::vector<double> &bRR, std::vector<double> &bRZ, std::vector<double> &bZR,
		                        std::vector<double> &bZZ )
		{
			meq::GridSampler sampler( *mesh, radius, z );
			double const outside = std::numeric_limits<double>::quiet_NaN();
			sampler.sampleComponentGradient( *field, 0, bRR, bRZ, outside );
			sampler.sampleComponentGradient( *field, 1, bZR, bZZ, outside );
		};
	}

	/// B as the extraction sampled it: q relabelled, continued with its
	/// gradient (meq::GridSampler).
	meq::BandFamilyField sampledField( Solved const &solved )
	{
		mfem::Mesh *mesh = solved.domain->sub.get();
		mfem::GridFunction const *field = solved.field.get();
		return [ mesh, field ]( std::vector<double> const &radius, std::vector<double> const &z,
		                        std::vector<double> &bR, std::vector<double> &bZ )
		{
			meq::GridSampler sampler( *mesh, radius, z );
			double const outside = std::numeric_limits<double>::quiet_NaN();
			sampler.sampleComponentWithGradient( *field, 0, bR, outside );
			sampler.sampleComponentWithGradient( *field, 1, bZ, outside );
		};
	}

	/// The throat planes | z | = vacuumThroat, the extraction's ends.
	meq::BandEnds throatPlanes()
	{
		return meq::BandEnds{ { 0.0 }, { -vacuumThroat }, { 0.0 }, { vacuumThroat } };
	}

	/*
	 * THE SOLVED VACUUM'S FAMILY, OFF THE INVERSE BAND: psi~ + psi_c on the
	 * band's sides (meq::inverseBandFlux()), no source, @a ends, the labels
	 * psi_N = 0 and 1 at the electrode's and the limiter's points, the band
	 * psi_N in [ @a alpha, 1 - @a alpha ] at its derived counts, V measured
	 * from the inner label's own line, and B from q_h at the lines' points
	 * -- as meq::Run reads the run's family, without a Run.
	 */
	meq::MirrorGeometry vacuumFamily( Solved const &solved, double alpha, meq::BandEnds const &ends,
	                                  meq::BandFamilyOptions options )
	{
		options.field = sampledField( solved );
		options.gradient = sampledGradient( solved );
		meq::GradShafranovSolver const &solver = *solved.solve->solver;
		meq::BandFlux const flux = meq::inverseBandFlux( solver.continuousPotential(), solver.conductorField() );
		std::vector<double> psi, dR, dZ;
		flux( { innerRadius, outerRadius }, { 0.0, 0.0 }, psi, dR, dZ );
		meq::InverseBandProblem const problem = meq::sourceFreeBandProblem( flux, psi[ 0 ], psi[ 1 ], alpha, ends );
		// The rays' bracket: twice the limiter's point, inside the packs'
		// inner face at R = 0.785, where the asymmetric mirror's outer lines
		// bulge past the limiter's radius towards the weaker pack.
		meq::BandWarmStartOptions rays;
		rays.radiusHigh = 2.0*outerRadius;
		rays.radiusLow = 1.0e-3*outerRadius;
		meq::InverseBandSolution const band = meq::solveInverseBand( problem, meq::fieldBandOptions(), rays );
		std::vector<double> radius, z;
		meq::inverseBandLine( problem, band.sigmaAxis, psi[ 0 ], rays, radius, z );
		double const offset = meq::bandLineVolume( band.sigmaAxis, radius, z, ends );
		std::printf( "      the band at %zu x %zu x %zu\n", band.psiAxis.size(), band.sigmaAxis.interfaces.size() + 1,
		             band.sigmaAxis.size()/( band.sigmaAxis.interfaces.size() + 1 ) );
		return meq::inverseBandFamily( band, psi[ 0 ], psi[ 1 ], alpha, vacuumThroat, offset, ends, options );
	}

	/// Five lines at seventeen nodes on the band M-444 to M-447 measured.
	meq::MirrorGeometry vacuumFamily( Solved const &solved )
	{
		meq::BandFamilyOptions options;
		options.lines = 5;
		options.nodes = 17;
		return vacuumFamily( solved, measuredBandEdge, throatPlanes(), options );
	}

	// ---- the exact field ------------------------------------------------------

	/// A coil set's psi and q interpolated at high order on a rectangle clear
	/// of the axis and of the copper, so that the tracer and the fit are the
	/// only approximation, and B the coils' own. What the status codes and
	/// the options are asserted on.
	struct ExactField
	{
		std::shared_ptr<meq::CoilSet> coils;
		std::unique_ptr<mfem::Mesh> mesh;
		std::unique_ptr<mfem::H1_FECollection> collection;
		std::unique_ptr<mfem::FiniteElementSpace> scalars;
		std::unique_ptr<mfem::FiniteElementSpace> vectors;
		std::unique_ptr<mfem::GridFunction> psi;
		std::unique_ptr<mfem::GridFunction> q;
		std::unique_ptr<meq::ContourTracer> tracer;
		int order = 0;

		meq::MirrorField field() const
		{
			std::shared_ptr<meq::CoilSet> const set = coils;
			return [ set ]( std::vector<double> const &radius, std::vector<double> const &z,
			                std::vector<double> &bR, std::vector<double> &bZ )
			{
				bR.resize( radius.size() );
				bZ.resize( radius.size() );
				for ( std::size_t i = 0; i < radius.size(); ++i )
					coilField( *set, radius[ i ], z[ i ], bR[ i ], bZ[ i ] );
			};
		}
	};

	/// The rectangle R in [ 0.02, 0.6 ], |z| <= 2.1, in squares of @a size, at
	/// degree @a order.
	std::unique_ptr<ExactField> exactField( std::shared_ptr<meq::CoilSet> coils, int order,
	                                        double size )
	{
		auto out = std::make_unique<ExactField>();
		out->coils = std::move( coils );
		out->order = order;
		double const r0 = 0.02, r1 = 0.6, z0 = -2.1, z1 = 2.1;
		out->mesh = std::make_unique<mfem::Mesh>( mfem::Mesh::MakeCartesian2D(
			static_cast<int>( std::lround( ( r1 - r0 )/size ) ),
			static_cast<int>( std::lround( ( z1 - z0 )/size ) ),
			mfem::Element::QUADRILATERAL, true, r1 - r0, z1 - z0 ) );
		mfem::VectorFunctionCoefficient shift( 2, [ = ]( mfem::Vector const &x, mfem::Vector &y )
		{
			y( 0 ) = x( 0 ) + r0;
			y( 1 ) = x( 1 ) + z0;
		} );
		out->mesh->Transform( shift );
		out->collection = std::make_unique<mfem::H1_FECollection>( order, 2 );
		out->scalars = std::make_unique<mfem::FiniteElementSpace>( out->mesh.get(),
		                                                          out->collection.get() );
		out->vectors = std::make_unique<mfem::FiniteElementSpace>( out->mesh.get(),
		                                                          out->collection.get(), 2 );
		out->psi = std::make_unique<mfem::GridFunction>( out->scalars.get() );
		out->q = std::make_unique<mfem::GridFunction>( out->vectors.get() );
		meq::CoilSet const *set = out->coils.get();
		mfem::FunctionCoefficient psi( [ set ]( mfem::Vector const &x )
		                               { return set->psi( x( 0 ), x( 1 ) ); } );
		mfem::VectorFunctionCoefficient q( 2, [ set ]( mfem::Vector const &x, mfem::Vector &y )
		{
			double qR = 0.0, qZ = 0.0;
			set->flux( x( 0 ), x( 1 ), qR, qZ );
			y( 0 ) = qR;
			y( 1 ) = qZ;
		} );
		out->psi->ProjectCoefficient( psi );
		out->q->ProjectCoefficient( q );
		out->tracer = std::make_unique<meq::ContourTracer>( *out->psi, *out->q );
		return out;
	}

	/// The degree and the cell of the exact field: interpolation far below
	/// the tracer's own tolerance over a line's length.
	int const exactOrder = 4;
	double const exactSize = 0.02;
	/// Twice the cell, for a case that asserts how a family is built and not
	/// how close it is: a line's trace costs about a quarter of exactSize's
	/// (M-777).
	double const coarseSize = 2.0*exactSize;

	/// geq's packs, and the same with a third pack at z = 0 carrying
	/// @a fraction of their current: a bump in B at the midplane, so that B is
	/// least off it.
	std::shared_ptr<meq::CoilSet> packsWithMiddle( double fraction )
	{
		auto set = machineCoils();
		MirrorMachine const &m = machine();
		set->add( meq::Coil( 0.5*( m.innerRadius + m.outerRadius ), 0.0,
		                     0.5*( m.outerRadius - m.innerRadius ), 0.5*m.length,
		                     fraction*m.packCurrent ) );
		set->setQuadratureOrder( referenceOrder );
		return set;
	}

	/// geq's packs with the upper one carrying @a fraction of the lower's
	/// current: an up-down asymmetric mirror, each line's midplane crossing
	/// off its arc length's middle.
	std::shared_ptr<meq::CoilSet> unequalPacks( double fraction )
	{
		MirrorMachine const &m = machine();
		auto set = std::make_shared<meq::CoilSet>( m.mu0 );
		set->add( pack( -1.0 ) );
		set->add( meq::Coil( 0.5*( m.innerRadius + m.outerRadius ), m.centreZ,
		                     0.5*( m.outerRadius - m.innerRadius ), 0.5*m.length,
		                     fraction*m.packCurrent ) );
		set->setQuadratureOrder( referenceOrder );
		return set;
	}

	/// The upper pack's share of the lower's current in the asymmetric cases.
	double const upperPackFraction = 0.5;

	/// The family's lines all carry @a status, and the reference's too, at
	/// the family's threshold; each line's ratios printed, the margin by
	/// which the case sets or clears its bits.
	void checkStatus( meq::MirrorGeometry const &family, Reference const &reference, int status,
	                  char const *what )
	{
		std::printf( "    %-24s delta %.1e: B_min/B_mid, B_throat/B_max lower and upper\n", what,
		             family.statusThreshold );
		for ( meq::MirrorFieldLine const &m : family.lines )
		{
			ReferenceLine const r = reference.line( m.normalisedFlux );
			std::printf( "      psi_N %.3f: status %d, the traced field's %d, at %.2e; ratios "
			             "%.6f %.6f %.6f\n", m.normalisedFlux, m.status, r.status,
			             m.statusTolerance, r.minimumRatio, r.throatRatioLower,
			             r.throatRatioUpper );
			BOOST_TEST( r.status == status, what << ": the traced field's own status at psi_N = "
			            << m.normalisedFlux << " is " << r.status << ", so the case does not pose "
			            "what it is named for" );
			BOOST_TEST( m.status == r.status, what << ": psi_N = " << m.normalisedFlux
			            << " reads status " << m.status << " where the traced field's is "
			            << r.status << ", at a threshold of " << m.statusTolerance );
		}
		std::fflush( stdout );
	}
}

// ===========================================================================
// The vacuum mirror: agreement with the traced coil field, and its rate.
// ===========================================================================

BOOST_AUTO_TEST_SUITE( vacuum )

/*
 * THE FAMILY OFF THE BAND ON THE SOLVED VACUUM AGAINST meq::coilPsi()'s OWN
 * FIELD LINES.
 *
 * The band solves the source-free equation with psi_h's contours on its
 * sides (vacuumFamily()), so it carries psi_h's error and converges at
 * psi_h's k+1 on this fitted mesh; its own truncation is held below 5e-9 of
 * the extent by its derived counts (M-581). Five lines at seventeen nodes,
 * both off their defaults, so that every level and degree is compared at the
 * same labels and the same s. The reference is traced once. Every quantity
 * is an RMS over the family, relative, and every status code must be the
 * traced field's at every level -- on this throat none is set, B rising all
 * the way to it. The ladder stops near 1e-7, above which every error is
 * still the discretisation's (M-444). The line's derivatives across lines,
 * what MaNTA reads as x-derivatives, against the traced lines' differences,
 * each at its own order (compareAcross()).
 */
BOOST_AUTO_TEST_CASE( theFamilyConvergesOnTheTracedCoilField )
{
	int const levelsAt[ 3 ] = { 4, 3, 2 };

	std::unique_ptr<Reference> reference;
	std::unique_ptr<ReferenceFamily> exact;
	std::printf( "\n  PY-5: the vacuum mirror's family against the traced coil field, "
	             "RMS relative\n" );
	printHeader();
	for ( int order = 1; order <= 3; ++order )
	{
		std::vector<GeometryErrors> ladder;
		std::vector<AcrossErrors> acrossLadder;
		for ( int level = 0; level < levelsAt[ order - 1 ]; ++level )
		{
			Solved const solved = solveVacuum( level, order );
			meq::MirrorGeometry const family = vacuumFamily( solved );
			BOOST_TEST_REQUIRE( family.size() == 5u );
			BOOST_TEST_REQUIRE( family.s.size() == 17u );
			if ( !exact )
			{
				reference = std::make_unique<Reference>( machineCoils(), vacuumThroat, family.s );
				exact = std::make_unique<ReferenceFamily>( referenceFamily( *reference, family ) );
			}
			GeometryErrors const e = compare( family, *exact );
			char label[ 32 ];
			std::snprintf( label, sizeof label, "k = %d, level %d", order, level );
			printErrors( label, e );
			if ( statusDecided( e ) )
				BOOST_TEST( e.statusMismatches == 0, label << ": " << e.statusMismatches
				            << " lines' status codes differ from the traced field's" );
			ladder.push_back( e );
			acrossLadder.push_back( compareAcross( family, *exact ) );
			std::printf( "    %-14s", "  across lines" );
			for ( int q = 0; q < AcrossQuantities; ++q )
				std::printf( " %s %9.3e", acrossName[ q ], acrossLadder.back().rms[ q ] );
			std::printf( "\n" );
		}

		double const halvings = static_cast<double>( ladder.size() - 1 );
		std::printf( "    k = %d rates   ", order );
		for ( int q = 0; q < Quantities; ++q )
		{
			double const overall = meq::tests::rate( ladder.front().rms[ q ], ladder.back().rms[ q ],
			                                         std::pow( 2.0, halvings ) );
			std::printf( " %9.3f", overall );
			double const wanted = order + 1.0;
			BOOST_TEST( overall > wanted - 0.3,
				"k = " << order << ": " << quantityName[ q ] << " converges on the traced coil "
				"field at " << overall << " over the ladder against " << wanted );
		}
		std::printf( "\n    k = %d rates across lines", order );
		for ( int q = 0; q < AcrossQuantities; ++q )
		{
			double const overall = meq::tests::rate( acrossLadder.front().rms[ q ], acrossLadder.back().rms[ q ],
			                                         std::pow( 2.0, halvings ) );
			std::printf( " %s %7.3f", acrossName[ q ], overall );
			double const wanted = order + acrossOrderOffset[ q ];
			BOOST_TEST( overall > wanted - 0.3,
				"k = " << order << ": " << acrossName[ q ] << " converges on the traced coil "
				"field at " << overall << " over the ladder against " << wanted );
		}
		std::printf( "\n" );
		std::fflush( stdout );
	}
}

/*
 * THE BAND READS psi~ IN DOUBLE FROM ITS DOFS (meq::inverseBandFlux(),
 * MEASUREMENTS.md M-589): at points over the box, it is MFEM's own
 * evaluation of the solved vacuum's psi~ and gradient to MFEM's arithmetic --
 * 1e-12 of the scale in double; in single, 64 and 1024 epsilon of float for
 * psi~ and its gradient, MFEM's float evaluation's own error -- and along a
 * micron of a line its third differences sit at double's round-off in either
 * build.
 */
BOOST_AUTO_TEST_CASE( theBandReadsThePotentialInDouble )
{
	Solved const solved = solveVacuum( 0, 2 );
	mfem::GridFunction const &potential = solved.solve->solver->continuousPotential();
	meq::BandFlux const flux = meq::inverseBandFlux( potential );
	std::vector<double> radius, z;
	for ( int i = 0; i <= 10; ++i )
		for ( int j = 0; j <= 20; ++j )
		{
			radius.push_back( 0.12 + 0.21*i/10.0 );
			z.push_back( -1.3 + 2.6*j/20.0 );
		}
	std::vector<double> psi, dR, dZ;
	flux( radius, z, psi, dR, dZ );
	// MFEM's own, at the float-rounded point in single.
	mfem::Mesh &mesh = *potential.FESpace()->GetMesh();
	meq::PointLocator locator( mesh );
	mfem::Vector positions( static_cast<int>( 2*radius.size() ) );
	for ( std::size_t m = 0; m < radius.size(); ++m )
	{
		positions( static_cast<int>( m ) ) = static_cast<mfem::real_t>( radius[ m ] );
		positions( static_cast<int>( radius.size() + m ) ) = static_cast<mfem::real_t>( z[ m ] );
	}
	locator.locate( positions );
	double scale = 0.0, gradientScale = 0.0, worst = 0.0, worstGradient = 0.0;
	mfem::IsoparametricTransformation transformation;
	mfem::Vector gradient( 2 );
	std::vector<double> mfemPsi( radius.size() ), mfemR( radius.size() ), mfemZ( radius.size() );
	for ( std::size_t m = 0; m < radius.size(); ++m )
	{
		mfem::IntegrationPoint ip;
		ip.Set2( locator.references()( static_cast<int>( 2*m ) ), locator.references()( static_cast<int>( 2*m + 1 ) ) );
		mesh.GetElementTransformation( locator.elements()[ static_cast<int>( m ) ], &transformation );
		transformation.SetIntPoint( &ip );
		mfemPsi[ m ] = potential.GetValue( transformation, ip );
		potential.GetGradient( transformation, gradient );
		mfemR[ m ] = gradient( 0 );
		mfemZ[ m ] = gradient( 1 );
		scale = std::max( scale, std::abs( mfemPsi[ m ] ) );
		gradientScale = std::max( gradientScale, std::hypot( mfemR[ m ], mfemZ[ m ] ) );
	}
	for ( std::size_t m = 0; m < radius.size(); ++m )
	{
		worst = std::max( worst, std::abs( psi[ m ] - mfemPsi[ m ] ) );
		worstGradient = std::max( worstGradient, std::hypot( dR[ m ] - mfemR[ m ], dZ[ m ] - mfemZ[ m ] ) );
	}
	// MFEM's own arithmetic is the bound: in single, measured 1.8e-6 of psi~
	// and 5.0e-5 of its gradient, at the float-rounded point and through a
	// float inverse map -- what the promotion replaces.
	bool const single = std::is_same_v<mfem::real_t, float>;
	double const u = static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() );
	std::printf( "\n  the band's psi~ in double against MFEM's: %.2e of psi~, %.2e of grad psi~\n", worst/scale,
	             worstGradient/gradientScale );
	BOOST_TEST( worst <= ( single ? 64.0*u : 1.0e-12 )*scale );
	BOOST_TEST( worstGradient <= ( single ? 1024.0*u : 1.0e-12 )*gradientScale );

	// A micron of a line, in 100 steps: third differences.
	std::vector<double> lineR, lineZ;
	for ( int k = 0; k <= 100; ++k )
	{
		lineR.push_back( 0.2 + 1.0e-8*k );
		lineZ.push_back( 0.3 + 0.5e-8*k );
	}
	flux( lineR, lineZ, psi, dR, dZ );
	double third = 0.0;
	for ( std::size_t k = 3; k < psi.size(); ++k )
		third = std::max( third, std::abs( psi[ k ] - 3.0*psi[ k - 1 ] + 3.0*psi[ k - 2 ] - psi[ k - 3 ] ) );
	std::printf( "  its third differences along a micron: %.2e of psi~\n", third/scale );
	BOOST_TEST( third <= 1.0e-13*scale );
}

/*
 * STUDY: the solved vacuum's B on a fixed lattice over the box, written per
 * build, so that single's q_h can be compared with double's at the same
 * places (tools: diff the two files). Both routes: the packs meshed (the
 * family's fixture) and subtracted as psi_c.
 */
BOOST_AUTO_TEST_CASE( printVacuumFieldForBuildComparison, *boost::unit_test::disabled() )
{
	char const *const build = std::is_same_v<mfem::real_t, float> ? "single" : "double";
	std::vector<double> radius, z;
	for ( int i = 0; i <= 20; ++i )
		for ( int j = 0; j <= 52; ++j )
		{
			radius.push_back( 0.12 + 0.21*i/20.0 );
			z.push_back( -1.3 + 2.6*j/52.0 );
		}
	for ( int level = 0; level <= 2; ++level )
		for ( int route = 0; route < 2; ++route )
		{
			std::unique_ptr<Domain> domain = buildDomain( level, meshStem );
			std::unique_ptr<VacuumSolve> solve;
			meq::ConductorField conductors( machine().mu0 );
			if ( route == 0 )
				solve = solveMeshed( *domain, 2, defaultModes, machineCoils() );
			else
			{
				conductors.add( pack( -1.0 ) );
				conductors.add( pack( +1.0 ) );
				conductors.setQuadratureOrder( referenceOrder );
				solve = solveSubtracted( *domain, 2, defaultModes, conductors );
			}
			solve->solver->postProcess();
			mfem::GridFunction const &q = solve->solver->flux();
			mfem::GridFunction field( const_cast<mfem::FiniteElementSpace *>( q.FESpace() ) );
			meq::poloidalField( q, field );
			meq::GridSampler sampler( *domain->sub, radius, z );
			std::vector<double> bR, bZ;
			sampler.sampleComponentWithGradient( field, 0, bR, std::numeric_limits<double>::quiet_NaN() );
			sampler.sampleComponentWithGradient( field, 1, bZ, std::numeric_limits<double>::quiet_NaN() );
			std::string const name = std::string( "vacuum-field-" ) + ( route == 0 ? "meshed" : "subtracted" )
			                         + "-k2l" + std::to_string( level ) + "-" + build + ".txt";
			std::ofstream out( name );
			out.precision( 17 );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				double cR = 0.0, cZ = 0.0;
				if ( route == 1 )
					conductors.poloidalField( radius[ m ], z[ m ], cR, cZ );
				out << radius[ m ] << " " << z[ m ] << " " << bR[ m ] + cR << " " << bZ[ m ] + cZ << "\n";
			}
			std::printf( "  wrote %s\n", name.c_str() );
		}
}

/*
 * STUDY: the vacuum with geq's filament model of the packs subtracted as
 * psi_c (meq::GradShafranovSolver::setConductorField()): the remainder's size
 * over the box, and the total's distance from the packs' exact field, level
 * by level.
 */
BOOST_AUTO_TEST_CASE( printFilamentRemainder, *boost::unit_test::disabled() )
{
	std::vector<double> radius, z;
	for ( int i = 0; i <= 20; ++i )
		for ( int j = 0; j <= 52; ++j )
		{
			radius.push_back( 0.12 + 0.21*i/20.0 );
			z.push_back( -1.3 + 2.6*j/52.0 );
		}
	meq::ConductorField const filaments = geqFilaments();
	std::shared_ptr<meq::CoilSet> const packs = machineCoils();
	for ( int level = 0; level <= 2; ++level )
	{
		std::unique_ptr<Domain> domain = buildDomain( level, meshStem );
		std::unique_ptr<VacuumSolve> solve = solveSubtracted( *domain, 2, defaultModes, filaments );
		solve->solver->postProcess();
		mfem::GridFunction const &q = solve->solver->flux();
		mfem::GridFunction field( const_cast<mfem::FiniteElementSpace *>( q.FESpace() ) );
		meq::poloidalField( q, field );
		meq::GridSampler sampler( *domain->sub, radius, z );
		std::vector<double> bR, bZ;
		sampler.sampleComponentWithGradient( field, 0, bR, std::numeric_limits<double>::quiet_NaN() );
		sampler.sampleComponentWithGradient( field, 1, bZ, std::numeric_limits<double>::quiet_NaN() );
		double remainder = 0.0, scale = 0.0, model = 0.0, total = 0.0;
		for ( std::size_t m = 0; m < radius.size(); ++m )
		{
			double cR = 0.0, cZ = 0.0, eR = 0.0, eZ = 0.0;
			filaments.poloidalField( radius[ m ], z[ m ], cR, cZ );
			coilField( *packs, radius[ m ], z[ m ], eR, eZ );
			scale = std::max( scale, std::hypot( eR, eZ ) );
			remainder = std::max( remainder, std::hypot( bR[ m ], bZ[ m ] ) );
			model = std::max( model, std::hypot( cR - eR, cZ - eZ ) );
			total = std::max( total, std::hypot( bR[ m ] + cR - eR, bZ[ m ] + cZ - eZ ) );
		}
		std::printf( "  level %d: remainder %.3e, filaments - packs %.3e, total - packs %.3e, of max |B|\n", level,
		             remainder/scale, model/scale, total/scale );
	}
}

/*
 * V' IS THE DERIVATIVE OF V. Five lines off one band, at psi_N = 1/2,
 * 1/2 -+ delta and 1/2 -+ 2 delta: the Richardson-extrapolated central
 * difference of V( psi ) against V' of the middle line, which is computed
 * from | D | and not from V. On the band's map V' is dV/dpsi identically up
 * to its quadrature and the caps, so what is left is the extrapolation's
 * O( delta^4 ) and the band's truncation at its derived counts: it is
 * asserted below 1e-6 at levels 0 and 2, not as a rate.
 */
BOOST_AUTO_TEST_CASE( theVolumeDerivativeIsTheDifferenceOfTheVolume )
{
	int const order = 2;
	double const delta = 0.05;
	std::printf( "\n  PY-5: V' against the central difference of V( psi ) off the band, k = %d\n", order );
	for ( int level = 0; level < 3; level += 2 )
	{
		Solved const solved = solveVacuum( level, order );
		meq::BandFamilyOptions options;
		options.labels = { 0.5 - 2.0*delta, 0.5 - delta, 0.5, 0.5 + delta, 0.5 + 2.0*delta };
		meq::MirrorGeometry const f = vacuumFamily( solved, measuredBandEdge, throatPlanes(), options );
		auto difference = [ & ]( std::size_t lower, std::size_t upper )
		{
			return ( f.lines[ upper ].volume - f.lines[ lower ].volume )/( f.lines[ upper ].psi - f.lines[ lower ].psi );
		};
		double const vPrime = f.lines[ 2 ].vPrime;
		double const extrapolated = ( 4.0*difference( 1, 3 ) - difference( 0, 4 ) )/3.0;
		double const gap = std::abs( extrapolated - vPrime )/std::abs( vPrime );
		std::printf( "    level %d: V' %.10e, difference %.10e, gap %.3e\n", level, vPrime, extrapolated, gap );
		// Measured: 2.5e-7 at level 0, 3.9e-10 at level 2.
		BOOST_TEST( gap < 1.0e-6, "level " << level << ": V' and the difference of V part by " << gap );
	}
}

/*
 * THE LINES END ON A BOX'S FITTED ENDS (EDGE-NEWTON-PLAN.md section 1.9,
 * assumption 2): each end a polygon z = g( R ) rather than the plane, here
 * tilted on purpose -- the lower rising, the upper falling -- so that the
 * end's slope is not zero where any line meets it. The band's end rows put
 * its end nodes on the ends, and a line read off it between its psi nodes
 * ends on them. V' is the difference of V, the ends' caps in V, and dR/dV
 * at fixed s, the throats pinned to their ends by ( N + c t ) . n = 0,
 * n = ( - g', 1 ), is the Richardson-extrapolated central difference of R
 * across lines at the same s, at every node: five lines off one band at
 * psi_N = 1/2, 1/2 -+ delta, 1/2 -+ 2 delta. On the band's map V' is the
 * difference of V up to the extrapolation's O( delta^4 ) and the band's
 * truncation, the same at every level, and asserted so. dR/dV is q_h's
 * (M-591), the band's R the map's: the two part by the discretisation error,
 * and that is asserted to fall under h.
 *
 * EACH END IS ONE SEGMENT ACROSS THE LINES. A vertex where lines meet the
 * end is a kink in the band's end column X( psi, -+1 ), which its Chebyshev
 * polynomial in psi resolves only algebraically: measured on the lower end
 * bent at R = 0.1 and 0.25 and the upper at 0.08 and 0.2, a line read between
 * psi nodes missed its end by 2.8e-5 m, and V' and dR/dV parted from their
 * differences by 1.0e-4, the same at levels 0 and 2 (the band at 17 x 2 x
 * 33). That is the band's corner floor (M-580), open; the run's ends are
 * such polygons.
 */
BOOST_AUTO_TEST_CASE( theLinesEndOnTheBoxsFittedEnds )
{
	int const order = 2;
	// Half the V' case's spacing: at 0.05 the extrapolation's own
	// truncation reads 1.1e-05 in dR/dV, on the plane as on these ends.
	double const delta = 0.025;
	meq::BandEnds const ends{ { 0.0, 1.0 }, { -vacuumThroat, -1.33 }, { 0.0, 1.0 }, { vacuumThroat, 1.38 } };
	auto height = []( std::vector<double> const &r, std::vector<double> const &z, double radius )
	{
		std::size_t i = 1;
		while ( i + 1 < r.size() && r[ i ] < radius )
			++i;
		double const slope = ( z[ i ] - z[ i - 1 ] )/( r[ i ] - r[ i - 1 ] );
		return z[ i - 1 ] + slope*( radius - r[ i - 1 ] );
	};
	std::printf( "\n  PY-5 on fitted ends, off the band: dR/dV against the central difference of R at fixed s, "
	             "k = %d\n", order );
	std::vector<double> slopeGaps;
	for ( int level = 0; level < 3; level += 2 )
	{
		Solved const solved = solveVacuum( level, order );
		meq::BandFamilyOptions options;
		options.labels = { 0.5 - 2.0*delta, 0.5 - delta, 0.5, 0.5 + delta, 0.5 + 2.0*delta };
		options.nodes = 9;
		meq::MirrorGeometry const f = vacuumFamily( solved, measuredBandEdge, ends, options );
		double offEnd = 0.0;
		for ( meq::MirrorFieldLine const &line : f.lines )
			offEnd = std::max( { offEnd,
			                     std::abs( line.z.front() - height( ends.lowerRadius, ends.lowerZ, line.radius.front() ) ),
			                     std::abs( line.z.back() - height( ends.upperRadius, ends.upperZ, line.radius.back() ) ) } );
		double worst = 0.0, worstEnds = 0.0, scale = 0.0;
		for ( std::size_t j = 0; j < f.s.size(); ++j )
		{
			auto difference = [ & ]( std::size_t lower, std::size_t upper )
			{
				return ( f.lines[ upper ].radius[ j ] - f.lines[ lower ].radius[ j ] )
				       /( f.lines[ upper ].volume - f.lines[ lower ].volume );
			};
			double const extrapolated = ( 4.0*difference( 1, 3 ) - difference( 0, 4 ) )/3.0;
			double const gap = std::abs( extrapolated - f.lines[ 2 ].dRdV[ j ] );
			scale = std::max( scale, std::abs( f.lines[ 2 ].dRdV[ j ] ) );
			worst = std::max( worst, gap );
			if ( j == 0 || j + 1 == f.s.size() )
				worstEnds = std::max( worstEnds, gap );
		}
		auto volumeDifference = [ & ]( std::size_t lower, std::size_t upper )
		{
			return ( f.lines[ upper ].volume - f.lines[ lower ].volume )/( f.lines[ upper ].psi - f.lines[ lower ].psi );
		};
		double const vPrime = f.lines[ 2 ].vPrime;
		double const vGap = std::abs( ( 4.0*volumeDifference( 1, 3 ) - volumeDifference( 0, 4 ) )/3.0 - vPrime )
		                    /std::abs( vPrime );
		std::printf( "    level %d: throat nodes on their ends to %.1e m; V' against the difference of V %.3e; "
		             "dR/dV against the difference, worst %.3e relative, at the throats %.3e\n", level,
		             offEnd, vGap, worst/scale, worstEnds/scale );
		std::fflush( stdout );
		// Measured in double: 4e-16 m; V' 2.0e-8 and 2.5e-10.
		BOOST_TEST( offEnd < 1.0e-12, "level " << level << ": a throat node is " << offEnd << " m off its end" );
		BOOST_TEST( vGap < 1.0e-7, "level " << level << ": V' and the difference of V part by " << vGap );
		slopeGaps.push_back( worst/scale );
	}
	// dR/dV is q_h's (M-591), R the band's: they part by the discretisation
	// error, which falls under h -- measured 2.1e-5 to 1.1e-6 in double, two
	// levels, nineteenfold.
	BOOST_TEST( slopeGaps.back() <= slopeGaps.front()/8.0, "dR/dV and the difference of R part by "
	            << slopeGaps.front() << " at level 0 and " << slopeGaps.back() << " at level 2" );
}

BOOST_AUTO_TEST_SUITE_END()

// ===========================================================================
// The status codes, on exact fields.
// ===========================================================================

BOOST_AUTO_TEST_SUITE( status )

/// The vacuum's throat inside the packs' peak: B rises to it and is least at
/// the midplane, and no bit is set.
BOOST_AUTO_TEST_CASE( aMirrorWhoseThroatIsItsPeakSetsNoBit )
{
	std::unique_ptr<ExactField> const f = exactField( machineCoils(), exactOrder, exactSize );
	meq::MirrorGeometryOptions options = measuredOptions();
	options.axialEdge = vacuumThroat;
	options.lines = 5;
	meq::MirrorGeometry const family = familyOn( *f->tracer, f->field(), exactOrder, options );
	Reference const reference( f->coils, vacuumThroat, family.s );
	checkStatus( family, reference, 0, "throat inside the peak" );

	// AND ON THE EXACT FIELD THE FAMILY IS THE TRACED ONE to the tracer's and
	// the fit's own accuracy: the extraction, with no discretisation under it.
	GeometryErrors const e = compare( family, referenceFamily( reference, family ) );
	printHeader();
	printErrors( "exact field", e );
	for ( int q = 0; q < Quantities; ++q )
		BOOST_TEST( e.rms[ q ] < 1.0e-6,
			quantityName[ q ] << " on the exact field is " << e.rms[ q ]
			<< " from the traced one, which is no discretisation error" );
}

/// The throat beyond the packs' centres: B peaks inside it on every line. On
/// the coarse field: the bit's margin is 0.1, and B is the coils' own.
BOOST_AUTO_TEST_CASE( aThroatBeyondThePeakSetsTheMaximumBit )
{
	double const throat = 1.8;
	std::unique_ptr<ExactField> const f = exactField( machineCoils(), exactOrder, coarseSize );
	meq::MirrorGeometryOptions options = measuredOptions();
	options.axialEdge = throat;
	options.lines = 5;
	meq::MirrorGeometry const family = familyOn( *f->tracer, f->field(), exactOrder, options );
	checkStatus( family, Reference( f->coils, throat, family.s ), meq::MirrorMaximumOffThroat,
	             "throat beyond the peak" );
}

/// A third pack at the midplane: B is largest there and least off it. On the
/// coarse field: the bit's margin is 0.045 or more, and B is the coils' own.
BOOST_AUTO_TEST_CASE( aBumpAtTheMidplaneSetsTheMinimumBit )
{
	std::unique_ptr<ExactField> const f = exactField( packsWithMiddle( 0.6 ), exactOrder,
	                                                  coarseSize );
	meq::MirrorGeometryOptions options = measuredOptions();
	options.axialEdge = vacuumThroat;
	options.lines = 5;
	meq::MirrorGeometry const family = familyOn( *f->tracer, f->field(), exactOrder, options );
	checkStatus( family, Reference( f->coils, vacuumThroat, family.s ),
	             meq::MirrorMinimumOffMidplane, "a bump at the midplane" );
}

BOOST_AUTO_TEST_SUITE_END()

// ===========================================================================
// An up-down asymmetric mirror: s = 0 at the midplane, each half its own.
// ===========================================================================

BOOST_AUTO_TEST_SUITE( asymmetric )

/*
 * ON THE EXACT FIELD OF UNEQUAL PACKS, s IS THE DEFINITION'S. The upper pack
 * carries half the lower's current, so every line crosses the midplane off
 * its arc length's middle -- by little, since a mirror's line runs nearly
 * along z and the halves' lengths part only at second order in its slope, so
 * the case is required to part them, and the two parametrisations below, by
 * a hundred times the agreement asserted. Against the traced field, whose nodes are placed by
 * each half's own arc length from the midplane crossing: every quantity --
 * each half's length, R and Z at the nodes, B there and dR/dV at fixed s,
 * which holds three points to their planes, the midplane among them -- to the
 * tracer's and the fit's accuracy, as on the symmetric mirror; the node s = 0
 * on z = 0 and at the line's own crossing; and the status codes the traced
 * field's, their margins printed. The same reference with its nodes placed by
 * the whole line's normalised arc length, ( s + 1 )/2, is printed and must be
 * far from the family: the case tells the two parametrisations apart.
 */
BOOST_AUTO_TEST_CASE( theMidplaneIsSZeroAndEachHalfIsNormalisedByItsOwnLength )
{
	std::unique_ptr<ExactField> const f = exactField( unequalPacks( upperPackFraction ),
	                                                  exactOrder, exactSize );
	meq::MirrorGeometryOptions options = measuredOptions();
	options.axialEdge = vacuumThroat;
	options.lines = 5;
	options.nodes = 17;
	meq::MirrorGeometry const family = familyOn( *f->tracer, f->field(), exactOrder, options );
	double const floor = 1.0e-6;
	BOOST_TEST_REQUIRE( family.s.size() == options.nodes );
	std::size_t const middle = ( family.s.size() - 1 )/2;
	BOOST_TEST_REQUIRE( family.s[ middle ] == 0.0 );

	Reference const reference( f->coils, vacuumThroat, family.s );
	ReferenceFamily const exact = referenceFamily( reference, family );
	std::printf( "\n  PY-5: unequal packs, the upper at %.1f of the lower's current\n",
	             upperPackFraction );
	for ( std::size_t l = 0; l < family.size(); ++l )
	{
		meq::MirrorFieldLine const &m = family.lines[ l ];
		ReferenceLine const &r = exact.lines[ l ];
		double const asymmetry = ( r.lengthLower - r.lengthUpper )/r.length;
		std::printf( "    psi_N %.3f: L_lower %.10f L_upper %.10f, traced %.10f %.10f; "
		             "( L_lower - L_upper )/L %.3e; s = 0 at ( %.10f, %.2e ), crossing %.10f\n",
		             m.normalisedFlux, m.lengthLower, m.lengthUpper, r.lengthLower,
		             r.lengthUpper, asymmetry, m.radius[ middle ], m.z[ middle ], m.rMidplane );
		BOOST_TEST( std::abs( asymmetry ) > 1.0e2*floor, "psi_N = " << m.normalisedFlux
		            << ": the halves are " << asymmetry << " of the line apart, so the case "
		            "does not pose an asymmetric line" );
		BOOST_TEST( std::abs( m.lengthLower + m.lengthUpper - m.length )
		            <= 4.0*std::numeric_limits<double>::epsilon()*m.length );
		BOOST_TEST( std::abs( m.z[ middle ] ) <= m.fitDistance,
			"psi_N = " << m.normalisedFlux << ": s = 0 is at z = " << m.z[ middle ] );
		BOOST_TEST( std::abs( m.radius[ middle ] - m.rMidplane ) <= m.fitDistance,
			"psi_N = " << m.normalisedFlux << ": s = 0 is at R = " << m.radius[ middle ]
			<< " and the line crosses z = 0 at " << m.rMidplane );
	}

	GeometryErrors const e = compare( family, exact );
	Reference const wholeLine( f->coils, vacuumThroat, family.s,
	                           meq::mirrorStatusThresholdDefault, true );
	GeometryErrors const other = compare( family, referenceFamily( wholeLine, family ) );
	printHeader();
	printErrors( "each half's s", e );
	printErrors( "whole line's", other );
	for ( int q = 0; q < Quantities; ++q )
		BOOST_TEST( e.rms[ q ] < floor, quantityName[ q ] << " on the exact asymmetric field is "
		            << e.rms[ q ] << " from the traced one, which is no discretisation error" );
	for ( Quantity const q : { Position, Field, DRDV } )
		BOOST_TEST( other.rms[ q ] > 1.0e2*floor,
			quantityName[ q ] << " at the whole line's normalisation is only " << other.rms[ q ]
			<< " from the family, so this case cannot tell the two apart" );
	checkStatus( family, reference, reference.line( family.lines.front().normalisedFlux ).status,
	             "unequal packs" );
}

/*
 * THE SOLVED ASYMMETRIC VACUUM'S FAMILY OFF THE BAND CONVERGES ON THE TRACED
 * FIELD AT k + 1, every quantity, as the symmetric one does: the meshed packs carrying
 * unequal currents, k = 2 over levels 0 to 2, five lines at seventeen nodes.
 * What the symmetric mirror cannot show is dR/dV's midplane pin, since there
 * c_m and the midplane's slide vanish; here they do not.
 */
BOOST_AUTO_TEST_CASE( theSolvedAsymmetricFamilyConvergesOnTheTracedField )
{
	int const order = 2;
	std::unique_ptr<Reference> reference;
	std::unique_ptr<ReferenceFamily> exact;
	std::printf( "\n  PY-5: the solved asymmetric vacuum's family off the band against the traced coil field, "
	             "k = %d\n", order );
	printHeader();
	std::vector<GeometryErrors> ladder;
	for ( int level = 0; level < 3; ++level )
	{
		Solved const solved = solveVacuum( level, order, unequalPacks( upperPackFraction ) );
		meq::MirrorGeometry const family = vacuumFamily( solved );
		BOOST_TEST_REQUIRE( family.size() == 5u );
		if ( !exact )
		{
			reference = std::make_unique<Reference>( unequalPacks( upperPackFraction ),
			                                         vacuumThroat, family.s );
			exact = std::make_unique<ReferenceFamily>( referenceFamily( *reference, family ) );
		}
		GeometryErrors const e = compare( family, *exact );
		char label[ 32 ];
		std::snprintf( label, sizeof label, "k = %d, level %d", order, level );
		printErrors( label, e );
		if ( statusDecided( e ) )
			BOOST_TEST( e.statusMismatches == 0, label << ": " << e.statusMismatches
			            << " lines' status codes differ from the traced field's" );
		ladder.push_back( e );
	}
	std::printf( "    k = %d rates   ", order );
	double const halvings = static_cast<double>( ladder.size() - 1 );
	for ( int q = 0; q < Quantities; ++q )
	{
		double const overall = meq::tests::rate( ladder.front().rms[ q ], ladder.back().rms[ q ],
		                                         std::pow( 2.0, halvings ) );
		std::printf( " %9.3f", overall );
		double const wanted = order + 1.0;
		BOOST_TEST( overall > wanted - 0.3,
				"k = " << order << ": the asymmetric " << quantityName[ q ] << " converges on the "
				"traced coil field at " << overall << " over the ladder against " << wanted );
	}
	std::printf( "\n" );
	std::fflush( stdout );
}

BOOST_AUTO_TEST_SUITE_END()

// ===========================================================================
// The options: every derived default, and every option off it.
// ===========================================================================

BOOST_AUTO_TEST_SUITE( options )

/*
 * THE DEFAULTS ARE DERIVED AS THEY SAY. The band is the whole plasma, alpha = 0
 * (MIRROR-BAND-PLAN.md MB-0), its first and last lines the labels'; the nodes are
 * 2 M - 1, M the largest mode count of any line's fit, at Chebyshev-Gauss-
 * Lobatto points on each half of [ -1, 1 ]; delta is the user's 1e-3, and each
 * line's threshold delta or its B fit's worst residual relative to B at the
 * midplane, whichever is larger; the quadrature is k + 2 points a panel; and
 * the line count is
 * ( k + 1 ) per element the band spans on the midplane, plus one -- so at two
 * degrees on one field the counts less one stand as their k + 1.
 *
 * On the exact field at twice its cell, coarseSize: what is asserted is how
 * each count is derived, not the field's accuracy, and a line's trace costs
 * about a quarter of the finer cell's, with half the lines.
 */
BOOST_AUTO_TEST_CASE( theDefaultsAreDerived )
{
	std::unique_ptr<ExactField> const f = exactField( machineCoils(), exactOrder, coarseSize );
	meq::MirrorGeometryOptions options;
	options.axialEdge = vacuumThroat;
	meq::MirrorGeometry const two = familyOn( *f->tracer, f->field(), 2, options );
	meq::MirrorGeometry const four = familyOn( *f->tracer, f->field(), 4, options );
	std::printf( "\n  PY-5: derived line counts %zu at k = 2 and %zu at k = 4, %zu and %zu nodes\n",
	             two.size(), four.size(), two.s.size(), four.s.size() );

	BOOST_TEST( two.bandEdge == 0.0 );
	BOOST_TEST( two.lines.front().normalisedFlux == 0.0 );
	BOOST_TEST( two.lines.back().normalisedFlux == 1.0 );
	BOOST_TEST_REQUIRE( two.size() > 2 );
	BOOST_TEST( ( two.size() - 1 )*5 == ( four.size() - 1 )*3,
		"the line counts less one, " << two.size() - 1 << " and " << four.size() - 1
		<< ", do not stand as k + 1 = 3 and 5" );

	BOOST_TEST( two.statusThreshold == 1.0e-3 );
	std::size_t modes = 0;
	for ( meq::MirrorFieldLine const &line : two.lines )
	{
		modes = std::max( modes, line.modes );
		BOOST_TEST( line.statusTolerance
		            == std::max( 1.0e-3, line.fieldFitResidual/line.bMidplane ) );
	}
	BOOST_TEST_REQUIRE( two.s.size() == 2*modes - 1 );
	std::size_t const half = modes;
	BOOST_TEST( two.s[ half - 1 ] == 0.0 );
	BOOST_TEST( two.s.front() == -1.0 );
	BOOST_TEST( two.s.back() == 1.0 );
	for ( std::size_t j = 0; j < half; ++j )
	{
		double const u = 0.5*( 1.0 - std::cos( M_PI*static_cast<double>( j )
		                                       /static_cast<double>( half - 1 ) ) );
		BOOST_TEST( std::abs( two.s[ half - 1 + j ] - u ) < 1.0e-15 );
		BOOST_TEST( std::abs( two.s[ j ] - ( u - 1.0 ) ) < 1.0e-15 );
	}

	// The quadrature, on three lines: the default's V' is k + 2's to the bit.
	options.lines = 3;
	meq::MirrorGeometry const unnamed = familyOn( *f->tracer, f->field(), 2, options );
	options.quadraturePoints = meq::mirrorQuadraturePoints( 2 );
	BOOST_TEST( options.quadraturePoints == 4 );
	meq::MirrorGeometry const named = familyOn( *f->tracer, f->field(), 2, options );
	for ( std::size_t l = 0; l < unnamed.size(); ++l )
		BOOST_TEST( named.lines[ l ].vPrime == unnamed.lines[ l ].vPrime,
			"the default quadrature is not k + 2's" );
}

/*
 * ONE TRACER SERVES EVERY THREAD. The family's lines are traced at once, each
 * from a seed nothing is known of, and are one thread's lines to the bit; and
 * the search that finds a seed's element is mfem::Mesh::FindPoints' own, which
 * is not reentrant, in every answer it gives, a point off the mesh included.
 */
BOOST_AUTO_TEST_CASE( theLinesAreOneThreadsToTheBit )
{
	std::unique_ptr<ExactField> const f = exactField( machineCoils(), exactOrder, coarseSize );
	meq::MirrorGeometryOptions options;
	options.axialEdge = vacuumThroat;
	options.lines = 17;
	int const threads = omp_get_max_threads();
	omp_set_num_threads( 1 );
	meq::MirrorGeometry const one = familyOn( *f->tracer, f->field(), exactOrder, options );
	omp_set_num_threads( 8 );
	meq::MirrorGeometry const many = familyOn( *f->tracer, f->field(), exactOrder, options );
	BOOST_TEST_REQUIRE( many.size() == one.size() );
	BOOST_TEST( many.s == one.s, boost::test_tools::per_element() );
	for ( std::size_t l = 0; l < one.size(); ++l )
	{
		BOOST_TEST( many.lines[ l ].radius == one.lines[ l ].radius, boost::test_tools::per_element() );
		BOOST_TEST( many.lines[ l ].z == one.lines[ l ].z, boost::test_tools::per_element() );
		BOOST_TEST( many.lines[ l ].field == one.lines[ l ].field, boost::test_tools::per_element() );
		BOOST_TEST( many.lines[ l ].vPrime == one.lines[ l ].vPrime );
	}

	// Points over the mesh's own box and a tenth beyond it.
	mfem::Vector low, high;
	f->mesh->GetBoundingBox( low, high );
	int const side = 40;
	mfem::DenseMatrix points( 2, side*side );
	for ( int i = 0; i < side; ++i )
		for ( int j = 0; j < side; ++j )
		{
			points( 0, i*side + j ) = low( 0 ) + ( high( 0 ) - low( 0 ) )*( -0.1 + 1.2*i/( side - 1.0 ) );
			points( 1, i*side + j ) = low( 1 ) + ( high( 1 ) - low( 1 ) )*( -0.1 + 1.2*j/( side - 1.0 ) );
		}
	mfem::Array<int> expected;
	mfem::Array<mfem::IntegrationPoint> where;
	int const inside = f->mesh->FindPoints( points, expected, where, false );
	std::vector<int> found( expected.Size() );
	std::vector<mfem::IntegrationPoint> at( expected.Size() );
	#pragma omp parallel for schedule( dynamic, 1 )
	for ( int i = 0; i < expected.Size(); ++i )
		found[ i ] = f->tracer->elementAt( points( 0, i ), points( 1, i ), at[ i ] );
	omp_set_num_threads( threads );
	BOOST_TEST( inside > side*side/2 );
	BOOST_TEST( inside < side*side );
	for ( int i = 0; i < expected.Size(); ++i )
	{
		BOOST_TEST( found[ i ] == expected[ i ] );
		if ( expected[ i ] >= 0 )
		{
			BOOST_TEST( at[ i ].x == where[ i ].x );
			BOOST_TEST( at[ i ].y == where[ i ].y );
		}
	}
}

/*
 * THE LINES' CURVES ALONE are the family's own, to the bit, with B read at the
 * nodes and nowhere else and nothing integrated along a line.
 */
BOOST_AUTO_TEST_CASE( theCurvesAloneAreTheFamilysOwn )
{
	std::unique_ptr<ExactField> const f = exactField( machineCoils(), exactOrder, coarseSize );
	std::size_t asked = 0;
	meq::MirrorField const own = f->field();
	meq::MirrorField const counted = [ & ]( std::vector<double> const &radius, std::vector<double> const &z,
	                                        std::vector<double> &bR, std::vector<double> &bZ )
	{
		asked += radius.size();
		own( radius, z, bR, bZ );
	};
	meq::MirrorGeometryOptions options;
	options.axialEdge = vacuumThroat;
	options.lines = 9;
	meq::MirrorGeometry const whole = familyOn( *f->tracer, counted, exactOrder, options );
	std::size_t const nodes = whole.s.size();
	BOOST_TEST( asked > 9*nodes );
	asked = 0;
	options.curvesOnly = true;
	meq::MirrorGeometry const curves = familyOn( *f->tracer, counted, exactOrder, options );
	BOOST_TEST( asked == 9*nodes );
	BOOST_TEST_REQUIRE( curves.size() == whole.size() );
	BOOST_TEST( curves.s == whole.s, boost::test_tools::per_element() );
	for ( std::size_t l = 0; l < whole.size(); ++l )
	{
		meq::MirrorFieldLine const &a = curves.lines[ l ], &b = whole.lines[ l ];
		BOOST_TEST( a.radius == b.radius, boost::test_tools::per_element() );
		BOOST_TEST( a.z == b.z, boost::test_tools::per_element() );
		BOOST_TEST( a.field == b.field, boost::test_tools::per_element() );
		BOOST_TEST( a.psi == b.psi );
		BOOST_TEST( a.normalisedFlux == b.normalisedFlux );
		BOOST_TEST( a.rMidplane == b.rMidplane );
		BOOST_TEST( a.length == b.length );
		BOOST_TEST( a.lengthLower == b.lengthLower );
		BOOST_TEST( a.lengthUpper == b.lengthUpper );
		BOOST_TEST( a.modes == b.modes );
		BOOST_TEST( a.vPrime == 0.0 );
		BOOST_TEST( a.volume == 0.0 );
		BOOST_TEST( a.dRdV.empty() );
	}
}

/*
 * A POINT BESIDE A HANGING NODE IS FOUND, on quadrilaterals with one cell
 * refined three times, where the element with the nearest centre and the one
 * that holds the point may share no vertex.
 */
BOOST_AUTO_TEST_CASE( aPointBesideAHangingNodeIsFound )
{
	mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D( 4, 4, mfem::Element::QUADRILATERAL, true, 1.0, 1.0 );
	for ( int level = 0; level < 3; ++level )
	{
		mfem::Array<int> refined;
		mfem::Vector centre( 2 );
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mesh.GetElementCenter( e, centre );
			if ( centre( 0 ) > 0.25 && centre( 0 ) < 0.5 && centre( 1 ) > 0.25 && centre( 1 ) < 0.5 )
				refined.Append( e );
		}
		mesh.GeneralRefinement( refined, 1 );
	}
	BOOST_TEST_REQUIRE( mesh.Nonconforming() );
	mfem::L2_FECollection const collection( 1, 2 );
	mfem::FiniteElementSpace scalar( &mesh, &collection ), pair( &mesh, &collection, 2 );
	mfem::GridFunction potential( &scalar ), flux( &pair );
	potential = 0.0;
	flux = 0.0;
	meq::ContourTracer const tracer( potential, flux );
	int const side = 101;
	int lost = 0;
	double furthest = 0.0;
	for ( int i = 0; i < side; ++i )
		for ( int j = 0; j < side; ++j )
		{
			double const x = i/( side - 1.0 ), y = j/( side - 1.0 );
			mfem::IntegrationPoint ip;
			int const element = tracer.elementAt( x, y, ip );
			if ( element < 0 )
			{
				++lost;
				continue;
			}
			mfem::Vector at( 2 );
			mesh.GetElementTransformation( element )->Transform( ip, at );
			furthest = std::max( furthest, std::hypot( at( 0 ) - x, at( 1 ) - y ) );
		}
	BOOST_TEST( lost == 0 );
	BOOST_TEST( furthest < 1.0e-12 );
	mfem::IntegrationPoint ip;
	BOOST_TEST( tracer.elementAt( 1.5, 0.5, ip ) == -1 );
}

/*
 * EVERY OPTION OFF ITS DEFAULT, each doing what it says: four lines on
 * [ 0.2, 0.8 ], nine nodes, twelve modes on every line, three Gauss points a
 * panel -- V' within the extraction's accuracy of the default's -- and the
 * threshold delta: 1/2, which the midplane bump's well does not clear; on the
 * throat beyond the peak, half and one and a half times that case's own
 * margin, which set and clear bit 2; and 0, which reads the bits at the fit's
 * residual alone. On the coarse field (coarseSize): each delta is a share of
 * a margin of 0.1, far above the field's error at either cell.
 */
BOOST_AUTO_TEST_CASE( everyOptionOffItsDefault )
{
	std::unique_ptr<ExactField> const f = exactField( machineCoils(), exactOrder, coarseSize );
	meq::MirrorGeometryOptions options = measuredOptions();
	options.axialEdge = vacuumThroat;
	options.lines = 4;
	options.bandEdge = 0.2;
	options.nodes = 9;
	meq::MirrorGeometry const plain = familyOn( *f->tracer, f->field(), exactOrder, options );
	BOOST_TEST_REQUIRE( plain.size() == 4u );
	for ( std::size_t l = 0; l < plain.size(); ++l )
		BOOST_TEST( std::abs( plain.lines[ l ].normalisedFlux - ( 0.2 + 0.2*static_cast<double>( l ) ) )
		            < 1.0e-15 );
	BOOST_TEST( plain.s.size() == 9u );
	for ( meq::MirrorFieldLine const &line : plain.lines )
		BOOST_TEST( line.radius.size() == 9u );

	// The lines at labels of the caller's own: the ones asked for, each the
	// line the even family has where they share a label.
	meq::MirrorGeometryOptions labelled = options;
	labelled.lines = 0;
	labelled.bandEdge = 0.0;
	labelled.labels = { 0.05, plain.lines[ 1 ].normalisedFlux, 0.93 };
	meq::MirrorGeometry const own = familyOn( *f->tracer, f->field(), exactOrder, labelled );
	BOOST_TEST_REQUIRE( own.size() == 3u );
	for ( std::size_t l = 0; l < own.size(); ++l )
		BOOST_TEST( own.lines[ l ].normalisedFlux == labelled.labels[ l ] );
	BOOST_TEST( own.lines[ 1 ].radius == plain.lines[ 1 ].radius, boost::test_tools::per_element() );
	BOOST_TEST( own.lines[ 1 ].vPrime == plain.lines[ 1 ].vPrime );
	BOOST_TEST( own.lines[ 0 ].rMidplane < own.lines[ 1 ].rMidplane );
	BOOST_TEST( own.lines[ 1 ].rMidplane < own.lines[ 2 ].rMidplane );

	// Twelve modes: every line carries them, and fits the points worse than
	// the ladder's count does.
	meq::MirrorGeometryOptions few = options;
	few.modes = 12;
	meq::MirrorGeometry const asked = familyOn( *f->tracer, f->field(), exactOrder, few );
	for ( std::size_t l = 0; l < asked.size(); ++l )
	{
		BOOST_TEST( asked.lines[ l ].modes == 12u );
		BOOST_TEST( asked.lines[ l ].fitDistance > plain.lines[ l ].fitDistance,
			"twelve modes fit no worse than the ladder's " << plain.lines[ l ].modes );
	}

	// Three Gauss points a panel: V' within the extraction's accuracy of the
	// default's k + 2.
	meq::MirrorGeometryOptions sparse = options;
	sparse.quadraturePoints = 3;
	meq::MirrorGeometry const coarse = familyOn( *f->tracer, f->field(), exactOrder, sparse );
	for ( std::size_t l = 0; l < coarse.size(); ++l )
	{
		double const gap = std::abs( coarse.lines[ l ].vPrime - plain.lines[ l ].vPrime )
		                   /plain.lines[ l ].vPrime;
		std::printf( "    psi_N %.2f: 12 modes fit %.2e against %.2e at %zu; 3 points: V' %.3e "
		             "from the default's\n", asked.lines[ l ].normalisedFlux,
		             asked.lines[ l ].fitDistance, plain.lines[ l ].fitDistance,
		             plain.lines[ l ].modes, gap );
		BOOST_TEST( gap < 1.0e-6 );
	}

	std::unique_ptr<ExactField> const bump = exactField( packsWithMiddle( 0.6 ), exactOrder,
	                                                     coarseSize );
	meq::MirrorGeometryOptions loose;
	loose.axialEdge = vacuumThroat;
	loose.lines = 3;
	loose.statusTolerance = 0.5;
	meq::MirrorGeometry const tolerant = familyOn( *bump->tracer, bump->field(), exactOrder, loose );
	for ( meq::MirrorFieldLine const &line : tolerant.lines )
	{
		BOOST_TEST( line.statusTolerance == 0.5 );
		BOOST_TEST( line.status == 0, "a well shallower than half of B was flagged" );
	}

	// delta about the throat-beyond-the-peak case's own margin, 1 - B_throat/
	// B_max, the traced field's: below it the bit, above it none.
	double const throat = 1.8;
	meq::MirrorGeometryOptions beyond;
	beyond.axialEdge = throat;
	beyond.lines = 3;
	meq::MirrorGeometry const plainBeyond = familyOn( *f->tracer, f->field(), exactOrder, beyond );
	Reference const traced( f->coils, throat, plainBeyond.s );
	double leastMargin = 1.0, mostMargin = 0.0;
	for ( meq::MirrorFieldLine const &line : plainBeyond.lines )
	{
		ReferenceLine const r = traced.line( line.normalisedFlux );
		double const margin = 1.0 - std::min( r.throatRatioLower, r.throatRatioUpper );
		leastMargin = std::min( leastMargin, margin );
		mostMargin = std::max( mostMargin, margin );
	}
	std::printf( "    throat at %.1f: margins 1 - B_throat/B_max %.3e to %.3e\n", throat,
	             leastMargin, mostMargin );
	for ( double const factor : { 0.5, 1.5 } )
	{
		meq::MirrorGeometryOptions at = beyond;
		at.statusTolerance = factor*( factor < 1.0 ? leastMargin : mostMargin );
		meq::MirrorGeometry const read = familyOn( *f->tracer, f->field(), exactOrder, at );
		for ( meq::MirrorFieldLine const &line : read.lines )
		{
			BOOST_TEST_REQUIRE( line.statusTolerance == at.statusTolerance,
				"the fit's residual floor " << line.fieldFitResidual/line.bMidplane
				<< " is above delta = " << at.statusTolerance << ", so delta is not what is read" );
			BOOST_TEST( line.status == ( factor < 1.0 ? meq::MirrorMaximumOffThroat : 0 ),
				"psi_N = " << line.normalisedFlux << " at delta = " << at.statusTolerance
				<< " reads " << line.status );
		}
	}

	// delta = 0: the bits at the fit's own residual.
	meq::MirrorGeometryOptions floor = beyond;
	floor.statusTolerance = 0.0;
	meq::MirrorGeometry const floored = familyOn( *f->tracer, f->field(), exactOrder, floor );
	BOOST_TEST( floored.statusThreshold == 0.0 );
	for ( meq::MirrorFieldLine const &line : floored.lines )
	{
		BOOST_TEST( line.statusTolerance == line.fieldFitResidual/line.bMidplane );
		BOOST_TEST( line.status == meq::MirrorMaximumOffThroat );
	}
}

/// What cannot be built is refused, and says which line and why.
BOOST_AUTO_TEST_CASE( whatCannotBeBuiltIsRefused )
{
	std::unique_ptr<ExactField> const f = exactField( machineCoils(), exactOrder, exactSize );
	auto refused = [ & ]( meq::MirrorGeometryOptions const &options )
	{
		BOOST_CHECK_THROW( familyOn( *f->tracer, f->field(), exactOrder, options ),
		                   std::invalid_argument );
	};
	meq::MirrorGeometryOptions good;
	good.axialEdge = vacuumThroat;
	good.lines = 3;
	meq::MirrorGeometryOptions bad = good;
	bad.axialEdge = 0.0;
	refused( bad );
	bad = good;
	bad.bandEdge = 0.5;
	refused( bad );
	bad = good;
	bad.lines = 1;
	refused( bad );
	bad = good;
	bad.nodes = 1;
	refused( bad );
	bad = good;
	bad.nodes = 8;
	refused( bad );
	bad = good;
	bad.statusTolerance = -1.0;
	refused( bad );
	bad = good;
	bad.statusTolerance = 1.0;
	refused( bad );
	bad = good;
	bad.modes = 1000000;
	refused( bad );
	bad = good;
	bad.labels = { 0.2, 0.8 };   // and good's own count of lines
	refused( bad );
	bad.lines = 0;
	bad.labels = { 0.2, 1.2 };
	refused( bad );
	bad.labels = { 0.8, 0.2 };
	refused( bad );
	bad.labels = { 0.5 };
	refused( bad );

	// A THROAT THE LINES NEVER REACH: past the field's own edge, |z| = 2.1.
	bad = good;
	bad.axialEdge = 2.5;
	try
	{
		familyOn( *f->tracer, f->field(), exactOrder, bad );
		BOOST_ERROR( "a throat beyond the field was not refused" );
	}
	catch ( std::runtime_error const &error )
	{
		std::string const what = error.what();
		BOOST_TEST( what.find( "throat" ) != std::string::npos, what );
		BOOST_TEST( what.find( "psi_N" ) != std::string::npos, what );
	}
}

BOOST_AUTO_TEST_SUITE_END()

// ===========================================================================
// mirror-rotating through meq::Run, under h and k.
// ===========================================================================

#ifdef MEQ_RUN_PATH

BOOST_AUTO_TEST_SUITE( driver )

namespace
{
	char const *const scratch = "mirror-geometry-scratch";

	/// The shipped example at degree @a order and @a levels uniform
	/// refinements of its mesh, with FluxSurfaces and the family's sizes.
	std::string mirrorVariant( int order, int levels, std::string const &prefix,
	                           std::string const &output )
	{
		std::string text = meq::test::shippedConfig( "tests/data/mirror-rotating.toml" );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "the shipped mirror has no " << from );
			text.replace( at, from.size(), to );
		};
		replace( "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( order ) + "\n" );
		replace( "\n[mesh]\n", "\n[mesh]\nRefinementLevels = " + std::to_string( levels ) + "\n" );
		replace( "\nDirectory = \".\"\n", "\nDirectory = \"" + std::string( scratch ) + "\"\n" );
		replace( "\nPrefix = \"mirror-rotating\"\n", "\nPrefix = \"" + prefix + "\"\n" + output );
		return text;
	}

	/// mirror-rotating's mesh, made by meq-run's generator, which every
	/// variant reads.
	void makeMirrorMesh()
	{
		std::filesystem::create_directories( scratch );
		std::string const config = std::string( scratch ) + "/mesh.toml";
		std::ofstream( config ) << mirrorVariant( 2, 0, "mesh", "" );
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " "
		                                  + config + " > " + scratch + "/mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make mirror-rotating's mesh; see "
		                    << scratch << "/mesh.log" );
	}

	/// The mirror group's variable @a name, as the in-memory file holds it.
	std::vector<double> column( meq::Dataset const &group, char const *name )
	{
		meq::DatasetVariable const *variable = group.variable( name );
		BOOST_TEST_REQUIRE( variable != nullptr, "the mirror group has no " << name );
		if ( auto const *doubles = std::get_if<std::vector<double>>( &variable->values ) )
			return *doubles;
		std::vector<double> out;
		for ( int const value : std::get<std::vector<int>>( variable->values ) )
			out.push_back( value );
		return out;
	}
}

/*
 * mirror-rotating SOLVED, through meq::Run as meq and Python run it: the
 * family Run::fluxSurfaces() writes, read off the inverse band at its derived
 * counts (Run::Impl::bandFamily(), INVERSE-EQUILIBRIUM-PLAN.md IE-2), at the
 * same five labels and seventeen nodes on every rung. The mesh is meq-run's,
 * made once.
 *
 * UNDER h, at k = 2, levels 1 to 3, against the finest: the band solves the
 * equation with psi_h's contours on its edges and the solve's own F, so its
 * family carries psi_h's error, and M-262's design rate is psi_h's:
 * min( k + 1, 3.5 ) = 3, F vanishing at the inner label only at j = 2. Level
 * 0 is outside the asymptotic range below k = 3 (M-262). The mesh is cut from
 * a disc, unfitted, so the one pair's rate is asserted at 0.3 of slack
 * (CLAUDE_HDGGS.md, *how to assert a rate*). The band's own truncation is
 * held below 5e-9 of the extent by its derived counts (M-581), under the
 * 1e-7 the finest difference reaches.
 *
 * UNDER k, at level 1: k = 3 against the same finest rung is closer than
 * k = 2 is, in every quantity.
 *
 * B AT THE THROAT NODES, s = -+1, IS ITS OWN QUANTITY, B_throats, and B the
 * nodes inside them. B is a fit along the line to the continuous flux's
 * (Run's bandFamily(), MEASUREMENTS.md M-787), and the throats lie on the
 * box's ends, element faces where q_h is two-valued: no sample of the fit is
 * on one, the nearest 7.5e-5 of the half length inside, and B_throats is the
 * fit's own at the end. Read on the face itself, the sampler took the element
 * beyond the end for some lines, where q_h converges at 1.3 to 2.7 against
 * 3.5 to 4.8 on the support's side, and the rate fell to 2.4 (M-589). The
 * field a micron either side of the first rung's throat nodes is printed,
 * line by line, with its jump across the end.
 *
 * THROUGH THE SNAPSHOT (MANTA-EQUILIBRIUM-PLAN.md section 8.4, MC-1): each
 * run is handed the five labels as a session's decided lines, the family is
 * read from meq::Run::snapshot() first, and the file fluxSurfaces() writes
 * afterwards is asserted equal to the snapshot's to the bit.
 *
 * THE STATUS CODES ARE THE SAME ON EVERY RUNG, AND NONE IS SET. The throat
 * is the packs' centre plane, and B's maximum along a line sits a small
 * distance inside it, B_throat/B_max within a few 1e-4 of one: under the
 * threshold delta = 1e-3, so bit 2 is clear (M-446).
 */
BOOST_AUTO_TEST_CASE( theShippedMirrorsFamilyConvergesUnderHAndK )
{
	makeMirrorMesh();

	std::vector<std::string> const columns = { "V_prime", "L_parallel", "L_parallel_lower", "L_parallel_upper",
	                                           "R_max", "R_min", "mirror_ratio_lower", "mirror_ratio_upper", "V",
	                                           "B_midplane", "R", "Z", "B", "dR_dV" };
	std::vector<std::string> names = columns;
	names.push_back( "B_throats" );
	struct Rung
	{
		int order = 0, level = 0;
		std::map<std::string, std::vector<double>> values;
		std::vector<double> status;
		std::vector<double> inside, outside;   ///< |B| a micron either side of the first rung's throat nodes
	};
	std::vector<double> probeR, probeZ;
	auto solved = [ & ]( int order, int level )
	{
		Rung rung;
		rung.order = order;
		rung.level = level;
		std::string const prefix = "k" + std::to_string( order ) + "l" + std::to_string( level );
		meq::RunOptions options;
		options.configPath = prefix + ".toml";
		options.configText = mirrorVariant( order, level, prefix,
			"FluxSurfaces = true\nMirrorLineCount = 5\nMirrorNodeCount = 17\n" );
		options.meshReady = true;
		options.version = "MirrorGeometry";
		options.mirrorDecisions.lines = { 0.05, 0.275, 0.5, 0.725, 0.95 };
		meq::Run run( options );
		BOOST_TEST_REQUIRE( run.prepare() == 0 );
		BOOST_TEST_REQUIRE( run.solve() == 0, prefix << " did not solve" );
		// THROUGH THE SNAPSHOT: the lines the session serves, read first.
		std::shared_ptr<meq::EquilibriumSnapshot const> const snapshot = run.snapshot();
		BOOST_TEST_REQUIRE( snapshot->mirror );
		meq::MirrorGeometry const &family = *snapshot->mirror;
		BOOST_TEST_REQUIRE( family.lines.size() == 5u );
		BOOST_TEST( family.s.size() == 17u );
		std::shared_ptr<meq::Dataset const> const file =
			run.fluxSurfaces( std::string( scratch ) + "/" + prefix + "_surfaces.nc" );
		meq::Dataset const *group = file->group( meq::mirrorGroupName );
		BOOST_TEST_REQUIRE( group != nullptr );
		meq::DatasetAttribute const *geometry = group->attribute( "geometry" );
		BOOST_TEST_REQUIRE( geometry != nullptr );
		BOOST_TEST( std::get<std::string>( geometry->value ) == "inverse band" );
		for ( std::string const &name : columns )
			rung.values[ name ] = column( *group, name.c_str() );
		// The file writes what the snapshot serves, to the bit.
		for ( meq::MirrorLineColumn const &line : meq::mirrorLineColumns() )
		{
			std::vector<double> mine;
			for ( meq::MirrorFieldLine const &each : family.lines )
				mine.push_back( line.of( each ) );
			BOOST_TEST( column( *group, line.name ) == mine,
				prefix << ": the file's " << line.name << " is not the snapshot's" );
		}
		for ( meq::MirrorNodeColumn const &node : meq::mirrorNodeColumns() )
		{
			std::vector<double> mine;
			for ( meq::MirrorFieldLine const &each : family.lines )
				mine.insert( mine.end(), ( each.*node.member ).begin(), ( each.*node.member ).end() );
			BOOST_TEST( column( *group, node.name ) == mine,
				prefix << ": the file's " << node.name << " is not the snapshot's" );
		}
		// B at the throat nodes, s = -+1, apart from B inside them.
		std::vector<double> const b = rung.values.at( "B" );
		std::vector<double> inside, throats;
		for ( std::size_t m = 0; m < b.size(); ++m )
			( m%17 == 0 || m%17 == 16 ? throats : inside ).push_back( b[ m ] );
		rung.values[ "B" ] = inside;
		rung.values[ "B_throats" ] = throats;
		rung.status = column( *group, meq::mirrorStatusName );
		// The solved field a micron either side of the first rung's throat
		// nodes: on the support's side of its end, and beyond it.
		{
			std::vector<double> const r = column( *group, "R" ), z = column( *group, "Z" );
			if ( probeR.empty() )
				for ( std::size_t m = 0; m + 16 < r.size(); m += 17 )
					for ( std::size_t j : { m, m + 16 } )
					{
						probeR.push_back( r[ j ] );
						probeZ.push_back( z[ j ] );
					}
			for ( int side : { 1, -1 } )
			{
				std::vector<double> zs = probeZ;
				for ( double &value : zs )
					value -= side*1.0e-6*( value > 0.0 ? 1.0 : -1.0 );
				meq::Run::Samples const found = run.sampleAt( probeR, zs );
				std::vector<double> &into = side == 1 ? rung.inside : rung.outside;
				for ( std::size_t m = 0; m < probeR.size(); ++m )
					into.push_back( std::hypot( found.bR[ m ], found.bZ[ m ] ) );
			}
		}
		std::printf( "    k = %d, level %d: the band at", order, level );
		for ( char const *count : { "band_psi_nodes", "band_sigma_domains", "band_sigma_nodes" } )
			if ( meq::DatasetAttribute const *attribute = group->attribute( count ) )
				std::printf( " %s %d", count + 5, std::get<std::vector<int>>( attribute->value ).front() );
		std::printf( "\n" );
		std::fflush( stdout );
		return rung;
	};
	// RMS relative difference of each quantity from the reference's.
	auto apart = []( Rung const &a, Rung const &reference, std::string const &name )
	{
		std::vector<double> const &x = a.values.at( name );
		std::vector<double> const &y = reference.values.at( name );
		double scale = 0.0, sum = 0.0;
		for ( std::size_t i = 0; i < x.size(); ++i )
		{
			scale = std::max( scale, std::abs( y[ i ] ) );
			sum += ( x[ i ] - y[ i ] )*( x[ i ] - y[ i ] );
		}
		return std::sqrt( sum/static_cast<double>( x.size() ) )/scale;
	};

	std::printf( "\n  PY-5: mirror-rotating's family off the band, RMS relative difference from k = 2, "
	             "level 3\n" );
	std::vector<Rung> rungs;
	for ( int level = 1; level <= 3; ++level )
		rungs.push_back( solved( 2, level ) );
	rungs.push_back( solved( 3, 1 ) );
	Rung const &finest = rungs[ 2 ];

	std::printf( "    %-16s", "" );
	for ( std::string const &name : names )
		std::printf( " %11.11s", name.c_str() );
	std::printf( "\n" );
	for ( std::size_t r : { 0u, 1u, 3u } )
	{
		std::printf( "    k = %d, level %d  ", rungs[ r ].order, rungs[ r ].level );
		for ( std::string const &name : names )
			std::printf( " %11.3e", apart( rungs[ r ], finest, name ) );
		std::printf( "\n" );
	}
	std::printf( "    k = 2 rate      " );
	double const wanted = std::min( 2 + 1.0, 3.5 );
	for ( std::string const &name : names )
	{
		double const rate = meq::tests::rate( apart( rungs[ 0 ], finest, name ), apart( rungs[ 1 ], finest, name ),
		                                      2.0 );
		std::printf( " %11.3f", rate );
		BOOST_TEST( rate > wanted - 0.3, "k = 2: mirror-rotating's " << name << " converges at " << rate
		            << " under h against " << wanted );
		BOOST_TEST( apart( rungs[ 3 ], finest, name ) < apart( rungs[ 0 ], finest, name ),
		            "level 1: k = 3's " << name << " is no closer to the finest than k = 2's" );
	}
	std::printf( "\n" );
	// B at the throats line by line, lower and upper, against the finest.
	for ( std::size_t r : { 0u, 1u, 3u } )
	{
		std::vector<double> const &b = rungs[ r ].values.at( "B_throats" );
		std::vector<double> const &f = finest.values.at( "B_throats" );
		std::printf( "      B_throats, k = %d, level %d, by line (lower, upper):", rungs[ r ].order, rungs[ r ].level );
		for ( std::size_t m = 0; m + 1 < b.size(); m += 2 )
			std::printf( " %.1e %.1e", std::abs( b[ m ] - f[ m ] )/f[ m ], std::abs( b[ m + 1 ] - f[ m + 1 ] )/f[ m + 1 ] );
		std::printf( "\n" );
	}
	// The same a micron inside the support and a micron beyond it, at fixed points.
	for ( std::size_t r : { 0u, 1u, 3u } )
		for ( int side : { 1, -1 } )
		{
			std::vector<double> const &b = side == 1 ? rungs[ r ].inside : rungs[ r ].outside;
			std::vector<double> const &f = side == 1 ? finest.inside : finest.outside;
			std::printf( "      |B| %s the end, k = %d, level %d, by line (lower, upper):", side == 1 ? "inside" : "beyond",
			             rungs[ r ].order, rungs[ r ].level );
			for ( std::size_t m = 0; m < b.size(); ++m )
				std::printf( " %.1e", std::abs( b[ m ] - f[ m ] )/f[ m ] );
			std::printf( "\n" );
		}
	{
		std::printf( "      the jump across the end at the finest, relative:" );
		for ( std::size_t m = 0; m < finest.inside.size(); ++m )
			std::printf( " %.1e", std::abs( finest.inside[ m ] - finest.outside[ m ] )/finest.inside[ m ] );
		std::printf( "\n" );
	}
	std::printf( "      status by rung:" );
	for ( Rung const &rung : rungs )
	{
		std::printf( "  " );
		for ( double const bits : rung.status )
			std::printf( "%d", static_cast<int>( bits ) );
	}
	std::printf( "\n" );
	std::fflush( stdout );
	for ( Rung const &rung : rungs )
		for ( double const bits : rung.status )
			BOOST_TEST( bits == 0.0, "k = " << rung.order << ", level " << rung.level << ": a line reads status "
			            << bits << ", where B_throat/B_max is within delta = 1e-3 of one on every line" );
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE( wells )

using namespace driver;

/*
 * B ALONG EVERY LINE SERVED HAS ONE WELL, ON THE COARSEST MESHES TOO, WITH NO
 * THRESHOLD: a bounce average along the line is refused by a second well of
 * any depth (gffp's), and this machine's coils give each line one, so any
 * other is the discretisation's. As a session is served them: 41 lines of 65
 * nodes at [accuracy] Target 1e-3, the band's counts the ladder's own. Counted
 * on the nodes here, and by MirrorNotOneWell between them too. With its coils
 * marked their own image about z = 0 the band is solved on its upper half, and
 * every line is its own image to the bit, s = 0 at z = 0. R along each has one
 * maximum, and phi, a function of R there, with it.
 */
BOOST_AUTO_TEST_CASE( everyLineServedHasOneWell )
{
	makeMirrorMesh();
	std::printf( "\n  B's wells along mirror-rotating's 41 lines, Target 1e-3\n" );
	struct Case
	{
		int order, level;
		bool marked;
	};
	for ( auto const &[ order, level, marked ] :
	      { Case{ 2, 0, false }, Case{ 3, 0, false }, Case{ 2, 1, false }, Case{ 2, 0, true } } )
	{
		std::string const prefix = "wells-k" + std::to_string( order ) + "l" + std::to_string( level )
		                           + ( marked ? "-even" : "" );
		meq::RunOptions options;
		options.configPath = prefix + ".toml";
		options.configText = mirrorVariant( order, level, prefix, "MirrorLineCount = 41\nMirrorNodeCount = 65\n" )
		                     + "\n[accuracy]\nTarget = 1e-3\n";
		if ( marked )
		{
			std::string const table = "\n[conductors]\n";
			std::size_t const at = options.configText.find( table );
			BOOST_TEST_REQUIRE( at != std::string::npos );
			options.configText.insert( at + table.size(), "UpDownSymmetric = true\n" );
		}
		options.meshReady = true;
		options.version = "MirrorGeometry";
		meq::Run run( options );
		BOOST_TEST_REQUIRE( run.prepare() == 0 );
		BOOST_TEST_REQUIRE( run.solve() == 0, prefix << " did not solve" );
		std::shared_ptr<meq::EquilibriumSnapshot const> const snapshot = run.snapshot();
		BOOST_TEST_REQUIRE( snapshot->mirror );
		meq::MirrorGeometry const &family = *snapshot->mirror;
		BOOST_TEST( family.lines.size() == 41u );
		int wrong = 0;
		for ( meq::MirrorFieldLine const &line : family.lines )
		{
			int minima = 0, maxima = 0, bulges = 0;
			std::vector<double> const &b = line.field, &r = line.radius;
			for ( std::size_t j = 1; j + 1 < b.size(); ++j )
			{
				bulges += r[ j ] >= r[ j - 1 ] && r[ j ] > r[ j + 1 ] ? 1 : 0;
				minima += b[ j ] <= b[ j - 1 ] && b[ j ] < b[ j + 1 ] ? 1 : 0;
				maxima += b[ j ] >= b[ j - 1 ] && b[ j ] > b[ j + 1 ] ? 1 : 0;
			}
			bool const one = minima == 1 && maxima <= 2 && bulges == 1 && ( line.status & meq::MirrorNotOneWell ) == 0;
			wrong += one ? 0 : 1;
			if ( marked )
			{
				std::vector<double> below = line.z;
				for ( double &z : below )
					z = -z;
				BOOST_TEST( ( std::equal( b.begin(), b.end(), b.rbegin() ) && std::equal( r.begin(), r.end(), r.rbegin() )
				              && std::equal( below.begin(), below.end(), line.z.rbegin() )
				              && line.z[ line.z.size()/2 ] == 0.0 && line.lengthLower == line.lengthUpper ),
				            "the line at psi_N = " << line.normalisedFlux << " is not its own image about z = 0" );
			}
			BOOST_TEST( one, "k = " << order << ", level " << level << ": B along the line at psi_N = "
			            << line.normalisedFlux << " has " << minima << " minima and " << maxima
			            << " maxima on its nodes and R " << bulges << ", and reads status " << line.status );
		}
		std::printf( "    k = %d, level %d%s: band %zu x %zu x %zu, B's degree %zu, %d lines without one well\n", order,
		             level, marked ? ", marked" : "", family.bandPsiNodes, family.bandSigmaDomains,
		             family.bandSigmaNodes, family.fieldDegree, wrong );
		std::fflush( stdout );
	}
}

BOOST_AUTO_TEST_SUITE_END()

#endif
