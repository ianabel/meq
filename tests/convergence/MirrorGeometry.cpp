/*
 * PY-5: A MIRROR'S TRANSPORT GEOMETRY, ON ITS OPEN FIELD LINES.
 *
 * PYTHON-PLAN.md, PY-5, is the specification and its acceptance list is what
 * this file asserts:
 *
 *   * vacuum: on MR-3's vacuum mirror (MirrorMachine.hpp, the packs meshed),
 *     the family meq::extractMirrorGeometry() builds from the solved field
 *     against meq::coilPsi()'s own field traced by an adaptive ODE
 *     integration -- V', L_par, R_max, R_min, the ratios, B( psi, s ),
 *     dR/dV and the status codes -- within the discretisation error, which
 *     falls at its order under h and k;
 *   * finiteDifference: V' against a central difference of V( psi );
 *   * status: a field whose B is not least at the midplane, and a throat
 *     beyond the coils' peak, each set their bit at the threshold delta, on
 *     the exact field, and the margin each clears it by is printed;
 *   * asymmetric: packs carrying unequal currents, so that each line's
 *     midplane crossing is not its arc length's middle: s = 0 on z = 0, each
 *     half at its own normalisation, and dR/dV at that s, against the traced
 *     field;
 *   * options: every derived count and tolerance off its default;
 *   * driver: mirror-rotating solved through meq::Run, whose
 *     Run::fluxSurfaces() writes the family, converging under h and k.
 *
 * The .nc against Python, to the bit, is tests/python/test_results.py's.
 */

#define BOOST_TEST_MODULE MirrorGeometry
#include <boost/test/unit_test.hpp>

#include <boost/numeric/odeint.hpp>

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
#include <memory>
#include <string>
#include <vector>

#include "mfem.hpp"

#include "meq/Coils.hpp"
#include "meq/Field.hpp"
#include "meq/FluxSurfaces.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/MirrorExtraction.hpp"
#include "meq/MirrorGeometry.hpp"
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
			std::vector<double> d( family.s.size() );
			double const vPrime = out.sign*2.0*M_PI*line.inverseField;
			for ( std::size_t j = 0; j < d.size(); ++j )
			{
				double const one = ( p1.radius[ j ] - m1.radius[ j ] )/( 2.0*delta );
				double const two = ( p2.radius[ j ] - m2.radius[ j ] )/( 4.0*delta );
				d[ j ] = ( 4.0*one - two )/3.0/span/vPrime;
			}
			out.dRdV.push_back( d );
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

	/// THE BAND M-444 TO M-447 WERE MEASURED ON, alpha = 0.05, given rather
	/// than taken from meq::mirrorBandEdgeDefault, so that the measurements
	/// stand whatever the coupling's default; theDefaultsAreDerived reads the
	/// default itself.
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

	meq::MirrorField sampledField( Solved const &solved )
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

	meq::MirrorGeometry vacuumFamily( Solved const &solved, int order,
	                                  meq::MirrorGeometryOptions const &options )
	{
		meq::ContourTracer const tracer( *solved.solve->solver );
		return familyOn( tracer, sampledField( solved ), order, options );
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
 * THE FAMILY ON THE SOLVED VACUUM AGAINST meq::coilPsi()'s OWN FIELD LINES.
 *
 * Five lines at seventeen nodes, both off their defaults, so that every level
 * and degree is compared at the same labels and the same s. The reference is
 * traced once. Every quantity is an RMS over the family, relative, and every
 * status code must be the traced field's at every level -- on this throat
 * none is set, B rising all the way to it. The ladder stops near 1e-7, above
 * which every error is still the discretisation's (M-444).
 */
BOOST_AUTO_TEST_CASE( theFamilyConvergesOnTheTracedCoilField )
{
	meq::MirrorGeometryOptions options = measuredOptions();
	options.axialEdge = vacuumThroat;
	options.lines = 5;
	options.nodes = 17;
	int const levelsAt[ 3 ] = { 4, 3, 2 };

	std::unique_ptr<Reference> reference;
	std::unique_ptr<ReferenceFamily> exact;
	std::printf( "\n  PY-5: the vacuum mirror's family against the traced coil field, "
	             "RMS relative\n" );
	printHeader();
	for ( int order = 1; order <= 3; ++order )
	{
		std::vector<GeometryErrors> ladder;
		for ( int level = 0; level < levelsAt[ order - 1 ]; ++level )
		{
			Solved const solved = solveVacuum( level, order );
			meq::MirrorGeometry const family = vacuumFamily( solved, order, options );
			BOOST_TEST_REQUIRE( family.size() == options.lines );
			BOOST_TEST_REQUIRE( family.s.size() == options.nodes );
			if ( !exact )
			{
				reference = std::make_unique<Reference>( machineCoils(), vacuumThroat, family.s );
				exact = std::make_unique<ReferenceFamily>( referenceFamily( *reference, family ) );
			}
			GeometryErrors const e = compare( family, *exact );
			char label[ 32 ];
			std::snprintf( label, sizeof label, "k = %d, level %d", order, level );
			printErrors( label, e );
			BOOST_TEST( e.statusMismatches == 0, label << ": " << e.statusMismatches
			            << " lines' status codes differ from the traced field's" );
			ladder.push_back( e );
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
		std::printf( "\n" );
		std::fflush( stdout );
	}
}

/*
 * V' IS THE DERIVATIVE OF V. Three lines at psi_N = 1/2 and 1/2 -+ delta,
 * which is what alpha = 1/2 - delta and three lines pose, and the same at
 * 2 delta: the Richardson-extrapolated central difference of V( psi ) against
 * V' of the middle line, which is computed from B and not from V. The two
 * meet within the discretisation error, which falls under h.
 */
BOOST_AUTO_TEST_CASE( theVolumeDerivativeIsTheDifferenceOfTheVolume )
{
	int const order = 2;
	double const delta = 0.05;
	std::printf( "\n  PY-5: V' against the central difference of V( psi ), k = %d\n", order );
	std::vector<double> gaps;
	for ( int level = 0; level < 3; ++level )
	{
		Solved const solved = solveVacuum( level, order );
		auto difference = [ & ]( double step, double &vPrime )
		{
			meq::MirrorGeometryOptions options = measuredOptions();
			options.axialEdge = vacuumThroat;
			options.lines = 3;
			options.bandEdge = 0.5 - step;
			meq::MirrorGeometry const family = vacuumFamily( solved, order, options );
			vPrime = family.lines[ 1 ].vPrime;
			return ( family.lines[ 2 ].volume - family.lines[ 0 ].volume )
			       /( family.lines[ 2 ].psi - family.lines[ 0 ].psi );
		};
		double vPrime = 0.0, vPrimeWide = 0.0;
		double const one = difference( delta, vPrime );
		double const two = difference( 2.0*delta, vPrimeWide );
		BOOST_TEST( vPrime == vPrimeWide, "the middle line is one line in both families" );
		double const extrapolated = ( 4.0*one - two )/3.0;
		double const gap = std::abs( extrapolated - vPrime )/std::abs( vPrime );
		gaps.push_back( gap );
		std::printf( "    level %d: V' %.10e, difference %.10e, gap %.3e\n", level, vPrime,
		             extrapolated, gap );
	}
	double const overall = meq::tests::rate( gaps.front(), gaps.back(), 4.0 );
	std::printf( "    rate %.3f\n", overall );
	BOOST_TEST( gaps.back() < 1.0e-5, "V' and the difference of V part by " << gaps.back() );
	BOOST_TEST( overall > order + 1.0 - 0.3,
		"V' and the difference of V meet at " << overall << " under h, against k+1" );
}

/*
 * THE LINES END ON A BOX'S FITTED ENDS (EDGE-NEWTON-PLAN.md section 1.9,
 * assumption 2): each end a polygon z = g( R ) rather than the plane, here
 * tilted and bent on purpose -- the lower rising, the upper rising then
 * falling -- so that the end's slope is not zero where any line meets it.
 * Each throat node lies on its end to the line's own fit, and V' is the
 * difference of V, the ends' caps in V, and dR/dV at fixed s, the
 * throats pinned to their ends by ( N + c t ) . n = 0, n = ( - g', 1 ), is
 * the Richardson-extrapolated central difference of R across lines at the
 * same s, at every node; the gap falls under h.
 */
BOOST_AUTO_TEST_CASE( theLinesEndOnTheBoxsFittedEnds )
{
	int const order = 2;
	// Half the V' case's spacing: at 0.05 the extrapolation's own
	// truncation reads 1.1e-05 in dR/dV, on the plane as on these ends.
	double const delta = 0.025;
	meq::MirrorEnd lower{ { 0.0, 0.1, 0.25, 1.0 }, { -vacuumThroat, -1.39, -1.37, -1.33 } };
	meq::MirrorEnd upper{ { 0.0, 0.08, 0.2, 1.0 }, { vacuumThroat, 1.41, 1.395, 1.38 } };
	auto height = []( meq::MirrorEnd const &end, double radius )
	{
		std::size_t i = 1;
		while ( i + 1 < end.radius.size() && end.radius[ i ] < radius )
			++i;
		double const slope = ( end.z[ i ] - end.z[ i - 1 ] )/( end.radius[ i ] - end.radius[ i - 1 ] );
		return end.z[ i - 1 ] + slope*( radius - end.radius[ i - 1 ] );
	};
	std::printf( "\n  PY-5 on fitted ends: dR/dV against the central difference of R at fixed s, k = %d\n",
	             order );
	std::vector<double> gaps;
	for ( int level = 0; level < 3; ++level )
	{
		Solved const solved = solveVacuum( level, order );
		auto family = [ & ]( double step )
		{
			meq::MirrorGeometryOptions options = measuredOptions();
			options.axialEdge = vacuumThroat;
			options.lines = 3;
			options.nodes = 9;
			options.bandEdge = 0.5 - step;
			options.lowerEnd = lower;
			options.upperEnd = upper;
			return vacuumFamily( solved, order, options );
		};
		meq::MirrorGeometry const one = family( delta );
		meq::MirrorGeometry const two = family( 2.0*delta );
		// On its end to the line's own fit: the nodes are the fit's, whose
		// worst distance from the traced points, the clipped ends among
		// them, is the line's fitDistance.
		// A point d from the clipped end is at most ( 1 + |g'| ) d from the
		// end in z.
		double steepest = 0.0;
		for ( meq::MirrorEnd const *end : { &lower, &upper } )
			for ( std::size_t i = 1; i < end->radius.size(); ++i )
				steepest = std::max( steepest, std::abs( ( end->z[ i ] - end->z[ i - 1 ] )
				                                         /( end->radius[ i ] - end->radius[ i - 1 ] ) ) );
		double offEnd = 0.0;
		for ( meq::MirrorGeometry const *f : { &one, &two } )
			for ( meq::MirrorFieldLine const &line : f->lines )
			{
				double const off = std::max( std::abs( line.z.front() - height( lower, line.radius.front() ) ),
				                             std::abs( line.z.back() - height( upper, line.radius.back() ) ) );
				offEnd = std::max( offEnd, off );
				BOOST_TEST( off <= ( 1.0 + steepest )*line.fitDistance, "a throat node is " << off
				            << " off its end, against the fit's distance from its points " << line.fitDistance );
			}
		double worst = 0.0, worstEnds = 0.0, scale = 0.0;
		for ( std::size_t j = 0; j < one.s.size(); ++j )
		{
			auto difference = [ j ]( meq::MirrorGeometry const &f )
			{
				return ( f.lines[ 2 ].radius[ j ] - f.lines[ 0 ].radius[ j ] )
				       /( f.lines[ 2 ].volume - f.lines[ 0 ].volume );
			};
			double const extrapolated = ( 4.0*difference( one ) - difference( two ) )/3.0;
			double const gap = std::abs( extrapolated - one.lines[ 1 ].dRdV[ j ] );
			scale = std::max( scale, std::abs( one.lines[ 1 ].dRdV[ j ] ) );
			worst = std::max( worst, gap );
			if ( j == 0 || j + 1 == one.s.size() )
				worstEnds = std::max( worstEnds, gap );
		}
		// V' against the difference of V, the caps in V.
		auto volumeDifference = []( meq::MirrorGeometry const &f )
		{
			return ( f.lines[ 2 ].volume - f.lines[ 0 ].volume )/( f.lines[ 2 ].psi - f.lines[ 0 ].psi );
		};
		double const vPrime = one.lines[ 1 ].vPrime;
		double const vGap = std::abs( ( 4.0*volumeDifference( one ) - volumeDifference( two ) )/3.0 - vPrime )
		                    /std::abs( vPrime );
		gaps.push_back( std::max( worst/scale, vGap ) );
		std::printf( "    level %d: throat nodes on their ends to %.1e; V' against the difference of V %.3e; "
		             "dR/dV against the difference, worst %.3e relative, at the throats %.3e\n", level,
		             offEnd, vGap, worst/scale, worstEnds/scale );
	}
	double const overall = meq::tests::rate( gaps.front(), gaps.back(), 4.0 );
	std::printf( "    rate %.3f\n", overall );
	std::fflush( stdout );
	BOOST_TEST( gaps.back() < 1.0e-4, "V' or dR/dV and its difference part by " << gaps.back() );
	BOOST_TEST( gaps.back() < gaps.front(), "the gap does not fall under h" );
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

/// The throat beyond the packs' centres: B peaks inside it on every line.
BOOST_AUTO_TEST_CASE( aThroatBeyondThePeakSetsTheMaximumBit )
{
	double const throat = 1.8;
	std::unique_ptr<ExactField> const f = exactField( machineCoils(), exactOrder, exactSize );
	meq::MirrorGeometryOptions options = measuredOptions();
	options.axialEdge = throat;
	options.lines = 5;
	meq::MirrorGeometry const family = familyOn( *f->tracer, f->field(), exactOrder, options );
	checkStatus( family, Reference( f->coils, throat, family.s ), meq::MirrorMaximumOffThroat,
	             "throat beyond the peak" );
}

/// A third pack at the midplane: B is largest there and least off it.
BOOST_AUTO_TEST_CASE( aBumpAtTheMidplaneSetsTheMinimumBit )
{
	std::unique_ptr<ExactField> const f = exactField( packsWithMiddle( 0.6 ), exactOrder,
	                                                  exactSize );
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
 * THE SOLVED ASYMMETRIC VACUUM CONVERGES ON THE TRACED FIELD AT k + 1, every
 * quantity, as the symmetric one does (M-444): the meshed packs carrying
 * unequal currents, k = 2 over levels 0 to 2, five lines at seventeen nodes.
 * What the symmetric mirror cannot show is dR/dV's midplane pin, since there
 * c_m and the midplane's slide vanish; here they do not.
 */
BOOST_AUTO_TEST_CASE( theSolvedAsymmetricFamilyConvergesOnTheTracedField )
{
	int const order = 2;
	meq::MirrorGeometryOptions options = measuredOptions();
	options.axialEdge = vacuumThroat;
	options.lines = 5;
	options.nodes = 17;
	std::unique_ptr<Reference> reference;
	std::unique_ptr<ReferenceFamily> exact;
	std::printf( "\n  PY-5: the solved asymmetric vacuum against the traced coil field, k = %d\n",
	             order );
	printHeader();
	std::vector<GeometryErrors> ladder;
	for ( int level = 0; level < 3; ++level )
	{
		Solved const solved = solveVacuum( level, order, unequalPacks( upperPackFraction ) );
		meq::MirrorGeometry const family = vacuumFamily( solved, order, options );
		BOOST_TEST_REQUIRE( family.size() == options.lines );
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
 * THE DEFAULTS ARE DERIVED AS THEY SAY. alpha is MaNTA's (meq::mirrorBandEdgeDefault); the nodes are
 * 2 M - 1, M the largest mode count of any line's fit, at Chebyshev-Gauss-
 * Lobatto points on each half of [ -1, 1 ]; delta is the user's 1e-3, and each
 * line's threshold delta or its B fit's worst residual relative to B at the
 * midplane, whichever is larger; the quadrature is k + 2 points a panel; and
 * the line count is
 * ( k + 1 ) per element the band spans on the midplane, plus one -- so at two
 * degrees on one field the counts less one stand as their k + 1.
 */
BOOST_AUTO_TEST_CASE( theDefaultsAreDerived )
{
	std::unique_ptr<ExactField> const f = exactField( machineCoils(), exactOrder, exactSize );
	meq::MirrorGeometryOptions options;
	options.axialEdge = vacuumThroat;
	meq::MirrorGeometry const two = familyOn( *f->tracer, f->field(), 2, options );
	meq::MirrorGeometry const four = familyOn( *f->tracer, f->field(), 4, options );
	std::printf( "\n  PY-5: derived line counts %zu at k = 2 and %zu at k = 4, %zu and %zu nodes\n",
	             two.size(), four.size(), two.s.size(), four.s.size() );

	BOOST_TEST( two.bandEdge == meq::mirrorBandEdgeDefault );
	BOOST_TEST( two.lines.front().normalisedFlux == meq::mirrorBandEdgeDefault );
	BOOST_TEST( std::abs( two.lines.back().normalisedFlux - ( 1.0 - meq::mirrorBandEdgeDefault ) ) < 1.0e-15 );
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

	options.quadraturePoints = meq::mirrorQuadraturePoints( 2 );
	BOOST_TEST( options.quadraturePoints == 4 );
	meq::MirrorGeometry const named = familyOn( *f->tracer, f->field(), 2, options );
	for ( std::size_t l = 0; l < two.size(); ++l )
		BOOST_TEST( named.lines[ l ].vPrime == two.lines[ l ].vPrime,
			"the default quadrature is not k + 2's" );
}

/*
 * EVERY OPTION OFF ITS DEFAULT, each doing what it says: four lines on
 * [ 0.2, 0.8 ], nine nodes, twelve modes on every line, three Gauss points a
 * panel -- V' within the extraction's accuracy of the default's -- and the
 * threshold delta: 1/2, which the midplane bump's well does not clear; on the
 * throat beyond the peak, half and one and a half times that case's own
 * margin, which set and clear bit 2; and 0, which reads the bits at the fit's
 * residual alone.
 */
BOOST_AUTO_TEST_CASE( everyOptionOffItsDefault )
{
	std::unique_ptr<ExactField> const f = exactField( machineCoils(), exactOrder, exactSize );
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
	                                                     exactSize );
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
		replace( "\nPrefix = \"mirror-rotating\"\n", "\nPrefix = \"" + prefix + "\"\n" + output
		         + "MirrorBandEdge = 0.05\n" );
		return text;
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
 * mirror-rotating SOLVED, through meq::Run as meq and Python run it, at k = 1,
 * 2, 3 and successive uniform refinements of its mesh: the family the run
 * writes, compared level against level at the same five labels and seventeen
 * nodes. The mesh is meq-run's, made once.
 *
 * THE DESIGN RATE IS M-262's: F vanishes at the inner label only at j = 2, so
 * the flux, and B with it, converges at min( k + 1, 3.5 ), the line's geometry
 * at psi*'s faster rate. M-262's ladder is this one -- levels 1 to 3 at
 * k = 1, 2 and 0 to 2 at k = 3, level 0 outside the asymptotic range below
 * k = 3. The rate is asserted at k = 2, whose differences run from 1e-4 to
 * 1e-7, and printed at k = 1, where the flux is not yet asymptotic on it
 * (M-262), and at k = 3, whose differences are under MEQ's 1e-6 from level 1
 * on and pass through cancellations there, R_min's and V's (M-446).
 *
 * THROUGH THE SNAPSHOT (MANTA-EQUILIBRIUM-PLAN.md section 8.4, MC-1): each
 * run is handed the five labels as a session's decided lines, and the family
 * is read from meq::Run::snapshot() first, extracted there at the decisions it
 * then freezes; the file fluxSurfaces() writes afterwards is a second
 * extraction at the same decisions, and is asserted equal to the snapshot's
 * to the bit. The rates are the snapshot's.
 *
 * THE STATUS CODES ARE THE SAME AT EVERY LEVEL, AND NONE IS SET. The throat
 * is the packs' centre plane, and B's maximum along a line sits a small
 * distance inside it, B_throat/B_max within a few 1e-4 of one: under the
 * threshold delta = 1e-3, so bit 2 is clear, and clear at every resolution
 * rather than turning on as the fit's residual falls through that margin
 * (M-446).
 */
BOOST_AUTO_TEST_CASE( theShippedMirrorsFamilyConvergesUnderHAndK )
{
	std::filesystem::create_directories( scratch );
	{
		std::string const config = std::string( scratch ) + "/mesh.toml";
		std::ofstream( config ) << mirrorVariant( 2, 0, "mesh", "" );
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " "
		                                  + config + " > " + scratch + "/mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make mirror-rotating's mesh; see "
		                    << scratch << "/mesh.log" );
	}

	char const *const lineNames[] = { "V_prime", "L_parallel", "L_parallel_lower",
	                                  "L_parallel_upper", "R_max", "R_min",
	                                  "mirror_ratio_lower", "mirror_ratio_upper", "V",
	                                  "B_midplane" };
	char const *const nodeNames[] = { "R", "Z", "B", "dR_dV" };
	int const firstLevel[ 3 ] = { 1, 1, 0 };
	std::printf( "\n  PY-5: mirror-rotating's family, RMS relative difference between levels\n" );
	for ( int order = 1; order <= 3; ++order )
	{
		std::vector<std::map<std::string, std::vector<double>>> ladder;
		std::vector<std::vector<double>> statuses;
		for ( int level = firstLevel[ order - 1 ]; level < firstLevel[ order - 1 ] + 3; ++level )
		{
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
			std::shared_ptr<meq::EquilibriumSnapshot const> const snapshot = run.snapshot();
			BOOST_TEST_REQUIRE( snapshot->mirror );
			meq::MirrorGeometry const &family = *snapshot->mirror;
			BOOST_TEST_REQUIRE( family.lines.size() == 5u );
			BOOST_TEST( family.s.size() == 17u );
			std::map<std::string, std::vector<double>> values;
			for ( meq::MirrorLineColumn const &line : meq::mirrorLineColumns() )
				for ( meq::MirrorFieldLine const &each : family.lines )
					values[ line.name ].push_back( line.of( each ) );
			for ( meq::MirrorNodeColumn const &node : meq::mirrorNodeColumns() )
				for ( meq::MirrorFieldLine const &each : family.lines )
					values[ node.name ].insert( values[ node.name ].end(), ( each.*node.member ).begin(),
					                            ( each.*node.member ).end() );
			std::vector<double> status;
			for ( meq::MirrorFieldLine const &each : family.lines )
				status.push_back( each.status );

			// The file: a second extraction at the frozen decisions.
			std::shared_ptr<meq::Dataset const> const file =
				run.fluxSurfaces( std::string( scratch ) + "/" + prefix + "_surfaces.nc" );
			meq::Dataset const *group = file->group( meq::mirrorGroupName );
			BOOST_TEST_REQUIRE( group != nullptr );
			for ( char const *name : lineNames )
				BOOST_TEST( column( *group, name ) == values.at( name ),
					prefix << ": the file's " << name << " is not the snapshot's" );
			for ( char const *name : nodeNames )
				BOOST_TEST( column( *group, name ) == values.at( name ),
					prefix << ": the file's " << name << " is not the snapshot's" );
			BOOST_TEST( column( *group, meq::mirrorStatusName ) == status );
			statuses.push_back( status );
			std::map<std::string, std::vector<double>> kept;
			for ( char const *name : lineNames )
				kept[ name ] = values.at( name );
			for ( char const *name : nodeNames )
				kept[ name ] = values.at( name );
			ladder.push_back( kept );
		}

		std::printf( "    k = %d %14s", order, "" );
		for ( char const *name : lineNames )
			std::printf( " %11.11s", name );
		for ( char const *name : nodeNames )
			std::printf( " %11.11s", name );
		std::printf( "\n" );
		std::vector<std::map<std::string, double>> differences;
		for ( std::size_t l = 0; l + 1 < ladder.size(); ++l )
		{
			std::map<std::string, double> d;
			int const coarse = firstLevel[ order - 1 ] + static_cast<int>( l );
			std::printf( "      levels %d, %d  %3s", coarse, coarse + 1, "" );
			for ( auto const &entry : ladder[ l ] )
			{
				std::vector<double> const &a = entry.second;
				std::vector<double> const &b = ladder[ l + 1 ].at( entry.first );
				double scale = 0.0, sum = 0.0;
				for ( std::size_t i = 0; i < a.size(); ++i )
				{
					scale = std::max( scale, std::abs( b[ i ] ) );
					sum += ( a[ i ] - b[ i ] )*( a[ i ] - b[ i ] );
				}
				d[ entry.first ] = std::sqrt( sum/static_cast<double>( a.size() ) )/scale;
			}
			for ( char const *name : lineNames )
				std::printf( " %11.3e", d[ name ] );
			for ( char const *name : nodeNames )
				std::printf( " %11.3e", d[ name ] );
			std::printf( "\n" );
			differences.push_back( d );
		}
		std::printf( "      rate %16s", "" );
		for ( std::string const name : { "V_prime", "L_parallel", "L_parallel_lower",
		                                 "L_parallel_upper", "R_max", "R_min",
		                                 "mirror_ratio_lower", "mirror_ratio_upper", "V",
		                                 "B_midplane", "R", "Z", "B", "dR_dV" } )
		{
			double const rate = meq::tests::rate( differences.front().at( name ),
			                                      differences.back().at( name ),
			                                      std::pow( 2.0, static_cast<double>(
				                                      differences.size() - 1 ) ) );
			std::printf( " %11.3f", rate );
			double const wanted = std::min( order + 1.0, 3.5 );
			if ( order == 2 )
				BOOST_TEST( rate > wanted - 0.3,
					"k = " << order << ": mirror-rotating's " << name << " converges at " << rate
					<< " under h against " << wanted );
		}
		std::printf( "\n      status by level:" );
		for ( std::vector<double> const &status : statuses )
		{
			std::printf( "  " );
			for ( double const bits : status )
				std::printf( "%d", static_cast<int>( bits ) );
		}
		std::printf( "\n" );
		std::fflush( stdout );
		for ( std::size_t l = 1; l < statuses.size(); ++l )
			BOOST_TEST( statuses[ l ] == statuses.front(), "k = " << order << ": the status codes "
			            "at level " << firstLevel[ order - 1 ] + static_cast<int>( l )
			            << " differ from level " << firstLevel[ order - 1 ] << "'s" );
		for ( double const bits : statuses.front() )
			BOOST_TEST( bits == 0.0, "k = " << order << ": a line reads status " << bits
			            << ", where B_throat/B_max is within delta = 1e-3 of one on every line" );
	}
}

/*
 * AN INSTRUMENT, RUN BY NAME: WHAT D9 FOR THE LINES MOVES (MEASUREMENTS.md
 * M-SESSION-10). The driver's family at each level, read twice off one solved
 * state -- B from the continuous flux q~, as a run reads it, and from q_h's
 * sampling, the control (MirrorDecisions::fieldFromBrokenFlux) -- and the RMS
 * relative difference of each column, beside the driver's level-to-level
 * differences, which are the discretisation error it is to be read against.
 */
BOOST_AUTO_TEST_CASE( theLinesShiftFromQhToTheContinuousFlux, *boost::unit_test::disabled() )
{
	std::filesystem::create_directories( scratch );
	{
		std::string const config = std::string( scratch ) + "/mesh.toml";
		std::ofstream( config ) << mirrorVariant( 2, 0, "mesh", "" );
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " "
		                                  + config + " > " + scratch + "/mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make mirror-rotating's mesh" );
	}
	char const *const names[] = { "V_prime", "L_parallel", "B_midplane", "mirror_ratio_lower",
	                              "R_max", "V" };
	char const *const nodeNames[] = { "R", "B", "dR_dV" };
	std::printf( "\n  PY-5's family, B from q~ against B from q_h on one state: RMS relative difference\n"
	             "  %-10s", "k, level" );
	for ( char const *name : names )
		std::printf( " %12.12s", name );
	for ( char const *name : nodeNames )
		std::printf( " %12.12s", name );
	std::printf( "\n" );
	int const firstLevel[ 3 ] = { 1, 1, 0 };
	for ( int order = 1; order <= 3; ++order )
		for ( int level = firstLevel[ order - 1 ]; level < firstLevel[ order - 1 ] + 3; ++level )
		{
			std::map<std::string, std::vector<double>> values[ 2 ];
			for ( int broken = 0; broken < 2; ++broken )
			{
				std::string const prefix = "shift-k" + std::to_string( order ) + "l" + std::to_string( level )
				                           + ( broken ? "h" : "c" );
				meq::RunOptions options;
				options.configPath = prefix + ".toml";
				options.configText = mirrorVariant( order, level, prefix,
					"FluxSurfaces = true\nMirrorLineCount = 5\nMirrorNodeCount = 17\n" );
				options.meshReady = true;
				options.version = "MirrorGeometry";
				options.mirrorDecisions.lines = { 0.05, 0.275, 0.5, 0.725, 0.95 };
				options.mirrorDecisions.fieldFromBrokenFlux = broken == 1;
				meq::Run run( options );
				BOOST_TEST_REQUIRE( run.prepare() == 0 );
				BOOST_TEST_REQUIRE( run.solve() == 0, prefix << " did not solve" );
				meq::MirrorGeometry const &family = *run.snapshot()->mirror;
				for ( meq::MirrorLineColumn const &line : meq::mirrorLineColumns() )
					for ( meq::MirrorFieldLine const &each : family.lines )
						values[ broken ][ line.name ].push_back( line.of( each ) );
				for ( meq::MirrorNodeColumn const &node : meq::mirrorNodeColumns() )
					for ( meq::MirrorFieldLine const &each : family.lines )
						values[ broken ][ node.name ].insert( values[ broken ][ node.name ].end(),
						                                      ( each.*node.member ).begin(),
						                                      ( each.*node.member ).end() );
			}
			auto rms = [ & ]( char const *name )
			{
				std::vector<double> const &a = values[ 0 ].at( name );
				std::vector<double> const &b = values[ 1 ].at( name );
				double sum = 0.0, scale = 0.0;
				for ( std::size_t i = 0; i < a.size(); ++i )
				{
					sum += ( a[ i ] - b[ i ] )*( a[ i ] - b[ i ] );
					scale = std::max( scale, std::abs( b[ i ] ) );
				}
				return std::sqrt( sum/static_cast<double>( a.size() ) )/scale;
			};
			std::printf( "  %d, %d      ", order, level );
			for ( char const *name : names )
				std::printf( " %12.3e", rms( name ) );
			for ( char const *name : nodeNames )
				std::printf( " %12.3e", rms( name ) );
			std::printf( "\n" );
			std::fflush( stdout );
		}
}

BOOST_AUTO_TEST_SUITE_END()

#endif
