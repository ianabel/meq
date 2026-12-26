#include "FluxSurfaces.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "ConductorField.hpp"
#include "Sampler.hpp"

/*
 * The implementation of stages IN-0 and IN-1.
 * FluxSurfaces.hpp carries the argument; this file carries the arithmetic, and
 * comments here are confined to the places where the arithmetic is not the
 * obvious transcription of it.
 */

namespace
{

	double const twoPi = 6.283185307179586476925286766559;

	/// The signed angular increment from @a from to @a to, folded into
	/// ( -pi, pi ]. Identical in intent to CriticalPoints.cpp's angleStep(): it
	/// is the branch choice that makes an accumulated turning a turning number,
	/// and it assumes the step resolves the rotation. The tracer's own
	/// safeguard -- halving a step whose turning exceeds a third of pi -- is
	/// what keeps that assumption true.
	double angleStep( double from, double to )
	{
		double delta = to - from;
		while ( delta > M_PI )
			delta -= twoPi;
		while ( delta <= -M_PI )
			delta += twoPi;
		return delta;
	}

	/// The cubic Hermite basis and its derivative, on [ 0, 1 ].
	void hermiteBasis( double t, double basis[ 4 ] )
	{
		double const t2 = t*t;
		double const t3 = t2*t;
		basis[ 0 ] =  2.0*t3 - 3.0*t2 + 1.0;
		basis[ 1 ] =        t3 - 2.0*t2 + t;
		basis[ 2 ] = -2.0*t3 + 3.0*t2;
		basis[ 3 ] =        t3 -     t2;
	}

	void hermiteBasisPrime( double t, double basis[ 4 ] )
	{
		double const t2 = t*t;
		basis[ 0 ] =  6.0*t2 - 6.0*t;
		basis[ 1 ] =  3.0*t2 - 4.0*t + 1.0;
		basis[ 2 ] = -6.0*t2 + 6.0*t;
		basis[ 3 ] =  3.0*t2 - 2.0*t;
	}

}

namespace meq
{

	char const *contourStatusName( ContourStatus status )
	{
		switch ( status )
		{
			case ContourStatus::Closed:
				return "closed";
			case ContourStatus::LeftMesh:
				return "left mesh";
			case ContourStatus::Stalled:
				return "stalled";
			case ContourStatus::TooLong:
				return "too long";
			case ContourStatus::Open:
				break;
		}
		return "open";
	}

	char const *bandExtensionName( BandExtension which )
	{
		switch ( which )
		{
			case BandExtension::None:
				return "none";
			case BandExtension::FluxTaylor:
				return "flux Taylor";
			case BandExtension::TransferLift:
				break;
		}
		return "transfer lift";
	}

	std::size_t Contour::segments() const
	{
		return points.size() > 1 ? points.size() - 1 : 0;
	}

	double Contour::length() const
	{
		return points.empty() ? 0.0 : points.back().arcLength;
	}

	void Contour::pointOnSegment( std::size_t i, double t, double &radius,
	                              double &z ) const
	{
		if ( i + 1 >= points.size() )
			throw std::out_of_range( "Contour::pointOnSegment: no such segment" );

		ContourPoint const &a = points[ i ];
		ContourPoint const &b = points[ i + 1 ];

		// The tangent magnitudes are the CHORD LENGTH. See the header: this is
		// not the optimal scaling and it is still fourth order.
		double const chord = std::sqrt( ( b.radius - a.radius )*( b.radius - a.radius )
		                                + ( b.z - a.z )*( b.z - a.z ) );

		double basis[ 4 ];
		hermiteBasis( t, basis );

		radius = basis[ 0 ]*a.radius + basis[ 1 ]*chord*a.tangentR
		    + basis[ 2 ]*b.radius + basis[ 3 ]*chord*b.tangentR;
		z = basis[ 0 ]*a.z + basis[ 1 ]*chord*a.tangentZ
		    + basis[ 2 ]*b.z + basis[ 3 ]*chord*b.tangentZ;
	}

	void Contour::tangentOnSegment( std::size_t i, double t, double &radius,
	                                double &z ) const
	{
		if ( i + 1 >= points.size() )
			throw std::out_of_range( "Contour::tangentOnSegment: no such segment" );

		ContourPoint const &a = points[ i ];
		ContourPoint const &b = points[ i + 1 ];

		double const chord = std::sqrt( ( b.radius - a.radius )*( b.radius - a.radius )
		                                + ( b.z - a.z )*( b.z - a.z ) );

		double basis[ 4 ];
		hermiteBasisPrime( t, basis );

		radius = basis[ 0 ]*a.radius + basis[ 1 ]*chord*a.tangentR
		    + basis[ 2 ]*b.radius + basis[ 3 ]*chord*b.tangentR;
		z = basis[ 0 ]*a.z + basis[ 1 ]*chord*a.tangentZ
		    + basis[ 2 ]*b.z + basis[ 3 ]*chord*b.tangentZ;
	}

	void Contour::chordOnSegment( std::size_t i, double t, double &radius,
	                              double &z ) const
	{
		if ( i + 1 >= points.size() )
			throw std::out_of_range( "Contour::chordOnSegment: no such segment" );

		ContourPoint const &a = points[ i ];
		ContourPoint const &b = points[ i + 1 ];

		radius = ( 1.0 - t )*a.radius + t*b.radius;
		z = ( 1.0 - t )*a.z + t*b.z;
	}

	double Contour::hermiteLength( int gaussPoints ) const
	{
		if ( gaussPoints < 1 )
			throw std::invalid_argument( "Contour::hermiteLength: need a quadrature" );

		mfem::IntegrationRule const &rule =
			mfem::IntRules.Get( mfem::Geometry::SEGMENT, 2*gaussPoints - 1 );

		double total = 0.0;
		for ( std::size_t i = 0; i + 1 < points.size(); ++i )
		{
			for ( int j = 0; j < rule.GetNPoints(); ++j )
			{
				mfem::IntegrationPoint const &ip = rule.IntPoint( j );
				double dr = 0.0;
				double dz = 0.0;
				tangentOnSegment( i, ip.x, dr, dz );
				total += ip.weight*std::sqrt( dr*dr + dz*dz );
			}
		}
		return total;
	}

	void Contour::pointAtArcLength( double s, double &radius, double &z ) const
	{
		if ( points.size() < 2 )
			throw std::out_of_range( "Contour::pointAtArcLength: no segments" );

		double const total = length();
		if ( total > 0.0 )
		{
			s = std::fmod( s, total );
			if ( s < 0.0 )
				s += total;
		}

		std::size_t lo = 0;
		std::size_t hi = points.size() - 1;
		while ( hi - lo > 1 )
		{
			std::size_t const mid = ( lo + hi )/2;
			if ( points[ mid ].arcLength <= s )
				lo = mid;
			else
				hi = mid;
		}

		double const span = points[ lo + 1 ].arcLength - points[ lo ].arcLength;
		double const t = span > 0.0 ? ( s - points[ lo ].arcLength )/span : 0.0;
		pointOnSegment( lo, t, radius, z );
	}

	namespace
	{

		/// Which pair of fields Potential names. Free rather than a member so
		/// that the two constructors can delegate.
		mfem::GridFunction const &potentialFor( GradShafranovSolver const &solver,
		                                        Potential which )
		{
			switch ( which )
			{
				case Potential::Raw:
					return solver.potential();
				case Potential::PostProcessed:
					return solver.postProcessedPotential();
				case Potential::Continuous:
					break;
			}
			if ( !solver.isPostProcessed() )
				throw std::invalid_argument(
					"ContourTracer: Potential::Continuous needs "
					"GradShafranovSolver::postProcess() to have been called since the "
					"last solve: psi~ and q~ are interpolated from psi* and q*" );
			return solver.continuousPotential();
		}

		mfem::GridFunction const &fluxFor( GradShafranovSolver const &solver,
		                                   Potential which )
		{
			// Under an anisotropy q is ( 1 - Delta )/R grad psi, not the
			// poloidal field, and every average the tracer takes reads |q| as
			// B_p. Refused until ANISOTROPY-PLAN.md's output stage divides it out.
			if ( solver.anisotropy() != nullptr )
				throw std::logic_error( "meq::ContourTracer: the solver carries an anisotropy (setAnisotropy), so its flux is not the poloidal field; flux surfaces are not built for ANISOTROPY-PLAN.md's operator" );
			switch ( which )
			{
				case Potential::Raw:
					return solver.flux();
				case Potential::PostProcessed:
					return solver.postProcessedFlux();
				case Potential::Continuous:
					break;
			}
			return solver.continuousFlux();
		}

	}

	ContourTracer::ContourTracer( GradShafranovSolver const &solverIn,
	                              Potential which )
		: ContourTracer( potentialFor( solverIn, which ), fluxFor( solverIn, which ) )
	{
		// THE DEFAULT NEEDS A GUARD BECAUSE ITS FAILURE IS SILENT.
		// postProcessedPotential() returns the GridFunction whether or not
		// postProcess() has filled it, so a tracer built on it too early would
		// root a field that is identically zero -- and the corrector would
		// simply fail to find the level, which reads as "this level is not
		// attained" rather than as "the solver was not asked for psi*".
		if ( which == Potential::PostProcessed && !solverIn.isPostProcessed() )
			throw std::invalid_argument(
				"ContourTracer: Potential::PostProcessed needs "
				"GradShafranovSolver::postProcess() to have been called since the "
				"last solve: rooting psi* traces a contour one order closer to the "
				"true one than psi_h does; Potential::Raw is the other door and "
				"needs nothing" );

		// THE CONDUCTOR SPLIT, TAKEN RATHER THAN ASKED FOR. A
		// caller who reached this constructor has a solver, and the solver knows
		// whether its field is the whole flux or a remainder -- so requiring the
		// caller to pass it on would be one more thing to forget on a defect
		// whose failure mode is a smooth plausible curve. Null unless the split
		// is in use, which is every existing path.
		setConductorField( solverIn.conductorField() );
	}

	ContourTracer::ContourTracer( mfem::GridFunction const &potentialIn,
	                              mfem::GridFunction const &fluxIn )
		: potentialField( potentialIn ),
		  fluxField( fluxIn ),
		  meshRef( *fluxIn.FESpace()->GetMesh() ),
		  neighbours( ( *fluxIn.FESpace()->GetMesh() ).ElementToElementTable() ),
		  vertexElements( fluxIn.FESpace()->GetMesh()->GetVertexToElementTable() )
	{
		if ( fluxIn.FESpace()->GetVDim() != 2 )
			throw std::invalid_argument( "ContourTracer: the flux must have vdim 2" );

		if ( meshRef.Dimension() != 2 )
			throw std::invalid_argument( "ContourTracer: MEQ is two dimensional" );

		if ( potentialIn.FESpace()->GetMesh() != &meshRef )
			throw std::invalid_argument(
				"ContourTracer: the potential and the flux are on different meshes" );
	}

	void ContourTracer::setStep( double stepIn )
	{
		if ( stepIn < 0.0 || !std::isfinite( stepIn ) )
			throw std::invalid_argument( "ContourTracer: the step must be finite and >= 0" );
		step = stepIn;
	}

	void ContourTracer::setTargetTurn( double turnIn )
	{
		if ( turnIn < 0.0 || turnIn > M_PI )
			throw std::invalid_argument( "ContourTracer: the target turn must be in [ 0, pi ]" );
		targetTurn = turnIn;
	}

	void ContourTracer::setMinStepFraction( double fractionIn )
	{
		if ( !( fractionIn > 0.0 ) || fractionIn > 1.0 )
			throw std::invalid_argument(
				"ContourTracer: the step floor must be a fraction in ( 0, 1 ]" );
		minStepFraction = fractionIn;
	}

	void ContourTracer::setLocalStepCeiling( double fractionIn )
	{
		if ( !std::isfinite( fractionIn ) )
			throw std::invalid_argument( "ContourTracer: the step ceiling must be finite" );
		localStepCeiling = fractionIn;
	}

	void ContourTracer::setTolerance( double toleranceIn )
	{
		if ( !( toleranceIn > 0.0 ) )
			throw std::invalid_argument( "ContourTracer: the tolerance must be positive" );
		// FLOORED HERE AND NOT ONLY AT THE DEFAULT. M-217's finding, one level
		// down: a default is only a default on the paths that do not override
		// it, and this one is overridden -- SolovievGeometryConvergence asks
		// for 1.0e-13, a hundred times below what a `float` can hold at all.
		tolerance = newtonTolerance( toleranceIn );
		requestedTolerance = toleranceIn;
	}

	void ContourTracer::setMaxCorrectorIterations( int maxIterationsIn )
	{
		if ( maxIterationsIn < 1 )
			throw std::invalid_argument( "ContourTracer: need at least one iteration" );
		maxCorrectorIterations = maxIterationsIn;
	}

	void ContourTracer::setMaxPoints( int maxPointsIn )
	{
		if ( maxPointsIn < 4 )
			throw std::invalid_argument( "ContourTracer: need at least four points" );
		maxPoints = maxPointsIn;
	}

	void ContourTracer::setCircuits( int circuitsIn )
	{
		if ( circuitsIn < 1 )
			throw std::invalid_argument( "ContourTracer: need at least one circuit" );
		circuits = circuitsIn;
	}

	void ContourTracer::setMeasureFaceJumps( bool measureIn )
	{
		measureFaceJumps = measureIn;
	}

	void ContourTracer::setWalkDepth( int depthIn )
	{
		if ( depthIn < 1 )
			throw std::invalid_argument( "ContourTracer: need at least one ring" );
		walkDepth = depthIn;
	}

	void ContourTracer::setAxialWindow( double halfHeight )
	{
		if ( !( halfHeight >= 0.0 ) || !std::isfinite( halfHeight ) )
			throw std::invalid_argument(
				"ContourTracer: the axial window must be finite and >= 0" );
		axialWindow = halfHeight;
	}

	void ContourTracer::setBandExtension( BandExtension which,
	                                      mfem::Array<int> const &gammaHMarkerIn,
	                                      mfem::TransferPath const *pathIn,
	                                      mfem::PositionFunction g,
	                                      double reach, int lineOrderIn )
	{
		if ( which == BandExtension::None )
		{
			clearBandExtension();
			return;
		}

		if ( which == BandExtension::TransferLift && pathIn == nullptr )
			throw std::invalid_argument(
				"ContourTracer::setBandExtension: BandExtension::TransferLift is "
				"the extension technique's own construction and needs the same "
				"mfem::TransferPath the solve was given -- a different family is a "
				"different lifting" );

		if ( !( reach > 0.0 ) || !std::isfinite( reach ) )
			throw std::invalid_argument(
				"ContourTracer::setBandExtension: the reach must be finite and positive" );

		if ( gammaHMarkerIn.Size() < meshRef.bdr_attributes.Max() )
			throw std::invalid_argument(
				"ContourTracer::setBandExtension: the Gamma_h marker must be sized "
				"by the largest boundary attribute of the mesh" );

		bool any = false;
		for ( int i = 0; i < gammaHMarkerIn.Size(); ++i )
			any = any || gammaHMarkerIn[ i ] != 0;
		if ( !any )
			throw std::invalid_argument(
				"ContourTracer::setBandExtension: the Gamma_h marker selects no "
				"boundary attribute, so there is no band to extend into" );

		// The faces of Gamma_h, with everything the band search needs taken now
		// rather than per call: this is O( boundary faces ) once, against a
		// nearest-face scan per band point.
		std::vector<BoundaryFace> faces;
		faces.reserve( meshRef.GetNBE() );

		mfem::IntegrationPoint at;
		mfem::Vector x( 2 );
		mfem::Vector centroid( 2 );

		for ( int be = 0; be < meshRef.GetNBE(); ++be )
		{
			int const attribute = meshRef.GetBdrAttribute( be );
			if ( attribute < 1 || attribute > gammaHMarkerIn.Size() )
				continue;
			if ( !gammaHMarkerIn[ attribute - 1 ] )
				continue;

			mfem::FaceElementTransformations *ftr =
				meshRef.GetBdrFaceTransformations( be );
			if ( !ftr )
				continue;

			BoundaryFace face;
			face.boundaryElement = be;
			face.element = ftr->Elem1No;

			// THE FACE TRANSFORMATION'S OWN PARAMETRISATION, read off rather
			// than assumed. mfem::VertexConePath interpolates the directions of
			// the two vertices along xi, and it decides which vertex sits at
			// xi = 0 by transforming and comparing -- precisely because the
			// mesh's vertex order need not agree. Taking the endpoints the same
			// way is what makes the face parameter this class computes the one
			// Endpoint() expects.
			at.Set1w( 0.0, 1.0 );
			ftr->Transform( at, x );
			face.radius0 = x( 0 );
			face.z0 = x( 1 );
			at.Set1w( 1.0, 1.0 );
			ftr->Transform( at, x );
			face.radius1 = x( 0 );
			face.z1 = x( 1 );

			double const dr = face.radius1 - face.radius0;
			double const dz = face.z1 - face.z0;
			face.length = std::sqrt( dr*dr + dz*dz );
			if ( !( face.length > 0.0 ) )
				continue;

			// INTO OUR OWN SCRATCH, like every other transformation in this
			// file: Mesh::GetElementTransformation( int ) hands back a pointer
			// to ONE shared member, so the pointer version would invalidate
			// the face's Elem1 above -- which is why it used to have to come
			// last -- and would be a silent wrong answer under threading. The
			// ( i, IsoparametricTransformation * ) overload writes only into
			// what it is given, so neither hazard exists here.
			//
			// This one is setup rather than a hot path -- it runs once per
			// setBandExtension() over the boundary faces -- and the shared
			// mfem::FaceElementTransformations above is still shared. That is
			// safe because setBandExtension() MUTATES the tracer and so can
			// never be in a parallel region over a const one; build the band
			// before the region, as CLAUDE_MFEM.md's Traps in MFEM's API says
			// of every cached table.
			mfem::IsoparametricTransformation elementScratch;
			meshRef.GetElementTransformation( face.element, &elementScratch );
			mfem::ElementTransformation *trans = &elementScratch;
			mfem::IntegrationPoint const &centre =
				mfem::Geometries.GetCenter( trans->GetGeometryType() );
			trans->Transform( centre, centroid );

			double normalR = dz/face.length;
			double normalZ = -dr/face.length;
			double const outR = 0.5*( face.radius0 + face.radius1 ) - centroid( 0 );
			double const outZ = 0.5*( face.z0 + face.z1 ) - centroid( 1 );
			if ( normalR*outR + normalZ*outZ < 0.0 )
			{
				normalR = -normalR;
				normalZ = -normalZ;
			}
			face.normalR = normalR;
			face.normalZ = normalZ;

			faces.push_back( face );
		}

		if ( faces.empty() )
			throw std::runtime_error(
				"ContourTracer::setBandExtension: the marked attributes carry no "
				"boundary face, so the marker names an attribute this mesh does "
				"not have. Extending nothing would read as the band being absent, "
				"which is the failure this refuses rather than survives" );

		bandFaces.swap( faces );
		bandMethod = which;
		bandPath = pathIn;
		bandReach = reach;
		bandLineOrder = lineOrderIn;
		bandDatum = g ? std::move( g )
		              : mfem::PositionFunction(
		                    []( mfem::Vector const & ) { return 0.0; } );
	}

	void ContourTracer::setConductorField( ConductorField const *conductorsIn )
	{
		conductors = conductorsIn;

		// The scale is a property of the pair, so it cannot survive a change of
		// conductors. Negative means "not yet taken"; see conductorScale().
		conductorScaleCache = -1.0;
	}

	ConductorField const *ContourTracer::conductorField() const
	{
		return conductors;
	}

	void ContourTracer::clearBandExtension()
	{
		bandMethod = BandExtension::None;
		bandFaces.clear();
		bandPath = nullptr;
		bandDatum = mfem::PositionFunction();
		bandReach = 2.0;
		bandLineOrder = -1;
	}

	BandExtension ContourTracer::bandExtension() const
	{
		return bandMethod;
	}

	std::size_t ContourTracer::bandFaceCount() const
	{
		return bandFaces.size();
	}

	double ContourTracer::elementSize( int element ) const
	{
		// THREAD LOCAL, NOT THE MESH'S SHARED SCRATCH. See locate() for the
		// whole argument; the short of it is that
		// Mesh::GetElementTransformation( int ) returns one member of the Mesh,
		// so two threads asking about two elements silently overwrite each
		// other and get a point transformed by the wrong element -- no crash,
		// no error, a wrong answer. Each function keeps its OWN scratch rather
		// than sharing one, so a transformation held live across a call into
		// another of them cannot be reset underneath it.
		thread_local mfem::IsoparametricTransformation scratch;
		meshRef.GetElementTransformation( element, &scratch );
		mfem::ElementTransformation *trans = &scratch;
		mfem::IntegrationPoint const &centre =
			mfem::Geometries.GetCenter( trans->GetGeometryType() );
		trans->SetIntPoint( &centre );

		// The square root of the transformation's own volume measure. For a
		// straight triangle with legs a and b that is sqrt( a b ), which is the
		// leg length on the meshes MEQ runs; the point is that it is a LENGTH,
		// local, and costs one Jacobian.
		double const weight = trans->Weight();
		return weight > 0.0 ? std::sqrt( weight ) : 0.0;
	}

	double ContourTracer::conductorScale() const
	{
		if ( !conductors )
			return 0.0;
		if ( conductorScaleCache >= 0.0 )
			return conductorScaleCache;

		// OVER THE VERTICES, WHICH IS O( vertices ) CARLSON EVALUATIONS ONCE
		// per tracer rather than per trace: potentialScale() is called at the
		// head of every traceFrom() and every fitByAngle(), and a family is
		// dozens of those.
		mfem::real_t worst = 0.0;
		for ( int v = 0; v < meshRef.GetNV(); ++v )
		{
			auto const *x = meshRef.GetVertex( v );
			double const value = conductors->psi( x[ 0 ], x[ 1 ] );
			if ( std::isfinite( value ) )
				worst = std::max( worst, mfem::real_t( std::abs( value ) ) );
		}

		conductorScaleCache = worst;
		return worst;
	}

	double ContourTracer::potentialScale() const
	{
		mfem::real_t worst = 0.0;
		for ( int i = 0; i < potentialField.Size(); ++i )
			worst = std::max( worst, std::abs( potentialField( i ) ) );

		/*
		 * AND psi_c's OWN SCALE, WHICH IS NOT A REFINEMENT BUT THE DIFFERENCE
		 * BETWEEN A TOLERANCE AND A TIGHTENING NOBODY ASKED FOR.
		 *
		 * This number multiplies `tolerance` to give the corrector its ABSOLUTE
		 * residual target, and under the split the residual it stops on is one
		 * of `psi_p + psi_c`. A vacuum region's `psi_p` can be six orders below
		 * the flux that is actually there -- ConductorSubtraction measures
		 * 1.4e-08 against a datum of 6.4e-02 -- so scaling by the remainder
		 * alone asks for a relative accuracy of 1e-12 times that ratio, which is
		 * below what a discontinuous psi_h can offer anywhere. The corrector
		 * would not go wrong; it would STALL, accept its best residual, and
		 * report every point through Contour::stalledCorrections -- a loud
		 * failure, but a failure of the scale rather than of the field.
		 *
		 * The SUM rather than the larger of the two, because it is | psi_p |
		 * + | psi_c | that bounds | psi_p + psi_c |, and because a bound is what
		 * a scale wants to be. conductorScale() is exactly zero with no
		 * conductors, so every existing path keeps the value it had.
		 */
		worst += conductorScale();

		return worst > 0.0 ? worst : 1.0;
	}

	bool ContourTracer::locate( double radius, double z, int hint, int &element,
	                            mfem::IntegrationPoint &ip, int &fallbacks,
	                            bool allowFallback ) const
	{
		mfem::Vector point( 2 );
		point( 0 ) = radius;
		point( 1 ) = z;

		int const elements = meshRef.GetNE();

		/*
		 * THE SCRATCH IS THREAD LOCAL AND THAT IS A CORRECTNESS PROPERTY, NOT
		 * A TIDINESS ONE.
		 *
		 * Mesh::GetElementTransformation( int ) returns a pointer to ONE
		 * IsoparametricTransformation owned by the Mesh -- MFEM's own comment
		 * is "the returned object is owned by the class and is shared, i.e.,
		 * calling this function resets pointers obtained from previous calls".
		 * Two threads walking two different surfaces would therefore be
		 * inverting each other's element: no crash, no error, a point
		 * transformed by the wrong element and a corrector that converges to a
		 * point on nothing. The ( i, IsoparametricTransformation * ) overload
		 * writes into what it is handed and touches no mesh state, so it is
		 * reentrant.
		 *
		 * thread_local rather than a member, because ContourTracer is const
		 * throughout precisely so that one tracer can serve many threads --
		 * a mutable member would reintroduce exactly the sharing being removed.
		 * It is a function static rather than a local so that the walk does not
		 * construct a DenseMatrix per call: locate() is called once per
		 * corrector iteration and this is the hottest line in the file.
		 */
		thread_local mfem::IsoparametricTransformation scratch;

		// The walk. Every candidate is tried by inverting that element's own
		// transformation, which for a straight-sided element is exact and costs
		// a 2x2 solve.
		auto tryElement = [ & ]( int candidate ) -> bool
		{
			if ( candidate < 0 || candidate >= elements )
				return false;
			meshRef.GetElementTransformation( candidate, &scratch );
			// inverseTransformTolerance() RATHER THAN THE DEFAULT ARGUMENT, and
			// in single that is the difference between a walk and a full-mesh
			// scan: TransformBack()'s own default is 0.84 float epsilons, so an
			// affine triangle answers Unknown for the element the point is in
			// and this lambda reads that as "not here". See Sampler.hpp.
			return scratch.TransformBack( point, ip,
			                              inverseTransformTolerance() )
			       == mfem::InverseElementTransformation::Inside;
		};

		if ( hint >= 0 && tryElement( hint ) )
		{
			element = hint;
			return true;
		}

		if ( hint >= 0 && hint < elements )
		{
			// A widening search over face neighbours, breadth first, to
			// walkDepth rings. One ring is not enough for the same reason
			// CriticalPointFinder::axisSeeds() takes two: a step that clips a
			// vertex leaves the element diagonally, and the element on the far
			// side of a vertex is not a face neighbour of the one left behind.
			// The visited list is a plain vector searched linearly rather than a
			// mark array over the mesh, because the frontier is a few dozen
			// elements and an O( elements ) allocation per location would
			// reintroduce exactly the cost this walk exists to avoid.
			std::vector<int> visited;
			visited.reserve( 64 );
			visited.push_back( hint );

			std::size_t frontier = 0;
			for ( int depth = 0; depth < walkDepth; ++depth )
			{
				std::size_t const end = visited.size();
				if ( frontier >= end )
					break;

				for ( std::size_t i = frontier; i < end; ++i )
				{
					int const *row = neighbours.GetRow( visited[ i ] );
					int const rowSize = neighbours.RowSize( visited[ i ] );
					for ( int j = 0; j < rowSize; ++j )
					{
						int const candidate = row[ j ];
						if ( candidate < 0 )
							continue;
						if ( std::find( visited.begin(), visited.end(), candidate )
						     != visited.end() )
							continue;
						visited.push_back( candidate );
						if ( tryElement( candidate ) )
						{
							element = candidate;
							return true;
						}
					}
				}
				frontier = end;
			}
		}

		// The last resort. Counted, because it is O( elements ) and a trace that
		// needs it repeatedly is quadratic in the mesh. See the header.
		//
		// With a band extension configured the caller asks for the walk WITHOUT
		// it first, because most failed walks are then band points and paying an
		// O( elements ) scan for each would reintroduce exactly that cost. It is
		// still owed to a point the band turns down; see sampleField().
		if ( !allowFallback )
			return false;

		++fallbacks;

		int const found = elementAt( radius, z, ip );
		if ( found < 0 )
			return false;
		element = found;
		return true;
	}

	int ContourTracer::elementAt( double radius, double z, mfem::IntegrationPoint &ip ) const
	{
		// mfem::Mesh::FindPoints for one point: the element whose centre is
		// nearest, then the ones that share a vertex with it, in its order. That
		// one inverts through the mesh's own shared transformation, so two
		// threads in it move each other's element.
		thread_local mfem::IsoparametricTransformation scratch;
		thread_local mfem::InverseElementTransformation inverse;
		mfem::Vector point( 2 ), centre( 2 );
		point( 0 ) = radius;
		point( 1 ) = z;
		int nearest = -1;
		mfem::real_t least = std::numeric_limits<mfem::real_t>::max();
		for ( int e = 0; e < meshRef.GetNE(); ++e )
		{
			meshRef.GetElementTransformation( e, &scratch );
			scratch.Transform( mfem::Geometries.GetCenter( meshRef.GetElementBaseGeometry( e ) ), centre );
			mfem::real_t const distance = centre.DistanceTo( point.GetData() );
			if ( distance < least )
			{
				least = distance;
				nearest = e;
			}
		}
		auto const holds = [ & ]( int e )
		{
			meshRef.GetElementTransformation( e, &scratch );
			inverse.SetTransformation( scratch );
			return inverse.Transform( point, ip ) == mfem::InverseElementTransformation::Inside;
		};
		if ( nearest < 0 || holds( nearest ) )
			return nearest;
		mfem::Array<int> vertices;
		meshRef.GetElementVertices( nearest, vertices );
		for ( int const vertex : vertices )
			for ( int j = 0; j < vertexElements->RowSize( vertex ); ++j )
			{
				int const candidate = vertexElements->GetRow( vertex )[ j ];
				if ( candidate != nearest && holds( candidate ) )
					return candidate;
			}
		// Across a hanging node the two may share no vertex.
		if ( meshRef.Nonconforming() )
			for ( int e = 0; e < meshRef.GetNE(); ++e )
				if ( holds( e ) )
					return e;
		return -1;
	}

	int ContourTracer::nearestBandFace( double radius, double z, double &footR,
	                                    double &footZ, double &parameter,
	                                    double &depth ) const
	{
		// THE NEAREST FACE THE POINT IS OUTSIDE OF, WHICH IS NOT THE NEAREST
		// FACE, AND THE DIFFERENCE COST A TRACE.
		//
		// The obvious version takes the nearest face and then checks the point
		// is on its outward side, refusing if not -- the check being there to
		// stop a point the element walk merely LOST from being answered by an
		// extension when it is sitting inside the mesh with a perfectly good
		// element of its own. The walk failing is not evidence that a point is
		// outside; the geometry is.
		//
		// That version truncates real contours, and Gamma_h being non-convex is
		// why. A staircase cut from a diagonally split Cartesian mesh PINCHES:
		// two triangles of D_h meeting at a single vertex are face-disconnected
		// there, so the exterior has a pinch point and the two lobes' faces are
		// EQUIDISTANT from a point just outside it. Which of them comes out
		// "nearest" is then a tie broken by loop order, and half the time it is
		// the lobe whose outward normal points the other way -- so a point that
		// really is in the band is refused, and the trace ends as LeftMesh.
		// Measured on the benchmark at k = 2, n = 64: the trace stopped after 85
		// points of about 320, at a point 0.15 h outside Gamma_h whose nearest
		// face reported a normal component of -2.2e-03.
		//
		// So the outward test comes FIRST and selects the candidates, and the
		// nearest is taken among those. Every point outside a polygon is outside
		// across some face, so this never refuses a genuine band point; and it
		// still refuses a point inside a convex D_h, where no face has the point
		// on its outward side at all.
		int best = -1;
		double bestDistance = 0.0;
		double bestParameter = 0.0;
		double bestFootR = radius;
		double bestFootZ = z;

		for ( std::size_t f = 0; f < bandFaces.size(); ++f )
		{
			BoundaryFace const &face = bandFaces[ f ];
			double const dr = face.radius1 - face.radius0;
			double const dz = face.z1 - face.z0;
			double const square = dr*dr + dz*dz;

			double t = square > 0.0
				? ( ( radius - face.radius0 )*dr + ( z - face.z0 )*dz )/square : 0.0;
			t = std::min( 1.0, std::max( 0.0, t ) );

			double const onR = face.radius0 + t*dr;
			double const onZ = face.z0 + t*dz;

			if ( ( radius - onR )*face.normalR + ( z - onZ )*face.normalZ <= 0.0 )
				continue;

			double const distance = std::sqrt( ( radius - onR )*( radius - onR )
			                                   + ( z - onZ )*( z - onZ ) );
			if ( best < 0 || distance < bestDistance )
			{
				best = static_cast<int>( f );
				bestDistance = distance;
				bestParameter = t;
				bestFootR = onR;
				bestFootZ = onZ;
			}
		}

		if ( best < 0 )
			return -1;

		// Per face rather than mesh wide, so a graded Gamma_h reaches further
		// where its faces are longer -- which is where the band is wider anyway.
		if ( bestDistance > bandReach*bandFaces[ best ].length )
			return -1;

		footR = bestFootR;
		footZ = bestFootZ;
		parameter = bestParameter;
		depth = bestDistance;
		return best;
	}

	bool ContourTracer::extendField( double radius, double z, FieldSample &sample ) const
	{
		if ( bandMethod == BandExtension::None || bandFaces.empty() )
			return false;

		double footR = 0.0;
		double footZ = 0.0;
		double parameter = 0.0;
		double depth = 0.0;
		int const which = nearestBandFace( radius, z, footR, footZ, parameter, depth );
		if ( which < 0 )
			return false;

		BoundaryFace const &face = bandFaces[ which ];

		sample.element = face.element;
		sample.face = which;
		sample.extended = true;
		sample.depth = depth;
		sample.footR = footR;
		sample.footZ = footZ;

		if ( bandMethod == BandExtension::FluxTaylor )
		{
			// THE FOOT, NOT THE POINT, which is the whole reason this version is
			// safe: x0 lies on the element's own closure, so both fields are read
			// INSIDE the element that owns them and nothing is ever evaluated
			// outside one. What it costs is that grad psi is then frozen at the
			// foot, so the extended field is affine and a contour in the band is
			// a straight line whatever k is.
			//
			// Into this function's OWN thread-local scratch, and the lifetime is
			// the reason it is not shared with locate()'s: the extender below
			// holds a reference to this transformation for as long as it is
			// used, so anything that reset it in between would be reading the
			// wrong element's polynomial.
			thread_local mfem::IsoparametricTransformation scratch;
			meshRef.GetElementTransformation( face.element, &scratch );
			mfem::ElementTransformation *trans = &scratch;
			mfem::ElementExtension extender;
			extender.SetElement( *trans );

			mfem::Vector foot( 2 );
			foot( 0 ) = footR;
			foot( 1 ) = footZ;

			mfem::IntegrationPoint ip;
			if ( !extender.TransformBack( foot, ip ) )
				return false;

			mfem::Vector q( 2 );
			fluxField.GetVectorValue( face.element, ip, q );

			// grad_bar( psi ) = R q, with R AT THE FOOT -- the point the flux was
			// actually read at. Using the band point's own R instead is the trap
			// CLAUDE.md records against sampleCoefficient(), and it is a factor
			// of 1.7e5 there on a quantity carrying R^2.
			sample.ip = ip;
			sample.psi = potentialField.GetValue( face.element, ip )
			             + footR*( q( 0 )*( radius - footR ) + q( 1 )*( z - footZ ) );
			sample.qR = q( 0 );
			sample.qZ = q( 1 );
			return true;
		}

		// THE TRANSFER-PATH LIFT. C u = -grad_bar( psi ) is a gradient, so its
		// line integral from the band point to ANY point of Gamma is
		// psi( p ) - g there, whatever path is taken. That is the identity the
		// whole curved path rests on, and it is stated for arbitrary endpoints:
		// mfem::PathIntegral takes x and xbar and nothing else.
		//
		// mfem::PathLiftCoefficient -- which its name suggests is the
		// primitive -- is NOT usable here: it evaluates on a
		// FaceElementTransformations at that face's own integration point and
		// answers "what is phi_h on Gamma_h", which is eta_5's question. The
		// usable primitive is one level down and public.
		mfem::Vector xbar( 2 );
		{
			// The user-allocated variant here too, and for the same reason:
			// GetBdrFaceTransformations( int ) returns the Mesh's own
			// FaceElementTransformations member, so two threads in the band at
			// once would be lifting from each other's face. Its two element
			// transformations have to be supplied as well, since FElTr's Elem1
			// and Elem2 point at them.
			thread_local mfem::FaceElementTransformations faceScratch;
			thread_local mfem::IsoparametricTransformation faceElem1;
			thread_local mfem::IsoparametricTransformation faceElem2;
			meshRef.GetBdrFaceTransformations( face.boundaryElement, faceScratch,
			                                   faceElem1, faceElem2 );
			// The caller-allocated variant returns void and reports a face that
			// is not a boundary face -- interior, shared or non-conforming --
			// by leaving the geometry INVALID, which is exactly the test the
			// pointer variant turns into its own nullptr.
			if ( faceScratch.GetGeometryType() == mfem::Geometry::INVALID )
				return false;

			mfem::IntegrationPoint at;
			at.Set1w( parameter, 1.0 );
			bandPath->Endpoint( faceScratch, at, xbar );
		}

		// USED TO HAVE TO COME AFTER Endpoint() AND NO LONGER DOES, which is
		// worth recording rather than silently dropping. The pointer overload of
		// GetElementTransformation() resets the mesh's shared transformations --
		// HDGExtensionIntegrator::ComputeLift() says so in as many words, "the
		// element is handed to the extension only below" -- so taking it early
		// would have invalidated the face transformation the lift's endpoint is
		// read from. Both are now the caller-allocated variants and neither
		// touches the other, so the order is free. It is left as it was because
		// the code reads in the order the lift is defined in.
		thread_local mfem::IsoparametricTransformation scratch;
		meshRef.GetElementTransformation( face.element, &scratch );
		mfem::ElementTransformation *trans = &scratch;
		mfem::ElementExtension extender;
		extender.SetElement( *trans );

		int const element = face.element;
		int const order = bandLineOrder >= 0
			? bandLineOrder
			: 2*fluxField.FESpace()->GetOrder( element ) + 2;
		mfem::IntegrationRule const &lineRule =
			mfem::IntRules.Get( mfem::Geometry::SEGMENT, order );

		bool reached = true;
		auto flux = [ & ]( mfem::Vector const &y, mfem::Vector &value )
		{
			// E_h( q_h ): the element's OWN polynomial, evaluated outside it.
			// mfem::ElementExtension is what does not clamp the reference point,
			// which the ordinary TransformBack does -- and a clamped point turns
			// the extension into a constant, silently.
			mfem::IntegrationPoint eip;
			if ( !extender.TransformBack( y, eip ) )
			{
				reached = false;
				value = 0.0;
				return;
			}
			fluxField.GetVectorValue( element, eip, value );

			// C u = -grad_bar( psi ) = -R q, in MEQ's sign convention. NOT
			// MixedSystemForm's: transferredDatum() hands mfem::PathLiftCoefficient the
			// raw block because that class re-runs the integrator the assembly
			// used, and CLAUDE.md records that feeding it flux() instead returns
			// -psi rather than psi. Here the sign is written out, so the
			// convention is chosen rather than inherited.
			value *= -y( 0 );
		};

		mfem::Vector here( 2 );
		here( 0 ) = radius;
		here( 1 ) = z;

		double const lift = mfem::PathIntegral( flux, here, xbar, lineRule );
		if ( !reached || !std::isfinite( lift ) )
			return false;

		mfem::IntegrationPoint eip;
		if ( !extender.TransformBack( here, eip ) )
			return false;

		mfem::Vector q( 2 );
		fluxField.GetVectorValue( element, eip, q );

		/*
		 * THE DATUM IS PHYSICAL AND THE LIFT IS OF THE REMAINDER, SO psi_c COMES
		 * OFF HERE AND GOES BACK ON AT THE SEAM.
		 *
		 * setBandExtension()'s `g` keeps the meaning its name has -- psi on the
		 * TRUE boundary -- so that its default of zero stays right for a
		 * fixed-boundary problem whether or not the conductors are subtracted.
		 * What is lifted from it is `q_p`, which reaches psi_p at the point; so
		 * the base has to be psi_p on Gamma, which is g - psi_c there. Then
		 * sampleField() adds psi_c at the POINT, and
		 *
		 *   g( xbar ) - psi_c( xbar ) + int R q_p . dl + psi_c( x )
		 *
		 * is the physical flux exactly, because psi_c( x ) - psi_c( xbar ) IS
		 * the line integral of R q_c along the same path -- no quadrature, no
		 * truncation, and the conductor's logarithm never enters the lift.
		 *
		 * The FluxTaylor branch above needs none of this: its base is psi_p at
		 * the foot and its step is q_p, both read inside the element, so the
		 * seam's psi_c( x ) is the whole of the conductors' contribution there.
		 */
		double const datum = conductors
			? bandDatum( xbar ) - conductors->psi( xbar( 0 ), xbar( 1 ) )
			: bandDatum( xbar );

		sample.ip = eip;
		sample.psi = datum + lift;
		sample.qR = q( 0 );
		sample.qZ = q( 1 );
		return true;
	}

	bool ContourTracer::sampleField( double radius, double z, int hint,
	                                 FieldSample &sample, int &fallbacks ) const
	{
		// THE SEAM. Everything in this file that wants psi or q at a physical
		// point comes through here, and the band of IN-0's second half is
		// answered here and nowhere else.
		//
		// AND THE CONDUCTOR SPLIT IS ANSWERED HERE TOO, FOR THE
		// SAME REASON AND AT THE SAME PLACE. Under it the two fields hold the
		// REMAINDER and the physical flux is psi_p + psi_c, so a contour of what
		// the caller asked for is a level set of the sum. Adding it once here
		// rather than at each of the four callers is what makes a new entry
		// point inherit it: see setConductorField() for why getting this wrong
		// returns a plausible curve rather than an error.
		auto addConductors = [ & ]( FieldSample &into )
		{
			if ( !conductors )
				return;

			into.psi += conductors->psi( radius, z );

			// THROUGH poloidalField() AND NOT flux(), WHICH IS THE AXIS. q is
			// ( 1/R ) grad_bar( psi ) and is 0/0 on R = 0, where flux() returns
			// NaN deliberately; poloidalField() is the entry point that takes
			// the closed-form limit, and B_R = -q_z, B_Z = +q_r inverts to what
			// is wanted here. Away from the axis the two are the same numbers
			// through two sign flips, so nothing off it moves by a bit.
			double bR = 0.0;
			double bZ = 0.0;
			conductors->poloidalField( radius, z, bR, bZ );
			into.qR += bZ;
			into.qZ += -bR;
		};

		auto inElement = [ & ]( int element, mfem::IntegrationPoint const &ip )
		{
			mfem::Vector value( 2 );
			fluxField.GetVectorValue( element, ip, value );

			sample.element = element;
			sample.ip = ip;
			sample.psi = potentialField.GetValue( element, ip );
			sample.qR = value( 0 );
			sample.qZ = value( 1 );
			sample.extended = false;
			sample.depth = 0.0;
			sample.footR = 0.0;
			sample.footZ = 0.0;
			sample.face = -1;
		};

		bool const band = bandMethod != BandExtension::None;

		int element = -1;
		mfem::IntegrationPoint ip;
		if ( locate( radius, z, hint, element, ip, fallbacks, !band ) )
		{
			inElement( element, ip );
			addConductors( sample );
			return true;
		}

		if ( band )
		{
			FieldSample extendedSample;
			if ( extendField( radius, z, extendedSample ) )
			{
				sample = extendedSample;
				addConductors( sample );
				return true;
			}

			// The band turned it down, so the failed walk above was a failed
			// walk and not a point outside the mesh. The last resort is still
			// owed, and it is counted the way it always was.
			if ( locate( radius, z, hint, element, ip, fallbacks, true ) )
			{
				inElement( element, ip );
				addConductors( sample );
				return true;
			}
		}

		return false;
	}

	bool ContourTracer::sampleAt( double radius, double z, double &psi, double &qR,
	                              double &qZ, int &hint ) const
	{
		FieldSample sample;
		int fallbacks = 0;
		if ( !sampleField( radius, z, hint, sample, fallbacks ) )
			return false;

		hint = sample.element;
		psi = sample.psi;
		qR = sample.qR;
		qZ = sample.qZ;
		return true;
	}

	bool ContourTracer::sampleAt( double radius, double z, double &psi, double &qR,
	                              double &qZ ) const
	{
		int hint = -1;
		return sampleAt( radius, z, psi, qR, qZ, hint );
	}

	bool ContourTracer::sampleAt( double radius, double z, double &psi, double &qR,
	                              double &qZ, int &hint, bool &extended ) const
	{
		FieldSample sample;
		int fallbacks = 0;
		extended = false;
		if ( !sampleField( radius, z, hint, sample, fallbacks ) )
			return false;

		hint = sample.element;
		psi = sample.psi;
		qR = sample.qR;
		qZ = sample.qZ;
		extended = sample.extended;
		return true;
	}

	bool ContourTracer::correct( double level, double request, double target,
	                             double maxMove, double &radius, double &z, int hint,
	                             FieldSample &sample, int &iterations,
	                             bool &stalled, int &fallbacks ) const
	{
		// @a target is the ABSOLUTE residual to stop at, computed once by the
		// caller from potentialScale(). It is a parameter rather than a lookup
		// for the reason CriticalPointFinder::rootInElement() gives for the
		// same choice: the scale costs a pass over every potential dof, and
		// taking it once per corrector iteration would make a trace quadratic
		// in the mesh for no gain whatever.
		//
		// THE CORRECTOR CANNOT ALWAYS REACH ITS TOLERANCE, AND THE REASON IS THE
		// DISCONTINUITY RATHER THAN THE ITERATION. { psi_h = c } is a union of
		// per-element arcs offset from each other by the DG jump, so a point
		// that lands within jump/|grad psi| of a face may be on NEITHER arc: the
		// Newton step computed in element A pushes it across the face into B,
		// the step computed in B pushes it back, and the two residuals alternate
		// without ever falling below a tolerance tighter than the jump.
		// Measured, it is rare -- it needs the point to land inside a band about
		// 2e-5 wide on a contour of length 1.7 -- and it becomes commoner as
		// Delta_s falls, simply because more points are placed.
		//
		// So the iteration keeps the BEST iterate it has seen and accepts it
		// when four steps in a row fail to improve on it, reporting @a stalled
		// so that Contour::stalledCorrections can count them. That is honest
		// rather than convenient: on a discontinuous field a point cannot be
		// closer to "the" level set than the field's own ambiguity at a face,
		// and ContourPoint::residual says how close it got. What it must NOT do
		// is wander, so the iterate is refused if it leaves @a maxMove of where
		// the predictor put it -- a corrector that has travelled a whole step is
		// not correcting.
		double const originR = radius;
		double const originZ = z;

		/*
		 * THE ROUND-OFF STOP. @a target is the request floored at ten eps of
		 * the potential's scale over the WHOLE mesh, and in single that floor
		 * is not the point's: a mirror's lines sit at a flux 10 to 40 times
		 * under the box's largest, so stopping there put the exact field's
		 * lines 5.6e-6 off in R and Z and dR/dV 2.0e-5 off, where the
		 * evaluation itself is good to eps of the LOCAL flux (MEASUREMENTS.md
		 * M-477). So the floored target is a gate, as in the solver's Newton
		 * (GradShafranovSolver::newtonStoppedAtRoundOff()): under it a step
		 * that fails to halve the residual is the floor, and the best iterate
		 * is accepted as converged. In double @a request is @a target and the
		 * gate never opens.
		 */
		double previous = -1.0;
		auto atTheFloor = [ & ]( double magnitude )
		{
			return magnitude <= target && previous >= 0.0 && magnitude > 0.5*previous;
		};

		double best = std::numeric_limits<double>::infinity();
		double bestR = radius;
		double bestZ = z;
		FieldSample bestSample;
		bool haveBest = false;
		int sinceImprovement = 0;

		stalled = false;
		iterations = 0;
		for ( int iteration = 0; iteration <= maxCorrectorIterations; ++iteration )
		{
			if ( !sampleField( radius, z, hint, sample, fallbacks ) )
				break;
			hint = sample.element;

			double const residual = level - sample.psi;
			if ( std::abs( residual ) <= request )
				return true;
			if ( atTheFloor( std::abs( residual ) ) )
			{
				if ( std::abs( residual ) > best )
				{
					radius = bestR;
					z = bestZ;
					sample = bestSample;
				}
				return true;
			}
			previous = std::abs( residual );

			if ( std::abs( residual ) < best )
			{
				best = std::abs( residual );
				bestR = radius;
				bestZ = z;
				bestSample = sample;
				haveBest = true;
				sinceImprovement = 0;
			}
			else if ( ++sinceImprovement >= 4 )
			{
				break;
			}

			// grad_bar( psi ) = R q, and the minimum-norm Newton step is
			// x <- x + grad( c - psi ) / | grad |^2. Written in terms of q the R
			// appears once in the numerator and twice in the denominator.
			double const magnitude = std::sqrt( sample.qR*sample.qR
			                                    + sample.qZ*sample.qZ );
			if ( !( magnitude > 0.0 ) || !( radius > 0.0 ) )
				break;

			double const factor = residual/( radius*magnitude*magnitude );
			radius += factor*sample.qR;
			z += factor*sample.qZ;
			++iterations;

			if ( !std::isfinite( radius ) || !std::isfinite( z ) )
				break;

			double const goneR = radius - originR;
			double const goneZ = z - originZ;
			if ( goneR*goneR + goneZ*goneZ > maxMove*maxMove )
				break;
		}

		if ( !haveBest )
			return false;

		radius = bestR;
		z = bestZ;
		sample = bestSample;
		// Under the gate the best iterate is at the floor, not stalled: the
		// budget or the move limit ended a descent the request is beyond.
		stalled = !( best <= target && request < target );
		return true;
	}

	double ContourTracer::faceJump( double radius0, double z0, int element0,
	                                double radius1, double z1, int element1,
	                                int &fallbacks ) const
	{
		if ( element0 == element1 )
			return 0.0;

		// Bisect the segment for the parameter at which the located element
		// stops being element0. Sixty halvings puts the two ends of the bracket
		// about 1e-18 of a segment apart, so the two evaluations below are at
		// the same point for every purpose -- which is what lets each be taken
		// INSIDE its own element rather than extrapolated across the face.
		double lo = 0.0;
		double hi = 1.0;
		int loElement = element0;
		int hiElement = element1;
		mfem::IntegrationPoint loIp;
		mfem::IntegrationPoint hiIp;

		{
			int element = -1;
			if ( !locate( radius0, z0, element0, element, loIp, fallbacks ) )
				return 0.0;
			if ( !locate( radius1, z1, element1, element, hiIp, fallbacks ) )
				return 0.0;
		}

		for ( int i = 0; i < 60; ++i )
		{
			double const mid = 0.5*( lo + hi );
			double const rm = ( 1.0 - mid )*radius0 + mid*radius1;
			double const zm = ( 1.0 - mid )*z0 + mid*z1;

			int element = -1;
			mfem::IntegrationPoint ip;
			if ( !locate( rm, zm, loElement, element, ip, fallbacks ) )
				return 0.0;

			if ( element == loElement )
			{
				lo = mid;
				loIp = ip;
			}
			else
			{
				hi = mid;
				hiElement = element;
				hiIp = ip;
			}
		}

		// THE REMAINDER, DELIBERATELY, AND UNDER THE SPLIT TOO. What this
		// measures is the DG discontinuity of psi_h across a face, and psi_c is
		// an analytic function of position: it takes the same value on both
		// sides and cancels out of the difference exactly. Adding it would cost
		// two Carlson evaluations per face crossing to subtract two equal
		// numbers, and would put a cancellation of large quantities in front of
		// a jump this project measures down to 6.8e-10.
		double const a = potentialField.GetValue( loElement, loIp );
		double const b = potentialField.GetValue( hiElement, hiIp );
		return std::abs( a - b );
	}

	Contour ContourTracer::trace( double level, double startR,
	                              double startZ ) const
	{
		// The one legitimate search of the whole mesh: locating the seed, where
		// there is by definition no previous element to walk from. It is
		// deliberately not counted in Contour::fallbackLocations, which is a
		// measurement of whether the WALK is working and would otherwise read
		// one on every trace and mean nothing.
		mfem::IntegrationPoint ip;
		int const seed = elementAt( startR, startZ, ip );

		if ( seed < 0 )
		{
			std::ostringstream message;
			message << "ContourTracer::trace: ( " << startR << ", " << startZ
			        << " ) is not in the mesh";
			throw std::runtime_error( message.str() );
		}

		return traceFrom( level, startR, startZ, seed );
	}

	Contour ContourTracer::traceOpen( double level, double startR,
	                                  double startZ ) const
	{
		// The seed is located ONCE and both halves start from it, so this costs
		// the same single search trace() costs and not two.
		mfem::IntegrationPoint ip;
		int const seed = elementAt( startR, startZ, ip );
		if ( seed < 0 )
		{
			std::ostringstream message;
			message << "ContourTracer::traceOpen: ( " << startR << ", " << startZ
			        << " ) is not in the mesh";
			throw std::runtime_error( message.str() );
		}

		Contour forward = traceFrom( level, startR, startZ, seed, +1, false );

		// A LEVEL THAT LOOPS IS NOT AN OPEN SURFACE, and saying so beats
		// tracing it twice. With the closure gate suppressed a closed level
		// runs until the point budget stops it, so TooLong here is the
		// signature of a loop rather than of a long arc -- and the caller is
		// told to use trace(), which can close.
		if ( forward.status != ContourStatus::LeftMesh )
			return forward;

		Contour backward = traceFrom( level, startR, startZ, seed, -1, false );
		if ( backward.status != ContourStatus::LeftMesh )
			return backward;

		/*
		 * THE JOIN. The backward arc is reversed and put in front, its first
		 * point -- the shared seed -- dropped, and the tangents of every
		 * reversed point negated so that the whole curve carries ONE
		 * orientation. Leaving them alone would give a contour whose Hermite
		 * interpolation folds back on itself at the seam while every point of
		 * it sits exactly on the level set, which is the class of quiet wrong
		 * answer this file exists to catalogue.
		 */
		Contour joined;
		joined.level = level;
		joined.bandExtension = bandMethod;
		joined.nominalStep = forward.nominalStep;
		joined.correctorTarget = forward.correctorTarget;
		joined.status = ContourStatus::Open;

		joined.points.reserve( forward.points.size() + backward.points.size() );
		for ( std::size_t i = backward.points.size(); i-- > 1; )
		{
			ContourPoint p = backward.points[ i ];
			p.tangentR = -p.tangentR;
			p.tangentZ = -p.tangentZ;
			joined.points.push_back( p );
		}
		for ( ContourPoint const &p : forward.points )
			joined.points.push_back( p );

		// ARC LENGTH IS CUMULATIVE OVER THE WHOLE CURVE and is re-accumulated
		// rather than patched: each half measured its own from its own zero, so
		// the seam would otherwise carry two origins.
		joined.points.front().arcLength = 0.0;
		for ( std::size_t i = 1; i < joined.points.size(); ++i )
		{
			double const dr = joined.points[ i ].radius - joined.points[ i - 1 ].radius;
			double const dz = joined.points[ i ].z - joined.points[ i - 1 ].z;
			joined.points[ i ].arcLength =
				joined.points[ i - 1 ].arcLength + std::sqrt( dr*dr + dz*dz );
		}

		joined.extendedPoints = forward.extendedPoints + backward.extendedPoints;
		joined.deepestBandPoint = std::max( forward.deepestBandPoint,
		                                    backward.deepestBandPoint );
		joined.stalledCorrections =
			forward.stalledCorrections + backward.stalledCorrections;
		joined.fallbackLocations =
			forward.fallbackLocations + backward.fallbackLocations;
		joined.correctorIterationsTotal = forward.correctorIterationsTotal
		                                  + backward.correctorIterationsTotal;
		joined.worstCorrectorIterations =
			std::max( forward.worstCorrectorIterations,
			          backward.worstCorrectorIterations );
		joined.worstResidual = std::max( forward.worstResidual,
		                                 backward.worstResidual );
		joined.shortestStep = std::min( forward.shortestStep,
		                                backward.shortestStep );
		joined.longestStep = std::max( forward.longestStep, backward.longestStep );

		// TURNING IS NOT ADDITIVE ACROSS THE SEAM and is left at zero rather
		// than summed. It is the winding of a CLOSED curve; on an open arc the
		// two halves measure their turning from opposite orientations, so a sum
		// of them is a number with no meaning that a reader would take for one.
		joined.turning = 0.0;

		return joined;
	}

	Contour ContourTracer::traceFrom( double level, double startR, double startZ,
	                                  int seed, int sense, bool mayClose ) const
	{
		Contour contour;
		contour.level = level;
		contour.bandExtension = bandMethod;

		int fallbacks = 0;
		int iterations = 0;
		FieldSample sample;

		double const scale = potentialScale();
		double const target = tolerance*scale;
		double const request = std::min( requestedTolerance, tolerance )*scale;
		contour.correctorTarget = target;

		double radius = startR;
		double z = startZ;
		bool stalled = false;
		if ( !correct( level, request, target, elementSize( seed ), radius, z, seed, sample,
		               iterations, stalled, fallbacks ) )
		{
			std::ostringstream message;
			message << "ContourTracer::trace: the corrector could not reach psi = "
			        << level << " from ( " << startR << ", " << startZ << " )";
			throw std::runtime_error( message.str() );
		}

		double const nominal = step > 0.0 ? step : 0.5*elementSize( sample.element );
		if ( !( nominal > 0.0 ) )
			throw std::runtime_error( "ContourTracer::trace: the step came out non-positive" );

		contour.nominalStep = nominal;
		contour.shortestStep = std::numeric_limits<double>::infinity();
		contour.longestStep = 0.0;

		auto appendPoint = [ & ]( FieldSample const &at, double rIn, double zIn,
		                          double arcLength, int correctorIterations )
		{
			double const magnitude = std::sqrt( at.qR*at.qR + at.qZ*at.qZ );
			ContourPoint p;
			p.radius = rIn;
			p.z = zIn;
			// THE SENSE IS APPLIED HERE AND NOWHERE ELSE. Everything downstream
			// -- the predictor, the closure gate, the Hermite interpolation --
			// reads these stored tangents, so one sign here reverses the whole
			// march and leaves the curve identical.
			p.tangentR = -sense*at.qZ/magnitude;
			p.tangentZ = sense*at.qR/magnitude;
			p.fluxMagnitude = magnitude;
			p.arcLength = arcLength;
			p.element = at.element;
			p.correctorIterations = correctorIterations;
			p.residual = std::abs( at.psi - level );

			// THE BAND FLAG, PER POINT. Contour::extendedPoints is a summary of
			// it and not a substitute for it: a consumer dropping band points
			// before an error norm needs to know WHICH, and CLAUDE.md records a
			// count where a mask was wanted as the other half of a real defect
			// in the .nc.
			p.extended = at.extended;
			p.bandDepth = at.depth;
			if ( at.extended )
			{
				++contour.extendedPoints;
				contour.deepestBandPoint =
					std::max( contour.deepestBandPoint, at.depth );
			}

			contour.points.push_back( p );

			contour.correctorIterationsTotal += correctorIterations;
			contour.worstCorrectorIterations =
				std::max( contour.worstCorrectorIterations, correctorIterations );
			contour.worstResidual = std::max( contour.worstResidual, p.residual );
		};

		if ( stalled )
			++contour.stalledCorrections;
		appendPoint( sample, radius, z, 0.0, iterations );

		double const firstR = contour.points.front().radius;
		double const firstZ = contour.points.front().z;
		double const firstTangentR = contour.points.front().tangentR;
		double const firstTangentZ = contour.points.front().tangentZ;

		double curvature = 0.0;
		double arcLength = 0.0;
		double jumpTotal = 0.0;
		contour.status = ContourStatus::TooLong;

		while ( static_cast<int>( contour.points.size() ) < maxPoints )
		{
			ContourPoint const &here = contour.points.back();
			double const tangentR = here.tangentR;
			double const tangentZ = here.tangentZ;

			// The step. Curvature control equidistributes TURNING, which is the
			// geometric variant of the header; with targetTurn at zero the step
			// is exactly the nominal one, which is what a convergence study in
			// Delta_s needs.
			double stepLength = nominal;
			if ( targetTurn > 0.0 )
			{
				if ( curvature > 0.0 )
					stepLength = std::min( nominal, targetTurn/curvature );
				stepLength = std::max( stepLength, minStepFraction*nominal );
				if ( localStepCeiling > 0.0 )
					stepLength = std::min( stepLength,
					                       localStepCeiling*elementSize( here.element ) );
			}

			// Closure. The turning gate is what stops a multi-circuit trace
			// closing on its first pass; the proximity gate is what stops it
			// closing at the far side of the contour when the level set happens
			// to come back near the start.
			double const gapR = firstR - here.radius;
			double const gapZ = firstZ - here.z;
			double const along = gapR*tangentR + gapZ*tangentZ;
			double const gap = std::sqrt( gapR*gapR + gapZ*gapZ );

			bool const turned = mayClose
			                   && std::abs( contour.turning )
			                      >= circuits*twoPi - 0.5*M_PI;

			if ( turned && along > 0.0 && gap <= 1.5*stepLength )
			{
				// THE FINAL STEP IS SHORTENED TO AIM AT THE START POINT, not
				// taken at full length and left as a stub. The predictor is
				// given the projection of the gap onto the tangent, so what the
				// corrector leaves is O( kappa^2 Delta_s^3 ) along the curve
				// rather than O( Delta_s ).
				double closeR = here.radius + along*tangentR;
				double closeZ = here.z + along*tangentZ;

				FieldSample closing;
				int closingIterations = 0;
				bool closingStalled = false;
				if ( correct( level, request, target, std::max( along, 1.0e-300 ), closeR,
				              closeZ, here.element, closing, closingIterations,
				              closingStalled, fallbacks ) )
				{
					// Measured BEFORE the curve is closed. The normal component
					// is the one that says the corrector is doing its job; see
					// the header on why "machine precision" needed refining.
					double const errorR = closeR - firstR;
					double const errorZ = closeZ - firstZ;
					contour.closureTangential =
						std::abs( errorR*firstTangentR + errorZ*firstTangentZ );
					contour.closureNormal =
						std::abs( -errorR*firstTangentZ + errorZ*firstTangentR );
				}

				double const finalR = firstR - here.radius;
				double const finalZ = firstZ - here.z;
				double const finalStep = std::sqrt( finalR*finalR + finalZ*finalZ );

				// A BAND POINT HAS NO SECOND SIDE TO DISAGREE WITH, so the jump
				// is not measured across it. FieldSample::element for a band
				// point is the element whose polynomial was extended rather than
				// one containing the point, so two such points would look like a
				// face crossing when they are not, and faceJump()'s bisection
				// would be locating points that are in no element at all.
				if ( measureFaceJumps && !here.extended
				     && !contour.points.front().extended
				     && contour.points.front().element != here.element )
				{
					double const jump = faceJump( here.radius, here.z, here.element,
					                              firstR, firstZ,
					                              contour.points.front().element,
					                              fallbacks );
					if ( jump > 0.0 )
					{
						++contour.faceCrossings;
						jumpTotal += jump;
						contour.worstFaceJump = std::max( contour.worstFaceJump, jump );
					}
				}

				// The closing step turns too, and leaving it out would make the
				// reported turning short of a circuit by whatever the last step
				// was worth -- which reads as a trace that did not quite get
				// round.
				contour.turning += angleStep( std::atan2( tangentZ, tangentR ),
				                              std::atan2( firstTangentZ, firstTangentR ) );

				arcLength += finalStep;
				contour.shortestStep = std::min( contour.shortestStep, finalStep );
				contour.longestStep = std::max( contour.longestStep, finalStep );

				// The closing point IS the first point, exactly.
				ContourPoint closingPoint = contour.points.front();
				closingPoint.arcLength = arcLength;
				contour.points.push_back( closingPoint );

				contour.status = ContourStatus::Closed;
				break;
			}

			// The predictor, and the safeguard on it. Halving a step whose
			// turning came out larger than a third of pi is what keeps
			// angleStep()'s branch choice honest; it is skipped where curvature
			// control is off, because there the caller has asked for a fixed
			// step and silently changing it would corrupt the study that asked.
			bool accepted = false;
			for ( int attempt = 0; attempt < 8; ++attempt )
			{
				double nextR = here.radius + stepLength*tangentR;
				double nextZ = here.z + stepLength*tangentZ;

				FieldSample next;
				int nextIterations = 0;
				bool nextStalled = false;
				if ( !correct( level, request, target, stepLength, nextR, nextZ,
				               here.element, next, nextIterations, nextStalled,
				               fallbacks ) )
				{
					// Distinguish "left the mesh" from "the corrector gave up
					// where it still had a field". The first is the outcome
					// v0-legacy printed a message about and then hid.
					int probe = -1;
					mfem::IntegrationPoint ip;
					contour.status =
						locate( nextR, nextZ, here.element, probe, ip, fallbacks )
						  ? ContourStatus::Stalled : ContourStatus::LeftMesh;
					break;
				}

				double const magnitude = std::sqrt( next.qR*next.qR + next.qZ*next.qZ );
				if ( !( magnitude > 0.0 ) )
				{
					contour.status = ContourStatus::Stalled;
					break;
				}

				double const nextTangentR = -next.qZ/magnitude;
				double const nextTangentZ = next.qR/magnitude;
				double const turn = angleStep( std::atan2( tangentZ, tangentR ),
				                               std::atan2( nextTangentZ, nextTangentR ) );

				if ( targetTurn > 0.0 && std::abs( turn ) > M_PI/3.0
				     && stepLength > minStepFraction*nominal )
				{
					stepLength = std::max( 0.5*stepLength, minStepFraction*nominal );
					continue;
				}

				double const moveR = nextR - here.radius;
				double const moveZ = nextZ - here.z;
				double const moved = std::sqrt( moveR*moveR + moveZ*moveZ );

				if ( measureFaceJumps && !here.extended && !next.extended
				     && next.element != here.element )
				{
					double const jump = faceJump( here.radius, here.z, here.element,
					                              nextR, nextZ, next.element, fallbacks );
					if ( jump > 0.0 )
					{
						++contour.faceCrossings;
						jumpTotal += jump;
						contour.worstFaceJump = std::max( contour.worstFaceJump, jump );
					}
				}

				contour.turning += turn;
				curvature = moved > 0.0 ? std::abs( turn )/moved : 0.0;
				arcLength += moved;
				contour.shortestStep = std::min( contour.shortestStep, moved );
				contour.longestStep = std::max( contour.longestStep, moved );

				if ( nextStalled )
					++contour.stalledCorrections;
				appendPoint( next, nextR, nextZ, arcLength, nextIterations );
				accepted = true;
				break;
			}

			if ( !accepted )
			{
				if ( contour.status == ContourStatus::TooLong )
					contour.status = ContourStatus::Stalled;
				break;
			}

			// THE AXIAL WINDOW: past it the field ends for this trace, and the
			// point that crossed is kept for the caller's clip.
			if ( axialWindow > 0.0 && std::abs( contour.points.back().z ) > axialWindow )
			{
				contour.status = ContourStatus::LeftMesh;
				break;
			}
		}

		if ( contour.faceCrossings > 0 )
			contour.meanFaceJump = jumpTotal/contour.faceCrossings;
		if ( !std::isfinite( contour.shortestStep ) )
			contour.shortestStep = 0.0;

		contour.circuits = static_cast<int>(
			std::lround( std::abs( contour.turning )/twoPi ) );
		contour.fallbackLocations = fallbacks;
		return contour;
	}

	Contour ContourTracer::traceFromAxis( double level,
	                                      CriticalPoint const &axis ) const
	{
		// Walk out from the axis until psi_h brackets the level, then bisect.
		// A ray is the cheapest bracket there is and the axis is where psi is
		// extremal, so a level between the axis value and the boundary value is
		// crossed along a ray that has room for it.
		//
		// SEVERAL RAYS, AND THAT IS A MEASUREMENT RATHER THAN CAUTION. An
		// earlier version took +R alone, which is the obvious choice and fails
		// on an ordinary benchmark: the Solov'ev NSTX axis sits at R = 1.318 on
		// the standard box [ 0.6, 1.4 ] x [ -0.6, 0.6 ], so there is 0.08 of
		// room to the right of it and an outer surface reaches the edge of the
		// mesh along +R while being comfortably inside it in every other
		// direction. The failure is loud -- the level is simply not attained --
		// but it is a property of where the box was drawn and not of the
		// surface, and refusing to trace a surface that exists would be wrong.
		//
		// This is NOT an assumption of star-shapedness: only ONE crossing on ONE
		// ray is needed, and it is a seed for the tracer rather than a
		// parametrisation. fitByAngle() is where star-shapedness becomes a
		// hypothesis, and it reports it.

		/*
		 * THE AXIS ARRIVES KNOWING ITS OWN ELEMENT, AND TAKING IT IS WHAT CLOSES
		 * THE LAST UNCONDITIONAL elementAt() ON THE TRACING PATH.
		 *
		 * Everything else in this file walks from the element the previous
		 * evaluation used, so a whole trace costs no O( elements ) scan. This
		 * location is the exception, because it happens before there is a previous
		 * evaluation to walk from -- and it happens once per surface, so an
		 * extraction over a family of levels pays it once per level.
		 * CriticalPoint::element names the element whose polynomial the finder
		 * rooted, which is precisely the seed the walk wants.
		 *
		 * AND IT IS TRIED RATHER THAN TRUSTED, WHICH IS WHY NO GUARD IS WRITTEN
		 * HERE. locate() checks the hint twice already: tryElement() refuses an
		 * index outside [ 0, GetNE() ), the ring walk is entered only for one
		 * inside it, and an element is accepted only after inverting its OWN map
		 * and finding the point Inside. So an axis located against a different
		 * mesh, or a default-constructed one carrying -1, costs a failed walk and
		 * falls through to the same search that would have been made
		 * anyway -- the degradation is in the cost and never in the answer. A hint
		 * that is merely NEAR is the ordinary case rather than a corner one:
		 * CriticalPoint::overshoot records that a root beside a face sits a little
		 * way outside the element that found it, and the first ring absorbs that.
		 *
		 * Contour::fallbackLocations DOES NOT SEE A CALL MADE HERE, so a seed that
		 * scans the whole mesh can sit under a test asserting that count is zero
		 * and never move it. sampleAt() hands sampleField() a local counter and
		 * throws it away, so the public seam reports no fallback however it located
		 * the point. Measured instead with a breakpoint on the search:
		 * FluxSurfaceConvergence::theTracerClosesAndTheElementWalkDoesNotFallBack
		 * takes 6 calls for its 6 surfaces with hint = -1 here and 0 with the axis
		 * element, and SurfaceAverageConvergence goes from 196 to 1 -- the one left
		 * being a genuine walk failure inside fitByAngle(), which IS counted, on
		 * the case that draws its rays from a displaced origin.
		 */
		int hint = axis.element;
		double psi = 0.0;
		double qR = 0.0;
		double qZ = 0.0;

		if ( !sampleAt( axis.radius, axis.z, psi, qR, qZ, hint ) )
			throw std::runtime_error( "ContourTracer::traceFromAxis: the axis is not in the mesh" );

		double const axisPsi = psi;
		int const home = hint;
		double const probe = 0.25*elementSize( hint );
		if ( !( probe > 0.0 ) )
			throw std::runtime_error( "ContourTracer::traceFromAxis: the mesh has no scale" );

		int const rays = 8;
		for ( int ray = 0; ray < rays; ++ray )
		{
			double const theta = twoPi*ray/rays;
			double const cosine = std::cos( theta );
			double const sine = std::sin( theta );

			hint = home;
			double lo = 0.0;
			double hi = 0.0;
			bool bracketed = false;

			for ( int i = 1; i < 1000000; ++i )
			{
				double const rayDistance = i*probe;
				if ( !sampleAt( axis.radius + rayDistance*cosine, axis.z + rayDistance*sine,
				                psi, qR, qZ, hint ) )
					break;

				if ( ( axisPsi - level )*( psi - level ) <= 0.0 )
				{
					lo = ( i - 1 )*probe;
					hi = rayDistance;
					bracketed = true;
					break;
				}
			}

			if ( !bracketed )
				continue;

			for ( int i = 0; i < 60; ++i )
			{
				double const mid = 0.5*( lo + hi );
				if ( !sampleAt( axis.radius + mid*cosine, axis.z + mid*sine,
				                psi, qR, qZ, hint ) )
					break;
				if ( ( axisPsi - level )*( psi - level ) <= 0.0 )
					hi = mid;
				else
					lo = mid;
			}

			// The bracket search has already located the seed, so the walk
			// starts with a hint and the trace makes no search at all.
			double const found = 0.5*( lo + hi );
			return traceFrom( level, axis.radius + found*cosine, axis.z + found*sine,
			                  hint );
		}

		std::ostringstream message;
		message << "ContourTracer::traceFromAxis: psi = " << level
		        << " is not attained on any of " << rays << " rays from the axis "
		        << "at ( " << axis.radius << ", " << axis.z << " ), where psi = "
		        << axisPsi << ". Either the level is outside the range psi_h "
		        << "takes on this mesh, or every ray leaves the mesh before "
		        << "reaching it";
		throw std::runtime_error( message.str() );
	}

	double AngleParametrisation::length() const
	{
		std::size_t const n = speed.size();
		if ( n == 0 )
			return 0.0;

		double total = 0.0;
		for ( std::size_t j = 0; j < n; ++j )
			total += speed[ j ];
		return ( twoPi/n )*total;
	}

	double AngleParametrisation::differencedLength() const
	{
		std::size_t const n = radius.size();
		if ( n < 3 )
			return 0.0;

		// THE TRAP. The same periodic trapezoid rule, fed a Jacobian obtained by
		// differencing neighbouring node positions. Nothing about the rule says
		// it has been reduced to second order, which is the whole point of
		// keeping it.
		double const dTheta = twoPi/n;
		double total = 0.0;
		for ( std::size_t j = 0; j < n; ++j )
		{
			std::size_t const next = ( j + 1 )%n;
			std::size_t const previous = ( j + n - 1 )%n;
			double const derivative = ( radius[ next ] - radius[ previous ] )
			                          /( 2.0*dTheta );
			total += std::sqrt( derivative*derivative + radius[ j ]*radius[ j ] );
		}
		return dTheta*total;
	}

	double AngleParametrisation::chordLength() const
	{
		std::size_t const n = pointR.size();
		if ( n < 2 )
			return 0.0;

		double total = 0.0;
		for ( std::size_t j = 0; j < n; ++j )
		{
			std::size_t const next = ( j + 1 )%n;
			double const dr = pointR[ next ] - pointR[ j ];
			double const dz = pointZ[ next ] - pointZ[ j ];
			total += std::sqrt( dr*dr + dz*dz );
		}
		return total;
	}

	std::vector<double> AngleParametrisation::spectralRadiusPrime() const
	{
		// The Fourier differentiation matrix on an equispaced periodic grid,
		// applied directly. O( N^2 ) and needs no transform; at the sizes IN-1
		// runs it is free. Trefethen, Spectral Methods in MATLAB, ch. 3:
		// even N uses the cotangent form and odd N the cosecant one, and using
		// the wrong one is a silently wrong derivative rather than a failure.
		std::size_t const n = radius.size();
		std::vector<double> derivative( n, 0.0 );
		if ( n < 2 )
			return derivative;

		bool const even = ( n%2 == 0 );
		for ( std::size_t j = 0; j < n; ++j )
		{
			double total = 0.0;
			for ( std::size_t k = 0; k < n; ++k )
			{
				if ( k == j )
					continue;
				double const half = M_PI*( static_cast<double>( j )
				                           - static_cast<double>( k ) )/n;
				double const sign = ( ( j + k )%2 == 0 ) ? 1.0 : -1.0;
				double const weight = even ? 0.5*sign/std::tan( half )
				                           : 0.5*sign/std::sin( half );
				total += weight*radius[ k ];
			}
			derivative[ j ] = total;
		}
		return derivative;
	}

	AngleParametrisation ContourTracer::fitByAngle( Contour const &contour,
	                                               CriticalPoint const &axis,
	                                               std::size_t count,
	                                               double floor ) const
	{
		if ( !contour.closed() )
			throw std::invalid_argument(
				"ContourTracer::fitByAngle: the contour is not closed" );
		if ( count < 4 )
			throw std::invalid_argument(
				"ContourTracer::fitByAngle: need at least four angles" );

		AngleParametrisation fit;
		fit.axisR = axis.radius;
		fit.axisZ = axis.z;
		fit.level = contour.level;

		// The traced curve, in polar coordinates about the axis, unwrapped. The
		// unwrapping is what turns "is this star-shaped" into a measurement: a
		// non-monotone unwrapped angle is a ray that meets the curve more than
		// once, and it is reported rather than survived.
		std::size_t const traced = contour.points.size();
		std::vector<double> angle( traced, 0.0 );
		std::vector<double> radius( traced, 0.0 );

		double running = 0.0;
		for ( std::size_t i = 0; i < traced; ++i )
		{
			double const dr = contour.points[ i ].radius - axis.radius;
			double const dz = contour.points[ i ].z - axis.z;
			radius[ i ] = std::sqrt( dr*dr + dz*dz );

			double const raw = std::atan2( dz, dr );
			if ( i == 0 )
				running = raw;
			else
				running += angleStep( running, raw );
			angle[ i ] = running;
		}

		// Orient increasing, so that the bracket search below is a plain binary
		// search whichever way round the trace went.
		bool const descending = angle.back() < angle.front();
		if ( descending )
		{
			std::reverse( angle.begin(), angle.end() );
			std::reverse( radius.begin(), radius.end() );
		}

		for ( std::size_t i = 1; i < traced; ++i )
		{
			double const increment = angle[ i ] - angle[ i - 1 ];
			if ( increment < 0.0 )
			{
				fit.angleMonotone = false;
				fit.worstBacktrack = std::max( fit.worstBacktrack, -increment );
			}
		}

		if ( !fit.angleMonotone )
		{
			std::ostringstream message;
			message << "ContourTracer::fitByAngle: the traced contour is not "
			        << "star-shaped about ( " << axis.radius << ", " << axis.z
			        << " ) -- the polar angle turns back by " << fit.worstBacktrack
			        << " rad. Ray "
			        << "methods fail on indented cross-sections; this is that "
			        << "hypothesis failing rather than a defect";
			throw std::runtime_error( message.str() );
		}

		double const start = angle.front();
		double const span = angle.back() - angle.front();
		if ( !( span > 0.0 ) )
			throw std::runtime_error(
				"ContourTracer::fitByAngle: the traced contour subtends no angle" );

		fit.radius.assign( count, 0.0 );
		fit.pointR.assign( count, 0.0 );
		fit.pointZ.assign( count, 0.0 );
		fit.fluxR.assign( count, 0.0 );
		fit.fluxZ.assign( count, 0.0 );
		fit.potential.assign( count, 0.0 );
		fit.radiusPrime.assign( count, 0.0 );
		fit.speed.assign( count, 0.0 );
		fit.crossing.assign( count, 0.0 );
		fit.extended.assign( count, 0 );
		fit.element.assign( count, -1 );
		fit.bandFace.assign( count, -1 );
		fit.route.assign( count, static_cast<char>( RayRoute::Newton ) );
		fit.iterations.assign( count, 0 );
		fit.tracedPoints = contour.points.size();
		fit.transversality = std::numeric_limits<double>::infinity();

		double const scale = potentialScale();
		double const target = tolerance*scale;
		// The unfloored request, and `target` the round-off stop's gate, as
		// in correct().
		double const request = std::min( requestedTolerance, tolerance )*scale;
		int fallbacks = 0;
		int hint = contour.points.front().element;

		for ( std::size_t j = 0; j < count; ++j )
		{
			double const theta = twoPi*j/count;

			// Fold the target angle into the span the trace covers, then find
			// the two traced points that straddle it. The bracket comes from the
			// TRACE, which is why this does not assume star-shapedness globally.
			double folded = theta;
			while ( folded < start )
				folded += twoPi;
			while ( folded > start + span )
				folded -= twoPi;
			if ( folded < start )
				folded = start;

			std::size_t lo = 0;
			std::size_t hi = traced - 1;
			while ( hi - lo > 1 )
			{
				std::size_t const mid = ( lo + hi )/2;
				if ( angle[ mid ] <= folded )
					lo = mid;
				else
					hi = mid;
			}

			double const width = angle[ lo + 1 ] - angle[ lo ];
			double const weight = width > 0.0 ? ( folded - angle[ lo ] )/width : 0.0;
			double guess = ( 1.0 - weight )*radius[ lo ] + weight*radius[ lo + 1 ];

			double const margin = 0.05;
			double bracketLo = std::min( radius[ lo ], radius[ lo + 1 ] )*( 1.0 - margin );
			double bracketHi = std::max( radius[ lo ], radius[ lo + 1 ] )*( 1.0 + margin );

			double const cosine = std::cos( theta );
			double const sine = std::sin( theta );

			// The band flag of the LAST evaluation, which after the search is
			// the accepted node's. It is carried out of the lambda rather than
			// returned, because both the Newton and the bisection branch below
			// leave the answer in whichever evaluation happened to converge.
			bool nodeExtended = false;
			double nodeDepth = 0.0;
			int nodeElement = -1;
			int nodeFace = -1;

			// THE BEST ITERATE, AND WHY THIS RAY NEWTON KEEPS ONE.
			//
			// The corrector above already does this and the reason is the same:
			// { psi_h = c } is a union of per-element arcs offset by the DG jump,
			// so a RAY crossing a face where c falls inside the jump has NO point
			// on it with psi_h = c at all, and no tolerance tighter than the jump
			// is attainable there. Demanding one and throwing is refusing to
			// answer a question that has an answer to within the field's own
			// ambiguity -- measured, at k = 1 on the raw pairing it threw on
			// EVERY mesh from n = 12 to 32, and the probability rises with the
			// angle count simply because more rays are more chances.
			//
			// So the search keeps the closest iterate it has seen anywhere along
			// the ray and accepts it if neither the Newton nor the bisection
			// reaches the tolerance, counting it in AngleParametrisation::
			// stalledRays and leaving worstResidual to say how close it got.
			//
			// WHAT IS NOT SOFTENED IS THE BRACKET. A ray that never brackets the
			// level at all is a different thing entirely -- the surface is not
			// star-shaped about the axis, or the level is not attained on that
			// ray -- and it still throws, because there is no best iterate to
			// speak of and a number returned from it would be fiction.
			double bestRadius = 0.0;
			double bestResidual = std::numeric_limits<double>::infinity();
			double bestPsi = 0.0;
			double bestQR = 0.0;
			double bestQZ = 0.0;
			bool bestExtended = false;
			double bestDepth = 0.0;
			int bestElement = -1;
			int bestFace = -1;
			bool haveBest = false;

			auto evaluate = [ & ]( double rho, double &psi, double &qR,
			                       double &qZ ) -> bool
			{
				FieldSample sample;
				if ( !sampleField( axis.radius + rho*cosine, axis.z + rho*sine, hint,
				                   sample, fallbacks ) )
					return false;
				hint = sample.element;
				psi = sample.psi;
				qR = sample.qR;
				qZ = sample.qZ;
				nodeExtended = sample.extended;
				nodeDepth = sample.depth;
				nodeElement = sample.element;
				nodeFace = sample.face;

				double const distance = std::abs( sample.psi - contour.level );
				if ( distance < bestResidual )
				{
					bestResidual = distance;
					bestRadius = rho;
					bestPsi = sample.psi;
					bestQR = sample.qR;
					bestQZ = sample.qZ;
					bestExtended = sample.extended;
					bestDepth = sample.depth;
					bestElement = sample.element;
					bestFace = sample.face;
					haveBest = true;
				}

				return true;
			};

			double psi = 0.0;
			double qR = 0.0;
			double qZ = 0.0;
			bool converged = false;
			int iterations = 0;

			// The round-off stop, correct()'s: under the gate a step that
			// fails to halve the residual is the floor (MEASUREMENTS.md M-477).
			double previous = -1.0;
			bool atTheFloor = false;
			for ( ; iterations < maxCorrectorIterations; ++iterations )
			{
				if ( !evaluate( guess, psi, qR, qZ ) )
					break;

				double const residual = psi - contour.level;
				if ( std::abs( residual ) <= request )
				{
					converged = true;
					break;
				}
				if ( std::abs( residual ) <= target && previous >= 0.0
				     && std::abs( residual ) > 0.5*previous )
				{
					converged = true;
					atTheFloor = true;
					break;
				}
				previous = std::abs( residual );

				// The derivative along the ray, POINTWISE FROM q and not
				// differenced: d psi / d rho = grad_bar( psi ) . u = R ( q . u ).
				double const rCoord = axis.radius + guess*cosine;
				double const slope = rCoord*( qR*cosine + qZ*sine );
				if ( !( std::abs( slope ) > 0.0 ) )
					break;

				double next = guess - residual/slope;
				if ( !std::isfinite( next ) || next < bracketLo || next > bracketHi )
					break;
				guess = next;
			}

			// Newton's last iterate may be the step that failed to halve, or
			// it may have run out or left its bracket under the gate: the best
			// iterate is the floor's point in each.
			if ( !converged && haveBest && bestResidual <= target && request < target )
				converged = atTheFloor = true;
			if ( atTheFloor )
			{
				guess = bestRadius;
				psi = bestPsi;
				qR = bestQR;
				qZ = bestQZ;
				nodeExtended = bestExtended;
				nodeDepth = bestDepth;
				nodeElement = bestElement;
				nodeFace = bestFace;
			}

			if ( !converged )
			{
				// Newton left its bracket or ran out. Bisection on the same
				// bracket, which is why the bracket is kept rather than only the
				// seed.
				++fit.bisections;
				fit.route[ j ] = static_cast<char>( RayRoute::Bisection );

				double aLo = bracketLo;
				double aHi = bracketHi;
				double psiLo = 0.0;
				double psiHi = 0.0;
				/*
				 * AN END OF THE BRACKET CAN LIE BEYOND THE FIELD. The margin is
				 * 5% of the radius, and a surface nearer Gamma than that -- the
				 * outer cut's, Psi_N = 0.9, is 1.5 cm inside the box's edge at
				 * a radius of 0.31 m -- puts the outer end where nothing can be
				 * sampled. That is not a ray without a crossing, so the end is
				 * pulled back towards the traced radius it came from, halving
				 * its margin, until it samples. Only the bisection reaches
				 * here, after Newton left its bracket or ran out: measured in
				 * single on the n = 12, k = 2 box at Psi_N = 0.9, the end at
				 * 0.333 m (R = 1.404) threw where the crossing is at 0.3145.
				 */
				auto sampled = [ & ]( double &end, double towards, double &value )
				{
					for ( int halving = 0; halving < 40; ++halving )
					{
						if ( evaluate( end, value, qR, qZ ) )
							return true;
						end = 0.5*( end + towards );
					}
					return false;
				};
				bool const loSampled =
					sampled( aLo, std::min( radius[ lo ], radius[ lo + 1 ] ), psiLo );
				bool const hiSampled =
					sampled( aHi, std::max( radius[ lo ], radius[ lo + 1 ] ), psiHi );
				if ( !loSampled || !hiSampled
				     || ( psiLo - contour.level )*( psiHi - contour.level ) > 0.0 )
				{
					std::ostringstream message;
					message << "ContourTracer::fitByAngle: no crossing of psi = "
					        << contour.level << " on the ray at theta = " << theta
					        << " within [ " << aLo << ", " << aHi
					        << " ] taken from the traced curve";
					if ( !loSampled || !hiSampled )
						message << " (its " << ( loSampled ? "outer" : "inner" )
						        << " end samples no field even at the traced radius)";
					throw std::runtime_error( message.str() );
				}

				for ( int i = 0; i < 200; ++i )
				{
					double const mid = 0.5*( aLo + aHi );
					if ( !evaluate( mid, psi, qR, qZ ) )
						break;
					if ( std::abs( psi - contour.level ) <= target )
					{
						guess = mid;
						converged = true;
						break;
					}
					if ( ( psiLo - contour.level )*( psi - contour.level ) <= 0.0 )
					{
						aHi = mid;
						psiHi = psi;
					}
					else
					{
						aLo = mid;
						psiLo = psi;
					}
					guess = mid;
				}

				if ( !converged )
				{
					// Neither route met the tolerance. Take the closest point the
					// ray ever reached and say so; see the note beside the best
					// iterate above for why that is honest rather than
					// convenient. haveBest is false only if every evaluation on
					// this ray left the mesh, which is not a tolerance problem.
					if ( !haveBest )
					{
						std::ostringstream message;
						message << "ContourTracer::fitByAngle: every evaluation on"
						        << " the ray at theta = " << theta << " fell"
						        << " outside the field, so there is no point on it"
						        << " at all";
						throw std::runtime_error( message.str() );
					}

					guess = bestRadius;
					psi = bestPsi;
					qR = bestQR;
					qZ = bestQZ;
					nodeExtended = bestExtended;
					nodeDepth = bestDepth;
					nodeElement = bestElement;
					nodeFace = bestFace;
					++fit.stalledRays;
					fit.route[ j ] = static_cast<char>( RayRoute::BestIterate );
				}
			}

			double const magnitude = std::sqrt( qR*qR + qZ*qZ );
			if ( !( magnitude > 0.0 ) )
				throw std::runtime_error(
					"ContourTracer::fitByAngle: the flux vanishes on the surface" );

			double const tangentR = -qZ/magnitude;
			double const tangentZ = qR/magnitude;

			// rho' = rho ( u . t ) / ( u' . t ), with u' . t = u x t. See the
			// header for the derivation and for the two closed forms it was
			// checked against.
			double const uDotT = cosine*tangentR + sine*tangentZ;
			double const cross = cosine*tangentZ - sine*tangentR;

			fit.radius[ j ] = guess;
			fit.pointR[ j ] = axis.radius + guess*cosine;
			fit.pointZ[ j ] = axis.z + guess*sine;
			fit.fluxR[ j ] = qR;
			fit.fluxZ[ j ] = qZ;
			fit.potential[ j ] = psi;
			fit.crossing[ j ] = std::abs( cross );
			fit.transversality = std::min( fit.transversality, std::abs( cross ) );

			fit.extended[ j ] = nodeExtended ? 1 : 0;
			fit.element[ j ] = nodeElement;
			fit.bandFace[ j ] = nodeFace;
			fit.iterations[ j ] = iterations;
			if ( nodeExtended )
			{
				++fit.extendedNodes;
				fit.deepestBandNode = std::max( fit.deepestBandNode, nodeDepth );
			}

			fit.radiusPrime[ j ] = std::abs( cross ) > 0.0 ? guess*uDotT/cross : 0.0;
			fit.speed[ j ] = std::sqrt( fit.radiusPrime[ j ]*fit.radiusPrime[ j ]
			                            + guess*guess );

			fit.worstResidual = std::max( fit.worstResidual,
			                              std::abs( psi - contour.level ) );
			fit.worstIterations = std::max( fit.worstIterations, iterations );
			fit.totalIterations += iterations;
		}

		fit.fallbackLocations = fallbacks;
		fit.transverse = fit.transversality >= floor;
		if ( !fit.transverse )
		{
			std::ostringstream message;
			message << "ContourTracer::fitByAngle: min | u x t | = "
			        << fit.transversality << " is below the floor " << floor
			        << ", so a ray is tangent to the surface and rho' is not "
			        << "defined there. This is the star-shapedness hypothesis "
			        << "degenerating, and a number returned from it would be "
			        << "worse than no number";
			throw std::runtime_error( message.str() );
		}

		return fit;
	}

}
