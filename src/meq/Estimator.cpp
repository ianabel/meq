#include "Estimator.hpp"
#include "ConductorField.hpp"
#include "Sampler.hpp"
#include "Threading.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace meq
{

	namespace
	{
		/// The diameter of a set of mesh vertices: the largest distance between
		/// any two of them. See elementDiameter() in the header for why this and
		/// not mfem::Mesh::GetElementSize().
		double diameter( mfem::Mesh &mesh, mfem::Array<int> const &vertices )
		{
			int const dim = mesh.SpaceDimension();
			mfem::real_t largest = 0.0;
			for ( int i = 0; i < vertices.Size(); ++i )
			{
				for ( int j = i + 1; j < vertices.Size(); ++j )
				{
					largest = std::max( largest,
					                    mfem::Distance( mesh.GetVertex( vertices[ i ] ),
					                                    mesh.GetVertex( vertices[ j ] ),
					                                    dim ) );
				}
			}
			return largest;
		}
	}

	double elementDiameter( mfem::Mesh &mesh, int element )
	{
		mfem::Array<int> vertices;
		mesh.GetElementVertices( element, vertices );
		return diameter( mesh, vertices );
	}

	double faceDiameter( mfem::Mesh &mesh, int face )
	{
		mfem::Array<int> vertices;
		mesh.GetFaceVertices( face, vertices );
		return diameter( mesh, vertices );
	}

	ResidualEstimator::ResidualEstimator( GradShafranovSolver &solverIn,
	                                      Source const &sourceIn )
		: solver( &solverIn ),
		  source( &sourceIn ),
		  sourceCoeff( nullptr ),
		  potentialChoice( Potential::PostProcessed ),
		  comparisonChoice( TraceComparison::Projected ),
		  extraQuadratureOrder( 4 ),
		  sequence( -1 )
	{
		sums.fill( 0.0 );
	}

	ResidualEstimator::ResidualEstimator( GradShafranovSolver &solverIn,
	                                      mfem::Coefficient &sourceIn )
		: solver( &solverIn ),
		  source( nullptr ),
		  sourceCoeff( &sourceIn ),
		  potentialChoice( Potential::PostProcessed ),
		  comparisonChoice( TraceComparison::Projected ),
		  extraQuadratureOrder( 4 ),
		  sequence( -1 )
	{
		sums.fill( 0.0 );
	}

	void ResidualEstimator::setPotential( Potential potentialIn )
	{
		if ( potentialIn != potentialChoice )
			Reset();
		potentialChoice = potentialIn;
	}

	ResidualEstimator::Potential ResidualEstimator::potential() const
	{
		return potentialChoice;
	}

	void ResidualEstimator::setTraceComparison( TraceComparison comparisonIn )
	{
		if ( comparisonIn != comparisonChoice )
			Reset();
		comparisonChoice = comparisonIn;
	}

	ResidualEstimator::TraceComparison ResidualEstimator::traceComparison() const
	{
		return comparisonChoice;
	}

	void ResidualEstimator::setTransferredBoundary( mfem::Array<int> const &markerIn,
	                                                mfem::Coefficient *datumIn )
	{
		markerIn.Copy( transferredBoundary );
		transferredDatumCoefficient = datumIn;
		Reset();
	}

	void ResidualEstimator::setExteriorCoupling( ExteriorDtN const *exteriorIn )
	{
		exterior = exteriorIn;
		Reset();
	}

	void ResidualEstimator::setExtraQuadratureOrder( int extraIn )
	{
		if ( extraIn != extraQuadratureOrder )
			Reset();
		extraQuadratureOrder = extraIn;
	}

	void ResidualEstimator::Reset()
	{
		sequence = -1;
	}

	char const *ResidualEstimator::name( Term term )
	{
		switch ( term )
		{
			case Term::Divergence:    return "eta_1";
			case Term::Constitutive:  return "eta_2";
			case Term::FluxJump:      return "eta_3";
			case Term::PotentialJump: return "eta_4";
			case Term::TraceMismatch: return "eta_5";
			case Term::Transmission:  return "eta_6";
		}
		return "eta_?";
	}

	double ResidualEstimator::sourceValue( mfem::ElementTransformation &tr,
	                                       mfem::IntegrationPoint const &ip,
	                                       double radius, double z, double psi ) const
	{
		/*
		 * UNDER [conductors] F IS EVALUATED AT THE TOTAL FLUX, psi_p + psi_c,
		 * because that is where the solve evaluates it. The potential this
		 * class reads is the REMAINDER, and a normalised source reads its
		 * argument against labels that are the TOTAL flux at their points, so
		 * F( psi_p ) is a different function: its residual against div q_h is
		 * O( 1 ) and eta_1, weighted by h_K, falls at FIRST order whatever k
		 * is. Measured on examples/mirror-rotating.toml at k = 2 under uniform
		 * refinement, eta read 1.48e-02, 7.46e-03, 3.69e-03 while the flux
		 * error fell at 3.0 and 3.2, so the effectivity index went 17, 68,
		 * 308. MEASUREMENTS.md M-279.
		 *
		 * conductorPsi() is EXACTLY ZERO with no conductor field, so every
		 * other configuration sums the same numbers it always did.
		 *
		 * AND F IS ZERO WHERE THE SOLVE EXCLUDES THE ELEMENT
		 * (setPlasmaExclusion()), because the solve's source is: a mirror
		 * box's ends fitted to the field bound it by element, and the
		 * pointwise F runs on along the flux tube beyond them. Read pointwise
		 * there, eta_1 measured the source the solve does not have: on the
		 * shipped mirror at k = 2, eta read 6.0e-02 against 7.1e-03 with the
		 * exclusion read, and stopped falling under adaptive refinement, the
		 * effectivity index 105 to 996 against 13 (RotatingMirror's
		 * theEstimatorTracksTheErrorOnTheAdaptiveMirror).
		 */
		if ( source && solver->elementExcluded( tr.ElementNo ) )
			return 0.0;
		if ( source )
			return source->f( radius, z, psi + solver->conductorPsi( radius, z ) );
		return sourceCoeff->Eval( tr, ip );
	}

	mfem::Vector const &ResidualEstimator::GetLocalErrors()
	{
		compute();
		return errors;
	}

	mfem::real_t ResidualEstimator::GetTotalError() const
	{
		compute();
		double sum = 0.0;
		for ( double value : sums )
			sum += value;
		return std::sqrt( sum );
	}

	double ResidualEstimator::component( Term term ) const
	{
		compute();
		return std::sqrt( sums[ static_cast<int>( term ) ] );
	}

	mfem::Vector const &ResidualEstimator::localSquares( Term term ) const
	{
		compute();
		return squares[ static_cast<int>( term ) ];
	}

	void ResidualEstimator::setLabelConstant( double constantIn )
	{
		if ( !( constantIn > 0.0 ) )
			throw std::invalid_argument( "meq::ResidualEstimator::setLabelConstant: the constant must be positive" );
		if ( constantIn != labelConstant )
			Reset();
		labelConstant = constantIn;
	}

	mfem::Vector const &ResidualEstimator::labelIndicator() const
	{
		compute();
		return label;
	}

	double ResidualEstimator::fieldNorm() const
	{
		compute();
		return std::sqrt( fieldSum );
	}

	mfem::Vector const &ResidualEstimator::localFieldSquares() const
	{
		compute();
		return fieldSquares;
	}

	double ResidualEstimator::labelEstimate() const
	{
		compute();
		return label.Size() > 0 ? label.Max() : 0.0;
	}

	void ResidualEstimator::setDeviceCutTerms( bool on )
	{
		deviceCutTerms = on;
		sequence = -1;
	}

	int ResidualEstimator::deviceCutElements() const
	{
		compute();
		return deviceCutCount;
	}

	int ResidualEstimator::hostCutElements() const
	{
		compute();
		return hostCutCount;
	}

	void ResidualEstimator::compute() const
	{
		// psi* is the whole reason this class needs the solver rather than a bag
		// of GridFunctions, and a zero psi* would make every term look like a
		// slightly wrong version of the psi_h estimator instead of failing. So it
		// is refused rather than silently accepted.
		if ( potentialChoice == Potential::PostProcessed && !solver->isPostProcessed() )
			throw std::logic_error( "meq::ResidualEstimator: the estimator uses the post-processed potential, but GradShafranovSolver::postProcess() has not been called" );

		// Every term is the ISOTROPIC operator's residual: under an anisotropy
		// q is ( 1 - Delta )/R grad psi and eta_1's divergence is of the
		// anisotropic flux, which none of eq (20)'s terms were judged on.
		// ANISOTROPY-PLAN.md leaves the estimator unbuilt, so it refuses.
		if ( solver->anisotropy() != nullptr )
			throw std::logic_error( "meq::ResidualEstimator: the solver carries an anisotropy (setAnisotropy), and the estimator is the isotropic operator's; it is not built for ANISOTROPY-PLAN.md's operator" );
		if ( solver->pressureSource() != nullptr )
			throw std::logic_error( "meq::ResidualEstimator: the solver's source is a meq::PressureSource, whose q is ( 1 - Delta )/R grad psi, and the estimator is the isotropic operator's" );

		mfem::GridFunction const &fluxGf = solver->flux();
		mfem::GridFunction const &traceGf = solver->trace();
		mfem::GridFunction const &psiGf =
			( potentialChoice == Potential::PostProcessed )
				? solver->postProcessedPotential()
				: solver->potential();

		mfem::FiniteElementSpace &traceFes = solver->traceSpace();
		mfem::Mesh &mesh = *solver->potentialSpace().GetMesh();

		if ( mesh.GetSequence() == sequence && errors.Size() == mesh.GetNE() )
			return;

		int const numElements = mesh.GetNE();
		int const dim = mesh.Dimension();

		for ( mfem::Vector &term : squares )
		{
			term.SetSize( numElements );
			term = 0.0;
		}
		errors.SetSize( numElements );
		errors = 0.0;
		label.SetSize( numElements );
		label = 0.0;
		fieldSquares.SetSize( numElements );
		fieldSquares = 0.0;
		ConductorField const *conductors = solver->conductorField();
		// k, psi_h's degree: the label term's 1/k (labelIndicator()).
		double const labelDegree = solver->potentialSpace().GetMaxElementOrder();

		// Twice the degree of the potential in use, plus room for the fact that
		// neither 1/R nor F is a polynomial. Whichever potential is selected, the
		// two branches are integrated on the SAME rule, so the psi*-against-psi_h
		// comparison in EstimatorConvergence.cpp is not a comparison of two
		// quadratures.
		int const psiOrder = psiGf.FESpace()->GetMaxElementOrder();
		int const quadratureOrder = 2*psiOrder + extraQuadratureOrder;

		/*
		 * THREADED, AND THE SAME BITS AT EVERY THREAD COUNT. Each element's
		 * terms are its own sums, written to its own entry; each face's are
		 * computed into its own record and scattered onto its two elements
		 * afterwards, in face order, as the serial loop added them. So nothing
		 * is reduced across threads. Every thread takes its own element and
		 * face transformations (the mesh's are shared scratch), its own dof
		 * transformation, and its own scratch, declared in the loop bodies.
		 * Serial where the loops cannot thread: under a Device
		 * (meq::hostLoopsAreSafe()), and on the constructor's mfem::Coefficient
		 * route, whose Eval() nothing here can know to be reentrant.
		 */
		bool const threaded = hostLoopsAreSafe() && source != nullptr;

		/*
		 * THE CUT ELEMENTS' L2 AND L1 ON THE DEVICE where the cut rule's
		 * device route is in force (ADAPTIVE-SESSION-PLAN.md AS-5): the route
		 * located at the solved potential, each built element's terms by one
		 * thread in the host's point order. The elements it does not serve --
		 * K3's overflow, the host-classified -- take the loop below.
		 */
		auto const *confined = dynamic_cast< NormalisedSource const * >( source );
		bool const cutEdge = confined != nullptr && confined->admitsCutEdge();
		std::vector< int > servedAt( static_cast< std::size_t >( numElements ), -1 );
		std::vector< int > servedElements;
		std::vector< double > servedDivergence;
		std::vector< double > servedWorst;
		if ( cutEdge && deviceCutTerms
		     && solver->cutEstimatorTerms( psiGf, fluxGf, servedElements, servedDivergence, servedWorst ) )
			for ( std::size_t i = 0; i < servedElements.size(); ++i )
				servedAt[ static_cast< std::size_t >( servedElements[ i ] ) ] = static_cast< int >( i );
		deviceCutCount = static_cast< int >( servedElements.size() );
		int hostCuts = 0;

		/*
		 * THE FIELDS ON THE HOST before the host loops read them, and after
		 * the device route has: under a Device the solve leaves them valid on
		 * the device, and these loops read their host copies (GetValue(),
		 * GetVectorValue(), operator()), which `debug` protects and `cuda`
		 * would read stale.
		 */
		fluxGf.HostRead();
		traceGf.HostRead();
		psiGf.HostRead();
		solver->potential().HostRead();

		// ---------------------------------------------------------------------
		// The element terms, eta_1 and eta_2.
		// ---------------------------------------------------------------------
		MEQ_OMP( parallel for schedule( dynamic, 64 ) if ( threaded ) reduction( + : hostCuts ) )
		for ( int e = 0; e < numElements; ++e )
		{
			mfem::Vector point;
			mfem::Vector fluxValue;
			mfem::Vector gradient;
			mfem::IsoparametricTransformation elementTransformation;
			mesh.GetElementTransformation( e, &elementTransformation );
			mfem::ElementTransformation *tr = &elementTransformation;
			double const hK = elementDiameter( mesh, e );
			mfem::IntegrationRule const &ir =
				mfem::IntRules.Get( mesh.GetElementGeometry( e ), quadratureOrder );

			double divergenceTerm = 0.0;
			double constitutiveTerm = 0.0;
			double fieldTerm = 0.0;

			/*
			 * ETA_1 ON THE RESIDUAL'S OWN RULE where the solver's cut rule
			 * certifies the element cut: F jumps across the edge at j = 0, and
			 * a fixed rule integrates the residual's square across that jump
			 * blind. The plasma is the residual's -- the cut of psi_h -- and F
			 * reads the potential in use at the rule's points, inside ungated
			 * and outside what survives there (EDGE-NEWTON-PLAN.md section 5.1).
			 * Under a Device the cut route serves the elements K3 built
			 * (above); these are the host's and the route's remainder.
			 */
			bool cutDone = false;
			if ( int const served = servedAt[ static_cast< std::size_t >( e ) ]; served >= 0 )
			{
				divergenceTerm = servedDivergence[ static_cast< std::size_t >( served ) ];
				label( e ) = labelConstant*hK*servedWorst[ static_cast< std::size_t >( served ) ]/labelDegree;
				cutDone = true;
			}
			else if ( source != nullptr )
			{
				mfem::Array< int > dofs;
				mfem::DofTransformation dofTransformation;
				solver->potentialSpace().GetElementVDofs( e, dofs, dofTransformation );
				mfem::Vector elfun( dofs.Size() );
				mfem::GridFunction const &solved = solver->potential();
				for ( int j = 0; j < dofs.Size(); ++j )
					elfun( j ) = solved( dofs[ j ] );
				CutQuadrature< mfem::real_t > cut;
				if ( cutEdge && solver->cutRuleAt( e, elfun, cut ) )
				{
					++hostCuts;
					// The potential in use plus, under the conductor split, the
					// cut rule's I_r psi_c at the point (zero without it), as the
					// fixed rule adds psi_c below.
					mfem::Vector shift = solver->cutRuleField( e, elfun );
					shift -= elfun;
					mfem::FiniteElement const &potentialElement = *solver->potentialSpace().GetFE( e );
					mfem::Vector levelShape( potentialElement.GetDof() );
					mfem::IntegrationPoint at;
					for ( auto const *side : { &cut.inside, &cut.outside } )
						for ( auto const &p : *side )
						{
							at.Set2( p.x, p.y );
							tr->SetIntPoint( &at );
							tr->Transform( at, point );
							double const radius = point( 0 );
							double const z = point( 1 );
							potentialElement.CalcShape( at, levelShape );
							double const psi = psiGf.GetValue( e, at ) + ( levelShape*shift );
							double const f = side == &cut.inside ? confined->fInsidePlasma( radius, z, psi )
							                                     : confined->fOutsidePlasma( radius, z );
							double const residual = f/radius + fluxGf.GetDivergence( *tr );
							divergenceTerm += p.weight*tr->Weight()*residual*residual;
						}
					/*
					 * L1 ON THE SAME RULE: the label's jump at each surface
					 * point, over R and the local field (labelIndicator()).
					 * B_R = -q_z, B_z = q_R (meq::poloidalField()), plus the
					 * conductors' field under the split, since the served B is
					 * the total's.
					 */
					double worst = 0.0;
					for ( auto const &s : cut.surface )
					{
						at.Set2( s.x, s.y );
						tr->SetIntPoint( &at );
						tr->Transform( at, point );
						double const radius = point( 0 );
						double const z = point( 1 );
						double const jump = cut.levelSet == 1 ? confined->innerEdgeJump( radius, z )
						                                      : confined->edgeJump( radius, z );
						fluxGf.GetVectorValue( e, at, fluxValue );
						double fieldR = -fluxValue( 1 );
						double fieldZ = fluxValue( 0 );
						if ( conductors != nullptr )
						{
							double conductorR = 0.0;
							double conductorZ = 0.0;
							conductors->poloidalField( radius, z, conductorR, conductorZ );
							fieldR += conductorR;
							fieldZ += conductorZ;
						}
						double const field = std::hypot( fieldR, fieldZ );
						if ( field > 0.0 && radius > 0.0 )
							worst = std::max( worst, std::abs( jump )/( radius*field ) );
					}
					label( e ) = labelConstant*hK*worst/labelDegree;
					cutDone = true;
				}
			}

			for ( int i = 0; i < ir.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &ip = ir.IntPoint( i );
				tr->SetIntPoint( &ip );
				tr->Transform( ip, point );

				double const radius = point( 0 );
				double const z = point( 1 );
				double const weight = ip.weight*tr->Weight();
				double const psi = psiGf.GetValue( e, ip );

				// eta_1: the residual of -div_bar q = F/R, so F/R + div_bar q.
				// F is evaluated at the potential in use -- psi* for the published
				// estimator -- which is what makes this the residual of the
				// semi-linear equation.
				if ( !cutDone )
				{
					double const residual = sourceValue( *tr, ip, radius, z, psi )/radius
					                        + fluxGf.GetDivergence( *tr );
					divergenceTerm += weight*residual*residual;
				}

				// eta_2: the residual of q = ( 1/R ) grad_bar psi. This is the
				// term that differentiates the potential, and the term the paper
				// says loses an order if the potential is psi_h.
				fluxGf.GetVectorValue( e, ip, fluxValue );
				// |B|^2 for fieldNorm(): |q_h|^2 is |B_p|^2, plus the
				// conductors' field under the split, the total the slots read.
				{
					double fieldR = -fluxValue( 1 );
					double fieldZ = fluxValue( 0 );
					if ( conductors != nullptr )
					{
						double conductorR = 0.0;
						double conductorZ = 0.0;
						conductors->poloidalField( radius, z, conductorR, conductorZ );
						fieldR += conductorR;
						fieldZ += conductorZ;
					}
					fieldTerm += weight*( fieldR*fieldR + fieldZ*fieldZ );
				}
				psiGf.GetGradient( *tr, gradient );
				gradient /= radius;
				fluxValue -= gradient;
				constitutiveTerm += weight*( fluxValue*fluxValue );
			}

			squares[ static_cast<int>( Term::Divergence ) ]( e ) = hK*hK*divergenceTerm;
			squares[ static_cast<int>( Term::Constitutive ) ]( e ) = constitutiveTerm;
			fieldSquares( e ) = fieldTerm;
		}
		hostCutCount = hostCuts;

		// ---------------------------------------------------------------------
		// The edge terms, eta_3 to eta_5.
		//
		// The paper writes these as a sum over elements of a sum over the edges
		// of each, which counts every interior edge twice; the 1/2 in front of
		// eta_3 and eta_4 is what undoes that. Iterating over FACES instead and
		// giving each of the two neighbours half is the same arithmetic done once
		// -- and it has to be a face loop anyway, because a jump needs both sides.
		//
		// eta_5 carries no 1/2 and is genuinely two different numbers on an
		// interior edge: psi* has a different trace from each side, and it is
		// exactly that difference from psihat_h that the term measures.
		// ---------------------------------------------------------------------
		/// One face's terms, before they are scattered onto its elements.
		struct FaceTerms
		{
			int elements[ 2 ] = { -1, -1 };
			bool interior = false;
			bool counted = false;
			double he = 0.0;
			double fluxJump = 0.0;
			double potentialJump = 0.0;
			double trace[ 2 ] = { 0.0, 0.0 };
		};
		int const numFaces = mesh.GetNumFaces();
		std::vector<FaceTerms> faces( static_cast<std::size_t>( numFaces ) );
		mfem::Array<int> const faceToBdr = mesh.GetFaceToBdrElMap();

		/*
		 * A FACE ON THE TRANSFERRED BOUNDARY WITH A DATUM READS phi_h THROUGH
		 * mfem::PathLiftCoefficient, whose Eval() keeps mutable scratch and is
		 * not reentrant: those faces, Gamma_h's alone, O( 1/h ) of O( 1/h^2 ),
		 * are computed after the threaded pass, on one thread, in face order.
		 */
		auto readsDatum = [ & ]( int f )
		{
			if ( !transferredDatumCoefficient || transferredBoundary.Size() == 0 )
				return false;
			int const bdrElement = faceToBdr[ f ];
			if ( bdrElement < 0 )
				return false;
			int const attribute = mesh.GetBdrAttribute( bdrElement );
			return attribute >= 1 && attribute <= transferredBoundary.Size()
			       && transferredBoundary[ attribute - 1 ];
		};

		auto faceTerms = [ & ]( int f )
		{
			mfem::Array<int> traceVdofs;
			mfem::Vector traceLocal;
			mfem::Vector traceShape;
			mfem::Vector normal( dim );
			mfem::Vector fluxOne;
			mfem::Vector fluxTwo;
			mfem::DenseMatrix faceMass;
			mfem::Vector faceLoad;
			mfem::Vector datumLoad;
			mfem::Vector datumCoefficients;
			mfem::Vector projected;
			mfem::Vector residualCoefficients;
			mfem::Vector massTimesResidual;

			mfem::FaceElementTransformations faceTransformation;
			mfem::IsoparametricTransformation elementOneTransformation, elementTwoTransformation;
			mesh.GetFaceElementTransformations( f, faceTransformation, elementOneTransformation,
			                                    elementTwoTransformation );
			mfem::FaceElementTransformations *ftr = &faceTransformation;

			int const elementOne = ftr->Elem1No;
			int const elementTwo = ftr->Elem2No;
			bool const interior = ( elementTwo >= 0 );
			double const he = faceDiameter( mesh, f );

			// Whether eta_5 leaves this face out. Only a boundary face can be
			// excluded, and only when setTransferredBoundary() has named its
			// attribute -- see that method for what psihat_h is worth on such a
			// face and what leaving it out costs.
			bool transferred = false;
			if ( !interior && transferredBoundary.Size() > 0 )
			{
				int const bdrElement = faceToBdr[ f ];
				if ( bdrElement >= 0 )
				{
					int const attribute = mesh.GetBdrAttribute( bdrElement );
					transferred = attribute >= 1 && attribute <= transferredBoundary.Size()
					              && transferredBoundary[ attribute - 1 ];
				}
			}

			// psihat_h on this edge. The trace collection is
			// DG_Interface_FECollection with the default VALUE map type, so the
			// shape functions are values and shape . dofs is psihat_h -- there is
			// no quadrature weight to divide out, as there would be for an
			// INTEGRAL face element. And every face carries its own dofs, so no
			// orientation question arises: GetFaceVDofs and GetFaceElement agree
			// on the face's own reference frame, which is the frame the face
			// transformation below uses too.
			//
			// This is the route the deleted GridFunction::GetValueFacet used to
			// provide. It does not exist in MFEM 4.9.1, and the same pattern is
			// what fem/mixed_system/estimators_hdg.cpp and mixed_system_form.cpp's reconstruction
			// use to reach a trace value.
			mfem::FiniteElement const *traceFe = traceFes.GetFaceElement( f );
			int const traceDof = traceFe->GetDof();
			traceFes.GetFaceVDofs( f, traceVdofs );
			traceGf.GetSubVector( traceVdofs, traceLocal );
			traceShape.SetSize( traceDof );

			mfem::IntegrationRule const &ir =
				mfem::IntRules.Get( ftr->GetGeometryType(), quadratureOrder );

			double fluxJump = 0.0;
			double potentialJump = 0.0;

			// eta_5, one number per side of the face -- see the block comment
			// above -- and each of them needed in both forms: as printed, and with
			// the difference taken inside M_h. The face mass matrix and the load
			// vector of psi* against the trace basis are what the second needs, and
			// they are accumulated on the same quadrature pass as the first.
			double mismatch[ 2 ] = { 0.0, 0.0 };
			double projectedMismatch[ 2 ] = { 0.0, 0.0 };
			int const sides = interior ? 2 : 1;
			int const element[ 2 ] = { elementOne, elementTwo };

			// On a transferred face with a datum to hand, psihat_h is NOT the
			// condition imposed -- it is a zero standing in for one -- so eta_5
			// reads phi_h instead. Without a datum the face is left out, which is
			// what this class did unconditionally before.
			bool const useDatum = transferred && transferredDatumCoefficient;

			for ( int side = 0; side < sides; ++side )
			{
				faceMass.SetSize( traceDof );
				faceMass = 0.0;
				faceLoad.SetSize( traceDof );
				faceLoad = 0.0;
				datumLoad.SetSize( traceDof );
				datumLoad = 0.0;

				for ( int i = 0; i < ir.GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = ir.IntPoint( i );

					// Sets the face point and, through Loc1/Loc2, the
					// corresponding points in both neighbouring elements.
					ftr->SetAllIntPoints( &ip );

					// The face measure. FaceElementTransformations IS the face
					// transformation, so Weight() here is |dx/dxi| along the edge
					// and ip.weight sums to one over the reference segment: the
					// product is ds. Leaving it out -- which the pre-modernisation
					// estimator did -- turns every edge term into an unweighted
					// average and makes h_e the only geometry in them.
					double const weight = ip.weight*ftr->Weight();

					traceFe->CalcShape( ip, traceShape );

					// Both halves of phi_h want the FACE transformation and the
					// FACE integration point -- mfem::PathLiftCoefficient
					// MFEM_VERIFYs the dynamic_cast, since a lifting is defined
					// along a path issuing from a face and a path family may need
					// the outward normal. ftr->SetAllIntPoints( &ip ) above is
					// what makes both usable here.
					double const hatValue = useDatum
						? transferredDatumCoefficient->Eval( *ftr, ip )
						: traceShape*traceLocal;

					mfem::IntegrationPoint const &eip =
						side ? ftr->GetElement2IntPoint() : ftr->GetElement1IntPoint();
					double const psiValue = psiGf.GetValue( element[ side ], eip );

					mismatch[ side ] += weight*( hatValue - psiValue )
					                          *( hatValue - psiValue );

					mfem::AddMult_a_VVt( weight, traceShape, faceMass );
					faceLoad.Add( weight*psiValue, traceShape );
					if ( useDatum )
						datumLoad.Add( weight*hatValue, traceShape );

					if ( side != 0 )
						continue;

					// eta_3 and eta_4 need both sides at once, so they are done on
					// the first pass, where the second element's integration point
					// is available from the same SetAllIntPoints().
					if ( !interior )
						continue;

					mfem::IntegrationPoint const &ipOne = ftr->GetElement1IntPoint();
					mfem::IntegrationPoint const &ipTwo = ftr->GetElement2IntPoint();
					double const psiOne = psiGf.GetValue( elementOne, ipOne );
					double const psiTwo = psiGf.GetValue( elementTwo, ipTwo );

					// eta_4: [[ psi* ]] = psi*+ - psi*-.
					potentialJump += weight*( psiOne - psiTwo )*( psiOne - psiTwo );

					// eta_3: [[ q ]] = q+ . n+ + q- . n- = ( q+ - q- ) . n+, a
					// scalar. CalcOrtho returns the normal scaled by the face
					// Jacobian, so it must be divided by the same weight to be a
					// unit normal -- omit that and the jump is multiplied by the
					// edge length, which is a second h_e nobody asked for.
					mfem::CalcOrtho( ftr->Jacobian(), normal );
					normal /= ftr->Weight();

					fluxGf.GetVectorValue( elementOne, ipOne, fluxOne );
					fluxGf.GetVectorValue( elementTwo, ipTwo, fluxTwo );
					fluxOne -= fluxTwo;
					double const jump = fluxOne*normal;
					fluxJump += weight*jump*jump;
				}

				// || psihat_h - P_M psi* ||_e^2 = ( b - c )^T M ( b - c ), with
				// M c = load the L2( e ) projection of psi*|_K onto the trace
				// space. b - c is what is left of the difference once the part of
				// psi* that M_h cannot represent is taken out -- and that part is
				// O( h^(k+1) ) even for the EXACT solution, which is why the two
				// forms converge at different rates. See the file comment.
				mfem::DenseMatrixInverse inverse( faceMass );
				projected.SetSize( traceDof );
				inverse.Mult( faceLoad, projected );

				residualCoefficients.SetSize( traceDof );
				if ( useDatum )
				{
					// phi_h is a general function on the face, not an element of
					// M_h, so its coefficients have to be found the same way
					// psi*'s were rather than read off a GridFunction. Where the
					// datum is NOT in use this stays traceLocal, which is EXACT
					// -- psihat_h is already in M_h -- so every number this
					// estimator produced before is reproduced bit for bit.
					datumCoefficients.SetSize( traceDof );
					inverse.Mult( datumLoad, datumCoefficients );
					residualCoefficients = datumCoefficients;
				}
				else
					residualCoefficients = traceLocal;
				residualCoefficients -= projected;
				massTimesResidual.SetSize( traceDof );
				faceMass.Mult( residualCoefficients, massTimesResidual );
				projectedMismatch[ side ] = residualCoefficients*massTimesResidual;
			}


			FaceTerms &out = faces[ static_cast<std::size_t>( f ) ];
			out.elements[ 0 ] = elementOne;
			out.elements[ 1 ] = elementTwo;
			out.interior = interior;
			out.counted = !transferred || useDatum;
			out.he = he;
			out.fluxJump = fluxJump;
			out.potentialJump = potentialJump;
			for ( int side = 0; side < sides; ++side )
				out.trace[ side ] = ( comparisonChoice == TraceComparison::Projected )
					? projectedMismatch[ side ] : mismatch[ side ];
		};

		MEQ_OMP( parallel for schedule( dynamic, 64 ) if ( threaded ) )
		for ( int f = 0; f < numFaces; ++f )
			if ( !readsDatum( f ) )
				faceTerms( f );
		for ( int f = 0; f < numFaces; ++f )
			if ( readsDatum( f ) )
				faceTerms( f );

		// The scatter, in face order: the serial loop's additions, in its order.
		for ( int f = 0; f < numFaces; ++f )
		{
			FaceTerms const &face = faces[ static_cast<std::size_t>( f ) ];
			int const elementOne = face.elements[ 0 ];
			int const elementTwo = face.elements[ 1 ];
			if ( face.counted )
			{
				for ( int side = 0; side < ( face.interior ? 2 : 1 ); ++side )
					squares[ static_cast<int>( Term::TraceMismatch ) ]( face.elements[ side ] )
						+= face.trace[ side ]/face.he;
			}
			if ( face.interior )
			{
				squares[ static_cast<int>( Term::FluxJump ) ]( elementOne )
					+= 0.5*face.he*face.fluxJump;
				squares[ static_cast<int>( Term::FluxJump ) ]( elementTwo )
					+= 0.5*face.he*face.fluxJump;
				squares[ static_cast<int>( Term::PotentialJump ) ]( elementOne )
					+= 0.5*face.potentialJump/face.he;
				squares[ static_cast<int>( Term::PotentialJump ) ]( elementTwo )
					+= 0.5*face.potentialJump/face.he;
			}
		}

		/*
		 * eta_6, AND IT IS THE ONLY TERM THAT IS NOT AN INTEGRAL OVER THE MESH.
		 * The five above estimate the interior discretisation error; this is the
		 * transmission residual on Gamma, reached by extension from Gamma_h, and
		 * without it the marking cannot see the boundary at all -- measured, the
		 * elements touching Gamma_h carry 0.00% of the other five put together
		 * while the exterior coefficients sit frozen to five digits.
		 *
		 * It is computed by the SOLVER rather than here because it needs the
		 * transfer path, the extension and the converged coefficients, all of
		 * which are the solver's. Zero on every element not touching Gamma_h, and
		 * absent entirely unless a coupling was set -- so every case written
		 * against the paper's five terms is bit-unchanged.
		 */
		if ( exterior )
		{
			mfem::Vector transmission;
			solver->exteriorTransmissionResidual( *exterior, transmission );
			squares[ static_cast<int>( Term::Transmission ) ] = transmission;
		}

		fieldSum = fieldSquares.Sum();
		for ( int t = 0; t < termCount; ++t )
		{
			sums[ t ] = squares[ t ].Sum();
			for ( int e = 0; e < numElements; ++e )
				errors( e ) += squares[ t ]( e );
		}
		for ( int e = 0; e < numElements; ++e )
			errors( e ) = std::sqrt( errors( e ) );

		sequence = mesh.GetSequence();
	}

	void markDoerfler( mfem::Vector const &localErrors, double gamma,
	                   mfem::Array<int> &marked )
	{
		if ( gamma <= 0.0 || gamma > 1.0 )
			throw std::invalid_argument( "meq::markDoerfler: the marking parameter must lie in ( 0, 1 ]" );

		int const count = localErrors.Size();
		std::vector<int> order( count );
		std::iota( order.begin(), order.end(), 0 );
		std::sort( order.begin(), order.end(), [ &localErrors ]( int a, int b )
		{
			return localErrors( a ) > localErrors( b );
		} );

		double total = 0.0;
		for ( int e = 0; e < count; ++e )
			total += localErrors( e )*localErrors( e );

		// A minimal set, so the accumulation stops at the first index that
		// reaches the bulk rather than after it. With a total of zero there is
		// nothing to refine and nothing is marked -- which is the honest answer,
		// and is also the condition GS-2 section 3.3 names as the one under which
		// the computational domains stop exhausting Omega.
		marked.SetSize( 0 );
		double accumulated = 0.0;
		double const wanted = gamma*total;
		for ( int i = 0; i < count && accumulated < wanted; ++i )
		{
			marked.Append( order[ i ] );
			accumulated += localErrors( order[ i ] )*localErrors( order[ i ] );
		}
	}

	void markMaximum( mfem::Vector const &localErrors, double gamma,
	                  mfem::Array<int> &marked )
	{
		if ( gamma < 0.0 || gamma > 1.0 )
			throw std::invalid_argument( "meq::markMaximum: the marking parameter must lie in [ 0, 1 ]" );

		mfem::real_t largest = 0.0;
		for ( int e = 0; e < localErrors.Size(); ++e )
			largest = std::max( largest, localErrors( e ) );

		marked.SetSize( 0 );
		if ( largest <= 0.0 )
			return;

		double const threshold = gamma*largest;
		for ( int e = 0; e < localErrors.Size(); ++e )
		{
			if ( localErrors( e ) >= threshold )
				marked.Append( e );
		}
	}

	namespace
	{
		/// Whether an element meets Omega: some sampled point has phi <= 0.
		///
		/// Sampled on the same lattice mfem::MarkLevelSetSubdomain uses for the
		/// inside test -- the vertices, plus the refined reference lattice when
		/// extraRefine >= 1 -- so the two markings are decided from the same
		/// evidence and cannot disagree about an element. An element the inside
		/// test rejects because one lattice point had phi > 0 is caught here by
		/// the points that had phi <= 0, which is exactly the band Gamma cuts.
		bool meetsDomain( mfem::Mesh &mesh, int element,
		                  mfem::PositionFunction const &phi, int extraRefine )
		{
			int const dim = mesh.SpaceDimension();
			mfem::Vector x( dim );
			mfem::Array<int> vertices;

			mesh.GetElementVertices( element, vertices );
			for ( int v = 0; v < vertices.Size(); ++v )
			{
				auto const *c = mesh.GetVertex( vertices[ v ] );
				for ( int d = 0; d < dim; ++d )
					x( d ) = c[ d ];
				if ( phi( x ) <= 0.0 )
					return true;
			}

			if ( extraRefine < 1 )
				return false;

			mfem::RefinedGeometry *refined = mfem::GlobGeometryRefiner.Refine(
				mesh.GetElementGeometry( element ), extraRefine );
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( element, &tr );
			for ( int q = 0; q < refined->RefPts.GetNPoints(); ++q )
			{
				tr.Transform( refined->RefPts.IntPoint( q ), x );
				if ( phi( x ) <= 0.0 )
					return true;
			}
			return false;
		}
	}

	AdaptiveDomain::AdaptiveDomain( mfem::Mesh const &backgroundIn,
	                                mfem::PositionFunction levelSetIn,
	                                int extraRefineIn,
	                                bool levelSetThreadSafeIn )
		: backgroundMesh( backgroundIn, true ),
		  levelSet( std::move( levelSetIn ) ),
		  extraRefine( extraRefineIn ),
		  levelSetThreadSafe( levelSetThreadSafeIn ),
		  gammaH( 0 ),
		  refinementCount( 0 ),
		  proximityAdditions( 0 )
	{
		if ( backgroundMesh.Dimension() != 2 )
			throw std::invalid_argument( "meq::AdaptiveDomain: the background mesh must be two dimensional ( R, z )" );
		select();
	}

	void AdaptiveDomain::select()
	{
		// Step 5, and step 1 on the first call: T_h is the elements lying
		// entirely inside Omega and T_c^h is the minimal cover, the elements that
		// meet Omega at all. Re-selected from scratch after every refinement
		// rather than tracked through it, which is what makes the bookkeeping
		// trivial -- the element numbering changes under GeneralRefinement and
		// nothing here depends on it surviving.
		int const inside = mfem::MarkLevelSetSubdomain(
			backgroundMesh, levelSet, meq::markingOffset( 1.0, 1.5 ),
		                                                insideMarker, extraRefine,
		                                                levelSetThreadSafe );
		if ( inside <= 0 )
			throw std::runtime_error( "meq::AdaptiveDomain: no background element lies inside Omega" );

		companionMarker.SetSize( backgroundMesh.GetNE() );
		for ( int e = 0; e < backgroundMesh.GetNE(); ++e )
		{
			companionMarker[ e ] = insideMarker[ e ]
				|| meetsDomain( backgroundMesh, e, levelSet, extraRefine ) ? 1 : 0;
		}

		// THE CUT'S MARKING IS SCRATCH AND THE MATERIAL ATTRIBUTES ARE NOT, SO
		// THE ORIGINALS ARE SAVED ACROSS IT and put back on both meshes below,
		// as the driver's one-shot cut does (src/meq/Run.cpp, buildSubdomain()):
		// a generated mesh carries its regions as attributes -- a mirror box's
		// vacuum beyond its fitted ends among them, which the solve keeps the
		// source off -- and refinement hands each child its parent's. Attribute
		// 1 marks T_h for the cut, and only while it is made.
		std::vector< int > originalAttribute( static_cast< std::size_t >( backgroundMesh.GetNE() ) );
		for ( int e = 0; e < backgroundMesh.GetNE(); ++e )
		{
			originalAttribute[ static_cast< std::size_t >( e ) ] = backgroundMesh.GetAttribute( e );
			backgroundMesh.SetAttribute( e, insideMarker[ e ] ? 1 : 2 );
		}
		backgroundMesh.SetAttributes();

		// The parent's largest boundary attribute, taken BEFORE the cut, because
		// it is what tells a generated attribute from an inherited one below.
		int const parentBoundaryMax = backgroundMesh.bdr_attributes.Size() > 0
			? backgroundMesh.bdr_attributes.Max() : 0;

		mfem::Array<int> domainAttribute( 1 );
		domainAttribute[ 0 ] = 1;
		computationalMesh = std::make_unique<mfem::SubMesh>(
			mfem::SubMesh::CreateFromDomain( backgroundMesh, domainAttribute ) );
		{
			mfem::Array<int> const &parent = computationalMesh->GetParentElementIDMap();
			for ( int e = 0; e < computationalMesh->GetNE(); ++e )
				computationalMesh->SetAttribute(
					e, originalAttribute[ static_cast< std::size_t >( parent[ e ] ) ] );
			computationalMesh->SetAttributes();
			for ( int e = 0; e < backgroundMesh.GetNE(); ++e )
				backgroundMesh.SetAttribute( e, originalAttribute[ static_cast< std::size_t >( e ) ] );
			backgroundMesh.SetAttributes();
		}

		// SubMesh gives the boundary it had to generate one new attribute, one
		// past whatever the parent already used, and leaves inherited boundary
		// with the attributes it had. So the generated attribute is the largest,
		// and Gamma_h is that one alone.
		//
		// INHERITED BOUNDARY IS LEGITIMATE AND THIS USED TO REFUSE IT. The guard
		// here required EXACTLY ONE attribute, i.e. that Omega be strictly inside
		// the box, which is true of every fixed-boundary case in this tree and is
		// FALSE OF THE ONE GEOMETRY FREE BOUNDARY NEEDS: the half-disc's flat side
		// IS the box's R = 0 edge, deliberately, because FB-A requires the domain
		// to reach the axis exactly and the axis is not an approximation of
		// anything. It is ordinary fitted boundary and wants no transfer.
		//
		// What actually has to hold is that SOME boundary was generated -- that
		// there is a Gamma_h at all -- and that is what is checked now. A domain
		// aligned with the box on every side would generate nothing, leaving the
		// largest attribute inherited and gammaH naming a fitted edge, which is
		// the failure this guard exists to prevent.
		gammaH = computationalMesh->bdr_attributes.Max();
		if ( gammaH <= parentBoundaryMax )
			throw std::runtime_error( "meq::AdaptiveDomain: no boundary was generated when cutting the computational mesh, so Omega is aligned with the background box everywhere and there is no Gamma_h to transfer to" );

		gammaHMarkerValue.SetSize( gammaH );
		gammaHMarkerValue = 0;
		gammaHMarkerValue[ gammaH - 1 ] = 1;
	}

	mfem::SubMesh &AdaptiveDomain::computational()
	{
		return *computationalMesh;
	}

	int AdaptiveDomain::gammaHAttribute() const
	{
		return gammaH;
	}

	mfem::Array<int> const &AdaptiveDomain::gammaHMarker() const
	{
		return gammaHMarkerValue;
	}

	int AdaptiveDomain::numComputational() const
	{
		return computationalMesh->GetNE();
	}

	int AdaptiveDomain::numCompanion() const
	{
		int count = 0;
		for ( int e = 0; e < companionMarker.Size(); ++e )
			count += companionMarker[ e ];
		return count;
	}

	int AdaptiveDomain::numBackground() const
	{
		return backgroundMesh.GetNE();
	}

	int AdaptiveDomain::refinements() const
	{
		return refinementCount;
	}

	int AdaptiveDomain::lastProximityAdditions() const
	{
		return proximityAdditions;
	}

	double AdaptiveDomain::largestElement() const
	{
		mfem::real_t largest = 0.0;
		for ( int e = 0; e < computationalMesh->GetNE(); ++e )
			largest = std::max( largest, mfem::real_t( elementDiameter( *computationalMesh, e ) ) );
		return largest;
	}

	double AdaptiveDomain::smallestElement() const
	{
		double smallest = 0.0;
		for ( int e = 0; e < computationalMesh->GetNE(); ++e )
		{
			double const h = elementDiameter( *computationalMesh, e );
			smallest = ( e == 0 ) ? h : std::min( smallest, h );
		}
		return smallest;
	}

	void AdaptiveDomain::refine( mfem::Array<int> const &marked )
	{
		refineBackground( marked, true );
	}

	mfem::Mesh const &AdaptiveDomain::background() const
	{
		return backgroundMesh;
	}

	void AdaptiveDomain::refineWithoutCompanion( mfem::Array<int> const &marked )
	{
		refineBackground( marked, false );
	}

	void AdaptiveDomain::refineBackground( mfem::Array<int> const &marked,
	                                       bool useCompanion )
	{
		// Step 3, first half: carry M from T_h to the background, which is the
		// only translation needed -- T_c^h is a set of background elements, not a
		// mesh of its own, so "the elements in T_c^h which correspond to those
		// marked on T_h" is just the parent map.
		mfem::Array<int> const &parent = computationalMesh->GetParentElementIDMap();

		std::vector<char> refineFlag( backgroundMesh.GetNE(), 0 );
		for ( int i = 0; i < marked.Size(); ++i )
		{
			int const local = marked[ i ];
			if ( local < 0 || local >= parent.Size() )
				throw std::out_of_range( "meq::AdaptiveDomain::refine: a marked index is not an element of the computational mesh" );
			refineFlag[ parent[ local ] ] = 1;
		}

		proximityAdditions = 0;
		if ( useCompanion )
		{
			// Step 3, second half, and the whole reason the companion mesh
			// exists: every element that Gamma cuts -- in the companion but not
			// inside Omega -- and that shares an edge with something in M is
			// marked too. Its children may fall inside Omega, and that is how
			// T_h grows towards Gamma instead of standing still while h_loc
			// shrinks. Computed against the ORIGINAL flags rather than in place,
			// so that one cut element cannot recruit the next along the band and
			// walk the refinement round the whole boundary.
			std::vector<char> const seed = refineFlag;
			mfem::Table const &neighbours = backgroundMesh.ElementToElementTable();
			for ( int e = 0; e < backgroundMesh.GetNE(); ++e )
			{
				if ( insideMarker[ e ] || !companionMarker[ e ] )
					continue;
				int const *row = neighbours.GetRow( e );
				for ( int i = 0; i < neighbours.RowSize( e ); ++i )
				{
					int const other = row[ i ];
					if ( other >= 0 && seed[ other ] )
					{
						refineFlag[ e ] = 1;
						proximityAdditions++;
						break;
					}
				}
			}
		}

		mfem::Array<int> list;
		for ( int e = 0; e < backgroundMesh.GetNE(); ++e )
		{
			if ( refineFlag[ e ] )
				list.Append( e );
		}
		if ( list.Size() == 0 )
			return;

		// Step 4. The default nonconforming = -1 picks conforming refinement for
		// triangles, which is what section 3.3 asks for ("avoiding the creation of
		// hanging nodes") and what the newest-vertex-bisection it names does. It
		// propagates into neighbours that were not marked, which is why the
		// background box is kept whole rather than trimmed to the companion: a
		// propagation has to have somewhere to go.
		backgroundMesh.GeneralRefinement( list );

		// Step 5.
		select();
		refinementCount++;
	}

}
