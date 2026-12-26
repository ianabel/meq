#include "SurfaceFit.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// EIGEN AND NOTHING ELSE. It is header only, so this file's promise -- plain
// doubles in, coefficients out, no MFEM -- survives it: SurfaceFit.hpp does not
// mention Eigen and a consumer of the fit takes on nothing. See decompose()
// below for why the library is preferred to the hand-written pair it replaced.
#include <Eigen/Dense>
#include <Eigen/SVD>

/*
 * THE LINEAR ALGEBRA IS HAND-WRITTEN AND IT IS ABOUT A HUNDRED AND FIFTY LINES,
 * WHICH IS A DECISION AND NOT AN ACCIDENT.
 *
 * The header commits this file to including no MFEM, for the reason Zernike.hpp
 * and Profiles.hpp give: a fit against a point cloud is arithmetic on plain
 * doubles, so it should be testable and buildable where the finite element
 * library is not. That rules out mfem::DenseMatrix and its LAPACK-backed
 * decompositions, and Boost.Math -- the only other dependency meq_core has --
 * carries special functions and no dense linear algebra at all. So the choice
 * is between a hundred and fifty lines here and a new third-party dependency
 * for one least-squares solve.
 *
 * WHAT IS WRITTEN IS THE STABLE ROUTE AND NOT THE SHORT ONE. The short one is
 * the normal equations: form A^T A, factor it by Cholesky, done in thirty
 * lines. It is also wrong for this problem in a way that has no symptom.
 * Zernike is orthogonal on the disc under the measure discRadius d(discRadius),
 * so a sample set drawn that way gives a design matrix at condition number of
 * order one and normal equations would be perfectly safe -- but the sample set
 * is whatever surfaces the caller traced. Equispaced levels, or an annulus with
 * a hole in the middle where nobody traces, push the design matrix to 1e6 and
 * beyond; the normal matrix is then at 1e12 and Cholesky returns a coefficient
 * vector with no correct digits, through a route whose only outward sign is a
 * fit that looks merely poor. So:
 *
 *   * HOUSEHOLDER QR reduces the tall design matrix to a triangular factor
 *     without forming A^T A, so nothing is squared;
 *   * A ONE-SIDED JACOBI SWEEP on that triangular factor gives the singular
 *     values OF THE DESIGN MATRIX, to high relative accuracy even for the tiny
 *     ones -- which is exactly what an eigenvalue routine on A^T A cannot do,
 *     since a singular value of 1e-8 sits at 1e-16 there and is indistinguishable
 *     from round-off;
 *   * and the solve goes through that decomposition, so a direction the samples
 *     do not determine is DROPPED rather than inverted, and the count is
 *     reported.
 *
 * The condition number in SurfaceFitDiagnostics is therefore the design
 * matrix's own and not the normal matrix's. Those differ by a square. Quoting
 * the second where the first is meant halves the number of digits the reader
 * thinks are at risk, which is the wrong direction for a diagnostic to be
 * wrong in.
 *
 * COST. The QR is 2 m n^2 for m samples and n modes, the Jacobi sweep is n^3
 * per sweep on the small factor, and both right-hand sides -- R and z -- share
 * one factorisation. At the sizes IN-3 measures, a few thousand samples against
 * a couple of hundred modes, that is a tenth of a second. It is not on any
 * inner loop: a fit is built once and evaluated many times.
 */

namespace
{

	/// Exact for the small non-negative exponents a fit degree produces, and
	/// with no special case at base = 0 to think about. Lifted deliberately from
	/// Zernike.cpp, which needs the same thing for the same reason.
	double integerPower( double base, int exponent )
	{
		double result = 1.0;

		for ( int i = 0; i < exponent; ++i )
			result *= base;

		return result;
	}

	/**
	 * The thin singular value decomposition of a design matrix, and the two
	 * things both call sites in this file want out of one: V, the singular
	 * values, and U^T applied to the right-hand sides.
	 *
	 * THIS USED TO BE A HAND-ROLLED HOUSEHOLDER QR AND A ONE-SIDED JACOBI SWEEP,
	 * ABOUT A HUNDRED AND FIFTY LINES OF IT, AND THE REPLACEMENT IS NOT A
	 * PERFORMANCE DECISION. Measured on this file's own workload -- 576 samples
	 * by 66 modes -- Eigen and the hand-written pair are within a factor of two
	 * of each other, and the whole least-squares solve is under half a per cent
	 * of the extraction chain; tests/performance/InversionScaling.cpp is that
	 * table. The reason is maintenance: a well-known algorithm with a
	 * well-maintained implementation should be taken from the library, because
	 * the chance of having written the perfect Householder reduction AND being
	 * able to maintain it indefinitely is low. A performance tie is not a reason
	 * to keep bespoke numerical linear algebra.
	 *
	 * WHY JacobiSVD AND NOT BDCSVD OR CompleteOrthogonalDecomposition, both of
	 * which are faster here.
	 *
	 *   * The decomposition is not only a solve. gaugeFreeFit() applies a
	 *     Levenberg-Marquardt filter sigma/( sigma^2 + mu ) to U^T y and needs
	 *     sigma and V explicitly, and SurfaceFitDiagnostics reports the extreme
	 *     singular values and the condition number of the DESIGN matrix. A
	 *     rank-revealing QR gives a rank and a solution and no spectrum, so
	 *     CompleteOrthogonalDecomposition cannot answer either question.
	 *   * JacobiSVD is a column-pivoted QR followed by one-sided Jacobi, which
	 *     is exactly what this file used to do by hand and has the same high
	 *     RELATIVE accuracy in the small singular values. That matters here and
	 *     not everywhere: IN-4 measured the gauge to be "a
	 *     soft tail with no gap" running to 8e-08 of the largest singular value,
	 *     with the floor a threshold that has to be CHOSEN rather than read off
	 *     a gap -- so which directions fall either side of it is a real
	 *     question, and a bidiagonalising SVD resolves the tail to absolute
	 *     rather than relative accuracy.
	 *
	 * Eigen is header only, so meq::SurfaceFit stays MFEM-free and free of
	 * everything else a consumer would have to link: nothing in SurfaceFit.hpp
	 * mentions Eigen and the include is confined to this file.
	 */
	struct DesignSolve
	{
		/// Descending, which the hand-rolled sweep's were not. Nothing here
		/// depended on the order, but the extremes are now the ends.
		Eigen::VectorXd singularValues;

		/// V, column j being v_j.
		Eigen::MatrixXd rightFactor;

		/// U^T B, one column per right-hand side.
		Eigen::MatrixXd projection;
	};

	DesignSolve decompose( Eigen::MatrixXd const &design,
	                       Eigen::MatrixXd const &rhs )
	{
		// The default preconditioner is ColPivHouseholderQR, which is what makes
		// this the R-SVD the hand-written version was: the tall matrix is
		// reduced once and the Jacobi sweeps run on the square factor.
		Eigen::JacobiSVD<Eigen::MatrixXd> svd(
			design, Eigen::ComputeThinU | Eigen::ComputeThinV );

		DesignSolve out;
		out.singularValues = svd.singularValues();
		out.rightFactor = svd.matrixV();
		out.projection = svd.matrixU().transpose()*rhs;
		return out;
	}

}

namespace meq
{

	char const *fitBasisName( FitBasis basis )
	{
		switch ( basis )
		{
			case FitBasis::Zernike:       return "Zernike";
			case FitBasis::TensorProduct: return "tensor product";
		}

		return "unknown";
	}

	char const *fitRadialCoordinateName( FitRadialCoordinate coordinate )
	{
		switch ( coordinate )
		{
			case FitRadialCoordinate::DiscRadius:     return "disc radius";
			case FitRadialCoordinate::NormalisedFlux: return "normalised flux";
		}

		return "unknown";
	}

	namespace
	{

		/// The eigen-decomposition of a symmetric positive or negative definite
		/// 2 x 2 form, returned as the AxisShape the relabelling wants. The sign
		/// is irrelevant -- a maximum and a minimum have the same level-set
		/// ellipse -- but INDEFINITE is not, and is refused: an indefinite form
		/// is a SADDLE, its level sets are hyperbolae, and an ellipse fitted to
		/// them is meaningless rather than merely inaccurate.
		AxisShape shapeOfForm( double dRR, double dRZ, double dZZ, char const *where )
		{
			double const trace = dRR + dZZ;
			double const determinant = dRR*dZZ - dRZ*dRZ;

			if ( !( determinant > 0.0 ) || !std::isfinite( determinant )
			     || !std::isfinite( trace ) )
				throw std::invalid_argument(
					std::string( where ) + ": the quadratic form has determinant "
					+ std::to_string( determinant ) + ", so it is degenerate or"
					" indefinite. At a magnetic axis it is neither; an indefinite"
					" form is a SADDLE, whose level sets are hyperbolae and have no"
					" axis ellipse at all" );

			// The two SIGNED eigenvalues, and then the one of larger magnitude.
			// The sign itself is irrelevant here -- psi's axis is a minimum for
			// one sign of F and a maximum for the other, and the level-set
			// ellipse is the same either way, which CriticalPoints.hpp records at
			// length as a trap in the other direction. What matters is which
			// eigenvalue is the bigger, because a bigger second derivative climbs
			// out of the well faster and so belongs to the SHORT semi-axis.
			// gap = sqrt( half^2 - determinant ) is the textbook form and it is
			// WRONG HERE BY HALF THE DIGITS. On a nearly circular axis the two
			// eigenvalues nearly coincide, so half^2 and determinant nearly
			// cancel and the square root of their difference carries about
			// sqrt( eps ) relative error -- measured on an exactly circular
			// family, the recovered semi-axis ratio came out 1 + 1.3e-08 rather
			// than 1, and the relabelling below was then not quite the identity
			// where it must be exactly so. The equivalent form below has no
			// subtraction of nearly equal quantities in it at all and returns an
			// exact zero for an exact circle.
			double const half = 0.5*trace;
			double const gap = std::hypot( 0.5*( dRR - dZZ ), dRZ );
			double const upper = half + gap;
			double const lower = half - gap;

			double const dominant = ( std::abs( upper ) >= std::abs( lower ) )
				? upper : lower;
			double const other = ( std::abs( upper ) >= std::abs( lower ) )
				? lower : upper;

			// The eigenvector of `dominant`: ( lambda - dZZ, dRZ ), which is
			// exact for a symmetric form and degenerates only when dRZ vanishes,
			// where the axes are already the coordinate ones.
			double directionR = 1.0;
			double directionZ = 0.0;

			if ( std::abs( dRZ ) > 0.0 )
			{
				directionR = dominant - dZZ;
				directionZ = dRZ;
				double const norm = std::sqrt( directionR*directionR
				                               + directionZ*directionZ );
				if ( norm > 0.0 )
				{
					directionR /= norm;
					directionZ /= norm;
				}
			}
			else if ( std::abs( dZZ ) > std::abs( dRR ) )
			{
				directionR = 0.0;
				directionZ = 1.0;
			}

			AxisShape shape;
			shape.tilt = std::atan2( directionZ, directionR );
			shape.semiAxisRatio = std::sqrt( std::abs( other )/std::abs( dominant ) );

			return shape;
		}

	}

	AxisShape axisShapeFromHessian( double dRR, double dRZ, double dZZ )
	{
		return shapeOfForm( dRR, dRZ, dZZ, "axisShapeFromHessian" );
	}

	AxisShape axisShapeFromSamples( std::vector<SurfaceSample> const &samples,
	                                double axisR, double axisZ )
	{
		// The innermost surface, taken as every sample within a whisker of the
		// smallest normalised flux present. A whisker rather than an exact
		// comparison because a caller may have computed its levels by two routes.
		double smallest = std::numeric_limits<double>::infinity();
		for ( SurfaceSample const &sample : samples )
			smallest = std::min( smallest, sample.normalisedFlux );

		if ( !std::isfinite( smallest ) )
			throw std::invalid_argument(
				"axisShapeFromSamples: the sample set is empty" );

		// The form: p a^2 + 2 q a b + s b^2 = 1 through the innermost points, by
		// linear least squares in ( p, q, s ). Three unknowns and a normal matrix
		// of order three, which is the one place in this file where normal
		// equations are safe -- the design is 3 x 3 and the columns are the
		// second moments of a curve enclosing the origin, so it is nowhere near
		// singular unless the surface is a straight line.
		double matrix[ 3 ][ 3 ] = { { 0.0, 0.0, 0.0 }, { 0.0, 0.0, 0.0 },
		                            { 0.0, 0.0, 0.0 } };
		double rhs[ 3 ] = { 0.0, 0.0, 0.0 };
		std::size_t used = 0;

		for ( SurfaceSample const &sample : samples )
		{
			if ( sample.normalisedFlux > smallest*( 1.0 + 1.0e-9 ) + 1.0e-15 )
				continue;

			double const a = sample.radius - axisR;
			double const b = sample.z - axisZ;
			double const row[ 3 ] = { a*a, 2.0*a*b, b*b };
			++used;

			for ( int i = 0; i < 3; ++i )
			{
				for ( int j = 0; j < 3; ++j )
					matrix[ i ][ j ] += row[ i ]*row[ j ];
				rhs[ i ] += row[ i ];
			}
		}

		if ( used < 3 )
			throw std::invalid_argument(
				"axisShapeFromSamples: the innermost surface carries "
				+ std::to_string( used ) + " points, which cannot determine a"
				" quadratic form" );

		// Gaussian elimination with partial pivoting, on three rows.
		for ( int k = 0; k < 3; ++k )
		{
			int pivot = k;
			for ( int i = k + 1; i < 3; ++i )
				if ( std::abs( matrix[ i ][ k ] ) > std::abs( matrix[ pivot ][ k ] ) )
					pivot = i;

			if ( pivot != k )
			{
				for ( int j = 0; j < 3; ++j )
					std::swap( matrix[ k ][ j ], matrix[ pivot ][ j ] );
				std::swap( rhs[ k ], rhs[ pivot ] );
			}

			if ( !( std::abs( matrix[ k ][ k ] ) > 0.0 ) )
				throw std::invalid_argument(
					"axisShapeFromSamples: the innermost surface does not determine"
					" a quadratic form -- its points are degenerate about the axis"
					" given" );

			for ( int i = k + 1; i < 3; ++i )
			{
				double const factor = matrix[ i ][ k ]/matrix[ k ][ k ];
				for ( int j = k; j < 3; ++j )
					matrix[ i ][ j ] -= factor*matrix[ k ][ j ];
				rhs[ i ] -= factor*rhs[ k ];
			}
		}

		double solution[ 3 ] = { 0.0, 0.0, 0.0 };
		for ( int k = 2; k >= 0; --k )
		{
			double sum = rhs[ k ];
			for ( int j = k + 1; j < 3; ++j )
				sum -= matrix[ k ][ j ]*solution[ j ];
			solution[ k ] = sum/matrix[ k ][ k ];
		}

		return shapeOfForm( solution[ 0 ], solution[ 1 ], solution[ 2 ],
		                    "axisShapeFromSamples" );
	}

	double shapedPoloidalAngle( AxisShape const &shape, double geometricAngle )
	{
		double const turned = geometricAngle - shape.tilt;
		double const along = std::cos( turned );
		double const across = std::sin( turned );

		// tan( label ) = ( short/long ) tan( angle ) in the ellipse's own frame,
		// which is the relation between an ellipse's parameter and the geometric
		// angle its point subtends. The tilt goes back on so that a circular
		// axis leaves the angle exactly alone.
		return std::atan2( shape.semiAxisRatio*across, along ) + shape.tilt;
	}

	double geometricPoloidalAngle( AxisShape const &shape, double label )
	{
		double const turned = label - shape.tilt;

		return std::atan2( std::sin( turned ),
		                   shape.semiAxisRatio*std::cos( turned ) ) + shape.tilt;
	}

	std::vector<SurfaceSample> relabelByAxisShape(
		std::vector<SurfaceSample> const &samples, AxisShape const &shape )
	{
		std::vector<SurfaceSample> out = samples;

		for ( SurfaceSample &sample : out )
			sample.theta = shapedPoloidalAngle( shape, sample.theta );

		return out;
	}

	std::size_t tensorProductModeCount( int maxDegree )
	{
		if ( maxDegree < 0 || maxDegree > maxZernikeDegree )
			throw std::invalid_argument(
				"tensorProductModeCount: the maximum degree must lie between 0 and "
				+ std::to_string( maxZernikeDegree ) + ", got "
				+ std::to_string( maxDegree ) );

		std::size_t const count = static_cast<std::size_t>( maxDegree ) + 1;
		return count*count;
	}

	SurfaceFit::SurfaceFit( int maxDegree,
	                        std::vector<SurfaceSample> const &samples,
	                        SurfaceFitOptions const &options )
		: degree( maxDegree ), option( options )
	{
		if ( maxDegree < 0 || maxDegree > maxZernikeDegree )
			throw std::invalid_argument(
				"SurfaceFit: the maximum degree must lie between 0 and "
				+ std::to_string( maxZernikeDegree ) + ", got "
				+ std::to_string( maxDegree ) );

		if ( !( options.discEdge > 0.0 ) || !std::isfinite( options.discEdge ) )
			throw std::invalid_argument(
				"SurfaceFit: discEdge is the normalised flux that maps to the edge"
				" of the disc and must be positive and finite" );

		// The modes. Both orders are by degree ascending and then by m ascending,
		// so both are PREFIX STABLE and a truncation is a truncation of the
		// coefficient vector -- which is what a study in mode number needs and is
		// the property zernikeModes() is documented to have.
		if ( options.basis == FitBasis::Zernike )
		{
			std::vector<ZernikeMode> const zernikeList = zernikeModes( maxDegree );
			modeList.reserve( zernikeList.size() );
			for ( ZernikeMode mode : zernikeList )
				modeList.push_back( FitMode{ mode.l, mode.m } );
		}
		else
		{
			modeList.reserve( tensorProductModeCount( maxDegree ) );
			for ( int d = 0; d <= maxDegree; ++d )
				for ( int m = -d; m <= d; ++m )
					modeList.push_back( FitMode{ d - ( m < 0 ? -m : m ), m } );
		}

		std::size_t const modes = modeList.size();
		std::size_t const rows = samples.size();

		if ( rows < modes )
			throw std::invalid_argument(
				"SurfaceFit: " + std::to_string( rows ) + " samples cannot determine "
				+ std::to_string( modes ) + " modes. Trace more surfaces, take more"
				" angles, or drop the degree" );

		diagnostic.samples = rows;
		diagnostic.modes = modes;
		diagnostic.smallestSampledRadius = std::numeric_limits<double>::infinity();
		diagnostic.largestSampledRadius = 0.0;

		// The design matrix, with the least-squares weights folded in as their
		// square roots so that the decomposition below minimises the WEIGHTED
		// residual and nothing downstream has to remember they are there. The
		// two right-hand sides ride together as columns, which is what lets one
		// decomposition serve both.
		Eigen::MatrixXd matrix( static_cast<Eigen::Index>( rows ),
		                        static_cast<Eigen::Index>( modes ) );
		Eigen::MatrixXd rhs( static_cast<Eigen::Index>( rows ), 2 );

		for ( std::size_t i = 0; i < rows; ++i )
		{
			SurfaceSample const &sample = samples[ i ];

			if ( !std::isfinite( sample.normalisedFlux ) || sample.normalisedFlux < 0.0 )
				throw std::invalid_argument(
					"SurfaceFit: a sample carries a negative or non-finite normalised"
					" flux. Psi_N is a fraction of the flux between the axis and the"
					" boundary and cannot be negative" );

			// A tenth of an ulp of slack, so that a caller that computed its
			// outermost level and its discEdge by two routes is not refused for
			// the last bit.
			if ( sample.normalisedFlux > options.discEdge*( 1.0 + 1.0e-12 ) )
				throw std::invalid_argument(
					"SurfaceFit: a sample at Psi_N = "
					+ std::to_string( sample.normalisedFlux )
					+ " lies outside the disc, whose edge is at Psi_N = "
					+ std::to_string( options.discEdge )
					+ ". Raise discEdge, or drop the surface" );

			if ( !( sample.weight > 0.0 ) || !std::isfinite( sample.weight ) )
				throw std::invalid_argument(
					"SurfaceFit: a sample carries a weight that is not positive and"
					" finite" );

			double const argument = argumentOf( sample.normalisedFlux );
			double const discRadius = std::sqrt( sample.normalisedFlux/options.discEdge );
			diagnostic.smallestSampledRadius =
				std::min( diagnostic.smallestSampledRadius, discRadius );
			diagnostic.largestSampledRadius =
				std::max( diagnostic.largestSampledRadius, discRadius );

			double const scale = std::sqrt( sample.weight );

			// modeValue() rather than evaluateMode(): the design matrix wants
			// values alone, and the derivatives cost three further special
			// function evaluations per entry on the Zernike branch.
			for ( std::size_t j = 0; j < modes; ++j )
				matrix( static_cast<Eigen::Index>( i ),
				        static_cast<Eigen::Index>( j ) )
					= scale*modeValue( modeList[ j ], argument, sample.theta );

			rhs( static_cast<Eigen::Index>( i ), 0 ) = scale*sample.radius;
			rhs( static_cast<Eigen::Index>( i ), 1 ) = scale*sample.z;
		}

		DesignSolve const solved = decompose( matrix, rhs );

		double const largest = solved.singularValues( 0 );
		double const smallest =
			solved.singularValues( static_cast<Eigen::Index>( modes ) - 1 );

		if ( !( largest > 0.0 ) )
			throw std::runtime_error(
				"SurfaceFit: every singular value of the design matrix is zero, so"
				" the samples determine nothing at all" );

		diagnostic.largestSingularValue = largest;
		diagnostic.smallestSingularValue = smallest;
		diagnostic.conditionNumber = ( smallest > 0.0 )
			? largest/smallest : std::numeric_limits<double>::infinity();

		// c = V Sigma^-1 U^T y, with the directions the samples do not determine
		// DISCARDED rather than inverted -- see SurfaceFitOptions on why the
		// floor is relative and why it is 1e-10 rather than machine epsilon.
		double const floor = options.singularValueFloor*largest;
		coefficientR.assign( modes, 0.0 );
		coefficientZ.assign( modes, 0.0 );

		for ( std::size_t j = 0; j < modes; ++j )
		{
			Eigen::Index const column = static_cast<Eigen::Index>( j );
			if ( !( solved.singularValues( column ) > floor ) )
			{
				++diagnostic.discardedModes;
				continue;
			}

			double const projectionR = solved.projection( column, 0 )
			                           /solved.singularValues( column );
			double const projectionZ = solved.projection( column, 1 )
			                           /solved.singularValues( column );

			for ( std::size_t k = 0; k < modes; ++k )
			{
				Eigen::Index const row = static_cast<Eigen::Index>( k );
				coefficientR[ k ] += solved.rightFactor( row, column )*projectionR;
				coefficientZ[ k ] += solved.rightFactor( row, column )*projectionZ;
			}
		}

		// The residual against the samples themselves, in the units of R and z
		// and WITHOUT the weights, because a residual is read as a distance.
		double sumR = 0.0;
		double sumZ = 0.0;
		for ( SurfaceSample const &sample : samples )
		{
			double radius = 0.0;
			double z = 0.0;
			position( sample.normalisedFlux, sample.theta, radius, z );

			double const errorR = radius - sample.radius;
			double const errorZ = z - sample.z;
			sumR += errorR*errorR;
			sumZ += errorZ*errorZ;
			diagnostic.worstR = std::max( diagnostic.worstR, std::abs( errorR ) );
			diagnostic.worstZ = std::max( diagnostic.worstZ, std::abs( errorZ ) );
		}

		diagnostic.residualR = std::sqrt( sumR/static_cast<double>( rows ) );
		diagnostic.residualZ = std::sqrt( sumZ/static_cast<double>( rows ) );
	}

	double SurfaceFit::argumentOf( double normalisedFlux ) const
	{
		double const fraction = normalisedFlux/option.discEdge;

		return ( option.coordinate == FitRadialCoordinate::DiscRadius )
			? std::sqrt( fraction ) : fraction;
	}

	double SurfaceFit::discRadiusOf( double normalisedFlux ) const
	{
		return std::sqrt( normalisedFlux/option.discEdge );
	}

	double SurfaceFit::normalisedFluxOf( double discRadius ) const
	{
		return discRadius*discRadius*option.discEdge;
	}

	double SurfaceFit::modeValue( FitMode mode, double argument,
	                              double theta ) const
	{
		if ( option.basis == FitBasis::Zernike )
			return zernike( mode.radial, mode.angular, argument, theta );

		int const order = ( mode.angular < 0 ) ? -mode.angular : mode.angular;
		double const radial = integerPower( argument, mode.radial );

		return ( mode.angular >= 0 ) ? radial*std::cos( order*theta )
		                             : radial*std::sin( order*theta );
	}

	void SurfaceFit::evaluateMode( FitMode mode, double argument, double theta,
	                               double &value, double &dArgument,
	                               double &dTheta ) const
	{
		if ( option.basis == FitBasis::Zernike )
		{
			value = zernike( mode.radial, mode.angular, argument, theta );
			dArgument = zernikeRadialDerivative( mode.radial, mode.angular,
			                                     argument, theta );
			dTheta = zernikeAngularDerivative( mode.radial, mode.angular,
			                                   argument, theta );
			return;
		}

		// The tensor-product control: argument^p times a bare Fourier mode, with
		// the ZernikeMode sign convention on m so that the two bases index the
		// same way. The p = 0 branch on the derivative is not an optimisation:
		// argument^-1 at argument = 0 is an infinity and 0 * infinity is a NaN,
		// which is the trap Zernike.cpp records at the same place.
		int const order = ( mode.angular < 0 ) ? -mode.angular : mode.angular;
		double const angle = order*theta;
		double const radial = integerPower( argument, mode.radial );
		double const radialPrime = ( mode.radial == 0 )
			? 0.0
			: mode.radial*integerPower( argument, mode.radial - 1 );

		if ( mode.angular >= 0 )
		{
			double const cosine = std::cos( angle );
			value = radial*cosine;
			dArgument = radialPrime*cosine;
			dTheta = -order*radial*std::sin( angle );
		}
		else
		{
			double const sine = std::sin( angle );
			value = radial*sine;
			dArgument = radialPrime*sine;
			dTheta = order*radial*std::cos( angle );
		}
	}

	void SurfaceFit::evaluateAll( double argument, double theta,
	                              double &radius, double &z,
	                              double &dArgumentR, double &dArgumentZ,
	                              double &dThetaR, double &dThetaZ ) const
	{
		radius = 0.0;
		z = 0.0;
		dArgumentR = 0.0;
		dArgumentZ = 0.0;
		dThetaR = 0.0;
		dThetaZ = 0.0;

		for ( std::size_t j = 0; j < modeList.size(); ++j )
		{
			double value = 0.0;
			double dArgument = 0.0;
			double dTheta = 0.0;
			evaluateMode( modeList[ j ], argument, theta, value, dArgument, dTheta );

			radius += coefficientR[ j ]*value;
			z += coefficientZ[ j ]*value;
			dArgumentR += coefficientR[ j ]*dArgument;
			dArgumentZ += coefficientZ[ j ]*dArgument;
			dThetaR += coefficientR[ j ]*dTheta;
			dThetaZ += coefficientZ[ j ]*dTheta;
		}
	}

	void SurfaceFit::position( double normalisedFlux, double theta,
	                           double &radius, double &z ) const
	{
		double dArgumentR = 0.0;
		double dArgumentZ = 0.0;
		double dThetaR = 0.0;
		double dThetaZ = 0.0;
		evaluateAll( argumentOf( normalisedFlux ), theta, radius, z, dArgumentR,
		             dArgumentZ, dThetaR, dThetaZ );
	}

	void SurfaceFit::radialDerivative( double normalisedFlux, double theta,
	                                   double &radius, double &z ) const
	{
		double value = 0.0;
		double height = 0.0;
		double dArgumentR = 0.0;
		double dArgumentZ = 0.0;
		double dThetaR = 0.0;
		double dThetaZ = 0.0;
		evaluateAll( argumentOf( normalisedFlux ), theta, value, height, dArgumentR,
		             dArgumentZ, dThetaR, dThetaZ );

		// d/d( discRadius ). For the disc coordinate the argument IS the disc
		// radius; for the control it is its square, so the chain factor is
		// 2 discRadius and applying it here is what makes the two settings
		// comparable in one column.
		double const chain = ( option.coordinate == FitRadialCoordinate::DiscRadius )
			? 1.0 : 2.0*discRadiusOf( normalisedFlux );

		radius = chain*dArgumentR;
		z = chain*dArgumentZ;
	}

	void SurfaceFit::fluxDerivative( double normalisedFlux, double theta,
	                                 double &radius, double &z ) const
	{
		double radialR = 0.0;
		double radialZ = 0.0;
		radialDerivative( normalisedFlux, theta, radialR, radialZ );

		// The 1/( 2 discRadius ) of Zernike.hpp, and then the discEdge that the
		// rescaling of the disc adds to it. No exception at the axis: this is
		// called per surface point and an infinity there is the coordinate, not
		// an error -- see the header.
		double const discRadius = discRadiusOf( normalisedFlux );
		radius = fluxDerivativeFromRadial( radialR, discRadius )/option.discEdge;
		z = fluxDerivativeFromRadial( radialZ, discRadius )/option.discEdge;
	}

	void SurfaceFit::angularDerivative( double normalisedFlux, double theta,
	                                    double &radius, double &z ) const
	{
		double value = 0.0;
		double height = 0.0;
		double dArgumentR = 0.0;
		double dArgumentZ = 0.0;
		evaluateAll( argumentOf( normalisedFlux ), theta, value, height, dArgumentR,
		             dArgumentZ, radius, z );
	}

	double SurfaceFit::angularSpeed( double normalisedFlux, double theta ) const
	{
		double radius = 0.0;
		double z = 0.0;
		angularDerivative( normalisedFlux, theta, radius, z );

		return std::sqrt( radius*radius + z*z );
	}

	void SurfaceFit::axis( double &radius, double &z ) const
	{
		axisAtAngle( 0.0, radius, z );
	}

	void SurfaceFit::axisAtAngle( double theta, double &radius, double &z ) const
	{
		position( 0.0, theta, radius, z );
	}

	double SurfaceFit::coefficientEnvelope( int degreeWanted ) const
	{
		double envelope = 0.0;

		for ( std::size_t j = 0; j < modeList.size(); ++j )
		{
			int const order = ( modeList[ j ].angular < 0 )
				? -modeList[ j ].angular : modeList[ j ].angular;

			// The degree of a mode: l for Zernike, where the radial index IS the
			// degree, and p + |m| for the tensor product, where it is not.
			int const modeDegree = ( option.basis == FitBasis::Zernike )
				? modeList[ j ].radial : modeList[ j ].radial + order;

			if ( modeDegree != degreeWanted )
				continue;

			envelope = std::max( envelope, std::abs( coefficientR[ j ] ) );
			envelope = std::max( envelope, std::abs( coefficientZ[ j ] ) );
		}

		return envelope;
	}

	std::vector<double> const &SurfaceFit::majorRadiusCoefficients() const
	{
		return coefficientR;
	}

	std::vector<double> const &SurfaceFit::heightCoefficients() const
	{
		return coefficientZ;
	}

	void SurfaceFit::checkExpansionIsPlain( char const *where ) const
	{
		// A ZernikeExpansion is a degree and a coefficient vector and nothing
		// else, so it cannot say which basis, which radial coordinate or which
		// disc edge produced it. Handing one back from a fit that differs in any
		// of the three would hand back an object whose argument means something
		// other than sqrt( Psi_N ) with nothing anywhere to say so -- which is
		// the same species of silent mislabelling this file's header warns about
		// for the radial coordinate itself.
		if ( option.basis != FitBasis::Zernike
		     || option.coordinate != FitRadialCoordinate::DiscRadius
		     || option.discEdge != 1.0 )
			throw std::runtime_error(
				std::string( where ) + ": this fit is not a plain expansion in"
				" sqrt( Psi_N ) -- basis "
				+ fitBasisName( option.basis ) + ", coordinate "
				+ fitRadialCoordinateName( option.coordinate ) + ", disc edge "
				+ std::to_string( option.discEdge ) + ". A ZernikeExpansion"
				" records none of those, so handing one back from here would hand"
				" back a mislabelled object. Evaluate through this class instead" );
	}

	ZernikeExpansion SurfaceFit::majorRadiusExpansion() const
	{
		checkExpansionIsPlain( "SurfaceFit::majorRadiusExpansion" );

		return ZernikeExpansion( degree, coefficientR );
	}

	ZernikeExpansion SurfaceFit::heightExpansion() const
	{
		checkExpansionIsPlain( "SurfaceFit::heightExpansion" );

		return ZernikeExpansion( degree, coefficientZ );
	}

	int SurfaceFit::maxDegree() const
	{
		return degree;
	}

	SurfaceFitOptions const &SurfaceFit::options() const
	{
		return option;
	}

	SurfaceFitDiagnostics const &SurfaceFit::diagnostics() const
	{
		return diagnostic;
	}


	// =======================================================================
	// THE GAUGE-FREE FIT. Stage IN-4.
	//
	// The header carries the argument. What is here is the arithmetic, and two
	// things about it are worth reading before the code:
	//
	//   * THE BASIS MATRIX IS BUILT ONCE. The nodes are fixed -- that is what a
	//     node IS, a place on the disc where the map is evaluated -- so the
	//     modes' values there never change, however far the coefficients move.
	//     Only the direction cosines of grad Psi_N do. Rebuilding it per
	//     iteration would multiply the cost of the whole solve by the number of
	//     Gauss-Newton steps, for nothing, and on the Zernike branch every entry
	//     is a Jacobi polynomial evaluation.
	//
	//   * THE TRUST REGION RE-USES ONE FACTORISATION. Raising mu changes only
	//     the filter applied to the singular values, so a rejected step costs
	//     two matrix-vector products and not another QR. That is what makes
	//     thirty retries affordable.
	// =======================================================================

	char const *surfaceGaugeName( SurfaceGauge gauge )
	{
		switch ( gauge )
		{
			case SurfaceGauge::MinimumNorm:   return "minimum norm";
			case SurfaceGauge::SpectralWidth: return "spectral width";
			case SurfaceGauge::None:          return "none (CONTROL)";
		}

		return "unknown";
	}

	std::vector<DiscNode> discNodesFrom( std::vector<SurfaceSample> const &samples )
	{
		std::vector<DiscNode> nodes;
		nodes.reserve( samples.size() );

		for ( SurfaceSample const &sample : samples )
		{
			// Psi_N = 0 is the magnetic axis, where grad Psi_N VANISHES. The
			// gauge-free residual is scaled by 1/| grad Psi_N |, so such a node
			// would divide by zero -- and the underlying reason is not
			// arithmetic: the constraint "land on the surface Psi_N = 0" carries
			// no information about which way to move, because to first order
			// every direction stays on it. That is FluxSurfaces.hpp's
			// error ( a ) and its 1/| grad psi | again. Refuse rather than clamp.
			if ( !( sample.normalisedFlux > 0.0 ) )
				throw std::invalid_argument(
					"discNodesFrom: a sample sits at Psi_N = 0, the magnetic axis,"
					" where grad Psi_N vanishes and the surface constraint carries"
					" no information about where to move. Drop it: the axis is an"
					" extrapolation of this fit and not an input to it" );

			DiscNode node;
			node.normalisedFlux = sample.normalisedFlux;
			node.theta = sample.theta;
			node.weight = sample.weight;
			nodes.push_back( node );
		}

		return nodes;
	}

	double SurfaceFit::mapJacobian( double normalisedFlux, double theta ) const
	{
		double value = 0.0;
		double height = 0.0;
		double dArgumentR = 0.0;
		double dArgumentZ = 0.0;
		double dThetaR = 0.0;
		double dThetaZ = 0.0;
		evaluateAll( argumentOf( normalisedFlux ), theta, value, height,
		             dArgumentR, dArgumentZ, dThetaR, dThetaZ );

		// The same chain factor radialDerivative() applies, and for the same
		// reason: the determinant is stated in d( discRadius ) so that the two
		// radial coordinates give comparable numbers.
		double const chain = ( option.coordinate == FitRadialCoordinate::DiscRadius )
			? 1.0 : 2.0*discRadiusOf( normalisedFlux );

		return ( chain*dArgumentR )*dThetaZ - dThetaR*( chain*dArgumentZ );
	}

	double SurfaceFit::spectralWidth( double p, double q ) const
	{
		if ( !( p >= 0.0 ) || !( q > 0.0 ) || !std::isfinite( p )
		     || !std::isfinite( q ) )
			throw std::invalid_argument(
				"SurfaceFit::spectralWidth: Panici eq. ( 6 ) needs p >= 0 and"
				" q > 0" );

		double numerator = 0.0;
		double denominator = 0.0;

		for ( std::size_t j = 0; j < modeList.size(); ++j )
		{
			int const order = ( modeList[ j ].angular < 0 )
				? -modeList[ j ].angular : modeList[ j ].angular;
			double const power = coefficientR[ j ]*coefficientR[ j ]
			                     + coefficientZ[ j ]*coefficientZ[ j ];
			double const scale = std::pow( static_cast<double>( order ), p );

			numerator += scale*std::pow( static_cast<double>( order ), q )*power;
			denominator += scale*power;
		}

		// Both sums are empty when every coefficient sits at m = 0 and p > 0,
		// which is a degenerate spectrum rather than an infinitely condensed one.
		// Zero says "there is no angular content to measure"; a ratio of two
		// zeros would say nothing at all.
		return ( denominator > 0.0 ) ? numerator/denominator : 0.0;
	}

	SurfaceFit::SurfaceFit( int maxDegree, SurfaceFitOptions const &options,
	                        std::vector<FitMode> modes,
	                        std::vector<double> majorRadius,
	                        std::vector<double> height )
		: degree( maxDegree ), option( options ), modeList( std::move( modes ) ),
		  coefficientR( std::move( majorRadius ) ),
		  coefficientZ( std::move( height ) )
	{
		diagnostic.modes = modeList.size();

		// THE DESIGN-MATRIX DIAGNOSTICS ARE NaN AND NOT ZERO, DELIBERATELY.
		// There is no design matrix here: the coefficients came from a non-linear
		// solve against a field, so there is no condition number to report and no
		// residual against samples to compute. A zero in conditionNumber would
		// read as a PERFECTLY conditioned fit, which is the most flattering
		// possible misreading of "not measured". The gauge-free solve's own
		// report is meq::GaugeFreeFitReport.
		double const unknown = std::numeric_limits<double>::quiet_NaN();
		diagnostic.largestSingularValue = unknown;
		diagnostic.smallestSingularValue = unknown;
		diagnostic.conditionNumber = unknown;
		diagnostic.residualR = unknown;
		diagnostic.residualZ = unknown;
		diagnostic.worstR = unknown;
		diagnostic.worstZ = unknown;
	}

	SurfaceFit gaugeFreeFit( SurfaceFit const &start,
	                         NormalisedFluxField const &field,
	                         std::vector<DiscNode> const &nodes,
	                         GaugeFreeFitOptions const &options,
	                         GaugeFreeFitReport &report )
	{
		report = GaugeFreeFitReport();

		if ( !field.sample )
			throw std::invalid_argument(
				"gaugeFreeFit: the field has no callable. Psi_N and its gradient"
				" are what the residual and the Jacobian are made of" );

		if ( nodes.empty() )
			throw std::invalid_argument( "gaugeFreeFit: the node set is empty" );

		if ( !( options.maxIterations > 0 ) || !( options.dampingRetries > 0 )
		     || !( options.stallLimit > 0 ) )
			throw std::invalid_argument(
				"gaugeFreeFit: maxIterations, dampingRetries and stallLimit must"
				" be positive" );

		if ( !( options.singularValueFloor >= 0.0 )
		     || !( options.spectralWeight >= 0.0 )
		     || !( options.spectralExponent >= 0.0 )
		     || !( options.damping > 0.0 ) )
			throw std::invalid_argument(
				"gaugeFreeFit: the floor, the penalty weight and its exponent must"
				" be non-negative and the damping positive" );

		std::size_t const modes = start.modeList.size();
		std::size_t const unknowns = 2*modes;
		std::size_t const points = nodes.size();

		// THE PENALTY ROWS ARE NOT WHAT MAKES THE SYSTEM DETERMINED, so the node
		// count is required to cover the unknowns whichever gauge is asked for.
		// Allowing a short node set under SurfaceGauge::SpectralWidth would make
		// the penalty load bearing for the SHAPE as well as for the gauge, and
		// the two would then be impossible to tell apart in a table.
		if ( points < unknowns )
			throw std::invalid_argument(
				"gaugeFreeFit: " + std::to_string( points ) + " nodes cannot"
				" determine " + std::to_string( unknowns ) + " coefficients. Ask"
				" for more angles or more surfaces, or drop the degree" );

		// -------------------------------------------------------------------
		// The basis at the nodes. Built ONCE; see the banner above.
		// -------------------------------------------------------------------
		std::vector<double> basis( points*modes, 0.0 );
		std::vector<double> rootWeight( points, 1.0 );

		for ( std::size_t i = 0; i < points; ++i )
		{
			DiscNode const &node = nodes[ i ];

			if ( !std::isfinite( node.normalisedFlux ) || !( node.normalisedFlux > 0.0 ) )
				throw std::invalid_argument(
					"gaugeFreeFit: a node carries a normalised flux that is not"
					" positive and finite. Psi_N = 0 is the axis, where the"
					" constraint degenerates; see discNodesFrom()" );

			if ( node.normalisedFlux > start.option.discEdge*( 1.0 + 1.0e-12 ) )
				throw std::invalid_argument(
					"gaugeFreeFit: a node at Psi_N = "
					+ std::to_string( node.normalisedFlux ) + " lies outside the"
					" disc, whose edge is at Psi_N = "
					+ std::to_string( start.option.discEdge ) );

			if ( !( node.weight > 0.0 ) || !std::isfinite( node.weight ) )
				throw std::invalid_argument(
					"gaugeFreeFit: a node carries a weight that is not positive"
					" and finite" );

			double const argument = start.argumentOf( node.normalisedFlux );
			rootWeight[ i ] = std::sqrt( node.weight );

			for ( std::size_t j = 0; j < modes; ++j )
				basis[ i*modes + j ] = start.modeValue( start.modeList[ j ],
				                                        argument, node.theta );
		}

		std::vector<double> coefficientR = start.coefficientR;
		std::vector<double> coefficientZ = start.coefficientZ;

		// The state at a coefficient vector: the position of every node, the
		// distance from it to the surface it is supposed to be on, and the
		// direction cosines of grad Psi_N there.
		std::vector<double> distance( points, 0.0 );
		std::vector<double> normalR( points, 0.0 );
		std::vector<double> normalZ( points, 0.0 );

		auto evaluate = [ & ]( std::vector<double> const &cR,
		                       std::vector<double> const &cZ,
		                       bool wantNormals, double &worst, double &norm )
		{
			worst = 0.0;
			norm = 0.0;

			for ( std::size_t i = 0; i < points; ++i )
			{
				double radius = 0.0;
				double z = 0.0;
				for ( std::size_t j = 0; j < modes; ++j )
				{
					double const value = basis[ i*modes + j ];
					radius += cR[ j ]*value;
					z += cZ[ j ]*value;
				}

				double flux = 0.0;
				double gradientR = 0.0;
				double gradientZ = 0.0;
				if ( !field.sample( radius, z, flux, gradientR, gradientZ )
				     || !std::isfinite( flux ) || !std::isfinite( gradientR )
				     || !std::isfinite( gradientZ ) )
					return false;

				double const magnitude = std::hypot( gradientR, gradientZ );
				if ( !( magnitude > 0.0 ) )
					return false;

				// THE RESIDUAL IS A DISTANCE IN METRES, not a flux: the linear
				// approximation to how far the node is from its own surface,
				// along the normal. See the header -- a least-squares problem in
				// the flux residual would weight the surfaces by whatever
				// | grad Psi_N | happens to be there.
				double const gap = ( flux - nodes[ i ].normalisedFlux )/magnitude;

				distance[ i ] = gap;
				if ( wantNormals )
				{
					normalR[ i ] = gradientR/magnitude;
					normalZ[ i ] = gradientZ/magnitude;
				}

				double const weighted = rootWeight[ i ]*gap;
				norm += weighted*weighted;
				worst = std::max( worst, std::abs( gap ) );
			}

			norm = std::sqrt( norm );
			return std::isfinite( norm ) && std::isfinite( worst );
		};

		double worst = 0.0;
		double norm = 0.0;
		if ( !evaluate( coefficientR, coefficientZ, true, worst, norm ) )
			throw std::runtime_error(
				"gaugeFreeFit: the field refused a node at the STARTING iterate."
				" That is a statement about the warm start or about the field's"
				" extent, not about the iteration: the linear fit already puts"
				" this node somewhere the field cannot answer" );

		report.initialSurfaceError = worst;
		report.worstExcursion = worst;
		report.initialSpectralWidth = start.spectralWidth();

		double startNorm = 0.0;
		for ( std::size_t j = 0; j < modes; ++j )
			startNorm += coefficientR[ j ]*coefficientR[ j ]
			             + coefficientZ[ j ]*coefficientZ[ j ];
		report.initialCoefficientNorm = std::sqrt( startNorm );

		report.stop = "iteration cap";

		double damping = 0.0;
		bool dampingSet = false;
		int stalled = 0;

		Eigen::MatrixXd matrix;
		Eigen::MatrixXd rhs;
		std::vector<double> projection( unknowns, 0.0 );
		std::vector<double> trialR( modes, 0.0 );
		std::vector<double> trialZ( modes, 0.0 );

		for ( int iteration = 0; iteration < options.maxIterations; ++iteration )
		{
			if ( worst < options.tolerance )
			{
				report.stop = "tolerance";
				report.converged = true;
				break;
			}

			// ---------------------------------------------------------------
			// The Gauss-Newton matrix. One row per node, holding the derivative
			// of that node's normal distance with respect to every coefficient
			// of R and of z:  d( gap )/d( cR_k ) = n_r Z_k,  and likewise in z.
			//
			// | grad Psi_N | is held FIXED across the linearisation, which makes
			// this exactly Newton on the normal displacement and not on the flux
			// residual. It is the geometrically meaningful linearisation and it
			// costs nothing: the second-order term it drops is the curvature of
			// the surface, which the next iteration sees anyway.
			// ---------------------------------------------------------------
			bool const penalised = ( options.gauge == SurfaceGauge::SpectralWidth )
			                       && ( options.spectralWeight > 0.0 );
			std::size_t const rows = penalised ? points + unknowns : points;

			matrix.setZero( static_cast<Eigen::Index>( rows ),
			                static_cast<Eigen::Index>( unknowns ) );
			rhs.setZero( static_cast<Eigen::Index>( rows ), 1 );

			for ( std::size_t i = 0; i < points; ++i )
			{
				Eigen::Index const row = static_cast<Eigen::Index>( i );
				double const scale = rootWeight[ i ];
				for ( std::size_t j = 0; j < modes; ++j )
				{
					double const value = scale*basis[ i*modes + j ];
					matrix( row, static_cast<Eigen::Index>( j ) )
						= normalR[ i ]*value;
					matrix( row, static_cast<Eigen::Index>( modes + j ) )
						= normalZ[ i ]*value;
				}

				rhs( row, 0 ) = -scale*distance[ i ];
			}

			// ---------------------------------------------------------------
			// The spectral-width penalty, as extra ROWS rather than as a
			// modified normal matrix: sqrt( lambda w_k ) ( c_k + delta_k ) = 0,
			// so the step is pulled toward the coefficients the penalty prefers
			// and the whole thing stays one least-squares problem solved by the
			// same QR. Hirshman & Breslau's weight is a power of the POLOIDAL
			// mode number, so m = 0 carries weight zero at any exponent -- the
			// gauge is a reparametrisation of the ANGLE and cannot touch the
			// axisymmetric content of the expansion.
			//
			// The weight is scaled by the largest squared singular value of the
			// previous iterate's matrix so that lambda is dimensionless. On the
			// first iteration there is none, so the penalty rows are built after
			// a scale is known -- which is why this loop computes the row norm
			// first.
			// ---------------------------------------------------------------
			if ( penalised )
			{
				// THE SCALE IS THE SQUARED FROBENIUS NORM OF THE NODE ROWS, so
				// that lambda is dimensionless and comparable against a squared
				// singular value -- which is what the penalty is competing with
				// in the normal matrix. Using the matrix's own row norms rather
				// than its largest singular value avoids a second factorisation
				// per iteration and bounds it from above.
				double const scale =
					matrix.topRows( static_cast<Eigen::Index>( points ) )
						.squaredNorm();

				// AND THE MODE NUMBER IS NORMALISED BY THE DEGREE. Hirshman &
				// Breslau's weight is a bare power of |m|, which at p = 4 and
				// L = 16 spans five orders of magnitude -- so a lambda tuned at
				// one exponent or one degree means something entirely different
				// at another, and a sensitivity sweep in p would be measuring
				// the normalisation instead. Dividing by the degree puts every
				// weight in [ 0, 1 ] and leaves lambda meaning what it says.
				double const top = std::max( start.degree, 1 );

				for ( std::size_t j = 0; j < unknowns; ++j )
				{
					std::size_t const mode = ( j < modes ) ? j : j - modes;
					int const order = ( start.modeList[ mode ].angular < 0 )
						? -start.modeList[ mode ].angular
						: start.modeList[ mode ].angular;
					double const weight = options.spectralWeight*scale
						*std::pow( static_cast<double>( order )/top,
						           options.spectralExponent );
					double const root = std::sqrt( weight );

					Eigen::Index const row =
						static_cast<Eigen::Index>( points + j );
					matrix( row, static_cast<Eigen::Index>( j ) ) = root;
					rhs( row, 0 ) = -root*( ( j < modes )
						? coefficientR[ mode ] : coefficientZ[ mode ] );
				}
			}

			DesignSolve const step = decompose( matrix, rhs );

			Eigen::VectorXd const &singularValues = step.singularValues;
			Eigen::MatrixXd const &rightFactor = step.rightFactor;

			double const largest = singularValues( 0 );
			double const smallest =
				singularValues( static_cast<Eigen::Index>( unknowns ) - 1 );

			if ( !( largest > 0.0 ) )
			{
				report.stop = "step rejected";
				break;
			}

			// The spectrum of the FIRST matrix is the measurement of how rank
			// deficient this problem really is -- see the header, where the
			// answer turned out not to be the expected one.
			if ( iteration == 0 )
			{
				report.columns = unknowns;
				report.largestSingularValue = largest;
				report.smallestSingularValue = smallest;
				for ( Eigen::Index j = 0; j < singularValues.size(); ++j )
				{
					if ( singularValues( j ) < 1.0e-10*largest )
						++report.nullDirections;
					if ( singularValues( j ) < 1.0e-4*largest )
						++report.softDirections;
				}
			}

			// sigma_j ( U^T y )_j, kept in that form because the filter below
			// is sigma/( sigma^2 + mu ) and dividing by ( sigma^2 + mu ) is then
			// the whole of it. It is what the hand-written sweep used to hand
			// back directly, its columns being U_j sigma_j.
			for ( std::size_t j = 0; j < unknowns; ++j )
			{
				Eigen::Index const column = static_cast<Eigen::Index>( j );
				projection[ j ] = singularValues( column )
				                  *step.projection( column, 0 );
			}

			if ( !dampingSet )
			{
				damping = options.damping*largest*largest;
				dampingSet = true;
			}

			bool const trustRegion = ( options.gauge != SurfaceGauge::None );
			double const floor = ( options.gauge == SurfaceGauge::None )
				? 0.0 : options.singularValueFloor*largest;

			bool accepted = false;
			double trialWorst = worst;
			double trialNorm = norm;

			for ( int retry = 0; retry < options.dampingRetries; ++retry )
			{
				// THE FILTER. sigma/( sigma^2 + mu ) applied to U^T y, which in
				// terms of the unnormalised projection above is 1/( sigma^2 + mu ).
				// mu = 0 and floor = 0 is the plain pseudo-inverse -- the control.
				double const shift = trustRegion ? damping : 0.0;

				trialR = coefficientR;
				trialZ = coefficientZ;

				for ( std::size_t j = 0; j < unknowns; ++j )
				{
					// An EXACT zero cannot be inverted by any gauge, so it is
					// skipped even by the control. That is arithmetic and not a
					// regularisation: the control's claim is that it inverts every
					// direction the data determines to any extent at all, and a
					// singular value of zero is not one of those.
					if ( !( singularValues( static_cast<Eigen::Index>( j ) )
					        > floor )
					     || !( singularValues( static_cast<Eigen::Index>( j ) )
					           > 0.0 ) )
						continue;

					Eigen::Index const column = static_cast<Eigen::Index>( j );
					double const filtered = projection[ j ]
						/( singularValues( column )*singularValues( column )
						   + shift );

					for ( std::size_t k = 0; k < modes; ++k )
					{
						trialR[ k ] += rightFactor(
							static_cast<Eigen::Index>( k ), column )*filtered;
						trialZ[ k ] += rightFactor(
							static_cast<Eigen::Index>( modes + k ), column )
							*filtered;
					}
				}

				if ( iteration == 0 && retry == 0 )
				{
					// THE SIZE OF THE FIRST STEP IS THE MEASUREMENT OF THE
					// GAUGE, and it is the number the control exists to
					// produce: an ungauged step inverts a singular value of
					// 1e-06 of the largest and comes back with a coefficient
					// correction orders larger than the coefficients.
					double sum = 0.0;
					for ( std::size_t k = 0; k < modes; ++k )
						sum += ( trialR[ k ] - coefficientR[ k ] )
						       *( trialR[ k ] - coefficientR[ k ] )
						       + ( trialZ[ k ] - coefficientZ[ k ] )
						       *( trialZ[ k ] - coefficientZ[ k ] );
					report.firstStepNorm = std::sqrt( sum );
				}

				bool const usable = evaluate( trialR, trialZ, false, trialWorst,
				                              trialNorm );

				// THE CONTROL TAKES ITS STEP WHATEVER IT DOES, and that is what
				// makes it a control rather than a cripple. Rejecting a step and
				// trying a smaller one IS the trust region, so a "no gauge" run
				// that kept the accept test would be running with a gauge and
				// merely reporting that it stopped. What is wanted is the
				// undamped, unfiltered Gauss-Newton iteration itself: let it
				// take the step the linearised system asks for, and record where
				// it goes.
				if ( !trustRegion )
				{
					accepted = usable;
					if ( !usable )
						++report.rejectedSteps;
					break;
				}

				if ( usable && trialNorm < norm )
				{
					accepted = true;
					break;
				}

				++report.rejectedSteps;
				damping *= 8.0;
			}

			if ( !accepted )
			{
				report.stop = "step rejected";
				break;
			}

			double const gain = ( worst > 0.0 ) ? 1.0 - trialWorst/worst : 0.0;
			report.worstExcursion = std::max( report.worstExcursion, trialWorst );

			coefficientR = trialR;
			coefficientZ = trialZ;
			report.iterations = iteration + 1;

			// The normals at the accepted iterate, for the next linearisation.
			if ( !evaluate( coefficientR, coefficientZ, true, worst, norm ) )
			{
				report.stop = "step rejected";
				break;
			}

			if ( trustRegion )
				damping = std::max( damping/4.0,
				                    1.0e-30*largest*largest );

			// THE STOPPING RULE THAT ACTUALLY FIRES, and it is here because
			// CLAUDE.md's finding about a monotone acceptance test applies
			// directly: a search that only asks for a decrease will creep for
			// ever, buying a per-cent a step. This asks the iteration to be
			// buying something, and says so in the report when it stops.
			stalled = ( gain < options.improvement ) ? stalled + 1 : 0;

			if ( stalled >= options.stallLimit && worst >= options.tolerance )
			{
				report.stop = "no improvement";
				break;
			}
		}

		if ( worst < options.tolerance )
		{
			report.stop = "tolerance";
			report.converged = true;
		}

		SurfaceFit fitted( start.degree, start.option, start.modeList,
		                   coefficientR, coefficientZ );
		fitted.diagnostic.samples = points;
		fitted.diagnostic.smallestSampledRadius = start.diagnostic.smallestSampledRadius;
		fitted.diagnostic.largestSampledRadius = start.diagnostic.largestSampledRadius;

		report.surfaceError = worst;
		report.spectralWidth = fitted.spectralWidth();
		report.damping = ( report.largestSingularValue > 0.0 )
			? damping/( report.largestSingularValue*report.largestSingularValue )
			: 0.0;

		double endNorm = 0.0;
		for ( std::size_t j = 0; j < modes; ++j )
			endNorm += coefficientR[ j ]*coefficientR[ j ]
			           + coefficientZ[ j ]*coefficientZ[ j ];
		report.coefficientNorm = std::sqrt( endNorm );

		// THE SAFEGUARD. A residual column cannot see a folded map, so the
		// determinant of the disc map is swept over the whole fitted annulus and
		// its extremes are reported. A caller that does not check the sign has
		// not checked the fit.
		double smallestJacobian = std::numeric_limits<double>::infinity();
		double largestJacobian = -std::numeric_limits<double>::infinity();

		double innerFlux = std::numeric_limits<double>::infinity();
		double outerFlux = 0.0;
		for ( DiscNode const &node : nodes )
		{
			innerFlux = std::min( innerFlux, node.normalisedFlux );
			outerFlux = std::max( outerFlux, node.normalisedFlux );
		}

		int const radialSamples = 33;
		int const angularSamples = 64;
		double const twoPi = 6.283185307179586476925286766559;

		for ( int i = 0; i < radialSamples; ++i )
		{
			double const fraction = static_cast<double>( i )
			                        /( radialSamples - 1.0 );
			double const flux = innerFlux + ( outerFlux - innerFlux )*fraction;

			for ( int j = 0; j < angularSamples; ++j )
			{
				double const value = fitted.mapJacobian(
					flux, twoPi*static_cast<double>( j )/angularSamples );
				smallestJacobian = std::min( smallestJacobian, value );
				largestJacobian = std::max( largestJacobian, value );
			}
		}

		report.minimumJacobian = smallestJacobian;
		report.maximumJacobian = largestJacobian;

		return fitted;
	}


	namespace
	{
		/// T_k( t ) for k = 0 .. modes-1, by the three-term recurrence. Not the
		/// cos( k acos t ) form: it is exact at the ends where that loses the
		/// last digits, and it costs no special functions.
		void chebyshevBasis( double t, std::size_t modes,
		                     std::vector<double> &out )
		{
			out.assign( modes, 0.0 );
			if ( modes == 0 )
				return;
			out[ 0 ] = 1.0;
			if ( modes > 1 )
				out[ 1 ] = t;
			for ( std::size_t k = 2; k < modes; ++k )
				out[ k ] = 2.0*t*out[ k - 1 ] - out[ k - 2 ];
		}

		/// 1, cos( pi t ), sin( pi t ), cos( 2 pi t ), ... on t in [ -1, 1 ],
		/// which is periodic with the interval as its period. The CONTROL.
		void periodicBasis( double t, std::size_t modes,
		                    std::vector<double> &out )
		{
			out.assign( modes, 0.0 );
			for ( std::size_t k = 0; k < modes; ++k )
			{
				std::size_t const harmonic = ( k + 1 )/2;
				double const angle = M_PI*static_cast<double>( harmonic )*t;
				out[ k ] = ( k % 2 == 1 ) ? std::cos( angle )
				                          : ( k == 0 ? 1.0 : std::sin( angle ) );
			}
		}

		/// The shared least squares, so that the control differs from the
		/// answer in its BASIS and in nothing else -- same decomposition, same
		/// truncation, same distance measure.
		OpenSurfaceFit fitOnBasis(
			std::vector<double> const &arcLength,
			std::vector<double> const &radius, std::vector<double> const &z,
			std::size_t modes,
			void ( *basis )( double, std::size_t, std::vector<double> & ),
			char const *who )
		{
			std::string const where( who );
			std::size_t const n = arcLength.size();

			if ( radius.size() != n || z.size() != n )
				throw std::invalid_argument(
					where + ": the arc length and the two coordinate arrays must "
					"be the same length" );
			if ( modes < 2 )
				throw std::invalid_argument(
					where + ": at least two modes are needed; one is a point" );
			if ( n < modes )
				throw std::invalid_argument(
					where + ": " + std::to_string( n ) + " samples cannot "
					"determine " + std::to_string( modes ) + " coefficients" );
			for ( std::size_t i = 1; i < n; ++i )
				if ( !( arcLength[ i ] > arcLength[ i - 1 ] ) )
					throw std::invalid_argument(
						where + ": the arc length is not strictly ascending at "
						"sample " + std::to_string( i ) + ". A repeated abscissa "
						"is a curve that stopped moving, which is a stalled "
						"trace rather than a surface" );

			double const first = arcLength.front();
			double const total = arcLength.back() - first;
			if ( !( total > 0.0 ) )
				throw std::invalid_argument(
					where + ": the curve has no length to normalise by" );

			Eigen::MatrixXd design( static_cast<Eigen::Index>( n ),
			                        static_cast<Eigen::Index>( modes ) );
			Eigen::MatrixXd rhs( static_cast<Eigen::Index>( n ), 2 );

			std::vector<double> row;
			for ( std::size_t i = 0; i < n; ++i )
			{
				double const t = 2.0*( arcLength[ i ] - first )/total - 1.0;
				basis( t, modes, row );
				for ( std::size_t k = 0; k < modes; ++k )
					design( static_cast<Eigen::Index>( i ),
					        static_cast<Eigen::Index>( k ) ) = row[ k ];
				rhs( static_cast<Eigen::Index>( i ), 0 ) = radius[ i ];
				rhs( static_cast<Eigen::Index>( i ), 1 ) = z[ i ];
			}

			// The least-squares fit of least norm, by a complete orthogonal
			// decomposition: a singular value decomposition's answer at a
			// fraction of its cost, which on a line's own samples was nearly all
			// of an extraction's.
			Eigen::MatrixXd const solution = design.completeOrthogonalDecomposition().solve( rhs );

			OpenSurfaceFit fit;
			fit.length = total;
			fit.radius.resize( modes );
			fit.z.resize( modes );
			for ( std::size_t k = 0; k < modes; ++k )
			{
				fit.radius[ k ] = solution( static_cast<Eigen::Index>( k ), 0 );
				fit.z[ k ] = solution( static_cast<Eigen::Index>( k ), 1 );
			}

			// THE ERROR IS A DISTANCE AT THE SAMPLES, in metres, because that
			// is what a consumer of the geometry cares about and a coefficient
			// residual is not.
			for ( std::size_t i = 0; i < n; ++i )
			{
				double const t = 2.0*( arcLength[ i ] - first )/total - 1.0;
				basis( t, modes, row );
				double fittedR = 0.0, fittedZ = 0.0;
				for ( std::size_t k = 0; k < modes; ++k )
				{
					fittedR += fit.radius[ k ]*row[ k ];
					fittedZ += fit.z[ k ]*row[ k ];
				}
				double const dr = fittedR - radius[ i ];
				double const dz = fittedZ - z[ i ];
				fit.worstDistance = std::max( fit.worstDistance,
				                              std::sqrt( dr*dr + dz*dz ) );
			}
			return fit;
		}

		void evaluateOnBasis(
			OpenSurfaceFit const &fit, double t,
			void ( *basis )( double, std::size_t, std::vector<double> & ),
			double &radius, double &z )
		{
			std::vector<double> row;
			basis( t, fit.radius.size(), row );
			radius = 0.0;
			z = 0.0;
			for ( std::size_t k = 0; k < fit.radius.size(); ++k )
			{
				radius += fit.radius[ k ]*row[ k ];
				z += fit.z[ k ]*row[ k ];
			}
		}
	}

	OpenSurfaceFit fitOpenSurface( std::vector<double> const &arcLength,
	                               std::vector<double> const &radius,
	                               std::vector<double> const &z,
	                               std::size_t modes )
	{
		return fitOnBasis( arcLength, radius, z, modes, chebyshevBasis,
		                   "meq::fitOpenSurface" );
	}

	OpenSurfaceFit fitOpenSurfacePeriodic( std::vector<double> const &arcLength,
	                                       std::vector<double> const &radius,
	                                       std::vector<double> const &z,
	                                       std::size_t modes )
	{
		return fitOnBasis( arcLength, radius, z, modes, periodicBasis,
		                   "meq::fitOpenSurfacePeriodic" );
	}

	void evaluateOpenSurface( OpenSurfaceFit const &fit, double t,
	                          double &radius, double &z )
	{
		evaluateOnBasis( fit, t, chebyshevBasis, radius, z );
	}

	void evaluateOpenSurfacePeriodic( OpenSurfaceFit const &fit, double t,
	                                  double &radius, double &z )
	{
		evaluateOnBasis( fit, t, periodicBasis, radius, z );
	}

}
