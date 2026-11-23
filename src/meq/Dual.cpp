#include "Dual.hpp"

#include <stdexcept>
#include <string>

#include <Eigen/Dense>

namespace meq
{
	void implicitLeastSquares( int rows, int columns, int width, double const *design,
	                           double const *designTangents, double const *data, double const *dataTangents,
	                           double const *coefficients, double *coefficientTangents )
	{
		if ( rows < columns || columns < 1 || width < 1 || design == nullptr || designTangents == nullptr
		     || data == nullptr || dataTangents == nullptr || coefficients == nullptr
		     || coefficientTangents == nullptr )
			throw std::invalid_argument( "meq::implicitLeastSquares: a fit of " + std::to_string( rows )
			                             + " rows in " + std::to_string( columns ) + " columns along "
			                             + std::to_string( width ) + " directions, with every array given and "
			                             "as many rows as columns at least, and the sizes to agree" );
		using Matrix = Eigen::Matrix< double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor >;
		Eigen::Map< Matrix const > const a( design, rows, columns );
		Eigen::Map< Eigen::VectorXd const > const y( data, rows );
		Eigen::Map< Eigen::VectorXd const > const c( coefficients, columns );
		Eigen::ColPivHouseholderQR< Eigen::MatrixXd > const qr( a );
		if ( qr.rank() < columns )
			throw std::invalid_argument( "meq::implicitLeastSquares: the design has rank "
			                             + std::to_string( qr.rank() ) + " in " + std::to_string( columns )
			                             + " columns, so the fit has no unique derivative" );
		// A^T A = P R^T R P^T, R the leading columns-by-columns block.
		auto const r = qr.matrixR().topLeftCorner( columns, columns ).template triangularView< Eigen::Upper >();
		Eigen::VectorXd const residual = y - a*c;
		std::size_t const entries = static_cast< std::size_t >( rows )*static_cast< std::size_t >( columns );
		for ( int k = 0; k < width; ++k )
		{
			Eigen::Map< Matrix const > const da( designTangents + k*entries, rows, columns );
			Eigen::Map< Eigen::VectorXd const > const dy( dataTangents + static_cast< std::size_t >( k )*rows, rows );
			// A^T A dc = dA^T r + A^T ( dy - dA c ).
			Eigen::VectorXd const rhs = da.transpose()*residual + a.transpose()*( dy - da*c );
			Eigen::VectorXd const permuted = qr.colsPermutation().transpose()*rhs;
			Eigen::VectorXd const z = r.transpose().solve( permuted );
			Eigen::VectorXd const w = r.solve( z );
			Eigen::Map< Eigen::VectorXd >( coefficientTangents + static_cast< std::size_t >( k )*columns, columns )
				= qr.colsPermutation()*w;
		}
	}
}
