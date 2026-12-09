#include "Source.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace meq
{

	void appendTableDerivatives( Profile const &profile, double argument,
	                             double dFdValue, double dFdSlope,
	                             std::vector<SplineProfile const *> const &tables,
	                             std::vector<TableDerivative> &out,
	                             TableWeights &scratch )
	{
		if ( dFdValue == 0.0 && dFdSlope == 0.0 )
			return;
		for ( std::size_t t = 0; t < tables.size(); ++t )
		{
			scratch.clear();
			profile.tableWeights( argument, *tables[ t ], dFdValue, dFdSlope, scratch );
			for ( std::size_t i = 0; i < scratch.size(); ++i )
			{
				TableWeight const &weight = scratch[ i ];
				out.push_back( TableDerivative{ t, weight.entry, weight.value + weight.slope } );
			}
		}
	}

	void appendTableDerivatives( Profile const &profile, double argument,
	                             double dFdValue, double dFdSlope, double dFdCurvature,
	                             std::vector<SplineProfile const *> const &tables,
	                             std::vector<TableDerivative> &out,
	                             TableWeights &scratch )
	{
		appendTableDerivatives( profile, argument, dFdValue, dFdSlope, tables, out, scratch );
		if ( dFdCurvature == 0.0 )
			return;
		for ( std::size_t t = 0; t < tables.size(); ++t )
		{
			scratch.clear();
			curvatureLevelWeights( profile, argument, *tables[ t ], dFdCurvature, scratch );
			for ( std::size_t i = 0; i < scratch.size(); ++i )
			{
				TableWeight const &weight = scratch[ i ];
				out.push_back( TableDerivative{ t, weight.entry, weight.value + weight.slope } );
			}
		}
	}

	MHDSource::MHDSource( std::shared_ptr<Profile const> pPrime, std::shared_ptr<Profile const> ggPrime, double mu0 )
		: pPrimeProfile( std::move( pPrime ) ), ggPrimeProfile( std::move( ggPrime ) ), permeability( mu0 )
	{
		if ( !pPrimeProfile )
			throw std::invalid_argument( "meq::MHDSource: the dp/dpsi profile must not be null" );
		if ( !ggPrimeProfile )
			throw std::invalid_argument( "meq::MHDSource: the g dg/dpsi profile must not be null" );
		if ( !std::isfinite( permeability ) )
			throw std::invalid_argument( "meq::MHDSource: mu0 must be finite" );
	}

	double MHDSource::f( double radius, double, double psi ) const
	{
		return permeability*radius*radius*( *pPrimeProfile )( psi ) + ( *ggPrimeProfile )( psi );
	}

	double MHDSource::dFdPsi( double radius, double, double psi ) const
	{
		return permeability*radius*radius*pPrimeProfile->prime( psi ) + ggPrimeProfile->prime( psi );
	}

	bool MHDSource::d2FdPsi2( double radius, double, double psi, double &out ) const
	{
		out = permeability*radius*radius*pPrimeProfile->doublePrime( psi ) + ggPrimeProfile->doublePrime( psi );
		return true;
	}

	bool MHDSource::tableDerivativesOfDFdPsi( double radius, double, double psi,
	                                          std::vector<SplineProfile const *> const &tables,
	                                          std::vector<TableDerivative> &out ) const
	{
		// dFdPsi() reads each profile through its slope alone.
		out.clear();
		TableWeights scratch;
		appendTableDerivatives( *pPrimeProfile, psi, 0.0, permeability*radius*radius, tables, out, scratch );
		appendTableDerivatives( *ggPrimeProfile, psi, 0.0, 1.0, tables, out, scratch );
		return true;
	}

	bool MHDSource::tableDerivatives( double radius, double, double psi,
	                                  std::vector<SplineProfile const *> const &tables,
	                                  std::vector<TableDerivative> &out ) const
	{
		out.clear();
		TableWeights scratch;
		appendTableDerivatives( *pPrimeProfile, psi, permeability*radius*radius, 0.0,
		                        tables, out, scratch );
		appendTableDerivatives( *ggPrimeProfile, psi, 1.0, 0.0, tables, out, scratch );
		return true;
	}

	void MHDSource::profileTables( std::vector<SplineProfile const *> &out ) const
	{
		pPrimeProfile->tables( out );
		ggPrimeProfile->tables( out );
	}

	void MHDSource::tableReach( double psiLow, double psiHigh, TableReach &out ) const
	{
		pPrimeProfile->tableReach( psiLow, psiHigh, out );
		ggPrimeProfile->tableReach( psiLow, psiHigh, out );
	}

	Profile const & MHDSource::pPrime() const
	{
		return *pPrimeProfile;
	}

	Profile const & MHDSource::ggPrime() const
	{
		return *ggPrimeProfile;
	}

	double MHDSource::mu0() const
	{
		return permeability;
	}

	void NormalisedSource::setPlasmaSupportShape( PlasmaSupportShape shape,
	                                              double axialEdge )
	{
		// Every case returns, and a value no case names is refused rather than
		// left to keep whichever shape was there before.
		switch ( shape )
		{
			case PlasmaSupportShape::OneSided:
				supportShape = shape;
				axialEdgeValue = std::numeric_limits<double>::infinity();
				return;

			case PlasmaSupportShape::Box:
				// Validated BEFORE anything is written, so a refused edge leaves
				// the source exactly as it was rather than half-boxed.
				if ( !std::isfinite( axialEdge ) || !( axialEdge > 0.0 ) )
					throw std::invalid_argument(
						"meq::NormalisedSource::setPlasmaSupportShape: a Box "
						"support needs a finite, positive axial edge |z| <= "
						"z_edge. An infinite one would be a mirror support "
						"with no axial bound, which is the flux-only mask "
						"M-168 measured enrolling the expander as plasma" );
				supportShape = shape;
				axialEdgeValue = axialEdge;
				// A box IS a confinement; see the declaration for why asking
				// for one switches the support on rather than waiting for a
				// second call.
				confinedToPlasma = true;
				return;
		}

		throw std::invalid_argument(
			"meq::NormalisedSource::setPlasmaSupportShape: unknown support shape" );
	}

	double NormalisedSource::fInsidePlasma( double radius, double z, double psi ) const
	{
		(void)radius; (void)z; (void)psi;
		throw std::logic_error(
			"meq::NormalisedSource::fInsidePlasma: this source does not admit the "
			"cut rule at the plasma edge (admitsCutEdge() is false)" );
	}

	double NormalisedSource::dFdPsiInsidePlasma( double radius, double z, double psi ) const
	{
		(void)radius; (void)z; (void)psi;
		throw std::logic_error(
			"meq::NormalisedSource::dFdPsiInsidePlasma: this source does not admit "
			"the cut rule at the plasma edge (admitsCutEdge() is false)" );
	}

	void NormalisedSource::fInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR,
	                                            double &dFdZ ) const
	{
		(void)radius; (void)z; (void)psi; (void)dFdR; (void)dFdZ;
		throw std::logic_error(
			"meq::NormalisedSource::fInsidePlasmaSlopes: this source does not admit the cut rule at the "
			"plasma edge (admitsCutEdge() is false)" );
	}

	void NormalisedSource::normalisationDerivativesInsidePlasma( double radius, double z, double psi,
	                                                            double &dFdAxis, double &dFdBoundary ) const
	{
		(void)radius; (void)z; (void)psi; (void)dFdAxis; (void)dFdBoundary;
		throw std::logic_error(
			"meq::NormalisedSource::normalisationDerivativesInsidePlasma: this source does "
			"not admit the cut rule at the plasma edge (admitsCutEdge() is false)" );
	}

	NormalisedMHDSource::NormalisedMHDSource( std::shared_ptr<Profile const> pPrime,
	                                          std::shared_ptr<Profile const> ggPrime,
	                                          double psiAxis, double mu0 )
		: pPrimeProfile( std::move( pPrime ) ), ggPrimeProfile( std::move( ggPrime ) ),
		  psiAxisValue( 1.0 ), permeability( mu0 )
	{
		if ( !pPrimeProfile )
			throw std::invalid_argument( "meq::NormalisedMHDSource: the dp/dPsi profile must not be null" );
		if ( !ggPrimeProfile )
			throw std::invalid_argument( "meq::NormalisedMHDSource: the g dg/dPsi profile must not be null" );
		if ( !std::isfinite( permeability ) )
			throw std::invalid_argument( "meq::NormalisedMHDSource: mu0 must be finite" );
		setNormalisation( psiAxis );
	}

	void NormalisedMHDSource::setNormalisation( double psiAxis, double psiBoundary )
	{
		// Loudly rather than by returning infinities. A solver whose iterate has
		// collapsed the SPAN has left the branch, and the degenerate fixed point
		// where psi and the span shrink together is exactly the failure this
		// class exists to make impossible -- so it has to be a throw and not a
		// floor.
		//
		// THE TEST IS ON THE SPAN AND NOT ON psi_ax, which is the generalisation
		// FB-3 needs: with psi_bnd = 0 the two coincide, and with psi_bnd set
		// they do not. psi_ax = 0 is perfectly admissible once the boundary flux
		// is non-zero -- it is psi_ax = psi_bnd that is not.
		if ( !std::isfinite( psiAxis ) || !std::isfinite( psiBoundary )
		     || psiAxis == psiBoundary )
			throw std::invalid_argument( "meq::NormalisedMHDSource::setNormalisation: psi_ax and psi_bnd must be finite and must differ" );
		psiAxisValue = psiAxis;
		psiBoundaryValue = psiBoundary;
	}

	double NormalisedMHDSource::boundaryNormalisation() const
	{
		return psiBoundaryValue;
	}

	double NormalisedMHDSource::normalisation() const
	{
		return psiAxisValue;
	}

	double NormalisedMHDSource::f( double radius, double z, double psi ) const
	{
		// Psi = ( psi - psi_bnd )/span, and the profiles are differentiated with
		// respect to Psi, so F carries one factor of 1/span. With psi_bnd = 0
		// the span IS psi_ax and this is the expression it always was.
		// OUTSIDE THE PLASMA THERE IS NO SOURCE, and that is the whole of the
		// moving support: nothing here knows where the boundary is, and the
		// boundary is not an input -- it is wherever psi currently puts it. Off
		// unless setPlasmaSupport() asked for it, and then this is one
		// comparison. See NormalisedSource::setPlasmaSupport.
		if ( !insidePlasma( radius, z, psi ) )
			return 0.0;

		return NormalisedMHDSource::fInsidePlasma( radius, z, psi );
	}

	bool NormalisedMHDSource::admitsCutEdge() const
	{
		return true;
	}

	double NormalisedMHDSource::fInsidePlasma( double radius, double z, double psi ) const
	{
		(void)z;
		double const span = psiAxisValue - psiBoundaryValue;
		double const psiN = ( psi - psiBoundaryValue )/span;
		return currentScale()
		       *( permeability*radius*radius*( *pPrimeProfile )( psiN ) + ( *ggPrimeProfile )( psiN ) )
		       /span;
	}

	void NormalisedMHDSource::fInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR,
	                                               double &dFdZ ) const
	{
		(void)z;
		double const span = psiAxisValue - psiBoundaryValue;
		double const psiN = ( psi - psiBoundaryValue )/span;
		dFdR = currentScale()*2.0*permeability*radius*( *pPrimeProfile )( psiN )/span;
		dFdZ = 0.0;
	}

	double NormalisedMHDSource::dFdPsi( double radius, double z, double psi ) const
	{
		// Two factors of 1/span, not one: the profiles are differentiated with
		// respect to Psi and the argument carries a further 1/span. Dropping the
		// second is the classic error here, and it does not move the converged
		// answer -- only the convergence to it.
		// The derivative of a source that is identically zero out here is zero.
		// NOT the one-sided limit from inside: at the edge itself dF/dpsi picks
		// up a surface term F delta( Psi ), which this interface structurally
		// cannot carry -- and which VANISHES exactly when the profiles vanish
		// at the edge, which setPlasmaSupport() documents as its precondition
		// and CLAUDE.md measures the cost of violating.
		if ( !insidePlasma( radius, z, psi ) )
			return 0.0;

		return NormalisedMHDSource::dFdPsiInsidePlasma( radius, z, psi );
	}

	double NormalisedMHDSource::dFdPsiInsidePlasma( double radius, double z, double psi ) const
	{
		(void)z;
		double const span = psiAxisValue - psiBoundaryValue;
		double const psiN = ( psi - psiBoundaryValue )/span;
		return currentScale()
		       *( permeability*radius*radius*pPrimeProfile->prime( psiN ) + ggPrimeProfile->prime( psiN ) )
		       /( span*span );
	}

	bool NormalisedMHDSource::d2FdPsi2( double radius, double z, double psi, double &out ) const
	{
		if ( !insidePlasma( radius, z, psi ) )
		{
			out = 0.0;
			return true;
		}
		return NormalisedMHDSource::d2FdPsi2InsidePlasma( radius, z, psi, out );
	}

	bool NormalisedMHDSource::dFdPsiInsidePlasmaSlopes( double radius, double, double psi, double &dR,
	                                                    double &dZ ) const
	{
		// dFdPsiInsidePlasma()'s expression in R: only mu0 R^2 p' reads it.
		double const span = psiAxisValue - psiBoundaryValue;
		double const psiN = ( psi - psiBoundaryValue )/span;
		dR = currentScale()*2.0*permeability*radius*pPrimeProfile->prime( psiN )/( span*span );
		dZ = 0.0;
		return true;
	}

	bool NormalisedMHDSource::d2FdPsi2InsidePlasma( double radius, double, double psi, double &out ) const
	{
		// dFdPsiInsidePlasma()'s expression once more in psi: a third factor
		// of 1/span.
		double const span = psiAxisValue - psiBoundaryValue;
		double const psiN = ( psi - psiBoundaryValue )/span;
		out = currentScale()
		      *( permeability*radius*radius*pPrimeProfile->doublePrime( psiN ) + ggPrimeProfile->doublePrime( psiN ) )
		      /( span*span*span );
		return true;
	}

	double NormalisedMHDSource::ggPrimeDerivative( double radius, double z, double psi,
	                                               Profile const &direction ) const
	{
		if ( !insidePlasma( radius, z, psi ) )
			return 0.0;
		return ggPrimeDerivativeInsidePlasma( radius, z, psi, direction );
	}

	double NormalisedMHDSource::ggPrimeDerivativeInsidePlasma( double radius, double z, double psi,
	                                                           Profile const &direction ) const
	{
		(void)radius;
		(void)z;
		double const span = psiAxisValue - psiBoundaryValue;
		return currentScale()*direction( ( psi - psiBoundaryValue )/span )/span;
	}

	double NormalisedMHDSource::ggPrimeDerivativeOfDFdPsi( double radius, double z, double psi,
	                                                       Profile const &direction ) const
	{
		if ( !insidePlasma( radius, z, psi ) )
			return 0.0;
		return ggPrimeDerivativeOfDFdPsiInsidePlasma( radius, z, psi, direction );
	}

	double NormalisedMHDSource::ggPrimeDerivativeOfDFdPsiInsidePlasma( double radius, double z, double psi,
	                                                                   Profile const &direction ) const
	{
		(void)radius;
		(void)z;
		double const span = psiAxisValue - psiBoundaryValue;
		return currentScale()*direction.prime( ( psi - psiBoundaryValue )/span )/( span*span );
	}

	bool NormalisedMHDSource::normalisationDerivatives( double radius, double z,
	                                                    double psi,
	                                                    double &dFdAxis,
	                                                    double &dFdBoundary ) const
	{
		// Outside the plasma F is identically zero however the normalisation
		// moves, so both derivatives are too. This is the branch that makes an
		// analytic column better than a differenced one rather than merely
		// cheaper: a difference perturbs the normalisation, which MOVES THE
		// EDGE, and then straddles it.
		if ( !insidePlasma( radius, z, psi ) )
		{
			dFdAxis = 0.0;
			dFdBoundary = 0.0;
			return true;
		}
		NormalisedMHDSource::normalisationDerivativesInsidePlasma( radius, z, psi, dFdAxis, dFdBoundary );
		return true;
	}

	void NormalisedMHDSource::normalisationDerivativesInsidePlasma( double radius, double z, double psi,
	                                                                double &dFdAxis, double &dFdBoundary ) const
	{
		(void)z;
		double const span = psiAxisValue - psiBoundaryValue;
		double const psiN = ( psi - psiBoundaryValue )/span;

		// g( Psi ) is exactly what f() assembles before dividing by the span,
		// and g'( Psi ) is one Profile::prime() of each stored profile -- the
		// SECOND derivative of p and of gg, which is the level meq::Profile
		// already carries because the rotating source needed it.
		double const g = permeability*radius*radius*( *pPrimeProfile )( psiN )
		                 + ( *ggPrimeProfile )( psiN );
		double const gPrime = permeability*radius*radius*pPrimeProfile->prime( psiN )
		                      + ggPrimeProfile->prime( psiN );

		// F = g( Psi )/span with dPsi/dpsi_ax = -Psi/span, dspan/dpsi_ax = +1,
		// dPsi/dpsi_bnd = ( Psi - 1 )/span, dspan/dpsi_bnd = -1.
		// The scale multiplies F, so it multiplies both derivatives too.
		dFdAxis = -currentScale()*( gPrime*psiN + g )/( span*span );
		dFdBoundary = currentScale()*( gPrime*( psiN - 1.0 ) + g )/( span*span );
	}

	bool NormalisedMHDSource::normalisationDerivativesOfDFdPsi( double radius, double z, double psi,
	                                                            double &dAxis, double &dBoundary ) const
	{
		if ( !insidePlasma( radius, z, psi ) )
		{
			dAxis = 0.0;
			dBoundary = 0.0;
			return true;
		}
		return NormalisedMHDSource::normalisationDerivativesOfDFdPsiInsidePlasma( radius, z, psi, dAxis, dBoundary );
	}

	bool NormalisedMHDSource::normalisationDerivativesOfDFdPsiInsidePlasma( double radius, double, double psi,
	                                                                        double &dAxis, double &dBoundary ) const
	{
		/*
		 * normalisationDerivativesInsidePlasma()'s algebra one level up:
		 * dF/dpsi = S g'( Psi )/span^2, with dPsi/dpsi_ax = -Psi/span,
		 * dspan/dpsi_ax = +1, dPsi/dpsi_bnd = ( Psi - 1 )/span and
		 * dspan/dpsi_bnd = -1, so each label takes g'' through the argument
		 * and 2 g' through the span squared.
		 */
		double const span = psiAxisValue - psiBoundaryValue;
		double const psiN = ( psi - psiBoundaryValue )/span;
		// Each table read once, by Profile::valueAndDerivatives(): its slope
		// and curvature the separate calls' to the bit, and this already
		// reads doublePrime(), which is all the default adds to.
		double pValue = 0.0, pSlope = 0.0, pCurvature = 0.0;
		double ggValue = 0.0, ggSlope = 0.0, ggCurvature = 0.0;
		pPrimeProfile->valueAndDerivatives( psiN, pValue, pSlope, pCurvature );
		ggPrimeProfile->valueAndDerivatives( psiN, ggValue, ggSlope, ggCurvature );
		double const gPrime = permeability*radius*radius*pSlope + ggSlope;
		double const gDouble = permeability*radius*radius*pCurvature + ggCurvature;
		double const cube = span*span*span;
		dAxis = -currentScale()*( gDouble*psiN + 2.0*gPrime )/cube;
		dBoundary = currentScale()*( gDouble*( psiN - 1.0 ) + 2.0*gPrime )/cube;
		return true;
	}

	bool NormalisedMHDSource::tableDerivatives( double radius, double z, double psi,
	                                            std::vector<SplineProfile const *> const &tables,
	                                            std::vector<TableDerivative> &out ) const
	{
		out.clear();
		if ( !insidePlasma( radius, z, psi ) )
			return true;
		return tableDerivativesInsidePlasma( radius, z, psi, tables, out );
	}

	bool NormalisedMHDSource::tableDerivativesInsidePlasma( double radius, double, double psi,
	                                                        std::vector<SplineProfile const *> const &tables,
	                                                        std::vector<TableDerivative> &out ) const
	{
		out.clear();

		// f()'s own expression, read as a linear function of the two profile
		// values: neither slope enters F.
		double const span = psiAxisValue - psiBoundaryValue;
		double const psiN = ( psi - psiBoundaryValue )/span;
		double const scale = currentScale()/span;
		TableWeights scratch;
		appendTableDerivatives( *pPrimeProfile, psiN, scale*permeability*radius*radius, 0.0,
		                        tables, out, scratch );
		appendTableDerivatives( *ggPrimeProfile, psiN, scale, 0.0, tables, out, scratch );
		return true;
	}

	bool NormalisedMHDSource::tableDerivativesOfDFdPsi( double radius, double z, double psi,
	                                                    std::vector<SplineProfile const *> const &tables,
	                                                    std::vector<TableDerivative> &out ) const
	{
		out.clear();
		if ( !insidePlasma( radius, z, psi ) )
			return true;
		return tableDerivativesOfDFdPsiInsidePlasma( radius, z, psi, tables, out );
	}

	bool NormalisedMHDSource::tableDerivativesOfDFdPsiInsidePlasma( double radius, double, double psi,
	                                                                std::vector<SplineProfile const *> const &tables,
	                                                                std::vector<TableDerivative> &out ) const
	{
		out.clear();

		// dFdPsiInsidePlasma()'s expression, linear in the two profiles'
		// slopes and in nothing else of theirs: the weights' slope level.
		double const span = psiAxisValue - psiBoundaryValue;
		double const psiN = ( psi - psiBoundaryValue )/span;
		double const scale = currentScale()/( span*span );
		TableWeights scratch;
		appendTableDerivatives( *pPrimeProfile, psiN, 0.0, scale*permeability*radius*radius,
		                        tables, out, scratch );
		appendTableDerivatives( *ggPrimeProfile, psiN, 0.0, scale, tables, out, scratch );
		return true;
	}

	void NormalisedMHDSource::profileTables( std::vector<SplineProfile const *> &out ) const
	{
		pPrimeProfile->tables( out );
		ggPrimeProfile->tables( out );
	}

	void NormalisedMHDSource::tableReach( double psiLow, double psiHigh, TableReach &out ) const
	{
		double const span = psiAxisValue - psiBoundaryValue;
		double const a = ( psiLow - psiBoundaryValue )/span;
		double const b = ( psiHigh - psiBoundaryValue )/span;
		pPrimeProfile->tableReach( std::min( a, b ), std::max( a, b ), out );
		ggPrimeProfile->tableReach( std::min( a, b ), std::max( a, b ), out );
	}

	Profile const & NormalisedMHDSource::pPrime() const
	{
		return *pPrimeProfile;
	}

	Profile const & NormalisedMHDSource::ggPrime() const
	{
		return *ggPrimeProfile;
	}

	double NormalisedMHDSource::mu0() const
	{
		return permeability;
	}
	
	void NormalisedMHDSource::setGGPrime( std::shared_ptr<Profile const> ggPrime )
	{
		if ( !ggPrime )
			throw std::invalid_argument(
				"meq::NormalisedMHDSource::setGGPrime: no profile. A null g dg/"
				"dPsi is not a vacuum -- it is a source that cannot be "
				"evaluated" );
		ggPrimeProfile = std::move( ggPrime );
	}

	SolovievSource::SolovievSource( double a )
		: aValue( a )
	{
		if ( !std::isfinite( a ) )
			throw std::invalid_argument( "meq::SolovievSource: A must be finite" );
	}

	double SolovievSource::f( double radius, double, double ) const
	{
		return -( ( 1.0 - aValue )*radius*radius + aValue );
	}

	double SolovievSource::dFdPsi( double, double, double ) const
	{
		return 0.0;
	}

	bool SolovievSource::d2FdPsi2( double, double, double, double &out ) const
	{
		out = 0.0;
		return true;
	}

	double SolovievSource::a() const
	{
		return aValue;
	}

	double SolovievSource::c() const
	{
		return 1.0 - aValue;
	}

}
