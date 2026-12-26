#include "PressureSource.hpp"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace meq
{
	PressureSource::PressureSource( std::shared_ptr<PressureFunction const> pressure, double psiAxis, double psiBoundary,
	                                double mu0 )
		: function( std::move( pressure ) ), permeability( mu0 )
	{
		if ( !function )
			throw std::invalid_argument( "meq::PressureSource: the pressure function must not be null" );
		if ( !( std::isfinite( permeability ) && permeability > 0.0 ) )
			throw std::invalid_argument( "meq::PressureSource: mu0 must be finite and positive" );
		PressureSource::setNormalisation( psiAxis, psiBoundary );
	}

	PressurePoint PressureSource::evaluate( double radius, double z, double psi, double flux ) const
	{
		if ( insidePlasma( radius, z, psi ) )
			return evaluateInside( radius, z, psi, flux );
		PressurePoint out;
		out.field = flux;
		return out;
	}

	PressurePoint PressureSource::evaluateInside( double radius, double z, double psi, double flux ) const
	{
		double const perPsi = 1.0/( boundaryValue - axisValue );
		double const label = ( psi - axisValue )*perPsi;
		double const byAxis = -( 1.0 - label )*perPsi;
		double const byBoundary = -label*perPsi;
		FieldStrength const strength = function->fieldStrength( label, radius, z, flux, permeability );

		PressurePoint out;
		out.plasma = true;
		out.found = strength.found;
		PressureValue const &pressure = strength.pressure;
		out.tabulated = pressure.inside;
		out.field = strength.field;
		// B's own slopes at fixed |q|, both zero where it is held.
		double const fieldByFlux = strength.byFlux;
		double const fieldByLabel = strength.byPsi;
		if ( !strength.found )
		{
			double const least = strength.field - permeability*pressure.byField;
			if ( least > 0.0 )
				out.weight = strength.field/least;
		}
		else if ( flux > 0.0 )
		{
			out.weight = strength.field/flux;
			out.weightByFlux = ( fieldByFlux - out.weight )/flux;
			double const byLabel = fieldByLabel/flux;
			out.weightByPsi = byLabel*perPsi;
			out.weightByAxis = byLabel*byAxis;
			out.weightByBoundary = byLabel*byBoundary;
		}

		double const scale = permeability*radius*radius*perPsi;
		double const curvature = pressure.psiPsi + pressure.psiField*fieldByLabel;
		out.source = scale*pressure.byPsi;
		out.sourceByFlux = scale*pressure.psiField*fieldByFlux;
		out.sourceByPsi = scale*curvature*perPsi;
		// The labels move psi_N, and the span under dP/dpsi.
		out.sourceByAxis = scale*( curvature*byAxis + pressure.byPsi*perPsi );
		out.sourceByBoundary = scale*( curvature*byBoundary - pressure.byPsi*perPsi );
		return out;
	}

	double PressureSource::deltaAtField( double radius, double z, double psi, double field ) const
	{
		if ( !insidePlasma( radius, z, psi ) || !( field > 0.0 ) )
			return 0.0;
		double const label = ( psi - axisValue )/( boundaryValue - axisValue );
		double const delta = permeability*function->at( label, radius, z, field ).byField/field;
		return delta < 1.0 ? delta : 0.0;
	}

	double PressureSource::f( double, double, double ) const
	{
		throw std::logic_error( "meq::PressureSource::f: F = mu0 R^2 dP/dpsi reads B, which ( R, z, psi ) does not "
		                        "give; evaluate() takes |q|" );
	}

	double PressureSource::dFdPsi( double, double, double ) const
	{
		throw std::logic_error( "meq::PressureSource::dFdPsi: F = mu0 R^2 dP/dpsi reads B, which ( R, z, psi ) does "
		                        "not give; evaluate() takes |q|" );
	}

	PressureSource const *PressureSource::pressureSource() const
	{
		return this;
	}

	bool PressureSource::admitsCutEdge() const
	{
		return true;
	}

	void PressureSource::setNormalisation( double psiAxis, double psiBoundary )
	{
		if ( !std::isfinite( psiAxis ) || !std::isfinite( psiBoundary ) || psiAxis == psiBoundary )
			throw std::invalid_argument( "meq::PressureSource::setNormalisation: the labels must be finite and must differ" );
		axisValue = psiAxis;
		boundaryValue = psiBoundary;
	}

	double PressureSource::normalisation() const
	{
		return axisValue;
	}

	double PressureSource::boundaryNormalisation() const
	{
		return boundaryValue;
	}

	void PressureSource::setCurrentScale( double scale )
	{
		if ( scale != 1.0 )
			throw std::logic_error( "meq::PressureSource::setCurrentScale: the pressure function is what is given, so "
			                        "the current is an answer and has no scale to be prescribed through" );
	}

	PressureFunction const &PressureSource::pressure() const
	{
		return *function;
	}

	double PressureSource::mu0() const
	{
		return permeability;
	}
}
