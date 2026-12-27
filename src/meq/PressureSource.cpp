#include "PressureSource.hpp"

#include <algorithm>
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
		jumpList = function->jumps();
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

	PressureAtField PressureSource::atField( double radius, double z, double psi, double field ) const
	{
		double const perPsi = 1.0/( boundaryValue - axisValue );
		PressureSlopes slopes;
		PressureValue const p = function->withSlopes( ( psi - axisValue )*perPsi, radius, z, field, slopes );
		PressureAtField out;
		double const perField = permeability/field, scale = permeability*radius*radius*perPsi;
		out.tension = 1.0 - perField*p.byField;
		out.tensionByRadius = -perField*slopes.fieldRadius;
		out.tensionByZ = -perField*slopes.fieldZ;
		out.tensionByField = -perField*( p.fieldField - p.byField/field );
		out.source = scale*p.byPsi;
		out.sourceByRadius = scale*( slopes.psiRadius + 2.0*p.byPsi/radius );
		out.sourceByZ = scale*slopes.psiZ;
		out.sourceByField = scale*p.psiField;
		return out;
	}

	PressureAtField PressureSource::meanAtField( double radius, double z, double psi, double field ) const
	{
		// A node computed on a face misses it by round-off, far inside the one;
		// the sides are read clear of that, their own slopes' change over it
		// nothing.
		constexpr double onIt = 1.0e-11, clear = 1.0e-10;
		double const span = boundaryValue - axisValue, label = ( psi - axisValue )/span;
		auto const near = std::lower_bound( jumpList.begin(), jumpList.end(), label - onIt );
		if ( near == jumpList.end() || *near > label + onIt )
			return atField( radius, z, psi, field );
		PressureAtField out = atField( radius, z, axisValue + ( *near - clear )*span, field );
		PressureAtField const above = atField( radius, z, axisValue + ( *near + clear )*span, field );
		for ( double PressureAtField::*const one : { &PressureAtField::tension, &PressureAtField::tensionByRadius,
		                                             &PressureAtField::tensionByZ, &PressureAtField::tensionByField,
		                                             &PressureAtField::source, &PressureAtField::sourceByRadius,
		                                             &PressureAtField::sourceByZ, &PressureAtField::sourceByField } )
			out.*one = 0.5*( out.*one + above.*one );
		return out;
	}

	FieldAtFlux PressureSource::fieldAtFlux( double radius, double z, double psi, double flux ) const
	{
		double const perPsi = 1.0/( boundaryValue - axisValue ), label = ( psi - axisValue )*perPsi;
		FieldStrength const strength = function->fieldStrength( label, radius, z, flux, permeability );
		FieldAtFlux out;
		out.field = strength.field;
		out.byFlux = strength.byFlux;
		out.byPsi = strength.byPsi*perPsi;
		out.found = strength.found;
		if ( !strength.found )
			return out;
		// |q| = B - mu0 P_B at fixed |q|: s dB = mu0 dP_B.
		PressureSlopes slopes;
		function->withSlopes( label, radius, z, strength.field, slopes );
		out.byRadius = permeability*slopes.fieldRadius/strength.stiffness;
		out.byZ = permeability*slopes.fieldZ/strength.stiffness;
		return out;
	}

	PoloidalVector PressureSource::fieldOf( double radius, double z, double psi, double psiByR, double psiByZ,
	                                        PoloidalVector const &flux ) const
	{
		double const q = std::hypot( flux.r, flux.z );
		FieldAtFlux const at = fieldAtFlux( radius, z, psi, q );
		if ( !at.found )
			throw std::runtime_error( "meq::PressureSource::fieldOf: no B gives | q | = " + std::to_string( q ) + " T at ( "
			                          + std::to_string( radius ) + ", " + std::to_string( z ) + " ): the pressure is past its "
			                          "mirror limit there" );
		double const weight = at.field/q;
		double const alongR = ( flux.r*flux.rByR + flux.z*flux.zByR )/q, alongZ = ( flux.r*flux.rByZ + flux.z*flux.zByZ )/q;
		double const weightR = ( at.byFlux*alongR + at.byPsi*psiByR + at.byRadius - weight*alongR )/q;
		double const weightZ = ( at.byFlux*alongZ + at.byPsi*psiByZ + at.byZ - weight*alongZ )/q;
		PoloidalVector out;
		out.r = weight*flux.r;
		out.z = weight*flux.z;
		out.rByR = weight*flux.rByR + flux.r*weightR;
		out.rByZ = weight*flux.rByZ + flux.r*weightZ;
		out.zByR = weight*flux.zByR + flux.z*weightR;
		out.zByZ = weight*flux.zByZ + flux.z*weightZ;
		return out;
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
