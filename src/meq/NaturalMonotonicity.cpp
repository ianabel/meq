#include "NaturalMonotonicity.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace meq
{
	void validateMonotonicityControl( MonotonicityControl const &control )
	{
		auto refuse = [ & ]( char const *field, double value, char const *range )
		{
			throw std::invalid_argument( std::string( "meq::MonotonicityControl::" ) + field + " is "
			                             + std::to_string( value ) + ", outside " + range );
		};
		if ( !( control.restriction >= 0.0 && control.restriction < 1.0 ) )
			refuse( "restriction", control.restriction, "[ 0, 1 )" );
		if ( !( control.minimumDamping > 0.0 && control.minimumDamping <= 1.0 ) )
			refuse( "minimumDamping", control.minimumDamping, "( 0, 1 ]" );
		if ( !( control.reduction > 0.0 && control.reduction < 1.0 ) )
			refuse( "reduction", control.reduction, "( 0, 1 )" );
		if ( !( control.increase > 1.0 ) || !std::isfinite( control.increase ) )
			refuse( "increase", control.increase, "( 1, inf )" );
	}

	bool monotonicityPasses( double theta, double damping, MonotonicityControl const &control )
	{
		if ( !std::isfinite( theta ) )
			return false;
		// The standard test is strict, the restricted one is not: the
		// reference's two, exactly.
		if ( control.restriction == 0.0 )
			return theta < 1.0;
		return theta <= 1.0 - control.restriction*damping;
	}

	double monotonicityCorrector( double correction, double damping, double deviation )
	{
		if ( !( deviation > 0.0 ) )
			return std::numeric_limits<double>::infinity();
		return 0.5*correction*damping*damping/deviation;
	}

	double monotonicityPredictor( double previousCorrection, double simplified, double difference,
	                              double correction, double previousDamping )
	{
		if ( !( difference > 0.0 ) || !( correction > 0.0 ) )
			return std::numeric_limits<double>::infinity();
		return previousCorrection*simplified/( difference*correction )*previousDamping;
	}

	double predictedDamping( double mu, MonotonicityControl const &control )
	{
		if ( !( mu > 0.0 ) || std::isnan( mu ) )
			return 1.0;
		return std::max( std::min( 1.0, mu ), control.minimumDamping );
	}

	namespace
	{
		/// The reference's floor: a trial above lambda_min retries no lower
		/// than lambda_min; one already at or below it falls through, and
		/// the caller stops.
		double floored( double next, double damping, MonotonicityControl const &control )
		{
			if ( damping <= control.minimumDamping )
				return next;
			return std::max( next, control.minimumDamping );
		}
	}

	double rejectedDamping( double mu, double damping, MonotonicityControl const &control )
	{
		double const next = std::isnan( mu ) ? control.reduction*damping
		                                     : std::min( mu, control.reduction*damping );
		return floored( next, damping, control );
	}

	double failedDamping( double factor, double damping, MonotonicityControl const &control )
	{
		return floored( factor*damping, damping, control );
	}

	double increasedDamping( double mu, double damping, bool reduced, MonotonicityControl const &control )
	{
		if ( reduced || damping >= 1.0 || std::isnan( mu ) )
			return 0.0;
		double const longer = std::min( 1.0, mu );
		return longer >= control.increase*damping ? longer : 0.0;
	}
}
