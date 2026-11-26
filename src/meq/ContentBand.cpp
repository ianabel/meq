#include "ContentBand.hpp"

#include <chrono>
#include <stdexcept>
#include <string>
#include <utility>

namespace meq
{
	void setContentBandSource( InverseBandProblem &problem, ContentSource const &source )
	{
		ContentSource const *content = &source;
		problem.source = [ content ]( std::vector<double> const &psi, std::vector<double> const &sigma,
		                              std::vector<double> const &radius, std::vector<double> const &z,
		                              std::vector<double> &value, std::vector<double> &dFdR,
		                              std::vector<double> &dFdZ )
		{
			std::size_t const count = radius.size();
			value.resize( count );
			dFdR.resize( count );
			dFdZ.resize( count );
			ContentSource::HalfArcReading reading;
			for ( std::size_t m = 0; m < count; ++m )
			{
				content->readAtHalfArc( radius[ m ], z[ m ], psi[ m ], sigma[ m ], reading );
				value[ m ] = reading.value;
				dFdR[ m ] = reading.dFdR;
				dFdZ[ m ] = reading.dFdZ;
			}
		};
		problem.sourcePsiSlope = [ content ]( std::vector<double> const &psi, std::vector<double> const &sigma,
		                                      std::vector<double> const &radius, std::vector<double> const &z,
		                                      std::vector<double> &dFdPsi )
		{
			dFdPsi.resize( radius.size() );
			ContentSource::HalfArcReading reading;
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				content->readAtHalfArc( radius[ m ], z[ m ], psi[ m ], sigma[ m ], reading );
				dFdPsi[ m ] = reading.dFdPsi;
			}
		};
		problem.sourceHalfSlope = [ content ]( std::vector<double> const &psi, std::vector<double> const &sigma,
		                                       std::vector<double> const &radius, std::vector<double> const &z,
		                                       std::vector<double> &dFdS )
		{
			dFdS.resize( radius.size() );
			ContentSource::HalfArcReading reading;
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				content->readAtHalfArc( radius[ m ], z[ m ], psi[ m ], sigma[ m ], reading );
				dFdS[ m ] = reading.dFdS;
			}
		};
	}

	ContentBand::ContentBand( Setup setup )
		: setupValue( std::move( setup ) )
	{
		InverseBandOptions const &o = setupValue.options;
		if ( o.psiNodes == 0 || o.sigmaNodes == 0 || o.sigmaDomains == 0 )
			throw std::invalid_argument( "meq::ContentBand: the band's counts are the session's, given: no ladder "
			                             "runs inside a residual" );
		std::size_t const n = o.psiNodes*o.sigmaNodes*o.sigmaDomains;
		bool const fromRays = setupValue.startRadius.empty() && setupValue.startZ.empty()
		                      && setupValue.rays.radiusHigh > 0.0;
		if ( !fromRays && ( setupValue.startRadius.size() != n || setupValue.startZ.size() != n ) )
			throw std::invalid_argument( "meq::ContentBand: the start has " + std::to_string( setupValue.startRadius.size() )
			                             + " nodes where the counts make " + std::to_string( n ) );
		if ( !( setupValue.alpha > 0.0 && setupValue.alpha < 0.5 ) )
			throw std::invalid_argument( "meq::ContentBand: the band edge must lie in ( 0, 1/2 )" );
	}

	std::shared_ptr<ContentBand::Solved const> ContentBand::resolve( double psiInner, double psiBoundary,
	                                                                 BandFlux flux, ContentSource const &source )
	{
		auto const start = std::chrono::steady_clock::now();
		auto out = std::make_shared<Solved>();
		double const alpha = setupValue.alpha;
		out->problem.psiInner = psiInner + alpha*( psiBoundary - psiInner );
		out->problem.psiOuter = psiInner + ( 1.0 - alpha )*( psiBoundary - psiInner );
		out->problem.flux = std::move( flux );
		out->problem.lowerEnd = setupValue.lowerEnd;
		out->problem.upperEnd = setupValue.upperEnd;
		setContentBandSource( out->problem, source );
		std::vector<double> radius = current ? current->solution.radius : setupValue.startRadius;
		std::vector<double> z = current ? current->solution.z : setupValue.startZ;
		if ( radius.empty() )
			inverseBandWarmStart( out->problem, inverseBandPsiAxis( out->problem, setupValue.options ),
			                      inverseBandSigmaAxis( setupValue.options ), setupValue.rays, radius, z );
		out->solution = solveInverseBand( out->problem, setupValue.options, radius, z );
		out->lines = std::make_unique<BandLineCoordinates>( out->problem, out->solution,
		                                                    setupValue.options.accuracyTarget );
		++solveCount;
		stepCount += out->solution.steps.size();
		secondsSpent += std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
		current = out;
		return current;
	}
}
