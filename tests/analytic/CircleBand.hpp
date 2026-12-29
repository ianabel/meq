#ifndef MEQ_TESTS_ANALYTIC_CIRCLEBAND_HPP
#define MEQ_TESTS_ANALYTIC_CIRCLEBAND_HPP

/*
 * THE INVERSE BAND'S CLOSED FORM (INVERSE-EQUILIBRIUM-PLAN.md IE-0, IE-2).
 * psi = ( ( R - R_c )^2 + Z^2 )/2: every flux surface is a circle about
 * ( R_c, 0 ), radius r = sqrt( 2 psi ), and Delta* psi = 1 + R_c/R exactly,
 * so in MEQ's convention (-Delta* psi = F) the source is F = -( 1 + R_c/R ).
 * The band is cut by two straight ends z = h + m ( R - R_ref ), so each
 * line's end angles theta_-+( psi ) move with psi; on a circle arc length is
 * r theta, so the field-aligned map is
 *
 *     X( psi, sigma ) = ( R_c + r cos theta, r sin theta ),
 *     theta = ( theta_+ + theta_- )/2 + sigma ( theta_+ - theta_- )/2,
 *
 * not orthogonal. Every slot of a line is closed-form too: | grad psi | = r,
 * so B = r/R, and dl/B = R dtheta.
 */

#include <cmath>
#include <vector>

#include "meq/InverseBand.hpp"

namespace meq::test
{
	struct CircleBand
	{
		double centre = 0.2;
		double innerRadius = 0.5;
		double outerRadius = 0.9;
		double reference = 0.6;
		double lowerHeight = -0.4, lowerSlope = 0.1;
		double upperHeight = 0.4, upperSlope = -0.1;

		double psiOf( double r ) const { return 0.5*r*r; }

		void flux( std::vector<double> const &radius, std::vector<double> const &z,
		           std::vector<double> &psi, std::vector<double> &dR, std::vector<double> &dZ ) const
		{
			psi.resize( radius.size() );
			dR.resize( radius.size() );
			dZ.resize( radius.size() );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				double const u = radius[ m ] - centre;
				psi[ m ] = 0.5*( u*u + z[ m ]*z[ m ] );
				dR[ m ] = u;
				dZ[ m ] = z[ m ];
			}
		}

		// The end z = h + m ( R - R_ref ) meets the circle of radius r where
		// u = R - R_c solves ( 1 + m^2 ) u^2 + 2 m c u + c^2 - r^2 = 0,
		// c = h + m ( R_c - R_ref ): the larger root, the arc right of the centre.
		double endAngle( double r, double height, double slope ) const
		{
			double const c = height + slope*( centre - reference );
			double const a = 1.0 + slope*slope;
			double const u = ( -slope*c + std::sqrt( slope*slope*c*c - a*( c*c - r*r ) ) )/a;
			return std::atan2( c + slope*u, u );
		}

		void exact( double psi, double sigma, double &radius, double &z ) const
		{
			double const r = std::sqrt( 2.0*psi );
			double const lower = endAngle( r, lowerHeight, lowerSlope );
			double const upper = endAngle( r, upperHeight, upperSlope );
			double const theta = 0.5*( upper + lower ) + 0.5*sigma*( upper - lower );
			radius = centre + r*std::cos( theta );
			z = r*std::sin( theta );
		}

		meq::InverseBandProblem problem() const
		{
			meq::InverseBandProblem p;
			p.psiInner = psiOf( innerRadius );
			p.psiOuter = psiOf( outerRadius );
			p.flux = [ this ]( std::vector<double> const &radius, std::vector<double> const &z,
			                   std::vector<double> &psi, std::vector<double> &dR, std::vector<double> &dZ )
			{
				flux( radius, z, psi, dR, dZ );
			};
			double const rc = centre;
			p.source = [ rc ]( std::vector<double> const &, std::vector<double> const &,
			                   std::vector<double> const &radius, std::vector<double> const &,
			                   std::vector<double> &value, std::vector<double> &dFdR,
			                   std::vector<double> &dFdZ )
			{
				value.resize( radius.size() );
				dFdR.resize( radius.size() );
				dFdZ.assign( radius.size(), 0.0 );
				for ( std::size_t m = 0; m < radius.size(); ++m )
				{
					value[ m ] = -( 1.0 + rc/radius[ m ] );
					dFdR[ m ] = rc/( radius[ m ]*radius[ m ] );
				}
			};
			p.sourcePsiSlope = []( std::vector<double> const &, std::vector<double> const &,
			                       std::vector<double> const &radius, std::vector<double> const &,
			                       std::vector<double> &dFdPsi ) { dFdPsi.assign( radius.size(), 0.0 ); };
			auto line = []( double h, double m, double ref )
			{
				return [ h, m, ref ]( double r, double &height, double &slope )
				{
					height = h + m*( r - ref );
					slope = m;
				};
			};
			p.lowerEnd = line( lowerHeight, lowerSlope, reference );
			p.upperEnd = line( upperHeight, upperSlope, reference );
			return p;
		}

		// The exact map at a solve's nodes.
		void exactAt( meq::BandAxis const &psiAxis, meq::BandAxis const &sigmaAxis,
		              std::vector<double> &radius, std::vector<double> &z ) const
		{
			std::size_t const ns = sigmaAxis.size();
			radius.resize( psiAxis.size()*ns );
			z.resize( psiAxis.size()*ns );
			for ( std::size_t i = 0; i < psiAxis.size(); ++i )
				for ( std::size_t j = 0; j < ns; ++j )
					exact( psiAxis.nodes[ i ], sigmaAxis.nodes[ j ], radius[ i*ns + j ], z[ i*ns + j ] );
		}
	};


	/*
	 * THE CIRCLES UNDER A LAW, still the closed form. At B = r/R, the circles'
	 * own, w = 1 - Delta = 1 + field B ( 1 + tilt z ) + place psi R is a
	 * function W( R, z ), and
	 *
	 *     F = -R^2 div( W grad psi/R^2 ) = -( W ( 1 + R_c/R ) + grad W . grad psi )
	 *
	 * makes them the answer; F is given 3 ( B^2 - 2 psi/R^2 ) more, zero there
	 * and nowhere else, so that its B-slope is pinned too. The slopes in R and
	 * z are F's fourth-order differences, good to 1e-11.
	 */
	struct CircleLaw
	{
		double field = 0.2, tilt = 0.5, place = 0.3;

		double forcing( double centre, double radius, double z ) const
		{
			double const x = radius - centre, r = std::hypot( x, z ), psi = 0.5*r*r, b = r/radius, lean = 1.0 + tilt*z;
			double const w = 1.0 + field*b*lean + place*psi*radius;
			double const byR = field*lean*( x/( r*radius ) - b/radius ) + place*( x*radius + psi );
			double const byZ = field*( lean*z/( r*radius ) + b*tilt ) + place*z*radius;
			return -( w*( 1.0 + centre/radius ) + byR*x + byZ*z );
		}

		meq::InverseBandProblem on( CircleBand const &band ) const
		{
			meq::InverseBandProblem problem = band.problem();
			problem.source = nullptr;
			problem.sourcePsiSlope = nullptr;
			problem.law = [ law = *this, centre = band.centre ](
				std::vector<double> const &psi, std::vector<double> const &, std::vector<double> const &radius,
				std::vector<double> const &z, std::vector<double> const &b, meq::BandLawValues &out )
			{
				out.resize( psi.size() );
				double const h = 1.0e-3;
				for ( std::size_t m = 0; m < psi.size(); ++m )
				{
					double const R = radius[ m ], lean = 1.0 + law.tilt*z[ m ];
					out.tension[ m ] = 1.0 + law.field*b[ m ]*lean + law.place*psi[ m ]*R;
					out.tensionByRadius[ m ] = law.place*psi[ m ];
					out.tensionByZ[ m ] = law.field*b[ m ]*law.tilt;
					out.tensionByField[ m ] = law.field*lean;
					out.tensionByPsi[ m ] = law.place*R;
					auto const slope = [ & ]( double dR, double dZ )
					{
						auto const f = [ & ]( double s ) { return law.forcing( centre, R + s*dR, z[ m ] + s*dZ ); };
						return ( 8.0*( f( h ) - f( -h ) ) - ( f( 2.0*h ) - f( -2.0*h ) ) )/( 12.0*h );
					};
					out.source[ m ] = law.forcing( centre, R, z[ m ] ) + 3.0*( b[ m ]*b[ m ] - 2.0*psi[ m ]/( R*R ) );
					out.sourceByRadius[ m ] = slope( 1.0, 0.0 ) + 12.0*psi[ m ]/( R*R*R );
					out.sourceByZ[ m ] = slope( 0.0, 1.0 );
					out.sourceByField[ m ] = 6.0*b[ m ];
				}
			};
			return problem;
		}
	};

	/// The ends as polygons from the axis, for V's caps: each straight end
	/// z = h + m ( R - R_ref ) from R = 0 out to R = 2.
	inline void circleEnds( CircleBand const &band, std::vector<double> &lowerR, std::vector<double> &lowerZ,
	                        std::vector<double> &upperR, std::vector<double> &upperZ )
	{
		lowerR = { 0.0, 2.0 };
		upperR = { 0.0, 2.0 };
		lowerZ = { band.lowerHeight - band.lowerSlope*band.reference,
		           band.lowerHeight + band.lowerSlope*( 2.0 - band.reference ) };
		upperZ = { band.upperHeight - band.upperSlope*band.reference,
		           band.upperHeight + band.upperSlope*( 2.0 - band.reference ) };
	}
}

#endif // MEQ_TESTS_ANALYTIC_CIRCLEBAND_HPP
