#include "MirrorGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "FluxFamily.hpp"

namespace meq
{
	MirrorLabel mirrorLabelNamed( std::string const &name )
	{
		if ( name == "Psi" )
			return MirrorLabel::Psi;
		if ( name == "psi_n" )
			return MirrorLabel::PsiN;
		if ( name == "sqrt_psi_n" )
			return MirrorLabel::SqrtPsiN;
		if ( name == "psi" )
			return MirrorLabel::PoloidalFlux;
		// "R_mid" is the column the label reads (mirrorLineColumns()), the
		// line's own midplane radius, and asks for the same lines.
		if ( name == "R_midplane" || name == "R_mid" )
			return MirrorLabel::RMidplane;
		if ( name == "V" )
			return MirrorLabel::Volume;
		throw std::invalid_argument( "meq: a mirror family's label is \"Psi\", \"psi_n\", "
		                             "\"sqrt_psi_n\", \"psi\", \"R_midplane\" (or \"R_mid\") or \"V\", not \""
		                             + name + "\"" );
	}

	char const *mirrorLabelName( MirrorLabel label )
	{
		switch ( label )
		{
			case MirrorLabel::Psi:
				return "Psi";
			case MirrorLabel::PsiN:
				return "psi_n";
			case MirrorLabel::SqrtPsiN:
				return "sqrt_psi_n";
			case MirrorLabel::PoloidalFlux:
				return "psi";
			case MirrorLabel::RMidplane:
				return "R_midplane";
			case MirrorLabel::Volume:
				return "V";
		}
		throw std::logic_error( "meq::mirrorLabelName: a label with no name" );
	}

	double MirrorGeometry::label( MirrorFieldLine const &line, MirrorLabel which )
	{
		switch ( which )
		{
			case MirrorLabel::Psi:
				return 1.0 - line.normalisedFlux;
			case MirrorLabel::PsiN:
				return line.normalisedFlux;
			case MirrorLabel::SqrtPsiN:
				return std::sqrt( line.normalisedFlux );
			case MirrorLabel::PoloidalFlux:
				return line.psi;
			case MirrorLabel::RMidplane:
				return line.rMidplane;
			case MirrorLabel::Volume:
				return line.volume;
		}
		throw std::logic_error( "meq::MirrorGeometry::label: a label with no value" );
	}

	namespace
	{
		std::string number( double value )
		{
			std::ostringstream out;
			out.precision( 9 );
			out << value;
			return out.str();
		}

		/// The lines' values of @a which, ascending, and the order that makes
		/// them so: the family is built at ascending psi_N, and a label that
		/// falls with it is read backwards. @throws std::runtime_error if it
		/// is not strictly monotone.
		std::vector<std::size_t> ascending( MirrorGeometry const &family, MirrorLabel which,
		                                    std::vector<double> &x )
		{
			std::size_t const n = family.lines.size();
			if ( n < 2 )
				throw std::runtime_error( "meq::MirrorGeometry: the family has "
				                          + std::to_string( n )
				                          + " line(s), so there is nothing to interpolate between" );
			bool const rising = MirrorGeometry::label( family.lines.back(), which )
			                    > MirrorGeometry::label( family.lines.front(), which );
			std::vector<std::size_t> order( n );
			x.assign( n, 0.0 );
			for ( std::size_t i = 0; i < n; ++i )
			{
				order[ i ] = rising ? i : n - 1 - i;
				x[ i ] = MirrorGeometry::label( family.lines[ order[ i ] ], which );
				if ( i > 0 && !( x[ i ] > x[ i - 1 ] ) )
					throw std::runtime_error(
						std::string( "meq::MirrorGeometry: the label " ) + mirrorLabelName( which )
						+ " is not strictly monotone across the lines (" + number( x[ i - 1 ] )
						+ " then " + number( x[ i ] ) + "), so it names no single line" );
			}
			return order;
		}
	}

	MirrorDecisions MirrorGeometry::decisions() const
	{
		MirrorDecisions out;
		out.nodes = s.size();
		out.bandPsiNodes = bandPsiNodes;
		out.bandPsiEdges = bandPsiEdges;
		out.bandSigmaNodes = bandSigmaNodes;
		out.bandSigmaDomains = bandSigmaDomains;
		out.fieldDegree = fieldDegree;
		for ( MirrorFieldLine const &line : lines )
			out.lines.push_back( line.normalisedFlux );
		return out;
	}

	bool MirrorGeometry::covers( double value, MirrorLabel which ) const
	{
		if ( lines.empty() )
			return false;
		double const a = label( lines.front(), which );
		double const b = label( lines.back(), which );
		return value >= std::min( a, b ) && value <= std::max( a, b );
	}

	double MirrorGeometry::at( double value, MirrorLabel which, MirrorLineQuantity const &of ) const
	{
		if ( !of )
			throw std::invalid_argument( "meq::MirrorGeometry::at: the quantity is empty" );
		if ( !covers( value, which ) )
			throw std::domain_error(
				std::string( "meq::MirrorGeometry::at: " ) + mirrorLabelName( which ) + " = "
				+ number( value ) + " is outside the family, psi_n in [ " + number( bandEdge )
				+ ", " + number( 1.0 - bandEdge ) + " ]: refused, not extrapolated" );
		std::vector<double> x;
		std::vector<std::size_t> const order = ascending( *this, which, x );
		std::vector<double> y( order.size() );
		for ( std::size_t i = 0; i < order.size(); ++i )
			y[ i ] = of( lines[ order[ i ] ] );
		return monotoneCubicAt( x, y, value );
	}

	std::vector<double> MirrorGeometry::nodesAt( double value, MirrorLabel which,
	                                             std::vector<double> MirrorFieldLine::*member ) const
	{
		std::vector<double> out( s.size(), 0.0 );
		for ( std::size_t j = 0; j < s.size(); ++j )
			out[ j ] = at( value, which, [ member, j ]( MirrorFieldLine const &line )
			               { return ( line.*member )[ j ]; } );
		return out;
	}

	std::vector<double> mirrorNodes( std::size_t count )
	{
		if ( count < 3 || count % 2 == 0 )
			throw std::invalid_argument( "meq::mirrorNodes: " + std::to_string( count )
			                             + " nodes asked, and the count is odd and at least 3: "
			                             "Chebyshev-Gauss-Lobatto points on [ -1, 0 ] and on "
			                             "[ 0, 1 ], sharing s = 0" );
		std::size_t const half = ( count + 1 )/2;
		double const pi = 3.14159265358979323846;
		std::vector<double> s( count, 0.0 );
		for ( std::size_t j = 0; j < half; ++j )
		{
			double const u = 0.5*( 1.0 - std::cos( pi*static_cast<double>( j )
			                                        /static_cast<double>( half - 1 ) ) );
			s[ half - 1 + j ] = u;
			s[ half - 1 - j ] = -u;
		}
		s.front() = -1.0;
		s[ half - 1 ] = 0.0;
		s.back() = 1.0;
		return s;
	}

	std::vector<MirrorLineColumn> const &mirrorLineColumns()
	{
		using L = MirrorFieldLine const &;
		static std::vector<MirrorLineColumn> const columns = {
			{ "Psi", "Normalised flux, 1 at the inner label and 0 at psi_bnd", "1",
			  []( L l ) { return 1.0 - l.normalisedFlux; } },
			{ "psi_n", "Normalised flux 1 - Psi, 0 at the inner label", "1",
			  []( L l ) { return l.normalisedFlux; } },
			{ "sqrt_psi_n", "Square root of psi_n", "1",
			  []( L l ) { return std::sqrt( l.normalisedFlux ); } },
			{ "psi", "Poloidal flux per radian on the line", "Wb/rad",
			  []( L l ) { return l.psi; } },
			{ "R_mid", "Major radius where the line crosses z = 0, its node s = 0 (the label R_midplane)", "m",
			  []( L l ) { return l.rMidplane; } },
			{ "V", "Volume between the inner label's line and this one, inside the throats",
			  "m^3", []( L l ) { return l.volume; } },
			{ "V_prime", "dV/dpsi, sign( psi_bnd - psi_inner ) 2 pi int dl/B", "m^3 rad/Wb",
			  []( L l ) { return l.vPrime; } },
			{ "L_parallel", "Arc length of the line between the throats", "m",
			  []( L l ) { return l.length; } },
			{ "L_parallel_lower", "Arc length from the lower throat to the midplane, s in [ -1, 0 ]",
			  "m", []( L l ) { return l.lengthLower; } },
			{ "L_parallel_upper", "Arc length from the midplane to the upper throat, s in [ 0, 1 ]",
			  "m", []( L l ) { return l.lengthUpper; } },
			{ "R_max", "Largest major radius along the line", "m",
			  []( L l ) { return l.rMax; } },
			{ "R_min", "Smallest major radius along the line", "m",
			  []( L l ) { return l.rMin; } },
			{ "B_midplane", "Field strength where the line crosses z = 0", "T",
			  []( L l ) { return l.bMidplane; } },
			{ "B_throat_lower", "Field strength at the throat z = -AxialEdge", "T",
			  []( L l ) { return l.bThroatLower; } },
			{ "B_throat_upper", "Field strength at the throat z = +AxialEdge", "T",
			  []( L l ) { return l.bThroatUpper; } },
			{ "mirror_ratio_lower", "B_throat_lower/B_midplane", "1",
			  []( L l ) { return l.ratioLower; } },
			{ "mirror_ratio_upper", "B_throat_upper/B_midplane", "1",
			  []( L l ) { return l.ratioUpper; } },
			{ "status_tolerance",
			  "The threshold the status bits were read at, max( delta, field_fit_residual/"
			  "B_midplane ): a bit is set where its ratio is below 1 - status_tolerance", "1",
			  []( L l ) { return l.statusTolerance; } },
			{ "fit_distance",
			  "Worst distance of the line's fit from the traced points and their Hermite "
			  "midpoints", "m", []( L l ) { return l.fitDistance; } },
			{ "worst_residual", "Worst | psi - level | over the traced points", "Wb/rad",
			  []( L l ) { return l.worstResidual; } },
			{ "field_fit_residual", "Worst residual of B's fit along the line", "T",
			  []( L l ) { return l.fieldFitResidual; } } };
		return columns;
	}

	std::vector<MirrorNodeColumn> const &mirrorNodeColumns()
	{
		static std::vector<MirrorNodeColumn> const columns = {
			{ "R", "Major radius at the node", "m", &MirrorFieldLine::radius },
			{ "Z", "Height at the node", "m", &MirrorFieldLine::z },
			{ "B", "Field strength at the node", "T", &MirrorFieldLine::field },
			{ "dR_dV", "dR/dV at fixed s", "m^-2", &MirrorFieldLine::dRdV } };
		return columns;
	}
}
